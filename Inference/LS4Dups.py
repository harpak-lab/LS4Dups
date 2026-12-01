

import Simulation.Parameters as Params
# from mpmath import inf, log, exp, mpf
# from sympy import simplify
from Parallelism import parallel_map

from numpy import random

import numpy as np

from math import ceil, comb
from Inference.CoalescentModel import CoalescentModel

T1 = 0.001
T2 = 0.00101
Y2 = 1 - np.exp(-T2)
assert T1 < Y2

def rateToProb(r):
    assert r >= 0
    if r <= T1:
        return r
    elif T1 < r < T2:
        return (r-T1)/(T2-T1) * Y2 + (T2-r)/(T2-T1) * T1
    else:
        return 1 - np.exp(- r)
    
def probToRate(p):
    assert 0 <= p < 1
    if p <= T1:
        return p
    elif T1 < p < Y2:
        return (p-T1)/(Y2-T1) * Y2 + (T2-p)/(T2-T1) * T1
    else:
        return - np.log(1 - p)
    
# CORRECTIVE = 10
    
########

def likelihoodScore(a):
    return - np.log(a) if a > 0 else np.inf
   
class LiStephensModel:

    def gcDistributionModel(self, n):
        if n in self.gcDistributionModelCache_:
            return self.gcDistributionModelCache_[n]
        c = self.siteConversionRate()
        r = self.siteCrossoverRate()
        if n > 1:
            alpha = self.model_.approximateParalogPreference(n)
            paralogProb = alpha + (1-alpha) / n
            otherProb = (1-alpha) / n
            Zf = paralogProb
            Zt = otherProb
            Zo = otherProb
        # elif n == 2:
        #     Zf = 1/2
        #     Zt = 1/2
        #     Zo = 0
        elif n == 1:
            Zf = 1
            Zt = 0
            Zo = 0
        self.gcDistributionModelCache_[n] = (Zf, Zt, Zo)
        return Zf, Zt, Zo

    def __init__(self, data, params = None):
        self.n_ = data.numSamples()
        self.data_ = data
        self.scores_ = None
        if params != None:
            self.G, self.E, self.R = params
        else:
            self.G, self.E, self.R = (None, None, None)
        self.resetCaches()
        self.model_ = CoalescentModel(r = self.siteCrossoverRate(), c = self.siteConversionRate())
        self.theta_ = 1 / sum([2/k for k in range(1, self.n_)])

    def resetCaches(self):
        self.forwardCache_ = {}
        self.backwardCache_ = {}
        self.scalingCache_ = {}
        self.crossoverRateCache_ = {}
        self.conversionInitRateCache_ = {}
        self.conversionEndRateCache_ = {}
        self.transMatrixCache_ = {}
        self.gcDistributionModelCache_ = {}

    def siteCrossoverRate(self):
        return self.R * self.data_.linkedSiteDistance()

    def siteConversionRate(self):
        return self.G / self.E

    def numSites(self):
        return self.data_.numSites()
    
    def siteIterator(self):
        return self.data_.siteIterator()

    def templates(self, focus, pseudoSamples = None):
        if pseudoSamples == None:
            pseudoSamples = [(sample, gene) for sample in range(self.n_) for gene in range(Params.NUM_GENES)]
        focus_sample, focus_gene = focus
        mainTemplates = list(filter(lambda pseudoSample: pseudoSample[1] == focus[1] and pseudoSample != focus, pseudoSamples))
        altTemplates = list(filter(lambda pseudoSample: pseudoSample[1] != focus[1], pseudoSamples))
        for main in mainTemplates:
            main_sample = main[0]
            if main_sample != focus_sample:
                yield (main_sample, main_sample, focus_gene)
                for current_sample, current_gene in altTemplates:
                    yield (main_sample, current_sample, current_gene)
    
    def nextTemplates(self, focus, template, pseudoSamples = None):
        if pseudoSamples == None:
            pseudoSamples = [(sample, gene) for sample in range(self.n_) for gene in range(Params.NUM_GENES)]
        focus_sample, focus_gene = focus
        main, samp, gene = template
        # no change transition
        yield template
        mainTemplates = list(filter(lambda pseudoSample: pseudoSample[1] == focus[1] and pseudoSample != focus, pseudoSamples))
        altTemplates = list(filter(lambda pseudoSample: pseudoSample[1] != focus[1], pseudoSamples))
        if focus_gene == gene:
            # gc init transitions
            for new_samp, new_gene in altTemplates:
                yield (main, new_samp, new_gene)
        elif focus_gene != gene:
            # gc end transition
            yield (main, main, focus_gene)
        for new_main, new_gene in mainTemplates:
            assert new_gene == focus_gene and new_main != focus_sample
            # crossover transition
            if new_main != main:
                yield (new_main, new_main, focus_gene)

    def initStateVector(self, focus, pseudoSamples = None, noIGC = False):
        return self.array([self.initPenalty(template, focus, pseudoSamples, noIGC = noIGC) for template in self.templates(focus, pseudoSamples)])

    def initPenalty(self, template, focus, pseudoSamples = None, noIGC = False):
        if pseudoSamples == None:
            pseudoSamples = [(sample, gene) for sample in range(self.n_) for gene in range(Params.NUM_GENES)]
        mainTemplates = list(filter(lambda pseudoSample: pseudoSample[1] == focus[1] and pseudoSample != focus, pseudoSamples))
        n = len(mainTemplates)
        focus_sample, focus_gene = focus
        main, samp, gene = template
        if noIGC:
            if (main, focus_gene) == focus or (samp, gene) == focus:
                return 0
            if (samp, gene) == (main, focus_gene):
                return (1 / n)
            else:
                return 0
        else:
            gc = rateToProb(self.siteConversionRate() / n)
            assert 0 < gc < 1
            if (main, focus_gene) == focus or (samp, gene) == focus:
                return 0
            if (samp, gene) == (main, focus_gene):
                return (1 - gc) * (1 / n)
            else:
                return gc * self.gcTemplateDistribution(template, focus, pseudoSamples)

    def isNormalTemplate(self, template, focus):
        main, samp, gene = template
        focus_samp, focus_gene = focus
        return main == samp != focus_samp and gene == focus_gene
    
    def isSelfConverted(self, template, focus):
        _, _, gene = template
        _, focus_gene = focus
        return gene != focus_gene
    
    def isOtherConverted(self, template, focus):
        main, samp, gene = template
        _, focus_gene = focus
        return gene == focus_gene and main != samp

    def sameNeighborhood(self, template1, template2):
        main1, _, _ = template1
        main2, _, _ = template2
        return main1 == main2

    def normalTemplateInNeighborhood(self, template, focus):
        main, _, _ = template
        _, focus_gene = focus
        return (main, main, focus_gene)
    
    def crossoverRate(self, site_index1, site_index2, n):
        if (site_index1, site_index2) in self.crossoverRateCache_:
            return self.crossoverRateCache_[(site_index1, site_index2)]
        distance = (self.data_.siteAtIndex(site_index2) - self.data_.siteAtIndex(site_index1)) * self.data_.totalLength()
        p = rateToProb(self.R * distance / n)
        self.crossoverRateCache_[(site_index1, site_index2)] = p
        return p
    
    def conversionInitRate(self, site_index1, site_index2, n):
        if (site_index1, site_index2) in self.conversionInitRateCache_:
            return self.conversionInitRateCache_[(site_index1, site_index2)]
        distance = (self.data_.siteAtIndex(site_index2) - self.data_.siteAtIndex(site_index1)) * self.data_.totalLength()
        p = rateToProb(min(self.G * distance / n, self.siteConversionRate() / n))
        self.conversionInitRateCache_[(site_index1, site_index2)] = p
        return p
    
    def conversionEndRate(self, site_index1, site_index2, n):
        if (site_index1, site_index2) in self.conversionEndRateCache_:
            return self.conversionEndRateCache_[(site_index1, site_index2)]
        distance = (self.data_.siteAtIndex(site_index2) - self.data_.siteAtIndex(site_index1)) * self.data_.totalLength()
        p = rateToProb(min(self.E * distance, 1 / self.siteConversionRate() / n))
        self.conversionEndRateCache_[(site_index1, site_index2)] = p
        return p
    
    def mutationRate(self, n):

        return self.theta_ / (n + self.theta_)

    def gcTemplateDistribution(self, template, focus, pseudoSamples = None):
        if pseudoSamples == None:
            pseudoSamples = [(sample, gene) for sample in range(self.n_) for gene in range(Params.NUM_GENES)]
        altTemplates = list(filter(lambda pseudoSample: pseudoSample[1] != focus[1], pseudoSamples))
        paralogExists = any([temp[0] == focus[0] for temp in altTemplates])
        n = len(altTemplates)
        Zf, Zt, Zo = self.gcDistributionModel(n)
        main, samp, gene = template
        focus_samp, focus_gene = focus
        if gene == focus_gene:
            return 0
        if samp == focus_samp:
            return Zf if paralogExists and n >= 3 else 1 / n
        elif samp == main:
            return Zt if paralogExists and n >= 3 else 1 / n
        else:
            return Zo if paralogExists and n >= 3 else 1 / n
        
    def isCrossover(self, focus, template1, template2):
        main1, samp1, gene1 = template1
        main2, samp2, gene2 = template2
        focus_samp, focus_gene = focus
        return main1 != main2 and main2 == samp2 != focus_samp and focus_gene == gene2
    
    def isConversion(self, focus, template1, template2):
        main1, samp1, gene1 = template1
        main2, samp2, gene2 = template2
        _, focus_gene = focus
        return focus_gene == gene1 != gene2 and main1 == main2
    
    def isDeConversion(self, focus, template1, template2):
        main1, samp1, gene1 = template1
        main2, samp2, gene2 = template2
        _, focus_gene = focus
        return gene1 != gene2 == focus_gene
    
    def isSelfGCInitTransition(self, focus, template1, template2):
        _, _, gene1 = template1
        _, _, gene2 = template2
        _, focus_gene = focus
        return focus_gene == gene1 != gene2
    
    def isNeutral(self, focus, template1, template2):
        return template1 == template2
    
    def isConverted(self, focus, template):
        _, _, gene = template
        _, focus_gene = focus
        return gene != focus_gene
    
    def isNeutralConverted(self, focus, template1, template2):
        return self.isNeutral(focus, template1, template2) and self.isConverted(focus, template1)
    
    def isNeutralUnconverted(self, focus, template1, template2):
        return self.isNeutral(focus, template1, template2) and not self.isConverted(focus, template1)
        
    def transMatrix(self, prev_site_index, site_index, focus, pseudoSamples = None, noIGC = False):

        if pseudoSamples == None:
            pseudoSamples = [(sample, gene) for sample in range(self.n_) for gene in range(Params.NUM_GENES)]
        mainTemplates = list(filter(lambda pseudoSample: pseudoSample[1] == focus[1] and pseudoSample != focus, pseudoSamples))
        n = len(mainTemplates)

        templates = list(self.templates(focus, pseudoSamples))
        m = len(templates)

        if (prev_site_index, site_index) in self.transMatrixCache_:
            r, g, e = self.transMatrixCache_[(prev_site_index, site_index)]
        else:
            r = self.crossoverRate(prev_site_index, site_index, n)
            g = self.conversionInitRate(prev_site_index, site_index, n)
            e = self.conversionEndRate(prev_site_index, site_index, n)
            self.transMatrixCache_[(prev_site_index, site_index)] = (r, g, e)

        if noIGC:

            if (focus, tuple(pseudoSamples)) in self.transMatrixCache_:
                ct, nct = self.transMatrixCache_[(focus, tuple(pseudoSamples))]
            else:
                ct = np.zeros((m,m))
                nct = np.zeros((m,m))
                for template1, i1 in zip(templates, range(m)):
                    if self.isConverted(focus, template1):
                        continue
                    for template2, i2 in zip(templates, range(m)):
                        if self.isConverted(focus, template2):
                            continue

                        if self.isCrossover(focus, template1, template2):
                            ct[i1, i2] = 1
                        else:
                            nct[i1, i2] = 1
                self.transMatrixCache_[(focus, tuple(pseudoSamples))] = (ct, nct)
                

            allTransitions = (r/ n) * ct + (1-r + r / n) * nct

            return self.transpose(allTransitions)

        else:

            if (focus, tuple(pseudoSamples)) in self.transMatrixCache_:
                ct, gct, dct, ntc, ntu = self.transMatrixCache_[(focus, tuple(pseudoSamples))]
            else:
                ct = np.zeros((m,m))
                gct = np.zeros((m,m))
                dct = np.zeros((m,m))
                ntc = np.zeros((m,m))
                ntu = np.zeros((m,m))
                for template1, i1 in zip(templates, range(m)):
                    for template2, i2 in zip(templates, range(m)):
                        if self.isCrossover(focus, template1, template2):
                            ct[i1, i2] = 1
                        elif self.isConversion(focus, template1, template2):
                            gct[i1, i2] = self.gcTemplateDistribution(template2, focus, pseudoSamples)
                        elif self.isDeConversion(focus, template1, template2):
                            dct[i1, i2] = 1
                        elif self.isNeutralConverted(focus, template1, template2):
                            ntc[i1, i2] = 1
                        elif self.isNeutralUnconverted(focus, template1, template2):
                            ntu[i1, i2] = 1
                self.transMatrixCache_[(focus, tuple(pseudoSamples))] = (ct, gct, dct, ntc, ntu)
                

            nct = (1-g) * ntu + g * gct + (1-e) * ntc + e * dct
            allTransitions = (r/ n) * ct + (1-r + r / n) * nct

            return np.transpose(allTransitions)
    
    def emitMatrix(self, site_index, focus, trueProb = False, pseudoSamples = None):
        focalAllele = self.data_.alleleAt(*focus, site_index)
        templateAllele = self.array(\
            [self.data_.alleleAt(*self.sequenceFromTemplate(template), site_index) \
                for template in self.templates(focus, pseudoSamples)])
        
        if pseudoSamples == None:
            pseudoSamples = [(sample, gene) for sample in range(self.n_) for gene in range(Params.NUM_GENES)]
        mainTemplates = list(filter(lambda pseudoSample: pseudoSample[1] == focus[1] and pseudoSample != focus, pseudoSamples))
        n = len(mainTemplates)

        m = self.mutationRate(n) / 2
        if trueProb:
            return (templateAllele == 0) * (focalAllele == 0) * (1-m) + \
                   (templateAllele == 0) * (focalAllele == 1) * (m) + \
                   (templateAllele == 1) * (focalAllele == 1) * (1-m) + \
                   (templateAllele == 1) * (focalAllele == 0) * (m)
        else:
            return m * (templateAllele == 0) * (focalAllele == 1) + \
                   (1-m) * (templateAllele == 1) * (focalAllele == 0) + \
                   (1-m) * (templateAllele == focalAllele)

    def forwardMatrix(self, prev_site_index, site_index, focus, pseudoSamples = None, trueProb = False, noIGC = False):
        tM = self.transMatrix(prev_site_index, site_index, focus, pseudoSamples, noIGC = noIGC)
        if any([abs(self.sum(tM[:,i]) - 1) >= 0.00001 for i in range(len(tM))]):
            tM = self.transMatrix(prev_site_index, site_index, focus, pseudoSamples, noIGC = noIGC)
        # for i in range(len(tM)):
        #     assert abs(self.sum(tM[:,i]) - 1) < 0.00001
        eM = self.emitMatrix(site_index, focus, trueProb, pseudoSamples)
        return self.stack([ tM[i, :] * eM[i] for i in range(len(eM)) ]) #Note this isn't matrix multiplation, but element-wise multiplication

    def forwardAlgorithm(self, focus, sites = None, trueProb = False, epsilon = 0.00001, pseudoSamples = None, noIGC = False):

        if "trueProb" in self.forwardCache_ and self.forwardCache_["trueProb"] != trueProb:
            self.resetCaches()
            self.forwardCache_["trueProb"] = trueProb

        if focus in self.forwardCache_:
            return self.forwardCache_[focus]

        if sites == None:
            sites = list(self.siteIterator()) # range(self.numSites())
        score = {}

        scaling = {}

        site_index = sites[0]
        score[site_index] = self.initStateVector(focus, pseudoSamples, noIGC = noIGC) * self.emitMatrix(site_index, focus, trueProb, pseudoSamples)
        scaling[site_index] = self.sum(score[site_index])
        score[site_index] = score[site_index] / scaling[site_index]
        #assert 1 - epsilon < scaling[site_index] < 1 + epsilon

        for i in range(1, len(sites)):
            prev_site_index = site_index
            site_index = sites[i]

            matr = self.forwardMatrix(prev_site_index, site_index, focus, pseudoSamples, trueProb, noIGC = noIGC)
            score[site_index] = np.matmul(matr, score[prev_site_index])
            scaling[site_index] = self.sum(score[site_index])
            score[site_index] = score[site_index] / scaling[site_index]
            # assert 1 - epsilon < self.sum(score[site_index]) < 1 + epsilon

        self.forwardCache_[focus] = score
        self.scalingCache_[focus] = scaling
        return score
    
    def backwardAlgorithm(self, focus, sites = None, trueProb = False, pseudoSamples = None):

        if sites == None:
            sites = list(self.siteIterator()) # range(self.numSites())

        if focus in self.backwardCache_:
            return self.backwardCache_[focus]
        
        scaling = self.scalingCache_[focus]
        
        score = {}

        site_index = sites[-1]
        score[site_index] = np.ones(len(list(self.templates(focus, pseudoSamples))))

        for i in range(len(sites) - 2, -1, -1):

            site_index = sites[i]
            next_site_index = sites[i+1]

            score[site_index] = np.matmul(score[next_site_index], self.forwardMatrix(site_index, next_site_index, focus, pseudoSamples, trueProb))
            score[site_index] /= scaling[next_site_index]
        
        self.backwardCache_[focus] = score
        return score
    
    def lengthAt(self, index, sites):
        if index == 0:
            return self.data_.length(-1, sites[index+1]) / 2
        elif index == len(sites) - 1:
            return self.data_.length(sites[index-1], self.numSites()) / 2
        else:
            return self.data_.length(sites[index-1], sites[index+1]) / 2

    def forwardBackwardAlgorithm(self, focus, trueProb = False):
        assert not trueProb
        derivedSites = self.data_.derivedSites(*focus)
        firstSite = list(self.siteIterator())[0]
        if firstSite not in derivedSites:
            derivedSites = [firstSite] + derivedSites
        # TODO: Sometimes scoreHead has 0 values on firstSite. Is it still a good
        # idea to add the first site into the derived site mix?
        scoreHead = self.forwardAlgorithm(focus, sites = derivedSites, trueProb=trueProb)
        scoreTail = self.backwardAlgorithm(focus, sites = derivedSites, trueProb=trueProb)
        score = {}
        for site_index in self.siteIterator():
            if site_index in derivedSites:
                # value = scoreHead[site_index] * scoreTail[site_index]
                logValuePreScale = np.log(scoreHead[site_index]) + np.log(scoreTail[site_index])
                scale = sum([np.log(self.scalingCache_[focus][site_index2]) for site_index2 in derivedSites])
                logValue = logValuePreScale + scale
                try:
                    m = self.mutationRate(self.n_)
                    score[site_index] = (logValue - np.log(1-m) * len(derivedSites)) / np.log(m / (1-m))
                except RuntimeWarning:
                    print("Corphish is considering the nuclear option")
            else:
                prev_site_index = max(filter(lambda x: x < site_index, derivedSites))
                score[site_index] = score[prev_site_index]
        return score
    
    def computeAllDistanceMatrices(self):
        self.scores_ = {}
        def apply_fb(focus):
            return self.forwardBackwardAlgorithm(focus)
        foci = list(self.allFoci())
        scoreList = parallel_map(apply_fb, foci)
        for focus, score in zip(foci, scoreList):
            self.scores_[focus] = score

    def distanceMatrix(self, site_index):
        if self.scores_ == None:
            self.computeAllDistanceMatrices()
        matr = {}
        for focus in self.allFoci():
            for template, template_index in zip(self.templates(focus), range(len(list(self.templates(focus))))):
                main, samp2, gene2 = template
                value = self.scores_[focus][site_index][template_index]
                focus_samp, focus_gene = focus
                    # if focus_gene != gene2:
                    #     value /= CORRECTIVE
                if (focus, (samp2, gene2)) not in matr.keys():
                    matr[(focus, (samp2, gene2))] = value
                else:
                    matr[(focus, (samp2, gene2))] += value
        return matr
    
    def probAdjacentPairGivenObs(self, focus, siteTemplate, nextSiteTemplate, site_index, next_site_index):
        derivedSites = self.derivedSites(focus)
        scoreHead = self.forwardAlgorithm(focus, sites = derivedSites, trueProb = True)
        scoreTail = self.backwardAlgorithm(focus, sites = derivedSites, trueProb = True)
        # assert site_index in derivedSites and next_site_index in derivedSites
        return scoreHead[(siteTemplate, site_index)] * \
            self.transPenalty(siteTemplate, nextSiteTemplate, site_index, next_site_index, focus) * \
            self.emitPenalty(nextSiteTemplate, next_site_index, focus) * \
            scoreTail[(nextSiteTemplate, next_site_index)]
        
    def probStateGivenObs(self, focus, template, site_index):
        derivedSites = self.data_.derivedSites(*focus)
        # if 0 not in derivedSites:
        #     derivedSites = [0] + derivedSites
        scoreHead = self.forwardAlgorithm(focus, sites = derivedSites)
        scoreTail = self.backwardAlgorithm(focus, sites = derivedSites)
        return scoreHead[(template, site_index)] * scoreTail[(template, site_index)]
    
    def allFoci(self):
        for focus_sample in range(self.n_):
            for focus_gene in range(Params.NUM_GENES):
                yield (focus_sample, focus_gene)

    def derivedSites(self, focus):
        derivedSites = self.data_.derivedSites(*focus)
        # if 0 not in derivedSites:
        #     derivedSites = [0] + derivedSites
        return derivedSites
    
    def isMutation(self, focus, template, site_index):
        _, samp, gene = template
        templateAllele = self.data_.alleleAt(samp, gene, site_index)
        focalAllele = self.data_.alleleAt(*focus, site_index)
        return (templateAllele == 0 and focalAllele == 1)

    def allTransitionsOfType(self, transRecognitionFn):
        for focus in self.allFoci():
            derivedSites = self.derivedSites(focus)
            for template in self.templates(focus):
                for nextTemplate in self.nextTemplates(focus, template):
                # for nextTemplate in self.templates(focus):
                #     if self.transitionAllowed(template, nextTemplate, focus) \
                #             and \
                    if transRecognitionFn(focus, template, nextTemplate):
                        for i in range(len(derivedSites)-1):
                            site_index = derivedSites[i]
                            next_site_index = derivedSites[i+1]
                            yield (focus, template, nextTemplate, site_index, next_site_index)

    def allEmissions(self):
        for focus in self.allFoci():
            derivedSites = self.derivedSites(focus)
            for template in self.templates(focus):
                for site_index in derivedSites:
                    if self.isMutation(focus, template, site_index):
                        yield (focus, template, site_index)

    def allCrossoverTransitions(self):
        return self.allTransitionsOfType(self.isCrossoverTransition)

    def allGCInitTransitions(self):
        return self.allTransitionsOfType(self.isGCInitTransition)

    def allFocalGCInitTransitions(self):
        return self.allTransitionsOfType(self.isFocalGCInitTransition)

    def allTemplateGCInitTransitions(self):
        return self.allTransitionsOfType(self.isTemplateGCInitTransition)
    
    def allSelfGCInitTransitions(self):
        return self.allTransitionsOfType(self.isSelfGCInitTransition)

    def allGCEndTransitions(self):
        return self.allTransitionsOfType(self.isGCEndTransition)

    def expectedCrossoverProbability(self):
        probs = parallel_map(lambda transition: probToRate( self.probAdjacentPairGivenObs(*transition) ) / self.length(*transition), list(self.allCrossoverTransitions()))
        return sum(probs)
    
    def expectedGCInitProbability(self):
        probs = parallel_map(lambda transition: probToRate( self.probAdjacentPairGivenObs(*transition) ) / self.length(*transition), list(self.allGCInitTransitions()))
        return sum(probs)

    def expectedGCEndProbability(self):
        probs = parallel_map(lambda transition: probToRate( self.probAdjacentPairGivenObs(*transition) ) / self.length(*transition), list(self.allGCEndTransitions()))
        return sum(probs)
    
    def expectedMutProbability(self):
        probs = parallel_map(lambda emission: self.probStateGivenObs(*emission), list(self.allEmissions()))
        return sum(probs)
    
    def expectedFocalGCProbability(self):
        probs = parallel_map(lambda transition: probToRate( self.probAdjacentPairGivenObs(*transition) ) / self.length(*transition), list(self.allFocalGCInitTransitions()))
        return sum(probs)

    def expectedTemplateGCProbability(self):
        probs = parallel_map(lambda transition: probToRate( self.probAdjacentPairGivenObs(*transition) ) / self.length(*transition), list(self.allTemplateGCInitTransitions()))
        return sum(probs)
    
    def expectedSelfGCProbability(self):
        probs = parallel_map(lambda transition: probToRate( self.probAdjacentPairGivenObs(*transition) ) / self.length(*transition), list(self.allSelfGCInitTransitions()))
        return sum(probs)
    
    def length(self, focus, siteTemplate, nextSiteTemplate, site_index, next_site_index):
        return (self.data_.siteAtIndex(next_site_index) - self.data_.siteAtIndex(site_index))
        
    def emParameterUpdate(self, updateR = False, updateG = True, updateE = False):
        if updateR:
            R = self.expectedCrossoverProbability()
        else:
            R = self.R
        if updateG:
            G = self.expectedGCInitProbability()
        else:
            G = self.G
        if updateE:
            E = self.expectedGCEndProbability()
        else:
            E = self.E
        (self.R, self.G, self.E) = (R, G, E)
        self.resetCaches()

    def params(self):
        return (self.R, self.G, self.E)
    
    def closenessToParams(self, params):
        return max([abs(np.log(x) - np.log(y))/min(abs(np.log(x)), abs(np.log(y))) \
                    if abs(np.log(x)) > 0 and abs(np.log(y)) > 0 else 0 \
                    for x, y in zip(self.params(), params)]) # max([abs(x-y) for x, y in zip(self.params(), params)]) # 
    
    def updateParams(self, newR = None, newG = None, newE = None):
        if newR is not None:
            self.R = newR
        if newG is not None:
            self.G = newG
        if newE is not None:
            self.E = newE
        self.resetCaches()

    def likelihoodOfDataGivenParams(self, numShuffles = 3, logLikelihood = False, shuffleSeed = None, noIGC = False):
        # allPseudoSamples = [(sample, gene) for sample in range(self.n_) for gene in range(Params.NUM_GENES)]
        allSamples = [sample for sample in range(self.n_)]
        allGenes = [gene for gene in range(Params.NUM_GENES)]
        t = 0
        rand = random.RandomState()
        if shuffleSeed is not None:
            rand.seed(shuffleSeed)
        for k in range(numShuffles):
            allPseudoSamples = []
            rand.shuffle(allSamples)
            for sample in allSamples:
                rand.shuffle(allGenes)
                for gene in allGenes:
                    allPseudoSamples.append((sample, gene))
            l = self.likelihoodOfDataGivenParamsHelper(allPseudoSamples, noIGC = noIGC)
            if logLikelihood:
                t += (-np.log(l))
            else:
                t += l
        t = t / numShuffles
        return t

    def likelihoodOfDataGivenParamsHelper(self, sampleOrder, noIGC = False):
        s = 0
        sites = list(self.data_.siteIterator())
        L = self.data_.numSites()
        # Generate first two pseudo-samples without full HMM
        firstPseudoSample = sampleOrder[0]
        secondPseudoSample = sampleOrder[1]
        s += L * np.log10(2) # Random generation of first
        m = self.mutationRate(1) / 2
        for site_index in self.data_.siteIterator():
            if self.data_.alleleAt(*firstPseudoSample, site_index) == self.data_.alleleAt(*secondPseudoSample, site_index):
                s += -np.log10((1-m))
            else:
                s += -np.log10(m)
        for k in range(2, len(sampleOrder)):
            focus = sampleOrder[k]
            pseudoSamples = sampleOrder[0 : k+1]
            self.resetCaches()
            self.forwardAlgorithm(focus, sites = sites, trueProb=True, pseudoSamples=pseudoSamples, noIGC = noIGC)
            # self.backwardAlgorithm(focus, sites = sites, trueProb=True, pseudoSamples=pseudoSamples)
            for siteIndex in sites:
                s += -np.log10(self.scalingCache_[focus][siteIndex]) # Note:in the context of torch tensors this seems to be non-differentiable or smth
        return s

    def internalInfo(self, focus, pseudoSamples = None):
        # derivedSites = self.data_.derivedSites(*focus)
        sites = list(self.data_.siteIterator())
        # assert len(derivedSites) > 0
        scoreHead = self.forwardAlgorithm(focus, sites = sites, trueProb=True)
        scoreTail = self.backwardAlgorithm(focus, sites = sites, trueProb=True)
        probs = {}
        for otherSeq in self.allFoci():
            if otherSeq != focus:
                probs[otherSeq] = {site_index:0 for site_index in self.data_.siteIterator()}

        # seq = self.sequenceFromTemplate(template)
        prev_derived_site = sites[0]
        prev_value = scoreHead[prev_derived_site] * scoreTail[prev_derived_site]
        for site_index in self.data_.siteIterator():
            if site_index not in sites:
                probs[seq][site_index] = prev_value
            else:
                value = scoreHead[site_index] * scoreTail[site_index]
                for seq in self.allFoci():
                    probs[seq][site_index] = np.dot(value, self.seqIndicatorVector(seq, focus, pseudoSamples))
                prev_derived_site = site_index
                prev_value = value

        # for template in self.templates(focus):
        #     seq = self.sequenceFromTemplate(template)
        #     prev_derived_site = sites[0]
        #     prev_value = scoreHead[(template, prev_derived_site)] * scoreTail[(template, prev_derived_site)]
        #     for site_index in self.data_.siteIterator():
        #         if site_index not in sites:
        #             probs[seq][site_index] += prev_value
        #         else:
        #             value = scoreHead[(template, site_index)] * scoreTail[(template, site_index)]
        #             probs[seq][site_index] += value
        #             prev_derived_site = site_index
        #             prev_value = value

        epsilon = 0.001
        # for site_index in sites:
        #     assert 1 - epsilon <= sum([probs[seq][site_index] for seq in self.allFoci() if seq != focus]) <= 1 + epsilon
        # for seq in self.allFoci():
        #     if seq != focus:
        #         for site_index in sites:
        #             v = probs[seq][site_index]
        #             if isinstance(v, mpf):
        #                 probs[seq][site_index] = float(simplify(v))
        return probs
    
    def copyingProbs(self):
        probs = {focus:self.internalInfo(focus) for focus in self.allFoci()}
        haplotypes = {focus:self.data_.haplotype(*focus) for focus in self.allFoci()}
        return (list(self.allFoci()), list(self.data_.siteIterator()), probs, haplotypes)
                
    def sequenceFromTemplate(self, template):
        _, samp, gene = template
        return (samp, gene)
    
    def seqIndicatorVector(self, seq, focus, pseudoSamples = None):
        return self.array([1 if seq == self.sequenceFromTemplate(template) else 0 for template in self.templates(focus, pseudoSamples)])