import Inference.Data as Input
import LS4Dups as LS
from Parallelism import parallel_map
import numpy as np

from Simulation.Parameters import CROSSOVER_RATE, TOTAL_GC, TRACT_LENGTH

BIG_NUMBER = 1000

MAX_PROCESSES = 1
LEARNING_CLOSENESS_THRESHOLD = 0.01
MAX_UPDATES = 15

DEFAULT_R = CROSSOVER_RATE
DEFAULT_G = TOTAL_GC / TRACT_LENGTH
DEFAULT_E = 1 / TRACT_LENGTH
DEFAULT_PARAMS = (DEFAULT_R, DEFAULT_G, DEFAULT_E)


class InferenceModule:


    def __init__(self, data, params = None, ls = None, noGC = False):
        self.data_ = data
        self.params_ = params
        if noGC:
            r, g, e = self.params_
            self.params_ = (r, 0, e)
        self.ls_ = ls

    @staticmethod
    def fromFile(file, params = None):
        return InferenceModule(Input.DataModule(file), params = params)
    
    def bound(self, bounds):
        return InferenceModule(data=self.data_.bound(bounds), params = self.params_)
    
    def numSites(self):
        return self.data_.numSites()
    
    def numSamples(self):
        return self.data_.numSamples()
    
    def computeDistanceMatrix(self, site, debug_output_file=None, bounded_data = None):
        """
        Input:  data: sequence data, in the form of a 3d array.
        data[k][c][i] represents the kth sampled individual, the cth gene
        from that individual, and the ith position in that gene

        model: Either "Null", "Ind", or "Pair"
        Output: an estimated "distance matrix" between samples at each SNP
        """

        if self.params_ == None:
            if bounded_data != None:
                gim = InferenceModule(bounded_data)
            else:
                gim = self
            paramsOptionsList = gim.inferParams()
            g, e, r = paramsOptionsList[0]
            self.params_ = (r, g, e)

        if self.ls_ == None or bounded_data != None:
            self.ls_ = LS.LiStephensModel(self.data_ if bounded_data == None else bounded_data, params = self.params_)
        return self.ls_.distanceMatrix(site)
    
    def params(self):
        return self.params_

    def __inferCrossoverRateHelper(self, resolution, numLevels, rRateRange):
        return self.inferParams(inferG=False, inferE = False, inferR = True, gridResolution=resolution, numLevels=numLevels, rRateRange=rRateRange)

    def inferCrossoverRate(self, resolution = 11, numLevels = 5, rRateRange = (1e-12, 1e-2)):
        betweenData = self.data_.betweenData()
        crossoverGIM = InferenceModule(betweenData)
        return crossoverGIM.__inferCrossoverRateHelper(resolution, numLevels, rRateRange)


    def inferParams(self, inferG = True, inferE = True, inferR = True, \
                    gridResolution = 7, numLevels = 5, gRateRange=(1e-9, 1e-3), \
                    eRateRange=(1e-5, 1), rRateRange=(1e-12, 1e-5), likelihoodCurves = False, max_sites = None, windowRange = None):
        assert inferG or inferE or inferR
        params = {}
        curves = {}
        if max_sites != None:
            data = self.data_.boundByNumSites(max_sites)
        elif windowRange != None:
            data = self.data_.bound(*windowRange)
        else:
            data = self.data_
        print("Running inference on {x} sites...".format(x = data.numSites()))
        params, curves = self.inferParamsHelper1(data, \
                                                    inferG = inferG, inferE = inferE, inferR = inferR, \
                                                    gridResolution = gridResolution, numLevels = numLevels, \
                                                    gRateRange=gRateRange, eRateRange=eRateRange, rRateRange=rRateRange)
        if likelihoodCurves:
            return params, curves
        else:
            return params
    
    def nullTupleList():
        return [tuple([])]

    def combinedTuple(tuple1, tuple2):
        return tuple([x for x in tuple1] + [x for x in tuple2])

    def cartesianProduct(listOfTuples1, listOfTuples2):
        return [InferenceModule.combinedTuple(x1, x2) for x1 in listOfTuples1 for x2 in listOfTuples2]
    
    def rateList(minX, maxX, resolution, asTuples = True):
        x0 = np.log(minX)
        x1 = np.log(maxX)
        d = (x1 - x0) / (resolution-1)
        if asTuples:
            return [tuple([np.exp(x0 + i * d)]) for i in range(resolution)]
        else:
            return [np.exp(x0 + i * d) for i in range(resolution)]
        
    def rateMedian(minX, maxX):
        x0 = np.log(minX)
        x1 = np.log(maxX)
        return np.exp((x0 + x1) / 2)
    
    def zoomInOn(bestRates, gRates, eRates, rRates):
        k = 3
        # k = sum([gRates != None, eRates != None, rRates != None])
        assert k > 0
        queues = [[bestRate[j] for bestRate in bestRates] for j in range(k)]
        if gRates != None:
            gs = queues.pop(0)
            leftIndex = max(0, gRates.index(min(gs)) - 1)
            rightIndex = min(len(gRates)-1, gRates.index(max(gs))+1)
            gRateRange = (gRates[leftIndex], gRates[rightIndex])
        else:
            queues.pop(0)
            gRateRange = None
        if eRates != None:
            es = queues.pop(0)
            leftIndex = max(0, eRates.index(min(es)) - 1)
            rightIndex = min(len(eRates)-1, eRates.index(max(es)) + 1)
            eRateRange = (eRates[leftIndex], eRates[rightIndex])
        else:
            queues.pop(0)
            eRateRange = None
        if rRates != None:
            rs = queues.pop(0)
            leftIndex = max(0, rRates.index(min(rs)) - 1)
            rightIndex = min(len(rRates)-1, rRates.index(max(rs)) + 1)
            rRateRange = (rRates[leftIndex], rRates[rightIndex])
        else:
            rRateRange = None
        return gRateRange, eRateRange, rRateRange

    def inferParamsHelper1(self, data, inferG, inferE, inferR, gridResolution, numLevels, gRateRange, eRateRange, rRateRange): 
        scores = {}
        for i in range(numLevels):
            allRates = InferenceModule.nullTupleList()
            if inferG:
                gRates = InferenceModule.rateList(*gRateRange, gridResolution)
                allRates = InferenceModule.cartesianProduct(allRates, gRates)
                gRates = InferenceModule.rateList(*gRateRange, gridResolution, asTuples=False)
            else:
                gRates = None
                gVal = InferenceModule.rateMedian(*gRateRange)
                allRates = InferenceModule.cartesianProduct(allRates, [(gVal,)])
            if inferE:
                eRates = InferenceModule.rateList(*eRateRange, gridResolution)
                allRates = InferenceModule.cartesianProduct(allRates, eRates)
                eRates = InferenceModule.rateList(*eRateRange, gridResolution, asTuples=False)
            else:
                eRates = None
                eVal = InferenceModule.rateMedian(*eRateRange)
                allRates = InferenceModule.cartesianProduct(allRates, [(eVal,)])
            if inferR:
                rRates = InferenceModule.rateList(*rRateRange, gridResolution)
                allRates = InferenceModule.cartesianProduct(allRates, rRates)
                rRates = InferenceModule.rateList(*rRateRange, gridResolution, asTuples=False)
            else:
                rRates = None
                rVal = InferenceModule.rateMedian(*rRateRange)
                allRates = InferenceModule.cartesianProduct(allRates, [(rVal,)])
            bestRates = self.inferParamsHelper2(data, allRates, scores, noIGC = not (inferG or inferE))
            if i+1 < numLevels:
                gRateRange2, eRateRange2, rRateRange2 = InferenceModule.zoomInOn(bestRates, gRates, eRates, rRates)
                if inferG: gRateRange = gRateRange2
                if inferE: eRateRange = eRateRange2
                if inferR: rRateRange = rRateRange2
        return bestRates, scores

    def setParams(ls, paramVal):
        queue = list(paramVal)
        g = queue.pop(0)
        ls.updateParams(newG = g)
        e = queue.pop(0)
        ls.updateParams(newE = e)
        r = queue.pop(0)
        ls.updateParams(newR = r)

    def inferParamsHelper2(self, data, paramVals, existingScores, higherIsBetter = False, noIGC = False):
        assert len(paramVals) > 0
        def scoreParamVal(paramVal):
            if paramVal in existingScores:
                return existingScores[paramVal]
            ls = LS.LiStephensModel(data, params = paramVal)
            return ls.likelihoodOfDataGivenParams(numShuffles=1, logLikelihood=False, shuffleSeed=1, noIGC = noIGC)
        paramVals = list(filter(lambda x: x[0]/x[1] <= 5, paramVals))
        scores = parallel_map(scoreParamVal, paramVals, n=1)
        scores = [score for score in scores if score >= 0]
        bestScore = -np.inf if higherIsBetter else np.inf
        bestPoints = []
        for paramVal, score in zip(paramVals, scores):
            if (higherIsBetter and score > bestScore) or ((not higherIsBetter) and score < bestScore):
                bestScore = score
                bestPoints = [paramVal]
            elif score == bestScore:
                bestPoints.append(paramVal)
            existingScores[paramVal] = score
        assert len(bestPoints) > 0
        return bestPoints
            
    
    def likelihoodCurves(self, numTrials = 20, verbose = False, inferG = True, inferR = False, avgLogs = False):
        likelihood = {}
        minRate = 1e-10
        maxRate = 0.5 * 1e6
        numRates = 10
        x0 = np.log(minRate)
        x1 = np.log(maxRate)
        d = (x1 - x0) / (numRates-1)
        rates = [np.exp(x0 + i * d) for i in range(numRates)]
        def avgLikelihood(rate):
            if inferG:
                g = rate
                ls = LS.LiStephensModel(self.data_, params = self.params_)
                ls.updateParams(newG = g)
            elif inferR:
                r = rate
                ls = LS.LiStephensModel(self.data_, params = self.params_)
                ls.updateParams(newR = r, newG = 0)
            likelihoodList = []
            k = numTrials
            for _ in range(k):
                l = ls.likelihoodOfDataGivenParams(numShuffles=1, logLikelihood = avgLogs, shuffleSeed = 1)
                if verbose:
                    if inferG:
                        print("Conversion rate:")
                    elif inferR:
                        print("Crossover rate:")
                    print(rate)
                    print("Likelihood:")
                    print(l)
                likelihoodList.append(l)
            v = sum(likelihoodList) / len(likelihoodList)
            if avgLogs:
                return v
            else:
                return -np.log(v)
        avgLikelihoods = parallel_map(avgLikelihood, rates, n=1)
        for rate, l in zip(rates, avgLikelihoods):
            if l != None:
                likelihood[rate] = l
        return likelihood

    
    def joinTrees(self, trees):
        pass

    def mcmc(self):
        pass

    def copyingProbs(self):
        if self.ls_ == None:
            self.ls_ = LS.LiStephensModel(self.data_, params = self.params_)
        return self.ls_.copyingProbs()

def parsimonyScore(tree, crossoverWeight = 1, gcWeight = 1):
    score = 0
    for node in tree.nodes():
        if len(tree.parents(node)) > 1:
            score += crossoverWeight
    for gc in tree.gcs():
        score += gcWeight
    return score