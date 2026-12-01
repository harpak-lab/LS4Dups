from math import comb as binomCoeff, ceil, floor
from numpy import log, exp, log10
import numpy.random as random
from scipy.stats import geom, expon, uniform, poisson

from Simulation.Parameters import *
from DupArg import GraphGenerator, TreePlusGenerator

from slimwrap import SLiMModel

from Inference.Parallelism import parallel_map
from Inference.CoalescentModel import CoalescentModel
from LocalDirectory import LOCAL
from os.path import join, exists

from subprocess import CalledProcessError

def modelParams(outputFile,
                POP_SIZE = int(EFFECTIVE_POP_SIZE),
                MUT_RATE = MUTATION_RATE,
                CROSS_RATE = CROSSOVER_RATE,
                GC_TOTAL_RATE = TOTAL_GC,
                EXP_TRACT_LENGTH = TRACT_LENGTH,
                DUP_SEG_LENGTH = int(GENE_LENGTH),
                BETWEEN_SEG_LENGTH = int(INTERGENE_LENGTH),
                HOTSPOT_S = SELECTION_COEFF,
                TRIAL = 0,
                GENERATIONS = None,
                includeTrial = True):
    cm = CoalescentModel(r = (2 * POP_SIZE * CROSS_RATE), c = (2 * POP_SIZE * GC_TOTAL_RATE))
    expectedCoalescenceTime = cm.approximateExpectedTime(2 * POP_SIZE) * (2 * POP_SIZE)
    if includeTrial:
        return {"POP_SIZE" : POP_SIZE,
                "MUT_RATE" : MUT_RATE,
                "CROSS_RATE" : CROSS_RATE,
                "GC_TOTAL_RATE" : GC_TOTAL_RATE,
                "EXP_TRACT_LENGTH": EXP_TRACT_LENGTH,
                "DUP_SEG_LENGTH": DUP_SEG_LENGTH,
                "BETWEEN_SEG_LENGTH" : BETWEEN_SEG_LENGTH,
                "OUTPUT_FILE" : outputFile,
                "HOTSPOT_S" : HOTSPOT_S,
                "GENERATIONS" : ceil(2 * expectedCoalescenceTime) if GENERATIONS == None else GENERATIONS,
                "TRIAL" : TRIAL}
    else:
        return {"POP_SIZE" : POP_SIZE,
                "MUT_RATE" : MUT_RATE,
                "CROSS_RATE" : CROSS_RATE,
                "GC_TOTAL_RATE" : GC_TOTAL_RATE,
                "EXP_TRACT_LENGTH": EXP_TRACT_LENGTH,
                "DUP_SEG_LENGTH": DUP_SEG_LENGTH,
                "BETWEEN_SEG_LENGTH" : BETWEEN_SEG_LENGTH,
                "OUTPUT_FILE" : outputFile,
                "HOTSPOT_S" : HOTSPOT_S,
                "GENERATIONS" : ceil(2 * expectedCoalescenceTime) if GENERATIONS == None else GENERATIONS}

def generateDataFiles(paramSettings, slimFile = join(LOCAL, "Simulation/Simulation.slim"), identifier = "Results", fixed_g = None, gens = None, skip_generation = False, trials = 1):
    outputFileTemplate = join(LOCAL, "Data/%s"%identifier + "%s.txt")
    model = SLiMModel(model_source=slimFile)
    paramsList = []
    fileList = []
    paramsToRun = []
    for params in paramSettings:
        if fixed_g != None and params['GC_TOTAL_RATE'] / params['EXP_TRACT_LENGTH'] != fixed_g:
            continue
        if params['GC_TOTAL_RATE'] >= 1:
            continue
        for i in range(trials):
            if trials > 1:
                params['TRIAL'] = i
            file = outputFileTemplate % paramsToString(params)
            formattedParams = modelParams(file, **params, includeTrial=(trials > 1))
            if not exists(file) and not skip_generation:
                paramsToRun.append(formattedParams)
            fileList.append(file)
            paramsList.append(formattedParams)
    def runIt(params):
        try:
            model.run(constants=params)
        except CalledProcessError:
            print(" ")
            print("Here was the parameter setting that led to a failure:")
            print(params)
            print(" ")
    parallel_map(runIt, paramsToRun)
    return fileList, paramsList


def tensorProduct(key, range, ranges):
    dicts = rangesToDicts(ranges)
    newDicts = []
    for value in range:
        for aParticularDict in dicts:
            newDict = aParticularDict.copy()
            newDict[key] = value
            newDicts.append(newDict)
    return newDicts

def rangesToDicts(ranges):
    if len(ranges) == 0:
        return [{}]
    else:
        firstKey, firstRange = list(ranges.items())[0]
        del ranges[firstKey]
        prod = tensorProduct(firstKey, firstRange, ranges)
        ranges[firstKey] = firstRange
        return prod
        


def smallNumToString(x):
    if (x == 0):
        return 0
    else:
        logVal = round(log10(x), ndigits=3)
        if logVal == int(logVal):
            return "10^%i" % logVal
        else:
            return "10^%.2f" % logVal
    
def paramsToString(params):
    s = ""
    for name, value in params.items():
        s += "_%s=%s" % (name, smallNumToString(value))
    return s

def forwardSimulate(numGenerations = (4 * EFFECTIVE_POP_SIZE) * 2):
    hotspotSites = [i/(NUM_HOTSPOTS+1) for i in range(1, NUM_HOTSPOTS+1)]
    hotspotSites.sort()
    population = [(None, STARTING_ALLELE)] * 2 * EFFECTIVE_POP_SIZE
    populations = [population]
    for t in range(numGenerations-1, -1, -1):
        newPopulation = [sampleParentInfo(t, populations[0], hotspotSites) for _ in range(2 * EFFECTIVE_POP_SIZE)]
        populations.insert(0, newPopulation)
    currentPopulation = populations[0]
    currentIndices = random.choice(2 * EFFECTIVE_POP_SIZE, size = SAMPLE_SIZE, replace=False)
    gen = GraphGenerator()
    currentHandles = gen.leaves(numLeaves = SAMPLE_SIZE)
    current = [(index, handle) for index, handle in zip(currentIndices, currentHandles)]
    for t in range(0, numGenerations):
        next = []
        childrenOfIndex = {}
        for index, handle in current:
            (parent, rec, conv, mut), _ = currentPopulation[index]
            for (t, site, gene) in mut:
                handle = gen.mutate(handle, site, gene, t)
            if conv is not None:
                (t, left, right, source, dest) = conv
                handle = gen.geneConvert(handle, left, right, source, dest, t)
            if rec is not None:
                (t, breakSite, breakGene, leftParent, rightParent) = rec
                leftHandle, rightHandle = gen.crossover(handle, breakSite, breakGene, t)
                if leftHandle != None and rightHandle != None:
                    parents = [(leftParent, leftHandle), (rightParent, rightHandle)]
                elif leftHandle == None:
                    parents = [(rightParent, rightHandle)]
                elif rightHandle == None:
                    parents = [(leftParent, leftHandle)]
            else:
                parents = [(parent, handle)]
            for parent, handle in parents:
                if parent in childrenOfIndex.keys():
                    for otherHandle in childrenOfIndex[parent]:
                        if otherHandle == handle:
                            print("Corphish is right now in your refrigerator placing cyanide in your milk jug")
                        assert otherHandle != handle
                    childrenOfIndex[parent].append( handle )
                else:
                    childrenOfIndex[parent] = [handle]
                    
            assert gen.checkCrossoverNodes()
        for parent in childrenOfIndex.keys():
            childHandles = childrenOfIndex[parent]
            if len(childHandles) > 1:
                if len(childHandles) > 2:
                    print("Polytomy! {}".format(len(childHandles)))
                newHandle = gen.coalesce(childHandles, time = t+1)
            else:
                newHandle = childHandles[0]
            next.append((parent, newHandle))

            assert gen.checkCrossoverNodes()
        current = next
        if len(current) <= 1:
            totalLineages = sum([gen.handleSiteMap(handle).aggregateNumLineages() for index, handle in current])
            if totalLineages <= 1:
                t += 1
                break
        currentPopulation = populations[t+1]
    assert gen.checkCrossoverNodes()
    for _, handle in current:
        gen.root(handle, time = t)
        x = gen.checkCrossoverNodes()
        assert x
    assert gen.checkCrossoverNodes()
    return gen.toGraph(), hotspotSites
    
def sampleParentInfo(t, population, hotspotSites):
    CROSSOVER_RATE = crossoverProb()
    CONVERSION_RATE = geneConversionProb()
    assert 0 <= CROSSOVER_RATE <= 1
    assert 0 <= CONVERSION_RATE <= 1
    fitnessList = fitnesses(population)
    total = sum(fitnessList)
    normalizedFitnesses = [fitness / total for fitness in fitnessList]
    if random.rand() < CROSSOVER_RATE:
        parent = None
        leftParent, rightParent = random.choice(2 * EFFECTIVE_POP_SIZE, size = 2, replace=False, p = normalizedFitnesses)
        breakpoint = sampleRecombinationSite()
        breakSite, breakGene = breakpoint
        alleles = []
        for i in range(NUM_HOTSPOTS):
            allele = tuple([population[leftParent if (j, hotspotSites[i]) < (breakGene, breakSite) else rightParent][1][i][j] for j in range(2)])
            alleles.append(allele)
        assert breakpoint != -1
        rec = (t, *breakpoint, leftParent, rightParent)
    else:
        parent = random.choice(2 * EFFECTIVE_POP_SIZE, p = normalizedFitnesses)
        alleles = population[parent][1]
        rec = None
    if random.rand() < CONVERSION_RATE:
        convInfo = sampleGeneConversionTract()
        start, end, source, dest = convInfo
        for i in range(NUM_HOTSPOTS):
            if start <= hotspotSites[i] < end:
                alleles[i] = (alleles[i][source], alleles[i][source])
        assert convInfo != -1
        conv = (t, *convInfo)
    else:
        conv = None
    mut = sampleMutations(t)
    for _, site, gene in mut:
        if site in hotspotSites:
            i = hotspotSites.index(site)
            alleles[i] = tuple([1 - alleles[i] if gene == j else alleles[i] for j in range(2)])
    return ((parent, rec, conv, mut), alleles)

def fitnesses(population):
    return [fitness(allele) for _, allele in population]

def fitness(allele):
    w = 1
    for i in range(NUM_HOTSPOTS):
        for j in range(2):
            w *= (1-SELECTION_COEFF) if allele[i][j] != STARTING_ALLELE[i][j] else 1
    return w

def rateToProb(rate):
    return 1 - exp(-rate)

def crossoverProb():
    return rateToProb(crossoverRate())

def geneConversionProb():
    return rateToProb(geneConversionRate())

def crossoverRate():
    """
    Note this is per generation, not in coalescent units
    """

    return CROSSOVER_RATE * GENE_LENGTH * NUM_GENES + sum(INTERGENE_CROSS_RATE)

def geneConversionRate():
    """
    Note this is per generation, not in coalescent units
    """

    return (TOTAL_GC / TRACT_LENGTH) * GENE_LENGTH * NUM_GENES

def mutationRate():
    """
    Note this is per generation, not in coalescent units
    """

    return MUTATION_RATE * GENE_LENGTH * NUM_GENES

#
# Sampling sites for events:
#

def sampleMutations(time):
    num_mutations = poisson.rvs(mutationRate())
    sites = uniform.rvs(scale = NUM_GENES, size= num_mutations)
    sites = [ (time, site - floor(site), floor(site)) for site in sites]
    return sites

def sampleRecombinationSite(siteMap = None):

    totalLength = GENE_LENGTH * NUM_GENES + sum(INTERGENE_CROSS_RATE) / CROSSOVER_RATE
    point = uniform.rvs(scale = totalLength)
    site = 1
    gene = 0
    for i in range(NUM_GENES):
        if point < GENE_LENGTH:
            site = point / GENE_LENGTH
            gene = i
            break
        point -= GENE_LENGTH
        if point < INTERGENE_CROSS_RATE[i] / CROSSOVER_RATE:
            site = 0
            gene = i+1
            break
        point -= INTERGENE_CROSS_RATE[i] / CROSSOVER_RATE
    if siteMap is None or siteMap.splitBy(site, gene):
        return (site, gene)
    else:
        return -1

def sampleGeneConversionTract(siteMap = None):

    sourceGene, destGene = random.choice(NUM_GENES, size = 2, replace = False)
    start = uniform.rvs(scale = GENE_LENGTH)
    length = ceil( expon.rvs(scale = TRACT_LENGTH) )
    end = min(start + length, GENE_LENGTH)
    (start, end) = (start / GENE_LENGTH, end / GENE_LENGTH)

    # Now must ensure that it is contained in siteMap
    # (or otherwise allow for no change and compute
    # rate accordingly)
    if siteMap is None or siteMap.affectedByGeneConversion(start, end, sourceGene, destGene):
        return start, end, sourceGene, destGene
    else:
        return -1


def simulateTree(sampleSize, r, c, seed = None):
    if seed != None:
        random.seed(seed)
    gen = TreePlusGenerator()
    gen.leaves(numLeaves = sampleSize)
    currentTime = 0
    def totalPseudoLineages():
        return sum([gen.handleColor(handle).active_indices() for handle in gen.handles()])
    def totalLineageCouplings():
        return sum([binomCoeff(gen.handleColor(handle).active_indices(), 2) for handle in gen.handles()])
    
    def totalLineages():
        return len(gen.handles())
    while totalPseudoLineages() > 1:
        coalescenceRate = binomCoeff(totalLineages(), 2)
        crossoverRate = r * totalLineageCouplings()
        conversionRate = c * totalPseudoLineages()
        totalRate = coalescenceRate + crossoverRate + conversionRate
        currentTime += expon.rvs(scale = 1 / totalRate)
        value = random.rand() * totalRate
        if 0 <= value < coalescenceRate:
            # coalescence
            handleList = list(gen.handles())
            i1, i2 = random.choice(range(len(handleList)), size = 2, replace = False)
            handle1, handle2 = (handleList[i1], handleList[i2])
            gen.coalesce([handle1, handle2], time = currentTime)
        elif 0 <= value - coalescenceRate < crossoverRate:
            # crossover
            handleList = [handle for handle in gen.handles() if gen.handleColor(handle).active_indices() == 2]
            i = random.choice(range(len(handleList)))
            handle = handleList[i]
            gen.crossover(handle, time = currentTime)
        else:
            # conversion
            mrList = [(handle, color) for handle in gen.handles() for color in gen.handleColor(handle).monochrome_components()]
            i = random.choice(range(len(mrList)))
            handle, color = mrList[i]
            assert color.active_index() in [0,1]
            if color.active_index() == 0:
                source = 1
                dest = 0
            else:
                source = 0
                dest = 1
            gen.geneConvert(handle, source = source, dest = dest, time = currentTime)
    return gen.toTreePlus()

def treeDepthSample(sampleSize, r, c, trials):
    return [simulateTree(sampleSize, r, c).depth() for _ in range(trials)]

def treeBranchLengthSample(sampleSize, r, c, trials):
    return [simulateTree(sampleSize, r, c).totalBranchLength() for _ in range(trials)]

from DupArg import TreePlus
from numpy import mean
def treeParalogPreferenceSample(sampleSize, r, c, trials):
    assert sampleSize > 1
    def meanParalogPreference(tree: TreePlus):
        included = [0, 0, 0] # plus one every time a (paralog / same color / opposite color) is one of the sequences to coalesce first with the focus
        leaves = [(leaf_index, gene_index) for leaf_index in range(tree.numLeaves()) for gene_index in range(NUM_GENES)]
        avgMinCoalTime = 0
        for i1 in range(len(leaves)):
            leaf1 = leaves[i1] # leaf1 is the focus
            coalTimes = [tree.mrcaTime(*leaf1, *(leaves[i2])) if i2 != i1 else None for i2 in range(len(leaves))]
            minCoalTime = min([t for t in coalTimes if t != None])
            avgMinCoalTime += minCoalTime / len(leaves)
            winningLeafIndices = [i2 for i2 in range(len(leaves)) if coalTimes[i2] != None and coalTimes[i2] <= minCoalTime]
            for i2 in winningLeafIndices:
                leaf2 = leaves[i2]
                if leaf1[0] == leaf2[0]: # paralog -- same leaf, different color
                    template = 0
                    t = tree.mrcaTime(*leaf1, *leaf2)
                elif leaf1[1] == leaf2[1]: # same color
                    template = 1
                else: # opposite color
                    template = 2
                included[template] += 1 if template == 0 else 1 / (len(leaves) - 1)
        avgNumPartners = sum(included)
        return [v/avgNumPartners for v in included] + [avgMinCoalTime]
    results = [[], [], [], []]
    for _ in range(trials):
        tree = simulateTree(sampleSize, r, c)
        paralogRate, sameRate, oppRate, time = meanParalogPreference(tree)
        results[0].append(paralogRate)
        results[1].append(sameRate)
        results[2].append(oppRate)
        results[3].append(time)
    return results

def treeFirstCoalTimeSample(sampleSize, r, c, trials):
    def meanFirstCoalTime(tree: TreePlus):
        times = [[], [], []]
        leaves = [(leaf_index, gene_index) for leaf_index in range(tree.numLeaves()) for gene_index in range(NUM_GENES)]
        for i1 in range(len(leaves)):
            leaf1 = leaves[i1]
            newTimes = [[], [], []]
            for i2 in range(len(leaves)):
                if i2 == i1:
                    continue
                leaf2 = leaves[i2]
                time = tree.mrcaTime(*leaf1, *leaf2)
                if leaf1[0] == leaf2[0]:
                    template = 0
                elif leaf1[1] == leaf2[1]:
                    template = 1
                else:
                    template = 2
                newTimes[template].append(time)
            minCoalTime = min(newTimes[0]+newTimes[1]+newTimes[2])
            times[0] += [t for t in newTimes[0] if t <= minCoalTime]
            times[1] += [t for t in newTimes[1] if t <= minCoalTime]
            times[2] += [t for t in newTimes[2] if t <= minCoalTime]
        return tuple([mean(times[template]) if len(times[template]) > 0 else None for template in range(len(times))])
    results = [[], [], []]
    for _ in range(trials):
        tree = simulateTree(sampleSize, r, c)
        newParalogTime, newSameColorTime, newOppColorTime = meanFirstCoalTime(tree)
        if sampleSize == 1:
            if newParalogTime != tree.depth():
               newParalogTime, newSameColorTime, newOppColorTime = meanFirstCoalTime(tree)
        if newParalogTime != None:
            results[0].append(newParalogTime)
        if newSameColorTime != None:
            results[1].append(newSameColorTime)
        if newOppColorTime != None:
            results[2].append(newOppColorTime)
    return results

