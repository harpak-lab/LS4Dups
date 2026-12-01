NUM_GENES = 2
from numpy.random import choice
from Simulation.Parameters import GENE_LENGTH, INTERGENE_LENGTH, TRACT_LENGTH
from math import ceil

class DataModule:
    def __init__(self, file = None, sites = None, data = None, n = None, left = None, right = None, scale = None, separation = None, betweenData = None):
        if sites == None:
            assert file != None
            self.sites_, self.data_, self.n_ = DataModule.read_data(file)
            self.left_ = None
            self.right_ = None
            self.scale_ = None
            self.sep_ = None
            self.betweenData_ = None
        else:
            assert file == None
            self.sites_ = sites
            self.data_ = data
            self.n_ = n
            self.left_ = left
            self.right_ = right
            self.scale_ = scale
            self.sep_ = separation
            if betweenData is not None:
                assert isinstance(betweenData, DataModule)
            self.betweenData_ = betweenData
    
    @staticmethod
    def read_dict(alleleDict: list[tuple]):

        leaves = list(range(len(alleleDict)))

        num_samples = len(leaves)
        num_seqs = len(alleleDict[leaves[0]])

        data = [[[int(character) for character in alleleDict[leaf][gene]] for gene in range(num_seqs)] for leaf in leaves]

        return data, num_samples

    def bound(self, bounds):
        left, right = bounds
        return DataModule(sites = self.sites_, data = self.data_, n = self.n_, left = left, right = right, scale = self.scale_, separation = self.sep_)
    
    def range(self):
        return self.left_, self.right_
    
    def central_window_bounds(self, window_length):
        site_indices = list(self.siteIterator())
        center_site_index = site_indices[len(site_indices) // 2]
        return self.boundBySite(self.siteAtIndex(center_site_index), window_length).range()
    
    def boundBySite(self, center, radius):
        left, right = self.firstSiteAfter(center - radius), self.lastSiteBefore(center + radius) + 1
        return DataModule(sites = self.sites_, data = self.data_, n = self.n_, left = left, right = right)
    
    def bound(self, left, right):
        return DataModule(sites = self.sites_, data = self.data_, n = self.n_, left = left, right = right, scale = self.scale_, separation=self.sep_)
    
    def boundByNumSites(self, num_sites):
        sites = self.siteList()
        if len(sites) <= num_sites:
            return self
        center = len(sites) // 2
        newSites = sites[center - num_sites//2 : center + num_sites//2]
        return DataModule(sites = newSites, data = self.data_, n = self.n_, separation=self.sep_, scale = self.scale_)
    
    def firstSiteAfter(self, value):
        return min(filter(lambda site: self.sites_[site] >= value, self.siteIterator()))

    def lastSiteBefore(self, value):
        return max(filter(lambda site: self.sites_[site] < value, self.siteIterator()))

    def siteList(self):
        return self.sites_
    
    def numSites(self):
        return len(self.siteList())

    def siteIterator(self):
        """
        Should really be called "site index iterator"
        """
        if self.left_ == None:
            return range(self.numSites(total=True))
        else:
            siteIndices = list(range(self.numSites(total=True)))
            siteIndices = list(filter(lambda i: self.left_ <= self.siteAtIndex(i) < self.right_, siteIndices))
            return siteIndices

    def siteAtIndex(self, siteIndex):
        if siteIndex == -1:
            site = 0
        elif siteIndex == len(self.sites_):
            site = 1
        else:
            site = self.sites_[siteIndex]
        return site

    def siteRangeTo01Interval(self, siteIndex1, siteIndex2):
        if siteIndex1 == -1:
            leftSite = 0
        else:
            leftSite = self.sites_[siteIndex1]
        if siteIndex2 == len(self.sites_):
            rightSite = self.scale_
        else:
            rightSite = self.sites_[siteIndex2]
        return leftSite / self.scale_, rightSite / self.scale_

    def sequence(self, sample, gene):
        return self.data_[sample][gene]
    
    def alleleAt(self, sample, gene, siteIndex):
        return self.data_[sample][gene][siteIndex]
    
    def derivedSites(self, sample, gene):
        return list(filter(lambda siteIndex: self.alleleAt(sample, gene, siteIndex) == 1, self.siteIterator()))
    
    def numSamples(self):
        return self.n_
    
    def numSites(self, total = False):
        return len(self.siteIterator()) if not total else len(self.sites_)
    
    def linkedSiteDistance(self):
        return self.sep_
    
    def length(self, index1, index2):
        assert index2 >= index1
        if index1 == -1:
            x = 0
        elif index1 == len(self.sites_):
            x = GENE_LENGTH
        else:
            x = self.sites_[index1]
        if index2 == -1:
            y = 0
        elif index2 == len(self.sites_):
            y = GENE_LENGTH
        else:
            y = self.sites_[index2]
        return y - x

    def totalLength(self):
        return self.scale_

    @staticmethod
    def read_data(file):
        with open(file) as f:
            lines = f.read().splitlines()
            f.close()

        siteLine = lines.pop(0)
        sites = siteLine.split(",")
        sites = [float(site.strip()) for site in sites]

        num_seqs = len(lines)
        num_samples = num_seqs // NUM_GENES

        data = [[[int(character) for character in lines[NUM_GENES * sample + gene]] for gene in range(NUM_GENES)] for sample in range(num_samples)]

        return sites, data, num_samples

    @staticmethod
    def read_SLiM_data(file, sample_size = None, filter = True, \
                       region1Bounds = (0, GENE_LENGTH/(2 * GENE_LENGTH + INTERGENE_LENGTH)), \
                       region2Bounds = ((GENE_LENGTH + INTERGENE_LENGTH)/(2 * GENE_LENGTH + INTERGENE_LENGTH),1), \
                       scale = 2 * GENE_LENGTH + INTERGENE_LENGTH, separation = GENE_LENGTH + INTERGENE_LENGTH):
        with open(file) as f:
            lines = f.read().splitlines()
            f.close()
        fileDescriptor = lines.pop(0)
        mutationHeader = lines.pop(0)
        numSites = int(mutationHeader.split()[1])
        positions = lines.pop(0).split()[1:]

        sites = []
        siteDict = {}
        betweenSites = []
        betweenSiteDict = {}
        REGION1_START, BETWEEN_REGION_START = region1Bounds
        REGION2_START, SEQUENCE_END = region2Bounds
        inRegion1 = lambda x: REGION1_START <= x < BETWEEN_REGION_START
        inBetweenRegion = lambda x: BETWEEN_REGION_START <= x < REGION2_START
        inRegion2 = lambda x: REGION2_START <= x
        region1ToSite = lambda x: (x * SEQUENCE_END - REGION1_START) / (BETWEEN_REGION_START - REGION1_START)
        betweenRegionToSite = lambda x: (x * SEQUENCE_END - BETWEEN_REGION_START) / (REGION2_START - BETWEEN_REGION_START)
        region2ToSite = lambda x: (x * SEQUENCE_END - REGION2_START) / (SEQUENCE_END - REGION2_START)
        for position, i in zip(positions, range(numSites)):
            position = float(position)
            if inRegion1(position):
                betweenSiteDict[i] = None
                newSite = region1ToSite(position)
                gene = 0
            elif inRegion2(position):
                betweenSiteDict[i] = None
                newSite = region2ToSite(position)
                gene = 1
            elif inBetweenRegion(position):
                siteDict[i] = None
                newSite = betweenRegionToSite(position)
                gene = None
            else:
                siteDict[i] = None
                betweenSiteDict[i] = None
                continue
            if not (0 <= newSite < 1):
                siteDict[i] = None
                betweenSiteDict[i] = None
                continue
            assert 0 <= newSite < 1
            newSite = round( newSite * scale ) / scale
            if gene is not None:
                if newSite not in sites:
                    sites.append(newSite)
                siteDict[i] = (newSite, gene)
            else:
                if newSite not in betweenSites:
                    betweenSites.append(newSite)
                betweenSiteDict[i] = newSite
        sites.sort()
        for positionIndex, content in siteDict.items():
            if content == None: continue
            (newSite, gene) = content
            siteIndex = sites.index(newSite)
            siteDict[positionIndex] = (siteIndex, gene)
        data = []

        betweenSites.sort()
        for positionIndex, site in betweenSiteDict.items():
            if site == None: continue
            siteIndex = betweenSites.index(site)
            betweenSiteDict[positionIndex] = siteIndex
        betweenData = []

        if sample_size != None and sample_size < len(lines):
            chromosome_indices = choice(len(lines), size = sample_size, replace = False)
            sample_lines = []
            for i in chromosome_indices:
                sample_lines.append(lines[i])
            lines = sample_lines
            
        line = lines.pop(0)
        while line != None and line != "":
            mutations = [[0] * len(sites), [0] * len(sites)]
            betweenMutations = [0] * len(sites)
            for i in range(len(line)):
                if siteDict[i] == None and betweenSiteDict[i] == None:
                    continue
                assert siteDict[i] == None or betweenSiteDict[i] == None
                if siteDict[i] != None:
                    if line[i] == '1':
                        (siteIndex, gene) = siteDict[i]
                        mutations[gene][siteIndex] = 1
                elif betweenSiteDict[i] != None:
                    if line[i] == '1':
                        betweenMutations[betweenSiteDict[i]] = 1
            data.append(mutations)
            betweenData.append(betweenMutations)
            line = lines.pop(0) if len(lines) > 0 else None
            
        if sample_size != None and sample_size < len(data):
            data = [data[i] for i in chromosome_indices]
            betweenData = [betweenData[i] for i in chromosome_indices]
        polymorphicSiteIndices = []
        for siteIndex in range(len(sites)):
            alleles = [chromosome[gene][siteIndex] for gene in [0,1] for chromosome in data]
            if (1 in alleles and 0 in alleles):
                if filter:
                    derivedCount = [sum([chromosome[gene][siteIndex] == 1 for chromosome in data]) for gene in [0,1]]
                    ancestralCount = [sum([chromosome[gene][siteIndex] == 0 for chromosome in data]) for gene in [0,1]]
                    if derivedCount == [0,1] or derivedCount == [1,0]:
                        continue
                    if derivedCount == [1,0] or derivedCount == [0,1]:
                        continue
                    if derivedCount == [len(data), len(data)]:
                        continue
                polymorphicSiteIndices.append(siteIndex)

        polymorphicBetweenSiteIndices = []
        for siteIndex in range(len(betweenSites)):
            alleles = [chromosome[siteIndex] for chromosome in betweenData]
            if (1 in alleles and 0 in alleles):
                if filter:
                    derivedCount = sum(alleles)
                    if derivedCount == 0 or derivedCount == len(alleles):
                        continue
                polymorphicBetweenSiteIndices.append(siteIndex)

        sites = [sites[siteIndex] for siteIndex in polymorphicSiteIndices]
        data = [[[chromosome[gene][siteIndex] for siteIndex in polymorphicSiteIndices] for gene in [0,1]] for chromosome in data]

        betweenSites = [betweenSites[siteIndex] for siteIndex in polymorphicBetweenSiteIndices]
        betweenData = [[[chromosome[siteIndex] for siteIndex in polymorphicBetweenSiteIndices] for gene in [0,1]] for chromosome in betweenData]

        betweenDM = DataModule(sites = betweenSites, data = betweenData, n = len(betweenData), scale = scale, separation = separation)

        return DataModule(sites = sites, data = data, n = len(data), scale = scale, separation = separation, betweenData=betweenDM)

    
    def leafPartition(self, siteIndex):
        ingroup = set()
        outgroup = set()
        for sample in range(self.n_):
            for gene in range(NUM_GENES):
                element = (sample, gene)
                if self.data_[sample][gene][siteIndex] == 1:
                    ingroup.add(element)
                else:
                    outgroup.add(element)
        return ingroup, outgroup

    def totalDerivedAlleleFrequency(self, siteIndex):
        return len([sample for sample in range(self.n_) for gene in range(NUM_GENES) if self.data_[sample][gene][siteIndex] == 1]) / (self.n_ * NUM_GENES)
    
    def totalAncestralAlleleFrequency(self, siteIndex):
        return len([sample for sample in range(self.n_) for gene in range(NUM_GENES) if self.data_[sample][gene][siteIndex] == 0]) / (self.n_ * NUM_GENES)
    
    def derivedAlleleFrequency(self, siteIndex, gene):
        return len([sample for sample in range(self.n_) if self.data_[sample][gene][siteIndex] == 1]) / (self.n_)
    
    def ancestralAlleleFrequency(self, siteIndex, gene):
        return len([sample for sample in range(self.n_) if self.data_[sample][gene][siteIndex] == 0]) / (self.n_)
    
    def alleleFrequency(self, siteIndex, gene = None):
        if gene != None:
            p = self.ancestralAlleleFrequency(siteIndex, gene)
        else:
            p = self.totalAncestralAlleleFrequency(siteIndex)
        return (p, 1-p)
    
    def fstOnSiteRange(self, siteRange, gene1 = 0, gene2 = 1):
        result = []
        pairwiseDifferencesWithin1 = 0
        pairwiseDifferencesWithin2 = 0
        between = 0
        for siteIndex in range(*siteRange):
            anc1, der1 = self.alleleFrequency(siteIndex, gene1)
            anc2, der2 = self.alleleFrequency(siteIndex, gene2)
            # anc, der = self.alleleFrequency(siteIndex)
            pairwiseDifferencesWithin1 += 2 * anc1 * der1
            pairwiseDifferencesWithin2 += 2 * anc2 * der2
            between += anc1 * der2 + anc2 * der1
        within = (pairwiseDifferencesWithin1 + pairwiseDifferencesWithin2) / 2
        if between == 0:
            return 0
        else:
            return (between - within) / between

    def window(self, index, windowLength):
        leftmost = self.siteAtIndex(index) - windowLength
        rightmost = self.siteAtIndex(index) + windowLength
        beyondLeft = [siteIndex for siteIndex in self.siteIterator() if self.siteAtIndex(siteIndex) >= leftmost]
        leftIndex = min(beyondLeft) if len(beyondLeft) > 0 else self.numSites()
        beyondRight = [siteIndex for siteIndex in self.siteIterator() if self.siteAtIndex(siteIndex) >= rightmost]
        rightIndex = min(beyondRight) if len(beyondRight) > 0 else self.numSites()
        return (leftIndex, rightIndex)

    def windows(self, numWindows, avgPolymorphicSitesPerWindow):
        if numWindows is None or avgPolymorphicSitesPerWindow is None:
            site_indices = self.siteIterator()
        else:
            windowLength = avgPolymorphicSitesPerWindow / self.numSites() * 1
            delta = self.numSites() / numWindows
            site_indices = range(ceil(delta / 2), self.numSites(), ceil(delta))
        for index in site_indices:
            yield self.window(index, windowLength)

    def siteIndexRangeToSiteRange(self, siteRange):
        left, right = siteRange
        return self.siteAtIndex(left), self.siteAtIndex(right)

    def fstOverWindows(self, numWindows = 100, avgPolymorphicSitesPerWindow = 50, gene1 = 0, gene2 = 1):
        return [(self.siteIndexRangeToSiteRange(window), self.fstOnSiteRange(window, gene1, gene2)) for window in self.windows(numWindows, avgPolymorphicSitesPerWindow)]

    def haplotype(self, sample, gene):
        return {siteIndex:self.data_[sample][gene][siteIndex] for siteIndex in self.siteIterator()}

    def betweenData(self):
        return self.betweenData_