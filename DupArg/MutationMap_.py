import DupArg.Parameters_ as Params
import DupArg.SiteMap_ as S
import DupArg.Color_ as C

from numpy.random import choice

TEST = True

class MutationMap:

    #
    # Constructor
    #

    def __init__(self, mutations = [], singleSite = None):
        if mutations == [] and singleSite is not None:
            self.muts_ = set([singleSite])
        else:
            self.muts_ = set(mutations)

    #
    # Accessor
    #

    def mutations(self, siteMin, siteMax):
        mutList = list(self.muts_)
        mutList.sort()
        return list(filter(lambda mut: siteMin <= mut[0] < siteMax, mutList))
    
    def siteSet(self):
        return set(map(lambda x: x[0], self.muts_))
    
    def allele(self, mutDict):
        result = [["0"] * len(mutDict) for _ in range(Params.NUM_GENES)]
        for (site, gene) in self.muts_:
            result[gene][mutDict[site]] = "1"
        return tuple(["".join(result[gene]) for gene in range(Params.NUM_GENES)])
    
    def __len__(self):
        return len(self.muts_)
    
    def hasMutation(self, site, gene):
        return (site, gene) in self.muts_
    
    #
    # Mutator (no pun intended)
    #

    def mutate(self, site, gene):
        """
        If mutation already exists, will treat as a "back mutation" and remove
        """
        if (site, gene) in self.muts_:
            self.muts_.remove((site, gene))
        else:
            self.muts_.add((site, gene))

    def addMutations(self, mutList):
        for site, gene in mutList:
            self.mutate(site, gene)

    def filter(self, siteMap, newObj = True):
        newMuts = set(filter(lambda x: siteMap.contains(*x), self.muts_))
        if newObj:
            return MutationMap(newMuts)
        else:
            self.muts_ = newMuts
    
    def restrictToSiteSubset(self, siteMin, siteMax):
        return self.filter(S.SiteMap.colorOverRange(C.Color.all(), siteMin, siteMax))

    def geneConvert(self, tractStart, tractEnd, sourceGene, destGene, newObj = True):
        """
        In contrast to DupArgSiteMap.geneConvert, this is intended be
        applied in the FORWARD direction, so self is the mutation map
        ABOVE gene conversion and return is the mutation map BELOW
        """
        newMuts = self.muts_.copy()
        for site, gene in self.muts_:
            if gene == sourceGene and tractStart <= site < tractEnd:
                newMuts.add((site, destGene))
            elif gene == destGene and tractStart <= site < tractEnd and (site, sourceGene) not in self.muts_:
                newMuts.remove((site, gene))
        if newObj:
            return MutationMap(newMuts)
        else:
            self.muts_ = newMuts
    
    def split(self, k, p):
        """
        k is the number of categories,
        p is a list-like giving the probability of each category
        """
        mutLists = [[] for _ in range(k)]
        for mut in self.muts_:
            index = choice(k, p=p)
            mutLists[index].append(mut)
        return [MutationMap(mutations=mutLists[i]) for i in range(k)]

    #
    # Arithmetic
    #
    
    def __add__(self, other):
        assert isinstance(other, MutationMap), "Unsupported operands for operation __add__: %s and %s" % (str(type(self)), str(type(other)))
        newMuts = self.muts_.symmetric_difference(other.muts_)
        return MutationMap(newMuts)
    
    def __eq__(self, other):
        if other == None:
            return False
        assert isinstance(other, MutationMap), "Unsupported operands for operation __eq__: %s and %s" % (str(type(self)), str(type(other)))
        return self.muts_ == other.muts_
    
    def __neq__(self, other):
        return not self.__eq__(other)
    
    @staticmethod
    def sum(mutMapList):
        total = MutationMap()
        for mutMap in mutMapList:
            total = total + mutMap
        return total
    
def test():
    mutations = [(0, 0), (0.2, 1), (0.4, 0), (0.4, 1), (0.6, 1), (0.8, 0)]
    map = MutationMap(mutations)
    assert map == MutationMap.sum([MutationMap(singleSite=(g,s)) for g,s in mutations])
    assert map.siteSet() == set([0,0.2,0.4,0.6,0.8])
    mutDict = {0 : 0, 0.2 : 1, 0.4 : 2, 0.6 : 3, 0.8 : 4}
    assert map.allele(mutDict) == ("10101", "01110")
    map.mutate(0.5, 0)
    mutDict = {0 : 0, 0.2 : 1, 0.4 : 2, 0.5 : 3, 0.6 : 4, 0.8 : 5}
    assert map.allele(mutDict) == ("101101", "011010")
    map.mutate(0.2, 1)
    assert map.allele(mutDict) == ("101101", "001010")
    map.mutate(0.2, 0)
    assert map.allele(mutDict) == ("111101", "001010")
    map.geneConvert(0.2, 0.6, 0, 1)
    assert map.allele(mutDict) == ("111101", "011110")
    R = C.Color.monochrome(0)
    B = C.Color.monochrome(1)
    W = C.Color.none()
    P = C.Color.all()
    sites = S.SiteMap([(0, R), (0.3, B), (0.5, P), (0.7, W)])
    map.filter(sites)
    assert map.allele(mutDict) == ("110100", "001110")




if __name__ == "__main__":
    if TEST:
        test()