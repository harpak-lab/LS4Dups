import DupArg.Color_ as C
import DupArg.MutationMap_ as M
import DupArg.SiteMap_ as S
import DupArg.Parameters_ as P

from numpy import random

NODE_T = 0
NODE_L = 1
NODE_BP = 2

EDGE_P = 0
EDGE_C = 1
EDGE_I = 2

GC_L = 0
GC_R = 1
GC_T = 2
GC_E = 3
GC_S = 4
GC_D = 5

M_E = 0
M_S = 1
M_D = 2
M_T = 3

#######
# Question: I see gene conversion objects and mutation objects. But how do crossovers work?
#
# Great question!
# 
# The "breakpoint" is the third entry of the node object, containing a (possibly empty) tuple of (site, gene) pairs.
# Each breakpoint will "toggle" the direction of the path between the left and right parent edges.
# The third entry of the edge object, the "index", indicates
# which edge is the "left" and which is the "right" path.
#######

class Graph:
    
    def checkCrossoverNodes(self):
        for node in range(len(self.nodes_)):
            bps = self.nodes_[node][2]
            parents = self.parents(node)
            if len(parents) == 0:
                indices = []
            else:
                indices = list(set([0]+[index for _, _, index in bps]))
                indices.sort()
            if indices != list(range(len(indices))):
                assert False
            found = [False] * len(indices)
            for edge in parents:
                found[self.edges_[edge][2]] = True
            if not all(found):
                assert False
        return True
            

    def __init__(self, nodeTable, edgeTable, gcTable, mutTable, siteList = None, alleleDict = None): #, siteMin = 0, siteMax = 1):
        self.nodes_ = nodeTable
        self.edges_ = edgeTable
        self.gcs_ = gcTable
        self.muts_ = mutTable
        self.leaves_ = self.leaves()
        self.siteList_ = siteList
        self.alleleDict_ = alleleDict
        self.derivedVectorCache_ = {}

        # self.siteMin_ = siteMin
        # self.siteMax_ = siteMax

        self.initSiteMapCaches()
        
        
    def initSiteMapCaches(self):
        self.nodeBottomSiteMaps = [None for _ in self.nodes_]
        self.nodeTopSiteMaps = [None for _ in self.nodes_]
        self.edgeBottomSiteMaps = [None for _ in self.edges_]
        self.edgeTopSiteMaps = [None for _ in self.edges_]

    
    def refreshSequenceData(self):
        self.__computeSequences(reuseSiteList=False)

    def __computeSequences(self, reuseSiteList = True):
        self.alleleDict_, self.siteList_ = self.__sequences__(siteList = self.siteList_ if reuseSiteList else None)

    @staticmethod
    def fromSim():
        from Simulation import forwardSimulate
        return forwardSimulate()
    
    def copyArg(self):
        return Graph(self.nodes_.copy(), self.edges_.copy(), self.gcs_.copy(), self.muts_.copy()) #, self.siteList_.copy()) #, siteMin = self.siteMin_, siteMax = self.siteMax_)

    def newNode(self, time: float = 0, isLeaf: int = 0, breakpoint = tuple([])):
        self.nodes_.append((time, isLeaf, breakpoint))
        return len(self.nodes_) - 1
    
    def newEdge(self, parent: int, child: int, index: int):
        if index in [self.edgeIndex(edge) for edge in self.parents(child)]:
            print("Corphish just picked up a glock and is walking over to you menacingly. With menace")
        self.edges_.append((parent, child, index))
        return len(self.edges_) - 1
    
    def newGc(self, minSite: float, maxSite: float, time: float, edge: int, source: int, dest: int):
        self.gcs_.append((minSite, maxSite, time, edge, source, dest))
        return len(self.gcs_) - 1
    
    def addMutation(self, edge, site_index, gene_index, time):
        self.muts_.append((edge, site_index, gene_index, time))

    def replaceEdge(self, edgeID, parent = None, child = None, index = None):
        if parent == None:
            parent = self.parentNode(edgeID)
        if child == None:
            child = self.childNode(edgeID)
        if index == None:
            index = self.edgeIndex(edgeID)
        if self.nodeTime(parent) <= self.nodeTime(child):
            print("Corphish wants a word with you. Make out your will first")
        self.edges_[edgeID] = (parent, child, index)

    def editNodeTime(self, node, newTime):
        (time, isLeaf, bp) = self.nodes_[node]
        self.nodes_[node] = (newTime, isLeaf, bp)
        for edge in self.children(node):
            self.readjustEventTimes(edge)
        for edge in self.parents(node):
            self.readjustEventTimes(edge)
            
    def editNodeBreakpoint(self, node, newBp):
        (time, isLeaf, bp) = self.nodes_[node]
        self.nodes_[node] = (time, isLeaf, newBp)

    def editGcTime(self, gc, newTime):
        (l, r, time, e, s, d) = self.gcs_[gc]
        self.gcs_[gc] = (l, r, newTime, e, s, d)

    def editMutTime(self, mut, newTime):
        (e, s, d, time) = self.muts_[mut]
        self.muts_[mut] = (e, s, d, newTime)

    def readjustEventTimes(self, edge):
        events = list(self.edgeGcAndMut(edge))
        if len(events) == 0:
            return
        times = list(set(map(lambda pair: self.gcTime(pair[1]) \
                                      if pair[0] == self.IS_GC \
                                      else self.mutTime(pair[1]), \
                                      events)))
        if len(times) == 1:
            newTime = (self.nodeTime(self.childNode(edge)) + self.nodeTime(self.parentNode(edge))) / 2
            for which, event in events:
                if which == self.IS_GC:
                    self.editGcTime(event, newTime)
                elif which == self.IS_MUT:
                    self.editMutTime(event, newTime)
        else:
            FRACTION_OF_EDGE_UNUSED = 1/6
            range = (min(times), max(times))
            l = self.length(edge)
            stretch = (1 - FRACTION_OF_EDGE_UNUSED) * l / (range[1] - range[0])
            floor = (self.nodeTime(self.childNode(edge)) + l * FRACTION_OF_EDGE_UNUSED / 2)
            for which, event in events:
                if which == self.IS_GC:
                    self.editGcTime(event, floor + (self.gcTime(event) - range[0]) * stretch)
                elif which == self.IS_MUT:
                    self.editMutTime(event, floor + (self.mutTime(event) - range[0]) * stretch)
    
    def mutationSiteRange(self):
        return (self.minMutationSite(), self.maxMutationSite())
    
    def mutationSites(self):
        return [self.mutSite(mut) for mut in self.muts()]
    
    def minMutationSite(self):
        mutSites = self.mutationSites()
        if len(mutSites) > 0:
            return min(mutSites)
        else:
            return 0
    
    def maxMutationSite(self):
        mutSites = self.mutationSites()
        if len(mutSites) > 0:
            return max(mutSites)
        else:
            return 0

    def length(self, edge):
        return self.nodeTime(self.parentNode(edge)) - self.nodeTime(self.childNode(edge))

    def nodeTime(self, node):
        return self.nodes_[node][NODE_T]
    
    def isLeaf(self, node):
        return self.nodes_[node][NODE_L] == 1
    
    def isCrossover(self, node):
        return len(self.nodes_[node][NODE_BP]) > 0

    def breakpoint(self, node):
        return self.nodes_[node][NODE_BP]
    
    def leafIndex(self, node):
        if not self.isLeaf(node):
            return -1
        return list(self.leaves()).index(node)
    
    def isRoot(self, node):
        return len(self.parents(node)) == 0
    
    def parentNode(self, edge):
        return self.edges_[edge][EDGE_P]
    
    def childNode(self, edge):
        return self.edges_[edge][EDGE_C]
    
    def edgeIndex(self, edge):
        return self.edges_[edge][EDGE_I]
    
    def gcMinSite(self, gc):
        return self.gcs_[gc][GC_L]
    
    def gcMaxSite(self, gc):
        return self.gcs_[gc][GC_R]
    
    def gcTime(self, gc):
        return self.gcs_[gc][GC_T]
    
    def gcEdge(self, gc):
        return self.gcs_[gc][GC_E]
    
    def gcSource(self, gc):
        return self.gcs_[gc][GC_S]
    
    def gcDest(self, gc):
        return self.gcs_[gc][GC_D]
    
    def mutEdge(self, mut):
        return self.muts_[mut][M_E]
    
    def mutSite(self, mut):
        return self.muts_[mut][M_S]
    
    def mutGene(self, mut):
        return self.muts_[mut][M_D]
    
    def mutTime(self, mut):
        return self.muts_[mut][M_T]
    
    def nodes(self, order = None):
        if order is None:
            for i in range(len(self.nodes_)):
                yield i
        else:
            assert order in ["pre", "post"]
            l = list(self.nodes())
            l.sort(key = self.nodeTime, reverse=(order=="pre"))
            while len(l) > 0:
                node = l.pop(0)
                predecessors = set(self.nodeParentNodes(node) if order == "pre" else self.nodeChildNodes(node))
                unvisited = list(filter(lambda x: x in l, predecessors))
                if len(unvisited) == 0:
                    yield node
                else:
                    i = max([l.index(pred) for pred in unvisited])
                    l.insert(i+1, node)

    def nodeParentNodes(self, node):
        return [self.parentNode(edge) for edge in self.parents(node)]

    def nodeChildNodes(self, node):
        return [self.childNode(edge) for edge in self.children(node)]
    
    def edges(self, order = None):
        if order is None:
            for i in range(len(self.edges_)):
                yield i
        else:
            for node in self.nodes(order = order):
                for edge in self.parents(node):
                    yield edge
    
    def makeNodeTimesSaneAgain(self):
        self.initSiteMapCaches()
        MIN_EDGE_LENGTH = 1
        for node in self.nodes(order = "post"):
            childNodes = self.nodeChildNodes(node)
            if len(childNodes) == 0:
                continue
            minAllowedTime = max([self.nodeTime(child) for child in childNodes]) + MIN_EDGE_LENGTH
            if self.nodeTime(node) < minAllowedTime:
                self.editNodeTime(node, minAllowedTime)
        for edge in self.edges():
            events = self.edgeGcAndMut(edge)
            times = [self.gcTime(event) if id == self.IS_GC else self.mutTime(event) for id, event in events]
            if len(times) <= 0:
                continue
            minTime = min(times)
            maxTime = max(times)
            spacer = 1/6
            floorTime = self.nodeTime(self.childNode(edge))
            ceilingTime = self.nodeTime(self.parentNode(edge))
            newMinTime = floorTime + spacer * (ceilingTime - floorTime)
            newMaxTime = ceilingTime - spacer * (ceilingTime - floorTime)
            if maxTime > minTime:
                timeMap = lambda t: (t - minTime) / (maxTime - minTime) * (newMaxTime - newMinTime) + newMinTime
            else:
                timeMap = lambda t: (newMaxTime + newMinTime) / 2
            for id, event in self.edgeGcAndMut(edge):
                if id == self.IS_GC:
                    gc = event
                    time = self.gcTime(gc)
                    newTime = timeMap(time)
                    self.editGcTime(gc, newTime)
                elif id == self.IS_MUT:
                    mut = event
                    time = self.mutTime(mut)
                    newTime = timeMap(time)
                    self.editMutTime(mut, newTime)
        

    def gcs(self):
        return range(len(self.gcs_))
    
    def muts(self):
        return range(len(self.muts_))

    def roots(self):
        return list(filter(lambda i: not any([edge[EDGE_C] == i for edge in self.edges_]), self.nodes()))
    
    def existsAt(self, node, site):
        return len(self.parentsAt(node, site)) > 0 or len(self.childrenAt(node, site)) > 0
    
    def affectsTopologyAt(self, node, site):
        return (len(self.parentsAt(node, site)) > 1 or len(self.childrenAt(node, site)) > 1) \
            or self.isLeaf(node) or self.isRoot(node)
    
    def simpleEdgeGCs(self, edge, site = None, siteRange = None, traverseDownBranch = False):
        gcs = list(filter(lambda gc: self.gcEdge(gc) == edge, self.gcs()))
        assert site == None or siteRange == None
        if site != None:
            gcs = list(filter(lambda gc: self.gcMinSite(gc) <= site < self.gcMaxSite(gc), gcs))
        if siteRange != None:
            gcs = list(filter(lambda gc: self.gcMinSite(gc) <= siteRange[1] and siteRange[0] < self.gcMaxSite(gc), gcs))
        gcs.sort(key=self.gcTime, reverse=traverseDownBranch)
        return gcs
    
    def edgeGCsOnlyColorChanges(self, edge, site = None, siteRange = None, traverseDownBranch = False):
        if site is not None:
            l = []
            for gc, _ in self.edgeColors(edge, site):
                if gc is not None:
                    l.append(gc)
            l.sort(key=self.gcTime, reverse=traverseDownBranch)
            return l
        else:
            l = []
            for gc, siteMap in self.edgeSiteMaps(edge, siteRange = siteRange):
                if siteRange is not None:
                    siteMap = siteMap.restrictToSites(siteRange[0], siteRange[1])
                if gc is not None:
                    if siteMap != current:
                        l.append(gc)
                current = siteMap
            return l

    
    def gcSiteMap(self, gc):
        edge = self.gcEdge(gc)
        for otherGc, siteMap in self.edgeSiteMaps(edge):
            if otherGc == gc:
                return siteMap
        return None
    
    def gcColorAtSite(self, gc, site):
        siteMap = self.gcSiteMap(gc)
        assert isinstance(siteMap, S.SiteMap)
        return siteMap.colorAtSite(site)

    def gcInRange(self, gc, site):
        return self.gcMinSite(gc) <= site < self.gcMaxSite(gc)
    
    def gcInSiteRange(self, gc, siteRange):
        left, right = siteRange
        return self.gcMinSite(gc) < right or left < self.gcMaxSite(gc)
    
    def gcColorMap(self, gc, color, site):
        return color.convert(self.gcSource(gc), self.gcDest(gc)) if self.gcInRange(gc, site) else color
            
    def gcIsColorChange(self, gc, site):
        edge = self.gcEdge(gc)
        prevColor = None
        for otherGc, color in self.edgeColors(edge, site):
            if prevColor != None and otherGc == gc:
                return (prevColor != color)
            prevColor = color
        return False
    
    def lastSiteBefore(self, site, siteList):
        minPossible = -1
        maxPossible = len(siteList) - 1
        leftSite = lambda i: siteList[i] if i >= 0 else 0
        rightSite = lambda i: siteList[i+1] if i+1 < len(siteList) else 1
        while True:
            i = (minPossible + maxPossible) // 2
            l = leftSite(i)
            r = rightSite(i)
            if site <= l:
                maxPossible = i - 1
            elif site > r:
                minPossible = i + 1
            else:
                break
        if i < 0:
            return 0
        elif i >= len(siteList):
            return 1
        else:
            return siteList[i]
        
    def derivedVector(self, node, site, color = C.Color.all()): #  = C.Color.all(), stripGeneConversions = True):
        if (node, site, color) in self.derivedVectorCache_:
            return self.derivedVectorCache_[(node, site, color)]
        elif all([(node, site, mono) in self.derivedVectorCache_ for mono in color.monochrome_components()]):
            vectors = [self.derivedVectorCache_[(node, site, mono)] for mono in color.monochrome_components()]
            vector = [any([v[i] for v in vectors]) for i in range(self.numLeaves() * P.NUM_GENES)]
            self.derivedVectorCache_[(node, site, color)] = vector
            return vector
        vector = [False] * self.numLeaves() * P.NUM_GENES
        if len(self.children(node)) == 0:
            leaf_index = self.leaves().index(node)
            for mono in color.monochrome_components():
            # gene_index = color.active_index()
                gene_index = mono.active_index()
                vector[P.NUM_GENES * leaf_index + gene_index] = True
        else:
            childNodes = [self.childNode(branch) for branch in self.childrenAt(node, site)]
            childColors = [self.bottomColor(branch, site, topColor=color * self.topColor(branch, site)) for branch in self.childrenAt(node, site)]
            vectors = [self.derivedVector(childNode, site, childColor) for childNode, childColor in zip(childNodes, childColors)]
            for leaf_index in range(len(self.leaves())):
                for gene_index in range(P.NUM_GENES):
                    index = P.NUM_GENES * leaf_index + gene_index
                    vector[index] = any([v[index] for v in vectors])
        self.derivedVectorCache_[(node, site, color)] = vector
        return vector

    def _allBreakpointSites(self):
        for node in self.nodes():
            for site, _, _ in self.breakpoint(node):
                if site != 0 and site != 1:
                    yield site

    def _allExtantSites(self):
        return list(self._allBreakpointSites()) + \
            [self.gcMinSite(gc) for gc in self.gcs()] + \
            [self.mutSite(mut) for mut in self.muts()]

    def _minExtantSite(self):
        extantSites = self._allExtantSites()
        if len(extantSites) == 0:
            return 0
        else:
            return min(self._allExtantSites())

    def _maxExtantSite(self):
        # Should a breakpoint count as an extant site?
        extantSites = self._allExtantSites()
        if len(extantSites) == 0:
            return 1
        else:
            site = max(self._allExtantSites())
            if self.siteList_ == None:
                return 1
            sitesAfter = list(filter(lambda x: x > site, self.siteList_))
            if len(sitesAfter) == 0:
                return 1
            else:
                return min(sitesAfter)
            # index = self.siteList_.index(site)
            # if index == len(self.siteList_) - 1:
            #     return 1
            # else:
            #     return self.siteList_[index + 1]

    def minEdgeSite(self):
        return min([self.bottomSiteMap(edge).earliestSite() for edge in self.edges()])
    
    def maxEdgeSite(self):
        return max([self.bottomSiteMap(edge).latestSite() for edge in self.edges()])
    
    def edgesContainingSite(self, site):
        return filter(lambda edge: self.bottomSiteMap(edge).contains(site), self.edges())

    def edgeColors(self, edge, site):
        color = self.bottomSiteMap(edge).colorAtSite(site)
        yield (None, color)
        for gc in self.simpleEdgeGCs(edge, site = site):
            newColor = self.gcColorMap(gc, color, site)
            if newColor != color:
                yield (gc, newColor)
            color = newColor

    def bottomColor(self, edge, site, topColor = None):
        if topColor == None:
            _, color = next(self.edgeColors(edge, site))
            return color
        else:
            colors = list(self.edgeColors(edge, site))
            if len(colors) == 1:
                _, color = colors[0]
                return topColor * color
            else:
                _, color = colors[-1]
                if color * topColor == C.Color.none():
                    return C.Color.none()
                else:
                    _, color = colors[0]
                    return color

    def topColor(self, edge, site, startingColor = None):
        color = None
        for _, color in self.edgeColors(edge, site):
            pass
        if startingColor == None:
            return color
        elif color > startingColor:
            return startingColor
        else:
            return color
    
    def bottomSiteMap(self, edge):
        if self.edgeBottomSiteMaps[edge] != None:
            return self.edgeBottomSiteMaps[edge]
        child = self.childNode(edge)
        nodeSiteMap = self.nodeChildSiteMap(child)
        index = self.parents(child).index(edge)
        siteMaps = nodeSiteMap.splitByList(self.breakpoint(child))
        siteMap = siteMaps[index]
        self.edgeBottomSiteMaps[edge] = siteMap
        return siteMap

    def edgeSiteMaps(self, edge, siteRange = None):
        siteMap = self.bottomSiteMap(edge)
        if siteRange != None:
            siteMap = siteMap.restrictToSites(*siteRange)
        yield (None, siteMap)
        for gc in self.simpleEdgeGCs(edge):
            newSiteMap = self.applyGcToSiteMap(gc, siteMap)
            yield (gc, newSiteMap)
            siteMap = newSiteMap

    def edgeSiteMapAtTime(self, edge, time):
        currentTime = self.nodeTime(self.childNode(edge))
        prevTime = currentTime
        for gc, siteMap in self.edgeSiteMaps(edge):
            prevTime = currentTime
            if gc == None:
                prevSiteMap = siteMap
                currentSiteMap = siteMap
                continue
            else:
                prevSiteMap = currentSiteMap
                currentSiteMap = siteMap
            currentTime = self.gcTime(gc)
            if prevTime <= time < currentTime:
                return prevSiteMap
        return currentSiteMap

    def applyGcToSiteMap(self, gc, siteMap):
        l, r = self.gcMinSite(gc), self.gcMaxSite(gc)
        s, d = self.gcSource(gc), self.gcDest(gc)
        return siteMap.geneConvert(l, r, s, d)

    def nodeParentSiteMap(self, node):
        if self.nodeTopSiteMaps[node] != None:
            return self.nodeTopSiteMaps[node]
        siteMap = S.SiteMap.sum([self.bottomSiteMap(edge) for edge in self.parents(node)])
        self.nodeTopSiteMaps[node] = siteMap
        return siteMap

    def nodeChildSiteMap(self, node):
        if self.nodeBottomSiteMaps[node] != None:
            return self.nodeBottomSiteMaps[node]
        if self.isLeaf(node):
            left = self._minExtantSite()
            right = self._maxExtantSite()
            if left == None or right == None:
                left, right = (0, 1)
            siteMap = S.SiteMap.fullInRange(left, right)
        else:
            siteMap = S.SiteMap.sum([self.topSiteMap(edge) for edge in self.children(node)])
        self.nodeBottomSiteMaps[node] = siteMap
        return siteMap

    def topSiteMap(self, edge):
        if self.edgeTopSiteMaps[edge] != None:
            return self.edgeTopSiteMaps[edge]
        for _, siteMap in self.edgeSiteMaps(edge):
            pass
        self.edgeTopSiteMaps[edge] = siteMap
        return siteMap

    def gcExistsAt(self, gc, site):
        return self.gcInRange(gc, site) and self.gcIsColorChange(gc, site)
    
    def gcExistsInSiteRange(self, gc, siteRange):
        return self.gcInSiteRange(gc, siteRange) and self.gcIsColorChange(gc, (siteRange[0] + siteRange[1])/2)

    def parents(self, node):
        parents = list(filter(lambda i: self.childNode(i) == node, self.edges()))
        parents.sort(key=self.edgeIndex)
        return parents

    def parentsAt(self, node, site):
        return list(filter(lambda i: self.bottomSiteMap(i).contains(site), \
                      self.parents(node)))

    def children(self, node):
        return list(filter(lambda i: self.parentNode(i) == node, self.edges()))
    
    def childrenAt(self, node, site):
        return list(filter(lambda i: self.bottomSiteMap(i).contains(site), \
                      self.children(node)))
    
    def edgeObjects(self, includeRootEdge: bool = True):
        if includeRootEdge:
            return self.edges_
        else:
            roots = self.roots()
            return filter(lambda edge: not edge[EDGE_P] in roots, self.edges_)

    def edgesAbove(self, node: int, color: C.Color, site_index: int):
        site = self.siteList_[site_index]
        assert color.active_indices() == 1
        currentNode = node
        while currentNode != None:
            edges = self.parentsAt(currentNode, site)
            assert len(edges) < 2
            if len(edges) == 0:
                currentNode = None
            else:
                edge = edges[0]
                color = self.bottomColor(edge, site) * color
                yield edge, color
                currentNode = self.parentNode(edge)
                color = self.topColor(edge, site, startingColor=color)

    def edgesNodeToNode(self, node1: int, color1: C.Color, node2: int, site_index: int):
        site = self.siteList_[site_index]
        if node1 == node2:
            return
        for edge, color in self.edgesAbove(node1, color1, site_index):
            if self.parentNode(edge) == node2:
                return
            yield edge, color

    def nodesAbove(self, node: int, color: C.Color, site_index: int):
        site = self.siteList_[site_index]
        for edge, color in self.edgesAbove(node, color, site_index):
            ancestor = self.parentNode(edge)
            if not self.existsAt(ancestor, site):
                continue
            yield ancestor, color

    def nodeObjects(self):
        return self.nodes_
        # nextNodes = [root for root in self.roots_]
        # addedToQueue = set()
        # removedFromQueue = set()
        # while len(nextNodes) > 0:
        #     if all([node.time() is not None for node in nextNodes]):
        #         nextNodes.sort(key = lambda node: node.time(), reverse=True)
        #     currentNode = nextNodes.pop(0)
        #     assert currentNode in self.roots_ or len(currentNode.parentBranches()) > 0
        #     removedFromQueue.add(currentNode)
        #     yield currentNode
        #     if len(currentNode.childBranches()) > 0:
        #         childrenVisited = set()
        #         for branch in currentNode.childBranches():
        #             child = branch.childNode()
        #             if child in childrenVisited:
        #                 continue
        #             childrenVisited.add(child)
        #             parentBranches = child.parentBranches()
        #             if all([parentBranch.parentNode() in removedFromQueue for parentBranch in parentBranches]):
        #                 if not child in addedToQueue:
        #                     nextNodes.append(child)
        #                     addedToQueue.add(child)

    def leaves(self):
        return list(filter(self.isLeaf, self.nodes()))
    
    def __getitem__(self, site_index: int):
        tree = self.treeAt(site_index)
        leftTree = tree
        site_index_min = site_index
        top = tree.topology()
        while leftTree == tree or leftTree.topology() == top:
            site_index_min -= 1
            if site_index_min < 0:
                site_index_min = -1
                break
            leftTree = self.treeAt(site_index_min)
        site_index_min += 1
        rightTree = tree
        site_index_max = site_index
        while rightTree == tree or rightTree.topology() == top:
            site_index_max += 1
            if site_index_max >= self.numPolymorphicSites():
                site_index_max = self.numPolymorphicSites()
                break
            rightTree = self.treeAt(site_index_max)
        return self.treeAt(site_index, site_index_min, site_index_max)

    def convertEdge(self, edge, nodeMapping):
        (p, c, i) = self.edges_[edge]
        return (nodeMapping(p), nodeMapping(c), i), c, i
    
    def convertMultiEdgeSet(self, edges, nodeMapping):
        edges = list(edges)
        edges.sort(key = lambda edge: self.nodeTime(self.childNode(edge)))
        p = self.parentNode(edges[-1])
        c = self.childNode(edges[0])
        i = self.edgeIndex(edges[0])
        # This may not work properly -- will the indices
        # work out such that crossovers are traced correctly?
        # AHA! No they will not. Thank you past me!
        return (nodeMapping(p), nodeMapping(c), i), c, i
    
    def convertGc(self, gc, edgeMapping):
        (l, r, t, e, s, d) = self.gcs_[gc]
        return (l, r, t, edgeMapping(e), s, d)
    
    def convertMut(self, mut, edgeMapping):
        (e, s, d, t) = self.muts_[mut]
        return (edgeMapping(e), s, d, t)
    
    def siteInEdge(self, edge, site):
        return self.bottomSiteMap(edge).contains(site)
    
    def treeAtWithMaps(self, site = None, siteRange = None):
        if site == None:
            site = (siteRange[0] + siteRange[1]) / 2
        if siteRange == None:
            siteRange = (0, 1)
        return self.treeAtSite(site, *siteRange, maps = True)

    def treeAt(self, site_index: int, siteIndexMin = None, siteIndexMax = None, branchMap = False):
        if self.siteList_ == None:
            self.refreshSequenceData()
        site = self.siteList_[site_index]
        minSite = 0 if siteIndexMin == None or siteIndexMin == -1 else self.siteList_[siteIndexMin]
        maxSite = 1 if siteIndexMax == None or siteIndexMax == len(self.siteList_) else self.siteList_[siteIndexMax]
        return self.treeAtSite(site, minSite, maxSite, branchMap)

    def treeAtSite(self, site: float, minSite: float = 0, maxSite: float = 1, maps = False):
        import DupArg.Generator_ as Gen
        gen = Gen.TreePlusGenerator()
        handles = gen.leaves(self.numLeaves())
        leaves = self.leaves()
        if maps:
            nodesNewToOld = {i: leaves[i] for i in range(len(leaves))}
            gcsNewToOld = {}
            branchesNewToOld = {}
        lineages = []
        offset = 0
        for i in range(len(leaves)):
            leaf = leaves[i]
            parents = self.parentsAt(leaf, site)
            assert len(parents) <= 2
            if len(parents) > 1:
                handle = handles[i + offset]
                handle1, handle2 = gen.splitExistingHandle(handle)
                assert handle1 != None and handle2 != None
                handles[i + offset] = handle1
                handles.insert(i + offset + 1, handle2)
                offset += 1
            lineages += parents
        currentState = list(zip(handles, lineages))
        parentQueue = {}
        while gen.numHandles() > 0:
            if maps:
                for handle, lineage in currentState:
                    if gen.handleEdge(handle) not in branchesNewToOld:
                        branchesNewToOld[gen.handleEdge(handle)] = [lineage]
                    elif lineage not in branchesNewToOld[gen.handleEdge(handle)]:
                        branchesNewToOld[gen.handleEdge(handle)].append(lineage)
            assert gen.numHandles() == len(currentState) + sum([len(handles) for _, handles in parentQueue.items()])
            currentState.sort(key = lambda x: self.nodeTime(self.parentNode(x[1])))
            earliestParentTime = self.nodeTime(self.parentNode(currentState[0][1])) if len(currentState) > 0 else None
            coalesceQueue = list(parentQueue.keys())
            coalesceQueue.sort(key = self.nodeTime)
            earliestCoalescenceTime = self.nodeTime(coalesceQueue[0]) if len(coalesceQueue) > 0 else None
            if len(coalesceQueue) == 0 or (len(currentState) > 0 and earliestParentTime <= earliestCoalescenceTime):
                handle, lineage = currentState.pop(0)
                for id, event in self.edgeGcAndMut(lineage, site = site):
                    if id == self.IS_GC:
                        gc = event
                        if self.gcMinSite(gc) <= site < self.gcMaxSite(gc):
                            gen.geneConvert(handle, self.gcSource(gc), self.gcDest(gc), self.gcTime(gc))
                            if maps:
                                gcsNewToOld[len(gen.gcs_) -1] = gc
                    elif id == self.IS_MUT:
                        mut = event
                        if minSite <= self.mutSite(mut) < maxSite:
                            gen.mutate(handle, self.mutSite(mut), self.mutGene(mut), self.mutTime(mut))
                    
                parent = self.parentNode(lineage)
                if parent in parentQueue:
                    parentQueue[parent].append(handle)
                else:
                    parentQueue[parent] = [handle]
            else:
                parent = coalesceQueue.pop(0)
                if len(parentQueue[parent]) > 1:
                    newHandle = gen.coalesce(parentQueue[parent], self.nodeTime(parent))
                    if maps:
                        nodesNewToOld[len(gen.nodes_) - 1] = parent
                else:
                    newHandle = parentQueue[parent][0]
                parentEdges = self.parentsAt(parent, site)
                assert len(parentEdges) <= 2
                if len(parentEdges) > 1:
                    if len(parentQueue[parent]) > 1:
                        handle1, handle2 = gen.splitExistingHandle(newHandle)
                        assert handle1 != None and handle2 != None
                    else:
                        handle1, handle2 = gen.crossover(newHandle, time = self.nodeTime(parent))
                        if maps:
                            nodesNewToOld[len(gen.nodes_) - 1] = parent
                        assert handle1 != None and handle2 != None
                    newLineages = parentEdges
                    newHandles = [handle1, handle2]
                    newLineages.sort(key=self.edgeIndex)
                elif len(parentEdges) == 1:
                    newHandles = [newHandle]
                    newLineages = [parentEdges[0]]
                else:
                    gen.root(newHandle, time = self.nodeTime(parent))
                    if maps:
                        nodesNewToOld[len(gen.nodes_) - 1] = parent
                if len(parentEdges) >= 1:
                    currentState += list(zip(newHandles, newLineages))
                del parentQueue[parent]
            
            assert gen.numHandles() == len(currentState) + sum([len(handles) for _, handles in parentQueue.items()])
        if maps:
            return gen.toTreePlus(), nodesNewToOld, gcsNewToOld, branchesNewToOld
        else:
            return gen.toTreePlus()
        
                
    def edgeWidth(self, edge):
        assert False
        return self.bottom  


    #     for t in range(0, numGenerations):
    #     next = []
    #     childrenOfIndex = {}
    #     for index, handle in current:
    #         (parent, rec, conv, mut), _ = currentPopulation[index]
    #         for (t, site, gene) in mut:
    #             handle = gen.mutate(handle, site, gene, t)
    #         if conv is not None:
    #             (t, left, right, source, dest) = conv
    #             handle = gen.geneConvert(handle, left, right, source, dest, t)
    #         if rec is not None:
    #             (t, breakSite, breakGene, leftParent, rightParent) = rec
    #             leftHandle, rightHandle = gen.crossover(handle, breakSite, breakGene, t)
    #             if leftHandle != None and rightHandle != None:
    #                 parents = [(leftParent, leftHandle), (rightParent, rightHandle)]
    #             elif leftHandle == None:
    #                 parents = [(rightParent, rightHandle)]
    #             elif rightHandle == None:
    #                 parents = [(leftParent, leftHandle)]
    #         else:
    #             parents = [(parent, handle)]
    #         for parent, handle in parents:
    #             if parent in childrenOfIndex.keys():
    #                 for otherHandle in childrenOfIndex[parent]:
    #                     if otherHandle == handle:
    #                         print("Corphish is right now in your refrigerator placing cyanide in your current milk jug")
    #                     assert otherHandle != handle
    #                 childrenOfIndex[parent].append( handle )
    #             else:
    #                 childrenOfIndex[parent] = [handle]
                    
    #         assert gen.checkCrossoverNodes()
    #     for parent in childrenOfIndex.keys():
    #         childHandles = childrenOfIndex[parent]
    #         if len(childHandles) > 1:
    #             if len(childHandles) > 2:
    #                 print("Polytomy! {}".format(len(childHandles)))
    #             newHandle = gen.coalesce(childHandles, time = t+1)
    #         else:
    #             newHandle = childHandles[0]
    #         next.append((parent, newHandle))

    #         assert gen.checkCrossoverNodes()
    #     current = next
    #     if len(current) <= 1:
    #         t += 1
    #         break
    #     currentPopulation = populations[t+1]
    # assert gen.checkCrossoverNodes()
    # for _, handle in current:
    #     gen.root(handle, time = t)
    #     x = gen.checkCrossoverNodes()
    #     assert x
    # assert gen.checkCrossoverNodes()
    # return gen.toGraph(), hotspotSites
    
        
        # TODO: finish



    # def treeAt(self, site_index: int, site_index_min = None, site_index_max = None):
    #     site = self.siteList_[site_index]
    #     oldToNewNodeMap = {}
    #     newNodes = []
    #     multiEdgeSets = {}
    #     multiEdgeSetMembers = set()
    #     for node in self.nodes():
    #         if self.existsAt(node, site):
    #             if self.affectsTopologyAt(node, site):
    #                 oldToNewNodeMap[node] = len(newNodes)
    #                 newNodes.append(self.nodes_[node])
    #             else:
    #                 children = self.childrenAt(node, site)
    #                 parents = self.parentsAt(node, site)
    #                 assert len(children) == 1 and len(parents) == 1
    #                 child = children[0]
    #                 parent = parents[0]
    #                 found = False
    #                 category = None
    #                 if child in multiEdgeSetMembers or parent in multiEdgeSetMembers:
    #                     for e, es in multiEdgeSets.items():
    #                         if child in es or parent in es:
    #                             found = True
    #                             category = e
    #                             break
    #                 if found:
    #                     multiEdgeSets[category].add(child)
    #                     multiEdgeSets[category].add(parent)
    #                 else:
    #                     multiEdgeSets[child] = set([parent, child])
    #                 multiEdgeSetMembers.add(parent)
    #                 multiEdgeSetMembers.add(child)
    #     newEdges = []
    #     indexMap = {}
    #     oldToNewEdgeMap = {}
    #     for edge in self.edges():
    #         if self.siteInEdge(edge, site):
    #             if edge not in multiEdgeSetMembers:
    #                 oldToNewEdgeMap[edge] = len(newEdges)
    #                 newEdge, oldChild, oldIndex = self.convertEdge(edge, oldToNewNodeMap.__getitem__)
    #                 newEdges.append(newEdge)
    #             elif edge in multiEdgeSets.keys():
    #                 allEdges = multiEdgeSets[edge]
    #                 assert edge in allEdges
    #                 index = len(newEdges)
    #                 for e in allEdges:
    #                     oldToNewEdgeMap[e] = index
    #                 newEdge, oldChild, oldIndex = self.convertMultiEdgeSet(allEdges, oldToNewNodeMap.__getitem__)
    #                 newEdges.append(newEdge)
    #             indexMap[len(newEdges) - 1] = oldChild, oldIndex
    #     for node in self.nodes():
    #         newParents = [edge for edge in indexMap.keys() if indexMap[edge][0] == node]
    #         newParentIndices = [indexMap[parent][1] for parent in newParents]
    #         if len(newParents) == 0:
    #             pass
    #         # elif len(newParents) == 1:
    #         #     pass
    #         else:
    #             oldBps = list(self.breakpoint(node))
    #             if (0,0,0) not in oldBps:
    #                 oldBps = [(0,0,0)] + oldBps
    #             newBps = [(breakSite, breakGene, newParentIndices.index(index) if index in newParentIndices else 0) for breakSite, breakGene, index in oldBps]
    #             for i in range(len(newBps)-1, -1, -1):
    #                 if newBps[i][2] == (newBps[i-1][2] if i > 0 else 0):
    #                     newBps.pop(i)
    #             newBps = tuple(newBps)
    #             t, l, _ = newNodes[oldToNewNodeMap[node]]
    #             newNodes[oldToNewNodeMap[node]] = (t, l, newBps)
    #             for parent in newParents:
    #                 p, c, i = newEdges[parent]
    #                 newEdges[parent] = p, c, newParentIndices.index(i)
    #     newGcs = []
    #     for gc in self.gcs():
    #         if self.gcEdge(gc) in oldToNewEdgeMap.keys() and self.gcExistsAt(gc, site): #and self.gcMinSite(gc) <= site < self.gcMaxSite(gc):
    #             newGcs.append(self.convertGc(gc, oldToNewEdgeMap.__getitem__))
    #     newMuts = []
    #     for mut in self.muts():
    #         if self.mutEdge(mut) in oldToNewEdgeMap:
    #             newMuts.append(self.convertMut(mut, oldToNewEdgeMap.__getitem__))
    #     import DupArg.TreePlus_ as T
    #     return T.TreePlus(newNodes, newEdges, newGcs, newMuts, self.siteList_, self.alleleDict_, site_index, site_index + 1)
        
    def numPolymorphicSites(self):
        if self.siteList_ == None:
            self.__computeSequences()
        return len(self.siteList_)

    def trees(self):
        nextTree = None
        site_index = 0
        tree = None
        while site_index < self.numPolymorphicSites():
            if tree is None:
                tree, _, _, branchesNewToOld = self.treeAt(site_index, branchMap=True) if nextTree is None else nextTree
                topology = tree.topology()
                edgeSet = set([e for _, oldEdge in branchesNewToOld.items() for e in oldEdge])
                mutSet = set([tree.mutSite(mut) for mut in tree.muts()])
            site_index_min = site_index
            nextTree = tree
            nextTopology = topology
            nextEdgeSet = edgeSet
            nextMutSet = mutSet
            while nextTree == tree or (topology == nextTopology and edgeSet == nextEdgeSet and mutSet == nextMutSet):
                site_index_max = site_index + 1
                if site_index_max >= self.numPolymorphicSites():
                    yield tree.alterSiteMinMax(self.siteList_, site_index_min, site_index_max), (self.siteList_[site_index_min], self.siteList_[site_index_max] if site_index_max < len(self.siteList_) else 1)
                    return
                nextTree, _, _, branchesNewToOld = self.treeAt(site_index_max, branchMap=True)
                nextTopology = nextTree.topology()
                nextEdgeSet = set([e for _, oldEdge in branchesNewToOld.items() for e in oldEdge])
                nextMutSet = set([nextTree.mutSite(mut) for mut in nextTree.muts()])
                site_index = site_index_max
            yield tree.alterSiteMinMax(self.siteList_, site_index_min, site_index_max), (self.siteList_[site_index_min], self.siteList_[site_index_max] if site_index_max < len(self.siteList_) else 1)
            tree = nextTree
            topology = nextTopology
            edgeSet = nextEdgeSet
            mutSet = nextMutSet

    def edgeSiteMapsWithTimeRange(self, edge):
        for gc, siteMap in list(self.edgeSiteMaps(edge)) + [(None, None)]:
            if gc == None and siteMap != None:
                timeMin = self.nodeTime(self.childNode(edge))
                currentSiteMap = siteMap
                continue
            if gc == None and siteMap == None:
                timeMax = self.nodeTime(self.parentNode(edge))
            else:
                timeMax = self.gcTime(gc)
            yield timeMin, currentSiteMap, timeMax
            timeMin = timeMax
            currentSiteMap = siteMap


    def edgeMuts(self, edge, traverseDownBranch=False):
        l = list(filter(lambda mut: self.mutEdge(mut) == edge, self.muts()))
        for timeMin, siteMap, timeMax in self.edgeSiteMapsWithTimeRange(edge):
            l = list(filter(lambda mut: not (timeMin <= self.mutTime(mut) < timeMax) \
                            or siteMap.contains(self.mutSite(mut), self.mutGene(mut)), l))
        l.sort(key=self.mutTime, reverse=traverseDownBranch)
        return l

    IS_GC = 0
    IS_MUT = 1

    def edgeGcAndMut(self, edge, site = None, traverseDownBranch=False):
        mutEvents = list(map(lambda x: (self.IS_MUT, x), self.edgeMuts(edge)))
        gcEvents = list(map(lambda x: (self.IS_GC, x), self.edgeGCsOnlyColorChanges(edge, site=site, traverseDownBranch=False)))
        events = mutEvents + gcEvents
        events.sort(key=lambda pair:self.gcTime(pair[1]) if pair[0] == self.IS_GC else self.mutTime(pair[1]), reverse=traverseDownBranch)
        return events


    def bottomMutations(self, edge, parentMutations):
        mutations = parentMutations.filter(self.topSiteMap(edge))
        for which, i in self.edgeGcAndMut(edge, traverseDownBranch=True):
            if which == self.IS_GC:
                mutations = mutations.geneConvert(self.gcMinSite(i), \
                                                    self.gcMaxSite(i), \
                                                    self.gcSource(i), \
                                                    self.gcDest(i))
            else:
                mutations.mutate(self.mutSite(i), self.mutGene(i))
        assert mutations != None
        return mutations

    #
    # Output haplotype sequences at leaves
    #

    def __sequences__(self, siteList = None):
        nodeToMutations = {}
        leaves = []
        for root in self.roots():
            nodeToMutations[root] = M.MutationMap()
        for node in self.nodes(order = "pre"):
            parentEdges = self.parents(node)
            # if len(parentEdges) > 0:
            mutations = M.MutationMap()
            for edge in parentEdges:
                parent = self.parentNode(edge)
                newMutations = self.bottomMutations(edge, nodeToMutations[parent])
                mutations += newMutations
            if node not in nodeToMutations: nodeToMutations[node] = mutations
            if self.isLeaf(node):
                leaves.append(node)
        if siteList == None:
            mutationSites = set()
            for leaf in leaves:
                mutationSites = mutationSites.union(nodeToMutations[leaf].siteSet())
            mutationSiteList = list(mutationSites)
            mutationSiteList.sort()
        else:
            mutationSiteList = siteList
        mutationDict = {}
        for i in range(len(mutationSiteList)):
            mutationDict[mutationSiteList[i]] = i
        alleles = [nodeToMutations[leaf].allele(mutationDict) for leaf in leaves]
        return alleles, mutationSiteList
    
    def sequenceAt(self, leaf_index: int):
        if self.alleleDict_ == None:
            self.__computeSequences()
        return self.alleleDict_[self.leaves_[leaf_index]]
    
    def mrca(self, node1, g1, node2, g2, site_index: int):
        ancestralNodes1 = [(node1, C.Color.monochrome(g1))] + list(self.nodesAbove(node1, C.Color.monochrome(g1), site_index))
        ancestralNodes2 = [(node2, C.Color.monochrome(g2))] + list(self.nodesAbove(node2, C.Color.monochrome(g2), site_index))
        for currentNode1, color1 in ancestralNodes1:
            if (currentNode1, color1) in ancestralNodes2:
                return (currentNode1, color1)
        return None
    
    def marginalTreeSites(self):
        # TODO: Fix
        assert False
        sites = set([0,1])
        for node in self.nodeObjects():
            if isinstance(node, Recombination):
                site, _ = node.breakpoint()
                sites.add(site)
            elif isinstance(node, GeneConversion):
                site1, site2, _, _ = node.eventInfo()
                sites.add(site1)
                sites.add(site2)
        totalSiteMap = S.SiteMap.sum([branch.siteMap() for branch in self.branches()])
        extantRange = totalSiteMap.extantRange()
        if extantRange == None:
            return
        left, right = extantRange
        sites = list(filter(lambda x: left <= x <= right, sites))
        sites.sort()
        for i in range(1, len(sites)):
            yield (sites[i-1], sites[i])

    def topologyAtSite(self, site_index: int):
        return self.treeAt(site_index).topology()

    def geneConversionCount(self, site_index: int):
        site = self.siteList_[site_index]
        return len(filter(lambda gc: self.gcMinSite(gc) <= site < self.gcMaxSite(gc), self.gcs()))
    
    def crossoverCount(self, site_index: int):
        site = self.siteList_[site_index]
        return len(filter(lambda node: len(self.parentsAt(node, site)) > 1, self.nodes()))

    def printTreeToFile(self, file, site_index: int, mutations: bool = True):
        tree = self.treeAt(site_index)
        tree.printToFile(file, mutations)

    def edgesAt(self, time):
        lineages = []
        for edge in self.edges():
            parent = self.parentNode(edge)
            child = self.childNode(edge)
            if self.nodeTime(child) <= time < self.nodeTime(parent):
                lineages.append(edge)
        return lineages
    
    def reduceToRelevantSiteIndices(self, leftIndex, rightIndex):
        self.reduceToRelevantSites(self.siteList_[leftIndex], self.siteList_[rightIndex])

    def reduceToRelevantSites(self, leftmostSite, rightmostSite):
        nodes = []
        for node in self.nodes():
            (time, isLeaf, bps) = self.nodes_[node]
            newBps = []
            for site, gene, index in bps:
                if site < leftmostSite:
                    newBp = (leftmostSite, gene, index)
                elif site > rightmostSite:
                    newBp = (rightmostSite, gene, index)
                else:
                    newBp = (site, gene, index)
                newBps.append(newBp)
            newBps = tuple(newBps)
            nodes.append((time, isLeaf, newBps))
        # nodes = self.nodes_.copy()
        edges = self.edges_.copy()
        # for edge in range(len(edges)):
        #     # siteMap = self.bottomSiteMap(edge).reduceToSites(leftmostSite, rightmostSite)
        #     # left = max(edges[edge][EDGE_L], leftmostSite)
        #     # right = min(edges[edge][EDGE_R], rightmostSite)
        #     edges[edge] = (edge[EDGE_P], edge[EDGE_C], edge[EDGE_I])
        gcs = list(filter(lambda gc: gc[GC_L] < rightmostSite and gc[GC_R] > leftmostSite, self.gcs_))
        muts = list(filter(lambda mut: leftmostSite <= mut[M_S] < rightmostSite, self.muts_))
        return Graph(nodes, edges, gcs, muts, siteList=self.siteList_)

    def span(self, edge):
        total = 0
        for gc, nextSiteMap in self.edgeSiteMaps(edge):
            if gc == None:
                prevTime = self.nodeTime(self.childNode(edge))
                siteMap = nextSiteMap
                continue
            else:
                time = self.gcTime(gc)
                total += (time - prevTime) * siteMap.span()
                siteMap = nextSiteMap
                prevTime = time
        return total
    
    def addRandomMutationToEdge(self, edge):
        x = random.random() * self.span(edge)
        for gc, nextSiteMap in self.edgeSiteMaps(edge):
            if gc == None:
                prevTime = self.nodeTime(self.childNode(edge))
                siteMap = nextSiteMap
                continue
            else:
                time = self.gcTime(gc)
                localSpan = (time - prevTime) * siteMap.span()
                if x < localSpan:
                    break
                x -= localSpan
                siteMap = nextSiteMap
                prevTime = time
        newTime = (prevTime + time) // 2
        newSite, newGene = siteMap.location(x)
        self.addMutation(edge, newSite, newGene, newTime)

    def addRandomMutation(self, includeRootEdge = False):
        edges = list(self.edgeObjects(includeRootEdge=includeRootEdge))
        spans = [self.span(edge) for edge in self.edges()]
        probs = [span / sum(spans) for span in spans]
        edge = random.choice(edges, p = probs)
        self.addRandomMutationToEdge(edge)
    
    def addRandomMutations(self, numMutations):
        for _ in range(numMutations):
            self.addRandomMutation()

    def clearMutations(self, siteRange):
        mutToRemove = set()
        for mut in self.muts():
            site = self.mutSite(mut)
            if siteRange[0] <= site < siteRange[1]:
                mutToRemove.add(mut)
        for i in range(len(self.muts_), -1, -1):
            if i in mutToRemove:
                self.muts_.pop(i)

    def addSystematicMutations(self, siteRange, numToAdd = 1):
        siteMin, siteMax = siteRange
        for edge in self.edges():
            if self.bottomSiteMap(edge).earliestSite() < siteMax and siteMin < self.bottomSiteMap(edge).latestSite():
                siteMaps = list(self.edgeSiteMaps(edge))
                for i in range(len(siteMaps)):
                    gc, siteMap = siteMaps[i]
                    if i == 0 and self.isLeaf(self.childNode(edge)): continue
                    if i == len(siteMaps)-1 and self.isRoot(self.parentNode(edge)) and siteMap.colorAtSite(siteMin).active_indices() == 1: continue
                    if gc != None and not self.gcExistsInSiteRange(gc, siteRange): continue
                    if i == 0:
                        time = self.nodeTime(self.childNode(edge))
                    else:
                        time = self.gcTime(gc)
                    if i+1 == len(siteMaps):
                        nextTime = self.nodeTime(self.parentNode(edge))
                    else:
                        nextGc, _ = siteMaps[i+1]
                        nextTime = self.gcTime(nextGc)
                    for color in siteMap.aggregateColor(siteMin, siteMax).monochrome_components():
                        for _ in range(numToAdd):
                            newSite = siteMin + random.random() * (siteMax - siteMin)
                            newTime = time + random.random() * (nextTime - time)
                            self.addMutation(edge, newSite, color.active_index(), newTime)

    def hasMutation(self, edge, site, gene):
        return len(list(filter(lambda mut: self.mutEdge(mut) == edge and \
                                           self.mutSite(mut) == site and \
                                           self.mutGene(mut) == gene, \
                                           self.muts()))) % 2 == 1

    def mutations(self, edge: int):
        return filter(lambda mut: self.mutEdge(mut) == edge, self.muts())
    
    def mutationsWithinRange(self, edge: int, left: float, right: float):
        return filter(lambda mut: self.mutEdge(mut) == edge and left <= self.mutSite(mut) < right, self.edgeMuts(edge))
    
    def mutationSiteIndex(self, mut: int):
        site = self.mutSite(mut)
        if site in self.siteList_:
            return self.siteList_.index(site)
        else:
            return None

    def mutationsFromMrcaToLeaf(self, node1, g1, node2, g2, site_index: int):
        site = self.siteList_[site_index]
        mrcaPair = self.mrca(node1, g1, node2, g2, site_index)
        if mrcaPair == None:
            count = 0
            for edge, color in self.edgesAbove(node1, C.Color.monochrome(g1), site_index):
                count += self.hasMutation(edge, site, color.active_index())
            return count
        else:
            mrca, _ = mrcaPair
            count = 0
            for edge, color in self.edgesNodeToNode(node1, C.Color.monochrome(g1), mrca, site_index):
                count += self.hasMutation(edge, site, color.active_index())
            return count
    
    def numLeaves(self):
        return len(self.leaves_)
    
    def edgeMutationSites(self, edge, color, left, right, site):
        # TODO: Not sure which direction we're going here
        assert False
        pass