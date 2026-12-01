import DupArg.Graph_ as G
import DupArg.Parameters_ as Params
import DupArg.Color_ as C
import DupArg.SiteMap_ as S

class TreePlus(G.Graph):

    def __init__(self, nodeTable, edgeTable, gcTable, mutTable): #, siteList, alleleDict, siteMin, siteMax):
        super().__init__(nodeTable, edgeTable, gcTable, mutTable) #, siteList=siteList, alleleDict=alleleDict)
        # self.siteIndexMin_ = siteMin
        # self.siteIndexMax_ = siteMax
        self.initCaches()

    # def siteIndices(self):
    #     l = list(filter(lambda i: self.siteIndexMin_ <= i < self.siteIndexMax_, range(len(self.siteList_))))
    #     l.sort()
    #     return l
    
    # def sites(self):
    #     return [self.siteList_[i] for i in self.siteIndices()]

    # def minSiteIndex(self):
    #     return min(self.siteIndices())
    
    # def maxSiteIndex(self):
    #     return max(self.siteIndices())
    
    # def numPolymorphicSites(self):
    #     return len(self.siteIndices())

    def colorCountsAt(self, time):
        red = C.Color([True, False])
        blue = C.Color([False, True])
        purple = C.Color([True, True])
        counts = {red:0, blue:0, purple:0}
        for edge in self.edges():
            if self.nodeTime(self.childNode(edge)) <= time < self.nodeTime(self.parentNode(edge)):
                color = self.edgeColorAtTime(edge, time)
                counts[color] += 1
        return counts[purple], counts[red], counts[blue]

    def nodeObjects(self, order = "pre"):
        if order == "post" or order == "leaves first":
            return self.nodesPostOrder()
        elif order == "pre" or order == "root first":
            return self.nodesPreOrder()
        else:
            assert False

    def gcs(self):
        # minSite, maxSite = self.siteRange()
        # return list(filter(lambda gc: not self.gcMaxSite(gc) < minSite or self.gcMinSite(gc) >= maxSite, super().gcs()))
        return range(len(self.gcs_))

    def colorChanges(self):
        return list(filter(self.gcIsColorChange, self.gcs()))
    
    def gcIsColorChange(self, gc):
        edge = self.gcEdge(gc)
        prevColor = None
        for otherGc, color in self.edgeColors(edge):
            if prevColor != None and otherGc == gc:
                return (prevColor != color)
            prevColor = color
        return False

    def muts(self):
        # minSite, maxSite = self.siteRange()
        # return list(filter(lambda mut: minSite <= self.mutSite(mut) < maxSite, super().muts()))
        return super().muts()

    # def site(self):
    #     # if len(self.siteList_) == 0:
    #     #     return 0.5
    #     # return self.siteList_[self.siteIndex()]
    #     left, right = self.extantSiteRange()
    #     return (left + right) / 2

    # def siteIndex(self):
    #     left, right = self.extantSiteIndexRange()
    #     return (left + right) // 2
    
    # def extantSiteIndexRange(self):
    #     left, right = self.extantSiteRange()
    #     leftSiteIndices = [i for i in range(len(self.siteList_)) if self.siteList_[i] <= left]
    #     leftSiteIndex = max(leftSiteIndices) if len(leftSiteIndices) > 0 else -1
    #     rightSiteIndices = [i for i in range(len(self.siteList_)) if self.siteList_[i] >= right]
    #     rightSiteIndex = min(rightSiteIndices) if len(rightSiteIndices) > 0 else len(self.siteList_)
    #     return (leftSiteIndex, rightSiteIndex)

    # def siteRange(self):
    #     if len(self.siteList_) == 0:
    #         return (0,1)
    #     leftIndex, rightIndex = self.siteIndexRange()
    #     left = self.siteList_[leftIndex] if leftIndex >= 0 else 0
    #     right = self.siteList_[rightIndex] if rightIndex < len(self.siteList_) else 1
    #     return (left, right)

    # def siteIndexRange(self):
    #     return (self.siteIndexMin_, self.siteIndexMax_)

    def initCaches(self):
        self.nodeColorCache_ = {}
        self.bottomColorCache_ = {}
        self.topColorCache_ = {}
        self.leafPartitionCache_ = {}

    def nodeColor(self, node):
        if node in self.nodeColorCache_:
            return self.nodeColorCache_[node]
        if self.isLeaf(node):
            c = C.Color.all()
        else:
            children = self.children(node)
            colors = [self.topColor(child) for child in children]
            c = C.Color.sum(colors)
        self.nodeColorCache_[node] = c
        return c

    def bottomColor(self, edge): #, site = None, topColor = None):
        # if site == None:
        # #     site = self.site()
        # return super().bottomColor(edge, site, topColor)
        if edge in self.bottomColorCache_:
            return self.bottomColorCache_[edge]
        child = self.childNode(edge)
        childColor = self.nodeColor(child)
        bps = self.breakpoint(child)
        assert len(bps) <= 1
        if len(bps) == 0:
            startingColor = childColor
        else:
            site, gene, index = bps[0]
            assert site == 0
            assert index == 1
            startingColor = childColor.split(gene)[self.edgeIndex(edge)]
        self.bottomColorCache_[edge] = startingColor
        return startingColor
    
    def bottomColorFromTopColor(self, edge, topColor):
        colors = list(self.edgeColors(edge))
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

    
    def topColor(self, edge, startingColor = None):
        if (edge, startingColor) in self.topColorCache_:
            return self.topColorCache_[edge, startingColor]
        if startingColor == None:
            startingColor = self.bottomColor(edge)
        color = startingColor
        for gc in self.edgeGCs(edge):
            color = color.convert(self.gcSource(gc), self.gcDest(gc))
        self.topColorCache_[edge, startingColor] = color
        return color
            
    
    def edgeColors(self, edge, traverseDownBranch = False):
        if traverseDownBranch:
            otherList = list(self.edgeColors(edge))
            otherList.reverse()
            currentGc, currentColor = otherList[0]
            yield (None, currentColor)
            for nextGc, currentColor in otherList[1:]:
                yield (currentGc, currentColor)
                if nextGc == None:
                    break
                currentGc = nextGc
        else:
            color = self.bottomColor(edge)
            yield (None, color)
            for gc in self.edgeGCs(edge):
                newColor = color.convert(self.gcSource(gc), self.gcDest(gc))
                if newColor != color:
                    yield (gc, newColor)
                color = newColor

    def edgeGCs(self, edge, traverseDownBranch = False):
        gcs = list(filter(lambda gc: self.gcEdge(gc) == edge, self.gcs()))
        gcs.sort(key=self.gcTime, reverse=traverseDownBranch)
        return gcs

    # def nodeChildColor(self, node):
    #     return self.nodeChildSiteMap(node).colorAtSite(self.site())
    
    # def nodeParentColor(self, node):
    #     return self.nodeParentSiteMap(node).colorAtSite(self.site())
        
    def nodesPreOrder(self):
        nextNodes = [root for root in self.roots()]
        addedToQueue = set()
        removedFromQueue = set()
        while len(nextNodes) > 0:
            if all([self.nodeTime(node) is not None for node in nextNodes]):
                nextNodes.sort(key = self.nodeTime, reverse=True)
            currentNode = nextNodes.pop(0)
            removedFromQueue.add(currentNode)
            yield currentNode
            if len(self.children(currentNode)) > 0:
                childrenVisited = set()
                for branch in self.children(currentNode):
                    child = self.childNode(branch)
                    if child in childrenVisited:
                        continue
                    childrenVisited.add(child)
                    parentBranches = self.parents(child)
                    if all([self.parentNode(parentBranch) in removedFromQueue for parentBranch in parentBranches]):
                        if not child in addedToQueue:
                            nextNodes.append(child)
                            addedToQueue.add(child)

    def nodesPostOrder(self):
        nextNodes = [leaf for leaf in self.leaves_]
        addedToQueue = set()
        removedFromQueue = set()
        while len(nextNodes) > 0:
            if all([self.nodeTime(node) is not None for node in nextNodes]):
                nextNodes.sort(key = self.nodeTime, reverse=False)
            currentNode = nextNodes.pop(0)
            removedFromQueue.add(currentNode)
            yield currentNode
            if len(self.parents(currentNode)) > 0:
                parentsVisited = set()
                for branch in self.parents(currentNode):
                    parent = self.parentNode(branch)
                    if parent in parentsVisited:
                        continue
                    parentsVisited.add(parent)
                    childBranches = self.children(parent)
                    if all([self.childNode(childBranch) in removedFromQueue for childBranch in childBranches]):
                        if not parent in addedToQueue:
                            nextNodes.append(parent)
                            addedToQueue.add(parent)

    def mutations(self, edge: int):
        # left, right = self.siteRange()
        return super().mutationsWithinRange(edge, 0, 1)

    def mutationsAt(self, leaf_index: int):
        assert False # edgeMutationSites not yet implemented
        mutationsList = []
        for color in C.Color.monochrome_components(C.Color.all()):
            mutations = set()
            for edge, currentColor in self.edgesAbove(leaf_index, color):
                mutations ^= self.edgeMutationSites(edge, currentColor, self.siteIndexMin_, self.siteIndexMax_)
            mutationsList.append(mutations)
        return mutationsList
        
    def depth(self):
        import numpy as np
        if len(self.roots()) > 1:
            return np.inf
        elif len(self.roots()) < 1:
            return 0
        root = self.roots()[0]
        while not self.isLeaf(root):
            if self.nodeColor(root).active_indices() > 1:
                return np.inf
            if len(self.children(root)) < 1:
                return 0
            elif len(self.children(root)) > 1:
                return self.nodeTime(root)
            edge = self.children(root)[0]
            for gc, color in self.edgeColors(edge, traverseDownBranch=True):
                if color.active_indices() > 1:
                    return self.gcTime(gc)
            root = self.childNode(edge)
        return 0
    
    def totalBranchLength(self):
        depth = self.depth()
        total = 0
        for edge in self.edges():
            childTime = min(self.nodeTime(self.childNode(edge)), depth)
            prevTime = None
            prevColor = None
            for gc, color in list(self.edgeColors(edge)) + [(self.parentNode(edge), None)]:
                if prevColor == None:
                    endTime = childTime
                elif color == None:
                    endTime = min(self.nodeTime(gc), depth)
                else:
                    endTime = min(self.gcTime(gc), depth)
                if prevColor != None:
                    total += prevColor.active_indices() * (endTime - prevTime)
                prevTime = endTime
                prevColor = color
        return total

    def mrca(self, leaf_index1, gene_index1, leaf_index2, gene_index2):
        if (leaf_index1, gene_index1) == (leaf_index2, gene_index2):
            return (0, self.leaves_[leaf_index1])
        leaf1 = self.leaves_[leaf_index1]
        color1 = C.Color.monochrome(gene_index1)
        leaf2 = self.leaves_[leaf_index2]
        color2 = C.Color.monochrome(gene_index2)
        candidates = list(self.nodesAbove(leaf1, color1))
        for indicator, node, color in self.nodesAbove(leaf2, color2):
            if (indicator, node, color) in candidates:
                return (indicator, node)
        return None
    
    def mrcaTime(self, leaf_index1, gene_index1, leaf_index2, gene_index2):
        result = self.mrca(leaf_index1, gene_index1, leaf_index2, gene_index2)
        if result == None:
            return None
        else:
            return self.nodeOrGcTime(*result)
    
    def nodeOrGcTime(self, indicator, node):
        return self.nodeTime(node) if indicator == 0 else self.gcTime(node)
    
    def nodesAbove(self, node: int, color: C.Color):
        currentPseudoLineageColor = color
        for edge, edgeStartingColor in self.edgesAbove(node, color):
            currentPseudoLineageColor = edgeStartingColor * currentPseudoLineageColor
            currentEdgeColor = self.bottomColor(edge)
            for gc, intermediateColor in self.edgeColors(edge):
                if gc != None and intermediateColor != currentPseudoLineageColor:
                    yield (1, gc, intermediateColor)
                    currentPseudoLineageColor = intermediateColor
                    currentEdgeColor = intermediateColor
                elif gc != None and intermediateColor != currentEdgeColor:
                    yield (1, gc, intermediateColor)
                    currentEdgeColor = intermediateColor
            ancestor = self.parentNode(edge)
            yield (0, ancestor, currentPseudoLineageColor)

    def edgesAbove(self, node: int, color: C.Color):
        assert color.active_indices() == 1
        currentNode = node
        while currentNode != None:
            edges = self.parents(currentNode)
            # assert len(edges) < 2
            if len(edges) == 0:
                currentNode = None
            else:
                edge = self.parentOfColor(currentNode, color)
                color = self.bottomColor(edge) * color
                yield edge, color
                currentNode = self.parentNode(edge)
                color = self.topColor(edge, startingColor=color)
    
    # def nodeColor(self, node):
    #     if self.isLeaf(node):
    #         return C.Color.all()
    #     else:
    #         return C.Color.sum([self.topColor(edge) for edge in self.children(node)])
    
    def gcColor(self, gc):
        edge = self.gcEdge(gc)
        for (otherGc, color) in self.edgeColors(edge):
            if otherGc == gc:
                return color
        # Should have been found
        assert False

    def childrenOfColor(self, node, color):
        return filter(lambda edge: color <= self.topColor(edge), self.children(node))

    def topology(self):
        r = []
        for root in self.roots():
            r.append(self.topologyHelper(root, self.nodeColor(root)))
        return tuple(r)

    def topologyHelper(self, node, color):
        if color.active_indices() > 1:
            return tuple([self.topologyHelper(node, monoColor) for monoColor in color.monochrome_components()])
        if len(self.children(node)) == 0:
            return "{}_{}".format(self.leaves_.index(node), color.active_index())
        r = []
        assert color <= self.nodeColor(node)
        for childEdge in self.childrenOfColor(node, color):
            child = self.childNode(childEdge)
            r.append(self.topologyHelper(child, self.bottomColorFromTopColor(childEdge, topColor=color)))
        return tuple(r)

    def restrictMutations(self, edge, siteList, siteIndexMin, siteIndexMax, inclusive=False):
        siteMin = siteList[siteIndexMin] if siteIndexMin >= 0 else 0
        siteMax = siteList[siteIndexMax] if siteIndexMax < len(siteList) else 1
        if inclusive:
            inclusionCriterion = lambda mut: self.mutEdge(mut) != edge or siteMin <= self.mutSite(mut) <= siteMax
        else:
            inclusionCriterion = lambda mut: self.mutEdge(mut) != edge or siteMin <= self.mutSite(mut) < siteMax
        self.muts_ = list(map(self.muts_.__getitem__, \
                              filter(inclusionCriterion, self.muts())))
        
    def restrictGCs(self, edge, siteList, siteIndexMin, siteIndexMax):
        siteMin = siteList[siteIndexMin] if siteIndexMin >= 0 else 0
        siteMax = siteList[siteIndexMax] if siteIndexMax < len(siteList) else 1
        self.gcs_ = list(map(self.gcs_.__getitem__, \
                              filter(lambda gc: self.gcEdge(gc) != edge \
                              or (siteMin <= self.gcMaxSite(gc) and self.gcMinSite(gc) < siteMax), self.gcs())))

    def alterGcExtent(self, gc, siteList, siteIndexMin, siteIndexMax):
        (_, _, t, e, s, d) = self.gcs_[gc]
        l = siteList[siteIndexMin] if siteIndexMin >= 0 else 0
        r = siteList[siteIndexMax] if siteIndexMax < len(siteList) else 1
        self.gcs_[gc] = (l, r, t, e, s, d)

    def alterSiteMinMax(self, siteList, siteIndexMin, siteIndexMax):
        # self.siteIndexMin_ = siteIndexMin
        # self.siteIndexMax_ = siteIndexMax
        for edge in self.edges():
            self.restrictMutations(edge, siteList, siteIndexMin, siteIndexMax-1, inclusive=True)
            self.restrictGCs(edge, siteList, siteIndexMin, siteIndexMax)
        for gc in self.gcs():
            self.alterGcExtent(gc, siteList, siteIndexMin, siteIndexMax)
        return self
    
    def leafPartition(self, fullEdge, universal = None):
        # TODO: This is the same fucking thing as the derived vector, dumbass! -Corphish
        if fullEdge in self.leafPartitionCache_:
            return self.leafPartitionCache_[fullEdge]
        edge, gene, time = fullEdge
        if universal == None:
            universal = set()
            for i in range(len(self.leaves_)):
                for primaryColor in C.Color.all().monochrome_components():
                    universal.add((i, primaryColor.active_index()))
        outgroup = universal.copy()
        ingroup = set()
        child = self.fullTreeEdgeChild(fullEdge)
        childEdges = self.fullTreeNodeChildren(child)
        if len(childEdges) == 0:
            isGc, node, gene = child
            assert isGc == 0
            element = (self.leaves_.index(node), gene)
            ingroup.add(element)
            outgroup.remove(element)
        else:
            for childEdge in childEdges:
                newElements, _ = self.leafPartition(childEdge, universal)
                outgroup -= newElements
                ingroup = ingroup.union(newElements)
        self.leafPartitionCache_[fullEdge] = (ingroup, outgroup)
        return ingroup, outgroup
    
    def noGeneConversion(self):
        nodeColor = {}
        edgeColor = {}
        for node in self.nodesPostOrder():
            if self.isLeaf(node):
                nodeColor[node] = C.Color.all()
            else:
                nodeColor[node] = C.Color.sum([edgeColor[edge] for edge in self.children(node)])
            parents = self.parents(node)
            if len(parents) > 1:
                parentColors = [C.Color.none()] * len(parents)
                for color in nodeColor[node].monochrome_components():
                    foundParent = False
                    for i in range(len(parents)):
                        if self.bottomColor(parents[i]) >= color:
                            parentColors[i] += color
                            foundParent = True
                            break
                    if not foundParent:
                        parentColors[0] += color
                for parent, parentColor in zip(parents, parentColors):
                    edgeColor[parent] = parentColor
            elif len(parents) == 1:
                edgeColor[parents[0]] = nodeColor[node]
        newEdges = [(l, r, p, c, S.SiteMap.colorOverRange(edgeColor[i], l, r)) for (l, r, p, c, _), i in zip(self.edges_, self.edges())]
        return TreePlus(self.nodes_, newEdges, [], self.muts_) #, self.siteList_, self.siteIndexMin_, self.siteIndexMax_)

    def childrenIgnoringGeneConversion(self, node):
        edges = self.children(node)
        for edge in edges:
            yield self.childNode(edge)

    def derivedVector(self, node, color = C.Color.all()): #  = C.Color.all(), stripGeneConversions = True):
        if (node, color) in self.derivedVectorCache_:
            return self.derivedVectorCache_[(node, color)]
        elif all([(node, mono) in self.derivedVectorCache_ for mono in color.monochrome_components()]):
            vectors = [self.derivedVectorCache_[(node, mono)] for mono in color.monochrome_components()]
            vector = [any([v[i] for v in vectors]) for i in range(self.numLeaves() * Params.NUM_GENES)]
            self.derivedVectorCache_[(node, color)] = vector
            return vector
        vector = [False] * self.numLeaves() * Params.NUM_GENES
        if len(self.children(node)) == 0:
            leaf_index = self.leaves().index(node)
            for mono in color.monochrome_components():
            # gene_index = color.active_index()
                gene_index = mono.active_index()
                vector[Params.NUM_GENES * leaf_index + gene_index] = True
        else:
            childNodes = [self.childNode(branch) for branch in self.children(node)]
            childColors = [self.bottomColorFromTopColor(branch, topColor=color * self.topColor(branch)) for branch in self.children(node)]
            vectors = [self.derivedVector(childNode, childColor) for childNode, childColor in zip(childNodes, childColors)]
            for leaf_index in range(len(self.leaves())):
                for gene_index in range(Params.NUM_GENES):
                    index = Params.NUM_GENES * leaf_index + gene_index
                    vector[index] = any([v[index] for v in vectors])
        self.derivedVectorCache_[(node, color)] = vector
        return vector
    
    # def derivedVector(self, fullNode):
    #     if fullNode in self.derivedVectorCache_:
    #         return self.derivedVectorCache_[fullNode]
    #     vector = [False] * self.numLeaves() * Params.NUM_GENES
    #     isGc, node, gene = fullNode
    #     if self.isLeaf(node):
    #         index = Params.NUM_GENES * self.leaves_.index(node) + gene
    #         vector[index] = True
    #     else:
    #         for childBranch in self.fullTreeNodeChildren(fullNode):
    #             child = self.fullTreeEdgeChild(childBranch)
    #             childVector = self.derivedVector(child)
    #             for index in range(len(vector)):
    #                 vector[index] |= childVector[index]
    #     self.derivedVectorCache_[fullNode] = vector
    #     return vector

    
    def monochromeBranches(self):
        for edge in self.edges():
            for color, time in self.monochromeSubbranches(edge):
                yield (edge, color, time)
    
    def monochromeSubbranches(self, edge):
        nextTimeIterator = self.edgeColors(edge)
        next(nextTimeIterator)
        for gc, fullColor in self.edgeColors(edge):
            time = self.nodeTime(self.childNode(edge)) if gc == None else self.gcTime(gc)
            nextObj = next(nextTimeIterator, None)
            if nextObj != None:
                nextGc, _ = nextObj
                nextTime = self.gcTime(nextGc)
            else:
                nextTime = self.nodeTime(self.parentNode(edge))
            time = (time + nextTime) // 2
            for color in fullColor.monochrome_components():
                yield (color, time)

    # def edgeGCs(self, edge, site = None, siteRange = None, traverseDownBranch=False, onlyColorChanges=True):
    #     if siteRange is None:
    #         siteRange = self.siteRange()
    #     if onlyColorChanges:
    #         return super().edgeGCsOnlyColorChanges(edge, siteRange = siteRange, traverseDownBranch=traverseDownBranch, onlyColorChanges=onlyColorChanges)
    #     else:
    #         return super().simpleEdgeGCs(edge, siteRange = siteRange, traverseDownBranch=traverseDownBranch, onlyColorChanges=onlyColorChanges)
    
    def edgeGcAndMut(self, edge, traverseDownBranch=False):
        return super().edgeGcAndMut(edge, traverseDownBranch=traverseDownBranch)

    def nextNodeTime(self, edge, time):
        gcs = list(filter(lambda gc: self.gcTime(gc) > time, self.edgeGCs(edge)))
        if len(gcs) == 0:
            return self.nodeTime(self.parentNode(edge))
        else:
            return self.gcTime(gcs[0])
        
    def prevNodeTime(self, edge, time):
        gcs = list(filter(lambda gc: self.gcTime(gc) < time, self.edgeGCs(edge)))
        if len(gcs) == 0:
            return self.nodeTime(self.childNode(edge))
        else:
            return self.gcTime(gcs[-1])
        
    def edgeColorAtTime(self, edge, time):
        startTime = self.nodeTime(self.childNode(edge))
        if time < startTime:
            return None
        prevColor = self.bottomColor(edge)
        for gc, color in self.edgeColors(edge):
            if (self.gcTime(gc) if gc != None else startTime) > time:
                return prevColor
            prevColor = color
        endTime = self.nodeTime(self.parentNode(edge))
        if time >= endTime:
            return None
        return prevColor
        
    def parentOfColor(self, node, color):
        edges = self.parents(node)
        edges = list(filter(lambda edge: color <= self.bottomColor(edge), edges))
        assert len(edges) <= 1
        if len(edges) == 0:
            return None
        else:
            return edges[0]
        
    def numCrossovers(self):
        count = 0
        for node in self.nodes():
            if len(self.parents(node)) > 0:
                count += 1
        return count
    
    def numConversions(self):
        count = 0
        for gc in self.gcs():
            if self.gcIsColorChange(gc):
                count += 1
        return count

NODE_IS_GC = 0
NODE_NODE = 1
NODE_GENE = 2

EDGE_EDGE = 0
EDGE_GENE = 1
EDGE_TIME = 2

class FullTree:

    def __init__(self, tree: TreePlus):
        self.tree_ = tree

    def isGc(self, node):
        return node[NODE_IS_GC] == 1
    
    def treeNode(self, node):
        return node[NODE_NODE]
    
    def nodeGene(self, node):
        return node[NODE_GENE]
    
    def nodeColor(self, node):
        return C.Color.monochrome(self.nodeGene(node))

    def treeEdge(self, edge):
        return edge[EDGE_EDGE]
    
    def edgeGene(self, edge):
        return edge[EDGE_GENE]
    
    def edgeTime(self, edge):
        return edge[EDGE_TIME]
    
    def nodeTime(self, node):
        if self.isGc(node):
            return self.tree_.gcTime(self.treeNode(node))
        else:
            return self.tree_.nodeTime(self.treeNode(node))
        
    def parent(self, node):
        if self.isGc(node):
            v = self.treeNode(node)
            edge = self.tree_.gcEdge(v)
            if self.nodeGene(node) == self.tree_.gcDest(v):
                return None
            currentTime = self.tree_.gcTime(v)
            nextTime = self.tree_.nextNodeTime(edge, currentTime)
            time = (currentTime + nextTime) // 2
            return (edge, self.nodeGene(node), time)
        else:
            v = self.treeNode(node)
            parents = self.tree_.parents(v)
            validParents = list(filter(lambda edge: self.nodeColor(node) <= self.tree_.bottomColor(edge), parents))
            assert len(validParents) <= 1
            if len(validParents) == 0:
                return None
            else:
                parent = validParents[0]
                currentTime = self.tree_.nodeTime(v)
                nextTime = self.tree_.nextNodeTime(parent, currentTime)
                time = (currentTime + nextTime) // 2
                return (parent, self.nodeGene(node), time)

    def children(self, node):
        # isGc, node, gene = fullNode
        v = self.treeNode(node)
        gene = self.nodeGene(node)
        if self.isGc(node):
            edge = self.tree_.gcEdge(v)
            if gene == self.tree_.gcDest(v):
                return
            if gene == self.tree_.gcSource(v):
                genes = [self.tree_.gcSource(v), self.tree_.gcDest(v)]
            for gene in genes:
                currentTime = self.tree_.gcTime(v)
                prevTime = self.tree_.prevNodeTime(edge, currentTime)
                time = (currentTime + prevTime) // 2
                if C.Color.monochrome(gene) <= self.tree_.edgeColorAtTime(edge, time):
                    yield (edge, gene, time)
        else:
            children = self.tree_.children(v)
            activeColor = C.Color.monochrome(gene)
            for child in children:
                currentTime = self.tree_.nodeTime(v)
                prevTime = self.tree_.prevNodeTime(child, currentTime)
                time = (currentTime + prevTime) // 2
                for color in (self.tree_.edgeColorAtTime(child, time) * activeColor).monochrome_components():
                    yield (child, color.active_index(), time)

    def parentNode(self, fullEdge):
        edge, gene, time = fullEdge
        while True:
            gcs = list(filter(lambda gc: self.tree_.gcTime(gc) > time, self.tree_.edgeGCs(edge)))
            while len(gcs) > 0:
                gc = gcs.pop(0)
                newGene = C.Color.monochrome(gene).convert(self.tree_.gcSource(gc), self.tree_.gcSource(gc)).active_index()
                if newGene != gene:
                    return 1, gc, newGene
            nextNode = self.tree_.parentNode(edge)
            siblings = list(filter(lambda x: x != edge, self.tree_.children(nextNode)))
            siblingColor = C.Color.sum([self.tree_.topColor(sibling) for sibling in siblings])
            color = C.Color.monochrome(gene)
            if color <= siblingColor:
                return 0, nextNode, gene
            else:
                edge = self.tree_.parentOfColor(nextNode, color)
                if edge == None:
                    return 0, nextNode, gene
                else:
                    time = self.tree_.nodeTime(nextNode)

    def childNode(self, fullEdge):
        edge, gene, time = fullEdge
        while True:
            gcs = list(filter(lambda gc: self.tree_.gcTime(gc) <= time, self.tree_.simpleEdgeGCs(edge)))
            while len(gcs) > 0:
                gc = gcs.pop(-1)
                assert gene != self.tree_.gcDest(gc)
                if self.tree_.gcSource(gc) == gene:
                    return (1, gc, gene)
            prevNode = self.tree_.childNode(edge)
            children = list(filter(lambda child: C.Color.monochrome(gene) <= self.tree_.topColor(child), self.tree_.children(prevNode)))
            if len(children) > 1 or len(children) == 0:
                return (0, prevNode, gene)
            else:
                edge = children[0]
                time = self.tree_.nodeTime(prevNode)
    
    def roots(self):
        for root in self.tree_.roots():
            for color in self.tree_.nodeColor(root).monochrome_components():
                yield (0, root, color.active_index())



    def nodes(self, order = "pre"):
        for fullRoot in self.roots():
            for fullNode in self.nodesHelper(fullRoot, order):
                yield fullNode


    def nodesHelper(self, fullNode, order):
        if order == "pre":
            yield fullNode
        for branch in self.children(node):
            child = self.childNode(branch)
            for node in self.nodesHelper(child, order):
                yield node
        if order == "post":
            yield fullNode

    def edges(self, order = "pre"):
        for fullRoot in self.roots():
            for childBranch in self.children(fullRoot):
                for edge in self.edgesHelper(childBranch, order):
                    yield edge

    def edgesHelper(self, fullEdge, order):
        if order == "pre":
            yield fullEdge
        child = self.childNode(fullEdge)
        for childEdge in self.children(child):
            for edge in self.edgesHelper(childEdge, order):
                yield edge
        if order == "post":
            yield fullEdge

    def addMutation(self, fullEdge, site_index):
        edge, gene_index, time = fullEdge
        self.tree_.addMutation(edge, site_index, gene_index, time)

    def leafPartition(self, fullEdge):
        s = self.leafPartitionHelper(fullEdge)
        complement = set()
        for leaf in self.leaves():
            l = self.leafTuple(leaf)
            if l not in s:
                complement.add(l)
        return s, complement

    def leafPartitionHelper(self, fullEdge):
        return self.leafPartitionHelperFromNode(self.childNode(fullEdge))

    def leafPartitionHelperFromNode(self, fullNode):
        children = list(self.children(fullNode))
        if len(children) == 0:
            return set([self.leafTuple(fullNode)])
        else:
            s = set()
            for child in children:
                s |= self.leafPartitionHelper(child)
            return s

    def leaves(self):
        l = []
        for leaf in self.tree_.leaves():
            for gene in range(Params.NUM_GENES):
                l.append( (0, leaf, gene) )
        return l

    def leafTuple(self, leaf):
        # The goal here is to output a value in the same
        # format as the sets output by leaf partition use,
        # so that we can check for inclusion in that set
        isGc = self.isGc(leaf)
        node = self.treeNode(leaf)
        gene = self.nodeGene(leaf)
        assert not isGc
        assert self.tree_.isLeaf(node)
        return (self.tree_.leafIndex(node), gene)