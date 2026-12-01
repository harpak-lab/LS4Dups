import DupArg.Graph_ as G
import DupArg.TreePlus_ as T
import DupArg.SiteMap_ as S
import DupArg.Color_ as C

EDGE_ID = 0
SITEMAP = 1

class GraphGenerator:

    def __init__(self, siteMin = 0, siteMax = 1):
        self.nodes_ = []
        self.edges_ = []
        self.gcs_ = []
        self.muts_ = []
        self.siteMin_ = siteMin
        self.siteMax_ = siteMax
        self.handles_ = {} # A handle will consist of (edgeID, siteMap)
        self.nextHandle_ = 0
    
    def handleEdge(self, handle):
        return self.handles_[handle][EDGE_ID]
    
    def handleSiteMap(self, handle):
        return self.handles_[handle][SITEMAP]

        
    def defaultSiteMap(self):
        return S.SiteMap.colorOverRange(C.Color.all(), self.siteMin_, self.siteMax_)
    
    def createNewNode(self, time, isLeaf = 0, breakpoint = tuple([])):
        newNode = (time, isLeaf, breakpoint)
        self.nodes_.append(newNode)
        return len(self.nodes_) - 1
    
    def createNewEdge(self, parent, child, index, replace = None):
        newEdgeObj = (parent, child, index)
        if replace == None:
            self.edges_.append(newEdgeObj)
            return len(self.edges_) - 1
        else:
            self.edges_[replace] = newEdgeObj
            return replace
    
    def nextHandleKey(self):
        key = self.nextHandle_
        self.nextHandle_ += 1
        return key

    def createNewHandle(self, edgeID, siteMap, replace = None):
        if replace == None:
            key = self.nextHandleKey()
            self.handles_[key] = (edgeID, siteMap)
            return key
        else:
            self.handles_[replace] = (edgeID, siteMap)
            return replace
    
    def handleMostRecentNodeTime(self, handle):
        return self.nodes_[self.edges_[self.handleEdge(handle)][G.EDGE_C]][G.NODE_T]
        
    def deleteHandle(self, handle):
        del self.handles_[handle]

    def handles(self):
        return self.handles_.keys()
    
    def numHandles(self):
        return len(self.handles_)
    
    def checkCrossoverNodes(self):
        for node in range(len(self.nodes_)):
            bps = self.nodes_[node][2]
            parents = [edge for edge in self.edges_ if edge[1] == node]
            if len(parents) == 0:
                indices = []
            else:
                indices = list(set([0]+[index for _, _, index in bps]))
                indices.sort()
            if indices != list(range(len(indices))):
                return False
            found = [False] * len(indices)
            for edge in parents:
                found[edge[2]] = True
            if not all(found):
                return False
        return True

    def __capEdge(self, handle, time = None, parentNode = None, breakpoint = tuple([])):
        edge = self.handleEdge(handle)
        prevParent, prevChild, prevIndex = self.edges_[edge]
        assert prevParent == None
        nodeID = self.createNewNode(time, breakpoint=breakpoint) if parentNode == None else parentNode
        self.edges_[edge] = (nodeID, prevChild, prevIndex)
        if time != None:
            assert self.nodes_[nodeID][0] > self.nodes_[prevChild][0]
        return nodeID

    def leaf(self, time = 0):
        nodeID = self.createNewNode(time, 1)
        newSiteMap = self.defaultSiteMap()
        edgeID = self.createNewEdge(None, nodeID, 0)
        return self.createNewHandle(edgeID, newSiteMap)
    
    def leaves(self, numLeaves):
        return [self.leaf() for _ in range(numLeaves)]
    
    def mutate(self, handle, site, gene, time):
        if self.handleSiteMap(handle).contains(site, gene):
            newMut = (self.handleEdge(handle), site, gene, time)
            self.muts_.append(newMut)
        return handle

    def geneConvert(self, handle, left, right, source, dest, time):
        newGc = (left, right, time, self.handleEdge(handle), source, dest)
        self.gcs_.append(newGc)
        siteMap = self.handleSiteMap(handle)
        self.handles_[handle] = (self.handleEdge(handle), siteMap.geneConvert(left, right, source, dest))
        return handle
    
    def splitGc(self, gcObj, breakSite, breakGene):
        (left, right, time, _, source, dest) = gcObj
        siteMap = S.SiteMap.colorOverRange(C.Color.monochrome(dest), \
                                           left, right)
        siteMap1, siteMap2 = siteMap.split(breakSite, breakGene)
        gc1 = (*siteMap1.extantRange(), source, dest, time) if not siteMap1.is_empty() else None
        gc2 = (*siteMap2.extantRange(), source, dest, time) if not siteMap2.is_empty() else None
        return gc1, gc2

    def splitMut(self, mutObj, breakSite, breakGene):
        (_, site, gene, time) = mutObj
        leftBranch = (gene < breakGene) or (gene == breakGene and site < breakSite)
        mut1 = (site, gene, time) if leftBranch else None
        mut2 = (site, gene, time) if not leftBranch else None
        return mut1, mut2
    
    def splitExistingHandle(self, handle, breakSite, breakGene):
        """
        Terrible kludge function created to solve a very specific issue -- the initiation
        of a crossover on a length-0 handle, resulting in a node parent that occurs at the
        same time as its child. This causes down-the-line issues. So we prevent it here by
        replacing the existing handle with two handles, effectively as if we'd done a crossover
        with two parents from the start.
        
        The difficult part comes in handling the case of mutations and gene conversions already
        present on the branch, which is possible. We put all those in a list, and one by one
        map them to one or other branch, allowing for a "split" gene conversion in the (unlikely)
        case that the break site falls in the middle of a converted tract.
        """
        edge, _ = self.handles_[handle]
        child = self.edges_[edge][G.EDGE_C]
        gcs = list(filter(lambda gc: self.gcs_[gc][G.GC_E] == edge, range(len(self.gcs_))))
        muts = list(filter(lambda mut: self.muts_[mut][G.M_E] == edge, range(len(self.muts_))))
        bottomSiteMap = self.handleSiteMap(handle)
        bottomSiteMap1, bottomSiteMap2 = bottomSiteMap.split(breakSite, breakGene)
        edge1 = self.createNewEdge(None, child, 0, replace = edge)
        edge2 = self.createNewEdge(None, child, 1)
        time, isLeaf, bps = self.nodes_[child]
        bps = tuple(list(bps) + [(breakSite, breakGene, 1)])
        self.nodes_[child] = time, isLeaf, bps
        handle1 = self.createNewHandle(edge1, bottomSiteMap1, replace = handle)
        handle2 = self.createNewHandle(edge2, bottomSiteMap2)
        gcsAndMuts = list(map(lambda gc: (1, gc, self.gcs_[gc]), gcs)) + list(map(lambda mut: (0, mut, self.muts_[mut]), muts))
        # remove existing mutations and gene conversions
        gcsAndMuts.sort(key=lambda x: x[1], reverse=True)
        for x in gcsAndMuts:
            listToTakeFrom = self.gcs_ if x[0] == 1 else self.muts_
            listToTakeFrom.pop(x[1])
        # add new ones
        gcsAndMuts.sort(key=lambda x: (x[2][G.GC_T]) \
                        if x[0] == 1 else (x[2][G.M_T]))
        for x in gcsAndMuts:
            obj = x[2]
            edgeIndex = G.GC_E if x[0] == 1 else G.M_E
            splitFn = (self.splitGc if x[0] == 1 else self.splitMut)
            handleFn = (self.geneConvert if x[0] == 1 else self.mutate)
            assert obj[edgeIndex] == edge
            new1, new2 = splitFn(obj, breakSite, breakGene)
            if new1 != None:
                handleFn(handle1, *new1)
            if new2 != None:
                handleFn(handle2, *new2)
        return handle1, handle2

    def crossover(self, handle, breakSite, breakGene, time):
        siteMap = self.handleSiteMap(handle)
        if not siteMap.splitBy(breakSite, breakGene):
            return handle, None
        if self.handleMostRecentNodeTime(handle) == time:
            return self.splitExistingHandle(handle, breakSite, breakGene)
        assert isinstance(siteMap, S.SiteMap)
        leftSiteMap, rightSiteMap = siteMap.split(breakSite, breakGene)
        if not leftSiteMap.is_empty() and not rightSiteMap.is_empty():
            nodeID = self.__capEdge(handle, time, breakpoint=tuple([(breakSite, breakGene, 1)]))
            # edgeID = self.handleEdge(handle)
            # leftMin, leftMax = leftSiteMap.extantRange()
            # rightMin, rightMax = rightSiteMap.extantRange()
            newLeftEdge = self.createNewEdge(None, nodeID, 0)
            newRightEdge = self.createNewEdge(None, nodeID, 1)
            return self.createNewHandle(newLeftEdge, leftSiteMap, replace=handle), \
                self.createNewHandle(newRightEdge, rightSiteMap)
        elif leftSiteMap.is_empty():
            return None, handle
        elif rightSiteMap.is_empty():
            return handle, None
    
    def coalesce(self, handles, time):
        assert len(handles) > 1
        newNode = self.__capEdge(handles[0], time)
        for i in range(1, len(handles)):
            self.__capEdge(handles[i], parentNode=newNode)
        newSiteMap =  S.SiteMap.sum([self.handleSiteMap(handle) for handle in handles])
        # siteMin, siteMax = newSiteMap.extantRange()
        newEdge = self.createNewEdge(None, newNode, 0)
        newHandle = min(handles)
        for handle in handles:
            if handle != newHandle:
                self.deleteHandle(handle)
        return self.createNewHandle(newEdge, newSiteMap, replace=newHandle)
    
    def root(self, handle, time):
        if time == self.handleMostRecentNodeTime(handle):
            time += 1
        self.__capEdge(handle, time)
        self.deleteHandle(handle)

    def toGraph(self):
        assert self.numHandles() == 0
        return G.Graph(self.nodes_, self.edges_, self.gcs_, self.muts_)

class TreePlusGenerator(GraphGenerator):
 
    def __init__(self, updateTime = False): # , siteList, siteIndexMin, siteIndexMax):
        super().__init__(0, 1) #siteList[siteIndexMin] if siteIndexMin>=0 else 0, siteList[siteIndexMax] if siteIndexMax<len(siteList) else 1)
        # self.siteList_ = siteList
        # self.siteIndexMin_ = siteIndexMin
        # self.siteIndexMax_ = siteIndexMax
        self.currentTime_ = 0
        self.updateTimeAutonomously_ = updateTime

    def synchronizeTime(self, time):
        if time == None:
            time = self.currentTime_
        else:
            self.currentTime_ = time
        if self.updateTimeAutonomously_:
            time += 1
        self.currentTime_ = time
        return time
    
    def handleColor(self, handle):
        return super().handleSiteMap(handle).aggregateColor(self.siteMin_, self.siteMax_)

    def mutate(self, handle, site, gene, time = None):
        return super().mutate(handle, site, gene, self.synchronizeTime(time))

    def geneConvert(self, handle, source, dest, time = None):
        return super().geneConvert(handle, self.siteMin_, self.siteMax_, source, dest, self.synchronizeTime(time))

    def crossover(self, handle, time = None,  firstGeneMappedRight = 1):
        return super().crossover(handle, self.siteMin_, firstGeneMappedRight, self.synchronizeTime(time))

    def splitExistingHandle(self, handle):
        return super().splitExistingHandle(handle, 0, 1)
    
    def coalesce(self, handles, time = None):
        return super().coalesce(handles, time = self.synchronizeTime(time))
    
    def root(self, handle, time = None):
        super().root(handle, self.synchronizeTime(time))

    def createNewNode(self, time, isLeaf=0, breakpoint=tuple([])):
        if self.updateTimeAutonomously_ and time > self.currentTime_:
            print("Corphish just bought a whetstone for his knives. And made eye contact with you the whole time.")
        return super().createNewNode(time, isLeaf, breakpoint)

    def toTreePlus(self):
        while self.numHandles() > 0:
            handle = list(self.handles())[0]
            self.root(handle)
        assert self.numHandles() == 0
        return T.TreePlus(self.nodes_, self.edges_, self.gcs_, self.muts_) #, \
                            # siteList= siteList, #self.siteList_ if siteList==None else siteList, \
                            # alleleDict=None) siteMin= 0, siteMax= 1) #siteMin= self.siteIndexMin_, siteMax= self.siteIndexMax_)
