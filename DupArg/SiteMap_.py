from math import inf, floor
import DupArg.Color_ as C
import DupArg.Parameters_ as Params

TEST = True

class SiteMap:

    #
    # Constructors
    #

    def __init__(self, intervals, cleanFirst = False):
        # Example:
        # [(0, R), (0.3, B), (0.7, P), (0.9, W)]
        # We will maintain the convention that the first entry must
        # always begin at 0 (even if it is "blank")
        if cleanFirst:
            intervals = SiteMap.clean(intervals)
        first = True
        lastStart = -1
        lastColor = None
        for interval in intervals:
            assert type(interval) == tuple and len(interval) == 2, \
                "Interval %s is not a 2-element tuple" % str(interval)
            start, color = interval
            assert isinstance(start, (int, float)) and type(color) == C.Color, \
                "Interval %s components are not of type (float, DupArgColor)" % str(interval)
            if first:
                assert start == 0, "Interval %s does not begin with 0" % str(interval)
                first = False
            else:
                assert 0 <= start < 1,  "Interval start %.2f out of range [0,1)" % start
                assert lastStart < start, "Interval start %.2f does not follow prior interval start %.2f" % (lastStart, start)
                assert lastColor != color, "Redundancy in interval: two adjacent intervals of color %s" % str(color)
            lastStart = start
            lastColor = color
        self.intervals_ = intervals

    @staticmethod
    def full():
        return SiteMap([(0, C.Color.all())])
    
    @staticmethod
    def empty():
        return SiteMap([(0, C.Color.none())])
    
    @staticmethod
    def fullInRange(leftSite = 0, rightSite = 1):
        if leftSite >= rightSite:
            return SiteMap.empty()
        else:
            return SiteMap.colorOverRange(C.Color.all(), leftSite, rightSite)
    
    @staticmethod
    def colorOverRange(color, leftSite = 0, rightSite = 1):
        intervals = []
        if leftSite > 0:
            intervals.append((0,C.Color.none()))
        intervals.append((leftSite, color))
        if rightSite < 1:
            intervals.append((rightSite, C.Color.none()))
        return SiteMap(intervals)

    #
    # Accessor
    #

    def intervals(self, ends = False):
        if not ends:
            return self.intervals_
        else:
            starts = [start for start, _ in self.intervals_]
            colors = [color for _, color in self.intervals_]
            ends = [self.intervals_[i+1][0] for i in range(len(self.intervals_) - 1)] + [1]
            return [(starts[i], ends[i], colors[i]) for i in range(len(self.intervals_))]

    #
    # Iterator
    #

    def components(self):
        for (start, end, color) in self.intervals(ends = True):
            for c in color.monochrome_components():
                yield SiteMap.colorOverRange(color = c, leftSite=start, rightSite=end)

    #
    # Arithmetic
    #

    def split(self, breakSite, breakGene):
        if breakGene != floor(breakGene):
            breakGene = floor(breakGene)
            breakSite = 1
        if (breakSite, breakGene) == (1,Params.NUM_GENES-1):
            return self, SiteMap.empty()
        elif (breakSite, breakGene) == (0,0):
            return SiteMap.empty(), self
        leftSiteMap = []
        rightSiteMap = []
        currentIndex = -1
        passedBreakSite = False
        while currentIndex < len(self.intervals_) or not passedBreakSite:
            # Advance pointer
            if currentIndex + 1 >= len(self.intervals_):
                if passedBreakSite:
                    break
                else:
                    currentSite = breakSite
                    passedBreakSite = True
            else:
                nextSite, nextColor = self.intervals_[currentIndex + 1]
                if not passedBreakSite and breakSite <= nextSite:
                    currentSite = breakSite
                    passedBreakSite = True
                    if breakSite == nextSite:
                        currentIndex += 1
                        currentColor = nextColor
                else:
                    currentIndex += 1
                    currentSite = nextSite
                    currentColor = nextColor
            # Add next interval
            leftColor = currentColor.before(breakGene, inclusive=not passedBreakSite)
            rightColor = currentColor.after(breakGene, inclusive=passedBreakSite)
            if len(leftSiteMap) == 0 or leftSiteMap[-1][1] != leftColor:
                leftSiteMap.append((currentSite, leftColor))
            if len(rightSiteMap) == 0 or rightSiteMap[-1][1] != rightColor:
                rightSiteMap.append((currentSite, rightColor))
        
        return SiteMap(leftSiteMap, cleanFirst = True), SiteMap(rightSiteMap, cleanFirst = True)
    
    def splitByList(self, breakpointIterator):
        siteMaps = [self]
        # left, right = self, SiteMap.empty()
        current = 0
        bps = list(breakpointIterator)
        bps.sort(key = lambda x: (x[1], x[0])) # sort by gene first then site, but site is first in pair
        for breakpoint in bps:
            site, gene, index = breakpoint
            while index >= len(siteMaps):
                siteMaps.append(SiteMap.empty())
            newLeft, newRight = siteMaps[current].split(site, gene)
            siteMaps[current] = newLeft
            current = index
            siteMaps[current] += newRight
        return tuple(siteMaps)

    def aggregateNumLineages(self):
        s = 0
        for start, end, color in self.intervals(ends = True):
            s += color.active_indices() * (end - start)
        return s

    def aggregateColor(self, leftSite = 0, rightSite = 1):
        colors = []
        pointer = 0
        while pointer + 1 < len(self.intervals_) and self.intervals_[pointer + 1][0] <= leftSite:
            pointer += 1
        if self.intervals_[pointer][0] == leftSite and self.intervals_[pointer][0] < rightSite:
            colors.append(self.intervals_[pointer][1])
        while pointer + 1 < len(self.intervals_) \
                and self.intervals_[pointer][0] < rightSite \
                and self.intervals_[pointer + 1][0] <= rightSite:
            colors.append(self.intervals_[pointer][1])
            pointer += 1
        if self.intervals_[pointer][0] < rightSite:
            colors.append(self.intervals_[pointer][1])
        return C.Color.sum(colors)

    def splitBy(self, site, gene):
        beforeColor = self.aggregateColor(0, site)
        afterColor = self.aggregateColor(site, 1)
        totalColor = beforeColor + afterColor
        before = False
        after = False
        for geneIndex in range(Params.NUM_GENES):
            if geneIndex < gene:
                # The intention of this clause is that
                # a split has occurred if the breakpoint occurs
                # in the second gene and there is ANY red
                # in the overall gene, not solely after
                # the breakpoint's equivalent position in the first gene.
                # So for instance {(0-0.5, neither gene), (0.5-1, both genes)} is split by
                # a break at (0.3, second gene) even though color only occurs
                # "after" 0.3 in the aggregate view
                if totalColor.on_at(geneIndex):
                    before = True
            elif geneIndex == gene:
                if beforeColor.on_at(geneIndex):
                    before = True
                if afterColor.on_at(geneIndex):
                    after = True
            elif geneIndex > gene:
                if totalColor.on_at(geneIndex):
                    after = True
        return before and after

    def colorAtSite(self, site):
        pointer = 0
        while pointer + 1 < len(self.intervals_) and self.intervals_[pointer + 1][0] <= site:
            pointer += 1
        assert self.intervals_[pointer][0] <= site and (pointer + 1 >= len(self.intervals_) or self.intervals_[pointer + 1][0] > site), "Unknown site map format error: %s" % str(self.intervals_)
        return self.intervals_[pointer][1]
    
    def colorJustBeforeSite(self, site):
        pointer = 0
        while pointer + 1 < len(self.intervals_) and self.intervals_[pointer + 1][0] <= site:
            pointer += 1
        assert self.intervals_[pointer][0] <= site and (pointer + 1 >= len(self.intervals_) or self.intervals_[pointer + 1][0] > site), "Unknown site map format error: %s" % str(self.intervals_)
        if self.intervals_[pointer][0] < site:
            return self.intervals_[pointer][1]
        elif pointer == 0:
            return C.Color.none()
        else:
            return self.intervals_[pointer-1][1]
    
    def earliestSite(self, colorMatch = C.Color.all()):
        for start, color in self.intervals_:
            if (color * colorMatch) > C.Color.none():
                return start
        return 1
    
    def earliestSiteUncollapsed(self):
        totalColor = self.aggregateColor()
        for index in range(Params.NUM_GENES):
            if totalColor.on_at(index):
                return (self.earliestSite(colorMatch=C.Color.monochrome(index)), index)
        return (1, Params.NUM_GENES-1)
    
    def latestSite(self):
        for i in range(len(self.intervals_)-1,-1,-1):
            start, color = self.intervals_[i]
            if color > C.Color.none():
                return 1 if i + 1 == len(self.intervals_) else self.intervals_[i+1][0]
        return 0
    
    def extantRange(self):
        left = self.earliestSite()
        right = self.latestSite()
        if left < right:
            return (left, right)
        else:
            return None

    def contains(self, site, gene = None):
        if gene == None:
            return self.colorAtSite(site) > C.Color.none()
        else:
            return self.colorAtSite(site).on_at(gene)
    
    def on_before(self, site, gene):
        colorBefore = self.aggregateColor(rightSite=site)
        colorAfter = self.aggregateColor(leftSite=site)
        return any([colorBefore.on_at(i) for i in range(0, gene+1)]) or \
               any([colorAfter.on_at(i) for i in range(0, gene)])

    def on_after(self, site, gene):
        colorBefore = self.aggregateColor(rightSite=site)
        colorAfter = self.aggregateColor(leftSite=site)
        return any([colorBefore.on_at(i) for i in range(gene+1, Params.NUM_GENES)]) or \
               any([colorAfter.on_at(i) for i in range(gene, Params.NUM_GENES)])
    
    def is_empty(self):
        return self.aggregateColor().is_none()
    
    def is_full(self):
        return self == SiteMap.full()
    
    def no_empty_intervals(self):
        for _, color in self.intervals_:
            if color.is_none():
                return False
        return True
    
    def geneConvert(self, tractStart, tractEnd, sourceGene, destGene):
        """
        This is to be used for gene conversion when moving backwards in time.
        self is the siteMap BELOW gene conversion, return is ABOVE gene conversion
        """
        intervals = self.intervals_.copy()
        pointer = 0
        while pointer + 1 < len(intervals) and intervals[pointer + 1][0] <= tractStart:
            pointer += 1
        intervalStart, intervalColor = intervals[pointer]
        if intervalStart < tractStart:
            pointer += 1
            intervals.insert(pointer, (tractStart, intervalColor))
        while pointer + 1 < len(intervals) and intervals[pointer + 1][0] <= tractEnd:
            intervalStart, intervalColor = intervals[pointer]
            newColor = intervalColor.convert(sourceGene, destGene)
            intervals[pointer] = (intervalStart, newColor)
            pointer += 1
        intervalStart, intervalColor = intervals[pointer]
        nextIntervalStart = intervals[pointer + 1][0] if pointer + 1 < len(intervals) else 1
        if nextIntervalStart > tractEnd:
            intervals.insert(pointer + 1, (tractEnd, intervalColor))
        newColor = intervalColor.convert(sourceGene, destGene)
        intervals[pointer] = (intervalStart, newColor)
        return SiteMap(intervals, cleanFirst = True)


    def affectedByGeneConversion(self, tractStart, tractEnd, sourceGene, destGene):
        return self.aggregateColor(tractStart, tractEnd).on_at(destGene)

    def __add__(self, other):
        assert type(other) == SiteMap, "Attempted to add SiteMap %s to non-site-map value %s" % (str(self), str(other))
        intervals = []
        p1 = 0
        p2 = 0
        color1 = C.Color.none()
        color2 = C.Color.none()
        currentColor = None
        while p1 < len(self.intervals_) or p2 < len(other.intervals_):
            # Get next value
            if p1 >= len(self.intervals_):
                value1 = inf
            else:
                value1, _ = self.intervals_[p1]
            if p2 >= len(other.intervals_):
                value2 = inf
            else:
                value2, _ = other.intervals_[p2]
            value = min(value1, value2)
            
            assert value != inf, "Unknown error in Site Map add"

            # Increment pointers and adjust withinInterval as appropriate
            if value1 == value:
                _, color1 = self.intervals_[p1]
                p1 += 1
            if value2 == value:
                _, color2 = other.intervals_[p2]
                p2 += 1
            # Make appropriate adjustments to list
            newColor = color1 + color2
            if newColor != currentColor:
                intervals.append( (value, newColor) )
                currentColor = newColor
        return SiteMap(intervals)
    
    def __sub__(self, other):
        assert type(other) == SiteMap, "Attempted to subtract from SiteMap %s a non-site-map value %s" % (str(self), str(other))
        intervals = []
        p1 = 0
        p2 = 0
        color1 = C.Color.none()
        color2 = C.Color.none()
        currentColor = None
        while p1 < len(self.intervals_) or p2 < len(other.intervals_):
            # Get next value
            if p1 >= len(self.intervals_):
                value1 = inf
            else:
                value1, _ = self.intervals_[p1]
            if p2 >= len(other.intervals_):
                value2 = inf
            else:
                value2, _ = other.intervals_[p2]
            value = min(value1, value2)
            
            assert value != inf, "Unknown error in Site Map add"

            # Increment pointers and adjust withinInterval as appropriate
            if value1 == value:
                _, color1 = self.intervals_[p1]
                p1 += 1
            if value2 == value:
                _, color2 = other.intervals_[p2]
                p2 += 1
            # Make appropriate adjustments to list
            newColor = color1 - color2
            if newColor != currentColor:
                intervals.append( (value, newColor) )
                currentColor = newColor
        return SiteMap(intervals)
    
    def __mul__(self, other):
        assert type(other) == SiteMap, "Attempted to subtract from SiteMap %s a non-site-map value %s" % (str(self), str(other))
        intervals = []
        p1 = 0
        p2 = 0
        color1 = C.Color.none()
        color2 = C.Color.none()
        currentColor = None
        while p1 < len(self.intervals_) or p2 < len(other.intervals_):
            # Get next value
            if p1 >= len(self.intervals_):
                value1 = inf
            else:
                value1, _ = self.intervals_[p1]
            if p2 >= len(other.intervals_):
                value2 = inf
            else:
                value2, _ = other.intervals_[p2]
            value = min(value1, value2)
            
            assert value != inf, "Unknown error in Site Map add"

            # Increment pointers and adjust withinInterval as appropriate
            if value1 == value:
                _, color1 = self.intervals_[p1]
                p1 += 1
            if value2 == value:
                _, color2 = other.intervals_[p2]
                p2 += 1
            # Make appropriate adjustments to list
            newColor = color1 * color2
            if newColor != currentColor:
                intervals.append( (value, newColor) )
                currentColor = newColor
        return SiteMap(intervals)

    
    def restrictToSites(self, leftSite = 0, rightSite = 1):
        siteMap = self
        if leftSite > 0:
            siteMap = siteMap - SiteMap.colorOverRange(C.Color.all(), 0, leftSite)
        if rightSite < 1:
            siteMap = siteMap - SiteMap.colorOverRange(C.Color.all(), rightSite, 1)
        return siteMap

    @staticmethod
    def sum(siteMapList):
        total = SiteMap.empty()
        for siteMap in siteMapList:
            total = total + siteMap
        return total
    
    @staticmethod
    def clean(intervals):
        _, priorColor = intervals[0]
        pointer = 1
        while pointer < len(intervals):
            start, color = intervals[pointer]
            if color == priorColor:
                intervals.pop(pointer)
            else:
                _, priorColor = intervals[pointer]
                pointer += 1
        return intervals
    
    def __clean__(self):
        self.intervals_ = SiteMap.clean(self.intervals_)
        _, priorColor = self.intervals_[0]
        pointer = 1
        while pointer < len(self.intervals_):
            start, color = self.intervals_[pointer]
            if color == priorColor:
                self.intervals_.pop(pointer)
            else:
                _, priorColor = self.intervals_[pointer]
                pointer += 1
        return self
    
    def reduceToSites(self, leftmostSite, rightmostSite):
        if leftmostSite > 0:
            siteMap = self - SiteMap(intervals=[(0, C.Color.all()), (leftmostSite, C.Color.none()), (rightmostSite, C.Color.all())])
        else:
            if rightmostSite < 1:
                siteMap = self - SiteMap(intervals=[(leftmostSite, C.Color.none()), (rightmostSite, C.Color.all())])
            else:
                siteMap = self - SiteMap(intervals=[(leftmostSite, C.Color.none())])
        return siteMap

    def __str__(self):
        return ", ".join(["({},<{}>)".format(start, color) for (start, color) in self.intervals_])

    #
    # Comparison
    #

    def __eq__(self, other):
        if other is None or not isinstance(other, SiteMap):
            return False
        if len(self.intervals_) != len(other.intervals_):
            return False
        for i in range(len(self.intervals_)):
            if self.intervals_[i] != other.intervals_[i]:
                return False
        return True
        
    
    def __ne__(self, other):
        return not (self == other)
    
    def __gt__(self, other):
        assert isinstance(other, SiteMap)
        return not (self - other).is_empty()
    
    def __lt__(self, other):
        assert isinstance(other, SiteMap)
        return not (other - self).is_empty()

    def __ge__(self, other):
        return (self == other) or (self > other)
    
    def __le__(self, other):
        return (self == other) or (self < other)
    
    @staticmethod
    def disjoint(siteMapList) -> bool:
        for i in range(len(siteMapList) - 1):
            siteMap1 = siteMapList[i]
            for j in range(i+1, len(siteMapList)):
                siteMap2 = siteMapList[j]
                if not (siteMap1 * siteMap2).is_empty():
                    return False
        return True
    
    def span(self):
        total = 0
        for start, end, color in self.intervals(ends = True):
            total += (end - start) * color.span()
        return total
    
    def location(self, x):
        for start, end, color in self.intervals(ends = True):
            for geneColor in color.monochrome_components():
                if x >= (end - start):
                    x -= (end - start)
                else:
                    return start + x, geneColor.active_index()
        assert False
    
def test():
    W = C.Color.none()
    P = C.Color.all()
    PRIMARY = [ C.Color.monochrome(i) for i in range(Params.NUM_GENES) ]
    R = PRIMARY[0]
    B = PRIMARY[1]
    empty = SiteMap.empty()
    siteMap1 = SiteMap([(0, R), (0.3, B), (0.7, P), (0.9, W)])
    siteMap2 = SiteMap([(0, W), (0.2, R), (0.3, B), (0.4, R), (0.5, W), (0.6, P)])
    siteMap3 = SiteMap([(0, R), (0.3, B), (0.4, P), (0.5, B), (0.6, P)])
    assert siteMap1 + siteMap2 == siteMap3, "SiteMap unit test failed"

    assert siteMap1.splitBy(0.7,1)
    assert not siteMap1.splitBy(0.9, 1)

    assert siteMap1.split(0,0) == (empty, siteMap1)
    assert siteMap1.split(0,1) == (SiteMap([(0, R), (0.3, W), (0.7, R), (0.9, W)]), SiteMap([(0, W), (0.3, B), (0.9, W)]))
    assert siteMap1.split(0.5, 0) == (SiteMap([(0, R), (0.3, W)]), SiteMap([(0, W), (0.3, B), (0.7, P), (0.9, W)]))
    assert siteMap1.split(0.7, 1) == (SiteMap([(0, R), (0.3, B), (0.7, R), (0.9, W)]), SiteMap([(0, W), (0.7, B), (0.9, W)]))
    assert siteMap1.split(0.8, 1) == (SiteMap([(0, R), (0.3, B), (0.7, P), (0.8, R), (0.9, W)]), SiteMap([(0, W), (0.8, B), (0.9, W)]))
    
    assert siteMap1.aggregateColor() == P
    assert siteMap1.aggregateColor(0.2, 0.4) == P
    assert siteMap1.aggregateColor(0.3, 0.4) == B

    
    assert siteMap1.colorAtSite(0) == R
    assert siteMap1.colorAtSite(0.6) == B
    assert siteMap1.colorAtSite(0.7) == P
    assert siteMap1.colorAtSite(1) == W

    assert siteMap1.contains(0.8, 1)
    assert not siteMap1.contains(0.3, 0)

    assert siteMap1.affectedByGeneConversion(0.4, 0.8, 0, 1)
    assert not siteMap1.affectedByGeneConversion(0.3, 0.5, 1, 0)

    assert siteMap1.geneConvert(0.4, 0.8, 0, 1) == SiteMap([(0, R), (0.3, B), (0.4, R), (0.8, P), (0.9, W)])
    assert siteMap1.geneConvert(0.3, 0.9, 0, 1) == SiteMap([(0, R), (0.9, W)])

if __name__ == "__main__":
    if TEST:
        test()