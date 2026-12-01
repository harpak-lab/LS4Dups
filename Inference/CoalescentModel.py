from math import ceil, comb
import numpy as np

class CoalescentModel:

    def __init__(self, r, c):
        self.r_ = r
        self.c_ = c
        self.resetCaches()

    def resetCaches(self):
        self.expectedTimeCache_ = {}
        self.expectedBranchLengthCache_ = {}
        self.probFinalEventCache_ = {}
        self.probFailureCache_ = {}

    @staticmethod
    def pseudoLineageCount(purpleCount, redCount, blueCount):
        return 2 * purpleCount + redCount + blueCount
    
    @staticmethod
    def pseudoLineageCount_focus(joined, template, purpleCount, redCount, blueCount):
        return (2 if joined else 1) + 2 * purpleCount + redCount + blueCount
    
    @staticmethod
    def allStates(totalPseudoLineages):
        r = []
        for purpleCount in range(totalPseudoLineages // 2, -1, -1):
            remainder = totalPseudoLineages - 2 * purpleCount
            for redCount in range(remainder, ceil(remainder / 2) - 1, -1):
                r.append((purpleCount, redCount, remainder - redCount))
        return r

    PARALOG = 0
    SAME_COLOR = 1
    OTHER_COLOR = 2

    SUCCESS = 0
    FAILURE = 1

    @staticmethod
    def allStates_focus(totalPseudoLineages):
        r = []
        for joined in [True, False]:
            firstRemainder = totalPseudoLineages - (2 if joined else 1)
            for purpleCount in range(firstRemainder // 2, -1, -1):
                secondRemainder = firstRemainder - 2 * purpleCount
                for redCount in range(secondRemainder, -1, -1):
                    blueCount = secondRemainder - redCount
                    for template in [CoalescentModel.PARALOG, CoalescentModel.SAME_COLOR, CoalescentModel.OTHER_COLOR]:
                        if not (not joined and template == CoalescentModel.PARALOG or (purpleCount + redCount) <= 0 and template == CoalescentModel.SAME_COLOR or (purpleCount + blueCount) <= 0 and template == CoalescentModel.OTHER_COLOR):
                            r.append((joined, template, purpleCount, redCount, blueCount))
        return r

    def siteCrossoverRate(self):
        return self.r_

    def siteConversionRate(self):
        return self.c_

    def nextEventsWithRates(self, purpleCount, redCount, blueCount):
        r = self.siteCrossoverRate()
        c = self.siteConversionRate()
        rates = {}
        for change, rate in [((-1, 0, 0), comb(purpleCount, 2)), \
                       ((0, -1, 0), purpleCount * redCount), \
                       ((0, -1, 0), comb(redCount, 2)), \
                       ((0, 0, -1), purpleCount * blueCount), \
                       ((0, 0, -1), comb(blueCount, 2)), \
                       ((1, -1, -1), redCount * blueCount), \
                       ((-1, 1, 1), r * purpleCount), \
                       ((-1, 1, 0), c * purpleCount), \
                       ((-1, 0, 1), c * purpleCount), \
                       ((0, -1, 1), c * redCount), \
                       ((0, 1, -1), c * blueCount)]:
            purpleChange, redChange, blueChange = change
            newState = (purpleCount + purpleChange, redCount + redChange, blueCount + blueChange)
            if all([newState[i] >= 0 for i in range(len(newState))]):
                if rate <= 0:
                    continue
                if newState[2] > newState[1]:
                    newState = (newState[0], newState[2], newState[1])
                if not newState in rates:
                    rates[newState] = rate
                else:
                    rates[newState] += rate
        return rates



    def nextEventsWithRates_focus(self, joined, template, purpleCount, redCount, blueCount, zeroOutFailure=True, failureProb = False):
        r = self.siteCrossoverRate()
        c = self.siteConversionRate()
        # We always assume focus is red; this works by symmetry
        possibleChanges = [ \
                    ((True, None, -1, 0, 0), purpleCount, (self.SUCCESS, purpleCount / (purpleCount + redCount)) if template == self.SAME_COLOR else (self.FAILURE, 1), False), # coalescence with purple \
                    ((joined, None, 0, -1, 0), redCount, (self.SUCCESS, redCount / (purpleCount + redCount)) if template == self.SAME_COLOR else (self.FAILURE, 1), False), # coalescence with red \
                    ((True, self.PARALOG if template == self.OTHER_COLOR else template, 0, 0, -1), blueCount, None, False), # coalescence with blue \
                    ((False, self.OTHER_COLOR if template == self.PARALOG else template, 0, 0, 1), r if joined else 0, None, False), # Decoupling \
                    ((False, self.OTHER_COLOR if template == self.SAME_COLOR else (self.SAME_COLOR if template == self.OTHER_COLOR else template), 0, 0, 0), c, ( (self.SUCCESS, 1) if template == self.PARALOG else (self.FAILURE, 1) ) if joined else None, True), # Focus color change \
                    ((False, None, 0, 0, 0), c if joined else 0, (self.SUCCESS, 1) if joined and template == self.PARALOG else (self.FAILURE, 1), False), # Paralog color change \
                    ((joined, template, -1, 0, 0), comb(purpleCount, 2), None, False), # Changes not involving focus \
                    ((joined, template, 0, -1, 0), purpleCount * redCount, None, False), \
                    ((joined, template, 0, -1, 0), comb(redCount, 2), None, False), \
                    ((joined, template, 0, 0, -1), purpleCount * blueCount, None, False), \
                    ((joined, template, 0, 0, -1), comb(blueCount, 2), None, False), \
                    ((joined, template, 1, -1, -1), redCount * blueCount, None, False), \
                    ((joined, template, -1, 1, 1), r * purpleCount, None, False), \
                    ((joined, template, -1, 0, 1), c * ( purpleCount - 1 if template == self.SAME_COLOR and purpleCount > 0 else purpleCount), None, False), \
                    ((joined, template, -1, 1, 0), c * ( purpleCount - 1 if template == self.OTHER_COLOR and purpleCount > 0 else purpleCount), None, False), \
                    ((joined, template, 0, -1, 1), c * ( redCount - 1 if template == self.SAME_COLOR and redCount > 0 else redCount), None, False), \
                    ((joined, template, 0, 1, -1), c * ( blueCount - 1 if template == self.OTHER_COLOR and blueCount > 0 else blueCount), None, False), \
                    ((joined, self.OTHER_COLOR if template == self.SAME_COLOR else template, -1, 0, 1), c if template == self.SAME_COLOR and purpleCount > 0 else 0, None, False), \
                    ((joined, self.SAME_COLOR if template == self.OTHER_COLOR else template, -1, 1, 0), c if template == self.OTHER_COLOR and purpleCount > 0 else 0, None, False), \
                    ((joined, self.OTHER_COLOR if template == self.SAME_COLOR else template, 0, -1, 1), c if template == self.SAME_COLOR and redCount > 0 else 0, None, False), \
                    ((joined, self.SAME_COLOR if template == self.OTHER_COLOR else template, 0, 1, -1), c if template == self.OTHER_COLOR and blueCount > 0 else 0, None, False)]
        
        if failureProb:
            totalRate = 0
            failureRate = 0
        rates = {}
        for change, rate, terminal, swap in possibleChanges:
            if rate <= 0:
                continue
            newJoined, newTemplate, purpleChange, redChange, blueChange = change
            newState = (newJoined, newTemplate, purpleCount + purpleChange, redCount + redChange, blueCount + blueChange) \
                if not swap else (newJoined, newTemplate, purpleCount + purpleChange, blueCount + blueChange, redCount + redChange)
            if any([newState[i] < 0 for i in [2, 3, 4]]):
                continue
            notTerminated = 0 if terminal != None else 1
            newStates = [(newState, rate * notTerminated)]
            if terminal != None:
                terminalState, prob = terminal
                assert template != None # PLACEHOLDER TODO
                newStates.append( (tuple([terminalState]), rate * prob) )
                if prob < 1:
                    newStates.append( (tuple([1 - terminalState]), rate * (1 - prob)))
            for newState, transitionRate in newStates:
                if transitionRate > 0:
                    if len(newState) > 1:
                        assert newState[1] != None
                    if failureProb:
                        totalRate += transitionRate
                        if newState == tuple([self.FAILURE]):
                            failureRate += transitionRate
                    if zeroOutFailure and newState == tuple([self.FAILURE]):
                        continue
                    if not newState in rates:
                        rates[newState] = transitionRate
                    else:
                        rates[newState] += transitionRate
        if not failureProb:
            return rates
        else:
            return rates, failureRate / totalRate

    def timeToNextEvent(self, totalPseudoLineages):
        return np.array([1/sum([rate for _, rate in self.nextEventsWithRates(*state).items()]) for state in CoalescentModel.allStates(totalPseudoLineages)])
    
    def timeToNextEvent_focus(self, totalPseudoLineages):
        return np.array([1 / sum([rate for _, rate in self.nextEventsWithRates_focus(*state, zeroOutFailure=False).items()]) \
                            for state in CoalescentModel.allStates_focus(totalPseudoLineages)])
    
    def probNextEventNoReduction(self, totalPseudoLineages):
        rates = {state : self.nextEventsWithRates(*state) for state in CoalescentModel.allStates(totalPseudoLineages)}
        # rateTotals = {state1 : sum([rate for state2, rate in rates[state1].items() if CoalescentModel.pseudoLineageCount(*state2) == totalPseudoLineages]) for state1 in CoalescentModel.allStates(totalPseudoLineages)}
        rateTotals = {state1 : sum([rate for state2, rate in rates[state1].items()]) for state1 in CoalescentModel.allStates(totalPseudoLineages)}
        return np.matrix([[(rates[state1][state2] / rateTotals[state1] if state2 in rates[state1] else 0) for state2 in CoalescentModel.allStates(totalPseudoLineages)] for state1 in CoalescentModel.allStates(totalPseudoLineages)])
        #return np.matrix([[(rates[state1][state2] if state2 in rates[state1] else 0) for state2 in CoalescentModel.allStates(totalPseudoLineages)] for state1 in CoalescentModel.allStates(totalPseudoLineages)])
    
    def reducedStates(self, totalPseudoLineages):
        targetStates = list(CoalescentModel.union([set([newState for newState in self.nextEventsWithRates(*state).keys() \
                                                        if CoalescentModel.pseudoLineageCount(*newState) < totalPseudoLineages]) \
                                                            for state in CoalescentModel.allStates(totalPseudoLineages)]))
        targetStates.sort()
        return targetStates
    
    def reducedStates_focus(self, totalPseudoLineages, zeroOutFailure = True):
        targetStates = list(CoalescentModel.union([set([newState for newState in self.nextEventsWithRates_focus(*state, zeroOutFailure).keys() \
                                                        if len(newState) == 1 or CoalescentModel.pseudoLineageCount_focus(*newState) < totalPseudoLineages]) \
                                                            for state in CoalescentModel.allStates_focus(totalPseudoLineages)]))
        targetStates.sort()
        return targetStates

    def probNextEventWithReduction(self, totalPseudoLineages):
        states = CoalescentModel.allStates(totalPseudoLineages)
        targetStates = self.reducedStates(totalPseudoLineages)
        rates = {state : self.nextEventsWithRates(*state) for state in states}
        rateTotals = {state : sum([rate for state2, rate in rates[state].items()]) for state in states}
        return np.matrix([[(rates[state1][state2] / rateTotals[state1] if state2 in rates[state1] else 0) for state2 in targetStates] for state1 in states])
        
    def probNextEventNoReduction_focus(self, totalPseudoLineages, weightBySuccessProb = False):
        states = CoalescentModel.allStates_focus(totalPseudoLineages)
        rates = {state : self.nextEventsWithRates_focus(*state, zeroOutFailure=False) for state in states}
        if weightBySuccessProb:
            successProb = lambda state: (1 - self.probFailure_focus(*state) if len(state) > 1 else (1 if state[0] == self.SUCCESS else 0))
            rates = {state1: {state2 : rate * successProb(state2) for state2, rate in rates[state1].items()} for state1 in states}
        rateTotals = {state1 : sum([rate for state2, rate in rates[state1].items()]) for state1 in states}
        finalMatrix = np.matrix([[(rates[state1][state2] / rateTotals[state1] if state2 in rates[state1] else 0) for state2 in states] for state1 in states])
        return finalMatrix
    
    def probNextEventWithReduction_focus(self, totalPseudoLineages, weightBySuccessProb = False):
        states = CoalescentModel.allStates_focus(totalPseudoLineages)
        targetStates = self.reducedStates_focus(totalPseudoLineages, zeroOutFailure=False)
        rates = {state : self.nextEventsWithRates_focus(*state, zeroOutFailure=False) for state in states}
        if weightBySuccessProb:
            successProb = lambda state : (1 - self.probFailure_focus(*state) if len(state) > 1 else (1 if state[0] == self.SUCCESS else 0))
            rates = {state1: {state2 : rate * successProb(state2) for state2, rate in rates[state1].items()} for state1 in states}
        rateTotals = {state1 : sum([rate for state2, rate in rates[state1].items()]) for state1 in states}
        finalProbs = np.matrix([[(rates[state1][state2] / rateTotals[state1] if state2 in rates[state1] else 0) for state2 in targetStates] for state1 in states])
        return finalProbs
    
    def probNextEventFailure_focus(self, joined, template, purpleCount, redCount, blueCount):
        _, prob = self.nextEventsWithRates_focus(joined, template, purpleCount, redCount, blueCount, zeroOutFailure=False, failureProb=True)
        return prob
    
    @staticmethod
    def union(listOfSets):
        total = set([])
        for theSet in listOfSets:
            total |= theSet
        return total

    def computeProbFinalEvent_focus(self, totalPseudoLineages):
        assert totalPseudoLineages >= 2
        states = CoalescentModel.allStates_focus(totalPseudoLineages)
        reducedStates = self.reducedStates_focus(totalPseudoLineages, zeroOutFailure=False)
        id = np.identity(len(states))
        invertedMatrix = np.linalg.inv(id - self.probNextEventNoReduction_focus(totalPseudoLineages))
        reductionMatrix = self.probNextEventWithReduction_focus(totalPseudoLineages)
        transitionToFinal = np.array([self.probFinalEvent_focus(*state) if len(state) > 1 else (1 if state[0] == self.SUCCESS else 0) for state in reducedStates])
        startStateToFinal = reductionMatrix @ transitionToFinal
        startStateToFinal = np.squeeze(np.array(startStateToFinal))
        probVector = invertedMatrix @ startStateToFinal
        probVector = np.squeeze(np.array(probVector))
        states_ignoring_template = list(set([(joined, purpleCount, redCount, blueCount) for joined, _, purpleCount, redCount, blueCount in states]))
        for joined, purpleCount, redCount, blueCount in states_ignoring_template:
            probs = [0 for _ in range(3)]
            for template in range(3):
                state = joined, template, purpleCount, redCount, blueCount
                if state in states:
                    i = states.index(state)
                    probs[template] = probVector[i]
            self.probFinalEventCache_[(joined, purpleCount, redCount, blueCount)] = probs

    def probFinalEvent_focus_terminal(self, template):
        return [1 if i == template else 0 for i in range(3)]
    
    def probFinalEvent_focus(self, joined, template, purpleCount, redCount, blueCount):
        if (joined, purpleCount, redCount, blueCount) in self.probFinalEventCache_:
            return self.probFinalEventCache_[(joined, purpleCount, redCount, blueCount)][template]
        totalPseudoLineages = CoalescentModel.pseudoLineageCount_focus(joined, template, purpleCount, redCount, blueCount)
        assert totalPseudoLineages >= 2
        if totalPseudoLineages == 2:
            if joined:
                result = self.probFinalEvent_focus_terminal(self.PARALOG)
            elif redCount == 1:
                result = self.probFinalEvent_focus_terminal(self.SAME_COLOR)
            elif blueCount == 1:
                result = self.probFinalEvent_focus_terminal(self.OTHER_COLOR)
            else:
                assert False
            self.probFinalEventCache_[(joined, purpleCount, redCount, blueCount)] = result
            return result[template]
        else:
            self.computeProbFinalEvent_focus(totalPseudoLineages)
            return self.probFinalEventCache_[(joined, purpleCount, redCount, blueCount)][template]
        
    def probFailure_focus(self, joined, template, purpleCount, redCount, blueCount):
        if (joined, template, purpleCount, redCount, blueCount) in self.probFailureCache_:
            return self.probFailureCache_[(joined, template, purpleCount, redCount, blueCount)]
        totalPseudoLineages = CoalescentModel.pseudoLineageCount_focus(joined, template, purpleCount, redCount, blueCount)
        assert totalPseudoLineages >= 2
        if totalPseudoLineages == 2:
            self.probFinalEventCache_[(joined, template, purpleCount, redCount, blueCount)] = 0
            return 0
        else:
            self.computeProbFailure_focus(totalPseudoLineages)
            return self.probFailureCache_[(joined, template, purpleCount, redCount, blueCount)]
        
    def computeProbFailure_focus(self, totalPseudoLineages):
        assert totalPseudoLineages >= 2
        states = list(CoalescentModel.allStates_focus(totalPseudoLineages))
        reducedStates = self.reducedStates_focus(totalPseudoLineages)
        id = np.identity(len(states))
        invertedMatrix = np.linalg.inv(id - self.probNextEventNoReduction_focus(totalPseudoLineages))
        reductionMatrix = self.probNextEventWithReduction_focus(totalPseudoLineages)
        transitionToFinal = np.array([self.probFailure_focus(*state) if len(state) > 1 else (1 if state[0] == self.FAILURE else 0) for state in reducedStates])
        immediateFailureProb = np.array([self.probNextEventFailure_focus(*state) for state in states])
        startStateToFinal = immediateFailureProb + reductionMatrix @ transitionToFinal
        startStateToFinal = np.squeeze(np.array(startStateToFinal))
        probVector = invertedMatrix @ startStateToFinal
        probVector = np.squeeze(np.array(probVector))
        for i, state in zip(range(len(states)), states):
            assert 0 <= probVector[i] <= 1
            self.probFailureCache_[state] = probVector[i]

    def approximateExpectedTime(self, n):
        return 2 * (1 - 1 / n) + self.expectedTime(1, 0, 0)
    
    def approximateBranchLength(self, n):
        return 4 * sum( [ 1 / (m-1) for m in range(2, n+1)]) + 2 * self.expectedTime(1, 0, 0)
    
    def approximateParalogPreference(self, n):
        return (self.c_ / n) / (self.r_ / n + self.c_ / n + n)

    def expectedTime(self, purpleCount, redCount, blueCount):
        if (purpleCount, redCount, blueCount) in self.expectedTimeCache_:
            return self.expectedTimeCache_[(purpleCount, redCount, blueCount)]
        totalPseudoLineages = CoalescentModel.pseudoLineageCount(purpleCount, redCount, blueCount)
        if totalPseudoLineages <= 1:
            self.expectedTimeCache_[(purpleCount, redCount, blueCount)] = 0
            return 0
        else:
            self.computeExpectedTimes(totalPseudoLineages)
            return self.expectedTimeCache_[(purpleCount, redCount, blueCount)]
        
    def expectedTime_focus(self, joined, template, purpleCount, redCount, blueCount):
        assert template != None
        key = (joined, purpleCount, redCount, blueCount) if template == None else (joined, template, purpleCount, redCount, blueCount)
        if key in self.expectedTimeCache_:
            return self.expectedTimeCache_[key]
        totalPseudoLineages = CoalescentModel.pseudoLineageCount_focus(joined, template, purpleCount, redCount, blueCount)
        if totalPseudoLineages == 1:
            self.expectedTimeCache_[key] = 0
            return 0
        else:
            self.computeExpectedTimes_focus(totalPseudoLineages)
            if key not in self.expectedTimeCache_:
                # then key is not a feasible state
                return 0
            return self.expectedTimeCache_[key]

    def computeExpectedTimes(self, totalPseudoLineages):

        assert totalPseudoLineages >= 1
        states = list(CoalescentModel.allStates(totalPseudoLineages))
        id = np.identity(len(states))
        invertedMatrix = np.linalg.inv(id - self.probNextEventNoReduction(totalPseudoLineages))
        reductionMatrix = self.probNextEventWithReduction(totalPseudoLineages)
        afterReduction = self.expectedTimeAfterReduction(totalPseudoLineages)
        branchLengthAfterReduction = self.expectedBranchLengthAfterReduction(totalPseudoLineages)
        expectedTimeMatrix = self.timeToNextEvent(totalPseudoLineages) + reductionMatrix @ afterReduction
        expectedTimeMatrix = np.squeeze(np.array(expectedTimeMatrix))
        timeVector = invertedMatrix @ expectedTimeMatrix
        timeVector = np.squeeze(np.array(timeVector))
        expectedBranchLengthMatrix = self.timeToNextEvent(totalPseudoLineages) * totalPseudoLineages + reductionMatrix @ branchLengthAfterReduction
        expectedBranchLengthMatrix = np.squeeze(np.array(expectedBranchLengthMatrix))
        branchLengthVector = invertedMatrix @ expectedBranchLengthMatrix
        branchLengthVector = np.squeeze(np.array(branchLengthVector))
        for state, i in zip(states, range(len(states))):
            self.expectedTimeCache_[state] = timeVector[i]
            self.expectedBranchLengthCache_[state] = branchLengthVector[i]
    
    def computeExpectedTimes_focus(self, totalPseudoLineages):

        assert totalPseudoLineages >= 1
        states = list(CoalescentModel.allStates_focus(totalPseudoLineages))
        id = np.identity(len(states))
        noReductionMatrix = self.probNextEventNoReduction_focus(totalPseudoLineages, weightBySuccessProb=True)
        invertedMatrix = np.linalg.inv(id - noReductionMatrix)
        reductionMatrix  = self.probNextEventWithReduction_focus(totalPseudoLineages, weightBySuccessProb=True)
        timeAfterReduction = self.expectedTimeAfterReduction_focus(totalPseudoLineages)
        branchLengthAfterReduction = self.expectedBranchLengthAfterReduction_focus(totalPseudoLineages)
        timeToNext = self.timeToNextEvent_focus(totalPseudoLineages)
        expectedTime = timeToNext + reductionMatrix @ timeAfterReduction
        expectedTime = np.squeeze(np.array(expectedTime))
        timeVector = invertedMatrix @ expectedTime
        timeVector = np.squeeze(np.array(timeVector))
        expectedBranchLength = timeToNext * totalPseudoLineages + reductionMatrix @ branchLengthAfterReduction
        expectedBranchLength = np.squeeze(np.array(expectedBranchLength))
        branchLengthVector = invertedMatrix @ expectedBranchLength
        branchLengthVector = np.squeeze(np.array(branchLengthVector))

        for state in states:
            joined, template, purpleCount, redCount, blueCount = state
            i = states.index(state)
            key = (joined, purpleCount, redCount, blueCount) if template == None else state
            self.expectedTimeCache_[key] = timeVector[i]
            self.expectedBranchLengthCache_[key] = branchLengthVector[i]
       
    
    def expectedTimeAfterReduction(self, totalPseudoLineages):
        targetStates = self.reducedStates(totalPseudoLineages)
        return [self.expectedTime(*state) if len(state) > 1 else 0 for state in targetStates]
    
    def expectedTimeAfterReduction_focus(self, totalPseudoLineages):
        targetStates = self.reducedStates_focus(totalPseudoLineages)
        return [self.expectedTime_focus(*state) if len(state) > 1 else 0 for state in targetStates]
    
    def expectedBranchLengthAfterReduction(self, totalPseudoLineages):
        targetStates = self.reducedStates(totalPseudoLineages)
        return [self.expectedBranchLength(*state) if len(state) > 1 else 0 for state in targetStates]
    
    def expectedBranchLengthAfterReduction_focus(self, totalPseudoLineages):
        targetStates = self.reducedStates_focus(totalPseudoLineages)
        return [self.expectedBranchLength_focus(*state) if len(state) > 1 else 0 for state in targetStates]
    
    def expectedBranchLength(self, purpleCount, redCount, blueCount):
        if (purpleCount, redCount, blueCount) in self.expectedBranchLengthCache_:
            return self.expectedBranchLengthCache_[(purpleCount, redCount, blueCount)]
        totalPseudoLineages = CoalescentModel.pseudoLineageCount(purpleCount, redCount, blueCount)
        if totalPseudoLineages == 1:
            self.expectedBranchLengthCache_[(purpleCount, redCount, blueCount)] = 0
            return 0
        else:
            self.computeExpectedTimes(totalPseudoLineages)
            return self.expectedBranchLengthCache_[(purpleCount, redCount, blueCount)]
        
    def expectedBranchLength_focus(self, joined, template, purpleCount, redCount, blueCount):
        assert template != None
        key = (joined, purpleCount, redCount, blueCount) if template == None else (joined, template, purpleCount, redCount, blueCount)
        if key in self.expectedBranchLengthCache_:
            return self.expectedBranchLengthCache_[key]
        totalPseudoLineages = CoalescentModel.pseudoLineageCount_focus(joined, template, purpleCount, redCount, blueCount)
        if totalPseudoLineages == 1:
            self.expectedBranchLengthCache_[key] = 0
            return 0
        else:
            self.computeExpectedTimes_focus(totalPseudoLineages)
            if key not in self.expectedBranchLengthCache_:
                # then key is not a feasible state
                return 0
            return self.expectedBranchLengthCache_[key]
