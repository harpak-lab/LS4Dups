from os.path import join, isdir
from os import mkdir
from LocalDirectory import LOCAL
import warnings
warnings.filterwarnings("error")
import Simulation.Parameters as SimParams
from numpy import random
import matplotlib.pyplot as plt
import math

TEST_DIRECTORY = "TestOutput"
SAMPLES = 1000

from math import comb
def smoothChoose2(n): return max(0, n * (n-1) / 2)


def logRange(x1, x2, numVals):
    if numVals > 0:
        if numVals == 1:
            yield x1
        else:
            logX1 = math.log10(x1)
            logX2 = math.log10(x2)
            for i in range(numVals):
                yield 10 ** (logX1 + (logX2 - logX1)/(numVals - 1) * i)

expIndex = 0
while (isdir(join(TEST_DIRECTORY, "Test{:d}".format(expIndex)))):
    expIndex += 1
THIS_EXPERIMENT = "Test{:d}".format(expIndex)
output_dir = join(TEST_DIRECTORY, THIS_EXPERIMENT)
mkdir(output_dir)

def sampleVariance(xList):
    m = mean(xList)
    return sum([(x-m)*(x-m) for x in xList]) / (len(xList) - 1)

def sampleSD(xList):
    return math.sqrt(sampleVariance(xList))

for r,n in [(20,40)]:
    from Inference.CoalescentModel import CoalescentModel

    from numpy import mean
    from Simulation.Simulation import simulateTree
    max_sample_size = 10

    theoretical_depth = []
    empirical_depth = []
    empirical_depth_error = []

    theoretical_weight = []
    empirical_weight = []
    empirical_weight_error = []

    cs = list(logRange(5e-2, 1e1, 36))

    for c in cs:
        cm = CoalescentModel(r = r, c = c)
        print("C =", c)
        theoreticalDepth = cm.approximateExpectedTime(n)
        theoreticalWeight = cm.approximateBranchLength(n)
        theoretical_depth.append(theoreticalDepth)
        theoretical_weight.append(theoreticalWeight)
        depths = []
        weights = []
        for trial in range(SAMPLES):
            print("Trial", trial + 1)
            tree = simulateTree(n, r, c)
            depth = tree.depth()
            weight = tree.totalBranchLength()
            depths.append(depth)
            weights.append(weight)
        empiricalDepth = mean(depths)
        empiricalDepthError = sampleSD(depths)
        empiricalWeight = mean(weights)
        empiricalWeightError = sampleSD(weights)
        empirical_depth.append(empiricalDepth)
        empirical_depth_error.append(empiricalDepthError)
        empirical_weight.append(empiricalWeight)
        empirical_weight_error.append(empiricalWeightError)


    ax = plt.axes()
    ax.set_xscale("log")
    ax.set_yscale("log")

    ax.plot(cs, theoretical_depth, c='#5fae9f', ls='-') 
    ax.errorbar(cs, empirical_depth, empirical_depth_error, c='#caa506', marker='o', capsize=2)
    errorbarbottom = min([m - e for m, e in zip(empirical_depth, empirical_depth_error)]+theoretical_depth)
    errorbartop = max([m + e for m, e in zip(empirical_depth, empirical_depth_error)]+theoretical_depth)
    tickmarks = [10**j * i for j in range(-3, 3) for i in range(1,10)]
    minY = max([t for t in tickmarks if t <= errorbarbottom])
    maxY = min([t for t in tickmarks if t >= errorbartop])
    ax.set_ybound(minY, maxY)
    plt.xlabel("color change rate (events / bp / 4N generations)")
    plt.ylabel("Time (4N generations)")
    plt.title("Approximation of Total Sub-Branch\nLength against mean from {} samples".format(SAMPLES))
    plt.savefig(join(output_dir, "Depth_r={a}_c={b}.pdf".format(a=r,b=c)))
    plt.close()

    ax = plt.axes()
    ax.set_xscale("log")
    ax.set_yscale("log")

    ax.plot(cs, theoretical_weight, c='#5fae9f', ls='-') 
    ax.errorbar(cs, empirical_weight, empirical_weight_error, c='#caa506', marker='o', capsize=2)
    errorbarbottom = min([m - e for m, e in zip(empirical_weight, empirical_weight_error)]+theoretical_weight)
    errorbartop = max([m + e for m, e in zip(empirical_weight, empirical_weight_error)]+theoretical_weight)
    minY = max([t for t in tickmarks if t <= errorbarbottom])
    maxY = min([t for t in tickmarks if t >= errorbartop])
    ax.set_ybound(minY, maxY)
    plt.xlabel("color change rate (events / bp / 4N generations)")
    plt.ylabel("Time (4N generations)")
    plt.title("Approximation of Time to Most Recent Common\nAncestor against mean from {} samples".format(SAMPLES))
    plt.savefig(join(output_dir, "Weight_r={a}_c={b}.pdf".format(a=r,b=c)))
    plt.close()

print("c", c)
print("r", r)

