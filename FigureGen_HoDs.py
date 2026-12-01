import sys
from os.path import join, isdir, exists
from os import mkdir
from LocalDirectory import LOCAL
from numpy.random import seed
from numpy import exp, log
from math import log10, sqrt
from Inference.Parallelism import parallel_map
from threading import BoundedSemaphore

import matplotlib.pyplot as plt

seed(0)
sys.path.insert(1, LOCAL)

import Testing.Parameters as Parameters
from Inference.Data import DataModule
from Inference.DupArgInfer import GraphInferenceModule
from Simulation import generateDataFiles
from Simulation.Parameters import GENE_LENGTH

import pickle


# Parameters determining what sort of run this will be
GENERATE_DATA = True # Set to False if you want to use a hand-picked file instead
HAND_PICKED_FILE = None # "Data/Trial7_EXP_TRACT_LENGTH=10^3_CROSS_RATE=10^-8_HOTSPOT_S=0_GC_TOTAL_RATE=10^-4_POP_SIZE=10^3.txt"
assert GENERATE_DATA or HAND_PICKED_FILE != None
SHOW_LIKELIHOOD = False
SKIP_INFERENCE_IF_FILES_EXIST = True

NUM_TRIALS = 10

INFER_CROSSOVER = True

# Gives us a unique directory for every run of the program, to prevent overwriting
expIndex = 0
while (isdir(join(Parameters.TEST_DIRECTORY, "Test{:d}".format(expIndex)))):
    expIndex += 1
THIS_EXPERIMENT = "Test{:d}".format(expIndex)
output_dir = join(Parameters.TEST_DIRECTORY, THIS_EXPERIMENT)
mkdir(output_dir)

# This will be the prefix on files associated
# with the trials we run here
identifier = "HavenRetrials4"


# Functions to help us manage arrays of floats
from Output.PlotData import plot, plotColoredGrid
from Output.SaveCSV import saveCSV, loadCSV
from Output.DataOutput import showCopyingModel
def popFirstValues(arrayList):
    firstValues = [array[0] for array in arrayList]
    for i in range(len(arrayList)):
        arrayList[i] = arrayList[i][1:]
    return firstValues
def logRange(x1, x2, numVals):
    if numVals > 0:
        if numVals == 1:
            yield x1
        else:
            logX1 = log10(x1)
            logX2 = log10(x2)
            for i in range(numVals):
                yield 10 ** (logX1 + (logX2 - logX1)/(numVals - 1) * i)

import numpy as np
from scipy.stats import ttest_ind

if GENERATE_DATA:
    # Fixed params:
    mutation = 2e-1
    crossover = 1e-4
    length = int(1e4)
    separation = int(1e5)
    trials = NUM_TRIALS

    pop = 200
    scale = 4 * pop
    gens = 16 * pop

    gc_total = 2e1
    tract_length = 1e3
    s = 0.9

    trial_params = [{"POP_SIZE": pop, "EXP_TRACT_LENGTH": tract_length, "GC_TOTAL_RATE": gc_total / scale, "HOTSPOT_S": s, "CROSS_RATE": crossover / scale, \
                      "MUT_RATE": mutation / scale, "DUP_SEG_LENGTH": length, "BETWEEN_SEG_LENGTH": separation, "GENERATIONS": gens}]

    
    windowCounts = [45]
    totalWindows = sum(windowCounts)

    # This function call will generate the data files
    # needed for analysis. This could run a long time!
    # The function is designed so that if the program is
    # stopped midway, all trials already completed will
    # stay completed, so that the program can pick up where
    # it left off.
    data_files, params_list = generateDataFiles(trial_params, \
        identifier=identifier, trials = NUM_TRIALS)
    
else:

    # Input a hand-selected data file
    data_files = [HAND_PICKED_FILE]
    params_list = [{"POP_SIZE": 1000, "GC_TOTAL_RATE": 0.0001, \
        "HOTSPOT_S": 0, "CROSS_RATE": 1e-8, "EXP_TRACT_LENGTH": 1000}]

# With the data files generated, containing haplotype data from simulations,
# the rest of the program runs inference on samples of the haplotypes ...

# How many haplotypes to sample for use in inference
SAMPLE_SIZE = 10


# ... to obtain estimates of the generative parameters.
# Estimation is done with a grid search:

# Grid parameters -- set the range
# of values to be considered
# by parameter grid search,
# along with grid resolution
RESOLUTION = 9
LEVELS = 5
NUM_PERMUTATIONS = 1
G_MIN = 1e-10
G_MAX = 1
E_MIN = 1e-10
E_MAX = 1
R_MIN = 1e-10
R_MAX = 1

# A hard maximum on how many sites
# can be used in parameter inference
MAX_SITES = None
TRIAL_COUNT = 1
OVERLAP = 2

# We will maintain an onscreen counter printed as we go, since
# this process can also take a long time and we want to be able
# to estimate the time needed
global counter, existingData, inValleyBin, outOfValleyBin
counter = 1

# We will also load the inferred values into a file as we go, so that
# we can "save our progress" and "pick up where we left off" should the
# program terminate early. Especially useful in case there is an error
# in the plotting functions or we want to tinker with the visuals of the plots,
# so that we don't have to run all the slow inference again
priorDataFile = join(Parameters.DATA_DIRECTORY, identifier + "_inferenceData"+ "_n=" + str(SAMPLE_SIZE) + ".csv")

trueParamHeader = ["TRIAL", "POP_SIZE", "GC_TOTAL_RATE", "HOTSPOT_S", "EXP_TRACT_LENGTH", "CROSS_RATE", "GENERATIONS", "MIN_SITE", "MAX_SITE"]
inferredParamHeader = ["INFERRED_G", "INFERRED_L", "INFERRED_R"]
header = trueParamHeader + inferredParamHeader
if not exists(priorDataFile):
    # This creates a new save file
    existingData = {h:[] for h in header}
    alreadyComputedRows = []
else:
    # This loads an existing save file
    existingData = loadCSV(priorDataFile)
    alreadyComputedRows = []
    numRows = len(existingData[header[0]])
    for r in range(numRows):
        alreadyComputedRows.append({h:existingData[h][r] for h in trueParamHeader + inferredParamHeader})

windowLists = []
centerLists = []
radiusLists = []
for windowCount in windowCounts:
    sites = [0 + (1 - 0) / windowCount * x for x in range(windowCount + 1)]
    centers = [(sites[i] + sites[i+1]) / 2 for i in range(windowCount)]
    centerLists.append(centers)
    radii = [(sites[i+1] - sites[i]) / 2 * OVERLAP for i in range(windowCount)]
    radiusLists.append(radii)
    windowList = []
    for center, radius in zip(centers, radii):
        min_site = max(sites[0], center - radius)
        max_site = min(sites[-1], center + radius)
        windowList.append((min_site, max_site))
    windowLists.append(windowList)


data_params_pairs = list(zip(data_files, params_list))
uncomputed_pairs = []
for file, params in data_params_pairs:
    computedWindow = []
    anyWindowUncomputed = False
    for windowCount, windowList in zip(windowCounts, windowLists):
        for min_site, max_site in windowList:
            anyRowFits = False
            for row in alreadyComputedRows:
                doesTheRowFit = True
                for h in trueParamHeader:
                    if h == "MIN_SITE":
                        if min_site != row[h]:
                            doesTheRowFit = False
                            break
                    elif h == "MAX_SITE":
                        if max_site != row[h]:
                            doesTheRowFit = False
                            break
                    else:
                        if params[h] != row[h]:
                            doesTheRowFit = False
                            break
                if doesTheRowFit:
                    anyRowFits = True
                    break
            if not anyRowFits:
                anyWindowUncomputed = True
                break
        if anyWindowUncomputed:
            break
    if anyWindowUncomputed:
        uncomputed_pairs.append((file, params))
        
data_windows_pairs = []
for file, params in data_params_pairs:
    for windowCount, windowList in zip(windowCounts, windowLists):
        for min_site, max_site in windowList:
            params["MIN_SITE"] = min_site
            params["MAX_SITE"] = max_site
            data_windows_pairs.append((windowCount, params))
uncomputed_windows = list(filter(lambda pair: not any([all([pair[1][h] == row[h] for h in trueParamHeader]) for row in alreadyComputedRows]), data_windows_pairs))
counter += len(data_windows_pairs) - len(uncomputed_windows)

inValleyBin = []
outOfValleyBin = []


data_saving_semaphore = BoundedSemaphore(1)

crossoverRate = None

# Here is the main loop where parameter inference happens
def inferParametersForDataFile(pair):
    global counter, existingData, inValleyBin, outOfValleyBin, crossoverRate
    data_file, params = pair
    if params['GC_TOTAL_RATE'] >= 1:
        # We do not run simulations with gene conversion rates this large
        return

    dm = DataModule.read_SLiM_data(data_file, sample_size=SAMPLE_SIZE)
    gm = GraphInferenceModule(dm)

    if INFER_CROSSOVER:
        if crossoverRate == None:
            crossInfParams = gm.inferCrossoverRate(resolution=RESOLUTION, numLevels=LEVELS)
            _, _, inferred_r = crossInfParams[0]
            crossoverRate = inferred_r
        else:
            inferred_r = crossoverRate
    else:
        inferred_r = params["CROSS_RATE"]

    for windowCount, windowList, centers, radii in zip(windowCounts, windowLists, centerLists, radiusLists):
    
        trials = TRIAL_COUNT
        inferred_gs = []
        inferred_ls = []

        for min_site, max_site in windowList:
            params["MIN_SITE"] = min_site
            params["MAX_SITE"] = max_site
            rowExists = any([all([params[h] == row[h] for h in trueParamHeader]) for row in alreadyComputedRows])
            skip = SKIP_INFERENCE_IF_FILES_EXIST and rowExists
            if skip:
                # This is the case in which we have already saved the parameter values in our
                # file, so we can skip running inference
                counter += 1
                
                rowIndex = [all([params[h] == row[h] for h in trueParamHeader]) for row in alreadyComputedRows].index(True)
                row = alreadyComputedRows[rowIndex]


                inferred_gs.append(row["INFERRED_G"])
                inferred_ls.append(row["INFERRED_L"])

                if SHOW_LIKELIHOOD:
                    curve_dump = join(Parameters.DATA_DIRECTORY, "Likelihood_Window_%s_%f_%f.bin" % (str(params), min_site, max_site))
                    likelihoodsToPlot = exists(curve_dump)
                    if likelihoodsToPlot:
                        with open(curve_dump, 'rb') as f:
                            likelihoods = pickle.load(f)
                            f.close()
 
            else:

                # In this case we didn't find the given generative parameter setting in our
                # data file, so we have to run inference

                output_params, likelihoods = gm.inferParams(inferG = True, inferE = True, inferR = False, gRateRange=(G_MIN, G_MAX), \
                            eRateRange=(E_MIN, E_MAX), rRateRange=(inferred_r, inferred_r), windowRange=(min_site, max_site), likelihoodCurves=True)

                likelihoodsToPlot = True

                if isinstance(output_params, tuple):
                    output_params = list(output_params) # we'll need it in list form so we can "pop" elements later

                g_vals = popFirstValues(output_params)
                inferred_g = sum(g_vals) / len(g_vals)
                
                e_vals = popFirstValues(output_params)
                l_vals = [1/e for e in e_vals]
                inferred_l = sum(l_vals) / len(l_vals)
                
                inferred_gs.append(inferred_g)
                inferred_ls.append(inferred_l)

                if SHOW_LIKELIHOOD:
                    curve_dump = join(output_dir, "Likelihood_Window_%s_%f_%f.bin" % (str(params), min_site, max_site))
                    with open(curve_dump, 'wb') as f:
                        pickle.dump(likelihoods, f)
                        f.close()
            
            

            if SHOW_LIKELIHOOD and likelihoodsToPlot:
                curve_file = join(output_dir, "Likelihood_Window_%s_%f_%f.png" % (str(params), min_site, max_site))
                xs = list(likelihoods.keys())
                ys = [likelihoods[x] for x in xs]
                k = 2
                xs = [[x[j] for x in xs] for j in range(k)]
                for j in range(k):
                    xs[j] = [log10(x) for x in xs[j]]
                x = [10 ** g for g in xs[0]]
                y = [1/(10 ** e) for e in xs[1]]
                xMax = G_MAX
                xMin = G_MIN
                xDist = (log(xMax) - log(xMin)) / (RESOLUTION-1)
                xMin = exp( log(xMin) - xDist/2 )
                xMax = exp( log(xMax) + xDist/2 )
                yMax = 1/E_MIN
                yMin = 1/E_MAX
                yDist = (log(yMax) - log(yMin)) / (RESOLUTION-1)
                yMin = exp( log(yMin) - yDist/2 )
                yMax = exp( log(yMax) + yDist/2 )
                plotColoredGrid(x, y, ys, xMin, xMax, RESOLUTION, yMin, yMax, RESOLUTION, curve_file, \
                                xlabel = "gene conversion acceptance parameter", ylabel = "tract length parameter", \
                                zlabel = "-log likelihood", title = "Likelihood of data given gene conversion parameters")

            if not skip:

                data_saving_semaphore.acquire()
                for h in trueParamHeader:
                    existingData[h].append(params[h])

                existingData["INFERRED_G"].append(inferred_g)
                existingData["INFERRED_L"].append(inferred_l)
                existingData["INFERRED_R"].append(inferred_r)

                saveCSV(priorDataFile, existingData)

                s = "----- %i / %i ------"%(counter, totalWindows)
                print(s)
                progress_bar_length = 100
                print("*" * progress_bar_length)
                print("*" * int(progress_bar_length * counter / len(data_files)) + (" %i%%" % int(100 * counter / len(data_files))))
                print("*" * progress_bar_length)
                print("-" * len(s))
                counter += 1

                data_saving_semaphore.release()

            
        inferred_totals = [g * l for g, l in zip(inferred_gs, inferred_ls)]

        WIDTH = 2 * params['EXP_TRACT_LENGTH']

        withinValley = [i for i in range(0, len(centers), OVERLAP) if abs(centers[i] - 1/2) < WIDTH / GENE_LENGTH]
        valuesInside = [inferred_totals[i] for i in withinValley]
        valuesOutside = [inferred_totals[i] for i in range(0, len(centers), OVERLAP) if i not in withinValley]
        inValleyBin += valuesInside
        outOfValleyBin += valuesOutside
        result = ttest_ind(valuesInside, valuesOutside)
        tStat = result.statistic
        p = result.pvalue

        filename = join(output_dir, "TotalG_Scatter_Plot_s={:.1f}_windows={:.2f}_gens={:.2f}_trial={:d}.pdf".format(params["HOTSPOT_S"], windowCount, params["GENERATIONS"], params["TRIAL"]))
        ax = plt.axes()
        ax.set_yscale("log")
        ax.plot(centers, inferred_totals)
        ax.errorbar(x= centers, y= inferred_totals, xerr= radii, fmt='o')
        ax.axvline(x=0.5, color='r')
        plt.savefig(filename)
        plt.close()
        # plot(xs = centers, ys = inferred_totals, xErrorBars=radii, filename = filename, \
        #         xlabel = "Position", \
        #         ylabel = "Inferred per-locus gene conversion rate", \
        #         title = "T = {:.6f}, p = {:.6f}".format(tStat, p), showRegressionLine=False, highlightSites=[0.5], logScale=False, yLog = True)

        # filename = join(output_dir, "InitG_Scatter_Plot_s={:.1f}_windows={:.2f}_gens={:.2f}".format(params["HOTSPOT_S"], windowCount, params["GENERATIONS"]))
        # plot(xs = centers, ys = inferred_gs, xErrorBars=radii, filename = filename, \
        #         xlabel = "Position", \
        #         ylabel = "Inferred gene conversion initiation rate", \
        #         title = "", showRegressionLine=False, highlightSites=[0.5], logScale=False, yLog = True)

        # filename = join(output_dir, "TractLength_Scatter_Plot_s={:.1f}_windows={:.2f}_gens={:.2f}".format(params["HOTSPOT_S"], windowCount, params["GENERATIONS"]))
        # plot(xs = centers, ys = inferred_ls, xErrorBars=radii, filename = filename, \
        #         xlabel = "Position", \
        #         ylabel = "Inferred tract length", \
        #         title = "", showRegressionLine=False, highlightSites=[0.5], logScale=False, yLog = True)


        
    return None

parallel_map(inferParametersForDataFile, data_params_pairs, n=1)

result = ttest_ind(inValleyBin, outOfValleyBin)
tStat = result.statistic
p = result.pvalue
print("T = {:.9f}, p = {:.9f}".format(tStat, p))
# Now that we have inferred
# all parameters, it remains only
# to plot the results.



