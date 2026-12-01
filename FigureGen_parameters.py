import sys
from os.path import join, isdir, exists
from os import mkdir
from LocalDirectory import LOCAL
from numpy.random import seed
from numpy import exp, log
from math import log10, sqrt
from Inference.Parallelism import parallel_map
from threading import BoundedSemaphore

seed(0)
sys.path.insert(1, LOCAL)

import Testing.Parameters as Parameters
from Inference.Data import DataModule
from Inference.DupArgInfer import GraphInferenceModule
from Simulation import generateDataFiles
import pickle

from Inference.CoalescentModel import CoalescentModel

# Parameters determining what sort of run this will be
GENERATE_DATA = True # Set to False if you want to use a hand-picked file instead
HAND_PICKED_FILE = None # "Data/Trial7_EXP_TRACT_LENGTH=10^3_CROSS_RATE=10^-8_HOTSPOT_S=0_GC_TOTAL_RATE=10^-4_POP_SIZE=10^3.txt"
assert GENERATE_DATA or HAND_PICKED_FILE != None
SHOW_LIKELIHOOD = False
SKIP_INFERENCE_IF_FILES_EXIST = True
SKIP_GENERATION = False
INFER_CROSSOVER = True

FILTER_NULL_RESULTS = False


# Gives us a unique directory for every run of the program, to prevent overwriting
expIndex = 0
while (isdir(join(Parameters.TEST_DIRECTORY, "Test{:d}".format(expIndex)))):
    expIndex += 1
THIS_EXPERIMENT = "Test{:d}".format(expIndex)
output_dir = join(Parameters.TEST_DIRECTORY, THIS_EXPERIMENT)
mkdir(output_dir)

# This will be the prefix on files associated
# with the trials we run here
identifier = "InferenceRetrial"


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

if GENERATE_DATA:
    # Fixed params:
    mutation = 1e-2
    crossover = 1e-4
    length = int(1e5)
    separation = int(1e5)
    trials = 1

    a = int(10 ** 1/2)

    pop_sizes = [200, 500]

    # measuring gc initiation trials
    gc_init =      [1e-6, 1e-5, 1e-4, 1e-3,  1e-2, 1e-1]
    tract_length = [1e1,  1e1,  1e1,  1e1,   1e1,  1e1]

    gc_init +=      [1e-6, 1e-5, 1e-4, 1e-3,  1e-2, 1e-1]
    tract_length += [1e3,  1e3,  1e3,  1e3,   1e3,  1e3]

    # measuring tract length trials
    tract_length += [1e1,  int(a * 1e1), 1e2,  int(a * 1e2), 1e3]
    gc_init +=      [1e-4, 1e-4,         1e-4, 1e-4,         1e-4]

    tract_length += [1e1,  int(a * 1e1), 1e2,  int(a * 1e2), 1e3]
    gc_init +=      [1e-2, 1e-2,         1e-2, 1e-2,         1e-2]

    # create a list of trials
    trial_params = []
    for pop in pop_sizes:
        for i in range(len(gc_init)):
            g = gc_init[i]
            tl = tract_length[i]
            scale = 4 * pop
            total_gc = g * tl
            c = total_gc / scale
            r = crossover / scale
            m = mutation / scale
            cm = CoalescentModel(r = crossover, c = total_gc)
            expectedCoalescenceTime = cm.approximateExpectedTime(2 * pop) * (2 * pop)
            gens = int(5 * expectedCoalescenceTime)
            tooMuchIGC = (pop > 500 and total_gc > 1e-1) or (pop > 200 and total_gc > 1e2)
            tooManyGens = gens > 200000
            tooMuchTime = tooMuchIGC or tooManyGens
            if not tooMuchTime:
                trial_params.append({"POP_SIZE": pop, "EXP_TRACT_LENGTH": tl, "GC_TOTAL_RATE": c, "HOTSPOT_S": 0, "CROSS_RATE": r, "MUT_RATE": m, "DUP_SEG_LENGTH": length, "BETWEEN_SEG_LENGTH": separation, "GENERATIONS": gens})

    # This function call will generate the data files
    # needed for analysis. This could run a long time!
    # The function is designed so that if the program is
    # stopped midway, all trials already completed will
    # stay completed, so that the program can pick up where
    # it left off.
    data_files, params_list = generateDataFiles(paramSettings=trial_params, \
        identifier=identifier, skip_generation = SKIP_GENERATION, trials=trials)
    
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
INFER_G = True
INFER_E = True
INFER_R = False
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

# We will maintain an onscreen counter printed as we go, since
# this process can also take a long time and we want to be able
# to estimate the time needed
global counter, existingData
counter = 1

# We will also load the inferred values into a file as we go, so that
# we can "save our progress" and "pick up where we left off" should the
# program terminate early. Especially useful in case there is an error
# in the plotting functions or we want to tinker with the visuals of the plots,
# so that we don't have to run all the slow inference again
priorDataFile = join(Parameters.DATA_DIRECTORY, identifier + "_inferenceData"+ "_n=" + str(SAMPLE_SIZE) + ".csv")

trueParamHeader = ["POP_SIZE", "GC_TOTAL_RATE", "HOTSPOT_S", "EXP_TRACT_LENGTH", "CROSS_RATE"]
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
        alreadyComputedRows.append({h:existingData[h][r] for h in trueParamHeader})

data_params_pairs = list(zip(data_files, params_list))
uncomputed_pairs = list(filter(lambda pair: not any([all([pair[1][h] == row[h] for h in trueParamHeader]) for row in alreadyComputedRows]), data_params_pairs))
counter += len(data_params_pairs) - len(uncomputed_pairs)

data_saving_semaphore = BoundedSemaphore(1)

crossoverRate = None
# Here is the main loop where parameter inference happens
def inferParametersForDataParamsPair(pair):
    global counter, existingData, crossoverRate
    data_file, params = pair
    if params['GC_TOTAL_RATE'] >= 1:
        # We do not run simulations with gene conversion rates this large
        return
    
    trials = TRIAL_COUNT
    inferred_gs = []
    inferred_ls = []
    
    for i in range(trials):
        dm = DataModule.read_SLiM_data(data_file, sample_size=SAMPLE_SIZE, \
                                       region1Bounds = (0, length/(2 * length + separation)), \
                                       region2Bounds = ((length + separation)/(2 * length + separation),1), \
                                       scale = 2 * length + separation, separation = length + separation)
        gm = GraphInferenceModule(dm)
        rowExists = any([all([params[h] == row[h] for h in trueParamHeader]) for row in alreadyComputedRows])
        if SKIP_INFERENCE_IF_FILES_EXIST and \
            len(alreadyComputedRows) > 0 and rowExists:
            # This is the case in which we have already saved the parameter values in our
            # file, so we can skip running inference
            return
        else:
            if INFER_CROSSOVER:
                if crossoverRate == None:
                    crossInfParams = gm.inferCrossoverRate(resolution=RESOLUTION, numLevels=LEVELS)
                    _, _, inferred_r = crossInfParams[0]
                    crossoverRate = inferred_r
                else:
                    inferred_r = crossoverRate
            else:
                inferred_r = params["CROSS_RATE"]
            # In this case we didn't find the given generative parameter setting in our
            # data file, so we have to run inference

            output_params, likelihoods = gm.inferParams(INFER_G, INFER_E, INFER_R, gRateRange=(G_MIN, G_MAX), \
                        eRateRange=(E_MIN, E_MAX), rRateRange=(R_MIN, R_MAX) if INFER_R else (inferred_r,inferred_r), likelihoodCurves=True, gridResolution=RESOLUTION, numLevels=LEVELS, max_sites=10000)

            # output_params, likelihoods = gm.inferParams(inferG = INFER_G, inferE = INFER_E, inferR = INFER_R, \
            #             gridResolution = RESOLUTION, numLevels = LEVELS, gRateRange=(G_MIN, G_MAX), \
            #             eRateRange=(E_MIN, E_MAX), rRateRange=(R_MIN, R_MAX) if INFER_R else (params['CROSS_RATE'], params['CROSS_RATE']), \
            #             likelihoodCurves = True, max_sites = MAX_SITES)
            
            if SHOW_LIKELIHOOD:
                curve_file = join(output_dir, "Likelihood_Window_%s_%i.png" % (str(params), i))
                curve_dump = join(output_dir, "Likelihood_Window_%s_%i.bin" % (str(params), i))
                with open(curve_dump, 'wb') as f:
                    pickle.dump(likelihoods, f)
                    f.close()
                xs = list(likelihoods.keys())
                ys = [likelihoods[x] for x in xs]
                k = sum([INFER_G, INFER_E, INFER_R])
                xs = [[x[j] for x in xs] for j in range(k)]
                for j in range(k):
                    xs[j] = [log10(x) for x in xs[j]]
                if INFER_R and not INFER_G and not INFER_E:
                    plot(xs[0], ys, curve_file, xlabel = "log crossover parameter", ylabel = "-log likelihood", title = "Likelihood of data given crossover parameter")
                elif INFER_G and not INFER_R and not INFER_E:
                    plot(xs[0], ys, curve_file, xlabel = "log gene conversion acceptance parameter", ylabel = "-log likelihood", title = "Likelihood of data given gene conversion acceptance parameter")
                elif INFER_G and INFER_E and not INFER_R:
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
                elif INFER_G and INFER_R and not INFER_E:
                    plotColoredGrid(xs[0], xs[1], ys, curve_file, xlabel = "log gene conversion acceptance parameter", ylabel = "log crossover parameter", zlabel = "-log likelihood", title = "Likelihood of data given recombination parameters")

            if isinstance(output_params, tuple):
                output_params = list(output_params) # we'll need it in list form so we can "pop" elements later

            g_vals = popFirstValues(output_params)
            inferred_gs.append(sum(g_vals) / len(g_vals))
            
            e_vals = popFirstValues(output_params)
            l_vals = [1/e for e in e_vals]
            inferred_ls.append(sum(l_vals) / len(l_vals))

    good_trials = [t for t in range(trials) if inferred_gs[t] > G_MIN and inferred_ls[t] > E_MIN]
    if len(good_trials) > 0:
        inferred_g = exp( sum([log(inferred_gs[t]) for t in good_trials]) / len(good_trials) )
        inferred_l = exp( sum([log(inferred_ls[t]) for t in good_trials]) / len(good_trials) )
    else:
        good_trials = list(range(trials))
        inferred_g = exp( sum([log(inferred_gs[t]) for t in good_trials]) / len(good_trials) )
        inferred_l = exp( sum([log(inferred_ls[t]) for t in good_trials]) / len(good_trials) )

    data_saving_semaphore.acquire()
    for h in trueParamHeader:
        existingData[h].append(params[h])
    
    existingData["INFERRED_G"].append(inferred_g)
    existingData["INFERRED_L"].append(inferred_l)
    existingData["INFERRED_R"].append(inferred_r)

    saveCSV(priorDataFile, existingData)


    s = "----- %i / %i ------"%(counter, len(data_files))
    print(s)
    progress_bar_length = 100
    print("*" * progress_bar_length)
    print("*" * int(progress_bar_length * counter / len(data_files)) + (" %i%%" % int(100 * counter / len(data_files))))
    print("*" * progress_bar_length)
    print("-" * len(s))
    counter += 1
    data_saving_semaphore.release()

    return inferred_g, inferred_l, inferred_r

parallel_map(inferParametersForDataParamsPair, uncomputed_pairs, n=1)
    
# Now that we have inferred
# all parameters, it remains only
# to plot the results.

if FILTER_NULL_RESULTS:
    outlier_indices = [i for i in range(len(existingData["INFERRED_G"])) if existingData["INFERRED_G"][i] <= G_MIN or existingData["INFERRED_L"][i] <= 1/E_MAX]
    data = {key: [existingData[key][i] for i in range(len(existingData[key])) if i not in outlier_indices] for key in existingData.keys()}
else:
    data = existingData

pop_sizes = data["POP_SIZE"]
total_gcs = data["GC_TOTAL_RATE"]
true_ls = data["EXP_TRACT_LENGTH"]
true_rs = data["CROSS_RATE"]
true_gs = [g_total / l for g_total, l in zip(total_gcs, true_ls)]
inferred_gs = data["INFERRED_G"]
inferred_ls = data["INFERRED_L"]
inferred_totals = [g * l for g, l in zip(inferred_gs, inferred_ls)]

# inferred_gs_descaled = [g / n for n, g in zip(pop_sizes, inferred_gs)]
# inferred_ls_descaled = [l * n for n, l in zip(pop_sizes, inferred_ls)]
# inferred_totals_descaled = inferred_totals

total_gcs_scaled = [g * l * n for n, g, l in zip(pop_sizes, true_gs, true_ls)]
true_gs_scaled = [g * n for n, g in zip(pop_sizes, true_gs)]
true_ls_scaled = [l for n, l in zip(pop_sizes, true_ls)] # [l / n for n, l in zip(pop_sizes, true_ls)]

filename = join(output_dir, "TotalG_Scatter_Plot")
plot(xs = total_gcs_scaled, ys = inferred_totals, filename = filename, \
        xlabel = "Population-scaled per-locus gene conversion rate", \
        ylabel = "Inferred per-locus gene conversion rate", \
        title = "", showRegressionLine=False)

filename = join(output_dir, "InitG_Scatter_Plot")
plot(xs = true_gs_scaled, ys = inferred_gs, filename = filename, \
        xlabel = "Population-scaled initiation rate", \
        ylabel = "Inferred gene conversion initiation rate", \
        title = "", showRegressionLine=False)

filename = join(output_dir, "TractLength_Scatter_Plot")
plot(xs = true_ls_scaled, ys = inferred_ls, filename = filename, \
        xlabel = "Generative tract length", \
        ylabel = "Inferred tract length", \
        title = "", showRegressionLine=False)
