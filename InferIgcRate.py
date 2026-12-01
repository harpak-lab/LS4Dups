import sys
from LocalDirectory import LOCAL
from numpy.random import seed
seed(0)
sys.path.insert(1, LOCAL)

from Inference.Data import DataModule
from Inference.DupArgInfer import GraphInferenceModule

import argparse

parser = argparse.ArgumentParser()
parser.add_argument("--file", type=str)
parser.add_argument("--bounds", type=float, nargs=4, default=None)
parser.add_argument("--crossover", type=float, default=None)
parser.add_argument("--popSize", type=int, default=None)
parser.add_argument("--sampleSize", type=int, default=15)
parser.add_argument("--scale", type=float, default=1)

args = parser.parse_args()

data_file = args.file
cross_rate = args.crossover
effectivePopSize = args.popSize
sampleSize = args.sampleSize
bounds1 = args.bounds[0], args.bounds[1]
bounds2 = args.bounds[2], args.bounds[3]
separation = args.bounds[2] - args.bounds[0]
scale = args.scale

# Grid parameters -- set the range
# of values to be considered
# by parameter grid search,
# along with grid resolution
RESOLUTION = 9
LEVELS = 5
INFER_G = True
INFER_E = True
INFER_R = (cross_rate == None)
NUM_PERMUTATIONS = 1
G_MIN = 1e-10
G_MAX = 1
E_MIN = 1e-10
E_MAX = 1
R_MIN = 1e-10
R_MAX = 1

def popFirstValues(arrayList):
    firstValues = [array[0] for array in arrayList]
    for i in range(len(arrayList)):
        arrayList[i] = arrayList[i][1:]
    return firstValues

dm = DataModule.read_SLiM_data(data_file, sample_size=sampleSize, region1Bounds=bounds1, region2Bounds=bounds2, scale=scale, separation=separation)
gm = GraphInferenceModule(dm)

output_params = gm.inferParams(INFER_G, INFER_E, INFER_R, gRateRange=(G_MIN, G_MAX), \
            eRateRange=(E_MIN, E_MAX), rRateRange=(R_MIN, R_MAX) if INFER_R else (cross_rate, cross_rate))

if isinstance(output_params, tuple):
    output_params = list(output_params) # we'll need it in list form so we can "pop" elements

if INFER_G:
    g_vals = popFirstValues(output_params)
    inferred_g = sum(g_vals) / len(g_vals)
    if effectivePopSize != None:
        # take away population scaling
        inferred_g /= (4 * effectivePopSize)
        print("Inferred IGC initiation rate:")
        print(inferred_g)
    else:
        print("Inferred IGC initiation rate (scaled by unknown effective population size):")
        print(inferred_g)

if INFER_E:
    e_vals = popFirstValues(output_params)
    l_vals = [1/e for e in e_vals]
    inferred_l = sum(l_vals) / len(l_vals)
    print("Inferred tract length (in base pairs):")
    print(inferred_l)

if INFER_R:
    r_vals = popFirstValues(output_params)
    inferred_r = sum(r_vals) / len(r_vals)
    if effectivePopSize != None:
        # take away population scaling
        inferred_r /= (4 * effectivePopSize)
        print("Inferred crossover rate:")
        print(inferred_r)
    else:
        print("Inferred crossover rate (scaled by unknown effective population size):")
        print(inferred_r)
