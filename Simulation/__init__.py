import sys
from os.path import join
from LocalDirectory import LOCAL
sys.path.insert(1, join(LOCAL, 'Simulation/'))

from Simulation.Simulation import forwardSimulate as forwardSimulate, generateDataFiles as generateDataFiles
from Simulation.Parameters import GENE_LENGTH, CROSSOVER_RATE