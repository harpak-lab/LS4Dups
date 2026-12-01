import sys
from os.path import join
from LocalDirectory import LOCAL
sys.path.insert(1, join(LOCAL,'Output/'))

from DupArgDisplay import display as display
# from DataOutput import writeToFile, printMatrixToFile