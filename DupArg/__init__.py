import sys
from os.path import join
from LocalDirectory import LOCAL
sys.path.insert(1, join(LOCAL, 'DupArg/'))

from DupArg.Parameters_ import NUM_GENES
from DupArg.Color_ import Color as Color
from DupArg.SiteMap_ import SiteMap
from DupArg.MutationMap_ import MutationMap as MutationMap
from DupArg.Graph_ import Graph as Graph
from DupArg.TreePlus_ import TreePlus as TreePlus, FullTree as FullTree
from DupArg.Generator_ import GraphGenerator as GraphGenerator, TreePlusGenerator as TreePlusGenerator