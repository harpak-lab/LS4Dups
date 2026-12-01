import sys
from os.path import join
from LocalDirectory import LOCAL
sys.path.insert(1, join(LOCAL, 'Inference/'))


from Inference.DoInference import InferenceModule as InferenceModule
from Inference.Data import DataModule as DataModule