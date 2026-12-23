"""Configuration and paths shared by command-line stages."""
import json
import sys
from pathlib import Path
from scipy.io import loadmat
import numpy as np

config_file=Path(sys.argv[1])
options=json.loads(config_file.read_text())
out=config_file.parent
run=Path(options['run'])
data=Path(options['root'])/'data'
m=loadmat(data/'metadata.mat',simplify_cells=True)
source=data/options['source']
assert source.stat().st_size==m['tiffBytes'] and options['sha256']==m['tiffSHA256']
assert np.array_equal(m['originXYZ0']+options['offsetXYZ0'],options['originXYZ0'])
sp=np.array(options['spacingXYZum'])[[1,0,2]]

def read(path):
    return json.loads(path.read_text())

def save_labels(labels,**extra):
    from scipy.io import savemat
    assert list(labels.shape)==np.array(options['sizeXYZ'])[[1,0,2]].tolist()
    assert labels.min()>=0
    savemat(out/'labels.mat',dict(labels=labels.astype(np.uint32),originXYZ0=options['originXYZ0'],
                                 spacingXYZum=options['spacingXYZum'],**extra))
