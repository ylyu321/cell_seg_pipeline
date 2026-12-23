"""Segment raw nuclei in a separately padded box."""
from context import options,out as root,data,m,read
from pathlib import Path
import json,importlib.metadata,os,shutil
import numpy as np
from scipy.io import loadmat,savemat
import tifffile as tf
os.environ.setdefault('PYTORCH_ENABLE_MPS_FALLBACK','1')
out=root/'nuclear'
p=options['cellpose']
c=json.loads((root/'settings.json').read_text())
path=data/m['tiffFile']
assert path.stat().st_size==m['tiffBytes'] and m['tiffSHA256']==c['sha256']
assert m['t']==0 and m['channelNames'][1]=='nuclei'
assert np.allclose(m['spacingXYZum'],c['spacingXYZum'])
assert np.array_equal(m['originXYZ0']+c['offsetXYZ0'],c['originXYZ0'])
raw=tf.memmap(path)
nx,ny,nz=m['sizeXYZ']
assert raw.shape==(nz,2,ny,nx) and raw.dtype==np.uint16
pad=np.array(p['nuclearPad'])
start=np.array(c['offsetXYZ0'])
lo=np.maximum(0,start-pad)
size=np.minimum(m['sizeXYZ'],start+c['sizeXYZ']+pad)-lo
x,y,z=[slice(int(a),int(a+b)) for a,b in zip(lo,size)]
I=raw[z,1,y,x].copy()
sp=m['spacingXYZum']
params=dict(do_3D=True,z_axis=0,normalize=True,batch_size=p['batch'],diameter=None,
            anisotropy=float(sp[2]/sp[0]),cellprob_threshold=p['nuclearProb'],min_size=p['nuclearMin'])
out.mkdir(exist_ok=True)

cfg=dict(source=path.name,sha256=c['sha256'],offsetXYZ0=lo.tolist(),sizeXYZ=size.tolist(),
         originXYZ0=(m['originXYZ0']+lo).tolist(),spacingXYZum=sp.tolist(),C=1,t=0,
         model='cpsam',cellpose=importlib.metadata.version('cellpose'),params=params,
         padXYZ=(start-lo).tolist(),roi=None)
if options['cachedPredictions']:
    cache=Path(options['cachedPredictions'])/'nuclear'
    saved=read(cache/'settings.json')
    assert {k:saved[k] for k in cfg}==cfg, 'Cached nuclear settings differ'
    for file in ['settings.json','nuclei.mat']:
        shutil.copy2(cache/file,out/file)
    assert loadmat(out/'nuclei.mat')['nuclei'].shape==tuple(size[[1,0,2]])
    raise SystemExit(0)
from cellpose import models
model=models.CellposeModel(gpu=p['gpu'],pretrained_model='cpsam')
cfg['device']=str(model.device)
print(cfg,flush=True)
labels,flows,_=model.eval(I,**params)
assert labels.shape==I.shape and labels.min()==0
print('Nuclei',np.unique(labels[labels>0]).size,'coverage',np.mean(labels>0),flush=True)
savemat(out/'nuclei.mat',dict(nuclei=labels.transpose(1,2,0).astype(np.uint32)))
assert np.array_equal(loadmat(out/'nuclei.mat')['nuclei'].transpose(2,0,1),labels)
(out/'settings.json').write_text(json.dumps(cfg,indent=2))
