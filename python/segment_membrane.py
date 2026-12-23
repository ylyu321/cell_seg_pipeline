"""Predict independent XY, XZ and YZ masks with clipped inference margins."""
from context import options,run,out,data,m,read
import json, importlib.metadata, os, shutil
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from scipy.ndimage import zoom
import tifffile as tif

def main():
    B=run/'step00'
    c=options['cellpose']
    cache=options['cachedPredictions']
    b=loadmat(B/'settings.mat',simplify_cells=True)
    assert b['method']=='toolbox' and b['M']['tiffSHA256']==m['tiffSHA256']
    assert (data/m['tiffFile']).stat().st_size==m['tiffBytes']
    assert m['channelNames'][0]=='membrane' and m['t']==0
    spacing=m['spacingXYZum']
    nx,ny,depth=map(int,m['sizeXYZ'])
    nz=round((depth-1)*spacing[2]/spacing[0])+1
    x,y,z,w,h,d=options['box']
    pad=c['pad']
    zmap=np.floor(np.arange(z,z+d)*(nz-1)/(depth-1)+.5).astype(int)
    r0=max(0,int(zmap[0])-pad)
    r1=min(nz,int(zmap[-1])+1+pad)
    params=dict(batch_size=c['batch'],do_3D=False,normalize=True,diameter=c['diameter'] or None,
                flow_threshold=c['flow'],cellprob_threshold=c['cellprob'],min_size=c['minSize'])
    cfg=dict(source=m['tiffFile'],sha256=m['tiffSHA256'],originXYZ0=(m['originXYZ0']+[x,y,z]).tolist(),
             offsetXYZ0=[x,y,z],sizeXYZ=[w,h,d],spacingXYZum=spacing.tolist(),t=0,C=0,
             channels=m['channelNames'].tolist(),input='B_XY_toolbox',bounds=b['bounds'].tolist(),
             clip=float(b['clipLimit']),tiles=b['tiles'].tolist(),roi=None,model='cpsam',
             cellpose=importlib.metadata.version('cellpose'),params=params,padding=pad,
             zRows=nz,zMapping=f'linear endpoint-aligned, row0=z0*(zRows-1)/{depth-1}',
             row0=int(zmap[0]),localRows=(zmap-zmap[0]).tolist(),
             axes={'XY':'Y,X','XZ':'Zr,X','YZ':'Zr,Y'})
    if cache:
        saved=read(Path(cache)/'settings.json')
        assert saved==cfg, 'Cached membrane settings differ'
        for axis in cfg['axes']:
            shutil.copytree(Path(cache)/axis,out/axis)
        (out/'settings.json').write_text(json.dumps(cfg,indent=2))
        return
    (out/'settings.json').write_text(json.dumps(cfg,indent=2))
    x0,y0=max(0,x-pad),max(0,y-pad)
    xs,ys=slice(x0,min(nx,x+w+pad)),slice(y0,min(ny,y+h+pad))
    px,py=x-x0,y-y0
    V=np.empty((depth,ys.stop-y0,xs.stop-x0),np.uint16)
    for k in range(depth):
        V[k]=tif.imread(B/f'C1{k:04d}.tif')[ys,xs]
    os.environ.setdefault('PYTORCH_ENABLE_MPS_FALLBACK','1')
    from cellpose import models
    model=models.CellposeModel(gpu=c['gpu'],pretrained_model='cpsam')
    print('Device',model.device,flush=True)
    for axis,start,count in [('XY',z,d),('XZ',y,h),('YZ',x,w)]:
        folder=out/axis
        folder.mkdir(exist_ok=True)
        for i in range(count):
            path=folder/f'{start+i:04d}.tif'
            if path.exists(): continue
            if axis=='XY':
                image=V[z+i]
                region=np.s_[py:py+h,px:px+w]
            else:
                plane=V[:,py+i,:] if axis=='XZ' else V[:,:,px+i]
                image=zoom(plane,(nz/depth,1),order=1)[r0:r1]
                xslice=slice(px,px+w) if axis=="XZ" else slice(py,py+h)
                region=np.s_[zmap[0]-r0:zmap[-1]-r0+1,xslice]
            masks=model.eval(np.ascontiguousarray(image),**params)[0]
            assert masks.shape==image.shape and masks.min()>=0 and masks.max()<65536
            tmp=path.with_suffix('.tmp')
            tif.imwrite(tmp,masks[region].astype('uint16'))
            assert np.array_equal(tif.imread(tmp),masks[region])
            tmp.replace(path)
            if (i+1)%12==0 or i+1==count: print(axis,i+1,count,flush=True)

if __name__=='__main__': main()
