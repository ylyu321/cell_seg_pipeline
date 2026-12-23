"""Refine shared boundaries of trusted cells. No reference masks enter the fit."""
from pathlib import Path
import json,csv
import numpy as np
from scipy import ndimage as nd
from scipy.io import loadmat,savemat
from skimage.segmentation import watershed
import tifffile as tf

from context import run,out,options,read,source,sp,save_labels
cfg=read(run/'step01/settings.json')
nc=read(run/'step01/nuclear/settings.json')
params=options['watershed']
B=loadmat(run/'step03/labels.mat',simplify_cells=True)
org=np.array(cfg['originXYZ0'])
assert np.array_equal(B['originXYZ0'],org)
old=B['labels'].astype('int32')
sp=np.array(cfg['spacingXYZum'])[[1,0,2]]
def box(offset):
    return [slice(int(k),int(k+n)) for k,n in zip(offset,cfg['sizeXYZ'])]
x,y,z=box(org-nc['originXYZ0'])
N=loadmat(run/'step01/nuclear/nuclei.mat')['nuclei'][y,x,z]
x,y,z=box(cfg['offsetXYZ0'])
raw=tf.memmap(source)[z,0,y,x].transpose(1,2,0).astype('f')
assert old.shape==raw.shape==N.shape
with (run/'step04/cell_review.csv').open() as f:
    table={int(r['cellID']):r for r in csv.DictReader(f)}
assert set(table)==set(np.unique(old))-{0}
eligible=np.zeros(old.max()+1,bool)
inside=eligible.copy()
for i,r in table.items():
    inside[i]=not int(r['edge'])
    eligible[i]=bool(int(r['oneToOne'])) and float(r['nuclearContainment'])>=params['containment'] and not int(r['disconnectedNucleus'])
# Only adjust interfaces with two confident matches, including at least one interior cell.
face=np.zeros_like(old,bool)
for axis in range(3):
    a=np.moveaxis(old,axis,0); dest=np.moveaxis(face,axis,0)
    l,r=a[:-1],a[1:]
    e=(l!=r)&eligible[l]&eligible[r]&(inside[l]|inside[r])
    dest[:-1]|=e; dest[1:]|=e
if not face.any():
    print('No confident shared boundary, retaining merged labels.')
    save_labels(old)
    raise SystemExit(0)
band=params['bandUm']
dist=nd.distance_transform_edt(~face,sampling=sp).astype('f')
free=(dist<=band)&eligible[old]&(N==0)
# Keep all independent centroid spheres fixed including their overlaps.
padded=loadmat(run/'step04/seeds.mat')
locked=np.zeros(padded['seeds'].shape,bool,order='F')
for members in padded['members'].ravel():
    locked.ravel(order='F')[np.asarray(members,dtype=int)-1]=True
x,y,z=box(org-nc['originXYZ0'])
free&=~locked[y,x,z]
for dim in range(3):
    np.moveaxis(free,dim,0)[[0,-1]]=False
def blur(v,r):
    return nd.gaussian_filter(v.astype('f',copy=False),r/sp)
mem=blur(raw,.30)
ridge=np.clip((mem-blur(raw,1.65))/45,0,1)
markers=old.copy();markers[free]=0
# Penalize long excursions from label cores as in the constrained watershed.
markers[~eligible[old]]=0
cost=ridge+params['penalty']*nd.distance_transform_edt(markers==0,sampling=sp)**1.55
W=watershed(cost,markers=markers,mask=eligible[old],connectivity=1)
W[~free]=old[~free]
assert np.all(W[free]>0)
def verify(proposal):
    # Parallel simple-point updates. Disjoint 3x3x3 neighborhoods in each batch.
    A=old.copy()
    q=np.array(np.where((proposal!=old)&free)).T
    src=A[tuple(q.T)]
    dst=proposal[tuple(q.T)]
    q=q[eligible[src] & eligible[dst] & (inside[src] | inside[dst])]
    groups=np.ravel_multi_index((q%3).T,(3,3,3))
    offsets=np.indices((3,3,3)).reshape(3,-1).T-1
    faces=np.flatnonzero(abs(offsets).sum(1)==1)
    structure=np.zeros((3,3,3,3),bool)
    structure[1]=nd.generate_binary_structure(3,1)
    for iteration in range(12):
        changed=0
        for c in range(27):
            pts=q[groups==c]
            ix=tuple(pts.T)
            todo=A[ix]!=proposal[ix]
            if not todo.any(): continue
            pts=pts[todo]; ix=tuple(pts.T)
            cube=A[tuple((pts[:,None,:]+offsets).transpose(2,0,1))]
            own=cube==A[ix][:,None]
            own[:,13]=False
            adjacent=own[:,faces]
            ok=adjacent.any(1) & (cube[:,faces]==proposal[ix][:,None]).any(1)
            # All remaining face-neighbors of the donor must still reach each other.
            many=np.flatnonzero(ok & (adjacent.sum(1)>1))
            if len(many):
                starts=np.zeros((len(many),27),bool)
                starts[np.arange(len(many)),faces[adjacent[many].argmax(1)]]=True
                reached=nd.binary_propagation(starts.reshape(-1,3,3,3),structure=structure,
                    mask=own[many].reshape(-1,3,3,3)).reshape(-1,27)
                ok[many]=np.all(reached[:,faces]==adjacent[many],axis=1)
            chosen=tuple(pts[ok].T)
            A[chosen]=proposal[chosen]; changed+=int(ok.sum())
        if not changed: break
    for i,sl in enumerate(nd.find_objects(A),1):
        if i in table: assert sl is not None and nd.label(A[sl]==i)[1]==1
    assert np.array_equal(A>0,old>0) and np.array_equal(A[~free],old[~free])
    assert np.array_equal(old[~eligible[old]],A[~eligible[A]])
    assert np.array_equal(eligible[old],eligible[A])
    print('Proposed',np.sum(proposal!=old),'connected moves',np.sum(A!=old),flush=True)
    return A
W=verify(W)
save_labels(W)
(out/'summary.json').write_text(json.dumps(dict(eligibleIDs=np.flatnonzero(eligible).tolist(),
    movableVoxels=int(free.sum())),indent=2))
