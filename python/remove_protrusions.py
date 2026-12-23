"""Evaluate thin distal regions and reassign supported transfers to neighbors."""
import csv
import numpy as np
from scipy import ndimage as nd
from scipy.io import loadmat
from context import options as config,run,out,sp,save_labels
from regularize import inputs,contacts

p=config['protrusions']

def candidates(a,raw,ids):
    boxes=nd.find_objects(a)
    for j in ids:
        sl=tuple(slice(max(0,b.start-4),b.stop+4) for b in boxes[j-1])
        m=a[sl]==j
        inside=nd.distance_transform_edt(m,sampling=sp)
        core=inside>p['openingUm']
        if not core.any(): continue
        opened=m & (nd.distance_transform_edt(~core,sampling=sp)<=p['openingUm'])
        dist=nd.distance_transform_edt(~opened,sampling=sp)
        cc,n=nd.label(m & (dist>p['distalUm']))
        for k,box in enumerate(nd.find_objects(cc),1):
            pts=np.argwhere(cc[box]==k)+[b.start for b in box]
            length=dist[tuple(pts.T)].max()
            if length<min(.82,p['reachUm']): continue
            q=pts+[b.start for b in sl]
            yield j,q,length,inside[tuple(pts.T)].max()
def trim(a,raw,lock,ids,baseline):
    b=a.copy()
    area=contacts(a)
    orig=np.bincount(baseline.ravel())
    counts=np.bincount(a.ravel())
    g=nd.gaussian_filter(raw,p['blurUm']/sp)
    rows=[]
    for j,q,d,w in candidates(a,raw,ids):
        row=dict(id=j,voxels=len(q),reach_um=d,radius_um=w,centerYXZ1=str(q.mean(0).round().astype(int)+1),contrast=None,result='geometry')
        rows.append(row)
        if d<p['reachUm'] or w>p['radiusUm'] or len(q)*sp.prod()>p['maxUm3']: continue
        if lock[tuple(q.T)].any(): row['result']='locked';continue
        start=q.min(0)-1
        if (start<0).any() or (q.max(0)+1>=a.shape).any(): row['result']='crop';continue
        sl=tuple(slice(u,v+2) for u,v in zip(start,q.max(0)))
        v=b[sl].copy()
        mask=np.zeros(v.shape,bool);mask[tuple((q-start).T)]=True
        ring=nd.binary_dilation(mask)&~mask&(v!=j)
        if not ring.any() or (v[ring]==0).any(): row['result']='exposed';continue
        # An exterior ridge brighter than the extension supports its outline.
        row['contrast']=float(g[sl][ring].mean()-g[sl][mask].mean())
        if row['contrast']>p['contrast']: row['result']='membrane';continue
        # Grow from existing shared faces, favoring broad contacts. No new pairs.
        todo=mask.copy()
        while todo.any():
            moved=False
            for pt in np.argwhere(todo):
                neighbors=v[tuple((pt+np.vstack([np.eye(3,dtype=int),-np.eye(3,dtype=int)])).T)]
                options=[]
                for h in np.unique(neighbors):
                    if h==j or area[j,h]<p['recipientUm2']: continue
                    if np.any((neighbors!=h)&(area[neighbors,h]==0)): continue
                    options.append((np.dot(neighbors==h,np.tile(1/sp,2)),area[j,h],h))
                if options:
                    v[tuple(pt)]=max(options)[2];todo[tuple(pt)]=False;moved=True
            if not moved: break
        if todo.any():row['result']='adjacency';continue
        delta=np.bincount(v[mask],minlength=len(counts));delta[j]-=len(q)
        if np.any(abs(counts+delta-orig)>config['regularization']['limit']*orig):
            row['result']='volume';continue
        c=b.copy();c[sl]=v
        box=nd.find_objects(c)[j-1]
        if nd.label(c[box]==j)[1]!=1: row['result']='connectivity';continue
        if np.any((area>=p['protectUm2'])&(contacts(c)==0)): row['result']='contact';continue
        b=c;counts+=delta;row['result']='trimmed'
    assert np.array_equal(a[lock],b[lock]) and np.array_equal(a==0,b==0)
    assert not np.any((area==0)&(contacts(b)>0))
    for j,box in enumerate(nd.find_objects(b),1):
        if box: assert nd.label(b[box]==j)[1]==1
    return b,rows


def write_rows(name,columns,rows):
    with (out/name).open('w',newline='') as file:
        writer=csv.DictWriter(file,fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

if __name__=='__main__':
    old,raw,lock=inputs()
    stage=loadmat(run/'step06/labels.mat')
    a=stage['labels']
    targets=stage['targets'].ravel()
    b,rows=trim(a,raw,lock,targets,old)
    assert np.array_equal(np.unique(a),np.unique(b))
    save_labels(b,targets=targets)
    write_rows('candidates.csv',['id','voxels','reach_um','radius_um','centerYXZ1','contrast','result'],rows)
    x,y=contacts(a),contacts(b)
    write_rows('contacts.csv',['a','b','beforeUm2','afterUm2'],
        (dict(a=i,b=j,beforeUm2=x[i,j],afterUm2=y[i,j]) for i,j in zip(*np.where(np.triu(x!=y)))))
