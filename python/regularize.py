"""Membrane-constrained regularization on the native YXZ grid."""
import numpy as np
import tifffile as tf
from scipy.io import loadmat
from scipy import ndimage as nd
from context import run, options, source, sp, read, save_labels

cfg=read(run/'step01/settings.json')
settings=options['regularization']

def select_targets(labels):
    points=np.asarray(options['pointsXYZ1'])
    if points.size:
        xyz=np.floor(points.reshape(-1,3)+.5).astype(int)-cfg['offsetXYZ0']-1
        ids=labels[tuple(xyz[:,[1,0,2]].T)]
        if not ids.all() or len(np.unique(ids))!=len(ids):
            raise ValueError('Inspect target points: background or shared label')
    else:
        border=np.unique(np.concatenate([np.take(labels,[0,-1],axis=i).ravel() for i in range(3)]))
        ids=np.setdiff1d(np.flatnonzero(np.bincount(labels.ravel())*sp.prod()>options['merge']['fragmentUm3']),np.r_[border,0])
    if not len(ids):
        raise ValueError('No interior targets in this box')
    return ids.tolist()

def crop(offset):
    x,y,z=[slice(int(a),int(a+n)) for a,n in zip(offset,cfg['sizeXYZ'])]
    return y,x,z
def inputs():
    nc=read(run/'step01/nuclear/settings.json')
    W=loadmat(run/'step05/labels.mat',simplify_cells=True)
    assert np.array_equal(W['originXYZ0'],cfg['originXYZ0']) and np.allclose(W['spacingXYZum'],cfg['spacingXYZum'])
    assert cfg['t']==nc['t']==0 and cfg['C']==0 and nc['C']==1
    raw=tf.memmap(source).transpose(2,3,0,1)[crop(cfg['offsetXYZ0'])+(0,)].astype('f')
    sub=crop(np.subtract(cfg['originXYZ0'],nc['originXYZ0']))
    N=loadmat(run/'step01/nuclear/nuclei.mat')['nuclei'][sub]
    seeds=loadmat(run/'step04/seeds.mat')
    lock=np.zeros(seeds['seeds'].size,bool)
    for v in seeds['members'].ravel(): lock[np.asarray(v,int)-1]=True
    lock=lock.reshape(seeds['seeds'].shape,order='F')[sub] | (N!=0)
    A=W['labels'].astype('int32')
    assert A.shape==lock.shape==raw.shape
    return A,raw,lock

def contacts(A,counts=False):
    n=A.max()+1
    area=np.zeros((n,n))
    for axis in range(3):
        v=np.moveaxis(A,axis,0)
        a,b=v[:-1],v[1:]; ok=(a!=b)&(a>0)&(b>0)
        np.add.at(area,(a[ok],b[ok]),1 if counts else sp.prod()/sp[axis])
    return area+area.T

def transfer(A,proposal,gain,orig,adj,free):
    # Only disjoint local neighborhoods change in one batch. Require that all
    # donor face neighbors stay connected in the 3x3x3 block after a move.
    B=A.copy(); sz=np.bincount(B.ravel()); tol=np.floor(orig*settings['limit']).astype(int)
    faces=contacts(A,counts=True)
    pts=np.argwhere((A!=proposal)&free)
    colors=(pts%3)@np.array([9,3,1])
    off=np.indices((3,3,3)).reshape(3,-1).T-1
    face=np.flatnonzero(abs(off).sum(1)==1)
    st=np.zeros((3,3,3,3),bool);st[1]=nd.generate_binary_structure(3,1)
    for sweep in range(6):
        delta=0
        for c in range(27):
            q=pts[colors==c]
            q=q[B[tuple(q.T)]!=proposal[tuple(q.T)]]
            if not len(q): continue
            ix=tuple(q.T); src=B[ix]; dst=proposal[ix]
            vox=B[tuple((q[:,None]+off).transpose(2,0,1))]
            same=vox==src[:,None]; same[:,13]=False
            near=vox[:,face]; links=same[:,face]
            ok=links.any(1)&(near==dst[:,None]).any(1)&adj[src,dst]
            ok &= np.all((near==dst[:,None])|adj[near,dst[:,None]],axis=1)
            j=np.flatnonzero(ok & (links.sum(1)>1))
            if len(j):
                seed=np.zeros((len(j),27),bool)
                seed[np.arange(len(j)),face[links[j].argmax(1)]]=True
                reach=nd.binary_propagation(seed.reshape(-1,3,3,3),structure=st,
                    mask=same[j].reshape(-1,3,3,3)).reshape(-1,27)
                ok[j]=np.all(reach[:,face]==links[j],axis=1)
            for j in np.argsort(-gain[ix]):
                if not ok[j]: continue
                a,b=src[j],dst[j]
                if sz[a]>orig[a]-tol[a] and sz[b]<orig[b]+tol[b]:
                    # Keep at least one face of every original contact.
                    neighbors,n=np.unique(near[j],return_counts=True)
                    if np.any((neighbors!=a)&(faces[a,neighbors]<=n)): continue
                    for h,count in zip(neighbors,n):
                        if h!=a:
                            faces[a,h]-=count; faces[h,a]-=count
                        if h!=b:
                            faces[b,h]+=count; faces[h,b]+=count
                    B[tuple(q[j])]=b; sz[a]-=1;sz[b]+=1;delta+=1
        if not delta: break
    return B

def optimize(old,raw,lock,targets):
    orig=np.bincount(old.ravel()); area=contacts(old); adj=area>0
    focus=np.isin(np.arange(len(orig)),targets)
    eligible=(orig*sp.prod()>options['merge']['fragmentUm3'])&(focus|adj[targets].any(0)); eligible[0]=False
    print('Eligible neighbors',np.flatnonzero(eligible&~focus),flush=True)
    # Never change background or nuclear voxels. Freeze crop faces.
    free=eligible[old]&~lock
    for ax in range(3):np.moveaxis(free,ax,0)[[0,-1]]=False
    ridge=nd.gaussian_filter(raw,.30/sp)-nd.gaussian_filter(raw,1.65/sp)
    # Outer bound on displacement from the original interface.
    band=np.zeros(old.shape,bool)
    for ax in range(3):
        v=np.moveaxis(old,ax,0); dst=np.moveaxis(band,ax,0)
        a,b=v[:-1],v[1:]
        valid=(a!=b)&(focus[a]|focus[b])&eligible[a]&eligible[b]
        dst[1:]|=valid;dst[:-1]|=valid
    free&=nd.distance_transform_edt(~band,sampling=sp)<=settings['radiusUm']
    boxes=nd.find_objects(old); sigma=settings['sigmaUm']
    A=old.copy()
    for step in range(settings['passes']):
        best=np.full(A.shape,-np.inf,'f'); runner=best.copy(); proposal=A.copy()
        for j in np.flatnonzero(eligible):
            sl=tuple(slice(max(0,b.start-k),b.stop+k) for b,k in zip(boxes[j-1],np.ceil(4/sp).astype(int)))
            v=A[sl]==j
            active=free[sl] & (v | (adj[A[sl],j] & (focus[A[sl]]|focus[j])))
            if not active.any(): continue
            potential=nd.gaussian_filter(v.astype('f'),sigma/sp)
            pick=active & (potential>.006) & (potential<.994)
            if not np.any(pick):continue
            q=np.nonzero(pick)
            signed=(potential[q]-.5)*(2.5066*sigma)
            prior=(old[sl][q]==j).astype('f')-.5
            # Outward normal in physical units. Sample near the estimated
            # zero crossing and prefer nearby peaks over distant ridges.
            g=np.stack([a[q] for a in np.gradient(potential,*sp)])
            normal=-g/np.maximum(.04,np.linalg.norm(g,axis=0))/sp[:,None]
            base=np.array(q)+normal*signed
            steps=np.linspace(-settings['radiusUm'],settings['radiusUm'],13)
            profile=np.stack([nd.map_coordinates(ridge[sl],base+t*normal,order=1,mode='nearest') for t in steps])
            strength=np.clip(profile[6]/38,0,1)
            peak=(profile-16*steps[:,None]**2).argmax(0)
            shift=steps[peak]*np.clip((profile.max(0)-6)/32,0,1)
            # Reduce curvature motion at strong membranes, limit drift.
            score=signed+.035*prior+.16*strength*prior+.46*shift
            win=score>best[sl][q]
            runner[sl][q]=np.maximum(runner[sl][q],np.minimum(score,best[sl][q]))
            choose=tuple(a[win] for a in q)
            best[sl][choose]=score[win]; proposal[sl][choose]=j
        gain=np.zeros_like(best); both=np.isfinite(runner)
        gain[both]=best[both]-runner[both]
        move=both & (focus[A]|focus[proposal]) & (focus[old]|focus[proposal]) & (adj[old,proposal]|(old==proposal)) & free
        updated=transfer(A,proposal,gain,orig,adj,move)
        print('R3',step,'moves',np.count_nonzero(updated!=A),flush=True)
        A=updated
    assert np.array_equal(old[~free],A[~free]) and np.array_equal(A>0,old>0)
    assert np.all(abs(np.bincount(A.ravel())-orig)<=orig*settings['limit'])
    for i,b in enumerate(nd.find_objects(A),1):
        if b: assert nd.label(A[b]==i)[1]==1
    assert np.array_equal(contacts(A)>0,adj)
    return A

if __name__=='__main__':
    old,raw,lock=inputs()
    targets=select_targets(old)
    result=optimize(old,raw,lock,targets)
    save_labels(result,targets=targets)
