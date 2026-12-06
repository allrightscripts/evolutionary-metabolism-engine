import numpy as np
from scipy.special import softmax
from scipy import ndimage
from scipy.spatial import cKDTree
from itertools import combinations


class Isolation:
    def __init__(self):
        self.history = {}
        self.fragmented_at_birth=set()

    def register_birth(self,ident,u,t,basis,cfg):
        # A child already above threshold in several inherited lobes must first
        # recover a single eligible region before that pattern can count again.
        self.check(ident,u,t,basis,cfg)
        if ident in self.history:
            self.fragmented_at_birth.add(ident)
            self.history.pop(ident)

    def check(self, ident, u, t, basis, cfg):
        labels,count=ndimage.label((u>cfg["SPLIT_THRESHOLD"]).reshape(basis.grid))
        labels=labels.ravel()
        cell=basis.volume/u.size
        mass=cell*np.bincount(labels,weights=u,minlength=count+1)
        eligible=mass>=cfg["SPLIT_MIN_MASS"]
        eligible[0]=False
        active=np.flatnonzero(eligible[labels])
        ordered=active[np.argsort(labels[active],kind="stable")]
        groups=np.split(ordered,np.flatnonzero(np.diff(labels[ordered]))+1) if ordered.size else []
        separated=len(groups)>1
        if separated and cfg["SPLIT_MIN_DISTANCE"]>0:
            points=[basis.coordinates(g) for g in groups]
            trees=[cKDTree(p) for p in points]
            separated=all(trees[i].query(points[j])[0].min()>=cfg["SPLIT_MIN_DISTANCE"]
                          for i,j in combinations(range(len(groups)),2))
        if not separated:
            self.fragmented_at_birth.discard(ident)
            self.history.pop(ident,None)
            return []
        if ident in self.fragmented_at_birth:
            return []
        old,since = self.history.get(ident, ([],t))
        overlap = np.array([[bool(np.intersect1d(g,h,assume_unique=True).size) for h in old] for g in groups])
        if len(old)!=len(groups) or not (np.all(overlap.sum(axis=0)==1) and np.all(overlap.sum(axis=1)==1)):
            since=t
        self.history[ident]=(groups,since)
        return groups if t-since >= cfg["SPLIT_PERSISTENCE_TIME"]-1e-12 else []


def partition(a,groups,basis,width):
    parent=basis.fields(a)
    if basis.d==1:
        z=basis.L/np.pi*np.cos(np.pi*basis.x/basis.L)
        centers=[np.average(z[g],weights=parent[g]) for g in groups]
        distances=z[None,:]-np.asarray(centers)[:,None]
        weights=softmax(-np.hypot(distances,width)/width,axis=0)
    else:
        # Distance to each actual component also distinguishes concentric regions.
        spacing=basis.lengths/basis.grid
        scores=[]
        for group in groups:
            outside=np.ones(parent.size,dtype=bool)
            outside[group]=False
            distance=ndimage.distance_transform_edt(outside.reshape(basis.grid),sampling=spacing)
            smooth=ndimage.gaussian_filter(distance,sigma=width/spacing,mode="reflect")
            scores.append(-smooth.ravel()/width)
        weights=softmax(scores,axis=0)
    target = weights*basis.fields(a)
    children = basis.project(target)
    defects = basis.fields(children)-target
    return children, basis.l2(defects), basis.l2(basis.fields(children.sum(axis=0)-a))

