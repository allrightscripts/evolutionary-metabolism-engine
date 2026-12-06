"""Read segment archives, reconstruct tensor cosine modes and join frame metadata."""
from bisect import bisect_right
import csv
import json
from pathlib import Path
import numpy as np


def read_rows(path):
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig")) if path.exists() else {}


def segments(folder):
    files=sorted((folder/"segments").glob("segment_*.npz"),key=lambda p:int(p.stem.split("_")[-1]))
    if not files:
        raise FileNotFoundError(f"No trajectory segments in {folder}")
    stages=[]
    geometry=None
    for path in files:
        with np.load(path,allow_pickle=False) as archive:
            lengths=np.atleast_1d(archive["lengths"] if "lengths" in archive else archive["length"])
            names=archive["fields"].tolist()
            a=archive["coeff"]
            modes=archive["modes"].reshape(-1,len(lengths))
            shape=tuple(modes.max(axis=0)+1)
            time=archive["time"]
            if (len(lengths) not in (1,2,3) or len(set(shape))!=1
                or not np.array_equal(modes,np.indices(shape).reshape(len(shape),-1).T)
                or a.shape!=(len(time),len(names),len(modes)) or len(set(names))!=len(names)
                or not len(time) or np.any(np.diff(time)<=0) or not np.isfinite(a).all()
                or not np.isfinite(time).all() or not np.all(lengths>0)):
                raise ValueError(f"Invalid spatial archive: {path}")
            geom=(lengths.tolist(),int(shape[0]))
            if stages and (geom!=geometry or stages[-1]["time"][-1]!=time[0]):
                raise ValueError(f"Inconsistent geometry or stage boundary: {path}")
            geometry=geom
            stages.append(dict(stage=int(path.stem.split("_")[-1]),names=names,time=time.tolist(),a=a))
    return *geometry,stages


def plane(a,phi,z=None):
    """XY slice, XY field or X line. Last modal axis changes fastest."""
    if a.ndim==1:
        return a@phi
    if a.ndim==3:
        a=a@phi[:,z]
    return phi.T@a@phi


def extrema(a,phi):
    if a.ndim<3:
        v=plane(a,phi)
        return float(v.min()),float(v.max())
    # Contract x,y once, then stream z in bounded slabs.
    xy=np.einsum("ix,ijk,jy->xyk",phi,a,phi,optimize=True)
    lo,hi=np.inf,-np.inf
    for first in range(0,phi.shape[1],8):
        slab=xy@phi[:,first:first+8]
        lo=min(lo,slab.min())
        hi=max(hi,slab.max())
    return float(lo),float(hi)


def frame_data(folder,points):
    lengths,order,stages=segments(folder)
    d=len(lengths)
    if points<max(2,2*order-1):
        raise ValueError("Display points per axis must be at least max(2, 2*K+1)")
    phi=np.cos(np.outer(np.arange(order),np.linspace(0,np.pi,points)))
    settings=read_json(folder/"run_settings.json")
    plants=read_json(folder/"evolution/genealogy.json")
    chemicals=settings.get("CHEMICALS")
    log=read_rows(folder/"evolution/trait_history.csv")
    histories={}
    for row in log:
        histories.setdefault((int(row["stage"]),row["id"]),[]).append(row)
    updates={(int(r["stage"]),float(r["time"])) for r in log if r.get("event")=="update"}
    keys={key:[(float(r["time"]),int(r["epoch"])) for r in rows] for key,rows in histories.items()}
    epochs={(int(r["stage"]),float(r["time"])):int(r["epoch"])
            for r in read_rows(folder/"diagnostics/conservation.csv") if r.get("epoch")}
    events={}
    for r in read_rows(folder/"evolution/speciation_events.csv"):
        key=int(r["stage_before"]),float(r["time"])
        events.setdefault(key,[]).append(r["parent"]+" → "+" + ".join(json.loads(r["children"])))
    populations=set(plants)|{r["id"] for r in log}|{r["id"] for r in settings.get("POPULATIONS",[])}
    field_names=list(dict.fromkeys(n for s in stages for n in s["names"]))
    kinds={n:("population" if n in populations else "chemical" if chemicals is not None and n in chemicals
              else "population" if chemicals is not None else "unknown") for n in field_names}
    limits={}
    frames=[]
    for si,s in enumerate(stages):
        stage=s["stage"]
        for i,t in enumerate(s["time"]):
            epoch=epochs.get((stage,t))
            side=None
            if i==0 and si:
                side="After speciation"
                ev=events.get((stages[si-1]["stage"],t),[])
            elif i==len(s["time"])-1 and si+1<len(stages):
                side="Before speciation"
                ev=events.get((stage,t),[])
            else:
                ev=[]
            stats={}
            biomass=0.
            for n,coeff in zip(s["names"],s["a"][i]):
                lo,hi=extrema(coeff.reshape((order,)*d),phi)
                prev=limits.get(n,(np.inf,-np.inf))
                limits[n]=[min(lo,prev[0]),max(hi,prev[1])]
                mass=float(np.prod(lengths)*coeff[0])
                stats[n]=dict(min=lo,max=hi,mean=float(coeff[0]),integral=mass)
                if kinds[n]=="population":
                    biomass+=mass
                    key=(stage,n)
                    # An endpoint belongs to the epoch that integrated that state.
                    # A stage entry records the newly committed right-hand state.
                    cutoff=epoch if epoch is not None else (float("inf") if i==0 else -1)
                    cursor=bisect_right(keys.get(key,[]),(t,cutoff))-1
                    row=histories[key][cursor] if cursor>=0 else {}
                    stats[n]["traits"]={k:float(row[k]) if row.get(k) else None for k in ("k","rho","eta","affinity")}
            known=all(kinds[n]!="unknown" for n in s["names"])
            frames.append(dict(time=t,stage=stage,si=si,i=i,epoch=epoch,side=side,event="; ".join(ev),
                               update=(stage,t) in updates,stats=stats,biomass=biomass if known else None,
                               count=sum(kinds[n]=="population" for n in s["names"]) if known else None))
    ancestry={n:dict(parent=g.get("parent") if g.get("parent") is not None else
                     ("Founder" if "parent" in g else None),birth=g.get("birth")) for n,g in plants.items()}
    return dict(lengths=lengths,order=order,points=points,fields=field_names,kinds=kinds,limits=limits,
                genealogy=ancestry,frames=frames,stages=stages),phi


def render_planes(folder,points,fps,output):
    from eme.visualization import render
    return render(folder,points,fps,output)
