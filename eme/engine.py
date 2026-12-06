from copy import deepcopy
from collections import defaultdict
import json
import numpy as np
from eme.model import Network
from eme.numerics import Basis,advance
from eme.splitting import Isolation,partition
from eme.storage import destination,write_json,table,segment


def ticks(start,end,dt):
    if dt<=0 or not np.isfinite(dt):
        raise ValueError("Time intervals must be finite and positive")
    return {round(start+i*dt,12) for i in range(1,int(np.floor((end-start)/dt+1e-10))+1)
            if round(start+i*dt,12)<=end}


def initial(cfg,b,pops):
    if "INITIAL_MODES" in cfg:
        rows=[]
        for n in [*cfg["CHEMICALS"],*(p["id"] for p in pops)]:
            coeff=np.zeros(len(b.modes))
            for term in cfg["INITIAL_MODES"][n]:
                coeff[b.index(term["k"])]=term["a"]
            minimum=b.fields(coeff).min()
            if minimum < -cfg["NEGATIVE_TOL"]:
                raise ValueError(f"Initial field {n} has grid minimum {minimum:g}")
            rows.append(coeff)
        return np.array(rows)
    rows=[np.full(np.prod(b.grid),v["initial"],dtype=float) for v in cfg["CHEMICALS"].values()]
    for p in pops:
        mean,amplitude,mode=p["profile"]
        coeff=np.zeros(len(b.modes))
        coeff[0]=mean
        coeff[b.index(mode)]+=amplitude
        rows.append(b.fields(coeff))
    return b.project(np.array(rows))


def simulate(cfg,path):
    from eme.analysis import stage_analysis
    b=Basis(cfg)
    start,end=cfg["T_START"],cfg["T_END"]
    pops=deepcopy(cfg["POPULATIONS"])
    if end<=start or len(pops)>cfg["MAX_ACTIVE_SPECIES"] or cfg["SPLIT_WIDTH"]<=0:
        raise ValueError("Check time, population cap and split width")
    if cfg["EVOLUTION_MODE"] not in ("DIRECTED","STOCHASTIC"):
        raise ValueError("Unknown evolution mode")
    net=Network(cfg,pops)
    for p in pops:
        if not 0<=p["q"]<=1 or not all(lo<=p[key]<=hi for key,(lo,hi) in cfg["TRAITS"].items()):
            raise ValueError("Initial traits outside configured bounds")
    a=initial(cfg,b,pops)
    path=destination(path)
    write_json(path/"run_settings.json",cfg)
    write_json(path/"model_description.json",dict(version="0.3",boundary="Neumann",spatial_dimension=b.d,
               initial_fields=net.names,unit="common arbitrary mass / domain measure",numpy=np.__version__,
               scipy=__import__("scipy").__version__,profile_basis="product_axis cos(pi*k_axis*x_axis/L_axis)"))
    saves=ticks(start,end,cfg["SAVE_DT"])
    evo=ticks(start,end,cfg["EVOLUTION_DT"]) if cfg["ENABLE_EVOLUTION"] else set()
    checks=ticks(start,end,cfg["SPLIT_CHECK_DT"]) if cfg["ENABLE_SPECIATION"] else set()
    logs=defaultdict(list)
    genealogy={}
    generators={}
    seed=np.random.SeedSequence(cfg["RANDOM_SEED"])
    monitor=Isolation()
    idx=0
    epoch=0
    times,states=[],[]
    total0=b.volume*a[:,0].sum()
    exchanged=0.
    m=len(cfg["CHEMICALS"])

    def birth(p,parent,region,t):
        genealogy[p["id"]]=dict(parent=parent,birth=t,region=region,traits_at_birth=deepcopy(p),
                                end=None,status="active",below_mass_threshold=False)
        generators[p["id"]]=np.random.default_rng(seed.spawn(1)[0])

    def snapshot(t,reason):
        for p in pops:
            logs["evolution/trait_history"].append(dict(time=t,stage=idx,epoch=epoch,event=reason,
                  id=p["id"],**{key:p[key] for key in cfg["TRAITS"]}))
        for r in net.rows:
            logs["metabolism/reactions"].append(dict(time=t,stage=idx,epoch=epoch,reaction=r.name,
                  group=r.group,rate=r.coefficient,factors=json.dumps([net.names[i] for i in r.factors]),
                  stoichiometry=json.dumps(r.change)))

    def sample(t,coeff,exchange):
        u=b.fields(coeff)
        minimum=float(u.min())
        if not np.isfinite(u).all() or minimum < -cfg["NEGATIVE_TOL"]:
            raise ArithmeticError(f"Invalid reconstruction at {t}: min={minimum}")
        times.append(t)
        states.append(coeff.copy())
        mass=b.volume*coeff[:,0].sum()
        logs["diagnostics/conservation"].append(dict(time=t,stage=idx,epoch=epoch,mass=mass,
                exchange=exchange,residual=mass-total0-exchange,minimum=minimum))
        for j,p in enumerate(pops,m):
            flag=bool(b.volume*coeff[j,0]<cfg["EXTINCTION_MASS"])
            genealogy[p["id"]]["below_mass_threshold"]=flag
            logs["evolution/population_mass"].append(dict(time=t,stage=idx,id=p["id"],mass=b.volume*coeff[j,0],
                                                          below_threshold=flag))
        for r,rate in zip(net.rows,b.volume*net.flux(u).mean(axis=1)):
            key="trophic" if r.group=="trophic" else "chemical"
            logs[f"metabolism/{key}_fluxes"].append(dict(time=t,stage=idx,epoch=epoch,reaction=r.name,flux=rate))

    for j,p in enumerate(pops,m):
        birth(p,None,([0.,b.L] if b.d==1 else [[0.,float(L)] for L in b.lengths]),start)
        if cfg["ENABLE_SPECIATION"]:
            monitor.check(p["id"],b.fields(a[j]),start,b,cfg)
    snapshot(start,"initial")
    stage_analysis(cfg,path,idx,start,pops,net,b,epoch)
    sample(start,a,0.)
    last=start
    for t in sorted(evo|checks|{end}):
        requested=sorted({s for s in saves if last<s<=t}|{t})
        trajectory,exchange=advance(net,b,a,last,t,requested,cfg)
        for s,state,amount in zip(requested,trajectory,exchange):
            sample(s,state,exchanged+amount)
        exchanged+=exchange[-1]
        a=trajectory[-1]
        last=t
        if t in evo:
            epoch+=1
            for p in pops:
                for key,(lo,hi) in cfg["TRAITS"].items():
                    drift=p.get("drift", cfg["DRIFT"].get(p["kind"],{})).get(key,0.)
                    dt=cfg["EVOLUTION_DT"]
                    change=dt*drift
                    if cfg["EVOLUTION_MODE"]=="STOCHASTIC":
                        change+=p.get("sigma",cfg["SIGMA"]).get(key,0.)*np.sqrt(dt)*generators[p["id"]].normal()
                    p[key]=float(np.clip(p[key]+change,lo,hi))
            net=Network(cfg,pops)
            snapshot(t,"update")
        if t not in checks:
            continue
        replacements={}
        count=len(pops)
        for j,p in enumerate(pops,m):
            groups=monitor.check(p["id"],b.fields(a[j]),t,b,cfg)
            if groups and count+len(groups)-1<=cfg["MAX_ACTIVE_SPECIES"]:
                replacements[j]=groups
                count+=len(groups)-1
        if not replacements:
            continue
        segment(path,idx,times,states,net,b)
        fields=list(a[:m])
        new=[]
        for j,p in enumerate(pops,m):
            if j not in replacements:
                fields.append(a[j])
                new.append(p)
                continue
            groups=replacements[j]
            children,projection,error=partition(a[j],groups,b,cfg["SPLIT_WIDTH"])
            ids=[]
            for child,g in zip(children,groups):
                ident=f"sp_{len(genealogy):04d}"
                while ident in genealogy or ident in cfg["CHEMICALS"]:
                    ident+="_"
                daughter=dict(deepcopy(p),id=ident)
                coords=b.coordinates(g)
                bounds=np.stack((coords.min(axis=0),coords.max(axis=0)),axis=1).tolist()
                region=bounds[0] if b.d==1 else bounds
                birth(daughter,p["id"],region,t)
                monitor.register_birth(ident,b.fields(child),t,b,cfg)
                ids.append(ident)
                new.append(daughter)
                fields.append(child)
            mass_error=b.volume*abs(children[:,0].sum()-a[j,0])
            if max(error,mass_error)>1e-10*(1+b.l2(b.fields(a[j]))):
                raise ArithmeticError("Split balance failed")
            since=monitor.history.pop(p["id"])[1]
            logs["evolution/speciation_events"].append(dict(time=t,since=since,stage_before=idx,
                   parent=p["id"],children=json.dumps(ids),l2_error=error,mass_error=mass_error,
                   daughter_projection_l2=projection))
            genealogy[p["id"]].update(end=t,status="split")
        pops=new
        a=np.array(fields)
        idx+=1
        times,states=[],[]
        net=Network(cfg,pops)
        snapshot(t,"speciation")
        stage_analysis(cfg,path,idx,t,pops,net,b,epoch)
        sample(t,a,exchanged)
    segment(path,idx,times,states,net,b)
    for key,rows in logs.items():
        table(path/(key+".csv"),rows)
    write_json(path/"evolution/genealogy.json",genealogy)
    return path

