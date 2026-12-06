"""JSON validation and configured simulation entry point."""
from pathlib import Path
import json
from math import isfinite

ROOT = Path(__file__).resolve().parents[1]
MAPPING = json.loads((Path(__file__).parent/"resources/config_fields.json").read_text(encoding="utf-8"))
GROUPS, RECORDS = MAPPING["groups"], MAPPING["records"]
TRAIT_NAMES = {label: pair[0] for label, pair in RECORDS["Population"].items()
               if pair[0] in ("k","rho","eta","affinity")}


def require(condition, path, message):
    if not condition:
        raise ValueError(f"{path}: {message}")


def unique(pairs):
    obj = {}
    for key, value in pairs:
        require(key not in obj, key, "duplicate key")
        obj[key] = value
    return obj


def object_keys(obj, expected, path, optional=()):
    require(isinstance(obj, dict), path, "expected a JSON object")
    for name in obj:
        require(name in expected or name in optional, f"{path} / {name}", "unknown field")
    for name in expected:
        require(name in obj, f"{path} / {name}", "required field is missing")


def array(value, path, minimum=0, size=None):
    require(isinstance(value,list),path,"expected a list")
    require(len(value)>=minimum and (size is None or len(value)==size),path,"invalid list length")
    return value


def dictionary(value,path):
    require(isinstance(value,dict),path,"expected a mapping")
    return value


def decode(kind, v, p):
    if kind in ("harmonic","grid"):
        datatype="intpos" if kind=="grid" else "intnonneg"
        if isinstance(v,list):
            return [decode(datatype,n,f"{p}[{j}]") for j,n in enumerate(v)]
        return decode(datatype,v,p)
    if kind in ("num","pos","nonneg","fraction","intpos","intnonneg","one"):
        require(type(v) in (float,int) and isfinite(v),p,"expected a finite number")
        if kind in ("intpos","intnonneg","one"):
            require(type(v) is int,p,"expected an integer")
        if kind in ("pos","intpos"):
            require(v>0,p,"must be positive")
        if kind in ("nonneg","intnonneg","fraction"):
            require(v>=0,p,"must be nonnegative")
        if kind=="fraction":
            require(v<=1,p,"fraction must lie in [0, 1]")
        if kind=="one":
            require(v in (1,2,3),p,"expected 1, 2 or 3 spatial dimensions")
    elif kind=="bool":
        require(type(v) is bool,p,"expected true or false")
    elif kind in ("text","method","evomode"):
        require(isinstance(v,str) and v.strip(),p,"expected a nonempty string")
        choices={"method":["RK45","Radau","BDF"],"evomode":["STOCHASTIC","DIRECTED"]}
        if kind in choices:
            require(v in choices[kind],p,"supported choices: "+", ".join(choices[kind]))
    elif kind in ("lengths","modes","indices","levels","pair","vector","guesses"):
        subtype={"lengths":"pos","modes":"intnonneg","indices":"harmonic","levels":"intnonneg",
                 "pair":"num","vector":"num","guesses":"vector"}[kind]
        array(v,p,size={"modes":2,"pair":2}.get(kind))
        for j,item in enumerate(v):
            decode(subtype,item,f"{p}[{j}]")
        if kind=="levels":
            require(len(v)>=2 and v==sorted(set(v)),p,"at least two increasing cutoffs are required")
        if kind=="modes":
            require(v[0]==0,p,"first mode must be zero")
        if kind=="pair":
            require(v[0]<=v[1],p,"lower bound exceeds upper bound")
    elif kind=="chems":
        return {n:record(RECORDS["Chemical"],row,f"{p} / {n}") for n,row in dictionary(v,p).items()}
    elif kind=="pops":
        return [record(RECORDS["Population"],row,f"{p}[{i}]") for i,row in enumerate(array(v,p))]
    elif kind=="profile":
        profile=record(RECORDS["Profile"],v,p)
        return [profile[k] for k in ("mean","amplitude","mode")]
    elif kind in ("bounds","noise","drift","capture","drift_values","access"):
        subtype={"bounds":"pair","noise":"nonneg","drift":"drift_values","capture":"access",
                 "drift_values":"num","access":"nonneg"}[kind]
        result={}
        for name,value in dictionary(v,p).items():
            key=TRAIT_NAMES.get(name,name) if kind in ("bounds","noise","drift_values") else name
            require(key not in result,f"{p} / {name}","duplicate trait")
            result[key]=decode(subtype,value,f"{p} / {name}")
        return result
    else:
        raise RuntimeError(f"Unknown setting type {kind}")
    return v


def record(mapping, obj, path):
    object_keys(obj,mapping,path)
    result={}
    for label,(key,kind) in mapping.items():
        field=f"{path} / {label}"
        box=obj[label]
        object_keys(box,["value"],field,["description"])
        result[key]=decode(kind,box["value"],field)
    return result


def load_settings(path):
    path=Path(path)
    if not path.exists() and path.parent in (ROOT,ROOT/"configs",Path(".")):
        for directory in (ROOT/"configs",ROOT/"configs/classic"):
            if (directory/path.name).is_file():
                path=directory/path.name
                break
    source=path.read_text(encoding="utf-8-sig")
    try:
        doc=json.loads(source,object_pairs_hook=unique)
    except json.JSONDecodeError as exc:
        raise ValueError(f"{path.name}, line {exc.lineno}, column {exc.colno}: {exc.msg}") from exc
    modes=None
    if "Format" in doc:
        from eme.paper_config import decode_paper
        doc,modes,individual=decode_paper(doc)
    from eme.legacy_config import normalize
    doc=normalize(doc,MAPPING)
    groups={key:v for key,v in GROUPS.items() if key!="Visualization Export" or key in doc}
    object_keys(doc,groups,path.name,["Instructions"])
    cfg={}
    paths={}
    for section,mapping in groups.items():
        cfg.update(record(mapping,doc[section],section))
        paths.update({key:f"{section} / {label}" for label,(key,kind) in mapping.items()})
    def check(condition,key,message):
        require(condition,paths[key],message)
    K=cfg["MODE_RANGE"][1]
    check(cfg["T_END"]>cfg["T_START"],"T_END","must exceed the start time")
    d=cfg["DIMENSIONS"]
    check(len(cfg["DOMAIN_LENGTHS"])==d,"DOMAIN_LENGTHS","provide one length per axis")
    grid=cfg["GRID_POINTS"]
    grid=grid if isinstance(grid,list) else [grid]*d
    check(len(grid)==d,"GRID_POINTS","provide a grid size for every axis")
    for key in ("LINEAR_MODE","SPECTRAL_MODES"):
        for mode in (cfg[key] if key=="SPECTRAL_MODES" else [cfg[key]]):
            check(not isinstance(mode,list) or len(mode)==d,key,"provide one index per axis")
    check(2*min(grid)>3*K,"GRID_POINTS","each grid size must satisfy 2G > 3K")
    check(bool(cfg["CHEMICALS"]),"CHEMICALS","define at least one chemical")
    names=set(cfg["CHEMICALS"])
    pops=cfg["POPULATIONS"]
    check(len(pops)<=cfg["MAX_ACTIVE_SPECIES"],"MAX_ACTIVE_SPECIES","cap is below the initial population count")
    supported=set(TRAIT_NAMES.values())
    for key in ("TRAITS","SIGMA"):
        check(set(cfg[key])<=supported,key,"supported traits: k, rho, eta, affinity")
    for kind,directions in cfg["DRIFT"].items():
        check(set(directions)<=set(cfg["TRAITS"]),"DRIFT",f"{kind}: trait missing from the bounds table")
    for trait,(lo,hi) in cfg["TRAITS"].items():
        check(lo>=0 and (trait=="k" or hi<=1),"TRAITS",f"invalid bounds for trait {trait}")
    for i,pop in enumerate(pops):
        prefix=f"{paths['POPULATIONS']}[{i}]"
        keys={key:label for label,(key,kind) in RECORDS["Population"].items()}
        ident=pop["id"]
        require(ident not in names,f"{prefix} / {keys['id']}","duplicate field identifier")
        names.add(ident)
        for key in ("substrate","product"):
            require(pop[key] in cfg["CHEMICALS"],f"{prefix} / {keys[key]}","unknown chemical")
        for key,(lo,hi) in cfg["TRAITS"].items():
            require(lo<=pop[key]<=hi,f"{prefix} / {keys[key]}","initial value outside trait bounds")
        mean,amp,mode=pop["profile"]
        if isinstance(mode,list):
            require(len(mode)==d,f"{prefix} / {keys['profile']}","provide one mode index per axis")
            mode=max(mode)
        require(mode<=K,f"{prefix} / {keys['profile']} / Cosine Mode Index","index exceeds retained cutoff")
        require((mean+amp if mode==0 else mean-abs(amp))>=0,f"{prefix} / {keys['profile']}","negative initial density")
        if cfg["RUN_CONVERGENCE"]:
            check(mode<=min(cfg["CONVERGENCE_MODES"]),"CONVERGENCE_MODES","coarsest cutoff must retain the initial mode")
    if cfg["VISUALIZE"]:
        check(cfg["SPACE_POINTS"]>=max(2,2*K+1),"SPACE_POINTS","at least max(2, 2K+1) points are required")
    view={key:cfg.pop(key) for key in ("VISUALIZE","SPACE_POINTS","PLAYBACK_FPS")}
    from eme.visualization import OPTION_KEYS, options
    view.update(options({k:cfg.pop(k) for k in OPTION_KEYS if k in cfg}))
    if modes is not None:
        from eme.initial_conditions import resolve_profiles
        modes=resolve_profiles(cfg,modes)
        cfg["INITIAL_MODES"]=modes
        for name,chemical in cfg["CHEMICALS"].items():
            chemical["initial"]=next(t["a"] for t in modes[name] if not any(t["k"]))
        for pop in pops:
            pop["profile"][0]=next(t["a"] for t in modes[pop["id"]] if not any(t["k"]))
        for pop in pops:
            pop.update(individual[pop["id"]])
        if cfg["RUN_CONVERGENCE"]:
            for field,terms in modes.items():
                if max(max(t["k"]) for t in terms)>min(cfg["CONVERGENCE_MODES"]):
                    raise ValueError(f"Initial field {field}: coarsest convergence cutoff omits an initial mode")
    return cfg,view,source


def run(path, *, output=None, base_dir=ROOT, visualize=None):
    from eme.engine import simulate
    from eme.analysis import convergence
    cfg,view,source=load_settings(Path(path))
    folder=simulate(cfg,Path(output) if output is not None else Path(base_dir)/cfg["OUTPUT_DIRECTORY"])
    (folder/"input_config.json").write_text(source,encoding="utf-8")
    document=json.loads(source)
    if "Initial fields U(x,t_0)" in document:
        from eme.initial_conditions import export_report
        export_report(cfg,document,folder/"initial_conditions",png=False,levels=())
    if cfg["RUN_CONVERGENCE"]:
        convergence(cfg,folder)
    make_view = view["VISUALIZE"] if visualize is None else visualize
    if make_view:
        from eme.visualization import OPTION_KEYS, render
        render(folder,view["SPACE_POINTS"],view["PLAYBACK_FPS"],"visualization",**{k:view[k] for k in OPTION_KEYS})
    return folder


