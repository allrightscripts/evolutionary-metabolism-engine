"""Read paper symbols; leave numerical and archive settings to the existing validator."""
from copy import deepcopy
from math import isfinite

INITIAL="Initial fields U(x,t_0)"
CHEM="Free chemicals c_a"
POP="Populations n_i"
CHEM_KEYS={"External Input Rate":"I","Chemical Loss Rate":"λ","Diffusion Coefficient":"D"}
POP_KEYS={"Population Type":"type","Consumed Substrate":"s","Released Product":"b",
          "Biomass Food Signature":"q","Biomass Diffusion Coefficient":"D","Biomass Loss Rate":"d",
          "Substrate Uptake Rate":"k","Released Product Fraction":"ρ","Prey Conversion Efficiency":"η",
          "Prey Affinity":"affinity"}
LABELS={"Spatial Dimension":"d","Domain Lengths":"L_ℓ","Reaction Grid Points":"G_ℓ",
        "Trait Update Interval":"Δt_evo","Trait Bounds":"[ℓ_h, u_h]",
        "Active Density Threshold":"ε_split","Required Isolation Time":"τ_split",
        "Capture Rate Scale":"κ","Start Time":"t_0","End Time":"t_end",
        "Capture Accessibility by Type":"a_ij"}


def unwrap(entry,where):
    if not isinstance(entry,dict) or "value" not in entry or set(entry)-{"value","description"}:
        raise ValueError(f"{where}: expected value and optional description")
    return entry["value"]


def boxed(value):
    return {"value":value}


def expect_keys(obj,keys,where):
    if not isinstance(obj,dict) or set(obj)!=set(keys):
        raise ValueError(f"{where}: expected {list(keys)}; received {list(obj) if isinstance(obj,dict) else obj}")


def symbol(key,field):
    return "type" if key=="type" else f"{key}_{field}"


def decode_paper(doc):
    data=deepcopy(doc)
    if "Model Composition" in data:
        raise ValueError("Use Free chemicals c_a and Populations n_i in paper-format scenarios")
    if data.pop("Format")!="Paper notation 1":
        raise ValueError("Unknown paper configuration format")
    chemical=data.pop(CHEM)
    populations=data.pop(POP)
    initial=data.pop(INITIAL)
    if not isinstance(chemical,dict) or not isinstance(populations,dict) or set(chemical)&set(populations):
        raise ValueError("Each chemical and population needs a distinct field ID")
    expect_keys(initial,[*chemical,*populations],INITIAL)
    for key,value in list(data.items()):
        if isinstance(value,dict):
            for classic,paper in LABELS.items():
                if paper in value:
                    if classic in value:
                        raise ValueError(f"{key}: duplicated {paper}")
                    value[classic]=value.pop(paper)
    capture=data["Trophic Dynamics"]["Capture Accessibility by Type"]
    typed={}
    for edge,entry in unwrap(capture,"a_ij").items():
        # Explicit IDs avoid ambiguity for names with more than one character.
        expect_keys(entry,["i","j","value"],f"a_ij / {edge}")
        i,j=entry["i"],entry["j"]
        if i not in populations or j not in populations or edge!=f"a_{i}{j}":
            raise ValueError(f"a_ij / {edge}: use a_ij with existing consumer i and prey j")
        consumer=unwrap(populations[i]["type"],f"{i}/type")
        prey=unwrap(populations[j]["type"],f"{j}/type")
        pairs=typed.setdefault(consumer,{})
        if prey in pairs and pairs[prey]!=entry["value"]:
            raise ValueError(f"{edge}: capture accessibility must agree within an ordered type pair")
        pairs[prey]=entry["value"]
    data["Trophic Dynamics"]["Capture Accessibility by Type"]=boxed(typed)
    space=data["Space"]
    K=unwrap(space.pop("K"),"Space / K")
    space["Cosine Mode Range"]=boxed([0,K])
    d=unwrap(space["Spatial Dimension"],"Space / d")
    modes={}
    zero_modes={}
    for field,entry in initial.items():
        where=f"{INITIAL} / {field}"
        terms=unwrap(entry,where)
        if isinstance(terms,dict):
            # The validated spatial settings become available in load_settings.
            modes[field]=terms
            zero_modes[field]=0.0
            continue
        if not isinstance(terms,list) or not terms:
            raise ValueError(f"{where}: enter at least the constant term")
        seen=set()
        for term in terms:
            expect_keys(term,["k","a"],where)
            k,a=term["k"],term["a"]
            if not isinstance(k,list) or len(k)!=d or any(type(j) is not int or j<0 or type(K) is not int or j>K for j in k):
                raise ValueError(f"{where}: k must have d integer indices in 0..K")
            if tuple(k) in seen or type(a) not in (float,int) or not isfinite(a):
                raise ValueError(f"{where}: repeated mode or invalid coefficient")
            seen.add(tuple(k))
            if not any(k):
                zero_modes[field]=a
        if field not in zero_modes:
            raise ValueError(f"{where}: specify the all-zero mode (spatial mean)")
        modes[field]=terms
    def translate(fields,aliases,pop):
        result={}
        for field,record in fields.items():
            expect_keys(record,[symbol(k,field) for k in aliases.values()],field)
            r={key:record[symbol(k,field)] for key,k in aliases.items()}
            if pop:
                r["Population ID"]=boxed(field)
                r["Initial Spatial Profile"]=boxed({"Mean Density":boxed(zero_modes[field]),
                        "Harmonic Amplitude":boxed(0),"Cosine Mode Index":boxed([0]*d)})
            else:
                r["Initial Concentration"]=boxed(zero_modes[field])
            result[field]=r
        return result
    data["Model Composition"]={"Free Chemicals":boxed(translate(chemical,CHEM_KEYS,False)),
                               "Initial Populations":boxed(list(translate(populations,POP_KEYS,True).values()))}
    evolution=data["Trait Evolution"]
    bounds=evolution["Trait Bounds"]
    raw_bounds=unwrap(bounds,"[ℓ_h, u_h]")
    bounds["value"]={ {"ρ":"rho","η":"eta"}.get(k,k):v for k,v in raw_bounds.items()}
    individual={}
    for label,key in [("b_i,h","drift"),("σ_i,h","sigma")]:
        block=unwrap(evolution.pop(label),label)
        expect_keys(block,populations,label)
        for field,rates in block.items():
            expect_keys(rates,["k","ρ","η","affinity"],f"{label} / {field}")
            if any(type(v) not in (int,float) or not isfinite(v) or (key=="sigma" and v<0) for v in rates.values()):
                raise ValueError(f"{label} / {field}: invalid trait rate")
            individual.setdefault(field,{})[key]={ {"ρ":"rho","η":"eta"}.get(k,k):v for k,v in rates.items()}
    evolution["Noise Intensities"]=boxed({})
    evolution["Directed Drift by Type"]=boxed({})
    return data,modes,individual
