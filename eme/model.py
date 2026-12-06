"""Single reaction table for evolution, spectra, flux accounting and export."""
from dataclasses import dataclass
import numpy as np


@dataclass
class Reaction:
    name: str
    group: str
    coefficient: float
    factors: tuple
    change: dict


class Network:
    def __init__(self, cfg, pops):
        chem = cfg["CHEMICALS"]
        self.names = list(chem) + [p["id"] for p in pops]
        if len(set(self.names)) != len(self.names):
            raise ValueError("Field identifiers must be unique")
        self.D = np.array([v["diffusion"] for v in chem.values()] + [p["diffusion"] for p in pops])
        self.rows = []
        def add(name, group, rate, factors, changes):
            change = {}
            for key, value in changes:
                change[key] = change.get(key, 0.) + value
            self.rows.append(Reaction(name, group, rate, tuple(self.names.index(f) for f in factors), change))
        for a,v in chem.items():
            add("input_"+a,"external",v["source"],[],[(a,1)])
            add("loss_"+a,"external",v["loss"],[a],[(a,-1)])
        for i in pops:
            n,a,b = i["id"], i["substrate"], i["product"]
            add("uptake_"+n,"chemical",i["k"],[a,n],[(a,-1),(b,i["rho"]),(n,1-i["rho"])])
            # Optional additional inherited hyperedges. @self denotes biomass.
            for edge in i.get("pathways", []):
                def field(label):
                    return n if label == "@self" else label
                factors = [field(label) for label in edge["factors"]]
                changes = [(field(label), amount) for label, amount in edge["change"].items()]
                if abs(sum(amount for _,amount in changes)) > 1e-12:
                    raise ValueError("Internal pathway must conserve conditional mass")
                if any(name not in factors for name,amount in changes if amount < 0):
                    raise ValueError("Consumed substrates must enter the rate")
                if n not in factors:
                    raise ValueError("Population pathway requires its biomass as a catalyst")
                key = edge["rate"]
                rate = i[key] if isinstance(key,str) else key
                add(n+"_"+edge["name"],"chemical",rate,factors,changes)
            add("death_"+n,"external",i["death"],[n],[(n,-1)])
            if cfg["ENABLE_PREDATION"]:
                for j in pops:
                    access = cfg["CAPTURE"].get(i["kind"],{}).get(j["kind"],0.)
                    if access and n != j["id"]:
                        prey = j["id"]
                        rate = cfg["KAPPA"]*access*i["affinity"]*j["q"]
                        add(prey+"->"+n,"trophic",rate,[n,prey],
                            [(prey,-1),(n,i["eta"]),(b,1-i["eta"])])
        self.S = np.array([[r.change.get(n,0.) for r in self.rows] for n in self.names])
        self.external = self.S.sum(axis=0)
        if np.any(self.D < 0) or any(r.coefficient < 0 for r in self.rows):
            raise ValueError("Negative diffusion or rate")
        assert all(abs(s)<1e-12 for s,r in zip(self.external,self.rows) if r.group!="external")

    def flux(self, u):
        rates = np.ones((len(self.rows),)+u.shape[1:],dtype=u.dtype)
        for j,r in enumerate(self.rows):
            rates[j] *= r.coefficient
            for i in r.factors:
                rates[j] *= u[i]
        return rates

    def reaction(self, u):
        return self.S @ self.flux(u)

