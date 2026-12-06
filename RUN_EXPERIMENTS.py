"""Open in your IDE and run to reproduce the three paired/controlled experiments."""
from pathlib import Path
from copy import deepcopy
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from RUN_MODEL import settings
from eme.engine import simulate
from eme.analysis import convergence
from eme.storage import destination,write_json
from eme.numerics import Basis

# ================= USER SETTINGS =================
RESULTS = Path(__file__).parent/"results"/"demonstration"
DEMO_DIMENSIONS = 1  # 1, 2 or 3; independent of the single-run settings
A_END = 8.
C_END = 3.
C_RESOLUTIONS = ((32,160),(48,240))
# =================================================


def cases(dimensions=None):
    d=DEMO_DIMENSIONS if dimensions is None else dimensions
    if d not in (1,2,3):
        raise ValueError("DEMO_DIMENSIONS must be 1, 2 or 3")
    a=settings()
    if d==1 and a["DIMENSIONS"]!=1:
        from RUN_FROM_JSON import load_settings
        a,_,_=load_settings(Path(__file__).parent/"configs/classic/RUN_SETTINGS.json")
        a.update(DIMENSIONS=1,DOMAIN_LENGTHS=(4.,),MODE_RANGE=(0,10),GRID_POINTS=128,
                 CONVERGENCE_MODES=(3,6,12,24),LINEAR_MODE=1,SPECTRAL_MODES=(0,1,2))
    if d>1:
        from RUN_FROM_JSON import load_settings
        example=Path(__file__).parent/"configs/classic"/f"EXAMPLE_{d}D.json"
        c,_,_=load_settings(example)
        for key in ("DIMENSIONS","DOMAIN_LENGTHS","GRID_POINTS","MODE_RANGE","CONVERGENCE_MODES",
                    "SPECTRAL_MODES","LINEAR_MODE"):
            a[key]=deepcopy(c[key])
        a["POPULATIONS"][0]["profile"][2]=[1]*d
    b=deepcopy(a)
    a.update(T_END=A_END,ENABLE_SPECIATION=False,ENABLE_PREDATION=False,EVOLUTION_MODE="DIRECTED",
             DRIFT={"producer":{"rho":.14}})
    a["POPULATIONS"][0]["rho"]=0.
    b.update(ENABLE_EVOLUTION=False,ENABLE_SPECIATION=False)
    if d==1:
        c=deepcopy(b)
        c.update(ENABLE_SPECIATION=True,ENABLE_EVOLUTION=True)
        c.update(POPULATIONS=[deepcopy(c["POPULATIONS"][0])],T_END=C_END,CAPTURE={"producer":{"producer":.2}},SPLIT_WIDTH=.18,
                 SPLIT_THRESHOLD=.17,MODE_RANGE=(0,C_RESOLUTIONS[0][0]),GRID_POINTS=C_RESOLUTIONS[0][1])
        c["POPULATIONS"][0].update(profile=[.20,.195,2],diffusion=.001)
        refined_grid=C_RESOLUTIONS[1][1]
        refined_K=C_RESOLUTIONS[1][0]
    else:
        refined_grid=[n+4 for n in c["GRID_POINTS"]]
        refined_K=c["MODE_RANGE"][1]+2
    return dict(A_control=dict(a,ENABLE_EVOLUTION=False),A_evolving=a,B_control=dict(b,ENABLE_PREDATION=False),
                B_predation=b,C_isolation=c,C_refined=dict(c,MODE_RANGE=(0,refined_K),GRID_POINTS=refined_grid))


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main(dimensions=None,output=None):
    d=DEMO_DIMENSIONS if dimensions is None else dimensions
    default=RESULTS if d==1 else RESULTS.with_name(f"demonstration_{d}d")
    out=destination(output or default)
    configs=cases(d)
    summary={}
    for name,cfg in configs.items():
        p=simulate(cfg,out/name)
        diag=read_csv(p/"diagnostics/conservation.csv")
        stats=dict(minimum=min(float(r["minimum"]) for r in diag),
                   peak_mass_residual=max(abs(float(r["residual"])) for r in diag))
        fig,ax=plt.subplots(figsize=(7,4))
        for stage in sorted((p/"segments").glob("*.npz")):
            with np.load(stage) as f:
                for field,mean in zip(f["fields"],f["coeff"][:,:,0].T):
                    ax.plot(f["time"],mean,label=field)
                stats["final_means"]=dict(zip(f["fields"],f["coeff"][-1,:,0]))
        ax.set(xlabel="Time",ylabel="Spatial mean",title=name)
        ax.legend(ncol=3)
        fig.tight_layout()
        (p/"plots").mkdir()
        fig.savefig(p/"plots/means.png",dpi=130)
        plt.close(fig)
        if name.startswith("C_"):
            stats["split"]=read_csv(p/"evolution/speciation_events.csv")
            if cfg["DIMENSIONS"]>1:
                from VISUALIZE_TRAJECTORY import render
                render(p,41,8,"visualization")
                summary[name]=stats
                continue
            b=Basis(cfg)
            fig,ax=plt.subplots(figsize=(7,4))
            for stage,step in [(0,-1),(1,0)]:
                with np.load(p/f"segments/segment_{stage:03}.npz") as f:
                    for n,y in zip(f["fields"][2:],b.fields(f["coeff"][step,2:])):
                        ax.plot(b.x,y,label=n)
            ax.axhline(cfg["SPLIT_THRESHOLD"],color="grey",ls=":",label="threshold")
            ax.set(xlabel="x",ylabel="Biomass density",title="Controlled isolation at split")
            ax.legend()
            fig.tight_layout()
            fig.savefig(p/"plots/split.png",dpi=130)
            plt.close(fig)
        summary[name]=stats
    convergence(configs["B_predation"],out/"B_predation")
    write_json(out/"summary.json",summary)
    return out


if __name__=="__main__":
    print(main())

