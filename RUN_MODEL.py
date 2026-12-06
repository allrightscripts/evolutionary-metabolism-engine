# ================= USER SETTINGS =================
DIMENSIONS = 1  # 1, 2 or 3. Example lengths for 3D: (4., 3., 2.)
DOMAIN_LENGTHS = (4.0,)
MODE_RANGE = (0, 10)
GRID_POINTS = 128  # For 3D try (12, 11, 10) with MODE_RANGE=(0, 4).
T_START, T_END, SAVE_DT = 0., 4., 0.1
ENABLE_EVOLUTION = True
EVOLUTION_DT = 0.5
EVOLUTION_MODE = "STOCHASTIC"  # or DIRECTED
RANDOM_SEED = 2718
ENABLE_SPECIATION = True
SPLIT_CHECK_DT = 0.25
SPLIT_THRESHOLD = 0.15
SPLIT_PERSISTENCE_TIME = 1.
SPLIT_MIN_MASS = 0.015
SPLIT_MIN_DISTANCE = 0.15
SPLIT_WIDTH = 0.16
MAX_ACTIVE_SPECIES = 8
ENABLE_PREDATION = True
KAPPA = 0.8
# Access by consumer type, prey type. Missing pairs have zero capture.
CAPTURE = {"consumer": {"producer": 1.}}
# Fixed biomass signature q and mutable affinity yield chi = affinity * q.
CHEMICALS = {"A": dict(initial=1., diffusion=.10, source=.13, loss=.12),
             "B": dict(initial=0., diffusion=.08, source=0., loss=.06)}
POPULATIONS = [
    dict(id="P", kind="producer", substrate="A", product="B", q=1., diffusion=.008,
         death=.07, k=.75, rho=.15, eta=.6, affinity=.2, profile=[.25,.08,2]),
    dict(id="C", kind="consumer", substrate="B", product="B", q=.4, diffusion=.012,
         death=.06, k=1.4, rho=0., eta=.65, affinity=.85, profile=[.10,0.,0])]
# profile = [mean, amplitude, cosine mode]. Add more populations here.
TRAITS = {"k": (0.,3.), "rho": (0.,1.), "eta": (0.,1.), "affinity": (0.,1.)}
SIGMA = {"k": .025, "rho": .015, "eta": .01, "affinity": .02}
DRIFT = {}  # by kind, e.g. {"producer": {"rho": 0.12}}
METHOD, RTOL, ATOL, MAX_STEP = "RK45", 1e-7, 1e-9, .08
NEGATIVE_TOL = 1e-5
EXTINCTION_MASS = 0.  # diagnostic flag only
RUN_SPECTRUM, RUN_CONVERGENCE, EXPORT_EQUATIONS = True, False, True
SPECTRAL_MODES = (0,1,2)  # detailed export; summary covers all modes
CHARPOLY_MAX_FIELDS = 5
ROOT_TOL = 1e-8
ROOT_GUESSES = ((1.,0.,0.,0.), (.1,.1,1.,.1), (.3,.2,.3,.4))
LINEAR_MODE, LINEAR_AMPLITUDE, LINEAR_DURATION = 1, 1e-5, .4
CONVERGENCE_MODES = (3,6,12,24)
OUTPUT_DIRECTORY = "results/default"
# =================================================
from pathlib import Path
from copy import deepcopy


def settings():
    return {k: deepcopy(v) for k,v in globals().items() if k.isupper()}


if __name__ == "__main__":
    from eme.engine import simulate
    from eme.analysis import convergence
    config = settings()
    destination = simulate(config, Path(__file__).parent / OUTPUT_DIRECTORY)
    if RUN_CONVERGENCE:
        convergence(config, destination)
    print(destination)

