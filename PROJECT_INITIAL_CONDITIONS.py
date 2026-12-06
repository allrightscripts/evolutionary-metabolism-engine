"""Analyze PAPER initial fields without integrating the PDE. Press Run in an IDE."""
from eme.config import ROOT
from eme.projection import project

# ================= USER SETTINGS =================
CONFIG_FILE = "PAPER_TWO_ELLIPSES_EVOLUTION_2D.json"
EXPORT_PNG = True
EXPORT_CSV = True
EXPORT_JSON = True
EXPORT_MODE_GALLERY = True
TOP_MODES = 20
CONVERGENCE_CUTOFFS = (8, 12, 16, 20)
# =================================================


if __name__ == "__main__":
    print(project(ROOT/"configs"/CONFIG_FILE,png=EXPORT_PNG,csv_output=EXPORT_CSV,
                  json_output=EXPORT_JSON,gallery=EXPORT_MODE_GALLERY,top=TOP_MODES,levels=CONVERGENCE_CUTOFFS))
