"""Select a configuration and press Run in your IDE."""
from eme.config import ROOT, load_settings, run

# ================= USER SETTINGS =================
CONFIG_FILE = "PAPER_ABPC.json"  # select a file in configs/, e.g. PAPER_ISOLATION_2D.json
# =================================================

if __name__=="__main__":
    print(run(ROOT/"configs"/CONFIG_FILE))
