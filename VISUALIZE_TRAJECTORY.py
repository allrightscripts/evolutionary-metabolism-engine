"""Offline export. Change these settings and press Run in your IDE."""
import webbrowser
from pathlib import Path

# ================= USER SETTINGS =================
RUN_DIRECTORY = "results/example_2d"
OUTPUT_DIRECTORY = "visualization"
SPACE_POINTS = 65
PLAYBACK_FPS = 8
OPEN_IN_BROWSER = False
EXPORT_HTML = True
EXPORT_PNG_FRAMES = True
EXPORT_SUMMARY_PNG = True
FRAME_STRIDE = 1
PNG_WIDTH = 1600
PNG_HEIGHT = 1000
PNG_DPI = 150
COLORMAP = "viridis"
SHOW_INACTIVE_FIELDS = False
SHOW_COLORBARS = True
SHOW_FRAME_STATISTICS = True
SLICE_AXIS = "z"       # XY cross-sections in 3D
SLICE_POSITION = 0.25  # fraction of the z length
# =================================================
from eme.visualization import OPTION_KEYS, figure, options, render

if __name__=="__main__":
    folder=Path(__file__).resolve().parent/RUN_DIRECTORY
    result=render(folder,SPACE_POINTS,PLAYBACK_FPS,OUTPUT_DIRECTORY, **{key: globals()[key] for key in OPTION_KEYS})
    print(result)
    if OPEN_IN_BROWSER and EXPORT_HTML:
        webbrowser.open((result/"U_xt.html").as_uri())
