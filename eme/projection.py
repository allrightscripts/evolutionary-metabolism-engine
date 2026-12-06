"""Projection-only workflow for a configured initial state."""
import json
from pathlib import Path
from .config import ROOT,load_settings
from .initial_conditions import export_report

def project(path, parent=None, *, base_dir=ROOT, png=True, csv_output=True, json_output=True,
            gallery=True, top=20, levels=(8,12,16,20)):
    cfg, _, source = load_settings(path)
    doc = json.loads(source)
    if "Initial fields U(x,t_0)" not in doc:
        raise ValueError("Select a PAPER configuration with Initial fields U(x,t_0)")
    parent = Path(parent) if parent is not None else Path(base_dir)/cfg["OUTPUT_DIRECTORY"]
    folder = parent/"initial_conditions"
    index = 0
    while folder.exists():
        index += 1
        folder = parent/f"initial_conditions_{index:03d}"
    export_report(cfg,doc,folder,png=png,csv_output=csv_output,json_output=json_output,
                  gallery=gallery,top=top,levels=levels)
    return folder


