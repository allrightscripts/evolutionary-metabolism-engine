import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from RUN_FROM_JSON import ROOT, load_settings, run
from RUN_MODEL import settings


class JsonRunTests(unittest.TestCase):
    def test_default_and_readable_errors(self):
        file=ROOT/"RUN_SETTINGS.json"
        cfg,view,source=load_settings(file)
        original=settings()
        original["OUTPUT_DIRECTORY"]="results/json_run"
        self.assertEqual(cfg,json.loads(json.dumps(original)))
        self.assertTrue(view["VISUALIZE"])
        with TemporaryDirectory() as tmp:
            doc=json.loads(source)
            section=doc["Simulation Time"]
            section["Saved Frame Interval"]["value"]=0
            f=Path(tmp)/"run.json"
            f.write_text(json.dumps(doc),encoding="utf-8")
            with self.assertRaisesRegex(ValueError,"Simulation Time / Saved Frame Interval"):
                load_settings(f)
            section["Saved Frame Interval"]["value"]=.1
            section["unknown step"]=0
            f.write_text(json.dumps(doc),encoding="utf-8")
            with self.assertRaisesRegex(ValueError,"unknown step"):
                load_settings(f)

    def test_isolation_from_json(self):
        with TemporaryDirectory() as tmp:
            doc=json.loads((ROOT/"configs/classic/EXAMPLE_ISOLATION.json").read_text(encoding="utf-8"))
            doc["Results and Visualization"]["Output Directory"]["value"]=str(Path(tmp)/"out")
            f=Path(tmp)/"experiment.json"
            f.write_text(json.dumps(doc,ensure_ascii=False),encoding="utf-8")
            p=run(f)
            self.assertEqual(json.loads((p/"input_config.json").read_text(encoding="utf-8")),doc)
            for name in ("U_xt.png","U_xt.html"):
                self.assertGreater((p/"visualization"/name).stat().st_size,1000)
            with np.load(p/"segments/segment_001.npz") as archive:
                self.assertEqual(archive['time'][0],1.)
                self.assertEqual(len(archive['fields']),4)
