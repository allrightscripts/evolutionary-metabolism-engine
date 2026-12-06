import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from RUN_FROM_JSON import ROOT, load_settings, run
from eme.engine import initial
from eme.initial_conditions import coefficients, export_report, metrics, physical, save_json
from eme.numerics import Basis
from eme.paper_config import INITIAL


class InitialProjection(unittest.TestCase):
    def setUp(self):
        self.cfg,_,src=load_settings(ROOT/"configs/PAPER_TWO_ELLIPSES_EVOLUTION_2D.json")
        self.doc=json.loads(src)
        self.b=Basis(self.cfg)
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)

    def test_known_functions_and_normalization(self):
        b=self.b
        x,y=np.meshgrid(*b.axes,indexing="ij")
        harmonic=np.cos(3*np.pi*x/4)*np.cos(2*np.pi*y/3)
        for case,expected in [(np.ones(b.grid),{(0,0):1}), (harmonic,{(3,2):1}),
                (0.8-.32*harmonic+.13*np.cos(np.pi*y/3),{(0,0):.8,(3,2):-.32,(0,1):.13})]:
            exact=np.zeros(len(b.modes))
            for k,v in expected.items():
                exact[b.index(k)]=v
            projected=b.project(case.ravel())
            np.testing.assert_allclose(projected,exact,atol=2e-14)
            np.testing.assert_allclose(b.fields(projected),case.ravel(),atol=2e-14)

    def test_geometric_examples_all_dimensions(self):
        for d,file in enumerate(("GAUSSIAN_1D","TWO_ELLIPSES_EVOLUTION_2D","ELLIPSOID_3D"),1):
            cfg,_,src=load_settings(ROOT/f"configs/PAPER_{file}.json")
            b=Basis(cfg)
            profile=json.loads(src)[INITIAL]["P"]["value"]
            u=physical(profile,b,"P")
            a=coefficients(b,cfg["INITIAL_MODES"]["P"])
            self.assertEqual(a.size,(b.K+1)**d)
            np.testing.assert_array_equal(a,b.project(u))
            self.assertAlmostEqual(a[0],u.mean())
            # Independently evaluate the analytic profile at one off-center point.
            idx=tuple(n//3 for n in b.grid)
            pos=np.array([axis[i] for axis,i in zip(b.axes,idx)])
            density=.015
            for part in profile["components"][1:]:
                delta=pos-np.array(part["center"])
                if d==2:
                    t=np.deg2rad(part["rotation_deg"])
                    delta=np.array([[np.cos(t),np.sin(t)],[-np.sin(t),np.cos(t)]])@delta
                density+=part["amplitude"]*np.exp(-.5*sum((delta/part["sigma"])**2))
            self.assertAlmostEqual(u.reshape(b.grid)[idx],density)

    def test_report_roundtrip_axes_parseval_and_components(self):
        dest=self.root/"report"
        with patch("scipy.integrate.solve_ivp",side_effect=AssertionError("PDE called")),patch("eme.engine.simulate",side_effect=AssertionError("simulation called")):
            report=export_report(self.cfg,self.doc,dest,png=False)
        reload,_,_=load_settings(dest/"resolved_config.json")
        np.testing.assert_array_equal(initial(self.cfg,self.b,self.cfg["POPULATIONS"]),
                                      initial(reload,self.b,reload["POPULATIONS"]))
        expected=json.loads((dest/"resolved_initial_modes.json").read_text())["P"]
        with (dest/"P/P_modes.csv").open() as stream:
            rows=list(csv.DictReader(stream))
        self.assertEqual(len(rows),len(self.b.modes))
        for row,t,k in zip(rows,expected,self.b.modes):
            self.assertEqual([int(row["kx"]),int(row["ky"])],k.tolist())
            self.assertEqual(t["k"],k.tolist())
            self.assertEqual(t["a"],float(row["coefficient"]))
        u=self.b.fields(coefficients(self.b,expected))
        self.assertAlmostEqual(sum(float(r["modal_l2_energy"]) for r in rows),self.b.volume*np.mean(u*u))
        self.assertEqual(report["fields"]["P"]["working_components"],2)
        self.assertGreater(report["fields"]["P"]["control"]["max_abs_error"],0)
        self.assertIsNone(report["fields"]["B"]["control"]["relative_l2"])
        self.assertEqual(json.loads((dest/"original_config.json").read_text()),self.doc)
        resolved=json.loads((dest/"resolved_config.json").read_text())
        for key in self.doc.keys()-{INITIAL}:
            self.assertEqual(self.doc[key],resolved[key])

    def test_invalid_input_names_the_field(self):
        for invalid in [dict(kind="unknown"),dict(kind="sum",components=[]),
                dict(kind="gaussian_ellipse",center=[1,2],sigma=[1,0],amplitude=.4),
                dict(kind="constant",value=float("inf")),dict(kind="constant",value=float("nan")),
                [{"k":[0,0],"a":0}]*2,[{"k":[20,0],"a":1}]]:
            self.doc[INITIAL]["P"]["value"]=invalid
            p=self.root/"input.json"
            p.write_text(json.dumps(self.doc))
            with self.assertRaisesRegex(ValueError,"P"):
                load_settings(p)

    def test_negative_diagnostic_preserves_field(self):
        self.doc[INITIAL]["P"]["value"]=[{"k":[0,0],"a":0},{"k":[1,0],"a":1}]
        save_json(self.root/"input.json",self.doc)
        cfg,_,_=load_settings(self.root/"input.json")
        with self.assertWarnsRegex(UserWarning,"Initial field P"):
            rpt=export_report(cfg,self.doc,self.root/"negative",png=False,levels=())
        self.assertLess(rpt["fields"]["P"]["working"]["projected_min"],-.9)

    def test_actual_run_starts_at_exported_coefficients(self):
        self.doc["Simulation Time"]["t_end"]["value"]=.01
        self.doc["Results and Visualization"]["Visualize After Run"]["value"]=False
        self.doc["Results and Visualization"]["Output Directory"]["value"]=str(self.root/"run")
        for key in ("Compute Equilibria and Spectrum","Export Equations"):
            self.doc["Spectral Analysis and Accuracy"][key]["value"]=False
        save_json(self.root/"input.json",self.doc)
        out=run(self.root/"input.json")
        cfg,_,_=load_settings(out/"initial_conditions/resolved_config.json")
        with np.load(out/"segments/segment_000.npz") as npz:
            np.testing.assert_array_equal(initial(cfg,self.b,cfg["POPULATIONS"]),npz["coeff"][0])
