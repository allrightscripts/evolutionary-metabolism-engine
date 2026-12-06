"""Independent spatial oracles plus checks of actual 2D and 3D runs."""
import csv
import json
import unittest
from pathlib import Path
import numpy as np

from RUN_FROM_JSON import ROOT,load_settings
from eme.numerics import Basis,advance
from eme.model import Network
from eme.splitting import Isolation


def records(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


class MultidimensionalTests(unittest.TestCase):
    def configurations(self):
        for d in (2,3):
            cfg,_,_=load_settings(ROOT/f"EXAMPLE_{d}D.json")
            yield d,cfg

    def test_independent_quadrature_and_modal_order(self):
        for d,cfg in self.configurations():
            b=Basis(cfg)
            x=b.coordinates(np.arange(np.prod(b.grid)))
            phi=np.prod(np.cos(np.pi*x[:,None,:]*b.modes/b.lengths),axis=-1)
            a=np.random.default_rng(43).normal(size=(3,len(b.modes)))
            np.testing.assert_allclose(b.fields(a),a@phi.T,atol=4e-14)
            np.testing.assert_allclose(b.project(a@phi.T),a,atol=3e-14)
            # Independent mass action product creates mixed even harmonics on all axes.
            mode=phi[:,b.index([1]*d)]
            expected=np.all((b.modes==0)|(b.modes==2),axis=1)/2**d
            np.testing.assert_allclose(b.project(mode**2),expected,atol=2e-15)
            self.assertAlmostEqual(b.l2(mode)**2,b.volume/2**d,places=12)

    def test_diffusion_against_exact_mixed_mode_all_solvers(self):
        for d,cfg in self.configurations():
            cfg.update(MODE_RANGE=(0,2),POPULATIONS=[],CHEMICALS={"X":dict(source=0,loss=0,diffusion=.21)})
            b=Basis(cfg)
            ks=[2,1,1][:d]
            index=b.index(ks)
            a=np.zeros((1,len(b.modes)))
            a[0,[0,index]]=[1.,.35]
            rate=.21*sum((k*np.pi/L)**2 for k,L in zip(ks,cfg["DOMAIN_LENGTHS"]))
            expected=a.copy()
            expected[0,index]*=np.exp(-rate*.16)
            for method in ("RK45","Radau","BDF"):
                with self.subTest(dim=d,method=method):
                    states,exchange=advance(Network(cfg,[]),b,a,0,.16,[.16],
                                dict(cfg,METHOD=method,RTOL=1e-10,ATOL=1e-12,MAX_STEP=.02))
                    np.testing.assert_allclose(states[-1],expected,atol=2e-9,rtol=0)
                    np.testing.assert_allclose(exchange,0)

    def test_connectivity_and_distance_in_physical_units(self):
        for d,cfg in self.configurations():
            b=Basis(cfg)
            u=np.zeros(b.grid)
            u[(2,)*d]=1
            u[(3,)*d]=1
            cfg.update(SPLIT_PERSISTENCE_TIME=0,SPLIT_MIN_MASS=0.,SPLIT_MIN_DISTANCE=0.)
            def groups():
                return Isolation().check("P",u.ravel(),0,b,cfg)
            self.assertEqual(len(groups()),2)  # Corner contact.
            cfg["SPLIT_MIN_DISTANCE"]=1.01*np.linalg.norm(b.lengths/b.grid)
            self.assertFalse(groups())
            cfg["SPLIT_MIN_DISTANCE"]=0.
            for i in range(d):
                u[(3,)*(i+1)+(2,)*(d-i-1)]=1  # An unbroken face path.
            self.assertFalse(groups())

    def test_archives_spectra_and_genealogies(self):
        for d,cfg in self.configurations():
            folder=ROOT/cfg["OUTPUT_DIRECTORY"]
            before,after=sorted((folder/"segments").glob("segment_*.npz"))
            with np.load(before) as a,np.load(after) as b:
                self.assertEqual(a["coeff"].shape[2],5**d)
                self.assertEqual(a["modes"].shape,(5**d,d))
                np.testing.assert_array_equal(a["lengths"],cfg["DOMAIN_LENGTHS"])
                ids=b["fields"][2:].tolist()
                self.assertEqual(len(ids),2**(d-1))
                self.assertEqual(a["time"][-1],b["time"][0])
                np.testing.assert_allclose(b["coeff"][0,2:].sum(axis=0),a["coeff"][-1,2],atol=2e-14)
                np.testing.assert_allclose(b["coeff"][0,:2],a["coeff"][-1,:2],atol=2e-14)
            tree=json.loads((folder/"evolution/genealogy.json").read_text())
            history=records(folder/"evolution/trait_history.csv")
            updated=[r for r in history if r["event"]=="update" and float(r["time"])==cfg["T_END"]]
            self.assertEqual(len({r["k"] for r in updated}),len(ids))
            for child in ids:
                self.assertEqual(tree[child]["parent"],"P")
                self.assertEqual(len(tree[child]["region"]),d)
                self.assertEqual(tree[child]["traits_at_birth"]["k"],tree[ids[0]]["traits_at_birth"]["k"])
            for stage in sorted((folder/"spectral").iterdir()):
                with np.load(stage/"eigenvectors.npz") as data:
                    mode=data["multi_indices"]
                    r=data["A"][0]
                    diffusion=np.array([v["diffusion"] for v in cfg["CHEMICALS"].values()]
                                       +[cfg["POPULATIONS"][0]["diffusion"]]*(len(r[0])-2))
                    nu=np.sum((mode*np.pi/cfg["DOMAIN_LENGTHS"])**2,axis=1)
                    np.testing.assert_allclose(r,r[0]-nu[:,None,None]*np.diag(diffusion),atol=1e-12)
                eig=records(stage/"eigenvalues.csv")
                self.assertLess(max(float(s["residual"]) for s in eig),1e-10)
                trajectory=records(stage/"linear_comparison.csv")
                self.assertTrue(trajectory)
                self.assertEqual(json.loads(trajectory[0]["multi_index"]),[1]*d)
                self.assertLess(max(abs(float(s["error"])) for s in trajectory),1e-8)

    def test_measured_experiments_and_convergence(self):
        for d,cfg in self.configurations():
            folder=ROOT/f"results/demonstration_{d}d"
            data=json.loads((folder/"summary.json").read_text())
            self.assertEqual(data["A_control"]["final_means"]["B"],0.)
            self.assertGreater(data["A_evolving"]["final_means"]["C"],data["A_control"]["final_means"]["C"])
            self.assertGreater(data["B_predation"]["final_means"]["C"],data["B_control"]["final_means"]["C"])
            self.assertTrue(all(v["minimum"]>=-cfg["NEGATIVE_TOL"] for v in data.values()))
            self.assertLess(max(v["peak_mass_residual"] for v in data.values()),1e-11)
            for case in ("A_control","A_evolving","B_control","B_predation"):
                self.assertEqual(len(list((folder/case/"segments").glob("*.npz"))),1)
            event,=data["C_isolation"]["split"]
            finer,=data["C_refined"]["split"]
            self.assertEqual(float(event["time"]),.3)
            self.assertEqual(event["time"],finer["time"])
            self.assertEqual(event["children"],finer["children"])
            self.assertLess(float(finer["daughter_projection_l2"]),float(event["daughter_projection_l2"]))
            self.assertTrue(records(folder/"B_predation/metabolism/trophic_fluxes.csv"))
            for case in [ROOT/cfg["OUTPUT_DIRECTORY"],folder/"B_predation"]:
                table=records(case/"diagnostics/convergence.csv")
                errors=[float(r["L2"]) for r in table if r["time"]==table[-1]["time"] and r["test"]=="spectral"]
                self.assertGreater(errors[0],errors[-1])
                self.assertTrue(all(np.isfinite(float(r["L2"])) for r in table))
