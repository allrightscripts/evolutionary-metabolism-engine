import csv
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from RUN_MODEL import settings
from RUN_EXPERIMENTS import cases
from eme.model import Network
from eme.numerics import Basis,advance
from eme.engine import simulate
from eme.analysis import jacobian,equilibria,convergence
from eme.splitting import Isolation,partition


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class EngineTests(unittest.TestCase):
    def test_stoichiometry_and_demo_equations(self):
        cfg=settings()
        n=Network(cfg,cfg["POPULATIONS"])
        A,B,P,C=u=np.array([.7,.33,.35,.15])
        v=.75*A*P
        w=1.4*B*C
        z=.8*.85*P*C
        np.testing.assert_allclose(n.reaction(u),[.13-.12*A-v,.15*v-.06*B-w+.35*z,
                                                 .85*v-.07*P-z,w-.06*C+.65*z])
        self.assertAlmostEqual(sum(n.reaction(u)),.13-.12*A-.06*B-.07*P-.06*C)

    def test_additional_inherited_hyperedge(self):
        c=settings()
        c["CHEMICALS"]["X"]=dict(initial=.3,diffusion=.1,source=0.,loss=0.)
        c["POPULATIONS"][0]["pathways"]=[dict(name="conversion",factors=["A","X","@self"],
                              change={"A":-1,"X":-1,"B":2},rate="k")]
        net=Network(c,c["POPULATIONS"])
        u=np.array([.3,.5,.6,.8,.4])
        j=next(i for i,r in enumerate(net.rows) if r.name=="P_conversion")
        self.assertAlmostEqual(net.flux(u)[j],.75*.3*.6*.8)
        np.testing.assert_array_equal(net.S[:,j],[-1,2,-1,0,0])
        with self.assertRaises(ValueError):
            Basis(dict(c,MODE_RANGE=(0,10),GRID_POINTS=20))

    def test_mode_order_and_product(self):
        cfg=settings()
        b=Basis(cfg)
        np.testing.assert_allclose(b.project(b.phi),np.eye(b.K+1),atol=1e-14)
        expected=np.zeros(b.K+1)
        expected[[1,7]]=.5
        np.testing.assert_allclose(b.project(b.phi[3]*b.phi[4]),expected,atol=1e-14)
        self.assertAlmostEqual(b.project(b.phi[-1]**2)[0],.5)

    def test_reset_on_merge_or_relocation(self):
        c=settings()
        b=Basis(c)
        tracker=Isolation()
        u=np.zeros(len(b.x))
        u[5:15]=u[70:85]=1.
        def check(t,arr):
            return tracker.check("p",arr,t,b,c)
        self.assertFalse(check(0,u))
        self.assertFalse(check(.75,u))
        self.assertFalse(check(.8,np.ones_like(u)))
        self.assertFalse(check(1.,u))
        v=np.roll(u,20)
        self.assertFalse(check(1.8,v))
        self.assertFalse(check(2.,v))
        self.assertEqual(len(check(2.8,v)),2)

    def test_three_way_partition(self):
        b=Basis(settings())
        a=np.zeros(b.K+1)
        a[[0,4]]=[.3,.2]
        groups=[np.arange(0,8),np.arange(56,65),np.arange(115,125)]
        children,_,error=partition(a,groups,b,.3)
        np.testing.assert_allclose(children.sum(axis=0),a,atol=2e-14)
        self.assertLess(error,1e-13)

    def test_jacobian_and_equilibrium(self):
        c=settings()
        net=Network(c,c["POPULATIONS"])
        roots,attempts=equilibria(net,c["ROOT_GUESSES"],1e-8)
        self.assertGreaterEqual(len(roots),2)
        u=roots[-1]
        direction=np.arange(1,5)
        delta=1e-6*direction
        np.testing.assert_allclose(jacobian(net,u)@direction,
                                   (net.reaction(u+delta)-net.reaction(u-delta))/2e-6,atol=1e-8)
        self.assertTrue(any(a["accepted"] for a in attempts))

    def test_solvers_and_negative_detection(self):
        cfg=settings()
        b=Basis(cfg)
        net=Network(cfg,cfg["POPULATIONS"])
        a=np.zeros((4,b.K+1))
        a[:,0]=1
        sols=[advance(net,b,a,0,.1,[.1],dict(cfg,METHOD=m,RTOL=1e-10,ATOL=1e-12))[0] for m in ("RK45","Radau","BDF")]
        for result in sols[1:]:
            np.testing.assert_allclose(result,sols[0],atol=2e-7)
        a[0,0]=-2
        with self.assertRaises(ArithmeticError):
            advance(net,b,a,0,.01,[.01],cfg)

    def test_events_replay_and_independent_inheritance(self):
        cfg=cases()["C_isolation"]
        cfg.update(RUN_SPECTRUM=False,EXPORT_EQUATIONS=False)
        with TemporaryDirectory() as tmp:
            p,q=[simulate(cfg,Path(tmp)/"same") for _ in range(2)]
            self.assertNotEqual(p,q)
            for file in ("trait_history.csv","speciation_events.csv","genealogy.json"):
                self.assertEqual((p/"evolution"/file).read_bytes(),(q/"evolution"/file).read_bytes())
            event,=rows(p/"evolution/speciation_events.csv")
            self.assertEqual(float(event["time"]),1.)
            self.assertLess(float(event["mass_error"]),1e-12)
            ids=json.loads(event["children"])
            h=rows(p/"evolution/trait_history.csv")
            inherited=[r for r in h if r["event"]=="speciation"]
            parent=[r for r in h if r["time"]==event["time"] and r["id"]==event["parent"]][-1]
            for key in cfg["TRAITS"]:
                self.assertTrue(all(r[key]==parent[key] for r in inherited))
            final={r["id"]:r for r in h if float(r["time"])==cfg["T_END"]}
            for key in ["k","affinity"]:
                self.assertNotEqual(final[ids[0]][key],final[ids[1]][key])
            for stage,fields in enumerate([["A","B","P"],["A","B",*ids]]):
                name=f"segments/segment_{stage:03}.npz"
                with np.load(p/name,allow_pickle=False) as f,np.load(q/name) as g:
                    self.assertEqual(f["fields"].tolist(),fields)
                    np.testing.assert_array_equal(f["coeff"],g["coeff"])
                    self.assertEqual(f["coeff"].shape[1:],(len(fields),33))
            self.assertEqual(len(list((p/"segments").glob("*.npz"))),2)

    def test_stochastic_grid_comparison(self):
        c=settings()
        c.update(T_END=1.2,CONVERGENCE_MODES=(3,6),MODE_RANGE=(0,4))
        with TemporaryDirectory() as tmp:
            convergence(c,Path(tmp))
            data=rows(Path(tmp)/"diagnostics/convergence.csv")
            self.assertEqual({r["test"] for r in data},{"temporal","spectral"})
            self.assertLess(max(float(r["L2"]) for r in data if r["test"]=="temporal"),1e-8)

    def test_shipped_demonstrations(self):
        base=Path(__file__).resolve().parents[1]/"results/demonstration"
        summary=json.loads((base/"summary.json").read_text())
        self.assertGreater(summary["A_evolving"]["final_means"]["C"],summary["A_control"]["final_means"]["C"])
        self.assertEqual(summary["A_control"]["final_means"]["B"],0.)
        self.assertGreater(summary["B_predation"]["final_means"]["C"],summary["B_control"]["final_means"]["C"])
        self.assertTrue(all(r["peak_mass_residual"]<1e-12 for r in summary.values()))
        self.assertEqual(summary["C_isolation"]["split"][0]["time"],summary["C_refined"]["split"][0]["time"])
        data=rows(base/"B_predation/diagnostics/convergence.csv")
        for kind in ("temporal","spectral"):
            e=[float(r["L2"]) for r in data if r["test"]==kind and float(r["time"])==4.]
            self.assertTrue(all(a>b for a,b in zip(e,e[1:])))
        folder=base/"B_predation/spectral/stage_000"
        with np.load(folder/"eigenvectors.npz") as f:
            for r in rows(folder/"eigenvalues.csv"):
                h,k,j=map(int,[r["root"],r["mode"],r["index"]])
                v=f["right"][h,k,:,j]
                self.assertLess(np.linalg.norm(f["A"][h,k]@v-complex(float(r["real"]),float(r["imag"]))*v),1e-10)

