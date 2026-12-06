import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from PIL import Image

from RUN_FROM_JSON import ROOT,load_settings
from RUN_EXPERIMENTS import cases
from eme.engine import simulate
from eme.numerics import Basis
from eme.splitting import Isolation
from eme.spatial_view import frame_data,plane,read_rows
from VISUALIZE_TRAJECTORY import render,figure,options


class StableReleaseTests(unittest.TestCase):
    def test_functional_inheritance_and_closed_aggregate(self):
        cfg=cases(1)["C_isolation"]
        cfg.update(SAVE_DT=.05,ENABLE_EVOLUTION=False,CAPTURE={},RUN_SPECTRUM=False,EXPORT_EQUATIONS=False)
        cfg["POPULATIONS"][0]["pathways"]=[dict(name="recycle",rate=.06,factors=["B","@self"],change={"B":-1,"A":1})]
        with tempfile.TemporaryDirectory() as tmp:
            paths=[simulate(dict(cfg,ENABLE_SPECIATION=s),Path(tmp)/str(s)) for s in (True,False)]
            with np.load(paths[0]/"segments/segment_001.npz") as daughters,np.load(paths[1]/"segments/segment_000.npz") as parent:
                indices=np.searchsorted(parent["time"],daughters["time"])
                np.testing.assert_array_equal(parent["time"][indices],daughters["time"])
                u=parent["coeff"][indices]
                v=daughters["coeff"]
                np.testing.assert_allclose(v[:,:2],u[:,:2],atol=3e-8,rtol=0)
                np.testing.assert_allclose(v[:,2:].sum(axis=1),u[:,2],atol=3e-8,rtol=0)
            rows=read_rows(paths[0]/"metabolism/reactions.csv")
            self.assertFalse(any(r["group"]=="trophic" for r in rows))
            self.assertTrue(all(any(r["reaction"]==n+"_recycle" for r in rows) for n in daughters_names(paths[0])))

    def test_updates_change_actual_flux_and_not_field_count(self):
        cfg=cases(2)["B_predation"]
        cfg.update(ENABLE_EVOLUTION=True,EVOLUTION_MODE="DIRECTED",EVOLUTION_DT=.1,T_END=.35,
                   DRIFT={"consumer":{"affinity":-.18,"k":.2}},SAVE_DT=.05,RUN_SPECTRUM=False,EXPORT_EQUATIONS=False)
        with tempfile.TemporaryDirectory() as tmp:
            p=simulate(cfg,Path(tmp)/"p")
            self.assertEqual(len(list((p/"segments").glob("*.npz"))),1)
            netlog=read_rows(p/"metabolism/reactions.csv")
            traits=read_rows(p/"evolution/trait_history.csv")
            flux=read_rows(p/"metabolism/trophic_fluxes.csv")
            b=Basis(cfg)
            with np.load(p/"segments/segment_000.npz") as a:
                i=list(a["time"]).index(.15)
                u=b.fields(a["coeff"][i])
            c=next(r for r in traits if r["id"]=="C" and r["epoch"]=="1")
            coeff=cfg["KAPPA"]*float(c["affinity"])*cfg["POPULATIONS"][0]["q"]
            self.assertLess(float(c["affinity"]),cfg["POPULATIONS"][1]["affinity"])
            self.assertAlmostEqual(float(next(r["rate"] for r in netlog if r["reaction"]=="uptake_C" and r["epoch"]=="1")),float(c["k"]))
            actual=float(next(r["flux"] for r in flux if float(r["time"])==.15))
            self.assertAlmostEqual(actual,coeff*b.volume*np.mean(u[2]*u[3]),places=12)

    def test_rng_is_independent_of_rhs_calls_and_spectrum_uses_stage_traits(self):
        cfg=cases(2)["C_isolation"]
        with tempfile.TemporaryDirectory() as tmp:
            fast=simulate(cfg,Path(tmp)/"fast")
            slow=simulate(dict(cfg,MAX_STEP=.01,RUN_SPECTRUM=False,EXPORT_EQUATIONS=False),Path(tmp)/"slow")
            self.assertEqual((fast/"evolution/trait_history.csv").read_bytes(),(slow/"evolution/trait_history.csv").read_bytes())
            # Functional divergence: integrate the saved local fields against each
            # daughter's actual uptake/capture coefficient at a post-update sample.
            rows=read_rows(fast/"evolution/trait_history.csv")
            tick=.525
            r=next(r for r in read_rows(fast/"diagnostics/conservation.csv") if float(r["time"])==tick)
            traits={r2["id"]:r2 for r2 in rows if r2["epoch"]==r["epoch"] and r2["stage"]=="1"}
            with np.load(fast/"segments/segment_001.npz") as arc:
                u=Basis(cfg).fields(arc["coeff"][arc["time"].tolist().index(tick)])
                field=dict(zip(arc["fields"],u))
            chemical={r["reaction"]:float(r["flux"]) for r in read_rows(fast/"metabolism/chemical_fluxes.csv") if float(r["time"])==tick}
            trophic={r["reaction"]:float(r["flux"]) for r in read_rows(fast/"metabolism/trophic_fluxes.csv") if float(r["time"])==tick}
            self.assertEqual(len(set(r["k"] for r in traits.values())),len(traits))
            for ident,row in traits.items():
                uptake=float(row["k"])*field["A"]*field[ident]
                self.assertAlmostEqual(chemical["uptake_"+ident],Basis(cfg).volume*uptake.mean(),places=11)
                for prey in set(traits)-{ident}:
                    capture=cfg["KAPPA"]*cfg["CAPTURE"]["producer"]["producer"]*float(row["affinity"])*cfg["POPULATIONS"][0]["q"]
                    self.assertAlmostEqual(trophic[prey+"->"+ident],Basis(cfg).volume*(capture*field[ident]*field[prey]).mean(),places=11)
            from eme.model import Network
            from eme.analysis import jacobian
            entry=json.loads((fast/"spectral/stage_001/reference.json").read_text())
            log=read_rows(fast/"evolution/trait_history.csv")
            for pop in entry["populations"]:
                row=next(r for r in log if r["stage"]=="1" and r["id"]==pop["id"] and r["event"]=="speciation")
                self.assertEqual(float(row["time"]),entry["time"])
                self.assertEqual(int(row["epoch"]),entry["epoch"])
                self.assertEqual(float(row["k"]),pop["k"])
            net=Network(cfg,entry["populations"])
            with np.load(fast/"spectral/stage_001/eigenvectors.npz") as spec:
                for i,u in enumerate(spec["roots"]):
                    np.testing.assert_allclose(spec["A"][i,0],jacobian(net,u),atol=1e-12)

    def test_birth_fragment_is_not_a_new_isolation(self):
        cfg=cases(1)["C_isolation"]
        b=Basis(cfg)
        u=np.zeros(b.grid)
        u[10:25]=u[70:96]=1.
        monitor=Isolation()
        monitor.register_birth("child",u,0,b,cfg)
        self.assertFalse(monitor.check("child",u,1.,b,cfg))
        self.assertFalse(monitor.check("child",u,2.,b,cfg))
        monitor.check("child",np.ones_like(u),3.,b,cfg)
        self.assertFalse(monitor.check("child",u,3.5,b,cfg))
        self.assertEqual(len(monitor.check("child",u,4.5,b,cfg)),2)

    def test_reconstruction_and_historical_frame_metadata(self):
        for d in (1,2,3):
            src=ROOT/("results/demonstration/C_isolation" if d==1 else f"results/example_{d}d")
            points=67 if d==1 else 13
            data,phi=frame_data(src,points)
            q=data["order"]; ids=data["fields"]
            for f in [data["frames"][0],data["frames"][-1]]:
                s=data["stages"][f["si"]]
                for j,n in enumerate(s["names"]):
                    a=s["a"][f["i"],j].reshape((q,)*d)
                    idx=[2,5,3][:d]
                    exact=sum(a[mode]*np.prod([phi[l,i] for l,i in zip(mode,idx)]) for mode in np.ndindex(a.shape))
                    shown=plane(a,phi,3)
                    self.assertAlmostEqual(shown[tuple(idx[:2])],exact,places=12)
                    self.assertAlmostEqual(f["stats"][n]["integral"],a.flat[0]*np.prod(data["lengths"]))
            pre,post=[f for f in data["frames"] if f["side"]]
            self.assertEqual(pre["time"],post["time"])
            self.assertLess(pre["epoch"],post["epoch"])
            self.assertNotIn("P",post["stats"])
            for child in daughters_names(src):
                first=post["stats"][child]["traits"]
                self.assertNotEqual(first,data["frames"][-1]["stats"][child]["traits"])
            self.assertEqual(data["frames"][0]["stats"]["P"]["traits"]["k"],
                             float(read_rows(src/"evolution/trait_history.csv")[0]["k"]))

    def test_png_manifest_and_artist_geometry(self):
        src=ROOT/"results/example_3d"
        data,phi=frame_data(src,13)
        with tempfile.TemporaryDirectory() as tmp,patch("eme.engine.simulate",side_effect=AssertionError("Unexpected integration")):
            dest=render(src,13,5,Path(tmp)/"view",FRAME_STRIDE=5,PNG_WIDTH=900,PNG_HEIGHT=640,PNG_DPI=100)
            rows=read_rows(dest/"frames_manifest.csv")
            expected=[i for i,f in enumerate(data["frames"]) if i%5==0 or f["side"] or i==len(data["frames"])-1]
            self.assertEqual([int(r["frame"]) for r in rows],expected)
            self.assertEqual(len(rows),len(list((dest/"frames").glob("*.png"))))
            for r,i in zip(rows,expected):
                f=data["frames"][i]
                self.assertEqual((float(r["time"]),int(r["stage"]),int(r["epoch"])),(f["time"],f["stage"],f["epoch"]))
                self.assertEqual(json.loads(r["active_fields"]),list(f["stats"]))
                with Image.open(dest/r["filename"]) as img:
                    self.assertEqual(img.size,(900,640))
                    self.assertGreater(np.asarray(img.convert("L")).std(),10)
            for f in [data["frames"][0],data["frames"][-1]]:
                fig=figure(data,phi,f,options({}))
                axes=[ax for ax in fig.axes if ax.images]
                self.assertEqual([ax.get_title() for ax in axes],list(f["stats"]))
                for ax in axes:
                    bar=ax.images[0].colorbar
                    self.assertGreaterEqual(len(bar.get_ticks()),3)
                    self.assertEqual(ax.images[0].get_cmap().name,"viridis")
                    self.assertAlmostEqual(ax.images[0].norm.vmin,data["limits"][ax.get_title()][0])
                fig.clear()

    def test_legacy_and_missing_metadata(self):
        for name in ["RUN_SETTINGS.json","EXAMPLE_ISOLATION.json"]:
            self.assertEqual(load_settings(ROOT/name)[0],load_settings(ROOT/"tests/legacy"/name)[0])
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);(folder/"segments").mkdir()
            a=np.array([[[.1,.2]],[[.2,.1]]])
            np.savez(folder/"segments/segment_000.npz",coeff=a,time=[0.,1.],fields=["X"],
                     modes=[[0],[1]],length=3.,x=[.75,2.25])
            data,_=frame_data(folder,11)
            self.assertIsNone(data["frames"][0]["epoch"])
            self.assertIsNone(data["frames"][0]["biomass"])
            self.assertAlmostEqual(data["limits"]["X"][0],-.1)
            self.assertAlmostEqual(data["frames"][0]["stats"]["X"]["mean"],.1)


def daughters_names(folder):
    return json.loads(read_rows(folder/"evolution/speciation_events.csv")[0]["children"])
