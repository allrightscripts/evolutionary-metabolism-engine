import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
from RUN_FROM_JSON import ROOT,load_settings,run
from eme.engine import initial
from eme.numerics import Basis

class PaperInputs(unittest.TestCase):
    def test_all_templates(self):
        for name in (ROOT/'configs').glob('PAPER*.json'):
            c,_,_=load_settings(name)
            b=Basis(c)
            a=initial(c,b,c['POPULATIONS'])
            self.assertEqual(a.shape,(len(c['INITIAL_MODES']),len(b.modes)))
            for row,terms in zip(a,c['INITIAL_MODES'].values()):
                for t in terms:
                    self.assertEqual(row[b.index(t['k'])],t['a'])

    def test_actual_chemical_and_population_inputs(self):
        with TemporaryDirectory() as tmp:
            doc=json.loads((ROOT/'configs/PAPER_ISOLATION_2D.json').read_text())
            doc['Initial fields U(x,t_0)']['B']['value']=[{'k':[0,0],'a':.2},{'k':[0,1],'a':.05},{'k':[1,0],'a':-.02}]
            r=doc['Results and Visualization'];r['Output Directory']['value']=str(Path(tmp)/'run')
            r['Visualize After Run']['value']=False
            p=Path(tmp)/'case.json';p.write_text(json.dumps(doc))
            out=run(p)
            c,_,_=load_settings(p);b=Basis(c)
            with np.load(out/'segments/segment_000.npz') as arc:
                fields=b.fields(arc['coeff'][0]).reshape(-1,*b.grid)
                x,y=np.meshgrid(*b.axes,indexing='ij')
                np.testing.assert_allclose(fields[1],.2+.05*np.cos(np.pi*y/3)-.02*np.cos(np.pi*x/4),atol=1e-14)
                np.testing.assert_allclose(fields[2],.27+.13*np.cos(np.pi*x/4)*np.cos(np.pi*y/3),atol=1e-14)
