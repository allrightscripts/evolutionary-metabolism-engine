"""Tests for offline validation; no scientific model integrations required."""
import json
import tempfile
import unittest
from pathlib import Path
import sys
import csv

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from eme.article_validation_core import CASES, build_jobs, job_from_path, Job, prepare_document
from eme.article_validation_analysis import load_run, compare, lineage_root, _make_ensemble


class ArticleValidationTests(unittest.TestCase):
    def test_jobs_unique(self):
        jobs=build_jobs(cases=CASES,baseline=True,k20=True,step004=True,k24=True,
                        k24_cases=[CASES[0],CASES[1],CASES[3]],
                        seeds=True,seed_list=[1001,1002,1003,1004,1005,1006,1007,1008,2718])
        self.assertEqual(len(jobs),23)
        self.assertEqual(len({(job.case,job.name) for job in jobs}),23)
        self.assertEqual(job_from_path(Path('x')/jobs[-1].case/jobs[-1].name),jobs[-1])

    def test_prepare_document_does_not_change_original(self):
        example=json.loads((ROOT/'configs/article_validation_inputs'/f'{CASES[0]}.json').read_text(encoding='utf-8'))
        job=Job(CASES[0],20,2718,0.04,100)
        evolved=prepare_document(example,job)
        self.assertEqual(example['Space']['K']['value'],16)
        self.assertEqual(evolved['Space']['K']['value'],20)
        self.assertEqual(evolved['Time Integrator']['Maximum Solver Step']['value'],0.04)
        self.assertFalse(evolved['Results and Visualization']['Visualize After Run']['value'])

    @staticmethod
    def synthetic(folder, K, split=False):
        (folder/'segments').mkdir(parents=True)
        (folder/'evolution').mkdir()
        (folder/'diagnostics').mkdir()
        modes=np.arange(K+1,dtype=int).reshape(-1,1)
        init=np.zeros((4,K+1));init[:,0]=[1.,0.,0.5,0.1]
        coeff=init.copy()
        coeff[2,1]=0.1
        if K>=2:coeff[2,2]=0.05
        if split:
            np.savez(folder/'segments/segment_000.npz',time=np.array([0.,1.]),
                     coeff=np.stack([init,coeff]),fields=np.array(['A','B','P','C']),modes=modes)
            # at t=1, same parent P is represented by two daughters (0.3 and 0.2)
            after=np.vstack((coeff[:2],coeff[2]*.6,coeff[2]*.4,coeff[3]))
            np.savez(folder/'segments/segment_001.npz',time=np.array([1.,2.]),
                     coeff=np.stack([after,after]),fields=np.array(['A','B','sp_0002','sp_0003','C']),modes=modes)
            genealogy={'P':{'parent':None},'C':{'parent':None},'sp_0002':{'parent':'P'},'sp_0003':{'parent':'P'}}
            with (folder/'evolution/speciation_events.csv').open('w',newline='') as f:
                w=csv.writer(f);w.writerow(['time','parent']);w.writerow([1.0,'P'])
        else:
            np.savez(folder/'segments/segment_000.npz',time=np.array([0.,1.,2.]),
                     coeff=np.stack([init,coeff,coeff]),fields=np.array(['A','B','P','C']),modes=modes)
            genealogy={'P':{'parent':None},'C':{'parent':None}}
        (folder/'evolution/genealogy.json').write_text(json.dumps(genealogy))
        (folder/'run_settings.json').write_text(json.dumps({'DOMAIN_LENGTHS':[4.0],'MODE_RANGE':[0,K],
             'RANDOM_SEED':2718,'MAX_STEP':0.08,'T_END':2.0}))
        with (folder/'diagnostics/conservation.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['time','residual']);w.writerow([0,0]);w.writerow([2,0])

    def test_split_snapshot_deduplicated_and_l2(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            a=root/'case'/'K1_seed2718_h0.08_t2';b=root/'case'/'K2_seed2718_h0.08_t2'
            self.synthetic(a,1,split=True)
            self.synthetic(b,2,split=True)
            ra=load_run(a,expected_t_end=2)
            rb=load_run(b,expected_t_end=2)
            self.assertEqual(len(ra['states']),3)
            self.assertAlmostEqual(ra['masses']['P'],2.0)
            self.assertEqual(len(ra['events']),1)
            r,ev=compare(ra,rb,'test')
            rp=next(x for x in r if x['field']=='P')
            # Extra K2 mode contributes 4/2 * 0.05^2 in squared norm.
            self.assertAlmostEqual(rp['maximum_L2'],np.sqrt(2*.05**2),places=12)
            self.assertEqual(rp['n_shared_frames'],3)
            self.assertTrue(ev[0]['events_match'])

    def test_four_paper_configs_load(self):
        from RUN_FROM_JSON import load_settings
        for case in CASES:
            cfg,view,source=load_settings(ROOT/'configs/article_validation_inputs'/f'{case}.json')
            self.assertEqual(cfg['MODE_RANGE'][1],16)
            self.assertEqual(cfg['T_END'],100.0)
            self.assertIn('P',cfg['INITIAL_MODES'])
            self.assertEqual(cfg['ENABLE_EVOLUTION'],case.endswith('_TRUE'))

    def test_changed_event_not_misreported_as_extra(self):
        from eme.article_validation_core import C1_CONTROL,C1_EVOLVED
        ctrl={'events':[{'time':1.0,'root':'P'},{'time':3.25,'root':'C'}]}
        changed={'events':[{'time':1.0,'root':'P'},{'time':3.5,'root':'C'}],
                 'masses':{'P':1.,'C':2.},'max_mass_balance':0.}
        data={(C1_CONTROL,16,2718,0.08):ctrl,(C1_EVOLVED,16,1008,0.08):changed}
        row=_make_ensemble(data)[0]
        self.assertEqual(row['extra_events'],0)
        self.assertEqual(row['extra_event_times'],'')
        self.assertEqual(row['changed_event_times'],'3.5')

    def test_cycle_caught(self):
        with self.assertRaises(ValueError):
            lineage_root('a',{'a':{'parent':'b'},'b':{'parent':'a'}})


if __name__=='__main__':
    unittest.main()
