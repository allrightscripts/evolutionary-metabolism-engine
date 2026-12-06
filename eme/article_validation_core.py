"""Configuration, jobs, safe resume and provenance for article validation.

No changes to the numerical engine. All user options live in RUN_ARTICLE_VALIDATION.py.
"""
from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import re
from typing import Iterable

CASES = (
    "EXPERIMENT_1_TWO_ELLIPSES_SPLIT_FALSE",
    "EXPERIMENT_1_TWO_ELLIPSES_SPLIT_TRUE",
    "EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_FALSE",
    "EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_TRUE",
)
C1_EVOLVED = "EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_TRUE"
C1_CONTROL = "EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_FALSE"
STANDARD_SEEDS = (1001, 1002, 1003, 1004, 1005, 1006, 1007, 1008, 2718)
ENGINE_FILES = ("engine.py", "model.py", "numerics.py", "splitting.py", "paper_config.py", "initial_conditions.py", "analysis.py")
RUN_NAME = re.compile(r"^K(?P<k>\d+)_seed(?P<seed>\d+)_h(?P<h>[0-9.]+)_t(?P<end>[0-9.]+)$")


@dataclass(frozen=True)
class Job:
    case: str
    k: int
    seed: int
    max_step: float
    t_end: float

    @property
    def name(self) -> str:
        return f"K{self.k}_seed{self.seed}_h{self.max_step:g}_t{self.t_end:g}"

    def as_dict(self):
        return {"case": self.case, "K": self.k, "seed": self.seed, "max_step": self.max_step,
                "t_end": self.t_end, "name": self.name}


def job_from_path(path: Path) -> Job | None:
    match = RUN_NAME.fullmatch(path.name)
    if match is None:
        return None
    return Job(path.parent.name, int(match['k']), int(match['seed']),
               float(match['h']), float(match['end']))


def build_jobs(*, cases: Iterable[str], baseline: bool, k20: bool, step004: bool,
               k24: bool, k24_cases: Iterable[str], seeds: bool, seed_list: Iterable[int],
               t_end: float = 100.0) -> list[Job]:
    jobs = set()
    for case in cases:
        if case not in CASES:
            raise ValueError(f"Unsupported case: {case}")
        if baseline:
            jobs.add(Job(case, 16, 2718, 0.08, t_end))
        if k20:
            jobs.add(Job(case, 20, 2718, 0.08, t_end))
        if step004:
            jobs.add(Job(case, 16, 2718, 0.04, t_end))
    if k24:
        for case in k24_cases:
            if case not in cases:
                raise ValueError(f"K24 case not in selected cases: {case}")
            jobs.add(Job(case, 24, 2718, 0.08, t_end))
    if seeds:
        if C1_EVOLVED not in cases:
            raise ValueError("C1 evolved case must be included to study different seeds")
        for seed in seed_list:
            jobs.add(Job(C1_EVOLVED, 16, int(seed), 0.08, t_end))
    return sorted(jobs, key=lambda j: (CASES.index(j.case), j.k, j.seed, j.max_step))


def prepare_document(base: dict, job: Job) -> dict:
    # Deserialize / serialize to make an independent copy of nested JSON settings.
    doc = json.loads(json.dumps(base))
    doc['Space']['K']['value'] = job.k
    doc['Simulation Time']['t_end']['value'] = job.t_end
    doc['Trait Evolution']['Random Seed']['value'] = job.seed
    doc['Time Integrator']['Maximum Solver Step']['value'] = job.max_step
    doc['Spectral Analysis and Accuracy']['Compute Equilibria and Spectrum']['value'] = False
    doc['Spectral Analysis and Accuracy']['Export Equations']['value'] = False
    doc['Spectral Analysis and Accuracy']['Run Convergence Checks']['value'] = False
    doc['Results and Visualization']['Visualize After Run']['value'] = False
    # The model's binary archive is authoritative. Spectral/HTML/PNG exports are disabled
    # *only* to avoid repeating expensive derived work for every numerical validation.
    return doc


def json_sha256(obj) -> str:
    payload = json.dumps(obj, sort_keys=True, ensure_ascii=False, separators=(',', ':'))
    return sha256(payload.encode('utf-8')).hexdigest()


def engine_fingerprints(root: Path) -> dict:
    return {name: sha256((root/name).read_bytes()).hexdigest() for name in ENGINE_FILES}


def run_status(folder: Path, job: Job, expected_doc: dict | None = None) -> tuple[bool, str]:
    """Do not confuse a half-written directory with a completed simulation."""
    if not folder.is_dir():
        return False, 'absent'
    needed = ['run_settings.json', 'diagnostics/conservation.csv',
              'evolution/genealogy.json', 'segments']
    if any(not (folder/n).exists() for n in needed):
        return False, 'missing required outputs'
    try:
        cfg = json.loads((folder/'run_settings.json').read_text(encoding='utf-8'))
        if cfg['MODE_RANGE'][1] != job.k or cfg['RANDOM_SEED'] != job.seed:
            return False, 'settings mismatch (K or seed)'
        if abs(cfg['MAX_STEP'] - job.max_step) > 1e-12 or abs(cfg['T_END'] - job.t_end) > 1e-10:
            return False, 'settings mismatch (step or end time)'
        if expected_doc is not None:
            p = folder/'input_config.json'
            if not p.is_file():
                return False, 'missing recorded input JSON'
            if json_sha256(json.loads(p.read_text(encoding='utf-8'))) != json_sha256(expected_doc):
                return False, 'input JSON differs from requested settings'
        segments = sorted((folder/'segments').glob('segment_*.npz'))
        if not segments:
            return False, 'no saved trajectory segments'
        import numpy as np
        with np.load(segments[-1], allow_pickle=False) as data:
            if not len(data['time']) or abs(float(data['time'][-1])-job.t_end) > 1e-8:
                return False, 'trajectory does not reach requested t_end'
        with (folder/'diagnostics/conservation.csv').open(encoding='utf-8') as f:
            import csv
            rows = list(csv.DictReader(f))
        if not rows or abs(float(rows[-1]['time'])-job.t_end) > 1e-8:
            return False, 'diagnostics do not reach requested t_end'
    except Exception as e:
        return False, f'invalid or unreadable archive ({type(e).__name__}: {e})'
    return True, 'completed and matched'


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec='seconds')
