"""Reproduce full-interval article checks. Edit USER SETTINGS; press Run in IDE.

This does not modify the PDE model or save screenshots of every run. Only the
requested validation jobs are integrated; existing verified jobs are skipped.
"""
from __future__ import annotations
import json
import eme
from pathlib import Path
import time
import traceback

from eme.article_validation_core import (
    CASES, C1_EVOLVED, STANDARD_SEEDS, Job, build_jobs, engine_fingerprints,
    json_sha256, prepare_document, run_status, utc_now,
)

# ========================== USER SETTINGS ==========================
EXPERIMENT_CASES = list(CASES)

RUN_K16_BASELINES = True
RUN_K20_REFINEMENTS = True
RUN_TIME_STEP_004 = True
RUN_K24_REFINEMENTS = True            # computationally expensive
# A complete K24 C1 fixed-trait run was not available for the prior paper check.
# Set INCLUDE_C1_CONTROL_K24=True to try it, but report only if completed.
INCLUDE_C1_CONTROL_K24 = False

RUN_C1_SEED_ENSEMBLE = True
ENSEMBLE_SEEDS = list(STANDARD_SEEDS)
T_END = 100.0

OUTPUT_PARENT = 'results/article_validation'
INPUT_CONFIG_FOLDER = 'configs/article_validation_inputs'
ANALYZE_AFTER_RUNS = True

# Reusable for quick smoke testing. For publication: leave T_END=100 and
# the K16/K20/step/seeds switches as above; don't report smoke runs as results.
# ================================================================
ROOT = Path(__file__).resolve().parent


def main(*, inputs=None, out=None, end=None, quick=False, summary=None):
    from eme.config import load_settings
    from eme.engine import simulate
    from ANALYZE_ARTICLE_VALIDATION import analyze

    data = Path(inputs) if inputs is not None else ROOT/INPUT_CONFIG_FOLDER
    output = Path(out) if out is not None else ROOT/OUTPUT_PARENT
    end = T_END if end is None else end
    output.mkdir(parents=True, exist_ok=True)
    k24_cases = [case for case in EXPERIMENT_CASES
                 if INCLUDE_C1_CONTROL_K24 or case != 'EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_FALSE']
    jobs = [Job(EXPERIMENT_CASES[0],16,2718,0.08,end)] if quick else build_jobs(cases=EXPERIMENT_CASES, baseline=RUN_K16_BASELINES,
                      k20=RUN_K20_REFINEMENTS, step004=RUN_TIME_STEP_004,
                      k24=RUN_K24_REFINEMENTS, k24_cases=k24_cases,
                      seeds=RUN_C1_SEED_ENSEMBLE, seed_list=ENSEMBLE_SEEDS, t_end=end)
    print(f'Validation jobs: {len(jobs)}; result directory: {output}', flush=True)
    statuses = []
    fingerprints = engine_fingerprints(Path(eme.__file__).parent)
    for j, job in enumerate(jobs, start=1):
        destination = output/job.case/job.name
        config_path = data/(job.case+'.json')
        if not config_path.is_file():
            raise FileNotFoundError(f'Article config is missing: {config_path}')
        doc = prepare_document(json.loads(config_path.read_text(encoding='utf-8')),job)
        valid, reason = run_status(destination,job,doc)
        if valid:
            provenance=destination/'article_validation_manifest.json'
            if provenance.is_file():
                recorded=json.loads(provenance.read_text(encoding='utf-8'))
                if recorded.get('engine_sha256') != fingerprints:
                    valid=False
                    reason='numerical engine SHA256 fingerprint changed; do not reuse the old run'
            else:
                # Legacy archives can be analyzed offline, but the runner must not
                # silently attest that their code matches this new release.
                valid=False
                reason='archive has no article_validation_manifest.json (unknown code provenance)'
        if valid:
            print(f'[{j}/{len(jobs)}] SKIP verified: {job.case} / {job.name}', flush=True)
            statuses.append({**job.as_dict(), 'status':'skipped_verified', 'detail':reason})
            continue
        if destination.exists():
            # The engine normally chooses a numbered sibling when a directory exists.
            # Do not accidentally treat that new sibling as the requested run.
            print(f'[{j}/{len(jobs)}] INCOMPLETE OR MISMATCHED: {destination}: {reason}',flush=True)
            statuses.append({**job.as_dict(), 'status':'blocked_existing', 'detail':reason})
            continue
        runtime_dir = output/'_generated_configs'
        runtime_dir.mkdir(parents=True, exist_ok=True)
        runtime_input = runtime_dir/(job.case+'__'+job.name+'.json')
        runtime_input.write_text(json.dumps(doc, ensure_ascii=False, indent=2), encoding='utf-8')
        print(f'[{j}/{len(jobs)}] RUN: {job.case} / {job.name}',flush=True)
        started=time.monotonic()
        try:
            cfg, _view, source = load_settings(runtime_input)
            actual = simulate(cfg, destination)
            if actual.resolve() != destination.resolve():
                raise RuntimeError(f'Unexpected output path {actual} (expected {destination})')
            (actual/'input_config.json').write_text(source,encoding='utf-8')
            valid, reason=run_status(destination,job,doc)
            if not valid:
                raise RuntimeError('Simulation finished but archive failed validation: '+reason)
            manifest={**job.as_dict(), 'status':'completed', 'utc':utc_now(),
                      'elapsed_seconds':time.monotonic()-started,
                      'input_sha256':json_sha256(doc), 'engine_sha256':fingerprints}
            (actual/'article_validation_manifest.json').write_text(
                json.dumps(manifest,indent=2,ensure_ascii=False),encoding='utf-8')
            statuses.append({**job.as_dict(), 'status':'completed', 'detail':reason})
            print(f'    DONE in {manifest["elapsed_seconds"]:.1f} seconds',flush=True)
        except Exception as exc:
            statuses.append({**job.as_dict(), 'status':'failed', 'detail':repr(exc)})
            print(f'    FAILED: {exc}',flush=True)
            traceback.print_exc()
    output.joinpath('validation_batch_manifest.json').write_text(
        json.dumps({'utc':utc_now(),'engine_sha256':fingerprints,'jobs':statuses},indent=2),encoding='utf-8')
    completed=sum(r['status'] in ('completed','skipped_verified') for r in statuses)
    print(f'Verified jobs: {completed}/{len(statuses)}; see validation_batch_manifest.json', flush=True)
    if ANALYZE_AFTER_RUNS and not quick:
        print('Building full-interval comparisons and seed report...',flush=True)
        analyze(output,summary or ROOT/'results/article_validation_summary',expected_t_end=end)
    return statuses


if __name__=='__main__':
    main()
