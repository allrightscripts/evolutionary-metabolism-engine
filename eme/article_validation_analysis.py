"""Archive-only reproduction of the article's convergence and seed diagnostics.

Uses saved cosine coefficients, not new PDE solves. Compares ancestor-root
lineages so trajectories with different numbers of population fields can be
compared on the same four-field (A,B,P,C) representation.
"""
from __future__ import annotations

from collections import defaultdict
import csv
import json
from math import isfinite
from pathlib import Path

import numpy as np

from eme.article_validation_core import (
    CASES, C1_CONTROL, C1_EVOLVED, Job, job_from_path, run_status, utc_now,
)

FIELDS = ('A', 'B', 'P', 'C')
FULL_TRAJECTORY_COLUMNS = (
    'case', 'comparison', 'field', 'n_shared_frames', 'n_frames_a', 'n_frames_b',
    'maximum_L2', 'max_L2_time', 'endpoint_L2', 'max_ref_L2', 'scaled_max_L2',
    'event_times_a', 'event_times_b', 'events_match',
)


def write_csv(path: Path, rows: list[dict], headers: tuple[str, ...]):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=headers,extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k,'') for k in headers})


def lineage_root(name: str, genealogy: dict) -> str:
    seen=set()
    while name in genealogy and genealogy[name].get('parent') is not None:
        if name in seen:
            raise ValueError(f'Cycle in genealogy for {name}')
        seen.add(name)
        name=genealogy[name]['parent']
    return name


def read_csv(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open('r',encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def _timestamp(t: float) -> float:
    # Roundtrip-safe time key: the model schedules events on 12-digit ticks.
    return round(float(t),11)


def load_run(path: Path, *, expected_t_end: float | None=None) -> dict:
    path=Path(path)
    job=job_from_path(path)
    if job is not None:
        valid,reason=run_status(path,job)
        if not valid:
            raise ValueError(f'{path}: {reason}')
    settings=json.loads((path/'run_settings.json').read_text(encoding='utf-8'))
    genealogy=json.loads((path/'evolution/genealogy.json').read_text(encoding='utf-8'))
    dimensions=len(settings['DOMAIN_LENGTHS'])
    volume=float(np.prod(settings['DOMAIN_LENGTHS']))
    events=read_csv(path/'evolution/speciation_events.csv')
    for e in events:
        e['time']=float(e['time'])
        e['root']=lineage_root(e['parent'],genealogy)
    # Later stages override earlier ones at an identical event time.
    states={}
    modes=None
    stage_count=0
    for segment in sorted((path/'segments').glob('segment_*.npz')):
        stage_count+=1
        with np.load(segment,allow_pickle=False) as data:
            these_modes=np.asarray(data['modes'],dtype=int)
            if modes is None:
                modes=these_modes
            elif not np.array_equal(modes,these_modes):
                raise ValueError(f'Segment mode ordering changed: {segment}')
            fields=[str(x) for x in data['fields']]
            times=np.asarray(data['time'],float)
            coeff=np.asarray(data['coeff'],float)
            if coeff.shape!=(len(times),len(fields),len(modes)):
                raise ValueError(f'Inconsistent coefficient shape in {segment}')
            if not np.isfinite(coeff).all():
                raise ValueError(f'Nonfinite coefficients in {segment}')
            for index,t in enumerate(times):
                aggregated={name:np.zeros(len(modes)) for name in FIELDS}
                for name,c in zip(fields,coeff[index]):
                    root=lineage_root(name,genealogy)
                    if root not in aggregated:
                        aggregated[root]=np.zeros(len(modes))
                    aggregated[root]+=c
                states[_timestamp(t)]=aggregated
    if not states or modes is None:
        raise ValueError(f'No trajectory frames in {path}')
    zeroindex=np.where(np.all(modes==0,axis=1))[0]
    if len(zeroindex)!=1:
        raise ValueError('Expected exactly one zero cosine mode')
    if modes.shape[1]!=dimensions:
        raise ValueError('Domain and mode dimensions mismatch')
    last_t=max(states)
    if expected_t_end is not None and abs(last_t-expected_t_end)>1e-8:
        raise ValueError(f'{path}: last time {last_t}, expected {expected_t_end}')
    integrals={field:float(volume*states[last_t].get(field,np.zeros(len(modes)))[zeroindex[0]])
               for field in FIELDS}
    residual_rows=read_csv(path/'diagnostics/conservation.csv')
    if not residual_rows:
        raise ValueError('Missing conservation data')
    max_mass_balance=max(abs(float(row['residual'])) for row in residual_rows)
    return dict(path=path, case=path.parent.name, run=path.name, settings=settings,
                modes=modes, states=states, events=events, genealogy=genealogy,
                volume=volume, masses=integrals, t_end=last_t,
                max_mass_balance=max_mass_balance, n_stages=stage_count,
                n_events=len(events), fields=fields,
                n_duplicate_event_snapshots=sum(1 for e in events if _timestamp(e['time']) in states))


def events_signature(run: dict) -> tuple[tuple[float,str], ...]:
    return tuple((_timestamp(e['time']),e['root']) for e in run['events'])


def compare(a: dict, b: dict, label: str) -> tuple[list[dict],list[dict]]:
    if len(a['modes'][0])!=len(b['modes'][0]) or abs(a['volume']-b['volume'])>1e-10:
        raise ValueError('Incompatible comparison domains')
    a_indices={tuple(mode):i for i,mode in enumerate(a['modes'])}
    b_indices={tuple(mode):i for i,mode in enumerate(b['modes'])}
    union=sorted(set(a_indices)|set(b_indices))
    # Compare over a common superset, zero-extending each spectral field.
    ia=np.array([a_indices.get(key,-1) for key in union],dtype=int)
    ib=np.array([b_indices.get(key,-1) for key in union],dtype=int)
    weights=np.array([a['volume']*2.0**(-sum(int(k>0) for k in mode)) for mode in union])
    times=sorted(set(a['states'])&set(b['states']))
    if not times:
        raise ValueError('No common saved timestamps')
    if abs(times[0]-max(min(a['states']),min(b['states'])))>1e-8 or abs(times[-1]-min(a['t_end'],b['t_end']))>1e-8:
        raise ValueError('Common saved timestamps do not cover the whole interval')
    records=[]
    matched=events_signature(a)==events_signature(b)
    for field in FIELDS:
        errors=[]
        norms=[]
        for t in times:
            ca=a['states'][t].get(field,np.zeros(len(a_indices)))
            cb=b['states'][t].get(field,np.zeros(len(b_indices)))
            diff=np.zeros(len(union))
            ref=np.zeros(len(union))
            diff[ia>=0]+=ca[ia[ia>=0]]
            diff[ib>=0]-=cb[ib[ib>=0]]
            ref[ib>=0]=cb[ib[ib>=0]]
            errors.append(float(np.sqrt(np.dot(weights,diff*diff))))
            norms.append(float(np.sqrt(np.dot(weights,ref*ref))))
        idx=int(np.argmax(errors))
        nmax=max(norms)
        records.append(dict(case=a['case'],comparison=label,field=field,
                            n_shared_frames=len(times),n_frames_a=len(a['states']),n_frames_b=len(b['states']),
                            maximum_L2=errors[idx],max_L2_time=times[idx],endpoint_L2=errors[-1],
                            max_ref_L2=nmax,scaled_max_L2=errors[idx]/nmax if nmax>0 else '',
                            event_times_a=';'.join(str(t) for t,_ in events_signature(a)),
                            event_times_b=';'.join(str(t) for t,_ in events_signature(b)),
                            events_match=matched))
    event_record={'case':a['case'],'comparison':label,'events_match':matched,
                  'events_a':len(a['events']),'events_b':len(b['events']),
                  'event_times_a':';'.join(str(t) for t,_ in events_signature(a)),
                  'event_times_b':';'.join(str(t) for t,_ in events_signature(b))}
    return records,[event_record]


def _make_ensemble(records: dict[tuple,dict]) -> list[dict]:
    ctrl=records.get((C1_CONTROL,16,2718,0.08))
    baseline_events=events_signature(ctrl) if ctrl else tuple()
    evolved=[(key,run) for key,run in records.items()
             if key[0]==C1_EVOLVED and key[1]==16 and abs(key[3]-0.08)<1e-10]
    rows=[]
    for key,run in sorted(evolved,key=lambda pair:pair[0][2]):
        sig=events_signature(run)
        # Difference against the fixed-trait baseline by (time, root lineage).
        remaining=list(baseline_events)
        novel=[]
        for item in sig:
            if item in remaining:
                remaining.remove(item)
            else:
                novel.append(item)
        first_p=next((t for t,root in sig if root=='P'),'')
        first_c=next((t for t,root in sig if root=='C'),'')
        rows.append(dict(seed=key[2],n_events=len(sig),extra_events=max(0,len(sig)-len(baseline_events)) if ctrl else '',
                         extra_event_times=';'.join(str(t) for t,_ in novel) if len(sig)>len(baseline_events) else '',
                         changed_event_times=';'.join(str(t) for t,_ in novel) if len(sig)<=len(baseline_events) else '',
                         first_P_event=first_p,first_C_event=first_c,
                         P_mass_at_100=run['masses']['P'],C_mass_at_100=run['masses']['C'],
                         max_mass_balance=run['max_mass_balance'],
                         baseline_events_match=not remaining and not novel,
                         note='' if ctrl else 'Fixed-trait control K16 unavailable; event extra counts unknown'))
    return rows


def _save_seed_figures(seed_rows: list[dict], ctrl:dict|None, out:Path):
    if not seed_rows:
        return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    seeds=[int(row['seed']) for row in seed_rows]
    for lineage in ('P','C'):
        masses=[float(row[f'{lineage}_mass_at_100']) for row in seed_rows]
        fig,ax=plt.subplots(figsize=(6.6,3.8))
        ax.scatter(seeds,masses,s=38,label='Stochastic evolution')
        if ctrl is not None:
            ax.axhline(ctrl['masses'][lineage],ls='--',label='Fixed-trait control (K=16)')
        ax.set(xlabel='Random seed',ylabel=f'Lineage biomass M_{lineage}(100)',
               title=f'C1 stochastic runs: {lineage} lineage')
        ax.legend()
        fig.tight_layout()
        fig.savefig(out/f'C1_seed_{lineage}_mass.png',dpi=170)
        plt.close(fig)


def _write_report(out:Path, inventory:list[dict], comparisons:list[dict], seeds:list[dict], warnings:list[str], t_end:float):
    lines=['# Article numerical validation report','',
           'Generated from stored Galerkin trajectory archives. **No PDE was integrated during this analysis.**','',
           f'Interval: `0 <= t <= {t_end:g}`. The source files and analysis code are needed for reproducibility.','',
           '## Coverage and completeness','',
           f'- Completed and readable runs: **{len(inventory)}**.',
           f'- Full-trajectory field comparison rows: **{len(comparisons)}**.',
           f'- Completed C1 stochastic seeds (K=16, max step 0.08): **{len(seeds)}**.',
           '', '## Interpretation','',
           '- `maximum_L2` is the maximum, over *shared saved times*, of the analytic cosine-basis L2 distance between **aggregated ancestral lineages**. This is a difference between numerical resolutions, not an exact-solution error bound.',
           '- `endpoint_L2` is the final-time difference only. `scaled_max_L2` normalizes by the maximum L2 norm of the reference field.',
           '- In a split instant, post-event states are used exactly once; the total population field is summed over all extant descendants.',
           '- Incomplete runs and absent K24 comparisons are not silently counted as successful.',
           '- Seed results are a descriptive pilot ensemble, not a statistical proof of a speciation frequency or beneficial adaptation.',
           '', '## Key numerical summary','',
           '| Case | Compared | Max L2(P) | Max L2(C) | Events agree? |',
           '|---|---|---:|---:|---|']
    grouped=defaultdict(dict)
    for row in comparisons:
        grouped[(row['case'],row['comparison'])][row['field']]=row
    for (case,comparison),fields in grouped.items():
        p=fields.get('P',{});c=fields.get('C',{})
        lines.append(f'| {case} | {comparison} | {float(p.get("maximum_L2",0)):.3g} | {float(c.get("maximum_L2",0)):.3g} | {p.get("events_match", "?")} |')
    if seeds:
        c=np.array([float(r['C_mass_at_100']) for r in seeds]);p=np.array([float(r['P_mass_at_100']) for r in seeds])
        counted=[r for r in seeds if r['extra_events'] != '']
        lines+=['','## C1 stochastic ensemble','',
                f'- P final biomass median: {np.median(p):.6g}; range [{p.min():.6g}, {p.max():.6g}].',
                f'- C final biomass median: {np.median(c):.6g}; range [{c.min():.6g}, {c.max():.6g}].']
        if counted:
            extra=sum(int(r['extra_events'])>0 for r in counted)
            lines.append(f'- Additional speciation events relative to the fixed-trait control: **{extra}/{len(counted)}** completed seeds.')
    lines+=['','## Warnings / missing evidence','']
    lines+=['- '+item for item in warnings] if warnings else ['- No missing checks among requested and discovered comparisons.']
    lines+=['','## Files','',
            '- `all_completed_runs.csv`: numerical run inventory and final lineage masses.',
            '- `full_trajectory_error.csv`: maximum discrepancies across all shared times.',
            '- `full_interval_comparison.csv`: final-time discrepancies.',
            '- `event_stability.csv`: consistency of recorded speciation events.',
            '- `seed_ensemble_C1.csv`: seed-level outcome data.',
            '- `run_inventory.csv`: readable/incomplete run directory status.',
            '- `C1_seed_P_mass.png`, `C1_seed_C_mass.png`: descriptive seed scatterplots.',
            '']
    (out/'ARTICLE_VALIDATION_REPORT.md').write_text('\n'.join(lines),encoding='utf-8')



def _write_latex_section(out:Path, comparisons:list[dict], seeds:list[dict], completed:list[dict]):
    """Small, reviewable manuscript excerpt. Never overwrites the manuscript."""
    def latex_numeric(value):
        formatted=f'{value:.3g}'
        if 'e' in formatted:
            mantissa, exponent=formatted.split('e')
            return mantissa+r'\times10^{'+str(int(exponent))+'}'
        return formatted
    names={
        'EXPERIMENT_1_TWO_ELLIPSES_SPLIT_FALSE': 'Two ellipses, fixed traits',
        'EXPERIMENT_1_TWO_ELLIPSES_SPLIT_TRUE': 'Two ellipses, evolving traits',
        'EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_FALSE': 'C1, fixed traits',
        'EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_TRUE': 'C1, evolving traits',
    }
    keyed={(r['case'],r['comparison'],r['field']):float(r['maximum_L2']) for r in comparisons}
    lines=[r'% AUTO-GENERATED FROM THE STORED VALIDATION ARCHIVES. REVIEW BEFORE PUBLICATION.',
           r'% This file is an excerpt; insert it manually or via \input{...}.',
           r'\subsection{Full-interval numerical checks}',
           r'We compared the full reconstructed Galerkin trajectories for $0\le t\le100$ after aggregating all descendants within their ancestral $P$ and $C$ lineages. The values below are the maximum absolute $L^2(\Omega)$ differences over shared saved timestamps, and therefore quantify inter-resolution discrepancies rather than rigorous error bounds.',
           r'\begin{table}[htbp]',r'\centering',r'\small',
           r'\begin{tabular}{lrr}',r'\hline',
           r'Case ($K=16$ vs $K=20$) & $\max_t\|\Delta P\|_2$ & $\max_t\|\Delta C\|_2$ \\',
           r'\hline']
    pair='spectral K16 vs K20'
    for case in CASES:
        p=keyed.get((case,pair,'P'))
        c=keyed.get((case,pair,'C'))
        if p is not None and c is not None:
            lines.append(f'{names[case]} & ${latex_numeric(p)}$ & ${latex_numeric(c)}$ '+r'\\')
    lines += [r'\hline',r'\end{tabular}',
              r'\caption{Maximum full-interval differences between spatial truncations $K=16$ and $K=20$.}',
              r'\label{tab:auto_full_interval}',r'\end{table}']
    if seeds:
        ps=np.array([float(s['P_mass_at_100']) for s in seeds])
        cs=np.array([float(s['C_mass_at_100']) for s in seeds])
        evaluated=[s for s in seeds if s['extra_events']!='']
        extra=sum(int(s['extra_events'])>0 for s in evaluated)
        lines += [r'\paragraph{Pilot stochastic ensemble.}',
                  f'For {len(seeds)} completed stochastic C1 seeds, the median lineage biomasses at $t=100$ were '
                  f'$M_P={np.median(ps):.3g}$ and $M_C={np.median(cs):.3g}$. '
                  f'The observed ranges were $[{ps.min():.3g},{ps.max():.3g}]$ for $P$ '
                  f'and $[{cs.min():.3g},{cs.max():.3g}]$ for $C$. '
                  + (f'Additional separation events relative to the fixed-trait control occurred in {extra} of {len(evaluated)} completed seeds. ' if evaluated else '')
                  + 'This small ensemble is descriptive and is not an estimate of a general event probability.']
    completed_c1_k24=any(row['case']==C1_CONTROL and row['K']==24 for row in completed)
    if not completed_c1_k24:
        lines += [r'\noindent\emph{Qualification.} The $K=24$ fixed-trait C1 control was not available in the analyzed run set and is not counted as a completed verification.']
    lines += [r'Event stability and step-size comparisons are tabulated separately in the accompanying machine-readable files.', '']
    (out/'article_validation_section.tex').write_text('\n'.join(lines),encoding='utf-8')


def analyze_validation_tree(input_dir:Path,output_dir:Path,expected_t_end:float=100.0):
    input_dir=Path(input_dir)
    output_dir=Path(output_dir)
    output_dir.mkdir(parents=True,exist_ok=True)
    if not input_dir.is_dir():
        raise FileNotFoundError(f'Validation results directory does not exist: {input_dir}')
    runs={}
    warnings=[]
    inventory=[]
    inventory_rows=[]
    for case in CASES:
        folder=input_dir/case
        if not folder.is_dir():
            warnings.append(f'No runs for {case}')
            continue
        for path in sorted(folder.glob('K*_seed*_h*_t*')):
            if not path.is_dir():
                continue
            job=job_from_path(path)
            if job is None:
                warnings.append(f'Unrecognized run name: {path}')
                continue
            key=(case,job.k,job.seed,job.max_step)
            try:
                run=load_run(path,expected_t_end=expected_t_end)
            except Exception as e:
                inventory_rows.append({**job.as_dict(),'status':'incomplete','detail':str(e)})
                warnings.append(f'Incomplete: {path}: {e}')
                continue
            if key in runs:
                warnings.append(f'Duplicate key: {key}; file {path} ignored')
                continue
            runs[key]=run
            inventory.append(dict(case=case,run=job.name,K=job.k,seed=job.seed,max_step=job.max_step,
                                  t_end=run['t_end'],n_frames=len(run['states']),n_events=len(run['events']),
                                  event_times=';'.join(str(e['time']) for e in run['events']),
                                  max_mass_balance=run['max_mass_balance'],
                                  P_mass=run['masses']['P'],C_mass=run['masses']['C'],
                                  num_fields=len(run['fields'])))
            inventory_rows.append({**job.as_dict(),'status':'completed','detail':'Full interval present'})
    if not runs:
        raise ValueError('No completed validation runs found. Start RUN_ARTICLE_VALIDATION.py or set INPUT_RESULTS_DIR.')
    # One paired difference per case/method; missing comparisons are recorded.
    comps=[]
    endpoints=[]
    events=[]
    pairs=[((16,2718,0.08),(20,2718,0.08),'spectral K16 vs K20'),
           ((20,2718,0.08),(24,2718,0.08),'spectral K20 vs K24'),
           ((16,2718,0.08),(16,2718,0.04),'temporal max_step 0.08 vs 0.04')]
    for case in CASES:
        for (k1,s1,h1),(k2,s2,h2),label in pairs:
            a=runs.get((case,k1,s1,h1));b=runs.get((case,k2,s2,h2))
            if a is None or b is None:
                warnings.append(f'Missing comparison: {case}: {label}')
                continue
            rows,ev=compare(a,b,label)
            comps+=rows
            events+=ev
            for row in rows:
                # Ratio at t_end relative to the norm of the reference endpoint, not maximum over time.
                ref=b['states'][b['t_end']].get(row['field'],np.zeros(len(b['modes'])))
                weights=b['volume']*0.5**np.count_nonzero(b['modes'],axis=1)
                endpoint_ref=float(np.sqrt(np.dot(weights,ref*ref)))
                endpoints.append(dict(case=case,kind='spectral' if label.startswith('spectral') else 'temporal',
                                      against=label,field=row['field'],abs_L2=row['endpoint_L2'],
                                      relative_L2=row['endpoint_L2']/endpoint_ref if endpoint_ref>0 else ''))
            if len(a['states'])!=rows[0]['n_shared_frames'] or len(b['states'])!=rows[0]['n_shared_frames']:
                warnings.append(f'Only {rows[0]["n_shared_frames"]} shared frames for {case}: {label}; full frames {len(a["states"])}/{len(b["states"])}')
            if not ev[0]['events_match']:
                warnings.append(f'Event times or ancestral event types differ: {case} / {label}')
    seeds=_make_ensemble(runs)
    ctrl=runs.get((C1_CONTROL,16,2718,0.08))
    _save_seed_figures(seeds,ctrl,output_dir)
    write_csv(output_dir/'all_completed_runs.csv',inventory,('case','run','K','seed','max_step','t_end','n_frames','n_events','event_times','max_mass_balance','P_mass','C_mass','num_fields'))
    write_csv(output_dir/'full_trajectory_error.csv',comps,FULL_TRAJECTORY_COLUMNS)
    write_csv(output_dir/'full_interval_comparison.csv',endpoints,('case','kind','against','field','abs_L2','relative_L2'))
    write_csv(output_dir/'event_stability.csv',events,('case','comparison','events_match','events_a','events_b','event_times_a','event_times_b'))
    write_csv(output_dir/'seed_ensemble_C1.csv',seeds,('seed','n_events','extra_events','extra_event_times','changed_event_times','first_P_event','first_C_event','P_mass_at_100','C_mass_at_100','max_mass_balance','baseline_events_match','note'))
    write_csv(output_dir/'run_inventory.csv',inventory_rows,('case','K','seed','max_step','t_end','name','status','detail'))
    _write_report(output_dir,inventory,comps,seeds,warnings,expected_t_end)
    _write_latex_section(output_dir,comps,seeds,inventory)
    (output_dir/'analysis_metadata.json').write_text(json.dumps({
        'created_utc':utc_now(),'input_folder':str(input_dir.resolve()),
        'expected_t_end':expected_t_end,'completed_runs':len(runs),
        'comparison_rows':len(comps),'seeds':len(seeds),'warnings':warnings,
        'method':'cosine Galerkin L2 weights volume / 2^nonzero_modes; aggregate genealogy root; post-event snapshots'
    },indent=2,ensure_ascii=False),encoding='utf-8')
    print(f'Validated archives: {len(runs)}. Comparison rows: {len(comps)}. Seeds: {len(seeds)}.',flush=True)
    print(f'Output: {output_dir}',flush=True)
    if warnings:
        print(f'Warnings: {len(warnings)}; see ARTICLE_VALIDATION_REPORT.md',flush=True)
    return {'inventory':inventory,'comparisons':comps,'seeds':seeds,'warnings':warnings}
