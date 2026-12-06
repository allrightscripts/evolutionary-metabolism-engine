"""Evolutionary Metabolism Engine: archival population dynamics explanation.

Reads archived reaction fluxes and genealogy, creates a scientific DOCX / Markdown
report with plots, tables and source file provenance. Does not solve the PDE.

Set INPUT_RUN_DIR to an individual results folder (SINGLE mode), or use PAIRS mode. Run in an IDE.
Requires: numpy, pandas, matplotlib, python-docx.
"""
from __future__ import annotations

from pathlib import Path

# -------------------------- USER SETTINGS --------------------------
# SINGLE: analyse exactly one result directory; PAIRS: compare TRUE/FALSE runs
REPORT_MODE = "SINGLE"

# Point to the directory CREATED by RUN_FROM_JSON.py, containing
# evolution/, metabolism/, diagnostics/, etc. Absolute paths also work.
INPUT_RUN_DIR = Path(__file__).resolve().parent / "results" / "default"
# None means create a population_report/ folder inside INPUT_RUN_DIR.
SINGLE_OUTPUT_DIR = None

# Legacy comparison mode: change REPORT_MODE to "PAIRS" to use these.
INPUT_ARCHIVE = Path(__file__).resolve().parent / "paper_final.zip"
OUTPUT_DIR = Path(__file__).resolve().parent / "population_dynamics_report"
EXPERIMENT_PREFIXES = [
    "EXPERIMENT_1_TWO_ELLIPSES_SPLIT",
    "EXPERIMENT_2_C1_LONG_TERM_EVOLUTION",
]

REPORT_TITLE = "Population dynamics: reaction-flux diagnostics"
SELECTED_TIMES = [1.0, 25.0, 50.0, 70.0, 100.0]
EXPORT_DOCX = True
EXPORT_MARKDOWN = True
EXPORT_FIGURES = True
# ------------------------------------------------------------------

import io
import json
import zipfile
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    from docx import Document
    from docx.shared import Inches, Pt, RGBColor
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    DOCX_AVAILABLE = True
except ImportError:
    DOCX_AVAILABLE = False


class Archive:
    def __init__(self, source: Path):
        self.source = source
        self.zip = zipfile.ZipFile(source) if source.is_file() else None
        self.prefix = None
        if self.zip is not None:
            experiments = [x for x in self.zip.namelist()
                           if x.endswith('/evolution/genealogy.json')]
            if not experiments:
                raise ValueError("Archive has no genealogy.json entries")
            self.prefix = experiments[0].split('/')[0] + '/'

    def get(self, experiment, relative):
        if self.zip:
            return self.zip.read(f"{self.prefix}{experiment}/{relative}")
        return (self.source / experiment / relative).read_bytes()

    def table(self, experiment, relative):
        return pd.read_csv(io.BytesIO(self.get(experiment, relative)))

    def json(self, experiment, relative):
        return json.loads(self.get(experiment, relative))

    def close(self):
        if self.zip is not None:
            self.zip.close()


class SingleRunArchive:
    """Adapter for a directory containing one model run (not a collection)."""

    REQUIRED = (
        "evolution/genealogy.json",
        "evolution/population_mass.csv",
        "evolution/trait_history.csv",
        "metabolism/reactions.csv",
        "metabolism/chemical_fluxes.csv",
        "diagnostics/conservation.csv",
    )

    def __init__(self, directory: Path):
        self.source = Path(directory).expanduser().resolve()
        missing = [p for p in self.REQUIRED if not (self.source / p).is_file()]
        if missing:
            raise FileNotFoundError(
                f"INPUT_RUN_DIR is not a complete model-result directory: {self.source}\n"
                f"Missing: {', '.join(missing)}\n"
                "Select the folder with evolution/, metabolism/ and diagnostics/."
            )

    def get(self, experiment, relative):
        return (self.source / relative).read_bytes()

    def table(self, experiment, relative):
        return pd.read_csv(io.BytesIO(self.get(experiment, relative)))

    def json(self, experiment, relative):
        return json.loads(self.get(experiment, relative))

    def close(self):
        pass


def root_of(population, genealogy):
    traversed = set()
    x = population
    while genealogy[x].get('parent') is not None:
        if x in traversed:
            raise ValueError(f"Genealogy cycle: {x}")
        traversed.add(x)
        x = genealogy[x]['parent']
    return x


def read_run(archive, name):
    genealogy = archive.json(name, 'evolution/genealogy.json')
    roots = {p: root_of(p, genealogy) for p in genealogy}
    reactions = archive.table(name, 'metabolism/reactions.csv')
    records = [archive.table(name, 'metabolism/chemical_fluxes.csv')]
    try:
        records.append(archive.table(name, 'metabolism/trophic_fluxes.csv'))
    except (KeyError, FileNotFoundError):
        pass
    flux = pd.concat(records, ignore_index=True)
    reactions = reactions[['stage', 'epoch', 'reaction', 'group', 'stoichiometry']]
    flow = flux.merge(reactions, on=['stage', 'epoch', 'reaction'], how='left', validate='many_to_one')
    if flow.stoichiometry.isna().any():
        bad = flow[flow.stoichiometry.isna()][['time', 'stage', 'reaction']].head()
        raise ValueError(f"Unmatched reactions for {name}:\n{bad}")
    result = []
    for row in flow.itertuples(index=False):
        for field, s in json.loads(row.stoichiometry).items():
            if field not in roots or s == 0:
                continue
            if row.group == 'chemical':
                category = 'resource_gain' if s > 0 else 'resource_loss'
            elif row.group == 'trophic':
                category = 'trophic_gain' if s > 0 else 'predation_loss'
            elif row.group == 'external':
                category = 'external_gain' if s > 0 else 'natural_loss'
            else:
                category = 'other_gain' if s > 0 else 'other_loss'
            result.append((row.time, int(row.stage), int(row.epoch), roots[field],
                           category, float(s*row.flux)))
    if not result:
        raise ValueError(f"No population reaction terms in {name}")
    parts = pd.DataFrame(result, columns=['time','stage','epoch','lineage','contribution','rate'])
    budget = parts.pivot_table(index=['time','stage','epoch','lineage'],
                               columns='contribution', values='rate', aggfunc='sum', fill_value=0.0).reset_index()
    budget.columns.name = None
    categories = ['resource_gain','resource_loss','trophic_gain','predation_loss',
                  'external_gain','natural_loss','other_gain','other_loss']
    for c in categories:
        if c not in budget.columns:
            budget[c] = 0.0
    budget['dM_dt'] = budget[categories].sum(axis=1)

    masses = archive.table(name, 'evolution/population_mass.csv')
    masses['lineage'] = masses['id'].map(roots)
    if masses.lineage.isna().any():
        raise ValueError('Mass data contains IDs missing from genealogy')
    mass = masses.groupby(['time','stage','lineage'],as_index=False).mass.sum()
    budget = budget.merge(mass, on=['time','stage','lineage'], how='left', validate='one_to_one')
    if budget.mass.isna().any():
        raise ValueError(f"Missing aligned mass samples for {name}")
    budget['specific_growth'] = np.where(budget.mass > 1e-14, budget.dM_dt / budget.mass, np.nan)
    budget['experiment'] = name
    mass['experiment'] = name
    try:
        events = archive.table(name, 'evolution/speciation_events.csv')
    except (KeyError, FileNotFoundError):
        events = pd.DataFrame(columns=['time','parent','children'])
    diagnostics = archive.table(name, 'diagnostics/conservation.csv')
    try:
        traits = archive.table(name, 'evolution/trait_history.csv')
    except (KeyError, FileNotFoundError):
        traits = pd.DataFrame(columns=['id','time','stage','epoch','k','rho','eta','affinity'])
    try:
        projection = archive.json(name, 'initial_conditions/projection_report.json')
    except (KeyError, FileNotFoundError):
        projection = {'fields': {}}
    return {'budget':budget, 'mass':mass, 'events':events,
            'diagnostics':diagnostics, 'traits':traits, 'projection':projection,
            'name':name, 'genealogy':genealogy}


def display_series(df, x='time'):
    # An event generates distinct, valid stages at the same physical time.
    # For display only, select the state after the event; raw CSV retains both.
    return df.sort_values(['time','stage']).drop_duplicates(x,keep='last').sort_values(x)


def plot_pair(controls, prefix, root, field, output):
    fig, ax = plt.subplots(figsize=(8.4,3.7), dpi=130)
    for label in ('FALSE','TRUE'):
        run=controls[prefix+'_'+label]
        d=run['mass'] if field=='mass' else run['budget']
        q=display_series(d[d.lineage==root])
        if len(q):
            ax.plot(q.time, q[field], lw=1.8, label=('Evolution OFF' if label=='FALSE' else 'Evolution ON'))
    if field != 'mass':
        ax.axhline(0,c='0.45',lw=0.8,ls='--')
    ax.set(xlabel='Time [model units]',
           ylabel='Total lineage biomass' if field=='mass' else 'Specific growth rate [1/time]',
           title=f"{prefix.replace('_',' ')} — {root} lineage")
    ax.grid(alpha=.22)
    ax.legend(frameon=False,loc='best')
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def dominant_cause(row):
    gains = {
        'chemical resource assimilation': max(float(row.resource_gain),0),
        'trophic assimilation': max(float(row.trophic_gain),0),
        'other inputs': max(float(row.external_gain)+float(row.other_gain),0),
    }
    losses = {
        'natural biomass losses': abs(min(float(row.natural_loss),0)),
        'predation': abs(min(float(row.predation_loss),0)),
        'other costs': abs(min(float(row.resource_loss)+float(row.other_loss),0)),
    }
    gain_kind=max(gains,key=gains.get)
    loss_kind=max(losses,key=losses.get)
    direction='decreasing' if row.dM_dt < -1e-9 else ('increasing' if row.dM_dt > 1e-9 else 'approximately stationary')
    return (f"The {row.lineage} lineage is {direction} at t={row.time:g}: "
            f"total source flux {sum(gains.values()):.5g}, total sink flux {sum(losses.values()):.5g}; "
            f"largest source: {gain_kind} ({gains[gain_kind]:.5g}), "
            f"largest sink: {loss_kind} ({losses[loss_kind]:.5g}).")


def calculate_content(runs, prefixes):
    sections=[]
    allbud=[]
    for prefix in prefixes:
        pair=[]
        for flag in ['FALSE','TRUE']:
            run=runs[prefix+'_'+flag]
            budget=run['budget']; allbud.append(budget)
            lineages=sorted(budget.lineage.unique())
            final=[]
            examples=[]
            tmax=float(budget.time.max())
            for root in lineages:
                b=display_series(budget[budget.lineage==root])
                if len(b):
                    last=b.iloc[-1]
                    final.append({'lineage':root, 'time':last.time, 'mass':last.mass,
                                  'dM_dt':last.dM_dt, 'specific_growth':last.specific_growth,
                                  'chemical':last.resource_gain, 'trophic':last.trophic_gain,
                                  'predation':last.predation_loss,'natural':last.natural_loss})
                    for ts in SELECTED_TIMES:
                        matched=b[np.isclose(b.time, ts, atol=1e-8)]
                        if len(matched):
                            examples.append(dominant_cause(matched.iloc[-1]))
            cons=run['diagnostics']
            initial=run['projection']['fields'].get('P',{})
            err=initial.get('control',{})
            ev=run['events']
            pair.append({'flag':flag,'final':final,'examples':examples,'event_times':ev.time.tolist(),
                         'events':ev, 'mass_residual':float(cons.residual.abs().max()),
                         'initial_rel_l2':err.get('relative_l2'),
                         'initial_max_abs':err.get('max_abs_error'),
                         't_end':tmax,'run':run})
        sections.append({'prefix':prefix,'pair':pair})
    return sections, pd.concat(allbud, ignore_index=True)


def fmt(x):
    if x is None or (isinstance(x, (float,np.floating)) and not np.isfinite(x)):
        return 'n/a'
    return f"{x:.6g}"


def build_markdown(sections, figure_paths):
    lines=[f"# {REPORT_TITLE}", "", "**Source:** saved numerical results in `paper_final.zip`; no new PDE integration.",
           "", "## Interpretation and limitations", "",
           "Biomass changes are explained using archived stoichiometric coefficients and integrated reaction fluxes. "
           "A negative instantaneous derivative is a local-in-time observation, not proof of extinction. "
           "The stochastic trait update has no explicit fitness selection and must not be described as adaptive optimization.",
           "", "For lineage L, dM_L/dt = sum(reaction stoichiometry × integrated reaction flux), "
           "and r_L=(dM_L/dt)/M_L when M_L>0. Splitting preserves the mass sum across descendants. "
           "The archive uses Neumann boundaries, so integrated diffusion has zero net contribution.", ""]
    for section in sections:
        prefix=section['prefix']
        lines += [f"## {prefix}", ""]
        for p in section['pair']:
            lines += [f"### Trait evolution {p['flag']}", "",
                      f"- End time: {fmt(p['t_end'])}",
                      f"- Speciation events: {', '.join(map(fmt,p['event_times'])) if p['event_times'] else 'none'}",
                      f"- Max absolute material-balance residual: {p['mass_residual']:.3e}",
                      f"- Initial P projection relative L2 error (control grid): {fmt(p['initial_rel_l2'])}",
                      "", "| Lineage | Final mass | dM/dt | d ln M/dt | Resource gain | Trophic gain | Predation loss | Natural loss |",
                      "|---|---:|---:|---:|---:|---:|---:|---:|"]
            for r in p['final']:
                lines.append('| '+ ' | '.join([r['lineage']]+[fmt(r[k]) for k in ['mass','dM_dt','specific_growth','chemical','trophic','predation','natural']]) +' |')
            lines += ["", "**Selected explanations calculated directly from reaction fluxes:**", ""]
            for e in p['examples']:
                if 't=70' in e or 't=100' in e or p['t_end']<70:
                    lines.append('- '+e)
            lines.append('')
        for root in sorted(set(r['lineage'] for p in section['pair'] for r in p['final'])):
            for field in ['mass','specific_growth']:
                k=(prefix,root,field)
                if k in figure_paths:
                    lines.append(f"![{root} {field}]({figure_paths[k].name})")
                    lines.append('')
    lines += ["## Numerical convergence (scope limitation)", "",
              "This post-processing checks material balances and projected initial data. "
              "It does **not** re-run any K-refinement or time-step refinement. "
              "Earlier tests on runs ending at t=8 and t=50 compared K=12,16,20,24 and maximum solver steps 0.08/0.04. "
              "Those tests cannot be transferred automatically to the current t=100 runs. "
              "For publication verify at least K=16,20,24 and a smaller maximum step through t=100, "
              "holding the stochastic seed and event thresholds fixed; compare event histories and field differences.",
              "", "## Traceability", "",
              "Source tables per experiment: `metabolism/reactions.csv`, `metabolism/chemical_fluxes.csv`, "
              "`metabolism/trophic_fluxes.csv`, `evolution/genealogy.json`, `evolution/population_mass.csv`, "
              "`evolution/trait_history.csv`, `evolution/speciation_events.csv`, "
              "`diagnostics/conservation.csv`, `initial_conditions/projection_report.json`. "
              "Full intermediate tables are exported as CSV next to this report.", ""]
    return '\n'.join(lines)


def set_cell(cell, text):
    cell.text=str(text)
    for p in cell.paragraphs:
        for run in p.runs: run.font.size=Pt(8)


def make_docx(sections, figs, outfile):
    if not DOCX_AVAILABLE:
        print('python-docx is not available; Markdown/CSV still exported')
        return
    doc=Document()
    sec=doc.sections[0]
    sec.top_margin=Inches(.8); sec.bottom_margin=Inches(.72)
    sec.left_margin=Inches(.76); sec.right_margin=Inches(.76)
    styles=doc.styles
    styles['Normal'].font.name='Aptos'; styles['Normal'].font.size=Pt(9)
    styles['Normal'].paragraph_format.space_after=Pt(5)
    for name,size in [('Title',20),('Heading 1',14),('Heading 2',11)]:
        styles[name].font.name='Aptos'; styles[name].font.size=Pt(size)
        styles[name].font.color.rgb=RGBColor(37,59,83)
    doc.add_heading(REPORT_TITLE,0)
    doc.add_paragraph('Reproducible post-processing of four archived experiments | no re-integration of PDE',style='Subtitle')
    doc.add_heading('Interpretation',1)
    doc.add_paragraph('This report attributes observed changes in population lineage biomass to archived '
                      'chemical assimilation, trophic gains, predation losses and first-order biomass losses. '
                      'It does not infer natural selection or a monotonic trend in fitness.')
    doc.add_paragraph('For a lineage L, dM_L/dt = sum_j S_(L,j) F_j(t), where F_j is the '
                      'spatially integrated rate of reaction j. The lineage-specific rate is '
                      'r_L = (dM_L/dt) / M_L for M_L > 0. The combined descendant biomass '
                      'is continuous at a mass-preserving split (up to numerical error).')
    for section in sections:
        prefix=section['prefix']
        doc.add_heading(prefix.replace('_',' '),1)
        doc.add_paragraph('Comparison of the paired calculations at identical model input except the specified '
                          'evolutionary setting. The archive itself is authoritative for actual settings.')
        for p in section['pair']:
            doc.add_heading('Trait evolution '+ ('OFF' if p['flag']=='FALSE' else 'ON'),2)
            doc.add_paragraph(f"End time = {fmt(p['t_end'])}; speciation times = "
                              f"{', '.join(map(fmt,p['event_times'])) if p['event_times'] else 'none'}; "
                              f"max mass balance residual = {p['mass_residual']:.3e}; "
                              f"initial P projection relative L2 error = {fmt(p['initial_rel_l2'])}.")
            rows=p['final']
            t=doc.add_table(rows=1, cols=6); t.style='Light Shading Accent 1'
            hdr=['Lineage','Biomass','dM/dt','Chemical gain','Trophic gain','All losses']
            for i,v in enumerate(hdr): set_cell(t.rows[0].cells[i],v)
            for r in rows:
                cells=t.add_row().cells
                vals=[r['lineage'],fmt(r['mass']),fmt(r['dM_dt']),fmt(r['chemical']),
                      fmt(r['trophic']),fmt(r['natural']+r['predation'])]
                for i,v in enumerate(vals): set_cell(cells[i],v)
            selected=[e for e in p['examples'] if 't=70' in e or 't=100' in e]
            for e in selected[:4]:
                doc.add_paragraph(e,style=None)
        for root in sorted(set(r['lineage'] for p in section['pair'] for r in p['final'])):
            for field in ['mass','specific_growth']:
                k=(prefix,root,field)
                if k in figs:
                    doc.add_picture(str(figs[k]),width=Inches(6.45))
                    doc.paragraphs[-1].alignment=WD_ALIGN_PARAGRAPH.CENTER
    doc.add_heading('Numerical convergence: what is and is not established',1)
    doc.add_paragraph('This postprocessor verifies consistency of archived stoichiometric flux budgets '
                      'and material-balance residuals; it does not prove trajectory convergence. '
                      'Existing refinement tests reached t=8 and t=50, compared K=12,16,20,24 '
                      'and maximum steps 0.08/0.04. The archived t=100 experiments require '
                      'independent K- and step-refinement at the full duration. '
                      'Event times, event counts, lineage masses and reconstructed fields should be compared '
                      'with a fixed random seed and unchanged splitting thresholds.')
    doc.add_heading('Data provenance',1)
    doc.add_paragraph('Source: paper_final.zip. Inputs read for each experiment: metabolism/reactions.csv, '
                      'chemical_fluxes.csv, trophic_fluxes.csv; evolution/genealogy.json, '
                      'population_mass.csv, trait_history.csv, speciation_events.csv; '
                      'diagnostics/conservation.csv; initial_conditions/projection_report.json. '
                      'No curves, events, or parameters were inferred from the PNG images.')
    doc.add_paragraph('Methodological limitation: model trait changes are imposed stochastic perturbations. '
                      'Biomass decline may be attributed to observed flux imbalance; it is not sufficient '
                      'evidence to label mutation trajectories as maladaptive without a fitness definition.')
    doc.save(outfile)



def _serialize_json(obj):
    """Recursively convert pandas/numpy scalars; enforce valid JSON."""
    if isinstance(obj, dict):
        return {str(k): _serialize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_serialize_json(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _serialize_json(obj.tolist())
    if isinstance(obj, (np.floating, float)):
        return float(obj) if np.isfinite(obj) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def select_diagnostic_rows(budget):
    """Choose important physical times, taking post-event stage when coincident."""
    b = display_series(budget).reset_index(drop=True)
    if b.empty:
        return b
    t0, t1 = float(b.time.min()), float(b.time.max())
    targets = [t0, t1, t0 + .25*(t1-t0), t0 + .5*(t1-t0),
               t0 + .75*(t1-t0)]
    targets.extend(t for t in SELECTED_TIMES if t0 <= t <= t1)
    indices = sorted({int((b.time - t).abs().idxmin()) for t in targets})
    return b.iloc[indices].copy()


def plot_single(data, root, key, output):
    d = data['mass'] if key == 'mass' else data['budget']
    q = display_series(d[d.lineage == root])
    if q.empty:
        return False
    ylabel = {'mass':'Lineage biomass [a.u.]',
              'specific_growth':'Specific biomass growth [1/time]',
              'dM_dt':'dM/dt [mass/time]'}[key]
    fig, ax = plt.subplots(figsize=(8.5, 3.7), dpi=130)
    ax.plot(q.time, q[key], linewidth=1.8)
    if key != 'mass':
        ax.axhline(0, linewidth=.8, color='gray', linestyle='--')
    for t in data['events'].time.tolist():
        ax.axvline(t, linewidth=.6, alpha=.35, color='gray')
    ax.set(xlabel='Time [model units]', ylabel=ylabel,
           title=f"{data['name']} — {root} lineage")
    ax.grid(alpha=.23)
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)
    return True


def plot_single_budget(data, root, output):
    b = display_series(data['budget'][data['budget'].lineage == root])
    if b.empty:
        return False
    series = (
        ('Resource assimilation', 'resource_gain'),
        ('Trophic assimilation', 'trophic_gain'),
        ('Natural losses', 'natural_loss'),
        ('Predation losses', 'predation_loss'),
        ('Other gain', 'external_gain'),
        ('Other losses', 'other_loss'),
    )
    fig, ax = plt.subplots(figsize=(9, 4.2), dpi=130)
    for title, col in series:
        if col in b and b[col].abs().max() > 1e-12:
            ax.plot(b.time, b[col], lw=1.25, label=title)
    ax.plot(b.time, b.dM_dt, lw=2.2, c='black', label='Net dM/dt')
    ax.axhline(0, color='gray', lw=.7, ls='--')
    for t in data['events'].time.tolist():
        ax.axvline(t, linewidth=.6, alpha=.35, color='gray')
    ax.set(xlabel='Time [model units]',ylabel='Integrated reaction rate [mass/time]',
           title=f"{data['name']} — {root}: reaction budget")
    ax.grid(alpha=.2)
    ax.legend(frameon=False, fontsize=8, ncol=2)
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)
    return True


def plot_single_traits(data, root, output):
    ids = [p for p in data['genealogy'] if root_of(p, data['genealogy']) == root]
    df = data['traits']
    df = df[df.id.isin(ids)]
    if df.empty:
        return False
    names = ['k','rho','eta','affinity']
    fig, axs = plt.subplots(2,2,figsize=(9,6), dpi=130)
    for ax, name in zip(axs.flat,names):
        if name not in df:
            continue
        for id_, group in df.groupby('id'):
            group=group.sort_values(['time','stage','epoch'])
            ax.step(group.time, group[name], where='post', lw=1.15, label=id_)
        ax.set(title=name, xlabel='Time [model units]')
        ax.grid(alpha=.2)
    handles, labels = axs.flat[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc='lower center', ncol=min(5,len(labels)),
                   frameon=False, fontsize=8)
    fig.suptitle(f"{data['name']} — {root} lineage: archived traits")
    fig.tight_layout(rect=(0,.045,1,.96))
    fig.savefig(output, dpi=180)
    plt.close(fig)
    return True


def single_summary(run):
    res=[]
    for root in sorted(run['mass'].lineage.dropna().unique()):
        b = display_series(run['budget'][run['budget'].lineage == root])
        m = display_series(run['mass'][run['mass'].lineage == root])
        if b.empty:
            continue
        last = b.iloc[-1]
        selected = select_diagnostic_rows(b)
        res.append({
            'lineage':root,
            'end_time':float(last.time),
            'end_mass':float(last.mass),
            'end_dM_dt':float(last.dM_dt),
            'end_specific_growth':float(last.specific_growth),
            'first_mass': float(m.iloc[0].mass) if len(m) else None,
            'end_flux_components': {key:float(last[key]) for key in
                   ['resource_gain','resource_loss','trophic_gain','predation_loss',
                    'external_gain','natural_loss','other_gain','other_loss']},
            'examples':[dominant_cause(x) for x in selected.itertuples(index=False)],
        })
    return res


def single_markdown(run, summaries, figures, out):
    projection=run['projection'].get('fields',{}).get('P',{}).get('control',{})
    d = run['diagnostics']
    residual = float(d['residual'].abs().max()) if 'residual' in d and len(d) else float('nan')
    ev = run['events']
    lines = [f"# {REPORT_TITLE}","",
             f"**Experiment:** `{run['name']}`", "",
             f"**Input:** `{out['input']}`", "",
             "**Method:** post-processing of saved integrated reaction fluxes and genealogy. "
             "The PDE was **not** integrated again.", "",
             "## Summary", "",
             f"- Time span: {run['mass'].time.min():.6g} to {run['mass'].time.max():.6g}",
             f"- Speciation events: {', '.join(f'{t:g}' for t in ev.time.tolist()) if len(ev) else 'none'}",
             f"- Maximum absolute whole-system mass-balance residual: {residual:.3e}",
             f"- Initial P projection relative L2 error on control grid: {fmt(projection.get('relative_l2'))}",
             "", "## Mechanistic interpretation", "",
             "For each genealogical lineage L, the integrated reaction budget gives "
             "dM_L/dt = sum_j S_(L,j) F_j(t), and specific rate "
             "r_L=(dM_L/dt)/M_L whenever M_L>0. "
             "Here F_j are the archived spatially integrated reaction rates. "
             "With no-flux boundaries, diffusion contributes no net mass to the full domain. "
             "A negative instantaneous rate does not prove extinction or fitness decline.", ""]
    for e in summaries:
        lines += [f"### Lineage {e['lineage']}", "",
                  "| Quantity at final time | Value |", "|---|---:|",
                  f"| Biomass | {fmt(e['end_mass'])} |",
                  f"| dM/dt | {fmt(e['end_dM_dt'])} |",
                  f"| Specific growth r | {fmt(e['end_specific_growth'])} |",
                  f"| Chemical gain | {fmt(e['end_flux_components']['resource_gain'])} |",
                  f"| Trophic gain | {fmt(e['end_flux_components']['trophic_gain'])} |",
                  f"| Natural loss | {fmt(e['end_flux_components']['natural_loss'])} |",
                  f"| Predation loss | {fmt(e['end_flux_components']['predation_loss'])} |", "",
                  "**Selected times and rate explanations:**", ""]
        lines.extend(f"- {s}" for s in e['examples'])
        lines.append('')
        for metric in ['mass','specific_growth','dM_dt','reaction_budget','traits']:
            p = figures.get((e['lineage'],metric))
            if p:
                lines += [f"![{e['lineage']} {metric}]({p.name})", ""]
    lines += ["## Scope and limitations", "",
              "- This is a *single* run; it does not compare evolution ON/OFF or random seeds.",
              "- Reaction-budget accounting is distinct from numerical convergence. "
              "A separate K-refinement and maximum-step comparison is needed for publication.",
              "- Changes in the model's traits are imposed stochastic/directed perturbations, "
              "not a fitness-based evolutionary selection mechanism.",
              "- Event boundary samples may occur twice at one physical time. "
              "Raw CSV retains both stages; plots select the post-event sample.","",
              "## Input data", "",
              "`metabolism/reactions.csv`, `metabolism/chemical_fluxes.csv`, "
              "`metabolism/trophic_fluxes.csv` (when available), "
              "`evolution/genealogy.json`, `evolution/population_mass.csv`, "
              "`evolution/speciation_events.csv`, `evolution/trait_history.csv`, "
              "`diagnostics/conservation.csv`, `initial_conditions/projection_report.json` (when available).", ""]
    return '\n'.join(lines)


def single_docx(run, summaries, figures, outfile):
    if not DOCX_AVAILABLE:
        print('python-docx is not installed; Markdown/CSV/JSON still exported')
        return
    doc=Document()
    sec=doc.sections[0]
    sec.top_margin=Inches(.75);sec.bottom_margin=Inches(.75)
    sec.left_margin=Inches(.76);sec.right_margin=Inches(.76)
    doc.styles['Normal'].font.size=Pt(9)
    doc.add_heading(REPORT_TITLE,0)
    doc.add_paragraph(f"Single archived experiment: {run['name']}", style='Subtitle')
    doc.add_heading('Method',level=1)
    doc.add_paragraph('This document interprets archived, spatially integrated reaction fluxes and '
                      'genealogical lineages. No PDE reintegration is performed. The sign of the '
                      'instantaneous biomass derivative follows from the source and sink terms '
                      'recorded by the numerical model.')
    doc.add_paragraph('dM_L/dt = sum_j S_(L,j) F_j(t);  '
                      'r_L = (dM_L/dt)/M_L for positive lineage biomass. '
                      'Splits preserve the combined descendant biomass up to numerical error.')
    p=run['projection'].get('fields',{}).get('P',{}).get('control',{})
    d=run['diagnostics']
    cons=float(d.residual.abs().max()) if len(d) else float('nan')
    doc.add_heading('Run summary',1)
    doc.add_paragraph(f"Time range: {fmt(run['mass'].time.min())}–{fmt(run['mass'].time.max())}. "
                      f"Speciation times: {', '.join(map(fmt,run['events'].time.tolist())) or 'none'}. "
                      f"Maximum mass-balance residual: {cons:.3e}. "
                      f"Initial P projection relative L2 error: {fmt(p.get('relative_l2'))}.")
    for e in summaries:
        doc.add_heading('Lineage '+e['lineage'],1)
        doc.add_paragraph(f"At t={fmt(e['end_time'])}: biomass {fmt(e['end_mass'])}, "
                          f"dM/dt {fmt(e['end_dM_dt'])}, specific rate {fmt(e['end_specific_growth'])}.")
        t=doc.add_table(rows=1,cols=2);t.style='Light Shading Accent 1'
        set_cell(t.rows[0].cells[0],'Flux category');set_cell(t.rows[0].cells[1],'Contribution [mass/time]')
        for k,v in e['end_flux_components'].items():
            cells=t.add_row().cells
            set_cell(cells[0],k.replace('_',' ').capitalize());set_cell(cells[1],fmt(v))
        for s in e['examples']:
            doc.add_paragraph(s)
        for metric in ['mass','specific_growth','reaction_budget','traits']:
            p=figures.get((e['lineage'],metric))
            if p:
                doc.add_picture(str(p),width=Inches(6.15))
                doc.paragraphs[-1].alignment=WD_ALIGN_PARAGRAPH.CENTER
    doc.add_heading('Limitations',1)
    doc.add_paragraph('This report contains one archived simulation only; no fitness mechanism, '
                      'causal mutation attribution, stochastic ensemble or numerical convergence '
                      'is established by this post-processing. Compare control runs and repeat '
                      'K- and solver-step refinement separately. At event boundaries, CSV '
                      'retains before- and after-event stages.')
    doc.add_heading('Provenance',1)
    doc.add_paragraph('Input experiment directory: '+str(Path(INPUT_RUN_DIR).expanduser().resolve()))
    doc.add_paragraph('Source: archived reaction stoichiometries, integrated fluxes, genealogy, '
                      'population masses, speciation events and conservation diagnostics.')
    doc.save(outfile)


def main_single():
    source=SingleRunArchive(INPUT_RUN_DIR)
    dest = Path(SINGLE_OUTPUT_DIR).expanduser().resolve() if SINGLE_OUTPUT_DIR else source.source/'population_report'
    dest.mkdir(parents=True, exist_ok=True)
    print('Analysing one run:',source.source)
    run=read_run(source,source.source.name)
    summaries=single_summary(run)
    if not summaries:
        raise ValueError('No biological lineages with reaction-budget data were found in the run.')
    run['budget'].to_csv(dest/'lineage_reaction_budgets.csv',index=False)
    run['mass'].to_csv(dest/'lineage_masses.csv',index=False)
    run['events'].to_csv(dest/'speciation_events.csv',index=False)
    figures={}
    if EXPORT_FIGURES:
        for e in summaries:
            root=e['lineage']
            if (run['mass'].loc[run['mass'].lineage==root,'mass'].abs().max() or 0) < 1e-13:
                continue
            for metric in ['mass','specific_growth','dM_dt']:
                path=dest/f'{root}_{metric}.png'
                if plot_single(run,root,metric,path):
                    figures[(root,metric)]=path
            path=dest/f'{root}_reaction_budget.png'
            if plot_single_budget(run,root,path):
                figures[(root,'reaction_budget')]=path
            path=dest/f'{root}_traits.png'
            if plot_single_traits(run,root,path):
                figures[(root,'traits')]=path
    diagnostics=run['diagnostics']
    p=run['projection'].get('fields',{}).get('P',{}).get('control',{})
    report={
        'experiment':run['name'],
        'input_directory':str(source.source),
        'time_interval':[float(run['mass'].time.min()),float(run['mass'].time.max())],
        'speciation_times':[float(t) for t in run['events'].time.tolist()],
        'max_absolute_mass_balance_residual':float(diagnostics.residual.abs().max()),
        'initial_P_projection_relative_l2_error':p.get('relative_l2'),
        'lineages':summaries,
        'notes':['All biomass derivative estimates come from integrated reaction fluxes; no PDE integration.',
                 'Single run only; convergence and comparative selection inferences not established.']
    }
    (dest/'report_data.json').write_text(json.dumps(_serialize_json(report),ensure_ascii=False,indent=2,
                                                    allow_nan=False),encoding='utf-8')
    if EXPORT_MARKDOWN:
        (dest/'PopulationDynamicsReport.md').write_text(
            single_markdown(run,summaries,figures,{'input':source.source}),encoding='utf-8')
    if EXPORT_DOCX:
        single_docx(run,summaries,figures,dest/'PopulationDynamicsReport.docx')
    print('Created report in:',dest)
    for e in summaries:
        print(f"  {e['lineage']}: M={fmt(e['end_mass'])} dM/dt={fmt(e['end_dM_dt'])} r={fmt(e['end_specific_growth'])}")


def main():
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    archive=Archive(INPUT_ARCHIVE)
    try:
        runs={}
        for prefix in EXPERIMENT_PREFIXES:
            for flag in ('FALSE','TRUE'):
                key=f'{prefix}_{flag}'
                runs[key]=read_run(archive,key)
        sections,budgets=calculate_content(runs,EXPERIMENT_PREFIXES)
        budgets.to_csv(OUTPUT_DIR/'lineage_reaction_budgets.csv',index=False)
        all_masses=pd.concat([x['mass'] for x in runs.values()],ignore_index=True)
        all_masses.to_csv(OUTPUT_DIR/'lineage_masses.csv',index=False)
        events=pd.concat([x['events'].assign(experiment=x['name']) for x in runs.values()],ignore_index=True)
        events.to_csv(OUTPUT_DIR/'speciation_events_all.csv',index=False)
        figures={}
        if EXPORT_FIGURES:
            for prefix in EXPERIMENT_PREFIXES:
                roots=sorted({r for flag in ('FALSE','TRUE')
                              for r in runs[prefix+'_'+flag]['budget'].lineage.unique()})
                for root in roots:
                    if all(float(runs[prefix+'_'+flag]['mass'].loc[
                        runs[prefix+'_'+flag]['mass'].lineage == root, 'mass'].abs().max() or 0) < 1e-13
                           for flag in ('FALSE','TRUE')):
                        continue  # No empty/zero biomass panels.
                    for f in ('mass','specific_growth'):
                        path=OUTPUT_DIR/f'{prefix}_{root}_{f}.png'
                        plot_pair(runs,prefix,root,f,path)
                        figures[(prefix,root,f)] = path
        if EXPORT_MARKDOWN:
            (OUTPUT_DIR/'PopulationDynamicsReport.md').write_text(
                build_markdown(sections, figures),encoding='utf-8')
        if EXPORT_DOCX:
            make_docx(sections,figures,OUTPUT_DIR/'PopulationDynamicsReport.docx')
        report={'runs':{},'notes':['Computed from stored fluxes; PDE was not reintegrated.',
                                  'Full t=100 convergence checks are not performed here.'],
                'provenance': {
                    'archive_name': INPUT_ARCHIVE.name,
                    'source_files_per_run': [
                        'metabolism/reactions.csv',
                        'metabolism/chemical_fluxes.csv',
                        'metabolism/trophic_fluxes.csv',
                        'evolution/genealogy.json',
                        'evolution/population_mass.csv',
                        'evolution/speciation_events.csv',
                        'evolution/trait_history.csv',
                        'diagnostics/conservation.csv',
                        'initial_conditions/projection_report.json'
                    ],
                    'theory_equation_labels': [
                        'eq:lineage-mass', 'eq:lineage-budget', 'eq:specific-growth'
                    ],
                    'note': 'These are local file paths and LaTeX labels, not public URLs.'
                }}
        for s in sections:
            for p in s['pair']:
                name=p['run']['name']
                report['runs'][name]={
                    't_end':p['t_end'],'speciation_times':p['event_times'],
                    'max_mass_balance_residual':p['mass_residual'],
                    'initial_projection_relative_l2_P':p['initial_rel_l2'],
                    'final_lineages':p['final']}
        def strict_json(obj):
            if isinstance(obj, dict):
                return {k:strict_json(v) for k,v in obj.items()}
            if isinstance(obj, list):
                return [strict_json(v) for v in obj]
            if isinstance(obj, (float,np.floating)) and not np.isfinite(obj):
                return None
            if isinstance(obj, (np.integer,)):
                return int(obj)
            return obj
        (OUTPUT_DIR/'report_data.json').write_text(json.dumps(strict_json(report),ensure_ascii=False,indent=2,
                                                               allow_nan=False),encoding='utf-8')
        print('Saved reports and diagnostic tables to',OUTPUT_DIR)
        for name,data in report['runs'].items():
            print(name, 't_end',data['t_end'], 'events',data['speciation_times'])
    finally:
        archive.close()

if __name__=='__main__':
    if REPORT_MODE.upper() == 'SINGLE':
        main_single()
    elif REPORT_MODE.upper() == 'PAIRS':
        main()
    else:
        raise ValueError("REPORT_MODE must be 'SINGLE' or 'PAIRS'")
