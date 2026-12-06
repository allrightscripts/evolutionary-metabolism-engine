# Population dynamics report — single run or paired comparison

## One directory → one report

Open `GENERATE_POPULATION_REPORT.py` in your IDE. In the first **USER SETTINGS** section, use:

```python
REPORT_MODE = "SINGLE"
INPUT_RUN_DIR = Path(r"D:\Research\evolutionary_metabolism_engine\results\my_experiment")
SINGLE_OUTPUT_DIR = None
```

On Linux/macOS, use a normal absolute path, for example:

```python
INPUT_RUN_DIR = Path("/home/user/evolutionary_metabolism_engine/results/my_experiment")
```

Or point to a relative path within the engine:

```python
INPUT_RUN_DIR = Path(__file__).resolve().parent / "results" / "paper_final" / "EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_TRUE"
```

**Select one result folder**, not the `results/` parent and not `paper_final.zip`. Its contents must include:

```
my_experiment/
    evolution/genealogy.json
    evolution/population_mass.csv
    evolution/trait_history.csv
    metabolism/reactions.csv
    metabolism/chemical_fluxes.csv
    diagnostics/conservation.csv
```

`evolution/speciation_events.csv`, `metabolism/trophic_fluxes.csv` and
`initial_conditions/projection_report.json` are optional for older archives.

Run `GENERATE_POPULATION_REPORT.py` with your IDE's Run command. It does **not** re-integrate the PDE. With `SINGLE_OUTPUT_DIR = None`, all outputs go to:

```
my_experiment/population_report/
    PopulationDynamicsReport.docx
    PopulationDynamicsReport.md
    report_data.json
    lineage_reaction_budgets.csv
    lineage_masses.csv
    speciation_events.csv
    P_mass.png
    P_dM_dt.png
    P_specific_growth.png
    P_reaction_budget.png
    P_traits.png
    C_...png
```

The script:

- sums mass by **genealogical lineage** across daughter species;
- derives `dM_dt` from archived stoichiometric coefficients and integrated chemical/trophic reaction fluxes;
- computes `r = (dM_dt)/M` when `M > 0`;
- separates chemical gains, trophic gains, predation and natural losses;
- retains both pre- and post-event states in the CSV, while choosing post-event state for plotted duplicate timestamps;
- exports all available speciation event times and lineage trait histories;
- reports conservation residuals and initial projection error, if available.

The output provides explanations of **instantaneous mass increase/decrease** from the model's reaction terms. It does not prove loss of fitness, causation by mutation, or numerical convergence. Such claims require controls and refinement studies.

## Legacy paired experiments

Set:

```python
REPORT_MODE = "PAIRS"
INPUT_ARCHIVE = Path(__file__).resolve().parent / "paper_final.zip"
EXPERIMENT_PREFIXES = [
    "EXPERIMENT_1_TWO_ELLIPSES_SPLIT",
    "EXPERIMENT_2_C1_LONG_TERM_EVOLUTION",
]
```

This preserves the previous mode that compares `_FALSE` and `_TRUE` runs for each prefix. In SINGLE mode, `EXPERIMENT_PREFIXES` is ignored.

## Requirements

`numpy`, `pandas`, `matplotlib`, `python-docx` (DOCX optional if the last package is missing).

## Tested

Checked the modified script on `EXPERIMENT_1_TWO_ELLIPSES_SPLIT_FALSE`,
`EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_TRUE` up to `t=100`, an older default
run without a speciation-events file, and the legacy four-run PAIRS mode.
