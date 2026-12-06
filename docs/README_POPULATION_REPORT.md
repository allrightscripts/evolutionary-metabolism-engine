# Evolutionary Metabolism Engine — Population Dynamics Report

This is a post-processing addition to the `v0.3_initial_conditions` research engine.
It **does not re-integrate** the reaction–diffusion PDE.

## Install and run

1. Put `GENERATE_POPULATION_REPORT.py` in the root of `evolutionary_metabolism_engine/`.
2. Put the existing `paper_final.zip` beside it, or edit `INPUT_ARCHIVE` in the `USER SETTINGS` block to point to an extracted `paper_final` folder.
3. Install additional report-only dependencies: `pip install pandas python-docx`. NumPy and Matplotlib are already required by the engine.
4. Run `GENERATE_POPULATION_REPORT.py` from your IDE.
5. Find outputs in `population_dynamics_report/`.

## Output

- `PopulationDynamicsReport.docx` — editable scientific report.
- `PopulationDynamicsReport.md` — simple text report and embedded figure links.
- `lineage_reaction_budgets.csv` — stage-aware flux decomposition, one lineage per observation.
- `lineage_masses.csv` — total mass over a lineage, including descendants.
- `speciation_events_all.csv` — event history from each of the four runs.
- `report_data.json` — strict JSON summary including file provenance and paper equation labels (no invented web URLs).
- `*.png` — paired lineage biomass and specific growth graphs.

The generator reconstructs the lineage budgets from the archived reaction table and the integrated fluxes. It does **not** infer fitness or selection. An instantaneous negative budget indicates biomass decline at that time, not extinction. At a speciation event the parent field is replaced, so avoid interpreting its absence as loss of lineage biomass.

## Verification and current limits

The generator has been tested with `paper_final.zip` consisting of two paired experiments (evolution FALSE / TRUE), each ending at t=100. It reads the actual event schedules and checks recorded conservation residuals.

Spatial and temporal refinement through **t=100** is **not** performed by this report. Earlier convergence checks in this research session covered t=8 and t=50; they cannot automatically be carried over to the complete t=100 runs. Before publication, repeat at K=16,20,24 with fixed seed and event parameters and compare max-step refinements (e.g. 0.08 vs 0.04), event schedules, projected fields on a common grid, and lineage masses.

Use `evolutionary_metabolism_article_with_results.tex` as a working article draft. It includes the archive-based lineage budget and the first quantitative interpretation of the four experiments. Its figures are stored relative to `population_dynamics_report/`. Rebuild the manuscript using `pdflatex` after placing that figure folder beside the TEX file.
