# Reproduce the article's full-interval numerical validation

This is an **add-on only**. The reaction–diffusion engine, Galerkin basis, speciation detector, and chemical reactions are untouched.

## What it reproduces

For the four paper cases in `configs/article_validation_inputs/`:

- Full trajectories on **0 <= t <= 100** with cosine cutoffs **K=16 and 20**, plus the optional K24 refinement.
- Adaptive integration maximum step **0.08 vs 0.04** at K16. The relative/absolute solver tolerances come from the input JSON.
- **9 random seeds** for evolved C1 (1001–1008 and 2718). The control uses fixed traits and is independent of seed.
- Conservation residuals, genealogies, event timestamps, endpoint lineage masses.
- Full-interval maximum of the analytic cosine-series L2 distance between the *same aggregated ancestral lineages* at shared saved timestamps. Independent spatial resolutions are compared by zero-extending the coefficients, so no interpolation of images is necessary.
- Seed plots, event stability table, compact Markdown scientific report and CSVs.

**No new model is introduced.** Statistical samples are descriptive, not a confidence-bound estimate of splitting probability. Differences across K and maximum step are empirical discrepancies, not strict error bounds.

## One-file execution (no CLI)

1. Open **`RUN_ARTICLE_VALIDATION.py`** in your IDE.
2. Edit `USER SETTINGS` at the top. You may select cases, disable costly K24, or limit the seed list.
3. Press Run. A successful job writes `results/article_validation/<case>/<K...>/`. The script skips only verified, fully finished results; half-written directories are flagged, **not silently skipped or overwritten**.
4. The same run automatically launches the postprocessor (`ANALYZE_AFTER_RUNS = True`).
5. Check `results/article_validation_summary/ARTICLE_VALIDATION_REPORT.md` and the CSVs/plots.

**Computational warning:** the full 23-job reference batch is expensive, especially K24. To start with an inexpensive check, select a single case, set T_END to a small number and disable K20/K24/seed ensemble. Such a smoke test must **not** be cited as the full-interval evidence.

### Separate postprocessing without repeating PDE

Open `ANALYZE_ARTICLE_VALIDATION.py`, set `INPUT_RESULTS_DIR` to a directory containing case subfolders and jobs, and press Run. It reads only existing archives and produces the same numerical tables, seed plots, event checks and `ARTICLE_VALIDATION_REPORT.md`. No PDE solves, no re-integration.

For example:

```python
INPUT_RESULTS_DIR = Path(r"D:\Research\evolutionary_metabolism_engine\results\article_validation")
OUTPUT_SUMMARY_DIR = Path(r"D:\Research\evolutionary_metabolism_engine\results\article_validation_summary")
EXPECTED_T_END = 100.0
```

## Output files

| File | Meaning |
|---|---|
| `all_completed_runs.csv` | List of **completed** trajectories, event times, mass balance, final P/C lineage masses |
| `full_trajectory_error.csv` | Maximum L2 distance during all **shared saved times**, not just at t=100 |
| `full_interval_comparison.csv` | L2 distances only at final time |
| `event_stability.csv` | Event sequence match across mode/step variations |
| `seed_ensemble_C1.csv` | Results of successfully completed seeds, including **changed** versus **additional** events |
| `run_inventory.csv` | Full/incomplete result directories; incomplete K24 is not declared successful |
| `C1_seed_P_mass.png`, `C1_seed_C_mass.png` | Scatterplot of final mass for each seed, with fixed-trait reference |
| `ARTICLE_VALIDATION_REPORT.md` | Narrative summary for insertion/revision in the manuscript |
| `article_validation_section.tex` | Auto-generated LaTeX subsection (review before adding to article) |
| `analysis_metadata.json` | Provenance and warnings |

At a split time, the archive has a **before** and **after** state; the latter is used once. All daughter species are summed under their genealogical root P or C for spatial comparisons. Masses use the zero-mode coefficient times domain volume, and L2 weights are `|Omega| / 2**number_of_nonzero_indices`.

## Expected values from the prior verified batch

For evolved C1 (seed 2718, K16 vs K20, t=100), the maximum full-interval L2 discrepancies were approximately **2.568e-4 for P** and **4.935e-5 for C**. There were events at **t=1, 3.25, 45.75**. In the pilot 9-seed set, **2 of 9** had a third split, while one of the two-event runs shifted its consumer split to t=3.5. A K24 C1 **fixed-trait control was not completed** in the original validation; a new run may finish on your machine.

Results depend on the precise code and numerical library versions, so report the actual CSVs and the recorded input configurations instead of copying reference numbers into the article without checking.

## Reproducibility, archives and tests

`input_config.json`, `run_settings.json`, `article_validation_manifest.json` and `validation_batch_manifest.json` keep parameters and provenance. The code fingerprint includes SHA256 hashes of the numerical core files. Runs cannot be silently reused under changed inputs.

Run the project tests with `python -m unittest discover -s tests -v`, including the archive-only validation tests in `tests/test_article_validation.py`.

The `GENERATE_POPULATION_REPORT.py` script remains the **separate single-run reaction-budget report**. The validation utilities complement it; they do not replace the original screenshots or infer reaction budgets from mode convergence.

The installed CLI exposes the same runner through `eme validate` and the archive analyzer through `eme analyze DIRECTORY`. Use `eme validate --smoke --output results/smoke` for one short baseline. Editing the descriptions in distributed presets changes their exact JSON hashes. The runner checks those hashes before resuming prior jobs.
