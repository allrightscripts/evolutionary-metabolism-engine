# Evolutionary Metabolism Engine v0.3 Stable

A standalone Python model of a chemical environment and evolving biomass fields on a line, rectangle or box. Scheduled updates change the metabolic traits of each population. Persistent spatial isolation can split one population into several independent fields.

## Quick start

From the extracted repository with Python 3.11 or newer:

```sh
python -m venv .venv
# macOS/Linux
source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install ".[reports]"
eme check PAPER_ABPC.json
eme run PAPER_ABPC.json --output results/my_first_run --no-view
eme view results/my_first_run --html-only
```

Open the printed visualization folder and its **U_xt.html**. Install with `python -m pip install .` for a core-only environment. The reports extra supplies pandas and python-docx. From a checkout with the dependencies installed, `python -m eme` also runs the CLI. Paths passed to commands resolve from the current directory. With the installed CLI, bundled scenario names work from any directory.

| Command | Output |
|---|---|
| `eme list` | Names of all bundled runnable JSON files |
| `eme check FILE.json` | Validated initial state, field count, cutoff and state dimension |
| `eme project PAPER_TWO_ELLIPSES_EVOLUTION_2D.json --output results/ellipse_projection` | Initial fields, signed modes, galleries and projection errors, without time integration |
| `eme run FILE.json --output results/my_run` | Segmented trajectory and exports selected by the input |
| `eme view results/my_run --stride 5` | Offline HTML, summary and selected PNG frames from the archive |
| `eme report results/my_run` | Per-lineage population report from an existing archive |
| `eme validate --smoke --output results/smoke` | One article baseline through t=0.2, suitable for checking the installation |
| `eme validate` | Full article validation batch, including resolution and seed comparisons |
| `eme analyze results/article_validation` | Tables and figures from completed validation archives |
| `python -m unittest discover -s tests -v` | Repository regression suite |

### Reproduce a manuscript experiment

The four publication inputs live in [configs/article_validation_inputs](configs/article_validation_inputs). **FALSE** and **TRUE** denote the trait-evolution switch in each pair. Run the exact two-ellipse stochastic input with:

```sh
eme run EXPERIMENT_1_TWO_ELLIPSES_SPLIT_TRUE.json --no-view
```

The shorter PAPER examples are for exploring the engine. For the published settings and results, use the four EXPERIMENT files. In each editable JSON, the description beside the value cites the relevant equation or section and the page in the bundled PDF. The PDF page links are relative to the JSON's folder. See the [parameter index](docs/PARAMETERS.md), [manuscript](docs/paper/evolutionary_metabolism.pdf), [article validation guide](docs/README_ARTICLE_VALIDATION.md) and [reference tables](article_validation_reference).

### Repository layout

| Path | Contents |
|---|---|
| `eme/` | Importable numerical core, configuration loader, CLI, projection, trajectory visualization and article analysis |
| `eme/resources/` | Current and legacy decoding tables and the offline HTML template |
| `configs/` | Editable examples, four publication scenarios and classic presets |
| `docs/` | Manuscript source, figures and PDF, parameter index, model, archive and reporting guides |
| `results/` | Bundled demonstration archives used by the regression suite and local run outputs |
| `tests/` | Numerical, event, archive, configuration and release checks |
| Root Python scripts | IDE entry points with editable settings and research workflows |

## Run from an IDE

1. Extract the entire project. Select Python 3.11+ and install requirements.txt in that interpreter (the release was tested on Python 3.12).
2. Open RUN_FROM_JSON.py and select a filename from **configs/** in CONFIG_FILE. The default is **PAPER_ABPC.json**. The first editable section **Initial fields U(x,t_0)** accepts either geometric profiles or initial cosine coefficients for every substance and population. See **configs/README.md** for a paper-to-input index, worked examples and the A/B/C scenario list. Original English examples are in configs/classic; validator dictionaries are in eme/resources.
3. Edit the **value** entries in the chosen JSON. Each entry includes an English **description**. Press **Run** in RUN_FROM_JSON.py. The printed directory contains the simulation and requested exports. Existing run names receive numbered siblings.
4. Open visualization/U_xt.html locally. Use Previous / Next or the time slider. Select **Show inactive fields** to include compact historical IDs. Expand **Metabolic traits** for a population. In 3D the second slider moves an XY section through the box.

**To export more images from an existing run**, open VISUALIZE_TRAJECTORY.py, set RUN_DIRECTORY and the export options at the top, and press Run. This entry point reads the stored coefficients and logs. No simulation or network connection is needed. A numbered visualization directory protects previous exports.

## Project a physical initial density

1. Open **configs/PAPER_TWO_ELLIPSES_EVOLUTION_2D.json**. In **Initial fields U(x,t_0) → P → value → components**, edit the background or either ellipse. Coordinates in `center` follow x, y order. The two `sigma` entries are Gaussian standard deviations in length units. Positive `rotation_deg` turns the first principal axis counterclockwise. `amplitude` is the peak above the background contributed by that component. Ellipses belonging to one P field share one population ID.
2. Open **PROJECT_INITIAL_CONDITIONS.py**, select the JSON in **CONFIG_FILE**, and press **Run**. No time integration is performed. The printed folder contains the report. Running it again creates a numbered sibling. **EXPORT_PNG**, **EXPORT_CSV**, **EXPORT_JSON**, **EXPORT_MODE_GALLERY**, **TOP_MODES** and **CONVERGENCE_CUTOFFS** control this export. An empty tuple disables the cutoff comparison.
3. Under **P/** compare **P_original.png**, **P_projected.png** and **P_projection_error.png**. The last image is original minus projected. Open **P_mode_heatmap.png** for signed coefficients, **P_top_modes.png** for the ranking, **P_mode_gallery.png** for individual signed contributions, and **P_partial_sums.png** to see the two lobes emerge. Gallery panels have individual color scales. In 3D the images use a central XY slice with the actual z coordinate printed. Errors and norms use the whole volume.
4. To evolve this initial state, select the same file in **RUN_FROM_JSON.py**. To replay the exact saved numbers, select the **absolute path** to **resolved_config.json**. A successful PAPER run includes the numerical preparation report beside its segments. Use the standalone script for plots and cutoff comparisons.

Each field independently accepts a coefficient list or one geometric object. A **constant** takes a numeric `value`. A 1D **gaussian** takes `amplitude`, `center` and `sigma` (scalars or one-element arrays). A 2D **gaussian_ellipse** takes two-element arrays and optional `rotation_deg`. A 3D **gaussian_ellipsoid** uses three-element arrays and is aligned with the coordinate axes. A **sum** takes a nonempty `components` array. See **PAPER_GAUSSIAN_1D.json** and **PAPER_ELLIPSOID_3D.json** for dimensional examples.

### Reading the modal report

For a physical profile the loader samples the function on `Basis.axes` and calls `Basis.project` once for the solver cutoff. A list input already specifies a finite cosine series. Its original field is that series. The solver and report use the same resolved coefficients. Fields are reconstructed with `Basis.fields` on both the working grid and a denser midpoint control grid. Each grid samples the original geometric function directly. Max errors are sampled maxima. Narrow peaks may require a finer working grid as well as a larger cutoff.

In **FIELD_modes.csv** every retained index appears in Basis order (last index varies fastest). For s nonzero indices, modal_l2_energy equals a² times domain volume divided by 2^s. The energy_fraction denominator is the sum over all retained modes including the constant. The laplacian_eigenvalue column gives the nonnegative eigenvalue of **−Δ**. A zero field has zero fractions and undefined relative L² error (JSON null, blank CSV). The report counts modes with fraction above 1e−12 as significant. It flags sampled negative reconstructions below −NEGATIVE_TOL and records raw face-connected component counts above the density threshold on the working grid.

**projection_convergence.csv** compares rectangular cutoffs on a shared control grid, with a common sampling grid sufficiently fine for the largest requested K. For modal-list input lower cutoffs truncate the given series. The gallery's partial sums instead retain the M highest-energy terms at fixed K. Both comparisons describe the initial field. The separate PDE convergence option retains its original requirement that the coarsest solver cutoff admit the supplied initial indices.

### Two-ellipse benchmark

The included report is in **results/two_ellipses_evolution_2d/initial_conditions/**. It uses K=16 on a 48 × 40 working grid. The producer has two face-connected components above 0.12. Its first 20 modes account for 96.284% of the squared norm. The 97 × 81 control grid gives relative L² error 0.003666 and maximum absolute error 0.006171. The example uses biomass partition width 0.30 for subsequent evolution. At width 0.16 the daughter-field reconstruction at the split crossed the configured negative tolerance. The initial profile and its projected modes are identical for these two widths.

The executed regression log for this extension is **docs/history/INITIAL_PROJECTION_TESTS.txt**.

## Ready-to-open experiments

| Directory | Contents |
|---|---|
| results/demonstration/C_isolation/visualization | 1D line profiles and the parent's transition to two daughters |
| results/example_2d/visualization | 2D maps, four-field state after speciation, full PNG sequence |
| results/example_3d/visualization | Movable XY section, six-field state after speciation, full PNG sequence |
| results/demonstration, results/demonstration_2d, results/demonstration_3d | Paired A and B runs, base and refined C runs, diagnostics and spectral studies |

The example trajectories are archived reference data. Their retained input files can use the v0.2 Russian configuration format. The top-level example files use English and preserve the physical parameters. All three principal viewers are supplied with stride-one frame sequences.

## Export controls

| Option | Meaning |
|---|---|
| EXPORT_HTML / EXPORT_PNG_FRAMES / EXPORT_SUMMARY_PNG | Write the offline viewer, individual images, and/or a first/event/last contact sheet. |
| FRAME_STRIDE | Select every nth archived frame for individual images. The final frame and both sides of every structural boundary are always included. HTML contains all frames. |
| PNG_WIDTH / PNG_HEIGHT / PNG_DPI | Fixed image size in pixels and rendering DPI. Grid layout adapts to active fields. |
| COLORMAP / SHOW_COLORBARS | Shared Matplotlib palette (default viridis) and labeled map scales. |
| SHOW_INACTIVE_FIELDS / SHOW_FRAME_STATISTICS | Initial HTML visibility of historical IDs and numerical statistics. |
| SLICE_AXIS / SLICE_POSITION | Axis z and initial position as a fraction of its length, from 0 to 1. PNG uses that fixed slice. |
| SPACE_POINTS / PLAYBACK_FPS | Display samples on each axis and playback speed. Neither setting changes the physics. |

Minima and maxima are taken over the entire display grid, including every sampled z plane. The mean is the zero cosine coefficient; the integral is the mean times domain measure. Total biomass sums population integrals only. Limits are fixed within one experiment for each ID. Fields with constant values receive a narrow symmetric plotting interval. Extremely small negative values are reported and retained. The summary PNG shows time versus position in 1D and a contact sheet of XY maps in 2D/3D; use frames/ and frames_manifest.csv for animation.

## Model controls and code

RUN_MODEL.py supports in-script numerical configuration. RUN_EXPERIMENTS.py runs A (directed secretion versus control), B (capture on versus off), and C (controlled isolation plus refinement). Select DEMO_DIMENSIONS there. Chemical names, population IDs, user keys and numeric archive data are preserved in legacy inputs. Extra polynomial pathways and population-specific drift/noise may be set through the Python settings. A pathway uses factors (rate monomial), change (net mass increments), and rate (constant or trait name). The token @self resolves to the current population ID. For example, a conservative optional pathway with factors ["B","@self"] and change {"B":-1,"A":1} recycles B into A at a biomass-dependent rate.

| Module | Responsibility |
|---|---|
| model.py | Reaction definitions, local polynomial rates, stoichiometry, chemical and trophic channels |
| numerics.py | Separable cosine transforms, diffusion, integration, external mass ledger |
| engine.py / splitting.py | Scheduled updates, ID-specific random streams, component tracking, projection and genealogy |
| analysis.py | Homogeneous roots, fixed-stage spectra, local trajectories, convergence and equation export |
| storage.py | Unique run directories and NPZ/CSV/JSON serialization |
| RUN_FROM_JSON.py / legacy_config.py | English settings validation and context-sensitive v0.2 compatibility |
| spatial_view.py / VISUALIZE_TRAJECTORY.py / trajectory_view.html | Archive reconstruction, metadata, PNG export and offline Canvas viewer |

See [MODEL](docs/MODEL.md) for event ordering, [ARCHIVE](docs/ARCHIVE.md) for file formats and [historical validation](docs/history/) for prior releases. From the project root, the IDE's unittest discovery or `python -m unittest discover -s tests -v` runs the suite.

## Article-level reproducibility checks

For the full-interval K-refinement, time-step comparison and stochastic seed
ensemble reported in the paper, open **`RUN_ARTICLE_VALIDATION.py`** and edit its
`USER SETTINGS`. The separate **`ANALYZE_ARTICLE_VALIDATION.py`** can process
existing archives without recomputing PDE trajectories. See
[`README_ARTICLE_VALIDATION.md`](docs/README_ARTICLE_VALIDATION.md). These tools are
additional postprocessing/reproduction utilities and do not change the core model.

The [release checks](docs/RELEASE_CHECKS.md) include the separately rerun four article baselines through t=100.
