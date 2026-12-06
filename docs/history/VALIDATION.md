# v0.3 release validation

## Executed checks

The supplied v0.2(1) archive and the previously published v0.2 ZIP were byte-identical. The original suite passed all 17 tests before editing. The v0.3 suite passed all 24 tests. TEST_RESULTS.txt contains the per-test output. Existing mathematical tests were retained. Two existing JSON tests exercise the new English examples with translated labels. Separate tests read unmodified Russian input fixtures and compare resolved physics settings.

Eighteen fresh numerical runs covered A control/evolving, B control/predation and C base/refined in 1D, 2D and 3D. All stage counts, field identifiers, mode tables and time vectors matched the v0.2 release references. REGRESSION.csv lists the maximum absolute coefficient difference and mass residual per run. The 12 multidimensional runs reproduced every archived coefficient. The largest 1D discrepancy was 1.924e−11 against the historical C trajectory shipped in v0.2. The largest open mass residual across the 18 runs was 1.95e−14.

| Requirement | Evidence |
|---|---|
| A. Metabolism changes within the same fields | A evolving versus control; a fresh directed consumer update was checked against its actual uptake coefficient and integral capture flux on the reconstructed fields. |
| B. Persistent isolation | Face connectivity, physical distance, merge/reset and relocation tests. Controlled C split at t=1 (1D) or t=0.30 (2D/3D). Transient separation did not produce daughters; an inherited already-fragmented daughter had to rearm. |
| C. Conservative splitting | Direct modal sum, integrated zero mode, spatial L² error and refined daughter projections. RESULTS.md reports measured errors. A separate fixed-trait control with an extra inherited metabolic pathway compared the full subsequent aggregate trajectory with an unsplit parent. |
| D. Independent daughter evolution | Equal traits at birth, independently varying k and affinity, functional daughter-specific uptake and capture fluxes after updating. Same-seed replay reproduced the archived states. Changing MAX_STEP from 0.05 to 0.01 preserved the complete stochastic trait history. In the aggregate control, absent same-type accessibility yielded zero sibling capture channels. |
| E. Spatial reconstruction | Independent products of cosine factors in 1D, 2D and 3D checked against display-grid lines and XY slices. Axis order, field IDs, extrema and modal integrals were checked. Mixed-mode diffusion also passed analytic checks using RK45, Radau and BDF. |
| F. Event boundaries | Two ordered frames have the same time, different stages and correct left/right epochs and ID sets. Parent and daughter histories were checked at initial, event and later times. |
| G. PNG export | Frame names, indices, times, dimensions, nonempty image content, active artists, label scales and colorbars were checked. With stride one the packaged 1D, 2D and 3D C runs produced 38, 12 and 12 PNGs respectively at 1600 × 1000. At strides 10, 5 and 2 the respective full JSON runs produced 7, 5 and 8 frames at 800 × 500, retaining both event states. |
| H. Legacy input and archive reading | Actual v0.2 coefficient archives were exported directly. A minimal older NPZ with the 1D length key and no sidecar files returned unavailable metadata and retained a negative value. English and historical Russian examples resolved to the same physical parameters. |
| Spectral provenance | The daughter-stage reference matched logged stage-entry time, epoch and traits. Stored zero-mode matrices matched Jacobians rebuilt from those parameters. Pair residuals, mixed spatial modes, local linear comparisons and equation exports were exercised. |
| Convergence | Full IDE-entry JSON runs in all dimensions produced both temporal and spectral comparisons (155, 44 and 44 per-time rows in the verification configurations). |

## Browser and output inspection

All three principal local HTML files were exercised using Qt WebEngine with JavaScript and Canvas. Checks covered active-only cards, inactive parent badges, trait panels, equal-time navigation, Play/Pause advancing the slider and mapped-pixel changes between two z sections. For 2D/3D the test measured the map's physical aspect ratio and checked gradient elements and three numeric ticks for every active card. The 3D post-split PNG was also inspected visually. Browser tests were performed in an offscreen desktop engine. Mobile Safari and other specific browser versions were not tested.

## Scope and limits

- Domain geometry is a rectangular box with homogeneous Neumann walls, scalar diffusivity per field and a fixed common cutoff on all axes. A 3D viewer displays selectable XY sections. PNG fixes the displayed z sample across a sequence.
- Display extrema are sampled on the chosen grid. They are not certified continuous bounds. Means and integrals use exact zero modes of the truncated representation. Negative reconstructed values appear in the reported minima. Increasing display density changes sampling, not numerical dynamics.
- Choosing a dense display grid in 3D increases work as its volume. The exporter streams z slabs to bound reconstruction memory. Offline HTML embeds modal coefficients and small per-frame statistics; file size still grows with the number of modes, fields and frames. PNG generation depends on the frame count and canvas size.
- Each geometric check observes threshold separation only at its scheduled instant. Minimum mass, distance, persistence and the birth-fragment rearming rule reduce numerical relabeling; classification remains threshold- and resolution-dependent. The model supplies no reproductive-incompatibility criterion.
- At coincident events, the incoming frame uses the epoch that integrated it. The updated parent's snapshot and the daughters' inherited traits are in the history at that same time. Without metadata the viewer leaves unknown quantities unassigned.
- Spectral output is local to frozen homogeneous kinetics at structural stage entry. Within-stage trait updates do not trigger a new spectral study automatically. Root searches depend on initial guesses, and finite-mode checks do not establish stability at all resolutions.
