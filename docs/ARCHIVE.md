# Archive conventions

| File | Contents |
|---|---|
| run_settings.json / input_config.json | Resolved model parameters and original user JSON for a JSON run. Paths are relative to the project root unless absolute. |
| model_description.json | Version, dimension, initial field order, basis, boundary and dependency versions. |
| segments/segment_NNN.npz | time[T], fields[F], coeff[T,F,M], modes[M,d], lengths[d], grid_shape[d], axis_j[Gj]. M=(K+1)^d. The 1D legacy keys x and length are supported. Arrays load with allow_pickle=False. |
| evolution/trait_history.csv | Time, stage, epoch, event (initial/update/speciation), population ID and traits. The speciation snapshot covers active IDs after replacement. |
| evolution/speciation_events.csv | Time, isolation start, previous stage, parent and ordered daughters, L² sum error, mass error and individual reprojection error. |
| evolution/genealogy.json | IDs, parent, birth time, origin bounds, parameters at birth, retirement and last low-mass flag. |
| evolution/population_mass.csv | Per-ID mass and threshold flag at saved times. |
| metabolism/reactions.csv | Epoch-specific kinetic coefficients, factor lists and stoichiometric changes. |
| metabolism/chemical_fluxes.csv / trophic_fluxes.csv | Integrated rate per reaction and frame, with stage and epoch. Stoichiometry supplies signs. |
| spectral/stage_NNN/ | equilibria.csv records accepted and rejected attempts. eigenvalues.csv contains pair indices, growth and residuals. eigenvectors.npz contains roots[H,F], A and right[H,M,F,F], columns as eigenvectors, modes and field order. linear_comparison.csv records time, selected mode, linear and nonlinear deviations. New reference.json files identify frozen stage-entry parameters. |
| equations/Punk_shit.txt / equations/stage_NNN/Punk_shit.txt | Stage-entry reaction graph, PDE, homogeneous ODE and enabled spectral analysis. |
| diagnostics/conservation.csv / convergence.csv | Mass, external exchange, residual, reconstruction minimum; optional L² comparisons by time and cutoff. |
| visualization/ | U_xt.html; optional summary U_xt.png; frames/frame_NNNNNN.png and frames_manifest.csv when enabled. |
| frames_manifest.csv columns | filename relative to visualization/, zero-based archive frame, physical time, stage, epoch when known, JSON active_fields in archive order, event and event_detail. Gaps in frame indices reflect stride. |

The same physical time can occur twice in consecutive structural stages. The viewer joins numerical states with conservation records by (stage,time), then looks up ID-specific traits through the archived epoch. Population counts exclude chemicals; integrals include the full domain even when viewing one slice. Missing historical metadata appears as Not available. Empty optional analysis logs need not exist.

To reconstruct a frame on the original grid in Python:

```python
from pathlib import Path
import json
import numpy as np
from numerics import Basis

run = Path("results/example_3d")
basis = Basis(json.loads((run / "run_settings.json").read_text()))
with np.load(run / "segments/segment_001.npz", allow_pickle=False) as segment:
    coeff = segment["coeff"][0]
    fields = basis.fields(coeff).reshape(len(coeff), *basis.grid)
    mass_per_field = basis.volume * coeff[:, 0]
    print(segment["fields"], fields.shape, mass_per_field)
```
