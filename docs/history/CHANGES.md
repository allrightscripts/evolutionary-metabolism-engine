# Changes from v0.2

| Changed or added files | Change and reason |
|---|---|
| VISUALIZE_TRAJECTORY.py, spatial_view.py, trajectory_view.html | Fixed the coefficient-bound versus reconstructed-value scale mismatch, inconsistent palettes, unlabelled map scales, oversized inactive cards and missing frame metadata. Added independently selectable HTML, fixed-size per-frame PNG, manifest, stride, and summaries. One archive reader supplies mode order, frame enumeration, per-field statistics and scale limits. |
| RUN_FROM_JSON.py, config_fields.json, RUN_SETTINGS.json, EXAMPLE_ISOLATION.json, EXAMPLE_2D.json, EXAMPLE_3D.json | English names, explanations, validation messages and export switches with the existing physical parameter values. |
| legacy_config.py, legacy_fields.json, tests/legacy/ | Context-aware reader for Russian v0.2 schema and exact legacy configuration fixtures. |
| splitting.py, engine.py | A child whose projected birth profile still contains multiple eligible regions could otherwise start counting the same split again. It now rearms after the inherited configuration ceases to qualify. Added regression coverage. Stage bookkeeping now passes the current epoch to analysis. |
| analysis.py | Stage-entry reference.json and explicit equation header pin spectral reports to time, population IDs, epoch and parameter snapshot. |
| requirements.txt | Declares Pillow for PNG contact sheets. |
| README.md, ARCHIVE.md, MODEL.md, RESULTS.md | English IDE instructions, file formats, event semantics, physical model and measured reference results. |
| VALIDATION.md, TEST_RESULTS.txt, REGRESSION.csv | Executed release checks and limits. VALIDATION.md supersedes the historical VALIDATION_0.2.md. |
| tests/test_json_run.py, tests/test_stable.py | Existing JSON assertions updated for English example labels. Added functional and legacy regressions. |
| results/**/visualization, results/**/spectral/stage_*/reference.json where supplied | Upgraded stored viewers, summaries, three full PNG sequences and provenance for replayed reference stages. Older raw input settings, coefficient archives and logs are retained as research records. |

The initial archive is evolutionary_metabolism_engine_v0.2(1).zip, SHA-256 3e6bf10eaed7a0f764eb7385a6cd82976a3ec582ed2b46c880a008a7ca4766ff. Physical flux definitions, diffusion operator, solver and Galerkin projection retain their v0.2 implementation. The numerical engine and viewer use no external project as a runtime dependency.
