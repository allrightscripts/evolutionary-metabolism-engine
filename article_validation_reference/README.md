# Reference tables from the previously verified study

These two files are **previously produced outputs**, not results of a fresh
simulation from this distributed archive. They are included to facilitate manual
comparison after `RUN_ARTICLE_VALIDATION.py` and `ANALYZE_ARTICLE_VALIDATION.py`
complete. The original study used 9 seeds at t=100, K16/K20 (and three K24
runs); C1 FALSE K24 was incomplete. Numeric variation can occur across SciPy,
NumPy or model revisions; compare the saved provenance and the event history.

- `ORIGINAL_full_trajectory_error.csv`: maximum shared-time L2 differences.
- `ORIGINAL_seed_ensemble_C1.csv`: nine completed C1 stochastic outcomes.

Do not copy either table uncritically into the article if the recomputed outputs
differ. The analysis writes fresh tables in `results/article_validation_summary`.
