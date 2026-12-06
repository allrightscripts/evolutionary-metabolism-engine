# GitHub source release checks

The release uses the supplied v0.3 article-reproducible engine and December 2026 manuscript. All 19 runnable presets retain the supplied values and switches. Their explanatory metadata has changed. Archived input snapshots and legacy regression fixtures retain their original contents.

The distributed manuscript is the author-supplied 14-page publication PDF. Equation, table and section page links refer to this edition. Section 14 and subsection 14.1 both begin on page 13.

The Python 3.12 regression suite passed 40 tests. A wheel was built locally and installed in a new virtual environment with access to the existing scientific dependencies. Outside the source tree the installed CLI listed 19 configurations, validated PAPER_ABPC, projected the ellipses, simulated the minimal model, exported offline HTML, generated a population report, ran a validation smoke job and analyzed that archive. The smoke job reaches t=0.2 and supplies no refinement or ensemble comparison.

All four K=16 article baselines were separately run to t=100 from the installed CLI with trajectory graphics disabled. Final P and C lineage masses agreed with the archived study table to within 1e-9 and split times matched. See [measured outputs](RELEASE_BASELINES.csv). The complete multi-resolution and seed ensemble is available through the validation command. Its earlier results are preserved in article_validation_reference/.

GitHub Actions is configured to run the suite on Python 3.11 and 3.12. Local results above describe Python 3.12.
