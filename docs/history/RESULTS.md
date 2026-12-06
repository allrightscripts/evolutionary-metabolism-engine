# Demonstration results

A compares zero initial producer secretion with a directed increase in rho. Consumers are present from the start and predation is disabled. B compares capture off and on at fixed traits. C starts with deliberately separated above-threshold regions. These tests demonstrate the individual mechanisms; their initial geometry is prescribed.

| Dimension | A: mean C at t=8, control → evolving | B: mean C at t=4, capture off → on | C: populations, event time | C: L² error of daughter sum | Absolute event mass error |
|---|---|---|---|---:|---:|
| 1 | 0.061878 → 0.328023 | 0.107455 → 0.277497 | 1 → 2 at 1.00 | 1.04e−15 | 8.88e−16 |
| 2 | 0.061878 → 0.328494 | 0.107588 → 0.276682 | 1 → 2 at 0.30 | 2.16e−16 | 0 |
| 3 | 0.061878 → 0.328937 | 0.107672 → 0.276284 | 1 → 4 at 0.30 | 4.26e−16 | 0 |

Values describe the included reference studies. The replay discrepancies are in REGRESSION.csv. In C the individual daughter projection error decreased from 1.14e−5 to 3.22e−7 in 1D, 2.28e−3 to 2.70e−4 in 2D, and 2.99e−3 to 2.98e−4 in 3D under the supplied refinements. Small error in the daughter sum alone would not establish accurate individual profiles.

The 2D and 3D test boxes have lengths [4,3] and [4,3,2], base K=4 and refined K=6. Their base initial parent is 0.27 + 0.13 times a product of first cosine harmonics. There are two and four corner maxima respectively. After isolation, individual uptake and compatibility coefficients evolve on independent seeded streams.

For an example of modal stability, see results/demonstration/B_predation/equations/Punk_shit.txt and spectral/stage_000. At the homogeneous interior root approximately (0.736187,0.0190373,0.0754475,0.587234), the k=1 eigenvalues are −0.153204, −0.047190 ± 0.188098i, and −0.934500. Eigenvector columns and residuals are in the corresponding NPZ and CSV. In the 1D B study the final L² errors are 7.80e−12 and 2.31e−13 for step limits 0.08 and 0.04 relative to 0.02, and 1.38e−2, 4.74e−5, 6.64e−9 for cutoffs 3,6,12 relative to 24.
