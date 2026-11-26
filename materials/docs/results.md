# Baseline results

These measurements belong to the two original saved models included in this module.

## Prediction benchmark

| Quantity | Scratch | Fine tuned |
| --- | ---: | ---: |
| Energy RMSE (meV/atom) | 4.748 | 2.944 |
| Energy MAE (meV/atom) | 3.672 | 2.198 |
| Force RMSE (eV/Å) | 0.1269 | 0.1274 |
| Force MAE (eV/Å) | 0.0716 | 0.0723 |
| Stress RMSE (meV/Å³) | 3.631 | 1.945 |

The fine-tuned baseline has lower energy and stress RMSE in all twelve configuration groups. Overall force errors are similar, with group-dependent differences.

![Force RMSE is much higher in disordered than in most crystalline configuration groups.](../results/figures/force-errors-by-group.png)

## Equilibrium, elastic and thermal properties

| Quantity | Scratch | Fine tuned | Reference |
| --- | ---: | ---: | --- |
| Lattice constant (Å) | 4.36439 | 4.35924 | 4.358; training-paper PBEsol |
| C11 (GPa) | 376.38 | 385.21 | 390.9; independent raw PBEsol |
| C12 (GPa) | 150.82 | 152.03 | 138.0; independent raw PBEsol |
| C44 (GPa) | 236.95 | 237.09 | 243.4; independent raw PBEsol |
| Bulk modulus (GPa) | 226.01 | 229.76 | 222.51; training-paper PBEsol |
| Mean expansion (10⁻⁶ K⁻¹) | 5.647 | 5.575 | 4.45; experiment, 20–1,000 °C |

Physical improvements are mixed: fine tuning brings the lattice constant and C11 closer to the selected PBEsol references, while the bulk modulus and C12 move farther away. Both expansion coefficients exceed the experimental interval mean.

## Molecular dynamics

Both baselines completed 100 ps NVE at 300 and 1,000 K, with mean Si–C coordination approximately four.

| Temperature | Scratch maximum energy departure (meV/atom) | Fine tuned (meV/atom) |
| --- | ---: | ---: |
| 300 K | 0.00791 | 0.00850 |
| 1,000 K | 0.02198 | 0.01994 |

## Defect comparisons

The table uses the 1,000-atom pristine host. Reference values are the specified PBE combinations from TGAP v1 Table 4; model training uses PBEsol. Nominal labels identify starting structures, and final relaxed identities must be checked.

| Energy combination (eV) | Scratch | Fine tuned | PBE reference |
| --- | ---: | ---: | ---: |
| Si interstitial energy gap | 2.316 | 1.865 | -0.090 |
| C110 − C100 dumbbell gap | 0.266 | 0.011 | 0.350 |
| Separated antisite sum | 9.085 | 8.639 | 7.270 |
| Separated C Frenkel sum | 8.306 | 7.657 | 10.990 |
| Separated Si Frenkel sum | 16.238 | 16.376 | 16.090 |
| Divacancy binding | 2.640 | 1.406 | 4.590 |

Individual formation energies are retained in the [relaxation table](../results/defect-relaxations.csv), including blank values when elemental references did not pass convergence. The balanced combinations above remain available without those reference contributions.

## Machine-readable evidence

The [results directory](../results) includes overall/group metrics, both per-configuration prediction tables, physical and MD summaries, all three defect sizes, and the two model identities. Figures are regenerated from these committed tables. The results establish a measured baseline for subsequent methods; they do not demonstrate a completed computational extension.
