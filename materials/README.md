# SiC materials baseline and physical evaluation

This module contains the materials-science contribution: a fixed SiC dataset split, two trained MACE potentials, prediction benchmarks, and atomistic evaluation scripts.

## Scientific task

Predict DFT energies, atomic forces and stresses for crystalline and disordered SiC, then evaluate the potential through elastic, defect and molecular-dynamics calculations. Training data span six polytypes; the physical baseline calculations focus on 3C-SiC.

```text
DFT-labelled configurations → scratch / fine-tuned MACE → prediction benchmark
                                                     → physical calculations
```

## Starting models

| Route | Initialization | Selected epoch |
| --- | --- | ---: |
| Scratch | Random initialization | 443 |
| Fine tuning | MACE-MP-0b2 medium | 1,014 |

Both exported potentials are included in [models](models/manifest.json). The exact training recipes and historical continuation configurations are in [configs/mace](configs/mace/README.md).

## Recorded baseline prediction results

Both models were evaluated on the same 2,557-configuration benchmark.

| RMSE | Scratch | Fine tuned |
| --- | ---: | ---: |
| Energy (meV/atom) | 4.748 | 2.944 |
| Force components (eV/Å) | 0.1269 | 0.1274 |
| Stress components (meV/Å³) | 3.631 | 1.945 |

![Fine tuning has lower baseline energy and stress RMSE, while force RMSE is similar.](results/figures/baseline-prediction-errors.png)

These are two saved models, with one training seed per route. Their optimization settings also differ; the comparison establishes starting points rather than isolating pretraining as the only variable.

## Read and run

- [Materials methods and physical tests](docs/methods.md)
- [Measured baseline results](docs/results.md)
- [Dataset and exact split reconstruction](data/README.md)
- [Environment and execution commands](docs/running.md)
- [Example MD visualization and OVITO trajectory](visualizations/README.md)
- [References](REFERENCES.md)

To regenerate the figures, run `python scripts/plot_results.py` from this directory. To evaluate an included model, first reconstruct the data and follow the prediction example in the running guide. Full MD and defect suites use CUDA; LAMMPS tests also require its Python interface.
