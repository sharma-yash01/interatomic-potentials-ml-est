# Materials methods

## Material and prediction task

SiC is relevant to high-temperature components, electronics and irradiation environments. Its polytypes share composition but differ in layer stacking. The dataset supplies multiple polytypes and disordered configurations; the physical tests here use cubic 3C-SiC.

MACE predicts configuration energies using an equivariant atomistic network. Forces follow from energy derivatives with respect to atomic positions, and stresses from deformation derivatives. The two baselines use random initialization and full-parameter fine tuning of MACE-MP-0b2 medium, respectively. See the [MACE paper](https://arxiv.org/abs/2206.07697) and [training documentation](https://mace-docs.readthedocs.io/en/latest/guide/training.html).

## Prediction metrics

Energy error is the total-energy difference divided by atom count; its RMSE/MAE averages over configurations. Force RMSE/MAE pools all Cartesian atomic-force components. Stress RMSE pools full 3×3 tensor components. We report overall values and twelve configuration-group breakdowns. Both routes use the same evaluator convention and float64 inference.

## Physical calculations

| Calculation | Protocol | Measurements |
| --- | --- | --- |
| Equilibrium and elasticity | Relaxed 3C crystal; strain amplitudes 0.002, 0.004 and 0.008; equation-of-state volumes | Lattice constant, elastic tensor, bulk modulus and strain sensitivity |
| Short MD | Periodic 216-atom 3C; 300/1,000 K; 5 ps NVT then 10 ps NVE; 0.5 fs timestep | Initial stability and thermodynamic histories |
| Long NVE | 100 ps at each temperature; 0.5 fs timestep | Energy drift/excursion, coordination and minimum atomic separation |
| Timestep sensitivity | 10 ps at 0.25 fs from the same saved geometry/velocities | Comparison with the first 10 ps of the 0.5 fs trajectory |
| Thermal expansion | ASE isotropic MTK NPT at 1 bar; 293.15, 573.15, 873.15 and 1,273.15 K; two seeds each; 10 ps equilibration plus 40 ps production | Lattice-versus-temperature curve, mean expansion coefficient and sampling variation |
| Neutral defects | 23 starting configurations in 216-, 512- and 1,000-atom pristine hosts | Relaxation, formation energies where references converge, relative ordering, binding and balanced energy combinations |

LAMMPS integrates the constant-volume MD tests through the MACE ASE-calculator force/energy/virial interface. A 100-step ASE/LAMMPS agreement check precedes those measurements. ASE performs static relaxation, elasticity and constant-pressure thermal sampling. Trajectories are saved for OVITO, with preview generation when video dependencies are available.

The 3C starting cell is the authors' eight-atom unit cell repeated 3×3×3, then relaxed for each potential. Defect starts use the author-derived TGAP structures and local displacements embedded once in each host size; the entire defective cell is not periodically multiplied to create multiple defects.

Defect force tolerances are 0.001 eV/Å, with 0.0001 eV/Å checks in the smallest host. Pristine/elemental reference relaxations have their own convergence checks. Final topology is inspected because a nominal starting defect can transform. Antisite and Frenkel sums describe separated defects; the divacancy calculation gives a binding energy.

## Physical references

Lattice and bulk-modulus targets use the training paper's PBEsol values. Elastic constants also use independent raw PBEsol calculations from Pizzagalli, with experimental measurements available as a separate comparison. Thermal expansion uses the Li–Bradt experimental interval mean over 20–1,000 °C.

Defect combinations use Table 4 of the pinned TGAP v1 paper, calculated at PBE. Their functional and structural-reference differences from the PBEsol-trained models remain explicit. Balanced combinations cancel elemental chemical potentials; they do not cancel differences between density functionals. Stable NVE dynamics tests numerical consistency, not agreement with DFT.

The packaged protocols retain the original numerical settings and scientific Python routines. Packaging changes model/output paths and script-hash lists to make execution self-contained; it does not replace the recorded baseline measurements. References and source attribution are listed in [REFERENCES.md](../REFERENCES.md).
