# Methods

[Study overview](../README.md) · [Results](results.md)

## Material and reference data

The materials objective is to improve a SiC potential relative to the baseline models, focusing on defect energetics. Prediction benchmarks and physical calculations measure the resulting model behavior.

SiC polytypes share chemical composition but differ in layer stacking. We use the public Stojanović et al. dataset, containing Quantum ESPRESSO/PBEsol energies, atomic forces and stresses for crystalline and disordered configurations associated with 2H, 3C, 4H, 6H, 8H and 9R SiC. Multiatom configurations contain 2–288 atoms. Physical tests focus on cubic 3C-SiC. [[5]](../REFERENCES.md#ref-5)

The fixed partitions contain 8,716 multiatom training configurations plus two isolated-atom energy references, 1,252 validation configurations and 2,557 benchmark configurations. [Dataset details](../data/README.md)

## MACE baselines

MACE uses an equivariant atomistic network to predict total energy. Forces are energy derivatives with respect to atomic positions; stresses follow from deformation derivatives. We compare random initialization with full-parameter fine tuning of MACE-MP-0b2 medium. [[4]](../REFERENCES.md#ref-4)

| Setting | From scratch | Fine tuning |
| --- | --- | --- |
| Initialization | Random | MACE-MP-0b2 medium |
| Selected checkpoint epoch | 443 | 1,014 |
| Interaction layers | 2 | 2 |
| Cutoff | 5 Å | 5 Å |
| Hidden channels | 128 scalar + 128 vector | 128 scalar + 128 vector |
| Batch size | 4 | 4 |
| Initial learning rate | 0.01 | 0.001 |
| Initial energy / force / stress loss weights | 1 / 100 / 1 | 1 / 100 / 1 |
| EMA decay | 0.99 | 0.999 |
| Gradient clipping | 10 | 1 |

Validation loss selects the checkpoints. Each route has one training seed; optimization settings differ, so this comparison establishes two baselines rather than isolating initialization alone. Fine tuning adapts a PBE(+U)-pretrained potential to the PBEsol reference data.

## Prediction evaluation

Both models are scored on the same 2,557 configurations using float64 inference. Energy errors are normalized by atom count and averaged over configurations. Force errors pool Cartesian atomic-force components; stress errors pool the full 3×3 tensor components. Results include overall RMSE and MAE, plus breakdowns by the twelve crystalline/disordered polytype groups.

## Atomistic calculations

| Calculation | System and conditions | Quantities evaluated |
| --- | --- | --- |
| Equilibrium and elasticity | Relaxed 3C-SiC; strain amplitudes 0.002, 0.004 and 0.008; equation-of-state volumes | Lattice constant, elastic constants and bulk modulus |
| Short MD | Periodic 216-atom 3C-SiC at 300 and 1,000 K; 5 ps NVT followed by 10 ps NVE; 0.5 fs timestep | Initial stability and thermodynamic evolution |
| Long MD | 100 ps NVE at each temperature; 0.5 fs timestep | Energy conservation, coordination and atomic separation |
| Timestep check | 10 ps at 0.25 fs from the same initial geometry and velocities | Sensitivity to integration timestep |
| Thermal expansion | NPT at 1 bar and 293.15, 573.15, 873.15 and 1,273.15 K; two velocity seeds per temperature; 10 ps equilibration + 40 ps production | Lattice expansion and sampling variation |
| Neutral defects | 23 starting configurations in 216-, 512- and 1,000-atom pristine hosts | Relaxed structures, relative defect energies, binding and cell-size sensitivity |

LAMMPS integrates the constant-volume MD tests using energies, forces and virials supplied by MACE through its ASE calculator. A 100-step comparison checks agreement with ASE integration. Static relaxation, elasticity and constant-pressure thermal sampling use ASE directly. [[9]](../REFERENCES.md#ref-9), [[10]](../REFERENCES.md#ref-10)

The 216-atom starting crystal repeats the source dataset's eight-atom 3C unit cell 3×3×3, followed by relaxation with each potential. Defect configurations derive from the TGAP dataset, with the local defect displacement embedded once in each host size. Defect relaxation uses a 0.001 eV/Å force tolerance, with 0.0001 eV/Å checks in the smallest host. Final structures are inspected for changes in defect identity.

### Defect structures

[Illustrated defect types and notation](defects.md)

![Pristine SiC and local atomic environments around two vacancies and a carbon antisite.](../results/figures/sic-defect-environments.png)

*Local views of the pristine crystal and defect starting geometries. Gold: silicon; blue: carbon. Defect coordinates derive from the TGAP structure dataset. [[3]](../REFERENCES.md#ref-3)*

## Literature comparisons

Lattice and bulk-modulus references are PBEsol calculations from the training study. [[5]](../REFERENCES.md#ref-5) Elastic constants use independent raw PBEsol values from Pizzagalli. [[6]](../REFERENCES.md#ref-6) Mean thermal expansion is compared with the Li–Bradt experimental result over 20–1,000 °C. [[7]](../REFERENCES.md#ref-7)

Defect comparisons use PBE values from TGAP v1, Table 4. [[3]](../REFERENCES.md#ref-3) Balanced energy combinations cancel elemental chemical potentials, while PBE/PBEsol method differences remain. Antisite and Frenkel sums describe separated defects; divacancy binding compares bound and separated vacancies.

[Scientific references](../REFERENCES.md)

For individual neutral silicon vacancies, Herrero et al. supplies a closer Quantum ESPRESSO/PBEsol reference. Chen et al. supplies an additional intrinsic-defect comparison using PBE-D3. These sources complement the broader TGAP PBE reference set. [[11]](../REFERENCES.md#ref-11), [[12]](../REFERENCES.md#ref-12)
