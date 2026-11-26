# Defect modeling in silicon carbide

<sub>Daniela Dantas Quintana · Yashaswi Sharma</sub>

---

## Materials motivation

Silicon carbide (SiC) is a candidate material for components exposed to irradiation and high temperatures. Irradiation can create atomic defects whose stability and interactions influence how damage evolves. Predicting defect energetics reliably is therefore an important requirement for atomistic models of SiC. Published work documents discrepancies between existing potentials and quantum-mechanical defect calculations. [Hamedani and Sand, 2025](https://arxiv.org/abs/2510.06966v1)

Machine learning interatomic potentials (MLIPs) approximate quantum-mechanical energies and forces at a cost that allows larger atomistic simulations. For this application, a useful potential must describe defective environments as well as the pristine crystal.

![Pristine cubic SiC and local environments around carbon and silicon vacancies and a carbon antisite.](results/figures/sic-defect-environments.png)

*Local views of the pristine crystal and defect starting structures used in our calculations. Gold: silicon; blue: carbon. Defect structures derive from the [TGAP dataset](https://doi.org/10.5281/zenodo.17182227).*

## Objective

**Develop a SiC potential that improves on the baseline models, with particular attention to defect energetics.**

Model and training changes will be assessed using energy, force and stress prediction errors together with physical-property calculations. Defect stability and binding provide the main materials targets; elasticity, thermal expansion and molecular dynamics supply additional checks of physical behavior.

## Baseline models

Two MACE potentials establish the starting point:

| Baseline | Initialization | Selected epoch |
| --- | --- | ---: |
| From scratch | Random | 443 |
| Fine tuned | MACE-MP-0b2 medium | 1,014 |

The common training dataset contains PBEsol energies, forces and stresses for crystalline and disordered SiC across six polytypes, with 2–288 atoms per multiatom configuration. Both baselines are evaluated on the same **2,557-configuration benchmark**. Physical calculations focus on **cubic 3C-SiC**.

[Dataset](data/README.md) · [Baseline training and calculation methods](docs/methods.md)

## Defect energetics: starting results

We relax vacancies, interstitials, antisites and vacancy clusters, examining defect energy differences, binding and stability ordering. Calculations use three host sizes to assess sensitivity to periodic images.

![Six defect-energy comparisons for the scratch-trained and fine-tuned SiC baselines against published PBE calculations.](results/figures/defect-energy-comparisons.png)

*Results use 1,000-atom pristine hosts. The published defect references use PBE, while our models are trained on PBEsol data; this method difference remains part of the comparison.*

The baselines show property-dependent differences from the literature values. For example, divacancy binding is 2.640 eV for scratch and 1.406 eV for fine tuning, compared with the published 4.590 eV. These measurements give concrete targets for assessing changes to the potential.

## Additional model evaluation

| Evaluation | What it measures |
| --- | --- |
| Energy, force and stress errors | Agreement with the common quantum-mechanical benchmark, overall and by configuration type |
| Lattice constant and elastic constants | Equilibrium structure and response to deformation |
| Thermal expansion | Temperature-dependent lattice response |
| Constant-energy molecular dynamics | Energy conservation and crystal stability at 300 K and 1,000 K |

Both baselines complete the 100 ps MD tests while retaining approximately fourfold Si–C coordination. The fine-tuned baseline has lower energy and stress prediction errors, but improvements across the physical properties are mixed.

[Full prediction and physical results](docs/results.md)

## Molecular dynamics visualization

[![216-atom 3C-SiC crystal simulated with the scratch-trained MACE potential.](visualizations/scratch-300K-first-frame.png)](visualizations/scratch-300K-short-nve.mp4)

[Watch the 10 ps trajectory](visualizations/scratch-300K-short-nve.mp4) · [Visualization details](visualizations/README.md)

## Further details

[Methods](docs/methods.md) · [Results](docs/results.md) · [Dataset](data/README.md) · [Trained potentials](models/README.md) · [References](REFERENCES.md)

<sub>Materials calculations and baseline analysis: Daniela Dantas Quintana.</sub>
