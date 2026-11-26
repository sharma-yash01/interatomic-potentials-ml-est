# Defect modeling in silicon carbide

<sub>Daniela Dantas Quintana · Yashaswi Sharma</sub>

---

## Materials motivation

SiC-based materials are used in high-temperature aircraft components and in the protective coatings of TRISO nuclear fuel particles. These applications illustrate the importance of reliable material behavior under demanding thermal and irradiation conditions. [[1]](#ref-1), [[2]](#ref-2)

| High-temperature components | Nuclear-fuel coatings |
| :---: | :---: |
| <img src="images/applications/sic-turbine-guide-vane.jpg" height="280" alt="NASA turbine engine guide vane made using advanced silicon carbide materials"> | <img src="images/applications/triso-fuel-particle.jpg" height="280" alt="Colorized cross-section of a TRISO fuel particle with its protective coating layers"> |
| SiC-based turbine guide vane. Credit: NASA. [[1]](#ref-1) | TRISO fuel particle containing a SiC coating. Credit: U.S. DOE. [[2]](#ref-2) |

Irradiation can create atomic defects whose stability and interactions influence how damage evolves. Predicting defect energetics reliably is therefore an important requirement for atomistic models of SiC. Published work documents discrepancies between existing potentials and quantum-mechanical defect calculations. [[3]](#ref-3)

Machine learning interatomic potentials (MLIPs) approximate quantum-mechanical energies and forces at a cost that allows larger atomistic simulations. For this application, a useful potential must describe defective environments as well as the pristine crystal. [[4]](#ref-4)

## Objective

**Develop a SiC potential that improves on the baseline models, with particular attention to defect energetics.**

Model and training changes will be assessed using energy, force and stress prediction errors together with physical-property calculations. Defect stability and binding provide the main materials targets; elasticity, thermal expansion and molecular dynamics supply additional checks of physical behavior.

## Baseline models

Two MACE potentials establish the starting point. [[4]](#ref-4)

| Baseline | Initialization | Selected epoch |
| --- | --- | ---: |
| From scratch | Random | 443 |
| Fine tuned | MACE-MP-0b2 medium | 1,014 |

The common training dataset contains PBEsol energies, forces and stresses for crystalline and disordered SiC across six polytypes, with 2–288 atoms per multiatom configuration. [[5]](#ref-5) Both baselines are evaluated on the same **2,557-configuration benchmark**. Physical calculations focus on **cubic 3C-SiC**.

[Dataset](data/README.md) · [Baseline training and calculation methods](docs/methods.md)

## Defect energetics: starting results

We relax vacancies, interstitials, antisites and vacancy clusters, examining defect energy differences, binding and stability ordering. Calculations use three host sizes to assess sensitivity to periodic images. [[3]](#ref-3)

![Six schematic illustrations explaining vacancies, interstitials, antisites, divacancies, dumbbell interstitials and Frenkel pairs.](results/figures/sic-defect-types.png)

[Defect types, notation and actual atomic structures](docs/defects.md)

![Six defect-energy comparisons for the scratch-trained and fine-tuned SiC baselines against published PBE calculations.](results/figures/defect-energy-comparisons.png)

*Results use 1,000-atom pristine hosts. The published defect references use PBE, while our models are trained on PBEsol data; this method difference remains part of the comparison. [[3]](#ref-3)*

The baselines show property-dependent differences from the literature values. For example, divacancy binding is 2.640 eV for scratch and 1.406 eV for fine tuning, compared with the published 4.590 eV. [[3]](#ref-3) These measurements give concrete targets for assessing changes to the potential. A closer reference for the individual silicon vacancy is available from Herrero et al., using Quantum ESPRESSO/PBEsol. [[11]](#ref-11) The six energy combinations shown above use the broader TGAP reference set. [[3]](#ref-3)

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

https://github.com/user-attachments/assets/4b531551-0490-4aa1-9572-d15a3cf59e3c

*216-atom 3C-SiC at 300 K using the scratch-trained MACE potential. The 10 ps NVE trajectory is synchronized with its measured temperature.*

## Further details

[Methods](docs/methods.md) · [Results](docs/results.md) · [Dataset](data/README.md) · [Trained potentials](models/README.md)

## References

<a id="ref-1"></a>

**[1]** NASA (2020). SiC materials for aircraft. [Article and photograph](https://www.nasa.gov/aeronautics/nasa-develops-unique-materials-for-the-next-generation-of-aircraft/).

<a id="ref-2"></a>

**[2]** U.S. Department of Energy (2014). TRISO fuel particle. [Photograph and source information](https://commons.wikimedia.org/wiki/File:TRISO_fuel_particle.jpg).

<a id="ref-3"></a>

**[3]** Hamedani and Sand (2025). SiC-TGAP. [Paper, v1](https://arxiv.org/abs/2510.06966v1) · [Defect structures](https://doi.org/10.5281/zenodo.17182227).

<a id="ref-4"></a>

**[4]** Batatia et al. (2022). MACE. [Paper](https://arxiv.org/abs/2206.07697) · [Pretrained checkpoint release](https://github.com/ACEsuit/mace-mp/releases/tag/mace_mp_0b2).

<a id="ref-5"></a>

**[5]** Stojanović et al. (2026). SiC polytypes and melting. [Paper](https://arxiv.org/abs/2606.00403v1) · [Reference dataset](https://doi.org/10.5286/edata/973).

<a id="ref-11"></a>

**[11]** Herrero et al. (2026). Silicon vacancies in cubic SiC. [Paper, v1](https://arxiv.org/abs/2608.12967v1).

[Full reference list, including physical properties and additional defect comparisons](REFERENCES.md)

<sub>Materials calculations and baseline analysis: Daniela Dantas Quintana.</sub>
