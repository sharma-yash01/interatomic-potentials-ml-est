# Silicon carbide interatomic potentials

**Daniela Dantas Quintana · Yashaswi Sharma**

Silicon carbide (SiC) is used in electronics and components exposed to high temperatures and irradiation. Atomistic simulations can connect its atomic structure to material properties, but their reliability depends on the interatomic potential. We compare two MACE potentials for SiC using quantum-mechanical reference data and calculations of elasticity, thermal expansion, defects and molecular dynamics.

## Research question

**How well does prediction accuracy reflect the physical behavior of a SiC potential?**

We establish two starting models: MACE trained from scratch and MACE fine tuned from a pretrained checkpoint. Both are evaluated on the same configurations and physical tests.

## Approach

```mermaid
flowchart LR
    A[SiC reference configurations] --> B[MACE from scratch]
    A --> C[Fine-tuned MACE]
    B --> D[Common evaluation]
    C --> D
    D --> E[Energy, force and stress errors]
    D --> F[Elasticity and thermal expansion]
    D --> G[Defect energetics]
    D --> H[Molecular dynamics]
```

The dataset contains PBEsol energies, forces and stresses for six SiC polytypes and disordered configurations, with 2–288 atoms per multiatom configuration. Physical calculations focus on cubic 3C-SiC. [Dataset and partitions](data/README.md) · [Methods](docs/methods.md)

## Prediction accuracy

Results on the common **2,557-configuration benchmark**:

| RMSE | From scratch | Fine tuned |
| --- | ---: | ---: |
| Energy (meV/atom) | 4.748 | 2.944 |
| Force components (eV/Å) | 0.1269 | 0.1274 |
| Stress components (meV/Å³) | 3.631 | 1.945 |

![Energy, force and stress prediction errors for the two SiC baselines.](results/figures/baseline-prediction-errors.png)

The fine-tuned baseline has lower energy and stress errors, while overall force errors are similar. These are single-seed baselines with different optimization settings as well as different initialization.

## Physical behavior

- **Elasticity:** fine tuning improves agreement for the lattice constant and C11, while C12 and the bulk modulus move farther from the selected references.
- **Thermal expansion:** both models overestimate the experimental mean expansion coefficient.
- **Molecular dynamics:** both models complete 100 ps constant-energy simulations at 300 K and 1,000 K, retaining approximately fourfold Si–C coordination.
- **Defects:** energy differences and binding energies show substantial, property-dependent differences from published calculations. These comparisons use PBE references against PBEsol-trained models.

Lower prediction errors do not yield uniform gains across the physical properties tested. The combined evaluation identifies specific targets for further model development.

[Full results and reference comparisons](docs/results.md)

## Molecular dynamics visualization

The scratch-trained potential simulating a 216-atom 3C-SiC crystal at 300 K. The preview covers the **10 ps screening trajectory**; the stability results above use separate 100 ps trajectories.

[![216-atom 3C-SiC molecular dynamics preview.](visualizations/scratch-300K-first-frame.png)](visualizations/scratch-300K-short-nve.mp4)

[Watch the trajectory](visualizations/scratch-300K-short-nve.mp4) · [Visualization details](visualizations/README.md)

## Study details

[Methods](docs/methods.md) · [Results](docs/results.md) · [Dataset](data/README.md) · [Trained potentials](models/README.md) · [References](REFERENCES.md)

Materials calculations and baseline analysis: Daniela Dantas Quintana.
