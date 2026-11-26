# SiC reference dataset

[Study overview](../README.md) · [Methods](../docs/methods.md)

The public [Stojanović et al. dataset](https://doi.org/10.5286/edata/973) provides Quantum ESPRESSO/PBEsol reference energies, forces and stresses for SiC. [[5]](../REFERENCES.md#ref-5) Multiatom structures contain **2–288 atoms**, covering crystalline and disordered configurations associated with six polytypes: **2H, 3C, 4H, 6H, 8H and 9R**.

## Fixed partitions

| Partition | Multiatom configurations | Isolated-atom references |
| --- | ---: | ---: |
| Training | 8,716 | 2 |
| Validation | 1,252 | 0 |
| Evaluation benchmark | 2,557 | 0 |

The split is stratified by polytype and crystalline/disordered group. Exact duplicate geometries are assigned to a single partition; 133 repeated rows are omitted. All published test geometries remain in the benchmark, so its fraction exceeds 20% in some small groups. [Counts by configuration type](../results/data-split.csv)

The two isolated-atom entries supply carbon and silicon reference energies. Training updates model weights, validation selects checkpoints, and the fixed benchmark compares the saved potentials and subsequent candidates. Complete trajectory identifiers were unavailable, so distinct frames may remain correlated.

Energies use eV, forces eV/Å, lengths Å and stresses eV/Å³ in ASE convention. External TGAP defect geometries are used for physical evaluation separately from this training dataset.

[Original dataset and download](https://doi.org/10.5286/edata/973) · [Dataset paper](https://arxiv.org/abs/2606.00403v1)
