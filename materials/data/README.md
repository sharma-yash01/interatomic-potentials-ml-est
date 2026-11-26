# Data

The source is the [Stojanović et al. SiC dataset](https://doi.org/10.5286/edata/973), with Quantum ESPRESSO/PBEsol energies, forces and stresses. Multiatom structures contain 2–288 atoms and cover crystalline/disordered configurations associated with 2H, 3C, 4H, 6H, 8H and 9R SiC.

| Partition | Multiatom configurations | Additional atomic references |
| --- | ---: | ---: |
| Training | 8,716 | 2 |
| Validation | 1,252 | 0 |
| Fixed evaluation benchmark | 2,557 | 0 |

Duplicate recorded geometries were grouped before partitioning; 133 repeated rows were omitted. The split preserves representation by polytype and crystalline/disordered group, and retains all published test geometries in the benchmark. Consequently, some small groups have test fractions above 20%. Detailed counts are in [data-split.csv](../results/data-split.csv).

Training updates model parameters; validation selects checkpoints. The fixed benchmark remains excluded from weight fitting and is reused for comparing potentials. Distinct frames may remain correlated because complete trajectory identifiers were unavailable.

## Reconstruct the exact files

From `materials/`:

```bash
python scripts/fetch_data.py --download
```

Or reuse an existing source archive:

```bash
python scripts/fetch_data.py --archive /path/to/SiC_polytype_melting_MACE_data.tar.gz
```

The script verifies the archive, reads only the three named XYZ members, restores the committed membership lists in their original order, and verifies the prepared-file SHA256 values. It preserves atomic coordinates and reference-label bytes. Large generated XYZ files are reconstructed locally; the membership lists, source URL and hashes are committed. The training XYZ exceeds GitHub's individual-file limit.

The two one-atom training entries contain isolated carbon and silicon reference calculations. Defect evaluation templates are a separate, external PBE structure source; they are not added to training.

Energies use eV, forces eV/Å, cell lengths Å and stress eV/Å³ in ASE convention. [source.json](source.json) and the [split manifest](partitions/sic-stratified-v1/manifest.json) identify the exact data version.
