# Trained SiC potentials

[Study overview](../README.md) · [Training methods](../docs/methods.md) · [Measured results](../docs/results.md)

| Potential | Initialization | Selected epoch | Checkpoint |
| --- | --- | ---: | --- |
| MACE from scratch | Random | 443 | [scratch.model](scratch.model) |
| Fine-tuned MACE | MACE-MP-0b2 medium | 1,014 | [fine_tuning.model](fine_tuning.model) |

Both potentials predict SiC energies, forces and stresses. Fine tuning updates the pretrained potential's parameters using the SiC PBEsol dataset. The pretrained checkpoint is attributed to the [MACE-MP-0b2 release](https://github.com/ACEsuit/mace-mp/releases/tag/mace_mp_0b2).

[Model identifiers and checksums](manifest.json)
