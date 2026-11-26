# Baseline training recipes

These YAML files preserve the original initial recipes and their historical epoch-limit continuations. Paths are relative to `materials/`.

| Setting | Scratch | Fine tuning |
| --- | --- | --- |
| Starting model | Random initialization | MACE-MP-0b2 medium |
| Initial learning rate | 0.01 | 0.001 |
| Batch size | 4 | 4 |
| Initial energy / force / stress weights | 1 / 100 / 1 | 1 / 100 / 1 |
| Cutoff | 5 Å | 5 Å |
| Configured interactions | 2 | 2 |
| Configured hidden irreps | 128x0e + 128x1o | 128x0e + 128x1o |
| EMA decay | 0.99 | 0.999 |
| Gradient clipping | 10 | 1 |
| Selected baseline epoch | 443 | 1,014 |

The foundation checkpoint determines the fine-tuned architecture. Configured settings and the exact supplied model exports are retained separately. Fine tuning adapts PBE(+U)-pretrained weights against the target PBEsol labels.

Start a new scratch run using `python scripts/train.py --config configs/mace/scratch-ground-zero-v2.yaml`. Fine-tuning initialization is shown in the running guide. Initial configurations allow 300 epochs; the other YAMLs preserve the baseline's subsequent best-checkpoint restart convention. A continuation requires the preceding run's checkpoint; changing the YAML alone does not reproduce the complete training history.

The supplied training entry point applies the recorded, source-verified single-process early-stopping correction for MACE 0.3.16. Selected epochs identify the supplied baseline exports; they are not proposed fixed epoch counts for a new method.
