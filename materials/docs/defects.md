# Defect structures in SiC

[Study overview](../README.md) · [Methods](methods.md) · [Defect-energy results](results.md#defect-comparisons)

## What changes in the crystal?

![Schematic lattice-site diagrams for six defect types.](../results/figures/sic-defect-types.png)

Gold denotes silicon and blue denotes carbon. The diagrams illustrate occupancy changes; our calculations use three-dimensional 3C-SiC structures.

| Defect | Atomic change | Examples in our calculations |
| --- | --- | --- |
| Vacancy | One atom is removed from its lattice site | V_C and V_Si |
| Interstitial | An extra atom occupies a position between the regular lattice sites | Carbon and silicon tetrahedral or hexagonal interstitials |
| Antisite | One element occupies the other element's lattice site | C_Si is carbon on a silicon site; Si_C is silicon on a carbon site |
| Divacancy | Adjacent silicon and carbon sites are vacant | D_vac |
| Dumbbell interstitial | Two nearby atoms occupy the region around one lattice site | Carbon and silicon dumbbells with different orientations |
| Frenkel pair | A vacancy and an interstitial of the same element are created | Carbon or silicon vacancy–interstitial combinations |

A dumbbell is one type of interstitial. A Frenkel pair combines a vacancy with an interstitial and preserves the total number of atoms.

## Actual starting structures

![Local neighborhoods from the pristine crystal and the vacancy and antisite structures used in the calculations.](../results/figures/sic-defect-environments.png)

These are local views of the starting coordinates used in the relaxation study. The defect structures derive from the TGAP dataset. [[3]](../REFERENCES.md#ref-3)

## Reading the comparison figure

| Plotted quantity | Structures being compared |
| --- | --- |
| Si interstitial gap | A silicon dumbbell versus a tetrahedral silicon interstitial |
| C110 − C100 dumbbell gap | Carbon dumbbells oriented along the [110] and [100] crystal directions |
| Separated antisite sum | One C_Si defect plus one Si_C defect |
| Separated carbon Frenkel sum | One carbon vacancy plus one carbon interstitial |
| Separated silicon Frenkel sum | One silicon vacancy plus one silicon interstitial |
| Divacancy binding | Neighboring Si–C vacancies compared with the two vacancies calculated separately |

The separated sums use independently calculated defects. The Frenkel drawing illustrates the defect types involved; it does not specify the separation used in those energy sums.
