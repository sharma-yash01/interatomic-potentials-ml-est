# Example trajectory

The movie pairs the atomic trajectory with its measured temperature, synchronized frame by frame.

The scratch-trained potential simulates 216-atom 3C-SiC after preparation at 300 K: 10 ps, following 5 ps NVT equilibration, with a 0.5 fs integration timestep.

https://github.com/user-attachments/assets/0542e890-c069-4ec6-8cd1-e39d9e13263d

- [Movie with temperature trace](scratch-300K-temperature.mp4)
- [OVITO-readable sampled trajectory](scratch-300K-sampled.xyz): 11 original saved frames, every 1 ps from 0 to 10 ps
- [Thermodynamic history](scratch-300K-short-nve-thermodynamics.csv)

This is the 10 ps screening trajectory. The separate 100 ps stability measurements are reported in the [baseline results](../docs/results.md).
