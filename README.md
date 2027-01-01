# OpenMC PWR Pin-Cell Reactivity Coefficients

OpenMC model of a 2D PWR pin cell (UO2, 3.5 wt%, no boron) used to estimate the Doppler and water density reactivity coefficients. Each coefficient is the slope of a linear fit of reactivity, computed from k_inf.

![Reactivity coefficients](reactivity_coefficients.png)

| Quantity | Result |
|---|---|
| Doppler coefficient (600-1500 K) | -1.75 pcm/K |
| Water density coefficient (0.66-0.76 g/cm3) | +15100 pcm/(g/cm3) |
| Doppler at benchmark conditions (600-900 K) | -2.38 +/- 0.14 pcm/K |
| Mosteller benchmark (reference) | -2.30 +/- 0.10 pcm/K |

Hotter fuel broadens the U-238 resonances and increases neutron capture, so reactivity decreases. Lower water density reduces moderation, so reactivity also decreases: the lattice is under-moderated.

**Validation:** the Doppler coefficient is compared with the Mosteller benchmark at the same enrichment (3.1 wt%), boron (1400 ppm) and fuel temperatures, but with a slightly different pin geometry. The water density coefficient is not validated.

**Assumptions:** infinite lattice, fresh fuel, no fuel-clad gap, fixed water temperature, ENDF/B-VII.1 data.

## Run

Requires OpenMC with multi-temperature ENDF/B-VII.1 data.

```bash
python reactivity_coefficients.py
```