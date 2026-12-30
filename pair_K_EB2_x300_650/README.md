# Electron–positron jet: kinetic and electromagnetic energy

Time evolution of ⟨K⟩<sub>jet</sub>, ⟨K⟩<sub>amb</sub>, and ⟨E²⟩ + ⟨B²⟩ for relativistic electron–positron (e<sup>±</sup>) jets with initial Lorentz factors γ₀ = 10 and 15. This dataset corresponds to Figure 10(a) of [Pageni et al. (2027), ApJ, 1014, 47](https://doi.org/10.3847/1538-4357/aec69f).

- Analysis volume: x/Δ = 300–650, y/Δ = 256–506, z/Δ = 256–506
- Time range: t = 400–1000 ω<sub>pe</sub><sup>−1</sup> (`nst` = 4–10)
- Mass ratio: m<sub>p</sub>/m<sub>e</sub> = 1

![Energy evolution in the electron–positron jet](pair_K_EB2_gamma10_15_x300_650.png)

## Files

| File | Description |
| --- | --- |
| `pair_K_EB2_gamma10_15_x300_650.txt` | Table of ⟨K⟩<sub>amb</sub>, ⟨K⟩<sub>jet</sub>, and ⟨E²⟩ + ⟨B²⟩ for both Lorentz factors |
| `plot_pair_K_EB2_x300_650.py` | Reads the table and draws the figure |
| `pair_K_EB2_gamma10_15_x300_650.png`, `.pdf` | Figure produced by the script |
| `source_figures/` | Figures from which the values were digitized |

Column definitions are in the [main README](../README.md#data-format).

## Usage

```bash
python3 plot_pair_K_EB2_x300_650.py                 # <K>_amb shown x30
python3 plot_pair_K_EB2_x300_650.py --amb-scale 1   # <K>_amb shown unscaled
```

## Definition of ⟨K⟩

The magnitudes of ⟨K⟩<sub>jet</sub> are consistent with the sum of the electron and positron means, ⟨K⟩<sub>e</sub> + ⟨K⟩<sub>p</sub>, where each particle has kinetic energy m(γ − 1) and m = 0.12 in code units. At injection this gives 2.16 for γ₀ = 10 and 3.36 for γ₀ = 15, close to the values at t = 400.

## Data provenance

All six columns are approximate values digitized from the figures in `source_figures/`.

| Columns | Source figure | Estimated uncertainty |
| --- | --- | --- |
| `K_jet_g10` | `pair_gamma10.png` | ±0.003 |
| `K_amb_g10` | `pair_gamma10.png` | ±0.0002 |
| `K_jet_g15` | `pairgamma=15.png` | ±0.003 |
| `K_amb_g15` | `pairgamma=15.png` | ±0.0002 |
| `EB2_g10`, `EB2_g15` | `pair_Kjet_EB2_2026-09-03.png` | ±0.01 |

- At t = 400 and 500 the two ⟨E²⟩ + ⟨B²⟩ curves overlap. The uncertainty there is about ±0.02, and the ordering of the two curves at t = 500 cannot be resolved.
- `dEkin_em_t_pairjet.png` is an earlier rendering of the combined figure used as a cross-check. The ⟨K⟩<sub>jet</sub> values agree with it to within about 0.003.
- The ⟨K⟩<sub>amb</sub> curves in that combined figure, and in the published Figure 10(a), are 30 times the values in the single-γ₀ figures. The table stores the unscaled values.
