# Electron–ion jet: kinetic and electromagnetic energy

Time evolution of ⟨K⟩<sub>jet</sub>, ⟨K⟩<sub>amb</sub>, and ⟨E²⟩ + ⟨B²⟩ for relativistic electron–ion (e<sup>−</sup>–i<sup>+</sup>) jets with initial Lorentz factors γ₀ = 10 and 15. This dataset corresponds to Figure 10(b) of [Pageni et al. (2027), ApJ, 1014, 47](https://doi.org/10.3847/1538-4357/aec69f).

- Analysis volume: x/Δ = 300–650, y/Δ = 256–506, z/Δ = 256–506
- Time range: t = 400–1000 ω<sub>pe</sub><sup>−1</sup> (`nst` = 4–10)
- Mass ratio in the simulation: m<sub>i</sub>/m<sub>e</sub> = 4

![Energy evolution in the electron–ion jet](eion_K_EB2_gamma10_15_x300_650.png)

## Files

| File | Description |
| --- | --- |
| `eion_K_EB2_gamma10_15_x300_650.txt` | Table of ⟨K⟩<sub>amb</sub>, ⟨K⟩<sub>jet</sub>, and ⟨E²⟩ + ⟨B²⟩ for both Lorentz factors |
| `raw_K_gamma10_x300_650.txt` | Per-species particle counts and kinetic energies for γ₀ = 10 |
| `plot_eion_K_EB2_x300_650.py` | Reads the combined table and draws the figure |
| `eion_K_EB2_gamma10_15_x300_650.png`, `.pdf` | Figure produced by the script |
| `source_figures/dEkin_em_t_eionjet.png` | Figure from which the approximate columns were digitized |

Column definitions for the combined table are in the [main README](../README.md#data-format).

## Usage

```bash
python3 plot_eion_K_EB2_x300_650.py                 # <K>_amb shown x150
python3 plot_eion_K_EB2_x300_650.py --amb-scale 1   # <K>_amb shown unscaled
```

## Data provenance

| Columns | Source |
| --- | --- |
| `K_amb_g10` | Original values, `eavg_amb` in `raw_K_gamma10_x300_650.txt` |
| `K_jet_g10` | Original values, computed from `raw_K_gamma10_x300_650.txt` as described below |
| `K_amb_g15` | Original numeric values |
| `K_jet_g15`, `EB2_g10`, `EB2_g15` | Approximate values digitized from `source_figures/dEkin_em_t_eionjet.png` |

## Per-species table for γ₀ = 10

| Column | Description |
| --- | --- |
| `nst` | Output snapshot index |
| `njet_e`, `njet_i` | Number of sampled jet electrons and ions in the volume |
| `namb_e`, `namb_i` | Number of sampled ambient electrons and ions in the volume |
| `ejk_jet_e`, `ejk_jet_i` | Summed kinetic energy of those jet electrons and ions |
| `ejk_amb_e`, `ejk_amb_i` | Summed kinetic energy of those ambient electrons and ions |
| `eavg_jet` | `ejk_jet_e/njet_e + ejk_jet_i/njet_i` |
| `eavg_amb` | `ejk_amb_e/namb_e + ejk_amb_i/namb_i` |

## Definition of ⟨K⟩

The energies in the per-species table are consistent with both species having been evaluated with m = 0.12 in code units. For γ₀ = 10, the combined table uses:

- `K_jet_g10` = `ejk_jet_e/njet_e + 4 × ejk_jet_i/njet_i`, which applies the ion mass m<sub>i</sub> = 0.48.
- `K_amb_g10` = `eavg_amb`, in which the ion contribution is not multiplied by 4.

These are the conventions behind the curves in the published figure. `K_jet_g15` and `K_amb_g15` have magnitudes consistent with the same two conventions.

## Relation to the published figure

- The ⟨K⟩<sub>amb</sub> curves in Figure 10(b) are 150 times the values stored here.
- `K_jet_g10` is taken from the original numeric values. It agrees with `source_figures/dEkin_em_t_eionjet.png` and lies about 0.11 above the corresponding curve in the published Figure 10(b).
