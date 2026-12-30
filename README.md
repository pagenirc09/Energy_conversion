# Energy Conversion in Relativistic Jets

Data and plotting code for the time evolution of particle kinetic energy and electromagnetic energy density in global three-dimensional particle-in-cell (PIC) simulations of relativistic jets.

This repository accompanies Figure 10 of:

> **Pageni, R. C., Nishikawa, K., Meli, A., Duțan, I., Frederiksen, J. T., Köhn, C., MacDonald, N. R., & Mizuno, Y. (2027).**
> "Impact of the Initial Lorentz Factor on Kinetic Instabilities, Magnetic-field Evolution, and Particle Acceleration in Relativistic Jets."
> *The Astrophysical Journal*, 1014, 47. [doi:10.3847/1538-4357/aec69f](https://doi.org/10.3847/1538-4357/aec69f)

## Overview

A cylindrical relativistic jet carrying an initial toroidal magnetic field is continuously injected into an ambient plasma. Kinetic instabilities at the jet–ambient interface and inside the jet (the Weibel, kinetic Kelvin–Helmholtz, and mushroom instabilities) generate electromagnetic fields and energize particles.

The datasets here follow that process in four simulations, covering two plasma compositions and two initial Lorentz factors (γ₀ = 10 and 15). For each run they give:

- **⟨K⟩<sub>jet</sub>**: average kinetic energy of the jet particles
- **⟨K⟩<sub>amb</sub>**: average kinetic energy of the ambient particles
- **⟨E²⟩ + ⟨B²⟩**: volume-averaged electromagnetic energy density

| Electron–positron jet (Figure 10a) | Electron–ion jet (Figure 10b) |
| :---: | :---: |
| ![Energy evolution in the electron–positron jet](pair_K_EB2_x300_650/pair_K_EB2_gamma10_15_x300_650.png) | ![Energy evolution in the electron–ion jet](eion_K_EB2_x300_650/eion_K_EB2_gamma10_15_x300_650.png) |

Solid lines show γ₀ = 10 and dotted lines show γ₀ = 15. The shaded band marks t = 400–700 ω<sub>pe</sub><sup>−1</sup>. Kinetic energies use the left axis and the electromagnetic energy density uses the right axis.

## Main trends

- Between t = 400 and 700 ω<sub>pe</sub><sup>−1</sup>, ⟨E²⟩ + ⟨B²⟩ and ⟨K⟩<sub>amb</sub> increase while ⟨K⟩<sub>jet</sub> decreases. This is consistent with the transfer of jet kinetic energy to electromagnetic fields and ambient particles through the developing instabilities.
- Over the same interval, the electromagnetic energy density grows more rapidly for γ₀ = 10 than for γ₀ = 15 in both compositions, indicating stronger early instability-driven field growth at the lower Lorentz factor.
- In the electron–positron jet, the electromagnetic energy density for γ₀ = 15 overtakes that for γ₀ = 10 after t ≈ 850 ω<sub>pe</sub><sup>−1</sup>.

See the [article](https://doi.org/10.3847/1538-4357/aec69f) for the full analysis.

## Repository contents

| Folder | Simulation | Article panel |
| --- | --- | --- |
| [`pair_K_EB2_x300_650/`](pair_K_EB2_x300_650/) | Electron–positron (e<sup>±</sup>) jet, mass ratio 1 | Figure 10(a) |
| [`eion_K_EB2_x300_650/`](eion_K_EB2_x300_650/) | Electron–ion (e<sup>−</sup>–i<sup>+</sup>) jet, m<sub>i</sub>/m<sub>e</sub> = 4 | Figure 10(b) |

Each folder contains a data table, a Python plotting script, the resulting figure in PNG and PDF, the source figures used for digitizing, and a README with details specific to that dataset.

The Fortran and Python programs that compute particle kinetic energy from the simulation output are in [`kinetic_energy_code/`](kinetic_energy_code/).

## Simulations and analysis volume

| Parameter | Value |
| --- | --- |
| Code | TRISTAN-MPI |
| Grid | 1285 × 797 × 797 cells |
| Jet injection | x/Δ = 100, propagating along +x |
| Jet radius | 100 Δ |
| Initial Lorentz factor | γ₀ = 10 and 15 |
| Analysis volume | x/Δ = 300–650, y/Δ = 256–506, z/Δ = 256–506 |
| Time range | t = 400–1000 ω<sub>pe</sub><sup>−1</sup>, in steps of 100 |

Δ is the grid spacing and ω<sub>pe</sub> is the electron plasma frequency. In each run the jet and the ambient plasma have the same composition.

## Data format

Both tables are whitespace-separated text files. Lines starting with `#` are comments, and the last comment line holds the column names. Energies are in simulation code units.

| Column | Description |
| --- | --- |
| `nst` | Output snapshot index (4–10) |
| `time` | Simulation time in units of ω<sub>pe</sub><sup>−1</sup> (t = 100 × `nst`) |
| `K_amb_g10`, `K_amb_g15` | ⟨K⟩<sub>amb</sub> for γ₀ = 10 and 15 |
| `K_jet_g10`, `K_jet_g15` | ⟨K⟩<sub>jet</sub> for γ₀ = 10 and 15 |
| `EB2_g10`, `EB2_g15` | ⟨E²⟩ + ⟨B²⟩ for γ₀ = 10 and 15 |

⟨K⟩ is formed as the sum of the mean kinetic energies of the two species, ⟨K⟩<sub>e</sub> + ⟨K⟩<sub>p</sub> (or ⟨K⟩<sub>i</sub>), with an electron mass of 0.12 in code units. The folder READMEs give the details for each dataset.

## Reproducing the figures

The scripts require Python 3 with NumPy and Matplotlib.

```bash
git clone https://github.com/pagenirc09/Energy_conversion.git
cd Energy_conversion
pip install -r requirements.txt

python3 pair_K_EB2_x300_650/plot_pair_K_EB2_x300_650.py
python3 eion_K_EB2_x300_650/plot_eion_K_EB2_x300_650.py
```

Each script writes a PNG and a PDF next to itself. To load a table directly:

```python
import numpy as np

path = "pair_K_EB2_x300_650/pair_K_EB2_gamma10_15_x300_650.txt"
with open(path) as fh:
    names = [line for line in fh if line.startswith("#")][-1][1:].split()
data = np.genfromtxt(path, names=names)
print(data["time"], data["EB2_g10"])
```

## Notes on the data

**Scaling of ⟨K⟩<sub>amb</sub>.** The tables store unscaled values. In the figures, ⟨K⟩<sub>amb</sub> is multiplied by 30 (electron–positron) or 150 (electron–ion) so that it is visible on the same axis as ⟨K⟩<sub>jet</sub>. The same factors were used for the ⟨K⟩<sub>amb</sub> curves in Figure 10 of the article. The legends here show the factor, and `--amb-scale` changes it.

**Approximate values.** Several columns were digitized from figures because the original numeric output was not available when this repository was assembled.

| Dataset | Original numeric values | Digitized (approximate) |
| --- | --- | --- |
| Electron–positron | None | All six columns |
| Electron–ion | `K_amb_g10`, `K_amb_g15`, `K_jet_g10` | `K_jet_g15`, `EB2_g10`, `EB2_g15` |

The figures in this repository were regenerated from these tables, so their styling differs slightly from the published figure.

## Citation

If you use these data or scripts, please cite the article:

```bibtex
@article{Pageni2027,
  author  = {Pageni, Ram Chandra and Nishikawa, Kenichi and Meli, Athina and
             Du{\c{t}}an, Ioana and Frederiksen, Jacob Trier and K{\"o}hn, Christoph and
             MacDonald, Nicholas R. and Mizuno, Yosuke},
  title   = {Impact of the Initial Lorentz Factor on Kinetic Instabilities,
             Magnetic-field Evolution, and Particle Acceleration in Relativistic Jets},
  journal = {The Astrophysical Journal},
  year    = {2027},
  volume  = {1014},
  number  = {1},
  pages   = {47},
  doi     = {10.3847/1538-4357/aec69f}
}
```

## Acknowledgments

The simulations were performed with TRISTAN-MPI on the Frontera supercomputer at the Texas Advanced Computing Center (TACC) under allocation AST23035. The plots were made with [Matplotlib](https://matplotlib.org) and [NumPy](https://numpy.org). Full acknowledgments are given in the article.
