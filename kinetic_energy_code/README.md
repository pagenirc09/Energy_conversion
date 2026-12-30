# Kinetic energy code

Fortran and Python programs that compute the kinetic energy of jet and ambient particles inside a 3D box from TRISTAN-MPI particle output.

| File | Language | Description |
| --- | --- | --- |
| `dEkinJetE18aRn.f` | Fortran | Sums kinetic energy and counts particles for all four species over a range of snapshots |
| `ken_jet_K_avg_box.py` | Python | Same calculation, with the box, species, and masses set on the command line |

> **Set the box before running.** Both programs default to x/Δ = 200–600. The datasets in this repository use x/Δ = 300–650. The default y and z range, 256–506, already matches.

## Method

For every particle with `xmin < x ≤ xmax`, `ymin ≤ y ≤ ymax`, and `zmin ≤ z ≤ zmax`:

```
v² = (u² + v² + w²) / c²
γ  = 1 / sqrt(1 − v²)
K  = m (γ − 1)
```

Here c = 1 and the electron mass is m<sub>e</sub> = 0.12 in code units. Particles with v² ≥ 1 are skipped. The mean for one species is the summed kinetic energy divided by the number of selected particles.

The values in this repository add the means of the two species:

```
<K>_jet = <K>(lecj) + <K>(ionj)
<K>_amb = <K>(lecs) + <K>(ions)
```

## Input files

Each snapshot `NNN` (for example `004` for t = 400 ω<sub>pe</sub><sup>−1</sup>) needs four files. These simulation outputs are not included in the repository.

| File | Species |
| --- | --- |
| `lecj_NNN` | Jet electrons |
| `ionj_NNN` | Jet positrons or ions |
| `lecs_NNN` | Ambient electrons |
| `ions_NNN` | Ambient positrons or ions |

Each file is Fortran unformatted sequential data with seven records: the particle count N (integer), followed by x, y, z, u, v, and w (N single-precision values each).

## Masses

| Dataset | `mass_e` / `me` | `mass_i` / `mi` |
| --- | --- | --- |
| Electron–positron, ⟨K⟩<sub>jet</sub> and ⟨K⟩<sub>amb</sub> | 0.12 | 0.12 |
| Electron–ion, ⟨K⟩<sub>jet</sub> | 0.12 | 0.48 |
| Electron–ion, ⟨K⟩<sub>amb</sub> | 0.12 | 0.12 |

The electron–ion settings follow the conventions described in the [electron–ion README](../eion_K_EB2_x300_650/README.md).

## Python

```bash
for s in lecj ionj lecs ions; do
  python3 ken_jet_K_avg_box.py --data-dir /path/to/particles \
    --nst 4 10 --xmin 300 --xmax 650 --species $s \
    --mass-e 0.12 --mass-i 0.12 --outdir K_out --no-plot
done
```

This writes `K_out/ken_K_<species>_gamma_m1_xyz.txt` for each species. Add the `avg_K` columns of the two jet species to get ⟨K⟩<sub>jet</sub>, and of the two ambient species to get ⟨K⟩<sub>amb</sub>. The combined options `--species jet`, `ambient`, and `all` return a single average over all selected particles, which is a different quantity.

| Option | Default | Meaning |
| --- | --- | --- |
| `--data-dir` | `.` | Directory containing the particle files |
| `--outdir` | `evo_output_ken_K_avg` | Output directory |
| `--nst START END` | `4 10` | Range of snapshots |
| `--xmin`, `--xmax` | `200`, `600` | x range |
| `--ymin`, `--ymax`, `--zmin`, `--zmax` | `256`, `506` | y and z ranges |
| `--species` | `jet` | `lecj`, `ionj`, `lecs`, `ions`, `jet`, `ambient`, or `all` |
| `--mass-e`, `--mass-i` | `0.12` | Particle masses |
| `--no-plot` | off | Skip the diagnostic plot |

Keep the default `--formula gamma_m1`. The alternative `ken-fortran` reproduces an earlier draft formula and is not used for these datasets.

## Fortran

Edit these settings in `dEkinJetE18aRn.f` before compiling:

| Lines | Setting | Value in file | For these datasets |
| --- | --- | --- | --- |
| 122–123 | `xlmin`, `xlmax` | 200, 600 | 300, 650 |
| 131 | `mi` | 0.12 | See the mass table above |
| 135 | `do ix = 1, 10` | Snapshots 1–10 | `do ix = 4, 10` |

Compile with a Fortran compiler and run in the directory that holds the particle files:

```bash
gfortran -O2 dEkinJetE18aRn.f -o dEkinJetE18aRn
cd /path/to/particles
/path/to/dEkinJetE18aRn
```

The program allocates about 1.4 GB of static arrays. Snapshots with a missing input file are skipped.

Output:

- `dwriteot`: log with the summed kinetic energy and particle count for each of the four species. Divide each sum by its count to get the species mean.
- `energy_evolution.dat`: `nst`, `Etot`, `Nparticles`, and `Etot/N` combined over all four species.

The per-species table [`raw_K_gamma10_x300_650.txt`](../eion_K_EB2_x300_650/raw_K_gamma10_x300_650.txt) uses the same variable names and was written by a later version of this program that tabulates those quantities directly.
