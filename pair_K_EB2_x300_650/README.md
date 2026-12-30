# Pair jet energies, gamma0 = 10 and 15, x = 300-650

Electron-positron jet. Box: x = 300-650, y,z = 256-506. Times t = 400-1000 (nst = 4-10).
Runs: paTr (gamma0 = 10) and paSr (gamma0 = 15).

## Files

- `pair_K_EB2_gamma10_15_x300_650.txt`: combined table of <K>_amb, <K>_jet and <E^2>+<B^2>.
- `plot_pair_K_EB2_x300_650.py`: reads the combined table and draws the figure.
- `pair_K_EB2_gamma10_15_x300_650.png` / `.pdf`: figure produced by the script.
- `source_figures/`: copies of the figures the values were read from.

Run with `python3 plot_pair_K_EB2_x300_650.py`. The option `--amb-scale` sets the
display factor for <K>_amb (default 30). The factor is shown in the legend.

## Data quality

All six columns are approximate. No original numeric table for the pair jet in
x = 300-650 was found, so every value was digitized from an existing figure.
Replace the columns in the table when the original values are available.

- `K_amb_g10`, `K_jet_g10`: from `~/Desktop/pair_gamma10.png`.
- `K_amb_g15`, `K_jet_g15`: from `~/Desktop/pairgamma=15.png`.
- `EB2_g10`, `EB2_g15`: from `source_figures/pair_Kjet_EB2_2026-09-03.png`, a copy of
  the 2026-09-03 2:41 PM screenshot on the Desktop. It shows the same curves as
  `dEkin_em_t_pairjet.png` without the <K>_amb lines.

Estimated digitizing uncertainty is about 0.0002 for <K>_amb, 0.003 for <K>_jet and
0.01 for <E^2>+<B^2>. At t = 400 and 500 the two <E^2>+<B^2> curves overlap, so the
uncertainty there is about 0.02 and their ordering at t = 500 is unresolved.

## Comparison with `dEkin_em_t_pairjet.png`

- The <K>_jet values agree with that figure to within about 0.003.
- The <K>_amb curves in that figure are 30 times the values in the single-gamma
  figures. The factor is not labeled there. The table stores the unscaled values,
  and the script applies 30 for display and labels it.
- The table uses the same layout as `../eion_K_EB2_x300_650/`.

## Recomputing on Frontera

The scripts are in the parent folder. Both default to y,z = 256-506.
Run them in each of the paTr and paSr directories.

    python3 EB2_volume_linear_x300_500.py --data-dir . --nst 4 10 --xmin 300 --xmax 650 --outdir evo_EB2_x300_650

Use the `mean_EB2` column of the output.

    for s in lecj ionj lecs ions; do
      python3 ken_jet_K_avg_box.py --data-dir . --nst 4 10 --xmin 300 --xmax 650 \
        --species $s --mass-e 0.12 --mass-i 0.12 --no-plot
    done

<K>_jet = avg_K(lecj) + avg_K(ionj). <K>_amb = avg_K(lecs) + avg_K(ions).
This sum of the electron and positron means is inferred from the magnitudes
(2 x 0.12 x (gamma0 - 1) = 2.16 and 3.36) and matches the convention used for the
electron-ion jet.
