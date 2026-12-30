# Electron-ion jet energies, gamma0 = 10 and 15, x = 300-650

Box: x = 300-650, y,z = 256-506. Times t = 400-1000 (nst = 4-10).

## Files

- `eion_K_EB2_gamma10_15_x300_650.txt`: combined table of <K>_amb, <K>_jet and <E^2>+<B^2>.
- `raw_K_gamma10_x300_650.txt`: raw per-species kinetic energy table for gamma0 = 10.
- `plot_eion_K_EB2_x300_650.py`: reads the combined table and draws the figure.
- `eion_K_EB2_gamma10_15_x300_650.png` / `.pdf`: figure produced by the script.

Run with `python3 plot_eion_K_EB2_x300_650.py`. The option `--amb-scale` sets the
display factor for <K>_amb (default 150). The factor is shown in the legend.

## Data quality

- Exact: `K_amb_g10`, `K_amb_g15`, `K_jet_g10`.
- Approximate (digitized from `dEkin_em_t_eionjet.png`): `K_jet_g15`, `EB2_g10`, `EB2_g15`.
  Replace these columns in the table when the original values are available.
- For gamma0 = 10, `K_jet` = <K>_e + 4 <K>_i (m_i = 0.48), while `K_amb` = <K>_e + <K>_i
  with the ions apparently computed at m = 0.12.

## Differences from `../plot_dEkin_em_t_eionjet_Kamb.py`

- The <K>_amb series starting at 0.00524 is assigned to gamma0 = 10.
- `K_jet_g10` uses the exact values (the old ones were about 0.11 too low).
- Line styles match the legend, and the <K>_amb display factor is labeled.

## Recomputing on Frontera

The scripts are in the parent folder. Both default to y,z = 256-506.

    python3 EB2_volume_linear_x300_500.py --data-dir . --nst 4 10 --xmin 300 --xmax 650 --outdir evo_EB2_x300_650

Use the `mean_EB2` column of the output.

    for s in lecj ionj lecs ions; do
      python3 ken_jet_K_avg_box.py --data-dir . --nst 4 10 --xmin 300 --xmax 650 \
        --species $s --mass-e 0.12 --mass-i 0.48 --no-plot
    done

<K>_jet = avg_K(lecj) + avg_K(ionj). <K>_amb = avg_K(lecs) + avg_K(ions).
To reproduce the <K>_amb values stored here, use `--mass-i 0.12` for `ions`.
