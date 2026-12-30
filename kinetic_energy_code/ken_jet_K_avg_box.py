#!/usr/bin/env python3
"""
Ken-style jet kinetic energy from dphas particle dumps (dEkinJetE18a.f).

For each nst, select particles in a box, sum kinetic energy, and report
the particle average  <K> = ejk / njet   (plot this).

Intended method (Ken / advisor):
  xlmin < x <= xlmax   [optional same y,z as EM]
  gamma = 1/sqrt(1 - vx^2 - vy^2 - vz^2)
  ejk  += m*(gamma - 1)     [default; physically correct]
  njet  = number selected
  avgK  = ejk / njet
  ejka  = gammal * njet     [injection reference only]

Note on dEkinJetE18a.f (lines ~349-367):
  - Loop bound says lecg but arrays are xejg/uejg (jet) -> should be lecjg.
  - i,ejk are not reset before the KE loop (carries state from subsample).
  - Formula as compiled is:  ejk += gamma * (u^2+v^2+w^2)  with raw u
    (no /c, no -1). Use --formula ken-fortran to reproduce that literally.
  - Elsewhere in the same file, velocities use uejg/c.

Default here: Ken's *intent* — box cut, (gamma-1) [times mass], avg = ejk/njet.

Examples
--------
  # Pair jet electrons+positrons, linear EM box, gamma0=10
  python3 ken_jet_K_avg_box.py \\
      --data-dir . --nst 4 10 --species jet \\
      --mass-e 0.12 --mass-i 0.12 --gammal 10

  # Jet electrons only, x-only cut as in Fortran snippet
  python3 ken_jet_K_avg_box.py \\
      --data-dir . --nst 4 10 --species lecj --x-only --gammal 15

  # Reproduce Fortran arithmetic (gamma * v2, no /c)
  python3 ken_jet_K_avg_box.py \\
      --data-dir . --nst 4 10 --species lecj --x-only \\
      --formula ken-fortran --gammal 10
"""

from __future__ import annotations

import argparse
import os
import struct
from pathlib import Path

import numpy as np

C_LIGHT = 1.0
XMIN, XMAX = 200.0, 600.0
YMIN, YMAX = 256.0, 506.0
ZMIN, ZMAX = 256.0, 506.0


def _read_fortran_scalar_i4(f):
    hdr = f.read(4)
    if len(hdr) < 4:
        raise EOFError("EOF reading count header")
    n = abs(struct.unpack("<i", hdr)[0])
    payload = f.read(n)
    trailer = f.read(4)
    if len(trailer) != 4:
        raise IOError("missing count trailer")
    if n == 4:
        return struct.unpack("<i", payload)[0]
    if n == 8:
        return int(struct.unpack("<q", payload)[0])
    raise IOError("unexpected count record size %d" % n)


def _read_fortran_f4_array(f, n):
    hdr = f.read(4)
    if len(hdr) < 4:
        raise EOFError("EOF reading array header")
    nbytes = abs(struct.unpack("<i", hdr)[0])
    expect = n * 4
    if nbytes != expect:
        raise IOError("array record %d bytes, expected %d" % (nbytes, expect))
    payload = f.read(nbytes)
    trailer = f.read(4)
    if len(trailer) != 4 or len(payload) != nbytes:
        raise IOError("short array read")
    return np.frombuffer(payload, dtype="<f4").copy()


def read_dphas_particles(path):
    """Read one dphas unformatted file: count, x,y,z,u,v,w."""
    if not os.path.isfile(path):
        return None
    with open(path, "rb") as f:
        n = _read_fortran_scalar_i4(f)
        if n <= 0:
            return {
                "n": 0,
                "x": np.zeros(0, np.float32),
                "y": np.zeros(0, np.float32),
                "z": np.zeros(0, np.float32),
                "u": np.zeros(0, np.float32),
                "v": np.zeros(0, np.float32),
                "w": np.zeros(0, np.float32),
            }
        x = _read_fortran_f4_array(f, n)
        y = _read_fortran_f4_array(f, n)
        z = _read_fortran_f4_array(f, n)
        u = _read_fortran_f4_array(f, n)
        v = _read_fortran_f4_array(f, n)
        w = _read_fortran_f4_array(f, n)
    return {"n": n, "x": x, "y": y, "z": z, "u": u, "v": v, "w": w}


def find_particle_file(data_dir, stem, tag):
    candidates = [
        os.path.join(data_dir, "%s_%s" % (stem, tag)),
        os.path.join(data_dir, "%s%s" % (stem, tag)),
        os.path.join(data_dir, stem + "_" + tag),
    ]
    for p in candidates:
        if os.path.isfile(p):
            return p
    return None


def ken_sum_kin(
    parts,
    mass,
    xlmin,
    xlmax,
    ylmin=None,
    ylmax=None,
    zlmin=None,
    zlmax=None,
    formula="gamma_m1",
    c=C_LIGHT,
):
    """
    Ken box selection + kinetic sum.

    formula:
      gamma_m1     : mass * (gamma - 1), vx=u/c   [recommended]
      ken-fortran  : gamma * (u^2+v^2+w^2) with raw u,v,w (as in .f lines 359-360)
    """
    if parts is None or parts["n"] <= 0:
        return 0.0, 0, 0.0

    x, y, z = parts["x"], parts["y"], parts["z"]
    u, v, w = parts["u"], parts["v"], parts["w"]

    msk = (x > xlmin) & (x <= xlmax)
    if ylmin is not None:
        msk &= (y >= ylmin) & (y <= ylmax)
    if zlmin is not None:
        msk &= (z >= zlmin) & (z <= zlmax)
    if not np.any(msk):
        return 0.0, 0, 0.0

    u_s = u[msk].astype(np.float64)
    v_s = v[msk].astype(np.float64)
    w_s = w[msk].astype(np.float64)

    if formula == "ken-fortran":
        # Literal dEkinJetE18a.f: gamma * (u^2+v^2+w^2), no /c, no -1
        v2 = u_s * u_s + v_s * v_s + w_s * w_s
        ok = v2 < 1.0 - 1e-12
        if not np.any(ok):
            return 0.0, 0, 0.0
        gamma = 1.0 / np.sqrt(1.0 - v2[ok])
        kin = gamma * v2[ok]
        njet = int(ok.sum())
        ejk = float(kin.sum())
        mean_g = float(gamma.mean())
        return ejk, njet, mean_g

    # Recommended (Ken intent + dphas): vx=u/c, K = m(gamma-1)
    vx = u_s / c
    vy = v_s / c
    vz = w_s / c
    v2 = vx * vx + vy * vy + vz * vz
    ok = v2 < 1.0 - 1e-12
    if not np.any(ok):
        return 0.0, 0, 0.0
    gamma = 1.0 / np.sqrt(1.0 - v2[ok])
    kin = mass * (gamma - 1.0)
    njet = int(ok.sum())
    ejk = float(kin.sum())
    mean_g = float(gamma.mean())
    return ejk, njet, mean_g


def species_list(kind):
    """Map --species to (stem, mass_key, group) with group in {'jet','amb'}."""
    if kind == "lecj":
        return [("lecj", "e", "jet")]
    if kind == "ionj":
        return [("ionj", "i", "jet")]
    if kind == "jet":
        return [("lecj", "e", "jet"), ("ionj", "i", "jet")]
    if kind == "lecs":
        return [("lecs", "e", "amb")]
    if kind == "ions":
        return [("ions", "i", "amb")]
    if kind == "ambient":
        return [("lecs", "e", "amb"), ("ions", "i", "amb")]
    if kind == "all":
        return [
            ("lecj", "e", "jet"),
            ("ionj", "i", "jet"),
            ("lecs", "e", "amb"),
            ("ions", "i", "amb"),
        ]
    raise ValueError("unknown species %r" % kind)


def process_nst(args, nst):
    tag = "%03d" % nst
    ejk_jet = ejk_amb = 0.0
    n_jet = n_amb = 0
    gsum_jet = gsum_amb = 0.0
    missing = []

    for stem, mkey, group in species_list(args.species):
        path = find_particle_file(args.data_dir, stem, tag)
        if path is None:
            missing.append("%s_%s" % (stem, tag))
            continue
        parts = read_dphas_particles(path)
        mass = args.mass_e if mkey == "e" else args.mass_i
        if args.formula == "ken-fortran":
            mass = 1.0  # unused
        ylmin = ylmax = zlmin = zlmax = None
        if not args.x_only:
            ylmin, ylmax = args.ymin, args.ymax
            zlmin, zlmax = args.zmin, args.zmax
        e, n, mean_g = ken_sum_kin(
            parts,
            mass,
            args.xmin,
            args.xmax,
            ylmin,
            ylmax,
            zlmin,
            zlmax,
            formula=args.formula,
            c=args.c,
        )
        if group == "jet":
            ejk_jet += e
            n_jet += n
            gsum_jet += mean_g * n
        else:
            ejk_amb += e
            n_amb += n
            gsum_amb += mean_g * n
        print(
            "  %s [%s]: file=%s  N_file=%d  N_box=%d  ejk=%.6e"
            % (stem, group, os.path.basename(path), parts["n"], n, e)
        )

    n_tot = n_jet + n_amb
    ejk = ejk_jet + ejk_amb
    avg_k = ejk / n_tot if n_tot > 0 else float("nan")
    avg_k_jet = ejk_jet / n_jet if n_jet > 0 else float("nan")
    avg_k_amb = ejk_amb / n_amb if n_amb > 0 else float("nan")
    mean_gamma = (
        (gsum_jet + gsum_amb) / n_tot if n_tot > 0 else float("nan")
    )
    # injection reference uses jet particle count (Ken's njet)
    ejka = args.gammal * float(n_jet) if n_jet > 0 else args.gammal * float(n_tot)
    return {
        "nst": nst,
        "time": 100.0 * nst,
        "ejk": ejk,
        "ejk_jet": ejk_jet,
        "ejk_amb": ejk_amb,
        "njet": n_tot,  # total selected (compat)
        "n_tot": n_tot,
        "n_jet": n_jet,
        "n_amb": n_amb,
        "avg_k": avg_k,
        "avg_k_jet": avg_k_jet,
        "avg_k_amb": avg_k_amb,
        "ejka": ejka,
        "mean_gamma": mean_gamma,
        "missing": missing,
    }


def write_table(path, rows, args):
    with open(path, "w") as fh:
        fh.write("# Ken-style particle-averaged kinetic energy\n")
        fh.write(
            "# Totals in box:\n"
            "#   E_K,jet = sum K over lecj+ionj\n"
            "#   E_K,amb = sum K over lecs+ions\n"
            "#   E_K,tot = E_K,jet + E_K,amb\n"
            "#   avg_K   = E_K,tot / (N_jet + N_amb)\n"
        )
        fh.write(
            "# box: xlmin=%.4g < x <= xlmax=%.4g"
            % (args.xmin, args.xmax)
        )
        if args.x_only:
            fh.write("  (x-only cut, as Fortran snippet)\n")
        else:
            fh.write(
                "  y=[%.4g,%.4g]  z=[%.4g,%.4g]\n"
                % (args.ymin, args.ymax, args.zmin, args.zmax)
            )
        fh.write("# species=%s  formula=%s\n" % (args.species, args.formula))
        fh.write(
            "# mass_e=%.6g  mass_i=%.6g  gammal=%.6g  c=%.6g\n"
            % (args.mass_e, args.mass_i, args.gammal, args.c)
        )
        if args.formula == "gamma_m1":
            fh.write("# K_p = mass * (gamma - 1),  vx=u/c\n")
        else:
            fh.write("# K_p = gamma * (u^2+v^2+w^2)  [literal dEkinJetE18a.f]\n")
        fh.write("# ejka = gammal * N_jet  (injection reference; jet count)\n")
        fh.write(
            "# nst  time  N_tot  N_jet  N_amb  ejk  ejk_jet  ejk_amb"
            "  avg_K  avg_K_jet  avg_K_amb  ejka  mean_gamma\n"
        )
        for r in rows:
            fh.write(
                "  %4d  %8.1f  %10d  %10d  %10d"
                "  %14.6E  %14.6E  %14.6E"
                "  %14.6E  %14.6E  %14.6E  %14.6E  %12.6f\n"
                % (
                    r["nst"],
                    r["time"],
                    r["n_tot"],
                    r["n_jet"],
                    r["n_amb"],
                    r["ejk"],
                    r["ejk_jet"],
                    r["ejk_amb"],
                    r["avg_k"],
                    r["avg_k_jet"],
                    r["avg_k_amb"],
                    r["ejka"],
                    r["mean_gamma"],
                )
            )


def plot_history(rows, out_base, args):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t = np.array([r["time"] for r in rows])
    avg = np.array([r["avg_k"] for r in rows])
    avg_j = np.array([r["avg_k_jet"] for r in rows])
    avg_a = np.array([r["avg_k_amb"] for r in rows])
    n_j = np.array([r["n_jet"] for r in rows], dtype=float)
    n_a = np.array([r["n_amb"] for r in rows], dtype=float)

    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.6))
    ax = axes[0]
    ax.plot(t, avg, "s-", color="k", ms=6, lw=1.5, mec="k", mew=0.3, label=r"all")
    if np.any(n_j > 0):
        ax.plot(
            t, avg_j, "o--", color="tab:red", ms=5, lw=1.3,
            label=r"jet",
        )
    if np.any(n_a > 0):
        ax.plot(
            t, avg_a, "^--", color="tab:blue", ms=5, lw=1.3,
            label=r"ambient",
        )
    ax.set_xlabel(r"$t\,[\omega_{\mathrm{pe}}^{-1}]$")
    ax.set_ylabel(r"$\langle K\rangle$")
    ax.set_title("particle-averaged kinetic energy")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    ax.set_xlim(t.min() - 20, t.max() + 20)

    ax = axes[1]
    ax.plot(
        t,
        [r["ejk_jet"] for r in rows],
        "o-",
        color="tab:red",
        ms=6,
        lw=1.5,
        label=r"$E_{K,\mathrm{jet}}$",
    )
    ax.plot(
        t,
        [r["ejk_amb"] for r in rows],
        "s-",
        color="tab:blue",
        ms=6,
        lw=1.5,
        label=r"$E_{K,\mathrm{amb}}$",
    )
    ax.plot(
        t,
        [r["ejk"] for r in rows],
        "^-",
        color="k",
        ms=5,
        lw=1.4,
        label=r"$E_{K,\mathrm{tot}}=E_{K,\mathrm{jet}}+E_{K,\mathrm{amb}}$",
    )
    ax.set_xlabel(r"$t\,[\omega_{\mathrm{pe}}^{-1}]$")
    ax.set_ylabel(r"total $E_K=\sum m(\gamma-1)$ in box")
    ax.set_title(r"total KE: jet, ambient, and sum")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)
    ax.set_xlim(t.min() - 20, t.max() + 20)

    fig.suptitle(
        r"Ken box $%.0f<x\leq%.0f$" % (args.xmin, args.xmax)
        + (" (x-only)" if args.x_only else r", $y,z$ EM box"),
        fontsize=11,
    )
    fig.tight_layout()
    for ext in ("png", "pdf"):
        out = Path("%s.%s" % (out_base, ext))
        fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.06)
        print("Saved", out)
    plt.close(fig)


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Ken-style jet <K>=ejk/njet from dphas particle dumps"
    )
    p.add_argument("--data-dir", default=".")
    p.add_argument("--outdir", default="evo_output_ken_K_avg")
    p.add_argument("--nst", nargs=2, type=int, default=[4, 10], metavar=("START", "END"))
    p.add_argument("--xmin", type=float, default=XMIN)
    p.add_argument("--xmax", type=float, default=XMAX)
    p.add_argument("--ymin", type=float, default=YMIN)
    p.add_argument("--ymax", type=float, default=YMAX)
    p.add_argument("--zmin", type=float, default=ZMIN)
    p.add_argument("--zmax", type=float, default=ZMAX)
    p.add_argument(
        "--x-only",
        action="store_true",
        help="only apply x cut (as Fortran snippet); default also cuts y,z",
    )
    p.add_argument(
        "--species",
        choices=("lecj", "ionj", "jet", "lecs", "ions", "ambient", "all"),
        default="jet",
        help="lecj=jet e-; ionj=jet e+/ions; jet=both; all=jet+ambient",
    )
    p.add_argument(
        "--formula",
        choices=("gamma_m1", "ken-fortran"),
        default="gamma_m1",
        help="gamma_m1: m(gamma-1) with u/c; ken-fortran: literal gamma*v2",
    )
    p.add_argument("--mass-e", type=float, default=0.12)
    p.add_argument("--mass-i", type=float, default=0.12)
    p.add_argument("--gammal", type=float, default=10.0, help="injection gamma for ejka")
    p.add_argument("--c", type=float, default=C_LIGHT)
    p.add_argument("--no-plot", action="store_true")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("Ken-style <K> = ejk/njet")
    print(
        "  box: %.4g < x <= %.4g" % (args.xmin, args.xmax),
        end="",
    )
    if args.x_only:
        print("  (x-only)")
    else:
        print(
            "  y=[%.4g,%.4g]  z=[%.4g,%.4g]"
            % (args.ymin, args.ymax, args.zmin, args.zmax)
        )
    print(
        "  species=%s  formula=%s  mass_e=%.4g mass_i=%.4g  gammal=%.4g"
        % (args.species, args.formula, args.mass_e, args.mass_i, args.gammal)
    )
    print("  data:", os.path.abspath(args.data_dir))

    rows = []
    n0, n1 = args.nst
    for nst in range(n0, n1 + 1):
        print("nst=%02d  t=%.0f" % (nst, 100.0 * nst))
        row = process_nst(args, nst)
        if row["missing"]:
            print("  MISSING:", ", ".join(row["missing"]))
        if row["n_tot"] == 0:
            print("  WARNING: N_tot=0 (no particles in box / missing files)")
        else:
            print(
                "  N_jet=%d  N_amb=%d  N_tot=%d"
                % (row["n_jet"], row["n_amb"], row["n_tot"])
            )
            print(
                "  ejk=%.6e (jet=%.6e amb=%.6e)"
                % (row["ejk"], row["ejk_jet"], row["ejk_amb"])
            )
            print(
                "  avg_K=%.6e  avg_K_jet=%.6e  avg_K_amb=%.6e  ejka=%.6e"
                % (
                    row["avg_k"],
                    row["avg_k_jet"],
                    row["avg_k_amb"],
                    row["ejka"],
                )
            )
        rows.append(row)

    tag = "ken_K_%s_%s" % (args.species, args.formula.replace("-", "_"))
    if args.x_only:
        tag += "_xonly"
    else:
        tag += "_xyz"
    txt = outdir / ("%s.txt" % tag)
    write_table(txt, rows, args)
    print("Saved", txt)

    if not args.no_plot and any(r["n_tot"] > 0 for r in rows):
        plot_history(rows, str(outdir / tag), args)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
