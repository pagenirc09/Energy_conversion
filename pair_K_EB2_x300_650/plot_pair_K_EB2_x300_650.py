#!/usr/bin/env python3
"""Plot <K>_jet, <K>_amb and <E^2>+<B^2> for the electron-positron pair jet.

Reads pair_K_EB2_gamma10_15_x300_650.txt (gamma0 = 10 and 15,
box x = 300-650, y,z = 256-506) and writes a PNG and a PDF next to it.

Usage:
    python3 plot_pair_K_EB2_x300_650.py [--amb-scale 30]
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "pair_K_EB2_gamma10_15_x300_650.txt"
OUT = ROOT / "pair_K_EB2_gamma10_15_x300_650"

BLUE = "#4C72B0"
GREEN = "#2E7D32"
RED = "#C44E52"
SHADE = "#C5E0B4"

# Solid lines for gamma0=10, dotted lines for gamma0=15.
STYLE = {
    10: dict(ls="-", k="o", a="o", e="^"),
    15: dict(ls=":", k="s", a="D", e="D"),
}


def load_data(path):
    """Read the table, taking column names from the last comment line."""
    names = None
    with open(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            names = line[1:].split()
    return np.genfromtxt(path, names=names)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--amb-scale", type=float, default=30.0,
        help="factor applied to <K>_amb for display only (default: 30)",
    )
    scale = parser.parse_args().amb_scale

    d = load_data(DATA)
    t = d["time"]

    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 12,
        "axes.labelsize": 14,
        "axes.linewidth": 1.0,
        "savefig.facecolor": "white",
    })

    fig, ax = plt.subplots(figsize=(7.0, 4.4))
    ax2 = ax.twinx()
    ax.axvspan(400, 700, color=SHADE, alpha=0.7, lw=0, zorder=0)

    kjet = r"$\langle K\rangle_{\mathrm{jet}}$"
    kamb = r"$\langle K\rangle_{\mathrm{amb}}$"
    if scale != 1.0:
        kamb = r"$%g\times\langle K\rangle_{\mathrm{amb}}$" % scale
    eb2 = r"$\langle E^{2}\rangle+\langle B^{2}\rangle$"

    mk = dict(lw=1.6, ms=5.5, mec="k", mew=0.4, zorder=3)
    handles = []
    for g, s in STYLE.items():
        tag = r", $\gamma=%d$" % g
        handles += ax.plot(t, d["K_jet_g%d" % g], color=BLUE, ls=s["ls"],
                           marker=s["k"], label=kjet + tag, **mk)
        handles += ax.plot(t, scale * d["K_amb_g%d" % g], color=GREEN,
                           ls=s["ls"], marker=s["a"], label=kamb + tag, **mk)
        handles += ax2.plot(t, d["EB2_g%d" % g], color=RED, ls=s["ls"],
                            marker=s["e"], label=eb2 + tag, **mk)

    ax.set_xlim(350, 1050)
    ax.set_xticks(t)
    ax.xaxis.set_minor_locator(mticker.MultipleLocator(20))
    ax.set_xlabel(r"$t\ (\omega_{pe}^{-1})$")

    ax.set_ylim(0.0, 3.5)
    ax.yaxis.set_major_locator(mticker.MultipleLocator(0.5))
    ax.yaxis.set_minor_locator(mticker.MultipleLocator(0.1))
    ax.set_ylabel(r"$\langle K\rangle$")

    ax2.set_ylim(0.0, 3.5)
    ax2.yaxis.set_major_locator(mticker.MultipleLocator(0.5))
    ax2.yaxis.set_minor_locator(mticker.MultipleLocator(0.1))
    ax2.set_ylabel(eb2)

    for axis in (ax, ax2):
        axis.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.1f"))
        axis.tick_params(which="major", direction="in", length=5, width=1.0)
        axis.tick_params(which="minor", direction="in", length=2.5, width=0.8)
    ax.tick_params(axis="x", which="both", top=True)

    # Legend sits above the axes so that it covers none of the curves.
    ax2.legend(handles=handles, ncol=2, loc="lower center",
               bbox_to_anchor=(0.5, 1.01), fontsize=10,
               framealpha=0.95, edgecolor="0.4", fancybox=False,
               handlelength=2.6, columnspacing=1.2)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        out = OUT.with_suffix("." + ext)
        fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.05)
        print("Saved", out)


if __name__ == "__main__":
    main()
