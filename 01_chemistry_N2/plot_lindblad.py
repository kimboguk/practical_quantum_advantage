"""Figure for Demo A3 (Lindblad cooling): figures/lindblad/n2_lindblad.png

Reads results/lindblad/*.csv and traces_*.npz written by run_lindblad.py, and
results/sqd/sqd_ionq_noise.csv from Part 2 for the SQD comparison.

  a  |error| vs exact FCI along the bond: CCSD(T), SQD (IonQ noisy simulator),
     Lindblad with one-body jumps, Lindblad with one-body + pair jumps
  b  error vs cooling time at 2.0 A (solid) and 3.0 A (dashed)
  c  squared overlap of Hartree-Fock with the exact ground state (what QPE starts from)

Run:   python plot_lindblad.py
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results", "lindblad")
OUT = os.path.join(HERE, "figures", "lindblad")
CHEM = 1.6
C_CC, C_SQD, C_ONE, C_PAIR = "#555555", "#0072B2", "#E69F00", "#D55E00"


def log_axis(ax, ticks, labels):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_major_formatter(FixedFormatter(labels))


def main():
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "axes.titlelocation": "left",
                         "savefig.dpi": 400, "savefig.bbox": "tight"})
    one = pd.read_csv(os.path.join(RES, "lindblad_n2_one.csv"))
    short = pd.read_csv(os.path.join(RES, "lindblad_n2_one_pair.csv"))
    long_ = pd.read_csv(os.path.join(RES, "lindblad_n2_one_pair_long.csv"))
    tr_one = np.load(os.path.join(RES, "traces_one.npz"))
    tr_long = np.load(os.path.join(RES, "traces_one_pair_long.npz"))
    sqd = pd.read_csv(os.path.join(HERE, "results", "sqd", "sqd_ionq_noise.csv"))

    one = one[one.R <= 3.0].reset_index(drop=True)
    # best one-body + pair result: the long run where it exists, else the short run
    best = short.set_index("R").err_lindblad_meh.copy()
    best.update(long_.set_index("R").err_lindblad_meh)
    R = one.R.values
    conv = one.ccsd_converged.astype(bool).values
    err_cc = np.abs(one.err_ccsdt_meh.values)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.2, 2.7),
                                        gridspec_kw=dict(width_ratios=[1.25, 1.15, 0.85]))
    ax1.plot(R, err_cc, "-", color=C_CC, lw=0.8, zorder=1)
    ax1.plot(R[conv], err_cc[conv], "o", ms=3.5, color=C_CC, zorder=2)
    ax1.plot(R[~conv], err_cc[~conv], "o", ms=3.5, mfc="white", mec=C_CC, zorder=2)
    ax1.plot(sqd.R, sqd.err_sqd_meh, "s", ms=3.5, color=C_SQD, zorder=3)
    ax1.plot(R, np.clip(one.err_lindblad_meh, 1e-3, None), "^-", ms=3.5, lw=0.8, color=C_ONE, zorder=3)
    ax1.plot(R, np.clip(best.loc[R].values, 1e-3, None), "o-", ms=3.5, lw=1.1, color=C_PAIR, zorder=4)
    ax1.axhline(CHEM, ls="--", lw=0.7, color="#999999")
    log_axis(ax1, [1e-3, 1e-2, 0.1, 1, 10, 100, 1000], ["0.001", "0.01", "0.1", "1", "10", "100", "1k"])
    ax1.set_ylim(1e-3, 3e5)
    ax1.set_xlabel("N–N distance (Å)")
    ax1.set_ylabel("|Error| vs FCI (mEh)")
    ax1.set_title("Pair jumps extend convergence")
    handles = [Line2D([], [], color=C_CC, marker="o", ms=3.5, lw=0.8, label="CCSD(T)"),
               Line2D([], [], color=C_SQD, marker="s", ms=3.5, lw=0, label="SQD, IonQ noisy sim"),
               Line2D([], [], color=C_ONE, marker="^", ms=3.5, lw=0.8, label="Lindblad, one-body"),
               Line2D([], [], color=C_PAIR, marker="o", ms=3.5, lw=1.1, label="Lindblad, one-body + pair"),
               Line2D([], [], color="#999999", ls="--", lw=0.7, label="chemical accuracy")]
    ax1.legend(handles=handles, loc="upper left", handlelength=1.6, borderaxespad=0.2, labelspacing=0.25)
    ax1.margins(x=0.04)

    for Rk, ls in ((2.0, "-"), (3.0, "--")):
        e_ref = one.loc[one.R == Rk, "E_FCI_FC"].iloc[0]
        for tr, color in ((tr_one, C_ONE), (tr_long, C_PAIR)):
            rec = tr[str(Rk)]
            ax2.plot(rec[:, 0], np.clip(1000 * (rec[:, 1] - e_ref), 1e-2, None), ls, color=color, lw=1)
    ax2.axhline(CHEM, ls="--", lw=0.7, color="#999999")
    log_axis(ax2, [0.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1k"])
    ax2.set_ylim(0.1, 5e4)
    ax2.set_xlim(0, 14500)
    ax2.set_xticks([0, 4000, 8000, 12000])
    ax2.set_xticklabels(["0", "4k", "8k", "12k"])
    ax2.set_xlabel("Cooling time (a.u.)")
    ax2.set_ylabel("Error vs FCI (mEh)")
    ax2.set_title("Stretched bonds cool slowly")
    ax2.text(12200, 28, "3.0 Å", fontsize=7, color=C_PAIR, va="center")
    ax2.text(12200, 0.5, "2.0 Å", fontsize=7, color=C_PAIR, va="center")
    ax2.text(500, 1.2e4, "one-body (run to 3k)", fontsize=7, color=C_ONE)
    ax2.text(500, 3.5e3, "one-body + pair", fontsize=7, color=C_PAIR)

    ax3.plot(R, one.hf_overlap2, "o-", ms=3.5, lw=1, color="#333333")
    log_axis(ax3, [0.05, 0.1, 0.2, 0.5, 1], ["0.05", "0.1", "0.2", "0.5", "1"])
    ax3.set_ylim(0.05, 1.2)
    ax3.set_xlabel("N–N distance (Å)")
    ax3.set_ylabel("|⟨HF|ground⟩|²")
    ax3.set_title("QPE start overlap shrinks")
    ax3.margins(x=0.06)
    for ax, letter in zip((ax1, ax2, ax3), "abc"):
        ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.tight_layout(w_pad=1.0)
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "n2_lindblad.png")
    fig.savefig(path)
    print("wrote", path)


if __name__ == "__main__":
    main()
