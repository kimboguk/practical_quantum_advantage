"""Figures for Demo A3 (Lindblad cooling)

  figures/lindblad/n2_lindblad.png
    a  N2: |error| vs exact FCI along the bond -- CCSD(T), SQD (IonQ noisy
       simulator, Part 2), Lindblad one-body, Lindblad one-body + pair
    b  N2: error vs cooling time at 2.0 A (solid) and 3.0 A (dashed)
    c  N2: squared overlap of Hartree-Fock with the exact ground state
  figures/lindblad/no_o2_lindblad.png
    a  NO and  b  O2: |error| vs FCI -- CCSD(T), Lindblad one-body, one-body + pair
    c  squared overlap of the RHF/ROHF start with the ground state, all three molecules

Reads results/lindblad/lindblad_<mol>_<jumps>[_long].csv and traces_<mol>_*.npz
written by run_lindblad.py, and results/sqd/sqd_ionq_noise.csv from Part 2.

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
C_MOL = {"n2": "#333333", "no": "#009E73", "o2": "#CC79A7"}
LABEL = {"n2": "N₂", "no": "NO", "o2": "O₂"}


def style():
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "axes.titlelocation": "left",
                         "savefig.dpi": 400, "savefig.bbox": "tight"})


def log_axis(ax, ticks, labels):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_major_formatter(FixedFormatter(labels))


ERR_TICKS = ([1e-3, 1e-2, 0.1, 1, 10, 100, 1000], ["0.001", "0.01", "0.1", "1", "10", "100", "1k"])


def load(mol):
    one = pd.read_csv(os.path.join(RES, f"lindblad_{mol}_one.csv"))
    one = one[one.R <= 3.0].reset_index(drop=True)
    short = pd.read_csv(os.path.join(RES, f"lindblad_{mol}_one_pair.csv")).set_index("R").err_lindblad_meh
    long_ = pd.read_csv(os.path.join(RES, f"lindblad_{mol}_one_pair_long.csv")).set_index("R").err_lindblad_meh
    best = long_.combine_first(short)  # the longer run wherever there is one
    return one, best


def error_panel(ax, one, best, title, sqd=None, legend=True):
    R = one.R.values
    conv = one.ccsd_converged.astype(bool).values
    err_cc = np.abs(one.err_ccsdt_meh.values)
    ax.plot(R, err_cc, "-", color=C_CC, lw=0.8, zorder=1)
    ax.plot(R[conv], err_cc[conv], "o", ms=3.5, color=C_CC, zorder=2)
    ax.plot(R[~conv], err_cc[~conv], "o", ms=3.5, mfc="white", mec=C_CC, zorder=2)
    if sqd is not None:
        ax.plot(sqd.R, sqd.err_sqd_meh, "s", ms=3.5, color=C_SQD, zorder=3)
    ax.plot(R, np.clip(one.err_lindblad_meh, 1e-3, None), "^-", ms=3.5, lw=0.8, color=C_ONE, zorder=3)
    ax.plot(R, np.clip(best.loc[R].values, 1e-3, None), "o-", ms=3.5, lw=1.1, color=C_PAIR, zorder=4)
    ax.axhline(CHEM, ls="--", lw=0.7, color="#999999")
    log_axis(ax, *ERR_TICKS)
    ax.set_ylim(1e-3, 3e5)
    ax.set_xlabel("Bond length (Å)")
    ax.set_ylabel("|Error| vs FCI (mEh)")
    ax.set_title(title)
    ax.margins(x=0.04)
    if legend:
        h = [Line2D([], [], color=C_CC, marker="o", ms=3.5, lw=0.8, label="CCSD(T)")]
        if sqd is not None:
            h.append(Line2D([], [], color=C_SQD, marker="s", ms=3.5, lw=0, label="SQD, IonQ noisy sim"))
        h += [Line2D([], [], color=C_ONE, marker="^", ms=3.5, lw=0.8, label="Lindblad, one-body"),
              Line2D([], [], color=C_PAIR, marker="o", ms=3.5, lw=1.1, label="Lindblad, one-body + pair"),
              Line2D([], [], color="#999999", ls="--", lw=0.7, label="chemical accuracy")]
        ax.legend(handles=h, loc="upper left", handlelength=1.6, borderaxespad=0.2, labelspacing=0.25)


def letter(ax, s):
    ax.text(-0.18, 1.02, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


def fig_n2():
    one, best = load("n2")
    sqd = pd.read_csv(os.path.join(HERE, "results", "sqd", "sqd_ionq_noise.csv"))
    tr_one = np.load(os.path.join(RES, "traces_n2_one.npz"))
    tr_long = np.load(os.path.join(RES, "traces_n2_one_pair_long.npz"))
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.2, 2.7),
                                        gridspec_kw=dict(width_ratios=[1.25, 1.15, 0.85]))
    error_panel(ax1, one, best, "Pair jumps extend convergence", sqd=sqd)
    ax1.set_xlabel("N–N distance (Å)")
    for Rk, ls in ((2.0, "-"), (3.0, "--")):
        e_ref = one.loc[one.R == Rk, "E_FCI_FC"].iloc[0]
        for tr, color in ((tr_one, C_ONE), (tr_long, C_PAIR)):
            rec = tr[str(Rk)]
            ax2.plot(rec[:, 0], np.clip(1000 * (rec[:, 1] - e_ref), 1e-2, None), ls, color=color, lw=1)
    ax2.axhline(CHEM, ls="--", lw=0.7, color="#999999")
    log_axis(ax2, [0.01, 0.1, 1, 10, 100, 1000], ["0.01", "0.1", "1", "10", "100", "1k"])
    ax2.set_ylim(0.01, 5e4)
    ax2.set_xlim(0, 14500)
    ax2.set_xticks([0, 4000, 8000, 12000])
    ax2.set_xticklabels(["0", "4k", "8k", "12k"])
    ax2.set_xlabel("Cooling time (a.u.)")
    ax2.set_ylabel("Error vs FCI (mEh)")
    ax2.set_title("Stretched bonds cool slowly")
    for Rk, lab in ((3.0, "3.0 Å"), (2.0, "2.0 Å")):
        e_ref = one.loc[one.R == Rk, "E_FCI_FC"].iloc[0]
        y = max(1000 * (tr_long[str(Rk)][-1, 1] - e_ref), 0.02)
        ax2.text(12200, y, lab, fontsize=7, color=C_PAIR, va="center")
    ax2.text(500, 1.2e4, "one-body (run to 3k)", fontsize=7, color=C_ONE)
    ax2.text(500, 3.5e3, "one-body + pair", fontsize=7, color=C_PAIR)
    ax3.plot(one.R, one.hf_overlap2, "o-", ms=3.5, lw=1, color=C_MOL["n2"])
    log_axis(ax3, [0.05, 0.1, 0.2, 0.5, 1], ["0.05", "0.1", "0.2", "0.5", "1"])
    ax3.set_ylim(0.05, 1.2)
    ax3.set_xlabel("N–N distance (Å)")
    ax3.set_ylabel("|⟨HF|ground⟩|²")
    ax3.set_title("QPE start overlap shrinks")
    ax3.margins(x=0.06)
    for ax, s in zip((ax1, ax2, ax3), "abc"):
        letter(ax, s)
    fig.tight_layout(w_pad=1.0)
    fig.savefig(os.path.join(OUT, "n2_lindblad.png"))
    plt.close(fig)


def fig_open_shell():
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.2, 2.7))
    for ax, mol, title in ((ax1, "no", "NO (doublet): stalls past 1.7 Å"), (ax2, "o2", "O₂ (triplet): converges to 2.5 Å")):
        one, best = load(mol)
        error_panel(ax, one, best, title, legend=(mol == "o2"))
        zero = one.R[one.hf_overlap2 < 1e-3]
        if len(zero):
            ax.axvspan(zero.min() - 0.1, one.R.max() + 0.15, color="#eeeeee", zorder=0, lw=0)
            ax.text(zero.min() - 0.05, 1.6e-3, "HF overlap\n< 0.001", fontsize=6.5, color="#777777", va="bottom")
    ends = {"n2": 0, "no": -6, "o2": 6}  # vertical label offsets (points) where curves end together
    for mol in ("n2", "no", "o2"):
        one, _ = load(mol)
        y = np.clip(one.hf_overlap2.values, 1e-3, None)
        ax3.plot(one.R, y, "o-", ms=3.2, lw=1, color=C_MOL[mol])
        ax3.annotate(LABEL[mol], (one.R.values[-1], y[-1]), xytext=(5, ends[mol]), textcoords="offset points",
                     fontsize=7, color=C_MOL[mol], va="center")
    log_axis(ax3, [1e-3, 0.01, 0.1, 1], ["≤0.001", "0.01", "0.1", "1"])
    ax3.set_ylim(7e-4, 1.5)
    ax3.set_xlim(0.8, 3.4)
    ax3.set_xlabel("Bond length (Å)")
    ax3.set_ylabel("|⟨HF|ground⟩|²")
    ax3.set_title("HF start overlap")
    for ax, s in zip((ax1, ax2, ax3), "abc"):
        letter(ax, s)
    fig.tight_layout(w_pad=1.0)
    fig.savefig(os.path.join(OUT, "no_o2_lindblad.png"))
    plt.close(fig)


def main():
    style()
    os.makedirs(OUT, exist_ok=True)
    fig_n2()
    fig_open_shell()
    print("wrote", os.path.join(OUT, "n2_lindblad.png"), "and", os.path.join(OUT, "no_o2_lindblad.png"))


if __name__ == "__main__":
    main()
