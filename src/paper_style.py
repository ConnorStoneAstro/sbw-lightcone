"""Shared style of the paper figures.

Figures are authored at the size they are printed (``FULL`` = text width, ``COL`` = one column of the
two-column draft), so the font sizes below are the printed sizes. Text uses the paper's vocabulary
(usable-host subset, credible set, hostless) and its symbols; the configuration of a run is in its manifest
and in the caption, not in a figure title. Every figure output declares this file as an input, so a change
here remakes the figures.
"""
from __future__ import annotations

import matplotlib.pyplot as plt

STYLE_VERSION = 1   # bump to remake every figure after a change in a plotting script that is not a declared input

FULL = 6.9    # inches, \textwidth of the draft
COL = 3.35    # inches, \columnwidth

RC = {
    "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"], "mathtext.fontset": "stix",
    "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "legend.frameon": False, "legend.handlelength": 1.8, "legend.borderaxespad": 0.3,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4, "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.8,
    "ytick.minor.size": 1.8, "axes.titlepad": 4, "axes.labelpad": 2.5,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.4,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.2,
    "figure.dpi": 120, "savefig.dpi": 300, "pdf.fonttype": 42,
    "figure.constrained_layout.use": True,
}
plt.rcParams.update(RC)

SMALL = 6.5   # annotations inside panels and matrix cells

# data-set names as the paper writes them
SIM = {"dp02": "DC2", "ou24": "OpenUniverse2024", "des": "DES-SN5YR", "dp2": "Rubin DP2"}

# symbols
PSBW = r"$P_{\mathrm{SBW}}$"
DDLR = r"$d_{\mathrm{DLR}}$"
FLB = r"$f_{\mathrm{lb}}^{\mathrm{best}}$"

CMAP = "Blues"   # count matrices: one hue, light to dark, cells annotated


def panel(ax, text):
    """Left-aligned panel title."""
    ax.set_title(text, loc="left")


def matrix(ax, M, n, rows, cols, fmt="{k:,}\n{p:.2f}%", skip=None):
    """A count matrix as shaded cells, each annotated with its count and its percentage of ``n``."""
    import numpy as np
    M = np.asarray(M, dtype=float)
    ax.imshow(np.nan_to_num(M) / max(n, 1), cmap=CMAP, vmin=0, vmax=1, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isnan(M[i, j]) or (skip and (i, j) in skip):
                continue
            ax.text(j, i, fmt.format(k=int(M[i, j]), p=100 * M[i, j] / max(n, 1)), ha="center", va="center",
                    fontsize=SMALL, color="white" if M[i, j] / max(n, 1) > 0.5 else "black")
    ax.set_xticks(range(len(cols)), cols); ax.set_yticks(range(len(rows)), rows)
    ax.tick_params(length=0)
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)


def save(fig, out):
    fig.savefig(out)
    plt.close(fig)
