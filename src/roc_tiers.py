"""Hostless ROC of every tier on one figure, from the *_hostless_metrics json files (their ``curves`` block):
random positions rejected versus real transients kept for SBW (flb_best) and DLR (d_DLR_min), with the fixed
operating points (sbw_hostless_cut, dlr_max) and the DP0.2 J optimum of the same universe marked."""
from __future__ import annotations

import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import paper_style as S
from dp02_lib import COLORS, DLR_MAX, HOSTLESS_CUT

TIERS = [(k, S.SIM[k]) for k in ("dp02", "ou24", "des", "dp2")]


def point(m, rule, t):
    """Real kept and random rejected at threshold t, interpolated on the metric's own grid."""
    c = m["curves"]
    grid = np.array(c["flb_grid"] if rule != "d_dlr_min" else c["d_dlr_grid"])
    k, r = np.array(c[rule]["real_kept"]), np.array(c[rule]["random_rejected"])
    return float(np.interp(t, grid, k)), float(np.interp(t, grid, r))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    for key, _ in TIERS:
        ap.add_argument(f"--{key}", required=True, help=f"{key}_hostless_metrics json")
    ap.add_argument("--hostless-cut", required=True, choices=sorted(HOSTLESS_CUT))
    ap.add_argument("--dlr-max", required=True, choices=sorted(DLR_MAX))
    ap.add_argument("--output", required=True)
    a = ap.parse_args(argv)
    cut, dmax = HOSTLESS_CUT[a.hostless_cut], DLR_MAX[a.dlr_max]
    from matplotlib.lines import Line2D
    fig, axes = plt.subplots(1, 4, figsize=(S.FULL, 2.55), sharey=True, sharex=True)
    for ax, (key, name) in zip(axes, TIERS):
        m = json.load(open(getattr(a, key)))
        c = m["curves"]
        ax.plot(c["flb_best"]["real_kept"], c["flb_best"]["random_rejected"], color=COLORS["sbw"])
        ax.plot(c["d_dlr_min"]["real_kept"], c["d_dlr_min"]["random_rejected"], color=COLORS["dlr"])
        opt = m["dp02_optima_transfer"]["dp02_optima"]
        for rule, col in (("flb_best", COLORS["sbw"]), ("d_dlr_min", COLORS["dlr"])):
            k, r = point(m, rule, opt[rule])
            ax.plot(k, r, "D", color="white", ms=4.5, mec=col, mew=1.0, zorder=3)
        for rule, t, col in (("flb_best", cut, COLORS["sbw"]), ("d_dlr_min", dmax, COLORS["dlr"])):
            k, r = point(m, rule, t)
            ax.plot(k, r, "o", color=col, ms=4.5, mec="black", mew=0.5, zorder=4)
        ax.set_xlim(0.5, 1.005); ax.set_ylim(0, 1.02)
        ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0], ["0.5", "", "0.7", "", "0.9", ""])
        S.panel(ax, name)
    fig.supxlabel("fraction of transients kept as hosted", fontsize=8)
    axes[0].set_ylabel("fraction of random positions rejected")
    opt = json.load(open(getattr(a, "dp02")))["dp02_optima_transfer"]["dp02_optima"]
    handles = [Line2D([], [], color=COLORS["sbw"], label=f"SBW, threshold on {S.FLB}"),
               Line2D([], [], color=COLORS["dlr"], label=f"DLR, threshold on the smallest {S.DDLR}"),
               Line2D([], [], ls="none", marker="o", color="#888888", mec="black", mew=0.5, ms=4.5,
                      label=f"fixed: {S.FLB} = {cut:g}, {S.DDLR} = {dmax:g}"),
               Line2D([], [], ls="none", marker="D", color="white", mec="#555555", mew=1.0, ms=4.5,
                      label=f"DC2 optimum: {S.FLB} = {opt['flb_best']:.3f}, {S.DDLR} = {opt['d_dlr_min']:.1f}")]
    fig.legend(handles=handles, loc="outside upper center", ncol=2, columnspacing=2.0)
    S.save(fig, a.output)


if __name__ == "__main__":
    main()
