"""Three-way comparison SBW / DLR / DELIGHT on the DP2 deep-drilling sample, drawn from
dp2_cross_method_metrics: for each pair of methods a 2x2 of hosted / hostless with the hosted-hosted cell
split into same host / different host, and the P_SBW bands of the DELIGHT host."""
from __future__ import annotations

import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import paper_style as S
from dp02_lib import COLORS

PAIRS = ["SBW|DLR", "SBW|DELIGHT", "DLR|DELIGHT"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--metrics", required=True, help="dp2_cross_method_metrics json")
    ap.add_argument("--subset", default="all", help="subset key (all, Legacy, PS1)")
    ap.add_argument("--output", required=True)
    a = ap.parse_args(argv)
    m = json.load(open(a.metrics))
    sub = m["subsets"][a.subset]
    n = sub["n"]
    fig, axes = plt.subplots(1, 4, figsize=(S.FULL, 2.3), width_ratios=[1, 1, 1, 0.95])
    for ax, pair in zip(axes[:3], PAIRS):
        A, B = pair.split("|")
        c = sub["pairs"][pair]
        same, diff = c["same"]["k"], c["different"]["k"]
        a_only, b_only, both = c["a_only_hostless"]["k"], c["b_only_hostless"]["k"], c["both_hostless"]["k"]
        M = np.array([[same + diff, b_only], [a_only, both]], float)   # rows: A hosted / hostless; cols: B hosted / hostless
        S.matrix(ax, M, n, ["host", "hostless"], ["host", "hostless"], fmt="{k:,}\n{p:.1f}%", skip={(0, 0)})
        agree, dis = ("in SBW set", "excluded") if A == "SBW" else ("same object", "different")
        ax.text(0, 0, f"{agree}\n{same:,} ({100 * same / n:.1f}%)\n{dis}\n{diff:,} ({100 * diff / n:.1f}%)", ha="center", va="center",
                fontsize=S.SMALL - 0.5, color="white" if M[0, 0] / n > 0.5 else "black")
        ax.set_ylabel(A, labelpad=1); ax.set_xlabel(B)
        ax.tick_params(axis="y", labelrotation=90)
        for lab in ax.get_yticklabels():
            lab.set_va("center")
        S.panel(ax, f"{A} and {B}")
    ax = axes[3]
    p = sub["p_sbw_of_delight_host"]
    t = m.get("p_true_threshold", 0.05)
    names = {"gt_0p5": "> 0.5", "t_to_0p5": f"{t:g} to\n0.5", "lt_t": f"< {t:g}", "sbw_hostless": "SBW\nhostless", "not_a_candidate": "not a\ncandidate"}
    keys = [k for k in ("gt_0p5", "t_to_0p5", "lt_t", "sbw_hostless", "not_a_candidate") if k in p]
    vals = [p[k]["frac"] for k in keys]
    ax.bar(range(len(keys)), vals, color=[COLORS["sbw"], COLORS["sbw"], COLORS["dlr"], COLORS["agree"], "#bababa"][:len(keys)], width=0.7)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.01, f"{100 * v:.1f}%", ha="center", va="bottom", fontsize=S.SMALL)
    ax.set_xticks(range(len(keys)), [names[k] for k in keys], fontsize=S.SMALL)
    ax.set_ylabel("fraction"); ax.set_ylim(0, 1.0); ax.grid(axis="x", visible=False)
    ax.set_xlabel(f"{S.PSBW} of the DELIGHT host")
    S.panel(ax, f"{p['n']:,} matched")
    S.save(fig, a.output)


if __name__ == "__main__":
    main()
