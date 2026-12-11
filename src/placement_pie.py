"""Where every supernova of the sample goes, as a two-ring pie: SBW on the outer ring, DLR on the inner.

Drawn from the ``placement`` block of a miss-accounting json (dp02_miss.py compute). Both rings start at
twelve o'clock with the supernovae whose true host is recovered, running clockwise, and end there with the
wrong hosts chosen although the true host was available, so the boundary between a method's successes and
its own failures is at the same place on both rings and the two can be compared across it. The numbers are
in the key beside the pie: each outcome as a percentage of the sample for both methods, then the hosted
fraction and the contamination of the hosted supernovae.
"""
from __future__ import annotations

import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import paper_style as S

# clockwise from twelve o'clock; the last wedge ends where the first begins
ORDER = [("true_host", "#4d9221", "true host recovered"),
         ("rejected_true_host_not_in_table", "#bababa", "hostless, true host not in the object table"),
         ("rejected_true_host_present", "#92c5de", "hostless, true host available"),
         ("wrong_host_not_in_table", "#67001f", "wrong host, true host not in the object table"),
         ("wrong_host_miss", "#d6604d", "wrong host, true host available")]
# the key lists them from the shared boundary outward on each side: successes first, then the failures
KEY = ["true_host", "wrong_host_miss", "wrong_host_not_in_table", "rejected_true_host_present",
       "rejected_true_host_not_in_table"]
RINGS = {"sbw": (1.0, "SBW"), "dlr": (0.66, "DLR")}   # outer radius of each ring
WIDTH = 0.31


def figure(a):
    res = json.load(open(a.accounting))
    pl = res["placement"]
    n = pl["n_detectable"]
    fig, (ax, key) = plt.subplots(1, 2, figsize=(S.FULL, 2.55), width_ratios=[1.0, 1.75])
    for m, (radius, name) in RINGS.items():
        counts = [pl[m][c]["n"] for c, _, _ in ORDER]
        if sum(counts) != n:
            raise SystemExit(f"{m}: the outcomes sum to {sum(counts)}, not the sample of {n}")
        ax.pie(counts, colors=[col for _, col, _ in ORDER], radius=radius, startangle=90, counterclock=False,
               wedgeprops=dict(width=WIDTH, edgecolor="white", linewidth=0.5))
        ax.text(0, -(radius - WIDTH / 2), name, ha="center", va="center", color="white", fontsize=8,
                fontweight="bold")
    ax.plot([0, 0], [RINGS["dlr"][0] - WIDTH - 0.03, 1.07], color="black", lw=0.7, solid_capstyle="butt")
    ax.text(0, 0, f"{n:,}\nsupernovae", ha="center", va="center", fontsize=S.SMALL)
    ax.set(aspect="equal", xlim=(-1.08, 1.08), ylim=(-1.08, 1.12))
    S.panel(ax, S.SIM.get(res.get("tier"), res.get("tier")))

    key.axis("off"); key.set(xlim=(0, 1), ylim=(0, 1))
    label = {c: text for c, _, text in ORDER}
    color = {c: col for c, col, _ in ORDER}
    x_sw, x_txt, x_sbw, x_dlr = 0.0, 0.055, 0.83, 1.0
    y, dy = 0.93, 0.105
    key.text(x_txt, y, "Outcome (per cent of the sample)", va="center", fontsize=7)
    key.text(x_sbw, y, "SBW", ha="right", va="center", fontsize=7, fontweight="bold")
    key.text(x_dlr, y, "DLR", ha="right", va="center", fontsize=7, fontweight="bold")
    for c in KEY:
        y -= dy
        key.add_patch(Rectangle((x_sw, y - 0.032), 0.035, 0.064, facecolor=color[c], edgecolor="none"))
        key.text(x_txt, y, label[c], va="center", fontsize=7)
        key.text(x_sbw, y, f"{100 * pl['sbw'][c]['frac']:.2f}", ha="right", va="center", fontsize=7)
        key.text(x_dlr, y, f"{100 * pl['dlr'][c]['frac']:.2f}", ha="right", va="center", fontsize=7)
    y -= 0.6 * dy
    key.plot([0, 1], [y, y], color="0.6", lw=0.5)
    for text, get in (("host assigned (per cent of the sample)", lambda p: p["frac_hosted"]),
                      ("wrong host (per cent of host assigned)", lambda p: p["contamination"]["of_hosted"])):
        y -= 0.75 * dy if text.startswith("host") else dy
        key.text(x_txt, y, text, va="center", fontsize=7)
        key.text(x_sbw, y, f"{100 * get(pl['sbw']):.2f}", ha="right", va="center", fontsize=7)
        key.text(x_dlr, y, f"{100 * get(pl['dlr']):.2f}", ha="right", va="center", fontsize=7)
    S.save(fig, a.output)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--accounting", required=True)
    ap.add_argument("--output", required=True)
    figure(ap.parse_args(argv))


if __name__ == "__main__":
    main()
