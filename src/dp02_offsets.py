"""SN offset from the truth host in units of the host's truth half-light radius (bulge, disk, and the
dominant component), against the SBW / DLR failure fractions, split into bulge- and disk-dominated hosts.

Without --shapes (OU2024) the offsets are read from the association table, which carries the sample's
offset_re_bulge / offset_re_disk / offset_re / bulge_dominated columns (skyCatalog shapes, ou24_sample)."""
from __future__ import annotations

import argparse
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq

from dp02_fig import TIER, binned_fraction, load, subtitle
import paper_style as S
from dp02_lib import BULGE_DOMINATED_BT, COLORS, HOSTLESS_CUT, P_TRUE, host_offsets, rung, sbw_hostless, sbw_success

EDGES = np.geomspace(0.03, 100, 29)
XLAB = {"bulge": "offset / bulge $R_e$", "disk": "offset / disc $R_e$",
        "own": "offset / $R_e$ of the dominant component"}


def failure_flags(df, cut, t):
    d, h = df.dlr_objectId.to_numpy(), df.host_objectId.to_numpy()
    ok = sbw_success(df, t)
    return {"true host not in the SBW credible set": (COLORS["sbw"], "-", ~ok),
            "DLR host is not the true host": (COLORS["dlr"], "-", d != h),
            "both of the above": ("#222222", "-", (d != h) & ~ok),
            "SBW hostless call": (COLORS["sbw"], ":", sbw_hostless(df, cut))}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--associations", required=True)
    ap.add_argument("--shapes", help="dp02_host_truth_shapes; omit when the associations carry the offsets")
    ap.add_argument("--tier", choices=sorted(TIER), default="dp02")
    ap.add_argument("--hostless-cut", required=True, choices=sorted(HOSTLESS_CUT))
    ap.add_argument("--p-threshold", required=True, choices=sorted(P_TRUE))
    ap.add_argument("--output", required=True)
    a = ap.parse_args(argv)
    cut, t = HOSTLESS_CUT[a.hostless_cut], P_TRUE[a.p_threshold]
    df = rung(load(a.associations), 4)   # method failures, not catalogue ones
    if a.shapes:
        attrs = df.attrs
        sh = pq.read_table(a.shapes).to_pandas(ignore_metadata=True).rename(columns={"galaxy_id": "host_galaxy"})
        df = df.merge(sh.drop(columns=["ra", "dec", "redshift"]), on="host_galaxy", how="inner")
        df.attrs = attrs
        off = host_offsets(df)
        shapes = "cosmoDC2 shapes"
    else:
        off = {"bulge": df.offset_re_bulge.to_numpy(float), "disk": df.offset_re_disk.to_numpy(float),
               "own": df.offset_re.to_numpy(float), "bulge_dominated": df.bulge_dominated.to_numpy(bool)}
        shapes = f"{TIER[a.tier]} skyCatalog shapes"
    flags = failure_flags(df, cut, t)
    bd = off["bulge_dominated"]
    classes = [("bulge-dominated hosts", bd), ("disc-dominated hosts", ~bd)]

    fig, axes = plt.subplots(3, 3, figsize=(S.FULL, 4.6), sharex=True, sharey="row", height_ratios=[3, 3, 1.6])
    summary = {}
    for j, comp in enumerate(("bulge", "disk", "own")):
        x = off[comp]
        for i, (cname, sel) in enumerate(classes):
            ax = axes[i, j]
            for lab, (color, ls, f) in flags.items():
                c, p, lo, hi, n = binned_fraction(x[sel], f[sel], EDGES)
                ok = n >= 20
                ax.fill_between(c[ok], lo[ok], hi[ok], color=color, alpha=0.12, lw=0)
                ax.plot(c[ok], p[ok], color=color, ls=ls, label=lab)
                if comp == "own":
                    summary.setdefault(cname, {})[lab] = {"x": c[ok].round(3).tolist(), "frac": p[ok].round(4).tolist(),
                                                          "n": n[ok].tolist()}
            ax.set_xscale("log"); ax.set_ylim(0, 1.02)
            if j == 0:
                ax.set_ylabel("fraction")
                S.panel(ax, f"{TIER[a.tier]}, {cname} ({int(sel.sum()):,})")
        ah = axes[2, j]
        for (cname, sel), color in zip(classes, ["#8c2d04", "#2c7fb8"]):
            ah.hist(x[sel & np.isfinite(x)], bins=EDGES, histtype="step", color=color, label=cname)
        ah.set_yscale("log"); ah.set_xlabel(XLAB[comp])
        if j == 0:
            ah.set_ylabel("number")
    axes[0, 0].legend(loc="upper left")
    h, l = axes[2, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=2, title="number of supernovae per bin")
    S.save(fig, a.output)
    json.dump(summary, sys.stderr, indent=None)
    print(file=sys.stderr)


if __name__ == "__main__":
    main()
