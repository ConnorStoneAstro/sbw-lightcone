"""OU2024 recovery in bins of true-host r magnitude, and the OU2024 / DP0.2 comparison at fixed host
magnitude.

OU2024 hosts are drawn ~1 dex too low in stellar mass (OU2024 paper 3.2.4), so they are fainter than
DC2's and the population-averaged recovery is not comparable between tiers; at fixed host magnitude
the association is the same geometry and photometry problem in both.

  by_host_mag     json: SBW / DLR recovery, SBW and DLR hostless fractions and SBW-DLR agreement per
                  host r bin, for all transients and for z < 1, plus the r < 24 summaries; on rung 4
                  (true host usable, the method's performance) and on rung 2 (the whole sample, where an
                  absent or cut host counts as a miss: the catalogue's selection function).
  dp02_comparison figure: SBW and DLR recovery versus host r for both tiers (OU2024 all z and z < 1) on
                  rung 4, the fraction of sample hosts that reach rung 4 per bin, and the host-magnitude
                  distributions, with OU2024 reweighted to DP0.2's host r distribution.
"""
from __future__ import annotations

import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from dp02_fig import binned_fraction, binned_mean, load, subtitle
import paper_style as S
from dp02_lib import COLORS, HOSTLESS_CUT, P_TRUE, RUNG_LABEL, dlr_in_sbw_set, p_true, rung, rung_mask, sbw_hostless, sbw_success, wilson

MAG_EDGES = [10, 20, 22, 23, 24, 25, 26, 27, 35]
FINE = np.arange(16, 29.01, 0.5)


def stats(d, cut, t):
    n = len(d)
    hl = sbw_hostless(d, cut)
    ok, agr = sbw_success(d, t), dlr_in_sbw_set(d, t)
    ps, ls, hs = wilson(int(ok.sum()), n)
    pd_, ld, hd = wilson(int(d.dlr_correct.sum()), n)
    pt = p_true(d)
    return {"n": n, "mean_p_sbw_true": float(pt.mean()) if n else np.nan,
            "mean_p_sbw_true_with_hostless_cut": float(np.where(hl, 0.0, pt).mean()) if n else np.nan,
            "sbw_recovery": ps, "sbw_recovery_ci68": [ls, hs], "dlr_recovery": pd_, "dlr_recovery_ci68": [ld, hd],
            "sbw_recovery_with_hostless_cut": float((ok & ~hl).mean()) if n else np.nan,
            "sbw_hostless_fraction": float(hl.mean()) if n else np.nan,
            "dlr_hostless_fraction": float(d.dlr_hostless.mean()) if n else np.nan,
            "agreement": float(agr.mean()) if n else np.nan,
            "true_host_in_candidates": float(d.true_in_cand.mean()) if n else np.nan,
            "dlr_right_sbw_excludes": int((d.dlr_correct.to_numpy() & ~ok).sum()),
            "sbw_in_set_dlr_wrong_or_none": int((ok & ~d.dlr_correct.to_numpy()).sum()),
            "definitions": "sbw_recovery: P_SBW(true) >= t (true host in the credible set); agreement: P_SBW(DLR host) >= t"}


def by_host_mag(df, cut, t, out):
    import pandas as pd
    res = {"bins_r": MAG_EDGES, "sbw_hostless_cut": cut, "p_true_threshold": t,
           "rung_note": "rung4 = true host usable by both methods (the method's performance); rung2 = the whole sample, "
                        "an absent or cut true host counting as a miss (the catalogue's selection function)"}
    for r in (4, 2):
        dr = rung(df, r)
        res[f"rung{r}"] = {"label": RUNG_LABEL[r]}
        for name, d in [("all_z", dr), ("z_lt_1", dr[dr.sn_redshift < 1])]:
            b = pd.cut(d.host_mag_r, MAG_EDGES)
            res[f"rung{r}"][name] = {"all": stats(d, cut, t), "host_r_lt_24": stats(d[d.host_mag_r < 24], cut, t),
                                     "bins": {str(k): stats(g, cut, t) for k, g in d.groupby(b, observed=False)}}
    res["settings"] = df.attrs
    with open(out, "w") as f:
        json.dump(res, f, indent=2, default=float)


def reweighted(ou, dp, flag):
    """OU2024 recovery (or mean P_SBW(true) for flag "p_true") reweighted to DP0.2's host-r distribution
    (bins of FINE; empty OU2024 bins dropped)."""
    y = p_true(ou) if flag == "p_true" else ou[flag].to_numpy(float)
    k_ou, _ = np.histogram(ou.host_mag_r, FINE, weights=y)
    n_ou, _ = np.histogram(ou.host_mag_r, FINE)
    n_dp, _ = np.histogram(dp.host_mag_r, FINE)
    ok = n_ou > 0
    w = n_dp[ok] / n_dp[ok].sum()
    return float((w * k_ou[ok] / n_ou[ok]).sum()), float(n_dp[~ok].sum() / n_dp.sum())


def dp02_comparison(ou2, dp2, out):
    """Recovery at fixed host magnitude on the two simulations (usable-host subsets) and the host-magnitude
    distributions. Solid lines are DC2 and dashed lines OpenUniverse2024 in both panels. (Until 1 Dec 2026 a
    third panel repeated the first with OpenUniverse2024 cut at z < 1; the cut removes under one per cent of
    its supernovae and the panel was indistinguishable from the first.)"""
    from matplotlib.lines import Line2D
    ou, dp = rung(ou2, 4), rung(dp2, 4)
    fig, (ax, ah) = plt.subplots(1, 2, figsize=(S.FULL, 2.9), width_ratios=[1.45, 1])
    for d2, ls in [(dp2, "-"), (ou2, "--")]:   # fraction of sample hosts that are usable
        c, p, lo, hi, n = binned_fraction(d2.host_mag_r.to_numpy(float), rung_mask(d2, 4), FINE)
        ax.plot(c[n >= 30], p[n >= 30], color=COLORS["ref"], ls=ls, lw=0.9)
    for d, ls in [(dp, "-"), (ou, "--")]:
        x = d.host_mag_r.to_numpy(float)
        c, m, se = binned_mean(x, p_true(d), FINE)
        _, _, _, _, n = binned_fraction(x, d.dlr_correct.to_numpy(), FINE)
        ok = n >= 30
        ax.fill_between(c[ok], (m - se)[ok], (m + se)[ok], color=COLORS["sbw"], alpha=0.12, lw=0)
        ax.plot(c[ok], m[ok], color=COLORS["sbw"], ls=ls)
        c, p, lo, hi, n = binned_fraction(x, d.dlr_correct.to_numpy(), FINE)
        ax.fill_between(c[ok], lo[ok], hi[ok], color=COLORS["dlr"], alpha=0.12, lw=0)
        ax.plot(c[ok], p[ok], color=COLORS["dlr"], ls=ls)
    ax.set_ylim(0, 1.02); ax.set_xlim(16, 28.5); ax.set_xlabel("true host $r$ [mag]"); ax.set_ylabel("fraction")
    S.panel(ax, "(a) recovery at fixed host magnitude")
    for d, ls in [(dp, "-"), (ou, "--")]:
        ah.hist(d.host_mag_r, bins=FINE, density=True, histtype="step", color="#333333", ls=ls, lw=1.0)
    ah.set_xlabel("true host $r$ [mag]"); ah.set_ylabel("density"); ah.set_xlim(16, 28.5)
    S.panel(ah, "(b) magnitudes of the usable hosts")
    handles = [Line2D([], [], color=COLORS["sbw"], label=f"mean {S.PSBW}(true host)"),
               Line2D([], [], color=COLORS["dlr"], label="DLR host = true host"),
               Line2D([], [], color=COLORS["ref"], lw=0.9, label="fraction of sample hosts that are usable"),
               Line2D([], [], color="#333333", ls="-", label=f"DC2 ({len(dp):,})"),
               Line2D([], [], color="#333333", ls="--", label=f"OpenUniverse2024 ({len(ou):,})")]
    fig.legend(handles=handles, loc="outside lower center", ncol=5, columnspacing=1.2, handlelength=1.6)
    S.save(fig, out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kind", choices=["by_host_mag", "dp02_comparison"])
    ap.add_argument("--associations", required=True, help="ou24_associations")
    ap.add_argument("--dp02-associations")
    ap.add_argument("--hostless-cut", choices=sorted(HOSTLESS_CUT))
    ap.add_argument("--p-threshold", choices=sorted(P_TRUE))
    ap.add_argument("--output", required=True)
    a = ap.parse_args(argv)
    df = load(a.associations)
    if a.kind == "by_host_mag":
        by_host_mag(df, HOSTLESS_CUT[a.hostless_cut], P_TRUE[a.p_threshold], a.output)
    else:
        dp02_comparison(df, load(a.dp02_associations), a.output)


if __name__ == "__main__":
    main()
