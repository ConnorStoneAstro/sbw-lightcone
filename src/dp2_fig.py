"""DP2 (no truth) summaries: SBW-DLR disagreement in the P_SBW-band framing, agreement versus d_DLR, band and
profile consistency, and the top-P_SBW / credible-set distributions against DP0.2.

Without a true host, SBW is scored against DLR's pick: P_SBW of the DLR host falls in a band (> 0.5,
t..0.5, < t), or SBW calls the transient hostless (flb_best < cut); DLR either names a host (the same object
as SBW's most probable host or another) or none (no candidate with d_DLR <= dlr_max).
"""
from __future__ import annotations

import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from dp02_fig import DP02_OPTIMA, binned_fraction, binned_mean, load, set_optima, subtitle
import paper_style as S
from dp02_lib import BANDS, COLORS, HOSTLESS_CUT, P_TRUE, PROFILES, dlr_in_sbw_set, p_dlr, sbw_hostless

PROFILE_SHORT = {"exponential": "exponential fit", "sersic": "free-$n$ S\u00e9rsic fit", "moments": "moment Gaussian"}
CATS = ("dlr_in_set", "dlr_excluded", "sbw_hostless_only", "dlr_hostless_only", "both_hostless")
CAT_LABEL = {"dlr_in_set": "DLR host in the SBW credible set", "dlr_excluded": "DLR host not in the SBW credible set",
             "sbw_hostless_only": "hostless for SBW only", "dlr_hostless_only": "hostless for DLR only", "both_hostless": "hostless for both"}
CAT_COLOR = {"dlr_in_set": COLORS["agree"], "dlr_excluded": "#7b4ea3", "sbw_hostless_only": COLORS["sbw"],
             "dlr_hostless_only": COLORS["dlr"], "both_hostless": "#bbbbbb"}


def categories(df, cut, t):
    """SBW (hostless at flb_best < cut) versus DLR (hostless beyond dlr_max) outcome per transient; where both
    assign a host, whether the DLR host is in SBW's credible set (P_SBW(DLR host) >= t). SBW's most probable host
    has no special meaning, so 'same host' is not a category (4 Nov 2026)."""
    sh = sbw_hostless(df, cut)
    dh = df["dlr_objectId"].to_numpy() < 0
    ins = dlr_in_sbw_set(df, t)
    return {"dlr_in_set": ~sh & ~dh & ins, "dlr_excluded": ~sh & ~dh & ~ins,
            "sbw_hostless_only": sh & ~dh, "dlr_hostless_only": ~sh & dh, "both_hostless": sh & dh}


def p_band_cells(df, cut, t):
    """Rows: P_SBW of the DLR host (> 0.5 / t..0.5 / < t) or SBW hostless; columns: DLR assigns a host or has
    none (the P-band rows then collapse to SBW host / SBW hostless)."""
    sh = sbw_hostless(df, cut)
    dh = df["dlr_objectId"].to_numpy() < 0
    p = p_dlr(df)
    rows = {"p_dlr_gt_0p5": ~sh & (p > 0.5), "p_dlr_t_to_0p5": ~sh & (p >= t) & (p <= 0.5),
            "p_dlr_lt_t": ~sh & (p < t), "sbw_hostless": sh}
    cols = {"dlr_hosted": ~dh}
    out = {f"{r}/{c}": int((rm & cm).sum()) for r, rm in rows.items() for c, cm in cols.items()}
    out["sbw_host/dlr_hostless"] = int((~sh & dh).sum())
    out["sbw_hostless/dlr_hostless"] = int((sh & dh).sum())
    out.update(n=len(df), p_threshold=t, sbw_hostless_cut=cut)
    return out


def summary(df, cut, t):
    n = len(df)
    c = {k: float(v.mean()) for k, v in categories(df, cut, t).items()}
    p = df["p_sbw_dlr"].to_numpy(dtype=float)
    hosted = df["dlr_objectId"].to_numpy() >= 0
    return {"n": n, **c,
            "disagree_any": c["dlr_excluded"] + c["sbw_hostless_only"] + c["dlr_hostless_only"],
            "disagree_note": "DLR host excluded by SBW (P < t) where both assign a host, or exactly one method hostless",
            "sbw_hostless": float(sbw_hostless(df, cut).mean()), "dlr_hostless": float((~hosted).mean()),
            "mean_p_sbw_of_dlr_host": float(np.nanmean(p[hosted])) if hosted.any() else np.nan,
            "p_sbw_max_median_hosted": float(np.nanmedian(df["p_sbw_max"].to_numpy(dtype=float)[~sbw_hostless(df, cut)])) if (~sbw_hostless(df, cut)).any() else np.nan,
            "p_sbw_max_gt_0p9_hosted": float((df["p_sbw_max"].to_numpy(dtype=float)[~sbw_hostless(df, cut)] > 0.9).mean()) if (~sbw_hostless(df, cut)).any() else np.nan,
            "frac_p_sbw_of_dlr_host_lt_t": float((np.nan_to_num(p[hosted]) < t).mean()) if hosted.any() else np.nan}


def read_sweep(path):
    t = pq.read_table(path)
    return t.to_pandas(ignore_metadata=True)


def disagreement_rate(df, sweep, rnd, out, hostless_cut, p_threshold):
    cut, t = HOSTLESS_CUT[hostless_cut], P_TRUE[p_threshold]
    res = {"definition": __doc__.split("\n\n")[1].replace("\n", " "),
           "headline": summary(df, cut, t), "p_band_matrix": p_band_cells(df, cut, t),
           "random_positions": {**summary(rnd, cut, t), "p_band_matrix": p_band_cells(rnd, cut, t)},
           "per_band": {}, "per_profile": {}, "band_flip": {}}
    prof, band = df.attrs.get("profile"), df.attrs.get("band")
    for b in BANDS:
        res["per_band"][b] = summary(sweep[(sweep.band == b) & (sweep.profile == prof)], cut, t)
    for p in PROFILES:
        res["per_profile"][p] = summary(sweep[(sweep.band == band) & (sweep.profile == p)], cut, t)
    for p in PROFILES:
        res["band_flip"][p] = band_changes(sweep, p, band, cut)
    res["profile_agreement"] = profile_agreement(sweep, band, cut)
    res["settings"] = df.attrs
    with open(out, "w") as f:
        json.dump(res, f, indent=2, default=float)


def band_changes(sweep, profile, ref, cut):
    """Per band: fraction of transients hosted by SBW in both bands whose most probable host differs from the
    reference band's, the same for DLR, and the fraction that changes hostless status."""
    s = sweep[sweep.profile == profile].set_index(["band", "sn_id"])
    r = s.loc[ref]
    out = {}
    for b in BANDS:
        x = s.loc[b].reindex(r.index)
        hs_r, hs_b = sbw_hostless(r, cut), sbw_hostless(x, cut)
        both = ~hs_r & ~hs_b
        dboth = (r.dlr_objectId.to_numpy() >= 0) & (x.dlr_objectId.to_numpy() >= 0)
        out[b] = {"sbw_host_changes": float((r.sbw_objectId.to_numpy() != x.sbw_objectId.to_numpy())[both].mean()),
                  "dlr_host_changes": float((r.dlr_objectId.to_numpy() != x.dlr_objectId.to_numpy())[dboth].mean()),
                  "sbw_hostless_status_changes": float((hs_r != hs_b).mean()),
                  "dlr_hostless_status_changes": float(((r.dlr_objectId.to_numpy() < 0) != (x.dlr_objectId.to_numpy() < 0)).mean()),
                  "n_both_hosted": int(both.sum())}
    return out


def profile_agreement(sweep, band, cut):
    s = sweep[sweep.band == band].set_index(["profile", "sn_id"])
    out = {}
    for i, p in enumerate(PROFILES):
        for q in PROFILES[i + 1:]:
            a, b = s.loc[p], s.loc[q].reindex(s.loc[p].index)
            both = ~sbw_hostless(a, cut) & ~sbw_hostless(b, cut)
            out[f"{p}_vs_{q}"] = {"same_sbw_host": float((a.sbw_objectId.to_numpy() == b.sbw_objectId.to_numpy())[both].mean()),
                                  "same_hostless_status": float((sbw_hostless(a, cut) == sbw_hostless(b, cut)).mean()),
                                  "n_both_hosted": int(both.sum())}
    return out


def agreement_vs_ddlr(df, out, hostless_cut, p_threshold):
    cut, t = HOSTLESS_CUT[hostless_cut], P_TRUE[p_threshold]
    agree = dlr_in_sbw_set(df, t)
    fig, axes = plt.subplots(2, 3, figsize=(S.FULL, 3.3), height_ratios=[3, 1], sharex="col", sharey="row")
    for j, (col, lab, edges, logx) in enumerate([
            ("d_dlr_min", f"smallest {S.DDLR}", np.linspace(0, 8, 17), False),
            ("sep_dlr", "separation of the DLR host [arcsec]", np.linspace(0, 20, 21), False),
            ("flb_best", S.FLB, np.geomspace(1e-3, 1, 13), True)]):
        x = df[col].to_numpy(dtype=float)
        ax = axes[0, j]
        c, p, lo, hi, n = binned_fraction(x, agree, edges)
        ax.fill_between(c, lo, hi, color=COLORS["agree"], alpha=0.2, lw=0)
        ax.plot(c, p, "o-", ms=2.5, color=COLORS["agree"], label="DLR host in the SBW credible set")
        c2, m2, _ = binned_mean(x, np.nan_to_num(df.p_sbw_dlr.to_numpy(dtype=float), nan=0.0), edges)
        ax.plot(c2, m2, "s-", ms=2.5, color=COLORS["dlr"], label=f"mean {S.PSBW} of the DLR host")
        c3, p3, _, _, _ = binned_fraction(x, sbw_hostless(df, cut), edges)
        ax.plot(c3, p3, "^-", ms=2.5, color=COLORS["sbw"], label="SBW hostless call")
        ax.set_ylim(0, 1.02)
        if j == 0:
            ax.axvline(float(df.attrs.get("dlr_max", "d4")[1:]), color=COLORS["ref"], ls=":", lw=0.8)
        if j == 2:
            ax.axvline(cut, color=COLORS["ref"], ls=":", lw=0.8)
            ax.set_xscale("log"); axes[1, j].set_xscale("log")
        axes[1, j].bar(c, n, width=np.diff(edges), color=COLORS["ref"], alpha=0.5)
        axes[1, j].set_xlabel(lab)
    axes[0, 0].set_ylabel("fraction"); axes[1, 0].set_ylabel("number")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper center", ncol=3)
    S.save(fig, out)


def band_consistency(df, sweep, out, hostless_cut, p_threshold):
    cut, t = HOSTLESS_CUT[hostless_cut], P_TRUE[p_threshold]
    prof, ref = df.attrs.get("profile"), df.attrs.get("band")
    x = np.arange(len(BANDS))
    fig, axes = plt.subplots(2, 2, figsize=(S.FULL, 4.7), sharex=True)
    (aa, ab), (ac, ad) = axes
    ticks = [f"${b}$" for b in BANDS]
    for p, ls in zip(PROFILES, ("-", "--", ":")):
        bc = band_changes(sweep, p, ref, cut)
        aa.plot(x, [bc[b]["sbw_host_changes"] for b in BANDS], "o", ms=3.5, ls=ls, color=COLORS["sbw"], label=f"SBW, {PROFILE_SHORT[p]}")
    bc = band_changes(sweep, prof, ref, cut)
    aa.plot(x, [bc[b]["dlr_host_changes"] for b in BANDS], "s-", ms=3.5, color=COLORS["dlr"], label="DLR")
    aa.set_ylabel("fraction"); aa.set_ylim(bottom=0)
    aa.legend(); S.panel(aa, f"(a) host differs from the ${ref}$-band host")
    # (b) categories per band, headline profile
    bottom = np.zeros(len(BANDS))
    for k in CATS:
        v = np.array([categories(sweep[(sweep.band == b) & (sweep.profile == prof)], cut, t)[k].mean() for b in BANDS])
        ab.bar(x, v, bottom=bottom, color=CAT_COLOR[k], label=CAT_LABEL[k], width=0.72, edgecolor="white", linewidth=0.6); bottom += v
    ab.set_ylim(0, 1); ab.set_ylabel("fraction of transients"); ab.grid(axis="x", visible=False)
    ab.legend(loc="lower center", fontsize=S.SMALL, frameon=True, framealpha=0.9, edgecolor="none")
    S.panel(ab, f"(b) SBW against DLR, {PROFILE_SHORT[prof]}")
    # (c) hostless fractions per band and profile
    for p, ls in zip(PROFILES, ("-", "--", ":")):
        aa_ = [sbw_hostless(sweep[(sweep.band == b) & (sweep.profile == p)], cut).mean() for b in BANDS]
        ac.plot(x, aa_, "o", ms=3.5, ls=ls, color=COLORS["sbw"], label=f"SBW, {PROFILE_SHORT[p]}")
    ac.plot(x, [(sweep[(sweep.band == b) & (sweep.profile == prof)].dlr_objectId < 0).mean() for b in BANDS], "s-", ms=3.5,
            color=COLORS["dlr"], label="DLR")
    ac.set_ylim(bottom=0); ac.set_ylabel("fraction")
    ac.legend(); S.panel(ac, "(c) hostless calls")
    # (d) profile agreement per band
    for (p, q), ls in zip([("exponential", "sersic"), ("exponential", "moments"), ("sersic", "moments")], ("-", "--", ":")):
        v = [profile_agreement(sweep, b, cut)[f"{p}_vs_{q}"]["same_sbw_host"] for b in BANDS]
        ad.plot(x, v, "o", ms=3.5, ls=ls, color=COLORS["agree"], label=f"{PROFILE_SHORT[p]} and {PROFILE_SHORT[q]}")
    ad.set_ylabel("fraction"); ad.set_ylim(top=1.005)
    ad.legend(loc="lower center"); S.panel(ad, "(d) same most probable host in two light models")
    for axis in (ac, ad):
        axis.set_xticks(x, ticks); axis.set_xlabel("band")
    S.save(fig, out)


def p_top_matrix(df):
    tops = df["p_top"].to_numpy()
    L = max(1, max(len(x) for x in tops))
    P = np.zeros((len(tops), L), np.float32)
    for i, x in enumerate(tops):
        P[i, :len(x)] = x
    return P


T_GRID = np.geomspace(1e-3, 0.5, 61)


def p_top_host(df, rnd, ref, out, hostless_cut):
    cut = HOSTLESS_CUT[hostless_cut]
    sets = [("Rubin DP2 transients", df, COLORS["sbw"], "-"), ("Rubin DP2 random positions", rnd, COLORS["agree"], "-"),
            ("DC2 supernovae", ref, "black", "--")]
    fig, (aa, ab) = plt.subplots(1, 2, figsize=(S.FULL, 2.6))
    edges = np.linspace(0, 1, 41)
    for lab, d, col, ls in sets:
        keep = ~sbw_hostless(d, cut)
        p = d.p_sbw_max.to_numpy(dtype=float)[keep]
        aa.hist(p, bins=edges, density=True, histtype="step", color=col, ls=ls, lw=1.0, label=f"{lab} ({keep.sum():,})")
        P = p_top_matrix(d[keep])
        ab.plot(T_GRID, [(P > t).sum(1).mean() for t in T_GRID], color=col, ls=ls, label=lab)
    aa.set_yscale("log"); aa.set_xlabel(f"{S.PSBW} of the most probable candidate"); aa.set_ylabel("density")
    aa.legend(loc="upper left"); S.panel(aa, "(a) transients given a host by SBW")
    ab.set_xscale("log"); ab.axvline(DP02_OPTIMA["credible_set_t"], color=COLORS["ref"], ls=":", lw=0.8)
    ab.set_xlabel(f"threshold $t$ on {S.PSBW}"); ab.set_ylabel("mean credible-set size")
    ab.legend(); S.panel(ab, "(b) size of the credible set")
    S.save(fig, out)


def agreement_matrix(df, rnd, out, hostless_cut, p_threshold):
    """Figure form of the P-band matrix (dp2_disagreement_rate) in the layout of dp02_agreement_matrix.
    (a) rows: P_SBW of the DLR host > 0.5 / t..0.5 / < t, or SBW hostless (flb_best < cut); columns: the DLR host is
    SBW's most probable host / another object / DLR hostless (where the P-band rows do not apply, the DLR-hostless
    column holds SBW hosted and SBW hostless). (b) SBW x DLR hosted / hostless for the transients where SBW's most
    probable host has P_SBW > t. (c) the same 2x2 on random positions, where hostless is the correct answer."""
    cut, t = HOSTLESS_CUT[hostless_cut], P_TRUE[p_threshold]
    n = len(df)
    sh = sbw_hostless(df, cut)
    d = df["dlr_objectId"].to_numpy()
    dh = d < 0
    p = p_dlr(df)
    rows = [(f"{S.PSBW}(DLR host) > 0.5", ~sh & ~dh & (p > 0.5)),
            (f"{t:g} $\\leq$ {S.PSBW}(DLR host) $\\leq$ 0.5", ~sh & ~dh & (p >= t) & (p <= 0.5)),
            (f"{S.PSBW}(DLR host) < {t:g}", ~sh & ~dh & (p < t)),
            ("SBW: hostless", sh)]
    cols = [("host assigned", ~dh), ("hostless", dh)]
    M = np.array([[int((r & c).sum()) for _, c in cols] for _, r in rows], dtype=float)
    M[:3, 1] = np.nan                       # P bands undefined without a DLR host
    n_sbw_hosted_dlr_hostless = int((~sh & dh).sum())
    fig, (ax, ab, ar) = plt.subplots(1, 3, figsize=(S.FULL, 2.7), width_ratios=[2.2, 1.7, 1.7])
    S.matrix(ax, M, n, [r for r, _ in rows], [c for c, _ in cols])
    ax.add_patch(plt.Rectangle((0.5, -0.5), 1, 3, facecolor="#eeeeee", edgecolor="none", zorder=2))
    ax.text(1, 1, f"SBW: host assigned\n{n_sbw_hosted_dlr_hostless:,}\n{100 * n_sbw_hosted_dlr_hostless / n:.2f}%",
            ha="center", va="center", fontsize=S.SMALL, zorder=3)
    S.panel(ax, f"(a) {S.SIM['dp2']}: {n:,} transients")
    ax.set_xlabel("DLR outcome")
    # (b) hosted / hostless 2x2 on every transient
    B = np.array([[int((r & c).sum()) for c in (dh, ~dh)] for r in (sh, ~sh)])
    S.matrix(ab, B, n, ["SBW: hostless", "SBW: host\nassigned"], ["hostless", "host assigned"])
    S.panel(ab, "(b) host or hostless"); ab.set_xlabel("DLR outcome")
    # (c) random positions
    hr = sbw_hostless(rnd, cut); dr = rnd["dlr_objectId"].to_numpy() < 0
    nr = len(rnd)
    R = np.array([[int((r & c).sum()) for c in (dr, ~dr)] for r in (hr, ~hr)])
    S.matrix(ar, R, nr, ["SBW: hostless", "SBW: host\nassigned"], ["hostless", "host assigned"])
    S.panel(ar, f"(c) {nr:,} random positions"); ar.set_xlabel("DLR outcome")
    S.save(fig, out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kind", choices=["disagreement_rate", "agreement_vs_ddlr", "band_consistency", "p_top_host", "agreement_matrix"])
    ap.add_argument("--associations", required=True, help="dp2_associations (headline band and profile)")
    ap.add_argument("--sweep", help="dp2_association_sweep (every band x profile)")
    ap.add_argument("--random", help="dp2_random_associations")
    ap.add_argument("--reference", help="dp02_associations, drawn dashed for comparison")
    ap.add_argument("--hostless-cut", required=True, choices=sorted(HOSTLESS_CUT))
    ap.add_argument("--p-threshold", choices=sorted(P_TRUE))
    ap.add_argument("--dp02-credible-metrics", help="dp02_credible_set_metrics json of this universe (p_top_host: the DP0.2 knee)")
    ap.add_argument("--output", required=True)
    a = ap.parse_args(argv)
    set_optima(credible_path=a.dp02_credible_metrics)
    df = load(a.associations)
    if a.kind == "disagreement_rate":
        disagreement_rate(df, read_sweep(a.sweep), load(a.random), a.output, a.hostless_cut, a.p_threshold)
    elif a.kind == "agreement_vs_ddlr":
        agreement_vs_ddlr(df, a.output, a.hostless_cut, a.p_threshold)
    elif a.kind == "band_consistency":
        band_consistency(df, read_sweep(a.sweep), a.output, a.hostless_cut, a.p_threshold)
    elif a.kind == "agreement_matrix":
        agreement_matrix(df, load(a.random), a.output, a.hostless_cut, a.p_threshold)
    elif a.kind == "p_top_host":
        ref = pq.read_table(a.reference, columns=["sbw_objectId", "p_sbw_max", "flb_best", "p_top"]).to_pandas(ignore_metadata=True)
        p_top_host(df, load(a.random), ref, a.output, a.hostless_cut)


if __name__ == "__main__":
    main()
