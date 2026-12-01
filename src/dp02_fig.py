"""Figures and the recovery metric from one DP0.2 association table.

Every truth metric stands on a rung of the sample ladder (dp02_lib.RUNGS): the association table is rung 2
(the sample, host-unmatched SNe included); the method's own performance is measured on rung 4 (true host
usable by both methods), which is what every figure here uses unless it says otherwise; recovery.json also
reports rungs 2 and 3."""
from __future__ import annotations

import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from dp02_lib import (CAL_EDGES, COLORS, DLR_MAX, HOSTLESS_CUT, P_TRUE, RUNGS, RUNG_LABEL, calibration_curve, dlr_cols,
                      dlr_hostless, dlr_in_sbw_set, has_truth, p_true, prob_matrix_cells, prob_rows, random_cells, rung,
                      sbw_success,
                      rung_counts, rung_mask, sbw_hostless, wilson)

import paper_style as S   # noqa: E402  (sets rcParams)

TIER = {k: S.SIM[k] for k in ("dp02", "ou24", "dp2")}
LABEL = {"tier": "DC2"}   # set from --tier; the figure titles name the simulation
RUNG = {"rung": "auto"}   # set from --rung: auto = rung 4 where the table has reference hosts, none on DP2


def at_rung(df):
    """The table on the rung the figures stand on (see dp02_lib.RUNGS): rung 4 unless --rung says otherwise,
    and the whole table where there is no truth to rank against (DP2)."""
    r = RUNG["rung"]
    if r == "none" or (r == "auto" and not has_truth(df)):
        return df
    return rung(df, 4 if r == "auto" else int(r))



def load(path):
    t = pq.read_table(path)
    df = t.to_pandas(ignore_metadata=True)
    df.attrs = {k.decode(): v.decode() for k, v in (t.schema.metadata or {}).items() if not k.startswith(b"pandas")}
    return df


def subtitle(df):
    a = df.attrs
    r = f" | rung {a['rung']}" if "rung" in a else ""
    return (f"{a.get('profile', '?')} | band {a.get('band', '?')} | {a.get('search_radius', '?')} | d_DLR<={a.get('dlr_max', '?')[1:]} "
            f"({a.get('dlr_radius', '?')}) | quality {a.get('candidate_quality', '?')}{r} | N={len(df)}")


def rung_stats(df, cut, t):
    hl = sbw_hostless(df, cut)
    pt = p_true(df)
    ok = sbw_success(df, t)
    n = len(df)
    return {"n": n, "mean_p_sbw_true": float(pt.mean()) if n else np.nan,
            "mean_p_sbw_true_with_hostless_cut": float(np.where(hl, 0.0, pt).mean()) if n else np.nan,
            "sbw_recovery": float(ok.mean()) if n else np.nan,
            "sbw_recovery_with_hostless_cut": float((ok & ~hl).mean()) if n else np.nan,
            "dlr_recovery": float(df.dlr_correct.mean()) if n else np.nan,
            "agreement": float(dlr_in_sbw_set(df, t).mean()) if n else np.nan,
            "sbw_hostless_fraction": float(hl.mean()) if n else np.nan,
            "dlr_hostless_fraction": float(df.dlr_hostless.mean()) if n else np.nan}


def recovery(df, out, hostless_cut, rnd, p_threshold):
    cut, t = HOSTLESS_CUT[hostless_cut], P_TRUE[p_threshold]
    ladder = rung_counts(df)
    by_rung = {f"rung{r}": {"label": RUNG_LABEL[r], **rung_stats(rung(df, r), cut, t)} for r in RUNGS}
    df = at_rung(df)
    n = len(df)
    pt = p_true(df)
    bands = {k: float(v.mean()) for k, v in prob_rows(df, cut, t).items()}
    hl = sbw_hostless(df, cut)
    ok, agr = sbw_success(df, t), dlr_in_sbw_set(df, t)
    kh = int((ok & ~hl).sum())
    ph, lh, hh = wilson(kh, n)
    ks, kd = int(ok.sum()), int(df.dlr_correct.sum())
    ps, ls, hs = wilson(ks, n); pd_, ld, hd = wilson(kd, n)
    _, ece, n_cal = calibration_curve(df, cut)
    res = {"n": n, "rung": 4, "rung_note": "headline numbers on rung 4 (true host usable by both methods); "
                                          "'ladder' counts the sample at every rung and 'by_rung' repeats the main numbers there",
           "ladder": ladder, "by_rung": by_rung,
           "mean_p_sbw_true": float(pt.mean()), "mean_p_sbw_true_se": float(pt.std(ddof=1) / np.sqrt(n)),
           "mean_p_sbw_true_with_hostless_cut": float(np.where(hl, 0.0, pt).mean()),
           "mean_p_sbw_true_note": "expected recovery if each SN's host were drawn from the SBW probabilities "
                                   "(rung 4; in by_rung P = 0 where the true host is not a surviving candidate)",
           "p_true_threshold": t, "p_true_bands": bands,
           "sbw_recovery": ps, "sbw_recovery_ci68": [ls, hs],
           "sbw_recovery_note": "P_SBW(true host) >= p_true_threshold: the true host is in SBW's credible set (the most "
                                "probable host has no special meaning; before 4 Nov 2026 this was 'most probable = true')",
           "dlr_recovery": pd_, "dlr_recovery_ci68": [ld, hd],
           "agreement": float(agr.mean()),
           "agreement_note": "P_SBW(DLR host) >= p_true_threshold: the DLR host is in SBW's credible set (0 where DLR "
                             "names none)",
           "dlr_hostless_fraction": float(df.dlr_hostless.mean()),
           "sbw_no_host_fraction": float((df.sbw_objectId < 0).mean()),
           "true_host_in_candidates": float(df.true_in_cand.mean()),
           "median_p_sbw_true": float(np.nanmedian(df.p_sbw_true)),
           "expected_calibration_error": ece, "calibration_n_sne": n_cal,
           "expected_calibration_error_note": "candidate-level: sum over P bins of |true hosts - summed P| per SN, on SNes SBW keeps "
                                              "as hosted (flb_best >= cut) whose true host is a surviving candidate",
           "disagree_sbw_right": float((~agr & ok).mean()),
           "disagree_dlr_right": float((~agr & df.dlr_correct).mean()),
           "disagree_note": "DLR host outside SBW's credible set, split by which method holds the true host",
           "sbw_hostless_cut": cut, "sbw_hostless_fraction": float(hl.mean()),
           "sbw_recovery_with_hostless_cut": ph, "sbw_recovery_with_hostless_cut_ci68": [lh, hh],
           "agreement_matrix": prob_matrix_cells(df, cut, t),
           "random_matrix": random_cells(rnd, cut),
           "settings": df.attrs}
    with open(out, "w") as f:
        json.dump(res, f, indent=2, default=float)


def plot_calibration(ax, df, cut, label=None, color=COLORS["sbw"], log=True, note=True):
    cc, ece, nsn = calibration_curve(df, cut)
    cc = cc[cc.n_cand > 0]
    lim = (CAL_EDGES[0] * 0.8, 1.05)
    ax.plot(lim, lim, color=COLORS["ref"], lw=0.8, ls="--", zorder=1)
    ax.errorbar(cc.p_mean, cc.frac_true, yerr=[np.clip(cc.frac_true - cc.lo, 0, None), np.clip(cc.hi - cc.frac_true, 0, None)],
                fmt="o", ms=3, color=color, capsize=1.5, lw=0.8, label=label)
    if log:
        ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(*lim); ax.set_ylim(*lim)
    ax.set_xlabel(f"{S.PSBW} of a candidate"); ax.set_ylabel("fraction that are the true host")
    if note:
        ax.text(0.04, 0.96, f"calibration error {ece:.3f}\n{nsn:,} supernovae", transform=ax.transAxes, va="top", fontsize=7)
    return cc, ece


def calibration(df, out, hostless_cut):
    cut = HOSTLESS_CUT[hostless_cut]
    fig, axes = plt.subplots(2, 2, figsize=(S.FULL, 3.5), height_ratios=[3, 1], sharex="col")
    (ax, az), (ah, ahz) = axes
    cc, ece = plot_calibration(ax, df, cut)
    plot_calibration(az, df, cut, log=False, note=False)
    az.set_xlim(0.45, 1.02); az.set_ylim(0.45, 1.02); az.set_ylabel("")
    S.panel(ax, LABEL["tier"]); S.panel(az, f"{S.PSBW} > 0.5, linear axes")
    ax.set_xlabel(""); az.set_xlabel("")
    for axis in (ah, ahz):
        axis.bar(cc.p_mean, cc.n_cand, width=0.08 * cc.p_mean if axis is ah else 0.012, color=COLORS["ref"], alpha=0.5, label="candidates")
        axis.bar(cc.p_mean, cc.n_true, width=0.05 * cc.p_mean if axis is ah else 0.008, color=COLORS["sbw"], alpha=0.8, label="true hosts")
        axis.set_yscale("log"); axis.set_xlabel(f"{S.PSBW} of a candidate")
    ah.set_xscale("log"); ah.set_ylabel("number per bin"); ah.legend(loc="upper left", ncol=2)
    S.save(fig, out)


def agreement_matrix(df, out, hostless_cut, rnd, p_threshold, survivors_only=True):
    """Real-SN panel restricted (survivors_only) to rung 4: SNe whose true host passed the catalogue (cat1) and
    object-table (cat2) cuts for both methods, so every cell is an association outcome; the random-position
    panel is unchanged."""
    cut, t = HOSTLESS_CUT[hostless_cut], P_TRUE[p_threshold]
    full = len(df)
    if survivors_only:
        df = at_rung(df)
    pr, dc = prob_rows(df, cut, t), dlr_cols(df)
    rows = [(f"{S.PSBW}(true) > 0.5", pr["p_gt_0p5"]),
            (f"{t:g} $\\leq$ {S.PSBW}(true) $\\leq$ 0.5", pr["p_t_to_0p5"]),
            (f"{S.PSBW}(true) < {t:g}", pr["p_lt_t"]),
            ("SBW: hostless", pr["sbw_hostless"])]
    cols = [("true host", dc["dlr_true"]), ("another object", dc["dlr_wrong"]), ("hostless", dc["dlr_hostless"])]
    n = len(df)
    M = np.array([[int((r & c).sum()) for _, c in cols] for _, r in rows])
    fig, (ax, ar) = plt.subplots(1, 2, figsize=(S.FULL, 2.7), width_ratios=[3, 2])
    S.matrix(ax, M, n, [r for r, _ in rows], [c for c, _ in cols])
    S.panel(ax, f"{LABEL['tier']}: {n:,} supernovae with a usable true host")
    ax.set_xlabel("DLR outcome")
    # random positions: no host exists, so hostless is the correct answer
    hr = sbw_hostless(rnd, cut); dr = rnd["dlr_objectId"].to_numpy() < 0
    nr = len(rnd)
    R = np.array([[int((r & c).sum()) for c in (dr, ~dr)] for r in (hr, ~hr)])
    S.matrix(ar, R, nr, ["SBW: hostless", "SBW: host\nassigned"], ["hostless", "host assigned"])
    S.panel(ar, f"{nr:,} random positions")
    ar.set_xlabel("DLR outcome")
    S.save(fig, out)


def binned_fraction(x, flag, edges):
    idx = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(edges) - 2)
    ok = np.isfinite(x) & (x >= edges[0]) & (x < edges[-1])
    n = np.bincount(idx[ok], minlength=len(edges) - 1)
    k = np.bincount(idx[ok], weights=flag[ok].astype(float), minlength=len(edges) - 1)
    p, lo, hi = wilson(k, n)
    return 0.5 * (edges[1:] + edges[:-1]), p, lo, hi, n


def binned_mean(x, y, edges):
    """Bin centres, mean of y and its standard error per bin."""
    idx = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(edges) - 2)
    ok = np.isfinite(x) & (x >= edges[0]) & (x < edges[-1])
    n = np.bincount(idx[ok], minlength=len(edges) - 1)
    s1 = np.bincount(idx[ok], weights=y[ok], minlength=len(edges) - 1)
    s2 = np.bincount(idx[ok], weights=y[ok] ** 2, minlength=len(edges) - 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        m = s1 / n
        se = np.sqrt(np.clip(s2 / n - m ** 2, 0, None) / np.maximum(n - 1, 1))
    return 0.5 * (edges[1:] + edges[:-1]), m, se


def agreement_vs_ddlr(df, out, p_threshold):
    t = P_TRUE[p_threshold]
    df = at_rung(df)
    fig, axes = plt.subplots(2, 2, figsize=(S.COL, 3.1), height_ratios=[3, 1], sharex="col", sharey="row")
    for j, (col, lab) in enumerate([("d_dlr_true", f"{S.DDLR} of the true host"), ("d_dlr_min", f"smallest {S.DDLR}")]):
        x = df[col].to_numpy(dtype=float)
        edges = np.linspace(0, 6, 25)
        c, p, lo, hi, n = binned_fraction(x, dlr_in_sbw_set(df, t), edges)
        ax = axes[0, j]
        ax.fill_between(c, lo, hi, color=COLORS["agree"], alpha=0.2, lw=0)
        ax.plot(c, p, color=COLORS["agree"], label="DLR host in the SBW credible set")
        c2, p2, _ = binned_mean(x, p_true(df), edges)
        ax.plot(c2, p2, color=COLORS["sbw"], label=f"mean {S.PSBW}(true host)")
        c3, p3, lo3, hi3, _ = binned_fraction(x, df.dlr_correct.to_numpy(), edges)
        ax.plot(c3, p3, color=COLORS["dlr"], label="DLR host = true host")
        ax.set_ylim(0, 1.02)
        ax.axvline(float(df.attrs.get("dlr_max", "d4")[1:]), color=COLORS["ref"], ls=":", lw=0.8)
        axes[1, j].bar(c, n, width=edges[1] - edges[0], color=COLORS["ref"], alpha=0.5)
        axes[1, j].set_yscale("log"); axes[1, j].set_xlabel(lab)
    axes[0, 0].set_ylabel("fraction"); axes[1, 0].set_ylabel("number")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper center", ncol=1, title=LABEL["tier"])
    S.save(fig, out)


XSPEC = {
    "ddlr": ("d_dlr_true", "$d_{\\mathrm{DLR}}$ of the true host", np.linspace(0, 6, 25), False),
    "separation": ("sep_true", "supernova-host separation [arcsec]", np.geomspace(0.05, 30, 25), True),
    "host_mag": ("host_mag_r", "true host $r$ [mag]", np.linspace(16, 29, 27), False),
    "redshift": ("sn_redshift", "supernova redshift", np.linspace(0, 1.5, 31), False),
}


def recovery_vs(df, out, xkey, p_threshold):
    t = P_TRUE[p_threshold]
    df = at_rung(df)
    col, lab, edges, logx = XSPEC[xkey]
    x = df[col].to_numpy(dtype=float)
    if xkey == "redshift" and np.nanmax(x) > edges[-1]:   # OU2024 transients reach z ~ 3
        edges = np.linspace(0, 3, 31)
    fig, (ax, ah) = plt.subplots(2, 1, figsize=(S.COL, 2.7), height_ratios=[3, 1], sharex=True)
    c, m, se = binned_mean(x, p_true(df), edges)
    ax.fill_between(c, m - se, m + se, color=COLORS["sbw"], alpha=0.15, lw=0)
    ax.plot(c, m, color=COLORS["sbw"], label=f"mean {S.PSBW}(true host)")
    c, p, lo, hi, n = binned_fraction(x, sbw_success(df, t), edges)
    ax.plot(c, p, color=COLORS["sbw"], ls="--", lw=0.9, label="true host in the SBW credible set")
    c, p, lo, hi, n = binned_fraction(x, df.dlr_correct.to_numpy(), edges)
    ax.fill_between(c, lo, hi, color=COLORS["dlr"], alpha=0.15, lw=0)
    ax.plot(c, p, color=COLORS["dlr"], label="DLR host = true host")
    c, p, lo, hi, n = binned_fraction(x, dlr_in_sbw_set(df, t), edges)
    ax.plot(c, p, color=COLORS["agree"], ls=":", lw=0.9, label="DLR host in the SBW credible set")
    ax.set_ylim(0, 1.02); ax.set_ylabel("fraction")
    if xkey in ("separation", "ddlr"):   # one legend per row of the paper figure
        ax.legend(loc="lower left")
    ah.bar(c, n, width=np.diff(edges), color=COLORS["ref"], alpha=0.5)
    ah.set_yscale("log"); ah.set_ylabel("number"); ah.set_xlabel(lab)
    if logx:
        ax.set_xscale("log")
    S.panel(ax, LABEL["tier"])
    S.save(fig, out)


def p_true_host(df, out, p_threshold):
    t = P_TRUE[p_threshold]
    n2 = len(df)
    df = at_rung(df)
    p = df.p_sbw_true.to_numpy(dtype=float)
    ok = np.isfinite(p) & (p > 0)
    lp = np.log10(np.clip(p, 1e-12, 1))
    edges = np.linspace(-12, 0, 49)
    fig, ax = plt.subplots(figsize=(S.COL, 2.5))
    ax.hist(lp[ok & (p >= t)], bins=edges, color=COLORS["sbw"], alpha=0.7, label=f"$P \\geq$ {t:g}: true host in the credible set")
    ax.hist(lp[ok & (p < t)], bins=edges, color=COLORS["dlr"], alpha=0.7, label=f"$P$ < {t:g}: true host excluded")
    ax.axvline(np.log10(t), color=COLORS["ref"], ls=":", lw=1)
    ax.set_yscale("log"); ax.set_xlabel("$\\log_{10} P_{\\mathrm{SBW}}$(true host)"); ax.set_ylabel("number of supernovae")
    nz = int((np.isfinite(p) & (p <= 0)).sum())
    ax.text(0.02, 0.95, f"P = 0: {nz:,}; P < {t:g}: {int((np.nan_to_num(p) < t).sum()):,}\nusable hosts: {len(df):,} of {n2:,}",
            transform=ax.transAxes, va="top", fontsize=7)
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0.0, 0.8))
    S.panel(ax, LABEL["tier"])
    S.save(fig, out)


# ---------------------------------------------------------------- hostless indicator
FLB_GRID = np.geomspace(1e-5, 1, 121)
DLR_GRID = np.linspace(0, 12, 121)
# The DP0.2 optima every tier is scored at (Youden-J optima of dp02_hostless_metrics, the knee of
# dp02_credible_set_metrics), so OU2024, DES and DP2 are held-out tests of whether they transfer. Since 2 Nov
# 2026 they are read from the DP0.2 outputs of the same universe (--dp02-hostless-metrics /
# --dp02-credible-metrics; "own" on the DP0.2 tier computes them in place), not frozen constants.
DP02_OPTIMA = {"flb_best": np.nan, "d_dlr_min": np.nan, "credible_set_t": np.nan, "source": "unset"}


def set_optima(hostless_path=None, credible_path=None):
    """Fill DP02_OPTIMA from the DP0.2 metric files of this universe ("own" = compute from the tables later)."""
    if hostless_path and hostless_path != "own":
        h = json.load(open(hostless_path))
        DP02_OPTIMA["flb_best"] = float(h["youden_J"]["sbw_flb_best"]["t_opt"])
        DP02_OPTIMA["d_dlr_min"] = float(h["youden_J"]["dlr_d_dlr_min"]["t_opt"])
        DP02_OPTIMA["source"] = hostless_path
    if credible_path and credible_path != "own":
        DP02_OPTIMA["credible_set_t"] = float(json.load(open(credible_path))["knee"]["t"])
        DP02_OPTIMA["source"] = credible_path


def own_optima(df, rnd):
    """The DP0.2 tier scoring itself: its own J optima are the reference."""
    if not np.isfinite(DP02_OPTIMA["flb_best"]):
        DP02_OPTIMA["flb_best"] = youden(df, rnd, "flb_best", FLB_GRID)[1]["t_opt"]
        DP02_OPTIMA["d_dlr_min"] = youden(df, rnd, "d_dlr_min", DLR_GRID)[1]["t_opt"]
        DP02_OPTIMA["source"] = "own"


def transfer_points():
    return {"flb_best": (0.01, DP02_OPTIMA["flb_best"], 0.05), "d_dlr_min": (DP02_OPTIMA["d_dlr_min"], 4.0)}


def rejected(flag):
    flag = np.asarray(flag)
    return wilson(int(flag.sum()), len(flag))


def sweep(df, rnd, rule, grid):
    """Real-kept and random-rejected fractions (with Wilson bands) for every threshold in ``grid``."""
    real = np.array([rejected(~rule(df, t)) for t in grid])
    rand = np.array([rejected(rule(rnd, t)) for t in grid])
    return real, rand


RULES = {"flb_best": lambda d, t: sbw_hostless(d, t, "flb_best"),
         "flb_max": lambda d, t: sbw_hostless(d, t, "flb_max"),
         "d_dlr_min": dlr_hostless}


def youden(df, rnd, rule, grid):
    """Youden's J = real kept + random rejected - 1 for every threshold, and the J-optimal threshold."""
    real, rand = sweep(df, rnd, RULES[rule], grid)
    j = real[:, 0] + rand[:, 0] - 1
    k = int(np.argmax(j))
    return j, {"t_opt": float(grid[k]), "J_max": float(j[k]), "real_kept": float(real[k, 0]),
               "random_rejected": float(rand[k, 0])}


def transfer(df, rnd):
    """Real kept, random rejected and J at the frozen DP0.2 thresholds and the defaults, next to this table's own
    J optimum and the J lost by using the DP0.2 value instead."""
    own_optima(df, rnd)
    out = {"dp02_optima": dict(DP02_OPTIMA)}
    for rule, ts in transfer_points().items():
        _, own = youden(df, rnd, rule, FLB_GRID if rule != "d_dlr_min" else DLR_GRID)
        pts = []
        for t in ts:
            k, r = float((~RULES[rule](df, t)).mean()), float(RULES[rule](rnd, t).mean())
            pts.append({"threshold": t, "real_kept": k, "random_rejected": r, "J": k + r - 1,
                        "J_minus_own_max": k + r - 1 - own["J_max"]})
        out[rule] = {"own_optimum": own, "at": pts}
    return out


def roc_curves(df, rnd):
    """The full ROC sweeps (real kept, random rejected per threshold) so a figure can be drawn from the json
    without the tables (hostless_roc_tiers combines the four tiers from their metric files)."""
    out = {"flb_grid": FLB_GRID.tolist(), "d_dlr_grid": DLR_GRID.tolist()}
    for rule, grid in (("flb_best", FLB_GRID), ("flb_max", FLB_GRID), ("d_dlr_min", DLR_GRID)):
        real, rand = sweep(df, rnd, RULES[rule], grid)
        out[rule] = {"real_kept": real[:, 0].round(5).tolist(), "random_rejected": rand[:, 0].round(5).tolist()}
    return out


def hostless_metrics(df, rnd, out, p_threshold=None):
    n2 = len(df)
    df = at_rung(df)
    own_optima(df, rnd)
    ok = sbw_success(df, P_TRUE[p_threshold]) if p_threshold and has_truth(df) else None

    def point(rule, t):
        kept = ~RULES[rule](df, t); rej = RULES[rule](rnd, t)
        pk, lk, hk = wilson(int(kept.sum()), len(df)); pr, lr, hr = wilson(int(rej.sum()), len(rnd))
        on_gal = (~rej) & (rnd.p_sbw_max.to_numpy(dtype=float) > 0.5)
        return {"threshold": t, "real_kept": pk, "real_kept_ci68": [lk, hk],
                "real_kept_and_true_in_set": float((kept & ok).mean()) if ok is not None else None,
                "random_rejected": pr, "random_rejected_ci68": [lr, hr],
                "random_kept_with_p_sbw_gt_0p5": float(on_gal.mean())}
    p = rnd.p_sbw_max.to_numpy(dtype=float)
    res = {"n_real": len(df), "n_sample": n2, "rung": 4, "n_random": len(rnd),
           "random_with_no_candidate": float((rnd.n_cand_used == 0).mean()),
           "random_with_no_sbw_host": float((rnd.sbw_objectId < 0).mean()),
           "random_p_sbw_gt_0p5": float((p > 0.5).mean()),
           "random_p_sbw_gt_0p9": float((p > 0.9).mean()),
           "real_with_no_sbw_host": float((df.sbw_objectId < 0).mean()),
           "sbw_flb_best": [point("flb_best", t) for t in (0.001, 0.01, 0.05, 0.1)],
           "sbw_flb_max": [point("flb_max", t) for t in (0.001, 0.01, 0.05, 0.1)],
           "dlr_d_dlr_min": [point("d_dlr_min", t) for t in (3.0, 4.0, 5.0)],
           "youden_J": {"definition": "J = real kept + random rejected - 1, maximised over the threshold grid",
                        "sbw_flb_best": youden(df, rnd, "flb_best", FLB_GRID)[1],
                        "sbw_flb_max": youden(df, rnd, "flb_max", FLB_GRID)[1],
                        "dlr_d_dlr_min": youden(df, rnd, "d_dlr_min", DLR_GRID)[1],
                        "flb_grid": [float(FLB_GRID[0]), float(FLB_GRID[-1]), len(FLB_GRID), "log"],
                        "d_dlr_grid": [float(DLR_GRID[0]), float(DLR_GRID[-1]), len(DLR_GRID), "linear"]},
           "dp02_optima_transfer": transfer(df, rnd),
           "curves": roc_curves(df, rnd),
           "rule": "real kept = not hostless; SBW hostless = no SBW host or flb < t; DLR hostless = no candidate with d_DLR <= t",
           "settings": df.attrs}
    with open(out, "w") as f:
        json.dump(res, f, indent=2, default=float)


def band(ax, x, w, color, ls="-", label=None):
    ax.fill_between(x, w[:, 1], w[:, 2], color=color, alpha=0.15, lw=0)
    ax.plot(x, w[:, 0], color=color, ls=ls, label=label)


def hostless_indicator(df, rnd, out, hostless_cut, dlr_max, p_threshold=None):
    df = at_rung(df)
    own_optima(df, rnd)
    cut, dmax = HOSTLESS_CUT[hostless_cut], DLR_MAX[dlr_max]
    fig, axes = plt.subplots(2, 2, figsize=(S.FULL, 5.6))
    (aa, ab), (ac, ad) = axes
    # (a) flb_best distributions
    edges = np.geomspace(1e-4, 1, 41)
    lf = lambda d: np.clip(d.flb_best.to_numpy(dtype=float), edges[0] * 1.0001, 1)
    real_ok = df.sbw_objectId.to_numpy() >= 0
    if (df.host_objectId.to_numpy() >= 0).any() and p_threshold:
        t, ok = P_TRUE[p_threshold], sbw_success(df, P_TRUE[p_threshold])
        real = [(real_ok & ok, df, "supernova, true host in the credible set", COLORS["sbw"], {"alpha": 0.6}),
                (real_ok & ~ok, df, "supernova, true host excluded", COLORS["dlr"], {"alpha": 0.6})]
    else:   # no truth (DP2)
        real = [(real_ok, df, "real transient", COLORS["sbw"], {"alpha": 0.6})]
    for sel, d, lab, col, kw in real + [(rnd.sbw_objectId.to_numpy() >= 0, rnd, "random position", COLORS["agree"], {"histtype": "step", "lw": 1.5})]:
        aa.hist(lf(d)[sel], bins=edges, weights=np.full(sel.sum(), 1 / len(d)), color=col, label=lab, **kw)
    aa.set_xscale("log"); aa.set_yscale("log")
    aa.set_xlabel(f"{S.FLB} (values below $10^{{-4}}$ in the first bin)")
    aa.set_ylabel("fraction of population per bin")
    aa.axvline(cut, color=COLORS["ref"], ls=":", lw=1)
    aa.text(0.02, 0.97, f"no candidate: transients {100 * (~real_ok).mean():.2f}%, random {100 * (rnd.sbw_objectId < 0).mean():.2f}%",
            transform=aa.transAxes, va="top", fontsize=7)
    aa.legend(loc="upper left", bbox_to_anchor=(0, 0.92))
    S.panel(aa, "(a) SBW hostless statistic")
    # (b) SBW rejection vs threshold
    fb_real, fb_rand = sweep(df, rnd, RULES["flb_best"], FLB_GRID)
    band(ab, FLB_GRID, 1 - fb_real[:, [0, 2, 1]], COLORS["sbw"], label="supernovae rejected")
    band(ab, FLB_GRID, fb_rand, COLORS["agree"], ls="--", label="random positions rejected")
    j, jo = youden(df, rnd, "flb_best", FLB_GRID)
    ab.plot(FLB_GRID, j, color="black", lw=1, label="Youden $J$")
    ab.plot(jo["t_opt"], jo["J_max"], "v", color="black", ms=6, label=f"maximum $J$ = {jo['J_max']:.3f} at {jo['t_opt']:.3g}")
    ab.set_xscale("log"); ab.set_ylim(0, 1.02); ab.axvline(cut, color=COLORS["ref"], ls=":", lw=1)
    ab.set_xlabel(f"threshold on {S.FLB}"); ab.set_ylabel("fraction rejected as hostless")
    ab.legend(loc="upper left"); S.panel(ab, f"(b) SBW: hostless below the threshold")
    # (c) DLR rejection vs threshold
    dd_real, dd_rand = sweep(df, rnd, RULES["d_dlr_min"], DLR_GRID)
    band(ac, DLR_GRID, 1 - dd_real[:, [0, 2, 1]], COLORS["dlr"], label="supernovae rejected")
    band(ac, DLR_GRID, dd_rand, COLORS["agree"], ls="--", label="random positions rejected")
    j, jo = youden(df, rnd, "d_dlr_min", DLR_GRID)
    ac.plot(DLR_GRID, j, color="black", lw=1, label="Youden $J$")
    ac.plot(jo["t_opt"], jo["J_max"], "v", color="black", ms=6, label=f"maximum $J$ = {jo['J_max']:.3f} at {jo['t_opt']:.3g}")
    ac.set_ylim(0, 1.02); ac.axvline(dmax, color=COLORS["ref"], ls=":", lw=1)
    ac.set_xlabel(f"threshold on the smallest {S.DDLR}"); ac.set_ylabel("fraction rejected as hostless")
    ac.legend(loc="center right"); S.panel(ac, "(c) DLR: hostless above the threshold")
    # (d) ROC
    fm_real, fm_rand = sweep(df, rnd, RULES["flb_max"], FLB_GRID)
    for (re_, ra_), lab, col, ls in [((fb_real, fb_rand), f"SBW, {S.FLB}", COLORS["sbw"], "-"),
                                     ((fm_real, fm_rand), "SBW, largest $f_{\\mathrm{lb}}$ of any candidate", COLORS["sbw"], "--"),
                                     ((dd_real, dd_rand), f"DLR, smallest {S.DDLR}", COLORS["dlr"], "-")]:
        ad.plot(re_[:, 0], ra_[:, 0], color=col, ls=ls, label=lab)
    for rule, t, col, lab in [("flb_best", cut, COLORS["sbw"], f"{S.FLB} = {cut:g}"),
                              ("d_dlr_min", dmax, COLORS["dlr"], f"{S.DDLR} = {dmax:g}")]:
        k = (~RULES[rule](df, t)).mean(); r = RULES[rule](rnd, t).mean()
        ad.plot(k, r, "o", color=col, ms=6, mec="black", mew=0.6, label=f"{lab}: kept {100 * k:.1f}%, rejected {100 * r:.1f}%")
    for rule, col in (("flb_best", COLORS["sbw"]), ("d_dlr_min", COLORS["dlr"])):   # frozen DP0.2 J optima
        t = DP02_OPTIMA[rule]
        k = (~RULES[rule](df, t)).mean(); r = RULES[rule](rnd, t).mean()
        ad.plot(k, r, "D", color="none", ms=6, mec=col, mew=1.2,
                label=f"DC2 optimum {S.FLB if rule == 'flb_best' else S.DDLR} = {t:.3g}: "
                      f"kept {100 * k:.1f}%, rejected {100 * r:.1f}%")
    ad.set_xlabel("fraction of transients kept"); ad.set_ylabel("fraction of random positions rejected")
    kept_min = min((~RULES[r](df, t)).mean() for r, t in (("flb_best", cut), ("d_dlr_min", dmax)))
    ad.set_xlim(0.8 if kept_min > 0.85 else 0.5, 1.002); ad.set_ylim(0, 1.02)
    ad.legend(fontsize=S.SMALL, loc="lower left"); S.panel(ad, "(d) the two statistics compared")
    fig.suptitle(f"{LABEL['tier']}: {len(df):,} transients and {len(rnd):,} random positions")
    S.save(fig, out)


# ---------------------------------------------------------------- credible sets
T_GRID = np.geomspace(1e-3, 0.5, 61)
T_MARK = (0.01, 0.05)
TOP_K = (1, 2, 3)


def credible_sets(df, grid=T_GRID):
    """Coverage of the true host by {surviving candidates with P_SBW > t} and the mean size of that set on
    rung 4 (true host usable), with the coverage over the whole sample (rung 2, where an absent or cut true
    host is never covered) beside it; plus the top-k sets."""
    tops = df["p_top"].to_numpy()
    L = max(1, max(len(x) for x in tops))
    P = np.zeros((len(tops), L), np.float32)
    for i, x in enumerate(tops):
        P[i, :len(x)] = x
    pt = p_true(df)
    r4 = rung_mask(df, 4)
    rows = []
    for t in grid:
        size = (P > t).sum(1)
        cov = pt > t
        rows.append({"t": float(t), "coverage": float(cov[r4].mean()), "coverage_sample": float(cov.mean()),
                     "mean_size": float(size[r4].mean()), "frac_empty": float((size[r4] == 0).mean())})
    r = pd.DataFrame(rows)
    rank = df["rank_true"].to_numpy()
    nused = df["n_cand_used"].to_numpy()
    topk = [{"k": k, "coverage": float(((rank >= 1) & (rank <= k) & (pt > 0))[r4].mean()),
             "coverage_sample": float(((rank >= 1) & (rank <= k) & (pt > 0)).mean()),
             "mean_size": float(np.minimum(k, nused)[r4].mean())} for k in TOP_K]
    return r, topk


def knee(r):
    """Kneedle point of coverage versus mean set size: the grid point farthest above the chord joining the
    curve's ends, both axes scaled to [0, 1]."""
    x, y = r.mean_size.to_numpy(), r.coverage.to_numpy()
    xs, ys = (x - x.min()) / np.ptp(x), (y - y.min()) / np.ptp(y)
    d = ys - (ys[0] + (ys[-1] - ys[0]) * (xs - xs[0]) / (xs[-1] - xs[0]))
    return r.iloc[int(np.argmax(np.abs(d)))].to_dict()


def credible_set_metrics(df, out):
    r, topk = credible_sets(df)
    kn = knee(r)
    if not np.isfinite(DP02_OPTIMA["credible_set_t"]):   # the DP0.2 tier scoring itself
        DP02_OPTIMA["credible_set_t"] = float(kn["t"]); DP02_OPTIMA["source"] = "own"
    at = {f"t_{t:g}": credible_sets(df, [t])[0].iloc[0].to_dict() for t in T_MARK + (DP02_OPTIMA["credible_set_t"],)}
    res = {"n": int(rung_mask(df, 4).sum()), "rung": 4, "ladder": rung_counts(df),
           "coverage_note": "coverage, mean_size and frac_empty on rung 4; coverage_sample over the whole sample (rung 2)",
           "at_marked_thresholds": at, "top_k": topk, "knee": kn,
           "dp02_knee_transfer": {"t": DP02_OPTIMA["credible_set_t"], "source": DP02_OPTIMA["source"],
                                  **at[f"t_{DP02_OPTIMA['credible_set_t']:g}"],
                                  "own_knee_t": kn["t"],
                                  "coverage_minus_own_knee": at[f"t_{DP02_OPTIMA['credible_set_t']:g}"]["coverage"] - kn["coverage"]},
           "knee_definition": "grid point of coverage vs mean set size farthest from the chord between its ends (axes scaled to [0, 1])",
           "curve": r.round(6).to_dict(orient="list"), "settings": df.attrs}
    with open(out, "w") as f:
        json.dump(res, f, indent=2, default=float)


def credible_set(df, out):
    r, topk = credible_sets(df)
    kn = knee(r)
    ylo = min(0.8, np.floor(min(r.coverage.min(), min(k["coverage"] for k in topk)) * 20) / 20)
    ylo_a = min(ylo, np.floor((r.coverage_sample.min() - 0.1) * 20) / 20)   # room for the legend under the dashed curve
    fig, (aa, ab) = plt.subplots(1, 2, figsize=(S.FULL, 2.6))
    aa.plot(r.t, r.coverage, color=COLORS["sbw"], label="coverage, usable-host subset")
    aa.plot(r.t, r.coverage_sample, color=COLORS["sbw"], ls="--", lw=0.9, label="coverage, whole sample")
    aa.set_xscale("log"); aa.set_ylim(ylo_a, 1.002)
    aa.set_xlabel(f"threshold $t$ on {S.PSBW}"); aa.set_ylabel("fraction with the true host in the set")
    at = aa.twinx()
    at.plot(r.t, r.mean_size, color=COLORS["agree"], ls=":", label="mean set size (right axis)")
    at.set_ylabel("mean set size"); at.grid(False); at.spines["right"].set_visible(True)
    for t in T_MARK:
        aa.axvline(t, color=COLORS["ref"], ls=":", lw=0.8)
    h1, l1 = aa.get_legend_handles_labels(); h2, l2 = at.get_legend_handles_labels()
    aa.legend(h1 + h2, l1 + l2, loc="lower left")
    S.panel(aa, f"(a) {LABEL['tier']}: coverage and set size")
    ab.plot(r.mean_size, r.coverage, color=COLORS["sbw"], label=f"{S.PSBW} > $t$, $t$ from 0.001 to 0.5")
    for t, mk in zip(T_MARK, ("o", "s")):
        q = credible_sets(df, [t])[0].iloc[0]
        ab.plot(q.mean_size, q.coverage, mk, color=COLORS["sbw"], mec="black", mew=0.5, ms=5, label=f"$t$ = {t:g}")
    ab.plot(kn["mean_size"], kn["coverage"], "v", color="black", ms=5, label=f"knee, $t$ = {kn['t']:.3f}")
    ab.plot([k["mean_size"] for k in topk], [k["coverage"] for k in topk], "D-", color=COLORS["agree"], ms=3.5, lw=0.8,
            label="the 1, 2 and 3 most probable")
    ab.set_xlabel("mean set size"); ab.set_ylabel("coverage"); ab.set_ylim(ylo, 1.002)
    ab.set_xscale("log"); ab.set_xticks([1, 1.5, 2, 3], ["1", "1.5", "2", "3"]); ab.minorticks_off()
    ab.legend(loc="lower right"); S.panel(ab, "(b) coverage against set size")
    S.save(fig, out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kind", choices=["recovery", "calibration", "agreement_matrix", "agreement_vs_ddlr", "recovery_vs", "p_true_host",
                                    "hostless_indicator", "hostless_metrics", "credible_set", "credible_set_metrics"])
    ap.add_argument("--associations", required=True)
    ap.add_argument("--x", choices=sorted(XSPEC))
    ap.add_argument("--random", help="association table of random positions (hostless kinds)")
    ap.add_argument("--hostless-cut", choices=sorted(HOSTLESS_CUT))
    ap.add_argument("--dlr-max", choices=sorted(DLR_MAX))
    ap.add_argument("--p-threshold", choices=sorted(P_TRUE))
    ap.add_argument("--tier", choices=sorted(TIER), default="dp02")
    ap.add_argument("--dp02-hostless-metrics", help="dp02_hostless_metrics json of this universe, or 'own' on the DP0.2 tier")
    ap.add_argument("--dp02-credible-metrics", help="dp02_credible_set_metrics json of this universe, or 'own' on the DP0.2 tier")
    ap.add_argument("--rung", choices=["auto", "none", "2", "3", "4"], default="auto",
                    help="sample-ladder rung the figures stand on; auto = 4 where the table has reference hosts, none on DP2")
    ap.add_argument("--survivors-only", action="store_true",
                    help="agreement_matrix: real-SN panel on SNe whose true host passed the cat1 and cat2 cuts")
    ap.add_argument("--output", required=True)
    a = ap.parse_args(argv)
    LABEL["tier"] = TIER[a.tier]
    RUNG["rung"] = a.rung
    set_optima(a.dp02_hostless_metrics, a.dp02_credible_metrics)
    df = load(a.associations)
    if a.kind == "recovery":
        recovery(df, a.output, a.hostless_cut, load(a.random), a.p_threshold)
    elif a.kind == "calibration":
        calibration(df, a.output, a.hostless_cut)
    elif a.kind == "agreement_matrix":
        agreement_matrix(df, a.output, a.hostless_cut, load(a.random), a.p_threshold, survivors_only=a.survivors_only)
    elif a.kind == "agreement_vs_ddlr":
        agreement_vs_ddlr(df, a.output, a.p_threshold)
    elif a.kind == "recovery_vs":
        recovery_vs(df, a.output, a.x, a.p_threshold)
    elif a.kind == "p_true_host":
        p_true_host(df, a.output, a.p_threshold)
    elif a.kind == "hostless_indicator":
        hostless_indicator(df, load(a.random), a.output, a.hostless_cut, a.dlr_max, a.p_threshold)
    elif a.kind == "hostless_metrics":
        hostless_metrics(df, load(a.random), a.output, a.p_threshold)
    elif a.kind == "credible_set":
        credible_set(df, a.output)
    elif a.kind == "credible_set_metrics":
        credible_set_metrics(df, a.output)


if __name__ == "__main__":
    main()
