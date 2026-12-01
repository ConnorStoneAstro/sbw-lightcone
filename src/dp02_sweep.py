"""Sweeps that recompute the association over bands or profiles:
calibration-by-band, calibration-by-profile, band dependence, profile table, and (``table``) the long
table of every band x profile association, which the no-truth DP2 tier summarises instead of truth metrics."""
from __future__ import annotations

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from dp02_fig import plot_calibration, plt as _plt  # noqa: F401  (rcParams)
import paper_style as S
import dp02_lib as L
from dp02_lib import (BANDS, COLORS, DLR_MAX, HOSTLESS_CUT, P_TRUE, PROFILES, PROFILE_LABEL, QUALITY, RADIUS, associate_all, calibration_curve,
                      dlr_in_sbw_set, sbw_success,
                      p_true, rung, wilson)


def run(sample, candpath, bands, profiles, cfg, workers):
    res = {}
    for b in bands:
        cand = L.load_candidates(candpath, bands=b)
        for p in profiles:
            res[(b, p)] = associate_all(sample, cand, band=b, profile=p, workers=workers, **cfg)
        del cand
    return res


def panel_grid(res, keys, titles, out, suptitle, cut, t):
    n = len(keys)
    ncol = 3 if n > 4 else n
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(S.FULL, 2.45 * nrow), squeeze=False, sharex=True, sharey=True)
    for ax, k, title in zip(axes.flat, keys, titles):
        df = rung(res[k], 4)
        plot_calibration(ax, df, cut)
        S.panel(ax, title)
        ax.set_xlabel(""); ax.set_ylabel("")
    for ax in axes.flat[n:]:
        ax.axis("off")
    fig.supxlabel(f"{S.PSBW} of a candidate", fontsize=8)
    fig.supylabel("fraction that are the true host", fontsize=8)
    S.save(fig, out)


def band_dependence(res, profile, out, cfgtxt, t):
    res = {k: rung(v, 4) for k, v in res.items()}   # the method's own performance
    bands = list(BANDS)
    rec = [sbw_success(res[(b, profile)], t).mean() for b in bands]
    mp = [p_true(res[(b, profile)]).mean() for b in bands]
    drec = [res[(b, profile)].dlr_correct.mean() for b in bands]
    agr = [dlr_in_sbw_set(res[(b, profile)], t).mean() for b in bands]
    ref = res[("r", profile)].set_index("sn_id")["sbw_objectId"]
    changed = []
    for b in bands:
        s = res[(b, profile)].set_index("sn_id")["sbw_objectId"]
        both = (ref.reindex(s.index) >= 0) & (s >= 0)
        changed.append(float((ref.reindex(s.index)[both] != s[both]).mean()))
    x = np.arange(len(bands))
    fig, (ax, al) = plt.subplots(2, 1, figsize=(S.COL, 3.6), height_ratios=[3, 1.1], sharex=True)
    for y, name, color, mk, ls in [(mp, f"mean {S.PSBW}(true host)", COLORS["sbw"], "o", "-"),
                                   (rec, "true host in the SBW credible set", COLORS["sbw"], "o", "--"),
                                   (drec, "DLR host = true host", COLORS["dlr"], "s", "-"),
                                   (agr, "DLR host in the SBW credible set", COLORS["agree"], "^", "-")]:
        ax.plot(x, y, marker=mk, ms=3.5, color=color, ls=ls, label=name, mfc="white" if ls == "--" else color)
    lo = np.floor(min(map(min, (mp, rec, drec, agr))) * 20) / 20
    ax.set_ylabel("fraction"); ax.set_ylim(lo, 1.005)
    fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center", ncol=1)
    al.plot(x, changed, marker="d", ms=3.5, color="#7b4ea3")
    al.set_ylabel("differs from $r$"); al.set_ylim(0, max(0.05, 1.25 * max(changed)))
    al.set_xticks(x, [f"${b}$" for b in bands]); al.set_xlabel("band")
    S.panel(ax, cfgtxt)
    S.save(fig, out)


def profile_table(res, band, out, cut, t):
    rows = []
    for p in PROFILES:
        df = rung(res[(band, p)], 4)
        n = len(df)
        _, ece, _ = calibration_curve(df, cut)
        ok, agr = sbw_success(df, t), dlr_in_sbw_set(df, t)
        ps, lo, hi = wilson(int(ok.sum()), n)
        rows.append({"profile": p, "label": PROFILE_LABEL[p], "band": band, "rung": 4, "n": n,
                     "mean_p_sbw_true": p_true(df).mean(), "p_true_threshold": t,
                     "sbw_recovery": ps, "sbw_recovery_lo": lo, "sbw_recovery_hi": hi,
                     "dlr_recovery": df.dlr_correct.mean(), "agreement": agr.mean(),
                     "sbw_no_host": (df.sbw_objectId < 0).mean(), "median_p_true": np.nanmedian(df.p_sbw_true),
                     "expected_calibration_error": ece,
                     "disagree_sbw_right": (~agr & ok).mean(),
                     "disagree_dlr_right": (~agr & df.dlr_correct.to_numpy()).mean()})
    pd.DataFrame(rows).to_csv(out, index=False)


TABLE_COLS = ["sn_id", "band", "profile", "n_cand_used", "sbw_objectId", "p_sbw_max", "flb_best", "flb_max",
              "sep_sbw", "dlr_objectId", "p_sbw_dlr", "d_dlr_min", "d_dlr_sbw", "sep_dlr", "agree", "dlr_hostless",
              "p_sbw_true", "flb_true"]   # p_sbw_true: P_SBW of the reference host (nan without one)


def long_table(res, out):
    """One row per (SN, band, profile) with the SBW and DLR picks; settings in the parquet metadata."""
    parts = [df.assign(band=b, profile=p)[TABLE_COLS] for (b, p), df in res.items()]
    t = pd.concat(parts, ignore_index=True)
    first = next(iter(res.values()))
    meta = {k: str(v) for k, v in first.attrs.items() if k not in ("band", "profile")}
    import pyarrow as pa
    tab = pa.Table.from_pandas(t, preserve_index=False)
    tab = tab.replace_schema_metadata({k.encode(): v.encode() for k, v in meta.items()})
    pq.write_table(tab, out, compression="zstd")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=["band", "profile", "band_dependence", "profile_table", "table"])
    ap.add_argument("--sample", required=True)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--profile", choices=PROFILES + ("stamps",))
    ap.add_argument("--band", choices=list(BANDS))
    ap.add_argument("--search-radius", required=True, choices=sorted(RADIUS))
    ap.add_argument("--dlr-max", required=True, choices=sorted(DLR_MAX))
    ap.add_argument("--dlr-radius", required=True, choices=["half_light", "moments"])
    ap.add_argument("--extendedness", required=True, choices=["ext05", "none"])
    ap.add_argument("--candidate-quality", required=True, choices=QUALITY)
    ap.add_argument("--hostless-cut", choices=sorted(HOSTLESS_CUT), default="flb01",
                    help="calibration curves and ECE are on SNe SBW keeps as hosted under this cut")
    ap.add_argument("--p-threshold", choices=sorted(P_TRUE), help="success = P_SBW(true) >= t (every mode but table)")
    ap.add_argument("--tier", choices=["dp02", "ou24", "dp2"], default="dp02")
    ap.add_argument("--exclude-suspect", choices=["keep", "drop"], default="keep", help="DP2 only (sbw_host suspect fits)")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--max-sn", type=int, default=None, help="probe: subsample the SNe")
    ap.add_argument("--output", required=True)
    a = ap.parse_args(argv)
    if a.tier == "dp2":
        import dp2_lib
        dp2_lib.install(a.exclude_suspect)
    cfg = dict(search_radius=a.search_radius, dlr_max=a.dlr_max, dlr_radius=a.dlr_radius, extendedness=a.extendedness,
               quality=a.candidate_quality)
    cut = HOSTLESS_CUT[a.hostless_cut]
    if a.mode != "table" and not a.p_threshold:
        raise SystemExit("--p-threshold is required for every mode but table")
    t = P_TRUE[a.p_threshold] if a.p_threshold else None
    cfgtxt = f"{a.search_radius} | d_DLR<={a.dlr_max[1:]} ({a.dlr_radius}) | {a.extendedness} | quality {a.candidate_quality}"
    sample = pq.read_table(a.sample).to_pandas(ignore_metadata=True)
    if a.max_sn:
        sample = sample.sample(a.max_sn, random_state=0)
    if a.mode == "table":
        long_table(run(sample, a.candidates, BANDS, PROFILES, cfg, a.workers), a.output)
    elif a.mode in ("band", "band_dependence"):
        if a.profile == "stamps":
            raise SystemExit("stamps not available on DP0.2")
        res = run(sample, a.candidates, BANDS, [a.profile], cfg, a.workers)
        if a.mode == "band":
            panel_grid(res, [(b, a.profile) for b in BANDS], [f"${b}$ band" for b in BANDS], a.output,
                       f"SBW calibration per band ({PROFILE_LABEL[a.profile]}) | hosted at flb >= {cut:g} | {cfgtxt}", cut, t)
        else:
            band_dependence(res, a.profile, a.output, S.SIM.get(a.tier, a.tier), t)
    else:
        res = run(sample, a.candidates, [a.band], PROFILES, cfg, a.workers)
        if a.mode == "profile":
            panel_grid(res, [(a.band, p) for p in PROFILES],
                       [("" if i else S.SIM.get(a.tier, a.tier) + ": ") + PROFILE_LABEL[p].split(" (")[0] for i, p in enumerate(PROFILES)], a.output,
                       f"SBW calibration per light model ({a.band} band) | hosted at flb >= {cut:g} | {cfgtxt}", cut, t)
        else:
            profile_table(res, a.band, a.output, cut, t)


if __name__ == "__main__":
    main()
