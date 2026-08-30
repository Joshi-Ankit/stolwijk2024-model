"""Build 04_Results_v0c1: model output, figures and the table of record.

Runs stolwijk2024_v0c1 over all fifteen validation cases and writes,
into one flat folder:

    <source>.xlsx                     full model workbook, one per case
    <source>-<variable>.png           validation figure, 600 dpi
    statistics.csv                    one row per case per variable
    summary.csv                       one row per case: what ran, and whether it is sane

Figures are built by a single function against figstyle.py, so nothing
drifts between them. Every statistic is computed twice by independent
interpolation routes -- numpy on the measured time base, and a
merge_asof with local gradient correction -- and a disagreement above
5e-4 aborts the build.

Usage
    python3 build_results_v0c1.py
"""

from __future__ import annotations

import csv
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

import figstyle

# The model lives one level up (repo root); add it to sys.path
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import stolwijk2024_v0c1 as MODEL

figstyle.apply()

INK, GREY, BAND = figstyle.BLACK, figstyle.GREY, figstyle.BAND
BAR = "#b8b6b1"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
INPUTS = os.path.join(ROOT, "model_inputs")
EXPERIMENTAL = os.path.join(ROOT, "experimental_data")
OUT_DIR = os.path.join(ROOT, "validation_results", "case_results")

TOL = 5e-4
THRESHOLD = {"T_core": 0.5, "T_rectal": 0.5, "T_skin_mean": 1.6}

CORE_OK = (33.0, 43.0)
SKIN_OK = (20.0, 42.0)

FIELDS = ["case", "source", "variable", "measured_series", "n_subjects", "n_points",
          "n_excluded", "rmse_C", "bias_C", "sd_min_C", "sd_max_C", "within_1sd",
          "threshold_C", "passes_threshold", "passes_psikuta_criterion", "figure"]

#: case number -> (source stem, subject count)
CASES = {
    1:  ("Haslam-Parsons1988_Psikuta2012-Fig14_Table4-exp19", "11"),
    2:  ("Stolwijk-Hardy1966_28-33-28C", "3"),
    3:  ("Stolwijk-Hardy1966_28-37-28C", "3"),
    4:  ("Smallcombe2022_primary-workbook", "not stated"),
    5:  ("Psikuta2012-Fig11_Table4-exp26", "6"),
    6:  ("Stolwijk-Hardy1966_28-42-28C", "3"),
    7:  ("Stolwijk-Hardy1966_28-48-28C", "3"),
    8:  ("Song2019_primary-paper", "10"),
    9:  ("Psikuta2012-Fig12_Table4-exp37", "5"),
    10: ("Jack2009_trained_28C_heavy_exercise", "7"),
    11: ("Jack2009_Psikuta2012-Fig16b_Table4-exp43", "7"),
    12: ("Kobayashi-Horvath1980_Psikuta2012-Fig13a_Table4-exp20", "5"),
    13: ("Moran1998_Psikuta2012-Fig13b_Table4-exp24", "100"),
    14: ("Gonzalez1997_Psikuta2012-Fig13d_Table4-exp23", "10"),
    15: ("Gonzalez1997_Psikuta2012-Fig13c_Table4-exp22", "10"),
}

#: {(case, variable): [(time_min, reason), ...]} -- drawn, struck through, excluded
EXCLUDE = {
    (13, "T_core"): [(92.37354255, "1.8 °C below both neighbours; digitisation outlier")],
}

VARIANTS = {
    "T_core": dict(label="Core temperature", units="°C", stat_units="°C",
                   model_col="Core temperature (°C)", measured=["T_rectal", "T_core"]),
    "T_skin_mean": dict(label="Mean skin temperature", units="°C", stat_units="°C",
                        model_col="Mean skin temperature (°C)", measured=["T_skin_mean"]),
    "sweat_rate": dict(label="Sweat rate", units="g min$^{-1}$", stat_units="g/min",
                       sheet="Heat exchange", model_col="Latent heat loss from skin (W)",
                       scale=60.0 / 2430.0, measured=["sweat_rate"]),
}


def input_file(case_n):
    return os.path.join(INPUTS, CASES[case_n][0] + ".xlsx")


def experimental_file(case_n):
    return os.path.join(EXPERIMENTAL, CASES[case_n][0] + ".xlsx")


def result_file(case_n):
    return os.path.join(OUT_DIR, CASES[case_n][0] + ".xlsx")


def measured(case_n):
    """Measured series from the published experimental workbook."""
    df = pd.read_excel(experimental_file(case_n), sheet_name="Data")
    out = {}
    for var, g in df.groupby("Variable"):
        g = g.sort_values("Time (min)")
        out[var] = (g["Time (min)"].to_numpy(float),
                    g["Value"].to_numpy(float),
                    pd.to_numeric(g["s.d."], errors="coerce").to_numpy(float))
    return out


def protocol_bands(case_n):
    """Low-metabolic blocks, shaded so an intermittent protocol is readable."""
    P = pd.read_excel(input_file(case_n), sheet_name="Input_data")
    lo, hi = P["met"].min(), P["met"].max()
    if len(P) < 2 or hi - lo < 1e-9:
        return []
    raw = [(r.t_start_min, r.t_end_min) for r in P.itertuples() if r.met <= lo + 1e-9]
    merged = []
    for a, b in sorted(raw):
        if merged and a - merged[-1][1] < 1e-6:
            merged[-1][1] = b
        else:
            merged.append([a, b])
    return [tuple(m) for m in merged]


def clothing_changes(case_n):
    """Times at which segmental clothing resistance steps."""
    P = pd.read_excel(input_file(case_n), sheet_name="Input_data")
    return [float(b.t_start_min) for a, b in zip(P.itertuples(), P.iloc[1:].itertuples())
            if abs(a.Rct_Trunk_m2KW - b.Rct_Trunk_m2KW) > 1e-9]


def nice_step(span, target=5):
    for c in (1, 2, 5, 10, 15, 20, 30, 50, 60, 100, 120, 200, 300, 500):
        if span / target <= c:
            return c
    return 500


def _pack(fig, ax, fragments, sep=", "):
    """Greedily pack fragments into lines no wider than the axes, measured on the renderer."""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    avail = (fig.bbox.width - ax.get_window_extent(rend).x0) * 0.97
    probe = ax.text(0, 0, "", transform=None)

    def width(text):
        probe.set_text(text)
        return probe.get_window_extent(rend).width

    lines, cur = [], ""
    for f in fragments:
        trial = f if not cur else cur + sep + f
        if cur and width(trial) > avail:
            lines.append(cur)
            cur = f
        else:
            cur = trial
    if cur:
        lines.append(cur)
    probe.remove()
    return "\n".join(lines)


def figure(case_n, key):
    """Build one validation figure and return its statistics."""
    spec = VARIANTS[key]
    meas = measured(case_n)
    var = next((v for v in spec["measured"] if v in meas), None)
    if var is None:
        return None
    t_all, y_all, sd_all = meas[var]

    drop = [d for d, _ in EXCLUDE.get((case_n, var), [])]
    keep = np.array([not any(abs(t - d) < 1e-6 for d in drop) for t in t_all])
    t_o, y_o, sd_o = t_all[keep], y_all[keep], sd_all[keep]
    t_x, y_x = t_all[~keep], y_all[~keep]

    mod = pd.read_excel(result_file(case_n), sheet_name=spec.get("sheet", "Summary"))
    tm = mod["TimeStamp"].to_numpy(float)
    ym = mod[spec["model_col"]].to_numpy(float) * spec.get("scale", 1.0)

    m = (t_o >= tm.min()) & (t_o <= tm.max())
    err = np.interp(t_o[m], tm, ym) - y_o[m]
    rmse, bias, n_pts = float(np.sqrt(np.mean(err ** 2))), float(np.mean(err)), int(m.sum())
    has_sd = np.isfinite(sd_o[m]).all() and n_pts > 0
    within = int(np.sum(np.abs(err) <= sd_o[m])) if has_sd else None

    fig, ax = plt.subplots(figsize=figstyle.figsize())

    for a, b in protocol_bands(case_n):
        ax.axvspan(a, b, color=BAND, lw=0, zorder=0)
    for e in clothing_changes(case_n):
        ax.axvline(e, color=GREY, lw=0.6, ls=(0, (1, 2)), zorder=1)

    sel = np.ones(len(t_o), bool)
    if len(t_o) > 45:
        sel[:] = False
        step = nice_step(float(t_o.max() - t_o.min()), target=12)
        for w in np.arange(t_o.min(), t_o.max() + 1e-9, step):
            sel[int(np.argmin(np.abs(t_o - w)))] = True
        sel[0] = sel[-1] = True

    if has_sd and not sel.all():
        ax.errorbar(t_o[~sel], y_o[~sel], yerr=sd_o[~sel], fmt="none", ecolor=BAR,
                    elinewidth=0.6, capsize=1.2, capthick=0.6, zorder=2)

    ax.plot(tm, ym, color=INK, lw=1.1, solid_capstyle="round", zorder=3,
            label="Stolwijk-2024")

    if has_sd:
        ax.errorbar(t_o[sel], y_o[sel], yerr=sd_o[sel], fmt="o", ms=3.2, mfc="white",
                    mec=INK, mew=0.8, ecolor=BAR, elinewidth=0.6, capsize=1.5, capthick=0.6,
                    zorder=4, label="measured $\\pm$ 1 s.d.")
    else:
        ax.plot(t_o[sel], y_o[sel], ls="none", marker="o", ms=3.2, mfc="white", mec=INK,
                mew=0.8, zorder=4, label="measured")
    if len(t_x):
        ax.plot(t_x, y_x, ls="none", marker="x", ms=4.0, mew=0.9, color=GREY, zorder=4,
                label="excluded outlier")

    dur = float(tm.max())
    ax.set_xlim(-0.02 * dur, 1.02 * dur)
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("%s (%s)" % (spec["label"], spec["units"]))
    figstyle.tidy_ticks(ax, ny=4)
    step = nice_step(dur)
    ax.xaxis.set_major_locator(MultipleLocator(step))
    ax.xaxis.set_minor_locator(MultipleLocator(step / 2))

    nh = len(ax.get_legend_handles_labels()[0])
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.26), ncol=min(nh, 2),
              columnspacing=1.6, borderaxespad=0.0)

    u = spec["stat_units"]
    frag = ["RMSE %.2f %s" % (rmse, u),
            ("bias %+.2f %s" % (bias, u)).replace("-", "−"),
            "$N$ = %s subjects" % CASES[case_n][1]]
    if has_sd:
        lo, hi = float(np.nanmin(sd_o[m])), float(np.nanmax(sd_o[m]))
        frag.append("s.d. ±%.2f %s" % (lo, u) if hi - lo < 5e-3
                    else "s.d. %.2f–%.2f %s" % (lo, hi, u))
        frag.append("within 1 s.d.: %d/%d pts" % (within, n_pts))
    else:
        frag.append("no s.d. in the source")
        frag.append("%d pts" % n_pts)
    ax.set_title(_pack(fig, ax, frag), loc="left", pad=4)

    os.makedirs(OUT_DIR, exist_ok=True)
    stem = os.path.join(OUT_DIR, "%s-%s"
                        % (CASES[case_n][0], spec["label"].lower().replace(" ", "-")))
    fig.savefig(stem + ".png", dpi=600)
    plt.close(fig)

    return dict(case=case_n, variable=key, measured_series=var, n_points=n_pts,
                n_subjects=CASES[case_n][1], rmse=rmse, bias=bias,
                within_1sd=within, n_excluded=int((~keep).sum()),
                figure=os.path.basename(stem) + ".png")


def recompute(case_n, key, var):
    """Independent route: merge_asof with local gradient correction, not np.interp."""
    spec = VARIANTS[key]
    df = pd.read_excel(experimental_file(case_n), sheet_name="Data")
    df = df[df["Variable"] == var].sort_values("Time (min)")
    t = df["Time (min)"].to_numpy(float)
    y = df["Value"].to_numpy(float)
    sd = pd.to_numeric(df["s.d."], errors="coerce").to_numpy(float)

    drop = [d for d, _ in EXCLUDE.get((case_n, var), [])]
    keep = np.ones(len(t), bool)
    for d in drop:
        keep &= np.abs(t - d) > 1e-6
    n_excluded = int((~keep).sum())
    t, y, sd = t[keep], y[keep], sd[keep]

    mod = pd.read_excel(result_file(case_n), sheet_name=spec.get("sheet", "Summary"))
    tm = mod["TimeStamp"].to_numpy(float)
    ym = mod[spec["model_col"]].to_numpy(float) * spec.get("scale", 1.0)

    inside = (t >= tm.min()) & (t <= tm.max())
    t, y, sd = t[inside], y[inside], sd[inside]

    grid = pd.DataFrame({"t": tm, "tg": tm, "y": ym})
    m = pd.merge_asof(pd.DataFrame({"t": t}), grid, on="t", direction="backward")
    nxt = pd.merge_asof(pd.DataFrame({"t": t}), grid, on="t", direction="forward")
    span = (nxt["tg"] - m["tg"]).to_numpy(float)
    frac = np.divide(t - m["tg"].to_numpy(float), span,
                     out=np.zeros_like(t), where=span > 0)
    pred = m["y"].to_numpy(float) + frac * (nxt["y"].to_numpy(float)
                                            - m["y"].to_numpy(float))

    err = pred - y
    rmse, bias, n = float(np.sqrt(np.mean(err ** 2))), float(np.mean(err)), len(t)
    has_sd = np.isfinite(sd).all() and n > 0
    within = int(np.sum(np.abs(err) <= sd)) if has_sd else None
    return dict(rmse=rmse, bias=bias, n=n, within=within, sd=sd, has_sd=has_sd,
                n_excluded=n_excluded)


def run_model():
    """Run v0c1 over every case and write the workbooks and summary.csv."""
    os.makedirs(OUT_DIR, exist_ok=True)
    import time
    rows, problems = [], []
    print("case  rows  core start->end      min/max        skin start->end      min/max        w_max  s     flags")
    for case_n in sorted(CASES):
        src = input_file(case_n)
        dst = result_file(case_n)
        t0 = time.time()
        r = MODEL.main(write_excel=True, make_plot=False, outfile=dst, input_file=src)
        dt = time.time() - t0

        core, skin, wet = r["T_output"][:, 4], r["T_ms_output"], r["w_sk_output"]
        flags = []
        for nm, arr in (("core", core), ("skin", skin), ("wettedness", wet),
                        ("all nodes", r["T_output"])):
            if not np.isfinite(np.asarray(arr)).all():
                flags.append("non-finite %s" % nm)
        if np.nanmin(core) < CORE_OK[0] or np.nanmax(core) > CORE_OK[1]:
            flags.append("core outside %.0f-%.0f C" % CORE_OK)
        if np.nanmin(skin) < SKIN_OK[0] or np.nanmax(skin) > SKIN_OK[1]:
            flags.append("skin outside %.0f-%.0f C" % SKIN_OK)
        if np.nanmax(wet) > 1.0001:
            flags.append("wettedness > 1 (max %.2f)" % np.nanmax(wet))

        s = dict(case=case_n, source=CASES[case_n][0], rows=len(r["TimeStamp"]),
                 duration_min=round(float(r["TimeStamp"][-1]), 1),
                 core_start=round(float(core[0]), 3), core_end=round(float(core[-1]), 3),
                 core_min=round(float(np.nanmin(core)), 3),
                 core_max=round(float(np.nanmax(core)), 3),
                 skin_start=round(float(skin[0]), 3), skin_end=round(float(skin[-1]), 3),
                 skin_min=round(float(np.nanmin(skin)), 3),
                 skin_max=round(float(np.nanmax(skin)), 3),
                 wettedness_max=round(float(np.nanmax(wet)), 3),
                 runtime_s=round(dt, 1), file=os.path.basename(dst),
                 flags="; ".join(flags) if flags else "")
        rows.append(s)
        if flags:
            problems.append("case %d: %s" % (case_n, s["flags"]))
        print("%4d %5d  %6.2f -> %6.2f  %5.2f/%5.2f   %6.2f -> %6.2f  %5.2f/%5.2f   %5.2f  %4.1f  %s"
              % (s["case"], s["rows"], s["core_start"], s["core_end"], s["core_min"],
                 s["core_max"], s["skin_start"], s["skin_end"], s["skin_min"],
                 s["skin_max"], s["wettedness_max"], s["runtime_s"], s["flags"]))

    with open(os.path.join(OUT_DIR, "summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    print()
    if problems:
        print("SANITY FLAGS RAISED -- %d run(s) need looking at:" % len(problems))
        for p in problems:
            print("  - " + p)
    else:
        print("All runs completed with no sanity flags.")
    return problems


def build_statistics():
    """Build every figure, cross-check its statistics, and write statistics.csv."""
    rows, fail = [], []
    print("\n%4s %-13s %4s %8s %8s %10s %8s"
          % ("case", "variable", "n", "RMSE", "bias", "s.d.", "within"))
    for case_n in sorted(CASES):
        for key, spec in VARIANTS.items():
            ref = figure(case_n, key)
            if ref is None:
                continue
            var = ref["measured_series"]
            chk = recompute(case_n, key, var)

            for nm, mine, theirs in (("RMSE", chk["rmse"], ref["rmse"]),
                                     ("bias", chk["bias"], ref["bias"])):
                if abs(mine - theirs) > TOL:
                    fail.append("case %d %s: %s recomputed %.4f, figure says %.4f"
                                % (case_n, var, nm, mine, theirs))
            if chk["n"] != ref["n_points"]:
                fail.append("case %d %s: n recomputed %d, figure says %d"
                            % (case_n, var, chk["n"], ref["n_points"]))
            if chk["within"] != ref["within_1sd"]:
                fail.append("case %d %s: within-1-s.d. recomputed %s, figure says %s"
                            % (case_n, var, chk["within"], ref["within_1sd"]))

            sd, has_sd = chk["sd"], chk["has_sd"]
            thr = THRESHOLD.get(var)
            print("%4d %-13s %4d %8.3f %+8.3f %10s %8s"
                  % (case_n, var, chk["n"], chk["rmse"], chk["bias"],
                     "--" if not has_sd else ("%.2f" % sd[0] if sd.max() - sd.min() < 5e-3
                                              else "%.2f-%.2f" % (sd.min(), sd.max())),
                     "--" if chk["within"] is None else "%d/%d" % (chk["within"], chk["n"])))

            rows.append({
                "case": case_n, "source": CASES[case_n][0], "variable": key,
                "measured_series": var, "n_subjects": CASES[case_n][1],
                "n_points": chk["n"], "n_excluded": chk["n_excluded"],
                "rmse_C": round(chk["rmse"], 4), "bias_C": round(chk["bias"], 4),
                "sd_min_C": None if not has_sd else round(float(sd.min()), 4),
                "sd_max_C": None if not has_sd else round(float(sd.max()), 4),
                "within_1sd": chk["within"],
                "threshold_C": thr,
                "passes_threshold": None if thr is None else int(chk["rmse"] <= thr),
                # Psikuta et al. (2012): acceptable when the rmsd is smaller than the
                # standard deviation of the given data set. Stricter than the corridor.
                "passes_psikuta_criterion": None if not has_sd
                                            else int(chk["rmse"] < float(np.mean(sd))),
                "figure": ref["figure"],
            })

    with open(os.path.join(OUT_DIR, "statistics.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS)
        w.writeheader()
        w.writerows(rows)

    print()
    if fail:
        print("FAILED -- %d disagreement(s) between the figure and the recomputation:" % len(fail))
        for m in fail:
            print("  - " + m)
        return fail
    print("ALL CHECKS PASSED")
    print("  - every RMSE, bias, n and within-1-s.d. reproduced by an independent")
    print("    interpolation (merge_asof + local gradient, not np.interp)")
    return []


if __name__ == "__main__":
    print("Serif face in use: %s\n" % figstyle.available_serif())
    run_model()
    fails = build_statistics()
    print("\nOutput: %s" % OUT_DIR)
    sys.exit(1 if fails else 0)
