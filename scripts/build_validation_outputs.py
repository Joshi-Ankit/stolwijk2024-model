"""Build validation table and box charts matching Joshi et al. (2025) format.

Produces:
    validation_table_rmsd.csv     RMSD per case per variable (Table 3 equivalent)
    validation_table_bias.csv     Bias per case per variable (Table 4 equivalent)
    validation_summary.csv        Combined table: case, source, T_core RMSD, bias, T_skin RMSD, bias
    box_chart_core_rmsd.png       Box chart of core temperature RMSD across cases
    box_chart_core_bias.png       Box chart of core temperature bias across cases
    box_chart_skin_rmsd.png       Box chart of skin temperature RMSD across cases
    box_chart_errors_combined.png Combined box chart: prediction errors per case (main figure)

Usage:
    python3 build_validation_outputs.py
"""

from __future__ import annotations
import csv, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, AutoMinorLocator, MaxNLocator

# ── paths ────────────────────────────────────────────────────────────────────
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
INPUTS = os.path.join(ROOT, "model_inputs")
EXPERIMENTAL = os.path.join(ROOT, "experimental_data")
RESULTS = os.path.join(ROOT, "validation_results", "case_results")
OUT = os.path.join(ROOT, "validation_results", "summary")

STATS_FILE = os.path.join(RESULTS, "statistics.csv")

# ── case registry ────────────────────────────────────────────────────────────
#  Paper Table 2 case numbers → (source stem, short label, subject count, scored_on)
#  Cases 2, 3, 6, 7, 10 are excluded from scoring but included for completeness.
CASES = {
    1:  ("Haslam-Parsons1988_Psikuta2012-Fig14_Table4-exp19",
         "Haslam & Parsons 1988\n30 °C, intermittent exercise", "11", "T_core, T_skin"),
    2:  ("Stolwijk-Hardy1966_28-33-28C",
         "Stolwijk & Hardy 1966\n28→33→28 °C step", "3", "T_core, T_skin"),
    3:  ("Stolwijk-Hardy1966_28-37-28C",
         "Stolwijk & Hardy 1966\n28→37→28 °C step", "3", "T_core, T_skin"),
    4:  ("Smallcombe2022_primary-workbook",
         "Smallcombe et al. 2022\n21→40 °C ramp, clothed", "n/s", "T_core, T_skin"),
    5:  ("Psikuta2012-Fig11_Table4-exp26",
         "Psikuta 2012 Fig 11\n28→45 °C, exercise", "6", "T_core, T_skin"),
    6:  ("Stolwijk-Hardy1966_28-42-28C",
         "Stolwijk & Hardy 1966\n28→42→28 °C step", "3", "T_core, T_skin"),
    7:  ("Stolwijk-Hardy1966_28-48-28C",
         "Stolwijk & Hardy 1966\n28→48→28 °C step", "3", "T_core, T_skin"),
    8:  ("Song2019_primary-paper",
         "Song et al. 2019\n43 °C, clothed", "10", "T_core, T_skin"),
    9:  ("Psikuta2012-Fig12_Table4-exp37",
         "Psikuta 2012 Fig 12\n28→36 °C, radiant + exercise", "5", "T_core, T_skin"),
    10: ("Jack2009_trained_28C_heavy_exercise",
         "Jack 2009 trained\n28 °C, 9.2 met", "7", "T_core"),
    11: ("Jack2009_Psikuta2012-Fig16b_Table4-exp43",
         "Jack 2009 untrained\n28 °C, 9.2 met", "7", "T_core"),
    12: ("Kobayashi-Horvath1980_Psikuta2012-Fig13a_Table4-exp20",
         "Kobayashi & Horvath 1980\n49.5 °C, rest→exercise", "5", "T_core"),
    13: ("Moran1998_Psikuta2012-Fig13b_Table4-exp24",
         "Moran et al. 1998\n40 °C, 3.35 met", "100", "T_core"),
    14: ("Gonzalez1997_Psikuta2012-Fig13d_Table4-exp23",
         "Gonzalez 1997, 0.82 clo\n35 °C, 4.02 met", "10", "T_core"),
    15: ("Gonzalez1997_Psikuta2012-Fig13c_Table4-exp22",
         "Gonzalez 1997, 1.69 clo\n35 °C, 3.75 met", "10", "T_core"),
}

# Short labels for the x-axis of box charts
CASE_LABELS = {
    1: "Case 1\nHaslam &\nParsons\n1988",
    2: "Case 2*\nStolwijk &\nHardy\n28→33→28",
    3: "Case 3*\nStolwijk &\nHardy\n28→37→28",
    4: "Case 4\nSmallcombe\net al.\n2022",
    5: "Case 5\nPsikuta\nFig 11",
    6: "Case 6*\nStolwijk &\nHardy\n28→42→28",
    7: "Case 7*\nStolwijk &\nHardy\n28→48→28",
    8: "Case 8\nSong\net al.\n2019",
    9: "Case 9\nPsikuta\nFig 12",
    10: "Case 10*\nJack 2009\ntrained",
    11: "Case 11\nJack 2009\nuntrained",
    12: "Case 12\nKobayashi\n& Horvath\n1980",
    13: "Case 13\nMoran\net al.\n1998",
    14: "Case 14\nGonzalez\n1997\n(0.82 clo)",
    15: "Case 15\nGonzalez\n1997\n(1.69 clo)",
}

# Cases excluded from validation scoring (no s.d., no subject count, or non-monotonic)
EXCLUDED_CASES = {2, 3, 6, 7, 10}

EXCLUDE = {
    (13, "T_core"): [92.37354255],
}

VARIANTS = {
    "T_core": dict(model_col="Core temperature (°C)", measured=["T_rectal", "T_core"], scale=1.0, sheet="Summary"),
    "T_skin_mean": dict(model_col="Mean skin temperature (°C)", measured=["T_skin_mean"], scale=1.0, sheet="Summary"),
}


# ── helpers ──────────────────────────────────────────────────────────────────

def get_errors(case_n, var_key):
    """Return the vector of time-matched prediction errors for one case and variable."""
    spec = VARIANTS[var_key]
    # Measured data
    exp = pd.read_excel(os.path.join(EXPERIMENTAL, CASES[case_n][0] + ".xlsx"), sheet_name="Data")
    for mvar in spec["measured"]:
        subset = exp[exp["Variable"] == mvar].sort_values("Time (min)")
        if len(subset) > 0:
            break
    else:
        return None

    t = subset["Time (min)"].to_numpy(float)
    y = subset["Value"].to_numpy(float)

    # Exclusions
    drops = EXCLUDE.get((case_n, mvar), [])
    keep = np.array([not any(abs(ti - d) < 1e-6 for d in drops) for ti in t])
    t, y = t[keep], y[keep]

    # Model output
    mod = pd.read_excel(os.path.join(RESULTS, CASES[case_n][0] + ".xlsx"),
                        sheet_name=spec.get("sheet", "Summary"))
    tm = mod["TimeStamp"].to_numpy(float)
    ym = mod[spec["model_col"]].to_numpy(float) * spec.get("scale", 1.0)

    inside = (t >= tm.min()) & (t <= tm.max())
    t, y = t[inside], y[inside]

    pred = np.interp(t, tm, ym)
    return pred - y


# ── figure style ─────────────────────────────────────────────────────────────

MM = 1.0 / 25.4

# Palette: journal-quality, colour-vision-safe
C_CORE = "#2a78d6"        # blue
C_SKIN = "#eb6834"        # orange
C_FAIL = "#c4392d"        # red for failed case
C_GRID = "#e0deda"
BLACK = "#0b0b0b"
GREY = "#7a7975"


def setup_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Latin Modern Roman", "CMU Serif", "DejaVu Serif"],
        "mathtext.fontset": "cm",
        "font.size": 10,
        "axes.labelsize": 10, "axes.titlesize": 10,
        "xtick.labelsize": 8, "ytick.labelsize": 9,
        "legend.fontsize": 9,
        "axes.linewidth": 0.7,
        "axes.edgecolor": BLACK, "axes.labelcolor": BLACK, "text.color": BLACK,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.7, "ytick.major.width": 0.7,
        "xtick.major.size": 2.8, "ytick.major.size": 2.8,
        "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.bbox": "tight",
        "figure.dpi": 600, "savefig.dpi": 600,
        "legend.frameon": False,
    })


# ══════════════════════════════════════════════════════════════════════════════
#  TABLE 1: validation summary (RMSD + bias, both variables, all cases)
# ══════════════════════════════════════════════════════════════════════════════

def build_validation_tables():
    """Build validation summary table from statistics.csv."""
    stats = pd.read_csv(STATS_FILE)
    os.makedirs(OUT, exist_ok=True)

    # -- Combined summary table --
    rows = []
    for cn in sorted(CASES):
        stem, label, nsub, scored = CASES[cn]
        core = stats[(stats["case"] == cn) & (stats["variable"].isin(["T_core"]))]
        skin = stats[(stats["case"] == cn) & (stats["variable"] == "T_skin_mean")]
        excluded = cn in EXCLUDED_CASES

        row = {
            "Case": cn,
            "Source": stem.replace("_", " ").split("Psikuta2012")[0].rstrip("-_ ") or stem,
            "N_subjects": nsub,
            "Scored_on": scored,
            "Excluded": "Yes" if excluded else "",
        }
        if len(core):
            c = core.iloc[0]
            row["Core_RMSD_C"] = round(c["rmse_C"], 3)
            row["Core_bias_C"] = round(c["bias_C"], 3)
            row["Core_n_points"] = int(c["n_points"])
            row["Core_passes_0.5C"] = ("—" if excluded else
                                       ("Yes" if c.get("passes_threshold") == 1 else "No"))
        else:
            row.update({"Core_RMSD_C": "", "Core_bias_C": "", "Core_n_points": "", "Core_passes_0.5C": ""})

        if len(skin):
            s = skin.iloc[0]
            row["Skin_RMSD_C"] = round(s["rmse_C"], 3)
            row["Skin_bias_C"] = round(s["bias_C"], 3)
            row["Skin_n_points"] = int(s["n_points"])
            row["Skin_passes_1.6C"] = ("—" if excluded else
                                       ("Yes" if s.get("passes_threshold") == 1 else "No"))
        else:
            row.update({"Skin_RMSD_C": "—", "Skin_bias_C": "—", "Skin_n_points": "—", "Skin_passes_1.6C": "—"})

        rows.append(row)

    # Summary averages — scored cases only (exclude cases 2, 3, 6, 7, 10)
    scored_rows = [r for r in rows if r["Case"] not in EXCLUDED_CASES]
    core_rmsds = [r["Core_RMSD_C"] for r in scored_rows if isinstance(r["Core_RMSD_C"], float)]
    skin_rmsds = [r["Skin_RMSD_C"] for r in scored_rows if isinstance(r["Skin_RMSD_C"], float)]
    core_biases = [r["Core_bias_C"] for r in scored_rows if isinstance(r["Core_bias_C"], float)]
    skin_biases = [r["Skin_bias_C"] for r in scored_rows if isinstance(r["Skin_bias_C"], float)]

    rows.append({
        "Case": "", "Source": "Mean (scored)", "N_subjects": "",
        "Scored_on": "", "Excluded": "",
        "Core_RMSD_C": round(np.mean(core_rmsds), 3),
        "Core_bias_C": round(np.mean(core_biases), 3),
        "Core_n_points": "",
        "Core_passes_0.5C": "%d/%d" % (sum(1 for r in scored_rows if r.get("Core_passes_0.5C") == "Yes"), len(core_rmsds)),
        "Skin_RMSD_C": round(np.mean(skin_rmsds), 3) if skin_rmsds else "—",
        "Skin_bias_C": round(np.mean(skin_biases), 3) if skin_biases else "—",
        "Skin_n_points": "",
        "Skin_passes_1.6C": "%d/%d" % (sum(1 for r in scored_rows if r.get("Skin_passes_1.6C") == "Yes"), len(skin_rmsds)) if skin_rmsds else "—",
    })

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "validation_summary.csv"), index=False)
    print("validation_summary.csv written (%d cases + mean)" % (len(rows) - 1))
    return df


# ══════════════════════════════════════════════════════════════════════════════
#  BOX CHARTS
# ══════════════════════════════════════════════════════════════════════════════

def build_box_chart_core_errors():
    """Box chart of core temperature prediction errors per case."""
    setup_style()
    cases_with_core = sorted(CASES.keys())
    errors_per_case = []
    labels = []
    case_ids = []

    for cn in cases_with_core:
        err = get_errors(cn, "T_core")
        if err is not None and len(err) > 0:
            errors_per_case.append(err)
            labels.append("Case %d" % cn)
            case_ids.append(cn)

    fig, ax = plt.subplots(figsize=(260 * MM, 100 * MM))

    bp = ax.boxplot(errors_per_case, positions=range(len(labels)), widths=0.55,
                    patch_artist=True, showfliers=True, flierprops=dict(
                        marker="o", ms=2.5, mfc="white", mec=GREY, mew=0.6, alpha=0.7),
                    medianprops=dict(color=BLACK, lw=1.2),
                    whiskerprops=dict(color=BLACK, lw=0.8),
                    capprops=dict(color=BLACK, lw=0.8))

    for i, (patch, cn) in enumerate(zip(bp["boxes"], case_ids)):
        if cn == 12:
            # Case 12 fails the 0.5 °C corridor — highlight red
            patch.set_facecolor("#f5d4d1")
            patch.set_edgecolor(C_FAIL)
            patch.set_linewidth(1.0)
        elif cn in EXCLUDED_CASES:
            # Excluded cases — lighter, hatched
            patch.set_facecolor("#eae8e5")
            patch.set_edgecolor(GREY)
            patch.set_linewidth(0.7)
            patch.set_hatch("//")
        else:
            patch.set_facecolor("#d6e6f7")
            patch.set_edgecolor(C_CORE)
            patch.set_linewidth(0.8)

    # Acceptance corridor
    ax.axhspan(-0.5, 0.5, color="#e8f5e9", alpha=0.45, zorder=0)
    ax.axhline(0.5, color="#4caf50", lw=0.8, ls="--", alpha=0.6, zorder=1)
    ax.axhline(-0.5, color="#4caf50", lw=0.8, ls="--", alpha=0.6, zorder=1)
    ax.axhline(0, color=GREY, lw=0.5, ls="-", alpha=0.4, zorder=0)

    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("Prediction error, core temperature (°C)")
    ax.set_title("Stolwijk-2024: core temperature prediction errors\n"
                 "Green band = ±0.5 °C acceptance corridor (Joshi et al. 2025)",
                 fontsize=9, loc="left")

    ax.yaxis.set_minor_locator(AutoMinorLocator(2))

    fig.savefig(os.path.join(OUT, "box_chart_core_errors.png"), dpi=600)
    fig.savefig(os.path.join(OUT, "box_chart_core_errors.pdf"))
    plt.close(fig)
    print("box_chart_core_errors written")


def build_box_chart_skin_errors():
    """Box chart of skin temperature prediction errors for cases with skin data."""
    setup_style()
    skin_candidates = [cn for cn in sorted(CASES) if "T_skin" in CASES[cn][3]]
    errors_per_case = []
    labels = []
    skin_ids = []

    for cn in skin_candidates:
        err = get_errors(cn, "T_skin_mean")
        if err is not None and len(err) > 0:
            errors_per_case.append(err)
            labels.append("Case %d" % cn)
            skin_ids.append(cn)

    fig, ax = plt.subplots(figsize=(180 * MM, 100 * MM))

    bp = ax.boxplot(errors_per_case, positions=range(len(labels)), widths=0.55,
                    patch_artist=True, showfliers=True, flierprops=dict(
                        marker="o", ms=2.5, mfc="white", mec=GREY, mew=0.6, alpha=0.7),
                    medianprops=dict(color=BLACK, lw=1.2),
                    whiskerprops=dict(color=BLACK, lw=0.8),
                    capprops=dict(color=BLACK, lw=0.8))

    for patch, cn in zip(bp["boxes"], skin_ids):
        if cn in EXCLUDED_CASES:
            patch.set_facecolor("#eae8e5")
            patch.set_edgecolor(GREY)
            patch.set_linewidth(0.7)
            patch.set_hatch("//")
        else:
            patch.set_facecolor("#fde0d2")
            patch.set_edgecolor(C_SKIN)
            patch.set_linewidth(0.8)

    ax.axhspan(-1.6, 1.6, color="#e8f5e9", alpha=0.35, zorder=0)
    ax.axhline(1.6, color="#4caf50", lw=0.8, ls="--", alpha=0.6, zorder=1)
    ax.axhline(-1.6, color="#4caf50", lw=0.8, ls="--", alpha=0.6, zorder=1)
    ax.axhline(0, color=GREY, lw=0.5, ls="-", alpha=0.4, zorder=0)

    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("Prediction error, mean skin temperature (°C)")
    ax.set_title("Stolwijk-2024: mean skin temperature prediction errors\n"
                 "Green band = ±1.6 °C acceptance corridor (Joshi et al. 2025)",
                 fontsize=9, loc="left")

    ax.yaxis.set_minor_locator(AutoMinorLocator(2))

    fig.savefig(os.path.join(OUT, "box_chart_skin_errors.png"), dpi=600)
    fig.savefig(os.path.join(OUT, "box_chart_skin_errors.pdf"))
    plt.close(fig)
    print("box_chart_skin_errors written")


def build_combined_box_chart():
    """Two-panel box chart: core (top) and skin (bottom) errors side by side."""
    setup_style()

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(260 * MM, 170 * MM),
                                    gridspec_kw={"height_ratios": [1, 0.8], "hspace": 0.45})

    # ── Panel A: Core temperature ──
    cases_core = sorted(CASES.keys())
    core_errors = []
    core_labels = []
    core_ids = []
    for cn in cases_core:
        err = get_errors(cn, "T_core")
        if err is not None and len(err) > 0:
            core_errors.append(err)
            core_labels.append("Case %d" % cn)
            core_ids.append(cn)

    bp1 = ax1.boxplot(core_errors, positions=range(len(core_labels)), widths=0.55,
                      patch_artist=True, showfliers=True,
                      flierprops=dict(marker="o", ms=2, mfc="white", mec=GREY, mew=0.5, alpha=0.6),
                      medianprops=dict(color=BLACK, lw=1.2),
                      whiskerprops=dict(color=BLACK, lw=0.7),
                      capprops=dict(color=BLACK, lw=0.7))

    for i, (patch, cn) in enumerate(zip(bp1["boxes"], core_ids)):
        if cn == 12:
            patch.set_facecolor("#f5d4d1")
            patch.set_edgecolor(C_FAIL)
            patch.set_linewidth(1.0)
        elif cn in EXCLUDED_CASES:
            patch.set_facecolor("#eae8e5")
            patch.set_edgecolor(GREY)
            patch.set_linewidth(0.6)
            patch.set_hatch("//")
        else:
            patch.set_facecolor("#d6e6f7")
            patch.set_edgecolor(C_CORE)
            patch.set_linewidth(0.7)

    ax1.axhspan(-0.5, 0.5, color="#e8f5e9", alpha=0.4, zorder=0)
    ax1.axhline(0.5, color="#4caf50", lw=0.7, ls="--", alpha=0.5, zorder=1)
    ax1.axhline(-0.5, color="#4caf50", lw=0.7, ls="--", alpha=0.5, zorder=1)
    ax1.axhline(0, color=GREY, lw=0.4, alpha=0.3)
    ax1.set_xticks(range(len(core_labels)))
    ax1.set_xticklabels(core_labels, fontsize=7.5)
    ax1.set_ylabel("Core temp. error (°C)", fontsize=9)
    ax1.set_title("(a) Core temperature prediction errors — acceptance corridor ±0.5 °C",
                  fontsize=9, loc="left", fontweight="bold")
    ax1.yaxis.set_minor_locator(AutoMinorLocator(2))

    # ── Panel B: Skin temperature ──
    skin_candidates2 = [cn for cn in sorted(CASES) if "T_skin" in CASES[cn][3]]
    skin_errors = []
    skin_labels = []
    skin_ids2 = []
    for cn in skin_candidates2:
        err = get_errors(cn, "T_skin_mean")
        if err is not None and len(err) > 0:
            skin_errors.append(err)
            skin_labels.append("Case %d" % cn)
            skin_ids2.append(cn)

    bp2 = ax2.boxplot(skin_errors, positions=range(len(skin_labels)), widths=0.55,
                      patch_artist=True, showfliers=True,
                      flierprops=dict(marker="o", ms=2, mfc="white", mec=GREY, mew=0.5, alpha=0.6),
                      medianprops=dict(color=BLACK, lw=1.2),
                      whiskerprops=dict(color=BLACK, lw=0.7),
                      capprops=dict(color=BLACK, lw=0.7))

    for patch, cn in zip(bp2["boxes"], skin_ids2):
        if cn in EXCLUDED_CASES:
            patch.set_facecolor("#eae8e5")
            patch.set_edgecolor(GREY)
            patch.set_linewidth(0.6)
            patch.set_hatch("//")
        else:
            patch.set_facecolor("#fde0d2")
            patch.set_edgecolor(C_SKIN)
            patch.set_linewidth(0.7)

    ax2.axhspan(-1.6, 1.6, color="#e8f5e9", alpha=0.35, zorder=0)
    ax2.axhline(1.6, color="#4caf50", lw=0.7, ls="--", alpha=0.5, zorder=1)
    ax2.axhline(-1.6, color="#4caf50", lw=0.7, ls="--", alpha=0.5, zorder=1)
    ax2.axhline(0, color=GREY, lw=0.4, alpha=0.3)
    ax2.set_xticks(range(len(skin_labels)))
    ax2.set_xticklabels(skin_labels, fontsize=7.5)
    ax2.set_ylabel("Skin temp. error (°C)", fontsize=9)
    ax2.set_title("(b) Mean skin temperature prediction errors — acceptance corridor ±1.6 °C",
                  fontsize=9, loc="left", fontweight="bold")
    ax2.yaxis.set_minor_locator(AutoMinorLocator(2))

    fig.savefig(os.path.join(OUT, "box_chart_combined.png"), dpi=600)
    fig.savefig(os.path.join(OUT, "box_chart_combined.pdf"))
    plt.close(fig)
    print("box_chart_combined written")


def build_rmsd_bar_chart():
    """Bar chart of RMSD per case, grouped by variable — the classic Table 3 visual."""
    setup_style()
    stats = pd.read_csv(STATS_FILE)

    cases_sorted = sorted(CASES.keys())
    core_rmsd = []
    skin_rmsd = []
    xlabels = []

    for cn in cases_sorted:
        xlabels.append("Case %d" % cn)
        c = stats[(stats["case"] == cn) & (stats["variable"] == "T_core")]
        core_rmsd.append(float(c["rmse_C"].iloc[0]) if len(c) else 0)
        s = stats[(stats["case"] == cn) & (stats["variable"] == "T_skin_mean")]
        skin_rmsd.append(float(s["rmse_C"].iloc[0]) if len(s) else 0)

    x = np.arange(len(xlabels))
    w = 0.35

    fig, ax = plt.subplots(figsize=(260 * MM, 90 * MM))

    bars_core = ax.bar(x - w/2, core_rmsd, w, label="Core temperature",
                       color=C_CORE, edgecolor="white", linewidth=0.5, alpha=0.85)
    has_skin = [i for i, v in enumerate(skin_rmsd) if v > 0]
    if has_skin:
        bars_skin = ax.bar(x[has_skin] + w/2, [skin_rmsd[i] for i in has_skin], w,
                           label="Mean skin temperature",
                           color=C_SKIN, edgecolor="white", linewidth=0.5, alpha=0.85)

    # Threshold lines
    ax.axhline(0.5, color=C_CORE, lw=0.8, ls="--", alpha=0.5,
               label="Core acceptance: 0.5 °C")
    ax.axhline(1.6, color=C_SKIN, lw=0.8, ls="--", alpha=0.5,
               label="Skin acceptance: 1.6 °C")

    ax.set_xticks(x)
    ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=7.5)
    ax.set_ylabel("RMSD (°C)")
    ax.set_title("Stolwijk-2024: root-mean-square deviation per validation case",
                 fontsize=9, loc="left")
    ax.legend(loc="upper left", fontsize=7, ncol=2)
    ax.set_ylim(0)
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))

    fig.savefig(os.path.join(OUT, "rmsd_bar_chart.png"), dpi=600)
    fig.savefig(os.path.join(OUT, "rmsd_bar_chart.pdf"))
    plt.close(fig)
    print("rmsd_bar_chart written")


# ══════════════════════════════════════════════════════════════════════════════
#  MAIN
# ══════════════════════════════════════════════════════════════════════════════

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    df = build_validation_tables()
    print()
    print(df.to_string(index=False))
    print()
    build_box_chart_core_errors()
    build_box_chart_skin_errors()
    build_combined_box_chart()
    build_rmsd_bar_chart()
    print("\nAll outputs written to: %s" % OUT)
