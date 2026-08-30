"""
Stolwijk-2024 -- single-file runner.

Set INPUT below and run the file. Nothing else to edit, no arguments.

    python3 run_stolwijk.py

Writes, into an "Output" subfolder beside the input:

    Output/Output_<name>.xlsx    full model workbook + a Run_info sheet
    Output/Output_<name>.png     four-panel diagnostic figure

INPUT may be a single workbook or a folder, in which case every .xlsx in
that folder is run and the results land in one shared Output subfolder.
"""

# ═══════════════════════════════════════════════════════════════════════
#  SET THIS
# ═══════════════════════════════════════════════════════════════════════

INPUT = "model_inputs/Smallcombe2022_primary-workbook.xlsx"  # workbook, or a folder of workbooks

MODEL = "auto"                        # "auto" searches the usual places,
                                      # or give the path to stolwijk2024_v0c1.py

TIMESTEP = 1                          # s. Leave at 1 for anything you publish.
                                      # 10 costs ~0.04 degC and runs 10x faster.
                                      # See the timestep guards below.

OVERWRITE = True                      # False -> append a timestamp instead of
                                      #          overwriting a previous run

# ═══════════════════════════════════════════════════════════════════════
#  Nothing below needs editing
# ═══════════════════════════════════════════════════════════════════════

import os
import sys
import glob
import datetime
import importlib.util

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Physiological envelope. Outside this a run is not credible, whatever it printed.
CORE_OK = (33.0, 43.0)
SKIN_OK = (20.0, 42.0)

# Categorical palette, fixed order, validated for colour-vision deficiency.
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#d8d8d4"
C1, C2, C3, C4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"


# ----------------------------------------------------------------------
def find_model(spec):
    """Locate the model file."""
    if spec != "auto":
        if not os.path.exists(spec):
            sys.exit("MODEL not found: %s" % spec)
        return spec
    here = os.path.dirname(os.path.abspath(__file__))
    for cand in ("stolwijk2024_v0c1.py",
                 os.path.join("..", "stolwijk2024_v0c1.py")):
        p = os.path.join(here, cand)
        if os.path.exists(p):
            return os.path.normpath(p)
    sys.exit("Could not find the model. Set MODEL to its full path.")


def load_model(path):
    spec = importlib.util.spec_from_file_location("stolwijk_model", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def collect_inputs(spec):
    """One workbook, or every workbook in a folder."""
    base = spec if os.path.isabs(spec) else \
        os.path.join(os.path.dirname(os.path.abspath(__file__)), spec)
    if os.path.isdir(base):
        found = sorted(glob.glob(os.path.join(base, "*.xlsx")))
        # ~$ files are Excel's lock files, not workbooks
        found = [f for f in found if not os.path.basename(f).startswith("~$")]
        if not found:
            sys.exit("no .xlsx files in %s" % base)
        return found
    if not os.path.exists(base):
        sys.exit("input not found: %s" % base)
    if base.lower().endswith(".xls"):
        sys.exit("pandas cannot read .xls -- open it in Excel, Save As .xlsx, rerun.")
    return [base]


# ----------------------------------------------------------------------
def figure(r, blocks, title, png):
    """Three panels: the result, the mechanism, the ceiling, and the input."""
    t = r["TimeStamp"]
    edges = [b["t1"] for b in blocks[:-1]]

    fig, ax = plt.subplots(2, 2, figsize=(11, 7.2))
    fig.suptitle(title, fontsize=12, color=INK, y=0.985)

    for a in ax.ravel():
        a.grid(True, color=GRID, lw=0.6, alpha=0.9)
        a.set_axisbelow(True)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            a.spines[s].set_color(GRID)
        a.tick_params(colors=MUTED, labelsize=9)
        a.set_xlabel("Time (min)", fontsize=9.5, color=MUTED)
        for e in edges:                       # phase boundaries
            a.axvline(e, color=GRID, lw=1.0, ls=(0, (2, 3)), zorder=0)

    # 1 -- the answer
    a = ax[0, 0]
    a.plot(t, r["T_output"][:, 4], lw=1.8, color=C1, label="Core (trunk)")
    a.plot(t, r["T_ms_output"], lw=1.8, color=C2, label="Mean skin")
    a.set_ylabel("Temperature (°C)", fontsize=9.5, color=MUTED)
    a.set_title("Body temperature", fontsize=10.5, color=INK, loc="left")
    a.legend(frameon=False, fontsize=9, labelcolor=INK)

    # 2 -- where the heat goes
    a = ax[0, 1]
    a.plot(t, r["Qsk_sensible_total_output"], lw=1.8, color=C1, label="Sensible, skin")
    a.plot(t, r["Qsk_latent_total_output"], lw=1.8, color=C2, label="Latent, skin")
    a.plot(t, r["RES_output"], lw=1.8, color=C3, label="Respiratory")
    a.axhline(0, color=MUTED, lw=0.8)
    a.set_ylabel("Heat loss (W)", fontsize=9.5, color=MUTED)
    a.set_title("Heat loss pathways", fontsize=10.5, color=INK, loc="left")
    a.legend(frameon=False, fontsize=9, labelcolor=INK)

    # 3 -- the failure mode to watch
    a = ax[1, 0]
    a.plot(t, r["w_sk_output"], lw=1.8, color=C3, label="Mean skin wettedness")
    a.axhline(1.0, color=C2, lw=1.2, ls="--")
    a.text(0.99 * t[-1], 1.0, "evaporative ceiling", va="bottom", ha="right",
           fontsize=8.5, color=C2)
    a.set_ylim(0, max(1.12, float(r["w_sk_output"].max()) * 1.12))
    a.set_ylabel("Wettedness (–)", fontsize=9.5, color=MUTED)
    a.set_title("Skin wettedness", fontsize=10.5, color=INK, loc="left")
    a.legend(frameon=False, fontsize=9, labelcolor=INK, loc="lower right")



    fig.tight_layout(rect=[0, 0, 1, 0.965])
    fig.savefig(png, dpi=200)
    plt.close(fig)


# ----------------------------------------------------------------------
def timestep_warnings(dt, duration_min, shortest_min):
    """Everything that goes wrong when the step is raised, stated before it does.

    The scheme is A-stable, so a bad step does not blow up -- it returns a
    smooth, plausible, wrong answer. These checks are the only thing standing
    between that and a published number.
    """
    w = []
    if dt <= 0:
        w.append("TIMESTEP must be positive")
        return w
    if not (60 % dt == 0 or dt % 60 == 0):
        w.append("TIMESTEP %g does not divide 60 s -- output sampling will be "
                 "irregular and the run may end early" % dt)
    if dt > shortest_min * 60:
        w.append("TIMESTEP %g s is longer than the shortest protocol block "
                 "(%g min) -- that block will be skipped entirely" % (dt, shortest_min))
    if abs((duration_min * 60) % dt) > 1e-9:
        w.append("protocol length %g min is not a whole number of %g s steps -- "
                 "the run will not end exactly at the protocol end" % (duration_min, dt))
    if dt > 10:
        w.append("TIMESTEP %g s: numerical error is first order in dt. At 60 s it "
                 "reaches ~0.24 degC core and ~1.2 degC skin -- around half the "
                 "acceptance corridor. Do not publish from this." % dt)
    return w


def run_one(model, src, outdir, stamp):
    stem = os.path.splitext(os.path.basename(src))[0]
    tag = "" if OVERWRITE else "_" + stamp
    xlsx = os.path.join(outdir, "Output_%s%s.xlsx" % (stem, tag))
    png = os.path.join(outdir, "Output_%s%s.png" % (stem, tag))

    # validate the protocol before running -- fails loudly on a bad file
    blocks, duration = model.load_input_case(src)
    shortest = min(b["t1"] - b["t0"] for b in blocks)
    dt_warn = timestep_warnings(TIMESTEP, duration, shortest)

    r = model.main(write_excel=True, make_plot=False, outfile=xlsx,
                   input_file=src, dt=TIMESTEP)

    core, skin, wet = r["T_output"][:, 4], r["T_ms_output"], r["w_sk_output"]
    flags = list(dt_warn)
    if not np.isfinite(r["T_output"]).all():
        flags.append("non-finite temperatures")
    if core.min() < CORE_OK[0] or core.max() > CORE_OK[1]:
        flags.append("core outside %.0f-%.0f C -- check RH_frac is a FRACTION, not a per cent"
                     % CORE_OK)
    if skin.min() < SKIN_OK[0] or skin.max() > SKIN_OK[1]:
        flags.append("skin outside %.0f-%.0f C" % SKIN_OK)
    if wet.max() > 0.999:
        flags.append("wettedness saturated -- evaporation is capped; the model "
                     "cannot lose more latent heat")
    if shortest < 1.0:
        flags.append("protocol block shorter than the 1 min output interval")

    # provenance, written into the workbook itself
    info = pd.DataFrame({
        "Field": ["Input file", "Model", "Timestep", "Run at", "Duration",
                  "Protocol blocks", "Shortest block", "Output rows",
                  "Core start / end / peak", "Mean skin start / end / peak",
                  "Peak wettedness", "Peak cardiac output", "Sanity flags"],
        "Value": [os.path.abspath(src), os.path.abspath(model.__file__),
                  "%g s" % TIMESTEP, stamp, "%g min" % duration, len(blocks),
                  "%g min" % shortest, len(r["TimeStamp"]),
                  "%.3f / %.3f / %.3f degC" % (core[0], core[-1], core.max()),
                  "%.3f / %.3f / %.3f degC" % (skin[0], skin[-1], skin.max()),
                  "%.3f" % wet.max(),
                  "%.1f l/h" % r["CO_output"].max(),
                  "; ".join(flags) if flags else "none"],
    })
    # the protocol the model was actually given, so a result carries its own inputs
    protocol = pd.read_excel(src, sheet_name="Input_data")
    with pd.ExcelWriter(xlsx, engine="openpyxl", mode="a",
                        if_sheet_exists="replace") as xl:
        info.to_excel(xl, sheet_name="Run_info", index=False)
        protocol.to_excel(xl, sheet_name="Input_protocol", index=False)

    figure(r, blocks, stem.replace("_", " "), png)

    print("  %-44s %3d blk  %5g min  core %.2f->%.2f (peak %.2f)  w %.3f"
          % (stem[:44], len(blocks), duration, core[0], core[-1], core.max(), wet.max()))
    for f in flags:
        print("      ! " + f)
    return flags


def main():
    model_path = find_model(MODEL)
    model = load_model(model_path)
    inputs = collect_inputs(INPUT)
    outdir = os.path.join(os.path.dirname(os.path.abspath(inputs[0])), "Output")
    os.makedirs(outdir, exist_ok=True)
    stamp = datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S")

    print("model  : %s" % model_path)
    print("output : %s" % outdir)
    print("dt     : %g s" % TIMESTEP)
    print("running %d case(s)\n" % len(inputs))

    bad = 0
    for src in inputs:
        try:
            if run_one(model, src, outdir, stamp):
                bad += 1
        except AssertionError as e:
            print("  %-44s REJECTED: %s" % (os.path.basename(src)[:44], e))
            bad += 1
        except Exception as e:
            print("  %-44s FAILED: %s: %s"
                  % (os.path.basename(src)[:44], type(e).__name__, str(e)[:70]))
            bad += 1

    print("\n%d case(s) written to %s" % (len(inputs), outdir))
    if bad:
        print("%d raised a flag or failed -- read the messages above before "
              "using the numbers." % bad)
    else:
        print("No flags. Note that completing without flags means the run is "
              "PLAUSIBLE, not correct.")


if __name__ == "__main__":
    main()
