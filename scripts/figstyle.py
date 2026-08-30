"""One figure style for the whole repository: half-A4 width, 11 pt, LaTeX-matching type.

Specification
    width       105.0 mm -- exactly half of A4's 210 mm. A figure placed at \\linewidth in a
                two-column layout, or at 0.5\\textwidth in one column, needs NO rescaling, so
                the type on the page is the type specified here.
    height      86.0 mm by default (a 1.22:1 canvas). Taller than the panel needs, because
                the header runs to three lines on the busiest cases and the legend sits below
                the axes; the height is the same on every figure so that a row of them in a
                manuscript lines up. At 11 pt on a 105 mm canvas the type
                occupies a large fraction of the figure, which is correct -- it is the same
                size as the body text it sits in -- but it means the panel must be given
                room. Overridable per figure.
    type        11 pt throughout -- labels, ticks, legend, annotations. Matching the body
                text of an 11 pt document is the whole point of fixing the width: rescaled
                figures are the single commonest reason type size drifts between figures in
                a manuscript.
    family      Latin Modern Roman, the OpenType Computer Modern that \\usepackage{lmodern}
                installs, so glyphs are identical to the surrounding LaTeX text. Math is set
                in Computer Modern (mathtext fontset "cm"), which is metrically the same
                design. NEITHER requires a LaTeX installation at plot time: text.usetex is
                deliberately OFF, because a repository that needs a working TeX toolchain to
                regenerate its figures is a repository whose figures stop regenerating.
    output      PDF (vector, fonttype 42 so text stays selectable and searchable) and PNG at
                600 dpi for previewing. Type 3 fonts are refused by most publishers; 42 is
                TrueType embedding and is accepted everywhere.
    layout      constrained_layout, NOT bbox_inches="tight". Tight bbox trims the canvas to
                the drawn content, so the delivered file comes out narrower than the column
                it was sized for and the type shrinks when the reader scales it back up.
                Constrained layout fits the labels INSIDE the requested size instead, so the
                PDF media box is exactly 105 mm.

Colour: none by default. Where a figure shows one model against one measurement, form
separates them unambiguously -- solid line against open circles -- the figure survives
greyscale reproduction, and no contrast gate applies. Colour is used only in
plot_comparison.py, where three series must be told apart.

Version notes
    v1.0  2026-08-18  replaces the per-script rcParams blocks; was 183 mm / 8-9 pt sans.
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import AutoMinorLocator, FormatStrFormatter, MaxNLocator

MM = 1.0 / 25.4
A4_WIDTH_MM = 210.0
WIDTH_MM = A4_WIDTH_MM / 2.0          # 105.0
HEIGHT_MM = 86.0
WIDTH = WIDTH_MM * MM
HEIGHT = HEIGHT_MM * MM
FONT_PT = 11.0

BLACK = "#000000"
GREY = "#7a7975"
BAND = "#e9e7e3"

#: Serif stack, best first. Latin Modern Roman is what lmodern gives; TeX Gyre Termes and
#: Nimbus Roman are the URW Times clones, correct for a journal whose class uses Times; DejaVu
#: Serif is matplotlib's guaranteed fallback so a plot never fails for want of a font.
SERIF = ["Latin Modern Roman", "CMU Serif", "TeX Gyre Termes", "Nimbus Roman", "DejaVu Serif"]


def available_serif():
    """The first entry of SERIF actually installed, so a substitution is reported, not silent."""
    have = {f.name for f in font_manager.fontManager.ttflist}
    for name in SERIF:
        if name in have:
            return name
    return "DejaVu Serif"


def apply():
    """Install the style. Call once at import time in every plotting script."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": SERIF,
        "mathtext.fontset": "cm",
        "font.size": FONT_PT,
        "axes.labelsize": FONT_PT, "axes.titlesize": FONT_PT,
        "xtick.labelsize": FONT_PT, "ytick.labelsize": FONT_PT,
        "legend.fontsize": FONT_PT, "figure.titlesize": FONT_PT,

        "figure.figsize": (WIDTH, HEIGHT),
        "figure.dpi": 600,
        "savefig.dpi": 600,

        "axes.linewidth": 0.7,
        "axes.edgecolor": BLACK, "axes.labelcolor": BLACK, "text.color": BLACK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.unicode_minus": True,

        "xtick.color": BLACK, "ytick.color": BLACK,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.7, "ytick.major.width": 0.7,
        "xtick.major.size": 2.8, "ytick.major.size": 2.8,
        "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
        "xtick.major.pad": 2.5, "ytick.major.pad": 2.5,

        "lines.linewidth": 1.1,
        "lines.markersize": 3.4,
        "legend.frameon": False,
        "legend.handlelength": 1.7,
        "legend.handletextpad": 0.5,
        "legend.labelspacing": 0.30,
        "legend.borderaxespad": 0.2,

        "pdf.fonttype": 42, "ps.fonttype": 42,
        "pdf.compression": 9,
        "savefig.bbox": None,                       # never "tight" -- see the module docstring
        "figure.constrained_layout.use": True,
        "figure.constrained_layout.h_pad": 0.012,
        "figure.constrained_layout.w_pad": 0.012,
        "figure.constrained_layout.hspace": 0.02,
        "figure.constrained_layout.wspace": 0.02,
    })


def figsize(height_mm=HEIGHT_MM, width_mm=WIDTH_MM):
    return (width_mm * MM, height_mm * MM)


def tidy_ticks(ax, ny=5, decimals=None):
    """Round y ticks with the fewest digits that stay distinct.

    Default MaxNLocator on a 1.5 degC span gives labels like 38.25, and six of them; at 11 pt
    on a 105 mm canvas that column of five-character numbers eats a fifth of the width and
    carries no information a four-character one does not. Tick labels are read, not measured.
    """
    ax.yaxis.set_major_locator(MaxNLocator(nbins=ny, steps=[1, 2, 2.5, 5, 10]))
    if decimals is None:
        ax.figure.canvas.draw()
        vals = ax.get_yticks()
        step = abs(vals[1] - vals[0]) if len(vals) > 1 else 1.0
        decimals = 0 if step >= 1 else (1 if step >= 0.1 else 2)
    ax.yaxis.set_major_formatter(FormatStrFormatter("%%.%df" % decimals))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))


def save(fig, stem, png=True):
    """Write `stem`.pdf (and .png). No extension on `stem`."""
    fig.savefig(stem + ".pdf")
    if png:
        fig.savefig(stem + ".png", dpi=600)
    plt.close(fig)
