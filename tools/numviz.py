"""Shared Matplotlib style for every figure in the notes and notebooks.

    from numviz import C, save, use_style
    use_style()
    fig, ax = plt.subplots()
    ax.plot(x, y, color=C.blue, label="exact")
    save(fig, __file__, "my_plot.svg")   # -> <script dir>/plots/my_plot.svg

Colour roles stay the same everywhere, so a reader learns them once:
blue = the function or exact solution, orange = the numerical method,
aqua = a second method, violet = a third method, red = error or failure,
gray = construction lines and references.
"""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap


class C:
    blue = "#257de0"
    orange = "#f47230"
    aqua = "#00b894"
    yellow = "#f2a600"
    violet = "#6a4ce2"
    green = "#008a17"
    red = "#ec4647"
    ink = "#191919"
    gray = "#666666"
    light = "#d9d9d9"


# One-hue ramp for contours, heatmaps and iteration order (light = small/early).
BLUES = LinearSegmentedColormap.from_list(
    "numviz_blues", ["#eef6ff", "#9dc8f7", "#338ced", "#1757ac", "#0e3d7e"]
)
# Diverging map for signed quantities; use it with symmetric limits.
DIVERGING = LinearSegmentedColormap.from_list(
    "numviz_diverging", ["#1757ac", "#84b9f3", "#f0f0f0", "#f3a09f", "#c02b2c"]
)


def use_style():
    mpl.rcParams.update(
        {
            "figure.figsize": (7.2, 4.4),
            "figure.dpi": 100,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
            "font.size": 11,
            "axes.titlesize": 12.5,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 10,
            "axes.labelcolor": C.gray,
            "axes.edgecolor": "#b5b5b5",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "axes.prop_cycle": mpl.cycler(
                color=[C.blue, C.orange, C.aqua, C.violet, C.red, C.gray]
            ),
            "grid.color": "#ebebeb",
            "grid.linewidth": 0.8,
            "xtick.color": C.gray,
            "ytick.color": C.gray,
            "lines.linewidth": 2,
            "lines.markersize": 7,
            "legend.frameon": False,
            "mathtext.fontset": "cm",
            # Outlined text renders identically on GitHub, the website and in print.
            "svg.fonttype": "path",
            "svg.hashsalt": "numerical-methods",
        }
    )


def save(fig, script, name):
    """Save ``fig`` into the ``plots`` folder beside ``script`` and close it."""
    out = Path(script).resolve().parent / "plots" / name
    out.parent.mkdir(parents=True, exist_ok=True)
    metadata = {"Date": None} if out.suffix == ".svg" else None
    fig.savefig(out, bbox_inches="tight", dpi=160, metadata=metadata)
    plt.close(fig)
    return out
