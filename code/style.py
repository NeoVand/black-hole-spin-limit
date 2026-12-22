"""Colors and fonts of the figures."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

INK, DIM, PAGE = "#1c1a16", "#5d5a52", "#fffffe"
ACCENT, ACCENT2 = "#b0560a", "#2a67ad"


def setup_fonts() -> None:
    """LaTeX and Latin Modern for every piece of text, as in the paper."""
    plt.rcParams.update({
        "text.usetex": True,
        "text.latex.preamble": r"\usepackage[T1]{fontenc}\usepackage{lmodern}\usepackage{amsmath,amssymb}",
        "font.family": "serif",
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "axes.titlesize": 9,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "axes.linewidth": 0.6,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "text.color": INK,
        "lines.linewidth": 1.2,
        "lines.scale_dashes": False,        # DASH and DOT are lengths on the page
        # every curve written with all its points: simplified, it shows straight pieces and corners at 900 dpi
        "path.simplify": False,
        "legend.frameon": False,
        "svg.fonttype": "path",
        "savefig.transparent": True,
    })
