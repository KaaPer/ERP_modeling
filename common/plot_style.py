"""Common colours and legend placement for all figures.

Every data set has one fixed colour in all figures; a difference gets the colour of the model
it evaluates, so that related curves can be recognized across figures:

    ACC                       black    accelerometer (observation)
    CERES-clim                blue     CERES SYN1deg monthly climatology (GROOPS default)
    CERES-1h                  green    CERES SYN1deg hourly;  ACC − CERES-1h, CERES-1h − CERES-clim
    ERA5-1h                   orange   ERA5 hourly;           ACC − ERA5-1h,  ERA5-1h − CERES-clim
    ERA5-1h − CERES-1h        purple   dataset effect at the same (hourly) resolution
    beta                      cyan     beta angle
    declination               olive    solar declination

Statistics (class medians, means, fits) are black as well, but drawn as squares and dashed lines;
they never share a figure with the accelerometer series. Grey is used for reference lines,
harmonics and shading. Suffixes "_ERP" (ERP-only simulations) are ignored.
"""
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

COLORS = {
    "ACC": "black",
    "CERES-clim": "tab:blue",
    "CERES-1h": "tab:green",
    "ERA5-1h": "tab:orange",
    "ERA5-1h − CERES-1h": "tab:purple",
    "beta": "tab:cyan",
    "declination": "tab:olive",
}
STATISTIC = "black"        # class medians, means, fits
REFERENCE = "0.4"          # reference lines (thresholds, k = 1, harmonics)
ZERO = "0.3"               # zero lines
SHADE = "0.9"              # shaded intervals


def _base(name):
    return name.replace("_ERP", "").strip()


def color(name):
    """Colour of a series ("ERA5-1h", "CERES-1h_ERP") or a difference ("ACC − ERA5-1h").

    A difference A − B gets its own entry if defined, otherwise the colour of the evaluated
    model: B if A is the accelerometer, else A. Unknown names raise KeyError, so that no
    colour is reused for a new data set without an entry in COLORS.
    """
    name = " − ".join(_base(p) for p in name.split(" − "))
    if name in COLORS:
        return COLORS[name]
    if " − " in name:
        a, b = name.split(" − ")
        return COLORS[b] if a == "ACC" else COLORS[a]
    raise KeyError(f"no colour defined for {name!r}, add it to plot_style.COLORS")


def legend_below(fig, handles, labels, ncol=None, fontsize=None, top=1.0, **kwargs):
    """Legend centred under the axes, outside the data; lays out the figure with tight_layout.

    Call after all axes are filled. top: upper limit of the axes [figure fraction], e.g. for a
    suptitle. kwargs go to fig.legend (e.g. markerscale). Returns the bottom margin [figure
    fraction], for a later tight_layout(rect=(0, bottom, 1, top)) after changing the axes.
    """
    ncol = ncol or len(handles)
    rows = -(-len(handles) // ncol)
    size = FontProperties(size=fontsize or plt.rcParams["legend.fontsize"]).get_size_in_points()
    bottom = (0.15 + rows * 1.7 * size / 72) / fig.get_figheight()   # legend height [figure fraction]
    fig.tight_layout(rect=(0, bottom, 1, top))
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0), ncol=ncol,
               frameon=False, fontsize=fontsize, **kwargs)
    return bottom
