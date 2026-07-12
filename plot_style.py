"""Shared matplotlib style for the slide figures.

Every slideNN_*.py plot imports this and calls use_presentation_style() right
after selecting the Agg backend. The figures are shown at roughly half a slide
width, so the defaults here are deliberately large (labels, ticks, titles,
legends) and the lines thick, to stay readable when projected.
"""

import matplotlib as mpl


def use_presentation_style():
    mpl.rcParams.update({
        "font.size": 16,
        "axes.titlesize": 18,
        "axes.labelsize": 17,
        "xtick.labelsize": 14,
        "ytick.labelsize": 14,
        "legend.fontsize": 14,
        "figure.titlesize": 19,
        "lines.linewidth": 2.6,
        "lines.markersize": 8,
        "axes.linewidth": 1.2,
        "axes.titlepad": 8,
        "savefig.dpi": 150,
    })
