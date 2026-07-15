# Deck slide 2  -> geometry_plots.png  |  see README_SIMULATIONS.md
"""Plot the minimal LWR pin-cell geometry: xy cross-section + yz side view.

xy shows the pin cross-section (UO2 fuel pellet, Zircaloy clad ring, water in
the square lattice cell). yz is the long side view, showing the rod as a tall
cylinder of fuel + clad standing in water (the model is unbounded in z).
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
from matplotlib.patches import Patch  # noqa: E402

from lwr_model import build_model, PITCH  # noqa: E402

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
OUT_PNG = os.path.join(REPO_ROOT, "geometry_plots.png")


def main():
    model = build_model()
    root = model.geometry.root_universe
    fuel, clad, water = model.materials

    # Use named colors (understood by both OpenMC and matplotlib). Note OpenMC
    # treats RGB *tuples* as 0-255 integers, so float tuples would come out black.
    # Clad is "gold" (not gray): CVD-simulated Machado-2009 deltaE against both
    # neighbours (fuel, water) is >60 for protan/deutan/tritan, vs ~20 for the
    # old slategray/steelblue pair, so the thin ring stays visible to everyone.
    colors = {
        fuel: "firebrick",
        clad: "gold",
        water: "steelblue",
    }
    width = (PITCH, PITCH)

    z_height = 8.0 * PITCH  # tall window so the rod reads as a long cylinder

    fig, (ax_xy, ax_yz) = plt.subplots(
        1, 2, figsize=(8.5, 6.2), gridspec_kw={"width_ratios": [1.0, 0.5]})

    root.plot(basis="xy", origin=(0.0, 0.0, 0.0), width=(PITCH, PITCH),
              pixels=(700, 700), color_by="material", colors=colors,
              outline=True, axes=ax_xy)
    ax_xy.set_title("xy cross-section")
    ax_xy.set_xlabel("x [cm]"); ax_xy.set_ylabel("y [cm]")

    # No outline here: the panel is so narrow that outline strokes swallow the
    # thin clad strips; the (CVD-validated) fill colors mark the boundaries.
    root.plot(basis="yz", origin=(0.0, 0.0, 0.0), width=(PITCH, z_height),
              pixels=(200, 1000), color_by="material", colors=colors,
              outline=False, axes=ax_yz)
    ax_yz.set_title("yz side view")
    ax_yz.set_xlabel("y [cm]"); ax_yz.set_ylabel("z [cm]")
    # The yz panel is narrow: more than two tick labels collide, and even two
    # need a slant to stay apart.
    ax_yz.set_xticks([-0.5, 0.5])
    ax_yz.tick_params(axis="x", rotation=45)

    legend_handles = [
        Patch(facecolor="firebrick", edgecolor="k", label="UO$_2$ fuel"),
        Patch(facecolor="gold", edgecolor="k", label="Zircaloy-4 clad"),
        Patch(facecolor="steelblue", edgecolor="k", label="water"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", ncol=3,
               frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.suptitle("Minimal LWR pin cell geometry", fontsize=18)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
