# Deck slide 4  -> poison_atoms_vs_time.png  (data: lwr_depletion.py)  |  see README_SIMULATIONS.md
"""Plot the fission-product poison inventories (Xe-135, Sm-149) vs time.

Atom counts are read straight out of the depletion results, over the buildup
phase (first ~60 days) that drives the fast early reactivity drop. Xe-135 and
Sm-149 are drawn on separate y-axes because at equilibrium there are ~10x more
Sm-149 atoms than Xe-135 (Xe-135 is the stronger poison per atom, ~2.6 Mbarn vs
~40 kbarn).
"""

import os
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
import openmc.deplete  # noqa: E402

from lwr_model import XE135_COLOR as XE_COLOR, SM149_COLOR as SM_COLOR  # noqa: E402

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(REPO_ROOT, "depletion_run", "depletion_results.h5")
MAT_XML = os.path.join(REPO_ROOT, "depletion_run", "materials.xml")
OUT_PNG = os.path.join(REPO_ROOT, "poison_atoms_vs_time.png")


def fuel_material_id():
    root = ET.parse(MAT_XML).getroot()
    return [m.get("id") for m in root.findall("material")
            if m.get("name") == "UO2 fuel"][0]


def draw(ax, t, xe, sm):
    """Xe-135 and Sm-149 on a single shared atom-density axis; both start at 0."""
    l1, = ax.plot(t, xe, "o-", color=XE_COLOR, ms=4, lw=1.7, label="Xe-135")
    l2, = ax.plot(t, sm, "s-", color=SM_COLOR, ms=4, lw=1.7, label="Sm-149")
    ax.set_ylabel("Atoms per cm length of pin")
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Time [days]")
    ax.grid(True, alpha=0.3)
    return [l1, l2]


def main():
    results = openmc.deplete.Results(RESULTS)
    fid = fuel_material_id()
    t, xe = results.get_atoms(fid, "Xe135", time_units="d")
    _, sm = results.get_atoms(fid, "Sm149", time_units="d")

    fig, ax = plt.subplots(figsize=(8.5, 5.4))

    handles = draw(ax, t, xe, sm)
    ax.set_xlim(0, 60)
    # Xe-135 reaches equilibrium in ~2 days; mark it.
    ax.axvline(2, color="0.5", ls=":", lw=1)
    ax.annotate("Xe-135 equilibrium (~2 d)", xy=(2, 0),
                xytext=(6, 0.15 * max(xe)), color="0.35", fontsize=13)

    ax.legend(handles, [h.get_label() for h in handles], loc="center right")
    ax.set_title("Fission-product poison buildup (first 60 days)")
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
    print(f"Saved {OUT_PNG}")

    # quick text summary
    print(f"\nXe-135 equilibrium ~ {max(xe):.3e} atoms")
    print(f"Sm-149 equilibrium ~ {max(sm):.3e} atoms")


if __name__ == "__main__":
    main()
