# Deck slide 7  -> fuel_inventory_vs_burnup.png  (data: lwr_depletion.py)  |  see README_SIMULATIONS.md
"""Fuel inventory vs burnup: U-235 consumed, Pu-239/Pu-241 bred.

The slow, roughly linear reactivity decline is driven by the fuel itself:
U-235 is steadily fissioned away, while some U-238 captures neutrons and breeds
fissile Pu-239 (and Pu-241). The bred plutonium partially offsets the U-235 loss
(by end of life it supplies a large share of the fissions), which is one reason
the reactivity slope stays gentle and nearly linear.
"""

import os
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
import openmc.deplete  # noqa: E402

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(REPO_ROOT, "depletion_run", "depletion_results.h5")
MAT_XML = os.path.join(REPO_ROOT, "depletion_run", "materials.xml")
OUT_PNG = os.path.join(REPO_ROOT, "fuel_inventory_vs_burnup.png")

NUCLIDES = [
    ("U235", "U-235 (fissile, consumed)", "#c0392b", "-"),
    ("Pu239", "Pu-239 (fissile, bred)", "#2980b9", "-"),
    ("Pu241", "Pu-241 (fissile, bred)", "#27ae60", "--"),
]


def fuel_material_id():
    root = ET.parse(MAT_XML).getroot()
    return [m.get("id") for m in root.findall("material")
            if m.get("name") == "UO2 fuel"][0]


def main():
    results = openmc.deplete.Results(RESULTS)
    fid = fuel_material_id()

    fig, ax = plt.subplots(figsize=(9, 5.6))
    for nuc, label, color, ls in NUCLIDES:
        t, atoms = results.get_atoms(fid, nuc, time_units="d")
        ax.plot(t, atoms, ls, color=color, lw=2, marker="o", ms=3,
                label=label)
        print(f"{nuc}: {atoms[0]:.3e} -> {atoms[-1]:.3e} atoms "
              f"({100 * atoms[-1] / atoms[0]:.0f}% of initial)"
              if atoms[0] > 0 else
              f"{nuc}: 0 -> {atoms[-1]:.3e} atoms (bred)")

    ax.set_xlabel("Time [days]")
    ax.set_ylabel("Atoms in fuel (per cm of pin)")
    ax.set_title("Fuel inventory vs time: U-235 burned, Pu bred")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right")
    ax.set_ylim(bottom=0)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"\nSaved {OUT_PNG}")


if __name__ == "__main__":
    main()
