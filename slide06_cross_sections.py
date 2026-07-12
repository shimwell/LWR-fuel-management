# Deck slide 6  -> cross_sections_poisons.png  |  see README_SIMULATIONS.md
"""Why Xe-135 and Sm-149 are such strong poisons: their neutron-absorption
cross sections dwarf the U-235 fission cross section at thermal energies.

Plots (log-log) the microscopic cross sections vs neutron energy:
  Xe-135 (n,gamma) capture, Sm-149 (n,gamma) capture, U-235 (n,fission),
read straight from the ENDF/B-VIII.1 continuous-energy data.
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
import numpy as np  # noqa: E402
import openmc.data  # noqa: E402

from lwr_model import XE135_COLOR, SM149_COLOR  # noqa: E402

LIB = "/home/jon/nuclear_data/endf-b8.1-hdf5/endfb-viii.1-hdf5/neutron"
OUT_PNG = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "cross_sections_poisons.png")
THERMAL = 0.0253  # eV

SPECS = [
    ("Xe135", 102, "Xe-135  (n,$\\gamma$) capture", XE135_COLOR),
    ("Sm149", 102, "Sm-149  (n,$\\gamma$) capture", SM149_COLOR),
    ("U235", 18, "U-235  (n,fission)", "#c0392b"),
]


def get_xs(nuclide, mt):
    n = openmc.data.IncidentNeutron.from_hdf5(f"{LIB}/{nuclide}.h5")
    T = "294K" if "294K" in n.temperatures else n.temperatures[0]
    energy = n.energy[T]
    xs = n[mt].xs[T](energy)
    return energy, xs, T


def main():
    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    for nuclide, mt, label, color in SPECS:
        energy, xs, T = get_xs(nuclide, mt)
        ax.loglog(energy, xs, color=color, lw=1.6, label=label)
        val = float(np.interp(THERMAL, energy, xs))
        print(f"{nuclide} MT={mt} at {THERMAL} eV = {val:.3e} barn ({T})")
        ax.plot(THERMAL, val, "o", color=color, ms=6)
        ax.annotate(f"{val:,.0f} b" if val < 1e4 else f"{val:.1e} b",
                    xy=(THERMAL, val), xytext=(THERMAL * 2.5, val),
                    color=color, fontsize=12, va="center")

    ax.axvline(THERMAL, color="0.5", ls=":", lw=1)
    ax.text(THERMAL, 1.3e-1, "0.025 eV\n(thermal)", fontsize=12, color="0.4",
            ha="center", va="bottom")

    ax.set_xlim(1e-3, 2e7)
    ax.set_ylim(1e-1, 1e7)
    ax.set_xlabel("Neutron energy [eV]")
    ax.set_ylabel("Microscopic cross section [barn]")
    ax.set_title("Neutron cross sections: fission-product poisons vs U-235 "
                 "fission\n(ENDF/B-VIII.1)")
    ax.grid(which="both", alpha=0.25)
    ax.legend(loc="upper right", fontsize=14)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
