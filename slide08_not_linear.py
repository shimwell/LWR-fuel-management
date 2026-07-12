# Deck slide 8  -> reactivity_causes.png  (data: lwr_depletion.py)  |  see README_SIMULATIONS.md
"""Unshuffled (single-batch) core: show WHY reactivity is not a straight line.

Two departures from linearity, both from the physics:
  1. a fast poison dip at the start  (Xe-135 + Sm-149 build up to equilibrium),
  2. a gentle upward bow later        (Pu-239 bred from U-238 props reactivity up,
                                        so the slope shallows).

Top panel: reactivity vs time, with a straight line fit to the early burn
(~65-400 days) extrapolated forward. The data falls BELOW at the start (poison)
and rises ABOVE later (plutonium) - i.e. it is not straight.
Bottom panel: the responsible nuclides vs time.

Reads the pin-cell depletion results (single batch, infinite lattice).
"""

import os
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
import numpy as np  # noqa: E402
import openmc.deplete  # noqa: E402

from lwr_model import XE135_COLOR, SM149_COLOR  # noqa: E402

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.join(REPO_ROOT, "depletion_run")
OUT_PNG = os.path.join(REPO_ROOT, "reactivity_causes.png")


def fuel_id():
    root = ET.parse(os.path.join(RUN, "materials.xml")).getroot()
    return [m.get("id") for m in root.findall("material")
            if m.get("name") == "UO2 fuel"][0]


def main():
    r = openmc.deplete.Results(os.path.join(RUN, "depletion_results.h5"))
    fid = fuel_id()
    t, keff = r.get_keff(time_units="d")
    rho = 1e5 * (keff[:, 0] - 1) / keff[:, 0]

    def atoms(nuc):
        return r.get_atoms(fid, nuc)[1]
    u235, pu239 = atoms("U235"), atoms("Pu239")
    xe, sm = atoms("Xe135"), atoms("Sm149")

    # straight line fit to the early-burn window (days), extrapolated across
    win = (t >= 65.0) & (t <= 400.0)
    slope, icpt = np.polyfit(t[win], rho[win], 1)
    line = icpt + slope * t

    fig, (axA, axB) = plt.subplots(2, 1, figsize=(9, 8.4), sharex=True,
                                   gridspec_kw={"height_ratios": [1.5, 1]})

    # --- Panel A: reactivity vs time ---
    axA.axhline(0, color="0.6", lw=1, ls="--")
    axA.plot(t, line, "--", color="0.45", lw=1.8,
             label="straight line (early-burn slope, extrapolated)")
    axA.plot(t, rho, "o-", color="#c0392b", ms=5, lw=1.6,
             label="actual reactivity (single batch)")

    axA.axvspan(0, 65.0, color="#3498db", alpha=0.10)
    axA.annotate("(1) Xe-135 + Sm-149 poisons build up\n"
                 "     -> fast drop, not linear",
                 xy=(20, rho[3]), xytext=(120, rho[0] - 0.10 * rho[0]),
                 fontsize=13, color="#1f618d",
                 arrowprops=dict(arrowstyle="->", color="#1f618d", lw=1))
    ihi = -3
    axA.annotate("(2) Pu-239 bred from U-238 props reactivity up\n"
                 "     -> data above the line, slope shallows",
                 xy=(t[ihi], rho[ihi]),
                 xytext=(t[ihi] - 670, rho[ihi] + 0.28 * rho[0]),
                 fontsize=13, color="#117a65",
                 arrowprops=dict(arrowstyle="->", color="#117a65", lw=1))
    axA.set_ylabel(r"Reactivity  $\rho=(k_\infty-1)/k_\infty$  [pcm]")
    axA.set_title("Unshuffled single batch: reactivity is NOT a straight line")
    axA.grid(True, alpha=0.3)
    axA.legend(loc="lower left", fontsize=13)

    # --- Panel B: the drivers ---
    axB.plot(t, 100 * u235 / u235[0], "-", color="#c0392b", lw=2,
             label="U-235 remaining [% of initial]")
    axB.plot(t, 100 * pu239 / u235[0], "-", color="#2980b9", lw=2,
             label="Pu-239 bred [% of initial U-235]")
    axB.set_ylabel("actinides [%]", color="#333333")
    axB.set_ylim(bottom=0)

    axP = axB.twinx()
    axP.plot(t, 100 * xe / xe.max(), "-", color=XE135_COLOR, lw=2,
             label="Xe-135 [% of own equil.]")
    axP.plot(t, 100 * sm / sm.max(), "--", color=SM149_COLOR, lw=2,
             label="Sm-149 [% of own equil.]")
    axP.set_ylabel("poison [% of own equilibrium]", color="#6c3483")
    axP.tick_params(axis="y", colors="#6c3483")
    axP.set_ylim(0, 110)

    axB.axvspan(0, 65.0, color="#3498db", alpha=0.10)
    axB.set_xlabel("Time [days]")
    axB.grid(True, alpha=0.3)
    h1, l1 = axB.get_legend_handles_labels()
    h2, l2 = axP.get_legend_handles_labels()
    axB.legend(h1 + h2, l1 + l2, loc="center right", fontsize=12)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"early-burn slope = {slope:.1f} pcm/day; "
          f"at end, data is {rho[-1] - line[-1]:+.0f} pcm above the line")
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
