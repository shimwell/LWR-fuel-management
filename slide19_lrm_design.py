# Deck slide 19 -> reactivity_design.png  (data: lwr_depletion.py)  |  see README_SIMULATIONS.md
"""Using the LRM as a fuel-management design tool.

From the Linear Reactivity Model fitted to the single-pin depletion
(rho(B) = rho0 - A*B, single-batch discharge B1 = rho0/A), the standard
n-batch results follow analytically and let you design a cycle to meet the
three classic objectives:

  target discharge burnup   Bn   = B1 * 2n/(n+1)          (fuel utilisation)
  refuelling cycle length   Tn   = T1 * 2/(n+1)           (how often to refuel)
  reactivity to control     rho_BOC = 2*rho0/(n+1)        (BOC excess, hold-down)

More batches -> more burnup and less BOC excess to control, but shorter cycles
(refuel more often). Enrichment sets rho0 / B1, so it scales all three.

Analytical (no new transport); reads the LRM slope/intercept from the depletion.
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
import numpy as np  # noqa: E402
import openmc.deplete  # noqa: E402

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(REPO_ROOT, "depletion_run", "depletion_results.h5")
OUT_PNG = os.path.join(REPO_ROOT, "reactivity_design.png")
FIT_FROM_DAYS = 65.0
POWER_DENSITY = 30.0            # W/gHM
N_MAX = 6                       # batches to show


def lrm_fit():
    r = openmc.deplete.Results(RESULTS)
    t, keff = r.get_keff(time_units="d")
    k = keff[:, 0]
    rho = 1e5 * (k - 1.0) / k
    fit = t >= FIT_FROM_DAYS
    A_neg, rho0 = np.polyfit(t[fit], rho[fit], 1)   # per day
    A_day = -A_neg
    return rho0, A_day


def main():
    rho0, A_day = lrm_fit()
    T1 = rho0 / A_day                          # single-batch life [days]
    B1 = POWER_DENSITY / 1000.0 * T1           # single-batch burnup [MWd/kg]

    n = np.arange(1, N_MAX + 1)
    Bn = B1 * 2 * n / (n + 1)                   # discharge burnup [MWd/kg]
    Tn = T1 * 2 / (n + 1)                        # cycle length [days]
    rho_boc = 2 * rho0 / (n + 1)                 # BOC excess reactivity [pcm]

    print(f"LRM: rho0={rho0:.0f} pcm, B1={B1:.1f} MWd/kg, T1={T1:.0f} d")
    for i, nn in enumerate(n):
        print(f"  n={nn}: Bn={Bn[i]:5.1f} MWd/kg  Tn={Tn[i]:5.0f} d  "
              f"rho_BOC={rho_boc[i]:6.0f} pcm")

    fig, (axA, axB) = plt.subplots(2, 1, figsize=(7.8, 8.2), sharex=True)

    # --- Panel A: discharge burnup (bars) + cycle length (line) ---
    axA.bar(n, Bn, width=0.55, color="#c0392b", alpha=0.85,
            label="discharge burnup $B_n$")
    axA.axhline(2 * B1, color="#c0392b", ls=":", lw=1)
    axA.text(0.7, 2 * B1, "limit $2B_1$", va="bottom", ha="left",
             color="#c0392b", fontsize=12)
    axA.set_ylabel("Discharge burnup [MWd/kgHM]", color="#c0392b")
    axA.tick_params(axis="y", colors="#c0392b")

    axT = axA.twinx()
    axT.plot(n, Tn, "o-", color="#1f77b4", lw=2, ms=6,
             label="cycle length $T_n$")
    axT.set_ylabel("Cycle length [days]", color="#1f77b4")
    axT.tick_params(axis="y", colors="#1f77b4")
    axT.set_ylim(bottom=0)
    axA.set_title("Fuel utilisation vs refuelling frequency")
    h1, l1 = axA.get_legend_handles_labels()
    h2, l2 = axT.get_legend_handles_labels()
    axA.legend(h1 + h2, l1 + l2, loc="center right", fontsize=13)

    # --- Panel B: BOC excess reactivity to control ---
    axB.plot(n, rho_boc, "s-", color="#7d3c98", lw=2, ms=6)
    axB.set_ylabel("BOC excess reactivity [pcm]", color="#7d3c98")
    axB.tick_params(axis="y", colors="#7d3c98")
    axB.set_ylim(bottom=0)
    axB.set_xlabel("Number of fuel batches  n")
    axB.set_title("Reactivity to hold down at start of cycle")
    axB.grid(True, alpha=0.3)

    # highlight the typical 3-batch PWR choice on both panels
    for ax in (axA, axB):
        ax.axvspan(2.6, 3.4, color="0.85", alpha=0.6, zorder=0)
    axB.annotate("typical PWR\n(3-4 batches)", xy=(3, rho_boc[2]),
                 xytext=(3.4, rho_boc[2] + 0.28 * rho0), fontsize=12,
                 color="0.3")

    axA.set_xticks(n)
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
