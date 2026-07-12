# Deck slide 9  -> reactivity_vs_burnup_LRM.png  (data: lwr_depletion.py)  |  see README_SIMULATIONS.md
"""The Linear Reactivity Model: reactivity vs time, with a straight-line fit.

Once the prompt fission-product poisons (Xe-135, Sm-149) have reached
equilibrium, the lattice reactivity falls almost perfectly LINEARLY with time
(equivalently burnup, since burnup = power_density x time):

    rho(t) ~= rho0 - A * t

where rho0 is the extrapolated clean intercept and A is the reactivity loss rate
[pcm per day]. The line crosses zero at the reactivity-limited (single-batch)
cycle length t1 = rho0 / A.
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
OUT_PNG = os.path.join(REPO_ROOT, "reactivity_vs_burnup_LRM.png")
POWER_DENSITY = 30.0            # W/gHM, matches lwr_depletion.py
FIT_FROM_DAYS = 65.0           # start fit after the poison transient


def main():
    results = openmc.deplete.Results(RESULTS)
    t, keff = results.get_keff(time_units="d")
    k = keff[:, 0]
    rho = 1e5 * (k - 1.0) / k

    # Linear fit over the post-transient region.
    fit = t >= FIT_FROM_DAYS
    A_neg, rho0 = np.polyfit(t[fit], rho[fit], 1)   # rho = A_neg*t + rho0
    slope = -A_neg                                  # pcm per day (loss rate)
    t1 = rho0 / slope                               # days where rho = 0
    b1 = POWER_DENSITY / 1000.0 * t1                # equivalent discharge burnup
    poison_penalty = rho[0] - rho0                  # fresh minus fit intercept

    print(f"LRM fit (t >= {FIT_FROM_DAYS:.0f} d):")
    print(f"  rho0 (intercept) = {rho0:8.0f} pcm")
    print(f"  slope A          = {slope:8.2f} pcm per day")
    print(f"  t1 (rho=0)       = {t1:8.0f} d  (= {b1:.1f} MWd/kg)")
    print(f"  fresh rho        = {rho[0]:8.0f} pcm")
    print(f"  poison penalty   = {poison_penalty:8.0f} pcm (fresh - intercept)")

    fig, ax = plt.subplots(figsize=(9, 5.8))
    ax.axhline(0, color="0.6", lw=1, ls="--")

    # transient region shading + data
    ax.axvspan(0, FIT_FROM_DAYS, color="#3498db", alpha=0.10)
    ax.plot(t[~fit], rho[~fit], "o", color="0.55", ms=6,
            label="poison transient (excluded)")
    ax.plot(t[fit], rho[fit], "o", color="#c0392b", ms=6,
            label="depletion data (fitted)")

    # the LRM line, extended to rho = 0
    tline = np.linspace(0, t1 * 1.02, 100)
    ax.plot(tline, rho0 - slope * tline, "-", color="#c0392b", lw=2,
            label=fr"LRM: $\rho = {rho0:.0f} - {slope:.1f}\,t$")

    # annotations (kept in the empty region above the line, well separated)
    ax.plot(0, rho0, "s", color="#c0392b", ms=7)
    ax.annotate("", xy=(0, rho[0]), xytext=(0, rho0),
                arrowprops=dict(arrowstyle="<->", color="#2c3e50", lw=1.2))
    ax.annotate(f"Xe+Sm poison penalty ~ {poison_penalty:.0f} pcm",
                xy=(0, 0.5 * (rho[0] + rho0)), xytext=(140, 25700),
                fontsize=13, color="#2c3e50", va="top",
                arrowprops=dict(arrowstyle="->", color="#2c3e50", lw=1))
    ax.annotate(fr"$\rho_0 \approx {rho0:.0f}$ pcm", xy=(0, rho0),
                xytext=(140, 22200), fontsize=14, color="#c0392b",
                arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1))
    ax.plot(t1, 0, "v", color="k", ms=9)
    ax.annotate(f"reactivity-limited cycle\n$t_1 \\approx$ {t1:.0f} d "
                f"(= {b1:.0f} MWd/kg)",
                xy=(t1, 0), xytext=(t1 - 470, 4000), fontsize=13,
                arrowprops=dict(arrowstyle="->", color="k", lw=1))

    ax.set_xlabel("Time [days]")
    ax.set_ylabel(r"Reactivity  $\rho = (k_\infty-1)/k_\infty$  [pcm]")
    ax.set_title("Linear Reactivity Model: reactivity falls linearly with time")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="center right")
    ax.set_xlim(left=-20)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"\nSaved {OUT_PNG}")


if __name__ == "__main__":
    main()
