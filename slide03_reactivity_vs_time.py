# Deck slide 3  -> reactivity_vs_time_minimal.png  (data: lwr_depletion.py)  |  see README_SIMULATIONS.md
"""Minimal reactivity vs time plot: just the curve, nothing else."""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
import openmc.deplete  # noqa: E402

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(REPO_ROOT, "depletion_run", "depletion_results.h5")
OUT_PNG = os.path.join(REPO_ROOT, "reactivity_vs_time_minimal.png")


def main():
    results = openmc.deplete.Results(RESULTS)
    time_days, keff = results.get_keff(time_units="d")
    k = keff[:, 0]
    rho = 1e5 * (k - 1.0) / k  # pcm

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(time_days, rho, "-", color="#c0392b", lw=2)
    ax.set_xlabel("Time [days]")
    ax.set_ylabel("Reactivity [pcm]")
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
