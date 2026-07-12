"""Plot reactivity vs time from the LWR depletion results.

Reactivity rho = (k - 1) / k, reported in pcm (1 pcm = 1e-5). We expect a
non-linear decline: a fast early drop as Xe-135 and Sm-149 poisons reach
equilibrium (first ~2 days), then a slow decline driven by U-235 depletion and
cumulative fission-product buildup.
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import openmc.deplete  # noqa: E402

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(REPO_ROOT, "depletion_run", "depletion_results.h5")
OUT_PNG = os.path.join(REPO_ROOT, "reactivity_vs_time.png")
POWER_DENSITY = 30.0  # W/gHM, must match lwr_depletion.py


def main():
    results = openmc.deplete.Results(RESULTS)
    time_days, keff = results.get_keff(time_units="d")
    k = keff[:, 0]
    k_std = keff[:, 1]

    # rho in pcm and its 1-sigma uncertainty (propagated from k).
    rho = 1e5 * (k - 1.0) / k
    rho_std = 1e5 * k_std / k**2
    burnup = POWER_DENSITY / 1000.0 * time_days  # MWd/kgHM

    print(f"{'time [d]':>10} {'burnup':>10} {'k_inf':>16} {'rho [pcm]':>14}")
    for t, bu, kv, ks, r in zip(time_days, burnup, k, k_std, rho):
        print(f"{t:10.2f} {bu:10.2f} {kv:8.4f}+/-{ks:6.4f} {r:14.0f}")

    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.axhline(0.0, color="0.6", lw=1, ls="--", zorder=0)  # rho = 0 (critical)
    ax.errorbar(time_days, rho, yerr=rho_std, fmt="o-", color="#c0392b",
                ms=5, lw=1.6, capsize=3, label=r"$\rho = (k_\infty-1)/k_\infty$")

    # Annotate the two physical regimes.
    ax.axvspan(0, 3, color="#3498db", alpha=0.10, zorder=0)
    ax.annotate("Xe-135 / Sm-149\nbuildup transient",
                xy=(2, rho[3]), xytext=(35, rho[0] - 0.18 * (rho[0] - rho[-1])),
                fontsize=9, color="#2c3e50",
                arrowprops=dict(arrowstyle="->", color="#2c3e50", lw=1))
    ax.annotate("U-235 depletion +\nfission-product buildup",
                xy=(time_days[-3], rho[-3]),
                xytext=(time_days[-1] * 0.60, 0.72 * rho[0]),
                fontsize=9, color="#2c3e50", ha="center",
                arrowprops=dict(arrowstyle="->", color="#2c3e50", lw=1))

    ax.set_xlabel("Time [days]")
    ax.set_ylabel("Reactivity  $\\rho$  [pcm]")
    ax.set_title("Minimal LWR pin cell: reactivity vs time (depletion)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right")

    # Inset: zoom on the first ~15 days to show the fast poison-buildup dip
    # (Xe-135 + Sm-149 reaching equilibrium) that is compressed on the main axis.
    early = time_days <= 15.0
    axins = ax.inset_axes([0.12, 0.13, 0.40, 0.40])
    axins.errorbar(time_days[early], rho[early], yerr=rho_std[early],
                   fmt="o-", color="#2980b9", ms=4, lw=1.4, capsize=2)
    axins.set_title("First 15 days: prompt poison buildup", fontsize=8.5)
    axins.set_xlabel("Time [days]", fontsize=8)
    axins.set_ylabel(r"$\rho$ [pcm]", fontsize=8)
    axins.tick_params(labelsize=7.5)
    axins.grid(True, alpha=0.3)

    # Twin top axis showing burnup.
    secax = ax.secondary_xaxis(
        "top",
        functions=(lambda d: POWER_DENSITY / 1000.0 * d,
                   lambda b: b * 1000.0 / POWER_DENSITY),
    )
    secax.set_xlabel("Burnup [MWd/kgHM]")

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"\nSaved {OUT_PNG}")


if __name__ == "__main__":
    main()
