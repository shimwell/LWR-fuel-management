# Deck slide 17 -> reactivity_sawtooth.png  (data: lwr_depletion.py)  |  see README_SIMULATIONS.md
"""The equilibrium cycle: multi-batch reactivity sawtooth (from the LRM).

Using the Linear Reactivity Model fitted to the single-pin depletion,
rho(age) = rho0 - A * age, model an n-batch core: n equal fuel batches at
different ages share the core. The core reactivity is their average. Each cycle
it declines to zero (refuel point); the oldest batch is then discharged and
replaced by fresh fuel, so the core reactivity jumps back up. Starting from an
all-fresh core, successive cycles converge to a repeating EQUILIBRIUM sawtooth.

Multi-batch loading (n > 1) trades a smaller per-cycle swing for a higher
discharge burnup: discharge age = n/(n+1) * 2 * (single-batch life).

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
OUT_PNG = os.path.join(REPO_ROOT, "reactivity_sawtooth.png")
FIT_FROM_DAYS = 65.0
N_BATCH = 3
N_RELOADS = 7
DT = 2.0            # days per step


def lrm_fit():
    """rho0 [pcm] and A [pcm/day] from a straight-line fit to the depletion."""
    r = openmc.deplete.Results(RESULTS)
    t, keff = r.get_keff(time_units="d")
    k = keff[:, 0]
    rho = 1e5 * (k - 1.0) / k
    fit = t >= FIT_FROM_DAYS
    A_neg, rho0 = np.polyfit(t[fit], rho[fit], 1)
    return rho0, -A_neg


def simulate(rho0, A, n):
    """Cycle-by-cycle n-batch core; return time, core reactivity, slot ages."""
    ages = [0.0] * n           # all batches fresh at t = 0
    t = 0.0
    ts, rc, slots = [], [], []
    reloads = []
    n_rel = 0
    while n_rel < N_RELOADS:
        core = rho0 - A * np.mean(ages)
        ts.append(t); rc.append(core); slots.append(list(ages))
        if core <= 0.0:                       # end of cycle -> refuel
            reloads.append(t)
            j = int(np.argmax(ages))          # discharge the oldest batch
            ages[j] = 0.0
            n_rel += 1
            ts.append(t); rc.append(rho0 - A * np.mean(ages)); slots.append(list(ages))
        else:
            t += DT
            ages = [a + DT for a in ages]
    return np.array(ts), np.array(rc), np.array(slots), reloads


def main():
    rho0, A = lrm_fit()
    T1 = rho0 / A                              # single-batch life [days]
    ts, rc, slots, reloads = simulate(rho0, A, N_BATCH)

    # equilibrium cycle length and discharge age (LRM result)
    Tc_eq = T1 / N_BATCH * 2.0 * N_BATCH / (N_BATCH + 1) / 1.0  # = 2 T1/(n+1)
    Tc_eq = 2.0 * T1 / (N_BATCH + 1)
    disch = N_BATCH * Tc_eq                     # residence to discharge

    print(f"LRM: rho0={rho0:.0f} pcm, A={A:.2f} pcm/day, single-batch life "
          f"T1={T1:.0f} d")
    print(f"{N_BATCH}-batch: equilibrium cycle {Tc_eq:.0f} d, discharge age "
          f"{disch:.0f} d (= {disch/T1:.2f} x single-batch)")

    fig, ax = plt.subplots(figsize=(10, 5.6))
    ax.axhline(0, color="0.6", lw=1, ls="--")

    # faint per-batch reactivity lines (each batch declines, resets at reload)
    for i in range(N_BATCH):
        ax.plot(ts, rho0 - A * slots[:, i], "-", color="0.75", lw=1, zorder=1)
    ax.plot([], [], "-", color="0.75", lw=1, label="individual batches")

    # the core-average sawtooth
    ax.plot(ts, rc, "-", color="#c0392b", lw=2.2, zorder=3,
            label=f"core average ({N_BATCH} batches)")

    for i, tr in enumerate(reloads):
        ax.axvline(tr, color="#1f77b4", ls=":", lw=1,
                   label="refuel (discharge oldest, add fresh)" if i == 0 else None)

    # mark first cycle vs equilibrium
    ax.annotate("first cycle:\nall-fresh core", xy=(T1 * 0.5, rho0 * 0.55),
                xytext=(T1 * 0.05, rho0 * 0.72), fontsize=13, color="#2c3e50")
    ax.annotate(f"equilibrium cycle\n~{Tc_eq:.0f} d, repeats",
                xy=(reloads[-2], 0), xytext=(reloads[-2] - 1.6 * Tc_eq,
                rho0 * 0.42), fontsize=13, color="#2c3e50",
                arrowprops=dict(arrowstyle="->", color="#2c3e50", lw=1))

    ax.set_xlabel("Time [days]")
    ax.set_ylabel(r"Reactivity  $\rho$  [pcm]")
    ax.set_title(f"Equilibrium cycle: {N_BATCH}-batch reactivity sawtooth (LRM)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=13)
    ax.set_ylim(-13000, rho0 * 1.05)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
