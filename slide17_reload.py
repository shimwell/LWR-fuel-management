# Deck slide 17 -> reactivity_reload.png  |  see README_SIMULATIONS.md
"""Fuel reload: deplete, replace the most-burnt rods with FRESH fuel, continue.

Same finite 21x21 bare assembly as the shuffle (slide13_shuffle.py). Here, at
the halfway point, the N_RELOAD most-burnt rods (least U-235) are REPLACED with
brand-new 4% UO2 (a batch reload), instead of being rearranged. Because fresh
fuel adds new fissile material (not just relocated), the reactivity steps up and
STAYS up - the lasting boost that starts each new cycle, in contrast to the
shuffle whose rearrangement decayed back.

Run:
  python3 slide17_reload.py         # full run
  python3 slide17_reload.py quick   # fast, low-statistics smoke run
  python3 slide17_reload.py plot    # re-render from saved results
"""

import glob
import math
import os
import sys

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, REPO_ROOT)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
import numpy as np  # noqa: E402
import openmc  # noqa: E402
import openmc.deplete  # noqa: E402

from lwr_model import (build_materials, R_FUEL, R_CLAD, PITCH,  # noqa: E402
                       POWER_DENSITY, ENRICHMENT, CHAIN_FILE)

QUICK = len(sys.argv) > 1 and sys.argv[1] == "quick"
PLOT_ONLY = len(sys.argv) > 1 and sys.argv[1] == "plot"

NP = 21                              # NP x NP lattice of fuel pins
FUEL_VOLUME = math.pi * R_FUEL**2    # per cm of pin
N_RELOAD = (NP * NP) // 3            # reload the most-burnt third (3-batch style)

if QUICK:
    NP = 7
    N_RELOAD = (NP * NP) // 3
    PHASE1_STEPS = [1.0, 20.0, 80.0]
    PHASE2_STEPS = [5.0, 95.0]
else:
    PHASE1_STEPS = [0.5, 2.0, 10.0, 130.0, 157.5]        # ~300 d
    PHASE2_STEPS = [1.0, 4.0, 15.0, 130.0, 150.0]        # ~300 d, fine early

RUN_BASE = os.path.join(REPO_ROOT, "reload_run")
OUT_PNG = os.path.join(REPO_ROOT, "reactivity_reload.png")

# shared, non-depleting structural materials
_base = build_materials()
CLAD, WATER = _base[1], _base[2]


def make_fuels(n):
    fuels = []
    for i in range(n):
        f = openmc.Material(name=f"fuel_{i}")
        f.add_element("U", 1.0, enrichment=ENRICHMENT)
        f.add_element("O", 2.0)
        f.set_density("g/cm3", 10.4)
        f.temperature = 900.0
        f.depletable = True
        f.volume = FUEL_VOLUME
        fuels.append(f)
    return fuels


def _pin_universe(fuel, clad, water):
    fo = openmc.ZCylinder(r=R_FUEL)
    co = openmc.ZCylinder(r=R_CLAD)
    return openmc.Universe(cells=[
        openmc.Cell(fill=fuel, region=-fo),
        openmc.Cell(fill=clad, region=+fo & -co),
        openmc.Cell(fill=water, region=+co),
    ])


def build_model(fuels, clad, water):
    pins = [_pin_universe(f, clad, water) for f in fuels]
    lattice = openmc.RectLattice()
    lattice.lower_left = (-NP * PITCH / 2, -NP * PITCH / 2)
    lattice.pitch = (PITCH, PITCH)
    lattice.universes = [pins[r * NP:(r + 1) * NP] for r in range(NP)]
    box = openmc.model.RectangularPrism(NP * PITCH, NP * PITCH,
                                        boundary_type="vacuum")
    geometry = openmc.Geometry([openmc.Cell(fill=lattice, region=-box)])

    settings = openmc.Settings()
    settings.run_mode = "eigenvalue"
    settings.particles = 2000 if QUICK else 8000
    settings.batches = 30 if QUICK else 50
    settings.inactive = 10 if QUICK else 20
    settings.temperature = {"method": "interpolation"}
    hl = NP * PITCH / 2
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Box((-hl, -hl, -0.5), (hl, hl, 0.5)),
        constraints={"fissionable": True})

    return openmc.Model(geometry=geometry,
                        materials=openmc.Materials(fuels + [clad, water]),
                        settings=settings)


def deplete_phase(model, timesteps, run_dir):
    os.makedirs(run_dir, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(run_dir)
    try:
        for pat in ["model.xml", "materials.xml", "geometry.xml", "settings.xml",
                    "depletion_results.h5", "summary.h5"]:
            if os.path.exists(pat):
                os.remove(pat)
        for f in glob.glob("openmc_simulation_n*.h5"):
            os.remove(f)
        operator = openmc.deplete.CoupledOperator(model, chain_file=CHAIN_FILE)
        openmc.deplete.PredictorIntegrator(
            operator, timesteps, power_density=POWER_DENSITY,
            timestep_units="d").integrate()
        results = openmc.deplete.Results(
            os.path.join(run_dir, "depletion_results.h5"))
        n = len(results.get_keff()[0])
        end_materials = results.export_to_materials(n - 1)
    finally:
        os.chdir(cwd)
    return results, end_materials


def u235_density(mat):
    return mat.get_nuclide_atom_densities().get("U235", 0.0)


def main():
    p1dir = os.path.join(RUN_BASE, "phase1")
    p2dir = os.path.join(RUN_BASE, "phase2")

    if PLOT_ONLY:
        res1 = openmc.deplete.Results(os.path.join(p1dir, "depletion_results.h5"))
        res2 = openmc.deplete.Results(os.path.join(p2dir, "depletion_results.h5"))
        plot(res1, res2, sum(PHASE1_STEPS))
        return

    fuels = make_fuels(NP * NP)
    print(f"Phase 1: deplete {NP}x{NP} bare assembly for "
          f"{sum(PHASE1_STEPS):.0f} d")
    res1, end = deplete_phase(build_model(fuels, CLAD, WATER), PHASE1_STEPS, p1dir)

    by_id = {m.id: m for m in end}
    fuel_end = [by_id[f.id] for f in fuels]
    for m in fuel_end:
        m.depletable = True
        m.volume = FUEL_VOLUME
        m.temperature = 900.0

    # identify the most-burnt rods (least U-235) and REPLACE them with fresh fuel
    u = np.array([u235_density(m) for m in fuel_end])
    most_burnt = np.argsort(u)[:N_RELOAD]
    fresh = make_fuels(N_RELOAD)
    fuel2 = list(fuel_end)
    for pos, newfuel in zip(most_burnt, fresh):
        fuel2[pos] = newfuel
    print(f"Reload: replaced {N_RELOAD} most-burnt rods (of {NP*NP}) with fresh "
          f"fuel\nPhase 2: deplete for {sum(PHASE2_STEPS):.0f} d")
    res2, _ = deplete_phase(build_model(fuel2, CLAD, WATER), PHASE2_STEPS, p2dir)

    plot(res1, res2, sum(PHASE1_STEPS))


def _rho(res, t_offset):
    t, keff = res.get_keff(time_units="d")
    k = keff[:, 0]
    rho = 1e5 * (k - 1.0) / k
    rho_s = 1e5 * keff[:, 1] / k**2
    return t + t_offset, rho, rho_s, k


def plot(res1, res2, t_half):
    t1, r1, s1, k1 = _rho(res1, 0.0)
    t2, r2, s2, k2 = _rho(res2, t_half)
    step = r2[0] - r1[-1]

    fig, ax = plt.subplots(figsize=(9.8, 5.8))
    ax.errorbar(t1, r1, yerr=s1, fmt="o-", color="#c0392b", ms=4, capsize=3,
                label="phase 1 (before reload)")
    ax.errorbar(t2, r2, yerr=s2, fmt="s-", color="#2980b9", ms=4, capsize=3,
                label="phase 2 (after reload)")

    # extrapolate the pre-reload trend to show the boost is lasting, not transient
    trend = t1 >= 60.0
    m, c = np.polyfit(t1[trend], r1[trend], 1)
    tx = np.array([t1[trend][0], t2[-1]])
    ax.plot(tx, m * tx + c, ":", color="0.5", lw=1.6,
            label="pre-reload trend (extrapolated)")

    ax.axvline(t_half, color="0.5", ls="--", lw=1)
    ax.plot([t_half, t_half], [r1[-1], r2[0]], "-", color="k", lw=1.6)
    # single-line step label to the right of the jump, below the title and
    # above the phase-2 curve (clear of both)
    ax.annotate(f"step {step:+.0f} pcm (lasting)",
                xy=(t_half, r2[0]), xytext=(t_half + 45, r2[0] - 4000),
                fontsize=13, color="#2c3e50", ha="left",
                arrowprops=dict(arrowstyle="->", color="#2c3e50", lw=1))

    ax.set_xlabel("Time [days]")
    ax.set_ylabel(r"Reactivity  $\rho = (k_{eff}-1)/k_{eff}$  [pcm]")
    ax.set_title(f"Fuel reload ({NP}x{NP}, most-burnt third replaced with "
                 "fresh fuel)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower left")

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"\nk before reload = {k1[-1]:.4f}, after = {k2[0]:.4f}")
    print(f"step at reload = {step:+.0f} pcm")
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
