# Deck slides 13-16 (maps + reactivity, 1-rod and 9-rod) -> reactivity_shuffle.png (N_SWAP=1), reactivity_shuffle_9rod.png (N_SWAP=9)  |  see README_SIMULATIONS.md
"""Minimal fuel shuffle: deplete, relocate the most/least burnt rods, continue.

A finite NP x NP lattice of fresh UO2 pins with vacuum boundaries (no reflector,
no reflective boundaries). A larger lattice leaks less, so k is higher, and the
vacuum edges give a centre-to-edge flux gradient: the centre pins burn fastest,
the corners slowest. Each pin is its own depletable material. Infinite in z.

Halfway through we "shuffle": the N_SWAP most-burnt rods (least U-235, near the
centre) swap lattice positions with the N_SWAP least-burnt rods (most U-235,
corners), then depletion continues. Moving less-burnt (more fissile) fuel into
the high-importance centre nudges reactivity up, giving a step at the shuffle.
Swapping more rods (larger N_SWAP) gives a bigger step.

Run:
  python3 lwr_shuffle.py         # full run
  python3 lwr_shuffle.py quick   # fast, low-statistics smoke run
  python3 lwr_shuffle.py plot    # re-render reactivity plot from saved results
  python3 lwr_shuffle.py map     # re-render burnup map from saved results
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
import matplotlib.colors as mcolors  # noqa: E402
from matplotlib.patches import Circle  # noqa: E402
import numpy as np  # noqa: E402
import openmc  # noqa: E402
import openmc.deplete  # noqa: E402

from lwr_model import (build_materials, R_FUEL, R_CLAD, PITCH,  # noqa: E402
                       POWER_DENSITY, ENRICHMENT, CHAIN_FILE)

QUICK = len(sys.argv) > 1 and sys.argv[1] == "quick"
PLOT_ONLY = len(sys.argv) > 1 and sys.argv[1] == "plot"
MAP = len(sys.argv) > 1 and sys.argv[1] == "map"

NP = 21                              # NP x NP lattice of fuel pins
N_SWAP = 9                           # number of rods swapped at the shuffle
FUEL_VOLUME = math.pi * R_FUEL**2    # per cm of pin

if QUICK:
    NP = 7
    N_SWAP = 3
    PHASE1_STEPS = [1.0, 20.0, 80.0]
    PHASE2_STEPS = [5.0, 95.0]
else:
    PHASE1_STEPS = [0.5, 2.0, 10.0, 130.0, 157.5]        # ~300 d
    PHASE2_STEPS = [1.0, 4.0, 15.0, 130.0, 150.0]        # ~300 d, fine early

# distinct run dir / outputs per swap size so results are not clobbered
_TAG = "1rod" if N_SWAP == 1 else f"{N_SWAP}rod"
RUN_BASE = os.path.join(REPO_ROOT,
                        "shuffle_run" if N_SWAP == 1 else f"shuffle_run_{N_SWAP}")
OUT_PNG = os.path.join(REPO_ROOT, "reactivity_shuffle.png" if N_SWAP == 1
                       else f"reactivity_shuffle_{_TAG}.png")
OUT_MAP = os.path.join(REPO_ROOT, "shuffle_burnup_map.png" if N_SWAP == 1
                       else f"shuffle_burnup_map_{_TAG}.png")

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


def rowcol(pos):
    return pos // NP, pos % NP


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
    settings.particles = 2000 if QUICK else 10000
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


def _rod_u235(res1, phase1_dir, fuels):
    """Per-rod U-235 density at end of phase 1, in lattice-position order."""
    cwd = os.getcwd()
    os.chdir(phase1_dir)
    try:
        end = res1.export_to_materials(len(res1.get_keff()[0]) - 1)
    finally:
        os.chdir(cwd)
    by_id = {m.id: m for m in end}
    return np.array([u235_density(by_id[f.id]) for f in fuels]), by_id


def swap_sets(u):
    """Return (most_burnt_positions, least_burnt_positions) of size N_SWAP."""
    order = np.argsort(u)                 # ascending U-235: [0] = most burnt
    return order[:N_SWAP], order[-N_SWAP:][::-1]


def main():
    p1dir = os.path.join(RUN_BASE, "phase1")
    p2dir = os.path.join(RUN_BASE, "phase2")

    if PLOT_ONLY or MAP:
        res1 = openmc.deplete.Results(os.path.join(p1dir, "depletion_results.h5"))
        u, _ = _rod_u235(res1, p1dir, make_fuels(NP * NP))
        most, least = swap_sets(u)
        if MAP:
            plot_burnup_map(u, most, least)
        else:
            res2 = openmc.deplete.Results(
                os.path.join(p2dir, "depletion_results.h5"))
            plot(res1, res2, sum(PHASE1_STEPS), most, least)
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

    u = np.array([u235_density(m) for m in fuel_end])
    most, least = swap_sets(u)
    print(f"burnup spread = {100 * (u.max() - u.min()) / u.max():.1f}% in U-235")
    print(f"swapping {N_SWAP} most-burnt rods {list(most)}\n"
          f"     with {N_SWAP} least-burnt rods {list(least)}")

    # SHUFFLE: swap the two sets of lattice positions (pairwise)
    fuel2 = list(fuel_end)
    for a, b in zip(most, least):
        fuel2[a], fuel2[b] = fuel2[b], fuel2[a]

    print(f"Phase 2: after shuffle, deplete for {sum(PHASE2_STEPS):.0f} d")
    res2, _ = deplete_phase(build_model(fuel2, CLAD, WATER), PHASE2_STEPS, p2dir)

    plot(res1, res2, sum(PHASE1_STEPS), most, least)
    plot_burnup_map(u, most, least)


def plot_burnup_map(u_end, most, least):
    fuels = make_fuels(NP * NP)
    u_fresh = fuels[0].get_nuclide_atom_densities()["U235"]
    consumed = (1.0 - u_end / u_fresh) * 100.0  # % U-235 burned, per rod

    def xy(pos):
        r, c = rowcol(pos)
        return (c - (NP - 1) / 2) * PITCH, (r - (NP - 1) / 2) * PITCH

    norm = mcolors.Normalize(vmin=consumed.min(), vmax=consumed.max())
    cmap = plt.cm.inferno
    fig, ax = plt.subplots(figsize=(7.8, 7.2))
    for pos in range(NP * NP):
        x, y = xy(pos)
        ax.add_patch(Circle((x, y), R_FUEL, facecolor=cmap(norm(consumed[pos])),
                            edgecolor="0.4", lw=0.2))

    for pos in most:
        x, y = xy(pos)
        ax.add_patch(Circle((x, y), 0.72, fill=False, edgecolor="#00e5ff", lw=2.4))
    for pos in least:
        x, y = xy(pos)
        ax.add_patch(Circle((x, y), 0.72, fill=False, edgecolor="#39ff14", lw=2.4))
    # legend proxies
    ax.plot([], [], "o", mfc="none", mec="#00e5ff", mew=2.4, ms=12,
            label=f"{N_SWAP} most burnt -> corners")
    ax.plot([], [], "o", mfc="none", mec="#39ff14", mew=2.4, ms=12,
            label=f"{N_SWAP} least burnt -> centre")

    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    fig.colorbar(sm, ax=ax, fraction=0.046, pad=0.04, label="U-235 consumed [%]")
    lim = NP * PITCH / 2
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_aspect("equal"); ax.set_facecolor("0.15")
    ax.set_title(f"Fuel shuffle map: {NP}x{NP} assembly after "
                 f"{sum(PHASE1_STEPS):.0f} d\n({N_SWAP} highlighted rods per group "
                 "swap centre<->corner)")
    ax.set_xlabel("x [cm]"); ax.set_ylabel("y [cm]")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2,
              frameon=False, fontsize=13)
    fig.tight_layout()
    fig.savefig(OUT_MAP, dpi=150, bbox_inches="tight")
    print(f"burnup range: {consumed.min():.1f}% to {consumed.max():.1f}%")
    print(f"Saved {OUT_MAP}")


def _rho(res, t_offset):
    t, keff = res.get_keff(time_units="d")
    k = keff[:, 0]
    rho = 1e5 * (k - 1.0) / k
    rho_s = 1e5 * keff[:, 1] / k**2
    return t + t_offset, rho, rho_s, k


def plot(res1, res2, t_half, most, least):
    t1, r1, s1, k1 = _rho(res1, 0.0)
    t2, r2, s2, k2 = _rho(res2, t_half)
    step = r2[0] - r1[-1]

    fig, ax = plt.subplots(figsize=(9.8, 5.8))
    ax.errorbar(t1, r1, yerr=s1, fmt="o-", color="#c0392b", ms=4, capsize=3,
                label="phase 1 (before shuffle)")
    ax.errorbar(t2, r2, yerr=s2, fmt="s-", color="#2980b9", ms=4, capsize=3,
                label="phase 2 (after shuffle)")

    ax.axvline(t_half, color="0.5", ls="--", lw=1, label="shuffle")
    ax.plot([t_half, t_half], [r1[-1], r2[0]], ":", color="k", lw=1.6)
    # (the step is quantified in the zoom inset title, so no top annotation here)

    ax.set_xlabel("Time [days]")
    ax.set_ylabel(r"Reactivity  $\rho = (k_{eff}-1)/k_{eff}$  [pcm]")
    ax.set_title(f"Fuel shuffle ({NP}x{NP}, {N_SWAP} rods swapped): "
                 "reactivity step at reload")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right")

    # zoomed inset (lower-left) showing the step and its early evolution
    axins = ax.inset_axes([0.09, 0.12, 0.35, 0.30])
    n2 = min(5, len(t2))
    axins.errorbar(t1[-2:], r1[-2:], yerr=s1[-2:], fmt="o-", color="#c0392b",
                   ms=4, capsize=3)
    axins.errorbar(t2[:n2], r2[:n2], yerr=s2[:n2], fmt="s-", color="#2980b9",
                   ms=4, capsize=3)
    axins.axvline(t_half, color="0.5", ls="--", lw=1)
    axins.plot([t_half, t_half], [r1[-1], r2[0]], ":", color="k", lw=1.6)
    axins.set_xlim(t_half - 15, t2[n2 - 1] + 5)
    axins.set_title(f"zoom: step = {step:+.0f} pcm", fontsize=12)
    axins.tick_params(labelsize=7.5)
    axins.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"\nk before shuffle = {k1[-1]:.4f}, after = {k2[0]:.4f}")
    print(f"step at shuffle = {step:+.0f} pcm")
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
