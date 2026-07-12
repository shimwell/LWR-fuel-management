# Deck slide 10 -> boron_letdown.png  (data: lwr_depletion.py)  |  see README_SIMULATIONS.md
"""Critical boron letdown: how operators hold the reactor at k = 1 over a cycle.

Fresh fuel has a big reactivity excess (k_inf ~ 1.36). A real reactor cancels
that excess with negative reactivity so the NET is zero (critical). One way is
soluble boron in the water. Here, at each burnup step we take the depleted fuel
composition (from the pin-cell depletion) and find the boron concentration (ppm)
in the moderator that brings k back to 1.0.

The result is the classic "boron letdown curve": lots of boron at the start (to
hold down the fresh excess), falling ~linearly with burnup (mirroring the LRM),
reaching ~zero at end of cycle -> no hold-down left -> time to refuel.

Method: for each step, run the pin cell at several boron ppm, fit k vs ppm, and
solve for k = 1.  Reads depletion_run/ (lwr_depletion.py must have run).
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
import numpy as np  # noqa: E402
import openmc  # noqa: E402
import openmc.deplete  # noqa: E402

# importing lwr_model sets openmc.config cross sections + chain and geometry
from lwr_model import R_FUEL, R_CLAD, PITCH, build_materials  # noqa: E402

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
DEPL = os.path.join(REPO_ROOT, "depletion_run")
RUN = os.path.join(REPO_ROOT, "boron_run")
OUT_PNG = os.path.join(REPO_ROOT, "boron_letdown.png")
RESULTS_NPZ = os.path.join(RUN, "boron_results.npz")
POWER_DENSITY = 30.0

# "plot" mode re-renders the figure from saved results (no eigenvalue reruns).
PLOT_ONLY = len(sys.argv) > 1 and sys.argv[1] == "plot"

STEP_IDX = [0, 3, 6, 9, 12, 14, 15]
PPM_GRID = [0.0, 2500.0, 5000.0]
# Depleted fuel carries hundreds of trace nuclides; each fresh eigenvalue run
# reloads all their cross sections. Drop nuclides below this atom density
# (atom/b-cm) to speed up the runs (negligible reactivity effect).
PRUNE_THRESHOLD = 1e-9

# water mass fractions (H2O): 11.19% H, 88.81% O
WH, WO = 0.11190, 0.88810


def borated_water(ppm):
    w_b = ppm * 1e-6
    m = openmc.Material(name=f"water_{ppm:.0f}ppm")
    m.add_element("H", (1 - w_b) * WH, "wo")
    m.add_element("O", (1 - w_b) * WO, "wo")
    if w_b > 0:
        m.add_element("B", w_b, "wo")
    m.set_density("g/cm3", 0.712)
    m.add_s_alpha_beta("c_H_in_H2O")
    m.temperature = 600.0
    return m


def build_pincell(fuel, clad, ppm):
    water = borated_water(ppm)
    fuel_or = openmc.ZCylinder(r=R_FUEL)
    clad_or = openmc.ZCylinder(r=R_CLAD)
    box = openmc.model.RectangularPrism(PITCH, PITCH, boundary_type="reflective")
    cells = [openmc.Cell(fill=fuel, region=-fuel_or),
             openmc.Cell(fill=clad, region=+fuel_or & -clad_or),
             openmc.Cell(fill=water, region=+clad_or & -box)]
    geom = openmc.Geometry(cells)

    s = openmc.Settings()
    s.run_mode = "eigenvalue"
    s.particles = 4000
    s.batches = 50
    s.inactive = 15
    s.temperature = {"method": "interpolation"}
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-R_FUEL, -R_FUEL, -0.5), (R_FUEL, R_FUEL, 0.5)),
        constraints={"fissionable": True})
    s.output = {"tallies": False}
    return openmc.Model(geometry=geom,
                        materials=openmc.Materials([fuel, clad, water]),
                        settings=s)


def critical_ppm(ppm, k):
    """Fit k vs ppm (quadratic) and solve for k = 1; return (ppm*, worth)."""
    ppm = np.array(ppm); k = np.array(k)
    a, b, c = np.polyfit(ppm, k, 2)
    roots = np.roots([a, b, c - 1.0])
    real = [r.real for r in roots if abs(r.imag) < 1e-6 and r.real >= 0]
    p = min(real) if real else np.nan
    worth = (2 * a * p + b) * 1e5 if np.isfinite(p) else np.nan  # pcm/ppm (~k=1)
    return p, worth, (a, b, c)


def compute():
    """Run the criticality searches and save results to RESULTS_NPZ."""
    os.makedirs(RUN, exist_ok=True)
    clad = build_materials()[1]

    # extract depleted fuel compositions (needs materials.xml in DEPL)
    cwd = os.getcwd(); os.chdir(DEPL)
    results = openmc.deplete.Results("depletion_results.h5")
    times, _ = results.get_keff(time_units="d")
    fuels = {}
    for i in STEP_IDX:
        mats = results.export_to_materials(i)
        f = [m for m in mats if m.name == "UO2 fuel"][0]
        f.temperature = 900.0
        dens = f.get_nuclide_atom_densities()
        for name, d in dens.items():
            if d < PRUNE_THRESHOLD:
                f.remove_nuclide(name)
        fuels[i] = f
        print(f"  step {i}: kept {len(f.nuclides)} nuclides "
              f"(of {len(dens)}) above {PRUNE_THRESHOLD:g} atom/b-cm")
    os.chdir(cwd)

    os.chdir(RUN)
    bu, ppm_c, k0, worth = [], [], [], []
    for i in STEP_IDX:
        b = POWER_DENSITY / 1000.0 * times[i]
        ks = []
        for ppm in PPM_GRID:
            model = build_pincell(fuels[i], clad, ppm)
            sp = model.run(output=False)
            with openmc.StatePoint(sp) as st:
                ks.append(st.keff.n)
        p, w, _ = critical_ppm(PPM_GRID, ks)
        bu.append(b); ppm_c.append(p); k0.append(ks[0]); worth.append(w)
        print(f"t={times[i]:7.1f}d  bu={b:5.2f}  k(0ppm)={ks[0]:.3f}  "
              f"crit_boron={p:6.0f} ppm  worth={w:.1f} pcm/ppm")
    os.chdir(cwd)

    np.savez(RESULTS_NPZ, bu=bu, ppm_c=ppm_c, k0=k0, worth=worth)
    print(f"Saved results to {RESULTS_NPZ}")


def noboron_reactivity():
    """Full fuel-alone reactivity curve (no boron) from the depletion, in pcm."""
    cwd = os.getcwd(); os.chdir(DEPL)
    results = openmc.deplete.Results("depletion_results.h5")
    times, keff = results.get_keff(time_units="d")
    os.chdir(cwd)
    k = keff[:, 0]
    rho = 1e5 * (k - 1.0) / k
    bu = POWER_DENSITY / 1000.0 * times
    return bu, rho


def plot():
    d = np.load(RESULTS_NPZ)
    bu_b, ppm_c = d["bu"], d["ppm_c"]
    bu, rho = noboron_reactivity()

    fig, (axR, axB) = plt.subplots(2, 1, figsize=(7.5, 8.4), sharex=True)

    # --- Panel A: reactivity, fuel alone vs held critical by boron ---
    axR.axhline(0, color="0.6", lw=1, ls="--")
    axR.plot(bu, rho, "o-", color="#c0392b", ms=4, lw=1.8,
             label="fuel alone (no boron)")
    axR.plot([bu.min(), bu.max()], [0, 0], "s-", color="#1f77b4", ms=5, lw=2,
             label="with critical boron (net)")
    axR.fill_between(bu, 0, rho, color="#c0392b", alpha=0.10)
    imid = len(bu) // 2
    axR.annotate("boron cancels this\nexcess -> net rho = 0",
                 xy=(bu[imid], rho[imid] * 0.5),
                 xytext=(bu[imid] + 2, rho[imid] * 0.9), fontsize=13,
                 color="#154360",
                 arrowprops=dict(arrowstyle="->", color="#154360", lw=1))
    axR.set_ylabel(r"Reactivity  $\rho$  [pcm]")
    axR.grid(True, alpha=0.3)
    axR.legend(loc="upper right", fontsize=13)

    # --- Panel B: boron letdown ---
    axB.plot(bu_b, ppm_c, "o-", color="#1f77b4", ms=6, lw=2)
    axB.fill_between(bu_b, 0, ppm_c, color="#1f77b4", alpha=0.10)
    axB.axhline(0, color="0.6", lw=1, ls="--")
    axB.annotate("start of cycle:\nmost boron", xy=(bu_b[0], ppm_c[0]),
                 xytext=(bu_b[0] + 3, ppm_c[0] * 0.7), fontsize=13,
                 color="#154360",
                 arrowprops=dict(arrowstyle="->", color="#154360", lw=1))
    axB.annotate("end of cycle:\nboron ~ 0 -> refuel", xy=(bu_b[-1], ppm_c[-1]),
                 xytext=(bu_b[-1] - 15, max(ppm_c) * 0.32), fontsize=13,
                 color="#7b241c",
                 arrowprops=dict(arrowstyle="->", color="#7b241c", lw=1))
    axB.set_xlabel("Burnup [MWd/kgHM]")
    axB.set_ylabel("Critical boron [ppm]")
    axB.grid(True, alpha=0.3)
    axB.set_ylim(bottom=0)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"BOC boron = {ppm_c[0]:.0f} ppm; fuel-alone rho: "
          f"{rho[0]:.0f} -> {rho[-1]:.0f} pcm")
    print(f"Saved {OUT_PNG}")


def main():
    if not PLOT_ONLY:
        compute()
    plot()


if __name__ == "__main__":
    main()
