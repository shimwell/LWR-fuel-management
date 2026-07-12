# Deck slide 12 -> assembly_mesh_maps.png  |  see README_SIMULATIONS.md
"""3D LWR fuel assembly + mesh tallies: power/reactivity vs location.

Reactivity rho = (k-1)/k is a GLOBAL property of the whole core, so it cannot be
tallied per mesh cell. What CAN be mapped spatially, and is what people mean by
"reactivity vs location", is the fission / power distribution: where neutrons are
actually produced. It peaks where neutrons are least likely to leak away (centre,
mid-height) and falls off toward the edges.

Model: a bare finite 15x15 lattice of fresh UO2 pins with vacuum boundaries at
the fuel edges, radially and axially (active height ~365 cm). No water reflector
(a reflector only adds thermal power-peaking at the periphery, which distracts
from the clean leakage story; a single assembly also has no pressure vessel of
its own, that is a whole-core structure). Being a small bare assembly it leaks
heavily and is subcritical, but it cleanly shows the radial dome and axial cosine
that shape power in a real core. Solved in eigenvalue mode.

Geometry outlines on the maps are extracted from OpenMC's own geometry
rasterisation (root.plot), so they match the real fuel-rod boundaries.

Run:
  python3 lwr_assembly_mesh.py         # full run
  python3 lwr_assembly_mesh.py quick   # fast, low-statistics smoke run
  python3 lwr_assembly_mesh.py plot    # re-render from the existing statepoint
"""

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

from lwr_model import build_materials, R_FUEL, R_CLAD, PITCH  # noqa: E402

QUICK = len(sys.argv) > 1 and sys.argv[1] == "quick"
PLOT_ONLY = len(sys.argv) > 1 and sys.argv[1] == "plot"

N_PINS = 15            # lattice is N_PINS x N_PINS fuel pins
H_ACTIVE = 365.0       # active fuel height [cm] (typical PWR)
# Subdivide each pin pitch into CELLS_PER_PIN cells so the mesh resolves the
# fuel pellet from its water gap: fission then shows up only inside the rods.
CELLS_PER_PIN = 4 if QUICK else 8
NZ = 15 if QUICK else 45

RUN_DIR = os.path.join(REPO_ROOT, "assembly_run")
OUT_PNG = os.path.join(REPO_ROOT, "assembly_mesh_maps.png")

HALF = N_PINS * PITCH / 2.0   # radial half-width [cm] (bare lattice edge)
Z_HALF = H_ACTIVE / 2.0       # axial half-height (fuel only, vacuum ends)


def build_pin_universe(materials):
    fuel, clad, water = materials
    fuel_or = openmc.ZCylinder(r=R_FUEL)
    clad_or = openmc.ZCylinder(r=R_CLAD)
    return openmc.Universe(cells=[
        openmc.Cell(fill=fuel, region=-fuel_or),
        openmc.Cell(fill=clad, region=+fuel_or & -clad_or),
        openmc.Cell(fill=water, region=+clad_or),
    ])


def build_model():
    materials = build_materials()
    fuel, clad, water = materials

    pin = build_pin_universe(materials)
    water_univ = openmc.Universe(cells=[openmc.Cell(fill=water)])

    lattice = openmc.RectLattice()
    lattice.lower_left = (-HALF, -HALF)
    lattice.pitch = (PITCH, PITCH)
    lattice.universes = [[pin] * N_PINS for _ in range(N_PINS)]
    lattice.outer = water_univ

    # Bare lattice: vacuum right at the fuel edges, radially and axially.
    box = openmc.model.RectangularPrism(N_PINS * PITCH, N_PINS * PITCH,
                                        boundary_type="vacuum")
    z_top = openmc.ZPlane(H_ACTIVE / 2, boundary_type="vacuum")
    z_bot = openmc.ZPlane(-H_ACTIVE / 2, boundary_type="vacuum")
    lattice_cell = openmc.Cell(fill=lattice, region=-box & +z_bot & -z_top)
    geometry = openmc.Geometry([lattice_cell])

    settings = openmc.Settings()
    settings.run_mode = "eigenvalue"
    settings.particles = 2000 if QUICK else 100000
    settings.batches = 30 if QUICK else 120
    # Tall geometry -> high dominance ratio, so use many inactive batches (plus
    # a Shannon entropy mesh) to converge the axial fundamental mode.
    settings.inactive = 10 if QUICK else 60
    settings.temperature = {"method": "interpolation"}
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Box((-HALF, -HALF, -H_ACTIVE / 2),
                               (HALF, HALF, H_ACTIVE / 2)),
        constraints={"fissionable": True},
    )
    if not QUICK:
        ent = openmc.RegularMesh()
        ent.dimension = (1, 1, 20)
        ent.lower_left = (-HALF, -HALF, -H_ACTIVE / 2)
        ent.upper_right = (HALF, HALF, H_ACTIVE / 2)
        settings.entropy_mesh = ent

    n = N_PINS * CELLS_PER_PIN
    mesh = openmc.RegularMesh()
    mesh.dimension = (n, n, NZ)
    mesh.lower_left = (-HALF, -HALF, -Z_HALF)
    mesh.upper_right = (HALF, HALF, Z_HALF)

    rr = openmc.Tally(name="rr")
    rr.filters = [openmc.MeshFilter(mesh)]
    rr.scores = ["fission"]

    model = openmc.Model(geometry=geometry, materials=materials,
                         settings=settings, tallies=openmc.Tallies([rr]))
    return model, mesh


def score_3d(tally, score, mesh):
    """Return the (nz, ny, nx) array for one score (x fastest, z slowest)."""
    nx, ny, nz = mesh.dimension
    return tally.get_values(scores=[score]).ravel().reshape((nz, ny, nx))


def geometry_edges(root, basis, width, pixels):
    """Overlay array (RGBA) of the true geometry boundaries, from OpenMC's own
    rasterisation. Opaque black on material edges, transparent elsewhere."""
    cwd = os.getcwd()
    os.chdir(RUN_DIR)  # keep transient plot files out of the repo root
    try:
        gax = root.plot(basis=basis, origin=(0.0, 0.0, 0.0), width=width,
                        pixels=pixels, color_by="material")
        rgb = np.asarray(gax.images[0].get_array())
        extent = gax.images[0].get_extent()
        plt.close(gax.figure)
    finally:
        os.chdir(cwd)
    e = np.zeros(rgb.shape[:2], bool)
    diff_v = np.any(rgb[:-1] != rgb[1:], axis=-1)
    e[:-1] |= diff_v; e[1:] |= diff_v
    diff_h = np.any(rgb[:, :-1] != rgb[:, 1:], axis=-1)
    e[:, :-1] |= diff_h; e[:, 1:] |= diff_h
    overlay = np.zeros((*e.shape, 4))
    overlay[e, 3] = 1.0
    return overlay, extent


def main():
    os.makedirs(RUN_DIR, exist_ok=True)
    model, mesh = build_model()
    root = model.geometry.root_universe
    if PLOT_ONLY:
        import glob
        import re
        sps = glob.glob(os.path.join(RUN_DIR, "statepoint.*.h5"))
        if not sps:
            raise SystemExit("No statepoint found; run without 'plot' first.")
        # pick the statepoint with the most batches (numeric), not lexical order
        sp_path = max(sps, key=lambda p: int(re.search(r"\.(\d+)\.h5$", p).group(1)))
    else:
        sp_path = model.run(cwd=RUN_DIR, output=True)

    with openmc.StatePoint(sp_path) as sp:
        keff = sp.keff
        fiss = score_3d(sp.get_tally(name="rr"), "fission", mesh)

    rho = 1e5 * (keff.n - 1) / keff.n
    print(f"\nk_eff = {keff}  ->  rho = {rho:.0f} pcm")

    nz = mesh.dimension[2]
    zc = np.linspace(-Z_HALF, Z_HALF, nz + 1)
    zc = 0.5 * (zc[:-1] + zc[1:])

    # Enforce the model's symmetry to suppress Monte Carlo noise / source tilt.
    def d4(a):
        a = 0.25 * (a + np.rot90(a, 1) + np.rot90(a, 2) + np.rot90(a, 3))
        return 0.5 * (a + a.T)

    radial = d4(fiss.sum(axis=0))
    # pin-level peaking factor: sum the fine cells back into whole pins.
    cpp = CELLS_PER_PIN
    pin_power = radial.reshape(N_PINS, cpp, N_PINS, cpp).sum(axis=(1, 3))
    pin_peak = pin_power.max() / pin_power.mean()
    # display: normalise to the mean fuel-cell power and blank the water gaps,
    # so the fine mesh shows power sitting only in the fuel pellets.
    fuel_cells = radial > 0.02 * radial.max()
    radial_norm = np.where(fuel_cells, radial / radial[fuel_cells].mean(), np.nan)

    axial = fiss.sum(axis=(1, 2))
    axial = 0.5 * (axial + axial[::-1])
    axial_norm = axial / axial.mean()

    xz = fiss.sum(axis=1)
    xz = 0.5 * (xz + xz[::-1, :])
    xz = 0.5 * (xz + xz[:, ::-1])
    xz_cells = xz > 0.02 * xz.max()
    xz_norm = np.where(xz_cells, xz / xz[xz_cells].mean(), np.nan)

    # true geometry outlines from OpenMC
    edge_xy, ext_xy = geometry_edges(root, "xy", (2 * HALF, 2 * HALF), (600, 600))
    edge_xz, ext_xz = geometry_edges(root, "xz", (2 * HALF, 2 * Z_HALF), (400, 1000))

    fig = plt.figure(figsize=(10.5, 5.6))

    ax1 = fig.add_subplot(1, 2, 1)
    im1 = ax1.imshow(radial_norm, origin="lower",
                     extent=[-HALF, HALF, -HALF, HALF], cmap="viridis")
    ax1.imshow(edge_xy, origin="upper", extent=ext_xy, interpolation="nearest")
    ax1.set_title(f"Radial power (x-y)\npin peaking = {pin_peak:.2f}")
    ax1.set_xlabel("x [cm]"); ax1.set_ylabel("y [cm]")
    fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.04, label="relative power")

    ax2 = fig.add_subplot(1, 2, 2)
    im2 = ax2.imshow(xz_norm, origin="lower",
                     extent=[-HALF, HALF, -Z_HALF, Z_HALF],
                     cmap="viridis", aspect="auto")
    ax2.imshow(edge_xz, origin="upper", extent=ext_xz, interpolation="nearest",
               aspect="auto")
    ax2.set_title("Vertical slice power (x-z)\nwith fuel-rod outlines")
    ax2.set_xlabel("x [cm]"); ax2.set_ylabel("z [cm]")
    fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.04, label="relative power")

    fig.suptitle(
        f"Bare 3D {N_PINS}x{N_PINS} LWR assembly, {H_ACTIVE:.0f} cm active "
        f"height  |  k_eff = {keff.n:.4f} +/- {keff.s:.4f}",
        fontsize=18)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(OUT_PNG, dpi=150)
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
