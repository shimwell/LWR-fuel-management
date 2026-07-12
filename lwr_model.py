"""Minimal fission LWR core model (OpenMC).

This is a single UO2 fuel pin cell with reflective boundaries. In reactor
physics an infinitely repeating pin cell is the standard "minimal core" model:
the reflective boundaries make the single pin behave like one cell in an
infinite lattice, so its multiplication factor is the infinite-lattice k_inf.
It is the simplest geometry that still captures the real depletion physics we
care about (U-235 burnup, Xe-135 poisoning, cumulative fission product buildup).

Geometry: Westinghouse 17x17 style PWR pin dimensions.
"""

import math
import openmc

# --- Nuclear data (found on this machine) -------------------------------------
# Full ENDF/B-VIII.1 continuous-energy library + a thermal-spectrum (PWR)
# depletion chain. Set here so the model is self-contained and reproducible.
CROSS_SECTIONS = "/home/jon/nuclear_data/endf-b8.1-hdf5/endfb-viii.1-hdf5/cross_sections.xml"
CHAIN_FILE = "/home/jon/openmc_data/src/openmc_data/depletion/chain_endfb71_pwr.xml"

openmc.config["cross_sections"] = CROSS_SECTIONS
openmc.config["chain_file"] = CHAIN_FILE

# --- Operating point ----------------------------------------------------------
# Specific power typical of a PWR. Burnup [MWd/kgHM] = POWER_DENSITY/1000 * days.
POWER_DENSITY = 30.0  # W per gram of initial heavy metal
ENRICHMENT = 4.0      # wt% U-235

# --- Pin geometry [cm] --------------------------------------------------------
R_FUEL = 0.4096       # fuel pellet outer radius
R_CLAD = 0.4750       # cladding outer radius
PITCH = 1.26          # square lattice pitch
PIN_HEIGHT = 1.0      # arbitrary; geometry is effectively 2D (infinite in z)

# --- Plot colors (kept consistent across every figure) ------------------------
# The two fission-product poisons always use these colors so they are
# recognisable from one slide to the next.
XE135_COLOR = "#7d3c98"   # purple
SM149_COLOR = "#e67e22"   # orange


def build_materials():
    """UO2 fuel, Zircaloy-4 clad, borated-free light water moderator."""
    fuel = openmc.Material(name="UO2 fuel")
    fuel.add_element("U", 1.0, enrichment=ENRICHMENT)
    fuel.add_element("O", 2.0)
    fuel.set_density("g/cm3", 10.4)
    fuel.temperature = 900.0
    # Depletion needs the fuel flagged depletable and its volume set so the
    # code can convert densities to absolute atom counts for power normalization.
    fuel.depletable = True
    fuel.volume = math.pi * R_FUEL**2 * PIN_HEIGHT

    clad = openmc.Material(name="Zircaloy-4")
    clad.add_element("Zr", 0.9823, "wo")
    clad.add_element("Sn", 0.0145, "wo")
    clad.add_element("Fe", 0.0021, "wo")
    clad.add_element("Cr", 0.0010, "wo")
    clad.set_density("g/cm3", 6.55)
    clad.temperature = 600.0

    water = openmc.Material(name="water")
    water.add_element("H", 2.0)
    water.add_element("O", 1.0)
    water.set_density("g/cm3", 0.712)  # hot, ~pressurized liquid water
    water.add_s_alpha_beta("c_H_in_H2O")
    water.temperature = 600.0

    return openmc.Materials([fuel, clad, water])


def build_model():
    """Assemble the pin-cell OpenMC model."""
    materials = build_materials()
    fuel, clad, water = materials

    fuel_or = openmc.ZCylinder(r=R_FUEL)
    clad_or = openmc.ZCylinder(r=R_CLAD)
    box = openmc.model.RectangularPrism(PITCH, PITCH, boundary_type="reflective")

    fuel_cell = openmc.Cell(name="fuel", fill=fuel, region=-fuel_or)
    clad_cell = openmc.Cell(name="clad", fill=clad, region=+fuel_or & -clad_or)
    water_cell = openmc.Cell(name="water", fill=water, region=+clad_or & -box)
    geometry = openmc.Geometry([fuel_cell, clad_cell, water_cell])

    settings = openmc.Settings()
    settings.run_mode = "eigenvalue"
    # High enough active neutron count (30 active batches x 5000 = 150k) that the
    # per-step k uncertainty (~120-170 pcm) is small vs the real reactivity
    # changes, giving a smooth reactivity-vs-time curve.
    settings.particles = 5000
    settings.batches = 50
    settings.inactive = 20
    settings.temperature = {"method": "interpolation"}
    # Start the fission source inside the fuel to speed source convergence.
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Box(
            (-R_FUEL, -R_FUEL, -PIN_HEIGHT / 2),
            (R_FUEL, R_FUEL, PIN_HEIGHT / 2),
        ),
        constraints={"fissionable": True},
    )
    settings.output = {"tallies": False}

    return openmc.Model(geometry=geometry, materials=materials, settings=settings)


if __name__ == "__main__":
    # Smoke test: a single quick eigenvalue solve to validate the model.
    # Run inside a dedicated subdir so its XML/statepoints never collide with
    # the depletion run's working directory (OpenMC prefers a stray model.xml).
    import os

    os.makedirs("smoke_test", exist_ok=True)
    os.chdir("smoke_test")
    model = build_model()
    model.settings.particles = 500
    model.settings.batches = 30
    model.settings.inactive = 10
    sp_path = model.run(output=True)
    with openmc.StatePoint(sp_path) as sp:
        print(f"\nSMOKE TEST k_inf = {sp.keff}")
