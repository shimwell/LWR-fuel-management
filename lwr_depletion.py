"""Run a depletion (burnup) simulation on the minimal LWR pin-cell model.

Depletion couples a Monte Carlo transport solve (for the neutron flux and
reaction rates) with a Bateman solve (for how the nuclide inventory evolves
under that flux) over a sequence of time steps. At each step OpenMC recomputes
k_inf, so we get k (and therefore reactivity) as a function of burnup time.

Outputs land in ./depletion_run/ (statepoints + depletion_results.h5).
"""

import glob
import os
import sys

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, REPO_ROOT)

import openmc.deplete  # noqa: E402
from lwr_model import build_model, POWER_DENSITY, CHAIN_FILE  # noqa: E402


def _clean_run_dir():
    """Remove stale OpenMC artifacts so a fresh run cannot pick up old inputs.

    In particular a leftover ``model.xml`` takes precedence over the separate
    geometry/materials/settings XML the operator writes, which would silently
    run with the wrong settings.
    """
    patterns = [
        "model.xml", "settings.xml", "geometry.xml", "materials.xml",
        "tallies.xml", "plots.xml", "summary.h5", "depletion_results.h5",
        "statepoint*.h5", "openmc_simulation_n*.h5",
    ]
    for pattern in patterns:
        for path in glob.glob(pattern):
            os.remove(path)

# Time steps in days. Short steps early to resolve the Xe-135 / Sm-149 buildup
# transient (equilibrium reached in ~2 days), then longer steps across the
# cycle. Total ~1059 d -> ~32 MWd/kgHM at 30 W/gHM.
TIMESTEPS = [0.5, 0.5, 1, 2, 4, 7, 14, 30, 60, 90, 120, 150, 180, 200, 200]


def main():
    run_dir = os.path.join(REPO_ROOT, "depletion_run")
    os.makedirs(run_dir, exist_ok=True)
    os.chdir(run_dir)
    _clean_run_dir()

    model = build_model()
    operator = openmc.deplete.CoupledOperator(model, chain_file=CHAIN_FILE)

    integrator = openmc.deplete.PredictorIntegrator(
        operator,
        TIMESTEPS,
        power_density=POWER_DENSITY,
        timestep_units="d",
    )

    total_days = sum(TIMESTEPS)
    print(f"Depletion: {len(TIMESTEPS)} steps, {total_days:.0f} d, "
          f"~{POWER_DENSITY / 1000 * total_days:.1f} MWd/kgHM at "
          f"{POWER_DENSITY} W/gHM")
    integrator.integrate()
    print("Done. Results in depletion_run/depletion_results.h5")


if __name__ == "__main__":
    main()
