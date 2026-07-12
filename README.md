# In-core fuel management in LWRs: the Linear Reactivity Model

A short, simulation-backed mini-lecture on the basic principles of in-core fuel
management in conventional large Light Water Reactors, built up from a single
fuel pin and focused on the **Linear Reactivity Model (LRM)** as a practical
design tool for target burnup, refuelling cycle length and reactivity control.

Every slide is evidenced by an OpenMC Monte Carlo simulation or by ENDF/B-VIII.1
nuclear data. The talk lives in `slides.md` (Marp); each figure is produced by a
small, self-contained `slideNN_*.py` script.

## The story

The deck (18 content slides + summary) builds up in three acts:

1. **What reactivity is and why it falls** (slides 1-8): a fresh UO2 pin has a
   large excess reactivity (k_inf = 1.36, ~+26,000 pcm) that drains away, fast
   from fission-product poisons (Xe-135, Sm-149) and slowly from fuel burnup
   (U-235 consumed, plutonium bred). A single batch is not a straight line.
2. **The Linear Reactivity Model** (slide 9): drop the startup transient and the
   reactivity falls almost linearly, rho(t) ~= rho0 - A t.
3. **Managing the fuel** (slides 10-18): soluble-boron control, spatial power
   shape, shuffling, fresh-fuel reload, the equilibrium sawtooth, and finally
   the LRM used as a design tool (number of batches and enrichment set the
   discharge burnup, cycle length and beginning-of-cycle control margin).

## Repository layout

| Path | What it is |
|---|---|
| `slides.md` | The Marp deck (with speaker notes as `<!-- NOTES -->` comments) |
| `slides.pdf` | Rendered deck |
| `README_SIMULATIONS.md` | Slide -> script -> figure map and run order |
| `lwr_model.py` | Shared pin-cell model + materials (nuclear-data paths set here) |
| `lwr_depletion.py` | Runs the single-pin depletion -> `depletion_run/` (data source for many slides) |
| `plot_style.py` | Shared matplotlib style (presentation-readable fonts) |
| `slide02_geometry.py` ... `slide18_lrm_design.py` | One script per slide figure |
| `extra_reactivity_annotated.py` | Alternative annotated reactivity-vs-time plot (not in the deck) |
| `*.png` | Generated figures used by the slides |
| `*_run/` | OpenMC working directories (depletion results, statepoints) |
| `results_archive/` | Protected copies of the key results (see its `MANIFEST.md`) |

## Requirements

- Python >= 3.9 with **OpenMC 0.15.3**, `numpy`, `scipy`, `matplotlib`.
- **ENDF/B-VIII.1** continuous-energy cross sections and a PWR depletion chain
  (`chain_endfb71_pwr.xml`). The paths are set at the top of `lwr_model.py` via
  `openmc.config`; edit them to point at your own data.
- The `openmc` executable must be on `PATH` for the scripts that call
  `model.run()` (eigenvalue solves): geometry, boron, mesh. The depletion runs
  use OpenMC's in-process library, so they do not need it.
- `marp-cli` (`marp`) to render the deck.

## Reproduce

```bash
# activate an environment that has OpenMC + matplotlib, e.g.
source /path/to/openmc-venv/bin/activate

python lwr_depletion.py          # once: makes depletion_run/depletion_results.h5

# per-slide figures (see README_SIMULATIONS.md for the full list / order)
python slide02_geometry.py
python slide03_reactivity_vs_time.py
python slide04_poison_buildup.py
python slide05_fission_yields.py
python slide06_cross_sections.py
python slide07_fuel_inventory.py
python slide08_not_linear.py
python slide09_lrm.py
python slide10_boron_letdown.py
python slide11_geometry_3d.py
python slide12_assembly_mesh.py
python slide13_shuffle.py         # N_SWAP=1 then set 9 and rerun
python slide16_reload.py
python slide17_sawtooth.py
python slide18_lrm_design.py

# render the deck (PDF, or --html / --pptx)
marp slides.md --pdf --allow-local-files -o slides.pdf
```

The eigenvalue/depletion scripts (`slide10`, `slide12`, `slide13`, `slide16`)
also accept a `plot` argument that re-renders the figure from saved results
without re-running the simulation, and a `quick` argument for a fast, low
statistics smoke run.

## Key results (from the minimal model)

| Quantity | Value |
|---|---|
| Fresh pin-cell k_inf | 1.36 (rho ~ +26,000 pcm) |
| Equilibrium Xe-135 + Sm-149 penalty | ~3,400 pcm |
| LRM intercept rho0 / slope A | ~23,000 pcm / ~21 pcm per day (712 pcm per MWd/kg) |
| Single-batch discharge burnup B1 | ~32 MWd/kgHM (~1076 days) |
| 3-batch discharge burnup / cycle length | ~48 MWd/kgHM / ~540 days |
| Fresh-fuel reload step (most-burnt third) | ~+22,000 pcm (lasting) |

These land in a realistic range for a large PWR (3-4 batches, ~50 MWd/kg,
18-24 month cycles).

## Caveats

This is a deliberately minimal model for teaching, not a design calculation. The
pin cell is an infinite lattice (k_inf); the finite assembly used for the
spatial, shuffle and reload demos is a small bare block, so it leaks heavily and
is subcritical (the reactivity *step* is the point, not the absolute level). A
real core is large and near-critical.

## License

See `LICENSE`.
