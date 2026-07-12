# LWR reactivity presentation: simulations

Each slide in `slides.md` is produced by one script here. Scripts are named
`slideNN_*.py` in deck order. Two shared engines are used by several slides.

**Environment.** Use the OpenMC virtual environment (openmc 0.15.3, matplotlib,
scipy). The `openmc` executable must be on PATH for scripts that call
`model.run()` (eigenvalue solves), so activate the venv:

```bash
source /home/jon/yamc-org/yamc-verification/.venv/bin/activate
```

(A bare `python3` may resolve to a pyenv shim without OpenMC; if you do not
activate, prefix commands with the venv path and prepend its `bin/` to PATH.)

Nuclear data (set inside `lwr_model.py`): ENDF/B-VIII.1 cross sections +
`chain_endfb71_pwr.xml` depletion chain.

## Shared engines (run first)

| script | role |
|---|---|
| `lwr_model.py` | The pin-cell model + materials (UO2 4%/Zr/water). Imported by the geometry, boron, mesh and shuffle scripts. Not a slide itself. |
| `lwr_depletion.py` | Runs the single-pin depletion -> `depletion_run/depletion_results.h5`. This is the data source for slides 4, 5, 8, 9, 10, 11. **Run this once before those slides.** |

## Per-slide scripts (deck order)

| slide | script | figure | needs |
|---|---|---|---|
| 2  | `slide02_geometry.py`        | `geometry_plots.png`            | lwr_model |
| 3  | `slide03_reactivity_vs_time.py` | `reactivity_vs_time_minimal.png` | depletion data |
| 4  | `slide04_poison_buildup.py`  | `poison_atoms_vs_time.png`      | depletion data |
| 5  | `slide05_fission_yields.py`  | `fission_yields_poisons.png`    | chain data |
| 6  | `slide06_cross_sections.py`  | `cross_sections_poisons.png`    | XS data |
| 7  | `slide07_fuel_inventory.py`  | `fuel_inventory_vs_burnup.png`  | depletion data |
| 8  | `slide08_not_linear.py`      | `reactivity_causes.png`         | depletion data |
| 9  | `slide09_lrm.py`             | `reactivity_vs_burnup_LRM.png`  | depletion data |
| 10 | `slide10_boron_letdown.py`   | `boron_letdown.png`             | depletion data + eigenvalue |
| 11 | `slide11_geometry_3d.py`     | `geometry_3d.png`               | lwr_model |
| 12 | `slide12_assembly_mesh.py`   | `assembly_mesh_maps.png`        | eigenvalue |
| 13 | `slide13_shuffle.py`         | `reactivity_shuffle.png`  (N_SWAP=1) | depletion |
| 14 | `slide13_shuffle.py`         | `reactivity_shuffle_9rod.png` (N_SWAP=9) | depletion |
| 16 | `slide16_reload.py`          | `reactivity_reload.png`         | depletion |
| 17 | `slide17_sawtooth.py`        | `reactivity_sawtooth.png`       | LRM fit (analytical) |
| 18 | `slide18_lrm_design.py`     | `reactivity_design.png`         | LRM fit (analytical) |

`slide13_shuffle.py` also has modes: `plot` (re-render reactivity plot) and
`map` (burnup map). Set `N_SWAP` at the top for 1-rod vs 9-rod.
`slide12_assembly_mesh.py` has a `plot` mode and a `quick` mode.

`extra_reactivity_annotated.py` is an alternative (annotated + inset) version of
the slide-3 reactivity-vs-time plot; not used in the deck.

## Typical run order

```bash
source /home/jon/yamc-org/yamc-verification/.venv/bin/activate
python lwr_depletion.py            # once: makes depletion_run/depletion_results.h5
python slide02_geometry.py
python slide03_reactivity_vs_time.py
python slide04_poison_buildup.py
python slide05_fission_yields.py
python slide06_cross_sections.py
python slide07_fuel_inventory.py
python slide08_not_linear.py
python slide09_lrm.py
python slide10_boron_letdown.py    # eigenvalue searches; needs openmc on PATH
python slide11_geometry_3d.py
python slide12_assembly_mesh.py
python slide13_shuffle.py          # N_SWAP=1 then set 9 and rerun
python slide16_reload.py           # deplete, replace burnt rods with fresh, continue
python slide17_sawtooth.py       # analytical LRM sawtooth (needs depletion_results.h5)
python slide18_lrm_design.py     # analytical LRM design curves (needs depletion_results.h5)
```

Result files (`.h5`) from the main runs are archived under `results_archive/`
(see its `MANIFEST.md`).

Render the deck: `marp slides.md --pdf` (or `--html`).
