# scripts/ — what each file is (2026-10-28)

Rule (same as `lammps_data_files_local/`): a notebook or script lives here while a deck in `simulations/`, a doc, or a current analysis uses it. Superseded ones are in `archive/scripts/` (open them from this folder: their relative paths assume `scripts/`).

## Shell scripts (run on the clusters unless noted)

| Script | Role |
|---|---|
| `run_lammps.sh` | **The job runner (Expanse and Pod).** Every `.batch` in `simulations/` calls it with `<folder> <dataname> <interaction> <nsteps>`: finds the deck by folder name, forwards the exported knobs as `-var`s (table in `lib/run_common.sh`), runs `mpirun lmp`, then `postprocess.sh`; with `CHAIN=1` hands over to `continue_sim.sh --chain`. `DRY_RUN=1` prints the run instead. |
| `batch_prologue.sh` | Sourced first by every `.batch`: pulls the repo and re-runs the fresh batch, sets the MPI environment, loads the modules, exports `LAMMPS_WORK_DIR`. |
| `lib/site.sh` | Site settings, one block per cluster (`CLUSTER` = expanse or pod, detected): LAMMPS binary, data / runs / scratch paths, modules, MPI environment, cores per node, `MPI_MAP_BY` (core), `WALL_MARGIN`. |
| `submit.sh` | The command `lsbatch [sbatch options] <name>.batch` (alias from `bash install.sh`): submits a batch file from any folder, found by name under `simulations/`. Plain `sbatch` on Expanse; on Pod it swaps the `#SBATCH` allocation for the batch file's `#POD` line. |
| `cluster_check.sh` | Compares `lib/site.sh` with the cluster it runs on (binary, modules, scratch, cores per node, partitions). Changes nothing. |
| `lib/run_common.sh` | Shared by the two runners: the knob table (`KNOBS`), run-dir creation, the guarded `mpirun` launch with its completion verdict, the chaining step. |
| `postprocess.sh` | Regenerates every post-run plot of a finished run directory (calls `lib/plot_*.py`); run automatically by the runners, or by hand. |
| `continue_sim.sh` | Resume a finished run, or chain a run that hit its wall-clock budget, from the simulation folder (`docs/running_simulations.md` §5e). |
| `git_sync.sh` | What `lsync` runs: pull --rebase, stage, commit, push (`docs/github_sync.md`). |
| `setup.sh` | The one-time setup, run as `bash install.sh` from the repo root. Everywhere: the `lsync` and `lsbatch` aliases, nbstripout, the input-data folder. On a cluster: what the jobs need (Pod: the conda env `lammps_analysis`, and the LAMMPS build if the binary is missing; Expanse: a check of the shared binary), then `cluster_check.sh`. Options `--no-claude`, `--no-build`. |
| `node_git_sync.sh` | Sourced by `batch_prologue.sh` and `run_lammps.sh`: serialized, fast-forward-only `git pull` on the compute node. |

## Data-file builders and converters (notebooks; converter code in `lib/`)

| Notebook | Role |
|---|---|
| `data_file_generator.ipynb` (was `slab_with_support.ipynb` until 2026-10-28) | Finite gel block in a bath for `slab_with_support`: a knob cell only — `NETWORK = "tetrahedral" | "rot45" | "random"` (aligned diamond lattice, the lattice turned 45° about y, or the rot45 block re-wired into a random f = 4 network by bond switching) and the block / bath sizes; the code is `lib/data_file_generator.py` (`build()`, `generate_gel_slab()`, `verify_network_isotropy()`). Current gels: `tall_rho04_nowalls`, `_rot45`, `_random`. |
| `slab_with_support_periodic.ipynb` | The x/y-periodic slab — the reference 14000002 state comes from it. Knobs only since 2026-11-02: `NETWORK = "tetrahedral" | "rot45" | "random"` (`rot45` since 2026-11-07); the code is `lib/periodic_data_file_generator.py` (`build()`, `generate_gel_slab_periodic()`, CLI `--network random --output <file>`). The random build re-wires the lattice by bond switching periodic across x/y (`data_file_generator.www_bond_switch(periodic=...)`) and prints the isotropy report; current file `slab_support_periodic_5beads_tall_rho04_random`. |
| `lib/build_beads_sweep.py` (**script, no notebook**, 2026-11-03) | The beads-per-chain sweep of the periodic random slab: one file per N (10, 15, 20, 30) at the 5-bead slab's physical size, cells and `pre_swell` derived from the expected equilibrium mesh a_eq(N) = 4.82 ((N-1)/4)^0.59, strands laid as random walks (`chain_placement='walk'`, new knob of `periodic_data_file_generator.py`). `--dry-run` prints the knobs; writes to `~/Documents/lammps_data/input_data/` by default. `--network rot45` (2026-11-07): the same driver for the periodic rot45 lattice slab, the standard gel (5 and 15 beads, ~48 σ box, 15 % taller: `slab_support_periodic_<N>beads_tall_rho04_rot45.data`). |
| `slab_two_pistons_periodic.ipynb` | Equilibrated periodic slab → two-piston (feed / permeate) file for `uniaxial_*` (and the archived periodic shear deck). Converters write no `.info.json` sidecar or png since 2026-10-28 (`--png` draws one on request). |
| `lib/add_more_plates_to_gel.py` (**script, no notebook**: run it from a terminal, see `docs/building_data_files.md`) | Equilibrated isolated gel → load plates by `layout` + two wet pistons: `six_plates` for `isotropic_compression`, `x_plates` (the two grip plates) for the isolated-gel `simple_shear`, `z_plates` / `no_plates` for future decks (layouts 2026-10-14). |
| `pure_solvent.ipynb`, `pure_polymer.ipynb` | Pure-phase boxes for the `pure_solvent` / `pure_polymer` pressure sweeps. |

## Analysis notebooks (code in `lib/`)

| Notebook | Role |
|---|---|
| `uniaxial_compression_single.ipynb`, `uniaxial_compression_sweep.ipynb` | Two-piston compression: one level / whole sweep (M, G, D_c, κ; the trusted D_c is the unload's: `uniaxial_compression_single.batch`, and every level of `uniaxial_compression_sweep.batch`). |
| `uniaxial_permeation_single.ipynb` | Two-piston permeation: D_c and M from the polymer displacement, κ from the velocity-controlled and frozen stages, and their reconciliation (κ = D_c/M). |
| `simple_shear_single.ipynb`, `simple_shear_sweep.ipynb` | Shear G for the isolated-gel `simple_shear_iso` (`DECK`; the archived `simple_shear_plates` and periodic two-piston runs still load). D_c and κ come from each level's **unload** (deck Phase 2c, 2026-10-28), not from the hold. |
| `isotropic_compression_single.ipynb`, `isotropic_compression_sweep.ipynb` | Bulk modulus K from the `isotropic_compression` hold and D_m = (K/M) D_c, κ = D_m/K from its free re-swelling unload (2026-10-28). |
| `chain_length_comparison.ipynb` (2026-11-03) | The beads-per-strand sweep: the equilibration traces of `simulations/chain_length_testing` (Rg, thickness, box, where the Rg-plateau halt fired) and the compression observables (M, G, φ_s) of every N against N with fitted power laws; code in `lib/chain_length.py` (`sync_equilibration` pulls each N's volume_data traces + `log.lammps` from Expanse into `flow_data_local/raw_data/chain_length/<run dir>/` in one login), the compression runs loaded through `lib/compare.py`. |
| `manuscript_figures.ipynb` | The figures being prepared for the paper, each editable in its cell (`lib/manuscript.py`: text, fonts, size, limits, legends; global settings at the top). Formerly `cross_deck_comparison.ipynb`; its D_c(φ_s), κ(φ_s) and EOS figures are at the end. |
| `error_analysis.ipynb` | Statistical-inefficiency plots (Allen and Tildesley Fig. 8.2) for the series behind the reported numbers, one figure per deck (`lib/errors.py`). |
| `calibration_analysis.ipynb` | φ_f calibration / PMV sweep (`lib/calib_sweep.py`; `calibration/` holds one λ table and summary figure per network, and `CALIBRATION_JSON` in `lib/volfrac.py` names the one the notebooks apply). |

## Folders

`lib/` all Python (analysis modules, converters, plotters — see `docs/repository_layout.md`); `tests/` deck linter, fixtures, plot and notebook smoke tests; `calibration/` the calibration outputs the notebooks read.

Moved out on 2026-10-11: the Pod and Bridges-2 runners (with every `*_pod.batch` / `*_bridges.batch` and the Pod benchmarks) → `../archive/pod_bridges/`; the LAMMPS build script and its log → `../lammps_build/`; the one-piston analysis notebooks (`uniaxial_compression_one_pist{,_single,_sweep}`, `uniaxial_permeation_one_pist`), the walled / angled / isolate / split / add_plates builders and `run_analysis_notebook.sh` → `../archive/scripts/`.

**Batch files (2026-11-08):** every simulation folder keeps `<folder>_single.batch` and, where there is a sweep, `<folder>_sweep.batch` (`run_lammps.sh` keys on the folder, not the batch name). A batch is its `#SBATCH` header, `source "$HOME/Documents/lammps_work/scripts/batch_prologue.sh"`, a short description, `FOLDER` / `DATANAME` / `INTERACTION` / `NSTEPS`, the exported knobs and the `run_lammps.sh` call; all production batches request 6 nodes x 128 x 1 (allocation benchmark, 2026-11-07). Older batches are in `archive/simulations/` with a note in `archive/README.md`.
