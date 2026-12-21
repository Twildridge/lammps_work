# calibration_sweep — calibrated solvent volume-fraction pipeline

**Supersedes `volmix_sweep` (archived in `lammps_work/archive/`).** This sweep
measures partial molecular volumes and the Voronoi→thermodynamic calibration
λ(φ_p, P) from homogeneous periodic-gel NPT runs; ΔV_mix(P) over the full
pressure range is a by-product with fit-based error bars.

## The math

Thermodynamic solvent volume fraction (the one Flory–Rehner, Π, K(φ_p), D_c
are written in):

    φ_f = N_f v̄_f / V,    v̄_f = (∂V/∂N_f)_{T,P,N_p}

Euler (V extensive in N_f, N_p at fixed T,P):

    V = N_f v̄_f + N_p v̄_p   →   φ_p = 1 − φ_f exactly; no dry-reference
                                  volume; v̄_p by closure, never fit separately.

Per pressure, the analysis fits a cubic of V/N in X = N_f/N (N = N_f + N_p)
across the composition grid and differentiates analytically:

    v̄_f = ∂V/∂N_f |_P = q(X) + (1 − X) q'(X),      V/N = q(X)
    φ_f^th(N_f, P) = ∂ln⟨V⟩/∂ln N_f |_P = v̄_f N_f / V
    v̄_p = (V − N_f v̄_f)/N_p                         (Euler closure)

The same boxes get a Python-side Voronoi pass (`scripts/lib/volfrac.py`, the
identical code path as production analysis):

    φ_f^vor = Σ_{i∈solvent} v_i^voro / V

Calibration, one quadratic per sweep pressure with the exact anchor λ(0,P)=1
(reservoir bins are NEVER shifted); a and b are interpolated linearly in P:

    λ(φ_p, P) = 1 + a(P)φ_p + b(P)φ_p²

ΔV_mix at scale = 1 (per-loading pure-solvent companions hold EXACTLY the
mixed box's atoms; polymer companion once per P):

    ΔV_mix(N_f, P) = ⟨V_mix⟩ − ⟨V_sol(N_f)⟩ − ⟨V_pol⟩

## The grids

All grids/counts are variables at the top of `calibration_sweep.sh` — nothing
is buried, nothing is hard-coded in any `.lmp` (fully `-var` driven via
`run_lammps.sh`).

| Variable | Default | Meaning |
|---|---|---|
| `PRESSURES` | 0.50 … 2.00 step 0.25 | pressure grid |
| `NF_GRID` | 10 values, 138000 → 36000 | exact solvent counts (geometric, ratio 0.861; the folded random gel has N_p = 136200 and 140131 solvent beads at its P = 1.5 swelling equilibrium). φ_p^vor ≈ 0.44 → 0.75 at P = 1.5 |
| `FOLD_Z` | 1 | isolate the gel in a box of its R_g height (below); 0 = bounding box, as in the 2026-08 sweep |
| `NREPS` | 2 | NPT thermal replicas per grid point |
| `CALIB_STEPS` / `_LOWP` | 300k / 500k (P ≤ 0.75) | NPT run length — verify convergence from the ⟨V⟩ trace, don't assume |
| `BOX_FREQ` | 100 | steps between rows of `box_dimensions_*.dat`, the trace ⟨V⟩ is averaged from. At the old 10000 ⟨V⟩ rested on ~30 snapshots and was 4–8× noisier than the run allows |
| `CALIB_FRAMES`, `CALIB_DUMP_EVERY` | 5, 2000 | all-atom Voronoi frames near each run's end (engines write frames+1) |

`calibration_sweep.sh` is the single source of truth for these.
`scripts/calibration_analysis.ipynb` reads the grid from it (or, for a sweep of another
network, from the `sweep_config_*.txt` written at submission), so there is nothing to keep
in step by hand.

Base snapshot (`BASE_SNAPSHOT`): the equilibrated random 10-bead wide gel
(`final_config_slab_support_periodic_10beads_wide_rho04_random_1.0_1.0_16000000.data`), the
network of the uniaxial and shear runs. No per-pressure slab runs: NPT re-equilibration at
each grid P erases the snapshot's origin. The 2026-08 sweep used the 5-bead diamond gel
(`…_5beads_tall_rho04_new_1.0_1.0_14000000.data`, N_f 55800 → 20800, N_p = 104490).

**Why the gel is folded (`FOLD_Z=1`, 2026-12-16).** The calibration assigns λ to the box's mean
composition, so the box has to be uniform. The network does not cross the z boundary, and each
face of the random gel ends in a diffuse fringe about 12 σ thick. In a bounding box the fringes
face each other across nearly pure solvent. `isolate_gel.py --fold-z` takes a box of the gel's
R_g height instead (79.3 σ against 95.6 σ) and wraps the network into it, so the two fringes
interleave: the polymer density then varies by 3 % along z instead of 43 %. Solvent beads within
0.8 σ of folded polymer are removed. About 1100 pairs of interleaved polymer beads still start
closer than 0.8 σ (down to 0.04 σ); the soft push-off of `pure_polymer.lmp` (Stage 0b, on with
`PRERELAXED=1`) separates them with the FENE bonds intact. Without it the bonds were dragged to
1.87 σ, with thousands of "FENE bond too long" warnings (runs of 2026-12-17, set aside in
`superseded_20261217/`). A log should show none now. The notebook measures what is left of the effect (φ_p(z) and δλ per box).

## How to run (Expanse login node)

```bash
cd ~/Documents/lammps_work/simulations/calibration_sweep

bash calibration_sweep.sh --smoke      # about 15 min on the debug partition: 5 short simulations at P = 2.00
bash calibration_sweep.sh --only 1.5   # one pressure (repeat --only for more)
bash calibration_sweep.sh              # every pressure
bash calibration_sweep.sh --dry-run    # write the job scripts, submit nothing
```

**One job per pressure** (since 2026-12-17; before, ~41 short jobs per pressure, one pressure after the
other). Each job takes one node and runs its 41 simulations one after the other: the polymer companion,
then for every N_f and replica the mixed box and its solvent companion. The seven jobs are submitted
together and do not depend on each other.

The input files are made first, on the login node, in about a minute: `isolate_gel.py` →
`adjust_solvent.py` (per N_f) → `split_gel.py` (per N_f; all three in `scripts/lib/`), each only when
its output is missing. Delete an input file to have it rebuilt.

A simulation that already finished (final data file and calibration dump) is skipped. One that fails, or
is still going after `RUN_LIMIT_MIN`, is reported and the job moves on. So the same command fills the
gaps after a failure. Delete or rename a run folder to redo it. The jobs do not write to the run log
(`RUN_RECORDS=0`).

## Where outputs land

- Input data: `~/Documents/lammps_data/input_data/calibration_sweep/` — the
  isolated gel, the ten `_nf<NF>.data` loadings, their `_solvent_only` companions, the one
  `_polymer_only` file, and the per-run
  `..._pstar<P>_rep<R>.data` symlinks `run_lammps.sh` resolves. Only the base
  snapshot (`BASE_SNAPSHOT`) is read from the top-level `input_data/`. The deck
  exports `LAMMPS_INPUT_DATA_OVERRIDE` so `run_lammps.sh` looks there; prep is
  skip-if-present, so re-running the deck reuses these files rather than
  generating new ones. (Moved out of the top level 2026-11-07.)
- Run dirs: `~/Documents/lammps_runs/calibration_sweep/<engine>_<dataname>_<interaction>_<timestamp>/`
- Configuration of each submission: `~/Documents/lammps_runs/calibration_sweep/sweep_manifest/sweep_config_<ts>.txt`
- Per run: `output_files/volume_data/box_dimensions_*.dat` (step lx ly lz),
  `output_files/volume_data/pressure_tensor_*.dat` (aniso-gate input),
  `traj_files/calib_*.lammpstrj` (Voronoi frames, on scratch)
- Logs: `calibration_sweep_<ts>/` in this directory: `calib_p<P>.log` (one line per simulation and a
  summary), `p<P>/<run>.log` (the full output of each), `prep.log`, and the job scripts

## Analysis / regenerating the calibration json

`scripts/calibration_analysis.ipynb` (file handling in `scripts/lib/calib_sweep.py`) downloads
the finished runs to `flow_data_local/raw_data/calibration_sweep/`, applies the aniso gate,
fits φ_f^th and λ(φ_p,P), and writes `scripts/calibration/calibration_lambda_<network>.json`
(coefficients, covariance, full raw table, metadata) once the sweep is complete. The analysis
notebooks load the file that `CALIBRATION_JSON` in `lib/volfrac.py` names
(`volfrac.load_calibration()`); change that line to move them to another network.

A resubmitted run has the file names of the old one. The sync therefore moves local files whose box
trace is not written every `BOX_FREQ` steps to `superseded/` in that folder, with their Voronoi
cache rows dropped, and downloads the new ones.

## Engine notes

`pure_polymer.lmp` (mixed + polymer boxes) runs the barostat **aniso** and `pure_solvent.lmp`
**iso** (it was aniso in the 2026-08 sweep); both log the full pressure tensor. The
convergence gate — Pxx≈Pyy≈Pzz within CI, stable aspect ratio, off-diagonals
flagged only — is checked in analysis, never enforced in-run. No Voronoi
computes in any `.lmp`; no silent switch to a triclinic barostat.
