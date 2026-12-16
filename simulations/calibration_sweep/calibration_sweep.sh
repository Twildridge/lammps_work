#!/usr/bin/env bash
# =============================================================================
# calibration_sweep.sh
# =============================================================================
# Submits the chained SLURM pipeline for the volume-fraction CALIBRATION sweep
# (2026-08 plan). Supersedes volmix_sweep.sh (archived in lammps_work/archive/;
# its sbatch-chaining / manifest / resume machinery is inherited verbatim).
#
# Physics: homogeneous periodic mixed-gel NPT runs over a fixed composition
# grid (N_f set DIRECTLY by adjust_solvent.py — identical composition coverage
# at every P) × a pressure grid. Analysis fits ln<V> vs ln N_f per P →
# φ_f^th = ∂ln<V>/∂ln N_f, partial molar volumes, and the Voronoi calibration
# λ(φ_p, P). ΔV_mix(P) falls out per grid point via the scale=1 convention
# (per-loading pure-solvent companions hold EXACTLY the mixed box's atoms).
#
# Pipeline:
#   [prep] (ONCE, not per pressure; skipped with --skip-prep)
#       isolate_gel.py    BASE_SNAPSHOT → ISOLATED_STEM.data   (skip if exists)
#       for NF in NF_GRID:
#           adjust_solvent.py → ISOLATED_STEM_nf${NF}.data      (skip if exists)
#           split_gel.py      → ..._nf${NF}_solvent_only.data   (+ polymer_only)
#   per pressure P (chained, WINDOW pressures per batch):
#       pure_polymer companion (ONCE per P — N_p is loading-independent)
#       for NF in NF_GRID: for rep in 1..NREPS:
#           mixed NPT      (pure_polymer engine, aniso)   concurrent
#           pure_solvent companion (same N_f)             concurrent
#
# Naming convention:
#   Isolated stem:     isolated_<BASE_SNAPSHOT stem without final_config_>
#   Loading file:      ${ISOLATED_STEM}_nf${NF}.data
#   NPT run dataname:  ${ISOLATED_STEM}_nf${NF}_pstar${P}_rep${rep}   (symlink
#                      in INPUT_DATA_DIR; pure companions analogous)
#   INPUT_DATA_DIR:    ~/Documents/lammps_data/input_data/calibration_sweep/
#                      (all prep artifacts + run symlinks; only the base
#                      snapshot is read from the top-level input_data/)
#   Manifest keys:     prep_isolated.path
#                      prep_nf${NF}.path
#                      p${P}_polymer.workdir
#                      p${P}_nf${NF}_rep${rep}_mixed.workdir
#                      p${P}_nf${NF}_rep${rep}_solvent.workdir
#
# Queue discipline (64-job MaxSubmitJobsPerAccount on the `normal` QOS):
#   - WINDOW=1 and the next-batch launcher depends (afterany) on EVERY job of
#     the current batch, so only one pressure's ~42 jobs are ever queued.
#   - All dependent jobs are submitted --kill-on-invalid-dep=yes, so a failed
#     prep cancels its dependents instead of parking them in
#     DependencyNeverSatisfied where they would silently eat the submit quota.
#   - A pre-flight scancels any calibration jobs already stranded that way.
#
# Usage:
#   bash calibration_sweep.sh                  # full sweep from the first pressure
#   bash calibration_sweep.sh --only 1.5       # single-pressure smoke test
#   bash calibration_sweep.sh --from 3         # resume from pressure index 3
#   bash calibration_sweep.sh --skip-prep      # prep artifacts already exist
#
# SLURM logs → simulations/calibration_sweep/calibration_sweep_YYYYMMDD_HHMMSS/
#              one file per job (calib_prep.log, cpol_p<P>.log,
#              cmix_p<P>_nf<NF>_r<rep>.log, csol_..., calib_launch_from<i>.log).
#              A whole chained sweep shares one directory: the launcher passes
#              it down through CALIB_SWEEP_LOG_DIR.
# Input data → ~/Documents/lammps_data/input_data/calibration_sweep/
# Run data   → ~/Documents/lammps_runs/calibration_sweep/
# Manifests  → ~/Documents/lammps_runs/calibration_sweep/sweep_manifest/
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS_DIR="$(cd "${SCRIPT_DIR}/../../scripts" 2>/dev/null && pwd || echo "${SCRIPT_DIR}")"

# =============================================================================
# GRIDS AND COUNTS — everything a sweep is made of lives HERE, nothing is
# buried below and nothing is hard-coded in any .lmp (all -var driven).
# =============================================================================

# Base snapshot (must exist in SLAB_DATA_DIR on the cluster): the equilibrated
# random 10-bead wide gel used by the uniaxial and shear runs. NO per-pressure
# slab runs — NPT re-equilibration at each grid P erases the snapshot's origin.
# (2026-08 sweep: final_config_slab_support_periodic_5beads_tall_rho04_new_1.0_1.0_14000000.data)
BASE_SNAPSHOT="final_config_slab_support_periodic_10beads_wide_rho04_random_1.0_1.0_16000000.data"

# 1 = isolate_gel.py --fold-z: box of the gel's R_g height with the two diffuse
# faces interleaved, so the box is homogeneous along z. 0 = bounding box (2026-08).
FOLD_Z=1

# Pressure grid (plan: 0.5 … 2.0, step 0.25 or finer).
PRESSURES=(0.50 0.75 1.00 1.25 1.50 1.75 2.00)

# Composition grid: exact solvent counts N_f, identical at every pressure.
# The folded random gel has N_p = 136200 and 140131 solvent beads, its swelling
# equilibrium at P = 1.5. 10 geometric steps (ratio 0.861), all deletions, so no
# bead is ever inserted at a random position. Voronoi phi_p at P = 1.5 runs from
# 0.44 to about 0.75; the compression sweeps reach 0.46 (reference) to 0.71
# (40 % strain).
NF_GRID=(138000 118900 102400 88200 75900 65400 56300 48500 41800 36000)

# NPT thermal replicas per (P, N_f) grid point (velocity-seed variation only —
# same input file via symlink).
NREPS=2

# Run lengths (steps). Closed boxes from an equilibrated snapshot — no
# swelling/diffusion mode. Budget ~100–300k (≤500k at low P); VERIFY from the
# <V> trace in calibration_analysis.ipynb, don't assume. Must be divisible by
# n_blocks*100 = 1000 (engine block averaging).
CALIB_STEPS=300000        # P above LOWP_MAX
CALIB_STEPS_LOWP=500000   # P at or below LOWP_MAX (slower V relaxation)
LOWP_MAX=0.75

# Calibration dump: engines write CALIB_FRAMES+1 all-atom frames near the run
# end, CALIB_DUMP_EVERY steps apart (Voronoi input; exported to run_lammps.sh).
CALIB_FRAMES=5
CALIB_DUMP_EVERY=2000

# Interaction labels (epsSS_epsSP): athermal WCA mix / pure conventions.
INTERACTION="1.0_1.0"
PURE_INTERACTION="1.0_0.0"

# Pressures per submission batch (auto-chained launcher submits the next batch).
# Keep at 1: the launcher waits for EVERY job of the current batch to terminate
# before submitting the next, so at most one pressure's jobs (plus the launcher)
# sit in the queue at a time. Raising it multiplies the queued job count by the
# same factor and will trip the 64-job MaxSubmitJobsPerAccount limit.
WINDOW=1

# =============================================================================

LAMMPS_DATA="$HOME/Documents/lammps_data"
LAMMPS_RUNS="$HOME/Documents/lammps_runs"
# Base snapshot lives in the shared top-level input_data/. Everything this
# deck generates (isolated gel, per-N_f loadings, split companions, manifests,
# per-run symlinks) lives in its own subfolder so the top-level input_data/
# stays browsable; run_lammps.sh is pointed there via LAMMPS_INPUT_DATA_OVERRIDE
# (exported next to LAMMPS_RUNS_OVERRIDE in every job heredoc). (2026-11-07)
SLAB_DATA_DIR="${LAMMPS_DATA}/input_data"
INPUT_DATA_DIR="${LAMMPS_DATA}/input_data/calibration_sweep"

CALIB_RUNS="${LAMMPS_RUNS}/calibration_sweep"
MANIFEST_DIR="${CALIB_RUNS}/sweep_manifest"
LOG_DIR="${SCRIPT_DIR}"

mkdir -p "$CALIB_RUNS" "$MANIFEST_DIR" "$INPUT_DATA_DIR"

SWEEP_TS="$(date +%Y%m%d_%H%M%S)"

# One log FILE PER JOB, in one directory per sweep. Every job used to share a
# single --output path; SLURM opens that file per job without O_APPEND, so ~42
# concurrent jobs wrote at independent offsets and overwrote each other, leaving
# a NUL-riddled binary in which only the last writer's output survived. That is
# what hid 21 crashed runs. Distinct paths make each job's log complete and
# greppable, and `file` no longer reports the result as `data`.
#
# CALIB_SWEEP_LOG_DIR is inherited from the launcher so an auto-chained sweep
# keeps every pressure's logs together instead of starting a new directory.
SWEEP_LOG_DIR="${CALIB_SWEEP_LOG_DIR:-${LOG_DIR}/calibration_sweep_${SWEEP_TS}}"
mkdir -p "$SWEEP_LOG_DIR"

# Isolated stem derived from the snapshot name (final_config_X.data → isolated_X)
ISOLATED_STEM="isolated_${BASE_SNAPSHOT#final_config_}"
ISOLATED_STEM="${ISOLATED_STEM%.data}"

FOLD_ARG=""
if [ "$FOLD_Z" = "1" ]; then FOLD_ARG="--fold-z"; fi

if ! command -v sbatch &>/dev/null; then
    echo "ERROR: sbatch not found. Are you on the Expanse login node?"
    exit 1
fi

# Cancel a dependent job as soon as its dependency becomes unsatisfiable rather
# than leaving it PENDING/DependencyNeverSatisfied, where it counts against the
# 64-job MaxSubmitJobsPerAccount limit until canceled by hand.
KILL_DEAD_DEP="--kill-on-invalid-dep=yes"

# sbatch wrapper with retry. Slurm counts a canceled job against MaxSubmitJobs
# until MinJobAge elapses (300 s here), so resubmitting straight after a scancel
# can bounce off the 64-job limit part-way through a batch. Under `set -e` that
# aborted the script mid-loop and left a partial batch with no launcher and no
# per-loading resume path. Retrying rides out the purge window instead.
SUBMIT_RETRIES=10
SUBMIT_BACKOFF=60
submit() {
    local out attempt=1
    while true; do
        if out=$(sbatch --parsable "$@" 2>&1); then printf '%s' "$out"; return 0; fi
        if [ "$attempt" -ge "$SUBMIT_RETRIES" ]; then
            echo "ERROR: sbatch failed after ${attempt} attempts: ${out}" >&2
            return 1
        fi
        echo "  sbatch rejected (attempt ${attempt}/${SUBMIT_RETRIES}), retrying in ${SUBMIT_BACKOFF}s: ${out}" >&2
        sleep "$SUBMIT_BACKOFF"
        attempt=$((attempt + 1))
    done
}

# Pre-flight: sweep up any already-stranded jobs from an earlier run (submitted
# before KILL_DEAD_DEP, or orphaned some other way). Scoped to this sweep's own
# job names in exactly the DependencyNeverSatisfied state — nothing else.
STRANDED=$(squeue -u "${USER:-$(whoami)}" -h -o "%i|%j|%r" 2>/dev/null \
           | awk -F'|' '$3 == "DependencyNeverSatisfied" && $2 ~ /^(calib_prep|calib_launch|cpol_|cmix_|csol_)/ {print $1}' \
           | tr '\n' ' ')
if [ -n "${STRANDED// /}" ]; then
    echo ">>> clearing $(echo $STRANDED | wc -w) stranded calibration job(s): ${STRANDED}"
    scancel $STRANDED || true
fi

# run_done <engine> <run dataname> <interaction> <nsteps>: true when a finished run of
# this grid point is on disk (final data file and calibration dump). Finished points are
# not submitted again, so the --only test counts toward the full sweep and rerunning
# the same command fills only the gaps.
run_done() {
    local d
    for d in "${CALIB_RUNS}/$1_$2_$3_"*/; do
        if compgen -G "${d}data_files/pure*_$2_$3_$4.data" >/dev/null \
           && [ -s "${d}traj_files/calib_$2_$3_$4.lammpstrj" ]; then return 0; fi
    done
    return 1
}

# Parse arguments
FROM=0
SKIP_PREP=0
ONLY=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --from)      FROM="$2"; shift 2 ;;
        --skip-prep) SKIP_PREP=1; shift ;;
        --only)      ONLY="$2"; shift 2 ;;
        *) echo "Unknown argument: $1"; exit 1 ;;
    esac
done

if [ -n "$ONLY" ]; then
    # use the grid's own spelling (1.5 -> 1.50): it is part of every file name
    MATCH=""
    for P in "${PRESSURES[@]}"; do
        if awk -v a="$P" -v b="$ONLY" 'BEGIN{exit !(a==b)}'; then MATCH="$P"; fi
    done
    if [ -z "$MATCH" ]; then echo "ERROR: --only ${ONLY} is not in PRESSURES (${PRESSURES[*]})"; exit 1; fi
    ONLY="$MATCH"
    PRESSURES=("$ONLY")
    FROM=0
    echo ">>> --only ${ONLY}: single-pressure smoke test (auto-chaining disabled)"
fi

TOTAL=${#PRESSURES[@]}
END=$(( FROM + WINDOW ))
if [ "$END" -gt "$TOTAL" ]; then END=$TOTAL; fi

if [ "$FROM" -ge "$TOTAL" ]; then
    echo "All pressures already submitted."
    exit 0
fi

echo "======================================"
echo "Calibration sweep — batch submission"
echo "Submitting indices ${FROM}–$((END-1)): ${PRESSURES[*]:$FROM:$((END-FROM))}"
echo "Composition grid:   ${#NF_GRID[@]} loadings (${NF_GRID[0]} … ${NF_GRID[$((${#NF_GRID[@]}-1))]})"
echo "NPT reps per point: ${NREPS}"
echo "Runs per pressure:  $(( ${#NF_GRID[@]} * NREPS * 2 + 1 )) (mixed + solvent per point, polymer once)"
echo "Run data  → ${CALIB_RUNS}/"
echo "SLURM logs → ${SWEEP_LOG_DIR}/ (one file per job)"
echo "======================================"

# Record the sweep configuration for the analysis notebook
{
    echo "date        ${SWEEP_TS}"
    echo "snapshot    ${BASE_SNAPSHOT}"
    echo "isolated    ${ISOLATED_STEM}"
    echo "fold_z      ${FOLD_Z}"
    echo "pressures   ${PRESSURES[*]}"
    echo "nf_grid     ${NF_GRID[*]}"
    echo "nreps       ${NREPS}"
    echo "steps       ${CALIB_STEPS} (lowP ${CALIB_STEPS_LOWP} at P<=${LOWP_MAX})"
    echo "interaction ${INTERACTION} / ${PURE_INTERACTION}"
    echo "calib_dump  ${CALIB_FRAMES}+1 frames every ${CALIB_DUMP_EVERY}"
} > "${MANIFEST_DIR}/sweep_config_${SWEEP_TS}.txt"

# ------------------------------------------------------------------
# [prep] isolate + adjust + split (ONCE for the whole sweep)
# ------------------------------------------------------------------
PREP_DEP=""
if [ "$SKIP_PREP" = "1" ]; then
    prep_ok=1
    for NF in "${NF_GRID[@]}"; do
        for f in "${INPUT_DATA_DIR}/${ISOLATED_STEM}_nf${NF}.data" \
                 "${INPUT_DATA_DIR}/${ISOLATED_STEM}_nf${NF}_solvent_only.data"; do
            if [ ! -f "$f" ]; then
                echo "ERROR: --skip-prep set but prep artifact not found: $f"
                prep_ok=0
            fi
        done
    done
    if [ ! -f "${INPUT_DATA_DIR}/${ISOLATED_STEM}_polymer_only.data" ]; then
        echo "ERROR: --skip-prep set but polymer_only not found"
        prep_ok=0
    fi
    if [ "$prep_ok" = "0" ]; then exit 1; fi
    echo "prep: --skip-prep: all $(( ${#NF_GRID[@]} * 2 + 1 )) artifacts found"
else
    PREP_BATCH=$(mktemp "${TMPDIR:-/tmp}/calib_prep_XXXXXX.batch")
    cat > "$PREP_BATCH" << HEREDOC
#!/usr/bin/env bash
#SBATCH --job-name=calib_prep
#SBATCH --partition=compute
#SBATCH --account=csb197
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=${SWEEP_LOG_DIR}/calib_prep.log

set -euo pipefail
module reset
module load gcc/10.2.0
module load python/3.8.12
# numpy/scipy are NOT in python/3.8.12 — without them isolate_gel.py silently
# skips the PBC unwrap and the rotation (falling back to an axis-aligned
# bounding box) and adjust_solvent.py loses its cKDTree distance checks, which
# changes N_p. These are the only builds in the gcc/10.2.0 + python/3.8.12 tree.
module load py-numpy/1.20.3/4o6jrav
module load py-scipy/1.5.4/u7skc52

echo ""; echo "====== calib_prep | \$(date) | \$(hostname) ======"

# Fail loudly rather than degrade silently: the fallback path is a valid run
# that produces subtly different geometry, so it must never happen unnoticed.
python3 -c "import numpy, scipy; from scipy.spatial import ConvexHull, cKDTree" || {
    echo "ERROR: numpy/scipy unavailable — refusing to run prep on the degraded fallback path"
    exit 1
}

SNAP_FILE="${SLAB_DATA_DIR}/${BASE_SNAPSHOT}"
ISOLATED_OUT="${INPUT_DATA_DIR}/${ISOLATED_STEM}.data"

if [ ! -f "\$SNAP_FILE" ]; then
    echo "ERROR: base snapshot not found: \$SNAP_FILE"
    exit 1
fi

# isolate (skip if present)
if [ -f "\$ISOLATED_OUT" ]; then
    echo "isolated file exists, skipping: \$ISOLATED_OUT"
else
    python3 "${SCRIPTS_DIR}/lib/isolate_gel.py" --input "\$SNAP_FILE" --output "\$ISOLATED_OUT" ${FOLD_ARG}
fi
echo "\$ISOLATED_OUT" > "${MANIFEST_DIR}/prep_isolated.path"

# adjust + split per loading (skip-if-present per artifact)
for NF in ${NF_GRID[*]}; do
    NF_OUT="${INPUT_DATA_DIR}/${ISOLATED_STEM}_nf\${NF}.data"
    if [ -f "\$NF_OUT" ]; then
        echo "nf\${NF}: exists, skipping adjust"
    else
        python3 "${SCRIPTS_DIR}/lib/adjust_solvent.py" \
            --input "\$ISOLATED_OUT" --target-nf "\$NF" --output "\$NF_OUT" --seed 12345
    fi
    if [ -f "${INPUT_DATA_DIR}/${ISOLATED_STEM}_nf\${NF}_solvent_only.data" ]; then
        echo "nf\${NF}: solvent_only exists, skipping split"
    else
        python3 "${SCRIPTS_DIR}/lib/split_gel.py" "\$NF_OUT" --output-dir "${INPUT_DATA_DIR}"
    fi
    echo "\$NF_OUT" > "${MANIFEST_DIR}/prep_nf\${NF}.path"
done

# Canonical polymer_only (identical for every loading — N_p fixed): keep the
# first loading's copy under the loading-independent name.
POL_CANON="${INPUT_DATA_DIR}/${ISOLATED_STEM}_polymer_only.data"
if [ ! -f "\$POL_CANON" ]; then
    cp "${INPUT_DATA_DIR}/${ISOLATED_STEM}_nf${NF_GRID[0]}_polymer_only.data" "\$POL_CANON"
fi
echo "prep complete"
HEREDOC

    PREP_JID=$(submit "$PREP_BATCH")
    echo "prep: submitted isolate+adjust+split    JID=${PREP_JID}"
    PREP_DEP="--dependency=afterok:${PREP_JID}"
fi

# ------------------------------------------------------------------
# Pressure loop
# ------------------------------------------------------------------
# Every job ID submitted in this batch — the next-batch launcher depends on all
# of them, so the next pressure is not queued until this one has fully drained.
BATCH_JIDS=()

for (( i=FROM; i<END; i++ )); do
    P="${PRESSURES[$i]}"
    IS_LAST_IN_BATCH=$([ "$i" -eq "$((END-1))" ] && echo "yes" || echo "no")
    NEXT_FROM=$END

    TPN=$(awk -v p="$P" 'BEGIN{print (p>=1.6)?64:128}')
    NSTEPS=$(awk -v p="$P" -v lo="$LOWP_MAX" -v a="$CALIB_STEPS_LOWP" -v b="$CALIB_STEPS" \
             'BEGIN{print (p<=lo)?a:b}')

    # ------------------------------------------------------------------
    # pure_polymer companion — ONCE per pressure (N_p loading-independent)
    # ------------------------------------------------------------------
    POL_RUN_DATANAME="${ISOLATED_STEM}_polymer_only_pstar${P}"
    if run_done pure_polymer "$POL_RUN_DATANAME" "$PURE_INTERACTION" "$NSTEPS"; then
    echo "P=${P}: polymer companion already finished, skipped"
    else
    POL_BATCH=$(mktemp "${TMPDIR:-/tmp}/calib_pol_p${P}_XXXXXX.batch")
    cat > "$POL_BATCH" << HEREDOC
#!/usr/bin/env bash
#SBATCH --job-name=cpol_p${P}
#SBATCH --partition=compute
#SBATCH --account=csb197
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=${TPN}
#SBATCH --cpus-per-task=1
#SBATCH --mem=0
#SBATCH --time=5:00:00
#SBATCH --output=${SWEEP_LOG_DIR}/cpol_p${P}.log

declare -xr OMPI_UNIT='core'
declare -xr OMPI_MCA_btl='self,vader'
declare -xr UCX_LOG_LEVEL='ERROR'
declare -xr UCX_TLS='self,cma,shm,rc,ud,dc'
declare -xr UCX_NET_DEVICES='mlx5_2:1'
declare -xir UCX_MAX_RNDV_RAILS=1
declare -xir OMP_NUM_THREADS="\${SLURM_CPUS_PER_TASK}"

# Abort the job the moment any step fails. Without this the batch body ran on
# past a failed run_lammps.sh to the manifest write, which always succeeds, so
# the job exited 0 and SLURM recorded a crashed run as COMPLETED with a
# manifest pointing at an empty directory. With set -e a failed run leaves no
# manifest entry at all, which is what the analysis notebooks should see.
set -euo pipefail

module reset
module load gcc/10.2.0
module load openmpi/4.1.3
module load python/3.8.12

echo ""; echo "====== cpol_p${P} | \$(date) | \$(hostname) ======"
export LAMMPS_RUNS_OVERRIDE="${CALIB_RUNS}"
export LAMMPS_INPUT_DATA_OVERRIDE="${INPUT_DATA_DIR}"
export RUN_RECORDS=0     # 287 short runs would fill the run log (scripts/lib/run_record.sh)
export CALIB_FRAMES="${CALIB_FRAMES}" CALIB_DUMP_EVERY="${CALIB_DUMP_EVERY}"
# The isolated_* inputs are equilibrated FENE configurations, not fresh diamond
# lattices: skip pure_polymer's Stage 0 harmonic pre-relax, which assumes ~0.52σ
# bonds and crashes on an already-relaxed network. Velocities are still seeded
# per replica and Stage 1 still runs. Solvent companions do NOT set this.
export PRERELAXED=1

POL_SRC="${INPUT_DATA_DIR}/${ISOLATED_STEM}_polymer_only.data"
POL_LNK="${INPUT_DATA_DIR}/${POL_RUN_DATANAME}.data"
if [ ! -f "\$POL_SRC" ]; then echo "ERROR: polymer_only not found: \$POL_SRC"; exit 1; fi
[ -e "\$POL_LNK" ] || ln -s "\$POL_SRC" "\$POL_LNK"

bash "${SCRIPTS_DIR}/run_lammps.sh" "pure_polymer" "${POL_RUN_DATANAME}" "${PURE_INTERACTION}" \
    "${NSTEPS}" "" "${P}" "12345"

WORK_DIR=\$(ls -dt "${CALIB_RUNS}/pure_polymer_${POL_RUN_DATANAME}_${PURE_INTERACTION}_"* 2>/dev/null | head -1)
echo "\$WORK_DIR" > "${MANIFEST_DIR}/p${P}_polymer.workdir"
HEREDOC

    POL_JID=$(submit ${KILL_DEAD_DEP} ${PREP_DEP} "$POL_BATCH")
    echo "P=${P}: submitted polymer companion   JID=${POL_JID}  (dep: ${PREP_DEP:-none})"
    BATCH_JIDS+=("$POL_JID")
    fi

    # ------------------------------------------------------------------
    # Loading × replica loop — mixed + solvent companion, all concurrent
    # ------------------------------------------------------------------
    NF_IDX=0
    for NF in "${NF_GRID[@]}"; do
    for (( rep=1; rep<=NREPS; rep++ )); do

    VEL_SEED=$(( (NF_IDX*NREPS + rep) * 11111 ))

    MIX_RUN_DATANAME="${ISOLATED_STEM}_nf${NF}_pstar${P}_rep${rep}"
    SOL_RUN_DATANAME="${ISOLATED_STEM}_nf${NF}_solvent_only_pstar${P}_rep${rep}"

    # ---- mixed NPT (pure_polymer engine, aniso) ----
    if run_done pure_polymer "$MIX_RUN_DATANAME" "$INTERACTION" "$NSTEPS"; then
    echo "P=${P} nf=${NF} rep=${rep}: mixed NPT already finished, skipped"
    else
    MIX_BATCH=$(mktemp "${TMPDIR:-/tmp}/calib_mix_p${P}_nf${NF}_r${rep}_XXXXXX.batch")
    cat > "$MIX_BATCH" << HEREDOC
#!/usr/bin/env bash
#SBATCH --job-name=cmix_p${P}_nf${NF}_r${rep}
#SBATCH --partition=compute
#SBATCH --account=csb197
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=${TPN}
#SBATCH --cpus-per-task=1
#SBATCH --mem=0
#SBATCH --time=5:00:00
#SBATCH --output=${SWEEP_LOG_DIR}/cmix_p${P}_nf${NF}_r${rep}.log

declare -xr OMPI_UNIT='core'
declare -xr OMPI_MCA_btl='self,vader'
declare -xr UCX_LOG_LEVEL='ERROR'
declare -xr UCX_TLS='self,cma,shm,rc,ud,dc'
declare -xr UCX_NET_DEVICES='mlx5_2:1'
declare -xir UCX_MAX_RNDV_RAILS=1
declare -xir OMP_NUM_THREADS="\${SLURM_CPUS_PER_TASK}"

# Abort the job the moment any step fails. Without this the batch body ran on
# past a failed run_lammps.sh to the manifest write, which always succeeds, so
# the job exited 0 and SLURM recorded a crashed run as COMPLETED with a
# manifest pointing at an empty directory. With set -e a failed run leaves no
# manifest entry at all, which is what the analysis notebooks should see.
set -euo pipefail

module reset
module load gcc/10.2.0
module load openmpi/4.1.3
module load python/3.8.12

echo ""; echo "====== cmix_p${P}_nf${NF}_r${rep} | \$(date) | \$(hostname) ======"
export LAMMPS_RUNS_OVERRIDE="${CALIB_RUNS}"
export LAMMPS_INPUT_DATA_OVERRIDE="${INPUT_DATA_DIR}"
export RUN_RECORDS=0     # 287 short runs would fill the run log (scripts/lib/run_record.sh)
export CALIB_FRAMES="${CALIB_FRAMES}" CALIB_DUMP_EVERY="${CALIB_DUMP_EVERY}"
# The isolated_* inputs are equilibrated FENE configurations, not fresh diamond
# lattices: skip pure_polymer's Stage 0 harmonic pre-relax, which assumes ~0.52σ
# bonds and crashes on an already-relaxed network. Velocities are still seeded
# per replica and Stage 1 still runs. Solvent companions do NOT set this.
export PRERELAXED=1

MIX_SRC="${INPUT_DATA_DIR}/${ISOLATED_STEM}_nf${NF}.data"
MIX_LNK="${INPUT_DATA_DIR}/${MIX_RUN_DATANAME}.data"
if [ ! -f "\$MIX_SRC" ]; then echo "ERROR: loading file not found: \$MIX_SRC"; exit 1; fi
[ -e "\$MIX_LNK" ] || ln -s "\$MIX_SRC" "\$MIX_LNK"

bash "${SCRIPTS_DIR}/run_lammps.sh" "pure_polymer" "${MIX_RUN_DATANAME}" "${INTERACTION}" \
    "${NSTEPS}" "" "${P}" "${VEL_SEED}"

WORK_DIR=\$(ls -dt "${CALIB_RUNS}/pure_polymer_${MIX_RUN_DATANAME}_${INTERACTION}_"* 2>/dev/null | head -1)
echo "\$WORK_DIR" > "${MANIFEST_DIR}/p${P}_nf${NF}_rep${rep}_mixed.workdir"
HEREDOC

    MIX_JID=$(submit ${KILL_DEAD_DEP} ${PREP_DEP} "$MIX_BATCH")
    echo "P=${P} nf=${NF} rep=${rep}: submitted mixed NPT    JID=${MIX_JID}"
    BATCH_JIDS+=("$MIX_JID")
    fi

    # ---- pure_solvent companion (same N_f — scale=1 ΔV_mix reference) ----
    if run_done pure_solvent "$SOL_RUN_DATANAME" "$PURE_INTERACTION" "$NSTEPS"; then
    echo "P=${P} nf=${NF} rep=${rep}: solvent NPT already finished, skipped"
    else
    SOL_BATCH=$(mktemp "${TMPDIR:-/tmp}/calib_sol_p${P}_nf${NF}_r${rep}_XXXXXX.batch")
    cat > "$SOL_BATCH" << HEREDOC
#!/usr/bin/env bash
#SBATCH --job-name=csol_p${P}_nf${NF}_r${rep}
#SBATCH --partition=compute
#SBATCH --account=csb197
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=${TPN}
#SBATCH --cpus-per-task=1
#SBATCH --mem=0
#SBATCH --time=2:00:00
#SBATCH --output=${SWEEP_LOG_DIR}/csol_p${P}_nf${NF}_r${rep}.log

declare -xr OMPI_UNIT='core'
declare -xr OMPI_MCA_btl='self,vader'
declare -xr UCX_LOG_LEVEL='ERROR'
declare -xr UCX_TLS='self,cma,shm,rc,ud,dc'
declare -xr UCX_NET_DEVICES='mlx5_2:1'
declare -xir UCX_MAX_RNDV_RAILS=1
declare -xir OMP_NUM_THREADS="\${SLURM_CPUS_PER_TASK}"

# Abort the job the moment any step fails. Without this the batch body ran on
# past a failed run_lammps.sh to the manifest write, which always succeeds, so
# the job exited 0 and SLURM recorded a crashed run as COMPLETED with a
# manifest pointing at an empty directory. With set -e a failed run leaves no
# manifest entry at all, which is what the analysis notebooks should see.
set -euo pipefail

module reset
module load gcc/10.2.0
module load openmpi/4.1.3
module load python/3.8.12

echo ""; echo "====== csol_p${P}_nf${NF}_r${rep} | \$(date) | \$(hostname) ======"
export LAMMPS_RUNS_OVERRIDE="${CALIB_RUNS}"
export LAMMPS_INPUT_DATA_OVERRIDE="${INPUT_DATA_DIR}"
export RUN_RECORDS=0     # 287 short runs would fill the run log (scripts/lib/run_record.sh)
export CALIB_FRAMES="${CALIB_FRAMES}" CALIB_DUMP_EVERY="${CALIB_DUMP_EVERY}"

SOL_SRC="${INPUT_DATA_DIR}/${ISOLATED_STEM}_nf${NF}_solvent_only.data"
SOL_LNK="${INPUT_DATA_DIR}/${SOL_RUN_DATANAME}.data"
if [ ! -f "\$SOL_SRC" ]; then echo "ERROR: solvent_only not found: \$SOL_SRC"; exit 1; fi
[ -e "\$SOL_LNK" ] || ln -s "\$SOL_SRC" "\$SOL_LNK"

bash "${SCRIPTS_DIR}/run_lammps.sh" "pure_solvent" "${SOL_RUN_DATANAME}" "${PURE_INTERACTION}" \
    "${NSTEPS}" "" "${P}" "${VEL_SEED}"

WORK_DIR=\$(ls -dt "${CALIB_RUNS}/pure_solvent_${SOL_RUN_DATANAME}_${PURE_INTERACTION}_"* 2>/dev/null | head -1)
echo "\$WORK_DIR" > "${MANIFEST_DIR}/p${P}_nf${NF}_rep${rep}_solvent.workdir"
HEREDOC

    SOL_JID=$(submit ${KILL_DEAD_DEP} ${PREP_DEP} "$SOL_BATCH")
    echo "P=${P} nf=${NF} rep=${rep}: submitted solvent NPT  JID=${SOL_JID}"
    BATCH_JIDS+=("$SOL_JID")
    fi

    done  # end replica loop
    NF_IDX=$((NF_IDX+1))
    done  # end loading loop

    # Submit launcher for the next batch — depends on EVERY job in this batch,
    # so the next pressure is submitted only once this one has left the queue
    # (keeps the queue to one pressure at a time, under the 64-job account cap).
    # afterany, not afterok: one failed run must not break the chain, and an
    # afterany dependency can never become unsatisfiable, so the launcher
    # itself can never strand in DependencyNeverSatisfied.
    if [ "$IS_LAST_IN_BATCH" = "yes" ] && [ "$NEXT_FROM" -lt "$TOTAL" ]; then
        LAUNCH_BATCH=$(mktemp "${TMPDIR:-/tmp}/calib_launch_XXXXXX.batch")
        cat > "$LAUNCH_BATCH" << HEREDOC
#!/usr/bin/env bash
#SBATCH --job-name=calib_launch
#SBATCH --partition=compute
#SBATCH --account=csb197
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=0
#SBATCH --time=0:05:00
#SBATCH --output=${SWEEP_LOG_DIR}/calib_launch_from${NEXT_FROM}.log

set -euo pipefail

echo ""; echo "====== launcher --from ${NEXT_FROM} | \$(date) | \$(hostname) ======"
module reset
# Keep the whole chained sweep's logs in one directory instead of starting a
# fresh timestamped one at every pressure.
export CALIB_SWEEP_LOG_DIR="${SWEEP_LOG_DIR}"
bash "${SCRIPT_DIR}/calibration_sweep.sh" --from ${NEXT_FROM} --skip-prep
HEREDOC
        LAUNCH_DEP=""      # empty when every point of this pressure was already finished
        if [ "${#BATCH_JIDS[@]}" -gt 0 ]; then
            LAUNCH_DEP="--dependency=afterany:$(IFS=:; echo "${BATCH_JIDS[*]}")"
        fi
        LAUNCH_JID=$(submit ${KILL_DEAD_DEP} ${LAUNCH_DEP} "$LAUNCH_BATCH")
        echo "P=${P}: submitted next-batch launcher JID=${LAUNCH_JID}  (after all ${#BATCH_JIDS[@]} batch jobs, --from ${NEXT_FROM})"
    fi

    echo "--------------------------------------"
done

echo "======================================"
echo "Batch submitted: ${PRESSURES[*]:$FROM:$((END-FROM))}"
if [ "$END" -lt "$TOTAL" ]; then
    echo "Next batch (indices ${END}+) will auto-submit when this batch completes."
fi
echo "Monitor with: squeue -u \$USER"
echo "Run data: ${CALIB_RUNS}/"
echo "======================================"
