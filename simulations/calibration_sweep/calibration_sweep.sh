#!/usr/bin/env bash
# =============================================================================
# calibration_sweep.sh -- submit the volume-fraction CALIBRATION sweep, one job per pressure
# =============================================================================
# Physics: homogeneous periodic mixed-gel NPT runs over a fixed composition grid (N_f set
# DIRECTLY by adjust_solvent.py, identical composition coverage at every P) x a pressure
# grid. Analysis fits ln<V> vs ln N_f per P -> phi_f^th = dln<V>/dln N_f, partial molar
# volumes, and the Voronoi calibration lambda(phi_p, P). dV_mix(P) falls out per grid point
# via the scale=1 convention (per-loading pure-solvent companions hold EXACTLY the mixed
# box's atoms).
#
# What it does (one job per pressure since 2026-12-17; before, ~41 jobs per pressure, chained):
#   1. prep, here on the login node, about a minute, only what is missing:
#        isolate_gel.py    BASE_SNAPSHOT -> ISOLATED_STEM.data
#        adjust_solvent.py -> ISOLATED_STEM_nf<NF>.data              for every NF
#        split_gel.py      -> ..._nf<NF>_solvent_only.data, ISOLATED_STEM_polymer_only.data
#   2. one 1-node job per pressure, all submitted at once and independent of each other. The
#      job runs its 41 simulations one after the other on the whole node:
#        pure polymer once (N_p does not depend on the loading), then for every NF and replica
#        the mixed box (pure_polymer deck, aniso) and its pure-solvent companion.
#
# A simulation that already finished is skipped, when the job gets to it. One that fails or hangs
# (RUN_LIMIT_MIN) is reported and the job goes on. So the same command fills the gaps after any
# failure; a pressure whose job is still queued or running is not submitted twice.
#
# Usage:
#   bash calibration_sweep.sh                     # every pressure
#   bash calibration_sweep.sh --only 1.5          # one pressure (repeat --only for more)
#   bash calibration_sweep.sh --smoke             # short test on the debug partition (below)
#   bash calibration_sweep.sh --dry-run [...]     # write the job scripts, submit nothing
#
# --smoke: the fullest and the driest loading, one replica, SMOKE_STEPS steps, at --only (default:
# the highest pressure). Same job script; its runs go to lammps_runs/calibration_sweep_smoke/.
#
# Logs       -> simulations/calibration_sweep/calibration_sweep_<stamp>/
#               calib_p<P>.log (one line per simulation, summary at the end) and p<P>/<run>.log
# Input data -> ~/Documents/lammps_data/input_data/calibration_sweep/
# Run data   -> ~/Documents/lammps_runs/calibration_sweep/
# Config     -> ~/Documents/lammps_runs/calibration_sweep/sweep_manifest/sweep_config_<stamp>.txt
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS_DIR="$(cd "${SCRIPT_DIR}/../../scripts" && pwd)"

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

# Cadence (steps) of the box-size trace the notebook averages. Dense on purpose: sampled every
# 10000 steps (before 2026-12-17), <V> rested on ~30 snapshots and was 4-8x noisier.
BOX_FREQ=100

# Calibration dump: engines write CALIB_FRAMES+1 all-atom frames near the run
# end, CALIB_DUMP_EVERY steps apart (Voronoi input; exported to run_lammps.sh).
CALIB_FRAMES=5
CALIB_DUMP_EVERY=2000

# Interaction labels (epsSS_epsSP): athermal WCA mix / pure conventions.
INTERACTION="1.0_1.0"
PURE_INTERACTION="1.0_0.0"

# ---- the jobs ----
ACCOUNT=csb197
NTASKS=128
# Job limits. One pressure takes about 3.5 h (5.5 h at P <= LOWP_MAX), from the run times of 2026-12-17.
JOB_TIME=06:00:00
JOB_TIME_LOWP=09:00:00
# One simulation takes 3-13 min; one still going after RUN_LIMIT_MIN is hung and is stopped.
RUN_LIMIT_MIN=40
SMOKE_STEPS=100000

# =============================================================================

ONLY=(); SMOKE=0; DRY=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --only)    ONLY+=("${2:?--only needs a pressure}"); shift 2 ;;
        --smoke)   SMOKE=1; shift ;;
        --dry-run) DRY=1; shift ;;
        *) echo "Unknown argument: $1 (--only P | --smoke | --dry-run)"; exit 1 ;;
    esac
done

SLAB_DATA_DIR="$HOME/Documents/lammps_data/input_data"
INPUT_DATA_DIR="${SLAB_DATA_DIR}/calibration_sweep"
CALIB_RUNS="$HOME/Documents/lammps_runs/calibration_sweep"
ISOLATED_STEM="isolated_${BASE_SNAPSHOT#final_config_}"
ISOLATED_STEM="${ISOLATED_STEM%.data}"
SWEEP_TS="$(date +%Y%m%d_%H%M%S)"
SWEEP_LOG_DIR="${SCRIPT_DIR}/calibration_sweep_${SWEEP_TS}"
PARTITION=compute
JOB_PREFIX=calib

command -v sbatch >/dev/null || { echo "ERROR: sbatch not found. Are you on the Expanse login node?"; exit 1; }

# The grid's own spelling of a pressure (1.5 -> 1.50): it is part of every file name.
SELECTED=("${PRESSURES[@]}")
if [ "${#ONLY[@]}" -gt 0 ]; then
    SELECTED=()
    for want in "${ONLY[@]}"; do
        match=""
        for P in "${PRESSURES[@]}"; do
            if awk -v a="$P" -v b="$want" 'BEGIN{exit !(a==b)}'; then match="$P"; fi
        done
        [ -n "$match" ] || { echo "ERROR: --only ${want} is not in PRESSURES (${PRESSURES[*]})"; exit 1; }
        SELECTED+=("$match")
    done
fi
if [ "$SMOKE" = 1 ]; then
    [ "${#ONLY[@]}" -gt 0 ] || SELECTED=("${PRESSURES[-1]}")
    NF_GRID=("${NF_GRID[0]}" "${NF_GRID[-1]}"); NREPS=1
    CALIB_STEPS=$SMOKE_STEPS; CALIB_STEPS_LOWP=$SMOKE_STEPS
    CALIB_RUNS="${CALIB_RUNS}_smoke"; PARTITION=debug; JOB_PREFIX=calib_smoke
    JOB_TIME=00:30:00; JOB_TIME_LOWP=00:30:00; RUN_LIMIT_MIN=10
fi
MANIFEST_DIR="${CALIB_RUNS}/sweep_manifest"
mkdir -p "$INPUT_DATA_DIR" "$MANIFEST_DIR" "$SWEEP_LOG_DIR"

# ------------------------------------------------------------------
# prep: isolate + adjust + split, whatever is missing
# ------------------------------------------------------------------
prep() (
    # numpy/scipy are not in python/3.8.12; without them isolate_gel.py would fall back to a
    # different geometry, so the prep refuses to run without them.
    source /etc/profile.d/modules.sh
    module reset >/dev/null 2>&1
    module load gcc/10.2.0 python/3.8.12 py-numpy/1.20.3/4o6jrav py-scipy/1.5.4/u7skc52
    python3 -c "from scipy.spatial import ConvexHull, cKDTree" || { echo "ERROR: numpy/scipy unavailable"; exit 1; }
    set -e
    snap="${SLAB_DATA_DIR}/${BASE_SNAPSHOT}"
    [ -f "$snap" ] || { echo "ERROR: base snapshot not found: $snap"; exit 1; }
    # built in a scratch folder and moved, so an interrupted prep leaves no half-written file
    tmp=$(mktemp -d "${INPUT_DATA_DIR}/.prep_XXXXXX"); trap 'rm -rf "$tmp"' EXIT
    iso="${INPUT_DATA_DIR}/${ISOLATED_STEM}.data"
    fold=(); [ "$FOLD_Z" = 1 ] && fold=(--fold-z)
    if [ ! -f "$iso" ]; then
        python3 "${SCRIPTS_DIR}/lib/isolate_gel.py" --input "$snap" --output "$tmp/iso.data" ${fold[@]+"${fold[@]}"}
        mv "$tmp/iso.data" "$iso"
    fi
    for NF in "${NF_GRID[@]}"; do
        nf="${ISOLATED_STEM}_nf${NF}"
        if [ ! -f "${INPUT_DATA_DIR}/${nf}.data" ]; then
            python3 "${SCRIPTS_DIR}/lib/adjust_solvent.py" --input "$iso" --target-nf "$NF" --output "$tmp/${nf}.data" --seed 12345
            mv "$tmp/${nf}.data" "${INPUT_DATA_DIR}/"
        fi
        if [ ! -f "${INPUT_DATA_DIR}/${nf}_solvent_only.data" ] || [ ! -f "${INPUT_DATA_DIR}/${ISOLATED_STEM}_polymer_only.data" ]; then
            python3 "${SCRIPTS_DIR}/lib/split_gel.py" "${INPUT_DATA_DIR}/${nf}.data" --output-dir "$tmp"
            mv "$tmp/${nf}_solvent_only.data" "${INPUT_DATA_DIR}/"
            # the polymer is the same in every loading: one file serves all
            mv "$tmp/${nf}_polymer_only.data" "${INPUT_DATA_DIR}/${ISOLATED_STEM}_polymer_only.data"
        fi
    done
)
echo "prep: $((${#NF_GRID[@]} * 2 + 2)) input files in ${INPUT_DATA_DIR}"
set +e      # not `prep || ...`: that would switch off the set -e inside prep
prep > "${SWEEP_LOG_DIR}/prep.log" 2>&1; PREP_RC=$?
set -e
[ "$PREP_RC" = 0 ] || { tail -20 "${SWEEP_LOG_DIR}/prep.log"; echo "ERROR: prep failed, nothing submitted (${SWEEP_LOG_DIR}/prep.log)"; exit 1; }

# The sweep's configuration, for the analysis notebook (lib/calib_sweep.py reads these lines)
{
    echo "date        ${SWEEP_TS}"
    echo "snapshot    ${BASE_SNAPSHOT}"
    echo "isolated    ${ISOLATED_STEM}"
    echo "fold_z      ${FOLD_Z}"
    echo "pressures   ${SELECTED[*]}"
    echo "nf_grid     ${NF_GRID[*]}"
    echo "nreps       ${NREPS}"
    echo "steps       ${CALIB_STEPS} (lowP ${CALIB_STEPS_LOWP} at P<=${LOWP_MAX})"
    echo "interaction ${INTERACTION} / ${PURE_INTERACTION}"
    echo "calib_dump  ${CALIB_FRAMES}+1 frames every ${CALIB_DUMP_EVERY}"
    echo "box_freq    ${BOX_FREQ}"
} > "${MANIFEST_DIR}/sweep_config_${SWEEP_TS}.txt"

# ------------------------------------------------------------------
# one job per pressure
# ------------------------------------------------------------------
QUEUED=$(squeue -u "${USER:-$(whoami)}" -h -o %j 2>/dev/null || true)
NSIM=$(( ${#NF_GRID[@]} * NREPS * 2 + 1 ))
for P in "${SELECTED[@]}"; do
    JOB="${JOB_PREFIX}_p${P}"
    if grep -qx "$JOB" <<< "$QUEUED"; then echo "P=${P}: ${JOB} is already queued or running, not submitted again"; continue; fi
    LOWP=$(awk -v p="$P" -v lo="$LOWP_MAX" 'BEGIN{print (p<=lo)?1:0}')
    if [ "$LOWP" = 1 ]; then NSTEPS=$CALIB_STEPS_LOWP; T=$JOB_TIME_LOWP; else NSTEPS=$CALIB_STEPS; T=$JOB_TIME; fi
    BATCH="${SWEEP_LOG_DIR}/${JOB}.batch"
    mkdir -p "${SWEEP_LOG_DIR}/p${P}"
    {
        cat << HEREDOC
#!/usr/bin/env bash
#SBATCH --job-name=${JOB}
#SBATCH --partition=${PARTITION}
#SBATCH --account=${ACCOUNT}
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=${NTASKS}
#SBATCH --cpus-per-task=1
#SBATCH --mem=0
#SBATCH --time=${T}
#SBATCH --output=${SWEEP_LOG_DIR}/${JOB}.log
# Written by calibration_sweep.sh ${SWEEP_TS}

P="${P}"; NSTEPS=${NSTEPS}; NREPS=${NREPS}; NF_GRID=(${NF_GRID[*]})
STEM="${ISOLATED_STEM}"; MIX="${INTERACTION}"; PURE="${PURE_INTERACTION}"
CALIB_INPUT="${INPUT_DATA_DIR}"; CALIB_RUNS="${CALIB_RUNS}"
RUN_LAMMPS="${SCRIPTS_DIR}/run_lammps.sh"; SITE="${SCRIPTS_DIR}/lib/site.sh"
LOGS="${SWEEP_LOG_DIR}/p${P}"; RUN_LIMIT_MIN=${RUN_LIMIT_MIN}
export CALIB_FRAMES=${CALIB_FRAMES} CALIB_DUMP_EVERY=${CALIB_DUMP_EVERY} BOX_FREQ=${BOX_FREQ}
HEREDOC
        cat << 'HEREDOC'

set -uo pipefail                        # no -e: a failed simulation must not end the job
source "$SITE"; set_job_end_time; mpi_env; load_lammps_modules
export LAMMPS_RUNS_OVERRIDE="$CALIB_RUNS" LAMMPS_INPUT_DATA_OVERRIDE="$CALIB_INPUT"
export RUN_RECORDS=0                    # short runs: keep them out of the run log
export LAMMPS_BATCH_SYNCED=1            # no git pull between the simulations of one sweep
JOB_END=${SLURM_JOB_END_TIME:-$(( $(date +%s) + 86400 ))}
echo "====== $SLURM_JOB_NAME | $(date) | $(hostname) | job $SLURM_JOB_ID ======"

# a finished simulation: final data file and calibration dump on disk
run_done() {    # <deck> <dataname> <interaction>
    local d
    for d in "$CALIB_RUNS/$1_$2_$3_"*/; do
        if compgen -G "${d}data_files/pure*_$2_$3_$NSTEPS.data" >/dev/null \
           && [ -s "${d}traj_files/calib_$2_$3_$NSTEPS.lammpstrj" ]; then return 0; fi
    done
    return 1
}

N_OK=0; N_SKIP=0; LONGEST=0; FAILED=(); NOT_RUN=()
simulate() {    # <deck> <input tag> <run tag> <interaction> <seed>
    local deck=$1 tag=$3 inter=$4 seed=$5 name="${STEM}_$3" log="$LOGS/$3.log" now t0 rc nw
    if run_done "$deck" "$name" "$inter"; then N_SKIP=$((N_SKIP + 1)); echo "$tag: finished before, skipped"; return; fi
    now=$(date +%s); t0=$now
    # room for 1.5x the longest simulation so far, plus the 5 min run_lammps.sh keeps before the limit
    if [ $(( JOB_END - now )) -lt $(( LONGEST * 3 / 2 + 360 )) ]; then
        NOT_RUN+=("$tag"); echo "$tag: not started, the job is out of time"; return
    fi
    [ -e "$CALIB_INPUT/$name.data" ] || ln -sfn "$CALIB_INPUT/${STEM}_$2.data" "$CALIB_INPUT/$name.data"
    # run_lammps.sh stops LAMMPS 5 min before SLURM_JOB_END_TIME: handing it an earlier end is the
    # time limit of this one simulation
    local end=$(( now + RUN_LIMIT_MIN * 60 + 300 )); [ "$end" -lt "$JOB_END" ] || end=$JOB_END
    SLURM_JOB_END_TIME=$end bash "$RUN_LAMMPS" "$deck" "$name" "$inter" "$NSTEPS" "" "$P" "$seed" > "$log" 2>&1
    rc=$?; now=$(( $(date +%s) - t0 ))
    if run_done "$deck" "$name" "$inter"; then
        N_OK=$((N_OK + 1)); [ "$now" -le "$LONGEST" ] || LONGEST=$now
        nw=$(grep -c 'FENE bond too long' "$log")
        echo "$tag: done in $((now / 60)) min $((now % 60)) s, FENE warnings $nw$([ $rc -eq 0 ] || echo ", post-processing exit $rc")"
    else
        FAILED+=("$tag"); echo "$tag: FAILED (exit $rc) after $((now / 60)) min: $(grep -m1 -i "^error" "$log" || echo "see $log")"
    fi
}

PRERELAXED=1 simulate pure_polymer polymer_only "polymer_only_pstar$P" "$PURE" 12345
i=0
for NF in "${NF_GRID[@]}"; do
    for (( rep=1; rep<=NREPS; rep++ )); do
        SEED=$(( (i * NREPS + rep) * 11111 ))
        # the isolated gel is equilibrated (PRERELAXED): no harmonic pre-relaxation, a soft push-off instead
        PRERELAXED=1 simulate pure_polymer "nf$NF" "nf${NF}_pstar${P}_rep$rep" "$MIX" "$SEED"
        simulate pure_solvent "nf${NF}_solvent_only" "nf${NF}_solvent_only_pstar${P}_rep$rep" "$PURE" "$SEED"
    done
    i=$((i + 1))
done

echo "====== P=$P: $N_OK done, $N_SKIP finished before, ${#FAILED[@]} failed, ${#NOT_RUN[@]} not started | $(date) ======"
if [ $(( ${#FAILED[@]} + ${#NOT_RUN[@]} )) -gt 0 ]; then
    echo "missing: ${FAILED[*]-} ${NOT_RUN[*]-}"
    echo "to fill the gaps, run calibration_sweep.sh again"
    exit 1
fi
HEREDOC
    } > "$BATCH"
    if [ "$DRY" = 1 ]; then echo "P=${P}: ${BATCH} (${NSIM} simulations, ${T}), not submitted"; continue; fi
    JID=$(sbatch --parsable "$BATCH")
    echo "P=${P}: ${JOB} submitted, job ${JID} (${NSIM} simulations, ${NSTEPS} steps, limit ${T})"
done
echo "logs: ${SWEEP_LOG_DIR}/"
echo "runs: ${CALIB_RUNS}/"
