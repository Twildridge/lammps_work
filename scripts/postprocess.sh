#!/bin/bash
# postprocess.sh -- the plots of a finished run directory. run_lammps.sh and continue_sim.sh call
# it; run it by hand on any run dir whose job skipped the step (no MD, no MPI):
#
#   bash postprocess.sh <run_dir> <folder> <dataname> <interaction> <totsteps> [oldsteps]
#
# STRAINS / COMPRESSIONS (environment, space-separated) are the sweep levels whose _g<level> /
# _c<level> files the sweep plotters overlay.
set -u
if [ $# -lt 5 ]; then
    sed -n '2,9p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    exit 1
fi
RUN_DIR=$1; FOLDER=$2; DATANAME=$3; INTERACTION=$4; TOTSTEPS=$5; OLDSTEPS=${6:-0}
STEM="${DATANAME}_${INTERACTION}_${TOTSTEPS}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/lib/site.sh"
LIB="$SCRIPT_DIR/lib"

cd "$RUN_DIR" || { echo "Error: run directory not found: $RUN_DIR"; exit 1; }
echo "======================================"
echo "Post-processing $FOLDER  stem $STEM  in $RUN_DIR"
echo "======================================"
load_python_module
python -c "import numpy; print('numpy', numpy.__version__)"

FAILED=0
try() { "$@" || { echo "  WARNING: $(basename "$2") failed (skipping)"; FAILED=1; }; }

try python "$LIB/plot_lammps_log.py" . "$STEM"
case "$FOLDER" in
    pure_solvent|pure_polymer)
        if [ "${PHASE_SWEEP:-0}" = 1 ]; then      # pressure sweep: the equation of state
            try python "$LIB/plot_eos.py" . "$DATANAME" "$INTERACTION"
        else                                      # single state point
            try python "$LIB/plot_stress_profiles.py" . "$STEM" "$OLDSTEPS"
            try python "$LIB/plot_piston_data.py" . "$STEM" "$OLDSTEPS"
        fi ;;
    simple_shear)
        try python "$LIB/plot_shear_strain_sweep.py" . "$STEM" "${STRAINS:-0.1}"
        try python "$LIB/plot_piston_data.py" . "$STEM" "$OLDSTEPS" ;;
    uniaxial_compression|isotropic_compression)
        # every level's _c<level> curves on one figure per quantity, plus the whole-run piston file
        try python "$LIB/plot_compression_strain_sweep.py" . "$STEM" "${COMPRESSIONS:-0.1}" "$OLDSTEPS"
        try python "$LIB/plot_piston_data.py" . "$STEM" "$OLDSTEPS" ;;
    *)  # slab_with_support, chain_length_testing, uniaxial_permeation
        try python "$LIB/plot_stress_profiles.py" . "$STEM" "$OLDSTEPS"
        try python "$LIB/plot_piston_data.py" . "$STEM" "$OLDSTEPS" ;;
esac

# Solvent chemical potential (decks with -var chempot 1: uniaxial_permeation since 2026-12-09). Each position dump
# traj_files/mu_traj_<tag>.lammpstrj is reduced to output_files/chemical_potential/mu_profile_<tag>.dat (lib/chempot.py:
# Widom insertion sums per z-bin and frame; MU_NPER insertions per sigma^3, MU_PROCS frames at a time) and then
# deleted, since the table holds everything the notebooks read. KEEP_MU_TRAJ=1 keeps the dumps. A table that already
# exists is not rebuilt.
for MU_TRAJ in traj_files/mu_traj_*.lammpstrj; do
    [ -f "$MU_TRAJ" ] || continue
    MU_TAG=$(basename "$MU_TRAJ" .lammpstrj); MU_TAG=${MU_TAG#mu_traj_}
    MU_OUT="output_files/chemical_potential/mu_profile_${MU_TAG}.dat"
    if [ ! -s "$MU_OUT" ]; then
        try python "$LIB/chempot.py" reduce "$MU_TRAJ" --out "$MU_OUT" \
            --planes "output_files/chemical_potential/mu_planes_${MU_TAG}.dat" \
            --interaction "$INTERACTION" --nper "${MU_NPER:-8}"
    fi
    if [ -s "$MU_OUT" ] && [ "${KEEP_MU_TRAJ:-0}" != 1 ]; then rm -f "$MU_TRAJ"; fi
done
echo "Done: $RUN_DIR"
exit $FAILED
