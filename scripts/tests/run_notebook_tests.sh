#!/bin/bash
# run_notebook_tests.sh -- execute the two-piston and bulk-modulus notebooks headlessly (nbconvert)
# against the synthetic flow_data_local tree from make_fixtures.py, with the
# sync cell disabled and the Config pointed at the fixtures (2026-09-16).
# Usage: bash scripts/tests/run_notebook_tests.sh [python] [fixture_root]
set -u
export LAMMPS_NO_PERM_RECORD=1   # save_M_record: no compression record in the repository from fixtures
PY=${1:-python3}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS="$(dirname "$HERE")"
ROOT=${2:-${TMPDIR:-/tmp}/lammps_plot_fixtures}
# always regenerate: a tree left by an older layout (before the 2026-11-18 rename) fails every notebook with "run the sync cell"
rm -rf "$ROOT/flow_data_local"
$PY "$HERE/make_fixtures.py" "$ROOT" || exit 1
OUT="$ROOT/notebooks"; mkdir -p "$OUT"
fail=0
run_nb () {   # name  python-rewrite-expression
    local nb=$1 rewrite=$2
    $PY - "$SCRIPTS/$nb" "$OUT/$nb" "$ROOT" <<PYEOF
import sys, json
src, dst, root = sys.argv[1], sys.argv[2], sys.argv[3]
nb = json.load(open(src))
for c in nb['cells']:
    if c['cell_type'] != 'code':
        continue
    s = ''.join(c['source'])
    s = s.replace('SYNC, FORCE_SYNC = True, False', 'SYNC, FORCE_SYNC = False, False')
    # nbconvert starts the kernel in the copy's directory: make the scripts/lib path absolute (analysis + converter notebooks)
    scripts = str(__import__('pathlib').Path(src).resolve().parent)
    s = s.replace("LIB = Path('lib').resolve()", 'LIB = Path(r"' + scripts + '/lib")')
    s = s.replace("input_file = s2p.DEFAULT_INPUT", 'input_file = r"' + scripts + '/" + s2p.DEFAULT_INPUT')
    s = s.replace("input_file = s2p.SMOKE_INPUT", 'input_file = r"' + scripts + '/" + s2p.SMOKE_INPUT')
    $rewrite
    c['source'] = s
json.dump(nb, open(dst, 'w'))
PYEOF
    ( cd "$SCRIPTS" && $PY -m jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=600 \
        --output "$OUT/executed_$nb" "$OUT/$nb" ) > "$OUT/$nb.log" 2>&1
    if [ $? -eq 0 ]; then echo "  OK   $nb"; else echo "  FAIL $nb  (see $OUT/$nb.log)"; grep -m3 -E "Error|Exception" "$OUT/$nb.log"; fail=1; fi
}
echo "=== notebooks (fixtures under $ROOT)"
run_nb uniaxial_compression_single.ipynb "s = __import__('re').sub(r'RUN_ID\\s*=\\s*\"[^\"]*\",', 'RUN_ID      = \"fixture_comp\", base_dir=\"' + root + '/flow_data_local\",', s); s = __import__('re').sub(r'DATANAME\\s*=\\s*\"[^\"]*\"', 'DATANAME    = \"fixture_slab\"', s); s = __import__('re').sub(r'NSTEPS\\s*=\\s*[0-9]+,', 'NSTEPS      = None,', s); s = s.replace('VOR_ENABLE = True,', 'VOR_ENABLE = False,')"
# NSTEPS -> None: the sweep notebook may carry a per-level {level: tag} dict of a real run (since 2026-12-02); the fixtures have their own tags
run_nb uniaxial_compression_sweep.ipynb "s = __import__('re').sub(r'RUN_ID\\s*=\\s*\"[^\"]*\",', 'RUN_ID      = \"fixture_comp\", base_dir=\"' + root + '/flow_data_local\",', s); s = __import__('re').sub(r'DATANAME\\s*=\\s*\"[^\"]*\"', 'DATANAME    = \"fixture_slab\"', s); s = __import__('re').sub(r'COMP_LEVELS\\s*=\\s*\\[[^\\]]*\\]', 'COMP_LEVELS = [\"0.05\", \"0.10\"]', s); s = __import__('re').sub(r'NSTEPS\\s*=\\s*(?:\\{[^}]*\\}|[0-9]+),', 'NSTEPS      = None,', s); s = s.replace('VOR_ENABLE = True,', 'VOR_ENABLE = False,')"
run_nb uniaxial_permeation_single.ipynb "s = __import__('re').sub(r'RUN_ID\\s*=\\s*\"[^\"]*\",', 'RUN_ID      = \"fixture_perm\", base_dir=\"' + root + '/flow_data_local\",', s); s = __import__('re').sub(r'DATANAME\\s*=\\s*\"[^\"]*\"', 'DATANAME    = \"fixture_slab\"', s); s = __import__('re').sub(r'NSTEPS\\s*=\\s*[0-9]+,', 'NSTEPS      = None,', s); s = __import__('re').sub(r'PERM_FROZEN_END\\s*=\\s*[0-9]+,', 'PERM_FROZEN_END = 0,', s); s = s.replace('VOR_ENABLE = True,', 'VOR_ENABLE = False,')"
# bulk-modulus notebooks (2026-09-29) on the six-plate fixture (built from a known K; dt_lj = the fixture's)
BULK_RW="s = s.replace('VOR_ENABLE = True,', 'VOR_ENABLE = False,'); s = __import__('re').sub(r'RUN_ID\\s*=\\s*\"[^\"]*\",', 'RUN_ID      = \"fixture_bulk\", base_dir=\"' + root + '/flow_data_local\", dt_lj=0.5,', s); s = __import__('re').sub(r'DATANAME\\s*=\\s*\"[^\"]*\"', 'DATANAME    = \"fixture_cube\"', s)"
run_nb isotropic_compression_single.ipynb "$BULK_RW"
run_nb isotropic_compression_sweep.ipynb "$BULK_RW; s = __import__('re').sub(r'COMP_LEVELS\\s*=\\s*\\[[^\\]]*\\]', 'COMP_LEVELS = [\"0.05\", \"0.10\"]', s)"
# the six-plate converter notebook on a small generated gel (no cluster file needed)
$PY - "$SCRIPTS" "$ROOT" <<'PYEOF' || fail=1
import sys, json
scripts, root = sys.argv[1], sys.argv[2]
ns = {}
sys.path.insert(0, scripts + '/lib')
from data_file_generator import generate_gel_slab
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    generate_gel_slab(5, 3, 3, 3, 0.45, 9.0, 3.0, 9.0, 3.0, 0.5, 0.0, 0.1, 0.8, root + '/cube_input.data', pre_swell=1.0, include_walls=False)
print('  generated', root + '/cube_input.data')
PYEOF
echo "  add_more_plates_to_gel.py (CLI, six_plates + x_plates on the generated cube)"
for LAY in six_plates x_plates; do
    $PY "$SCRIPTS/lib/add_more_plates_to_gel.py" --input "$ROOT/cube_input.data" --layout $LAY --bath-margin-xy 5 --reservoir-z 5 --plate-overhang 3 --no-log > "$ROOT/amp_$LAY.log" 2>&1 \
        && echo "  OK   add_more_plates_to_gel.py --layout $LAY" || { echo "  FAIL add_more_plates_to_gel.py --layout $LAY (see $ROOT/amp_$LAY.log)"; fail=1; }
done
# the converter notebook runs the real converter (needs a slab file); skipped when absent
if [ -f "$SCRIPTS/../../lammps_data_files_local/final_config_slab_support_periodic_10beads_wide_rho04_random_1.0_1.0_16000000.data" ]; then
    run_nb slab_two_pistons_periodic.ipynb "s = s.replace('log_info           = True,', 'log_info           = False,').replace('output_file        = None,', 'output_file        = \"' + root + '/converter_test.data\",')"
else
    echo "  SKIP slab_two_pistons_periodic.ipynb (no slab data file on this machine)"
fi
[ $fail = 0 ] && echo "NOTEBOOK TESTS: OK" || { echo "NOTEBOOK TESTS: FAILED"; exit 1; }
