#!/usr/bin/env python3
"""rerun_notebooks.py -- execute analysis notebooks IN PLACE on the local data, without the sync (2026-12-21).

    python scripts/tests/rerun_notebooks.py                      # every notebook of ORDER, in order
    python scripts/tests/rerun_notebooks.py uniaxial_compression_sweep.ipynb manuscript_figures.ipynb

Each notebook is executed from scripts/ with its sync switch turned off for the run (SYNC = False: no
login, no download; a notebook whose files are not under flow_data_local/ fails at its load cell and is
reported).  The switch is put back before the notebook is written, so the file differs from before only
in its outputs.  A failed notebook is left untouched.

ORDER is the order that keeps the record files right: a notebook that writes a record runs before the
ones that read it, and where two notebooks write the same *_record_latest.json the one whose record the
others should find runs last (uniaxial sweep after single; shear single after the lattice sweep).
"""
import re
import sys
import time
from pathlib import Path

import nbformat
from nbclient import NotebookClient
from nbclient.exceptions import CellExecutionError

SCRIPTS = Path(__file__).resolve().parent.parent
ORDER = ['simple_shear_sweep.ipynb', 'simple_shear_single.ipynb',                  # G_record_latest.json <- the single (random gel)
         'uniaxial_compression_single.ipynb', 'uniaxial_compression_sweep.ipynb',  # M_record_latest.json <- the sweep
         'isotropic_compression_single.ipynb', 'isotropic_compression_sweep.ipynb',   # reads the M and G records
         'uniaxial_permeation_single.ipynb',                                       # reads the compression record (M_RECORD)
         'chain_length_comparison.ipynb', 'manuscript_figures.ipynb', 'error_analysis.ipynb']
SYNC_OFF = [(re.compile(r'^(\s*SYNC, FORCE_SYNC\s*=\s*)True, False', re.M), r'\1False, False'),
            (re.compile(r'^(\s*SYNC_EQ, SYNC_COMP, FORCE_SYNC\s*=\s*)True, False, False', re.M), r'\1False, False, False')]


def rerun(name, timeout=7200):
    path = SCRIPTS / name
    nb = nbformat.read(path, as_version=4)
    original = {}
    for i, c in enumerate(nb.cells):
        if c.cell_type != 'code':
            continue
        src = c.source
        for pat, sub in SYNC_OFF:
            src = pat.sub(sub, src)
        if src != c.source:
            original[i], c.source = c.source, src
    t0 = time.time()
    try:
        NotebookClient(nb, timeout=timeout, kernel_name='python3', resources={'metadata': {'path': str(SCRIPTS)}}).execute()
    except CellExecutionError as e:
        msg = str(e).strip().splitlines()
        print(f'  FAIL {name} after {time.time() - t0:.0f} s:  {msg[-1][:300] if msg else e}')
        return False
    for i, src in original.items():
        nb.cells[i].source = src
    nbformat.write(nb, path)
    print(f'  OK   {name}   ({time.time() - t0:.0f} s, sync off in {len(original)} cell(s))')
    return True


if __name__ == '__main__':
    names = sys.argv[1:] or ORDER
    bad = [n for n in names if not rerun(n)]
    print('RERUN: OK' if not bad else 'RERUN: FAILED  ' + ' '.join(bad))
    sys.exit(1 if bad else 0)
