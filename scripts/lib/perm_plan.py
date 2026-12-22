#!/usr/bin/env python3
"""perm_plan.py -- the permeation drive's settings from the compression run of the SAME data file.

    python3 perm_plan.py <DATANAME>            print the plan
    python3 perm_plan.py <DATANAME> --shell    PLAN_* assignments for the batch file to eval
    python3 perm_plan.py record <run_dir>      write the permeation record of a finished live run (see below)

Reads simulations/uniaxial_permeation/compression_records/<DATANAME>.json, which
uniaxial_compression_single.ipynb writes (uni.save_M_record) whenever the level has an unload D_c, and,
when there is one, simulations/uniaxial_permeation/permeation_records/<DATANAME>.json: what an earlier
live permeation run of the same data file measured.
Standard library only: it runs on the cluster's system python.

Rules (edit the constants below, nothing else holds them):
  dP        = 2 EPS_FEED M           feed-face network strain eps_F = dP/(2M); M = the record's zero-strain network
                                     modulus M_zero_net (quadratic fit of the sweep's first levels, 2026-12-22),
                                     which is what the linear relation eps_F = dP/(2M) calls for.  A record
                                     without it (a single level, or one written before that date) gives its
                                     small-strain slope M_small_net, and the plan says which was used.
  NSTEPS    = N_TAU1 tau_1 / dt      tau_1 = L0^2/(pi^2 D_c), D_c = unload (re-swelling) profile fit;
                                     rounded up to STEP_ROUND
  2v / 2d   = STAGE_STEPS each, cut equally (not below STAGE_MIN) until the feed piston's travel, times
              FLUX_SAFETY, fits in the feed reservoir.  Two ways to work that out (2026-12-09):

  with a permeation record (the flux and the room are measured)
      The quantity budgeted is the gap between the feed piston and the outermost polymer bead, because the
      frozen stage halts when that gap reaches the deck's feed_frozen_gap (FROZEN_GAP), long before the
      feed_halt_thick limit that is measured from the Rg top (wide random 10-bead gel: the outermost bead is
      8.5 sigma above the Rg top).
          q       = q_rec dP/dP_rec                        steady flux, linear in dP
          drive   = (dP/dP_rec) (gap_ref - gap_drive_end + q_rec dt (NSTEPS - NSTEPS_rec))
                                                           the gap the ramp and the drive used in the recorded
                                                           run (less than q t: the feed-face flux builds up
                                                           over tau_1), scaled to this dP and drive length
          travel  = FLUX_SAFETY (drive + q dt stage (2 + 1/STRESS_CURVES))
                                                           2v is padded by up to one stress window
          room    = gap_ref - FROZEN_GAP
  without one (first live run of a data file)
      q = dP D_c/(M L0), travel = FLUX_SAFETY q dt (ramp/2 + NSTEPS + 2 stage), room = the record's feed
      thickness - FEED_HALT.  On the wide random 10-bead gel this flux was 12 % below the measured one and the
      room 7.5 sigma too generous for the frozen stage (job 55987856), so the plan says that it is the model.

Not checked: the permeate piston's travel to the box face (the deck's box guard).  The two wet pistons move
together, so it needs margin_perm >= the feed piston's whole travel including the gel's compaction.

The permeation record
---------------------
`record <run_dir>` reads a finished run folder of uniaxial_permeation that has a Phase 2v (vctrl_info, the
main piston_position and gel_dimensions_bb files) and writes permeation_records/<DATANAME>.json: dP, NSTEPS,
q = |vfeed_set| (the mean feed-piston velocity over the end of the drive) and the gap z_feed - zhi_poly in
the reference state and at the end of the drive.  zhi_poly is one bead's position and moves by a sigma or two
from print to print (sd 1.6 sigma at the end of the drive of job 55987856), so each gap uses its mean over the
GAP_WINDOW steps before and the record keeps that sd (gap_sd).  The network is frozen wherever the bead is at
that instant, so Phase 2d can still end early by about gap_sd / (q dt) steps on a plan that fits; the plan
prints the figure.  Run `record` on the cluster after a live run and lsync; the newest run should be the one
recorded.
"""
import json
import math
import os
import re
import sys
from pathlib import Path

EPS_FEED = 0.12          # target network strain at the feed face
N_TAU1 = 4.1             # drive length in tau_1
STEP_ROUND = 100000      # NSTEPS and the stage lengths are multiples of this
STAGE_STEPS = 4000000    # Phase 2v and Phase 2d, each
STAGE_MIN = 1500000      # shortest stage the plan will cut to before it gives up
RAMP_STEPS = 1000000     # the deck's n_ramp x ramp_steps (100 x 10 k)
FEED_HALT = 2.0          # the deck's feed_halt_thick (sigma), from the Rg top: the limit of the model plan
FROZEN_GAP = 1.5         # the deck's feed_frozen_gap (sigma), from the outermost bead: the limit of the measured plan
STRESS_CURVES = 10       # the deck's perm_stress_curves: Phase 2v runs up to stage/STRESS_CURVES longer (window alignment)
FLUX_SAFETY = 1.10       # the live flux is known to about 10 % before the run
GAP_WINDOW = 200000      # record: zhi_poly (the outermost bead) is averaged over this many steps before the ramp and before the drive's end
DT = 0.005

_SIM = Path(__file__).resolve().parents[2] / 'simulations' / 'uniaxial_permeation'
RECORD_DIR = _SIM / 'compression_records'
PERM_RECORD_DIR = _SIM / 'permeation_records'
PERM_NEED = ('dP', 'q', 'nsteps', 'gap_ref', 'gap_drive_end')


def record_path(dataname):
    return RECORD_DIR / f'{dataname}.json'


def perm_record_path(dataname):
    return PERM_RECORD_DIR / f'{dataname}.json'


def load_perm_record(dataname):
    """The permeation record of this data file, or None when there is none or it lacks a field."""
    p = perm_record_path(dataname) if dataname else None
    if p is None or not p.exists():
        return None
    try:
        pm = json.loads(p.read_text())
    except ValueError:
        return None
    if any(not isinstance(pm.get(k), (int, float)) or not pm[k] > 0 for k in PERM_NEED):
        return None
    return pm


def plan(rec, perm=None):
    """dict of the planned settings from a compression record; raises ValueError when a field is missing.
    perm: a permeation record (dict), None = the one stored for rec['dataname'] if any, False = the model."""
    m_key = 'M_zero_net' if isinstance(rec.get('M_zero_net'), (int, float)) and rec['M_zero_net'] > 0 else 'M_small_net'
    need = (m_key, 'Dc_unload', 'L0', 'feed_thickness')
    missing = [k for k in need if not isinstance(rec.get(k), (int, float)) or not rec[k] > 0]
    if missing:
        raise ValueError('record lacks ' + ', '.join(missing))
    M, Dc, L0, feed = (float(rec[k]) for k in need)
    dt = float(rec.get('dt', DT))
    dP = float(f'{2 * EPS_FEED * M:.2g}')
    tau1 = L0 ** 2 / (math.pi ** 2 * Dc)
    nsteps = int(math.ceil(N_TAU1 * tau1 / dt / STEP_ROUND) * STEP_ROUND)
    if perm is None:
        perm = load_perm_record(rec.get('dataname'))
    q_model = dP * Dc / (M * L0)

    if perm:
        frozen_gap = float(os.environ.get('FEED_FROZEN_GAP') or FROZEN_GAP)     # the batch forwards the same knob to the deck
        q = perm['q'] * dP / perm['dP']
        drive = max(0.0, dP / perm['dP'] * (perm['gap_ref'] - perm['gap_drive_end'] + perm['q'] * dt * (nsteps - perm['nsteps'])))
        room = perm['gap_ref'] - frozen_gap

        def travel(stage):
            return FLUX_SAFETY * (drive + q * dt * stage * (2.0 + 1.0 / STRESS_CURVES))
    else:
        q, drive, frozen_gap = q_model, None, None
        room = feed - FEED_HALT

        def travel(stage):
            return FLUX_SAFETY * q * dt * (0.5 * RAMP_STEPS + nsteps + 2 * stage)

    stage = STAGE_STEPS
    while stage > STAGE_MIN and travel(stage) > room:
        stage -= STEP_ROUND
    return dict(dP=dP, eps_F=dP / (2 * M), M=M, M_src=m_key, frame=rec.get('STRAIN_FRAME', 'lagrangian'), Dc=Dc, L0=L0, tau1=tau1, nsteps=nsteps, n_tau1=nsteps * dt / tau1,
                q=q, q_model=q_model, stage=stage, travel=travel(stage), room=room, fits=travel(stage) <= room,
                basis='measured' if perm else 'model', perm=perm or None, drive=drive, frozen_gap=frozen_gap, dt=dt,
                run_id=rec.get('run_id', '?'), saved=rec.get('saved', '?'))


def describe(P):
    """The plan as the lines the batch prints."""
    lines = [f">>> permeation plan from compression run {P['run_id']} (record saved {P['saved']}):",
             f"    M = {P['M']:.4f} ({'zero-strain limit' if P['M_src'] == 'M_zero_net' else 'small-strain slope'} {P['M_src']}, {P['frame']} strain), unload D_c = {P['Dc']:.4f}, L0 = {P['L0']:.2f}  ->  tau_1 = {P['tau1']:.0f} tau",
             f"    DP_PISTON = {P['dP']:g}  (eps_F = dP/(2M) = {P['eps_F']:.3f})",
             f"    NSTEPS = {P['nsteps']}  ({P['n_tau1']:.2f} tau_1)",
             f"    VCTRL_STEPS = FROZEN_STEPS = {P['stage']}"
             + ('' if P['stage'] == STAGE_STEPS else f"  (cut from {STAGE_STEPS} for the feed reservoir)")]
    if P['basis'] == 'measured':
        pm = P['perm']
        lines += [f"    flux q = {P['q']:.2e} sigma/tau, measured: {pm['q']:.2e} at dP {pm['dP']:g} in job {pm.get('job', '?')} "
                  f"({pm.get('run_name', '?')}); the model dP D_c/(M L0) gives {P['q_model']:.2e}",
                  f"    feed piston to outermost bead: {pm['gap_ref']:.1f} sigma in the reference state, ramp + drive take {P['drive']:.1f}, "
                  f"2v + 2d {P['travel'] / FLUX_SAFETY - P['drive']:.1f};  x{FLUX_SAFETY:g} = {P['travel']:.1f} of {P['room']:.1f} "
                  f"available above the frozen-stage limit ({P['frozen_gap']:g})"]
        if pm.get('gap_sd'):
            lines += [f"    the outermost bead moves by +-{pm['gap_sd']:.1f} sigma (sd), about +-{pm['gap_sd'] / (P['q'] * P['dt']) / 1e6:.1f} M steps on where Phase 2d would halt"]
    else:
        lines += [f"    feed piston travel {P['travel']:.1f} sigma (q = {P['q']:.2e} sigma/tau, x{FLUX_SAFETY:g}) of {P['room']:.1f} available",
                  "    NOTE: no permeation record for this data file, so the flux is the model dP D_c/(M L0) and the room is counted to",
                  f"          {FEED_HALT:g} sigma above the Rg top. The frozen stage stops {FROZEN_GAP:g} sigma above the outermost bead instead and may end",
                  "          early. After this run: python3 scripts/lib/perm_plan.py record <run_dir>, then lsync."]
    return '\n'.join(lines)


# ---------------------------------------------------------------------------------------------
#  record: a finished live run -> permeation_records/<DATANAME>.json
# ---------------------------------------------------------------------------------------------
def _table(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            try:
                rows.append([float(v) for v in line.split()])
            except ValueError:
                continue
    if not rows:
        raise ValueError(f'no data rows in {path}')
    return sorted(rows)


def _at(rows, step, col):
    """Column `col` at `step`, linear between rows, clamped at the ends."""
    if step <= rows[0][0]:
        return rows[0][col]
    for a, b in zip(rows, rows[1:]):
        if step <= b[0]:
            return a[col] + (b[col] - a[col]) * (step - a[0]) / (b[0] - a[0]) if b[0] > a[0] else b[col]
    return rows[-1][col]


def make_perm_record(run_dir):
    """Permeation record (dict) of the run folder `run_dir`; raises ValueError when the run has no Phase 2v files."""
    run_dir = Path(run_dir).resolve()
    out = run_dir / 'output_files'
    infos = sorted((out / 'permeation_data').glob('vctrl_info_*_v.dat'))
    if len(infos) != 1:
        raise ValueError(f'{len(infos)} vctrl_info_*_v.dat files in {out / "permeation_data"}: the record needs one run with a Phase 2v')
    m = re.match(r'^vctrl_info_(.+)_(\d+(?:\.\d+)?_\d+(?:\.\d+)?)_(\d+)_v\.dat$', infos[0].name)
    if not m:
        raise ValueError(f'cannot read data file, interaction and NSTEPS from the name {infos[0].name}')
    dataname, interaction, nsteps = m.group(1), m.group(2), int(m.group(3))
    stem = f'{dataname}_{interaction}_{nsteps}'
    info = {}
    for line in infos[0].read_text().splitlines():
        s = line.split()
        if len(s) == 2 and not line.startswith('#'):
            try:
                info[s[0]] = float(s[1])
            except ValueError:
                pass
    missing = [k for k in ('vfeed_set', 'dP_drive', 'step_start') if not info.get(k)]
    if missing:
        raise ValueError(f'{infos[0].name} lacks ' + ', '.join(missing))
    pist = _table(out / 'piston_data' / f'piston_position_{stem}.dat')            # step z_feed z_perm
    bb = _table(out / 'volume_data' / f'gel_dimensions_bb_{stem}.dat')            # step Lx Ly Lz zlo_poly zhi_poly
    drive_end = int(info['step_start'])
    ramp_start = drive_end - nsteps - RAMP_STEPS
    if pist[-1][0] < drive_end or pist[0][0] > ramp_start:
        raise ValueError(f'piston_position_{stem}.dat covers steps {pist[0][0]:.0f} to {pist[-1][0]:.0f}, not the ramp start '
                         f'{ramp_start} to the drive end {drive_end}')

    def top(step):
        """mean and sd of zhi_poly over the GAP_WINDOW steps up to `step`"""
        z = [r[5] for r in bb if step - GAP_WINDOW <= r[0] <= step] or [_at(bb, step, 5)]
        mean = sum(z) / len(z)
        return mean, math.sqrt(sum((v - mean) ** 2 for v in z) / len(z))

    (top_ref, _), (top_end, top_sd) = top(ramp_start), top(drive_end)
    rec = dict(dataname=dataname, run_name=run_dir.name, dP=info['dP_drive'], nsteps=nsteps, dt=DT, ramp_steps=RAMP_STEPS,
               q=abs(info['vfeed_set']), step_ramp_start=ramp_start, step_drive_end=drive_end,
               gap_ref=_at(pist, ramp_start, 1) - top_ref, gap_drive_end=_at(pist, drive_end, 1) - top_end, gap_sd=top_sd,
               z_feed_ref=_at(pist, ramp_start, 1), z_perm_ref=_at(pist, ramp_start, 2),
               z_feed_drive_end=_at(pist, drive_end, 1), z_perm_drive_end=_at(pist, drive_end, 2))
    ri = run_dir / 'run_info.txt'
    if ri.exists():
        txt = ri.read_text()
        j = re.search(r'^slurm job:\s+(\d+)', txt, re.M)
        if j:
            rec['job'] = int(j.group(1))
        s = re.search(r'-var seat_support (\S+)', txt)
        rec['seat_support'] = s.group(1) if s else 'deck default'
    return rec


def write_perm_record(run_dir):
    import datetime
    rec = make_perm_record(run_dir)
    rec['saved'] = datetime.datetime.now().isoformat(timespec='minutes')
    p = perm_record_path(rec['dataname'])
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec, indent=1) + '\n')
    print(f"permeation record written: {p}\n"
          f"    job {rec.get('job', '?')}, dP {rec['dP']:g}, NSTEPS {rec['nsteps']}: q = {rec['q']:.3e} sigma/tau (q/dP = {rec['q'] / rec['dP']:.3e});\n"
          f"    feed piston to outermost bead {rec['gap_ref']:.2f} sigma in the reference state, {rec['gap_drive_end']:.2f} at the end of the drive "
          f"(bead position sd {rec['gap_sd']:.2f})")
    return rec


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    if argv[1] == 'record':
        if len(argv) != 3:
            sys.exit('usage: perm_plan.py record <run_dir>')
        try:
            write_perm_record(argv[2])
        except (ValueError, OSError) as e:
            print(f'perm_plan record: {e}', file=sys.stderr)
            return 5
        return 0
    dataname, shell = argv[1], '--shell' in argv[2:]
    p = record_path(dataname)
    if not p.exists():
        print(f'perm_plan: no compression record for this data file ({p.name} not in {RECORD_DIR})', file=sys.stderr)
        return 2
    try:
        rec = json.loads(p.read_text())
        rec.setdefault('dataname', dataname)
        P = plan(rec)
    except ValueError as e:
        print(f'perm_plan: {p}: {e}', file=sys.stderr)
        return 3
    print(describe(P), file=sys.stderr if shell else sys.stdout)
    if not P['fits']:
        print(f"perm_plan: the feed reservoir is too short even with {STAGE_MIN}-step stages; rebuild the data file "
              f"with a larger --margin-feed or set the lengths by hand", file=sys.stderr)
        return 4
    if shell:
        print(f"PLAN_DP={P['dP']:g} PLAN_NSTEPS={P['nsteps']} PLAN_STAGE={P['stage']}")
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
