#!/usr/bin/env python3
"""calib_sweep.py -- files, sync and per-dump measurements of the calibration sweep
(simulations/calibration_sweep), used by calibration_analysis.ipynb (2026-12-16).

  Sweep            the grid of one network's sweep and the names of its files
  sync             pull the finished runs from Expanse (shared login of lib/uniaxial.py)
  measure_dumps    whole-box Voronoi fraction + polymer profile along z of every calibration
                   dump, cached in voronoi_cache.csv: each dump is read once
  lambda_inhomogeneity   the error a non-uniform polymer profile puts into lambda

The grid is read, not restated: from calibration_sweep.sh while that script is set to the
network, otherwise from the sweep_config_*.txt the driver wrote when the sweep was submitted.
"""

from pathlib import Path
import re

import numpy as np
import pandas as pd

import volfrac

SCRIPTS = Path(__file__).resolve().parents[1]
DRIVER = SCRIPTS.parent / 'simulations' / 'calibration_sweep' / 'calibration_sweep.sh'
REMOTE_SWEEP = 'Documents/lammps_runs/calibration_sweep'      # under the home directory on Expanse

N_PROFILE = 40      # z bins of the cached polymer profile (fractions of the box height)


# ---------------------------------------------------------------------------
# The grid
# ---------------------------------------------------------------------------
def network_tag(base_snapshot):
    """'final_config_slab_support_periodic_10beads_wide_rho04_random_1.0_1.0_16000000.data'
    -> '10beads_wide_rho04_random': the label of the network's calibration files."""
    s = re.sub(r'^final_config_(slab_support_)?(periodic_)?', '', base_snapshot)
    return re.sub(r'(_\d+\.\d+_\d+\.\d+)?(_\d+)?(\.data)?$', '', s)


def _grid_from_driver(path=DRIVER):
    s = Path(path).read_text()

    def var(name):
        m = re.search(rf'^{name}=\(?"?([^")#\n]*)', s, re.M)
        if m is None:
            raise ValueError(f'{name} not found in {path}')
        return m.group(1).strip()

    return dict(snapshot=var('BASE_SNAPSHOT'), pressures=var('PRESSURES').split(),
                nf_grid=[int(v) for v in var('NF_GRID').split()], nreps=int(var('NREPS')),
                steps=int(var('CALIB_STEPS')), steps_lowp=int(var('CALIB_STEPS_LOWP')),
                lowp_max=float(var('LOWP_MAX')), box_freq=int(var('BOX_FREQ')),
                interaction=var('INTERACTION'), pure=var('PURE_INTERACTION'), source=Path(path).name)


def _grid_from_config(path):
    d = {}
    for line in Path(path).read_text().splitlines():
        k, _, v = line.partition(' ')
        d[k] = v.strip()
    st = re.match(r'(\d+) \(lowP (\d+) at P<=([\d.]+)\)', d['steps'])
    mix, pure = d['interaction'].split(' / ')
    return dict(snapshot=d['snapshot'], pressures=d['pressures'].split(),
                nf_grid=[int(v) for v in d['nf_grid'].split()], nreps=int(d['nreps']),
                steps=int(st.group(1)), steps_lowp=int(st.group(2)), lowp_max=float(st.group(3)),
                box_freq=int(d.get('box_freq', 10000)),       # 10000 before 2026-12-17
                interaction=mix, pure=pure, source=Path(path).name)


class Sweep:
    """One network's calibration sweep: grid, file names, number of polymer beads."""

    def __init__(self, base_snapshot, data_dir):
        self.base_snapshot, self.data_dir = base_snapshot, Path(data_dir)
        self.tag = network_tag(base_snapshot)
        self.stem = 'isolated_' + re.sub(r'^final_config_|\.data$', '', base_snapshot)
        self.json = volfrac.CALIBRATION_DIR / f'calibration_lambda_{self.tag}.json'
        self.figure = volfrac.CALIBRATION_DIR / f'calibration_summary_{self.tag}.png'
        self.load_grid()

    def load_grid(self):
        drv = _grid_from_driver()
        cfgs = [g for g in map(_grid_from_config, sorted(self.data_dir.glob('sweep_config_*.txt')))
                if g['snapshot'] == self.base_snapshot]
        # the last config of the widest pressure list: an --only test writes a one-pressure config
        last = max(enumerate(cfgs), key=lambda kg: (len(kg[1]['pressures']), kg[0]))[1] if cfgs else None
        if drv['snapshot'] == self.base_snapshot:
            g = drv
            if last and last['nf_grid'] != drv['nf_grid']:
                print(f"WARNING: NF_GRID of {drv['source']} differs from {last['source']}, the grid that "
                      f"was submitted; the files of the old loadings are not read")
        elif last:
            g = last
        else:
            raise ValueError(f"no grid for {self.base_snapshot}: calibration_sweep.sh is set to "
                             f"{drv['snapshot']} and {self.data_dir} has no sweep_config of this network")
        for k, v in g.items():
            setattr(self, k, v)
        return self

    def nsteps(self, P):
        return self.steps_lowp if float(P) <= self.lowp_max else self.steps

    def run(self, kind, P, nf=None, rep=None):
        """'<dataname>_<interaction>_<nsteps>' of a 'mixed', 'solvent' or 'polymer' run."""
        name = {'mixed':   f'{self.stem}_nf{nf}_pstar{P}_rep{rep}_{self.interaction}',
                'solvent': f'{self.stem}_nf{nf}_solvent_only_pstar{P}_rep{rep}_{self.pure}',
                'polymer': f'{self.stem}_polymer_only_pstar{P}_{self.pure}'}[kind]
        return f'{name}_{self.nsteps(P)}'

    def box(self, P, run):
        return self.data_dir / f'p{P}' / f'box_dimensions_{run}.dat'

    def ptens(self, P, run):
        return self.data_dir / f'p{P}' / f'pressure_tensor_{run}.dat'

    def dump(self, P, nf, rep):
        return self.data_dir / f'p{P}' / f"calib_{self.run('mixed', P, nf, rep)}.lammpstrj"

    def points(self):
        return [(P, nf, rep) for P in self.pressures for nf in self.nf_grid
                for rep in range(1, self.nreps + 1)]

    def run_files(self):
        """The files of every run, one list per run, its box_dimensions file last."""
        out = []
        for P in self.pressures:
            def add(run, *dump):
                out.append([*dump, self.ptens(P, run), self.box(P, run)])
            add(self.run('polymer', P))
            for nf in self.nf_grid:
                for rep in range(1, self.nreps + 1):
                    add(self.run('mixed', P, nf, rep), self.dump(P, nf, rep))
                    add(self.run('solvent', P, nf, rep))
        return out

    def files(self):
        return [f for run in self.run_files() for f in run]

    @property
    def n_p(self):
        """Polymer beads, the same in every mixed box: atoms of a dump minus its N_f."""
        for P, nf, rep in self.points():
            fp = self.dump(P, nf, rep)
            if fp.exists():
                with open(fp) as f:
                    for _ in range(3):
                        f.readline()
                    return int(f.readline()) - nf
        raise FileNotFoundError('no calibration dump of this sweep is local yet: run the sync cell')


# ---------------------------------------------------------------------------
# Sync
# ---------------------------------------------------------------------------
_FIND = r"""
cd "$HOME/__SWEEP__" || exit 1
# newest run first; only runs that finished (final data file written), so a sync during
# the sweep cannot bring home a half-written trace
for d in $(ls -dt pure_*___STEM___*/ 2>/dev/null); do
  compgen -G "${d}data_files/pure*___STEM___*.data" >/dev/null || continue
  find -L "$d" \( -name 'box_dimensions_*.dat' -o -name 'pressure_tensor_*.dat' -o -name 'calib_*.lammpstrj' \) -size +0 2>/dev/null
done
ls sweep_manifest/sweep_config_*.txt 2>/dev/null
"""


def _box_cadence(path):
    """Steps between the first two rows of a box_dimensions file (None when it has fewer)."""
    steps = []
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith('#'):
                steps.append(int(float(line.split()[0])))
                if len(steps) == 2:
                    return steps[1] - steps[0]
    return None


def _forget_dumps(sweep, names):
    """Drop dumps from the Voronoi cache: their file was replaced by one of the same name."""
    path = sweep.data_dir / 'voronoi_cache.csv'
    if names and path.exists():
        cache = pd.read_csv(path)
        if cache['file'].isin(names).any():
            cache[~cache['file'].isin(names)].to_csv(path, index=False)


def set_aside_outdated(sweep):
    """Move local files of an earlier submission of the same grid to <data_dir>/superseded/.

    A resubmitted run has the file names of the old one (P = 1.50 was redone on 2026-12-17), so
    an existing file says nothing about which run it is from. The box file does: its cadence is
    the sweep's BOX_FREQ. A run without a current box file is taken as not downloaded; sync
    fetches the box file of a run last, so this also covers a download that was interrupted."""
    moved = []
    for run in sweep.run_files():
        box = run[-1]
        if box.exists() and _box_cadence(box) == sweep.box_freq:
            continue
        for f in run:
            if f.exists():
                dest = sweep.data_dir / 'superseded' / f.parent.name / f.name
                dest.parent.mkdir(parents=True, exist_ok=True)
                f.replace(dest)
                moved.append(f.name)
    _forget_dumps(sweep, moved)
    if moved:
        print(f'{len(moved)} local file(s) are from an earlier submission of this sweep (box size not written '
              f"every {sweep.box_freq} steps) or incomplete: moved to {sweep.data_dir / 'superseded'}")


def sync(sweep, enable=True):
    """Download this network's missing files from Expanse: finished runs only, straight from
    the run folders. Logs in only when something is missing. Files of an earlier submission
    of the same grid are set aside first and downloaded again."""
    set_aside_outdated(sweep)
    missing = {f.name: f for f in sweep.files() if not f.exists()}
    n = len(sweep.files())
    if not missing:
        print(f'All {n} files of {sweep.tag} are local; no login.')
        return
    print(f'{len(missing)} of {n} files of {sweep.tag} are not local.')
    if not enable:
        print('SYNC = False: working with the local files.')
        return
    import uniaxial as uni
    ssh, transport = uni.expanse_login()
    script = _FIND.replace('__SWEEP__', REMOTE_SWEEP).replace('__STEM__', sweep.stem)
    out, err = uni.expanse_run_script(ssh, transport, script, what='listing the sweep')
    remote = {}
    for path in out.split('\n'):
        if path.strip():
            remote.setdefault(path.rsplit('/', 1)[-1], path.strip())      # newest run wins
    # in the order of run_files(): the box file of a run last (set_aside_outdated relies on it)
    todo = [(remote[b], f) for b, f in missing.items() if b in remote]
    _forget_dumps(sweep, [f.name for _, f in todo])
    todo += [(p, sweep.data_dir / b) for b, p in remote.items()
             if b.startswith('sweep_config_') and not (sweep.data_dir / b).exists()]
    print(f'{len(todo)} finished file(s) to download')
    sftp = ssh.open_sftp()
    for k, (rp, lp) in enumerate(todo, 1):
        lp.parent.mkdir(parents=True, exist_ok=True)
        part = lp.with_name(lp.name + '.part')           # an interrupted download is not taken for a file
        sftp.get(f'{REMOTE_SWEEP}/{rp}', str(part))
        part.rename(lp)
        if k % 50 == 0 or k == len(todo):
            print(f'  {k}/{len(todo)}')
    sftp.close()
    ssh.close()
    sweep.load_grid()
    left = sum(not f.exists() for f in sweep.files())
    print('Sync complete' + (f'; {left} file(s) belong to runs that have not finished.' if left else '.'))


# ---------------------------------------------------------------------------
# Per-dump measurements
# ---------------------------------------------------------------------------
def _bead_profile(frames, nbins=N_PROFILE):
    """Polymer bead fraction in nbins equal slices of the box height, pooled over the frames."""
    n_pol, n_all = np.zeros(nbins), np.zeros(nbins)
    for box, typ, xyz in frames.values():
        lo, hi = box['z']
        k = np.minimum((((xyz[:, 2] - lo) / (hi - lo)) % 1.0 * nbins).astype(int), nbins - 1)
        n_all += np.bincount(k, minlength=nbins)
        n_pol += np.bincount(k[typ != volfrac.SOLVENT_TYPE], minlength=nbins)
    return n_pol / np.maximum(n_all, 1)


def measure_dumps(sweep, verbose=True):
    """DataFrame indexed by dump name: phi_vor, phi_vor_se, n_frames, x_prof (polymer bead
    fraction per z slice). Cached in <data_dir>/voronoi_cache.csv and written after every
    dump, so an interrupted pass resumes where it stopped."""
    path = sweep.data_dir / 'voronoi_cache.csv'
    cache = (pd.read_csv(path) if path.exists() else pd.DataFrame(columns=['file', 'phi_vor', 'phi_vor_se', 'n_frames']))
    if 'x_prof' not in cache:
        cache['x_prof'] = None
    cache['x_prof'] = cache['x_prof'].astype(object)
    cache = cache.drop_duplicates('file', keep='last').set_index('file')
    n_vor = n_prof = 0
    for P, nf, rep in sweep.points():
        fp = sweep.dump(P, nf, rep)
        have = fp.name in cache.index
        if not fp.exists() or (have and isinstance(cache.at[fp.name, 'x_prof'], str)):
            continue
        frames = volfrac.stream_traj_frames(fp)
        prof = ' '.join(f'{v:.5f}' for v in _bead_profile(frames))
        if have:                                           # measured before profiles were cached
            cache.at[fp.name, 'x_prof'] = prof
            n_prof += 1
        else:
            phis = np.array([volfrac.phi_voronoi_box(*frames[t]) for t in sorted(frames)])
            se = phis.std(ddof=1) / np.sqrt(len(phis)) if len(phis) > 1 else np.nan
            cache.loc[fp.name, ['phi_vor', 'phi_vor_se', 'n_frames', 'x_prof']] = [phis.mean(), se, len(phis), prof]
            n_vor += 1
            if verbose:
                print(f'  P={P} nf={nf} rep={rep}: phi_f^vor = {phis.mean():.4f} ± {se:.4f}  ({len(phis)} frames)')
        tmp = path.with_suffix('.tmp')
        cache.reset_index().to_csv(tmp, index=False)
        tmp.replace(path)
    n_have = sum(sweep.dump(*p).name in cache.index for p in sweep.points())
    print(f'{n_have}/{len(sweep.points())} dumps measured ({n_vor} new, {n_prof} older ones given their z profile)')
    return cache


def phi_p_profile(row, nf, n_p):
    """phi_p(z) of one box from its cached bead fractions. A polymer bead takes 1/q of the
    Voronoi volume of a solvent bead, with q set by the box's own whole-box phi_f^vor."""
    x = np.array(row['x_prof'].split(), float)
    X, phi_f = n_p / (n_p + nf), float(row['phi_vor'])
    q = X * phi_f / ((1.0 - phi_f) * (1.0 - X))
    return x / (x + q * (1.0 - x))


def lambda_inhomogeneity(phi_p, a, b):
    """lambda(mean phi_p) - lambda measured on a box with the profile phi_p(z), for
    lambda = 1 + a phi_p + b phi_p^2: the measured ratio is the phi_f-weighted mean of the
    local lambda, which equals lambda at the mean composition only in a uniform box."""
    lam = lambda p: 1.0 + a * p + b * p**2
    phi_f = 1.0 - phi_p
    return float(lam(phi_p.mean()) - (lam(phi_p) * phi_f).mean() / phi_f.mean())
