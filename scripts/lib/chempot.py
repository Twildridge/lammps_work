#!/usr/bin/env python3
"""chempot.py -- solvent chemical potential profile mu_s(z) across the permeation cell (2026-12-09).

What is computed
----------------
For every z-bin of a trajectory frame

    mu_s(z)/kT = ln(rho_s(z) Lambda^3) + mu_ex(z)/kT,      mu_ex(z)/kT = -ln < exp(-dU/kT) >_z

rho_s(z)   solvent number density of the bin: solvent beads / sampled bin volume (polymer-occupied space included)
dU         energy of a test solvent bead placed at a uniformly random point of the bin, with every polymer and
           solvent bead (Widom insertion).  The potential is the WCA the forces of the decks correspond to:
           4 eps [(s/r)^12 - (s/r)^6] - U(rc), cut at rc.  The decks set pair_modify shift yes since 2026-12-14; earlier runs
           left lj/cut unshifted, but a constant step at the cutoff exerts no force, so their trajectories sample
           the same shifted potential and this reduction applies to both.
Lambda (thermal de Broglie wavelength) is the same everywhere at constant T and cancels in every difference of mu_s, the
only thing reported; the code sets Lambda = sigma, i.e. it stores ln(rho_s sigma^3).

The ideal part ln(rho_s Lambda^3) and the excess part mu_ex each jump at a gel face (the solvent density falls, the insertion
gets harder) and only their sum is a physical quantity: at equilibrium rho_s(z) Lambda^3 = e^{mu/kT} <exp(-dU/kT)>_z point by
point, so the sum is uniform across an interface, and it stays exact for a bin that straddles one as long as the
density and the insertion average are taken over the same volume and the same frames.  That is why both come from
the same frames and the same bins here.

Not sampled: the slab within rc of either wet piston's plane.  The pistons interact with the solvent, and their
dense sheets would have to be summed separately; test points and solvent beads there are left out, and the bin
volume is reduced accordingly (column `vol`).  The support plate does not interact with the solvent (pair_coeff
3 4 0.0) and is ignored: nothing is left out around it.

Two parts
---------
reduce   (cluster, after the run: scripts/postprocess.sh)  trajectory -> a small text table of per-frame, per-bin
         sums, `mu_profile_<stem>[_<stage>].dat`.  The trajectory can then be deleted.
             python chempot.py reduce <traj.lammpstrj> --out <mu_profile.dat> [--planes <mu_planes.dat>]
load_profile / profile / PureSolvent / p_from_mu   (notebooks: lib/uniaxial.py add_perm_chempot)

Noise (random 10-bead wide gel, 79 x 79 sigma^2 cross-section, 1 sigma bins): 0.06 kT per bin per frame, of which
~0.05 is the configuration itself and the rest the insertion sampling (0.033 at 4 insertions/sigma^3, 0.023 at 8).
The pressure drop of a drive is ~0.1 kT in mu_s, so ~200 independent frames per stage give +-0.005 kT per bin.
"""
import argparse
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np

RC_DEFAULT = 1.122                       # the decks' pair_coeff cutoff (2^(1/6) rounded)
POLYMER_TYPES, SOLVENT_TYPE, FEED_TYPE, PERM_TYPE = (1, 2), 3, 5, 6
COLUMNS = ('step', 'z_feed', 'z_perm', 'k', 'z_lo', 'vol', 'n_ins', 'sum_e', 'sum_e2', 'n_solv', 'n_poly')


# ---------------------------------------------------------------------------------------------
#  reduce: trajectory -> per-frame, per-bin sums
# ---------------------------------------------------------------------------------------------
def _frames(path):
    """-> (step, box[3, 2], column names, raw atom lines as one bytes blob) per frame of a LAMMPS text dump."""
    with open(path, 'rb') as fh:
        while True:
            head = [fh.readline() for _ in range(9)]
            if not head[8]:
                return
            n = int(head[3])
            box = np.array([[float(v) for v in head[i].split()[:2]] for i in (5, 6, 7)])
            cols = head[8].decode().split()[2:]
            yield int(head[1]), box, cols, b''.join(fh.readline() for _ in range(n))


def read_planes(path):
    """mu_planes file of the deck (step z_feed z_perm) -> (steps, z_feed, z_perm), or None."""
    if path is None or not Path(path).exists():
        return None
    a = np.atleast_2d(np.loadtxt(path, comments='#'))
    if a.size == 0 or a.shape[1] < 3:
        return None
    o = np.argsort(a[:, 0])
    return a[o, 0], a[o, 1], a[o, 2]


def _wca_sum(d, eps, rc, shift):
    """sum over the neighbor columns of eps * (4 (r^-12 - r^-6) - U(rc)); missing neighbors (inf) give 0."""
    ok = np.isfinite(d)
    s6 = np.where(ok, d, 1.0) ** -6
    return np.where(ok, eps * (4.0 * (s6 * s6 - s6) - shift), 0.0).sum(1)


def reduce_frame(job):
    """One frame -> rows [k, z_lo, vol, n_ins, sum_e, sum_e2, n_solv, n_poly] for every bin with sampled volume,
    plus (step, z_feed, z_perm).  job = (index, step, box, cols, blob, planes, opts)."""
    from scipy.spatial import cKDTree
    idx, step, box, cols, blob, planes, o = job
    a = np.array(blob.split(), dtype=np.float64).reshape(-1, len(cols))
    typ = a[:, cols.index('type')].astype(int)
    L = box[:, 1] - box[:, 0]
    xyz = (a[:, [cols.index(c) for c in ('x', 'y', 'z')]] - box[:, 0]) % L          # box-relative, wrapped
    pol, sol = np.isin(typ, POLYMER_TYPES), typ == SOLVENT_TYPE
    if (typ == FEED_TYPE).any() and (typ == PERM_TYPE).any():                        # pistons in the dump: their own planes
        z_feed, z_perm = xyz[typ == FEED_TYPE, 2].mean(), xyz[typ == PERM_TYPE, 2].mean()
    elif planes is not None:
        z_feed = float(np.interp(step, planes[0], planes[1])) - box[2, 0]
        z_perm = float(np.interp(step, planes[0], planes[2])) - box[2, 0]
    else:
        raise ValueError('no piston atoms (types 5, 6) in the dump and no --planes file: the piston planes are unknown')
    lo, hi = min(z_feed, z_perm) + o['rc'], max(z_feed, z_perm) - o['rc']            # sampled slab
    bw, area = o['bin'], L[0] * L[1]
    nz = int(np.ceil(L[2] / bw))
    edges = np.arange(nz + 1) * bw
    vol = area * np.clip(np.minimum(edges[1:], hi) - np.maximum(edges[:-1], lo), 0.0, None)
    inter = pol | sol
    eps_all = np.where(sol, o['eps_ss'], o['eps_sp'])[inter]
    tree = cKDTree(xyz[inter], boxsize=L)
    shift = 4.0 * (o['rc'] ** -12 - o['rc'] ** -6)
    rng = np.random.default_rng([o['seed'], idx])
    n_tot = int(round(o['nper'] * area * (hi - lo)))
    n_ins, s1, s2 = np.zeros(nz), np.zeros(nz), np.zeros(nz)
    for start in range(0, n_tot, o['chunk']):
        m = min(o['chunk'], n_tot - start)
        p = rng.random((m, 3)) * [L[0], L[1], hi - lo] + [0.0, 0.0, lo]
        k = o['k']
        while True:                                                                  # enough neighbor columns for the densest point
            d, j = tree.query(p, k=k, distance_upper_bound=o['rc'], workers=o['workers'])
            if not np.isfinite(d[:, -1]).any():
                break
            k *= 2
        e = np.exp(-_wca_sum(d, eps_all[np.minimum(j, len(eps_all) - 1)], o['rc'], shift) / o['temp'])
        ib = np.minimum((p[:, 2] / bw).astype(int), nz - 1)
        n_ins += np.bincount(ib, minlength=nz)
        s1 += np.bincount(ib, e, nz)
        s2 += np.bincount(ib, e * e, nz)
    zs = xyz[sol, 2]
    zs = zs[(zs > lo) & (zs < hi)]
    n_solv = np.bincount(np.minimum((zs / bw).astype(int), nz - 1), minlength=nz)
    zp = xyz[pol, 2]
    zp = zp[(zp > lo) & (zp < hi)]
    n_poly = np.bincount(np.minimum((zp / bw).astype(int), nz - 1), minlength=nz)
    keep = np.where(vol > 0)[0]
    rows = np.column_stack([keep, edges[keep] + box[2, 0], vol[keep], n_ins[keep], s1[keep], s2[keep], n_solv[keep], n_poly[keep]])
    return step, z_feed + box[2, 0], z_perm + box[2, 0], rows


def n_procs(want=0):
    if want and want > 0:
        return int(want)
    try:
        n = len(os.sched_getaffinity(0))                                             # the cores this job may use (Linux)
    except AttributeError:
        n = os.cpu_count() or 1
    return max(1, min(n, 32))


def reduce(traj, out, planes=None, nper=8.0, bin_width=1.0, rc=RC_DEFAULT, eps_ss=1.0, eps_sp=1.0, temp=1.0,
           procs=0, seed=20261209, every=1, verbose=True):
    """Trajectory -> mu_profile table `out`.  Frames are reduced `procs` at a time (0 = the cores available, at most
    32); each needs ~0.5 GB.  every > 1 keeps every n-th frame."""
    import multiprocessing as mp
    planes = read_planes(planes)
    procs = n_procs(procs)
    opts = dict(rc=float(rc), bin=float(bin_width), nper=float(nper), eps_ss=float(eps_ss), eps_sp=float(eps_sp),
                temp=float(temp), seed=int(seed), chunk=400000, k=24, workers=1 if procs > 1 else -1)
    t0 = time.time()
    n_done = 0
    out = Path(out)
    tmp = out.with_suffix(out.suffix + '.part')
    with open(tmp, 'w') as fo:
        fo.write('# mu_profile v1 -- Widom insertion sums per z-bin and frame (scripts/lib/chempot.py reduce)\n')
        fo.write(f'# traj {Path(traj).name}\n')
        fo.write('# meta ' + ' '.join(f'{k}={opts[k]}' for k in ('rc', 'bin', 'nper', 'eps_ss', 'eps_sp', 'temp', 'seed')) + '\n')
        fo.write('# vol = sampled volume of the bin (the slab within rc of a piston plane is left out); sum_e = sum of exp(-dU/kT) over\n'
                 '# the n_ins test points; n_solv, n_poly = solvent and polymer beads in the sampled part of the bin\n')
        fo.write('# ' + ' '.join(COLUMNS) + '\n')

        def flush(batch, pool):
            res = pool.map(reduce_frame, batch) if pool is not None else [reduce_frame(b) for b in batch]
            for step, zf, zp, rows in res:
                for r in rows:
                    fo.write(f'{step} {zf:.4f} {zp:.4f} {int(r[0])} {r[1]:.4f} {r[2]:.3f} {int(r[3])} {r[4]:.6f} {r[5]:.6f} {int(r[6])} {int(r[7])}\n')
            return len(res)

        pool = mp.get_context('spawn' if sys.platform == 'darwin' else 'fork').Pool(procs) if procs > 1 else None
        try:
            batch = []
            for i, (step, box, cols, blob) in enumerate(_frames(traj)):
                if i % every:
                    continue
                batch.append((i, step, box, cols, blob, planes, opts))
                if len(batch) >= procs:
                    n_done += flush(batch, pool)
                    batch = []
                    if verbose:
                        print(f'  {n_done} frames, step {step}, {time.time() - t0:.0f} s', flush=True)
            if batch:
                n_done += flush(batch, pool)
        finally:
            if pool is not None:
                pool.close()
                pool.join()
    if n_done == 0:
        tmp.unlink()
        raise ValueError(f'no frames in {traj}')
    tmp.replace(out)
    if verbose:
        print(f'{out.name}: {n_done} frames in {time.time() - t0:.0f} s ({procs} process(es), {nper:g} insertions/sigma^3, bin {bin_width:g})')
    return out


# ---------------------------------------------------------------------------------------------
#  analysis: table -> profiles
# ---------------------------------------------------------------------------------------------
def load_profile(path):
    """mu_profile table -> dict(steps, z_feed, z_perm [n_frames], z_lo, zc [n_bins], bin, vol, n_ins, sum_e, sum_e2,
    n_solv, n_poly [n_frames, n_bins], meta), or None when the file is missing or empty."""
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return None
    meta = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith('#'):
                break
            if line.startswith('# meta'):
                meta = {k: float(v) for k, v in (kv.split('=') for kv in line.split()[2:])}
    a = np.atleast_2d(np.loadtxt(path, comments='#'))
    if a.size == 0:
        return None
    steps, fi = np.unique(a[:, 0], return_inverse=True)
    k = a[:, 3].astype(int)
    k0 = k.min()
    nb = k.max() - k0 + 1
    bw = meta.get('bin', 1.0)
    D = dict(steps=steps, bin=bw, meta=meta, path=path)
    for name, col in (('vol', 5), ('n_ins', 6), ('sum_e', 7), ('sum_e2', 8), ('n_solv', 9), ('n_poly', 10)):
        arr = np.zeros((len(steps), nb))
        arr[fi, k - k0] = a[:, col]
        D[name] = arr
    z0 = float(a[np.argmin(k), 4])
    D['z_lo'] = z0 + bw * np.arange(nb)
    D['zc'] = D['z_lo'] + 0.5 * bw
    for name, col in (('z_feed', 1), ('z_perm', 2)):
        v = np.zeros(len(steps))
        v[fi] = a[:, col]
        D[name] = v
    return D


def _pooled(D, rows):
    """mu_s, ln(rho_s sigma^3), mu_ex (kT) and the solvent bead fraction of the frames `rows`, sums pooled before the logs."""
    vol, n_ins = D['vol'][rows].sum(0), D['n_ins'][rows].sum(0)
    ns, npol, se = D['n_solv'][rows].sum(0), D['n_poly'][rows].sum(0), D['sum_e'][rows].sum(0)
    with np.errstate(divide='ignore', invalid='ignore'):
        lnrho = np.log(ns / vol)
        muex = -np.log(se / n_ins)
        x = ns / (ns + npol)
        rho_p = npol / vol
    return lnrho + muex, lnrho, muex, x, rho_p, vol


def profile(D, frames=None, n_blocks=10, min_cover=0.5, res_margin=3.0, poly_frac=0.02, ci=0.95):
    """Time-averaged profile of the frames `frames` (bool mask or None = all).

    mu, lnrho, muex   pooled over the frames (sums first, then the logarithms), in kT; NaN where the bin was sampled
                      for less than min_cover of the full bin volume x frames (the bins a piston swept, and the last
                      one before each piston's excluded slab)
    feed, perm        reservoir masks: valid bins at least res_margin sigma clear of the outermost bin that holds
                      polymer (more than poly_frac of the gel's median polymer density)
    dmu, lo, hi       mu - <mu>_feed with the `ci` interval from n_blocks consecutive blocks of frames, each block
                      referenced to its own feed mean (the feed reference's own noise is therefore inside the interval)
    drop, drop_lo/hi  <mu>_feed - <mu>_perm and its interval, from the same blocks"""
    from scipy import stats
    rows = np.ones(len(D['steps']), bool) if frames is None else np.asarray(frames, bool)
    idx = np.where(rows)[0]
    if idx.size == 0:
        return None
    mu, lnrho, muex, x, rho_p, vol = _pooled(D, idx)
    full = D['vol'].max()
    ok = (vol >= min_cover * full * idx.size) & np.isfinite(mu)
    zc = D['zc']
    feed_hi = float(np.mean(D['z_feed'][idx])) > float(np.mean(D['z_perm'][idx]))
    gel = ok & (rho_p > poly_frac * np.nanmedian(rho_p[ok & (rho_p > 0)])) if (ok & (rho_p > 0)).any() else np.zeros_like(ok)
    if not gel.any():
        return None
    g_lo, g_hi = zc[gel].min() - 0.5 * D['bin'], zc[gel].max() + 0.5 * D['bin']
    above, below = ok & (zc > g_hi + res_margin), ok & (zc < g_lo - res_margin)
    feed, perm = (above, below) if feed_hi else (below, above)
    out = dict(zc=zc, ok=ok, feed=feed, perm=perm, gel_lo=g_lo, gel_hi=g_hi, lnrho=np.where(ok, lnrho, np.nan),
               muex=np.where(ok, muex, np.nan), mu=np.where(ok, mu, np.nan), x_s=x, rho_p=rho_p, n_frames=int(idx.size),
               steps=(float(D['steps'][idx[0]]), float(D['steps'][idx[-1]])),
               z_feed=(float(D['z_feed'][idx].min()), float(D['z_feed'][idx].mean()), float(D['z_feed'][idx].max())),
               z_perm=(float(D['z_perm'][idx].min()), float(D['z_perm'][idx].mean()), float(D['z_perm'][idx].max())),
               rc=D['meta'].get('rc', RC_DEFAULT), bin=D['bin'])
    if not feed.any():
        out.update(dmu=np.full(len(zc), np.nan), lo=np.full(len(zc), np.nan), hi=np.full(len(zc), np.nan), drop=np.nan,
                   drop_lo=np.nan, drop_hi=np.nan, n_blocks=0)
        return out
    # reservoir densities from the bins at least 5 sigma from a piston plane (the solvent is layered against the sheet)
    far = (np.abs(zc - out['z_feed'][1]) > 5.0) & (np.abs(zc - out['z_perm'][1]) > 5.0)
    out['rho_feed'] = float(np.exp(np.nanmean(lnrho[feed & far]))) if (feed & far).any() else float(np.exp(np.nanmean(lnrho[feed])))
    out['rho_perm'] = (float(np.exp(np.nanmean(lnrho[perm & far]))) if (perm & far).any()
                       else float(np.exp(np.nanmean(lnrho[perm]))) if perm.any() else np.nan)
    nb = int(max(2, min(n_blocks, idx.size // 3))) if idx.size >= 6 else 0
    out['dmu'] = np.where(ok, mu - np.nanmean(mu[feed]), np.nan)
    out['drop'] = float(np.nanmean(mu[feed]) - np.nanmean(mu[perm])) if perm.any() else np.nan
    out['n_blocks'] = nb
    if nb:
        B = np.array([_pooled(D, b)[0] for b in np.array_split(idx, nb)])
        B = np.where(np.isfinite(B) & ok, B, np.nan)
        tq = stats.t.ppf(0.5 + 0.5 * ci, nb - 1)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', category=RuntimeWarning)
            Bd = B - np.nanmean(B[:, feed], axis=1, keepdims=True)
            half = tq * np.nanstd(Bd, axis=0, ddof=1) / np.sqrt(nb)
        out['blocks'] = np.where(ok, Bd, np.nan)
        out['lo'], out['hi'] = out['dmu'] - half, out['dmu'] + half
        if perm.any():
            dr = -np.nanmean(Bd[:, perm], axis=1)
            h = tq * np.std(dr, ddof=1) / np.sqrt(nb)
            out['drop_lo'], out['drop_hi'] = out['drop'] - h, out['drop'] + h
            # the same difference frame by frame, for the statistical inefficiency of the series (lib/errors.py): it shows
            # whether the n_blocks blocks are long against the correlation time
            fr = np.array([_pooled(D, np.array([i]))[0] for i in idx])
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', category=RuntimeWarning)
                out['drop_frames'] = np.nanmean(fr[:, feed & ok], axis=1) - np.nanmean(fr[:, perm & ok], axis=1)
            out['drop_steps'] = np.asarray(D['steps'])[idx]
        else:
            out['drop_lo'] = out['drop_hi'] = np.nan
    else:
        out['lo'] = out['hi'] = np.full(len(zc), np.nan)
        out['drop_lo'] = out['drop_hi'] = np.nan
    return out


# ---------------------------------------------------------------------------------------------
#  mu_s -> pore pressure
# ---------------------------------------------------------------------------------------------
class PureSolvent:
    """Molar volume of the pure solvent against pressure, v_0(P), from the calibration sweep's pure-solvent boxes
    (raw_table vf0 of scripts/calibration/calibration_lambda_<network>.json), interpolated with a monotone cubic; and the in-gel
    partial molar volume vbar_s(x_s, P) of the same sweep (raw_table vbar_f), as a quadratic in the solvent bead
    fraction x_s per sweep pressure, pinned to v_0(P) at x_s = 1 and interpolated linearly in P.

    mu_0(P) - mu_0(P_ref) = integral of v_0 dP, so the pore pressure of a point with chemical potential mu_s --
    the pressure of the pure solvent that would be in equilibrium with it -- is the P that solves
        integral_{P_feed}^{P} v_0 dP' = mu_s - mu_feed.                                              (p_from_mu)"""

    def __init__(self, calib):
        from scipy.interpolate import PchipInterpolator
        t = calib['raw_table']
        P, v0 = np.asarray(t['P'], float), np.asarray(t['vf0'], float)
        self.P = np.unique(P)
        self.v0 = np.array([v0[P == p].mean() for p in self.P])
        self._v = PchipInterpolator(self.P, self.v0)
        self._G = self._v.antiderivative()
        n_p = float(calib.get('metadata', {}).get('N_p', np.nan))
        nf, vb = np.asarray(t['nf'], float), np.asarray(t['vbar_f'], float)
        self.gel_coef = None
        if np.isfinite(n_p):
            x = nf / (nf + n_p)
            self.x_range = (float(x.min()), float(x.max()))
            co = []
            for p, v in zip(self.P, self.v0):                    # vbar = v0 + (1 - x)(c0 + c1 x): exact at x = 1
                m = P == p
                A = np.column_stack([(1 - x[m]), (1 - x[m]) * x[m]])
                co.append(np.linalg.lstsq(A, vb[m] - v, rcond=None)[0])
            self.gel_coef = np.array(co)

    def v(self, P):
        return self._v(np.clip(P, self.P[0], self.P[-1]))

    def dmu(self, P, P_ref):
        """mu_0(P) - mu_0(P_ref) in the energy unit (= kT at T* = 1)."""
        return self._G(P) - self._G(P_ref)

    def p_from_mu(self, dmu, P_ref):
        """Pore pressure of a point whose chemical potential is mu_ref + dmu (dmu in energy units, NaN passes)."""
        grid = np.linspace(self.P[0], self.P[-1], 4001)
        g = self._G(grid) - self._G(P_ref)
        return np.interp(np.asarray(dmu, float), g, grid, left=np.nan, right=np.nan)

    def vbar_gel(self, x_s, P):
        """In-gel partial molar volume of the solvent at bead fraction x_s and pressure P (None without N_p)."""
        if self.gel_coef is None:
            return None
        x_s = np.asarray(x_s, float)
        Pc = np.clip(P, self.P[0], self.P[-1])
        c0 = np.interp(Pc, self.P, self.gel_coef[:, 0])
        c1 = np.interp(Pc, self.P, self.gel_coef[:, 1])
        return self.v(Pc) + (1 - x_s) * (c0 + c1 * x_s)

    def p_gel(self, zc, dmu, x_s, in_gel, P_ref, kT=1.0):
        """Pressure obtained by stepping dP = d(mu)/vbar from the feed reservoir along z, with the in-gel partial
        molar volume inside the gel and v_0 outside.  Not the pore pressure: inside the gel this is the change of
        the mixture pressure at fixed composition.  Shown for comparison only."""
        ok = np.isfinite(dmu)
        p = np.full(len(zc), np.nan)
        if self.gel_coef is None or not ok.any():
            return p
        order = np.where(ok)[0]
        start = order[np.argmin(np.abs(dmu[order]))]
        for seq in (order[order >= start], order[order <= start][::-1]):
            pc, prev = P_ref, dmu[start]
            for i in seq:
                vb = float(self.vbar_gel(x_s[i], pc)) if in_gel[i] else float(self.v(pc))
                pc = pc + kT * (dmu[i] - prev) / vb
                prev = dmu[i]
                p[i] = pc
        return p


# ---------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description='Solvent chemical potential profile: reduce a trajectory to per-bin Widom sums.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('reduce', help='trajectory -> mu_profile table')
    r.add_argument('traj')
    r.add_argument('--out', required=True)
    r.add_argument('--planes', default=None, help="the deck's mu_planes file (step z_feed z_perm); not needed when the dump holds the pistons")
    r.add_argument('--nper', type=float, default=8.0, help='test insertions per sigma^3 per frame')
    r.add_argument('--bin', type=float, default=1.0, help='z-bin width (sigma)')
    r.add_argument('--rc', type=float, default=RC_DEFAULT)
    r.add_argument('--interaction', default='1.0_1.0', help='epsSS_epsSP')
    r.add_argument('--temp', type=float, default=1.0)
    r.add_argument('--procs', type=int, default=int(os.environ.get('MU_PROCS', 0)), help='frames reduced at once (0 = the cores available, at most 32)')
    r.add_argument('--every', type=int, default=1)
    a = ap.parse_args(argv)
    eps_ss, eps_sp = (float(v) for v in a.interaction.split('_'))
    reduce(a.traj, a.out, planes=a.planes, nper=a.nper, bin_width=a.bin, rc=a.rc, eps_ss=eps_ss, eps_sp=eps_sp, temp=a.temp,
           procs=a.procs, every=a.every)


if __name__ == '__main__':
    main()
