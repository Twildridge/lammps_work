"""Cross-deck comparison -- figures built from MORE THAN ONE deck's run (2026-10-03).

Notebook: scripts/manuscript_figures.ipynb.  Each deck is loaded with its own library
(lib/uniaxial.py for the two-piston compression and permeation decks, lib/shear.py for
simple_shear_plates) through `load_deck`, which returns a plain dict
    dict(kind='compression' | 'permeation' | 'shear', cfg, R, levels | P)
so a comparison function takes the decks it needs and nothing here re-implements a loader.

First comparison: D_c and kappa as functions of the solvent volume fraction phi_s.

  Compression sweep (uniform states).  Level i is a uniformly compressed gel at phi_s,i with the
  network stress sigma'_i and the displacement-strain secant modulus M_i = dsigma'_i/eps_disp.
  The levels give the equilibrium curve sigma'(phi_s) (monotone PCHIP, Monte-Carlo CI), which the
  closures and fig_states (b) use.  Their hold-relaxation D_c (uni.fit_Dc) is a LOAD measurement
  and is NOT used here (2026-10-21): the hold starts from the ramp's face skins plus an undrained
  interior strain (the 2026-10-20 amplitude-spectrum analysis), and its D_c moves with the mode
  count, trim and window (0.05-0.085 on run 7).  It stays in the compression notebooks, labeled LOAD.

  Unload (free re-swelling after a hold; deck Phase 2c, files _u<lvl>).  The ONLY compression-side
  D_c in this comparison: the re-swelling profile fit of every level that has an unload
  (unload_states) and kappa = D_c / M_i with that
  level's secant M.  Closure (ii) uses this D_c (constant at one level, interpolated over several).

  Permeation (one run, a range of phi_s at once).  In the steady state the network is at rest and
  the solvent flux q = Q/A is the same at every z.  Darcy, the uniform total stress
  (dp/dz = dsigma'/dz) and a network stress that depends on z through phi_s alone give
  q = D_c/(1 - phi_s) dphi_s/dz, so over the fit range D_c = q L / ln[(1 - phi_P)/(1 - phi_F)]
  (PL['Dc_ss'], the harmonic mean of D_c(z)): the flux and the steady phi_s(z), no modulus, no transient.
  The z-segment values (PL['seg']) are the same expression on a third of the membrane each; they are printed,
  and drawn only with SHOW_SEGMENTS.

  Independent estimates (2026-12-07; estimates, closure_pairs, the logic of isotropic.fig_closure_sweep).
  fig_Dc, fig_kappa and fig_states (c) draw one point per ESTIMATE: a number one run measures, with its own
  interval, tagged with the raw measurements it rests on.  Two estimates of the same quantity get a verdict
  (consistent / DIFFERENT, |a - b| against the half-widths in quadrature) only when they share no measurement
  and are at a common state (a compression level's phi_s inside the range the membrane spans; nothing is
  extrapolated).  The earlier local kappa = (flux-and-phi_s D_c)/M_perm is gone: it mixed two measurements
  and was compared with a Darcy kappa built from the same flux.

  No modulus here comes from the volume fraction.  The tangent modulus of the fitted sigma'(phi_s)
  curve, M_cur = phi_p dsigma'/dphi_p (2026-10-03), was dropped on 2026-10-15.  Every M is a displacement-
  strain secant of its own deck.

  Closures that need both decks (closure_pairs, fig_closure): the network-stress drop the compression curve
  assigns to the membrane's measured phi_s against the share of dP over the same stretch (the curve is in
  absolute network stress and is not extrapolated: EOS_ANCHOR adds the permeation run's zero-flux reference
  as the free-swollen state), and the flux the unload D_c predicts for the measured profile against Q/A.
"""
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from scipy.interpolate import PchipInterpolator

import uniaxial as uni
from uniaxial import WONG, sig, smart_legend

PHI_LABEL = {'cal': r'$\lambda$-calibrated Voronoi', 'vor': 'Voronoi', 'mf': 'mass fraction'}


@dataclass
class Config:
    """Knobs of the comparison (the decks keep their own Config objects)."""
    NAME: str = 'comparison'              # plots go to <base_dir>/plots/comparison/<NAME>
    base_dir: str = '../../flow_data_local'
    PHI_KIND: str = 'cal'                 # which solvent volume fraction: 'cal' (lambda-calibrated Voronoi) | 'vor' | 'mf'
    PERM_TRIM: float = 6.0                # sigma dropped at each end of the membrane before the phi_s(z) slope is taken
                                          # (the contact layer on the support, the diffuse feed face)
    PERM_N_SEG: int = 3                   # the profile is cut into this many z-segments, one local D_c / kappa each (the
                                          # Voronoi-based profiles come from the few steady trajectory frames: more
                                          # segments than ~3 leave the slope of a segment unresolved; 'mf' carries 4-5)
    PERM_POLY_DEG: int = 2                # degree of the polynomial phi_s(z) behind the continuous D_c(phi_s) curve
    PERM_FROZEN_REF: bool = False         # the permeation run's network was frozen UNDEFORMED for the whole drive (deck FROZEN_AT=ref).
                                          # Its phi_s profile is flat and nothing moves, so it has no local D_c = q phi_p/(dphi_s/dz), no
                                          # M_perm, no transient D_c and no closures: only the Darcy kappa at the reference phi_s, which is
                                          # compared with the unload kappa = D_c/M (and kappa_Darcy x the unload level's M with its D_c)
    N_MC: int = 400                       # Monte-Carlo draws for the CI of the compression curve sigma'(phi_s)
    # ---- independent estimates and their closures (estimates / closure_pairs, 2026-12-07) ----
    EOS_ANCHOR: bool = True               # add the permeation run's ZERO-FLUX reference (its phi_s and its measured network stress,
                                          # ~0) to the compression states as the free-swollen end of sigma'(phi_s).  The compression
                                          # reference is the SEATED gel, already a few percent compressed (preload ~0.01), so without
                                          # the anchor the feed side of the membrane lies outside the curve.  The curve is never
                                          # extrapolated: bins outside the states' phi_s range are left out of closure (i)
    STATE_TOL: float = 0.01               # a compression level is 'at a common state' with the membrane when its phi_s lies inside
                                          # the phi_s range the membrane spans, widened by this much; only those levels are judged
                                          # against the permeation estimates (the others are drawn, not judged)
    SHOW_SEGMENTS: bool = False           # draw the z-segment local D_c (q phi_p / slope of phi_s over a third of the membrane) in
                                          # fig_Dc.  Off: each segment's slope rests on ~10 Voronoi bins and its interval spans
                                          # up to a decade; the whole-membrane value (PL['Dc_ss']) uses every bin
    # ---- the solvent-measures figure of the permeation membrane (fig_solvent_measures, 2026-10-08) ----
    CONC_MARGIN: float = 5.0              # sigma of reservoir kept on either side of the membrane (the reservoir values of
                                          # the mass fraction -- > 1 on the feed side -- stay visible, the rest is trimmed)
    CONC_FRAMES: bool = True              # draw the individual steady Voronoi frames of c_s faintly (the frame-to-frame noise
                                          # under the 95 % band; the reference keeps its band only, its frames are not stored)
    CONC_DIFF_PANEL: bool = True          # a second panel with the two other measures minus the calibrated fraction
    ci_level: float = 0.95
    save: bool = True

    @property
    def PLOT_DIR(self):
        return Path(self.base_dir) / 'plots' / 'comparison' / self.NAME


def _save(fig, ccfg, stem):
    if ccfg.save:
        ccfg.PLOT_DIR.mkdir(parents=True, exist_ok=True)
        out = ccfg.PLOT_DIR / f'{stem}.png'
        fig.savefig(out, dpi=150, bbox_inches='tight')
        print('saved', out)
    plt.show()
    return fig


# ===========================================================================
#  1. LOADING
# ===========================================================================
def sync_deck(cfg, force=False):
    """Pull one deck's files from Expanse with its own library's sync."""
    if _is_shear(cfg):
        import shear
        return shear.sync_from_expanse(cfg, force=force)
    if _is_iso(cfg):
        import isotropic
        return isotropic.sync_from_expanse(cfg, force=force)
    return uni.sync_from_expanse(cfg, force=force)


def _is_shear(cfg):
    return type(cfg).__module__ == 'shear'


def _is_iso(cfg):
    return type(cfg).__module__ == 'isotropic'


def check_frames(*decks):
    """Refuse to combine decks whose strains are in different frames (uni.Config.STRAIN_FRAME, 2026-12-21): a modulus
    or a kappa = D/M formed with the Lagrangian strain of one deck and the Eulerian strain of another is neither.
    Shear decks carry no frame (J = 1).  Raises ValueError; returns the common frame (None without a framed deck)."""
    fr = [(d['cfg'].RUN_ID, uni.strain_frame(d['cfg'])) for d in decks if d and d.get('kind') != 'shear' and d.get('cfg') is not None]
    if len({f for _, f in fr}) > 1:
        raise ValueError('decks in different strain frames are not combined: ' + ', '.join(f'{k}: {v}' for k, v in fr)
                         + '.  Set the same STRAIN_FRAME in every Config.')
    return fr[0][1] if fr else None


def load_deck(cfg, verbose=True):
    """Load one run with the library its Config belongs to.
    uni.Config(mode='compression') -> dict(kind='compression', cfg, R, levels)   (M, G, D_c, phi per level)
    uni.Config(mode='permeation')  -> dict(kind='permeation',  cfg, R, P)        (flux, phi profile, D_c, M)
    shear.Config                   -> dict(kind='shear',       cfg, R, levels)   (G, N1/N2, D_c per level)
    isotropic.Config               -> dict(kind='isotropic',   cfg, R, levels)   (K, Pi, plate pressure per level)"""
    if _is_shear(cfg):
        import shear
        R = shear.load_reference(cfg)
        levels = [L for L in (shear.load_level(cfg, R, lvl) for lvl in cfg.STRAINS) if L is not None]
        levels.sort(key=lambda L: L['gamma'])
        return dict(kind='shear', cfg=cfg, R=R, levels=levels)
    if _is_iso(cfg):
        import isotropic
        R = isotropic.load_reference(cfg, verbose=verbose)
        levels = [L for L in (isotropic.load_level(cfg, R, lvl, verbose=verbose) for lvl in cfg.COMP_LEVELS) if L is not None]
        levels.sort(key=lambda L: L['eps_nominal'])           # target order (the measured strain is not monotone at a toe level)
        isotropic.add_volume_fractions(cfg, R, levels)
        return dict(kind='isotropic', cfg=cfg, R=R, levels=levels)
    R = uni.load_reference(cfg)
    if cfg.mode == 'permeation':
        P = uni.load_permeation(cfg, R, verbose=verbose)
        uni.add_perm_volume_fractions(cfg, R, P)
        if cfg.PSD_ENABLE and cfg.VOR_ENABLE:
            uni.add_perm_psd(cfg, R, P)                       # probe porosity (fig_solvent_measures); cfg.PSD_R_PROBE
        uni.add_perm_displacement(cfg, R, P, verbose=verbose)
        uni.add_perm_vctrl(cfg, R, P, verbose=verbose)        # kappa_v (velocity-controlled stage), None without _v files
        uni.add_perm_frozen(cfg, R, P, verbose=verbose)       # kappa_f (frozen network), None without _f files
        uni.add_perm_chempot(cfg, R, P, verbose=verbose)      # P['mu']: solvent chemical potential + pore pressure, None without mu_profile tables
        uni.perm_reconcile(cfg, R, P, verbose=False)          # P['recon']: D_c, M and every kappa with its interval (estimates)
        return dict(kind='permeation', cfg=cfg, R=R, P=P)
    levels = [L for L in (uni.load_level(cfg, R, lvl, verbose=verbose) for lvl in cfg.COMP_LEVELS) if L is not None]
    levels.sort(key=lambda L: L['eps'])
    uni.add_volume_fractions(cfg, R, levels)
    return dict(kind='compression', cfg=cfg, R=R, levels=levels)


# ===========================================================================
#  2. COMPRESSION: uniform states -> sigma'(phi_s) (equation of state); the hold D_c is NOT used (2026-10-21)
# ===========================================================================
def _interior_mean(prof, mask, ci):
    """(mean, CI half-width) of a (mean, lo, hi) bin profile over the interior bins: the bins'
    scatter about the interior mean (t-interval) and the mean per-bin frame CI, in quadrature."""
    m = np.asarray(prof[0], float)[mask]
    m = m[np.isfinite(m)]
    h_bins = stats.t.ppf(0.5 + ci / 2, max(len(m) - 1, 1)) * np.std(m, ddof=1) / np.sqrt(len(m)) if len(m) > 1 else 0.0
    h_frames = float(np.nanmean((np.asarray(prof[2], float) - np.asarray(prof[1], float))[mask]) / 2) / np.sqrt(max(len(m), 1))
    return float(np.mean(m)), float(np.hypot(h_bins, h_frames))


def compression_states(ccfg, comp, anchor=None):
    """The sweep as a table of uniform states: the reference and one row per level.
    -> dict of arrays (label, kind, phi, phi_h, sig, sig_h, eps, M_sec, M_sec_lo, M_sec_hi) ordered by increasing
    compression; kind = 'anchor' | 'ref' | 'level'.
    sig is the ABSOLUTE network stress (2026-12-07): the level's increment plus the reference's own measured
    sigma'_zz (the seated gel carries a preload, ~0.01), so the curve can be laid on the membrane, whose network
    stress runs from 0 at the feed face to dP at the support.  M_sec is still the increment's secant
    dsigma'/eps_disp (L['M_net']).
    anchor: dict(label, phi, phi_h, sig, sig_h) of one more uniform state measured elsewhere (the permeation run's
    zero-flux reference, phi_dependence) -- taken only if it is more swollen AND less stressed than the reference.
    No D_c here (2026-10-21): the levels' hold-relaxation D_c is a LOAD measurement and stays in the sweep
    notebook; the comparison's compression-side D_c comes from the unload levels only (unload_states)."""
    key = 'phi_' + ccfg.PHI_KIND
    R = comp['R']
    if R.get(key) is None:
        raise ValueError(f"the compression reference has no {key} profile (VOR_ENABLE / calibration artifact?)")
    p0, h0 = _interior_mean(R[key], R['interior'], ccfg.ci_level)
    Rzz = R['stress']['zz']
    s0 = float(Rzz.get('net_interior', np.nan))
    s0, s0_h = (s0, float(Rzz.get('net_interior_half', 0.0) or 0.0)) if np.isfinite(s0) else (0.0, 0.0)
    add = s0 if bool(getattr(comp['cfg'], 'M_SUBTRACT_REF', True)) else 0.0      # dsig_net is an increment only under M_SUBTRACT_REF
    nan3 = dict(M_sec=np.nan, M_sec_lo=np.nan, M_sec_hi=np.nan)
    rows = [dict(label='ref', kind='ref', phi=p0, phi_h=h0, sig=s0, sig_h=s0_h, eps=0.0, **nan3)]
    for L in comp['levels']:
        if L.get(key) is None:
            print(f"  NOTE: level {L['lvl']} has no {key} profile -> left out of the comparison")
            continue
        p, h = _interior_mean(L[key], L['interior'], ccfg.ci_level)
        rows.append(dict(label=str(L['lvl']), kind='level', phi=p, phi_h=h, sig=float(L['dsig_net']) + add,
                         sig_h=float((L['M_net_hi'] - L['M_net_lo']) / 2 * L['eps_M']), eps=float(L['eps_M']),
                         M_sec=float(L['M_net']), M_sec_lo=float(L['M_net_lo']), M_sec_hi=float(L['M_net_hi'])))
    if anchor is not None:
        if anchor['phi'] > p0 and anchor['sig'] < s0:
            rows.insert(0, dict(label=anchor['label'], kind='anchor', phi=float(anchor['phi']), phi_h=float(anchor['phi_h']),
                                sig=float(anchor['sig']), sig_h=float(anchor['sig_h']), eps=np.nan, **nan3))
        else:
            print(f"  NOTE: the free-swollen anchor ({anchor['label']}: phi_s {anchor['phi']:.3f}, sigma' {anchor['sig']:+.4f}) is not more swollen "
                  f"and less stressed than the compression reference (phi_s {p0:.3f}, sigma' {s0:+.4f}) -> not used")
    S = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    if not np.all(np.diff(S['phi']) < 0):
        raise ValueError('phi_s does not fall monotonically along the sweep: ' + ', '.join(f'{p:.3f}' for p in S['phi']))
    return S


def _curve(phi_s, sg):
    """Monotone (PCHIP) sigma'(phi_p) through the states -> the sigma'(phi_s) callable."""
    f = PchipInterpolator(1.0 - np.asarray(phi_s, float), np.asarray(sg, float), extrapolate=False)   # nan outside the states
    return lambda ps: f(1.0 - np.asarray(ps, float))


def compression_curve(ccfg, S, seed=0):
    """sigma'(phi_s) from the states S, with a Monte-Carlo CI (the levels' sigma' and phi_s drawn from
    their CIs, the curve rebuilt each time).  Used by the closures (permeation_local,
    fig_closure) and drawn in fig_states (b).  -> dict(sig(phi), sig_ci(phi) -> (lo, hi), n_draws)."""
    f_sig = _curve(S['phi'], S['sig'])
    rng = np.random.default_rng(seed)
    z = stats.norm.ppf(0.5 + ccfg.ci_level / 2)
    draws = []
    for _ in range(int(ccfg.N_MC)):
        ph = S['phi'] + rng.normal(0.0, 1.0, len(S['phi'])) * S['phi_h'] / z
        sg = S['sig'] + rng.normal(0.0, 1.0, len(S['sig'])) * S['sig_h'] / z
        if np.all(np.diff(ph) < 0):
            draws.append(_curve(ph, np.maximum.accumulate(sg)))          # sigma' is non-decreasing with compression
    q = [100 * (0.5 - ccfg.ci_level / 2), 100 * (0.5 + ccfg.ci_level / 2)]

    phi_min, phi_max = float(np.min(S['phi'])), float(np.max(S['phi']))
    ranges = []                                                  # each draw's own phi_s range: a draw is read inside it
    rng2 = np.random.default_rng(seed)
    for _ in range(int(ccfg.N_MC)):
        ph = S['phi'] + rng2.normal(0.0, 1.0, len(S['phi'])) * S['phi_h'] / z
        rng2.normal(0.0, 1.0, len(S['sig']))
        if np.all(np.diff(ph) < 0):
            ranges.append((float(ph.min()), float(ph.max())))

    def _draws_at(ps):
        ps = np.asarray(ps, float)
        return np.array([d(np.clip(ps, lo, hi)) for d, (lo, hi) in zip(draws, ranges)])

    def sig_ci(ps):
        ps = np.asarray(ps, float)
        v = f_sig(ps)
        if not draws:
            return v, v
        lo, hi = np.percentile(_draws_at(ps), q, axis=0)
        out = ~np.isfinite(v)                                    # outside the states: no curve, no interval
        return np.where(out, np.nan, lo), np.where(out, np.nan, hi)

    def dsig_ci(pa, pb):
        """interval of sigma'(pa) - sigma'(pb) over the draws"""
        v = float(f_sig(pa) - f_sig(pb))
        if not draws:
            return v, v
        A = _draws_at(np.array([pa, pb]))
        return tuple(float(x) for x in np.percentile(A[:, 0] - A[:, 1], q))

    return dict(sig=f_sig, sig_ci=sig_ci, dsig_ci=dsig_ci, n_draws=len(draws), phi_min=phi_min, phi_max=phi_max)


# ===========================================================================
#  3. PERMEATION: the steady phi_s(z) profile + the flux -> D_c(phi_s), kappa(phi_s)
# ===========================================================================
def permeation_local(ccfg, perm, C):
    """Local D_c and kappa along the steady membrane (see the module docstring).
    -> dict: z, phi, phi_lo, phi_hi (the steady profile inside the fit range), q, q_h, dP,
       poly (phi_s(z) polynomial), zz / phi_fit / Dc_fit / kappa_fit (the continuous curves),
       seg = dict(z, phi, slope, slope_h, Dc, Dc_lo, Dc_hi, kappa, kappa_lo, kappa_hi) (one row per segment; the
       bounds come from the slope's regression CI and the flux CI, and the upper ones are inf when the slope CI reaches 0),
       phi_bot / phi_top (the fitted phi_s at the two ends of the fit range), the membrane-average
       numbers of the permeation notebook (kappa_darcy, Dc_prof, Dc_trace, M_perm) and the closures.
       Every local kappa is the local D_c over M_perm, the run's own displacement-derived modulus."""
    P, R, cfg = perm['P'], perm['R'], perm['cfg']
    key = 'phi_' + ccfg.PHI_KIND
    if P.get(key) is None:
        raise ValueError(f"the permeation run has no steady {key} profile (VOR_ENABLE / calibration artifact / trajectories?)")
    fl = P.get('flux') or {}
    if 'Q_N' not in fl:
        raise ValueError('the permeation run has no N-slope flux (permeate_count / permeation file)')
    NS = fl['Q_N']
    A = P['area']
    q, q_h = NS['mean'] / A, 0.5 * (NS['hi'] - NS['lo']) / A
    dP = fl.get('dP_meas', fl.get('dP_app'))
    z = np.asarray(P['z'], float)
    m, lo, hi = (np.asarray(a, float) for a in P[key])
    sel = P['in_mem'] & (z >= P['z_mem_lo'] + ccfg.PERM_TRIM) & (z <= P['z_mem_hi'] - ccfg.PERM_TRIM) & np.isfinite(m)
    zs, ps = z[sel], m[sel]
    if len(zs) < 4 * ccfg.PERM_N_SEG:
        raise ValueError(f'only {len(zs)} membrane bins inside the fit range -- lower PERM_N_SEG or PERM_TRIM')
    out = dict(z=zs, phi=ps, phi_lo=lo[sel], phi_hi=hi[sel], q=float(q), q_h=float(q_h), dP=float(dP), A=float(A),
               z_lo=float(zs[0]), z_hi=float(zs[-1]), kind=ccfg.PHI_KIND,
               phi_ref=_interior_mean(R[key], R['interior'], ccfg.ci_level)[0] if R.get(key) is not None else np.nan)
    # ---- the permeation notebook's membrane averages; its M divides every local kappa below ----
    kd = (fl.get('k') or {}).get('N_measured') or (fl.get('k') or {}).get('N_applied')
    out['kappa_darcy'] = (kd['k'], kd['lo'], kd['hi']) if kd else None
    F = P.get('Dc')
    out['Dc_prof'] = float(F['Dc']) if F else np.nan
    out['Dc_trace'] = float(F['trace']['Dc']) if (F and F.get('trace')) else np.nan
    Mp = P.get('M_perm')
    # the permeation M is displacement-derived: dP L/(2|u_F|) from the steady free-face displacement (perm_M_estimates),
    # a membrane average -- the only modulus this run measures (no volume-fraction-derived modulus since 2026-10-15)
    has_M = bool(Mp and Mp.get('primary'))
    M_perm = float(Mp[Mp['primary']]['M']) if has_M else np.nan
    M_lo, M_hi = (float(Mp[Mp['primary']]['lo']), float(Mp[Mp['primary']]['hi'])) if has_M else (np.nan, np.nan)
    out['M_perm'], out['M_perm_ci'], out['M_perm_how'] = M_perm, (M_lo, M_hi), (Mp['primary'] if has_M else None)
    if not has_M:
        print("  NOTE: the permeation run has no displacement-derived M (P['M_perm']) -> the local kappa is left nan")
    # ---- continuous: polynomial phi_s(z) ----
    poly = np.polynomial.Polynomial.fit(zs, ps, ccfg.PERM_POLY_DEG)
    zz = np.linspace(zs[0], zs[-1], 200)
    pf, dpf = poly(zz), poly.deriv()(zz)
    # ---- whole fit range: D_c = q L / ln[(1 - phi_bot)/(1 - phi_top)], the harmonic mean of D_c(z) (uni.perm_dphi's
    #      expression) on THIS fit: every trimmed bin enters, the fringe at the two faces does not.  Interval: the fit
    #      covariance propagated to the log ratio (bins taken as independent) and the flux interval, in quadrature ----
    zc = 0.5 * (zs[0] + zs[-1])
    deg = int(ccfg.PERM_POLY_DEG)
    coef, cov = np.polyfit(zs - zc, ps, deg, cov=True)
    basis = lambda x: np.array([(x - zc) ** k for k in range(deg, -1, -1)])
    pa, pb = float(np.polyval(coef, zs[0] - zc)), float(np.polyval(coef, zs[-1] - zc))
    tq = stats.t.ppf(0.5 + ccfg.ci_level / 2, max(len(zs) - deg - 1, 1))
    w = basis(zs[-1]) / (1 - pb) - basis(zs[0]) / (1 - pa)
    ly, ly_h = float(np.log((1 - pa) / (1 - pb))), float(tq * np.sqrt(w @ cov @ w))
    if ly > 0:
        D_ss = q * (zs[-1] - zs[0]) / ly
        rel = float(np.hypot(q_h / q, ly_h / ly))
        out['Dc_ss'] = (float(D_ss), float(D_ss * (1 - rel)), float(D_ss * (1 + rel)) if rel < 1 else np.inf)
    else:
        out['Dc_ss'] = None
    with np.errstate(divide='ignore', invalid='ignore'):
        Dc_fit = np.where(dpf > 0, q * (1.0 - pf) / dpf, np.nan)
    out.update(poly=poly, zz=zz, phi_fit=pf, Dc_fit=Dc_fit, kappa_fit=Dc_fit / M_perm,
               phi_bot=float(pf[0]), phi_top=float(pf[-1]))
    # ---- segments: a straight line per z-segment, slope +/- its regression CI ----
    seg = {k: [] for k in ('z', 'phi', 'slope', 'slope_h', 'Dc', 'Dc_lo', 'Dc_hi', 'kappa', 'kappa_lo', 'kappa_hi')}
    for idx in np.array_split(np.arange(len(zs)), ccfg.PERM_N_SEG):
        r = stats.linregress(zs[idx], ps[idx])
        t = stats.t.ppf(0.5 + ccfg.ci_level / 2, max(len(idx) - 2, 1))
        pm = float(np.mean(ps[idx]))
        sh = t * r.stderr
        D = q * (1.0 - pm) / r.slope if r.slope > 0 else np.nan
        D_lo = (q - q_h) * (1.0 - pm) / (r.slope + sh) if r.slope > 0 else np.nan
        D_hi = (q + q_h) * (1.0 - pm) / (r.slope - sh) if r.slope > sh else np.inf
        for k, v in (('z', float(np.mean(zs[idx]))), ('phi', pm), ('slope', r.slope), ('slope_h', sh), ('Dc', D), ('Dc_lo', D_lo), ('Dc_hi', D_hi),
                     ('kappa', D / M_perm), ('kappa_lo', D_lo / M_hi), ('kappa_hi', D_hi / M_lo)):
            seg[k].append(float(v))
    out['seg'] = {k: np.array(v) for k, v in seg.items()}
    # ---- closures ----
    #  (i) the network stress across the fit range, read off the compression curve, against the share of dP
    #      that falls inside the fit range if the pore pressure were linear in z
    out['sig_z'] = C['sig'](pf)                                        # sigma'(z) the compression curve assigns to phi_s(z); nan
    L_mem = float(P['z_mem_hi'] - P['z_mem_lo'])                       # where phi_s(z) is outside the states (no extrapolation)
    out['L_mem'], out['L_fit'] = L_mem, float(zs[-1] - zs[0])
    okc = np.isfinite(out['sig_z'])
    out.update(dsig=np.nan, dsig_ci=(np.nan, np.nan), L_cov=0.0, z_cov=(np.nan, np.nan), phi_cov=(np.nan, np.nan), kappa_local_mean=np.nan)
    if okc.sum() >= 2:
        idx = np.flatnonzero(okc)
        runs = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
        r = max(runs, key=len)                                         # the longest stretch of the fit range the states cover
        ia, ib = int(r[0]), int(r[-1])
        out['dsig'] = float(out['sig_z'][ia] - out['sig_z'][ib])
        out['dsig_ci'] = C['dsig_ci'](float(pf[ia]), float(pf[ib]))
        out['L_cov'], out['z_cov'], out['phi_cov'] = float(zz[ib] - zz[ia]), (float(zz[ia]), float(zz[ib])), (float(pf[ia]), float(pf[ib]))
        if out['dsig'] > 0:
            out['kappa_local_mean'] = float(q * out['L_cov'] / out['dsig'])            # harmonic mean of kappa(z) over the covered range
    out['frozen'] = bool(ccfg.PERM_FROZEN_REF)
    if out['frozen']:
        # frozen undeformed network: the slope of phi_s(z) is noise about zero and the displacement is zero by construction,
        # so everything derived from either is void -- only q, dP and the Darcy kappa stand
        nan = np.full_like(zz, np.nan)
        out.update(Dc_prof=np.nan, Dc_trace=np.nan, M_perm=np.nan, M_perm_ci=(np.nan, np.nan), M_perm_how=None,
                   Dc_fit=nan, kappa_fit=nan, dsig=np.nan, kappa_local_mean=np.nan, Dc_ss=None)
        for k_ in ('Dc', 'Dc_lo', 'Dc_hi', 'kappa', 'kappa_lo', 'kappa_hi'):
            out['seg'][k_] = np.full_like(out['seg'][k_], np.nan)
    elif np.all(np.abs(out['seg']['slope']) < out['seg']['slope_h']) and abs(out['phi_top'] - out['phi_bot']) < 0.01:
        print("  NOTE: the steady phi_s(z) of the permeation run is flat within its noise in every segment. If its network was frozen "
              "undeformed (deck FROZEN_AT=ref), set PERM_FROZEN_REF = True in cmp.Config: the local D_c, M_perm and the closures are void.")
    return out


def flux_from_unload(RW, PL, col='Dc'):
    """The flux the UNLOAD D_c predicts for the measured steady profile (closure ii): q L = integral of
    D_c/(1 - phi_s) dphi_s over the phi_s range of the fit.  One unload level: D_c constant at its value;
    several: linear in phi_s between them, held at the end values outside them.  col: 'Dc' | 'Dc_lo' | 'Dc_hi'
    (the fit-window range of each level) for the prediction's interval.  -> (q_pred, number of unload levels used);
    (nan, 0) without an unload."""
    if RW is None or not np.isfinite(RW['Dc']).any():
        return np.nan, 0
    ok = np.isfinite(RW[col])
    ph, Dc = _by_phi(RW['phi'][ok], RW[col][ok])
    x = np.linspace(PL['phi_bot'], PL['phi_top'], 400)
    D = np.interp(x, ph, Dc) if len(ph) > 1 else np.full_like(x, Dc[0])
    integ = float(np.sum(0.5 * (D[1:] / (1 - x[1:]) + D[:-1] / (1 - x[:-1])) * np.diff(x)))
    return integ / PL['L_fit'], int(ok.sum())


def _by_phi(phi, y):
    """(phi, y) sorted by phi with levels at the same phi_s (the same level from two runs) averaged: np.interp needs increasing x."""
    phi, y = np.asarray(phi, float), np.asarray(y, float)
    o = np.argsort(phi)
    phi, y = phi[o], y[o]
    keep = np.r_[True, np.diff(phi) > 1e-4]
    grp = np.cumsum(keep) - 1
    return np.array([phi[grp == g].mean() for g in range(grp[-1] + 1)]), np.array([y[grp == g].mean() for g in range(grp[-1] + 1)])


def unload_states(ccfg, decks):
    """Every compression level WITH an unload (deck Phase 2c, files _u<lvl>) across the given compression decks: the
    free re-swelling profile-fit D_c -- the trusted D_c and the only compression-side D_c of this comparison
    (2026-10-21) -- the level's phi_s, its displacement-strain secant M and
    kappa = D_c/M (interval from those of D_c and M).  -> dict of arrays (run_id, lvl, eps, phi, phi_h, Dc, Dc_R2, tau1,
    M_sec, M_sec_lo, M_sec_hi, M_pist, kappa, kappa_lo, kappa_hi) ordered by decreasing phi_s, or None
    when no level has an unload.  The hold D_c of these levels is NOT carried: it is a load measurement (the
    compression notebooks keep it)."""
    key = 'phi_' + ccfg.PHI_KIND
    rows, seen = [], set()
    for d in decks:
        if d is None or d.get('kind') != 'compression' or d['cfg'].RUN_ID in seen:
            continue
        seen.add(d['cfg'].RUN_ID)
        for L in d['levels']:
            Pf = (L.get('unload') or {}).get('prof')
            if Pf is None or L.get(key) is None:
                continue
            p, h = _interior_mean(L[key], L['interior'], ccfg.ci_level)
            Dc = float(Pf['Dc'])
            Dlo, Dhi = float(Pf['Dc_lo']), float(Pf['Dc_hi'])      # noise (+) fit windows >= 2 tau_1 (uni._Dc_interval, 2026-12-16)
            M, Mlo, Mhi = float(L['M_net']), float(L['M_net_lo']), float(L['M_net_hi'])
            rows.append(dict(run_id=d['cfg'].RUN_ID, lvl=str(L['lvl']), eps=float(L['eps_M']), phi=float(p), phi_h=float(h),
                             Dc=Dc, Dc_lo=Dlo, Dc_hi=Dhi, Dc_R2=float(Pf['R2']), tau1=float(Pf['tau1']),
                             M_sec=M, M_sec_lo=Mlo, M_sec_hi=Mhi, M_pist=float(L.get('M_pist', np.nan)),
                             kappa=Dc / M, kappa_lo=Dlo / Mhi, kappa_hi=Dhi / Mlo))
    if not rows:
        return None
    rows.sort(key=lambda r: -r['phi'])
    return {k: np.array([r[k] for r in rows]) for k in rows[0]}


def phi_dependence(ccfg, comp, perm, unload=None):
    """Everything for the D_c(phi_s) / kappa(phi_s) comparison: -> dict(S, C, PL, RW, q_pred, n_unload).
    comp: the compression sweep (the states and the equation of state sigma'(phi_s); its hold D_c is not used);
    perm: the permeation run;  unload: a compression deck, or a list of them, whose levels have an unload -- the
    ONLY source of a compression-side D_c here (2026-10-21).  Levels of `comp` with an unload count too."""
    decks = [comp] + [d for d in ([unload] if isinstance(unload, dict) else list(unload or [])) if d is not None]
    check_frames(perm, *decks)                              # one strain frame across the decks (2026-12-21)
    anchor = None
    key = 'phi_' + ccfg.PHI_KIND
    Rp = perm['R']
    if ccfg.EOS_ANCHOR and Rp.get(key) is not None:
        # the permeation run's zero-flux reference: the unseated, free-swollen gel -- one more uniform state of the same network
        pz = Rp['stress']['zz']
        if np.isfinite(pz.get('net_interior', np.nan)):
            pa, ha = _interior_mean(Rp[key], Rp['interior'], ccfg.ci_level)
            anchor = dict(label='free', phi=pa, phi_h=ha, sig=float(pz['net_interior']), sig_h=float(pz.get('net_interior_half', 0.0) or 0.0))
    S = compression_states(ccfg, comp, anchor=anchor)
    C = compression_curve(ccfg, S)
    PL = permeation_local(ccfg, perm, C)
    RW = unload_states(ccfg, decks)
    if RW is None:
        print("  NOTE: no compression level with an unload -> no compression-side D_c in this comparison "
              "(the holds' D_c is a load measurement and is not used; pass a run with _u<lvl> files as `unload`)")
    q_pred, n_u = (np.nan, 0) if PL['frozen'] else flux_from_unload(RW, PL)
    X = dict(S=S, C=C, PL=PL, RW=RW, q_pred=q_pred, n_unload=n_u, comp=comp, perm=perm, unload=decks[1:])
    X['q_pred_ci'] = ((np.nan, np.nan) if not n_u else
                      tuple(sorted((flux_from_unload(RW, PL, 'Dc_lo')[0], flux_from_unload(RW, PL, 'Dc_hi')[0]))))
    X['est'] = [] if PL['frozen'] else estimates(ccfg, X)
    X['pairs'] = [] if PL['frozen'] else closure_pairs(ccfg, X)
    return X


# ===========================================================================
#  3b. INDEPENDENT ESTIMATES AND THEIR CLOSURES (2026-12-07; the logic of isotropic.fig_closure_sweep)
# ===========================================================================
#  Every number drawn in fig_Dc / fig_kappa / fig_states (c) is ONE estimate of D_c, M or kappa that one run measures
#  with its own interval, tagged with the raw measurements it rests on (`inputs`).  Two estimates of the same quantity
#  are JUDGED against each other only when
#     * they share no input (a kappa built from the flux is not tested against a D_c built from the same flux), and
#     * they are at a common state (a compression level is compared with the membrane only if its phi_s lies inside the
#       range the membrane spans; nothing is extrapolated).
#  The verdict is |a - b| <= sqrt(h_a^2 + h_b^2), each h the half-width on the side facing the other estimate.  Pairs
#  that fail either condition are listed with the reason and carry no verdict.
_INPUT_WORDS = {'q': 'steady flux', 'dP': 'pressure drop', 'u_ss': 'steady displacement', 'u_t': 'displacement transient',
                'F_supp': 'support-force history', 'phi_ss': r'steady $\phi_s(z)$', 'stage_v': 'velocity-controlled stage',
                'stage_f': 'frozen-network stage'}


def _half(e, side):
    """half-width of estimate e on its lower (-1) or upper (+1) side; 0 when it carries no interval there"""
    b = e['lo'] if side < 0 else e['hi']
    return abs(e['v'] - b) if np.isfinite(b) else 0.0


def estimates(ccfg, X):
    """The independent estimates of D_c, M and kappa of the loaded runs -> list of dicts
    (q 'Dc' | 'M' | 'kappa', key, deck 'compression' | 'permeation', run, lvl, v, lo, hi, phi, phi_h | span,
     inputs (set of tags), what (label), judged (False = drawn for context: another state)).
    Compression: one per unload level and quantity.  Permeation (uni.perm_reconcile + permeation_local):
      D_c    transient profile fit            displacement transient + support-force history
             steady phi_s drop                steady flux + steady phi_s(z)
             kappa_dP x M = q L^2/(2|u_F|)    steady flux + steady displacement (dP cancels)
      M      dP L_ss/(2|u_F|)                 pressure drop + steady displacement
      kappa  Q L/(A dP), drive                steady flux + pressure drop
             q L/dP, velocity stage           its own stage
             D_c(transient)/M                 displacement transient + support force + steady displacement + pressure drop
             frozen network                   another state: not judged"""
    PL, RW = X['PL'], X.get('RW')
    E = []
    if RW is not None:
        for i in range(len(RW['phi'])):
            tag = f"{RW['run_id'][i]}:{RW['lvl'][i]}"
            base = dict(deck='compression', run=str(RW['run_id'][i]), lvl=str(RW['lvl'][i]), phi=float(RW['phi'][i]), phi_h=float(RW['phi_h'][i]), judged=True)
            E.append(dict(base, q='Dc', key='unload', v=float(RW['Dc'][i]), lo=float(RW['Dc_lo'][i]), hi=float(RW['Dc_hi'][i]),
                          inputs={tag + ':unload'}, what='re-swelling profile fit'))
            E.append(dict(base, q='M', key='secant', v=float(RW['M_sec'][i]), lo=float(RW['M_sec_lo'][i]), hi=float(RW['M_sec_hi'][i]),
                          inputs={tag + ':hold'}, what=r"hold: $\Delta\sigma'/\varepsilon$"))
            E.append(dict(base, q='kappa', key='unload/secant', v=float(RW['kappa'][i]), lo=float(RW['kappa_lo'][i]), hi=float(RW['kappa_hi'][i]),
                          inputs={tag + ':unload', tag + ':hold'}, what=r're-swelling $D_c$ / hold $M$'))
    P = X['perm']['P']
    run = X['perm']['cfg'].RUN_ID
    rc = P.get('recon') or {}
    span = (min(PL['phi_bot'], PL['phi_top']), max(PL['phi_bot'], PL['phi_top']))
    pb = dict(deck='permeation', run=run, lvl='', phi=0.5 * sum(span), phi_h=0.0, span=span, judged=True)

    def add(q, key, e, inputs, what, judged=True):
        if e and np.isfinite(e.get('v', np.nan)):
            E.append(dict(pb, q=q, key=key, v=float(e['v']), lo=float(e.get('lo', np.nan)), hi=float(e.get('hi', np.nan)),
                          inputs={f'{run}:{t}' for t in inputs}, what=what, judged=judged))

    Dt, Mp = (rc.get('Dc') or {}).get('profile'), rc.get('M')
    kap = rc.get('kappa') or {}
    add('Dc', 'transient', Dt, ('u_t', 'F_supp'), 'transient profile fit')
    if PL.get('Dc_ss'):
        add('Dc', 'steady phi', dict(zip(('v', 'lo', 'hi'), PL['Dc_ss'])), ('q', 'phi_ss'), r'steady: $qL/\ln[(1-\phi_P)/(1-\phi_F)]$')
    if kap.get('dP') and Mp:
        v = kap['dP']['v'] * Mp['v']
        rel = np.hypot(0.5 * (kap['dP']['hi'] - kap['dP']['lo']) / kap['dP']['v'], 0.5 * (Mp['hi'] - Mp['lo']) / Mp['v'])
        add('Dc', 'steady u', dict(v=v, lo=v * (1 - rel), hi=v * (1 + rel)), ('q', 'u_ss'), r'steady: $\kappa_{\Delta P}\times M = qL^2/(2|u_F|)$')
    add('M', 'steady u', Mp, ('dP', 'u_ss'), r'$\Delta P\,L_{ss}/(2|u_F|)$')
    add('kappa', 'dP', kap.get('dP'), ('q', 'dP'), r'Darcy, drive: $QL/(A\,\Delta P)$')
    add('kappa', 'v', kap.get('v'), ('stage_v',), r'Darcy, velocity-controlled stage: $qL/\Delta P$')
    add('kappa', 'Dc/M', kap.get('Dc'), ('u_t', 'F_supp', 'u_ss', 'dP'), r'transient $D_c$ / $M$')
    add('kappa', 'f', kap.get('f'), ('stage_f',), 'frozen network (another state: not judged)', judged=False)
    return E


def closure_pairs(ccfg, X):
    """Every pair of estimates of the same quantity (estimates), with the difference, the combined half-width and a
    verdict where one is allowed -> list of dicts (q, a, b, diff, half, ratio, status, why):
      status 'consistent' | 'DIFFERENT'   independent inputs and a common state
             'shared'                     the two rest on a common measurement (why names it): no verdict
             'state'                      the compression level's phi_s is outside the membrane's range: no verdict
    Compression levels are paired with each other only as replicates (the same level in two runs).
    Two more rows close the decks on quantities neither measures alone: the network-stress drop across the membrane
    (compression curve at the measured phi_s against dP, closure i) and the flux (unload D_c on the measured profile
    against Q/A, closure ii)."""
    E, PL = X['est'], X['PL']
    rows = []
    for q in ('Dc', 'M', 'kappa'):
        es = [e for e in E if e['q'] == q and e['judged']]
        for i, a in enumerate(es):
            for b in es[i + 1:]:
                if a['deck'] == b['deck'] == 'compression' and not (a['run'] != b['run'] and a['lvl'] == b['lvl']):
                    continue
                diff = a['v'] - b['v']
                half = float(np.hypot(_half(a, -1 if diff > 0 else 1), _half(b, 1 if diff > 0 else -1)))
                row = dict(q=q, a=a, b=b, diff=diff, half=half, ratio=a['v'] / b['v'], why='')
                shared = a['inputs'] & b['inputs']
                if shared:
                    row.update(status='shared', why='share ' + ', '.join(sorted(t.split(':')[-1] for t in shared)))
                elif a['deck'] != b['deck']:
                    c, m = (a, b) if a['deck'] == 'compression' else (b, a)
                    if m['span'][0] - ccfg.STATE_TOL <= c['phi'] <= m['span'][1] + ccfg.STATE_TOL:
                        row['status'] = 'consistent' if abs(diff) <= half else 'DIFFERENT'
                    else:
                        row.update(status='state', why=f"level phi_s {c['phi']:.3f} outside the membrane's {m['span'][0]:.3f}-{m['span'][1]:.3f}")
                else:
                    row['status'] = 'consistent' if abs(diff) <= half else 'DIFFERENT'
                rows.append(row)
    # ---- closure (i): network-stress drop over the part of the fit range the compression states cover ----
    if np.isfinite(PL.get('dsig', np.nan)) and PL['L_cov'] > 0:
        share = PL['dP'] * PL['L_cov'] / PL['L_mem']
        a = dict(v=PL['dsig'], lo=PL['dsig_ci'][0], hi=PL['dsig_ci'][1], deck='compression', what=r"compression $\sigma'(\phi_s)$ at the membrane's $\phi_s$", run=X['comp']['cfg'].RUN_ID, lvl='')
        b = dict(v=share, lo=np.nan, hi=np.nan, deck='permeation', what=r'$\Delta P \times L_{\rm cov}/L$ (uniform $\kappa$)', run=X['perm']['cfg'].RUN_ID, lvl='')
        diff = a['v'] - b['v']
        half = _half(a, -1 if diff > 0 else 1)
        rows.append(dict(q='dsig', a=a, b=b, diff=diff, half=half, ratio=a['v'] / b['v'], status='consistent' if abs(diff) <= half else 'DIFFERENT',
                         why=f"over z {PL['z_cov'][0]:.0f}-{PL['z_cov'][1]:.0f} ({100 * PL['L_cov'] / PL['L_fit']:.0f} % of the fit range inside the states)"))
    # ---- closure (ii): flux ----
    if X.get('n_unload', 0) > 0 and np.isfinite(X['q_pred']):
        a = dict(v=X['q_pred'], lo=X['q_pred_ci'][0], hi=X['q_pred_ci'][1], deck='compression', what=r'unload $D_c$ on the measured $\phi_s(z)$', run='', lvl='')
        b = dict(v=PL['q'], lo=PL['q'] - PL['q_h'], hi=PL['q'] + PL['q_h'], deck='permeation', what='measured $Q/A$', run=X['perm']['cfg'].RUN_ID, lvl='')
        diff = a['v'] - b['v']
        half = float(np.hypot(_half(a, -1 if diff > 0 else 1), _half(b, 1 if diff > 0 else -1)))
        rows.append(dict(q='q', a=a, b=b, diff=diff, half=half, ratio=a['v'] / b['v'], status='consistent' if abs(diff) <= half else 'DIFFERENT',
                         why=f"{X['n_unload']} unload level(s)"))
    return rows


def _plain(s):
    """a label without its LaTeX, for the printed tables"""
    for a, b in ((r'\Delta', 'd'), (r'\sigma', 'sigma'), (r'\varepsilon', 'eps'), (r'\kappa', 'kappa'), (r'\phi', 'phi'), (r'\times', ' x '),
                 (r'\ln', 'ln'), (r'\,', ' '), (r'\rm ', ''), ('$', ''), ('{', ''), ('}', ''), ('\\', '')):
        s = s.replace(a, b)
    return s


def print_closures(ccfg, X):
    """The estimates and the pair table (estimates, closure_pairs)."""
    E, rows = X.get('est') or [], X.get('pairs') or []
    if not E:
        return
    ci = int(ccfg.ci_level * 100)
    name = {'Dc': 'D_c', 'M': 'M', 'kappa': 'kappa', 'dsig': "sigma' drop", 'q': 'flux q'}
    span = X['PL']
    print(f"\nINDEPENDENT ESTIMATES  (membrane phi_s {min(span['phi_bot'], span['phi_top']):.3f}-{max(span['phi_bot'], span['phi_top']):.3f}; "
          f"intervals: {ci} % CIs, the fit-window / fit-variant range for the two transient D_c)")
    for q in ('Dc', 'M', 'kappa'):
        for e in [e for e in E if e['q'] == q]:
            where = f"phi_s {e['phi']:.3f}" if e['deck'] == 'compression' else 'membrane'
            src = f"{e['run']}{' level ' + e['lvl'] if e['lvl'] else ''}"
            print(f"  {name[q]:<6s} {e['v']:.4f} [{e['lo']:.4f}, {e['hi']:.4f}]   {e['deck']:<11s} {where:<12s} {_plain(e['what']):<46s} {src}")
    print("\nCLOSURES between estimates that share no measurement and are at a common state  (|a - b| against the combined half-width)")
    lab = lambda e: f"{e['deck'][:4]}. {_plain(e['what'])}" + (f" [{e['lvl']}, {e['run']}]" if e['lvl'] else '')
    for r in rows:
        if r['status'] == 'state':                  # summarized below: one line per level, not one per pair
            continue
        la, lb = lab(r['a']), lab(r['b'])
        fmt = '.3e' if r['q'] == 'q' else '.4f'
        verdict = {'shared': 'not judged: ' + r['why']}.get(r['status'], r['status'] + (f"   ({r['why']})" if r['why'] else ''))
        print(f"  {name[r['q']]:<11s} {la:<70s} vs {lb:<52s} {format(r['a']['v'], fmt)} vs {format(r['b']['v'], fmt)}   "
              f"diff {format(r['diff'], '+' + fmt)} ± {format(r['half'], fmt)}  ratio {r['ratio']:.2f}   {verdict}")
    j = [r for r in rows if r['status'] in ('consistent', 'DIFFERENT')]
    print(f"  judged: {len(j)} pairs, {sum(r['status'] == 'consistent' for r in j)} consistent, {sum(r['status'] == 'DIFFERENT' for r in j)} different;  "
          f"not judged: {sum(r['status'] == 'shared' for r in rows)} sharing a measurement, {sum(r['status'] == 'state' for r in rows)} at another state")
    away = sorted({(e['lvl'], e['run'], round(e['phi'], 3)) for r in rows if r['status'] == 'state' for e in (r['a'], r['b']) if e['deck'] == 'compression'},
                  key=lambda t: -t[2])
    if away:
        print("  compression levels outside the membrane's phi_s range (drawn hollow, compared with nothing): "
              + ', '.join(f"{l} (phi_s {p:.3f}, {r_})" for l, r_, p in away))
    cr, pr = X['comp']['cfg'], X['perm']['cfg']
    if cr.DATANAME != pr.DATANAME:
        print(f"  NOTE: the two decks ran different data files ({cr.DATANAME} / {pr.DATANAME}): a difference is a statement about the pair.")
    print("  NOTE: the compression reference is the SEATED gel and the permeation reference the free one; phi_s carries that offset between the decks.")


# ===========================================================================
#  4. SUMMARY
# ===========================================================================
def print_summary(ccfg, X):
    S, C, PL, RW = X['S'], X['C'], X['PL'], X.get('RW')
    print(f"D_c and kappa vs the solvent volume fraction  (phi_s = {PHI_LABEL[ccfg.PHI_KIND]})")
    print(f"\nCOMPRESSION STATES  {X['comp']['cfg'].RUN_ID}:  M = the level's displacement-strain secant dsigma'/eps_disp (the sweep "
          f"notebook's);  sigma'(phi_s) = PCHIP through the states ({C['n_draws']} MC draws), for the closures.")
    print("  The levels' hold D_c (a LOAD measurement) is not used anywhere in this comparison; the sweep notebook keeps it.")
    print("  level   phi_s            eps     sigma' (absolute)   M [CI]")
    for i in range(len(S['phi'])):
        if S['kind'][i] != 'level':
            print(f"  {S['label'][i]:<6s}  {S['phi'][i]:.4f} ± {S['phi_h'][i]:.4f}  {'  --  ' if S['kind'][i] == 'anchor' else '0.0000'}  {S['sig'][i]:+.4f}    --"
                  + ('   <- the permeation run\'s zero-flux reference (free-swollen; EOS_ANCHOR)' if S['kind'][i] == 'anchor' else '   <- seated reference (carries the preload)'))
            continue
        print(f"  {S['label'][i]:<6s}  {S['phi'][i]:.4f} ± {S['phi_h'][i]:.4f}  {S['eps'][i]:.4f}  {S['sig'][i]:.4f}    "
              f"{S['M_sec'][i]:.3f} [{S['M_sec_lo'][i]:.3f}, {S['M_sec_hi'][i]:.3f}]")
    sg = PL['seg']
    if PL['frozen']:
        _print_frozen(ccfg, X)
        return
    print(f"\nPERMEATION  {X['perm']['cfg'].RUN_ID}:  steady profile over z in [{PL['z_lo']:.0f}, {PL['z_hi']:.0f}] ({len(PL['z'])} bins, "
          f"{ccfg.PERM_TRIM:g} sigma trimmed at each end);  q = Q/A = {PL['q']:.3e} ± {PL['q_h']:.1e};  dP = {PL['dP']:.4f}")
    print(f"  phi_s: {PL['phi_bot']:.3f} (support side) -> {PL['phi_top']:.3f} (feed side);  zero-flux reference {PL['phi_ref']:.3f}")
    how = {'lag': 'u_F from the per-atom (Lagrangian) steady displacement of the free face, paired with the zero-flux reference',
           'prof': 'u_F from the steady-profile parabola', 'bb': 'u_F from the bounding-box thickness change',
           'trace': 'u_F from the thickness-trace asymptote'}.get(PL['M_perm_how'], str(PL['M_perm_how']))
    print(f"  M_perm = {PL['M_perm']:.4f} [{PL['M_perm_ci'][0]:.4f}, {PL['M_perm_ci'][1]:.4f}] = dP L/(2|u_F|) of the permeation run itself "
          f"({how}; PERM_M_PRIMARY = '{PL['M_perm_how']}') divides every local kappa")
    print("  segment   z      phi_s    dphi_s/dz [CI half]      D_c = q phi_p/(dphi_s/dz) [CI]     kappa = D_c/M_perm [CI]")
    for i in range(len(sg['z'])):
        print(f"  {i + 1:<7d}  {sg['z'][i]:6.1f}  {sg['phi'][i]:.4f}   {sg['slope'][i]:.3e} ± {sg['slope_h'][i]:.1e}   {sg['Dc'][i]:.4f} [{sg['Dc_lo'][i]:.4f}, {sg['Dc_hi'][i]:.4f}]"
              f"          {sg['kappa'][i]:.4f} [{sg['kappa_lo'][i]:.4f}, {sg['kappa_hi'][i]:.4f}]"
              + ('   <-- slope not resolved (CI reaches 0): lower bound only' if not np.isfinite(sg['Dc_hi'][i]) else ''))
    kd = PL['kappa_darcy']
    print("  membrane averages (permeation notebook):  "
          + (f"Darcy kappa = Q L/(A dP) = {kd[0]:.4f} [{kd[1]:.4f}, {kd[2]:.4f}]"
             + (f", kappa_Darcy x M_perm = {kd[0] * PL['M_perm']:.4f};  " if np.isfinite(PL['M_perm']) else ';  ') if kd else '')
          + f"consolidation-fit D_c = {PL['Dc_prof']:.4f} (profile) / {PL['Dc_trace']:.4f} (trace)")
    if RW is not None:
        print("\nUNLOAD (free re-swelling after a hold) -- the compression-side D_c of this comparison (the trusted estimate):")
        print("  run                                         level  eps_disp  phi_s            D_c profile  R^2    M_sec [CI]             kappa = D_c/M_sec [CI]")
        for i in range(len(RW['phi'])):
            print(f"  {RW['run_id'][i]:<43s} {RW['lvl'][i]:<6s} {RW['eps'][i]:.4f}    {RW['phi'][i]:.4f} ± {RW['phi_h'][i]:.4f}  {RW['Dc'][i]:.4f}       {RW['Dc_R2'][i]:.3f}  "
                  f"{RW['M_sec'][i]:.3f} [{RW['M_sec_lo'][i]:.3f}, {RW['M_sec_hi'][i]:.3f}]   "
                  f"{RW['kappa'][i]:.4f} [{RW['kappa_lo'][i]:.4f}, {RW['kappa_hi'][i]:.4f}]")
        if kd:
            print(f"  against the permeation Darcy kappa {kd[0]:.4f} [{kd[1]:.4f}, {kd[2]:.4f}]")
    else:
        print("\nUNLOAD: no loaded compression level has an unload -> no compression-side D_c / kappa in this comparison")
    if PL.get('Dc_ss'):
        d = PL['Dc_ss']
        dp = (X['perm']['P'].get('dphi') or {}).get('phi_' + ccfg.PHI_KIND)
        print(f"  whole fit range: D_c = q L/ln[(1-phi_P)/(1-phi_F)] = {d[0]:.4f} [{d[1]:.4f}, {d[2]:.4f}]"
              + (f"   (permeation notebook, quadratic fit read at the faces, no trim: {dp['Dc']:.4f} [{dp['Dc_lo']:.4f}, {dp['Dc_hi']:.4f}] -- "
                 f"the value moves with how the two face layers are treated)" if dp else ''))
    print_closures(ccfg, X)


def _print_frozen(ccfg, X):
    """The permeation / unload / comparison blocks of print_summary for a permeation run with the network frozen undeformed."""
    PL, RW = X['PL'], X.get('RW')
    kd = PL['kappa_darcy']
    print(f"\nPERMEATION  {X['perm']['cfg'].RUN_ID}  (network FROZEN undeformed, PERM_FROZEN_REF):  q = Q/A = {PL['q']:.3e} ± {PL['q_h']:.1e};  "
          f"dP = {PL['dP']:.4f};  phi_s = {0.5 * (PL['phi_bot'] + PL['phi_top']):.3f} across the membrane (flat: the reference state)")
    print("  no local D_c, M_perm, transient D_c or closures: the profile has no slope and the network no displacement.")
    if kd:
        print(f"  Darcy kappa = Q L/(A dP) = {kd[0]:.4f} [{kd[1]:.4f}, {kd[2]:.4f}]  (zero-strain permeability)")
    if RW is None:
        print("\nUNLOAD: no loaded compression level has an unload -> nothing to compare the Darcy kappa with")
        return
    print("\nUNLOAD (free re-swelling after a hold) against the frozen-network Darcy kappa:")
    print("  run                                         level  phi_s            D_c profile  M_sec [CI]             kappa = D_c/M_sec [CI]"
          + ("     / kappa_Darcy   kappa_Darcy x M_sec  (vs D_c)" if kd else ''))
    for i in range(len(RW['phi'])):
        print(f"  {RW['run_id'][i]:<43s} {RW['lvl'][i]:<6s} {RW['phi'][i]:.4f} ± {RW['phi_h'][i]:.4f}  {RW['Dc'][i]:.4f}       "
              f"{RW['M_sec'][i]:.3f} [{RW['M_sec_lo'][i]:.3f}, {RW['M_sec_hi'][i]:.3f}]   "
              f"{RW['kappa'][i]:.4f} [{RW['kappa_lo'][i]:.4f}, {RW['kappa_hi'][i]:.4f}]"
              + (f"   {RW['kappa'][i] / kd[0]:.2f}            {kd[0] * RW['M_sec'][i]:.4f}               ({RW['Dc'][i] / (kd[0] * RW['M_sec'][i]):.2f})" if kd else ''))
    print("  (The unload level sits at a lower phi_s than the frozen membrane: kappa falls with compression,\n"
          "   so the two are not at the same state.  CLOSURES: skipped -- they need the membrane's phi_s gradient.)")


def print_phi_kinds(ccfg, comp, perm, unload=None, kinds=('cal', 'vor', 'mf')):
    """The same comparison under each phi_s definition, one line per permeation segment: how much
    of the result hangs on the choice (and on the noise of the Voronoi profiles).  The compression-side
    D_c it compares with is the UNLOAD one (constant at one level, interpolated over several)."""
    from dataclasses import replace
    if ccfg.PERM_FROZEN_REF:
        print('phi_s definition   frozen membrane phi_s   unload level phi_s   (frozen network: no local D_c to compare under each definition)')
        for kind in kinds:
            try:
                X = phi_dependence(replace(ccfg, PHI_KIND=kind), comp, perm, unload)
            except ValueError as e:
                print(f'  {kind:<4s} skipped: {e}')
                continue
            RW = X.get('RW')
            print(f"  {kind:<16s} {0.5 * (X['PL']['phi_bot'] + X['PL']['phi_top']):.3f}                   "
                  + (', '.join(f"{v:.3f}" for v in RW['phi']) if RW is not None else 'n/a'))
        return
    print('phi_s definition   segment phi_s    D_c local [CI]              kappa local    |  unload D_c (compression side)   ratio')
    for kind in kinds:
        try:
            X = phi_dependence(replace(ccfg, PHI_KIND=kind), comp, perm, unload)
        except ValueError as e:
            print(f'  {kind:<4s} skipped: {e}')
            continue
        sg, RW = X['PL']['seg'], X.get('RW')
        for i in range(len(sg['z'])):
            if RW is not None and np.isfinite(RW['Dc']).any():
                ok = np.isfinite(RW['Dc'])
                order = np.argsort(RW['phi'][ok])
                Dc_u = float(np.interp(sg['phi'][i], RW['phi'][ok][order], RW['Dc'][ok][order]))
                tail = f"{Dc_u:.4f}{' (one level, constant)' if ok.sum() == 1 else '':<24s} {sg['Dc'][i] / Dc_u:.2f}"
            else:
                tail = 'n/a'
            print(f"  {kind:<16s} {sg['phi'][i]:.3f}            {sg['Dc'][i]:.4f} [{sg['Dc_lo'][i]:.4f}, {sg['Dc_hi'][i]:.4f}]   {sg['kappa'][i]:.4f}         |  {tail}")
        print(f"  {kind:<16s} closures: sigma' drop {X['PL']['dsig']:.4f} (linear share {X['PL']['dP'] * X['PL']['L_fit'] / X['PL']['L_mem']:.4f});  "
              + (f"flux predicted (unload D_c)/measured {X['q_pred'] / X['PL']['q']:.2f}" if X.get('n_unload', 0) else 'flux closure skipped (no unload)'))


# ===========================================================================
#  5. FIGURES -- the permeation membrane on its own (2026-10-08)
# ===========================================================================
def fig_strain_solvent(ccfg, comp, lvl=None, layout='stacked'):
    """The compression run over its whole load + unload on one time axis (uni.fig_strain_solvent): (a) the strain
    diagnostic (eps_Rg, eps_BB, plate gap), (b) the rate at which solvent enters (> 0) or leaves (< 0) the gel, from the
    polymer mass planes (uni.gel_solvent_series).  The level drawn: `lvl`, else the first level with an unload, else the
    first level.  layout 'twin' puts both on one panel (strain left, rate right).  The deck's own library saves it under
    the deck's plot folder; a copy goes to the comparison folder."""
    cfg, R, levels = comp['cfg'], comp['R'], comp['levels']
    pick = [L for L in levels if str(L['lvl']) == str(lvl)] if lvl is not None else [L for L in levels if L.get('U') is not None]
    L = (pick or levels)[0]
    fig = uni.fig_strain_solvent(cfg, R, L, layout=layout)
    if fig is not None and ccfg.save:
        ccfg.PLOT_DIR.mkdir(parents=True, exist_ok=True)
        out = ccfg.PLOT_DIR / ('compression_strain_solvent_cycle' + ('_twin' if layout == 'twin' else '') + '.png')
        fig.savefig(out, dpi=150, bbox_inches='tight')
        print('copied to', out)
    return fig


def fig_thermo_pressure_norm(ccfg, perm):
    """The permeation notebook's normalized thermodynamic-pressure figure (uni.fig_thermo_pressure_norm:
    solvent, polymer and total traces with the back pressure removed, / dP_ext) with its two dash-dot
    guides dP_th = (4/3)(G/M) dP_ext, one per shear-modulus estimate (cfg.G_REF = the shear decks' G,
    cfg.G_COMP_REF = the lateral network stress of the compression holds; M = this run's).  The deck's
    own library draws and saves it under the deck's plot folder; a copy goes to the comparison folder."""
    cfg, R, P = perm['cfg'], perm['R'], perm['P']
    if cfg.G_REF is None and cfg.G_COMP_REF is None:
        print('NOTE: set G_REF / G_COMP_REF in the permeation Config for the two dP_th guides')
    fig = uni.fig_thermo_pressure_norm(cfg, R, P)
    if fig is not None and ccfg.save:
        ccfg.PLOT_DIR.mkdir(parents=True, exist_ok=True)
        out = ccfg.PLOT_DIR / 'perm_thermo_pressure_norm.png'
        fig.savefig(out, dpi=150, bbox_inches='tight')
        print('copied to', out)
    return fig


def _band(ax, x, prof, color, ls, lw, label, alpha=0.22, scale=1.0, zorder=3):
    """A (mean, lo, hi) bin profile times `scale`: 95 % band + line.  Returns the line handle."""
    m, lo, hi = (np.asarray(a, float) * scale for a in prof)
    ax.fill_between(x, lo, hi, color=color, alpha=alpha, lw=0, zorder=zorder)
    h, = ax.plot(x, m, ls=ls, color=color, lw=lw, zorder=zorder + 1, label=label)
    return h


def _in_window(z, lo, hi):
    """1 inside [lo, hi], nan outside: multiplies a profile to trim it to the window."""
    return np.where((np.asarray(z, float) >= lo) & (np.asarray(z, float) <= hi), 1.0, np.nan)


def fig_solvent_measures(ccfg, perm):
    """The analog of the permeation notebook's figure 7a for the membrane community: three measures
    of "how much solvent is where", reference (zero flux, dashed) and steady permeation (solid), each
    with its 95 % band over frames / snapshots:

      * solvent CONCENTRATION  c_s = phi_s^cal rho_s,0 / M_s  (left axis, beads per sigma^3; M_s = 1 in LJ
        units, rho_s,0 = the bulk reservoir density at zero flux) -- phi_s^cal is the lambda-calibrated Voronoi
        fraction, the thermodynamic solvent volume fraction;
      * the solvent MASS fraction  rho_s(z)/rho_s,0  (= the NUMBER fraction, all beads of mass 1) -- the local
        density relative to the bulk; it is NOT 1 in the feed reservoir, whose solvent is denser under the feed
        pressure, and it counts solvent packed against the polymer that the calibration assigns to the network;
      * the PROBE POROSITY  eps_g  (lib/psd.py; a solvent-sized probe of radius cfg.PSD_R_PROBE, the fraction of
        space its center can occupy, as PoreBlazer in Marioni et al.) -- geometric, below the thermodynamic
        fraction because the excluded shell around every bead is counted as solid.

    The fractions sit on the right axis, scaled by rho_s,0 so the three curves are directly comparable (the
    calibrated curve reads phi_s^cal there).  The individual steady Voronoi frames of c_s are drawn faintly
    (ccfg.CONC_FRAMES) to show the frame-to-frame noise.  The z range is the membrane plus ccfg.CONC_MARGIN sigma
    of reservoir on either side.  (b) (ccfg.CONC_DIFF_PANEL): the mass fraction and eps_g minus phi_s^cal."""
    cfg, R, P = perm['cfg'], perm['R'], perm['P']
    rho0 = float(R.get('rho_s0', np.nan))
    if not np.isfinite(rho0):
        print('solvent-measures figure skipped (no reference solvent density -> no rho_s,0)')
        return None
    if P.get('phi_cal') is None:
        print('solvent-measures figure skipped (no calibrated phi_s: VOR_ENABLE + calibration artifact needed)')
        return None
    S, S0 = P.get('psd'), R.get('psd')
    if S is None:
        print('  NOTE: no steady probe porosity (PSD_ENABLE / tessellated frames) -> eps_g left out')
    z = np.asarray(R['z'], float)
    zx = uni.zn(R, z)
    # ---- z window: membrane (reference and steady) + the margin ----
    bw = cfg.binWidth
    zf = P['shade_hi'] if P.get('shade_hi') is not None else R['z_feed']          # the final feed-piston plane
    lo_z = min(R['z_gel_lo'], P['z_mem_lo']) - ccfg.CONC_MARGIN
    hi_z = min(zf + bw, max(R['z_gel_hi'], P['z_mem_hi']) + ccfg.CONC_MARGIN)       # feed side: up to the piston (no vacuum)
    win = _in_window(z, lo_z, hi_z)
    ncol = 2 if ccfg.CONC_DIFF_PANEL else 1
    fig, axes = plt.subplots(1, ncol, figsize=(10.5 * ncol + 2, 7), constrained_layout=True,
                             gridspec_kw=(dict(width_ratios=[1.45, 1]) if ncol == 2 else None), squeeze=False)
    ax = axes[0, 0]
    C_CAL, C_MF, C_POR = WONG['green'], WONG['orange'], WONG['blue']
    rp = cfg.PSD_R_PROBE
    # ---- reference (dashed) ----
    if R.get('phi_cal') is not None:
        _band(ax, zx, [np.asarray(a) * win for a in R['phi_cal']], C_CAL, '--', 1.8, r'$c_s$ reference (zero flux)', scale=rho0, alpha=0.18)
    if R.get('phi_mf') is not None:
        _band(ax, zx, [np.asarray(a) * win for a in R['phi_mf']], C_MF, '--', 1.8, r'$\rho_s/\rho_{s,0}$ reference', scale=rho0, alpha=0.18)
    if S0 is not None:
        _band(ax, zx, [np.asarray(a) * win for a in S0['por']], C_POR, '--', 1.8, r'$\epsilon_g$ reference', scale=rho0, alpha=0.18)
    # ---- steady (solid) ----
    vf = P.get('vf')
    if ccfg.CONC_FRAMES and vf is not None and vf.get('phi_cal') is not None and P.get('vor_steady_ts') is not None:
        sm = np.isin(vf['ts'], P['vor_steady_ts'])
        for row in np.asarray(vf['phi_cal'], float)[sm]:
            ax.plot(zx, row * win * rho0, '-', color=C_CAL, lw=0.8, alpha=0.45, zorder=4)
        n_fr = int(sm.sum())
    else:
        n_fr = len(P.get('vor_steady_ts', []))
    h_cal = _band(ax, zx, [np.asarray(a) * win for a in P['phi_cal']], C_CAL, '-', 2.8,
                  rf'$c_s=\phi_s^{{\rm cal}}\,\rho_{{s,0}}/M_s$  steady' + (f' (faint: each of the {n_fr} frames)' if ccfg.CONC_FRAMES else f' ({n_fr} frames)'), scale=rho0)
    h_mf = h_por = None
    if P.get('phi_mf') is not None:
        n_sn = int((np.asarray(P['mf_ts']) >= P['halt_ts']).sum()) if 'mf_ts' in P else 0
        h_mf = _band(ax, zx, [np.asarray(a) * win for a in P['phi_mf']], C_MF, '-', 2.4,
                     r'mass (= number) fraction $\rho_s(z)/\rho_{s,0}$  steady' + (f' ({n_sn} snapshots)' if n_sn else ''), scale=rho0)
    if S is not None:
        h_por = _band(ax, zx, [np.asarray(a) * win for a in S['por']], C_POR, '-', 2.4,
                      rf'probe porosity $\epsilon_g$  steady ($r_{{\rm probe}}={rp:g}\,\sigma$)', scale=rho0)
    ax.axhline(rho0, color='k', ls=':', lw=1.2, alpha=0.6, zorder=1)
    uni.shade_gel(ax, R, P)
    uni.mark_walls(ax, R, P)
    uni.finish_axes(ax, r'concentration  $c_s=\phi_s\,\rho_{s,0}/M_s$   (beads/$\sigma^3$)',
                    r'(a) concentration $c_s$ vs mass fraction $\rho_s/\rho_{s,0}$ vs probe porosity $\epsilon_g$', R=R)
    ax.set_xlim(sorted([uni.zn(R, lo_z), uni.zn(R, hi_z)]))
    ax.set_ylim(0, rho0 * 1.42)                                           # headroom for the legend and the numbers box
    ax2 = ax.secondary_yaxis('right', functions=(lambda c: c / rho0, lambda f: f * rho0))
    ax2.set_ylabel(r'fraction  $c_s/\rho_{s,0}$  (--)')
    ax.legend(loc='upper right', fontsize=9, framealpha=0.9)
    # ---- the numbers: interior means and the reservoir values of the mass fraction ----
    def _im(D, k, mask):
        return np.nanmean(np.asarray(D[k][0], float)[mask]) if D.get(k) is not None else np.nan
    im = P['interior']
    txt = ['steady, gel interior:',
           rf'  $c_s$ = {_im(P, "phi_cal", im) * rho0:.3f} $\sigma^{{-3}}$  ($\phi_s^{{\rm cal}}$ = {_im(P, "phi_cal", im):.3f})',
           rf'  $\rho_s/\rho_{{s,0}}$ = {_im(P, "phi_mf", im):.3f}' + (rf'    $\epsilon_g$ = {np.nanmean(S["por"][0][im]):.3f}' if S is not None else '')]
    if P.get('phi_mf') is not None:
        feed = (z >= P['z_mem_hi'] + bw) & (z <= zf - bw)
        perm_res = (z <= P['z_mem_lo'] - bw) & (z >= R['z_perm'] + bw) if np.isfinite(R.get('z_perm', np.nan)) else np.zeros_like(z, bool)
        txt.append(r'reservoirs, $\rho_s/\rho_{s,0}$:  feed ' + (f'{_im(P, "phi_mf", feed):.3f}' if feed.any() else '--')
                   + (rf',  permeate {_im(P, "phi_mf", perm_res):.3f}' if perm_res.any() else ''))
        txt.append(rf'  ($\rho_{{s,0}}$ = {rho0:.3f}: bulk reservoir at zero flux)')
    uni.annotate_box(ax, '\n'.join(txt), loc='upper left', fontsize=10)
    # ---- (b) differences from the calibrated fraction ----
    if ccfg.CONC_DIFF_PANEL:
        bx = axes[0, 1]
        cal = np.asarray(P['phi_cal'][0], float)
        cal_h = 0.5 * (np.asarray(P['phi_cal'][2], float) - np.asarray(P['phi_cal'][1], float))
        mem = P['in_mem'] & np.isfinite(cal) & (cal > cfg.PHI_FLOOR)
        wm = np.where(mem, 1.0, np.nan)
        bx.axhline(0.0, color=C_CAL, lw=2.0, zorder=2, label=r'$\phi_s^{\rm cal}$ (zero line)')
        bx.fill_between(zx, -cal_h * wm, cal_h * wm, color=C_CAL, alpha=0.18, lw=0, zorder=1, label=r'95 % band of $\phi_s^{\rm cal}$')
        for D, k, col, lab in ((P, 'phi_mf', C_MF, r'$\rho_s/\rho_{s,0}-\phi_s^{\rm cal}$  (solvent the calibration assigns to the network)'),
                               (S, 'por', C_POR, r'$\epsilon_g-\phi_s^{\rm cal}$  (excluded shell around the beads, $r_{\rm probe}$)')):
            if D is None or D.get(k) is None:
                continue
            m, lo, hi = (np.asarray(a, float) for a in D[k])
            bx.fill_between(zx, (lo - cal) * wm, (hi - cal) * wm, color=col, alpha=0.2, lw=0, zorder=2)
            bx.plot(zx, (m - cal) * wm, '-', color=col, lw=2.4, zorder=3, label=lab + f'  (interior mean {np.nanmean((m - cal)[P["interior"]]):+.3f})')
        uni.shade_gel(bx, R, P)
        uni.mark_walls(bx, R, P)
        uni.finish_axes(bx, r'difference from $\phi_s^{\rm cal}$  (--)', r'(b) steady membrane: $\rho_s/\rho_{s,0}$ and $\epsilon_g$ minus $\phi_s^{\rm cal}$', R=R)
        bx.set_xlim(sorted([uni.zn(R, P['z_mem_lo'] - 0.5 * ccfg.CONC_MARGIN), uni.zn(R, P['z_mem_hi'] + 0.5 * ccfg.CONC_MARGIN)]))
        smart_legend(bx, fontsize=10)
    fig.suptitle(rf'Three measures of the solvent across the membrane, zero flux (dashed) and steady permeation (solid):  '
                 rf'$c_s=\phi_s^{{\rm cal}}\rho_{{s,0}}/M_s$ ($\lambda$-calibrated Voronoi),  $\rho_s/\rho_{{s,0}}$ (mass = number fraction),  '
                 rf'$\epsilon_g$ (probe porosity)' + '\n'
                 rf'$\rho_{{s,0}}$ = {rho0:.3f} $\sigma^{{-3}}$ (bulk reservoir at zero flux), $M_s$ = 1, $r_{{\rm probe}}$ = {rp:g} $\sigma$  |  {cfg.sim_name}',
                 fontsize=12, fontweight='bold')
    return _save(fig, ccfg, 'perm_solvent_measures')


# ===========================================================================
#  6. FIGURES -- D_c and kappa against phi_s
# ===========================================================================
def _phi_axis(ax, ccfg):
    ax.set_xlabel(rf"solvent volume fraction  $\phi_s$  ({PHI_LABEL[ccfg.PHI_KIND]})")
    ax.invert_xaxis()                                    # compression to the right
    ax.grid(alpha=0.3)


_EST_STYLE = {  # (marker, color key) per permeation estimate; compression runs take blue shades and their own markers
    ('Dc', 'transient'): ('D', 'vermillion'), ('Dc', 'steady phi'): ('s', 'orange'), ('Dc', 'steady u'): ('^', 'reddishpurple'),
    ('M', 'steady u'): ('D', 'vermillion'),
    ('kappa', 'dP'): ('D', 'vermillion'), ('kappa', 'v'): ('s', 'green'), ('kappa', 'Dc/M'): ('^', 'reddishpurple'), ('kappa', 'f'): ('v', 'black'),
}
_Q_NAME = {'Dc': '$D_c$', 'M': '$M$', 'kappa': r'$\kappa$'}


def _est_panel(ax, ccfg, X, q, legend_fs=10, legend_y=-0.19):
    """One quantity, every independent estimate of it (estimates) against phi_s with its interval.
    Compression: one point per unload level at the level's phi_s (hollow = outside the membrane's phi_s range, drawn but
    not judged).  Permeation: one point per estimate at the middle of the range the membrane spans, the horizontal bar
    covering that range (a membrane average belongs to the whole of it); the points are nudged apart so their bars do
    not overlap.  The box gives the verdicts of closure_pairs for this quantity."""
    E = [e for e in X['est'] if e['q'] == q]
    PL = X['PL']
    span = (min(PL['phi_bot'], PL['phi_top']), max(PL['phi_bot'], PL['phi_top']))
    ax.axvspan(*span, color=WONG['orange'], alpha=0.10, lw=0, label=r'$\phi_s$ range of the permeation membrane')
    runs = []
    for e in E:
        if e['deck'] == 'compression' and e['run'] not in runs:
            runs.append(e['run'])
    blues = [WONG['blue'], WONG['skyblue'], '0.3']
    for k, run in enumerate(runs):
        es = sorted([e for e in E if e['deck'] == 'compression' and e['run'] == run], key=lambda e: -e['phi'])
        col, mk = blues[k % 3], ('o', '*', 'P')[k % 3]
        inside = np.array([span[0] - ccfg.STATE_TOL <= e['phi'] <= span[1] + ccfg.STATE_TOL for e in es])
        x, y = np.array([e['phi'] for e in es]), np.array([e['v'] for e in es])
        yerr = np.array([[_half(e, -1) for e in es], [_half(e, 1) for e in es]])
        xerr = np.array([e['phi_h'] for e in es])
        for sel, mfc, lab in ((inside, col, f"compression, {_plain(es[0]['what'])}  [{run}]"), (~inside, 'white', None)):
            if sel.any():
                ax.errorbar(x[sel], y[sel], yerr=yerr[:, sel], xerr=xerr[sel], fmt=mk, color=col, mfc=mfc, ms=16 if mk == '*' else 10, mew=1.8,
                            capsize=4, lw=1.8, zorder=6, label=lab)
        if (~inside).any() and k == 0:
            ax.plot([], [], mk, color=col, mfc='white', ms=10, mew=1.8, label="... hollow: outside the membrane's $\\phi_s$ range (not judged)")
    pe = [e for e in E if e['deck'] == 'permeation']
    off = 0.12 * (span[1] - span[0])
    for k, e in enumerate(pe):
        mk, ck = _EST_STYLE.get((q, e['key']), ('D', 'black'))
        col = WONG[ck]
        x = e['phi'] + off * (k - 0.5 * (len(pe) - 1))
        val = f"{sig(e['v'])}" + (f" [{sig(e['lo'])}, {sig(e['hi'])}]" if np.isfinite(e['lo']) else '')
        ax.errorbar([x], [e['v']], yerr=[[_half(e, -1)], [_half(e, 1)]], fmt=mk, color=col, mfc=col if e['judged'] else 'white', ms=11, mew=1.8,
                    capsize=5, lw=2.2, zorder=5, label=f"permeation, {e['what']}: {val}")
        ax.plot(span, [e['v'], e['v']], '-', color=col, lw=1.6, alpha=0.55, zorder=4)
    rows = [r for r in X['pairs'] if r['q'] == q]
    j = [r for r in rows if r['status'] in ('consistent', 'DIFFERENT')]
    if rows:
        txt = (f"independent pairs at a common state: {sum(r['status'] == 'consistent' for r in j)} of {len(j)} consistent"
               + (f"\nnot judged: {len(rows) - len(j)} (shared measurement or another state)" if len(rows) > len(j) else ''))
        ax.text(0.02, 0.03, txt, transform=ax.transAxes, fontsize=legend_fs, va='bottom', ha='left',
                bbox=dict(boxstyle='round', fc='white', ec='0.6', alpha=0.9), zorder=9)
    ax.set_ylim(bottom=0)
    _phi_axis(ax, ccfg)
    ax.legend(loc='upper left', bbox_to_anchor=(0.0, legend_y), fontsize=legend_fs, frameon=False, ncol=1, borderaxespad=0.0)


def fig_states(ccfg, X):
    """(a) the steady permeation phi_s(z) with its fit and the compression levels' phi_s;
    (b) the compression curve sigma'(phi_s) in ABSOLUTE network stress, with the free-swollen anchor when used, and the
    membrane's two ends (0 at the feed face, dP at the support);
    (c) the modulus M of both decks, each from its own displacement strain, as independent estimates (_est_panel)."""
    S, C, PL = X['S'], X['C'], X['PL']
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(24, 6.5), constrained_layout=True)
    a.fill_between(PL['z'], PL['phi_lo'], PL['phi_hi'], color='0.6', alpha=0.3, lw=0)
    a.plot(PL['z'], PL['phi'], 'o', color='k', ms=4, label='permeation, steady profile')
    a.plot(PL['zz'], PL['phi_fit'], '-', color=WONG['vermillion'], lw=2.5, label=f"polynomial (degree {ccfg.PERM_POLY_DEG})")
    a.axhline(PL['phi_ref'], color=WONG['blue'], ls='--', lw=1.8, label=f"zero-flux reference  {sig(PL['phi_ref'])}")
    lev = np.flatnonzero(S['kind'] == 'level')
    for n, i in enumerate(lev):
        if PL['phi_bot'] - 0.03 < S['phi'][i] < PL['phi_top'] + 0.03:
            a.axhline(S['phi'][i], color=uni.level_color(n), lw=1.2, alpha=0.8)
            a.annotate(rf"$\varepsilon$ = {S['label'][i]}", (PL['z'][-1], S['phi'][i]), ha='right', va='bottom', fontsize=10, color=uni.level_color(n))
    a.set(xlabel=r'$z$  ($\sigma$)   [support $\leftarrow$ $\rightarrow$ feed]', ylabel=r'$\phi_s$')
    a.set_title(r'(a) steady membrane: $\phi_s(z)$ and the compression levels', fontsize=14)
    a.grid(alpha=0.3)
    smart_legend(a, fontsize=10)
    pp = np.linspace(S['phi'][-1], S['phi'][0], 300)
    lo, hi = C['sig_ci'](pp)
    b.fill_between(pp, lo, hi, color=WONG['blue'], alpha=0.2, lw=0)
    b.plot(pp, C['sig'](pp), '-', color=WONG['blue'], lw=2.2, label='PCHIP through the states (not extrapolated)')
    m = S['kind'] != 'anchor'
    b.errorbar(S['phi'][m], S['sig'][m], xerr=S['phi_h'][m], yerr=S['sig_h'][m], fmt='o', color=WONG['blue'], ms=9, capsize=3,
               label='compression: seated reference and levels')
    if (~m).any():
        b.errorbar(S['phi'][~m], S['sig'][~m], xerr=S['phi_h'][~m], yerr=S['sig_h'][~m], fmt='s', color=WONG['green'], ms=9, capsize=3,
                   label="free-swollen state: the permeation run's zero-flux reference")
    if not PL['frozen']:                                     # a frozen network carries no network stress from the flow
        b.plot([PL['phi_bot']], [PL['dP'] * (X['perm']['P']['z_mem_hi'] - PL['z_lo']) / PL['L_mem']], '*', color=WONG['vermillion'], ms=18, zorder=5,
               label=r"membrane, support end of the fit range: $\Delta P\,(z^F-z)/L$ (uniform $\kappa$)")
        b.plot([PL['phi_top']], [PL['dP'] * (X['perm']['P']['z_mem_hi'] - PL['z_hi']) / PL['L_mem']], '*', color=WONG['vermillion'], mfc='white', ms=18, zorder=5,
               label='membrane, feed end of the fit range')
    top = float(np.nanmax(np.r_[S['sig'][S['phi'] >= PL['phi_bot'] - 0.05], PL['dP']]))
    b.set_ylim(-0.1 * top, 1.6 * top)
    b.set_xlim(max(S['phi'][0], PL['phi_top']) + 0.01, min(PL['phi_bot'] - 0.05, S['phi'][0] - 0.02))
    b.set_ylabel(r"network stress  $\sigma'_{zz}$  (absolute)")
    b.set_title(r"(b) compression: $\sigma'(\phi_s)$, with the membrane's two ends", fontsize=14)
    b.axvspan(PL['phi_bot'], PL['phi_top'], color=WONG['orange'], alpha=0.10, lw=0, label=r'$\phi_s$ range of the membrane')
    b.set_xlabel(rf"solvent volume fraction  $\phi_s$  ({PHI_LABEL[ccfg.PHI_KIND]})")
    b.grid(alpha=0.3)
    smart_legend(b, fontsize=9)
    if X.get('est'):
        _est_panel(c, ccfg, X, 'M', legend_fs=9, legend_y=-0.26)
    c.set_ylabel(r"modulus  $M$")
    c.set_title('(c) modulus $M$: independent estimates, each from its own displacement strain', fontsize=14)
    fig.suptitle(f"States  |  compression {X['comp']['cfg'].RUN_ID}  |  permeation {X['perm']['cfg'].RUN_ID}", fontsize=12, fontweight='bold')
    return _save(fig, ccfg, 'states_phi')


def _seg_points(ax, ccfg, sg, key):
    """The z-segment values with their asymmetric CI; a segment whose slope CI reaches 0 keeps
    its lower bar and is drawn hollow (its upper bound is unbounded)."""
    y, lo, hi = sg[key], sg[key + '_lo'], sg[key + '_hi']
    res = np.isfinite(hi)
    lab = f"permeation, local: {ccfg.PERM_N_SEG} z-segments (line fits)"
    if res.any():
        ax.errorbar(sg['phi'][res], y[res], yerr=[y[res] - lo[res], hi[res] - y[res]], fmt='D', color=WONG['vermillion'], ms=9, capsize=5, lw=2, label=lab)
    if (~res).any():
        ax.errorbar(sg['phi'][~res], y[~res], yerr=[y[~res] - lo[~res], 0 * y[~res]], fmt='D', mfc='none', color=WONG['vermillion'], ms=9, capsize=5, lw=2,
                    label='... slope not resolved: lower bound only')


def _bands(ax, PL, y, col, lab):
    ax.plot([PL['phi_bot'], PL['phi_top']], [y, y], '-', color=col, lw=3, alpha=0.8, solid_capstyle='butt', label=lab)


def _fig_Dc_frozen(ccfg, X):
    """(frozen-network permeation run only; fig_Dc) D_c against phi_s: the UNLOAD levels (free re-swelling profile fit, stars) -- the only
    compression-side D_c here (2026-10-21) -- the permeation steady state (local: q phi_p / (dphi_s/dz), segments + the
    polynomial curve) and the permeation notebook's membrane averages as bars over the membrane's phi_s range."""
    PL, RW = X['PL'], X.get('RW')
    sg = PL['seg']
    fig, ax = plt.subplots(figsize=(11, 7), constrained_layout=True)
    if PL['frozen']:
        # frozen undeformed membrane: no local D_c; the Darcy kappa times each unload level's own M is the D_c the two decks
        # would share if kappa were the same at the two states
        if PL['kappa_darcy'] and RW is not None:
            kd = PL['kappa_darcy']
            for i in range(len(RW['phi'])):
                x = [min(PL['phi_bot'], PL['phi_top'], RW['phi'][i]), max(PL['phi_bot'], PL['phi_top'], RW['phi'][i])]
                ax.fill_between(x, kd[1] * RW['M_sec_lo'][i], kd[2] * RW['M_sec_hi'][i], color='0.35', alpha=0.2, lw=0)
                ax.plot(x, [kd[0] * RW['M_sec'][i]] * 2, '-', color='0.35', lw=3, alpha=0.8, solid_capstyle='butt',
                        label=rf"frozen-network Darcy $\kappa$ ({sig(kd[0])}, at $\phi_s$ {0.5 * (PL['phi_bot'] + PL['phi_top']):.2f}) $\times$ the level's "
                              rf"secant $M$ ({sig(RW['M_sec'][i])}) = {sig(kd[0] * RW['M_sec'][i])}")
    else:
        ax.plot(PL['phi_fit'], PL['Dc_fit'], '-', color=WONG['vermillion'], lw=2.2, alpha=0.8,
                label=rf"permeation, local: $q\,\phi_p/(\mathrm{{d}}\phi_s/\mathrm{{d}}z)$, degree-{ccfg.PERM_POLY_DEG} profile")
        _seg_points(ax, ccfg, sg, 'Dc')
    if np.isfinite(PL['Dc_prof']):
        _bands(ax, PL, PL['Dc_prof'], WONG['green'], f"permeation, transient fit (profile): {sig(PL['Dc_prof'])}")
    if np.isfinite(PL['Dc_trace']):
        _bands(ax, PL, PL['Dc_trace'], WONG['reddishpurple'], f"permeation, transient fit (trace): {sig(PL['Dc_trace'])}")
    if PL['kappa_darcy'] and np.isfinite(PL['M_perm']):
        _bands(ax, PL, PL['kappa_darcy'][0] * PL['M_perm'], '0.35', rf"permeation, Darcy $\kappa \times M$ = {sig(PL['kappa_darcy'][0] * PL['M_perm'])}")
    if RW is not None:
        for i in range(len(RW['phi'])):
            ax.errorbar([RW['phi'][i]], [RW['Dc'][i]], xerr=[RW['phi_h'][i]], fmt='*', color=WONG['blue'], ms=18, capsize=4, zorder=6,
                        label=f"UNLOAD, free re-swelling profile fit: {sig(RW['Dc'][i])}  [{RW['run_id'][i]}, level {RW['lvl'][i]}]")
    else:
        ax.text(0.02, 0.03, 'no compression level with an unload: no compression-side $D_c$ drawn', transform=ax.transAxes, fontsize=11, color='0.4')
    ax.set_ylabel(r'$D_c$  ($\sigma^2/\tau$)')
    ax.set_yscale('linear' if PL['frozen'] else 'log')     # frozen membrane: two or three points within ~10 %
    ax.set_title(r'Cooperative diffusivity $D_c$: unload (free re-swelling) vs frozen-network Darcy $\kappa \times M$' if PL['frozen'] else
                 r'Cooperative diffusivity $D_c(\phi_s)$: unload (free re-swelling) vs steady permeation  --  no hold (load) $D_c$', fontsize=15)
    _phi_axis(ax, ccfg)
    smart_legend(ax, fontsize=10)
    return _save(fig, ccfg, 'Dc_vs_phi')


def _fig_kappa_frozen(ccfg, X):
    """(frozen-network permeation run only; fig_kappa) kappa against phi_s: the UNLOAD levels (free re-swelling D_c over the level's displacement-strain secant M,
    stars) -- the only compression-side kappa here (2026-10-21) -- the permeation local kappa = D_c(phi_s)/M_perm and
    the Darcy membrane average."""
    PL, RW = X['PL'], X.get('RW')
    sg = PL['seg']
    fig, ax = plt.subplots(figsize=(11, 7), constrained_layout=True)
    if not PL['frozen']:
        ax.plot(PL['phi_fit'], PL['kappa_fit'], '-', color=WONG['vermillion'], lw=2.2, alpha=0.8,
                label=rf"permeation, local: $q\,\phi_p/(\mathrm{{d}}\phi_s/\mathrm{{d}}z)\;/\;M_{{\rm perm}}$, degree-{ccfg.PERM_POLY_DEG} profile;  "
                      rf"$M_{{\rm perm}} = \Delta P\,L/(2|u_F|)$ = {sig(PL['M_perm'])}")
        _seg_points(ax, ccfg, sg, 'kappa')
    kd = PL['kappa_darcy']
    if kd:
        ax.fill_between([PL['phi_bot'], PL['phi_top']], kd[1], kd[2], color='0.35', alpha=0.2, lw=0)
        _bands(ax, PL, kd[0], '0.35', rf"permeation, Darcy $QL/(A\,\Delta P)$ = {sig(kd[0])} "
               + ('(network frozen undeformed: zero-strain value)' if PL['frozen'] else '(membrane average)'))
        if PL['frozen']:
            ax.plot([0.5 * (PL['phi_bot'] + PL['phi_top'])], [kd[0]], 's', color='0.25', ms=10, zorder=5)
    if RW is not None:
        for i in range(len(RW['phi'])):
            ax.errorbar([RW['phi'][i]], [RW['kappa'][i]], yerr=[[RW['kappa'][i] - RW['kappa_lo'][i]], [RW['kappa_hi'][i] - RW['kappa'][i]]], fmt='*',
                        color=WONG['blue'], ms=18, capsize=4, zorder=6,
                        label=rf"UNLOAD $D_c$ / the level's secant $M$ = {sig(RW['kappa'][i])}  [{RW['run_id'][i]}, level {RW['lvl'][i]}]")
    else:
        ax.text(0.02, 0.03, 'no compression level with an unload: no compression-side $\kappa$ drawn', transform=ax.transAxes, fontsize=11, color='0.4')
    ax.set_ylabel(r'$\kappa$  ($\sigma^5/(\epsilon\,\tau)$)')
    ax.set_yscale('linear' if PL['frozen'] else 'log')     # frozen membrane: two or three points within ~10 %
    ax.set_title(r'Hydraulic permeability $\kappa(\phi_s)$: unload $D_c/M$ vs the frozen-network Darcy $\kappa$' if PL['frozen'] else
                 r'Hydraulic permeability $\kappa(\phi_s)$: unload (free re-swelling) vs steady permeation  --  no hold (load) $D_c$', fontsize=15)
    _phi_axis(ax, ccfg)
    smart_legend(ax, fontsize=10)
    return _save(fig, ccfg, 'kappa_vs_phi')


def _fig_est(ccfg, X, q, title, ylabel, stem):
    fig, ax = plt.subplots(figsize=(11, 8.6), constrained_layout=True)
    _est_panel(ax, ccfg, X, q)
    if q == 'Dc' and ccfg.SHOW_SEGMENTS:
        _seg_points(ax, ccfg, X['PL']['seg'], 'Dc')
        ax.legend(loc='upper left', bbox_to_anchor=(0.0, -0.19), fontsize=10, frameon=False, ncol=1, borderaxespad=0.0)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=15)
    return _save(fig, ccfg, stem)


def fig_Dc(ccfg, X):
    """D_c against phi_s, independent estimates only (estimates / _est_panel, 2026-12-07): the UNLOAD levels' re-swelling
    profile fit (the only compression-side D_c, 2026-10-21) and the permeation run's three -- the transient profile fit,
    the steady phi_s drop with the flux, and kappa_dP x M -- each with its interval, with the verdicts of closure_pairs.
    The z-segment local values are drawn only with ccfg.SHOW_SEGMENTS; the polynomial D_c(phi_s) curve is gone (its trend
    was the derivative of a quadratic fitted to ~30 noisy bins).  A frozen-network run keeps the earlier figure."""
    if X['PL']['frozen']:
        return _fig_Dc_frozen(ccfg, X)
    return _fig_est(ccfg, X, 'Dc', r'Cooperative diffusivity $D_c$: independent estimates of the two decks', r'$D_c$  ($\sigma^2/\tau$)', 'Dc_vs_phi')


def fig_kappa(ccfg, X):
    """kappa against phi_s, independent estimates only: the UNLOAD levels' D_c over the same level's hold M, and the
    permeation run's Darcy kappa of the drive, of the velocity-controlled stage, and its transient D_c over its M.  The
    frozen-network kappa is drawn hollow (another state, not judged).  No local kappa = (flux-and-phi_s D_c)/M_perm: it
    divided a quantity of one measurement by a modulus of another and was compared with the Darcy kappa built from the
    same flux.  A frozen-network run keeps the earlier figure."""
    if X['PL']['frozen']:
        return _fig_kappa_frozen(ccfg, X)
    return _fig_est(ccfg, X, 'kappa', r'Hydraulic permeability $\kappa$: independent estimates of the two decks', r'$\kappa$  ($\sigma^5/(\epsilon\,\tau)$)', 'kappa_vs_phi')


def fig_closure(ccfg, X):
    """The two closures that need both decks (closure_pairs rows 'dsig' and 'q'):
    (a) the network stress the compression curve assigns to the measured phi_s(z) (absolute, only where phi_s is inside
        the compression states -- no extrapolation) against dP (z^F - z)/L, the network stress a uniform kappa gives;
    (b) the measured flux against the one the unload D_c predicts for this profile, each with its interval."""
    S, C, PL = X['S'], X['C'], X['PL']
    P = X['perm']['P']
    if PL['frozen']:
        print('closure figure skipped: the permeation network is frozen undeformed (no phi_s gradient to close on)')
        return None
    rows = {r['q']: r for r in X.get('pairs') or []}
    fig, (a, b) = plt.subplots(1, 2, figsize=(17, 6.5), constrained_layout=True, gridspec_kw=dict(width_ratios=[2, 1]))
    lo, hi = C['sig_ci'](PL['phi'])
    a.fill_between(PL['z'], lo, hi, color=WONG['blue'], alpha=0.2, lw=0)
    # NOT a measurement of the membrane's network stress (2026-10-15): the pore pressure under flow is not measured, so
    # sigma'(z) here is the value the compression EQUILIBRIUM curve assigns to the measured phi_s(z), and the dashed line is
    # what a uniform kappa would give.
    a.plot(PL['z'], C['sig'](PL['phi']), 'o', color=WONG['blue'], ms=4, label=r"compression $\sigma'(\phi_s)$ read at the measured $\phi_s(z)$, bin by bin")
    a.plot(PL['zz'], PL['sig_z'], '-', color=WONG['blue'], lw=2.2, label='the same on the fitted profile')
    zl = np.array([P['z_mem_lo'], P['z_mem_hi']])
    a.plot(zl, [PL['dP'], 0.0], 'k--', lw=1.8, label=rf"uniform $\kappa$: $\Delta P\,(z^F-z)/L$, $\Delta P$ = {sig(PL['dP'])}")
    if np.isfinite(PL['z_cov'][0]):
        a.axvspan(*PL['z_cov'], color='0.6', alpha=0.10, lw=0, label=r"range where $\phi_s$ is inside the compression states (compared)")
    a.set(xlabel=r'$z$  ($\sigma$)   [support $\leftarrow$ $\rightarrow$ feed]', ylabel=r"network stress  $\sigma'_{zz}$  (absolute)")
    r = rows.get('dsig')
    a.set_title(r"(a) network stress drop: compression curve at the measured $\phi_s$ vs $\Delta P$ share"
                + (f":  {sig(r['a']['v'])} vs {sig(r['b']['v'])}, {r['status']}" if r else ''), fontsize=13)
    a.grid(alpha=0.3)
    smart_legend(a, fontsize=10)
    b.bar([0], [PL['q']], yerr=[PL['q_h']], color=WONG['vermillion'], capsize=8, width=0.6)
    if np.isfinite(X['q_pred']):
        ql, qh = X['q_pred_ci']
        b.bar([1], [X['q_pred']], yerr=[[X['q_pred'] - ql], [qh - X['q_pred']]], color=WONG['blue'], capsize=8, width=0.6)
        r = rows.get('q')
        b.set_title(f"(b) flux: predicted / measured = {X['q_pred'] / PL['q']:.2f}" + (f", {r['status']}" if r else ''), fontsize=14)
    else:
        b.text(1, 0.5 * PL['q'], 'no unload level:\nno prediction', ha='center', fontsize=11, color='0.4')
        b.set_title('(b) flux: no compression-side $D_c$ (no unload level)', fontsize=14)
    b.set_xticks([0, 1])
    b.set_xticklabels(['measured\n$Q/A$', f"unload $D_c$ ({X['n_unload']} level{'s' if X['n_unload'] != 1 else ''})\n" + r'$\frac{1}{L}\int D_c\,\mathrm{d}\phi_s/\phi_p$'], fontsize=12)
    b.set_ylabel(r'flux  $q$  ($\sigma/\tau$)')
    b.grid(axis='y', alpha=0.3)
    return _save(fig, ccfg, 'closure')
