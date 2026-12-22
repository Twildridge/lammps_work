"""Drive lib/uniaxial.py and lib/isotropic.py on the synthetic flow_data_local tree exactly as the
two-piston and the bulk-modulus notebooks do (SYNC off).
Usage: python lib_headless_test.py <fixture_root>

Strain frames (2026-12-21): the compression and bulk-modulus parts run with STRAIN_FRAME 'eulerian' AND
'lagrangian' on the same files.  The fixture stresses are linear in the strain of one frame
(<fixture_root>/fixture_frame.txt, make_fixtures.FRAME), so the library must return the built modulus in
that frame, modulus x J^(+-1) in the other, and secant(eulerian) = secant(lagrangian) x J at every level."""
import sys, importlib, os
os.environ['LAMMPS_NO_PERM_RECORD'] = '1'   # save_M_record: no compression record in the repository from fixtures
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.show = lambda *a, **k: None
import io, contextlib
root = Path(sys.argv[1])
FIX = (root / 'fixture_frame.txt').read_text().strip() if (root / 'fixture_frame.txt').exists() else 'lagrangian'
FRAMES = ('hencky', 'eulerian', 'lagrangian')


def fstrain(e, frame):
    """the reference-size strain 1 - V/V0 (a level tag) as the compression-positive strain of `frame`"""
    return e / (1.0 - e) if frame == 'eulerian' else -np.log1p(-e) if frame == 'hencky' else e


def quiet(f, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*a, **k)


sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'lib'))
import uniaxial as uni
uni.setup_style()
base = str(root / 'flow_data_local')

print('\n################ compression single / sweep (two-piston fixture) ################')
cfg = uni.Config(DATANAME='fixture_slab', INTERACTION='1.0_1.0', RUN_ID='fixture_comp', COMP_LEVELS=['0.05', '0.10'],
                 mode='compression', base_dir=base, VOR_ENABLE=False)
R = uni.load_reference(cfg)
LEVELS = [L for L in (uni.load_level(cfg, R, l) for l in cfg.COMP_LEVELS) if L is not None]
assert len(LEVELS) == 2, 'levels not loaded'
uni.add_volume_fractions(cfg, R, LEVELS)
uni.print_summary(cfg, LEVELS)
L = LEVELS[1]
for f in (uni.fig_strain, uni.fig_volfrac, uni.fig_total_stress, uni.fig_partial_stress, uni.fig_network_stress,
          uni.fig_piston, uni.fig_M, uni.fig_ratio, uni.fig_G, uni.fig_Dc_reswelling, uni.fig_Dc_reswelling_time, uni.fig_kappa, uni.fig_wet_pistons, uni.fig_solvent_rate, uni.fig_strain_solvent,
          uni.fig_thermo_pressure, uni.fig_osmotic_pressure):
    f(cfg, R, L) if f is not uni.fig_strain else f(cfg, R, [L])
    plt.close('all')
uni.fig_strain_solvent(cfg, R, L, layout='twin')        # one panel, strain left / solvent rate right
plt.close('all')
for f in (uni.fig_volfrac_sweep, uni.fig_total_stress_sweep, uni.fig_partial_stress_sweep, uni.fig_network_stress_sweep,
          uni.fig_piston_sweep, uni.fig_M_sweep, uni.fig_stress_strain_sweep, uni.fig_ratio_sweep, uni.fig_G_sweep,
          uni.fig_Dc_sweep, uni.fig_kappa_sweep, uni.fig_wet_pistons_sweep, uni.fig_thermo_pressure_sweep, uni.fig_osmotic_pressure_sweep):
    f(cfg, R, LEVELS)
    plt.close('all')
uni.fig_strain(cfg, R, LEVELS, stem='sweep_strain_diagnostic')
assert L['wet'] is not None and 'P_feed_meas' in L['wet']['plat']

print('\n################ strain frames: unit checks + the compression fixture in both frames ################')
assert cfg.STRAIN_FRAME == 'hencky', 'the default frame must be hencky'
# (1) uni._fit_disp_line: a uniform compression J, binned by the reference and by the current position
Jt = 0.85
Zr = np.arange(0.5, 60.0, 1.0)                              # reference positions: u = (J - 1)(Z - Z0)
zc_ = np.arange(0.5, 50.0, 1.0)                             # current positions:   u = (1 - 1/J)(z - Z0)
nat = np.full(len(Zr), 1.0e4)                              # well above cfg.Ncount_min
noise = np.random.default_rng(3).normal(0, 0.01, (6, len(Zr)))
uL, uE = (Jt - 1.0) * (Zr - 5.0), (1.0 - 1.0 / Jt) * (zc_ - 5.0)
halves = {}
for frame, want in (('eulerian', 1.0 / Jt - 1.0), ('lagrangian', 1.0 - Jt), ('hencky', -np.log(Jt))):
    cfg.STRAIN_FRAME = frame
    a = uni._fit_disp_line(cfg, Zr, uL, nat, 'lagrangian', uL + noise)
    b = uni._fit_disp_line(cfg, zc_, uE, nat[:len(zc_)], 'eulerian', uE + noise[:, :len(zc_)])
    assert abs(a['eps'] - want) < 1e-9 and abs(b['eps'] - want) < 1e-9, (frame, a['eps'], b['eps'], want)
    assert a['frame'] == b['frame'] == frame and a['eps_lo'] < a['eps'] < a['eps_hi']
    assert abs(uni.strain_J(frame, a['eps']) - Jt) < 1e-9 and abs(uni.to_lagrangian(frame, a['eps']) - (1.0 - Jt)) < 1e-9
    halves[frame] = (a['eps_half_frames'], b['eps_half_frames'])
# the half-widths go through the same conversion: d(1/J - 1) = d(1 - J) / J^2
assert abs(halves['eulerian'][0] / halves['lagrangian'][0] * Jt ** 2 - 1.0) < 0.02, halves
assert abs(halves['eulerian'][1] / halves['lagrangian'][1] * Jt ** 2 - 1.0) < 0.02, halves
# d(-ln J) = d(1 - J) / J
assert abs(halves['hencky'][0] / halves['lagrangian'][0] * Jt - 1.0) < 0.02 and abs(halves['hencky'][1] / halves['lagrangian'][1] * Jt - 1.0) < 0.02, halves
cfg.STRAIN_FRAME = 'eulerian'
assert abs(uni.to_frame(cfg, 0.2) - 0.25) < 1e-12 and uni.record_frame({}) == 'lagrangian'
cfg.STRAIN_FRAME = 'hencky'
assert abs(uni.to_frame(cfg, 0.2) + np.log(0.8)) < 1e-12 and abs(uni.to_lagrangian('hencky', -np.log(0.8)) - 0.2) < 1e-12
try:
    uni.Config(DATANAME='fixture_slab', INTERACTION='1.0_1.0', RUN_ID='fixture_comp', COMP_LEVELS=['0.05'], mode='compression', base_dir=base, STRAIN_FRAME='total')
    raise SystemExit('an unknown STRAIN_FRAME was accepted')
except AssertionError:
    pass
# (2) the same files in both frames, for each strain option: every secant obeys eulerian = lagrangian x J
RES = {}
for frame in FRAMES:
    for ms in ('disp', 'rg', 'applied'):
        c = uni.Config(DATANAME='fixture_slab', INTERACTION='1.0_1.0', RUN_ID='fixture_comp', COMP_LEVELS=['0.05', '0.10'],
                       mode='compression', base_dir=base, VOR_ENABLE=False, STRAIN_FRAME=frame, M_STRAIN=ms)
        Rf = quiet(uni.load_reference, c)
        RES[frame, ms] = (c, Rf, [quiet(uni.load_level, c, Rf, l) for l in c.COMP_LEVELS])
for ms in ('disp', 'rg', 'applied'):
    for Le, Ll in zip(RES['eulerian', ms][2], RES['lagrangian', ms][2]):
        assert Le['strain_frame'] == 'eulerian' and Ll['strain_frame'] == 'lagrangian' and Le['eps'] == Ll['eps'] == float(Le['lvl'])
        assert Le['eps_M_src'] == Ll['eps_M_src']
        J = 1.0 - Ll['eps_M']
        assert abs(Le['eps_M'] - Ll['eps_M'] / J) < 1e-6, (ms, Le['eps_M'], Ll['eps_M'])
        assert abs(Le['dsig_net'] - Ll['dsig_net']) < 1e-12, 'the stress increment must not depend on the frame'
        pairs = [(Le[k], Ll[k]) for k in ('M_net', 'M_net_abs', 'M_pist', 'M_sys')] + [(Le['K_uni']['K'], Ll['K_uni']['K'])]
        pairs += [(Le['G'][cmp_]['G'], Ll['G'][cmp_]['G']) for cmp_ in Le['G']]
        for ve, vl in pairs:
            assert abs(ve - vl * J) < 1e-5 * max(abs(vl), 1e-3), (ms, Le['lvl'], ve, vl * J)
        Lh = RES['hencky', ms][2][RES['lagrangian', ms][2].index(Ll)]      # secant(hencky) = secant(lagrangian) x (1 - J)/(-ln J)
        assert Lh['strain_frame'] == 'hencky' and abs(Lh['eps_M'] + np.log(J)) < 1e-6 and Ll['eps_M'] < Lh['eps_M'] < Le['eps_M']
        fH = (1.0 - J) / (-np.log(J))
        for vh, vl in [(Lh[k], Ll[k]) for k in ('M_net', 'M_pist', 'M_sys')] + [(Lh['K_uni']['K'], Ll['K_uni']['K'])] + [(Lh['G'][c_]['G'], Ll['G'][c_]['G']) for c_ in Lh['G']]:
            assert abs(vh - vl * fH) < 1e-5 * max(abs(vl), 1e-3), (ms, Lh['lvl'], vh, vl * fH)
        assert abs(Lh['dsig_net'] - Ll['dsig_net']) < 1e-12
        if ms == 'applied':
            assert abs(Le['eps_M'] - fstrain(float(Le['lvl']), 'eulerian')) < 1e-12 and abs(Ll['eps_M'] - float(Ll['lvl'])) < 1e-12
        if Le.get('Dc_primary') is not None:                 # the D_c fit is not a function of the frame
            assert abs(Le['Dc_primary']['Dc'] - Ll['Dc_primary']['Dc']) < 1e-12
# the fixture is built from M_TRUE in its own frame: the piston M of the 'applied' strain returns it there
from make_fixtures import M_TRUE
for frame in FRAMES:
    for Lx in RES[frame, 'applied'][2]:
        want = M_TRUE * fstrain(float(Lx['lvl']), FIX) / fstrain(float(Lx['lvl']), frame)
        assert abs(Lx['dP_pist'] / Lx['eps_M'] - want) < 0.25 * want, (frame, Lx['lvl'], Lx['dP_pist'] / Lx['eps_M'], want)
# (3) records carry the frame, and a record of the other frame is refused
rdir = root / 'records_test'
recs = {}
for frame in FRAMES:
    c, Rf, Ls = RES[frame, 'disp']
    recs[frame] = quiet(uni.save_M_record, c, Rf, Ls, path=rdir / f'M_{frame}.json')
    assert recs[frame]['STRAIN_FRAME'] == frame and __import__('json').loads((rdir / f'M_{frame}.json').read_text())['STRAIN_FRAME'] == frame
xs = np.linspace(0.0, 1.5 * max(r['dsig_net'] for r in recs['eulerian']['levels']), 40)
for key in ('dsig_net', 'dP_pist'):                          # the material-frame curve of the permeation check: frame-free
    assert np.allclose(uni._record_curve(recs['eulerian'], key)(xs), uni._record_curve(recs['lagrangian'], key)(xs), rtol=1e-6, atol=1e-9), key
cE = RES['eulerian', 'disp'][0]
cE.M_RECORD = str(rdir / 'M_lagrangian.json')
assert not quiet(uni.check_record_frame, cE, uni.load_M_record(cE)), 'a lagrangian record was accepted by an eulerian Config'
legacy = dict(recs['lagrangian']); legacy.pop('STRAIN_FRAME')
assert uni.record_frame(legacy) == 'lagrangian' and not quiet(uni.check_record_frame, cE, legacy), 'a record without a frame is lagrangian'
cE.M_RECORD = str(rdir / 'M_eulerian.json')
assert quiet(uni.check_record_frame, cE, uni.load_M_record(cE))
# (3b) pooled zero-strain fit (M_POOL): another run's levels join the line through the secants; other gels and frames are refused
import json as _json
from types import SimpleNamespace as _NS
pdir = root / 'pool_test'
_row = lambda e, m0=0.17, c=0.25: dict(eps=e, dsig_net=(m0 + c * e) * e, dsig_net_half=0.002, dP_pist=(m0 + c * e) * e, dP_pist_half=0.001)
_own = [_row(e) for e in (0.08, 0.13, 0.19, 0.31, 0.46)]
for rid, dn, fr, es in (('other', 'gelA', 'hencky', (0.055, 0.105, 0.16, 0.22, 0.28)), ('wrong_gel', 'gelB', 'hencky', (0.05, 0.1, 0.2)),
                        ('wrong_frame', 'gelA', 'eulerian', (0.05, 0.1, 0.2))):
    (pdir / rid).mkdir(parents=True, exist_ok=True)
    (pdir / rid / 'M_record.json').write_text(_json.dumps(dict(run_id=rid, dataname=dn, STRAIN_FRAME=fr, M_STRAIN='disp', M_SUBTRACT_REF=True,
                                                               Dc_unload=0.12, Dc_level='0.10', levels=[_row(e) for e in es])))
cP = _NS(RUN_ID='me', DATANAME='gelA', DATA_DIR=pdir / 'me', STRAIN_FRAME='hencky', M_STRAIN='disp', M_SUBTRACT_REF=True, ZERO_FIT_NPTS=3,
         ci_level=0.95, M_POOL=(), M_POOL_EPS_MAX=0.30)
F0 = uni.M_zero_fit(cP, _own)
assert 'pool' not in F0 and F0['n'] == 3 and abs(F0['m0'] - 0.17) < 1e-9
cP.M_POOL = ('other', 'wrong_gel', 'wrong_frame', 'absent', str(pdir / 'other' / 'M_record.json'))
msgs = []
F1 = uni.M_zero_fit(cP, _own, say=msgs.append)
assert len(msgs) == 3 and all('NOT pooled' in m for m in msgs), msgs
assert F1['pool']['runs'] == {'other': 10} and F1['pool']['n_own'] == 3 and F1['n'] == 13 and abs(F1['m0'] - 0.17) < 1e-9   # 'other' named twice: by id and by path
cP.M_POOL = ('other',)
F2 = uni.M_zero_fit(cP, _own)
assert F2['n'] == 8 and F2['half'] < 0.6 * F0['half'] and F2['pool']['alone']['m0'] == F0['m0'] and len(F2['pool']['others']) == 5
assert '8 POOLED levels (3 of this run + 5 of other)' in uni.zero_fit_text(F2) and 'this run alone' in uni.zero_fit_text(F2)
cP.M_POOL_EPS_MAX = 0.01
assert 'pool' not in uni.M_zero_fit(cP, _own)                # nothing below the cap: this run alone
import compare as cmp_mod
assert cmp_mod.check_frames(dict(kind='compression', cfg=RES['eulerian', 'disp'][0]), dict(kind='compression', cfg=RES['eulerian', 'rg'][0])) == 'eulerian'
try:
    cmp_mod.check_frames(dict(kind='compression', cfg=RES['eulerian', 'disp'][0]), dict(kind='compression', cfg=RES['lagrangian', 'disp'][0]))
    raise SystemExit('decks of two frames were combined')
except ValueError:
    pass
for frame in FRAMES:                                         # every strain figure runs in both frames
    c, Rf, Ls = RES[frame, 'disp']
    for f in (uni.fig_strain, uni.fig_M_sweep, uni.fig_stress_strain_sweep, uni.fig_G_sweep, uni.fig_disp_profile_sweep):
        quiet(f, c, Rf, Ls)
        plt.close('all')
    for f in (uni.fig_M, uni.fig_G, uni.fig_disp_profile):
        quiet(f, c, Rf, Ls[1])
        plt.close('all')
    quiet(uni.fig_strain, c, Rf, [Ls[1]])
    quiet(uni.print_summary, c, Ls)
    plt.close('all')
# (4) zero-strain limit (uni.zero_strain_fit): stress = m0 e + c e^2 in one frame returns m0 exactly in that frame and
#     close to it in the other; the interval contains both; fewer than 3 levels -> no fit
ez = np.array([0.08, 0.14, 0.21, 0.37]); m0_true, c_true = 0.17, 0.15
dz = m0_true * ez + c_true * ez ** 2
Fz = uni.zero_strain_fit(ez, dz, 0.02 * dz, 'eulerian', n_fit=3)
assert abs(Fz['m0'] - m0_true) < 1e-9 and abs(Fz['c'] - c_true) < 1e-8 and Fz['lo'] < m0_true < Fz['hi'] and Fz['chi2r'] < 1e-9
assert set(Fz['choices']) == {'lagrangian frame', 'hencky frame', '4 levels'} and abs(Fz['choices']['4 levels'] - m0_true) < 1e-9
assert abs(Fz['choices']['lagrangian frame'] - m0_true) < 0.02 and Fz['lo'] <= Fz['choices']['lagrangian frame'] <= Fz['hi']
Fl = uni.zero_strain_fit(ez / (1 + ez), dz, 0.02 * dz, 'lagrangian', n_fit=3)
assert abs(Fl['m0'] - Fz['choices']['lagrangian frame']) < 1e-12 and abs(Fl['choices']['eulerian frame'] - m0_true) < 1e-9
assert uni.zero_strain_fit(ez[:2], dz[:2], 0.02 * dz[:2], 'eulerian') is None
Fh = uni.zero_strain_fit(np.log1p(ez), dz, 0.02 * dz, 'hencky', n_fit=3)
assert abs(Fh['m0'] - Fz['choices']['hencky frame']) < 1e-12 and Fz['choices']['lagrangian frame'] < Fh['m0'] < m0_true + 1e-9
assert uni.M_zero_fit(RES['eulerian', 'disp'][0], RES['eulerian', 'disp'][2]) is None, 'two levels cannot give a zero-strain limit'
assert 'M_zero_net' not in recs['eulerian']
print('strain frames: OK (fixture stresses linear in the', FIX, 'strain)')

print('\n################ permeation (two-piston fixture) ################')
cfgp = uni.Config(DATANAME='fixture_slab', INTERACTION='1.0_1.0', RUN_ID='fixture_perm', mode='permeation', base_dir=base,
                  P_CAL_MODE='pore')          # the fixture traj has 80 mobile atoms: the Voronoi pass is cheap here
Rp = uni.load_reference(cfgp)
P = uni.load_permeation(cfgp, Rp)
uni.add_perm_volume_fractions(cfgp, Rp, P)
uni.add_perm_psd(cfgp, Rp, P)                # geometric porosity + PSD on the same (tiny) frames
uni.add_perm_displacement(cfgp, Rp, P)
uni.add_perm_vctrl(cfgp, Rp, P)              # deck Phase 2v: feed piston at a prescribed velocity, live network
uni.add_perm_frozen(cfgp, Rp, P)             # deck Phase 2d: the frozen network at the same velocity
uni.add_perm_chempot(cfgp, Rp, P)            # solvent chemical potential tables (deck 2026-12-09): flat reference, drive drop 0.21 kT
M_ = P['mu']
assert M_ is not None and set(M_['stages']) == {'ref', 'drive'}, 'mu_profile fixtures not loaded'
assert abs(M_['stages']['ref']['drop']) < 0.01 and abs(M_['stages']['drive']['drop'] - 0.21) < 0.01, 'chemical potential drop off'
assert abs(M_['stages']['drive']['p_perm_res'] - 1.5) < 0.01, 'pore pressure does not return the permeate pressure'
uni.fig_perm_chempot(cfgp, Rp, P); uni.fig_perm_pore_pressure(cfgp, Rp, P)
plt.close('all')
uni.print_perm_summary(cfgp, Rp, P)
X = uni.perm_reconcile(cfgp, Rp, P)
for frame in FRAMES:                         # the permeation check against a compression record: same frame only
    cfgp.M_RECORD = str(rdir / f'M_{frame}.json')
    Cx = quiet(uni.perm_vs_compression, cfgp, Rp, P)
    if Cx is not None:
        assert ('OTHER STRAIN FRAME' in Cx['verdict']) == (frame != cfgp.STRAIN_FRAME), (frame, Cx['verdict'])
cfgp.M_RECORD = None
# the fixture's stages: one prescribed flux, dP 0.10 live and 0.12 frozen
Sv, Sf = P['vctrl'], P['frozen']
assert Sv is not None and Sv['mode'] == 'velocity' and Sv['primary'] == 'v_measured', 'velocity-controlled stage not read'
assert Sf is not None and Sf['mode'] == 'velocity' and Sf['ratio_ref'].startswith('velocity')
assert abs(Sv['dP_meas'] - 0.10) < 0.03 and abs(Sf['dP_meas'] - 0.12) < 0.03, (Sv['dP_meas'], Sf['dP_meas'])   # 12 samples of 0.019 noise each
assert abs(Sv['Q_ratio'] - 1.0) < 0.05, f"N-slope flux / prescribed flux = {Sv['Q_ratio']}"
assert abs(Sf['ratio']['v_measured']['r'] - Sv['dP_meas'] / Sf['dP_meas']) < 1e-3, Sf['ratio']   # same flux, so the kappa ratio is the inverse dP ratio (L differs by noise only)
assert abs(Sv['k']['v_measured']['k'] - Sv['q_set'] * Sv['L'] / Sv['dP_meas']) < 1e-9
assert {'v', 'f', 'dP'} <= set(X['kappa']) and 'kappa_f over kappa_v' in X['closure'], X
for f in (uni.fig_perm_stages, uni.fig_perm_reconcile, uni.fig_perm_frozen):
    assert f(cfgp, Rp, P) is not None, f.__name__
    plt.close('all')
# a run without the stage files (every run before 2026-11-16) still loads and reconciles on the constant-dP kappa
cfg0 = uni.Config(DATANAME='fixture_slab', INTERACTION='1.0_1.0', RUN_ID='fixture_perm', mode='permeation', base_dir=base,
                  VOR_ENABLE=False, PSD_ENABLE=False, PERM_VCTRL=False, PERM_FROZEN=False)
P0 = uni.load_permeation(cfg0, Rp, verbose=False)
uni.add_perm_displacement(cfg0, Rp, P0, verbose=False)
uni.add_perm_vctrl(cfg0, Rp, P0, verbose=False); uni.add_perm_frozen(cfg0, Rp, P0, verbose=False)
assert P0['vctrl'] is None and P0['frozen'] is None
X0 = uni.perm_reconcile(cfg0, Rp, P0, verbose=False)
assert 'v' not in X0['kappa'] and 'dP' in X0['kappa']
uni.fig_perm_stages(cfg0, Rp, P0); uni.fig_perm_reconcile(cfg0, Rp, P0)
plt.close('all')
# PERM_FROZEN_END (2026-11-24): the frozen stage read up to a step only (a feed piston that ran into the frozen gel)
cfgE = uni.Config(DATANAME='fixture_slab', INTERACTION='1.0_1.0', RUN_ID='fixture_perm', mode='permeation', base_dir=base,
                  VOR_ENABLE=False, PSD_ENABLE=False, PERM_FROZEN_END=int(Sf['step'][-3]))
PE = uni.load_permeation(cfgE, Rp, verbose=False)
uni.add_perm_displacement(cfgE, Rp, PE, verbose=False)
uni.add_perm_vctrl(cfgE, Rp, PE, verbose=False); uni.add_perm_frozen(cfgE, Rp, PE, verbose=False)
SE = PE['frozen']
assert SE is not None and SE['n_cut'] == 2 and SE['step'][-1] == Sf['step'][-3] and SE['step_last_file'] == Sf['step'][-1], (SE and SE['n_cut'])
assert SE['count'][-1, 0] <= cfgE.PERM_FROZEN_END and Sf['n_cut'] == 0
for f in (uni.fig_perm_pistons, uni.fig_total_stress, uni.fig_partial_stress, uni.fig_network_stress, uni.fig_perm_density,
          uni.fig_perm_volfrac, uni.fig_perm_volfrac_evolution, uni.fig_perm_psd, uni.fig_perm_flux, uni.fig_perm_permeability,
          uni.fig_thermo_pressure, uni.fig_osmotic_pressure):
    f(cfgp, Rp, P)
    plt.close('all')
assert P['flux'] is not None and any(k.endswith('applied') for k in P['flux']['k'])
assert 'v_applied' not in P['flux']['k'], 'legacy block-mean permeability must not be reported'
assert P['phi_mf'] is not None and P['phi_vor'] is not None
assert P['psd'] is not None and Rp['psd'] is not None, 'PSD not computed on the fixture frames'
por = P['psd']['por'][0]
assert np.nanmax(por) <= 1.0 + 1e-9 and np.nanmin(por) >= 0.0
assert np.isfinite(por[P['interior']]).all(), 'porosity missing inside the membrane'
assert np.all(np.isnan(por[Rp['z'] < P['z_mem_lo'] - 3 * cfgp.binWidth])), 'grid must not cover the far reservoir'
dm = P['psd']['d_mean'][0]
assert np.nanmin(dm[P['interior']]) >= 2 * cfgp.PSD_R_PROBE - 1e-9, 'pore diameter below the probe diameter'
Dc, m, lo, hi = P['psd']['regions']['interior']
assert abs(np.nansum(m) * cfgp.PSD_DBIN - 1.0) < 1e-6, 'PSD not normalized'
if Rp.get('CALIB') is not None:
    assert P['phi_cal'] is not None and P['P_cal'] is not None
    # the pore-pressure ramp: feed baseline above the membrane, permeate baseline below it
    Pl = P['P_cal'][0]
    assert Pl[P['z'] > P['z_mem_hi']].max() >= Pl[P['z'] < P['z_mem_lo']].min() - 1e-9
    # the other two modes must run too (cached tessellation -> instant)
    for mode in ('thermo', 'const'):
        cfgp.P_CAL_MODE = mode
        P2 = uni.load_permeation(cfgp, Rp, verbose=False)
        uni.add_perm_volume_fractions(cfgp, Rp, P2)
        assert P2['phi_cal'] is not None, mode
        plt.close('all')

print('\n################ bulk modulus single / sweep (six-plate fixture) ################')
import isotropic as iso
sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_fixtures import K_TRUE, B_PI_REF, B_P_REF, B_DC, B_DT, B_DM
BULK = {}
for frame in FRAMES:
    print(f'\n---- STRAIN_FRAME = {frame!r} ----')
    cfgb = iso.Config(DATANAME='fixture_cube', INTERACTION='1.0_1.0', RUN_ID='fixture_bulk', COMP_LEVELS=['0.05', '0.10'],
                       base_dir=base, M_REF=0.30, G_REF=0.04, dt_lj=B_DT, VOR_ENABLE=False, STRAIN_FRAME=frame)
    Rb = iso.load_reference(cfgb)
    LB = [L for L in (iso.load_level(cfgb, Rb, l) for l in cfgb.COMP_LEVELS) if L is not None]
    assert len(LB) == 2, 'bulk levels not loaded'
    assert set(Rb['ax']) == {'x', 'y', 'z'}, 'a profile axis is missing'
    iso.add_volume_fractions(cfgb, Rb, LB)        # VOR_ENABLE False -> prints the skip note only
    iso.print_summary(cfgb, LB)
    assert abs(Rb['Pi_ref'] - B_PI_REF) < 0.003 and abs(Rb['P_ref'] - B_P_REF) < 0.003, 'zero-strain readings not recovered'
    for L in LB:
        e_f = fstrain(float(L['lvl']), frame)                       # the level's strain in this frame (the tag is 1 - V/V0)
        Kx = K_TRUE * fstrain(float(L['lvl']), FIX) / e_f           # the secant the fixture gives in this frame
        assert L['strain_frame'] == frame and L['eps_nominal'] == float(L['lvl'])
        assert abs(L['strain']['plate'] - e_f) < 1e-3 * e_f + 1e-6, 'plate strain not recovered'
        assert abs(L['strain']['plate'] - L['strain']['plate_geo']) < 1e-4, "deck and geometric plate strains disagree"
        assert L['eps_src'] == 'disp' and 'disp' in L['strain'], 'displacement-profile strain (disp_*_polymer_cum) not used'
        assert abs(L['strain']['disp'] - e_f) < 2e-3, f"disp-profile volume strain {L['strain']['disp']:.4f} vs built {e_f:.4f}"
        for a in 'xyz':
            assert L['disp_fit'][a]['R2'] > 0.99, f'cumulative displacement profile along {a} not linear'
        for key in ('K_net', 'K_pl'):
            assert abs(L[key] - Kx) < 0.06 * Kx, f"{key} = {L[key]:.4f} at level {L['lvl']} ({frame}), built from {Kx:.4f}"
            assert L[key + '_lo'] <= L[key] <= L[key + '_hi']
        for a in cfgb.AXES:
            assert abs(L['ax'][a]['K'] - Kx) < 0.10 * Kx, f"K along {a} = {L['ax'][a]['K']:.4f}"
        assert L['dev_rel'] < 0.2, 'isotropic synthetic stress reads as anisotropic'
        assert L['wet'] is not None and abs(L['wet']['plat']['P_feed_meas'] - 1.5) < 0.02
        assert 'Dc' not in L and 'Dc_axis' not in L, 'the compression hold must not produce a D_c any more (2026-10-28)'
        assert L['U'] is not None and L['Dm'] is not None, 'the unload (_u files) was not loaded / fitted'
        F = L['Dm']
        assert F.get('prof_joint') is not None and not F['prof_joint']['at_bound'], 'profile D_m missing / at a bound'
        assert abs(F['Dm'] - B_DM) < 0.2 * B_DM, f"D_m (joint displacement-profile fit) = {F['Dm']:.4f}, built from {B_DM}"
        assert F['Dm'] == F['prof_joint']['Dm'] and F['Dm_lo'] <= F['Dm'] <= F['Dm_hi'], 'headline D_m / per-axis range'
        assert 'edges' not in F and 'volume' not in F and 'stress' not in F, 'the Rg-edge / volume / Pi estimators were removed (2026-11-21)'
        assert F['consistent'], f"per-axis D_m fits disagree by a factor {F['axis_spread']:.2f} on synthetic data"
        assert abs(L['kappa'] - F['Dm'] / L['K_net']) < 1e-12 and abs(L['Dc_from_Dm'] - F['Dm'] * 0.30 / L['K_net']) < 1e-12
        assert abs(L['G_from_MK'] - 0.75 * (0.30 - L['K_net'])) < 1e-12
    Lb = LB[1]
    iso.fig_strain(cfgb, Rb, [Lb])
    for f in (iso.fig_volfrac, iso.fig_total_stress, iso.fig_partial_stress, iso.fig_network_stress, iso.fig_thermo_pressure,
              iso.fig_osmotic_pressure):
        f(cfgb, Rb, Lb, axes=cfgb.AXES)
        plt.close('all')
    for f in (iso.fig_plates, iso.fig_K, iso.fig_isotropy, iso.fig_Dm, iso.fig_Dm_time, iso.fig_closure, iso.fig_wet_pistons, iso.fig_ratio):
        assert f(cfgb, Rb, Lb) is not None, f.__name__
        plt.close('all')
    iso.fig_strain(cfgb, Rb, LB, stem='sweep_strain_diagnostic')
    assert iso.fig_anisotropy_run(cfgb, Rb, LB) is not None, 'stress_aniso whole-run figure'
    assert iso.fig_volfrac_evolution(cfgb, Rb, Lb, key='phi_mf') is not None
    assert iso.fig_volfrac_evolution(cfgb, Rb, Lb, key='phi_cal') is None      # VOR_ENABLE False here: skipped, not an error
    assert iso.fig_ratio_sweep(cfgb, Rb, LB) is not None
    plt.close('all')
    for f in (iso.fig_volfrac_sweep, iso.fig_total_stress_sweep, iso.fig_partial_stress_sweep, iso.fig_network_stress_sweep,
              iso.fig_thermo_pressure_sweep, iso.fig_osmotic_pressure_sweep):
        f(cfgb, Rb, LB, axes=cfgb.AXES)
        plt.close('all')
    for f in (iso.fig_plates_sweep, iso.fig_K_sweep, iso.fig_stress_strain_sweep, iso.fig_isotropy_sweep, iso.fig_Dm_sweep, iso.fig_Dm_profiles_sweep, iso.fig_Dm_time_sweep,
              iso.fig_closure_sweep, iso.fig_wet_pistons_sweep):
        assert f(cfgb, Rb, LB) is not None, f.__name__
        plt.close('all')
    Ks = [K_TRUE * fstrain(float(l), FIX) / fstrain(float(l), frame) for l in cfgb.COMP_LEVELS]    # = K_TRUE in the fixture's frame
    for key in ('K_small_net', 'K_small_pl'):
        assert 0.94 * min(Ks) < Rb[key] < 1.06 * max(Ks), f'small-strain slope {key} = {Rb[key]:.4f} ({frame}), secants {Ks}'
    pngs = {q.name for q in cfgb.PLOT_DIR.glob('*.png')}
    assert any('_alongx_' in q for q in pngs) and any('_alongy_' in q for q in pngs), 'per-axis figures were not tagged'
    assert uni._save.__module__ == 'uniaxial', 'the axis context did not restore uniaxial._save'
    # K_STRAIN = 'rg': the same stress over the network's own strain
    cfgb.K_STRAIN = 'rg'
    L2 = iso.load_level(cfgb, Rb, '0.10', verbose=False)
    e_rg = fstrain(0.095, frame)                 # the fixture's Rg volume is V0 (1 - 0.95 x 0.10)
    assert abs(L2['eps'] - e_rg) < 0.002 and abs(L2['K_net'] - K_TRUE * fstrain(0.10, FIX) / e_rg) < 0.06 * K_TRUE
    cfgb.K_STRAIN = 'plate'
    L3 = iso.load_level(cfgb, Rb, '0.10', verbose=False)
    assert abs(L3['eps'] - fstrain(0.10, frame)) < 1e-4 and L3['eps_src'] == 'plate'
    BULK[frame] = LB
# the two frames on the same files: K(eulerian) = K(lagrangian) x J at every level; D_m does not move
for Le, Ll in zip(BULK['eulerian'], BULK['lagrangian']):
    J = 1.0 - Ll['eps']
    assert abs(1.0 / (1.0 + Le['eps']) - J) < 1e-9, (Le['eps'], Ll['eps'])
    for key in ('K_net', 'K_pl', 'K_sys', 'K_net_abs'):
        assert abs(Le[key] - Ll[key] * J) < 1e-9 * max(abs(Ll[key]), 1.0), (key, Le[key], Ll[key] * J)
    assert abs(Le['Pi_int'] - Ll['Pi_int']) < 1e-12 and abs(Le['Dm']['Dm'] - Ll['Dm']['Dm']) < 1e-12, 'stress and D_m must not depend on the frame'
    assert abs(Le['kappa'] * Le['K_net'] - Ll['kappa'] * Ll['K_net']) < 1e-12
    Lh = BULK['hencky'][BULK['lagrangian'].index(Ll)]
    assert abs(Lh['eps'] + np.log(J)) < 1e-9 and abs(Lh['Pi_int'] - Ll['Pi_int']) < 1e-12, (Lh['eps'], J)
    for key in ('K_net', 'K_pl', 'K_sys', 'K_net_abs'):
        assert abs(Lh[key] - Ll[key] * (1.0 - J) / (-np.log(J))) < 1e-9 * max(abs(Ll[key]), 1.0), (key, Lh[key])
# the closure against a uniaxial record of the other frame is refused
cfgb = iso.Config(DATANAME='fixture_cube', INTERACTION='1.0_1.0', RUN_ID='fixture_bulk', COMP_LEVELS=['0.05', '0.10'],
                   base_dir=base, dt_lj=B_DT, VOR_ENABLE=False, STRAIN_FRAME='eulerian', M_RECORD=str(rdir / 'M_lagrangian.json'))
assert quiet(iso.fig_closure_sweep, cfgb, Rb, BULK['eulerian']) is None, 'isotropic closure accepted a uniaxial record of the other frame'
plt.close('all')
print('\nLIB HEADLESS TEST: OK')
