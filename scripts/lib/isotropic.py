"""isotropic.py -- shared analysis library for the isotropic_compression (bulk modulus) notebooks (2026-09-29).

Used by  scripts/isotropic_compression_single.ipynb  (one volumetric-strain level)  and
         scripts/isotropic_compression_sweep.ipynb   (every level of a sweep).

The bulk counterpart of lib/uniaxial.py, laid out section for section like it so the two
notebooks read like the compression ones and -- more important -- so K is estimated the way
the compression notebooks estimate M:

  * geometry: an ISOLATED gel loaded on its six faces by solvent-transparent plates, the bath
    held at P_target by two wet pistons (isotropic_compression.lmp since 2026-09-29);
  * every profile is taken in a CORE COLUMN through the gel (bath | gel | bath), along z, x and
    y; the deck divides by the live column cross-section, so the files hold true stresses;
  * Terzaghi: sigma' = sigma^t - p_pore, p_pore = the total stress in the BATH bins of the same
    column (one scalar per component and snapshot), on both sides of the gel;
  * osmotic pressure Pi = (1/3)(sigma'_xx + sigma'_yy + sigma'_zz) in the profiles' sign
    (compression positive, so this is -(1/3) tr sigma' in the mechanical sign);
  * M_network <-> K_network = (<Pi>_interior,plateau - Pi_ref) / eps_vol, one estimate per
    profile axis; the headline value is their mean;
  * M_piston  <-> K_plates  = (<P_plates>_plateau - P_plates,ref) / eps_vol, P_plates = the mean
    over the six plates of the compressive load / face area, read over the longest drift-free
    trailing window with the same run-average error (statistical inefficiency, lib/errors.py);
  * every K is an INCREMENT from the measured eps_vol = 0 reference window (K_SUBTRACT_REF),
    i.e. a slope, like M;
  * eps_vol is the MEASURED plate strain 1 - prod(1 - closure_i / L0_i), L0_i = seated plate gap
    - 2 contact_gap (the edge of gel the seated plates enclose), averaged over the hold (the
    plates are frozen there); the network's own Rg and BB volumetric strains are reported next
    to it and K_STRAIN selects the denominator -- 'disp' (default since 2026-10-05, as
    M_STRAIN in the compression notebooks): the interior slope of the steady CUMULATIVE
    displacement profile u_a(a) of each axis (disp_*_polymer_cum, written by decks since
    2026-10-05), falling back to 'rg' then 'plate' when the files are missing.  cfg.STRAIN_FRAME
    (2026-12-21, see lib/uniaxial.py) sets the frame of every strain here: 'hencky' (default since 2026-12-22) eps_a =
    ln(1 - s) and the volume strain -ln J = sum of the three (plates, Rg, BB: ln(V0/V)); 'eulerian'
    eps_a = -s, the slope against the CURRENT position, and the volume strain 1/J - 1 =
    prod(1 - s_a) - 1 (plates, Rg, BB: V0/V - 1); 'lagrangian' eps_a = -s/(1-s) and 1 - J =
    1 - prod(1 - eps_a) (1 - V/V0), the numbers computed before that date.  K(eulerian) =
    K(lagrangian) x J at every level.  The plates load the network through its sparse
    outer shell, so the network strain falls short of the plate strain (~0.02 per axis in
    the compression runs): K_network is printed for both and the gap is that shortfall;
  * unrelaxed-hold systematic (RELAX_SYS), isotropy of the network stress (the deviator must
    vanish under isotropic loading: there is no G in this measurement);
  * the diffusivity comes from the UNLOAD (deck Phase 2c, 2026-10-28), not from the hold: after
    the hold the six plates open and the cube RE-SWELLS FREELY (_u<level> files).  All six faces
    unloaded is the 3-D unconstrained problem, whose diffusivity is D_m = (K/M) D_c = K/zeta
    (the confined D_c = M/zeta of the uniaxial holds divides by the longitudinal modulus; the
    free volumetric response by K).  fit_Dm_unload fits the free-cube modes (the product of
    three slab series) to the cumulative displacement profiles referenced to the re-swollen
    plateau, per axis and jointly (the headline; the Rg-edge, Rg-volume and interior-Pi
    estimators were removed 2026-11-21, see section 10); kappa = D_m / K
    from the same run.  No D_c is read from the compression hold any more (the hold-onset
    displace/atom files were dropped: a one-snapshot reference, and the shell folding mixed in
    with the drainage); the wet-piston bath check stays (no 'solvent expelled' reading: the
    plates are solvent-transparent, the pistons do not move);
  * network anisotropy: sigma'_ii / Pi in the gel interior over every hold (fig_ratio) and
    the whole-run polymer partial-stress ratios sig_p,xx / sig_p,zz, sig_p,yy / sig_p,zz of
    stress_aniso (fig_anisotropy_run; the same file slab_with_support writes, so the free
    swelling can be drawn next to the compression);
  * solvent volume fractions in the core columns along x, y and z: mass fraction from the
    density profiles, Voronoi and lambda-calibrated Voronoi from the trajectories
    (add_volume_fractions, one tessellation per frame serves the three axes);
  * closure: with M from the uniaxial run (M_REF), G = (3/4)(M - K) and D_c = (M/K) D_m, the
    confined diffusivity this gel would show in a uniaxial hold.

Shared machinery (style, readers, run average, plateau window, tail fit, Terzaghi split,
the consolidation fit, smart_legend, the Expanse puller and the PROFILE FIGURES) is
uniaxial.py's; nothing statistical is re-implemented here.  The profile figures are
uniaxial's own functions, handed a per-axis "view" of the data (see view()).

Layout of this file
    0. style                         (uniaxial's)
    1. Config                        knobs, path builders (per-axis file names)
    2. file readers                  plate tables, per-axis profile stacks
    3. reference state               load_reference   (eps_vol = 0, shared by every level)
    4. one strain level              load_level       (stresses, Terzaghi, plates, K; + the unload: D_m, kappa)
    5. Expanse sync                  sync_from_expanse (via uniaxial.sync_pull)
    6. per-axis views                view, axis context for uniaxial's figures
    7. figures, single level         fig_strain ... fig_Dm, fig_Dm_time, fig_closure
    8. figures, sweep                fig_*_sweep
    9. summaries                     print_summary
   10. unload: free re-swelling      load_unload, fit_Dm_unload (the free-cube series; D_m, kappa = D_m / K)
   11. anisotropy                    fig_ratio, fig_anisotropy_run (+ sweep)
   12. volume fractions              add_volume_fractions (column Voronoi + calibration), fig_volfrac_evolution
"""
from __future__ import annotations

import re

import sys
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import hashlib

import numpy as np
from scipy.optimize import minimize_scalar
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
import uniaxial as uni  # noqa: E402
import volfrac       # noqa: E402  (scripts/lib/volfrac.py -- Voronoi + lambda calibration)

# ===========================================================================
#  0. STYLE  (uniaxial's palette and rcParams)
# ===========================================================================
WONG, EVO_CMAP = uni.WONG, uni.EVO_CMAP
level_color, setup_style = uni.level_color, uni.setup_style
sig, fmt_step, fmt_val_unc, fmt_ci, fmt_mu = uni.sig, uni.fmt_step, uni.fmt_val_unc, uni.fmt_ci, uni.fmt_mu
mean_ci, run_mean_ci, plateau_window, relax_tail = (uni.mean_ci, uni.run_mean_ci,
                                                           uni.plateau_window, uni.relax_tail)
smart_legend, annotate_box, robust_ylim, rolling_mean = (uni.smart_legend, uni.annotate_box,
                                                         uni.robust_ylim, uni.rolling_mean)
COMPONENTS = uni.COMPONENTS                       # ('zz', 'xx', 'yy')
AXI = {'x': 0, 'y': 1, 'z': 2}
PLATES = ('zlo', 'zhi', 'xlo', 'xhi', 'ylo', 'yhi')   # column order of every plate_* file
AX_COLOR = {'x': WONG['blue'], 'y': WONG['vermillion'], 'z': WONG['green']}
PLATE_STYLE = {'zlo': (WONG['green'], '--'), 'zhi': (WONG['green'], '-'), 'xlo': (WONG['blue'], '--'),
               'xhi': (WONG['blue'], '-'), 'ylo': (WONG['vermillion'], '--'), 'yhi': (WONG['vermillion'], '-')}


# ===========================================================================
#  1. CONFIG
# ===========================================================================
@dataclass
class Config(uni.Config):
    """Every knob of the bulk analysis.  Inherits uniaxial.Config (same names, same meaning:
    plateau_frac, wall_margin, res_wall_margin, RELAX_SYS, SS_FIT_NPTS, DC_*, ...); COMP_LEVELS
    holds the cumulative VOLUMETRIC strain targets as strings, = STRAIN_TARGETS in the .batch."""
    AXES: tuple = ('z', 'x', 'y')         # profile axes analyzed; the first is the one the profile figures draw by default
    contact_gap: float = 1.12             # isotropic_compression.lmp contact_gap: seated plate plane to the gel face.  Runs since
                                          # 2026-11-24 write it into plate_position_ref (SEAT_GAP_RG, 2.5 with seat_mode rg) and
                                          # load_reference takes it from there; this value serves the older runs (1.12)
    core_margin: float = 6.0              # isotropic_compression.lmp core_margin: the core column stops this far inside the plates
    K_SUBTRACT_REF: bool = True           # K = (stress - its own eps_vol = 0 reading) / eps_vol for BOTH estimators
    K_STRAIN: str = 'disp'                # eps_vol in the denominator: 'disp' (steady displacement-profile slopes of
                                          # the network along the three axes, disp_*_polymer_cum files; falls back to
                                          # rg -> plate when missing), 'plate' (measured plate closure, the applied
                                          # strain), 'rg' / 'bb' (the network's own Rg / bounding-box volume), or
                                          # 'nominal' (the level's target)
    EPS_MIN: float = 1e-3                 # a level whose K-denominator strain is not above this AND above its own
                                          # uncertainty is a 'toe' level (the plates only closed on the loose shell):
                                          # K is undefined there (nan) and the level is left out of the K figures
    SS_FIT_MODE: str = 'auto'             # the K line of the stress-strain figure.  'auto': a free straight line through the
                                          # LONGEST run of consecutive points (the eps_vol = 0 reading + the levels with a
                                          # defined K, in order of strain) that is collinear within SS_FIT_TOL -- its slope is K,
                                          # its intercept minus the eps_vol = 0 reading the zero-strain offset.  'first': the
                                          # through-anchor slope of the first SS_FIT_NPTS such levels (the older rule).
                                          # 'lead': a free line through the first SS_FIT_NPTS points, the eps_vol = 0
                                          # reading counted as the first
    SS_FIT_TOL: float = 0.05              # 'auto' collinearity: every point of the run within this fraction of the stress
                                          # span of ALL the points of its line (ties -> the straightest run)
    SS_FIT_NMIN: int = 3                  # 'auto': shortest run considered
    PLATE_AREA: str = 'gap'               # plate pressure = load / face area.  'gap': the face enclosed by the other two
                                          # plate pairs, (gap_a - 2 contact_gap)(gap_b - 2 contact_gap), constant over a
                                          # hold; 'bb': the live bounding-box face of the network (follows its extreme
                                          # beads, so it fluctuates)
    M_REF: object = None                  # longitudinal modulus M of the SAME gel from the uniaxial notebooks: gives
                                          # G = (3/4)(M - K) and the confined D_c = (M/K) D_m.  None -> both skipped
    G_REF: object = None                  # shear modulus to compare that G with (shear or uniaxial notebook); optional
    M_REF_CI: object = None               # (lo, hi) 95 % intervals of M_REF and G_REF (2026-12-08): M's goes into the interval
    G_REF_CI: object = None               # of G = (3/4)(M - K) in quadrature with K's; both are drawn as error bars
    G_RECORD: object = None               # closure figure of the sweep: path of the shear record (shear.save_G_record);
                                          # None -> flow_data_local/raw_data/simple_shear/G_record_latest.json
    G_MATCH_TOL: float = 0.05             # closure: a uniaxial level is tested against the shear level nearest in strain
                                          # when |gamma - eps| is within this
    SYNC_TRAJ: bool = True                # pull traj_ref / traj_stress too (large): add_volume_fractions tessellates them
    SYNC_SNAPSHOTS: bool = True           # pull the run's snapshot data files too (decks since 2026-12-04, SNAP_DATA): the seated
                                          # gel before the first drive and the compressed gel at the end of a level's hold,
                                          # ~170 MB each on the 1.29 M-atom cube, into DATA_DIR with the rest (snapshot_files)
    # ---- unload / free re-swelling (deck Phase 2c, 2026-10-28): the diffusivity D_m = (K/M) D_c ----
    DM_UNLOAD: bool = True                # read the level's _u<lvl> files when they exist and fit the re-swelling (fit_Dm_unload)
    DM_N_MODES: int = 3                   # odd cos modes k = 1, 3, 5 of the displacement-profile fit along each axis
    DM_TRACE_SKIP: float = 0.0            # tau after the plates stop before the reference block of the displacement-profile fit (0 = none)
    DM_BOUNDS: tuple = (1e-4, 10.0)       # D_m search interval (sigma^2/tau)
    DM_SERIES_TERMS: int = 40             # odd terms kept in each slab series
    DM_AXIS_SPREAD: float = 2.0           # per-axis D_m fits further apart than this factor: the level's D_m is flagged, not reported as a measurement
                                          # (UNLOAD_L, inherited: 'hold' = the compressed edges at the hold end set the lengths
                                          # of the series; 'ref' = the edges the level drove from; 'mean')
    HOST: str = 'expanse'                 # 'expanse' | 'pod' | 'bridges': which cluster folder RUNS_ROOT defaults to
                                          # ('pod' also makes the sync cell pull from Pod; copy Bridges output by hand)
    PARTIAL_NORM: str = 'raw'             # the uniaxial notebooks' normalized partial-stress figures (uniaxial.Config,
                                          # 2026-10-06) stay off here: the six-plate cube has no feed / permeate side
                                          # and no single driving pressure
    FLIP_Z: bool = False                  # likewise their z-flip; isotropic.load_reference does not set R['flip_z'], so the
                                          # profile figures here keep their orientation whatever this says

    def __post_init__(self):
        assert self.COMP_LEVELS, 'COMP_LEVELS is empty -- list at least one level, e.g. ["0.10"]'
        assert self.K_STRAIN in ('disp', 'plate', 'rg', 'bb', 'nominal'), "K_STRAIN must be 'disp', 'plate', 'rg', 'bb' or 'nominal'"
        assert self.STRAIN_FRAME in uni.STRAIN_FRAMES, f"STRAIN_FRAME must be one of {uni.STRAIN_FRAMES}"
        assert self.PLATE_AREA in ('gap', 'bb'), "PLATE_AREA must be 'gap' or 'bb'"
        self.AXES = tuple(a for a in self.AXES if a in AXI)
        assert self.AXES, "AXES must name at least one of 'x', 'y', 'z'"
        self.mode, self.two_pist = 'compression', True
        self.COMP_LEVELS = [str(l) for l in self.COMP_LEVELS]
        if self.RUNS_ROOT is None:
            self.RUNS_ROOT = '/home/dpollard/Documents/lammps_runs/isotropic_compression'
        base = Path(self.base_dir)
        self.DATA_DIR = base / 'raw_data' / 'isotropic_compression' / self.RUN_ID
        self.PLOT_DIR = base / 'plots' / 'isotropic_compression' / self.RUN_ID
        self.TRAJ_DIR = base / 'raw_data' / 'traj_files.nosync'
        for d in (self.DATA_DIR, self.PLOT_DIR):
            d.mkdir(parents=True, exist_ok=True)
        self._axis = 'z'
        self._tags = {}
        if isinstance(self.NSTEPS, dict):
            self._tags = {str(k): str(v) for k, v in self.NSTEPS.items()}
        elif self.NSTEPS is not None:
            self.NSTEPS = int(self.NSTEPS)
        stem = f'{self.DATANAME}_{self.INTERACTION}'
        rt = self.tag_for(None)
        self.sim_name = f'{stem}_{rt}' if rt is not None else stem
        found = {('ref' if l is None else l): self.tag_for(l) for l in [None] + list(self.COMP_LEVELS)}
        print(f'Config: {self.sim_name}  |  eps_vol levels {self.COMP_LEVELS}  |  profile axes {list(self.AXES)}\n'
              f'  data  {self.DATA_DIR}\n  plots {self.PLOT_DIR}\n'
              f'  file tags (hold length): ' + ', '.join(f'{k}: {v if v else "not local yet"}' for k, v in found.items()))

    # ---- per-axis profile file names ----------------------------------------------------
    @staticmethod
    def pname(kind, axis, ref=False, comp=None, species=None):
        """base name of a profile file: kind = 'sigma' (needs comp, species), 'density', 'disp'.
        Along z the files carry the two-piston names; along x / y they are tagged _along<axis>."""
        r = '_ref' if ref else ''
        if kind == 'sigma':
            return f'sigma{comp}_{species}' + ('' if axis == 'z' else f'_along{axis}') + r
        if kind == 'density':
            return ('solvent_density_z' if axis == 'z' else f'solvent_density_along{axis}') + r
        if kind == 'disp':
            return 'disp_z_polymer' if axis == 'z' else f'disp_along{axis}_polymer'
        if kind == 'disp_cum':                      # cumulative since the eps_vol = 0 reference (decks since 2026-10-05)
            return 'disp_z_polymer_cum' if axis == 'z' else f'disp_along{axis}_polymer_cum'
        if kind == 'disp_cum_fine':                 # the unload's fine-cadence copy (DISP_FINE_NFREQ > 0, decks since 2026-11-21)
            return 'disp_z_polymer_cum_fine' if axis == 'z' else f'disp_along{axis}_polymer_cum_fine'
        raise ValueError(kind)

    def plot(self, stem, lvl=None):
        t = self.tag_for(lvl) or 'untagged'
        ax = '' if self._axis == 'z' else f'_along{self._axis}'
        return self.PLOT_DIR / f'{stem}{ax}_{self.DATANAME}_{self.INTERACTION}_{t}{self.csuf(lvl)}.png'


# ===========================================================================
#  2. FILE READERS
# ===========================================================================
def read_table(path):
    """'# step a b c' fix print / fix ave/time table -> dict(name -> column) with 'step'
    (the first column, whatever its header says); {} when the file is missing or empty."""
    names, tab = uni.read_piston_table(path)
    if tab.size == 0:
        return {}
    if names is None:
        names = ['step'] + [f'col_{i}' for i in range(1, tab.shape[1])]
    out = {nm: tab[:, j] for j, nm in enumerate(names[:tab.shape[1]])}
    out['step'] = tab[:, 0]
    return out


def _stacks(cfg, axis, lvl=None, ref=False, phase='c'):
    """{comp: dict(ts, bins, p, s, t)} for one profile axis; a component whose files are
    missing is left out.  phase 'u' reads the level's unload files."""
    out = {}
    for comp in COMPONENTS:
        fp = cfg.path(cfg.pname('sigma', axis, ref, comp, 'polymer'), None if ref else lvl, phase=phase)
        fs = cfg.path(cfg.pname('sigma', axis, ref, comp, 'solvent'), None if ref else lvl, phase=phase)
        if not (fp.exists() and fs.exists()):
            continue
        sp, ss = uni.read_ave_time_file(fp), uni.read_ave_time_file(fs)
        if not sp or not ss:
            continue
        n = min(len(sp), len(ss))
        P = np.array([x[2] for x in sp[:n]])
        S = np.array([x[2] for x in ss[:n]])
        out[comp] = dict(ts=np.array([x[0] for x in sp[:n]], float), bins=sp[0][1], p=P, s=S, t=P + S)
    return out


def _density(cfg, axis, lvl=None, ref=False):
    f = cfg.path(cfg.pname('density', axis, ref), None if ref else lvl)
    if not f.exists():
        return None
    snaps = uni.read_ave_chunk_file(f)
    if not snaps:
        return None
    return dict(ts=np.array([s[0] for s in snaps], float), z=snaps[0][1][:, 1],
                n=np.array([s[1][:, 3] for s in snaps]))


def _track(T, key):
    """(step, value) of one column of a plate/piston table, or None."""
    return (T['step'], T[key]) if (T and key in T) else None


def _at(track, const):
    if track is None:
        return lambda t: float(const)
    st, v = track
    return lambda t: float(np.interp(t, st, v))


def face_areas(cfg, gaps):
    """{axis: area of the gel face normal to it} from the three plate gaps (PLATE_AREA='gap')."""
    e = {a: np.asarray(gaps[a], float) - 2.0 * cfg.contact_gap for a in 'xyz'}
    return {'x': e['y'] * e['z'], 'y': e['x'] * e['z'], 'z': e['x'] * e['y']}


def plate_pressures(cfg, F, P):
    """Plate loads -> pressures.  F: table with N_<face> (+ A_x A_y A_z, the live BB faces);
    P: plate-position table (for the gap areas).  Returns dict(step, <face>: P(t), 'x'|'y'|'z':
    pair means, 'mean': all six, area: {axis: A(t)})."""
    st = F['step']
    if cfg.PLATE_AREA == 'gap' and P:
        gaps = {a: np.interp(st, P['step'], P[a + 'hi'] - P[a + 'lo']) for a in 'xyz'}
        A = face_areas(cfg, gaps)
    else:
        A = {a: F[f'A_{a}'] for a in 'xyz'}
    out = dict(step=st, area=A, area_mode=('gap' if (cfg.PLATE_AREA == 'gap' and P) else 'bb'))
    for f in PLATES:
        out[f] = F[f'N_{f}'] / A[f[0]]
    for a in 'xyz':
        out[a] = 0.5 * (out[a + 'lo'] + out[a + 'hi'])
    out['mean'] = (out['x'] + out['y'] + out['z']) / 3.0
    return out


# ===========================================================================
#  3. REFERENCE STATE  (eps_vol = 0; shared by every level)
# ===========================================================================
def bath_mask(cfg, z, plate_lo, plate_hi, lo_lim, hi_lim, relax=True):
    """Bins of a core column that hold BATH only: entirely outside the plate planes by
    res_gel_gap_bins bins and inside [lo_lim, hi_lim] (the box faces along x and y; the wet
    piston planes -/+ res_wall_margin along z).  With relax=True the gap is reduced, then
    dropped, when the window would otherwise be empty (a thin bath)."""
    z = np.asarray(z, float)
    h = 0.5 * cfg.binWidth
    gaps = [cfg.res_gel_gap_bins * cfg.binWidth]
    if relax:
        gaps += [cfg.binWidth, 0.0]
    for g in gaps:
        m = ((z - h >= plate_hi + g) | (z + h <= plate_lo - g)) & (z - h >= lo_lim - 1e-9) & (z + h <= hi_lim + 1e-9)
        if m.sum() >= 1:
            return m
    return np.zeros(len(z), bool)


def _limits(cfg, axis, G, z_perm, z_feed):
    """[lo, hi] a bath bin must lie inside along `axis`."""
    if axis == 'z' and np.isfinite(z_perm) and np.isfinite(z_feed):
        return z_perm + cfg.res_wall_margin, z_feed - cfg.res_wall_margin
    return G['lo'], G['hi']


def _axis_geometry(cfg, axis, nbins, dens, box):
    """bin centers and box span along one profile axis.  The bin origin is the box face
    (compute chunk/atom bin/1d ... lower); it is read from the density file's Coord1."""
    bw = cfg.binWidth
    lo = float(dens['z'][0] - 0.5 * bw) if dens is not None else 0.0
    L = float(box[AXI[axis]]) if box is not None else nbins * bw
    z = lo + (np.arange(nbins) + 0.5) * bw
    full = z + 0.5 * bw <= lo + L + 1e-6            # the last bin is cut by the box face when L is no multiple of bw
    return dict(lo=lo, hi=lo + L, L=L, z=z, full=full)


def _box(cfg):
    for lvl in cfg.COMP_LEVELS:
        B = uni.load2c(cfg.path('box_dimensions', lvl), 4)
        if B is not None:
            return B[-1, 1:4]
    return None


def load_reference(cfg, verbose=True):
    """Everything that belongs to the uncompressed (eps_vol = 0) state: plate and wet-piston
    planes, reference volumes, the plate preload, and per profile axis the reference stress
    profiles with their Terzaghi split, gel bounds and solvent density.  Returns a dict R;
    R['ax'][axis] is the per-axis part."""
    say = print if verbose else (lambda *a, **k: None)
    R = dict(ax={}, box=_box(cfg))
    if R['box'] is None:
        raise FileNotFoundError('no box_dimensions_<stem>_c<level> file found -- run the sync cell')
    R['AREA'] = float(R['box'][0] * R['box'][1])
    say(f'box: {R["box"][0]:.2f} x {R["box"][1]:.2f} x {R["box"][2]:.2f}   (x, y periodic bath; wet pistons close z)')

    # ---- plate planes, gaps, reference volumes -----------------------------------
    P = read_table(cfg.path('plate_position_ref'))
    if not P:
        raise FileNotFoundError(f'{cfg.path("plate_position_ref").name} missing -- run the sync cell')
    R['plate_tab'] = P
    if 'contact_gap' in P:                                # the run's own plate-to-face distance (decks since 2026-11-24)
        cg = float(np.mean(P['contact_gap']))
        if abs(cg - cfg.contact_gap) > 1e-9:
            say(f'contact_gap = {cg:g} sigma (from plate_position_ref; the Config had {cfg.contact_gap:g})')
        cfg.contact_gap = cg
    R['contact_gap'] = float(cfg.contact_gap)
    R['plane'] = {f: float(np.mean(P[f])) for f in PLATES}
    R['gap'] = {a: R['plane'][a + 'hi'] - R['plane'][a + 'lo'] for a in 'xyz'}
    R['A_gap'] = {a: float(v) for a, v in face_areas(cfg, R['gap']).items()}
    R['L0'] = {a: R['gap'][a] - 2.0 * cfg.contact_gap for a in 'xyz'}      # reference edges = the deck's L0_x, L0_y, L0_z
    R['V0_gap'] = float(np.prod([R['L0'][a] for a in 'xyz']))
    say('seated plates: ' + '   '.join(f'{a}: {R["plane"][a + "lo"]:.2f} | {R["plane"][a + "hi"]:.2f} (gap {R["gap"][a]:.2f})' for a in 'xyz'))
    S = read_table(cfg.path('strain_vol_ref'))
    R['strain_tab'] = S
    R['V0_bb'] = float(np.mean(S['V_bb'])) if S else np.nan
    R['V0_rg'] = float(np.mean(S['V_rg'])) if S else np.nan
    B = uni.load2c(cfg.path('gel_dimensions_bb_ref'), 4)
    R['L0_bb'] = {a: (float(np.mean(B[:, 1 + AXI[a]])) if B is not None else np.nan) for a in 'xyz'}
    say('reference edges L0 (plate gap - 2 contact_gap) = ' + ' x '.join(f'{R["L0"][a]:.2f}' for a in 'xyz')
        + f'   V0 = {R["V0_gap"]:.1f}')
    say('reference network: L_bb = ' + ' x '.join(f'{R["L0_bb"][a]:.2f}' for a in 'xyz')
        + f'   V_bb = {R["V0_bb"]:.1f}   V_rg = {R["V0_rg"]:.1f}   (V_rg / V0 = {R["V0_rg"] / R["V0_gap"]:.3f})')
    W = read_table(cfg.path('piston_position_ref'))
    R['z_feed'] = float(np.mean(W['z_feed'])) if 'z_feed' in W else np.nan
    R['z_perm'] = float(np.mean(W['z_perm'])) if 'z_perm' in W else np.nan
    say(f'wet pistons: permeate z = {R["z_perm"]:.2f}   feed z = {R["z_feed"]:.2f}')

    # ---- plate preload ---------------------------------------------------------
    F = read_table(cfg.path('plate_force_avg_ref'))
    if F:
        PP = plate_pressures(cfg, F, P)
        R['plates'] = PP
        m, lo, hi, n_ind, s_in = run_mean_ci(PP['mean'], cfg.ci_level)
        R.update(P_ref=float(m), P_ref_lo=float(lo), P_ref_hi=float(hi))
        R['P_ref_face'] = {f: float(np.mean(PP[f])) for f in PLATES}
        R['P_ref_ax'] = {a: float(np.mean(PP[a])) for a in 'xyz'}
        say(f'reference plate preload <P_plates> = {m:.4f} [{lo:.4f}, {hi:.4f}] (n={len(PP["mean"])}, s={s_in:.1f}, '
            f'area = {PP["area_mode"]});  per axis ' + '  '.join(f'{a}: {R["P_ref_ax"][a]:+.4f}' for a in 'xyz'))
    else:
        R['P_ref'] = np.nan
        say('reference plate preload: no plate_force_avg_ref file -> the plate K stays absolute')
    Wf = read_table(cfg.path('piston_force_avg_ref'))
    for lab, sgn in (('feed', 1.0), ('perm', -1.0)):
        if f'F_fluid_{lab}' in Wf:
            m, lo, hi, *_ = run_mean_ci(sgn * Wf[f'F_fluid_{lab}'] / R['AREA'], cfg.ci_level)
            R[f'P_ref_{lab}'], R[f'P_ref_{lab}_lo'], R[f'P_ref_{lab}_hi'] = float(m), float(lo), float(hi)
    if 'P_ref_feed' in R:
        say('reference wet-piston (bath) pressures: ' + '  '.join(
            f'{lab}: {R[f"P_ref_{lab}"]:.4f} [{R[f"P_ref_{lab}_lo"]:.4f}, {R[f"P_ref_{lab}_hi"]:.4f}]'
            for lab in ('feed', 'perm') if f'P_ref_{lab}' in R))

    # ---- per-axis reference profiles ------------------------------------------------
    for a in cfg.AXES:
        st = _stacks(cfg, a, ref=True)
        if not all(c in st for c in COMPONENTS):
            if a == cfg.AXES[0]:
                raise FileNotFoundError(f'reference profile files along {a} missing -- run the sync cell')
            say(f'NOTE: reference profiles along {a} incomplete -> axis skipped')
            continue
        dens = _density(cfg, a, ref=True)
        nb = st['zz']['t'].shape[1]
        G = _axis_geometry(cfg, a, nb, dens, R['box'])
        z = G['z']
        A = dict(axis=a, stress=st, z=z, full=G['full'], lo=G['lo'], hi=G['hi'], L=G['L'],
                 plate_lo=R['plane'][a + 'lo'], plate_hi=R['plane'][a + 'hi'], n_ref=len(st['zz']['ts']))
        ptr = np.abs(np.nanmean((st['xx']['p'] + st['yy']['p'] + st['zz']['p']) / 3.0, axis=0))
        gel = (ptr > cfg.gel_thresh * float(ptr.max())) if ptr.max() > 0 else np.zeros(nb, bool)
        A['z_gel_lo'] = float(z[gel].min()) if gel.any() else A['plate_lo']
        A['z_gel_hi'] = float(z[gel].max()) if gel.any() else A['plate_hi']
        A['in_gel'] = (z >= A['z_gel_lo']) & (z <= A['z_gel_hi'])
        A['interior'] = A['in_gel'] & (z >= A['plate_lo'] + cfg.wall_margin) & (z <= A['plate_hi'] - cfg.wall_margin)
        lim = _limits(cfg, a, G, R['z_perm'], R['z_feed'])
        A['bw'] = bath_mask(cfg, z, A['plate_lo'], A['plate_hi'], *lim) & G['full']
        if not A['bw'].any():
            A['bw'] = bath_mask(cfg, z, A['plate_lo'], A['plate_hi'], *lim)
        for comp, Sx in st.items():
            Sx['t_m'], Sx['t_lo'], Sx['t_hi'] = mean_ci(Sx['t'], cfg.ci_level)
            Sx['p_m'], Sx['s_m'] = np.nanmean(Sx['p'], axis=0), np.nanmean(Sx['s'], axis=0)
            Sx['sd_bin'] = np.nanstd(Sx['t'], axis=0)
            net, pore, _, _ = uni.terzaghi_split(Sx['t'], A['bw'], Sx['sd_bin'], cfg.ci_level)
            Sx['net'] = net
            Sx['net_m'], Sx['net_lo'], Sx['net_hi'] = mean_ci(net, cfg.ci_level)
            Sx['pore'] = float(np.mean(pore))
            im = A['interior']
            Sx['net_interior'] = float(np.nanmean(Sx['net_m'][im])) if im.any() else np.nan
            Sx['net_interior_half'] = uni.block_half(uni.interior_series(net, im), Sx['net_m'][im], cfg.ci_level)   # time blocks (2026-12-16)
        Pn = uni._tr3(st, 'net')
        Pm = np.nanmean(Pn, axis=0)
        im = A['interior']
        A['Pi_ref'] = float(np.nanmean(Pm[im])) if im.any() else np.nan
        A['Pi_series'] = uni.interior_series(Pn, im)
        A['Pi_ref_half'] = uni.block_half(A['Pi_series'], Pm[im], cfg.ci_level)
        if dens is not None:
            rho_m = np.nanmean(dens['n'], axis=0)
            A['rho_s0'] = float(np.nanmean(rho_m[A['bw']])) if A['bw'].any() else float(np.nanmax(rho_m))
            A['phi_mf'] = mean_ci(dens['n'] / A['rho_s0'], cfg.ci_level)
        else:
            A['rho_s0'], A['phi_mf'] = np.nan, None
        R['ax'][a] = A
        say(f'along {a}: {A["n_ref"]} snapshots on {nb} bins [{z.min():.1f}, {z.max():.1f}];  gel {A["z_gel_lo"]:.1f}..{A["z_gel_hi"]:.1f} '
            f'({int(A["in_gel"].sum())} bins, interior {int(im.sum())});  bath window {uni.mask_span(z, A["bw"])}')
        say(f'          p_pore  ' + '  '.join(f'{c}: {st[c]["pore"]:.4f}' for c in COMPONENTS)
            + f"   |   sigma'(interior)  " + '  '.join(f"{c}: {st[c]['net_interior']:+.4f}" for c in COMPONENTS)
            + f'   |   Pi_ref = {A["Pi_ref"]:+.4f} ± {A["Pi_ref_half"]:.4f}   rho_bath = {A["rho_s0"]:.4f}')
    fin = [R['ax'][a]['Pi_ref'] for a in R['ax'] if np.isfinite(R['ax'][a]['Pi_ref'])]
    R['Pi_ref'] = float(np.mean(fin)) if fin else np.nan
    R['Pi_ref_half'] = float(np.mean([R['ax'][a]['Pi_ref_half'] for a in R['ax']])) if fin else 0.0
    if np.isfinite(R.get('P_ref', np.nan)) and fin:
        say(f'zero-strain readings: profiles Pi_ref = {R["Pi_ref"]:+.4f}, plates P_ref = {R["P_ref"]:+.4f}  '
            f'(difference {R["Pi_ref"] - R["P_ref"]:+.4f}: each estimator subtracts its own)')
    return R


# ===========================================================================
#  4. ONE STRAIN LEVEL
# ===========================================================================
VOL_TXT = {'lagrangian': 'eps_vol = 1 - J', 'eulerian': '1/J - 1', 'hencky': '-ln J'}
VOL_TEX = {'lagrangian': r'\varepsilon_{vol}', 'eulerian': r'1/J-1', 'hencky': r'-\ln J'}
VOL_COL = {'lagrangian': 'eps_vol', 'eulerian': '1/J-1', 'hencky': '-ln J'}


def _vf(cfg, s):
    """A label written with the Lagrangian volume strain '\\varepsilon_{vol}' (and the denominators '/\\varepsilon_{vol}',
    '/\\varepsilon') in cfg.STRAIN_FRAME: unchanged for 'lagrangian'; '1/J-1' and '/(1/J-1)' for 'eulerian'."""
    if uni.strain_frame(cfg) == 'lagrangian':
        return s
    v = VOL_TEX[uni.strain_frame(cfg)]
    s = re.sub(r'/\\varepsilon(_\{vol\})?(?![_A-Za-z])', lambda m: '/(' + v + ')', s)
    return re.sub(r'\\varepsilon_\{vol\}', lambda m: v, s)


def fit_disp_profile(cfg, L, axis, lvl):
    """Steady CUMULATIVE displacement profile u_a(a) along `axis` for one level (disp_*_polymer_cum:
    displace/atom never reset after the eps_vol = 0 reference; plateau-window, count-weighted mean) and
    the line through its interior: slope s = du_a/da in the CURRENT (Eulerian) bins, so the network's
    compression-positive strain along a is eps_a = -s for cfg.STRAIN_FRAME 'eulerian' and -s/(1-s) for
    'lagrangian' -- the per-axis counterpart of uniaxial.fit_disp_profile.
    Fitted bins: populated, between the held plate planes, DISP_TRIM_BINS dropped at each end.  CI
    half-width = max(least-squares, frame-to-frame t-interval).  None without the file."""
    f = cfg.path(cfg.pname('disp_cum', axis), lvl)
    if not f.exists():
        return None
    snaps = [sn for sn in uni.read_ave_chunk_file(f) if sn[1].shape[1] >= 4]
    if not snaps:
        return None
    nb = min(sn[1].shape[0] for sn in snaps)
    ts = np.array([sn[0] for sn in snaps], float)
    pl = ts >= L['halt_ts']
    if not pl.any():
        pl[-1] = True
    a = snaps[-1][1][:nb, 1]
    Nc = np.array([sn[1][:nb, 2] for sn in snaps])[pl]
    u = np.array([sn[1][:nb, 3] for sn in snaps])[pl]
    w = Nc.sum(axis=0)
    um = np.where(w > 0, (u * Nc).sum(axis=0) / np.maximum(w, 1), 0.0)
    ok = Nc.mean(axis=0) > cfg.Ncount_min
    lo, hi = L['plane'][axis + 'lo'], L['plane'][axis + 'hi']
    if np.isfinite(lo) and np.isfinite(hi):
        ok &= (a > lo) & (a < hi)
    idx = np.where(ok)[0]
    trim = int(max(cfg.DISP_TRIM_BINS, 0))
    inner = idx[trim:len(idx) - trim] if len(idx) > 2 * trim + 3 else idx
    if len(inner) < 3:
        return None
    coef, cov = np.polyfit(a[inner], um[inner], 1, cov=True)
    slope, icpt = float(coef[0]), float(coef[1])
    resid = um - (slope * a + icpt)
    ss = np.sum((um[inner] - um[inner].mean()) ** 2)
    R2 = float(1.0 - np.sum(resid[inner] ** 2) / ss) if ss > 0 else np.nan
    half_lsq = float(stats.t.ppf(0.5 + cfg.ci_level / 2, max(len(inner) - 2, 1)) * np.sqrt(max(cov[0, 0], 0.0)))
    half_frames = 0.0
    if len(u) >= 2:
        pf = np.array([np.polyfit(a[inner], row[inner], 1)[0] for row in u])
        half_frames = float(stats.t.ppf(0.5 + cfg.ci_level / 2, len(pf) - 1) * pf.std(ddof=1) / np.sqrt(len(pf)))
    half_s = max(half_lsq, half_frames)
    if uni.strain_frame(cfg) == 'eulerian':           # the slope against the current position IS the strain (2026-12-21)
        eps, deps = -slope, half_s
    elif uni.strain_frame(cfg) == 'hencky':           # -ln J_a = ln(1 - s)
        eps, deps = np.log1p(-slope), half_s / (1.0 - slope)
    else:                                             # Eulerian slope -> the reference-position (Lagrangian) strain
        eps = -slope / (1.0 - slope)
        deps = half_s / (1.0 - slope) ** 2
    return dict(a=a, u=um, idx=idx, inner=inner, slope=slope, icpt=icpt, resid=resid, R2=R2, eps=float(eps), frame=uni.strain_frame(cfg),
                eps_lo=float(eps - deps), eps_hi=float(eps + deps), half=float(deps), n_frames=int(pl.sum()), ts=ts[pl])


def load_level(cfg, R, lvl, verbose=True):
    """Everything for ONE volumetric-strain level `lvl` (string, e.g. "0.10"): measured strains,
    per-axis stress stacks with their Terzaghi split, the plate histories and plateau, K
    (network per axis + mean, plates), the unrelaxed-hold systematic, the isotropy check,
    the wet-piston bath check, and -- when the run has an unload (deck Phase 2c) -- the free
    re-swelling: D_m and kappa = D_m / K.  Returns a dict L, or None when the core files are missing."""
    say = print if verbose else (lambda *a, **k: None)
    a0 = cfg.AXES[0]
    st0 = _stacks(cfg, a0, lvl=lvl) if a0 in R['ax'] else {}
    if 'zz' not in st0:
        say(f'  level {lvl}: profile files along {a0} missing -- skipping level')
        return None
    L = dict(lvl=lvl, eps_nominal=float(lvl), ax={})
    ts = st0['zz']['ts']
    t0, t1 = float(ts[0]), float(ts[-1])
    L['ts'] = ts
    L['halt_ts'] = int(t1 - cfg.plateau_frac * (t1 - t0))
    L['evol_from'] = int(t0)
    say(f'\n=== level _c{lvl}  (target eps_vol {float(lvl):.3f};  files tagged _{cfg.tag_for(lvl)} = hold length) ===')
    say(f'  production: {len(ts)} snapshots, steps {int(t0)} -> {int(t1)};  plateau window: steps >= {L["halt_ts"]} '
        f'(last {cfg.plateau_frac:.0%})')

    # ---- plates, strains ---------------------------------------------------------
    Pt = read_table(cfg.path('plate_position', lvl))
    L['plate_tab'] = Pt
    L['plane'] = {f: (float(Pt[f][-1]) if Pt else R['plane'][f]) for f in PLATES}
    L['gap'] = {a: L['plane'][a + 'hi'] - L['plane'][a + 'lo'] for a in 'xyz'}
    L['closure'] = {a: R['gap'][a] - L['gap'][a] for a in 'xyz'}
    L['eps_lin'] = {a: L['closure'][a] / R['L0'][a] for a in 'xyz'}
    # every volume strain below is in cfg.STRAIN_FRAME (2026-12-21): tf turns the reference-volume strain 1 - V/V0
    # the deck and the geometry give into V0/V - 1 = 1/J - 1 for 'eulerian' and leaves it for 'lagrangian'.
    # L['eps_lin'] (closure / L0) and L['eps_nominal'] (the level tag) stay as they are: a length ratio and a label.
    L['strain_frame'] = frame = uni.strain_frame(cfg)
    tf = lambda e: uni.to_frame(cfg, e)                               # noqa: E731
    eps_plate_geo = float(tf(1.0 - float(np.prod([1.0 - L['eps_lin'][a] for a in 'xyz']))))
    S = read_table(cfg.path('strain_vol', lvl))
    L['strain_tab'] = S
    L['strain'] = dict(nominal=float(tf(float(lvl))), plate=eps_plate_geo, plate_geo=eps_plate_geo)
    if S:
        pl = S['step'] >= L['halt_ts']
        pl = pl if pl.any() else np.ones(len(S['step']), bool)
        L['strain']['plate'] = float(np.mean(tf(S['eps_vol_plate'][pl])))     # the deck's own reading (its L0)
        for key, V0 in (('bb', R['V0_bb']), ('rg', R['V0_rg'])):
            if np.isfinite(V0) and f'V_{key}' in S:
                v = tf(1.0 - S[f'V_{key}'][pl] / V0)
                L['strain'][key] = float(np.mean(v))
                L['strain'][key + '_sd'] = float(np.std(v))
    # network strain from the steady cumulative displacement profiles (decks since 2026-10-05), all three axes
    L['disp_fit'] = {a: fit_disp_profile(cfg, L, a, lvl) for a in 'xyz'}
    if all(L['disp_fit'][a] is not None for a in 'xyz'):
        L['eps_lin_disp'] = {a: L['disp_fit'][a]['eps'] for a in 'xyz'}
        # CI of the product from the three independent slope CIs (first order)
        if frame == 'eulerian':                           # eps_a = -s_a:  1/J - 1 = prod(1 - s_a) - 1 = prod(1 + eps_a) - 1
            L['strain']['disp'] = float(np.prod([1.0 + L['eps_lin_disp'][a] for a in 'xyz'])) - 1.0
            L['strain']['disp_half'] = float((1.0 + L['strain']['disp']) * np.sqrt(sum(
                (L['disp_fit'][a]['half'] / (1.0 + L['eps_lin_disp'][a])) ** 2 for a in 'xyz')))
        elif frame == 'hencky':                           # eps_a = -ln J_a:  -ln J = sum of the three
            L['strain']['disp'] = float(sum(L['eps_lin_disp'][a] for a in 'xyz'))
            L['strain']['disp_half'] = float(np.sqrt(sum(L['disp_fit'][a]['half'] ** 2 for a in 'xyz')))
        else:                                             # eps_a = 1 - J_a:  1 - J = 1 - prod(1 - eps_a)
            L['strain']['disp'] = 1.0 - float(np.prod([1.0 - L['eps_lin_disp'][a] for a in 'xyz']))
            L['strain']['disp_half'] = float((1.0 - L['strain']['disp']) * np.sqrt(sum(
                (L['disp_fit'][a]['half'] / (1.0 - L['eps_lin_disp'][a])) ** 2 for a in 'xyz')))
    # K denominator: the requested strain, falling back disp -> rg -> plate only when a source is MISSING (no files).
    # A measured strain of zero or below is kept as the level's strain: the level is the toe of the curve (2026-10-25:
    # the first bb-seated level, whose 0.58 sigma plate closure only folded the loose shell, read disp -0.003 and
    # Rg -0.003; the old rule required > 0 and silently fell back to the plate strain 0.025, which put the level
    # fourth on the strain axis and made K dip there).  K would divide by ~0 at a toe level, so it is undefined
    # (eps_ok False -> nan); the level is left out of the K figures and the stress-strain K fit and is drawn at its
    # measured strain in the stress-strain and strain figures.
    chain = [cfg.K_STRAIN] + [k for k in ('disp', 'rg', 'plate') if k != cfg.K_STRAIN]
    L['eps_src'] = next((k for k in chain if np.isfinite(L['strain'].get(k, np.nan))), 'plate')
    L['eps'] = L['strain'][L['eps_src']]
    L['eps_half'] = float(L['strain'].get(L['eps_src'] + '_half', L['strain'].get(L['eps_src'] + '_sd', 0.0)))
    L['eps_ok'] = bool(L['eps'] > max(L['eps_half'], float(cfg.EPS_MIN)))
    if L['eps_src'] != cfg.K_STRAIN:
        why = ' (no disp_*_polymer_cum files: deck before 2026-10-05)' if cfg.K_STRAIN == 'disp' else ' (files missing)'
        say(f"  NOTE: K_STRAIN='{cfg.K_STRAIN}' strain unavailable{why} -- K divides by the '{L['eps_src']}' strain")
    eps = L['eps'] if L['eps_ok'] else np.nan          # the K denominator; nan = K undefined at this level
    if not L['eps_ok']:
        say(f"  NOTE: toe level -- the {L['eps_src']} strain {L['eps']:+.4f} ± {L['eps_half']:.4f} is not resolved above zero "
            f"(EPS_MIN {cfg.EPS_MIN}): the plates only closed on the loose shell.  K is undefined (nan) here; the level is left "
            'out of the K figures and the stress-strain K fit and drawn at its measured strain elsewhere')
    say(f"  plates (held): " + '   '.join(f'{a}: gap {L["gap"][a]:.3f} (closed {L["closure"][a]:.3f} = {L["eps_lin"][a]:.4f} L0)' for a in 'xyz'))
    say(f"  {VOL_TXT[frame]} ({frame}): target {L['strain']['nominal']:.4f}" + (f" (level tag {float(lvl):.4f} = 1 - V/V0)" if frame != 'lagrangian' else '')
        + f" | plates {L['strain']['plate']:.5f} (K denominator: {L['eps_src']} = {L['eps']:.5f}, J = {uni.strain_J(frame, L['eps']):.4f}) | "
        f"network Rg {L['strain'].get('rg', np.nan):.4f} ± {L['strain'].get('rg_sd', np.nan):.4f}   "
        f"BB {L['strain'].get('bb', np.nan):.4f} ± {L['strain'].get('bb_sd', np.nan):.4f}"
        + (f"   disp-profile {L['strain']['disp']:.4f} ± {L['strain']['disp_half']:.4f} (per axis "
           + ' '.join(f"{a} {L['eps_lin_disp'][a]:.4f}" for a in 'xyz') + ')' if 'disp' in L['strain'] else ''))
    if abs(L['strain']['plate'] - L['strain']['nominal']) > 0.02 * L['strain']['nominal']:
        say(f"  NOTE: the plate strain differs from the target by {L['strain']['plate'] / L['strain']['nominal'] - 1:+.1%} "
            '(drive stopped early / overshot): the measured value is used')

    # ---- wet pistons -------------------------------------------------------------
    Wp = read_table(cfg.path('piston_position', lvl))
    feed_tr, perm_tr = _track(Wp, 'z_feed'), _track(Wp, 'z_perm')
    feed_at, perm_at = _at(feed_tr, R['z_feed']), _at(perm_tr, R['z_perm'])
    L['z_feed'], L['z_perm'] = feed_at(t1), perm_at(t1)
    L['wetz'] = dict(feed_at=feed_at, perm_at=perm_at, feed_track=feed_tr, perm_track=perm_tr)

    # ---- per-axis stress, Terzaghi, Pi -------------------------------------------
    L['plat'] = ts >= L['halt_ts']
    if L['plat'].sum() < 1:
        L['plat'][-1] = True
    for a in cfg.AXES:
        if a not in R['ax']:
            continue
        st = st0 if a == a0 else _stacks(cfg, a, lvl=lvl)
        if not all(c in st for c in COMPONENTS):
            say(f'  NOTE: profiles along {a} incomplete for level {lvl} -> axis skipped')
            continue
        Ra = R['ax'][a]
        z = Ra['z']
        n = min(len(ts), len(st['zz']['ts']))
        A = dict(axis=a, stress=st, z=z, plate_lo=L['plane'][a + 'lo'], plate_hi=L['plane'][a + 'hi'],
                 lo_at=_at(_track(Pt, a + 'lo'), R['plane'][a + 'lo']), hi_at=_at(_track(Pt, a + 'hi'), R['plane'][a + 'hi']))
        ptr = np.abs((st['xx']['p'][-1] + st['yy']['p'][-1] + st['zz']['p'][-1]) / 3.0)
        mem = ptr > cfg.gel_thresh * float(np.nanmax(ptr))
        A['z_mem_lo'] = float(z[mem].min()) if mem.any() else Ra['z_gel_lo']
        A['z_mem_hi'] = float(z[mem].max()) if mem.any() else Ra['z_gel_hi']
        A['in_mem'] = (z >= A['z_mem_lo']) & (z <= A['z_mem_hi'])
        A['interior'] = A['in_mem'] & (z >= A['plate_lo'] + cfg.wall_margin) & (z <= A['plate_hi'] - cfg.wall_margin)
        G = dict(lo=Ra['lo'], hi=Ra['hi'])
        rows = []
        for t in ts[:n]:
            lim = _limits(cfg, a, G, perm_at(t), feed_at(t))
            m = bath_mask(cfg, z, A['lo_at'](t), A['hi_at'](t), *lim) & Ra['full']
            rows.append(m if m.any() else Ra['bw'])
        A['bw'] = np.array(rows, bool)
        for comp, Sx in st.items():
            Rs = Ra['stress'][comp]
            sd_bin = Rs['sd_bin']
            if Rs['t'].shape[0] < 2 or not np.any(sd_bin > 0):
                sd_bin = np.full(len(z), float(np.nanstd(Sx['t'][-1][A['bw'][-1]])))
            for k in ('p', 's', 't', 'ts'):
                Sx[k] = Sx[k][:n]
            Sx['net'], Sx['pore'], Sx['pore_half'], Sx['net_half'] = uni.terzaghi_split(Sx['t'], A['bw'], sd_bin, cfg.ci_level)
            Sx['ref_net'] = Rs['net_interior'] if cfg.K_SUBTRACT_REF else 0.0
            Sx['net_plat'] = np.nanmean(Sx['net'][L['plat'][:n]], axis=0)
            Sx['t_plat'] = np.nanmean(Sx['t'][L['plat'][:n]], axis=0)
        im = A['interior'] if A['interior'].sum() >= 3 else A['in_mem']
        A['K_mask'] = 'interior' if im is A['interior'] else 'gel'
        Pn = uni._tr3(st, 'net')
        A['Pi'] = Pn                                        # (n_snap, n_bins)
        A['Pi_plat'] = np.nanmean(Pn[L['plat'][:n]], axis=0)
        A['Pi_series'] = np.array([np.nanmean(Pn[i][im]) for i in range(n)])
        pib = A['Pi_plat'][im]
        pib = pib[np.isfinite(pib)]
        # CI (2026-12-16): the t-interval over the plateau's time blocks, as for the uniaxial M (was the scatter over the bins)
        A['Pi_int'], A['Pi_half'] = float(np.mean(pib)), uni.block_half(A['Pi_series'][L['plat'][:n]], pib, cfg.ci_level)
        ref = Ra['Pi_ref'] if (cfg.K_SUBTRACT_REF and np.isfinite(Ra['Pi_ref'])) else 0.0
        ref_h = Ra['Pi_ref_half'] if cfg.K_SUBTRACT_REF else 0.0
        A['K_ref'] = ref
        A['K_abs'], A['K_abs_lo'], A['K_abs_hi'] = (A['Pi_int'] / eps, (A['Pi_int'] - A['Pi_half']) / eps,
                                                    (A['Pi_int'] + A['Pi_half']) / eps)
        A['K'] = (A['Pi_int'] - ref) / eps
        half = np.sqrt(A['Pi_half'] ** 2 + ref_h ** 2 + (A['K'] * L['eps_half']) ** 2) / eps      # with the strain's error, as M (2026-12-16)
        A['K_lo'], A['K_hi'], A['K_nbins'] = A['K'] - half, A['K'] + half, int(len(pib))
        # isotropy: each normal component's increment against the mean (the deviator)
        A['dsig'] = {c: float(np.nanmean(st[c]['net_plat'][im]) - st[c]['ref_net']) for c in COMPONENTS}
        A['dev'] = {c: A['dsig'][c] - float(np.mean(list(A['dsig'].values()))) for c in COMPONENTS}
        dens = _density(cfg, a, lvl=lvl)
        if dens is not None and np.isfinite(Ra['rho_s0']):
            pl = dens['ts'] >= L['halt_ts']
            mf = dens['n'] / Ra['rho_s0']
            A['phi_mf'] = mean_ci(mf[pl] if pl.any() else mf[-1:], cfg.ci_level)
        else:
            A['phi_mf'] = None
        L['ax'][a] = A
        say(f"  along {a}: p_pore(zz) {st['zz']['pore'][0]:.4f} -> {st['zz']['pore'][-1]:.4f};  Pi in the {A['K_mask']} "
            f"({A['K_nbins']} bins, plateau) = {A['Pi_int']:.4f} ± {A['Pi_half']:.4f}  (ref {Ra['Pi_ref']:+.4f})   "
            f"K_network = {A['K']:.4f} [{A['K_lo']:.4f}, {A['K_hi']:.4f}]")

    # ---- plate loads + plateau ------------------------------------------------
    F = read_table(cfg.path('plate_force_avg', lvl))
    Fr = read_table(cfg.path('plate_force', lvl))
    if F:
        L['plates'] = plate_pressures(cfg, F, Pt)
    if Fr:
        L['plates_raw'] = plate_pressures(cfg, Fr, Pt)
    if 'plates' in L or 'plates_raw' in L:
        PP = L.get('plates', L.get('plates_raw'))
        L['PF'] = plateau_window(PP['step'], PP['mean'], cfg.plateau_frac_auto, cfg.ci_level)
        L['PF']['src'] = 'LMP block-avg' if 'plates' in L else 'raw'
        sel = PP['step'] >= L['PF']['step0']
        L['P_face'] = {f: float(np.mean(PP[f][sel])) for f in PLATES}
        L['P_ax'] = {a: float(np.mean(PP[a][sel])) for a in 'xyz'}
        p = L['PF']
        say(f"  plate plateau <P_plates> = {p['mean']:.4f} [{p['lo']:.4f}, {p['hi']:.4f}]  ({p['src']}; area = {PP['area_mode']}; "
            f"auto window last {p['frac']:.0%}, n={p['n']}, s={p['s']:.1f} samples, {p['n_ind']:.0f} independent)"
            + ('  DRIFT WARNING: no drift-free window -- extend the hold' if p.get('warn') else ''))
        say('  per axis: ' + '  '.join(f'{a}: {L["P_ax"][a]:.4f}' for a in 'xyz')
            + '   per plate: ' + '  '.join(f'{f}: {L["P_face"][f]:.4f}' for f in PLATES))
    else:
        say('  NOTE: no plate_force file -> K_plates skipped')

    # ---- K: network (mean over the profile axes) and plates --------------------------
    sub = bool(cfg.K_SUBTRACT_REF)
    axs = [a for a in cfg.AXES if a in L['ax']]
    L['K_net'] = float(np.mean([L['ax'][a]['K'] for a in axs]))
    h = float(np.mean([0.5 * (L['ax'][a]['K_hi'] - L['ax'][a]['K_lo']) for a in axs]))   # overlapping columns: not independent
    L['K_net_lo'], L['K_net_hi'] = L['K_net'] - h, L['K_net'] + h
    L['K_net_abs'] = float(np.mean([L['ax'][a]['K_abs'] for a in axs]))
    ha = float(np.mean([0.5 * (L['ax'][a]['K_abs_hi'] - L['ax'][a]['K_abs_lo']) for a in axs]))
    L['K_net_abs_lo'], L['K_net_abs_hi'] = L['K_net_abs'] - ha, L['K_net_abs'] + ha
    L['K_net_ref'] = float(np.mean([L['ax'][a]['K_ref'] for a in axs]))
    L['Pi_int'] = float(np.mean([L['ax'][a]['Pi_int'] for a in axs]))
    L['Pi_half'] = float(np.mean([L['ax'][a]['Pi_half'] for a in axs]))
    L['K_axes_spread'] = float(np.std([L['ax'][a]['K'] for a in axs])) if len(axs) > 1 else 0.0
    # the same stress increment over the network's OWN volumetric strain (Rg)
    e_rg = L['strain'].get('rg', np.nan)
    L['K_net_rg'] = float(L['K_net'] * eps / e_rg) if (np.isfinite(e_rg) and e_rg > 0) else np.nan
    if 'PF' in L:
        p = L['PF']
        L['K_pl_abs'], L['K_pl_abs_lo'], L['K_pl_abs_hi'] = p['mean'] / eps, p['lo'] / eps, p['hi'] / eps
        L['P_final'] = p['mean']
        have = sub and np.isfinite(R.get('P_ref', np.nan))
        L['K_pl_ref'] = 'measured' if have else ('absent' if sub else 'off')
        L['P_ref'] = float(R['P_ref']) if have else 0.0
        if have:
            L['K_pl'] = (p['mean'] - R['P_ref']) / eps
            half = np.sqrt(((p['hi'] - p['lo']) / 2) ** 2 + ((R['P_ref_hi'] - R['P_ref_lo']) / 2) ** 2 + (L['K_pl'] * L['eps_half']) ** 2) / eps
            L['K_pl_lo'], L['K_pl_hi'] = L['K_pl'] - half, L['K_pl'] + half
        else:
            L['K_pl'], L['K_pl_lo'], L['K_pl_hi'] = L['K_pl_abs'], L['K_pl_abs_lo'], L['K_pl_abs_hi']
    # ---- unrelaxed-hold systematic (RELAX_SYS): the plate tail's excess over its fitted
    #      asymptote, / eps_vol, widens the LOWER bound of both K estimators
    L['K_sys'] = 0.0
    if cfg.RELAX_SYS and 'PF' in L and 'plates' in L:
        rt = relax_tail(L['plates']['step'], L['plates']['mean'], L['PF']['mean'], cfg.dt_lj, cfg.RELAX_TAIL_FRAC)
        L['relax'] = rt
        L['K_sys'] = rt['excess'] / eps
        L['K_net_lo'] -= L['K_sys']
        for a in axs:
            L['ax'][a]['K_lo'] -= L['K_sys']
        if 'K_pl' in L:
            L['K_pl_lo'] -= L['K_sys']
        if rt['ok']:
            say(f"  unrelaxed-hold systematic: plate tail -> P_inf = {rt['x_inf']:.4f} (tau ~ {rt['tau']:.0f} tau over the last "
                f"{cfg.RELAX_TAIL_FRAC:.0%}), plateau excess {rt['excess']:+.4f}  ->  delta_sys = {L['K_sys']:.4f} "
                'added to the LOWER bound of K_network and K_plates')
        else:
            say(f"  unrelaxed-hold systematic: 0 ({rt['why']})")
    how = 'increment from eps_vol = 0' if sub else 'absolute'
    say(f"  K_network = {L['K_net']:.4f} [{L['K_net_lo']:.4f}, {L['K_net_hi']:.4f}]  ({how}; mean of the profiles along "
        f"{', '.join(axs)}; spread between them {L['K_axes_spread']:.4f}"
        + (f"; ref Pi subtracted {L['K_net_ref']:+.4f}; absolute {L['K_net_abs']:.4f}" if sub else '') + ')')
    if np.isfinite(L['K_net_rg']) and L['eps_src'] != 'rg':
        say(f"  K_network over the network's own strain (Rg, {e_rg:.4f}) = {L['K_net_rg']:.4f}   "
            f"[Rg strain / {L['eps_src']} strain = {e_rg / eps:.3f}]")
    if 'K_pl' in L:
        note = {'measured': f"ref P subtracted {L['P_ref']:+.4f}; absolute {L['K_pl_abs']:.4f}",
                'absent': 'NO plate_force_avg_ref -> ABSOLUTE', 'off': 'absolute'}[L['K_pl_ref']]
        say(f"  K_plates  = {L['K_pl']:.4f} [{L['K_pl_lo']:.4f}, {L['K_pl_hi']:.4f}]  ({note})"
            f"   ratio K_plates/K_network = {L['K_pl'] / L['K_net']:.4f}")

    # ---- isotropy --------------------------------------------------------------
    dv = [abs(v) for a in axs for v in L['ax'][a]['dev'].values()]
    dP = L['Pi_int'] - (L['K_net_ref'] if sub else 0.0)
    L['dev_max'] = float(max(dv)) if dv else np.nan
    L['dev_rel'] = float(L['dev_max'] / abs(dP)) if dP else np.nan
    say(f"  isotropy: largest |sigma'_ii increment - mean| over the axes = {L['dev_max']:.4f} = {L['dev_rel']:.1%} of the Pi increment"
        + ('' if 'P_ax' not in L else '   plate pairs vs their mean: ' + '  '.join(
            f'{a}: {L["P_ax"][a] - R.get("P_ref_ax", {}).get(a, 0.0) - (L["PF"]["mean"] - L.get("P_ref", 0.0)):+.4f}' for a in 'xyz')))

    # ---- wet pistons: bath check + solvent expelled --------------------------------
    L['wet'] = uni.load_wet_pistons(cfg, R, lvl, plat_from=L['halt_ts'])
    if L['wet'] is not None:
        W = L['wet']
        say('  bath (wet pistons, plateau means): ' + '  '.join(
            f"{k}: {W['plat'][k]:.4f}" for k in ('P_feed_meas', 'P_perm_meas') if k in W['plat'])
            + (f"   applied {W['plat'].get('P_feed_app', np.nan):.3f}" if 'P_feed_app' in W['plat'] else ''))
        # NO 'solvent expelled' reading here (dropped 2026-10-11): the six plates are solvent-transparent, so the
        # solvent squeezed out of the gel redistributes inside the same bath and the wet pistons do not move --
        # dV_total ~ 0 by construction (the two-piston compression deck's piston is NOT transparent).

    # ---- the unload (deck Phase 2c): free re-swelling -> D_m, kappa = D_m / K --------
    L['U'] = load_unload(cfg, R, lvl, L, verbose=verbose) if cfg.DM_UNLOAD else None
    L['Dm'] = fit_Dm_unload(cfg, R, L, L['U']) if L['U'] is not None else None
    if L['Dm'] is not None:
        F = L['Dm']
        say(f"  UNLOAD (free re-swelling after the hold; retraction {F['retract_T']:.0f} tau; re-swelling hold {F['hold_T']:.0f} tau"
            f" = {F['n_tau1']:.1f} tau_1;  series lengths {F['L3'][0]:.1f} x {F['L3'][1]:.1f} x {F['L3'][2]:.1f} = {cfg.UNLOAD_L!r} edges)")
        say(f"    D_m (displacement profiles, joint) = {F['Dm']:.4f} sigma^2/tau  (R^2 {F['prof_joint']['R2']:.3f}; "
            f"tau_1 = L^2/(3 pi^2 D_m) = {F['tau1']:.0f} tau; profile blocks {F['block_T']:.0f} tau)"
            + ('   <-- at a search bound' if F['prof_joint']['at_bound'] else ''))
        say(f"    D_m interval [{F['Dm_lo']:.4f}, {F['Dm_hi']:.4f}] = noise [{F['Dm_noise'][0]:.4f}, {F['Dm_noise'][1]:.4f}] (blocks of {F['boot_block']} profiles) (+) the range of the per-axis fits")
        say('    D_m per axis: ' + '   '.join(f"{a}: {Pa['Dm']:.4f} (R^2 {Pa['R2']:.3f})" + (' <-- bound' if Pa['at_bound'] else '') for a, Pa in F['prof'].items()))
        if _dm_warning(F):
            say('    ' + _dm_warning(F))
        L['kappa'] = F['Dm'] / L['K_net']
        L['kappa_lo'], L['kappa_hi'] = F['Dm_lo'] / L['K_net_hi'], F['Dm_hi'] / L['K_net_lo']
        say(f"  kappa = D_m / K_network = {L['kappa']:.4e} [{L['kappa_lo']:.4e}, {L['kappa_hi']:.4e}]")
    elif cfg.DM_UNLOAD:
        say('  no unload files for this level (run without UNLOAD=1): D_m and kappa skipped')

    # ---- closure with the uniaxial M ------------------------------------------------
    if cfg.M_REF is not None:
        M = float(cfg.M_REF)
        hM = uni._ci_half(M, cfg.M_REF_CI)                       # M and K are separate runs: half-widths in quadrature
        L['G_from_MK'] = 0.75 * (M - L['K_net'])
        L['G_from_MK_lo'] = L['G_from_MK'] - 0.75 * float(np.hypot(hM, L['K_net_hi'] - L['K_net']))
        L['G_from_MK_hi'] = L['G_from_MK'] + 0.75 * float(np.hypot(hM, L['K_net'] - L['K_net_lo']))
        say(f"  closure M = K + 4G/3 with M_REF = {M:.4f}" + (f" [{cfg.M_REF_CI[0]:.4f}, {cfg.M_REF_CI[1]:.4f}]" if cfg.M_REF_CI is not None else '')
            + f":  G = {L['G_from_MK']:.4f} [{L['G_from_MK_lo']:.4f}, {L['G_from_MK_hi']:.4f}]"
            + (f"   (G_REF = {float(cfg.G_REF):.4f}" + (f" [{cfg.G_REF_CI[0]:.4f}, {cfg.G_REF_CI[1]:.4f}]" if cfg.G_REF_CI is not None else '') + ')'
               if cfg.G_REF is not None else ''))
        if L['Dm'] is not None:
            L['Dc_from_Dm'] = L['Dm']['Dm'] * M / L['K_net']
            say(f"  confined D_c = (M/K) D_m = {L['Dc_from_Dm']:.4f}  (what a uniaxial hold of this gel would show)")
    return L


# ===========================================================================
#  5. EXPANSE SYNC
# ===========================================================================
_PROD = ('strain_vol', 'strain_zz', 'strain_piston', 'plate_position', 'plate_force', 'plate_force_avg',
         'piston_position', 'piston_force', 'piston_force_avg', 'piston_pressure', 'permeation', 'pressure_reservoirs',
         'support_position', 'box_dimensions', 'gel_dimensions_bb', 'gel_dimensions_rg', 'polymer_com', 'gel_edges')
_REF = ('strain_vol_ref', 'plate_position_ref', 'plate_force_avg_ref', 'piston_position_ref', 'piston_force_avg_ref',
        'gel_dimensions_bb_ref', 'pressure_reservoirs_ref')
_REQUIRED = ('strain_vol', 'plate_position', 'plate_force_avg', 'box_dimensions')
# fine-cadence stress series of a hold (deck -var series_freq, 2026-12-18; lib/errors.py): the normal stresses along z, optional
_SERIES = tuple(f'sigma{c}_{g}_series' for g in ('polymer', 'solvent') for c in ('xx', 'yy', 'zz')) + ('thermo_series',)


def _profile_names(cfg, ref):
    out = []
    for a in cfg.AXES:
        out += [cfg.pname('sigma', a, ref, c, s) for c in COMPONENTS for s in ('polymer', 'solvent')]
        out.append(cfg.pname('density', a, ref))
        if not ref:
            out.append(cfg.pname('disp_cum', a))
    return out


def snapshot_files(cfg, levels=None):
    """The run's snapshot data files (deck knob snap_data, 2026-12-04) as local paths in DATA_DIR:
    snapshot_isocomp_ref_<stem>.data, the seated eps_vol = 0 gel just before the first drive, then
    snapshot_isocomp_<stem>_c<level>.data, the compressed gel at the end of that level's hold, for each of
    `levels`.  The deck writes the reference and the run's FIRST level by default (SNAP_DATA=2: every level),
    so the names of the other levels simply never exist."""
    levels = cfg.COMP_LEVELS if levels is None else [str(l) for l in levels]
    return [cfg.path('snapshot_isocomp_ref', ext='data')] + [cfg.path('snapshot_isocomp', l, ext='data') for l in levels]


def sync_files(cfg, levels=None):
    """(data_files, traj_files, required) the notebooks read for `levels`."""
    levels = cfg.COMP_LEVELS if levels is None else [str(l) for l in levels]
    data = [cfg.path(n) for n in tuple(_REF) + tuple(_profile_names(cfg, True))]
    if cfg.SYNC_SNAPSHOTS:
        data += snapshot_files(cfg, levels)
    data.append(cfg.DATA_DIR / f'stress_aniso_{cfg.DATANAME}_{cfg.INTERACTION}_*.dat')   # whole-run file, tagged with NSTEPS
    req = [cfg.path(n) for n in ('plate_position_ref', 'strain_vol_ref', cfg.pname('sigma', cfg.AXES[0], True, 'zz', 'polymer'))]
    traj = [cfg.traj('traj_ref')] if cfg.SYNC_TRAJ else []
    for l in levels:
        data += [cfg.path(n, l) for n in tuple(_PROD) + tuple(_profile_names(cfg, False))]
        req += [cfg.path(n, l) for n in _REQUIRED + (cfg.pname('sigma', cfg.AXES[0], False, 'zz', 'polymer'),)]
        # the level's UNLOAD files (deck Phase 2c, runs with UNLOAD=1): the same set tagged _u<level>; all optional
        data += [cfg.path(n, l, phase='u') for n in tuple(_PROD) + tuple(_profile_names(cfg, False))]
        data += [cfg.path(cfg.pname('disp_cum_fine', a), l, phase='u') for a in cfg.AXES]
        data += [cfg.path(n, l) for n in _SERIES]
        if cfg.SYNC_TRAJ:
            traj.append(cfg.traj('traj_stress', l))
    return data, traj, req


def sync_from_expanse(cfg, levels=None, force=False):
    """Pull every file the notebooks read from Expanse or Pod (uniaxial.sync_pull; cfg.CLUSTER, and
    HOST = 'pod' forces Pod).  Runs made on Bridges-2 are not reachable this way: copy their
    output_files/*/ contents into cfg.DATA_DIR by hand."""
    if cfg.HOST == 'pod':
        cfg.CLUSTER = 'pod'
    elif cfg.HOST != 'expanse':
        print(f"HOST = '{cfg.HOST}': no automatic sync -- copy the run's output_files/*/*.dat into {cfg.DATA_DIR}")
        return
    data, traj, req = sync_files(cfg, levels)
    optional = {cfg.path(n).name for n in ('piston_force_avg_ref', 'pressure_reservoirs_ref', 'gel_dimensions_bb_ref')}
    optional.add(f'stress_aniso_{cfg.DATANAME}_{cfg.INTERACTION}_*.dat')
    optional |= {cfg.path(n, l).name for n in ('pressure_reservoirs', 'support_position', 'gel_edges', 'polymer_com',
                                               'strain_zz', 'strain_piston', 'piston_force', 'gel_dimensions_rg')
                 for l in cfg.COMP_LEVELS}
    optional |= {cfg.path(n, l, phase='u').name for n in tuple(_PROD) + tuple(_profile_names(cfg, False)) for l in cfg.COMP_LEVELS}
    optional |= {cfg.path(n, l).name for n in _SERIES for l in cfg.COMP_LEVELS}
    # the snapshot data files come down with every pull but never cause a login by themselves (runs before 2026-12-04
    # have none); force=True fetches them for a run whose other files are already local
    optional |= {f.name for f in snapshot_files(cfg)}
    uni.sync_pull(cfg, data, traj, req, optional, force, refresh=lambda: sync_files(cfg, levels))
    snaps = [f for f in snapshot_files(cfg, levels) if cfg.SYNC_SNAPSHOTS and uni._present(f)]
    if snaps:
        print('Snapshot data files (gel before / after the compression) in ' + str(cfg.DATA_DIR) + ':\n  '
              + '\n  '.join(sorted(g.name for f in snaps for g in f.parent.glob(f.name))))


# ===========================================================================
#  6. PER-AXIS VIEWS  (uniaxial's profile figures, drawn along any axis)
# ===========================================================================
def view(cfg, R, L=None, axis=None):
    """(Rv, Lv): the data along one profile axis in the layout uniaxial's figure functions
    read (R['z'], R['stress'][comp], L['interior'], L['z_pist'], ...).  The lower plate of the
    axis plays the support, the upper one the loading piston; the wet pistons exist along z only."""
    a = axis or cfg.AXES[0]
    Ra = R['ax'][a]
    Rv = dict(z=Ra['z'], Z_LO=Ra['lo'], Z_HI=Ra['hi'], LZ=Ra['L'], AREA=R['AREA'], stress=Ra['stress'],
              z_gel_lo=Ra['z_gel_lo'], z_gel_hi=Ra['z_gel_hi'], in_gel=Ra['in_gel'], interior=Ra['interior'],
              z_support=Ra['plate_lo'], z_piston=Ra['plate_hi'], z_load=Ra['plate_hi'], bw=Ra['bw'],
              z_feed=(R['z_feed'] if a == 'z' else np.nan), z_perm=(R['z_perm'] if a == 'z' else np.nan),
              two_pist=(a == 'z'), phi_mf=Ra['phi_mf'], phi_vor=Ra.get('phi_vor'), phi_cal=Ra.get('phi_cal'),
              rho_s0=Ra['rho_s0'], axis=a)      # phi_vor / phi_cal: set per axis by add_volume_fractions (2026-10-25 fix)
    if L is None:
        return Rv, None
    La = L['ax'][a]
    Lv = dict(lvl=L['lvl'], eps=L['eps'], eps_nominal=L['eps_nominal'], eps_ok=L.get('eps_ok', True),
              z=La['z'], ts=La['stress']['zz']['ts'], stress=La['stress'],
              halt_ts=L['halt_ts'], evol_from=L['evol_from'], plat=L['plat'][:len(La['stress']['zz']['ts'])],
              in_mem=La['in_mem'], interior=La['interior'], z_mem_lo=La['z_mem_lo'], z_mem_hi=La['z_mem_hi'],
              z_pist=La['plate_hi'], z_supp=La['plate_lo'], piston_z_at=La['hi_at'], support_z_at=La['lo_at'],
              support_pos=_track(L['plate_tab'], a + 'lo'), piston_pos=_track(L['plate_tab'], a + 'hi'),
              bw=La['bw'], wet=L.get('wet'), wetz=L['wetz'], phi_mf=La['phi_mf'], phi_vor=La.get('phi_vor'),
              phi_cal=La.get('phi_cal'), G={}, Dc=None, axis=a)
    return Rv, Lv


@contextmanager
def _axis(cfg, a):
    """Draw one of uniaxial's figures along axis `a`: the saved file is tagged _along<a> and
    the profile coordinate in every label reads <a> instead of z."""
    orig_save, prev = uni._save, cfg._axis

    def _save(fig, c, stem, lvl=None):
        if a != 'z':
            for ax in fig.axes:
                for get, put in ((ax.get_xlabel, ax.set_xlabel), (ax.get_ylabel, ax.set_ylabel), (ax.get_title, ax.set_title)):
                    s = get()
                    s2 = s.replace('$z/L$', f'${a}/L$').replace('(z,t)', f'({a},t)').replace('(z)', f'({a})')
                    if s2 != s:
                        put(s2)
        return orig_save(fig, c, stem, lvl)

    uni._save, cfg._axis = _save, a
    try:
        yield
    finally:
        uni._save, cfg._axis = orig_save, prev


def _each_axis(cfg, R, L, fn, axes=None):
    """call uniaxial figure `fn(cfg, Rv, Lv)` along every axis in `axes` (default: the first)."""
    out = []
    for a in (axes or cfg.AXES[:1]):
        if a not in R['ax'] or (L is not None and a not in L['ax']):
            print(f'{fn.__name__} along {a} skipped (no profiles)')
            continue
        with _axis(cfg, a):
            out.append(fn(cfg, *view(cfg, R, L, a)))
    return out[0] if len(out) == 1 else out


def _each_axis_sweep(cfg, R, levels, fn, axes=None):
    out = []
    for a in (axes or cfg.AXES[:1]):
        Ls = [L for L in levels if a in L['ax']]
        if a not in R['ax'] or not Ls:
            print(f'{fn.__name__} along {a} skipped (no profiles)')
            continue
        with _axis(cfg, a):
            Rv = view(cfg, R, None, a)[0]
            out.append(fn(cfg, Rv, [view(cfg, R, L, a)[1] for L in Ls]))
    return out[0] if len(out) == 1 else out


# ---- uniaxial's profile figures along any axis (axes=None -> cfg.AXES[0]; axes=cfg.AXES -> all) ----
def fig_total_stress(cfg, R, L, axes=None):
    return _each_axis(cfg, R, L, uni.fig_total_stress, axes)


def fig_partial_stress(cfg, R, L, axes=None):
    return _each_axis(cfg, R, L, uni.fig_partial_stress, axes)


def fig_network_stress(cfg, R, L, axes=None):
    return _each_axis(cfg, R, L, uni.fig_network_stress, axes)


def fig_thermo_pressure(cfg, R, L, axes=None):
    return _each_axis(cfg, R, L, uni.fig_thermo_pressure, axes)


def fig_osmotic_pressure(cfg, R, L, axes=None):
    return _each_axis(cfg, R, L, uni.fig_osmotic_pressure, axes)


def fig_volfrac(cfg, R, L, axes=None):
    """solvent volume fraction in the column: mass fraction rho_s / rho_bath, Voronoi and
    lambda-calibrated (the last two after add_volume_fractions; blank otherwise)."""
    return _each_axis(cfg, R, L, uni.fig_volfrac, axes)


def fig_wet_pistons(cfg, R, L):
    return _each_axis(cfg, R, L, uni.fig_wet_pistons, ('z',))


def fig_total_stress_sweep(cfg, R, levels, axes=None):
    return _each_axis_sweep(cfg, R, levels, uni.fig_total_stress_sweep, axes)


def fig_partial_stress_sweep(cfg, R, levels, axes=None):
    return _each_axis_sweep(cfg, R, levels, uni.fig_partial_stress_sweep, axes)


def fig_network_stress_sweep(cfg, R, levels, axes=None):
    return _each_axis_sweep(cfg, R, levels, uni.fig_network_stress_sweep, axes)


def fig_thermo_pressure_sweep(cfg, R, levels, axes=None):
    return _each_axis_sweep(cfg, R, levels, uni.fig_thermo_pressure_sweep, axes)


def fig_osmotic_pressure_sweep(cfg, R, levels, axes=None):
    return _each_axis_sweep(cfg, R, levels, uni.fig_osmotic_pressure_sweep, axes)


def fig_volfrac_sweep(cfg, R, levels, axes=None):
    return _each_axis_sweep(cfg, R, levels, uni.fig_volfrac_sweep, axes)


def fig_wet_pistons_sweep(cfg, R, levels):
    """Bath check per level only (the uniaxial version's 'solvent expelled' panel is meaningless here:
    the six plates are solvent-transparent, so the wet pistons do not move when the gel is compressed)."""
    hw = [L for L in levels if L.get('wet') is not None]
    if not hw:
        print('wet-piston sweep figure skipped (no wet-piston files)')
        return None
    fig, axP = plt.subplots(figsize=(11, 6), constrained_layout=True)
    for L in hw:
        W = L['wet']
        for nm, ls in (('P_feed_meas', '-'), ('P_perm_meas', '--')):
            if nm in W:
                axP.plot(W['step'], uni.rolling_mean(W[nm], cfg.roll_win), ls, color=uni.level_color(levels.index(L)), lw=2.0, alpha=0.9)
    axP.axhline(cfg.P_BARO, color='k', ls=':', lw=1.0, alpha=0.6, label=f'$P_{{\\rm target}}={sig(cfg.P_BARO)}$')
    axP.set_xlabel('time step'); axP.set_ylabel(r'$P_{\rm bath}$ on the wet pistons  (LJ)')
    axP.set_title('bath check per level: feed (solid), permeate (dashed), rolling means', fontsize=13)
    axP.grid(alpha=0.3)
    h = uni.level_handles(levels) + [Line2D([0], [0], color='0.3', ls='-', lw=2, label='feed'),
                                     Line2D([0], [0], color='0.3', ls='--', lw=2, label='permeate')]
    smart_legend(axP, handles=h, fontsize=11)
    return uni._save(fig, cfg, 'sweep_wet_pistons')


# ===========================================================================
#  7. FIGURES -- SINGLE LEVEL
# ===========================================================================
def _save(fig, cfg, stem, lvl=None):
    return uni._save(fig, cfg, stem, lvl)


def fig_strain(cfg, R, levels, stem='strain_diagnostic'):
    """Volumetric strain vs step: the applied plate strain (bold), the network's own Rg
    (solid) and bounding-box (dashed) volumetric strains; dotted = target, shaded = plateau
    window.  Works for one level or a sweep (color = level)."""
    fig, ax = plt.subplots(figsize=(10, 6.5), constrained_layout=True)
    any_ = False
    for i, L in enumerate(levels):
        S = L.get('strain_tab')
        if not S:
            continue
        any_ = True
        col = level_color(i) if len(levels) > 1 else WONG['blue']
        st = S['step']
        fr_ = uni.strain_frame(cfg)
        tf = lambda e: uni.to_frame(cfg, e)                               # noqa: E731   series in cfg.STRAIN_FRAME
        ax.plot(st, tf(S['eps_vol_plate']), '-', color=col, lw=3.2, alpha=0.30, label=fr'plates (target {L["lvl"]})')
        if np.isfinite(R['V0_rg']):
            ax.plot(st, tf(1.0 - S['V_rg'] / R['V0_rg']), '-', color=col, lw=2.2,
                    label={'eulerian': r'network $V_{Rg,0}/V_{Rg}-1$', 'hencky': r'network $\ln(V_{Rg,0}/V_{Rg})$', 'lagrangian': r'network $1-V_{Rg}/V_{Rg,0}$'}[fr_])
        if np.isfinite(R['V0_bb']):
            ax.plot(st, rolling_mean(tf(1.0 - S['V_bb'] / R['V0_bb']), cfg.roll_win), '--', color=col, lw=1.5, alpha=0.7,
                    label={'eulerian': r'network $V_{BB,0}/V_{BB}-1$', 'hencky': r'network $\ln(V_{BB,0}/V_{BB})$', 'lagrangian': r'network $1-V_{BB}/V_{BB,0}$'}[fr_] + ' (rolling mean)')
        ax.axvspan(L['halt_ts'], st[-1], color=col, alpha=0.06)
        ax.axhline(tf(L['eps_nominal']), color=col, ls=':', lw=1.0, alpha=0.6)
        ax.annotate(f"plateau: plates {sig(L['strain']['plate'])}  Rg {sig(L['strain'].get('rg', np.nan))}  "
                    f"BB {sig(L['strain'].get('bb', np.nan))}", (st[-1], tf(S['eps_vol_plate'][-1])),
                    textcoords='offset points', xytext=(-6, 9), ha='right', va='bottom', fontsize=10, color=col,
                    bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='none', alpha=0.8))
        U = L.get('U')
        if U is not None and U.get('strain_tab'):                      # the unload (deck Phase 2c): plates open, free re-swelling
            Su = U['strain_tab']
            su = Su['step']                                            # no plate strain here: the open plates no longer touch the gel
            if np.isfinite(R['V0_rg']):
                ax.plot(su, tf(1.0 - Su['V_rg'] / R['V0_rg']), '-', color=col, lw=1.6, alpha=0.8)
            if np.isfinite(R['V0_bb']):
                ax.plot(su, rolling_mean(tf(1.0 - Su['V_bb'] / R['V0_bb']), cfg.roll_win), '--', color=col, lw=1.2, alpha=0.5)
            ax.axvspan(U['halt_ts'], su[-1], color=col, alpha=0.04)
            ax.axvline(U['t_free'], color=col, ls='-.', lw=0.9, alpha=0.6)
            ax.annotate('unload' + (f"  ($D_m$ = {sig(L['Dm']['Dm'])})" if L.get('Dm') else ''), (U['t_free'], 0.0),
                        textcoords='offset points', xytext=(4, -4 - 11 * (i % 3)), ha='left', va='top', fontsize=9, color=col)
    if not any_:
        plt.close(fig)
        print('strain diagnostic skipped (no strain_vol files)')
        return None
    ax.set_xlabel('time step')
    ax.set_ylabel({'eulerian': r'volumetric strain  $1/J-1=V_0/V-1$', 'hencky': r'volumetric strain  $-\ln J=\ln(V_0/V)$',
                   'lagrangian': r'volumetric strain  $\varepsilon_{vol}=1-V/V_0$'}[uni.strain_frame(cfg)])
    ax.set_title('Strain diagnostic: bold = applied (plates), solid = network $V_{Rg}$, dashed = network $V_{BB}$,\n'
                 'dotted = target, shaded = plateau window' + (', dash-dot = plates open (unload)' if any(L.get('U') for L in levels) else ''),
                 fontsize=15)
    ax.grid(alpha=0.3)
    smart_legend(ax, fontsize=10)
    return _save(fig, cfg, stem, levels[0]['lvl'] if len(levels) == 1 else None)


def fig_plates(cfg, R, L):
    """Plate pressures P = load / face area vs step: (a) the six plates (rolling means) and
    their mean with the auto plateau window, (b) log of the mean (relaxation view)."""
    PP = L.get('plates_raw', L.get('plates'))
    if PP is None:
        print('plate figure skipped (no plate_force file)')
        return None
    st = PP['step']
    fig, (axL, axG) = plt.subplots(1, 2, figsize=(17, 6), constrained_layout=True)
    fig.suptitle(f'Plate pressure histories ($P$ = compressive load / face area; area = {PP["area_mode"]})  |  {cfg.sim_name}',
                 fontsize=13, fontweight='bold')
    for f in PLATES:
        c, ls = PLATE_STYLE[f]
        axL.plot(st, rolling_mean(PP[f], cfg.roll_win), ls, color=c, lw=1.4, alpha=0.75, label=f'plate {f[0]}-{f[1:]}')
    Pm = rolling_mean(PP['mean'], cfg.roll_win)
    axL.plot(st, PP['mean'], '-', color='k', lw=0.8, alpha=0.25)
    axL.plot(st, Pm, '-', color='k', lw=2.8, label=f'mean of the six (rolling {cfg.roll_win})')
    if 'plates' in L and 'plates_raw' in L:
        axL.plot(L['plates']['step'], L['plates']['mean'], '-', color=WONG['orange'], lw=1.6, alpha=0.9, label='mean, LMP block-avg')
    if np.isfinite(R.get('P_ref', np.nan)):
        axL.axhline(R['P_ref'], color='0.4', ls=':', lw=1.4, label=fr"reference preload $P_{{\rm ref}}={sig(R['P_ref'])}$")
    pos = Pm > 0
    axG.plot(st[pos], np.log(Pm[pos]), '-', color='k', lw=2.6, label=f'$\\ln$ mean (rolling {cfg.roll_win})')
    for ax in (axL, axG):
        if 'PF' in L:
            ax.axvspan(L['PF']['step0'], float(st[-1]), color=WONG['green'], alpha=0.10, label='plateau window (auto)')
        ax.set_xlabel('time step')
        ax.grid(alpha=0.3)
    axL.axhline(0, color='k', ls='--', lw=0.8, alpha=0.4)
    axL.set_ylabel(r'$P = N/A$  (LJ / $\sigma^2$)')
    axL.set_title('(a) plate pressures')
    axG.set_ylabel(r'$\ln P$')
    axG.set_title('(b) log mean plate pressure (relaxation view)')
    smart_legend(axL, fontsize=11)
    smart_legend(axG, fontsize=12)
    if 'PF' in L:
        p = L['PF']
        annotate_box(axL, f"plateau $\\langle P\\rangle$ = {fmt_val_unc(p['mean'], 0.5 * (p['hi'] - p['lo']))}\n"
                          f"last {p['frac']:.0%}, n={p['n']}, $s$={p['s']:.1f}", loc='upper right', fontsize=12)
    return _save(fig, cfg, 'plate_pressure_history', L['lvl'])


def _pt(ax, x, D, key, marker, color, ms, label, hollow=False):
    kw = dict(mfc='none', alpha=0.7, lw=1.5, capsize=5) if hollow else dict(lw=2.5, capsize=8)
    ax.errorbar([x], [D[key]], yerr=[[D[key] - D[key + '_lo']], [D[key + '_hi'] - D[key]]], fmt=marker, ms=ms,
                color=color, label=label, **kw)


def fig_K(cfg, R, L):
    """Bulk modulus, two panes (the layout of uniaxial.fig_M).
    (a) diagnostic: the network K from each profile axis and their mean, the plate K, and the
        absolute stress / eps_vol values (hollow) with the eps_vol = 0 readings each subtracts;
    (b) presentation: the two K estimates alone, with their CIs."""
    if not L.get('eps_ok', True):
        print(f"K figure skipped: toe level (strain {L['eps']:+.4f} not resolved above zero, K undefined)")
        return None
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(15, 6), constrained_layout=True)
    ci = int(cfg.ci_level * 100)
    sub = bool(cfg.K_SUBTRACT_REF)
    fig.suptitle('Bulk modulus' + (_vf(cfg, ' (increment from $\\varepsilon_{vol}=0$)') if sub else '') + '   |   ' + cfg.RUN_ID
                 + _vf(cfg, f"   |   $\\varepsilon_{{vol}} = {sig(L['eps'])}$ ({L.get('eps_src', cfg.K_STRAIN)})"), fontsize=14, fontweight='bold')
    axs = [a for a in cfg.AXES if a in L['ax']]
    has_p = 'K_pl' in L
    # ---- (a) diagnostic ---------------------------------------------------------
    for k, a in enumerate(axs):
        _pt(axA, -0.30 + 0.15 * k, L['ax'][a], 'K', 'o', AX_COLOR[a], 9, f"profile along {a}:  $K = {sig(L['ax'][a]['K'])}$", hollow=False)
    _pt(axA, 0.0 + 0.15 * len(axs) - 0.30, L, 'K_net', 'o', 'k', 13,
        f"network (mean)  $K = {sig(L['K_net'])}$\n{ci}% CI [{sig(L['K_net_lo'])}, {sig(L['K_net_hi'])}]")
    axA.axhline(L['K_net'], color='k', ls='--', lw=1.2, alpha=0.5)
    if sub:
        _pt(axA, 0.45, L, 'K_net_abs', 'o', 'k', 10,
            _vf(cfg, f"absolute $\\mathit{{\\Pi}}/\\varepsilon = {sig(L['K_net_abs'])}$\n(ref $\\mathit{{\\Pi}} = {L['K_net_ref']:+.4f}$ subtracted)"), hollow=True)
    if has_p:
        _pt(axA, 1.0, L, 'K_pl', 's', WONG['vermillion'], 13,
            f"plates  $K = {sig(L['K_pl'])}$\n{ci}% CI [{sig(L['K_pl_lo'])}, {sig(L['K_pl_hi'])}]"
            + ('\n(absolute: no $P_{\\rm ref}$ file)' if (sub and L['K_pl_ref'] != 'measured') else ''))
        axA.axhline(L['K_pl'], color=WONG['vermillion'], ls='--', lw=1.2, alpha=0.5)
        if sub and L['K_pl_ref'] == 'measured':
            _pt(axA, 1.15, L, 'K_pl_abs', 's', WONG['vermillion'], 10,
                _vf(cfg, f"absolute $P/\\varepsilon = {sig(L['K_pl_abs'])}$\n(ref $P = {L['P_ref']:+.4f}$ subtracted)"), hollow=True)
    axA.set_xticks([0, 1])
    axA.set_xticklabels([r'network' + '\n' + _vf(cfg, r"$(\langle\mathit{\Pi}\rangle_{\rm int}-\mathit{\Pi}_{\rm ref})/\varepsilon_{vol}$"),
                         r'plates' + '\n' + _vf(cfg, r'$(\bar P-\bar P_{\rm ref})/\varepsilon_{vol}$')] if sub else
                        [_vf(cfg, r"network ($\langle\mathit{\Pi}\rangle_{\rm int}/\varepsilon_{vol}$)"), _vf(cfg, r'plates ($\bar P/\varepsilon_{vol}$)')],
                        fontsize=13)
    axA.set_ylabel(r'$K$  (LJ units)')
    axA.set_title('(a) per profile axis, and the absolute values (hollow)', fontsize=13)
    axA.set_xlim(-0.6, 1.6)
    axA.grid(axis='y', alpha=0.3)
    smart_legend(axA, fontsize=10)
    # ---- (b) presentation -------------------------------------------------------
    _pt(axB, 0, L, 'K_net', 'o', WONG['blue'], 14,
        f"network  $K = {sig(L['K_net'])}$\n{ci}% CI [{sig(L['K_net_lo'])}, {sig(L['K_net_hi'])}]")
    axB.axhline(L['K_net'], color=WONG['blue'], ls='--', lw=1.2, alpha=0.5)
    if has_p:
        _pt(axB, 1, L, 'K_pl', 's', WONG['vermillion'], 14,
            f"plates  $K = {sig(L['K_pl'])}$\n{ci}% CI [{sig(L['K_pl_lo'])}, {sig(L['K_pl_hi'])}]")
        axB.axhline(L['K_pl'], color=WONG['vermillion'], ls='--', lw=1.2, alpha=0.5)
    axB.set_xticks([0, 1])
    axB.set_xticklabels([r'network' + '\n' + _vf(cfg, r"$\Delta\langle\mathit{\Pi}\rangle_{\rm int}/\varepsilon_{vol}$"),
                         r'plates' + '\n' + _vf(cfg, r'$\Delta\bar P/\varepsilon_{vol}$')] if sub else
                        [_vf(cfg, r"network ($\langle\mathit{\Pi}\rangle_{\rm int}/\varepsilon_{vol}$)"), _vf(cfg, r'plates ($\bar P/\varepsilon_{vol}$)')],
                        fontsize=16)
    axB.set_ylabel(r'$K$  (LJ units)')
    axB.set_title('(b) bulk modulus, two independent estimates', fontsize=13)
    axB.set_xlim(-0.5, 1.5)
    axB.grid(axis='y', alpha=0.3)
    smart_legend(axB, fontsize=13)
    return _save(fig, cfg, 'K_comparison', L['lvl'])


def fig_isotropy(cfg, R, L):
    """Is the loading isotropic?  (a) the increment of each normal network-stress component
    from its reference, per profile axis (equal bars = no deviator; their mean is the Pi
    increment); (b) the six plate pressure increments.  Replaces the anisotropy-ratio and G
    figures of the uniaxial notebooks: under isotropic compression the deviator is zero by
    symmetry, so there is no G in this measurement -- a deviator here is a loading defect."""
    axs = [a for a in cfg.AXES if a in L['ax']]
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(16, 6), constrained_layout=True)
    fig.suptitle(_vf(cfg, f"Isotropy of the response   |   {cfg.RUN_ID}   |   $\\varepsilon_{{vol}} = {sig(L['eps'])}$"), fontsize=14, fontweight='bold')
    w = 0.8 / max(len(axs), 1)
    comps = ('xx', 'yy', 'zz')
    for k, a in enumerate(axs):
        v = [L['ax'][a]['dsig'][c] for c in comps]
        axA.bar(np.arange(3) + (k - 0.5 * (len(axs) - 1)) * w, v, w * 0.9, color=AX_COLOR[a], alpha=0.85, label=f'profile along {a}')
        m = float(np.mean(v))
        axA.plot([-0.5, 2.5], [m, m], ':', color=AX_COLOR[a], lw=1.4)
    axA.set_xticks(range(3))
    axA.set_xticklabels([r"$\Delta\sigma'_{%s}$" % c for c in comps], fontsize=16)
    axA.axhline(0, color='k', lw=0.8, alpha=0.5)
    axA.set_ylabel(r"$\langle\sigma'_{ii}\rangle_{\rm int}-\sigma'_{ii,\rm ref}$  (LJ)")
    axA.set_title(r"(a) network-stress increments (dotted: their mean $=\Delta\mathit{\Pi}$)", fontsize=13)
    axA.grid(axis='y', alpha=0.3)
    smart_legend(axA, fontsize=11)
    annotate_box(axA, f"largest deviator = {sig(L['dev_max'])}\n= {L['dev_rel']:.1%} of $\\Delta\\mathit{{\\Pi}}$", loc='lower right', fontsize=12)
    if 'P_face' in L:
        ref = R.get('P_ref_face', {f: 0.0 for f in PLATES}) if cfg.K_SUBTRACT_REF else {f: 0.0 for f in PLATES}
        v = [L['P_face'][f] - ref[f] for f in PLATES]
        axB.bar(range(6), v, 0.7, color=[PLATE_STYLE[f][0] for f in PLATES], alpha=0.85)
        m = float(np.mean(v))
        axB.axhline(m, color='k', ls=':', lw=1.4, label=fr'mean $=\Delta\bar P={sig(m)}$')
        axB.set_xticks(range(6))
        axB.set_xticklabels([f'{f[0]}-{f[1:]}' for f in PLATES], fontsize=14)
        axB.axhline(0, color='k', lw=0.8, alpha=0.5)
        smart_legend(axB, fontsize=12)
    else:
        axB.text(0.5, 0.5, 'no plate_force file', ha='center', va='center', transform=axB.transAxes)
    axB.set_ylabel(r'$P_{\rm plate}-P_{\rm plate,ref}$  (LJ)' if cfg.K_SUBTRACT_REF else r'$P_{\rm plate}$  (LJ)')
    axB.set_title('(b) plate pressure increments, plate by plate', fontsize=13)
    axB.grid(axis='y', alpha=0.3)
    return _save(fig, cfg, 'isotropy_check', L['lvl'])


def fig_solvent_expelled(cfg, R, L):
    """Dropped 2026-10-11: with solvent-transparent plates the expelled solvent stays in the same bath and the
    wet pistons do not move, so A*dz reads ~0 regardless of the strain.  Kept as a stub for old notebooks."""
    print("solvent-expelled figure dropped (2026-10-11): the six plates are solvent-transparent, the wet pistons do not "
          "move when the gel is compressed -- the bath check (fig_wet_pistons) is the meaningful wet-piston figure")
    return None

def _ref_err(v, ci):
    """yerr of a typed reference modulus from its (lo, hi) interval; None when no interval is given."""
    if ci is None:
        return None
    return [[max(float(v) - float(ci[0]), 0.0)], [max(float(ci[1]) - float(v), 0.0)]]


def fig_closure(cfg, R, L):
    """K next to the uniaxial M (cfg.M_REF): G = (3/4)(M - K); with an unload also kappa = D_m / K and D_c = (M/K) D_m."""
    if not L.get('eps_ok', True):
        print(f"closure figure skipped: toe level (strain {L['eps']:+.4f} not resolved above zero, K undefined)")
        return None
    if cfg.M_REF is None:
        print('closure figure skipped (set M_REF in the Config to the M of the uniaxial notebook)')
        return None
    fig, ax = plt.subplots(figsize=(9, 6), constrained_layout=True)
    M = float(cfg.M_REF)
    _pt(ax, 0, L, 'K_net', 'o', WONG['blue'], 13, f"$K$ (network) = {sig(L['K_net'])}")
    if 'K_pl' in L:
        _pt(ax, 0.2, L, 'K_pl', 's', WONG['vermillion'], 11, f"$K$ (plates) = {sig(L['K_pl'])}")
    ax.errorbar([1], [M], yerr=_ref_err(M, cfg.M_REF_CI), fmt='D', ms=12, color='k', capsize=6, label=f'$M$ (uniaxial, M_REF) = {sig(M)}')
    _pt(ax, 2, L, 'G_from_MK', '^', WONG['green'], 13, fr"$G=\frac{{3}}{{4}}(M-K)$ = {sig(L['G_from_MK'])}")
    if cfg.G_REF is not None:
        ax.errorbar([2.2], [float(cfg.G_REF)], yerr=_ref_err(cfg.G_REF, cfg.G_REF_CI), fmt='v', ms=11, mfc='none', color=WONG['green'], capsize=6,
                    label=f'$G$ (G_REF) = {sig(float(cfg.G_REF))}')
    ax.axhline(0, color='k', lw=0.8, alpha=0.5)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(['$K$', '$M$', '$G$'], fontsize=16)
    ax.set_ylabel('modulus  (LJ units)')
    ax.set_title(_vf(cfg, f"Closure $M = K + \\frac{{4}}{{3}}G$   |   {cfg.RUN_ID}   |   $\\varepsilon_{{vol}}={sig(L['eps'])}$")
                 + (f"\n$\\kappa=D_m/K$ = {sig(L['kappa'])},   confined $D_c=(M/K)\\,D_m$ = {sig(L['Dc_from_Dm'])}" if 'Dc_from_Dm' in L else ''), fontsize=14)
    ax.set_xlim(-0.5, 2.7)
    ax.grid(axis='y', alpha=0.3)
    smart_legend(ax, fontsize=12)
    return _save(fig, cfg, 'moduli_closure', L['lvl'])


# ===========================================================================
#  8. FIGURES -- SWEEP
# ===========================================================================
def level_handles(levels, ref=False):
    vt = VOL_TEX[levels[0].get('strain_frame', 'lagrangian')] if levels else VOL_TEX['lagrangian']    # the levels' own frame
    h = [Line2D([0], [0], color=level_color(i), lw=3, label=f'${vt}={L["eps"]:.3f}$') for i, L in enumerate(levels)]
    if ref:
        h.insert(0, Line2D([0], [0], color='k', ls='--', lw=2, label=f'reference (${vt}=0$)'))    # VOL_TEX
    return h


def fig_plates_sweep(cfg, R, levels):
    fig, (axP, axG) = plt.subplots(1, 2, figsize=(18, 6), constrained_layout=True)
    fig.suptitle(f'Mean plate pressure histories, all levels  |  {cfg.sim_name}', fontsize=13, fontweight='bold')
    for i, L in enumerate(levels):
        PP = L.get('plates_raw', L.get('plates'))
        if PP is None:
            continue
        col = level_color(i)
        st, Pm = PP['step'], rolling_mean(PP['mean'], cfg.roll_win)
        axP.plot(st, PP['mean'], '-', color=col, lw=0.8, alpha=0.20)
        axP.plot(st, Pm, '-', color=col, lw=2.4, alpha=0.95)
        pos = Pm > 0
        axG.plot(st[pos], np.log(Pm[pos]), '-', color=col, lw=2.4, alpha=0.95)
        if 'PF' in L:
            axP.axvspan(L['PF']['step0'], float(st[-1]), color=col, alpha=0.06)
            axP.axhline(L['PF']['mean'], color=col, ls=':', lw=1.2, alpha=0.7)
    axP.axhline(0, color='k', ls='--', lw=0.8, alpha=0.4)
    axP.set_xlabel('time step')
    axP.set_ylabel(r'$\bar P$ = mean of the six $N/A$  (LJ / $\sigma^2$)')
    axP.set_title('(a) mean plate pressure (rolling mean; dotted = plateau)')
    axG.set_xlabel('time step')
    axG.set_ylabel(r'$\ln \bar P$')
    axG.set_title('(b) log mean plate pressure (relaxation view)')
    for ax in (axP, axG):
        ax.grid(alpha=0.3)
        smart_legend(ax, handles=level_handles(levels), fontsize=11)
    return _save(fig, cfg, 'sweep_plate_pressure_history')


def _usable(levels):
    """Levels with a defined K (strain resolved above zero, see load_level), in order of strain."""
    return sorted((L for L in levels if L.get('eps_ok', True)), key=lambda L: L['eps'])


def _ser(ax, e, Ls, key, marker, color, label, hollow=False, dx=0.0):
    v = np.array([L[key] for L in Ls])
    lo = np.array([L[key + '_lo'] for L in Ls])
    hi = np.array([L[key + '_hi'] for L in Ls])
    kw = dict(mfc='none', alpha=0.7, lw=1.5, ms=8, capsize=4, ls=':') if hollow else dict(lw=2, ms=10, capsize=6, ls='-')
    ax.errorbar(np.asarray(e) + dx, v, yerr=[v - lo, hi - v], fmt=marker, color=color, label=label, **kw)


def fig_K_sweep(cfg, R, levels):
    """Bulk modulus vs volumetric strain, two panes (the layout of uniaxial.fig_M_sweep):
    (a) diagnostic (per profile axis + the absolute values, hollow), (b) presentation.
    Toe levels (K undefined) are left out."""
    levels = _usable(levels)
    if not levels:
        print('K sweep figure skipped (no level has a defined K)')
        return None
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(16, 6), constrained_layout=True)
    sub = bool(cfg.K_SUBTRACT_REF)
    fig.suptitle('Bulk modulus across the sweep' + (_vf(cfg, ' (increment from $\\varepsilon_{vol}=0$)') if sub else '') + '   |   ' + cfg.sim_name,
                 fontsize=13, fontweight='bold')
    eps = np.array([L['eps'] for L in levels])
    hp = [L for L in levels if 'K_pl' in L]
    ep = np.array([L['eps'] for L in hp])
    for a in cfg.AXES:
        Ls = [L for L in levels if a in L['ax']]
        if Ls:
            e = np.array([L['eps'] for L in Ls])
            v = np.array([L['ax'][a]['K'] for L in Ls])
            axA.plot(e, v, 'o--', color=AX_COLOR[a], ms=6, lw=1.2, alpha=0.8, label=f'profile along {a}')
    _ser(axA, eps, levels, 'K_net', 'o', 'k', 'network (mean of the axes)')
    if sub:
        _ser(axA, eps, levels, 'K_net_abs', 'o', 'k', _vf(cfg, r'network, absolute $\langle\mathit{\Pi}\rangle_{\rm int}/\varepsilon_{vol}$'), hollow=True, dx=0.002)
    if hp:
        _ser(axA, ep, hp, 'K_pl', 's', WONG['vermillion'], 'plates')
        if sub and all(L['K_pl_ref'] == 'measured' for L in hp):
            _ser(axA, ep, hp, 'K_pl_abs', 's', WONG['vermillion'], _vf(cfg, r'plates, absolute $\bar P/\varepsilon_{vol}$'), hollow=True, dx=-0.002)
    if sub:
        txt = _vf(cfg, f"$\\varepsilon_{{vol}}=0$ readings subtracted:\n  $\\mathit{{\\Pi}}_{{\\rm ref}} = {R['Pi_ref']:+.4f}$")
        if np.isfinite(R.get('P_ref', np.nan)):
            txt += f"\n  $\\bar P_{{\\rm ref}} = {R['P_ref']:+.4f}$"
        annotate_box(axA, txt, loc='lower right', fontsize=11)
    axA.set_title('(a) per profile axis, and the absolute values (hollow)', fontsize=13)
    _ser(axB, eps, levels, 'K_net', 'o', WONG['blue'], _vf(cfg, r"network  $\Delta\langle\mathit{\Pi}\rangle_{\rm int}/\varepsilon_{vol}$"))
    if hp:
        _ser(axB, ep, hp, 'K_pl', 's', WONG['vermillion'], _vf(cfg, r'plates  $\Delta\bar P/\varepsilon_{vol}$'))
    for key, col in (('net', WONG['blue']), ('pl', WONG['vermillion'])):
        Fz = K_zero_fit(cfg, R, levels, key)
        if Fz is not None:
            uni.draw_zero_fit(axB, Fz, col, sym='K')
            print(f"  zero-strain limit, {'network' if key == 'net' else 'plates'}: " + uni.zero_fit_text(Fz, 'K'))
    axB.set_title('(b) secant bulk modulus per level, two independent estimates; dotted: quadratic fit of the first levels,\nhollow: its zero-strain value', fontsize=13)
    for ax in (axA, axB):
        ax.set_xlabel(_vf(cfg, r'volumetric strain  $\varepsilon_{vol}$'))
        ax.set_ylabel(r'$K$  (LJ units)')
        ax.grid(alpha=0.3)
    smart_legend(axA, fontsize=10)
    smart_legend(axB, fontsize=13)
    return _save(fig, cfg, 'sweep_modulus')


def linear_run(e, s, tol=0.05, n_min=3):
    """Longest run of consecutive points (e, s sorted by e) that a free straight line fits with every
    residual within tol * (stress span of ALL the points).  Ties go to the straightest run; if no run
    of n_min points passes, the straightest run of n_min points is returned with ok=False.
    Returns dict(i0, i1, slope, icpt, score) with the run = indices i0..i1 inclusive.
    The tolerance is the same absolute stress for every run (2026-12-07).  Until then it was a
    fraction of each run's OWN stress span, which let a steep high-strain run pass with a residual
    that failed a small-strain run: on a stiffening curve the fit went to the last points."""
    e, s = np.asarray(e, float), np.asarray(s, float)
    n, best, fallback = len(e), None, None
    span = max(s.max() - s.min(), 1e-300) if n else 1.0
    for w in range(n, n_min - 1, -1):
        cands = []
        for i in range(0, n - w + 1):
            ee, ss = e[i:i + w], s[i:i + w]
            k, b = np.polyfit(ee, ss, 1)
            score = float(np.abs(ss - (k * ee + b)).max() / span)
            cands.append(dict(i0=i, i1=i + w - 1, slope=float(k), icpt=float(b), score=score, n=w, ok=score <= tol))
        good = [c for c in cands if c['ok']]
        if good:
            best = min(good, key=lambda c: c['score'])
            break
        if w == n_min:
            fallback = min(cands, key=lambda c: c['score'])
    return best if best is not None else fallback


def K_zero_fit(cfg, R, levels, key='net'):
    """uni.zero_strain_fit of the sweep's K (key 'net': interior Pi; 'pl': plates): a weighted line through the secants
    of the first cfg.ZERO_FIT_NPTS usable levels, read at zero volume strain.  Each level's half-width is its own K
    interval times its strain.  None with fewer than 3 usable levels or without the zero-strain reference."""
    if not cfg.K_SUBTRACT_REF:
        return None
    k = 'K_net' if key == 'net' else 'K_pl'
    Ls = [L for L in _usable(levels) if k in L and np.isfinite(L[k])]
    if len(Ls) < 3:
        return None
    e = np.array([L['eps'] for L in Ls])
    return uni.zero_strain_fit(e, np.array([L[k] for L in Ls]) * e, np.array([(L[k + '_hi'] - L[k + '_lo']) / 2 for L in Ls]) * e,
                               frame=uni.strain_frame(cfg), n_fit=getattr(cfg, 'ZERO_FIT_NPTS', 3), ci=cfg.ci_level)


def K_small_fit(cfg, R, levels):
    """The K line of fig_stress_strain_sweep (network series) with a 95 % interval (2026-12-08): the same
    points and the same rule (SS_FIT_MODE 'lead' | 'auto' | 'first'), and uni.fit_line_ci's half-width.
    A point's half-width is that of its interior stress with its strain half-width times the slope in
    quadrature; the eps_vol = 0 reading has no strain error.  Returns dict(K, lo, hi, half, half_meas,
    scale, n, e_lo, e_hi) or None."""
    Ls = sorted((L for L in levels if L.get('eps_ok', True)), key=lambda L: L['eps'])
    if not Ls:
        return None
    e = np.array([L['eps'] for L in Ls]); s = np.array([L['Pi_int'] for L in Ls])
    hs = np.array([L['Pi_half'] for L in Ls]); he = np.array([L.get('eps_half', 0.0) for L in Ls])
    mode = str(getattr(cfg, 'SS_FIT_MODE', 'auto')).lower()
    n_fit = None if cfg.SS_FIT_NPTS is None else int(max(1, cfg.SS_FIT_NPTS))
    s0 = R.get('Pi_ref', np.nan)
    if mode in ('auto', 'lead'):
        if np.isfinite(s0):
            e, s = np.r_[0.0, e], np.r_[s0, s]
            hs, he = np.r_[float(R.get('Pi_ref_half') or 0.0), hs], np.r_[0.0, he]
        if mode == 'lead':
            i0, i1 = 0, min(n_fit or len(e), len(e)) - 1
        else:
            run = linear_run(e, s, tol=cfg.SS_FIT_TOL, n_min=int(cfg.SS_FIT_NMIN))
            i0, i1 = run['i0'], run['i1']
        sl = slice(i0, i1 + 1)
        through = None
    else:
        sl, through = slice(0, n_fit), (float(s0) if np.isfinite(s0) else 0.0)
    k0 = uni.fit_line_ci(e[sl], s[sl], hs[sl], through=through, ci=cfg.ci_level)['slope']
    F = uni.fit_line_ci(e[sl], s[sl], np.hypot(hs[sl], k0 * he[sl]), through=through, ci=cfg.ci_level)
    F.update(K=F['slope'], e_lo=float(e[sl].min()), e_hi=float(e[sl].max()), mode=mode)
    return F


def fig_stress_strain_sweep(cfg, R, levels):
    """Pi and the mean plate pressure vs volumetric strain, INCLUDING each estimator's eps_vol = 0
    reading (hollow).  Toe levels are crossed out and never fitted.  The dotted line of each series
    is the K fit, drawn heavy over the fitted points and faint beyond them:
      SS_FIT_MODE 'auto'  -- free line through the longest collinear run (linear_run; the eps_vol = 0
                             reading is a candidate point).  K = slope (R['K_small_*']); the line's
                             intercept minus the eps_vol = 0 reading = zero-strain offset (R['ss_fit_*']).
      SS_FIT_MODE 'lead'  -- free line through the first SS_FIT_NPTS points, the eps_vol = 0 reading
                             counted as the first (2026-12-07); K and offset as in 'auto'.
      SS_FIT_MODE 'first' -- through-anchor slope of the first SS_FIT_NPTS levels with a defined K."""
    fig, ax = plt.subplots(figsize=(9, 6), constrained_layout=True)
    mode = str(getattr(cfg, 'SS_FIT_MODE', 'auto')).lower()
    lead = mode == 'lead'
    auto = mode in ('auto', 'lead')      # both are free fits whose candidate points include the eps_vol = 0 reading
    n_fit = None if cfg.SS_FIT_NPTS is None else int(max(1, cfg.SS_FIT_NPTS))
    fits = []

    def _series(e, s, err, color, marker, name, s0, err0, ok, key):
        # every level is drawn at its measured strain (toe levels included), in order of strain
        e, s, ok = np.asarray(e, float), np.asarray(s, float), np.asarray(ok, bool)
        o = np.argsort(e)
        err = [np.asarray(x, float)[o] for x in err]
        ax.errorbar(e[o], s[o], yerr=err, fmt=marker + '-', lw=2, ms=9, color=color, capsize=6, label=name)
        anchor = float(s0) if np.isfinite(s0) else 0.0
        if np.isfinite(s0):
            ax.errorbar([0.0], [s0], yerr=err0, fmt=marker, ms=9, mfc='none', color=color, capsize=6)
        if not ok.all():       # toe levels: crossed out (drawn, not fitted)
            ax.plot(e[~ok], s[~ok], 'x', ms=16, mew=2.5, color=color, zorder=5)
        o = o[ok[o]]           # the levels with a defined K, in order of strain
        if auto:
            # candidate points: the eps_vol = 0 reading (if measured) then the usable levels
            ec = np.concatenate([[0.0] if np.isfinite(s0) else [], e[o]])
            sc = np.concatenate([[s0] if np.isfinite(s0) else [], s[o]])
            if lead:               # free line through the first SS_FIT_NPTS candidate points
                w = min(n_fit or len(ec), len(ec))
                k_, b_ = np.polyfit(ec[:w], sc[:w], 1)
                span_ = max(sc.max() - sc.min(), 1e-300)
                run = dict(i0=0, i1=w - 1, slope=float(k_), icpt=float(b_), n=w, ok=True,
                           score=float(np.abs(sc[:w] - (k_ * ec[:w] + b_)).max() / span_))
            else:
                run = linear_run(ec, sc, tol=cfg.SS_FIT_TOL, n_min=int(cfg.SS_FIT_NMIN))
            slope, icpt = run['slope'], run['icpt']
            ef = ec[run['i0']:run['i1'] + 1]
            info = dict(run, n=len(ef), e_lo=float(ef.min()), e_hi=float(ef.max()), anchor_in=bool(run['i0'] == 0 and np.isfinite(s0)),
                        offset=float(icpt - anchor) if np.isfinite(s0) else np.nan, mode=mode)
            print(f"  stress-strain K fit ({name.split()[0]}): {'first' if lead else 'longest collinear run ='} {info['n']} of {len(ec)} points, eps {info['e_lo']:.4f}..{info['e_hi']:.4f}"
                f" (max residual {run['score']*100:.1f}% of the stress span of all the points, tolerance {cfg.SS_FIT_TOL*100:.0f}%)"
                + ('' if run['ok'] else '  -- NO run passed the tolerance: straightest short run shown')
                + f";  slope K = {slope:.4f}, intercept {icpt:+.5f} = eps_vol=0 reading {anchor:+.5f} {icpt-anchor:+.5f}")
        else:
            ef, sf = e[o][:n_fit], s[o][:n_fit]
            slope, icpt = float(np.sum(ef * (sf - anchor)) / np.sum(ef ** 2)), anchor
            info = dict(n=len(ef), e_lo=0.0, e_hi=float(ef.max()), slope=slope, icpt=icpt, offset=0.0, ok=True, mode='first')
        lo, hi = min(info['e_lo'], 0.0) if info['n'] else 0.0, info['e_hi']
        xs = np.linspace(lo, hi, 20)
        ax.plot(xs, icpt + slope * xs, ls=':', lw=2.2, color=color, alpha=0.9)
        for a_, b_ in ((min(e.min(), 0.0) - 0.002, lo), (hi, max(e) * 1.05)):      # faint extension both ways
            if b_ > a_:
                xs = np.linspace(a_, b_, 10)
                ax.plot(xs, icpt + slope * xs, ls=':', lw=1.2, color=color, alpha=0.3)
        R['ss_fit_' + key] = info
        fits.append((name.split()[0], slope, info['n']))
        return slope

    eps = np.array([L['eps'] for L in levels])
    ok = np.array([L.get('eps_ok', True) for L in levels])
    exc = np.array([L.get('relax', {}).get('excess', 0.0) for L in levels])
    exc = np.where(np.isfinite(exc), exc, 0.0)
    sn = np.array([L['Pi_int'] for L in levels])
    hn = np.array([L['Pi_half'] for L in levels])
    R['K_small_net'] = _series(eps, sn, [hn + exc, hn], WONG['blue'], 'o', 'network $\\langle\\mathit{\\Pi}\\rangle_{\\rm int}$',
                               R['Pi_ref'], R['Pi_ref_half'], ok, 'net')
    hp = [L for L in levels if 'PF' in L]
    if hp:
        ep = np.array([L['eps'] for L in hp])
        Pp = np.array([L['PF']['mean'] for L in hp])
        ex = np.array([L.get('relax', {}).get('excess', 0.0) for L in hp])
        ex = np.where(np.isfinite(ex), ex, 0.0)
        pref = R.get('P_ref', np.nan)
        R['K_small_pl'] = _series(ep, Pp, [Pp - [L['PF']['lo'] for L in hp] + ex, [L['PF']['hi'] for L in hp] - Pp],
                                  WONG['vermillion'], 's', 'plates $\\bar P$', pref,
                                  (float(R['P_ref_hi'] - R['P_ref_lo']) / 2 if np.isfinite(pref) else None),
                                  [L.get('eps_ok', True) for L in hp], 'pl')
    ax.plot([], [], 'o', mfc='none', color='0.4', label=_vf(cfg, r'$\varepsilon_{vol}=0$ reading'))
    ax.plot([], [], ls=':', lw=2.2, color='0.4', label=('linear-regime fit (slope = $K$)' if auto else 'small-strain fit through it (slope = $K$)'))
    if not ok.all():
        ax.plot([], [], 'x', ms=10, mew=2.5, color='0.4', label='toe level, not fitted')
    npts = int(ok.sum()) + 1
    ax.set_title('Plateau stress vs volumetric strain:  ' +
                 ',  '.join(f"$K_{{\\rm {n[:4]}}}\\approx{sig(s)}$ ({k} pts)" for n, s, k in fits)
                 + (f"  --  free fit of the first {min(n_fit or npts, npts)} of the {npts} points" if lead else f"  --  longest collinear run of the {npts} points" if auto else _vf(cfg, "  --  small-strain slopes through $\\varepsilon_{vol}=0$"))
                 + '\n' + cfg.sim_name, fontsize=12)
    ax.set_xlabel(_vf(cfg, r'volumetric strain  $\varepsilon_{vol}$'))
    ax.set_ylabel(r'plateau stress  (LJ)')
    ax.grid(alpha=0.3)
    ax.set_xlim(left=-0.01)
    smart_legend(ax, fontsize=12)
    return _save(fig, cfg, 'sweep_stress_strain')


def fig_isotropy_sweep(cfg, R, levels):
    """Deviator of the network-stress increment vs volumetric strain: each normal component
    minus the mean, per profile axis (0 = isotropic response)."""
    fig, ax = plt.subplots(figsize=(10, 6), constrained_layout=True)
    eps = np.array([L['eps'] for L in levels])
    for a in cfg.AXES:
        Ls = [L for L in levels if a in L['ax']]
        if not Ls:
            continue
        e = np.array([L['eps'] for L in Ls])
        for c, ls in (('xx', '-'), ('yy', '--'), ('zz', ':')):
            ax.plot(e, [L['ax'][a]['dev'][c] for L in Ls], ls, marker='o', ms=5, lw=1.6, color=AX_COLOR[a])
    ax.plot(eps, [L['Pi_int'] - (L['K_net_ref'] if cfg.K_SUBTRACT_REF else 0.0) for L in levels], '-', color='0.6', lw=3, alpha=0.5)
    ax.axhline(0, color='k', lw=0.8, alpha=0.5)
    h = [Line2D([0], [0], color=AX_COLOR[a], lw=3, label=f'profile along {a}') for a in cfg.AXES]
    h += [Line2D([0], [0], color='0.3', ls=ls, lw=2, label=r"$\Delta\sigma'_{%s}-\Delta\mathit{\Pi}$" % c)
          for c, ls in (('xx', '-'), ('yy', '--'), ('zz', ':'))]
    h += [Line2D([0], [0], color='0.6', lw=3, alpha=0.5, label=r'$\Delta\mathit{\Pi}$ (scale)')]
    ax.set_xlabel(_vf(cfg, r'volumetric strain  $\varepsilon_{vol}$'))
    ax.set_ylabel(r'network-stress deviator  (LJ)')
    ax.set_title('Isotropy of the response across the sweep (0 = no deviator)', fontsize=15)
    ax.grid(alpha=0.3)
    smart_legend(ax, handles=h, fontsize=11)
    return _save(fig, cfg, 'sweep_isotropy')


def closure_table(cfg, R, levels, rec):
    """The closure M = K + 4G/3 as ONE comparison of measured stresses (2026-12-07): the mean network
    stress increment dPi of each uniaxial level (record, eps_vol = eps) against the isotropic sweep's
    dPi(eps_vol) = Pi_int - Pi_ref read at the same volumetric strain (piecewise-linear between the
    two bracketing isotropic points, the eps_vol = 0 point included; no extrapolation).
    Uncertainty of the difference, all 95 % half-widths in quadrature: the uniaxial dPi, the two
    bracketing isotropic increments (interpolation weights), the two strains times the local
    slope, and the chord error of interpolating a curved line.  Returns one dict per uniaxial level inside the isotropic strain range."""
    Ls = _usable(levels)
    e = np.array([0.0] + [L['eps'] for L in Ls])
    eh = np.array([0.0] + [L.get('eps_half', 0.0) for L in Ls])
    r0 = float(R.get('Pi_ref_half') or 0.0)
    d = np.array([0.0] + [L['Pi_int'] - R['Pi_ref'] for L in Ls])
    dh = np.array([0.0] + [np.hypot(L['Pi_half'], r0) for L in Ls])
    out = []
    for r in rec['levels']:
        if r.get('dPi') is None or not np.isfinite(r['dPi']) or not (e[0] < r['eps'] <= e[-1]):
            continue
        k = int(np.searchsorted(e, r['eps']))            # e[k-1] < eps <= e[k]
        w = (r['eps'] - e[k - 1]) / (e[k] - e[k - 1])
        slope = (d[k] - d[k - 1]) / (e[k] - e[k - 1])
        iso_v = d[k - 1] + w * (d[k] - d[k - 1])
        # chord error of the linear interpolation on a curved line: |f''| (x - a)(b - x) / 2, f'' from the change of
        # slope to the neighboring segments (the larger one)
        sl = np.diff(d) / np.diff(e)
        curv = max([abs(sl[m] - sl[m - 1]) / (0.5 * (e[m + 1] - e[m - 1])) for m in (k - 1, k) if 1 <= m < len(sl)] or [0.0])
        chord = 0.5 * curv * (r['eps'] - e[k - 1]) * (e[k] - r['eps'])
        iso_h = np.sqrt(((1 - w) * dh[k - 1]) ** 2 + (w * dh[k]) ** 2 + (slope * ((1 - w) * eh[k - 1] + w * eh[k])) ** 2 + chord ** 2)
        diff = r['dPi'] - iso_v
        half = float(np.sqrt(r['dPi_half'] ** 2 + iso_h ** 2 + (slope * r.get('eps_half', 0.0)) ** 2))
        out.append(dict(level=r['level'], eps=r['eps'], uni=r['dPi'], uni_half=r['dPi_half'], iso=float(iso_v), iso_half=float(iso_h),
                        diff=float(diff), half=half, ratio=float(r['dPi'] / iso_v) if iso_v else np.nan,
                        between=(float(e[k - 1]), float(e[k])), ok=bool(abs(diff) <= half)))
    return out


def load_G_record(cfg):
    """The shear record for the closure (cfg.G_RECORD or the newest), or None."""
    import json
    p = Path(cfg.G_RECORD) if cfg.G_RECORD else Path(cfg.base_dir) / 'raw_data' / 'simple_shear' / 'G_record_latest.json'
    if not p.exists():
        return None
    rec = json.loads(p.read_text())
    rec['path'] = str(p)
    return rec


def closure_three(cfg, T, rec, grec):
    """M = K + 4G/3 from three runs (2026-12-07): M of a uniaxial level, K of the isotropic sweep read
    at the same volumetric strain (closure_table's interpolated dPi / eps) and G of the shear level
    nearest in strain (network sigma'_xz / gamma), when |gamma - eps| <= cfg.G_MATCH_TOL.  The three
    come from separate runs, so their 95 % half-widths add in quadrature:
        half(M - K - 4G/3) = sqrt(h_M^2 + h_K^2 + (16/9) h_G^2),
    each h the larger side of the estimator's own interval (strain CIs are inside them)."""
    gl = [g for g in (grec or {}).get('levels', []) if g.get('G_net') is not None]
    by = {r['level']: r for r in rec['levels']}
    out = []
    for q in T:
        if not gl:
            break
        g = min(gl, key=lambda g: abs(g['gamma'] - q['eps']))
        if abs(g['gamma'] - q['eps']) > float(cfg.G_MATCH_TOL):
            continue
        r = by[q['level']]
        M, hM = r['M_net'], max(r['M_net'] - r['M_net_lo'], r['M_net_hi'] - r['M_net'])
        K, hK = q['iso'] / q['eps'], q['iso_half'] / q['eps']
        G, hG = g['G_net'], max(g['G_net'] - g['G_net_lo'], g['G_net_hi'] - g['G_net'])
        rhs, hr = K + 4.0 * G / 3.0, float(np.hypot(hK, 4.0 * hG / 3.0))
        res, half = M - rhs, float(np.sqrt(hM ** 2 + hr ** 2))
        out.append(dict(level=q['level'], eps=q['eps'], gamma=g['gamma'], M=M, M_half=hM, K=K, K_half=hK, G=G, G_half=hG,
                        rhs=rhs, rhs_half=hr, res=float(res), half=half, ok=bool(abs(res) <= half)))
    return out


def fig_closure_sweep(cfg, R, levels):
    """Closure M = K + 4G/3 between the isotropic sweep (K) and the uniaxial sweep (M, G), from measured
    quantities with their own CIs (2026-12-07).  Reads the uniaxial record (cfg.M_RECORD, else
    flow_data_local/raw_data/uniaxial_compression/M_record_latest.json; uniaxial.save_M_record).
      (a) mean network stress increment dPi vs volumetric strain, both decks -- the closure itself:
          in uniaxial strain dPi/eps = M - 4G/3, so the two curves coincide if the closure holds.
          Nothing is divided by a strain and no number of one run is combined with one of the other.
      (b) the moduli against volumetric strain: K (isotropic), K = dPi/eps of the uniaxial run, and
          the uniaxial M and G (context).  All are secants from each run's own eps = 0 reference.
          With a shear record (cfg.G_RECORD, else simple_shear/G_record_latest.json; shear.save_G_record)
          also the G measured in shear, at its gamma, and K (isotropic) + 4G/3 (shear) next to the M of
          the uniaxial level it is compared with (closure_three: three runs, three independent CIs).
    closure_table prints the comparison at each uniaxial level.  Before this date the figure drew
    G = (3/4)(M_REF - K) with M_REF one number typed into the Config (no uncertainty, one strain);
    that is drawn only when no record with the mean-stress columns is found."""
    levels = _usable(levels)
    if not levels:
        print('closure figure skipped (no level has a defined K)')
        return None
    rec = uni.load_M_record(cfg)
    if rec is not None and not uni.check_record_frame(cfg, rec, 'uniaxial record'):
        print('closure figure skipped: the uniaxial record and this sweep are in different strain frames')
        return None
    rows = [r for r in (rec or {}).get('levels', []) if r.get('dPi') is not None and np.isfinite(r['dPi'])]
    if not rows:
        print('closure: no uniaxial record with the mean-stress columns (rerun the save_M_record cell of uniaxial_compression_sweep.ipynb'
              + (f'; found {rec["path"]} without them)' if rec else '; none found)'))
        return _fig_closure_sweep_mref(cfg, R, levels)
    ci = int(cfg.ci_level * 100)
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(18, 6.5), constrained_layout=True)
    fig.suptitle(f"Closure $M = K + \\frac{{4}}{{3}}G$: isotropic sweep {cfg.RUN_ID} vs uniaxial sweep {rec.get('run_id', '?')}   ({ci}% CIs)",
                 fontsize=13, fontweight='bold')
    r0 = float(R.get('Pi_ref_half') or 0.0)
    e = np.array([L['eps'] for L in levels]); eh = np.array([L.get('eps_half', 0.0) for L in levels])
    d = np.array([L['Pi_int'] - R['Pi_ref'] for L in levels]); dh = np.array([np.hypot(L['Pi_half'], r0) for L in levels])
    ue = np.array([r['eps'] for r in rows]); ueh = np.array([r.get('eps_half', 0.0) for r in rows])
    ud = np.array([r['dPi'] for r in rows]); udh = np.array([r['dPi_half'] for r in rows])
    kw = dict(lw=2, ms=10, capsize=5)
    axA.errorbar(np.r_[0, e], np.r_[0, d], yerr=np.r_[0, dh], xerr=np.r_[0, eh], fmt='o-', color=WONG['blue'], label=r'isotropic:  $\Delta\mathit{\Pi}$ (interior, mean of the three axes)', **kw)
    axA.errorbar(np.r_[0, ue], np.r_[0, ud], yerr=np.r_[0, udh], xerr=np.r_[0, ueh], fmt='s-', color=WONG['vermillion'],
                 label=r"uniaxial:  $\frac{1}{3}(\Delta\sigma'_{zz}+\Delta\sigma'_{xx}+\Delta\sigma'_{yy})$", **kw)
    axA.set_xlabel(_vf(cfg, r'volumetric strain  $\varepsilon_{vol}$') + f'  (uniaxial: ${uni.eps_tex(cfg)}$)')
    axA.set_ylabel(r'mean network stress increment  (LJ)')
    axA.grid(alpha=0.3); smart_legend(axA, fontsize=11)

    _ser(axB, e, levels, 'K_net', 'o', WONG['blue'], '$K$ isotropic')
    ku = np.array([r['K_uni'] for r in rows])
    axB.errorbar(ue, ku, yerr=[ku - [r['K_uni_lo'] for r in rows], [r['K_uni_hi'] for r in rows] - ku], fmt='s-', color=WONG['vermillion'],
                 label=uni._den(cfg, r'$K$ uniaxial $= \Delta\mathit{\Pi}/\varepsilon$  ($= M - \frac{4}{3}G$)'), **kw)
    m = np.array([r['M_net'] for r in rows])
    axB.errorbar(ue, m, yerr=[m - [r['M_net_lo'] for r in rows], [r['M_net_hi'] for r in rows] - m], fmt='D:', color='k', mfc='none',
                 lw=1.5, ms=8, capsize=4, alpha=0.8, label='$M$ uniaxial (network)')
    for comp, mk in (('xx', '^'), ('yy', 'v')):
        gr = [r for r in rows if r.get('G_' + comp) is not None]
        if gr:
            g = np.array([r['G_' + comp] for r in gr])
            axB.errorbar([r['eps'] for r in gr], g, yerr=[g - [r[f'G_{comp}_lo'] for r in gr], [r[f'G_{comp}_hi'] for r in gr] - g], fmt=mk + ':',
                         color=WONG['green'], mfc='none', lw=1.5, ms=8, capsize=4, alpha=0.8, label=f"$G$ uniaxial, from {comp}")
    axB.set_xlabel(_vf(cfg, r'volumetric strain  $\varepsilon_{vol}$') + f'  (uniaxial: ${uni.eps_tex(cfg)}$)')
    axB.set_ylabel('secant modulus  (LJ units)')
    T = closure_table(cfg, R, levels, rec)
    R['closure'] = T
    grec = load_G_record(cfg)
    T3 = closure_three(cfg, T, rec, grec) if grec else []
    R['closure_three'] = T3
    gl = [g for g in (grec or {}).get('levels', []) if g.get('G_net') is not None]
    if gl:
        gg = np.array([g['G_net'] for g in gl])
        axB.errorbar([g['gamma'] for g in gl], gg, yerr=[gg - [g['G_net_lo'] for g in gl], [g['G_net_hi'] for g in gl] - gg],
                     xerr=[g.get('gamma_half', 0.0) for g in gl], fmt='D', color=WONG['green'], ms=10, lw=2, capsize=5,
                     label=r"$G$ shear deck, $\sigma'_{xz}/\gamma$  (at $\gamma$)")
    if T3:
        v = np.array([q['rhs'] for q in T3])
        axB.errorbar([q['eps'] + 0.004 for q in T3], v, yerr=[q['rhs_half'] for q in T3], fmt='*', color=WONG['reddishpurple'],
                     ms=16, lw=2, capsize=5, label=r'$K_{\rm isotropic}+\frac{4}{3}G_{\rm shear}$  (compare with $M$)')
    axB.grid(alpha=0.3); axB.set_ylim(bottom=0); smart_legend(axB, fontsize=11)

    print(f"closure M = K + 4G/3, as mean network stress increments at equal volumetric strain  (uniaxial record: {rec['path']})")
    print(f"  {'uniaxial level':>14s} {VOL_COL[uni.strain_frame(cfg)]:>8s} {'dPi uniaxial':>20s} {'dPi isotropic (interp.)':>26s} {'difference':>20s} {'ratio':>6s}")
    for q in T:
        print(f"  {q['level']:>14s} {q['eps']:8.4f} {q['uni']:10.5f} ± {q['uni_half']:.5f} {q['iso']:16.5f} ± {q['iso_half']:.5f} "
              f"{q['diff']:+10.5f} ± {q['half']:.5f} {q['ratio']:6.2f}   {'consistent' if q['ok'] else 'DIFFERENT'}"
              f"   (between {q['between'][0]:.3f} and {q['between'][1]:.3f})")
    skipped = [r['level'] for r in rows if r['level'] not in {q['level'] for q in T}]
    if skipped:
        print(f"  not compared (outside the isotropic strain range, no extrapolation): {', '.join(skipped)}")
    print(f"  ± = {ci}% half-widths in quadrature (uniaxial dPi; the two bracketing isotropic increments; both strains times the local slope; the chord error of the interpolation).")
    if T3:
        print(f"closure M = K + 4G/3 from three runs: M uniaxial, K isotropic at the same volume strain ({VOL_TXT[uni.strain_frame(cfg)]}), G shear deck ({grec.get('run_id', '?')}; record: {grec['path']})")
        print(f"  {'uniaxial level':>14s} {'eps':>7s} {'gamma':>7s} {'M':>17s} {'K':>17s} {'G (shear)':>17s} {'K + 4G/3':>17s} {'M - K - 4G/3':>19s}")
        for q in T3:
            print(f"  {q['level']:>14s} {q['eps']:7.4f} {q['gamma']:7.4f} {q['M']:8.4f} ± {q['M_half']:.4f} {q['K']:8.4f} ± {q['K_half']:.4f} "
                  f"{q['G']:8.4f} ± {q['G_half']:.4f} {q['rhs']:8.4f} ± {q['rhs_half']:.4f} {q['res']:+10.4f} ± {q['half']:.4f}   {'consistent' if q['ok'] else 'DIFFERENT'}")
        print(f"  three separate runs: half-widths in quadrature, sqrt(h_M^2 + h_K^2 + (16/9) h_G^2); a uniaxial level is paired with the shear level"
              f" nearest in strain, within G_MATCH_TOL = {cfg.G_MATCH_TOL:g}.")
    elif grec is None:
        print('  no shear record (run the save_G_record cell of a simple_shear notebook): the G measured in shear is not drawn')
    if rec.get('dataname') and rec['dataname'] != cfg.DATANAME:
        print(f"  NOTE: the two sweeps are different data files (uniaxial: {rec['dataname']}), each with its own seated eps = 0 reference;\n"
              f"        a difference is a statement about the pair, not about the closure alone.")
    return _save(fig, cfg, 'sweep_moduli_closure')


def _fig_closure_sweep_mref(cfg, R, levels):
    """The pre-2026-12-07 closure figure: G = (3/4)(M_REF - K) with M_REF a single Config number."""
    if cfg.M_REF is None:
        print('closure figure skipped (no uniaxial record and no M_REF in the Config)')
        return None
    fig, ax = plt.subplots(figsize=(9, 6), constrained_layout=True)
    eps = np.array([L['eps'] for L in levels])
    _ser(ax, eps, levels, 'K_net', 'o', WONG['blue'], '$K$ (network)')
    _ser(ax, eps, levels, 'G_from_MK', '^', WONG['green'], r'$G=\frac{3}{4}(M-K)$')
    ax.axhline(float(cfg.M_REF), color='k', ls='--', lw=1.5, label=f'$M$ (uniaxial, M_REF) = {sig(float(cfg.M_REF))}')
    if cfg.M_REF_CI is not None:
        ax.axhspan(float(cfg.M_REF_CI[0]), float(cfg.M_REF_CI[1]), color='k', alpha=0.10, lw=0)
    if cfg.G_REF is not None:
        ax.axhline(float(cfg.G_REF), color=WONG['green'], ls=':', lw=1.5, label=f'$G$ (G_REF) = {sig(float(cfg.G_REF))}')
        if cfg.G_REF_CI is not None:
            ax.axhspan(float(cfg.G_REF_CI[0]), float(cfg.G_REF_CI[1]), color=WONG['green'], alpha=0.12, lw=0)
    ax.set_xlabel(_vf(cfg, r'volumetric strain  $\varepsilon_{vol}$'))
    ax.set_ylabel('modulus  (LJ units)')
    ax.set_title(r'Closure $M = K + \frac{4}{3}G$ across the sweep (M_REF: one number, no uncertainty)', fontsize=13)
    ax.grid(alpha=0.3)
    smart_legend(ax, fontsize=12)
    return _save(fig, cfg, 'sweep_moduli_closure')


# ===========================================================================
#  9. SUMMARIES
# ===========================================================================
def print_summary(cfg, levels):
    """One line per level with the headline numbers."""
    ci = int(cfg.ci_level * 100)
    vt = VOL_TXT[uni.strain_frame(cfg)]
    how = f'K = increment from the zero-strain reference, over {vt}' if cfg.K_SUBTRACT_REF else f'K = absolute stress / ({vt})'
    print(f'\nSUMMARY  ({cfg.sim_name}; {ci}% CIs; {how}; STRAIN_FRAME = {uni.strain_frame(cfg)}; strain source = {cfg.K_STRAIN} (used: {", ".join(sorted(set(L.get("eps_src", cfg.K_STRAIN) for L in levels)))})'
          + ('; K lower bounds include delta_sys' if cfg.RELAX_SYS else '') + ')')
    print(f"{'level':>7s} {VOL_COL[uni.strain_frame(cfg)]:>8s} {('eps_Rg' if uni.strain_frame(cfg) == 'lagrangian' else '(Rg)'):>8s} {'K_net':>22s} {'K_net(Rg)':>10s} {'K_plates':>22s} {'dev/dPi':>8s} {'delta_sys':>10s}   "
          f"{'D_m(unload)':>22s} {'kappa=D_m/K':>11s}" + (f" {'G=3(M-K)/4':>11s} {'D_c=(M/K)D_m':>12s}" if cfg.M_REF is not None else ''))
    for L in levels:
        c = lambda v, lo, hi: f'{v:.4f} [{lo:.4f},{hi:.4f}]'      # noqa: E731
        kp = c(L['K_pl'], L['K_pl_lo'], L['K_pl_hi']) if 'K_pl' in L else 'n/a'
        ds = L.get('K_sys', 0.0)
        F = L.get('Dm')
        dm = (c(F['Dm'], F['Dm_lo'], F['Dm_hi']) + ('' if not _dm_warning(F) else ' !')) if F is not None else 'n/a'
        ka = f"{L['kappa']:11.4e}" if 'kappa' in L else f"{'n/a':>11s}"
        print(f"{L['eps_nominal']:7.3f} {L['eps']:8.4f} {L['strain'].get('rg', np.nan):8.4f} "
              f"{c(L['K_net'], L['K_net_lo'], L['K_net_hi']):>22s} {L.get('K_net_rg', np.nan):10.4f} {kp:>22s} {L['dev_rel']:8.1%} "
              f"{ds:10.4f}" + (' *' if ds > 0.5 * (L['K_net_hi'] - L['K_net']) else '  ')
              + f" {dm:>22s} {ka}"
              + (f" {L['G_from_MK']:11.4f}" if 'G_from_MK' in L else '')
              + (f" {L['Dc_from_Dm']:12.4f}" if 'Dc_from_Dm' in L else (f" {'n/a':>12s}" if cfg.M_REF is not None else ''))
              + ('' if L.get('eps_ok', True) else '   <- toe level: strain not resolved above zero, K undefined'))
    print(f"  level = the file tag (target 1 - V/V0);  {vt} = the K denominator ('{cfg.K_STRAIN}');  K_net(Rg) = the same stress increment over the network's own Rg strain")
    if cfg.RELAX_SYS:
        print(f'  delta_sys = (plate plateau - fitted tail asymptote) / ({vt});  * = larger than the K_net half-width')
    if any(L.get('Dm') is not None for L in levels):
        print('  D_m = diffusivity of the FREE re-swelling after the hold (deck Phase 2c; joint displacement-profile fit, bracket = 95 % noise (+) the range of the per-axis fits);'
              '  kappa = D_m / K_net' + (';  D_c = (M/K) D_m = the confined diffusivity a uniaxial hold would show' if cfg.M_REF is not None else ''))
        if any(L.get('Dm') is not None and _dm_warning(L['Dm']) for L in levels):
            print('  ! = flagged: the per-axis fits disagree by more than DM_AXIS_SPREAD or the profile blocks are longer than tau_1 -- not a measurement')
    elif cfg.DM_UNLOAD:
        print('  D_m / kappa: no unload files (the run had UNLOAD=0); the compression hold itself is not used for a diffusivity')
    for key in ('net', 'pl'):
        Fz = K_zero_fit(cfg, None, levels, key)
        if Fz is not None:
            print(f"  ZERO-STRAIN LIMIT, {'network' if key == 'net' else 'plates '}: " + uni.zero_fit_text(Fz, 'K'))


# ===========================================================================
#  10. UNLOAD: FREE RE-SWELLING OF THE CUBE  ->  D_m  (deck Phase 2c, 2026-10-28)
# ===========================================================================
# Convention.  In a uniaxial hold the solvent drains along one axis under lateral constraint
# and the dilatation diffuses with the CONFINED coefficient D_c = M / zeta (M = K + 4G/3 the
# longitudinal modulus, zeta the network-solvent friction).  Here the compressed cube is
# released on all six faces and re-swells freely; the volumetric response is set by the bulk
# modulus, so the diffusivity of the unconstrained problem is D_m = K / zeta = (K/M) D_c.
# (The Tanaka-Fillmore bulk equation keeps M in its diffusion term and lets K enter through the
# stress-free boundary; the D_m convention folds that into the coefficient.  Either way the
# number to compare with the uniaxial unloads is (K/M) D_c.)
#
# Model.  The plates leave at the drive speed, the faces are unloaded within a few tau, and
# the dilatation excess e - e_inf starts uniform (the compressed state) and obeys
# de/dt = D_m lap e with e = e_inf on the six faces: the separable product of three slab
# solutions.  The fraction of the initial excess still inside the cube at time t,
#     R(t) = M(t; L_x) M(t; L_y) M(t; L_z),
#     M(t; L) = sum_{k odd} 8/(k pi)^2 exp(-k^2 pi^2 D_m t / L^2),
# is what the TRUE volume and the interior osmotic-pressure excess follow.  The cumulative
# displacement along axis a relaxes toward its re-swollen plateau in cos(k pi zeta_a)
# (odd k; u = 0 at the center) at exp(-k^2 pi^2 D_m t / L_a^2) times the transverse factors
# M(t; L_b) M(t; L_c).  The fundamental (1,1,1) decays at tau_1 = L^2 / (3 pi^2 D_m) for a cube of
# edge L -- three times faster than a slab of the same thickness.  The lengths are the COMPRESSED
# Rg edges at the hold end (a plateau, where the Rg edge is exact; UNLOAD_L = 'hold'; 'ref' = the
# edges the level drove from; 'mean').  Time runs from the start of the retraction; the reference
# block is the first one after the plates have stopped (t_free, + DM_TRACE_SKIP).
#
# One estimator: the cumulative displacement profiles per axis and jointly, in the form of the uniaxial unload fit
# (uniaxial.fit_Dc_unload; ported 2026-11-28).  The data are the displacement since the block at which the plates
# stopped, of the atoms now in each bin, against their material coordinate zeta in the compressed gel; the model is
#     u_a(zeta, t) - u_a(zeta, t_free) = c(t) + sum_{k odd} A_k cos(k pi zeta) [E_k(t_free) - E_k(t)],
# E_k the decay above (transverse factors included), c(t) a free constant per block (the floating gel's COM drift)
# and ONE amplitude per mode.  Every block from t_free to the end of the re-swelling is fitted.  The joint fit is the
# headline; the per-axis fits give its range, and a level whose axes disagree by more than DM_AXIS_SPREAD, or whose
# profile blocks are longer than tau_1, is flagged as not a measurement.
# Until 2026-11-28 the data were the LAG behind the mean of the last quarter of the re-swelling, with a second,
# time-independent amplitude per mode and the last quarter left out of the fit.  On random_10b_cube10_iso_1 the three
# forms give 0.061 (lag), 0.068 (this one) and 0.054 (this one with a free offset per mode), each +-25-30 % at 95 %
# by a block bootstrap of its residuals: the first-mode signal there is 0.75-1.0 sigma against a thermal mode
# amplitude of 0.12-0.15 sigma (equipartition, sqrt(4 kT L / (pi^2 M A))), so the reference block alone carries a
# 15 % error.  The form matters little once the signal is several sigma.
# Removed the same day, with the uniaxial thickness-trace fits:
#   Rg edges, Rg volume strain -- an Rg edge is not the edge length during a transient.  To first
#     order dL_a,Rg/L_a = (1/V) integral of (3/2)(1 - 4 X_a^2/L_a^2) eps_aa dV: it weights the NORMAL
#     strain eps_aa (not the dilatation) by 1.5 at the mid-plane and 0 at the faces, so it lags the
#     true edge and does not follow 1 - R(t).  Fitted with R(t) it reads D_m low (a factor ~0.6 on a
#     synthetic cube under eps_aa = e/3, worse on short windows), and its free amplitude absorbs the
#     misfit.  No exact series exists for it without the elastic solution for each eps_aa.
#   interior Pi relaxation -- a handful of block means with a free offset and amplitude; it sat at
#     a search bound on the one run that has an unload.
def slab_remaining(t, D, L, n=40):
    """M(t; L): the fraction of a uniform initial excess still inside a slab of thickness L whose
    two faces are held at the final value, sum over odd k of 8/(k pi)^2 exp(-k^2 pi^2 D t / L^2)."""
    k = 2.0 * np.arange(1, n + 1) - 1.0
    t = np.clip(np.atleast_1d(np.asarray(t, float)), 0.0, None)[:, None]
    return (8.0 / (k * np.pi) ** 2 * np.exp(-(k * np.pi / L) ** 2 * D * t)).sum(axis=1)


def _search_D(resid_logD, bounds, xatol=1e-4):
    """bounded scalar minimization over log D; returns (D, at_bound)."""
    lo, hi = np.log(bounds[0]), np.log(bounds[1])
    r = minimize_scalar(resid_logD, bounds=(lo, hi), method='bounded', options=dict(xatol=xatol))
    D = float(np.exp(r.x))
    return D, bool(D <= bounds[0] * 1.02 or D >= bounds[1] / 1.02)


def load_unload(cfg, R, lvl, L, verbose=True):
    """The level's _u<lvl> files (deck Phase 2c) -> dict U, or None when the run had no unload.
    U holds the plate planes and the two times of the unload (t_retract: the loggers start with
    the retraction; t_free: the six plates have stopped), the strain table, the Rg and BB edge
    traces of the re-swelling with the compressed edges at the hold end (L_hold_*) and the
    edges the level drove from (L_start_*), the mean plate pressure, the cumulative
    displacement profiles and the Terzaghi-split stress stacks per axis (bath window outside
    the OPEN plates; interior = the hold's interior bins, inside the compressed gel and so
    inside the re-swelling one)."""
    say = print if verbose else (lambda *a, **k: None)
    fp, fs = cfg.path('plate_position', lvl, phase='u'), cfg.path('strain_vol', lvl, phase='u')
    if not (fp.exists() and fs.exists()):
        return None
    Pu, Su = read_table(fp), read_table(fs)
    if not Pu or not Su or len(Pu['step']) < 3:
        return None
    st = Pu['step']
    stopped = np.all([np.isclose(Pu[f], Pu[f][-1], atol=1e-6) for f in PLATES], axis=0)
    U = dict(lvl=lvl, phase='unload', plate_tab=Pu, strain_tab=Su, t_retract=float(st[0]),
             t_free=float(st[np.argmax(stopped)]), plane={f: float(Pu[f][-1]) for f in PLATES})
    U['gap'] = {a: U['plane'][a + 'hi'] - U['plane'][a + 'lo'] for a in 'xyz'}
    U['ts_end'] = float(Su['step'][-1])
    U['halt_ts'] = int(U['ts_end'] - cfg.plateau_frac * (U['ts_end'] - U['t_free']))
    # the level's own loggers start with its drive: the edges the level drove from are the rows before any plate moved
    Pl = read_table(cfg.path('plate_position', lvl))
    t_drive = float(Pl['step'][0]) if Pl else -np.inf
    if Pl:
        still = np.all([np.isclose(Pl[f], Pl[f][0], atol=1e-6) for f in PLATES], axis=0)
        t_drive = float(Pl['step'][np.argmin(still)]) if not still.all() else float(Pl['step'][-1])
    for key in ('rg', 'bb'):
        Au = uni.load2c(cfg.path(f'gel_dimensions_{key}', lvl, phase='u'), 4)
        Al = uni.load2c(cfg.path(f'gel_dimensions_{key}', lvl), 4)
        if Au is None or Al is None:
            continue
        U[f'{key}_step'], U[f'{key}_L'] = Au[:, 0], Au[:, 1:4]
        hold_rows = Al[Al[:, 0] >= L['halt_ts']] if np.any(Al[:, 0] >= L['halt_ts']) else Al[-3:]
        U[f'L_hold_{key}'] = np.median(hold_rows[:, 1:4], axis=0)      # the compressed edges (hold plateau)
        pre = Al[Al[:, 0] < t_drive] if np.any(Al[:, 0] < t_drive) else Al[:1]
        U[f'L_start_{key}'] = np.median(pre[:, 1:4], axis=0)            # the edges the level drove from
    F = read_table(cfg.path('plate_force_avg', lvl, phase='u'))
    if F:
        U['plates'] = plate_pressures(cfg, F, Pu)
    Wp = read_table(cfg.path('piston_position', lvl, phase='u'))
    feed_at = _at(_track(Wp, 'z_feed'), L.get('z_feed', R['z_feed']))
    perm_at = _at(_track(Wp, 'z_perm'), L.get('z_perm', R['z_perm']))
    U['disp'], U['ax'] = {}, {}
    for a in cfg.AXES:
        for kind in ('disp_cum_fine', 'disp_cum'):                   # the fine-cadence file when the run wrote one
            f = cfg.path(cfg.pname(kind, a), lvl, phase='u')
            if not f.exists():
                continue
            snaps = [sn for sn in uni.read_ave_chunk_file(f) if sn[1].shape[1] >= 4]
            if len(snaps) >= 3:
                nb = min(sn[1].shape[0] for sn in snaps)
                U['disp'][a] = dict(ts=np.array([sn[0] for sn in snaps], float), z=snaps[-1][1][:nb, 1], fine=kind.endswith('fine'),
                                    Nc=np.array([sn[1][:nb, 2] for sn in snaps]), u=np.array([sn[1][:nb, 3] for sn in snaps]))
                break
        if a not in R['ax'] or a not in L['ax']:
            continue
        stx = _stacks(cfg, a, lvl=lvl, phase='u')
        if not all(c in stx for c in COMPONENTS):
            continue
        Ra, La = R['ax'][a], L['ax'][a]
        z = Ra['z']
        n = min(len(stx[c]['ts']) for c in COMPONENTS)
        tsx = stx['zz']['ts'][:n]
        G = dict(lo=Ra['lo'], hi=Ra['hi'])
        rows = []
        for t in tsx:
            lim = _limits(cfg, a, G, perm_at(t), feed_at(t))
            m = bath_mask(cfg, z, U['plane'][a + 'lo'], U['plane'][a + 'hi'], *lim) & Ra['full']
            rows.append(m if m.any() else Ra['bw'])
        bw = np.array(rows, bool)
        for comp, Sx in stx.items():
            Rs = Ra['stress'][comp]
            sd_bin = Rs['sd_bin']
            if Rs['t'].shape[0] < 2 or not np.any(sd_bin > 0):
                sd_bin = np.full(len(z), float(np.nanstd(Sx['t'][-1][bw[-1]])))
            for k in ('p', 's', 't', 'ts'):
                Sx[k] = Sx[k][:n]
            Sx['net'], Sx['pore'], Sx['pore_half'], Sx['net_half'] = uni.terzaghi_split(Sx['t'], bw, sd_bin, cfg.ci_level)
        im = La['interior'] if La['interior'].sum() >= 3 else La['in_mem']
        Pn = uni._tr3(stx, 'net')
        U['ax'][a] = dict(axis=a, ts=tsx, stress=stx, bw=bw, interior=im, Pi=Pn,
                          Pi_series=np.array([np.nanmean(Pn[i][im]) for i in range(n)]),
                          Pi_ref=float(Ra['Pi_ref']), Pi_hold=float(La['Pi_int']))
    say(f"  unload files read: the plates stopped {(U['t_free'] - U['t_retract']) * cfg.dt_lj:.0f} tau after the retraction began;"
        f" re-swelling {(U['ts_end'] - U['t_free']) * cfg.dt_lj:.0f} tau;  open gaps x {U['gap']['x']:.2f} y {U['gap']['y']:.2f} z {U['gap']['z']:.2f}"
        + (f";  Rg edges at the hold end {' x '.join(f'{v:.1f}' for v in U['L_hold_rg'])}" if 'L_hold_rg' in U else '')
        + (f", before the drive {' x '.join(f'{v:.1f}' for v in U['L_start_rg'])}" if 'L_start_rg' in U else '')
        + f";  stress profiles along {', '.join(U['ax']) or 'none'}, displacement along {', '.join(U['disp']) or 'none'}"
        + (' (fine-cadence files)' if U['disp'] and all(d['fine'] for d in U['disp'].values()) else ''))
    return U


def fit_Dm_unload(cfg, R, L, U):
    """D_m of the free re-swelling (see the section comment): the cumulative displacement profiles along every profile
    axis against the free-cube modes, one fit per axis and one joint fit (the headline).  Returns a dict or None (no
    unload, no Rg edges for the series lengths, or no usable displacement profile)."""
    if U is None or 'rg_L' not in U:
        return None
    Lh, Ls = U['L_hold_rg'], U['L_start_rg']
    Lser = {'hold': Lh, 'ref': Ls, 'mean': 0.5 * (Lh + Ls)}.get(cfg.UNLOAD_L, Lh)
    L3 = tuple(float(v) for v in Lser)
    nt = int(cfg.DM_SERIES_TERMS)
    t0, tf = U['t_retract'], U['t_free']
    t_start = (tf - t0) * cfg.dt_lj + float(cfg.DM_TRACE_SKIP)
    out = dict(L3=L3, L_hold=Lh, L_start=Ls, L_mode=cfg.UNLOAD_L, t_retract=t0, t_free=tf, n_terms=nt,
               retract_T=(tf - t0) * cfg.dt_lj, hold_T=(U['ts_end'] - tf) * cfg.dt_lj, t_start=t_start)
    # ---- the cumulative displacement profiles, referenced to the block at which the plates stopped ----
    prof, fns, ss_tot = {}, {}, 0.0
    kk = 2.0 * np.arange(1, int(cfg.DM_N_MODES) + 1) - 1.0           # odd k: u = 0 at the center
    for a in [a for a in cfg.AXES if a in U['disp'] and a in L['ax']]:
        d = U['disp'][a]
        z = d['z']
        lo_c = L['plane'][a + 'lo'] + cfg.contact_gap                 # the compressed gel's face planes (hold end)
        hi_c = L['plane'][a + 'hi'] - cfg.contact_gap
        Lc = hi_c - lo_c
        ok = (d['Nc'].min(axis=0) > cfg.Ncount_min) & (z > lo_c + cfg.wall_margin) & (z < hi_c - cfg.wall_margin)
        if ok.sum() < len(kk) + 3:
            continue
        tb = (d['ts'] - t0) * cfg.dt_lj
        Wb = float(np.min(np.diff(d['ts']))) * cfg.dt_lj if len(d['ts']) > 1 else 0.0
        i0 = int(np.argmax(tb >= t_start - 1e-9)) if np.any(tb >= t_start - 1e-9) else -1   # the reference block: plates just stopped
        wb = np.arange(len(tb)) > i0
        if i0 < 0 or wb.sum() < 3:
            continue
        # Displacement since the reference block of the atoms NOW in each bin, and their material coordinate in the
        # compressed gel.  The files hold the cumulative displacement since eps_vol = 0 in fixed bins, so the atoms in
        # bin z at time t sat at z - y at the reference: y = u(z, t) - u_ref(z - y), two fixed-point passes (the drift
        # of the floating gel is several sigma; u_ref varies by ~0.02 per sigma).
        u_ref = d['u'][i0]
        y_all = d['u'] - u_ref[None, :]
        for _ in range(2):
            y_all = d['u'] - np.interp(z[None, :] - y_all, z, u_ref)
        Yb = y_all[wb][:, ok]                                          # (n_blocks, n_bins)
        zeta = (z[ok][None, :] - Yb - lo_c) / Lc                       # (n_blocks, n_bins) material coordinate
        ia = 'xyz'.index(a)
        La_, Lb, Lc2 = L3[ia], L3[(ia + 1) % 3], L3[(ia + 2) % 3]
        tfit = tb[wb]
        offs = np.linspace(-Wb, 0.0, 9) if Wb > 0 else np.array([0.0])
        nB, nz, nk = len(tfit), int(ok.sum()), len(kk)

        def decay(D, t=tfit, La_=La_, Lb=Lb, Lc2=Lc2, offs=offs):
            """(n_blocks, n_modes): each mode's decay factor averaged over the block window, transverse factors included."""
            tw = np.clip(np.atleast_1d(np.asarray(t, float))[:, None] + offs[None, :], 0.0, None)
            trans = (slab_remaining(tw.ravel(), D, Lb, nt) * slab_remaining(tw.ravel(), D, Lc2, nt)).reshape(tw.shape).mean(axis=1)
            return np.exp(-((kk * np.pi / La_) ** 2 * D)[None, None, :] * tw[:, :, None]).mean(axis=1) * trans[:, None]

        def growth(D, decay=decay, t_ref=float(tb[i0])):
            """(n_blocks, n_modes): what each mode has relaxed since the reference block, E_k(t_ref) - E_k(t)."""
            return decay(D, t=np.array([t_ref])) - decay(D)

        # A free constant per block (the floating gel's COM drift) is taken out exactly by centering every block and
        # every mode shape across the bins, which leaves n_modes unknowns whatever the number of blocks.
        S_ = np.cos(np.pi * zeta[:, :, None] * kk[None, None, :])     # (n_blocks, n_bins, n_modes)
        S0 = S_ - S_.mean(axis=1, keepdims=True)
        ym = Yb.mean(axis=1)

        def resid(D, Y=None, growth=growth, S0=S0, Yc0=Yb - ym[:, None], nB=nB, nk=nk, nz=nz):
            """(ss, amplitudes, model) at D; Y = another (n_blocks, n_bins) data set on the same design (bootstrap)."""
            yc = (Yc0 if Y is None else Y - Y.mean(axis=1, keepdims=True)).ravel()
            X = (growth(D)[:, None, :] * S0).reshape(nB * nz, nk)
            coef = np.linalg.lstsq(X, yc, rcond=None)[0]
            mod = X @ coef
            return float(np.sum((mod - yc) ** 2)), coef, mod.reshape(nB, nz)

        D, at_bound = _search_D(lambda lg, resid=resid: resid(np.exp(lg))[0], cfg.DM_BOUNDS)
        ss, coef, mc = resid(D)
        ss_t = float(np.sum((Yb - ym[:, None]) ** 2))
        # each block projected on the modes (a constant + the cosines): the data of the time view (fig_Dm_time)
        proj = np.array([np.linalg.lstsq(np.column_stack([np.ones(nz), S_[i]]), Yb[i], rcond=None)[0][1:] for i in range(nB)])
        consts = ym - np.einsum('bk,bk->b', growth(D) * coef, S_.mean(axis=1))
        prof[a] = dict(Dm=D, at_bound=at_bound, R2=float(1.0 - ss / ss_t) if ss_t > 0 else np.nan, amps=coef, consts=consts,
                       zeta=zeta, z=z[ok], t=tfit, t_ref=float(tb[i0]), y=Yb, model=mc + ym[:, None], L=La_, kk=kk, W=Wb,
                       lo_c=lo_c, Lc=Lc, n_blocks=nB, fine=bool(d.get('fine')), proj=proj, decay=decay, growth=growth,
                       resid=resid, S0=S0, Aj=lambda D_, f_=resid: f_(D_)[1],
                       rj=lambda D_, f_=resid, Y_=Yb - ym[:, None]: Y_ - f_(D_)[2], tau1_axis=1.0 / (D * np.pi ** 2 * (1 / La_ ** 2 + 1 / Lb ** 2 + 1 / Lc2 ** 2)))
        fns[a] = resid
        ss_tot += ss_t
    if not prof:
        return None
    Dj, atb = _search_D(lambda lg: sum(fn(np.exp(lg))[0] for fn in fns.values()), cfg.DM_BOUNDS)
    ssj = sum(fn(Dj)[0] for fn in fns.values())
    out['prof_joint'] = dict(Dm=Dj, at_bound=atb, R2=float(1.0 - ssj / ss_tot) if ss_tot > 0 else np.nan, axes=list(prof))
    out['prof'] = prof
    # headline = the joint fit.  Interval (2026-12-16): the residual bootstrap of the joint fit, the same resampled blocks on
    # all axes (+) the range of the per-axis fits.  The axes differ partly through that noise, so it is on the wide side.
    parts = [dict(shapes=list(Pa['S0']), r=list(Pa['rj'](Dj)), A=Pa['Aj'](Dj), dec=Pa['growth']) for Pa in prof.values()]
    noise = uni.bootstrap_D(parts, Dj, cfg.ci_level)
    per = np.array([Pa['Dm'] for Pa in prof.values()])
    out['Dm'], out['Dm_ax'] = Dj, (float(min(per.min(), Dj)), float(max(per.max(), Dj)))
    out['Dm_lo'], out['Dm_hi'] = uni.add_spread(Dj, noise, *out['Dm_ax'])
    out['Dm_noise'], out['boot_block'] = (noise['lo'], noise['hi']), noise['block']
    out['axis_spread'] = float(per.max() / per.min()) if per.min() > 0 else np.inf
    out['consistent'] = bool(len(per) > 1 and out['axis_spread'] <= float(cfg.DM_AXIS_SPREAD)
                             and not atb and not any(Pa['at_bound'] for Pa in prof.values()))
    Lm = float(np.mean(L3))
    out['tau1'] = Lm ** 2 / (3.0 * np.pi ** 2 * out['Dm'])
    out['n_tau1'] = out['hold_T'] / out['tau1']
    out['block_T'] = float(np.mean([Pa['W'] for Pa in prof.values()]))
    return out


def _dm_warning(F):
    """One line when the D_m of the level should not be read as a measurement, else ''."""
    w = []
    if not F.get('consistent', True):
        w.append(f"the per-axis fits disagree by a factor {F['axis_spread']:.1f}" if np.isfinite(F['axis_spread']) else 'a per-axis fit failed')
    if F['block_T'] > F['tau1']:
        w.append(f"the profile blocks ({F['block_T']:.0f} tau) are longer than tau_1 ({F['tau1']:.0f} tau)")
    return ('NOT A MEASUREMENT: ' + ';  '.join(w)) if w else ''


def _dm_profile_panel(ax, Pa, a, norm, cmap, n_max=14):
    """One axis of the D_m fit on `ax`: the displacement since the plates stopped over the series length, against the
    material coordinate of the compressed gel, one curve per block (dots = data, line = the cos(k pi zeta) model, each
    block's free constant removed), colored by time.  At most n_max blocks, evenly spaced in log time."""
    tf = Pa['t']
    show = np.arange(len(tf))
    if len(tf) > n_max:
        show = np.unique(np.round(np.geomspace(1, len(tf), n_max)).astype(int) - 1)
    for i in show:
        ti, row, mrow, c0 = tf[i], Pa['y'][i], Pa['model'][i], Pa['consts'][i]
        c = cmap(norm(ti))
        ax.plot(Pa['zeta'][i], (row - c0) / Pa['L'], 'o', color=c, ms=3.5, alpha=0.5)
        ax.plot(Pa['zeta'][i], (mrow - c0) / Pa['L'], '-', color=c, lw=1.4)
    ax.axhline(0, color='k', lw=0.8, alpha=0.5)
    ax.set(xlabel=fr'$\zeta$ along {a} (compressed gel)',
           ylabel=fr'$[u_{a}(t)-u_{a}(t_{{\rm free}})]/L_{a}$', xlim=(0, 1))
    ax.grid(alpha=0.3)


def fig_Dm(cfg, R, L):
    """The free re-swelling after the hold (deck Phase 2c) and its D_m: the displacement since the plates stopped,
    u(zeta, t) - u(zeta, t_free), along each axis with the cos(k pi zeta) model, and the numbers."""
    F = L.get('Dm')
    if F is None:
        print('D_m figure skipped (no unload displacement profiles for this level)')
        return None
    axs_ = list(cfg.AXES[:3])
    fig = plt.figure(figsize=(6.2 * len(axs_) + 6.0, 6.6), constrained_layout=True)
    gs = fig.add_gridspec(1, len(axs_) + 1, width_ratios=[1.0] * len(axs_) + [0.95])
    warn = _dm_warning(F)
    fig.suptitle(f"Free re-swelling after the hold (level _c{L['lvl']}, files _u{L['lvl']}):  $D_m$ = {sig(F['Dm'])} $\\sigma^2/\\tau$ "
                 f"[{sig(F['Dm_lo'])}, {sig(F['Dm_hi'])}] (joint profile fit; per axis {sig(F['Dm_ax'][0])} to {sig(F['Dm_ax'][1])}),  $\\tau_1 = L^2/(3\\pi^2 D_m)$ = {F['tau1']:.0f} $\\tau$"
                 f"   |   {cfg.sim_name}" + (f"\n{warn}" if warn else ''), fontsize=13, fontweight='bold', color=WONG['vermillion'] if warn else 'k')
    cmap = plt.cm.viridis
    tf_all = np.concatenate([Pa['t'] for Pa in F['prof'].values()])
    norm = Normalize(vmin=tf_all.min(), vmax=tf_all.max())
    panels = []
    for j, a in enumerate(axs_):
        ax = fig.add_subplot(gs[0, j])
        panels.append(ax)
        Pa = F['prof'].get(a)
        if Pa is None:
            ax.text(0.5, 0.5, f'no displacement profile along {a}', transform=ax.transAxes, ha='center', va='center', fontsize=12)
            ax.set_axis_off()
            continue
        _dm_profile_panel(ax, Pa, a, norm, cmap)
        ax.set_title(fr'({"abc"[j]}) along {a}:  $D_m$ = {sig(Pa["Dm"])},  $R^2$ = {sig(Pa["R2"])}', fontsize=12, color=AX_COLOR[a])
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    fig.colorbar(sm, ax=panels, pad=0.01, shrink=0.9, label=r'$t$ since the retraction ($\tau$)')
    axC = fig.add_subplot(gs[0, -1])
    axC.axis('off')
    lines = [f"series lengths ({F['L_mode']} edges): " + ' x '.join(f'{v:.1f}' for v in F['L3']),
             f"retraction {F['retract_T']:.0f} tau, then {F['hold_T']:.0f} tau free",
             f"profile blocks: {F['block_T']:.0f} tau each" + (f" ({max(Pa['n_blocks'] for Pa in F['prof'].values())} fitted, 14 drawn)"
                                                                if max(Pa['n_blocks'] for Pa in F['prof'].values()) > 14 else ''),
             '',
             f"D_m (joint)  = {F['Dm']:.4f}   R^2 {F['prof_joint']['R2']:.3f}"]
    lines += [f"D_m (along {a}) = {Pa['Dm']:.4f}   R^2 {Pa['R2']:.3f}" + ('  <- bound' if Pa['at_bound'] else '') for a, Pa in F['prof'].items()]
    lines += ['', f"tau_1 = L^2/(3 pi^2 D_m) = {F['tau1']:.0f} tau",
              f"re-swelling recorded = {F['n_tau1']:.1f} tau_1", '',
              f"K_network (hold) = {L['K_net']:.4f}",
              f"kappa = D_m / K  = {L['kappa']:.4e}" if 'kappa' in L else '']
    if 'Dc_from_Dm' in L:
        lines.append(f"D_c = (M/K) D_m  = {L['Dc_from_Dm']:.4f}")
    axC.text(0.0, 1.0, '\n'.join(lines), transform=axC.transAxes, va='top', ha='left', fontsize=11, family='monospace')
    axC.set_title(f"({'abcd'[len(axs_)]}) the numbers", fontsize=12)
    return _save(fig, cfg, 'Dm_reswelling_fit', L['lvl'])


def fig_Dm_time(cfg, R, L):
    """The profile fit of fig_Dm against TIME: each fitted block's profile projected on the cosine modes gives one
    amplitude per mode; the first mode's (dots) against the fit, A_1 [E_1(t_free) - E_1(t)] (line), one panel per
    axis, residuals underneath.  Same data and same fit as fig_Dm -- a second view of it, not a second estimate."""
    F = L.get('Dm')
    if F is None:
        print('D_m time view skipped (no unload displacement profiles for this level)')
        return None
    axs_ = [a for a in cfg.AXES[:3] if a in F['prof']]
    fig, axes = plt.subplots(2, len(axs_), figsize=(6.4 * len(axs_), 7.6), sharex='col', squeeze=False, constrained_layout=True,
                             gridspec_kw=dict(height_ratios=[3, 1.25]))
    warn = _dm_warning(F)
    for j, a in enumerate(axs_):
        Pa = F['prof'][a]
        ax, axr = axes[0, j], axes[1, j]
        t = Pa['t']
        dat = Pa['proj'][:, 0]
        mod = Pa['amps'][0] * Pa['growth'](Pa['Dm'])[:, 0]
        ax.plot(t, dat, 'o', color=AX_COLOR[a], ms=6 if len(t) < 60 else 3, alpha=0.8, label='each block projected on the modes, $a_1(t)$')
        ax.plot(t, mod, '-', color='k', lw=2.0, label=fr'fit: $D_m$ = {sig(Pa["Dm"])}')
        axr.plot(t, dat - mod, 'o', color=AX_COLOR[a], ms=5)
        axr.axhline(0.0, color='k', lw=0.8)
        ax.axvline(F['retract_T'], color='0.4', ls='-.', lw=1.0, label='plates stopped')
        ax.set_title(fr'({"abc"[j]}) along {a}: first mode,  $\tau_1$ = {Pa["tau1_axis"]:.0f} $\tau$ at this $D_m$,  blocks {Pa["W"]:.0f} $\tau$',
                     fontsize=12, color=AX_COLOR[a])
        ax.set_ylabel(r'first mode of $u(t)-u(t_{\rm free})$  ($\sigma$)' if j == 0 else '')
        axr.set_ylabel(r'data $-$ fit' if j == 0 else '')
        axr.set_xlabel(r'$t$ since the retraction began  ($\tau$)')
        ax.grid(alpha=0.3); axr.grid(alpha=0.3)
        ax.legend(fontsize=9, loc='best')
    fig.suptitle(f"Re-swelling profile fit against time, level _c{L['lvl']}  |  {cfg.sim_name}\n"
                 f"joint $D_m$ = {sig(F['Dm'])} [{sig(F['Dm_lo'])}, {sig(F['Dm_hi'])}], per axis {sig(F['Dm_ax'][0])} to {sig(F['Dm_ax'][1])}" + (f"\n{warn}" if warn else ''),
                 fontsize=12, fontweight='bold', color=WONG['vermillion'] if warn else 'k')
    return _save(fig, cfg, 'Dm_reswelling_time', L['lvl'])


def fig_Dm_sweep(cfg, R, levels):
    """(a) D_m vs volumetric strain: the joint displacement-profile fit (filled; bar = noise (+) the range of the per-axis fits,
    hollow where the level is flagged), the per-axis fits as small crosses; (b) kappa = D_m / K per level."""
    hd = [L for L in _usable(levels) if L.get('Dm') is not None]
    if not hd:
        print('D_m sweep figure skipped (no level has unload displacement profiles)')
        return None
    fig, (axD, axK) = plt.subplots(1, 2, figsize=(16, 6), constrained_layout=True)
    eps = np.array([L['eps'] for L in hd])
    Dm = np.array([L['Dm']['Dm'] for L in hd])
    lo = np.array([L['Dm']['Dm_lo'] for L in hd])
    hi = np.array([L['Dm']['Dm_hi'] for L in hd])
    good = np.array([not _dm_warning(L['Dm']) for L in hd])
    axD.errorbar(eps, Dm, yerr=[np.clip(Dm - lo, 0, None), np.clip(hi - Dm, 0, None)], fmt='-', color='k', lw=1.6, capsize=5)
    axD.plot(eps[good], Dm[good], 'o', color='k', ms=9, label='joint displacement-profile fit (bar: 95 % noise and the spread of the axes)')
    if (~good).any():
        axD.plot(eps[~good], Dm[~good], 'o', color='k', mfc='white', ms=9, label='flagged: axes disagree or blocks longer than $\\tau_1$')
    for a in cfg.AXES[:3]:
        pts = [(L['eps'], L['Dm']['prof'][a]['Dm']) for L in hd if a in L['Dm']['prof']]
        if pts:
            e_, d_ = zip(*pts)
            axD.plot(e_, d_, 'x', color=AX_COLOR[a], ms=8, mew=1.8, label=f'along {a}')
    axD.set_yscale('log')
    axD.set_xlabel(_vf(cfg, r'volumetric strain  $\varepsilon_{vol}$ (of the compression the gel re-swells from)'))
    axD.set_ylabel(r'$D_m$  ($\sigma^2/\tau$)')
    axD.set_title(r'(a) $D_m$ of the free re-swelling vs the strain released', fontsize=14)
    axD.grid(alpha=0.3)
    smart_legend(axD, fontsize=11)
    ka = np.array([L.get('kappa', np.nan) for L in hd])
    klo = np.array([L.get('kappa_lo', np.nan) for L in hd])
    khi = np.array([L.get('kappa_hi', np.nan) for L in hd])
    axK.errorbar(eps, ka, yerr=[np.clip(ka - klo, 0, None), np.clip(khi - ka, 0, None)], fmt='s-', color=WONG['green'], lw=2, ms=9, capsize=5,
                 label=r'$\kappa = D_m / K_{\rm network}$ (bar: the $D_m$ and $K$ intervals)')
    axK.set_xlabel(_vf(cfg, r'volumetric strain  $\varepsilon_{vol}$'))
    axK.set_ylabel(r'$\kappa = D_m/K$  ($\sigma^4/(\epsilon\,\tau)$)')
    axK.set_title(r'(b) mobility $\kappa$ from the same run', fontsize=14)
    axK.grid(alpha=0.3)
    smart_legend(axK, fontsize=11)
    return _save(fig, cfg, 'sweep_Dm')



def fig_Dm_profiles_sweep(cfg, R, levels):
    """The data behind every D_m of fig_Dm_sweep: one row per level, one panel per profile axis, the displacement
    profiles of the free re-swelling since the plates stopped with the cos(k pi zeta) fit (the panels of fig_Dm).
    The counterpart of the per-level panels of uni.fig_Dc_sweep."""
    hd = [L for L in _usable(levels) if L.get('Dm') is not None]
    if not hd:
        print('D_m profile figure skipped (no level has unload displacement profiles)')
        return None
    axs_ = list(cfg.AXES[:3])
    fig, axes = plt.subplots(len(hd), len(axs_), figsize=(6.6 * len(axs_) + 1.2, 5.4 * len(hd) + 0.8), squeeze=False,
                             constrained_layout=True)
    fig.suptitle(f'Free re-swelling displacement profiles and the $D_m$ fit, every level (unload, files _u<level>)  |  {cfg.sim_name}',
                 fontsize=13, fontweight='bold')
    cmap = plt.cm.viridis
    for i, L in enumerate(hd):
        F = L['Dm']
        tf_all = np.concatenate([Pa['t'] for Pa in F['prof'].values()])
        norm = Normalize(vmin=tf_all.min(), vmax=tf_all.max())
        warn = _dm_warning(F)
        for j, a in enumerate(axs_):
            ax = axes[i, j]
            Pa = F['prof'].get(a)
            if Pa is None:
                ax.text(0.5, 0.5, f'no displacement profile along {a}', transform=ax.transAxes, ha='center', va='center', fontsize=12)
                ax.set_axis_off()
                continue
            _dm_profile_panel(ax, Pa, a, norm, cmap)
            ax.set_title(_vf(cfg, fr"$\varepsilon_{{vol}}$ = {sig(L['eps'])} (_c{L['lvl']}), along {a}:  $D_m$ = {sig(Pa['Dm'])},  $R^2$ = {sig(Pa['R2'])}")
                         + ('  (bound)' if Pa['at_bound'] else ''), fontsize=12, color=AX_COLOR[a])
        sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
        sm.set_array([])
        fig.colorbar(sm, ax=list(axes[i]), pad=0.01, shrink=0.9).set_label(
            fr"$t$ since the retraction ($\tau$)" + '\n' + fr"joint $D_m$ = {sig(F['Dm'])}" + ('\nFLAGGED' if warn else ''),
            fontsize=12, color=WONG['vermillion'] if warn else 'k')
        if warn:
            print(f"  _c{L['lvl']}: {warn}")
    return _save(fig, cfg, 'sweep_Dm_profiles')


def fig_Dm_time_sweep(cfg, R, levels):
    """The same fits against TIME, every level overlaid (color = level), one column per profile axis: the first-mode
    amplitude of each block's profile (dots) and the fit A_1 [E_1(t_free) - E_1(t)] (line); residuals underneath.
    A second view of the fits of fig_Dm_profiles_sweep, not a second estimate (fig_Dm_time for one level)."""
    hd = [L for L in _usable(levels) if L.get('Dm') is not None]
    if not hd:
        print('D_m time view skipped (no level has unload displacement profiles)')
        return None
    axs_ = [a for a in cfg.AXES[:3] if any(a in L['Dm']['prof'] for L in hd)]
    fig, axes = plt.subplots(2, len(axs_), figsize=(6.6 * len(axs_), 7.8), sharex='col', squeeze=False, constrained_layout=True,
                             gridspec_kw=dict(height_ratios=[3, 1.25]))
    for j, a in enumerate(axs_):
        ax, axr = axes[0, j], axes[1, j]
        for L in hd:
            Pa = L['Dm']['prof'].get(a)
            if Pa is None:
                continue
            col = level_color(levels.index(L))
            t, dat = Pa['t'], Pa['proj'][:, 0]
            mod = Pa['amps'][0] * Pa['growth'](Pa['Dm'])[:, 0]
            ax.plot(t, dat, 'o', color=col, ms=5 if len(t) < 60 else 2.5, alpha=0.6)
            ax.plot(t, mod, '-', color=col, lw=2.0,
                    label=_vf(cfg, fr"$\varepsilon_{{vol}}$ = {sig(L['eps'])}:  $D_m$ = {sig(Pa['Dm'])},  $\tau_1$ = {Pa['tau1_axis']:.0f} $\tau$"))
            axr.plot(t, dat - mod, 'o', color=col, ms=4 if len(t) < 60 else 2.5, alpha=0.6)
        axr.axhline(0.0, color='k', lw=0.8)
        ax.set_title(fr'({"abc"[j]}) along {a}: first mode', fontsize=13, color=AX_COLOR[a])
        ax.set_ylabel(r'first mode of $u(t)-u(t_{\rm free})$  ($\sigma$)' if j == 0 else '')
        axr.set_ylabel(r'data $-$ fit' if j == 0 else '')
        axr.set_xlabel(r'$t$ since the retraction began  ($\tau$)')
        ax.grid(alpha=0.3); axr.grid(alpha=0.3)
        ax.legend(fontsize=10, loc='best')
    fig.suptitle(f'Re-swelling profile fits against time, every level (dots = each block projected on the modes, line = the fit)\n'
                 f'{cfg.sim_name}', fontsize=12, fontweight='bold')
    return _save(fig, cfg, 'sweep_Dm_time')

# ===========================================================================
#  11. NETWORK ANISOTROPY
# ===========================================================================
def _ratio_series(La, ref=False):
    """sigma'_ii(t) / Pi(t) in the interior of one axis view (ref=True: increments from the
    eps_vol = 0 reference over the Pi increment) -> {comp: series}."""
    im = La['interior'] if La['interior'].sum() >= 3 else La['in_mem']
    n = len(La['Pi'])
    Pi = np.array([np.nanmean(La['Pi'][i][im]) for i in range(n)])
    p0 = float(np.mean([La['stress'][c]['ref_net'] for c in COMPONENTS]))
    out = {}
    for c in COMPONENTS:
        S = La['stress'][c]
        sv = np.array([np.nanmean(S['net'][i][im]) for i in range(n)])
        with np.errstate(invalid='ignore', divide='ignore'):
            out[c] = (sv - S['ref_net']) / (Pi - p0) if ref else sv / Pi
    return out


def fig_ratio(cfg, R, L):
    """Network-stress anisotropy over the hold, per profile axis: (a) sigma'_ii / Pi in the gel
    interior (absolute; 1 = isotropic), (b) the increments from the eps_vol = 0 reference,
    Delta sigma'_ii / Delta Pi (the uniaxial ratio figure's convention).  Shaded = plateau."""
    axs = [a for a in cfg.AXES if a in L['ax']]
    if not axs:
        print('anisotropy figure skipped (no profiles)')
        return None
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(18, 6), constrained_layout=True)
    fig.suptitle(_vf(cfg, f"Network-stress anisotropy over the hold   |   {cfg.RUN_ID}   |   $\\varepsilon_{{vol}}={sig(L['eps'])}$"),
                 fontsize=14, fontweight='bold')
    ls = {'xx': '-', 'yy': '--', 'zz': ':'}
    for ax, ref in ((axA, False), (axB, True)):
        vals = []
        for a in axs:
            La = L['ax'][a]
            ts = La['stress']['zz']['ts']
            r = _ratio_series(La, ref)
            for c in COMPONENTS:
                ax.plot(ts, r[c], ls[c], color=AX_COLOR[a], lw=1.8, marker='o', ms=3.5, alpha=0.9)
                vals.append(r[c])
        ax.axvspan(L['halt_ts'], float(L['ts'][-1]), color=WONG['green'], alpha=0.10)
        ax.axhline(1.0, color='k', ls=':', lw=1.0, alpha=0.6)
        ax.set_xlabel('time step')
        ax.grid(alpha=0.3)
        h = [Line2D([0], [0], color=AX_COLOR[a], lw=3, label=f'profile along {a}') for a in axs]
        h += [Line2D([0], [0], color='0.3', ls=ls[c], lw=2,
                     label=(r"$\Delta\sigma'_{%s}/\Delta\mathit{\Pi}$" if ref else r"$\sigma'_{%s}/\mathit{\Pi}$") % c) for c in COMPONENTS]
        robust_ylim(ax, vals, pad=0.3, qlo=2, qhi=98, include_zero=False)
        smart_legend(ax, handles=h, fontsize=11)
    axA.set_ylabel(r"$\langle\sigma'_{ii}\rangle_{\rm int}/\langle\mathit{\Pi}\rangle_{\rm int}$")
    axA.set_title('(a) absolute (1 = isotropic network stress)', fontsize=13)
    axB.set_ylabel(r"$\Delta\langle\sigma'_{ii}\rangle_{\rm int}/\Delta\langle\mathit{\Pi}\rangle_{\rm int}$")
    axB.set_title(_vf(cfg, r'(b) increments from $\varepsilon_{vol}=0$ (the response to the plates)'), fontsize=13)
    return _save(fig, cfg, 'network_stress_ratio', L['lvl'])


def fig_ratio_sweep(cfg, R, levels):
    """Delta sigma'_ii / Delta Pi over the hold along cfg.AXES[0], every level (color = level)."""
    a0 = cfg.AXES[0]
    Ls = [L for L in levels if a0 in L['ax']]
    if not Ls:
        print('anisotropy sweep figure skipped (no profiles)')
        return None
    fig, ax = plt.subplots(figsize=(11, 6), constrained_layout=True)
    ls = {'xx': '-', 'yy': '--', 'zz': ':'}
    vals = []
    for L in Ls:
        i = levels.index(L)
        r = _ratio_series(L['ax'][a0], True)
        ts = L['ax'][a0]['stress']['zz']['ts']
        for c in COMPONENTS:
            ax.plot(ts, r[c], ls[c], color=level_color(i), lw=1.8, marker='o', ms=3.5, alpha=0.9)
            vals.append(r[c])
    ax.axhline(1.0, color='k', ls=':', lw=1.0, alpha=0.6)
    robust_ylim(ax, vals, pad=0.3, qlo=2, qhi=98, include_zero=False)
    h = level_handles(levels) + [Line2D([0], [0], color='0.3', ls=ls[c], lw=2, label=r"$\Delta\sigma'_{%s}/\Delta\mathit{\Pi}$" % c)
                                 for c in COMPONENTS]
    ax.set_xlabel('time step')
    ax.set_ylabel(r"$\Delta\langle\sigma'_{ii}\rangle_{\rm int}/\Delta\langle\mathit{\Pi}\rangle_{\rm int}$")
    ax.set_title(_vf(cfg, f'Network-stress anisotropy (increments from $\\varepsilon_{{vol}}=0$) along {a0}, all levels'), fontsize=15)
    ax.grid(alpha=0.3)
    smart_legend(ax, handles=h, fontsize=11)
    return _save(fig, cfg, 'sweep_network_stress_ratio')


def whole_run_file(cfg, name):
    """The stem-tagged whole-run file <name>_<DATANAME>_<INTERACTION>_<nsteps>.dat (its tag is
    the batch NSTEPS, not a hold length): the newest match in DATA_DIR, or None."""
    import re as _re
    pat = _re.compile(rf'^{_re.escape(name)}_{_re.escape(cfg.DATANAME)}_{_re.escape(cfg.INTERACTION)}_(\d+)\.dat$')
    hits = [f for f in cfg.DATA_DIR.glob(f'{name}_*.dat') if pat.match(f.name) and f.stat().st_size > 0]
    return max(hits, key=lambda f: f.stat().st_mtime) if hits else None


def read_stress_aniso(path):
    """stress_aniso file (slab_with_support, the uniaxial decks, isotropic_compression): TimeStep
    sig_p_xx sig_p_yy sig_p_zz P_xx P_yy P_zz -> dict of columns, or None."""
    if path is None or not Path(path).exists():
        return None
    A = uni.load2c(path, 4)
    if A is None:
        return None
    out = dict(step=A[:, 0], xx=A[:, 1], yy=A[:, 2], zz=A[:, 3])
    with np.errstate(invalid='ignore', divide='ignore'):
        out['xx/zz'], out['yy/zz'] = out['xx'] / out['zz'], out['yy'] / out['zz']
    return out


def fig_anisotropy_run(cfg, R, levels=None, swell_file=None):
    """Whole-run polymer partial-stress anisotropy sig_p,xx/sig_p,zz and sig_p,yy/sig_p,zz from
    the stress_aniso file the deck writes from step 0 (settle, seating, reference, every level);
    the levels' holds are shaded.  `swell_file` = the stress_aniso file of the slab_with_support
    run that produced the input (free swelling of the isolated gel): drawn in a first panel so
    the swelling anisotropy and the compression anisotropy stand side by side."""
    run = read_stress_aniso(whole_run_file(cfg, 'stress_aniso'))
    sw = read_stress_aniso(swell_file) if swell_file else None
    if run is None and sw is None:
        print('anisotropy-run figure skipped (no stress_aniso file; sync it or set swell_file)')
        return None
    panels = ([('free swelling (slab_with_support): ' + Path(swell_file).name, sw, False)] if sw is not None else []) \
        + ([('isotropic_compression run (shaded: the holds)', run, True)] if run is not None else [])
    fig, axes = plt.subplots(1, len(panels), figsize=(10 * len(panels), 6), constrained_layout=True, squeeze=False)
    for k, (ax, (title, D, mark)) in enumerate(zip(axes[0], panels)):
        ax.plot(D['step'], D['xx/zz'], '-', marker='o', ms=4, color=WONG['blue'], lw=2, label=r'$\sigma_{p,xx}/\sigma_{p,zz}$')
        ax.plot(D['step'], D['yy/zz'], '--', marker='s', ms=4, color=WONG['vermillion'], lw=2, label=r'$\sigma_{p,yy}/\sigma_{p,zz}$')
        if mark:
            for i, L in enumerate(levels or []):
                ax.axvspan(float(L['ts'][0]), float(L['ts'][-1]), color=level_color(i), alpha=0.10)
                ax.text(float(L['ts'][0]), 1.0, f' $\\varepsilon_{{vol}}={L["lvl"]}$', fontsize=10, color=level_color(i), va='bottom')
        ax.axhline(1.0, color='k', ls=':', lw=1.0, alpha=0.6)
        ax.set_xlabel('time step')
        ax.set_ylabel(r'$\sigma_{p,ii}/\sigma_{p,zz}$  (whole-polymer partial stress)')
        ax.set_title(f'({"ab"[k]}) {title}', fontsize=11)
        ax.grid(alpha=0.3)
        robust_ylim(ax, [D['xx/zz'], D['yy/zz']], pad=0.3, qlo=1, qhi=99, include_zero=False)
        smart_legend(ax, fontsize=12)
    fig.suptitle(f'Polymer partial-stress anisotropy over the whole run  |  {cfg.sim_name}', fontsize=13, fontweight='bold')
    return _save(fig, cfg, 'anisotropy_whole_run')


# ===========================================================================
#  12. SOLVENT VOLUME FRACTIONS IN THE CORE COLUMNS  (Voronoi + calibration)
# ===========================================================================
def _column_masks(cfg, R, L, p):
    """({axis: bool mask of the tessellated points inside the axis' core column}, core bounds)
    for the plate planes of the state (R, or a level L)."""
    planes = (L or R)['plane']
    core = {a: (planes[a + 'lo'] + cfg.core_margin, planes[a + 'hi'] - cfg.core_margin) for a in 'xyz'}
    inside = {a: (p[:, AXI[a]] > core[a][0]) & (p[:, AXI[a]] < core[a][1]) for a in 'xyz'}
    return {a: np.logical_and.reduce([inside[b] for b in 'xyz' if b != a]) for a in 'xyz'}, core


def _phi_columns(cfg, R, L, box, typ, xyz):
    """One tessellation of a frame -> {axis: (phi_bin, phi_mobile)} on the axis' bin grid: the
    solvent Voronoi volume in the core column per bin over (a) the column bin volume and (b)
    the summed cell volume in the bin (exact saturation, the choice for the calibrated phi)."""
    p, t_k, vol, origin, Lbox = volfrac._tessellate(box, typ, xyz, mobile_only=cfg.VOR_MOBILE_ONLY)
    masks, core = _column_masks(cfg, R, L, p)
    out = {}
    for a in cfg.AXES:
        if a not in R['ax']:
            continue
        z = R['ax'][a]['z']
        bw = cfg.binWidth
        A_col = float(np.prod([core[b][1] - core[b][0] for b in 'xyz' if b != a]))
        m = masks[a]
        bi = np.clip(np.floor((p[m, AXI[a]] - (z[0] - 0.5 * bw)) / bw).astype(int), 0, len(z) - 1)
        s = t_k[m] == volfrac.SOLVENT_TYPE
        V_s = np.bincount(bi[s], weights=vol[m][s], minlength=len(z))[:len(z)]
        V_t = np.bincount(bi, weights=vol[m], minlength=len(z))[:len(z)]
        with np.errstate(invalid='ignore', divide='ignore'):
            out[a] = (V_s / (A_col * bw), np.where(V_t > 0, V_s / V_t, np.nan))
    return out


def _vf_columns(cfg, R, L, traj, ts_want, label=''):
    """Stream `traj` once for the frames ts_want -> {axis: dict(ts, phi_vor, phi_vor_mobile)}
    (stacks [n_frames, n_bins]); cached on disk in DATA_DIR/vor_cache."""
    ts_want = [int(t) for t in np.atleast_1d(ts_want)]
    planes = (L or R)['plane']
    key = repr((Path(traj).name, tuple(ts_want), cfg.VOR_MOBILE_ONLY, cfg.binWidth, tuple(cfg.AXES), cfg.core_margin,
                tuple(round(planes[f], 4) for f in PLATES)))
    cdir = Path(cfg.DATA_DIR) / 'vor_cache'
    cfile = cdir / f'{Path(traj).stem}__col_{hashlib.md5(key.encode()).hexdigest()[:12]}.npz'
    if cfile.exists():
        try:
            d = np.load(cfile, allow_pickle=False)
            out = {a: dict(ts=d['ts'], phi_vor=d[f'{a}_bin'], phi_vor_mobile=d[f'{a}_mob']) for a in cfg.AXES if f'{a}_bin' in d}
            print(f'    {label}disk-cached ({cfile.parent.name}/{cfile.name}): {len(d["ts"])} frame(s), no re-read')
            return out
        except Exception as e:
            print(f'    {label}vor_cache unreadable ({type(e).__name__}) -> recomputing')
    print(f'    {label}streaming {Path(traj).name} for {len(ts_want)} frame(s): Voronoi, three columns per frame ...')
    fr = volfrac.stream_traj_frames(traj, ts_want)
    ok, per = [], {a: ([], []) for a in cfg.AXES}
    for t in ts_want:
        if t not in fr:
            print(f'    NOTE: no traj frame at {t} -- dropped')
            continue
        try:
            res = _phi_columns(cfg, R, L, *fr[t])
        except Exception as e:
            print(f'      ts {t}: tessellation failed ({e}) -- frame dropped')
            continue
        for a in res:
            per[a][0].append(res[a][0])
            per[a][1].append(res[a][1])
        ok.append(t)
        print(f'      ts {t}: phi^vor in the gel interior ~ ' + '  '.join(
            f'{a}: {np.nanmean(res[a][0][R["ax"][a]["interior"]]):.3f}' for a in res))
    del fr
    if not ok:
        return {}
    out = {a: dict(ts=np.array(ok, float), phi_vor=np.array(v[0]), phi_vor_mobile=np.array(v[1])) for a, v in per.items() if v[0]}
    out = {a: v for a, v in out.items() if np.isfinite(v['phi_vor']).any()}
    if not out:
        print(f'    {label}no usable frame (tessellation empty in the columns) -> Voronoi skipped')
        return {}
    try:
        cdir.mkdir(parents=True, exist_ok=True)
        np.savez(cfile, ts=np.array(ok, float), **{f'{a}_bin': out[a]['phi_vor'] for a in out},
                 **{f'{a}_mob': out[a]['phi_vor_mobile'] for a in out})
    except Exception as e:
        print(f'    {label}(vor_cache not written: {type(e).__name__}: {e})')
    return out


def _p_local_axis(cfg, R, D, a):
    """P handed to lambda(phi_p, P) per bin of axis a: 'const' -> P_CAL; 'pore' -> the bath
    baseline of that axis (uniform: one connected bath); 'thermo' -> the local P_th."""
    Ra = R['ax'][a]
    z = Ra['z']
    Da = D['ax'][a]
    Pmin, Pmax = uni._calib_range(R)
    if cfg.P_CAL_MODE == 'const':
        return lambda t: np.clip(np.full(len(z), float(cfg.P_CAL)), Pmin, Pmax)
    ts = np.asarray(Da['stress']['zz']['ts'], float)
    if cfg.P_CAL_MODE == 'thermo':
        Pt = uni._tr3(Da['stress'], 't')
        return lambda t: np.clip(np.asarray(Pt[int(np.argmin(np.abs(ts - t)))], float), Pmin, Pmax)
    pore = np.asarray(Da['stress']['zz']['pore'], float)
    if pore.ndim == 0:
        return lambda t: np.clip(np.full(len(z), float(pore)), Pmin, Pmax)
    return lambda t: np.clip(np.full(len(z), float(np.interp(t, ts, pore))), Pmin, Pmax)


def _apply_vf(cfg, R, D, vf):
    """attach phi_vor / phi_cal (mean, lo, hi) to every axis view of D from the frame stacks vf."""
    for a, v in vf.items():
        Da = D['ax'][a]
        Da['phi_vor'] = mean_ci(v['phi_vor'], cfg.ci_level)
        Da['phi_vor_frames'] = v['ts']
        if R.get('CALIB') is not None:
            pfn = _p_local_axis(cfg, R, D, a)
            Pl = np.array([pfn(t) for t in v['ts']])
            Da['phi_cal'] = mean_ci(volfrac.phi_calibrated(v['phi_vor_mobile'], Pl, R['CALIB']), cfg.ci_level)


def add_volume_fractions(cfg, R, levels=()):
    """Voronoi + lambda-calibrated solvent volume fractions in the core columns along every
    axis, for the reference (REF_VOR_FRAMES frames of traj_ref) and each level (VOR_MAX_FRAMES
    frames inside the plateau of traj_stress, plus VOR_EVO_FRAMES frames over the whole hold
    for the evolution figure).  The mass-fraction profiles were set by load_reference /
    load_level.  P per bin follows cfg.P_CAL_MODE ('const' = P_CAL, the drained-equilibrium
    choice; 'pore' = the axis' bath baseline; 'thermo' = the local P_th)."""
    uni._load_calib(R)
    if not cfg.VOR_ENABLE:
        print('VOR_ENABLE=False -> Voronoi / calibrated phi skipped')
        return
    tr = cfg.traj('traj_ref')
    if tr.exists():
        rts = R['ax'][cfg.AXES[0]]['stress']['zz']['ts']
        want, _ = uni.subsample(rts, rts[:, None], cfg.REF_VOR_FRAMES)
        vf = _vf_columns(cfg, R, None, tr, want, 'reference: ')
        if vf:
            _apply_vf(cfg, R, R, vf)
    else:
        print(f'NOTE: {tr.name} missing -> reference Voronoi skipped')
    for L in levels:
        if L is None:
            continue
        tp = cfg.traj('traj_stress', L['lvl'])
        if not tp.exists():
            print(f'NOTE: {tp.name} missing -> Voronoi skipped for level {L["lvl"]}')
            continue
        ts = L['ts']
        plat = ts[ts >= L['halt_ts']]
        plat = plat if len(plat) else ts[-1:]
        want_p, _ = uni.subsample(plat, plat[:, None], cfg.VOR_MAX_FRAMES)
        want_e, _ = uni.subsample(ts, ts[:, None], cfg.VOR_EVO_FRAMES)
        vf = _vf_columns(cfg, R, L, tp, np.unique(np.concatenate([want_p, want_e])), f'level {L["lvl"]}: ')
        if not vf:
            continue
        a0 = next(iter(vf))
        sel = np.isin(vf[a0]['ts'], want_p)
        if not sel.any():
            sel[:] = True
        _apply_vf(cfg, R, L, {a: dict(ts=v['ts'][sel], phi_vor=v['phi_vor'][sel], phi_vor_mobile=v['phi_vor_mobile'][sel])
                              for a, v in vf.items()})
        for a, v in vf.items():                      # every frame of the hold: fig_volfrac_evolution
            cal = None
            if R.get('CALIB') is not None:
                pfn = _p_local_axis(cfg, R, L, a)
                cal = volfrac.phi_calibrated(v['phi_vor_mobile'], np.array([pfn(t) for t in v['ts']]), R['CALIB'])
            L['ax'][a]['vf_evo'] = dict(ts=v['ts'], phi_vor=v['phi_vor'], phi_cal=cal)
    print(f'in-gel solvent volume fractions (interior; P_CAL_MODE = {cfg.P_CAL_MODE}):')
    for a in cfg.AXES:
        if a in R['ax']:
            uni._vf_line(f'reference, along {a}', R['ax'][a], R['ax'][a]['interior'])
    for L in levels:
        if L is None:
            continue
        for a in cfg.AXES:
            if a in L['ax']:
                uni._vf_line(f'eps={L["eps"]:.3f}, along {a}', L['ax'][a], L['ax'][a]['interior'])


def fig_volfrac_evolution(cfg, R, L, key='phi_cal'):
    """phi_s(a, t) over the hold along x, y and z (cividis, final bold; reference dashed):
    the lambda-calibrated Voronoi fraction (key='phi_cal'; 'phi_vor' raw, 'phi_mf' the mass
    fraction from every density snapshot).  Needs add_volume_fractions (not for 'phi_mf')."""
    axs = [a for a in cfg.AXES if a in L['ax']]
    lab = {'phi_cal': r'$\lambda$-calibrated Voronoi $\phi_s^{\rm cal}$', 'phi_vor': r'Voronoi $\phi_s^{\rm vor}$',
           'phi_mf': r'mass fraction $\phi_s^{\rm mf}=\rho_s/\rho_{\rm bath}$'}[key]
    fig, axes = plt.subplots(1, len(axs), figsize=(8.5 * len(axs), 6.5), constrained_layout=True, squeeze=False)
    drawn = False
    for i, (ax, a) in enumerate(zip(axes[0], axs)):
        La, Ra = L['ax'][a], R['ax'][a]
        Rv, Lv = view(cfg, R, L, a)
        if key == 'phi_mf':
            dens = _density(cfg, a, lvl=L['lvl'])
            if dens is None or not np.isfinite(Ra['rho_s0']):
                continue
            ts, ev = uni.post_halt(cfg, Lv, dens['ts'], dens['n'] / Ra['rho_s0'])
        else:
            ve = La.get('vf_evo')
            if ve is None or ve.get(key) is None:
                continue
            ts, ev = np.asarray(ve['ts'], float), np.asarray(ve[key], float)
        drawn = True
        uni.plot_evolution(ax, cfg, Rv, Lv, Rv['z'], ts, ev, r'$\phi_s$', f'({"abc"[i]}) along {a}: ' + lab,
                           ref=Ra.get(key), annotate=False, legend=False)
        ax.set_xlabel(f'${a}/L$')
        ax.axhline(1.0, color='k', ls=':', lw=1.2, alpha=0.6)
        ax.set_ylim(0, 1.15)
        h, lb = ax.get_legend_handles_labels()
        if h:
            smart_legend(ax, handles=h, labels=lb, fontsize=11)
        if La.get(key) is not None and Ra.get(key) is not None:
            d = np.nanmean(La[key][0][La['interior']]) - np.nanmean(Ra[key][0][Ra['interior']])
            annotate_box(ax, r'$\Delta\phi_s$ (plateau $-$ reference), in gel: ' + f'{d:+.2g}', loc='lower right', fontsize=12)
    if not drawn:
        plt.close(fig)
        print(f'volume-fraction evolution skipped ({key}: run add_volume_fractions first, or no calibration artifact)')
        return None
    fig.suptitle(f'Solvent volume fraction evolution over the hold, $\\varepsilon_{{vol}}={L["lvl"]}$  |  {cfg.sim_name}',
                 fontsize=13, fontweight='bold')
    return _save(fig, cfg, f'volfrac_evolution_{key}', L['lvl'])
