"""shear.py -- shared analysis library for the shear notebooks (2026-09-23).

Used by  scripts/simple_shear_single.ipynb  (one shear-strain level)  and
         scripts/simple_shear_sweep.ipynb   (every level of a strain sweep).

The shear counterpart of lib/uniaxial.py, laid out section for section like it
so the two notebooks read like the compression ones and -- more important -- so
G is estimated the way the compression notebooks estimate M and G:

  * the eps = 0 reference of the compression deck is the gamma = 0 REFERENCE
    window of simple_shear_plates.lmp (Phase 1.5, _ref files): every G is an INCREMENT
    from that reading (G_SUBTRACT_REF), i.e. a slope, like M and G there;
  * Terzaghi (2026-09-25, as the compression notebooks): the NETWORK stress is
    sigma' = sigma^t - p_pore, the total stress minus the solvent-only value
    behind the plates (one scalar per component; P_PORE_MODE), NOT the polymer
    partial stress sigma_p (whose per-atom virial split hands the solvent half
    of every polymer-solvent contact, so sigma_s,xz != 0 under shear);
  * M_network <-> G_network:  plateau-averaged sigma'_xz(z) profile over the
    last plateau_frac of the hold, mean over the wall-trimmed interior bins,
    CI = t-interval over the plateau's time blocks (+) the reference's own interval (+) the strain's, in quadrature (2026-12-16);
  * M_piston  <-> G_series:   the fine block-averaged bulk sigma^t_xz(t) series
    (stress_series_*, the analog of piston_force_avg) read over the longest
    drift-free trailing window with the same circular block bootstrap;
  * sign convention = the uniaxial decks': normal components compression-
    POSITIVE (-stress/atom), shear components in the mechanical sign
    (sigma_xz = +G gamma for gamma > 0); P_th = +(1/3) tr sigma^t;
  * static-group swap correction (SWAP_CORR): the deck bins only the static
    solv_bulk group while solvent exchanges through the permeable plates with
    the film behind them, so the profiles are rescaled by the reference count
    (see _swap_correct);
  * the strain G divides by is the NETWORK strain (G_STRAIN, 2026-10-03 -- the shear
    counterpart of the compression notebooks' M_STRAIN): the interior slope of the
    steady CUMULATIVE displacement profile u_x(z) (disp_x_polymer_cum, plateau mean
    minus the gamma = 0 reference window), falling back to the Rg-based shear strain
    (Rg_xz - Rg_xz,ref)/Rg_zz^2, then [two-piston deck] the tracking-slab strain, then
    the PRESCRIBED boundary strain (plate / driven-layer displacement over their
    separation), which is what runs older than 2026-10-03 have.  Its CI is folded into
    every G in quadrature, as eps_M's is into M;
  * D_c from the transverse (even-sine) relaxation fit of u_x(z,t) during the
    hold, kappa = D_c/G  (= k/eta, the same kappa as D_c/M in compression);
  * P_th = (1/3) tr(sigma^t) (compression positive) is the P* = 1.5 check.

Shared machinery (style, readers, block bootstrap, plateau window, formatting,
smart_legend, annotate_box, the Expanse puller) is imported from uniaxial.py;
nothing statistical is re-implemented here.

Layout of this file
    0. style                         (uniaxial's)
    1. Config                        knobs, path builders, NSTEPS auto-detect, _g<level> tags
    2. file readers                  tensor / series / profile files of simple_shear_plates.lmp
    3. reference state               load_reference   (gamma = 0, shared by every level)
    4. one strain level              load_level       (stresses, plateau, G, N1/N2, P_th, D_c, kappa)
    5. Expanse sync                  sync_from_expanse (via uniaxial.sync_pull)
    6. plotting primitives           evolution profiles in z/L_z with the plate planes
    7. figures, single level         fig_strain ... fig_thermo_pressure
    8. figures, sweep                fig_*_sweep
    9. summaries                     print_summary, print_hold_check

Two decks (Config.DECK, 2026-10-03), same protocol, file names, _g<strain> tags and columns:
  * 'simple_shear_plates'          -- harmonic-bonded plates on the gel faces, driven +/-x.
  * 'simple_shear' -- the two-piston system (reservoirs at P_bath); the polymer
                             beads of the gel's two face layers are the plates: rigid in
                             x/y (prescribed translation, free in z; since 2026-10-05 --
                             the first version steered each layer's COM with a force),
                             drive until the strain target, then hold.
                             Differences read here: the dash-dot planes are the gel's Rg
                             faces; the prescribed strain is the driven-layer one; the
                             tracking-slab strain (stress_series column 12) is one more
                             rung of the G_STRAIN fallback chain;
                             S_top / S_bot are the layer forces per area; the D_c fit
                             maps the bulk bins onto the driven-layer planes (H_drv apart); no
                             unload phase.

Geometry (simple_shear_plates.lmp since 2026-09-22): z = gap (plate normal), x = shear
direction, y neutral; the network is periodic in x and y; profiles are z-binned
over the BULK region (plate_excl = 3 sigma inside each plate plane) in reduced
coordinates z/L_z.
"""
from __future__ import annotations

import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.optimize import curve_fit, minimize_scalar
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
import uniaxial as uni  # noqa: E402

# ===========================================================================
#  0. STYLE  (uniaxial's palette and rcParams)
# ===========================================================================
WONG, EVO_CMAP, GEL_SHADE = uni.WONG, uni.EVO_CMAP, uni.GEL_SHADE
level_color, setup_style = uni.level_color, uni.setup_style
sig, fmt_step, fmt_val_unc, fmt_ci, fmt_mu = uni.sig, uni.fmt_step, uni.fmt_val_unc, uni.fmt_ci, uni.fmt_mu
mean_ci, block_bootstrap_ci, plateau_window = uni.mean_ci, uni.block_bootstrap_ci, uni.plateau_window
smart_legend, annotate_box, robust_ylim, rolling_mean, subsample = (uni.smart_legend, uni.annotate_box,
                                                                     uni.robust_ylim, uni.rolling_mean, uni.subsample)
COMP = ('xx', 'yy', 'zz', 'xy', 'xz', 'yz')          # column order of every tensor/profile file
CI = {c: i for i, c in enumerate(COMP)}
DIAG = ('xx', 'yy', 'zz')
SERIES_COLS = ('sp_xx', 'sp_yy', 'sp_zz', 'sp_xz', 'ss_xx', 'ss_yy', 'ss_zz', 'ss_xz')
# Sign convention (2026-09-25) = the uniaxial decks': the deck writes raw stress/atom
# (tension positive); the readers flip the NORMAL components so compression is
# positive (sigma_zz = -c_stress[3]/V there) and leave the shear components in the
# mechanical sign, so sigma_xz = +G gamma for gamma > 0.
SIGN = {c: (-1.0 if c in DIAG else 1.0) for c in COMP}


# ===========================================================================
#  1. CONFIG
# ===========================================================================
@dataclass
class Config:
    """Every knob of the shear analysis.  The notebook Config cell builds one of
    these; nothing else in the notebook needs editing to switch runs."""
    # ---- which run -------------------------------------------------------
    DATANAME: str
    INTERACTION: str                      # "epsSS_epsSP"
    RUN_ID: str                           # local folder under flow_data_local/{raw_data,plots}/simple_shear
    STRAINS: list = field(default_factory=list)   # shear-strain targets as STRINGS ("0.1"), = STRAINS_LIST
                                          # in simple_shear_plates.batch / simple_shear.batch (files are tagged _g<level>)
    DECK: str = 'simple_shear_plates'              # 'simple_shear_plates' (plate-driven) | 'simple_shear' (two-piston system,
                                          # rigid-in-plane face layers, laterally periodic slab; deck file
                                          # simple_shear_periodic.lmp since 2026-10-13) |
                                          # 'simple_shear_iso' (2026-10-13/14: ISOLATED gel in the two-piston bath,
                                          # grip plates seated on the x-faces (plate + 3 sigma of polymer = one rigid grip)
                                          # driven -/+z -- x is the GAP and z the SHEAR direction; plate_pressure cols 2-3
                                          # are the plates' seat planes;
                                          # the readers relabel x <-> z so every figure and number below is in the
                                          # notebooks' usual frame: "z" = gap axis = the deck's x, "u_x" = the deck's
                                          # u_z, sigma_xz unchanged, N1 = sigma_shear - sigma_gap as before; the files
                                          # stress_profile_x_* / disp_z_polymer_* are read under the usual names)
    NSTEPS: object = None                 # the <steps> tag of the file names (= NSTEPS of the batch, one tag for every
                                          # level); None -> resolved from the files on disk, an int pins it
    base_dir: str = '../../flow_data_local'
    # ---- profile / window knobs -----------------------------------------
    binWidth: float = 2.0                 # z-bin (sigma); must match the shear decks
    plate_excl: float = 3.0               # bulk region starts this far inside each plate plane (simple_shear_plates.lmp plate_excl)
    wall_margin: float = 4.0              # "interior" = bins >= this far inside each plate plane (as uniaxial's wall_margin)
    n_curves: int = 10                    # evolution curves drawn per profile
    Ncount_min: int = 200                 # min polymer atoms per z-bin to count as gel (profiles, D_c domain)
    dt_lj: float = 0.005
    ci_level: float = 0.95
    plateau_frac: float = 0.25            # FIXED trailing fraction of the hold for the profile plateau means
    plateau_frac_auto: float = 0.45       # LONGEST candidate trailing window for plateau_window (series -> G_series)
    roll_win: int = 11                    # rolling-mean window (samples) for the series plots
    P_BARO: float = 1.5                   # bath pressure of the compression runs = the P_th check line
    # ---- network stress sigma' = sigma^t - p_pore (Terzaghi, the compression notebooks' split; 2026-09-25) ----
    P_PORE_MODE: str = 'auto'             # 'film' -> p_pore per component = mean TOTAL stress over the solvent-only bins
                                          #           behind the plates, per snapshot (needs a deck that profiles ALL solvent;
                                          #           simple_shear_plates.lmp bins only the static bulk groups, so the film is unseen);
                                          # 'bath' -> p_pore = P_BARO on the diagonal, 0 off-diagonal (drained equilibrium,
                                          #           the uniaxial P_CAL_MODE='const' idea);
                                          # 'auto' -> 'film' when the first reference snapshot populates the film bins, else 'bath'
    film_margin: float = 3.0              # a film bin must be >= this far (sigma) from the nearest plate plane ('film' mode;
                                          # the outermost polymer beads reach ~3 sigma beyond the plates)
    film_poly_max: int = 20               # ... and hold at most this many polymer atoms (solvent-only)
    SWAP_CORR: object = 'auto'            # rescale the solvent profile bins by N_s(z, first ref snapshot)/N_s(z,t) to undo the
                                          # static solv_bulk group's exchange with the film behind the permeable plates (decks
                                          # before 2026-09-25); 'auto' applies it only to such files (film bins empty in the
                                          # first reference snapshot), True/False force it
    # ---- G as an increment from the gamma = 0 reference --------------------
    G_SUBTRACT_REF: bool = True           # G = (stress - its own gamma = 0 reading) / gamma for BOTH estimators
                                          # (needs the _ref files of Phase 1.5; older runs fall back to absolute, flagged)
    # ---- the strain G (and kappa) divide by -- the M_STRAIN of the compression notebooks ----
    G_STRAIN: str = 'disp'                # 'disp': interior slope of the steady CUMULATIVE displacement profile u_x(z)
                                          #         (disp_x_polymer_cum, decks since 2026-10-03) = the network strain;
                                          # 'rg':   (Rg_xz - Rg_xz,ref)/Rg_zz^2 (shear_strain_rg);  'trk': tracking slabs
                                          #         (simple_shear);  'applied': the prescribed boundary strain.
                                          # Fallback chain disp -> rg -> trk -> applied when a source is missing.
    DISP_TRIM_BINS: int = 3               # populated bins dropped at each face before the line fit (as uniaxial's)
    # ---- the UNLOAD (deck Phase 2c, 2026-10-28; files _u<level>): the transverse relaxation D_c is read THERE ----
    DC_TRIM_BINS: int = 1                 # populated bins dropped at each end of the lag profile before the fit
    DC_UNLOAD: bool = True                # two-piston deck, runs with UNLOAD=1: read each level's _u<lvl> files (the grips
                                          # back at gamma = 0, a relaxation hold) and fit D_c to the lag of the cumulative
                                          # displacement profile to its late plateau (fit_Dc_unload); the hold's own
                                          # transient is not used (its hold-onset displace/atom file was a one-snapshot
                                          # reference the block averages carried as a static pattern; dropped from the deck)
    DC_UNLOAD_N_MODES: int = 3            # sine modes sin(k pi zhat), k = 1..N (u = 0 at both grips) of the lag-profile fit
    DC_UNLOAD_BOUNDS: tuple = (1e-4, 100.0)   # D_c search interval; the one-tau (Kelvin-Voigt) alternative is fitted beside it
    DC_UNLOAD_SKIP: float = 0.0           # tau after the grips stop left out of the fit (0 = none)
    # ---- the FINE displacement file (runs with DISP_FINE_NFREQ > 0 after a FAST drive; 2026-10-28: the shear D_c of a
    #      load-only run is read HERE, from the hold's own transient; fit_Dc_fine, figure 9b) ----
    DC_USE_FINE: bool = True              # read disp_x_polymer_fine when the run has it
    DC_FINE_N_MODES: int = 3              # sine modes sin(2 pi k zhat) projected out of the lag profile per snapshot
    DC_FINE_FIT_T: float = 0.0            # hold window (tau) the mode decays are fitted over; 0 = the whole fine file
    DC_FINE_BOUNDS: tuple = (1e-4, 100.0) # D_c bounds of the joint diffusive fit (a 10-tau relaxation at L = 42 reads D_c ~ 4)
    # ---- Expanse ---------------------------------------------------------
    CLUSTER: str = 'auto'                 # sync source: 'expanse' | 'pod' | 'auto' (see uniaxial.Config.CLUSTER)
    EXPANSE_HOST: str = 'login.expanse.sdsc.edu'
    EXPANSE_USER: str = 'dpollard'
    RUNS_ROOT: str = None                 # None -> /home/dpollard/Documents/lammps_runs/simple_shear (two-piston decks) or
                                          # .../simple_shear_plates; runs older than the 2026-11-18 rename are found in
                                          # their old folder too (uniaxial.LEGACY_RUN_FOLDERS)
    TRAJ_ROOT: str = '/expanse/lustre/scratch/dpollard/temp_project/lammps_trajectories'
    # ---- derived ---------------------------------------------------------
    DATA_DIR: Path = field(init=False)
    PLOT_DIR: Path = field(init=False)
    TRAJ_DIR: Path = field(init=False)
    sim_name: str = field(init=False)
    mode: str = field(init=False, default='shear')
    two_pist: bool = field(init=False, default=False)
    iso: bool = field(init=False, default=False)

    def __post_init__(self):
        assert self.DECK in _DECKS, f"DECK must be one of {_DECKS} (got {self.DECK!r})"
        self.two_pist = self.DECK.startswith('simple_shear')
        self.iso = self.DECK == 'simple_shear_iso'
        global _AXIS_SWAP                      # module state read by the file readers (one Config per notebook)
        _AXIS_SWAP = self.iso
        if self.two_pist:
            # the deck's bulk starts layer_thick + track_thick = 5 sigma inside each Rg face
            self.plate_excl = max(self.plate_excl, 5.0)
            self.wall_margin = max(self.wall_margin, 6.0)
        if self.RUNS_ROOT is None:
            self.RUNS_ROOT = '/home/dpollard/Documents/lammps_runs/' + ('simple_shear' if self.two_pist else 'simple_shear_plates')
        assert self.STRAINS, 'STRAINS is empty -- list at least one level, e.g. ["0.1"]'
        self.STRAINS = [str(l) for l in self.STRAINS]
        base = Path(self.base_dir)
        self.DATA_DIR = base / 'raw_data' / 'simple_shear' / self.RUN_ID
        self.PLOT_DIR = base / 'plots' / 'simple_shear' / self.RUN_ID
        self.TRAJ_DIR = base / 'raw_data' / 'traj_files.nosync'
        for d in (self.DATA_DIR, self.PLOT_DIR, self.TRAJ_DIR):
            d.mkdir(parents=True, exist_ok=True)
        self._tags = {}
        if self.NSTEPS is not None:
            self.NSTEPS = int(self.NSTEPS)
        t = self.tag_for()
        self.sim_name = f'{self.DATANAME}_{self.INTERACTION}' + (f'_{t}' if t else '')
        print(f'Config (shear, {self.DECK}): {self.sim_name}  |  levels {self.STRAINS}\n'
              f'  data  {self.DATA_DIR}\n  plots {self.PLOT_DIR}\n'
              f'  file tag (NSTEPS): {t if t else "not local yet"}')
        # a run folder holding files of ANOTHER DATANAME means the sync was run with a stale
        # config (2026-10-15: the periodic slab's files were pulled into an isolated-gel folder)
        strays = sorted({m.group(1) for f in self.DATA_DIR.glob('stress_tensor_polymer*.dat')
                         if (m := re.match(r'^stress_tensor_polymer(?:_ref)?_(.+)_\d+(?:_[gu][0-9.]+|_unload)?\.dat$', f.name))
                         and m.group(1) != f'{self.DATANAME}_{self.INTERACTION}'})
        if strays:
            print(f'  WARNING: {self.DATA_DIR} also holds files of other run(s): ' + ', '.join(strays)
                  + '\n           -- DATANAME/INTERACTION must equal the batch file\'s; move or delete the stray files '
                    'and delete .sync_absent.json before re-syncing')
        if self.iso:
            print("  ISOLATED-GEL deck: axes relabeled at read time -- every 'z' / 'u_x' / 'xx' below is the deck's "
                  "x (gap) / u_z / zz, and the deck's z (shear direction) appears as 'x' / 'zz'; sigma_xz is itself.")

    # ---- <steps> tag: one tag for every file of a shear run --------------
    def _glob_tag(self):
        pat = re.compile(rf'^stress_tensor_polymer(?:_ref)?_{re.escape(self.DATANAME)}_'
                         rf'{re.escape(self.INTERACTION)}_(\d+)(?:_[gu][0-9.]+|_unload)?\.dat$')
        hits = sorted({int(m.group(1)) for f in self.DATA_DIR.glob('stress_tensor_polymer*.dat')
                       if (m := pat.match(f.name)) and f.stat().st_size > 0})
        return str(hits[-1]) if hits else None

    def tag_for(self, lvl=None):
        if isinstance(self.NSTEPS, int):
            return str(self.NSTEPS)
        if 'tag' not in self._tags:
            t = self._glob_tag()
            if t is None:
                return None
            self._tags['tag'] = t
        return self._tags['tag']

    def gsuf(self, lvl, phase='c'):
        """the level suffix: _g<lvl> (the hold), _u<lvl> (phase 'u': the level's unload, deck Phase 2c 2026-10-28),
        _unload (the old simple_shear_plates deck's single Phase 4 unload, lvl = 'unload')."""
        if lvl is None:
            return ''
        if str(lvl) == 'unload':
            return '_unload'
        return f'_u{lvl}' if phase == 'u' else f'_g{lvl}'

    def stem(self, lvl=None, phase='c'):
        t = self.tag_for()
        return f'{self.DATANAME}_{self.INTERACTION}_{t if t is not None else "*"}{self.gsuf(lvl, phase)}'

    def path(self, name, lvl=None, ext='dat', phase='c'):
        """<name>_<stem>[_g<lvl>].dat (phase 'u': _u<lvl>, the level's unload); reference files are named with
        their own '_ref' (lvl=None).  The isolated-gel deck names its gap-axis files by the deck's axes
        (stress_profile_x_*, disp_z_polymer_*); they are asked for under the usual names and mapped here."""
        if self.iso:
            name = name.replace('stress_profile_z', 'stress_profile_x').replace('disp_x_polymer', 'disp_z_polymer')
        return self.DATA_DIR / f'{name}_{self.stem(lvl, phase)}.{ext}'

    def plot(self, stem, lvl=None, phase='c'):
        t = self.tag_for() or 'untagged'
        return self.PLOT_DIR / f'{stem}_{self.DATANAME}_{self.INTERACTION}_{t}{self.gsuf(lvl, phase)}.png'


_DECKS = ('simple_shear_plates', 'simple_shear', 'simple_shear_iso')
_AXIS_SWAP = False          # set by Config.__post_init__ (True for the isolated-gel deck): x <-> z relabeling
_SWAP6 = (2, 1, 0, 5, 4, 3)  # (xx yy zz xy xz yz) -> (zz yy xx yz xz xy): the tensor with x and z renamed


def _relabel6(a6):
    """Rename the axes x <-> z of a (..., 6)-component stress array when the isolated-gel
    deck is read (its gap axis is x, its shear direction z): afterward 'zz' is the normal
    stress along the gap, 'xx' along the shear direction, exactly as for the other decks."""
    a = np.array(a6, float)
    return a[..., list(_SWAP6)] if _AXIS_SWAP else a


# ===========================================================================
#  2. FILE READERS
# ===========================================================================
def _to_convention(a6):
    """raw stress/atom columns (xx yy zz xy xz yz) -> SIGN convention (normal components
    compression-positive, shear components untouched)."""
    a = np.array(a6, float)
    for c in DIAG:
        a[..., CI[c]] *= -1.0
    return a


def read_tensor(path):
    """fix ave/time scalar file (step + 6 components) -> (steps, array[n, 6]) in the SIGN
    convention; None if absent."""
    a = uni.load2c(path, 7)
    if a is None:
        return None, None
    return a[:, 0].astype(int), _to_convention(_relabel6(a[:, 1:7]))


def read_series(path):
    """stress_series file (step + sp_xx sp_yy sp_zz sp_xz ss_xx ss_yy ss_zz ss_xz) -> dict of
    arrays in the SIGN convention."""
    a = uni.load2c(path, 9)
    if a is None:
        return None
    d = {'step': a[:, 0].astype(int)}
    for j, c in enumerate(SERIES_COLS):
        d[c] = a[:, 1 + j] * SIGN[c[-2:]]
    if _AXIS_SWAP:                             # isolated-gel deck: rename the axes x <-> z (gap = z in this frame)
        d['sp_xx'], d['sp_zz'] = d['sp_zz'], d['sp_xx']
        d['ss_xx'], d['ss_zz'] = d['ss_zz'], d['ss_xx']
    if a.shape[1] >= 11:                       # 2026-09-25 deck: block-averaged plate sigma_xz (S_top S_bot)
        d['S_top'], d['S_bot'] = a[:, 9], a[:, 10]
        d['S_plate'] = 0.5 * (a[:, 9] + a[:, 10])
    if a.shape[1] >= 12:                       # simple_shear: block-averaged tracking-slab (interior) strain
        d['gamma'] = a[:, 11]
    return d


def read_profiles(path):
    """stress_profile_z file (ave/chunk: chunk, z/Lz, Ncount, xx yy zz xy xz yz) ->
    dict(ts, zf, N[n, nb], stack{comp: [n, nb]}); None if absent/empty."""
    if not Path(path).exists():
        return None
    snaps = uni.read_ave_chunk_file(path)
    snaps = [s for s in snaps if s[1].shape[1] >= 9]
    if not snaps:
        return None
    nb = min(s[1].shape[0] for s in snaps)
    ts = np.array([s[0] for s in snaps])
    zf = snaps[-1][1][:nb, 1]
    N = np.array([s[1][:nb, 2] for s in snaps])
    raw = _relabel6(np.array([s[1][:nb, 3:9] for s in snaps]))      # [n, nb, 6]
    stack = {c: SIGN[c] * raw[:, :, j] for j, c in enumerate(COMP)}
    return dict(ts=ts, zf=zf, N=N, stack=stack)


def read_disp(path):
    """disp_x_polymer file (ave/chunk: chunk, z/Lz, Ncount, u_x) -> dict(ts, zf, N, ux)."""
    if not Path(path).exists():
        return None
    snaps = [s for s in uni.read_ave_chunk_file(path) if s[1].shape[1] >= 4]
    if len(snaps) < 2:
        return None
    nb = min(s[1].shape[0] for s in snaps)
    return dict(ts=np.array([s[0] for s in snaps]), zf=snaps[-1][1][:nb, 1],
                N=np.array([s[1][:nb, 2] for s in snaps]), ux=np.array([s[1][:nb, 3] for s in snaps]))


def _first_col(path, ncol, col):
    a = uni.load2c(path, ncol)
    return None if a is None else a[:, col]


# ===========================================================================
#  3. REFERENCE STATE  (gamma = 0; shared by every level)
# ===========================================================================
def _geometry(cfg, R, lvl_for_fallback=None):
    """Box, plate planes (reduced z), bulk and interior masks on the profile grid.
    Since the 2026-09-25 deck the profiles cover the WHOLE box and box_bounds_* gives
    zlo, so the plate planes are EXACT ((z_plate - zlo)/lz) and the bulk = polymer bins
    inside the planes by plate_excl; older files bin only the bulk region, and the
    planes are placed plate_excl outside the populated bins."""
    B = uni.load2c(cfg.path('box_dimensions'), 4)
    if B is None and lvl_for_fallback is not None:
        B = uni.load2c(cfg.path('box_dimensions', lvl_for_fallback), 4)
    if B is not None:
        R['LX'], R['LY'], R['LZ'] = float(np.mean(B[-5:, 1])), float(np.mean(B[-5:, 2])), float(np.mean(B[-5:, 3]))
        if cfg.iso:                            # the gap axis of the isolated-gel deck is the box x
            R['LX'], R['LZ'] = R['LZ'], R['LX']
    else:
        R['LX'] = R['LY'] = R['LZ'] = np.nan
    R['AREA'] = R['LX'] * R['LY']
    # plate separation and planes: shear_strain col 3 (plate_sep); plate_pressure (absolute planes)
    ps = _first_col(cfg.path('shear_strain'), 4, 2)
    if ps is None and lvl_for_fallback is not None:
        ps = _first_col(cfg.path('shear_strain', lvl_for_fallback), 4, 2)
    R['plate_sep'] = float(ps[0]) if ps is not None else np.nan
    PP = uni.load2c(cfg.path('plate_pressure'), 5)
    if PP is None:
        R['z_top_abs'] = R['z_bot_abs'] = np.nan
    elif cfg.iso:
        # isolated-gel deck: x_face_* are live from step 0 and the seating (Phase 1.25) carries the plates
        # ~5 sigma inward from the PARKED row-0 positions; the grips never move in x afterward, so the
        # last row is the seated plane.  (Until 2026-10-31 row 0 was used: the 'grip' lines sat outside
        # the grip layers and the low-stress grip bins leaked into the interior mask.)
        R['z_top_abs'], R['z_bot_abs'] = float(PP[-1, 1]), float(PP[-1, 2])
    else:
        R['z_top_abs'], R['z_bot_abs'] = float(PP[0, 1]), float(PP[0, 2])
    if np.isfinite(R['z_top_abs']) and not np.isfinite(R['plate_sep']):
        R['plate_sep'] = R['z_top_abs'] - R['z_bot_abs']
    BB = uni.load2c(cfg.path('box_bounds'), 7)
    R['zlo_abs'] = float(BB[0, 1 if cfg.iso else 5]) if BB is not None else np.nan   # gap-axis origin (xlo for the isolated deck)
    zf, N = R['zf'], R['N_ref']
    dz = cfg.binWidth / R['LZ'] if np.isfinite(R['LZ']) else (zf[1] - zf[0])
    populated = N.min(axis=0) > cfg.Ncount_min
    exact = np.isfinite(R['zlo_abs']) and np.isfinite(R['z_top_abs']) and np.isfinite(R['LZ'])
    R['planes_exact'] = bool(exact)
    if exact:
        R['zf_bot'] = (R['z_bot_abs'] - R['zlo_abs']) / R['LZ']
        R['zf_top'] = (R['z_top_abs'] - R['zlo_abs']) / R['LZ']
        excl, marg = cfg.plate_excl / R['LZ'], cfg.wall_margin / R['LZ']
        R['in_bulk'] = populated & (zf > R['zf_bot'] + excl) & (zf < R['zf_top'] - excl)
        R['interior'] = populated & (zf > R['zf_bot'] + marg) & (zf < R['zf_top'] - marg)
        return R
    bulk = populated
    R['in_bulk'] = bulk
    if bulk.any():
        i_lo, i_hi = int(np.argmax(bulk)), int(len(bulk) - 1 - np.argmax(bulk[::-1]))
        R['zf_bot'] = float(zf[i_lo] - 0.5 * dz - cfg.plate_excl / R['LZ']) if np.isfinite(R['LZ']) else np.nan
        R['zf_top'] = float(zf[i_hi] + 0.5 * dz + cfg.plate_excl / R['LZ']) if np.isfinite(R['LZ']) else np.nan
        extra = max(0, int(np.ceil((cfg.wall_margin - cfg.plate_excl) / cfg.binWidth - 1e-9)))
        interior = bulk.copy()
        interior[:i_lo + extra] = False
        interior[i_hi + 1 - extra:] = False
        R['interior'] = interior
    else:
        R['zf_bot'] = R['zf_top'] = np.nan
        R['interior'] = bulk
    return R


def _film_mask(cfg, R, sp=None):
    """Solvent-only bins BEHIND the plates: solvent populated (first reference
    snapshot), at most film_poly_max polymer atoms in any reference snapshot and
    >= film_margin sigma from the nearest plate plane (periodic in z) -- the shear
    analog of the uniaxial reservoir baseline window."""
    zf, Np = R['zf'], R['N_ref']
    free = Np.max(axis=0) <= cfg.film_poly_max
    if sp is not None:
        free &= sp['N'][0] > cfg.Ncount_min
        if cfg.two_pist:                       # reservoirs end at the wet pistons: keep FULL solvent bins only
            free &= sp['N'][0] > 0.9 * sp['N'][0].max()
    if not all(np.isfinite(R.get(k, np.nan)) for k in ('zf_bot', 'zf_top', 'LZ')):
        return np.zeros_like(free)
    d = np.full(len(zf), np.inf)
    for p in (R['zf_bot'], R['zf_top']):
        for shift in (-1.0, 0.0, 1.0):
            d = np.minimum(d, np.abs(zf - (p + shift)))
    return free & (d * R['LZ'] >= cfg.film_margin)


def _outside_mask(R):
    """Bins whose center lies beyond the plate planes (film side)."""
    zf = R['zf']
    if not (np.isfinite(R.get('zf_bot', np.nan)) and np.isfinite(R.get('zf_top', np.nan))):
        return np.zeros(len(zf), bool)
    return (zf < R['zf_bot']) | (zf > R['zf_top'])


def _swap_fraction(R, prof):
    """Per snapshot: fraction of the (static) profiled group found behind the plates."""
    out = _outside_mask(R)
    tot = prof['N'].sum(axis=1)
    return np.where(tot > 0, prof['N'][:, out].sum(axis=1) / np.maximum(tot, 1e-30), np.nan)


def _swap_correct(cfg, R, sp):
    """Static-group correction of a SOLVENT profile (2026-09-25).  simple_shear_plates.lmp bins
    the static group solv_bulk, but the plates are permeable to solvent and a ~7 sigma
    solvent film sits behind them (periodic z), so group atoms diffuse out and film atoms
    -- invisible to the profile -- diffuse in.  The net solvent content of the gap is
    conserved (trajectory check on periodic_rho04_14M_9M_shear_1: 5665 -> 5870 solvent
    beads behind the plates out of 65809 over the whole run), so the profile simply
    under-counts the interior solvent stress by the swapped fraction (~7 % after the
    drive: P_th read 1.40 for a 1.50 gel).  The correction rescales every solvent bin
    by N_s(z, first reference snapshot) / N_s(z, t) on the bins the reference populates
    (>= Ncount_min) -- identical particles carry the same per-atom stress -- and leaves
    every other bin alone.  The raw stack is kept as sp['stack_raw']."""
    sp['stack_raw'] = {c: v.copy() for c, v in sp['stack'].items()}
    N0 = R.get('N_s0')
    f = np.ones_like(sp['N'], dtype=float)
    if R.get('swap_corr', False) and N0 is not None and N0.shape == sp['N'].shape[1:]:
        ok = N0 > cfg.Ncount_min
        with np.errstate(divide='ignore', invalid='ignore'):
            fo = N0[ok][None, :] / sp['N'][:, ok]
        f[:, ok] = np.where(np.isfinite(fo) & (fo > 0), fo, 1.0)
    sp['corr'] = f
    sp['stack'] = {c: sp['stack_raw'][c] * f for c in COMP}
    return sp


def _resolve_pore_mode(cfg, R, sp):
    mode = cfg.P_PORE_MODE
    film = R['film']
    if mode == 'auto':
        mode = 'film' if (sp is not None and film.any() and float(sp['N'][0][film].min()) > cfg.Ncount_min) else 'bath'
    if mode not in ('film', 'bath'):
        raise ValueError(f"P_PORE_MODE must be 'film', 'bath' or 'auto' (got {mode!r})")
    if mode == 'film' and not film.any():
        print(f"  NOTE: P_PORE_MODE='film' but no solvent-only bin lies >= {cfg.film_margin:g} sigma behind the plates -> 'bath'")
        mode = 'bath'
    return mode


def pore_baseline(cfg, R, tot, n):
    """p_pore per component and snapshot -- ONE scalar per component per snapshot, as
    uniaxial.terzaghi_split: 'film' = mean of the total stress over the film bins behind
    the plates; 'bath' = P_BARO on the diagonal, 0 off-diagonal."""
    b = {}
    for c in COMP:
        if R['pore_mode'] == 'film':
            b[c] = np.nanmean(tot[c][:, R['film']], axis=1)
        else:
            b[c] = np.full(n, cfg.P_BARO if c in DIAG else 0.0)
    return b


def read_plate_S(cfg):
    """Whole-run plate file -> (step, S) with S = (S_top + S_bot)/2 = sigma_xz transmitted to
    the plates (TOTAL x-force / lx*ly, pair + bond; deck columns 6-7 since 2026-09-25), or
    None for older 5-column files."""
    PP = uni.load2c(cfg.path('plate_pressure'), 7)
    if PP is None:
        return None
    return dict(step=PP[:, 0], S=0.5 * (PP[:, 5] + PP[:, 6]), S_top=PP[:, 5], S_bot=PP[:, 6])


def _interior_series(stack, im):
    """Interior mean per snapshot of a (n_snap, n_bins) stack."""
    return np.array([np.nanmean(stack[i][im]) for i in range(stack.shape[0])])


def load_reference(cfg, verbose=True):
    """The gamma = 0 reference state: geometry + the _ref stress tensors, profiles and
    fine series of Phase 1.5.  Runs older than 2026-09-23 have no _ref files: the
    geometry is then taken from the first level and every G is ABSOLUTE (flagged).
    Builds the film mask, the p_pore mode, the swap-corrected solvent profile, the
    Terzaghi network profiles sigma' = sigma^t - p_pore and their interior means."""
    say = print if verbose else (lambda *a, **k: None)
    R = dict(have_ref=False)
    first = cfg.STRAINS[0]
    prof = read_profiles(cfg.path('stress_profile_z_polymer_ref'))
    src = 'reference'
    if prof is None:
        prof = read_profiles(cfg.path('stress_profile_z_polymer', first))
        src = f'level _g{first} (no _ref files)'
        if prof is None:
            raise FileNotFoundError(f'no stress_profile_z_polymer file for the reference or level {first} in {cfg.DATA_DIR}'
                                    ' -- run the sync cell')
    R['zf'], R['N_ref'] = prof['zf'], prof['N']
    R['plane_label'] = 'grip' if cfg.iso else ('face' if cfg.two_pist else 'plate')
    _geometry(cfg, R, first)
    sp = read_profiles(cfg.path('stress_profile_z_solvent_ref')) if src == 'reference' else None
    R['film'] = _film_mask(cfg, R, sp)
    say(f"reference geometry from the {src} profile ({'exact plate planes from box_bounds + plate_pressure' if R['planes_exact'] else 'plate planes estimated from the populated bins + plate_excl'}): "
        f"{len(R['zf'])} bins, bulk {int(R['in_bulk'].sum())} bins, "
        f"interior {int(R['interior'].sum())} bins, film (solvent-only, >= {cfg.film_margin:g} sigma behind the plates) "
        f"{int(R['film'].sum())} bins;  Lz = {R['LZ']:.2f}, plate_sep = {R['plate_sep']:.2f} sigma, "
        f"plates at z/Lz = {R['zf_bot']:.3f} / {R['zf_top']:.3f}")
    # ---- reference stresses (only when the _ref files exist) ----------------
    tp_ts, tp = read_tensor(cfg.path('stress_tensor_polymer_ref'))
    ts_ts, tsv = read_tensor(cfg.path('stress_tensor_solvent_ref'))
    R['N_s0'] = sp['N'][0].copy() if sp is not None else None
    # static-group signature (decks before 2026-09-25): the film behind the plates is empty in the first reference snapshot
    out = _outside_mask(R)
    R['static_groups'] = bool(sp is not None and out.any() and sp['N'][0][out].sum() < 0.02 * sp['N'][0].sum())
    # bins drawn in every profile figure: whole-box files show everything populated (film, plate layers, gel);
    # static-group files only their bulk bins (their film bins hold the partial count of swapped-out atoms)
    Ntot = R['N_ref'].max(axis=0) + (sp['N'].max(axis=0) if sp is not None else 0.0)
    R['shown'] = R['in_bulk'].copy() if R['static_groups'] else (Ntot > cfg.Ncount_min)
    R['swap_corr'] = bool(cfg.SWAP_CORR) if cfg.SWAP_CORR != 'auto' else R['static_groups']
    say(f"  profile files: {'STATIC bulk groups (pre-2026-09-25 deck) -> solvent swap correction ' + ('ON' if R['swap_corr'] else 'off') if R['static_groups'] else 'whole-box, all atoms (2026-09-25 deck) -> no swap correction' + (' (SWAP_CORR forced on)' if R['swap_corr'] else '')}")      # the un-swapped solvent count per bin
    R['pore_mode'] = _resolve_pore_mode(cfg, R, sp)
    say("network stress sigma' = sigma^t - p_pore:  p_pore mode '" + R['pore_mode'] + "' "
        + ("(P_bath on the diagonal, 0 off-diagonal -- the profile files bin only the static bulk groups, so the "
           "solvent film behind the plates is not measured)" if R['pore_mode'] == 'bath'
           else f"(mean total stress over the {int(R['film'].sum())} film bins behind the plates, per snapshot)"))
    if tp is None or src != 'reference':
        say('  NOTE: no gamma = 0 reference files (pre-2026-09-23 run, or not synced) -> G will be ABSOLUTE')
        R['ref'] = None
        return R
    R['have_ref'] = True
    Rf = dict(ts=tp_ts, tensor_p=tp, tensor_s=tsv)
    pp = prof
    if sp is not None:
        _swap_correct(cfg, R, sp)
        Rf['swap'] = _swap_fraction(R, sp)
    Rf['prof_p'], Rf['prof_s'] = pp, sp
    im = R['interior']
    n = len(pp['ts'])
    # polymer partial sigma_p,xz interior mean (the pre-2026-09-25 estimator, kept as a check)
    m, lo, hi = mean_ci(_interior_series(pp['stack']['xz'], im), cfg.ci_level)
    Rf['sp_xz_int'], Rf['sp_xz_int_half'] = float(m), float(0.5 * (hi - lo))
    Rf['prof_mean'] = {c: mean_ci(pp['stack'][c], cfg.ci_level) for c in COMP}
    if sp is not None:
        tot = {c: pp['stack'][c] + sp['stack'][c] for c in COMP}
        Rf['pore'] = pore_baseline(cfg, R, tot, n)
        net = {c: tot[c] - Rf['pore'][c][:, None] for c in COMP}
        Rf['prof_t'], Rf['prof_net'] = tot, net
        Rf['prof_tot_mean'] = {c: mean_ci(tot[c], cfg.ci_level) for c in COMP}
        Rf['prof_net_mean'] = {c: mean_ci(net[c], cfg.ci_level) for c in COMP}
        m, lo, hi = mean_ci(_interior_series(net['xz'], im), cfg.ci_level)
        Rf['net_xz_int'], Rf['net_xz_int_half'] = float(m), float(0.5 * (hi - lo))
        Rf['Pth_prof'] = (tot['xx'] + tot['yy'] + tot['zz']) / 3.0
        raw = {c: pp['stack'][c] + sp['stack_raw'][c] for c in DIAG}
        Rf['Pth_prof_raw'] = (raw['xx'] + raw['yy'] + raw['zz']) / 3.0
        Rf['Pth_prof_int'] = mean_ci(_interior_series(Rf['Pth_prof'], im), cfg.ci_level)
        Rf['Pth_prof_raw_int'] = mean_ci(_interior_series(Rf['Pth_prof_raw'], im), cfg.ci_level)
    # bulk tensor means (P_th, N1, N2 of the reference; static bulk groups)
    T = tp + (tsv if tsv is not None else 0.0)
    Rf['Pth'] = mean_ci((T[:, CI['xx']] + T[:, CI['yy']] + T[:, CI['zz']]) / 3.0, cfg.ci_level)
    Rf['N1_p'] = mean_ci(tp[:, CI['xx']] - tp[:, CI['yy']], cfg.ci_level)
    Rf['N2_p'] = mean_ci(tp[:, CI['yy']] - tp[:, CI['zz']], cfg.ci_level)
    # fine series: block bootstrap of the bulk TOTAL sigma^t_xz (minus the xz baseline) -- the analog of P_ref;
    # the polymer partial series is kept for the check
    S = read_series(cfg.path('stress_series_ref'))
    Rf['series'] = S
    Rf['b_xz'] = float(np.nanmean(Rf['pore']['xz'])) if 'pore' in Rf else 0.0
    # plate shear force over the reference window (block bootstrap) -> reference for G_plate
    if S is not None and 'S_plate' in S and len(S['step']) >= 2:
        R['plate_src'] = 'series'                    # block-averaged in the deck (2026-09-25 deck)
        m, lo, hi, blk, tau = block_bootstrap_ci(S['S_plate'], cfg.ci_level)
        Rf['S_plate_ref'], Rf['S_plate_ref_lo'], Rf['S_plate_ref_hi'] = m, lo, hi
    else:
        PS = read_plate_S(cfg)                       # instantaneous samples of the whole-run plate file (fallback)
        R['plate_S'] = PS
        if PS is not None:
            R['plate_src'] = 'plate_pressure'
            nf = float(tp_ts[1] - tp_ts[0]) if len(tp_ts) > 1 else 0.0
            w = (PS['step'] > tp_ts[0] - nf) & (PS['step'] <= tp_ts[-1])
            if w.sum() >= 4:
                m, lo, hi, blk, tau = block_bootstrap_ci(PS['S'][w], cfg.ci_level)
                Rf['S_plate_ref'], Rf['S_plate_ref_lo'], Rf['S_plate_ref_hi'] = m, lo, hi
    if S is not None and len(S['step']) >= 2:
        m, lo, hi, blk, tau = block_bootstrap_ci(S['sp_xz'] + S['ss_xz'] - Rf['b_xz'], cfg.ci_level)
        Rf['S_ref'], Rf['S_ref_lo'], Rf['S_ref_hi'] = m, lo, hi
        m, lo, hi, blk, tau = block_bootstrap_ci(S['sp_xz'], cfg.ci_level)
        Rf['S_ref_pp'], Rf['S_ref_pp_lo'], Rf['S_ref_pp_hi'] = m, lo, hi
    else:
        v, h = Rf.get('net_xz_int', Rf['sp_xz_int']), Rf.get('net_xz_int_half', Rf['sp_xz_int_half'])
        Rf['S_ref'], Rf['S_ref_lo'], Rf['S_ref_hi'] = v, v - h, v + h
        Rf['S_ref_pp'], Rf['S_ref_pp_lo'], Rf['S_ref_pp_hi'] = Rf['sp_xz_int'], Rf['sp_xz_int'] - Rf['sp_xz_int_half'], Rf['sp_xz_int'] + Rf['sp_xz_int_half']
    dref = read_disp(cfg.path('disp_x_polymer_cum_ref'))
    if dref is not None:                             # zero of the cumulative displacement profile
        w = dref['N'].sum(axis=0)
        Rf['ux_cum_ref'] = np.where(w > 0, (dref['ux'] * dref['N']).sum(axis=0) / np.maximum(w, 1), 0.0)
    R['rg'] = RG = uni.load2c(cfg.path('shear_strain_rg'), 3)
    if RG is not None:                               # zero of the Rg-based shear strain
        nf = float(tp_ts[1] - tp_ts[0]) if len(tp_ts) > 1 else 0.0
        w = (RG[:, 0] > tp_ts[0] - nf) & (RG[:, 0] <= tp_ts[-1])
        if w.any():
            Rf['rg_xz_ref'] = float(np.mean(RG[w, 2]))
    if cfg.two_pist and S is not None and 'gamma' in S and len(S['step']) >= 2:
        # tracking-slab strain at gamma = 0: the trackers are zeroed on ONE instantaneous configuration, so the
        # window mean (not 0) is the strain origin -- thermal strain noise would otherwise offset every level
        m, lo, hi, blk, tau = block_bootstrap_ci(S['gamma'], cfg.ci_level)
        Rf['gamma_ref'], Rf['gamma_ref_half'] = float(m), float(0.5 * (hi - lo))
        say(f"  reference tracking-slab strain: <gamma_trk> = {m:+.5f} [{lo:+.5f}, {hi:+.5f}]  (subtracted from every level's interior strain)")
    R['ref'] = Rf
    say(f"  reference (gamma = 0, {n} snapshots): <sigma'_xz>_int = {Rf.get('net_xz_int', np.nan):+.5f} ± {Rf.get('net_xz_int_half', np.nan):.5f}"
        f"   series <sigma^t_xz> = {Rf['S_ref']:+.5f} [{Rf['S_ref_lo']:+.5f}, {Rf['S_ref_hi']:+.5f}]"
        f"   (polymer partial <sigma_p,xz>_int = {Rf['sp_xz_int']:+.5f})"
        + (f"   plate sigma_xz = {Rf['S_plate_ref']:+.5f} [{Rf['S_plate_ref_lo']:+.5f}, {Rf['S_plate_ref_hi']:+.5f}]" if 'S_plate_ref' in Rf else ''))
    say(f"  reference P_th: {'static-group' if R['static_groups'] else 'bulk'} tensor {Rf['Pth'][0]:.4f} [{Rf['Pth'][1]:.4f}, {Rf['Pth'][2]:.4f}]"
        + ((f";  profile interior {Rf['Pth_prof_int'][0]:.4f}" + (f" (swap-corrected; raw {Rf['Pth_prof_raw_int'][0]:.4f})" if R['swap_corr'] else '')) if 'Pth_prof_int' in Rf else '')
        + f"  (P_bath {cfg.P_BARO})"
        + ((f";  static solv_bulk group behind the plates: {Rf['swap'][0]:.1%} -> {Rf['swap'][-1]:.1%} over the window" if R['static_groups']
            else f";  profiled solvent behind the plates (film): {Rf['swap'][-1]:.1%}") if 'swap' in Rf else ''))
    return R


# ===========================================================================
#  4. ONE STRAIN LEVEL
# ===========================================================================
def _plateau_mean(x):
    return float(np.nanmean(x)) if np.size(x) else np.nan


def _disp_bins(cfg, R, disp):
    """Bin centers of a displacement file on the plate-to-plate gap (zhat = 0 and 1 at the held
    planes) and the populated, trimmed bulk bins the fits use -> (zhat_all, idx), or None."""
    if disp is None or not np.isfinite(R['plate_sep']):
        return None
    L = float(R['plate_sep'])
    ok = disp['N'].min(axis=0) > cfg.Ncount_min
    idx = np.where(ok)[0]
    if len(idx) < 4 + 2 * cfg.DC_TRIM_BINS:
        return None
    i_lo, i_hi = idx[0], idx[-1]
    n_gel = i_hi - i_lo + 1
    # bin centers mapped onto the plate-to-plate gap: the populated bins span
    # [plate_excl, L - plate_excl] in absolute distance from the bottom plate
    scale = (L - 2.0 * cfg.plate_excl) / (n_gel * cfg.binWidth)
    zhat_all = (cfg.plate_excl + (np.arange(len(ok)) - i_lo + 0.5) * cfg.binWidth * scale) / L
    if cfg.two_pist and R.get('planes_exact') and len(R['in_bulk']) == len(ok):
        # the held boundaries are the driven-layer planes, L = H_drv apart and centered between the Rg faces
        # (H_drv = inner-edge gap from 2026-11-16, layer COM-to-COM in earlier runs);
        # bin centers are exact (whole-box reduced z), and only the bulk bins (inside the layers) are fitted
        z_mid = 0.5 * (R['z_top_abs'] + R['z_bot_abs'])
        zhat_all = (disp['zf'] * R['LZ'] + R['zlo_abs'] - (z_mid - 0.5 * L)) / L
        idx = np.where(ok & R['in_bulk'])[0]
        if len(idx) < 4 + 2 * cfg.DC_TRIM_BINS:
            return None
    if cfg.DC_TRIM_BINS:
        idx = idx[cfg.DC_TRIM_BINS:-cfg.DC_TRIM_BINS]
    return zhat_all, idx


def fit_Dc_unload(cfg, R, U, cum):
    """The transverse relaxation of the UNLOAD (deck Phase 2c, 2026-10-28): the cumulative displacement
    u_x(zhat, t) of the level's _u<lvl> file referenced to its own late plateau,
        du(zhat, t) = [u_late(zhat) - u(zhat, t)] / L        (the lag still to relax),
    fitted over the blocks after the grips stopped in sin(k pi zhat), k = 1..DC_UNLOAD_N_MODES (u = 0 at
    both grips, which are back at gamma = 0), each decaying as exp(-k^2 pi^2 D_c t / L^2) averaged over the
    block window, with a free constant per block (the floating gel's COM) and a free time-independent
    amplitude per mode (the late plateau has not fully relaxed itself).  One D_c for every mode
    (diffusive, Tanaka-Fillmore: tau_k = L^2/(k^2 pi^2 D_c)); beside it the one-time alternative, the
    same shapes all decaying at one tau (the Kelvin-Voigt rate G/eta_s of the two-fluid picture, no L^2
    scaling); their residuals decide `pref`.  tau_1 = L^2/(pi^2 D_c).  Returns a dict or None."""
    if U is None or cum is None or not np.isfinite(R.get('plate_sep', np.nan)):
        return None
    B = _disp_bins(cfg, R, cum)
    if B is None:
        return None
    zhat_all, idx = B
    L = float(R['plate_sep'])
    t = (cum['ts'] - U['t_hold']) * cfg.dt_lj
    W = float(np.min(np.diff(cum['ts']))) * cfg.dt_lj if len(cum['ts']) > 1 else 0.0
    late = cum['ts'] >= U['halt_ts']
    if late.sum() < 1:
        late[-1] = True
    u_late = cum['ux'][late].mean(axis=0)
    du = (u_late[None, :] - cum['ux'])[:, idx] / L
    wb = (t >= float(cfg.DC_UNLOAD_SKIP) - W) & ~late
    if wb.sum() < 3:
        return None
    zf = zhat_all[idx]
    kk = np.arange(1, int(cfg.DC_UNLOAD_N_MODES) + 1, dtype=float)
    S = np.sin(np.pi * np.outer(zf, kk))                              # (n_bins, n_modes)
    tfit = t[wb]
    y = du[wb].ravel()
    offs = np.linspace(-W, 0.0, 9) if W > 0 else np.array([0.0])
    nB, nk, nz = len(tfit), len(kk), len(zf)

    def design(E):                                                     # E: (n_blocks, n_modes) decay factors
        blocks = []
        for i in range(nB):
            Xi = np.zeros((nz, nB + 2 * nk))
            Xi[:, i] = 1.0
            Xi[:, nB:nB + nk] = S * E[i][None, :]
            Xi[:, nB + nk:] = S
            blocks.append(Xi)
        return np.vstack(blocks)

    def E_diff(D):
        return np.array([[np.mean(np.exp(-(k * np.pi / L) ** 2 * D * np.clip(te + offs, 0.0, None))) for k in kk] for te in tfit])

    def E_one(tau):
        return np.array([[np.mean(np.exp(-np.clip(te + offs, 0.0, None) / tau))] * nk for te in tfit])

    def solve(E):
        X = design(E)
        coef = np.linalg.lstsq(X, y, rcond=None)[0]
        return float(np.sum((X @ coef - y) ** 2)), coef, X @ coef

    lo, hi = np.log(cfg.DC_UNLOAD_BOUNDS[0]), np.log(cfg.DC_UNLOAD_BOUNDS[1])
    r = minimize_scalar(lambda lg: solve(E_diff(np.exp(lg)))[0], bounds=(lo, hi), method='bounded', options=dict(xatol=1e-4))
    Dc = float(np.exp(r.x))
    ss, coef, model = solve(E_diff(Dc))
    r1 = minimize_scalar(lambda lt: solve(E_one(np.exp(lt)))[0], bounds=(np.log(1e-2), np.log(1e7)), method='bounded', options=dict(xatol=1e-4))
    tau_one = float(np.exp(r1.x))
    ss_one = solve(E_one(tau_one))[0]
    ss_t = float(np.sum((y - y.mean()) ** 2))
    ratio = ss_one / ss if ss > 0 else np.nan
    pref = 'diffusive (tau_k ~ 1/k^2)' if ratio > 1.1 else ('one time for every mode (Kelvin-Voigt)' if ratio < 1 / 1.1 else 'undecided')
    return dict(Dc=Dc, R2=float(1.0 - ss / ss_t) if ss_t > 0 else np.nan, ss=ss, ss_one=ss_one, res_ratio=float(ratio), pref=pref,
                tau_one=tau_one, tau1=L ** 2 / (np.pi ** 2 * Dc), amps=coef[nB:nB + nk], late_amps=coef[nB + nk:], consts=coef[:nB],
                zf=zf, idx=idx, zhat_all=zhat_all, t=t, fit=wb, late=late, du=du, model=model.reshape(nB, nz), kk=kk, S=S, L=L, W=W,
                n_blocks=int(nB), hold_T=float(t[-1]), ts=cum['ts'],
                at_bound=bool(Dc <= cfg.DC_UNLOAD_BOUNDS[0] * 1.02 or Dc >= cfg.DC_UNLOAD_BOUNDS[1] / 1.02))


def _fine_curve_idx(F, n):
    """Hold snapshots to draw: n of them, denser early (the relaxation) than late."""
    h = np.where(F['hold'])[0]
    if len(h) <= n:
        return h
    pick = np.unique(np.round(np.geomspace(1, len(h), n)).astype(int) - 1)
    return h[pick]


def fit_Dc_fine(cfg, R, fine, cum, L):
    """Transverse relaxation from the FINE displacement file (isolated deck, disp_fine_nfreq > 0,
    2026-10-22, restored 2026-10-28 as THE shear D_c after a fast drive): the cumulative u_x(z)
    every disp_fine_nf steps over the drive and the first disp_fine_span steps of the hold.  The late plateau of the coarse _cum file (the same quantity
    on the same bins) is the reference, so the hold-onset displace/atom snapshot drops out:
        du(zhat, t) = [u_late(zhat) - u(zhat, t)] / L        (the lag still to relax)
    projected per snapshot on sin(2 pi k zhat), k = 1..DC_FINE_N_MODES (least squares over the
    bulk bins) -> a_k(t); each a_k over the hold is fitted with A_k exp(-t/tau_k) + c_k.
    Readings: tau_k; the diffusive (Tanaka-Fillmore) reading D_c,k = L^2/(4 pi^2 k^2 tau_k),
    the same for every k if the modes are diffusive; and 1/tau_1 as the Kelvin-Voigt rate G/eta_s
    of the two-fluid picture (the same tau for every k).  A joint fit with one D_c and a joint
    fit with one tau (free amplitudes and offsets) are compared by their residuals -> `pref`."""
    if fine is None or cum is None or L.get('t_hold') is None:
        return None
    B = _disp_bins(cfg, R, fine)
    if B is None:
        return None
    zhat_all, idx = B
    Lp = float(R['plate_sep'])
    late = cum['ts'] >= L['halt_ts']
    if late.sum() < 1:
        late[-1] = True
    u_late_c = cum['ux'][late].mean(axis=0)
    u_late = u_late_c if len(u_late_c) == fine['ux'].shape[1] else np.interp(fine['zf'], cum['zf'], u_late_c)
    du = (u_late[None, :] - fine['ux']) / Lp
    t_lj = (fine['ts'] - L['t_hold']) * cfg.dt_lj
    zf = zhat_all[idx]
    kk = np.arange(1, cfg.DC_FINE_N_MODES + 1, dtype=float)
    S = np.sin(2.0 * np.pi * np.outer(zf, kk))                       # (n_bins, n_modes)
    a = np.linalg.lstsq(S, du[:, idx].T, rcond=None)[0].T            # (n_t, n_modes)
    hold = t_lj >= 0
    if hold.sum() < 6:
        return None
    w = hold & (t_lj <= (cfg.DC_FINE_FIT_T if cfg.DC_FINE_FIT_T else np.inf))
    th, ah = t_lj[w], a[w]
    n_tail = max(3, len(th) // 5)
    modes = []
    for j, k in enumerate(kk):
        y = ah[:, j]
        c0 = float(y[-n_tail:].mean()); A0 = float(y[0] - c0)
        noise = float(y[-n_tail:].std())
        try:
            popt, pcov = curve_fit(lambda t, A, tau, c: A * np.exp(-t / tau) + c, th, y, p0=(A0, max(th[-1] / 5.0, 1e-3), c0),
                                   bounds=([-np.inf, 1e-3, -np.inf], [np.inf, 1e7, np.inf]), maxfev=20000)
            perr = np.sqrt(np.diag(pcov))
        except Exception:
            popt, perr = (A0, np.nan, c0), (np.nan, np.nan, np.nan)
        A, tau, c = (float(v) for v in popt)
        modes.append(dict(k=int(k), A=A, tau=tau, tau_err=float(perr[1]), c=c, noise=noise,
                          Dc=float(Lp ** 2 / (4.0 * np.pi ** 2 * k ** 2 * tau)) if np.isfinite(tau) and tau > 0 else np.nan,
                          snr=float(abs(A) / noise) if noise > 0 else np.nan))
    # joint fits over the hold window (free amplitude + offset per mode): one D_c vs one tau
    Y = du[w][:, idx].ravel()

    def _resid(E):                                                   # E: (n_t, n_modes) decay factors
        X = np.vstack([np.hstack([E[i][None, :] * S, S]) for i in range(len(th))])
        coef = np.linalg.lstsq(X, Y, rcond=None)[0]
        return float(np.sum((X @ coef - Y) ** 2))
    r_diff = lambda Dc: _resid(np.exp(-4.0 * np.pi ** 2 * np.outer(th, kk ** 2) * Dc / Lp ** 2))
    r_one = lambda lt: _resid(np.exp(-np.outer(th, np.ones_like(kk)) / np.exp(lt)))
    Dc_joint = float(minimize_scalar(r_diff, bounds=cfg.DC_FINE_BOUNDS, method='bounded').x)
    tau_joint = float(np.exp(minimize_scalar(r_one, bounds=(np.log(1e-2), np.log(1e6)), method='bounded').x))
    res_d, res_1 = r_diff(Dc_joint), r_one(np.log(tau_joint))
    ratio = res_1 / res_d if res_d > 0 else np.nan
    pref = 'diffusive (tau_k ~ 1/k^2)' if ratio > 1.1 else ('one time for every mode (Kelvin-Voigt)' if ratio < 1 / 1.1 else 'undecided')
    dt_snap = float(np.median(np.diff(fine['ts']))) * cfg.dt_lj if len(fine['ts']) > 1 else np.nan
    return dict(t_lj=t_lj, du=du, a=a, idx=idx, zf=zf, zhat_all=zhat_all, kk=kk, S=S, hold=hold, w=w, modes=modes, L=Lp,
                Dc_joint=Dc_joint, tau_joint=tau_joint, res_ratio=float(ratio), pref=pref, n_hold=int(hold.sum()),
                n_drive=int((~hold).sum()), dt_snap=dt_snap, hold_T=float(t_lj[-1]), ts=fine['ts'],
                at_bound=(Dc_joint >= 0.999 * cfg.DC_FINE_BOUNDS[1] or Dc_joint <= 1.001 * cfg.DC_FINE_BOUNDS[0]))


def _finish_unload(cfg, R, L, say):
    """Residual stresses of the Phase 4 unload hold (gamma driven back to 0): plateau
    sigma'_xz (profile interior), sigma^t_xz (series) and the plate sigma_xz, each as an
    INCREMENT from the gamma = 0 reference with CIs in quadrature; plus P_th and N1/N2."""
    Rf = R.get('ref')
    im = R['interior']
    res = {}
    if L.get('prof_net') is not None:
        bins = L['prof_net_plat']['xz'][im]
        bins = bins[np.isfinite(bins)]
        m = float(np.mean(bins))
        h = uni.block_half(_interior_series(L['prof_net']['xz'], im)[L['prof_plat']], bins, cfg.ci_level)      # time blocks (2026-12-16)
        rv = Rf['net_xz_int'] if (Rf and 'net_xz_int' in Rf) else 0.0
        rh = Rf['net_xz_int_half'] if (Rf and 'net_xz_int_half' in Rf) else 0.0
        half = np.hypot(h, rh)
        res['net'] = dict(v=float(m - rv), lo=float(m - rv - half), hi=float(m - rv + half), abs=float(m), ref=rv)
    if 'PF' in L:
        p = L['PF']
        b_xz = L['pore_plat']['xz'] if 'pore_plat' in L else 0.0
        rv = Rf['S_ref'] if Rf else 0.0
        rh = 0.5 * (Rf['S_ref_hi'] - Rf['S_ref_lo']) if Rf else 0.0
        half = np.sqrt((0.5 * (p['hi'] - p['lo'])) ** 2 + rh ** 2)
        v = p['mean'] - b_xz - rv
        res['ser'] = dict(v=v, lo=v - half, hi=v + half, abs=p['mean'] - b_xz, ref=rv)
    S = L.get('series')
    if S is not None and 'S_plate' in S:
        t1 = float(L['ts'][-1])
        w = (S['step'] >= L['t_hold']) & (S['step'] <= t1)
        if w.sum() >= 4:
            L['PF_plate'] = plateau_window(S['step'][w], S['S_plate'][w], cfg.plateau_frac_auto, cfg.ci_level)
            L['plate_series'] = dict(step=S['step'], S=S['S_plate'])
            p = L['PF_plate']
            rv = Rf['S_plate_ref'] if (Rf and 'S_plate_ref' in Rf) else 0.0
            rh = 0.5 * (Rf['S_plate_ref_hi'] - Rf['S_plate_ref_lo']) if (Rf and 'S_plate_ref' in Rf) else 0.0
            half = np.sqrt((0.5 * (p['hi'] - p['lo'])) ** 2 + rh ** 2)
            v = p['mean'] - rv
            res['plate'] = dict(v=v, lo=v - half, hi=v + half, abs=p['mean'], ref=rv)
    L['residual'] = res
    for key, name in (('net', "sigma'_xz profile, interior"), ('ser', 'sigma^t_xz series, plateau'), ('plate', 'plate sigma_xz, plateau')):
        r = res.get(key)
        if r:
            say(f"  residual {name}: {r['v']:+.5f} [{r['lo']:+.5f}, {r['hi']:+.5f}]  (absolute {r['abs']:+.5f}, reference {r['ref']:+.5f} subtracted)")
    tp, tsv = L['tensor_p'], L['tensor_s']
    tt = tp + (tsv if tsv is not None else 0.0)
    pl = L['plat']
    L['N1_p'] = mean_ci((tp[:, CI['xx']] - tp[:, CI['yy']])[pl], cfg.ci_level)
    L['N2_p'] = mean_ci((tp[:, CI['yy']] - tp[:, CI['zz']])[pl], cfg.ci_level)
    L['N1_t'] = mean_ci((tt[:, CI['xx']] - tt[:, CI['yy']])[pl], cfg.ci_level)
    L['N2_t'] = mean_ci((tt[:, CI['yy']] - tt[:, CI['zz']])[pl], cfg.ci_level)
    L['Pth_ts'] = (tt[:, CI['xx']] + tt[:, CI['yy']] + tt[:, CI['zz']]) / 3.0
    L['Pth'] = mean_ci(L['Pth_ts'][pl], cfg.ci_level)
    L['sxz_p_ts'] = tp[:, CI['xz']]
    L['sxz_t_ts'] = tt[:, CI['xz']]
    say(f"  P_th (plateau): {L['Pth'][0]:.4f};  N1_t = {L['N1_t'][0]:+.4f}, N2_t = {L['N2_t'][0]:+.4f}  (loaded-state values in the level printout)")
    L['Dc'] = None
    return L


def fit_disp_profile(cfg, R, L, lvl):
    """Steady CUMULATIVE displacement profile u_x(z) of one level (disp_x_polymer_cum: displace/atom never
    reset after the gamma = 0 reference; plateau mean minus the reference-window profile) and the line through
    its interior: slope = du_x/dz = the shear strain of the network -- the counterpart of
    uniaxial.fit_disp_profile (z does not change under shear, so the current-z bins need no conversion).
    Fitted bins: populated, between the plate / face planes, DISP_TRIM_BINS dropped at each end.
    CI half-width = max(least-squares, frame-to-frame t-interval).  None without the file."""
    D = read_disp(cfg.path('disp_x_polymer_cum', lvl))
    if D is None or not np.isfinite(R.get('LZ', np.nan)):
        return None
    pl = D['ts'] >= L['halt_ts']
    if not pl.any():
        pl[-1] = True
    Nc, ux = D['N'][pl], D['ux'][pl].copy()
    ref = (R.get('ref') or {}).get('ux_cum_ref')
    have_ref = ref is not None and ref.shape == ux.shape[1:]
    if have_ref:
        ux -= ref[None, :]
    w = Nc.sum(axis=0)
    um = np.where(w > 0, (ux * Nc).sum(axis=0) / np.maximum(w, 1), 0.0)
    zf = D['zf']
    z = zf * R['LZ'] + (R['zlo_abs'] if np.isfinite(R.get('zlo_abs', np.nan)) else 0.0)
    ok = Nc.mean(axis=0) > cfg.Ncount_min
    if np.isfinite(R.get('zf_bot', np.nan)) and np.isfinite(R.get('zf_top', np.nan)):
        ok &= (zf > R['zf_bot']) & (zf < R['zf_top'])
    idx = np.where(ok)[0]
    trim = int(max(cfg.DISP_TRIM_BINS, 0))
    inner = idx[trim:len(idx) - trim] if len(idx) > 2 * trim + 3 else idx
    if len(inner) < 3:
        return None
    coef, cov = np.polyfit(z[inner], um[inner], 1, cov=True)
    slope, icpt = float(coef[0]), float(coef[1])
    resid = um - (slope * z + icpt)
    ss = np.sum((um[inner] - um[inner].mean()) ** 2)
    R2 = float(1.0 - np.sum(resid[inner] ** 2) / ss) if ss > 0 else np.nan
    half_lsq = float(stats.t.ppf(0.5 + cfg.ci_level / 2, max(len(inner) - 2, 1)) * np.sqrt(max(cov[0, 0], 0.0)))
    pf, half_frames = [], 0.0
    if len(ux) >= 2:
        pf = np.array([np.polyfit(z[inner], row[inner], 1)[0] for row in ux])
        half_frames = float(stats.t.ppf(0.5 + cfg.ci_level / 2, len(pf) - 1) * pf.std(ddof=1) / np.sqrt(len(pf)))
    half = max(half_lsq, half_frames)
    return dict(z=z, u=um, idx=idx, inner=inner, slope=slope, icpt=icpt, resid=resid, R2=R2, gamma=slope,
                lo=slope - half, hi=slope + half, half=half, half_lsq=half_lsq, half_frames=half_frames,
                n_frames=int(pl.sum()), ts=D['ts'][pl], ref_subtracted=bool(have_ref))


def _strains(cfg, R, L, lvl, say):
    """Every strain measure of the level and the one G and kappa divide by (cfg.G_STRAIN with its fallback
    chain disp -> rg -> trk -> applied) -- uniaxial._strain_for_M for shear.  On entry L['gamma'] is the
    prescribed boundary strain; on exit it is the chosen one (L['gamma_src'], L['gamma_half']) and the
    prescribed strain is kept as L['gamma_applied']."""
    Rf = R.get('ref') or {}
    L['gamma_applied'] = float(L['gamma'])
    t1 = float(L['ts'][-1])
    # tracking slabs (simple_shear): plateau of the block-averaged series minus the gamma = 0 reading
    S = read_series(cfg.path('stress_series', lvl)) if cfg.two_pist else None
    if S is not None and 'gamma' in S and (S['step'] >= L['t_hold']).sum() >= 4:
        hold = S['step'] >= L['t_hold']
        p = plateau_window(S['step'][hold], S['gamma'][hold], cfg.plateau_frac_auto, cfg.ci_level)
        L['PF_gamma'] = p
        L['gamma_trk'] = float(p['mean'] - Rf.get('gamma_ref', 0.0))
        L['gamma_trk_half'] = float(np.hypot(0.5 * (p['hi'] - p['lo']), Rf.get('gamma_ref_half', 0.0)))
    # Rg-based shear strain: (Rg_xz - Rg_xz,ref) / Rg_zz^2 over the plateau window
    RG = R.get('rg')
    if RG is not None and 'rg_xz_ref' in Rf:
        w = (RG[:, 0] >= L['halt_ts']) & (RG[:, 0] <= t1)
        if w.any():
            L['gamma_rg'] = float(np.mean((RG[w, 2] - Rf['rg_xz_ref']) / RG[w, 1]))
    # steady displacement profile
    L['disp_prof'] = D = fit_disp_profile(cfg, R, L, lvl)
    if D is not None:
        L['gamma_disp'], L['gamma_disp_half'] = D['gamma'], D['half']
    chain = {'disp': ('disp', 'rg', 'trk', 'applied'), 'rg': ('rg', 'trk', 'applied'), 'trk': ('trk', 'applied'),
             'applied': ('applied',)}.get(cfg.G_STRAIN)
    if chain is None:
        raise ValueError(f"G_STRAIN must be 'disp', 'rg', 'trk' or 'applied' (got {cfg.G_STRAIN!r})")
    for src in chain:
        if np.isfinite(L.get('gamma_' + src, np.nan)):
            L['gamma'], L['gamma_src'], L['gamma_half'] = float(L['gamma_' + src]), src, float(L.get(f'gamma_{src}_half', 0.0))
            break
    say(f"  strain: {'driven-layer' if cfg.two_pist else 'plate-based'} (prescribed) {L['gamma_applied']:.5f} (target {L['gamma_target']})"
        + (f" | displacement-profile slope {D['gamma']:.5f} [{D['lo']:.5f}, {D['hi']:.5f}] (R^2 = {D['R2']:.4f}, {len(D['inner'])} interior bins, "
           f"{D['n_frames']} plateau frame(s){'' if D['ref_subtracted'] else ', NO reference profile'})" if D is not None else '')
        + (f" | Rg {L['gamma_rg']:.5f}" if 'gamma_rg' in L else '')
        + (f" | tracking slabs {L['gamma_trk']:.5f} ± {L['gamma_trk_half']:.5f}" if 'gamma_trk' in L else '')
        + f" | surface-COM {L.get('gamma_surf', np.nan):.5f};  plate_sep = {L['plate_sep']:.2f}")
    say(f"  G, kappa divide by gamma_{L['gamma_src']} = {L['gamma']:.5f} (G_STRAIN = {cfg.G_STRAIN!r})"
        + ('' if L['gamma_src'] == cfg.G_STRAIN else f"  -- FALLBACK: no gamma_{cfg.G_STRAIN} for this level"))


def load_level(cfg, R, lvl, verbose=True, phase='c'):
    """Everything for ONE shear-strain level `lvl` (string, e.g. "0.1"): strain history,
    bulk stress tensors, z-profiles (polymer, swap-corrected solvent, total, NETWORK
    sigma' = sigma^t - p_pore), the fine sigma^t_xz series + plateau, G (profile and
    series estimators from sigma'_xz, increments from gamma = 0; polymer-partial check),
    N1/N2, P_th; and, for the two-piston deck run with UNLOAD=1, the level's UNLOAD
    (phase 'u', files _u<lvl>: residual stresses, loaded as L['U']) with the D_c of its
    transverse relaxation (fit_Dc_unload) and kappa = D_c/G.  lvl = 'unload' reads the old
    simple_shear_plates deck's single Phase 4 unload.  Returns a dict L, or None if the core files
    are missing."""
    say = print if verbose else (lambda *a, **k: None)
    unload = str(lvl) == 'unload' or phase == 'u'
    if str(lvl) == 'unload' and cfg.two_pist:    # the two-piston deck unloads per level (phase 'u'), not once at the end
        return None
    L = dict(lvl=lvl, gamma_target=(0.0 if unload else float(lvl)), is_unload=unload, phase=phase)
    say('\n=== ' + ('UNLOAD (Phase 4: plates back to gamma = 0, residual-stress hold)' if str(lvl) == 'unload' else
                   f'UNLOAD of level _g{lvl} (Phase 2c: grips back to gamma = 0, relaxation hold; files _u{lvl})' if phase == 'u' else
                   f'level _g{lvl}  (target shear strain {float(lvl):.4f})') + ' ===')
    ts, tp = read_tensor(cfg.path('stress_tensor_polymer', lvl, phase=phase))
    if tp is None:
        say(f'  {"unload" if unload else "level " + str(lvl)}: stress_tensor_polymer file missing -- skipping' + ('' if unload else ' level'))
        return None
    _, tsv = read_tensor(cfg.path('stress_tensor_solvent', lvl, phase=phase))
    L['ts'], L['tensor_p'], L['tensor_s'] = ts, tp, tsv
    t0, t1 = float(ts[0]), float(ts[-1])
    nfreq = float(ts[1] - ts[0]) if len(ts) > 1 else 0.0
    L['t_hold'] = t0 - nfreq                     # the hold started one averaging epoch before the first row
    L['halt_ts'] = int(t1 - cfg.plateau_frac * (t1 - t0))
    L['plat'] = ts >= L['halt_ts']
    if L['plat'].sum() < 1:
        L['plat'][-1] = True
    say(f'  hold: {len(ts)} tensor snapshots, steps {int(t0)} -> {int(t1)} (hold start ~{int(L["t_hold"])});  '
        f'plateau window: steps >= {L["halt_ts"]} (last {cfg.plateau_frac:.0%}, {int(L["plat"].sum())} snapshots)')

    # ---- strain: plate-based gamma (prescribed), surface-COM gamma (slip diagnostic) ----
    SS = uni.load2c(cfg.path('shear_strain', lvl, phase=phase), 4)
    if SS is not None:
        L['strain_ts'], L['gamma_ts'] = SS[:, 0], SS[:, 3]
        L['plate_sep'] = float(SS[0, 2])
        pl = SS[:, 0] >= L['halt_ts']
        L['gamma'] = float(np.mean(SS[pl, 3])) if pl.any() else float(SS[-1, 3])
    else:
        L['gamma'] = L['gamma_target']
        L['plate_sep'] = R['plate_sep']
        say('  NOTE: no shear_strain file -> gamma = the target value')
    SU = uni.load2c(cfg.path('shear_strain_surface', lvl, phase=phase), 3)
    if SU is not None:
        L['surf_ts'], L['gamma_surf_ts'] = SU[:, 0], SU[:, 2]
        pl = SU[:, 0] >= L['halt_ts']
        L['gamma_surf'] = float(np.mean(SU[pl, 2])) if pl.any() else float(SU[-1, 2])
    if unload:
        L['gamma_applied'], L['gamma_src'], L['gamma_half'] = L['gamma'], 'applied', 0.0
    else:
        _strains(cfg, R, L, lvl, say)
    g = L['gamma']

    # ---- profiles (bulk z-bins): polymer, solvent (swap-corrected), total, network ----
    pp = read_profiles(cfg.path('stress_profile_z_polymer', lvl, phase=phase))
    sp = read_profiles(cfg.path('stress_profile_z_solvent', lvl, phase=phase))
    if sp is not None:
        _swap_correct(cfg, R, sp)
        L['swap'] = _swap_fraction(R, sp)
    L['prof_p'], L['prof_s'] = pp, sp
    im = R['interior']
    if pp is not None:
        pl_p = pp['ts'] >= L['halt_ts']
        if pl_p.sum() < 1:
            pl_p[-1] = True
        L['prof_plat'] = pl_p
        L['prof_p_plat'] = {c: np.nanmean(pp['stack'][c][pl_p], axis=0) for c in COMP}
        if sp is not None:
            n = len(pp['ts'])
            L['prof_t'] = {c: pp['stack'][c] + sp['stack'][c] for c in COMP}
            L['pore'] = pore_baseline(cfg, R, L['prof_t'], n)
            L['prof_net'] = {c: L['prof_t'][c] - L['pore'][c][:, None] for c in COMP}
            L['prof_t_plat'] = {c: np.nanmean(L['prof_t'][c][pl_p], axis=0) for c in COMP}
            L['prof_net_plat'] = {c: np.nanmean(L['prof_net'][c][pl_p], axis=0) for c in COMP}
            L['pore_plat'] = {c: float(np.nanmean(L['pore'][c][pl_p])) for c in COMP}
            L['Pth_prof'] = (L['prof_t']['xx'] + L['prof_t']['yy'] + L['prof_t']['zz']) / 3.0
            raw = {c: pp['stack'][c] + sp['stack_raw'][c] for c in DIAG}
            L['Pth_prof_raw'] = (raw['xx'] + raw['yy'] + raw['zz']) / 3.0
            L['Pth_prof_int_ts'] = _interior_series(L['Pth_prof'], im)
            L['Pth_prof_raw_int_ts'] = _interior_series(L['Pth_prof_raw'], im)
            L['Pth_prof_int'] = mean_ci(L['Pth_prof_int_ts'][pl_p], cfg.ci_level)
            L['Pth_prof_raw_int'] = mean_ci(L['Pth_prof_raw_int_ts'][pl_p], cfg.ci_level)
            L['swap_plat'] = float(np.nanmean(L['swap'][pl_p]))
            if R.get('static_groups'):
                say(f"  static solv_bulk group behind the plates: {L['swap'][0]:.1%} (first snapshot) -> {L['swap_plat']:.1%} (plateau)"
                    + (';  solvent profile rescaled by the reference count (SWAP_CORR)' if R.get('swap_corr') else ''))
            else:
                say(f"  profiled solvent behind the plates (film): {L['swap_plat']:.1%} (plateau)")
            say(f"  p_pore ({R['pore_mode']}, plateau): " + '  '.join(f"{c} {L['pore_plat'][c]:+.4f}" for c in COMP))

    # ---- fine series + plateau window (the analog of the piston force): TOTAL sigma^t_xz ----
    S = read_series(cfg.path('stress_series', lvl, phase=phase))
    L['series'] = S
    if S is not None:
        S['st_xz'] = S['sp_xz'] + S['ss_xz']
        hold = S['step'] >= L['t_hold']
        if hold.sum() >= 4:
            L['PF'] = plateau_window(S['step'][hold], S['st_xz'][hold], cfg.plateau_frac_auto, cfg.ci_level)
            p = L['PF']
            say(f"  series plateau <sigma^t_xz> = {p['mean']:+.5f} [{p['lo']:+.5f}, {p['hi']:+.5f}]  "
                f"(auto window last {p['frac']:.0%} of the hold, n={p['n']}, block={p['block']}, tau~{p['tau']:.1f})"
                + ('  DRIFT WARNING: no drift-free window -- extend the hold' if p.get('warn') else ''))
    else:
        say('  NOTE: no stress_series file -> G_series skipped')

    # ---- G: network (profile) and series estimators from sigma'_xz, increments from gamma = 0;
    #      polymer-partial estimator kept as the check ----
    Rf = R.get('ref')
    sub = bool(cfg.G_SUBTRACT_REF) and Rf is not None
    L['G_ref'] = 'measured' if sub else ('absent' if cfg.G_SUBTRACT_REF else 'off')
    L['G'] = {}
    if unload:
        return _finish_unload(cfg, R, L, say)

    def _est(bins, stack, ref_v, ref_h):
        """bins = the plateau-averaged interior profile, stack = the profile of every snapshot.  CI (2026-12-16): the t-interval
        over the plateau's time blocks (was the scatter over the bins), the reference's in quadrature."""
        bins = bins[np.isfinite(bins)]
        blocks = _interior_series(stack, im)[L['prof_plat']]
        s = float(np.mean(bins))
        h = uni.block_half(blocks, bins, cfg.ci_level)
        m, half = (s - ref_v) / g, np.hypot(h, ref_h) / abs(g)
        return dict(G=float(m), lo=float(m - half), hi=float(m + half), abs=s / g, abs_lo=float(s / g - h / abs(g)),
                    abs_hi=float(s / g + h / abs(g)), ref=ref_v, nbins=len(bins), nblocks=len(blocks), sigma=s)

    if L.get('prof_net') is not None:
        rv = Rf['net_xz_int'] if (sub and 'net_xz_int' in Rf) else 0.0
        rh = Rf['net_xz_int_half'] if (sub and 'net_xz_int_half' in Rf) else 0.0
        L['G']['net'] = _est(L['prof_net_plat']['xz'][im], L['prof_net']['xz'], rv, rh)
        L['G']['net']['pore'] = L['pore_plat']['xz']
    if pp is not None:
        rv = Rf['sp_xz_int'] if sub else 0.0
        rh = Rf['sp_xz_int_half'] if sub else 0.0
        L['G']['pp'] = _est(L['prof_p_plat']['xz'][im], pp['stack']['xz'], rv, rh)
        if 'net' in L['G']:
            sn = L['G']['net']['sigma']
            L['G']['pp']['solvent_share'] = float((sn - L['G']['pp']['sigma']) / max(abs(sn), 1e-30))
    if 'PF' in L:
        p = L['PF']
        b_xz = L['pore_plat']['xz'] if 'pore_plat' in L else 0.0
        rv = Rf['S_ref'] if sub else 0.0
        rh = 0.5 * (Rf['S_ref_hi'] - Rf['S_ref_lo']) if sub else 0.0
        half = np.sqrt((0.5 * (p['hi'] - p['lo'])) ** 2 + rh ** 2) / g
        v = (p['mean'] - b_xz - rv) / g
        L['G']['ser'] = dict(G=v, lo=v - half, hi=v + half, abs=(p['mean'] - b_xz) / g, abs_lo=(p['lo'] - b_xz) / g,
                             abs_hi=(p['hi'] - b_xz) / g, ref=rv, sigma=p['mean'] - b_xz, pore=b_xz)
    PS = None
    if S is not None and 'S_plate' in S:
        PS = dict(step=S['step'], S=S['S_plate'])
        L['plate_series'] = PS
    elif R.get('plate_S') is not None:
        PS = R['plate_S']
    if PS is not None:
        w = (PS['step'] >= L['t_hold']) & (PS['step'] <= t1)
        if w.sum() >= 4:
            L['PF_plate'] = plateau_window(PS['step'][w], PS['S'][w], cfg.plateau_frac_auto, cfg.ci_level)
            p = L['PF_plate']
            rv = Rf['S_plate_ref'] if (sub and 'S_plate_ref' in Rf) else 0.0
            rh = 0.5 * (Rf['S_plate_ref_hi'] - Rf['S_plate_ref_lo']) if (sub and 'S_plate_ref' in Rf) else 0.0
            half = np.sqrt((0.5 * (p['hi'] - p['lo'])) ** 2 + rh ** 2) / g
            v = (p['mean'] - rv) / g
            L['G']['plate'] = dict(G=v, lo=v - half, hi=v + half, abs=p['mean'] / g, abs_lo=p['lo'] / g, abs_hi=p['hi'] / g,
                                   ref=rv, sigma=p['mean'])
    if L.get('gamma_half'):
        # measured network strain: its CI enters every G = sigma/gamma in quadrature (as eps_M's into M)
        rel = L['gamma_half'] / max(abs(g), 1e-30)
        for d in L['G'].values():
            for v, lo, hi in (('G', 'lo', 'hi'), ('abs', 'abs_lo', 'abs_hi')):
                if v in d and lo in d:
                    half = float(np.hypot(0.5 * (d[hi] - d[lo]), abs(d[v]) * rel))
                    d[lo], d[hi] = d[v] - half, d[v] + half
    how = 'increment from gamma = 0' if sub else ('ABSOLUTE (no _ref files)' if cfg.G_SUBTRACT_REF else 'absolute')
    for key, name in (('net', "G_network (sigma'_xz profile, interior bins)"), ('ser', "G_series  (sigma^t_xz series, plateau window)"),
                      ('plate', 'G_plate   (' + ('face-layer' if cfg.two_pist else 'plate') + ' x-force / area, plateau window)'),
                      ('pp', 'G_polymer (sigma_p,xz partial -- check only)')):
        Gd = L['G'].get(key)
        if Gd:
            say(f"  {name} = {Gd['G']:.4f} [{Gd['lo']:.4f}, {Gd['hi']:.4f}]  ({how}"
                + (f"; ref {Gd['ref']:+.5f} subtracted; absolute {Gd.get('abs', np.nan):.4f}" if sub else '')
                + (f"; {Gd['nbins']} bins, CI from {Gd['nblocks']} time blocks" if 'nbins' in Gd else '')
                + (f"; solvent share of sigma'_xz {Gd['solvent_share']:+.1%}" if 'solvent_share' in Gd else '') + ')')

    # ---- normal stress differences and P_th from the bulk tensors (static bulk groups) ----
    tt = tp + (tsv if tsv is not None else 0.0)
    pl = L['plat']
    L['N1_p'] = mean_ci((tp[:, CI['xx']] - tp[:, CI['yy']])[pl], cfg.ci_level)
    L['N2_p'] = mean_ci((tp[:, CI['yy']] - tp[:, CI['zz']])[pl], cfg.ci_level)
    L['N1_t'] = mean_ci((tt[:, CI['xx']] - tt[:, CI['yy']])[pl], cfg.ci_level)
    L['N2_t'] = mean_ci((tt[:, CI['yy']] - tt[:, CI['zz']])[pl], cfg.ci_level)
    L['Pth_ts'] = (tt[:, CI['xx']] + tt[:, CI['yy']] + tt[:, CI['zz']]) / 3.0
    L['Pth'] = mean_ci(L['Pth_ts'][pl], cfg.ci_level)
    L['sxz_p_ts'] = tp[:, CI['xz']]
    L['sxz_t_ts'] = tt[:, CI['xz']]
    say(f"  P_th (plateau): {'static-group' if R.get('static_groups') else 'bulk'} tensor {L['Pth'][0]:.4f} [{L['Pth'][1]:.4f}, {L['Pth'][2]:.4f}]"
        + ((f";  profile interior {L['Pth_prof_int'][0]:.4f}" + (f" (swap-corrected; raw {L['Pth_prof_raw_int'][0]:.4f})" if R.get('swap_corr') else '')) if 'Pth_prof_int' in L else '')
        + f"  (P_bath {cfg.P_BARO});  "
        f"N1_t/sigma^t_xz = {L['N1_t'][0] / max(abs(np.nanmean(L['sxz_t_ts'][pl])), 1e-30):+.3f}, "
        f"N2_t/sigma^t_xz = {L['N2_t'][0] / max(abs(np.nanmean(L['sxz_t_ts'][pl])), 1e-30):+.3f}")

    # ---- the UNLOAD of this level (two-piston deck, UNLOAD=1): residual stresses, D_c of the relaxation, kappa ----
    L['Dc'], L['kappa'], L['U'] = None, {}, None
    if cfg.DC_UNLOAD and cfg.two_pist:
        L['U'] = load_level(cfg, R, lvl, verbose=verbose, phase='u')
        if L['U'] is not None:
            L['Dc'] = fit_Dc_unload(cfg, R, L['U'], read_disp(cfg.path('disp_x_polymer_cum', lvl, phase='u')))
            if L['Dc'] is None:
                say('  NOTE: no D_c from the unload (no disp_x_polymer_cum_u file, no plate_sep, or too few bins / blocks)')
            else:
                F = L['Dc']
                say(f"  D_c (unload: lag of the cumulative displacement to its late plateau, {F['n_blocks']} blocks, "
                    f"k <= {int(F['kk'][-1])}) = {F['Dc']:.4e} sigma^2/tau  (R^2 {F['R2']:.3f}; L = {F['L']:.2f}; tau_1 = L^2/(pi^2 D_c) = {F['tau1']:.0f} tau;"
                    f" relaxation hold {F['hold_T']:.0f} tau)" + ('   AT THE SEARCH BOUND -- not a measurement' if F['at_bound'] else ''))
                say(f"    one-time alternative: tau = {F['tau_one']:.1f} tau (= G/eta_s rate {1.0 / F['tau_one']:.3g}/tau);  residual one-tau / diffusive = {F['res_ratio']:.2f} -> {F['pref']}")
                for key in ('net', 'ser'):
                    Gd = L['G'].get(key)
                    if Gd and Gd['G'] > 0 and Gd['lo'] > 0:
                        L['kappa'][key] = dict(k=F['Dc'] / Gd['G'], lo=F['Dc'] / Gd['hi'], hi=F['Dc'] / Gd['lo'])
                if L['kappa']:
                    say('  kappa = D_c(unload)/G:  ' + '   '.join(f"{k}: {v['k']:.4e} [{v['lo']:.4e}, {v['hi']:.4e}]" for k, v in L['kappa'].items()))
        else:
            say('  no unload files for this level (run without UNLOAD=1): D_c from the unload skipped')
    L['Dc_val'], L['Dc_src'] = (L['Dc']['Dc'], 'unload relaxation') if L['Dc'] is not None else (None, None)
    # ---- the FINE file (DISP_FINE_NFREQ runs, fast drive): the hold's own transient; the D_c of a load-only run ----
    L['Dc_fine'] = None
    if cfg.DC_USE_FINE and phase == 'c':
        fine = read_disp(cfg.path('disp_x_polymer_fine', lvl))
        if fine is not None:
            L['Dc_fine'] = fit_Dc_fine(cfg, R, fine, read_disp(cfg.path('disp_x_polymer_cum', lvl)), L)
    if L['Dc_fine'] is not None:
        F = L['Dc_fine']
        say(f"  FINE file: {F['n_drive']} drive + {F['n_hold']} hold snapshots every {F['dt_snap']:.2f} tau, hold window {F['hold_T']:.0f} tau;  "
            f"mode times tau_k = " + ', '.join(f"{m['tau']:.1f}" for m in F['modes']) + ' tau  (S/N '
            + ', '.join(f"{m['snr']:.1f}" for m in F['modes']) + ')')
        say(f"    diffusive reading per mode D_c,k = " + ', '.join(f"{m['Dc']:.3g}" for m in F['modes'])
            + f" sigma^2/tau;  joint one-D_c fit {F['Dc_joint']:.3g}{' (AT BOUND)' if F['at_bound'] else ''};  joint one-tau fit {F['tau_joint']:.1f} tau"
            f" (= G/eta_s rate {1.0 / F['tau_joint']:.3g}/tau);  residual one-tau / diffusive = {F['res_ratio']:.2f} -> {F['pref']}")
        if L['Dc'] is None and not F['at_bound']:          # no unload: kappa from the fine-file joint D_c
            L['Dc_val'], L['Dc_src'] = F['Dc_joint'], 'hold transient (fine file, joint one-D_c fit)'
            for key in ('net', 'ser'):
                Gd = L['G'].get(key)
                if Gd and Gd['G'] > 0 and Gd['lo'] > 0:
                    L['kappa'][key] = dict(k=F['Dc_joint'] / Gd['G'], lo=F['Dc_joint'] / Gd['hi'], hi=F['Dc_joint'] / Gd['lo'])
            if L['kappa']:
                say('  kappa = D_c(fine)/G:  ' + '   '.join(f"{k}: {v['k']:.4e} [{v['lo']:.4e}, {v['hi']:.4e}]" for k, v in L['kappa'].items()))
    elif phase == 'c':
        say('  no fine displacement file for this level (DISP_FINE_NFREQ = 0 run): D_c from the hold transient skipped')
    return L


# ===========================================================================
#  5. EXPANSE SYNC
# ===========================================================================
_REF_DAT = ('stress_tensor_polymer_ref', 'stress_tensor_solvent_ref', 'stress_profile_z_polymer_ref',
            'stress_profile_z_solvent_ref', 'stress_series_ref', 'disp_x_polymer_cum_ref')
_RUN_DAT = ('shear_strain', 'shear_strain_rg', 'plate_pressure', 'box_dimensions', 'box_bounds', 'gel_dimensions_rg', 'gel_volume_rg', 'gel_volume_bb')
_PROD_DAT = ('stress_tensor_polymer', 'stress_tensor_solvent', 'stress_profile_z_polymer', 'stress_profile_z_solvent',
             'stress_series', 'shear_strain', 'shear_strain_surface', 'disp_x_polymer_cum', 'disp_x_polymer_fine',
             'gel_dimensions_rg',
             'gel_dimensions_bb', 'gel_volume_rg', 'gel_volume_bb', 'box_dimensions', 'polymer_com')
_REQUIRED = ('stress_tensor_polymer', 'stress_profile_z_polymer', 'shear_strain')


def sync_files(cfg, levels=None):
    levels = cfg.STRAINS if levels is None else [str(l) for l in levels]
    if cfg.two_pist:                           # no unload phase in simple_shear
        levels = [l for l in levels if l != 'unload']
    data = [cfg.path(n) for n in _REF_DAT + _RUN_DAT]
    req = []
    for l in levels:
        data += [cfg.path(n, l) for n in _PROD_DAT]
        if l != 'unload':                      # the Phase 4 unload set (2026-09-25 deck) is optional
            req += [cfg.path(n, l) for n in _REQUIRED]
            if cfg.two_pist:                   # the level's unload (deck Phase 2c, UNLOAD=1 runs): optional
                data += [cfg.path(n, l, phase='u') for n in _PROD_DAT]
    return data, [], req


def sync_from_expanse(cfg, levels=None, force=False):
    """Pull every file the shear notebooks read from Expanse in ONE login (the
    uniaxial puller); the _ref files are optional for runs older than 2026-09-23."""
    data, traj, req = sync_files(cfg, levels)
    optional = ({cfg.path(n).name for n in _REF_DAT} | {cfg.path('box_bounds').name}
                | {cfg.path(n, 'unload').name for n in _PROD_DAT}
                | {cfg.path(n, l, phase='u').name for n in _PROD_DAT for l in cfg.STRAINS})
    uni.sync_pull(cfg, data, traj, req, optional, force, refresh=lambda: sync_files(cfg, levels))


# ===========================================================================
#  6. PLOTTING PRIMITIVES
# ===========================================================================
def mark_plates(ax, R, label=True):
    """Plate planes (dash-dot) with a 'plate' tag at the top of the axes."""
    for zf in (R.get('zf_bot'), R.get('zf_top')):
        if zf is not None and np.isfinite(zf):
            ax.axvline(zf, color='k', ls='-.', lw=1.5, alpha=0.85, zorder=4)
            if label:
                ax.text(zf, 1.005, R.get('plane_label', 'plate'), transform=ax.get_xaxis_transform(), ha='center', va='bottom',
                        fontsize=9, color='0.25', clip_on=False)


def shade_bulk(ax, R):
    b = R['in_bulk']
    if b.any():
        ax.axvspan(float(R['zf'][b].min()), float(R['zf'][b].max()), **GEL_SHADE)


def finish_axes(ax, ylabel, title):
    ax.set_xlabel(r'$z/L$  (gap direction)')
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(alpha=0.3)
    lo = R_XLIM[0] if R_XLIM else 0.0
    ax.set_xlim(lo, R_XLIM[1] if R_XLIM else 1.0)


R_XLIM = None


def _xlim_from(R):
    """Profile x-range: the WHOLE box (0..1 in z/L) so the film behind the plates, the
    plate planes and the gel are all visible (before 2026-09-25 the axes zoomed to the
    plates; the bulk-only files of the old deck simply show empty film bins)."""
    global R_XLIM
    R_XLIM = (0.0, 1.0)


def _save(fig, cfg, stem, lvl=None):
    return uni._save(fig, cfg, stem, lvl)


def post_hold(cfg, ts, stack):
    return subsample(np.asarray(ts), np.asarray(stack), cfg.n_curves)


def plot_evolution(ax, cfg, R, ts, stack, ylabel, title, ref=None, band=None, colorbar=True, legend=True):
    """Time-colored profiles (cividis), final curve bold black, bulk shaded, plate
    planes dash-dot; ref=(mean, lo, hi) draws the gamma = 0 reference dashed."""
    ts = np.asarray(ts)
    stack = np.asarray(stack)
    norm = Normalize(vmin=ts.min(), vmax=ts.max())
    cmap = plt.get_cmap(EVO_CMAP)
    zx = R['zf']
    b = R.get('shown', R['in_bulk'])
    if ref is not None:
        rm, rlo, rhi = ref
        ax.fill_between(zx[b], np.asarray(rlo)[b], np.asarray(rhi)[b], color=WONG['skyblue'], alpha=0.25, lw=0, zorder=1)
        ax.plot(zx[b], np.asarray(rm)[b], '--', color=WONG['blue'], lw=2.2, alpha=0.9, zorder=2, label=r'reference ($\gamma=0$)')
    for i in range(len(ts)):
        last = (i == len(ts) - 1)
        c = 'k' if last else cmap(norm(ts[i]))
        if band is not None:
            ax.fill_between(zx[b], (stack[i] - band[i])[b], (stack[i] + band[i])[b], color=c, alpha=(0.20 if last else 0.06), lw=0)
        ax.plot(zx[b], stack[i][b], '-', color=c, lw=(3.5 if last else 1.6), alpha=(1.0 if last else 0.75),
                zorder=(5 if last else 3), label=('final (plateau)' if last else None))
    ax.axhline(0, color='k', ls='--', lw=1, alpha=0.5)
    shade_bulk(ax, R)
    mark_plates(ax, R)
    finish_axes(ax, ylabel, title)
    if colorbar:
        sm = plt.cm.ScalarMappable(cmap=EVO_CMAP, norm=norm)
        sm.set_array([])
        ax.figure.colorbar(sm, ax=ax, fraction=0.046, pad=0.02).set_label('timestep')
        ax._tri_has_colorbar = True
    if ref is not None and legend:
        smart_legend(ax, fontsize=12)


def _final_profile(ax, R, zx_mask, m, lo, hi, color, label):
    b = R.get('shown', R['in_bulk'])
    ax.fill_between(R['zf'][b], np.asarray(lo)[b], np.asarray(hi)[b], color=color, alpha=0.25, lw=0, zorder=3)
    ax.plot(R['zf'][b], np.asarray(m)[b], '-', color=color, lw=2.8, zorder=4, label=label)


def _ref_profile(ax, R, key, comp):
    """Reference (gamma = 0) profile of `comp` from Rf[key] (prof_mean = polymer partial,
    prof_tot_mean = total, prof_net_mean = network sigma'), dashed with its band."""
    Rf = R.get('ref')
    if Rf is None:
        return None
    src = Rf.get(key)
    if src is None:
        return None
    m, lo, hi = src[comp]
    b = R.get('shown', R['in_bulk'])
    ax.fill_between(R['zf'][b], lo[b], hi[b], color='0.5', alpha=0.25, lw=0, zorder=1)
    ax.plot(R['zf'][b], m[b], '--', color='k', lw=2.0, alpha=0.9, zorder=2, label=r'reference ($\gamma=0$)')
    return m


def level_handles(levels, ref=False):
    h = [Line2D([0], [0], color=level_color(i), lw=3, label=fr'$\gamma={L["gamma"]:.3f}$') for i, L in enumerate(levels)]
    if ref:
        h.insert(0, Line2D([0], [0], color='k', ls='--', lw=2, label=r'reference ($\gamma=0$)'))
    return h


# ===========================================================================
#  7. FIGURES -- SINGLE LEVEL
# ===========================================================================
def fig_strain(cfg, R, levels, stem='strain_diagnostic'):
    """gamma vs step: solid plate-based gamma (prescribed), dashed surface-COM gamma
    (slip diagnostic), dotted target; shaded = plateau window."""
    fig, ax = plt.subplots(figsize=(10, 6.5), constrained_layout=True)
    any_ = False
    for i, L in enumerate(levels):
        col = level_color(i) if len(levels) > 1 else WONG['blue']
        if 'gamma_ts' not in L:
            continue
        any_ = True
        ax.plot(L['strain_ts'], L['gamma_ts'], '-', color=col, lw=2.2,
                label=(fr'$\gamma$ driven layers (target {L["lvl"]})' if cfg.two_pist else fr'$\gamma$ plate-based (target {L["lvl"]})'))
        if 'gamma_surf_ts' in L:
            ax.plot(L['surf_ts'], L['gamma_surf_ts'], '--', color=col, lw=1.5, alpha=0.7,
                    label=(r'$\gamma_{\rm trk}$ (interior tracking slabs, raw)' if cfg.two_pist else fr'$\gamma_{{\rm surf}}$ (polymer surface COM)'))
        ax.axvspan(L['halt_ts'], float(L['strain_ts'][-1]), color=col, alpha=0.06)
        ax.axhline(L['gamma_target'], color=col, ls=':', lw=1.0, alpha=0.6)
        ax.annotate(f"held: {sig(L.get('gamma_applied', L['gamma']), 4)}  " + (f"surf {sig(L.get('gamma_surf', np.nan), 4)}" if L.get('gamma_src', 'applied') == 'applied'
                                                                    else f"network ({L['gamma_src']}) {sig(L['gamma'], 4)}"),
                    (L['strain_ts'][-1], L['gamma_ts'][-1]), textcoords='offset points', xytext=(-6, 9), ha='right',
                    va='bottom', fontsize=10, color=col, bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='none', alpha=0.8))
    ax.set_xlabel('time step')
    if cfg.two_pist:
        ax.set_ylabel(r'shear strain  $\gamma = \Delta x_{\rm layers}/H_{\rm layers}$')
        ax.set_title('Strain diagnostic: solid = driven-layer $\\gamma$ (prescribed), dashed = interior tracking slabs,\n'
                     'dotted = target, shaded = plateau window;  "network" = the strain $G$ divides by (G_STRAIN)', fontsize=15)
    else:
        ax.set_ylabel(r'shear strain  $\gamma = \Delta x_{\rm plates}/L_{\rm plates}$')
        ax.set_title('Strain diagnostic: solid = plate-based $\\gamma$ (prescribed), dashed = surface COM,\n'
                     'dotted = target, shaded = plateau window', fontsize=15)
    ax.grid(alpha=0.3)
    smart_legend(ax, fontsize=10)
    if not any_:
        plt.close(fig)
        print('strain diagnostic skipped (no shear_strain files)')
        return None
    return _save(fig, cfg, stem, levels[0]['lvl'] if len(levels) == 1 else None)


def _stress_evo_panels(cfg, R, L, kind, stem, suptitle):
    """1 x 4 evolution panels (xz, xx, yy, zz) of kind 't' (total) or 'p' (polymer).
    Normal components are compression-positive and drawn / P_bath (the uniaxial panels)."""
    if L.get('prof_p') is None or (kind == 't' and L.get('prof_t') is None):
        print(f'{stem} skipped (profile files missing)')
        return None
    comps = ('xz', 'xx', 'yy', 'zz')
    fig, axes = plt.subplots(1, 4, figsize=(30, 6.5), constrained_layout=True)
    fig.suptitle(suptitle, fontsize=13, fontweight='bold')
    stacks = L['prof_t'] if kind == 't' else L['prof_p']['stack']
    for k, (ax, comp) in enumerate(zip(axes, comps)):
        ts, ev = post_hold(cfg, L['prof_p']['ts'], stacks[comp])
        Rf = R.get('ref')
        ref = None
        if Rf is not None:
            src = Rf.get('prof_tot_mean' if kind == 't' else 'prof_mean')
            if src is not None:
                ref = src[comp]
        lab = (r'$\sigma^t_{%s}$' % comp) if kind == 't' else (r'$\sigma_{p,%s}$' % comp)
        title = f'({"abcd"[k]}) ' + ('total' if kind == 't' else 'polymer (network)') + ' ' + lab
        if kind == 't' and comp in DIAG:
            Pb = cfg.P_BARO
            ev = ev / Pb
            ref = None if ref is None else tuple(np.asarray(r) / Pb for r in ref)
            ax.axhline(1.0, color='k', ls=':', lw=1.2, alpha=0.6, zorder=1)
            lab = lab + r'$/P_{\rm bath}$'
        plot_evolution(ax, cfg, R, ts, ev, lab + '$(z,t)$', title, ref=ref, legend=False)
        fin = ev[-1][R['interior']]
        robust_ylim(ax, list(ev) + ([ref[0]] if ref is not None else []), zmask=R['in_bulk'], pad=0.3,
                    include_zero=(comp == 'xz'))
        if comp == 'xz':                         # headroom so the legend can sit inside, above the curves
            lo, hi = ax.get_ylim()
            ax.set_ylim(lo, hi + 0.45 * (hi - lo))
        h, lb = ax.get_legend_handles_labels()
        note = 'plateau mean, interior = ' + fmt_mu(fin)
        h.append(Patch(alpha=0, label=note)); lb.append(note)
        smart_legend(ax, handles=h, labels=lb, fontsize=12)
    return _save(fig, cfg, stem, L['lvl'])


def fig_geometry(cfg, R, L=None, stem='geometry'):
    """Schematic of the ISOLATED-gel shear cell in the NOTEBOOK frame (the deck's x <-> z are
    relabeled at read time): (a) the (gap, drive) plane -- seated grips, free faces in the
    bath, the measurement core; (b) the (gap, y) end view; (c) which total-stress component
    is which.  The grip-normal traction N (net x-force on a grip / face area, plate file cols
    N_r N_l) over the gamma = 0 reference window is the seated preload: the only reason the
    total sigma_zz of figure 2 sits above P_bath while sigma_xx and sigma_yy sit on it."""
    if not cfg.iso:
        print('geometry figure: drawn for the isolated-gel deck (simple_shear_iso) only')
        return None
    zb, zt = R.get('zf_bot', np.nan), R.get('zf_top', np.nan)
    Lg, Ld, Ly = R['LZ'], R['LX'], R['LY']           # box lengths: gap axis (deck x), drive axis (deck z), y
    if not all(np.isfinite(v) for v in (zb, zt, Lg, Ld, Ly)):
        print('geometry figure skipped (plate planes / box unknown)')
        return None
    lvl = L['lvl'] if L is not None else cfg.STRAINS[0]
    Gd = uni.load2c(cfg.path('gel_dimensions_bb', lvl), 4)
    gel_d = float(np.nanmean(Gd[-20:, 3])) if Gd is not None else 0.7 * Ld      # deck lz_bb = extent along the drive
    gel_y = float(np.nanmean(Gd[-20:, 2])) if Gd is not None else 0.7 * Ly
    # deck defaults (simple_shear_isolated.lmp): grip layer, plate stand-off, core margins, plate thickness
    layer, cgap, cm_y, cm_d, tpl = 3.0, 1.12, 6.0, 20.0, 1.0
    xl, xr = zb * Lg, zt * Lg                        # seated faces (absolute, gap axis)
    d0, d1 = 0.5 * (Ld - gel_d), 0.5 * (Ld + gel_d)
    y0, y1 = 0.5 * (Ly - gel_y), 0.5 * (Ly + gel_y)
    # seated preload over the reference window
    Npre = np.nan
    PP = uni.load2c(cfg.path('plate_pressure'), 9)
    Rf = R.get('ref')
    if PP is not None:
        m = (PP[:, 0] >= Rf['ts'][0]) & (PP[:, 0] <= Rf['ts'][-1]) if Rf is not None else PP[:, 0] >= 0.9 * PP[-1, 0]
        if m.sum() >= 2:
            Npre = float(np.nanmean(PP[m][:, 7:9]))
    gam = L['gamma'] if L is not None else 0.0
    Gn = (L or {}).get('G', {}).get('net', {}).get('G', np.nan)

    fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(26, 9.5), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.0, 1.0, 1.45]))
    fig.suptitle(f'Geometry of the isolated-gel shear cell in the NOTEBOOK frame (deck $x \\leftrightarrow z$ relabeled)  |  '
                 f'$\\gamma = {sig(gam, 4)}$  |  {cfg.sim_name}', fontsize=13, fontweight='bold')
    bath = dict(facecolor=WONG['skyblue'], alpha=0.18, edgecolor='none')
    gel = dict(facecolor='0.78', edgecolor='0.3', lw=1.2)
    grip = dict(facecolor='none', edgecolor=WONG['vermillion'], hatch='////', lw=0)
    plate = dict(facecolor='k', edgecolor='k')
    core = dict(facecolor='none', edgecolor=WONG['blue'], ls=':', lw=2.0)
    cB, cV, cO = WONG['blue'], WONG['vermillion'], WONG['orange']

    def cell(ax, Lv, g0, g1, cm):
        """bath, gel, grip layers, plates, core window in a (gap, v) view."""
        ax.add_patch(plt.Rectangle((0, 0), Lg, Lv, **bath))
        ax.add_patch(plt.Rectangle((xl, g0), xr - xl, g1 - g0, **gel))
        ax.add_patch(plt.Rectangle((xl, g0), layer, g1 - g0, **grip))
        ax.add_patch(plt.Rectangle((xr - layer, g0), layer, g1 - g0, **grip))
        ax.add_patch(plt.Rectangle((xl - cgap - tpl, g0), tpl, g1 - g0, **plate))
        ax.add_patch(plt.Rectangle((xr + cgap, g0), tpl, g1 - g0, **plate))
        ax.add_patch(plt.Rectangle((0, g0 + cm), Lg, g1 - g0 - 2 * cm, **core))
        for z in (zb, zt):
            ax.axvline(z * Lg, color='k', ls='-.', lw=1.5, alpha=0.85)
        ax.set_xlim(-0.5, Lg + 0.5); ax.set_ylim(-0.5, Lv + 0.5); ax.set_aspect('equal')
        ax.set_xlabel(r'gap axis = notebook $z$ = deck $x$   [$\sigma$]')
        ax.grid(alpha=0.25)

    # ---------------- (a) side view: gap (horizontal) x drive (vertical) ----------------
    ax = axA
    cell(ax, Ld, d0, d1, cm_d)
    for dd, lab in ((0.0, 'permeate'), (Ld - 2.0, 'feed')):                 # wet pistons at the drive-axis ends
        ax.add_patch(plt.Rectangle((0, dd), Lg, 2.0, facecolor='0.45', edgecolor='k', lw=0.8))
    ax.text(0.5 * Lg, Ld - 2.8, f'wet piston  ($P_{{\\rm bath}} = {sig(cfg.P_BARO)}$)', ha='center', va='top', fontsize=10.5, color='0.25')
    dlt = 0.06 * gel_d                                                        # sheared outline, exaggerated
    ax.add_patch(plt.Polygon([(xl, d0 - dlt), (xr, d0 + dlt), (xr, d1 + dlt), (xl, d1 - dlt)], closed=True,
                             facecolor='none', edgecolor=cO, ls='--', lw=1.8))
    aw = dict(arrowstyle='-|>', lw=2.5, color=cO, mutation_scale=22)
    ax.annotate('', xy=(xr + cgap + 0.5, d1 + 0.5), xytext=(xr + cgap + 0.5, d1 - 12), arrowprops=aw)
    ax.annotate('', xy=(xl - cgap - 0.5, d0 - 0.5), xytext=(xl - cgap - 0.5, d0 + 12), arrowprops=aw)
    ax.text(xr + cgap + 2.2, d1 - 5, '$+v$', ha='left', va='center', fontsize=12, color=cO)
    ax.text(xl - cgap - 2.2, d0 + 5, '$-v$', ha='right', va='center', fontsize=12, color=cO)
    xm = 0.5 * (xl + xr)
    ax.text(xm, d1 + dlt + 1.5, r'free face: $\sigma^t_{xx} = P_{\rm bath}$', ha='center', va='bottom', fontsize=11.5, color=cB)
    ax.text(xm, d0 - dlt - 1.5, r'free face: $\sigma^t_{xx} = P_{\rm bath}$', ha='center', va='top', fontsize=11.5, color=cB)
    ax.text(xm, 0.5 * Ld, r'$\sigma^t_{yy} = P_{\rm bath}$' + '\n(free $y$ faces,\ninto the page)', ha='center', va='center', fontsize=11.5, color=cB)
    for x in (xl - cgap - tpl - 4.5, xr + cgap + tpl + 4.5):
        ax.text(x, 0.5 * Ld, r'gripped face: $\sigma^t_{zz} = P_{\rm bath} + N$', rotation=90, ha='center', va='center', fontsize=11.5, color=cV)
    ax.text(1.0, d0 + cm_d + 1.0, 'core', ha='left', va='bottom', fontsize=10.5, color=cB)
    im = R.get('interior')
    if im is not None and im.any():                                           # the profile figures' interior mask
        zf = R['zf']; dz = cfg.binWidth / Lg
        a, b = (zf[im].min() - 0.5 * dz) * Lg, (zf[im].max() + 0.5 * dz) * Lg
        ax.annotate('', xy=(a, d0 - 14.0), xytext=(b, d0 - 14.0), arrowprops=dict(arrowstyle='|-|', lw=1.8, color='0.2', mutation_scale=6))
        ax.text(0.5 * (a + b), d0 - 15.0, f'"interior" of the profile figures ({int(im.sum())} bins)', ha='center', va='top', fontsize=10, color='0.2')
    for z in (zb, zt):
        ax.text(z * Lg, Ld + 0.8, R.get('plane_label', 'grip'), ha='center', va='bottom', fontsize=9, color='0.25')
    ax.set_ylabel(r'drive axis = notebook $x$ = deck $z$   [$\sigma$]')
    ax.set_title('(a) side view: the (gap, drive) plane', pad=30)
    sec = ax.secondary_xaxis('top', functions=(lambda v: v / Lg, lambda f: f * Lg))
    sec.set_xlabel(r'$z/L$ of the profile figures', fontsize=11)

    # ---------------- (b) end view: gap (horizontal) x y (vertical) ----------------
    ax = axB
    cell(ax, Ly, y0, y1, cm_y)
    ax.text(xm, y1 + 1.2, r'free $y$ face: $\sigma^t_{yy} = P_{\rm bath}$', ha='center', va='bottom', fontsize=11.5, color=cB)
    ax.text(xm, y0 - 1.2, r'free $y$ face: $\sigma^t_{yy} = P_{\rm bath}$', ha='center', va='top', fontsize=11.5, color=cB)
    ax.text(xm, 0.5 * Ly, 'drive $\\pm v$ is\nout of / into the page\n(notebook $x$)', ha='center', va='center', fontsize=11.5, color=cO)
    ax.text(0.5 * Lg, Ly - 0.8, 'bath, periodic in $y$ and along the gap axis', ha='center', va='top', fontsize=10.5, color='0.25')
    ax.text(1.0, y0 + cm_y + 0.8, 'core', ha='left', va='bottom', fontsize=10.5, color=cB)
    ax.set_ylabel(r'$y$ (same in both frames)   [$\sigma$]')
    ax.set_title('(b) end view: the (gap, $y$) plane')
    h = [Patch(facecolor='0.78', edgecolor='0.3', label='gel'), Patch(**grip, label='grip layer (rigid with its plate)'),
         Patch(facecolor='k', label='grip plate (solvent-transparent)'), Patch(facecolor=WONG['skyblue'], alpha=0.35, label='solvent bath'),
         Line2D([0], [0], color=cB, ls=':', lw=2, label='measurement core (profile bins)'),
         Line2D([0], [0], color=cO, ls='--', lw=1.8, label='sheared outline (exaggerated)'),
         Line2D([0], [0], color='k', ls='-.', lw=1.5, label='grip plane (seated face)')]
    ax.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, -0.10), ncol=2, fontsize=10.5, frameon=False)

    # ---------------- (c) what each component is ----------------
    ax = axC
    ax.set_axis_off()
    ax.set_title('(c) which stress is which', loc='left')
    npre = (f'$N = {Npre:.3f} = {Npre / cfg.P_BARO:.3f}\\,P_{{\\rm bath}}$ over the $\\gamma = 0$ reference' if np.isfinite(Npre)
            else '$N$ = plate file cols N_r, N_l')
    gg2 = (f'$G\\gamma^2 \\approx {Gn * gam**2:.4f} = {Gn * gam**2 / cfg.P_BARO:.3f}\\,P_{{\\rm bath}}$' if np.isfinite(Gn) and gam > 0
           else '$G\\gamma^2$')
    blocks = [
        ('FRAME MAP  (lib/shear.py relabels the isolated deck at read time)', '0.15', 12, True),
        ('notebook $z$ = gap axis = deck $x$  (the profile axis, $z/L$)\n'
         'notebook $x$ = drive axis = deck $z$\n'
         '$y$ = $y$', '0.15', 11.5, False),
        ('TOTAL STRESS  $\\sigma^t$ = polymer + solvent virial, compression-positive, drawn / $P_{\\rm bath}$', '0.15', 12, True),
        (r'$\sigma^t_{zz}$ (= deck $\sigma_{xx}$): normal to the GRIPPED faces.  The plates were seated onto the' '\n'
         'gel (Phase 1.25) and are frozen in the gap direction, so this component is whatever the\n'
         'seating left: $P_{\\rm bath} + N$,  ' + npre + '.\n'
         'It is already there at $\\gamma = 0$ (the dashed reference hides under the plateau in fig. 2d).', cV, 11.5, False),
        (r'$\sigma^t_{xx}$ (= deck $\sigma_{zz}$): normal to the FREE faces along the drive.  They sit in the bath,' '\n'
         'so the gel swells/shrinks until $\\sigma^t_{xx} = P_{\\rm bath}$ (fig. 2b).', cB, 11.5, False),
        (r'$\sigma^t_{yy}$: normal to the free $y$ faces, also in the bath  $\Rightarrow$  $P_{\rm bath}$ (fig. 2c).', cB, 11.5, False),
        (r'$\sigma^t_{xz}$: the shear.  $S_{r}, S_{l}$ = traction at each grip (plate file); $G$ is read from the' '\n'
         "network stress $\\sigma'_{xz} = \\sigma^t_{xz} - p_{\\rm pore}$ (fig. 5).", '0.15', 11.5, False),
        ('WHY ONLY $\\sigma_{xz}$ MOVES UNDER SHEAR', '0.15', 12, True),
        ('Simple shear at fixed gap and free lateral faces changes the normal stresses only at second\n'
         'order, ' + gg2 + ', below the bin noise of fig. 2.  The $\\sigma^t_{zz}$ offset is the\n'
         'seated preload, not a shear normal stress.', '0.15', 11.5, False),
        ('stress_profile_x_* are the "$z$" profiles;  disp_z_polymer_* is $u_x$;  plate_pressure_* x_face_* are the\n'
         'seated grip planes (dash-dot lines; the parked row-0 positions sit 5$\\sigma$ further out).', '0.4', 10.5, False),
    ]
    yy = 0.98
    for txt, col, fs, bold in blocks:
        ax.text(0.0, yy, txt, transform=ax.transAxes, ha='left', va='top', fontsize=fs, color=col,
                fontweight=('bold' if bold else 'normal'), linespacing=1.35)
        yy -= (0.042 if bold else 0.038 * (txt.count('\n') + 1) + 0.016)
    return _save(fig, cfg, stem, lvl)


def fig_total_stress(cfg, R, L):
    return _stress_evo_panels(cfg, R, L, 't', 'total_stress_evolution',
                              f'Total stress: shear $\\sigma^t_{{xz}}$ and normal components / $P_{{\\rm bath}}={sig(cfg.P_BARO)}$, '
                              f'reference $\\rightarrow$ sheared (hold from step {fmt_step(L["t_hold"])}; plateau from {fmt_step(L["halt_ts"])})  |  {cfg.sim_name}')


def fig_partial_stress(cfg, R, L):
    """solvent | polymer | total sigma_xz(z) evolutions.  The partial stresses are the
    per-atom virial split (each polymer-solvent contact is shared half/half), so the
    solvent partial xz is NOT zero under shear -- which is why G is read from the
    network stress sigma'_xz = sigma^t_xz - p_pore,xz (figure 5), not from sigma_p,xz."""
    if L.get('prof_p') is None or L.get('prof_s') is None:
        print('partial-stress figure skipped (profile files missing)')
        return None
    fig, axes = plt.subplots(1, 3, figsize=(25, 6.5), constrained_layout=True)
    fig.suptitle(f'Shear stress $\\sigma_{{xz}}(z)$: solvent, polymer and total  |  $\\gamma = {sig(L["gamma"], 4)}$  |  {cfg.sim_name}',
                 fontsize=13, fontweight='bold')
    for k, (ax, st, lab, title) in enumerate(zip(axes,
            (L['prof_s']['stack']['xz'], L['prof_p']['stack']['xz'], L['prof_t']['xz']),
            (r'$\sigma_{s,xz}$', r'$\sigma_{p,xz}$', r'$\sigma^t_{xz}$'),
            ('(a) solvent partial stress', '(b) polymer partial stress', '(c) total'))):
        ts, ev = post_hold(cfg, L['prof_p']['ts'], st)
        plot_evolution(ax, cfg, R, ts, ev, lab + '$(z,t)$', title, legend=False)
        robust_ylim(ax, list(ev), zmask=R['in_bulk'], pad=0.3)
        note = 'plateau mean, interior = ' + fmt_mu(ev[-1][R['interior']])
        h, lb = ax.get_legend_handles_labels()
        h.append(Patch(alpha=0, label=note)); lb.append(note)
        smart_legend(ax, handles=h, labels=lb, fontsize=12)
    return _save(fig, cfg, 'partial_stress_evolution', L['lvl'])


def fig_network_stress(cfg, R, L):
    """Network stress sigma' = sigma^t - p_pore (Terzaghi, one scalar per component from
    the solvent-only region behind the plates or P_bath: cfg.P_PORE_MODE): the gamma = 0
    REFERENCE (dashed, gray band) and the FINAL plateau-averaged state (solid, 95 % band)
    -- the shear analog of the compression notebooks' network-stress figure.
    sigma'_xz only: interior mean / gamma = G_network."""
    if L.get('prof_net') is None:
        print('network-stress figure skipped (no polymer + solvent profiles)')
        return None
    mode = R['pore_mode']
    pdesc = (r'$p_{\rm pore}$ = solvent-only film behind the plates' if mode == 'film'
             else r'$p_{\rm pore}=P_{\rm bath}$ on the diagonal, 0 off-diagonal')
    fig, ax = plt.subplots(figsize=(11, 6.5), constrained_layout=True)
    fig.suptitle(f"Network stress $\\sigma'=\\sigma^t-p_{{\\rm pore}}$: reference and final equilibrated state  |  "
                 f"$\\gamma = {sig(L['gamma'], 4)}$\n{pdesc}  |  {cfg.RUN_ID}", fontsize=13, fontweight='bold')
    for ax, comp, title in ((ax, 'xz', r"network $\sigma'_{xz}(z)$  ($G$ = interior mean / $\gamma$)"),):
        rm = _ref_profile(ax, R, 'prof_net_mean', comp)
        m, lo, hi = mean_ci(L['prof_net'][comp][L['prof_plat']], cfg.ci_level)
        _final_profile(ax, R, None, m, lo, hi, WONG['blue'], f'final (plateau, {int(L["prof_plat"].sum())} snapshots)')
        ax.axhline(0, color='k', ls='--', lw=1, alpha=0.5)
        shade_bulk(ax, R); mark_plates(ax, R)
        finish_axes(ax, r"$\sigma'_{%s}(z)$" % comp, title)
        robust_ylim(ax, [m] + ([rm] if rm is not None else []), zmask=R['in_bulk'], pad=0.25)
        h, lb = ax.get_legend_handles_labels()
        note = ('final mean, interior = ' + fmt_mu(m[R['interior']])
                + (f"  $\\rightarrow$  $G_{{\\rm net}}$ = {sig(L['G']['net']['G'])}" if comp == 'xz' and 'net' in L['G'] else '')
                + f"\n$p_{{\\rm pore,{comp}}}$ (plateau) = {sig(L['pore_plat'][comp], 3)}")
        h.append(Patch(alpha=0, label=note)); lb.append(note)
        smart_legend(ax, handles=h, labels=lb, fontsize=12)
    return _save(fig, cfg, 'network_stress_final', L['lvl'])


def fig_series(cfg, R, L):
    """Bulk TOTAL shear stress sigma^t_xz(t) from the fine block-averaged series (drive +
    hold; static bulk groups), with the polymer and solvent partials, linear and log
    |sigma|, with the auto plateau window -- the analog of the compression notebooks'
    piston-pressure history.  G_series = (plateau - p_pore,xz - reference) / gamma."""
    S = L.get('series')
    if S is None:
        print('series figure skipped (no stress_series file)')
        return None
    st, x = S['step'], S['st_xz']
    xr = rolling_mean(x, cfg.roll_win)
    fig, (axL, axG) = plt.subplots(1, 2, figsize=(17, 6), constrained_layout=True)
    fig.suptitle(f'Bulk shear stress history (block-averaged every {int(st[1] - st[0]) if len(st) > 1 else "?"} steps)  |  '
                 f'$\\gamma = {sig(L["gamma"], 4)}$  |  {cfg.sim_name}', fontsize=13, fontweight='bold')
    for ax in (axL, axG):
        ax.axvline(L['t_hold'], color=WONG['blue'], ls='--', lw=1.6, alpha=0.7, label=f'hold start (step {fmt_step(L["t_hold"])})')
        if 'PF' in L:
            ax.axvspan(L['PF']['step0'], float(st[-1]), color=WONG['green'], alpha=0.10, label='plateau window (auto)')
        ax.set_xlabel('time step'); ax.grid(alpha=0.3)
    axL.plot(st, x, '-', color=WONG['vermillion'], lw=1.0, alpha=0.35, label=r'$\sigma^t_{xz}$ total (block-avg)')
    axL.plot(st, xr, '-', color=WONG['vermillion'], lw=2.6, alpha=0.95, label=f'rolling mean ({cfg.roll_win})')
    axL.plot(st, rolling_mean(S['sp_xz'], cfg.roll_win), '-', color=WONG['blue'], lw=1.4, alpha=0.8, label=r'$\sigma_{p,xz}$ polymer partial')
    axL.plot(st, rolling_mean(S['ss_xz'], cfg.roll_win), '-', color=WONG['skyblue'], lw=1.4, alpha=0.9, label=r'$\sigma_{s,xz}$ solvent partial')
    PS = L.get('plate_series', R.get('plate_S'))
    if PS is not None:
        w = (PS['step'] >= st[0]) & (PS['step'] <= st[-1])
        axL.plot(PS['step'][w], rolling_mean(PS['S'][w], cfg.roll_win), '-', color=WONG['green'], lw=1.4, alpha=0.9,
                 label=(r'$\sigma_{xz}$ at the driven face layers (x-force / area)' if cfg.two_pist else r'$\sigma_{xz}$ at the plates (x-force / area)'))
    Rf = R.get('ref')
    if Rf is not None:
        axL.axhline(Rf['S_ref'], color='k', ls=':', lw=1.2, alpha=0.7, label=f"reference $\\gamma=0$: {sig(Rf['S_ref'], 2)}")
    axL.axhline(0, color='k', ls='--', lw=0.8, alpha=0.4)
    axL.set_ylabel(r'$\sigma_{xz}$  (bulk, LJ)'); axL.set_title('(a) shear stress')
    smart_legend(axL, fontsize=12)
    pos = np.abs(x) > 0
    axG.plot(st[pos], np.log(np.abs(x[pos])), '-', color=WONG['vermillion'], lw=1.0, alpha=0.35, label=r'$\ln|\sigma^t_{xz}|$')
    posr = np.abs(xr) > 0
    axG.plot(st[posr], np.log(np.abs(xr[posr])), '-', color=WONG['vermillion'], lw=2.6, alpha=0.95, label=f'rolling mean ({cfg.roll_win})')
    axG.set_ylabel(r'$\ln|\sigma^t_{xz}|$'); axG.set_title('(b) log shear stress (relaxation view)')
    smart_legend(axG, fontsize=12)
    if 'PF' in L:
        p = L['PF']
        annotate_box(axL, f"plateau $\\langle\\sigma^t_{{xz}}\\rangle$ = {fmt_val_unc(p['mean'], 0.5 * (p['hi'] - p['lo']))}\n"
                          f"last {p['frac']:.0%} of the hold, n={p['n']}, block={p['block']}", loc='upper right', fontsize=12)
    return _save(fig, cfg, 'shear_stress_history', L['lvl'])


def _pt(ax, x, d, marker, color, ms, label, hollow=False, key='G'):
    lo, hi = (d['lo'], d['hi']) if key == 'G' else (d['abs_lo'], d['abs_hi'])
    v = d[key] if key == 'G' else d['abs']
    ax.errorbar([x], [v], yerr=[[v - lo], [hi - v]], fmt=marker, ms=ms, color=color, capsize=(5 if hollow else 8),
                lw=(1.5 if hollow else 2.5), alpha=(0.7 if hollow else 1.0), label=label, **({'mfc': 'none'} if hollow else {}))


def fig_G(cfg, R, L):
    """Shear modulus, two panes (the layout of the compression notebooks' M figure):
    (a) the increment estimates next to the absolute stress/gamma values they replace
    (hollow) and the polymer-partial estimate (check: its shortfall is the solvent's
    share of the network shear stress); (b) network and series estimates alone.
    G_plate is not drawn here (see fig_G_sweep / print_summary)."""
    if not L['G']:
        print('G figure skipped (no profile / series files)')
        return None
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(14, 6), constrained_layout=True)
    ci = int(cfg.ci_level * 100)
    sub = L['G_ref'] == 'measured'
    fig.suptitle("Shear modulus from the network stress $\\sigma'_{xz}$" + (' (increment from $\\gamma=0$)' if sub else ' (absolute: no $\\gamma=0$ reference files)')
                 + f'   |   {cfg.RUN_ID}   |   $\\gamma = {sig(L["gamma"], 4)}$', fontsize=14, fontweight='bold')
    # G_plate (boundary estimate) is computed and printed but not drawn here (it stays in the sweep figure)
    spec = [('net', 'o', WONG['blue'], 'network'), ('ser', 's', WONG['vermillion'], 'series')]
    n_est = len(spec)
    for ax, pane in ((axA, 'a'), (axB, 'b')):
        for k, (key, mk, col, name) in enumerate(spec):
            d = L['G'].get(key)
            if d is None:
                continue
            _pt(ax, k, d, mk, col, 13, f"{name}  $G = {sig(d['G'])}$\n{ci}% CI [{sig(d['lo'])}, {sig(d['hi'])}]")
            ax.axhline(d['G'], color=col, ls='--', lw=1.2, alpha=0.5)
            if pane == 'a' and sub and 'abs' in d:
                _pt(ax, k + 0.15, d, mk, col, 10, f"absolute $\\sigma/\\gamma = {sig(d['abs'])}$\n(ref {d['ref']:+.5f} subtracted)", hollow=True, key='abs')
        if pane == 'a' and 'pp' in L['G']:
            d = L['G']['pp']
            ax.errorbar([n_est], [d['G']], yerr=[[d['G'] - d['lo']], [d['hi'] - d['G']]], fmt='D', ms=10, color=WONG['reddishpurple'],
                        capsize=6, lw=1.8, mfc='none', label=f"polymer partial $\\Delta\\sigma_{{p,xz}}/\\gamma = {sig(d['G'])}$"
                        + (f"\n(solvent share of $\\sigma'_{{xz}}$: {d['solvent_share']:+.1%})" if 'solvent_share' in d else ''))
        labels = [r'network' + '\n' + r"$\Delta\langle\sigma'_{xz}\rangle_{\rm int}/\gamma$",
                  r'series' + '\n' + r"$\Delta\langle\sigma'_{xz}\rangle_{\rm plateau}/\gamma$"]
        if pane == 'a':
            labels.append('polymer partial\n' + r'$\Delta\sigma_{p,xz}/\gamma$ (check)')
        ax.set_xticks(list(range(len(labels))))
        ax.set_xticklabels(labels, fontsize=12)
        ax.set_ylabel(r'$G$  (LJ units)')
        ax.set_xlim(-0.5, len(labels) - 0.4)
        ax.grid(axis='y', alpha=0.3)
        ax.set_title('(a) with the absolute values (hollow) and the polymer-partial check' if pane == 'a'
                     else '(b) shear modulus, two estimates', fontsize=13)
        smart_legend(ax, fontsize=11)
    return _save(fig, cfg, 'G_comparison', L['lvl'])


def fig_normal(cfg, R, L):
    """N1 = sigma_xx - sigma_yy and N2 = sigma_yy - sigma_zz vs step (polymer and total),
    plateau shaded -- the linearity / isotropy check (both should vanish)."""
    fig, axes = plt.subplots(1, 2, figsize=(16, 6), constrained_layout=True)
    tp, tt = L['tensor_p'], L['tensor_p'] + (L['tensor_s'] if L['tensor_s'] is not None else 0.0)
    fig.suptitle(f'Normal stress differences over the hold (normal stresses compression-positive)  |  $\\gamma = {sig(L["gamma"], 4)}$  |  {cfg.sim_name}', fontsize=13, fontweight='bold')
    for ax, (a, b, name, Np, Nt) in zip(axes, (('xx', 'yy', r'$N_1=\sigma_{xx}-\sigma_{yy}$', L['N1_p'], L['N1_t']),
                                               ('yy', 'zz', r'$N_2=\sigma_{yy}-\sigma_{zz}$', L['N2_p'], L['N2_t']))):
        ax.plot(L['ts'], tp[:, CI[a]] - tp[:, CI[b]], '-o', ms=4, color=WONG['blue'], lw=2, label=f'polymer: plateau {fmt_val_unc(Np[0], 0.5 * (Np[2] - Np[1]))}')
        ax.plot(L['ts'], tt[:, CI[a]] - tt[:, CI[b]], ':s', ms=4, color=WONG['reddishpurple'], lw=2, label=f'total: plateau {fmt_val_unc(Nt[0], 0.5 * (Nt[2] - Nt[1]))}')
        ax.axvspan(L['halt_ts'], float(L['ts'][-1]), color=WONG['green'], alpha=0.10, label='plateau window')
        ax.axhline(0, color='k', ls='--', lw=1, alpha=0.5)
        ax.set_xlabel('time step'); ax.set_ylabel(name + '  (bulk, LJ)'); ax.set_title(name); ax.grid(alpha=0.3)
        smart_legend(ax, fontsize=12)
    return _save(fig, cfg, 'normal_stress_differences', L['lvl'])


def fig_Dc_unload(cfg, R, L):
    """The level's unload relaxation (deck Phase 2c) and its D_c: (a) the lag of the cumulative displacement
    to its late plateau, [u_late - u(zhat, t)]/L, blocks colored by time, with the fitted sine modes;
    (b) the first-mode amplitude projected out of every block against the diffusive and the one-time fits;
    (c) the numbers (D_c, tau_1, the one-time alternative and which the residuals prefer, kappa)."""
    F = L.get('Dc')
    if F is None:
        print('D_c (unload) figure skipped (no unload files / no fit)')
        return None
    fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(20, 6.5), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.3, 1.1, 0.9]))
    fig.suptitle(f"Unload relaxation of level {cfg.gsuf(L['lvl'])} (grips back to $\\gamma=0$):  $D_c$ = {sig(F['Dc'])} $\\sigma^2/\\tau$, "
                 f"$\\tau_1=L^2/(\\pi^2 D_c)$ = {F['tau1']:.0f} $\\tau$  |  {cfg.sim_name}", fontsize=13, fontweight='bold')
    cmap = plt.cm.viridis
    tf = F['t'][F['fit']]
    norm = Normalize(vmin=tf.min(), vmax=tf.max())
    for ti, row, mrow, c0 in zip(tf, F['du'][F['fit']], F['model'], F['consts']):
        c = cmap(norm(ti))
        axA.plot(F['zf'], row - c0, 'o', color=c, ms=3.5, alpha=0.5)
        axA.plot(F['zf'], mrow - c0, '-', color=c, lw=1.4)
    axA.axhline(0, color='k', lw=0.8, alpha=0.5)
    axA.set(xlabel=r'$\hat z$ (grip to grip)', ylabel=r'lag  $[u_x^{\rm late}-u_x(\hat z,t)]/L$  (per-block constant removed)', xlim=(0, 1))
    axA.set_title(fr'(a) lag profiles and the sine-mode fit   ($R^2$ = {sig(F["R2"])}, {F["n_blocks"]} blocks, $k \leq {int(F["kk"][-1])}$)', fontsize=12)
    axA.grid(alpha=0.3)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    fig.colorbar(sm, ax=axA, pad=0.01, label=r'$t$ since the grips stopped ($\tau$)')
    # (b): the first-mode amplitude per block (least squares on the shapes, the per-block constant removed)
    S1 = np.column_stack([np.ones(len(F['zf'])), F['S']])
    a_blk = np.array([np.linalg.lstsq(S1, row, rcond=None)[0][1] for row in F['du']])
    tt = F['t']
    tm = np.linspace(max(tf.min(), 0.0), tt.max(), 300)
    A1, B1 = F['amps'][0], F['late_amps'][0]
    axB.plot(tt, a_blk, 'o', color=WONG['blue'], ms=6, label=r'$a_1(t)$ of each block')
    axB.plot(tm, A1 * np.exp(-(np.pi / F['L']) ** 2 * F['Dc'] * tm) + B1, '-', color='k', lw=2,
             label=fr'diffusive: $A_1 e^{{-\pi^2 D_c t/L^2}} + B_1$, $D_c$ = {sig(F["Dc"])}')
    axB.plot(tm, A1 * np.exp(-tm / F['tau_one']) + B1, '--', color=WONG['vermillion'], lw=1.6,
             label=fr'one time for every mode: $\tau$ = {F["tau_one"]:.0f} $\tau$')
    axB.axvspan(tt[F['late']].min(), tt.max(), color='0.5', alpha=0.1, label='late plateau (the reference)')
    axB.set(xlabel=r'$t$ since the grips stopped ($\tau$)', ylabel=r'first-mode amplitude  $a_1$')
    axB.set_title(f"(b) mode 1 against the two readings   (residual one-$\\tau$ / diffusive = {F['res_ratio']:.2f}: {F['pref']})", fontsize=12)
    axB.grid(alpha=0.3)
    smart_legend(axB, fontsize=10)
    axC.axis('off')
    lines = [f"L (grip to grip) = {F['L']:.2f} sigma;  relaxation hold {F['hold_T']:.0f} tau",
             f"blocks fitted: {F['n_blocks']} (window {F['W']:.0f} tau);  modes k <= {int(F['kk'][-1])}", '',
             f"D_c (diffusive, one D_c)   = {F['Dc']:.4e}   R^2 {F['R2']:.3f}" + ('   AT BOUND' if F['at_bound'] else ''),
             f"tau_1 = L^2/(pi^2 D_c)      = {F['tau1']:.0f} tau",
             f"one-tau alternative         = {F['tau_one']:.1f} tau  (G/eta_s rate {1.0 / F['tau_one']:.3g}/tau)",
             f"residual ratio one-tau/diff = {F['res_ratio']:.2f}  ->  {F['pref']}", '',
             "mode amplitudes A_k = " + ', '.join(f'{a:+.4f}' for a in F['amps']),
             "late (unrelaxed) B_k      = " + ', '.join(f'{b:+.4f}' for b in F['late_amps'])]
    for key, lab in (('net', 'G_network'), ('ser', 'G_series')):
        v = L.get('kappa', {}).get(key)
        if v:
            lines.append(f"kappa = D_c/{lab:<10s} = {v['k']:.4e}  [{v['lo']:.3e}, {v['hi']:.3e}]")
    axC.text(0.0, 1.0, '\n'.join(lines), transform=axC.transAxes, va='top', ha='left', fontsize=11, family='monospace')
    axC.set_title('(c) the numbers', fontsize=12)
    return _save(fig, cfg, 'Dc_unload_fit', L['lvl'])


def fig_Dc_fine(cfg, R, L):
    """Fine-cadence relaxation at the start of the hold (DISP_FINE_NFREQ runs): (a) the lag still to
    relax, [u_late - u(zhat, t)]/L, hold snapshots (drive snapshots gray); (b) its sine-mode amplitudes
    a_k(t) over the hold with the exponential fits; (c) |a_k - c_k| / |A_k| on a log axis (a straight
    line = one exponential; parallel lines = one time for every mode, slopes ~ k^2 = diffusive)."""
    F = L.get('Dc_fine')
    if F is None:
        print('fine D_c figure skipped (no disp_x_polymer_fine file for this level: DISP_FINE_NFREQ = 0 run)')
        return None
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(24, 7), constrained_layout=True)
    hi = _fine_curve_idx(F, cfg.n_curves)
    cmap = plt.cm.viridis
    tmax = max(float(F['t_lj'][hi[-1]]), 1e-9)
    norm = Normalize(vmin=0.0, vmax=tmax)
    for i in np.where(~F['hold'])[0][-5:]:
        ax1.plot(F['zf'], F['du'][i][F['idx']], '-', color='0.75', lw=1.0)
    for i in hi:
        ax1.plot(F['zf'], F['du'][i][F['idx']], 'o-', color=cmap(norm(F['t_lj'][i])), ms=3, lw=1.3, alpha=0.8)
    ax1._tri_has_colorbar = True
    ax1.axhline(0, color='0.5', lw=1, alpha=0.6)
    ax1.set(xlabel=r'$\hat z$', ylabel=r'$[u_{\rm late}-u_x(\hat z,t)]\,/\,L$', xlim=(0, 1))
    ax1.set_title(f'(a) lag still to relax, hold snapshots every {F["dt_snap"]:.2f} $\\tau$ (gray: last drive snapshots)', fontsize=13)
    ax1.grid(alpha=0.3)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm); sm.set_array([])
    fig.colorbar(sm, ax=ax1, fraction=0.04, pad=0.02).set_label(r'hold time  ($\tau$)')
    cols = [WONG['blue'], WONG['vermillion'], WONG['green'], WONG['orange'], WONG['reddishpurple']]
    th = F['t_lj'][F['hold']]
    for j, m in enumerate(F['modes']):
        c = cols[j % len(cols)]
        ax2.plot(th, F['a'][F['hold'], j], '.', color=c, ms=4, alpha=0.6, label=fr"$k={m['k']}$: $\tau_k={sig(m['tau'])}\,\tau$, $D_{{c,k}}={sig(m['Dc'])}$")
        if np.isfinite(m['tau']):
            tt = np.linspace(0, th[-1], 300)
            ax2.plot(tt, m['A'] * np.exp(-tt / m['tau']) + m['c'], '-', color=c, lw=2)
            y = (F['a'][F['hold'], j] - m['c']) / m['A'] if m['A'] != 0 else np.full_like(th, np.nan)
            ax3.plot(th, np.abs(y), '.', color=c, ms=4, alpha=0.6, label=fr"$k={m['k']}$")
            ax3.plot(tt, np.exp(-tt / m['tau']), '-', color=c, lw=2)
    ax2.axhline(0, color='0.5', lw=1, alpha=0.6)
    ax2.set(xlabel=r'hold time  ($\tau$)', ylabel=r'$a_k(t)$  (mode amplitude of the lag, $/L$)')
    ax2.set_title('(b) sine-mode amplitudes over the hold + exponential fits', fontsize=13)
    ax2.grid(alpha=0.3); smart_legend(ax2, fontsize=11)
    ax3.set_yscale('log'); ax3.set_ylim(1e-3, 2)
    ax3.set(xlabel=r'hold time  ($\tau$)', ylabel=r'$|a_k - c_k|\,/\,|A_k|$')
    ax3.set_title(fr"(c) normalized decays:  joint one-$D_c$ fit {sig(F['Dc_joint'])}, joint one-$\tau$ fit {sig(F['tau_joint'])} $\tau$", fontsize=13)
    ax3.grid(alpha=0.3, which='both'); smart_legend(ax3, fontsize=11)
    fig.suptitle(f"Transverse relaxation from the FINE displacement file, level {cfg.gsuf(L['lvl'])}  |  {cfg.sim_name}  |  "
                 f"$L={sig(F['L'])}\\,\\sigma$;  residual one-$\\tau$ / diffusive = {F['res_ratio']:.2f}: {F['pref']}", fontsize=12, fontweight='bold')
    return _save(fig, cfg, 'Dc_fine', L['lvl'])


def fig_kappa(cfg, R, L):
    """kappa = D_c/G for the network and the series G (CI propagated from G)."""
    K = L.get('kappa')
    if not K:
        print('kappa figure skipped (no D_c or no G)')
        return None
    fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
    for k, (key, lab, col, mk) in enumerate((('net', r'$D_c/G_\mathrm{network}$', WONG['blue'], 'o'),
                                             ('ser', r'$D_c/G_\mathrm{series}$', WONG['vermillion'], 's'))):
        v = K.get(key)
        if v is None:
            continue
        ax.errorbar([k], [v['k']], yerr=[[v['k'] - v['lo']], [v['hi'] - v['k']]], fmt=mk, ms=13, color=col, capsize=8, lw=2.5,
                    label=f"{lab} = {sig(v['k'])}")
    ax.set_xticks([0, 1]); ax.set_xticklabels(['network $G$', 'series $G$'], fontsize=16)
    ax.set_ylabel(r'$\kappa = D_c/G$  (LJ: $\sigma^5/(\epsilon\,\tau)$)')
    ax.set_title(f'Hydraulic permeability $\\kappa = D_c/G$  ($D_c$ from the {L.get("Dc_src") or "unload relaxation"})\n$D_c = {sig(L["Dc_val"])}$  |  $\\gamma = {sig(L["gamma"], 4)}$', fontsize=15)
    ax.set_xlim(-0.5, 1.5); ax.grid(axis='y', alpha=0.3)
    smart_legend(ax, fontsize=13)
    return _save(fig, cfg, 'kappa', L['lvl'])


def fig_thermo_pressure(cfg, R, L):
    """P_th = (1/3) tr(sigma^t), compression positive -- the P* = 1.5 check for the shear box.
    (a) over the hold: the static-group bulk tensor (sum over the static bulk groups /
    V_bulk, insensitive to the solvent swap through the plates), the profile-interior mean
    (swap-corrected) and the raw profile-interior mean (what the profile files report);
    (b) profile evolution (swap-corrected), raw final profile dotted.  The thermo `press`
    of the deck is a box average over the film behind the plates and is NOT this."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(19, 6.5), constrained_layout=True)
    fig.suptitle(f'Thermodynamic pressure $P_{{th}}=\\frac{{1}}{{3}}\\mathrm{{tr}}(\\sigma^t)$ in the bulk  |  $\\gamma = {sig(L["gamma"], 4)}$  |  {cfg.sim_name}',
                 fontsize=13, fontweight='bold')
    static = bool(R.get('static_groups'))
    axA.plot(L['ts'], L['Pth_ts'], '-o', ms=4, lw=2, color=WONG['blue'],
             label=('static-group bulk tensor' if static else 'bulk tensor (box-integrated, dynamic bulk groups)')
                   + f": plateau {fmt_val_unc(L['Pth'][0], 0.5 * (L['Pth'][2] - L['Pth'][1]))}")
    if 'Pth_prof_int_ts' in L:
        pts = L['prof_p']['ts']
        axA.plot(pts, L['Pth_prof_int_ts'], '-s', ms=4, lw=2, color=WONG['vermillion'],
                 label=('profile interior, swap-corrected' if static else 'profile interior')
                       + f": plateau {fmt_val_unc(L['Pth_prof_int'][0], 0.5 * (L['Pth_prof_int'][2] - L['Pth_prof_int'][1]))}")
        if static:
            axA.plot(pts, L['Pth_prof_raw_int_ts'], '--^', ms=4, lw=1.4, color='0.45',
                     label=f"profile interior, raw: plateau {fmt_val_unc(L['Pth_prof_raw_int'][0], 0.5 * (L['Pth_prof_raw_int'][2] - L['Pth_prof_raw_int'][1]))}"
                           + (f"\n(static solv_bulk group behind the plates: {L['swap_plat']:.1%})" if 'swap_plat' in L else ''))
    axA.axvspan(L['halt_ts'], float(L['ts'][-1]), color=WONG['green'], alpha=0.10, label='plateau window')
    axA.axhline(cfg.P_BARO, color='k', ls=':', lw=1.4, label=f'$P_{{\\rm bath}} = {sig(cfg.P_BARO)}$ (compression runs)')
    Rf = R.get('ref')
    if Rf is not None:
        axA.axhline(Rf['Pth'][0], color='0.4', ls='--', lw=1.4, label=f"reference $\\gamma=0$ (tensor): {sig(Rf['Pth'][0])}")
    axA.set_xlabel('time step'); axA.set_ylabel(r'$P_{th}$  (LJ)'); axA.set_title('(a) bulk value over the hold'); axA.grid(alpha=0.3)
    robust_ylim(axA, [L['Pth_ts'], L.get('Pth_prof_int_ts', L['Pth_ts']), L.get('Pth_prof_raw_int_ts', L['Pth_ts']), [cfg.P_BARO]],
                pad=0.6, qlo=0, qhi=100, include_zero=False)
    smart_legend(axA, fontsize=11)
    if L.get('Pth_prof') is not None:
        ts, ev = post_hold(cfg, L['prof_p']['ts'], L['Pth_prof'])
        ref = None
        if Rf is not None and Rf.get('Pth_prof') is not None:
            ref = mean_ci(Rf['Pth_prof'], cfg.ci_level)
        plot_evolution(axB, cfg, R, ts, ev, r'$P_{th}(z,t)$  (LJ)', r'(b) profile: reference $\rightarrow$ hold $\rightarrow$ plateau'
                       + (' (swap-corrected)' if static else ''), ref=ref, legend=False)
        b = R.get('shown', R['in_bulk'])
        raw_fin = np.nanmean(L['Pth_prof_raw'][L['prof_plat']], axis=0)
        if R.get('static_groups'):
            axB.plot(R['zf'][b], raw_fin[b], ':', color='0.45', lw=2.0, zorder=4, label='final, raw profile (static group)')
        axB.axhline(cfg.P_BARO, color='k', ls=':', lw=1.2, alpha=0.6)
        robust_ylim(axB, list(ev) + [raw_fin] + ([ref[0]] if ref is not None else []), zmask=R['in_bulk'], pad=0.45, include_zero=False)
        h, lb = axB.get_legend_handles_labels()
        note = 'plateau mean, interior = ' + fmt_mu(np.nanmean(L['Pth_prof'][L['prof_plat']], axis=0)[R['interior']])
        h.append(Patch(alpha=0, label=note)); lb.append(note)
        smart_legend(axB, handles=h, labels=lb, fontsize=12)
    else:
        axB.text(0.5, 0.5, 'solvent profile\nnot found', ha='center', va='center', transform=axB.transAxes)
    return _save(fig, cfg, 'thermo_pressure', L['lvl'])


def fig_ref_normal_stress(cfg, R, stem='ref_normal_stress'):
    """The three TOTAL normal stresses before shearing starts (the gamma = 0 reference
    window of Phase 1.5; compression-positive).  (a) bulk sigma^t_xx, sigma^t_yy,
    sigma^t_zz from the fine block-averaged series (+ P_th = tr/3), window means with
    block-bootstrap CIs and the lateral pre-stress sigma^t_xx - sigma^t_zz, sigma^t_yy -
    sigma^t_zz; (b) their window-mean z-profiles (whole box).  In the solvent reservoirs /
    film the three MUST coincide at P_bath (a fluid is isotropic) -- a check of the
    stress/atom normalization; inside the gel a lateral component away from sigma^t_zz is
    a pre-stress of the slab (periodic x,y, free z), which makes the network transversely
    isotropic and the compression (C33 - C13)/2 a different number from the shear C44.
    Pore pressure cancels in the differences, so this is the network's own anisotropy."""
    Rf = R.get('ref')
    if Rf is None:
        print('reference normal-stress figure skipped (no gamma = 0 reference files)')
        return None
    S = Rf.get('series')
    tot = Rf.get('prof_t')
    if S is None and tot is None:
        print('reference normal-stress figure skipped (no stress_series_ref / solvent reference profile)')
        return None
    col = {'xx': WONG['blue'], 'yy': WONG['orange'], 'zz': WONG['vermillion']}
    lab = {c: f'$\\sigma^t_{{{c}}}$' for c in DIAG}
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(19, 6.5), constrained_layout=True)
    fig.suptitle(f'Normal stresses before shearing  |  $\\gamma = 0$ reference window  |  {cfg.sim_name}',
                 fontsize=13, fontweight='bold')
    # ---- (a) bulk series over the reference window --------------------------------
    if S is not None and len(S['step']) >= 2:
        st = S['step']
        tser = {c: S['sp_' + c] + S['ss_' + c] for c in DIAG}
        pth = (tser['xx'] + tser['yy'] + tser['zz']) / 3.0
        stats, lines = {}, []
        for c in DIAG:
            m, lo, hi, blk, tau = block_bootstrap_ci(tser[c], cfg.ci_level)
            stats[c] = (m, lo, hi)
            axA.plot(st, tser[c], '-', color=col[c], lw=1.0, alpha=0.3)
            axA.plot(st, rolling_mean(tser[c], cfg.roll_win), '-', color=col[c], lw=2.4, alpha=0.95,
                     label=lab[c] + f'  (mean {fmt_val_unc(m, 0.5 * (hi - lo))})')
        axA.plot(st, rolling_mean(pth, cfg.roll_win), '--', color='k', lw=1.6, alpha=0.8,
                 label=r'$P_{th}=\frac{1}{3}\mathrm{tr}\,\sigma^t$')
        axA.axhline(cfg.P_BARO, color='k', ls=':', lw=1.4, alpha=0.8, label=f'$P_{{\\rm bath}} = {sig(cfg.P_BARO)}$')
        for c in ('xx', 'yy'):
            m, lo, hi, blk, tau = block_bootstrap_ci(tser[c] - tser['zz'], cfg.ci_level)
            lines.append(f'$\\langle\\sigma^t_{{{c}}}-\\sigma^t_{{zz}}\\rangle$ = {fmt_val_unc(m, 0.5 * (hi - lo))}')
            Rf['prestress_' + c] = (float(m), float(lo), float(hi))
        annotate_box(axA, 'lateral pre-stress (block bootstrap):\n' + '\n'.join(lines), loc='lower right', fontsize=12)
        axA.set_xlabel('time step'); axA.set_ylabel(r'$\sigma^t$  (bulk, compression-positive, LJ)')
        axA.set_title(f'(a) bulk values over the reference window (block-averaged every {int(st[1] - st[0])} steps)')
        axA.grid(alpha=0.3)
        robust_ylim(axA, [rolling_mean(tser[c], cfg.roll_win) for c in DIAG] + [[cfg.P_BARO]], pad=0.6, qlo=0, qhi=100, include_zero=False)
        smart_legend(axA, fontsize=11)
    else:
        axA.text(0.5, 0.5, 'stress_series_ref\nnot found', ha='center', va='center', transform=axA.transAxes)
    # ---- (b) window-mean z-profiles --------------------------------------------------
    if tot is not None:
        b = R.get('shown', R['in_bulk'])
        zf = R['zf']
        notes = []
        for c in DIAG:
            m, lo, hi = mean_ci(tot[c], cfg.ci_level)
            axB.fill_between(zf[b], lo[b], hi[b], color=col[c], alpha=0.18, lw=0, zorder=1)
            axB.plot(zf[b], m[b], '-', color=col[c], lw=2.2, alpha=0.95, zorder=3, label=lab[c])
            notes.append(f'{lab[c]} interior = {fmt_mu(m[R["interior"]])}')
        axB.axhline(cfg.P_BARO, color='k', ls=':', lw=1.4, alpha=0.8, label=f'$P_{{\\rm bath}} = {sig(cfg.P_BARO)}$')
        shade_bulk(axB, R)
        mark_plates(axB, R)
        finish_axes(axB, r'$\sigma^t(z)$  (compression-positive, LJ)', r'(b) window-mean profiles (reservoirs: all three $= P_{\rm bath}$)')
        robust_ylim(axB, [mean_ci(tot[c], cfg.ci_level)[0] for c in DIAG] + [np.full(len(zf), cfg.P_BARO)],
                    zmask=b, pad=0.6, include_zero=False)
        h, lb = axB.get_legend_handles_labels()
        for note in notes:
            h.append(Patch(alpha=0, label=note)); lb.append(note)
        smart_legend(axB, handles=h, labels=lb, fontsize=11)
    else:
        axB.text(0.5, 0.5, 'solvent reference profile\nnot found', ha='center', va='center', transform=axB.transAxes)
    return _save(fig, cfg, stem)


def fig_residual(cfg, R, L, U):
    """Residual-stress check (Phase 4 unload): (a) sigma^t_xz series through the level's
    drive + hold and the unload drive + hold (plate sigma_xz thin), with the reference
    line and both plateau windows; (b) sigma'_xz(z): reference, loaded final, unloaded
    final.  A reversible network returns to the reference reading."""
    if U is None:
        print('residual-stress figure skipped (no unload files: run without UNLOAD=1)')
        return None
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(19, 6.5), constrained_layout=True)
    fig.suptitle(f"Residual stress after unloading: $\\gamma = {sig(L['gamma'], 4)} \\rightarrow {sig(U['gamma'], 4)}$  |  {cfg.sim_name}",
                 fontsize=13, fontweight='bold')
    Rf = R.get('ref')
    for X, col, name in ((L, WONG['vermillion'], 'loaded'), (U, WONG['blue'], 'unloaded')):
        S = X.get('series')
        if S is None:
            continue
        axA.plot(S['step'], S['st_xz'], '-', color=col, lw=1.0, alpha=0.3)
        axA.plot(S['step'], rolling_mean(S['st_xz'], cfg.roll_win), '-', color=col, lw=2.4, alpha=0.95, label=fr'$\sigma^t_{{xz}}$ {name} (drive + hold)')
        if 'S_plate' in S:
            axA.plot(S['step'], rolling_mean(S['S_plate'], cfg.roll_win), '-', color=col, lw=1.2, alpha=0.6, label=f'plate $\\sigma_{{xz}}$ {name}')
        axA.axvline(X['t_hold'], color=col, ls='--', lw=1.4, alpha=0.7)
        if 'PF' in X:
            axA.axvspan(X['PF']['step0'], float(S['step'][-1]), color=col, alpha=0.08)
    if Rf is not None:
        axA.axhline(Rf['S_ref'], color='k', ls=':', lw=1.3, alpha=0.8, label=f"reference $\\gamma=0$: {sig(Rf['S_ref'], 2)}")
    axA.axhline(0, color='k', ls='--', lw=0.8, alpha=0.4)
    axA.set_xlabel('time step'); axA.set_ylabel(r'$\sigma_{xz}$  (bulk, LJ)'); axA.grid(alpha=0.3)
    axA.set_title('(a) shear stress: load, hold, unload, hold (dashed = hold starts; shaded = plateau windows)', fontsize=13)
    res = U.get('residual', {})
    txt = '\n'.join(f"{k}: {fmt_val_unc(r['v'], 0.5 * (r['hi'] - r['lo']))}" for k, r in
                    (('series', res.get('ser')), ('network', res.get('net')), ('plate', res.get('plate'))) if r)
    if txt:
        annotate_box(axA, 'residual (unloaded plateau $-$ reference)\n' + txt
                     + (f"\nloaded plateau: {sig(L['PF']['mean'], 3)}" if 'PF' in L else ''), loc='upper right', fontsize=12)
    smart_legend(axA, fontsize=11)
    b = R.get('shown', R['in_bulk'])
    rm = _ref_profile(axB, R, 'prof_net_mean', 'xz')
    curves = [] + ([rm] if rm is not None else [])
    for X, col, name in ((L, WONG['vermillion'], 'loaded final'), (U, WONG['blue'], 'unloaded final')):
        if X.get('prof_net') is None:
            continue
        m, lo, hi = mean_ci(X['prof_net']['xz'][X['prof_plat']], cfg.ci_level)
        _final_profile(axB, R, None, m, lo, hi, col, f"{name} ($\\gamma={sig(X['gamma'], 3)}$)")
        curves.append(m)
    axB.axhline(0, color='k', ls='--', lw=1, alpha=0.5)
    shade_bulk(axB, R); mark_plates(axB, R)
    finish_axes(axB, r"$\sigma'_{xz}(z)$", r"(b) network $\sigma'_{xz}(z)$: reference, loaded, unloaded")
    robust_ylim(axB, curves, zmask=R['in_bulk'], pad=0.25)
    smart_legend(axB, fontsize=12)
    return _save(fig, cfg, 'residual_stress', L['lvl'])


# ===========================================================================
#  8. FIGURES -- SWEEP
# ===========================================================================
def _final_overlay(ax, cfg, R, levels, get_final, ref, ylabel, title, include_zero=True):
    b = R.get('shown', R['in_bulk'])
    finals = []
    if ref is not None:
        m, lo, hi = ref
        ax.fill_between(R['zf'][b], lo[b], hi[b], color='0.5', alpha=0.2, lw=0, zorder=1)
        ax.plot(R['zf'][b], m[b], '--', color='k', lw=2.0, alpha=0.9, zorder=2)
        finals.append(m)
    for i, L in enumerate(levels):
        m = get_final(L)
        if m is None:
            continue
        ax.plot(R['zf'][b], m[b], '-', color=level_color(i), lw=2.8, zorder=4)
        finals.append(m)
    ax.axhline(0, color='k', ls='--', lw=1, alpha=0.4)
    shade_bulk(ax, R); mark_plates(ax, R)
    finish_axes(ax, ylabel, title)
    robust_ylim(ax, finals, zmask=R['in_bulk'], pad=0.25, include_zero=include_zero)


def fig_network_stress_sweep(cfg, R, levels):
    """Final plateau network stress sigma'_xz(z) and sigma'_xx(z) of every level + the reference."""
    hp = [L for L in levels if L.get('prof_net') is not None]
    if not hp:
        print('network-stress sweep figure skipped (no polymer + solvent profiles)')
        return None
    fig, axes = plt.subplots(1, 2, figsize=(17, 6.5), constrained_layout=True)
    fig.suptitle(f"Network stress $\\sigma'=\\sigma^t-p_{{\\rm pore}}$ ({R['pore_mode']}), final state of every level  |  {cfg.sim_name}",
                 fontsize=13, fontweight='bold')
    Rf = R.get('ref')
    for ax, comp, title in ((axes[0], 'xz', r"(a) network $\sigma'_{xz}(z)$"), (axes[1], 'xx', r"(b) network $\sigma'_{xx}(z)$")):
        ref = Rf['prof_net_mean'][comp] if (Rf is not None and 'prof_net_mean' in Rf) else None
        _final_overlay(ax, cfg, R, hp, lambda L, c=comp: L['prof_net_plat'][c], ref, r"$\sigma'_{%s}(z)$" % comp, title)
        smart_legend(ax, handles=level_handles(hp, ref=ref is not None), fontsize=11)
    return _save(fig, cfg, 'sweep_network_stress')


def fig_disp_profile(cfg, R, levels, stem='disp_profile'):
    """Steady displacement profile(s) of the network and the strain they give -- the shear counterpart of
    uniaxial.fig_disp_profile: (a) plateau-mean cumulative u_x(z) relative to the gamma = 0 reference, line fit
    over the interior bins (filled; hollow = trimmed), slope = gamma_disp; (b) residuals from the line."""
    hd = [L for L in levels if L.get('disp_prof') is not None]
    if not hd:
        print('displacement-profile figure skipped (no disp_x_polymer_cum files: deck before 2026-10-03)')
        return None
    fig, (axA, axB) = plt.subplots(2, 1, figsize=(11, 9), sharex=True, constrained_layout=True, gridspec_kw={'height_ratios': [3, 1.3]})
    fig.suptitle(f'Steady displacement profile of the network -> the strain that divides $G$   |   {cfg.sim_name}', fontsize=12, fontweight='bold')
    lines = []
    for L in hd:
        D = L['disp_prof']
        col = level_color(levels.index(L)) if len(levels) > 1 else WONG['blue']
        out = np.setdiff1d(D['idx'], D['inner'])
        axA.plot(D['z'][D['inner']], D['u'][D['inner']], 'o', ms=5, color=col,
                 label=f"level {L['lvl']}:  $\\gamma_{{\\rm disp}}$ = {D['gamma']:.4f} [{D['lo']:.4f}, {D['hi']:.4f}],  $R^2$ = {D['R2']:.4f}")
        axA.plot(D['z'][out], D['u'][out], 'o', ms=5, color=col, mfc='none', alpha=0.7)
        zz = D['z'][D['idx']]
        axA.plot(zz, D['slope'] * zz + D['icpt'], '-', lw=1.6, color=col, alpha=0.9)
        axB.plot(D['z'][D['inner']], D['resid'][D['inner']], 'o-', ms=4, lw=1, color=col)
        axB.plot(D['z'][out], D['resid'][out], 'o', ms=4, color=col, mfc='none', alpha=0.7)
        lines.append(f"{L['lvl']}:  disp {D['gamma']:.4f}" + (f"   Rg {L['gamma_rg']:.4f}" if 'gamma_rg' in L else '')
                     + (f"   trk {L['gamma_trk']:.4f}" if 'gamma_trk' in L else '') + f"   prescribed {L['gamma_applied']:.4f}"
                     + f"   ->  $G$ uses $\\gamma_{{\\rm {L['gamma_src']}}}$")
    if np.isfinite(R.get('zlo_abs', np.nan)):
        for zf in (R.get('zf_bot'), R.get('zf_top')):
            if zf is not None and np.isfinite(zf):
                for ax in (axA, axB):
                    ax.axvline(zf * R['LZ'] + R['zlo_abs'], color='k', ls='-.', lw=1.2, alpha=0.7)
    axA.axhline(0, color='k', lw=0.8, alpha=0.5)
    axA.set_ylabel(r'$u_x$  ($\sigma$)')
    axA.set_title(f'(a) plateau $u_x(z)$ of the polymer relative to the $\\gamma=0$ reference; line fit over the interior '
                  f'(filled; {cfg.DISP_TRIM_BINS} bins trimmed per face; dash-dot = {R.get("plane_label", "plate")} planes)', fontsize=12)
    axA.grid(alpha=0.3)
    annotate_box(axA, '\n'.join(lines), loc='lower right', fontsize=10)
    smart_legend(axA, fontsize=10)
    axB.axhline(0, color='k', lw=0.8)
    axB.set_xlabel(r'$z$  ($\sigma$)'); axB.set_ylabel(r'$u_x - $ fit  ($\sigma$)')
    axB.set_title('(b) residuals from the line (a uniformly strained interior is flat)', fontsize=12)
    axB.grid(alpha=0.3)
    return _save(fig, cfg, stem, levels[0]['lvl'] if len(levels) == 1 else None)


def fig_total_stress_sweep(cfg, R, levels):
    """Final plateau total stress of every level: sigma^t_xz and -sigma^t_ii / P_bath."""
    hp = [L for L in levels if L.get('prof_t') is not None]
    if not hp:
        print('total-stress sweep figure skipped (no solvent profiles)')
        return None
    comps = ('xz', 'xx', 'yy', 'zz')
    fig, axes = plt.subplots(1, 4, figsize=(30, 6.5), constrained_layout=True)
    fig.suptitle(f'Total stress, final state of every level (normal components compression-positive / $P_{{\\rm bath}}={sig(cfg.P_BARO)}$)  |  {cfg.sim_name}',
                 fontsize=13, fontweight='bold')
    Rf = R.get('ref')
    for k, (ax, comp) in enumerate(zip(axes, comps)):
        s = 1.0 if comp == 'xz' else 1.0 / cfg.P_BARO
        ref = None
        if Rf is not None and Rf.get('prof_tot_mean') is not None:
            m, lo, hi = Rf['prof_tot_mean'][comp]
            ref = (s * m, np.minimum(s * lo, s * hi), np.maximum(s * lo, s * hi))
        lab = (r'$\sigma^t_{xz}$' if comp == 'xz' else r'$\sigma^t_{%s}/P_{\rm bath}$' % comp)
        _final_overlay(ax, cfg, R, hp, lambda L, c=comp, s=s: s * L['prof_t_plat'][c], ref, lab + '$(z)$',
                       f'({"abcd"[k]}) total {lab}', include_zero=(comp == 'xz'))
        if comp != 'xz':
            ax.axhline(1.0, color='k', ls=':', lw=1.2, alpha=0.6)
        smart_legend(ax, handles=level_handles(hp, ref=ref is not None), fontsize=11)
    return _save(fig, cfg, 'sweep_total_stress')


def fig_series_sweep(cfg, R, levels):
    """Total sigma^t_xz(t) of every level from the fine series (drive + hold), plateau dotted."""
    hs = [L for L in levels if L.get('series') is not None]
    if not hs:
        print('series sweep figure skipped')
        return None
    fig, ax = plt.subplots(figsize=(13, 6.5), constrained_layout=True)
    for i, L in enumerate(hs):
        S = L['series']
        ax.plot(S['step'], rolling_mean(S['st_xz'], cfg.roll_win), '-', color=level_color(i), lw=2.0,
                label=fr"$\gamma={sig(L['gamma'], 4)}$" + (f":  plateau {sig(L['PF']['mean'], 3)}" if 'PF' in L else ''))
        if 'PF' in L:
            ax.hlines(L['PF']['mean'], L['PF']['step0'], S['step'][-1], colors=level_color(i), linestyles=':', lw=1.5)
    Rf = R.get('ref')
    if Rf is not None:
        ax.axhline(Rf['S_ref'], color='k', ls='--', lw=1.2, alpha=0.7, label=f"reference $\\gamma=0$: {sig(Rf['S_ref'], 2)}")
    ax.axhline(0, color='k', ls='--', lw=0.8, alpha=0.4)
    ax.set_xlabel('time step'); ax.set_ylabel(r'$\langle\sigma^t_{xz}\rangle_{\rm bulk}$  (LJ)')
    ax.set_title(f'Bulk total shear stress histories (rolling mean over {cfg.roll_win} blocks; dotted = plateau)  |  {cfg.sim_name}', fontsize=13)
    ax.grid(alpha=0.3)
    smart_legend(ax, fontsize=11)
    return _save(fig, cfg, 'sweep_shear_stress_history')


def fig_G_sweep(cfg, R, levels):
    """G vs held strain, two panes as fig_G: (a) increments with the absolute values hollow
    and the total-stress check, (b) the network and series estimates alone."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(16, 6), constrained_layout=True)
    sub = all(L['G_ref'] == 'measured' for L in levels)
    fig.suptitle("Shear modulus across the sweep (network stress $\\sigma'_{xz}$)" + (' (increment from $\\gamma=0$)' if sub else ' (absolute)') + f'   |   {cfg.sim_name}',
                 fontsize=13, fontweight='bold')

    def _ser(ax, key, marker, color, label, hollow=False, dx=0.0, val='G'):
        Ls = [L for L in levels if key in L['G']]
        if not Ls:
            return
        g = np.array([L['gamma'] for L in Ls])
        v = np.array([L['G'][key][val if val == 'G' else 'abs'] for L in Ls])
        lo = np.array([L['G'][key]['lo' if val == 'G' else 'abs_lo'] for L in Ls])
        hi = np.array([L['G'][key]['hi' if val == 'G' else 'abs_hi'] for L in Ls])
        kw = dict(mfc='none', alpha=0.7, lw=1.5, ms=8, capsize=4, ls=':') if hollow else dict(lw=2, ms=10, capsize=6, ls='-')
        ax.errorbar(g + dx, v, yerr=[v - lo, hi - v], fmt=marker, color=color, label=label, **kw)

    for ax, pane in ((axA, 'a'), (axB, 'b')):
        _ser(ax, 'net', 'o', WONG['blue'], r"network  $\Delta\langle\sigma'_{xz}\rangle_{\rm int}/\gamma$")
        _ser(ax, 'ser', 's', WONG['vermillion'], r"series  $\Delta\langle\sigma'_{xz}\rangle_{\rm plateau}/\gamma$")
        _ser(ax, 'plate', '^', WONG['green'], ("face layers" if cfg.two_pist else "plate") + r"  $\Delta F_x/(A\,\gamma)$")
        if pane == 'a':
            if sub:
                _ser(ax, 'net', 'o', WONG['blue'], 'network, absolute', hollow=True, dx=0.002, val='abs')
                _ser(ax, 'ser', 's', WONG['vermillion'], 'series, absolute', hollow=True, dx=-0.002, val='abs')
            Ls = [L for L in levels if 'pp' in L['G']]
            if Ls:
                g = np.array([L['gamma'] for L in Ls]); v = np.array([L['G']['pp']['G'] for L in Ls])
                ax.errorbar(g, v, yerr=[v - [L['G']['pp']['lo'] for L in Ls], [L['G']['pp']['hi'] for L in Ls] - v],
                            fmt='D', mfc='none', color=WONG['reddishpurple'], ms=8, lw=1.5, capsize=4, ls=':', label=r'polymer partial $\Delta\sigma_{p,xz}/\gamma$ (check)')
        ax.set_xlabel(r'held shear strain  $\gamma$'); ax.set_ylabel(r'$G$  (LJ units)'); ax.grid(alpha=0.3)
        ax.set_title('(a) with the absolute values (hollow) and the polymer-partial check' if pane == 'a' else '(b) shear modulus per level, two estimates', fontsize=13)
        smart_legend(ax, fontsize=11)
    return _save(fig, cfg, 'sweep_G')


def fig_stress_strain_sweep(cfg, R, levels):
    """The stress-strain curve itself: plateau network sigma'_xz (profile interior and series) vs
    held gamma, INCLUDING the gamma = 0 reading (hollow), with a least-squares line through
    each series (slope = offset-free G, as the compression notebooks' figure 7b) and the
    through-origin fit for comparison."""
    fig, ax = plt.subplots(figsize=(9, 6), constrained_layout=True)
    Rf = R.get('ref')
    fits = []

    def _series(key, color, marker, name, ref_v=None, ref_h=None):
        Ls = [L for L in levels if key in L['G']]
        if not Ls:
            return
        g = np.array([L['gamma'] for L in Ls])
        s = np.array([L['G'][key]['sigma'] for L in Ls])
        err = np.array([0.5 * (L['G'][key].get('abs_hi', L['G'][key]['hi']) - L['G'][key].get('abs_lo', L['G'][key]['lo'])) * L['gamma'] for L in Ls])
        ax.errorbar(g, s, yerr=err, fmt=marker + '-', lw=2, ms=9, color=color, capsize=6, label=name)
        gg, ss = list(g), list(s)
        if ref_v is not None and np.isfinite(ref_v):
            ax.errorbar([0.0], [ref_v], yerr=ref_h, fmt=marker, ms=9, mfc='none', color=color, capsize=6)
            gg, ss = [0.0] + gg, [ref_v] + ss
        if len(gg) >= 2:
            slope, icpt = np.polyfit(gg, ss, 1)
            xs = np.linspace(0, max(gg) * 1.05, 20)
            ax.plot(xs, slope * xs + icpt, ls=':', lw=1.5, color=color, alpha=0.8)
            G0 = float(np.sum(np.array(gg) * np.array(ss)) / np.sum(np.array(gg) ** 2))
            fits.append((name.split()[0], slope, G0, len(gg)))

    _series('net', WONG['blue'], 'o', "network $\\langle\\sigma'_{xz}\\rangle_{\\rm int}$ (plateau)",
            Rf.get('net_xz_int') if Rf else None, Rf.get('net_xz_int_half') if Rf else None)
    _series('ser', WONG['vermillion'], 's', "series $\\langle\\sigma'_{xz}\\rangle$ (plateau)",
            Rf['S_ref'] if Rf else None, 0.5 * (Rf['S_ref_hi'] - Rf['S_ref_lo']) if Rf else None)
    ax.plot([], [], 'o', mfc='none', color='0.4', label=r'hollow = $\gamma=0$ reading')
    ax.set_title('Stress vs strain: least-squares slopes incl. $\\gamma=0$ (dotted) and through-origin:  '
                 + ',  '.join(f"$G_{{\\rm {n[:4]}}}\\approx{sig(s)}$ / {sig(g0)} ({k} pts)" for n, s, g0, k in fits) + '\n' + cfg.sim_name, fontsize=11)
    ax.set_xlabel(r'held shear strain  $\gamma$'); ax.set_ylabel(r"plateau $\sigma'_{xz}$  (LJ)")
    ax.grid(alpha=0.3); ax.set_xlim(left=-0.005)
    smart_legend(ax, fontsize=12)
    L_fits = {n: (s, g0) for n, s, g0, k in fits}
    return _save(fig, cfg, 'sweep_stress_strain'), L_fits


def fig_normal_sweep(cfg, R, levels):
    fig, ax = plt.subplots(figsize=(9, 6), constrained_layout=True)
    g = np.array([L['gamma'] for L in levels])
    for key, lab, col, mk in (('N1_p', r'$N_1$ polymer', WONG['blue'], 'o'), ('N2_p', r'$N_2$ polymer', WONG['vermillion'], 's'),
                              ('N1_t', r'$N_1$ total', WONG['blue'], 'o'), ('N2_t', r'$N_2$ total', WONG['vermillion'], 's')):
        v = np.array([L[key][0] for L in levels]); lo = np.array([L[key][1] for L in levels]); hi = np.array([L[key][2] for L in levels])
        hollow = key.endswith('_t')
        ax.errorbar(g, v, yerr=[v - lo, hi - v], fmt=mk + ('--' if hollow else '-'), ms=8, lw=1.5, color=col, capsize=5,
                    label=lab, **({'mfc': 'none'} if hollow else {}))
    ax.axhline(0, color='k', ls='--', lw=1, alpha=0.5)
    ax.set_xlabel(r'held shear strain  $\gamma$'); ax.set_ylabel('normal stress difference  (LJ)')
    ax.set_title(r'Normal stress differences vs strain (plateau means; both $\rightarrow 0$ for a linear isotropic network)', fontsize=12)
    ax.grid(alpha=0.3); smart_legend(ax, fontsize=11)
    return _save(fig, cfg, 'sweep_normal_stress')


def fig_Dc_fine_sweep(cfg, R, levels):
    """Fine-file relaxation across the sweep: (a) mode times tau_k vs strain, (b) their diffusive readings
    D_c,k = L^2/(4 pi^2 k^2 tau_k) (collapse = diffusive; spread as 1/k^2 = one time for every mode),
    then one panel per level with a_k(t) and the fits."""
    hd = [L for L in levels if L.get('Dc_fine') is not None]
    if not hd:
        print('fine D_c sweep figure skipped (no fine files)')
        return None
    n = len(hd)
    fig, axes = plt.subplots(1, n + 2, figsize=(13 + 5.5 * n, 6), constrained_layout=True)
    fig.suptitle(f'Transverse relaxation from the FINE displacement files across the sweep  |  {cfg.sim_name}', fontsize=13, fontweight='bold')
    cols = [WONG['blue'], WONG['vermillion'], WONG['green'], WONG['orange'], WONG['reddishpurple']]
    g = np.array([L['gamma'] for L in hd])
    nk = max(len(L['Dc_fine']['modes']) for L in hd)
    for j in range(nk):
        tau = np.array([L['Dc_fine']['modes'][j]['tau'] if j < len(L['Dc_fine']['modes']) else np.nan for L in hd])
        Dc = np.array([L['Dc_fine']['modes'][j]['Dc'] if j < len(L['Dc_fine']['modes']) else np.nan for L in hd])
        axes[0].plot(g, tau, 'o-', color=cols[j % len(cols)], ms=8, lw=1.8, label=fr'$k={j + 1}$')
        axes[1].plot(g, Dc, 'o-', color=cols[j % len(cols)], ms=8, lw=1.8, label=fr'$k={j + 1}$')
    axes[0].plot(g, [L['Dc_fine']['tau_joint'] for L in hd], 'k--', lw=1.5, label=r'joint one-$\tau$ fit')
    axes[1].plot(g, [L['Dc_fine']['Dc_joint'] for L in hd], 'k--', lw=1.5, label=r'joint one-$D_c$ fit')
    axes[0].set(xlabel=r'held shear strain  $\gamma$', ylabel=r'$\tau_k$  ($\tau$)', yscale='log'); axes[0].set_title(r'(a) mode relaxation times', fontsize=14)
    axes[1].set(xlabel=r'held shear strain  $\gamma$', ylabel=r'$D_{c,k}=L^2/(4\pi^2k^2\tau_k)$  ($\sigma^2/\tau$)', yscale='log')
    axes[1].set_title(r'(b) diffusive reading per mode', fontsize=14)
    for ax in axes[:2]:
        ax.margins(x=0.12); ax.grid(alpha=0.3, which='both'); smart_legend(ax, fontsize=11)
    for k, L in enumerate(hd):
        ax = axes[k + 2]; F = L['Dc_fine']; th = F['t_lj'][F['hold']]
        for j, m in enumerate(F['modes']):
            c = cols[j % len(cols)]
            ax.plot(th, F['a'][F['hold'], j], '.', color=c, ms=3, alpha=0.5)
            if np.isfinite(m['tau']):
                tt = np.linspace(0, th[-1], 300)
                ax.plot(tt, m['A'] * np.exp(-tt / m['tau']) + m['c'], '-', color=c, lw=2, label=fr"$k={m['k']}$: $\tau_k={sig(m['tau'])}$")
        ax.axhline(0, color='0.5', lw=1, alpha=0.6)
        ax.set(xlabel=r'hold time  ($\tau$)', ylabel=r'$a_k(t)$  ($/L$)')
        ax.set_title(fr"({'cdefghij'[k]}) $\gamma={sig(L['gamma'], 3)}$:  {F['pref'].split(' (')[0]}", fontsize=12, color=level_color(levels.index(L)))
        ax.grid(alpha=0.3); smart_legend(ax, fontsize=10)
    return _save(fig, cfg, 'sweep_Dc_fine')


def fig_Dc_sweep(cfg, R, levels):
    """D_c of every level's UNLOAD relaxation vs the strain released (R^2 and the diffusive / one-time verdict
    annotated), then the lag profiles + fit of every level."""
    hd = [L for L in levels if L.get('Dc') is not None]
    if not hd:
        print('D_c sweep figure skipped (no unload fits)')
        return None
    n = len(hd)
    fig, axes = plt.subplots(1, n + 1, figsize=(7 + 6 * n, 6), constrained_layout=True)
    fig.suptitle(f'$D_c$ of the unload relaxation across the sweep (grips back to $\\gamma=0$ after every hold)  |  {cfg.sim_name}', fontsize=13, fontweight='bold')
    ax = axes[0]
    g = np.array([L['gamma'] for L in hd]); v = np.array([L['Dc']['Dc'] for L in hd])
    ax.plot(g, v, 'o-', color=WONG['reddishpurple'], lw=2, ms=8)
    for L in hd:
        F = L['Dc']
        ax.annotate(f"$R^2$={sig(F['R2'])}; {'diff' if F['pref'].startswith('diff') else ('one-tau' if F['pref'].startswith('one') else '?')}"
                    + (' BOUND' if F['at_bound'] else ''), (L['gamma'], F['Dc']), textcoords='offset points', xytext=(0, -12),
                    ha='center', va='top', fontsize=9, color='0.35', annotation_clip=True)
    ax.margins(x=0.12, y=0.2)
    ax.set_xlabel(r'strain released  $\gamma$'); ax.set_ylabel(r'$D_c$  ($\sigma^2/\tau$)'); ax.set_title(r'(a) $D_c$ (unload) vs strain', fontsize=14)
    ax.grid(alpha=0.3)
    for k, L in enumerate(hd):
        ax = axes[k + 1]; F = L['Dc']
        cmap = plt.cm.viridis; tf = F['t'][F['fit']]; norm = Normalize(vmin=tf.min(), vmax=tf.max())
        for ti, row, mrow, c0 in zip(tf, F['du'][F['fit']], F['model'], F['consts']):
            c = cmap(norm(ti))
            ax.plot(F['zf'], row - c0, 'o', color=c, ms=2.5, alpha=0.35)
            ax.plot(F['zf'], mrow - c0, '-', color=c, lw=1.3)
        ax.axhline(0, color='k', lw=0.8, alpha=0.5)
        ax.set(xlabel=r'$\hat z$', ylabel=r'lag $/L$', xlim=(0, 1))
        ax.set_title(fr"({'bcdefgh'[k]}) $\gamma={sig(L['gamma'], 3)}$:  $D_c={sig(F['Dc'])}$, $R^2={sig(F['R2'])}$", fontsize=13,
                     color=level_color(levels.index(L)))
        ax.grid(alpha=0.3)
    return _save(fig, cfg, 'sweep_Dc')


def fig_kappa_sweep(cfg, R, levels):
    hk = [L for L in levels if L.get('kappa')]
    if not hk:
        print('kappa sweep figure skipped')
        return None
    fig, ax = plt.subplots(figsize=(9, 6), constrained_layout=True)
    for key, lab, col, mk in (('net', r'$D_c/G_\mathrm{network}$', WONG['blue'], 'o'), ('ser', r'$D_c/G_\mathrm{series}$', WONG['vermillion'], 's')):
        Ls = [L for L in hk if key in L['kappa']]
        if not Ls:
            continue
        g = np.array([L['gamma'] for L in Ls]); k = np.array([L['kappa'][key]['k'] for L in Ls])
        ax.errorbar(g, k, yerr=[k - [L['kappa'][key]['lo'] for L in Ls], [L['kappa'][key]['hi'] for L in Ls] - k],
                    fmt=mk + '-', ms=10, lw=2, color=col, capsize=6, label=lab)
    ax.set_xlabel(r'held shear strain  $\gamma$'); ax.set_ylabel(r'$\kappa = D_c/G$  (LJ)')
    ax.set_title(r'Hydraulic permeability $\kappa = D_c/G$ vs strain  ($D_c$ from the unload relaxation)', fontsize=15); ax.grid(alpha=0.3)
    smart_legend(ax, fontsize=12)
    return _save(fig, cfg, 'sweep_kappa')


def fig_thermo_pressure_sweep(cfg, R, levels):
    fig, ax = plt.subplots(figsize=(11, 6), constrained_layout=True)
    for i, L in enumerate(levels):
        ax.plot(L['ts'], L['Pth_ts'], '-o', ms=3, lw=1.8, color=level_color(i),
                label=fr"$\gamma={sig(L['gamma'], 4)}$: plateau {fmt_val_unc(L['Pth'][0], 0.5 * (L['Pth'][2] - L['Pth'][1]))}")
    ax.axhline(cfg.P_BARO, color='k', ls=':', lw=1.4, label=f'$P_{{\\rm bath}} = {sig(cfg.P_BARO)}$')
    Rf = R.get('ref')
    if Rf is not None:
        ax.axhline(Rf['Pth'][0], color='0.4', ls='--', lw=1.4, label=f"reference $\\gamma=0$: {sig(Rf['Pth'][0])}")
    ax.set_xlabel('time step'); ax.set_ylabel(r'$P_{th}$  (static-group bulk tensor, LJ)')
    ax.set_title(f'Thermodynamic pressure $P_{{th}}=\\frac{{1}}{{3}}\\mathrm{{tr}}(\\sigma^t)$ over every hold  |  {cfg.sim_name}', fontsize=13)
    ax.grid(alpha=0.3); smart_legend(ax, fontsize=11)
    return _save(fig, cfg, 'sweep_thermo_pressure')


# ===========================================================================
#  9. SUMMARIES
# ===========================================================================
def print_summary(cfg, levels):
    ci = int(cfg.ci_level * 100)
    how = "G = increment from the gamma = 0 reference" if cfg.G_SUBTRACT_REF else 'G = absolute stress / gamma'
    if cfg.G_SUBTRACT_REF and any(L['G_ref'] == 'absent' for L in levels):
        how += '; ABSOLUTE for levels without _ref files'
    print(f"\nSUMMARY  ({cfg.sim_name}; {ci}% CIs; {how}; network stress sigma' = sigma^t - p_pore)")
    print(f"{'target':>7s} {'gamma':>8s} {'G_net':>21s} {'G_ser':>21s} {'G_plate':>21s} {'G_polymer(check)':>21s} {'P_th,tens':>9s} {'P_th,prof':>9s} "
          f"{'swap':>6s} {'N1/sxz':>7s} {'D_c(unload)':>11s} {'kappa_net':>10s}")
    for L in levels:
        def ci_(d):
            return f"{d['G']:.4f} [{d['lo']:.4f},{d['hi']:.4f}]" if d else 'n/a'
        sxz = abs(np.nanmean(L['sxz_t_ts'][L['plat']]))
        dc = (f"{L['Dc']['Dc']:.3e}" + ('*' if L['Dc']['at_bound'] else '')) if L.get('Dc') else 'n/a'
        kn = f"{L['kappa']['net']['k']:.3e}" if L.get('kappa', {}).get('net') else 'n/a'
        pp = f"{L['Pth_prof_int'][0]:9.4f}" if 'Pth_prof_int' in L else f"{'n/a':>9s}"
        sw = f"{L['swap_plat']:6.1%}" if 'swap_plat' in L else f"{'n/a':>6s}"
        print(f"{L['gamma_target']:7.4f} {L['gamma']:8.5f} {ci_(L['G'].get('net')):>21s} {ci_(L['G'].get('ser')):>21s} "
              f"{ci_(L['G'].get('plate')):>21s} {ci_(L['G'].get('pp')):>21s} {L['Pth'][0]:9.4f} {pp} {sw} "
              f"{L['N1_t'][0] / max(sxz, 1e-30):+7.3f} {dc:>11s} {kn:>10s}")
    print('  P_th,tens = bulk tensor (box-integrated); P_th,prof = profile interior (swap-corrected for static-group files); '
          'swap = fraction of the profiled solvent behind the plates in the plateau (static-group files: the swapped-out fraction; '
          'whole-box files: the film)')
    print("  gamma = the strain G and kappa divide by (G_STRAIN = %r; chain disp -> rg -> trk -> applied).  Per level:" % cfg.G_STRAIN)
    for L in levels:
        print(f"    {L['lvl']}: used gamma_{L.get('gamma_src', 'applied')} = {L['gamma']:.5f} ± {L.get('gamma_half', 0.0):.5f}  |  prescribed {L.get('gamma_applied', np.nan):.5f}"
              + (f"  disp {L['gamma_disp']:.5f}" if 'gamma_disp' in L else '') + (f"  Rg {L['gamma_rg']:.5f}" if 'gamma_rg' in L else '')
              + (f"  trk {L['gamma_trk']:.5f}" if 'gamma_trk' in L else '')
              + (f"  ->  G_net with the prescribed strain would be {L['G']['net']['G'] * L['gamma'] / L['gamma_applied']:.4f}" if 'net' in L['G'] and L.get('gamma_src', 'applied') != 'applied' and L.get('gamma_applied') else ''))
    if any(L.get('Dc') for L in levels):
        print('  D_c(unload) = the transverse relaxation after the grips return to gamma = 0 (deck Phase 2c; lag of the cumulative displacement '
              'profile to its late plateau, sine modes, one D_c; * = at a search bound);  kappa = D_c(unload)/G_net.  Per level: '
              + '; '.join(f"{L['lvl']}: {L['Dc']['pref']} (one-tau/diffusive residual {L['Dc']['res_ratio']:.2f})" for L in levels if L.get('Dc')))
    elif cfg.two_pist and cfg.DC_UNLOAD:
        print('  D_c / kappa: no unload files (the run had UNLOAD=0); the compression hold itself is not used for a diffusivity')




# ===========================================================================
#  SHEAR RECORD (2026-12-07): what the closure figure of the isotropic sweep reads
# ===========================================================================
def save_G_record(cfg, R, levels, path=None):
    """Write the run's shear record (per level: the strain G divides by with its CI half-width and
    every G estimator with its CI) to <DATA_DIR>/G_record.json and to
    flow_data_local/raw_data/simple_shear/G_record_latest.json (isotropic.fig_closure_sweep reads
    the latter unless its Config names another: G_RECORD)."""
    import json, datetime
    rows = []
    for L in sorted(levels, key=lambda L: L['gamma']):
        r = dict(level=str(L['lvl']), gamma=float(L['gamma']), gamma_src=str(L.get('gamma_src', 'applied')),
                 gamma_half=float(L.get('gamma_half', 0.0)), gamma_applied=float(L.get('gamma_applied', L['gamma'])))
        for key, g in (L.get('G') or {}).items():
            r.update({f'G_{key}': float(g['G']), f'G_{key}_lo': float(g['lo']), f'G_{key}_hi': float(g['hi'])})
        rows.append(r)
    rec = dict(run_id=cfg.RUN_ID, sim_name=cfg.sim_name, dataname=cfg.DATANAME, G_STRAIN=cfg.G_STRAIN,
               saved=datetime.datetime.now().isoformat(timespec='minutes'), levels=rows)
    outs = [Path(path)] if path else [cfg.DATA_DIR / 'G_record.json', cfg.DATA_DIR.parent / 'G_record_latest.json']
    for o in outs:
        o.parent.mkdir(parents=True, exist_ok=True)
        o.write_text(json.dumps(rec, indent=1, default=lambda x: None if (isinstance(x, float) and not np.isfinite(x)) else float(x)))
    print(f"shear record saved ({len(rows)} level(s); G_network "
          + ', '.join(f"{r['G_net']:.4f} at gamma {r['gamma']:.3f}" for r in rows if 'G_net' in r) + '):\n  ' + '\n  '.join(str(o) for o in outs))
    return rec
