"""Statistical errors of simulation averages, after Allen and Tildesley, Computer Simulation of Liquids, 2nd ed. (2017),
sections 8.3 and 8.4.  Equation numbers below are theirs.

Notation.  tau is the Lennard-Jones time unit and nothing else.  A&T also write tau for a count of stored samples; those
counts are renamed here (2026-12-18): N = samples in the window (their tau_run), m = samples in a block (their tau_blk),
n_blk = N / m blocks, k = a lag in samples.  A time in LJ units is always (number of samples) x (sample spacing dt_s).

One steady window of one trajectory, values A(1) ... A(N):
  run average            <A>_run                                               (8.11)
  variance of the data   sigma^2(A), bias corrected                            (8.13)
  block averages         <A>_b over n_blk blocks of m samples                  (8.14), their variance sigma^2(<A>_blk) (8.15)
  statistical inefficiency  s = lim m sigma^2(<A>_blk) / sigma^2(A)            (8.16), read from s(m) against 1/m
                            (linear at large blocks, eq. 8.22; Fig. 8.2(c))
  error of the average   sigma^2(<A>_run) = s sigma^2(A) / N                   (8.17)
  correlation time       t_A = s dt_s / 2                                      (8.23)
  the same s from the normalized correlation function c(k), by FFT (8.6-8.8):
                         s(m) = 1 + 2 sum_{k<m} (1 - k/m) c(k)                 (8.19, discrete)
  fluctuations           sigma^2(<dA^2>_run) = s <dA^2>^2 / N                  (8.26 with t'_A = t_A)
  correlation function   sigma(c(k)) = (s / (N - k))^(1/2) (1 - c(k))          (8.33, N -> N - k)
Each block point carries the relative error (2 / (n_blk - 1))^(1/2) of Flyvbjerg and Petersen (A&T p. 286).
"""

import numpy as np
from scipy import stats

FIT_MIN_BLOCKS = 8        # block lengths with fewer blocks are drawn but not fitted (their own error is above 50 %)
FIT_MIN_LENGTH = 2.0      # the fit starts at m = FIT_MIN_LENGTH x s: the 1/m form holds for blocks long against t_A
FIT_MIN_POINTS = 3
FIT_GROW = 1.3           # factor by which the start of the fit is moved to longer blocks while the points still curve
SHORT_RUN = 20.0          # fewer independent samples (N / s) than this is flagged


def tcf(x):
    """Normalized time correlation function c(k), k = 0 ... N - 1, by the FFT method (A&T 8.3.2): pad with N
    zeros, transform, square modulus, inverse transform, divide by the number of origins N - k (steps a-e)."""
    x = np.asarray(x, float)
    n = len(x)
    d = x - x.mean()
    f = np.fft.rfft(d, n=2 * n)
    c = np.fft.irfft(f * np.conj(f), n=2 * n)[:n].real / (n - np.arange(n))
    return c / c[0] if c[0] > 0 else np.zeros(n)


def s_of_block_tcf(c, n_blk_len):
    """s(m) from the correlation function, the discrete form of eq. (8.19): the solid lines of Fig. 8.2(c)."""
    c = np.asarray(c, float)
    out = []
    for m in np.atleast_1d(n_blk_len).astype(int):
        j = np.arange(1, min(m, len(c)))
        out.append(1.0 + 2.0 * np.sum((1.0 - j / m) * c[j]))
    return np.array(out)


def s_running(c):
    """Running integral of c(k), 1 + 2 sum_{j<=k} c(j): Fig. 8.2(b)."""
    c = np.asarray(c, float)
    return 1.0 + 2.0 * np.concatenate(([0.0], np.cumsum(c[1:])))


def s_plateau(c, window=5.0):
    """Plateau of the running integral, read at the first lag that is `window` times the integral so far (the integral
    'must be continued until a plateau is reached', A&T p. 285; beyond it only noise is added).  Returns (s, lag)."""
    sr = s_running(c)
    for w in range(1, len(sr)):
        if w >= window * max(sr[w], 1.0):
            return float(sr[w]), w
    return float(sr[-1]), len(sr) - 1


def block_lengths(n, n_min_blocks=4, n_max=240):
    """Block lengths from 1 sample up to the longest that still leaves n_min_blocks blocks: every length when there are
    few, else n_max of them evenly spread in 1/m (the axis of Fig. 8.2(c)) with the short end kept in full."""
    hi = max(n // n_min_blocks, 1)
    m = np.arange(1, hi + 1)
    if len(m) > n_max:
        m = np.unique(np.concatenate([np.arange(1, 25), np.round(1.0 / np.linspace(1.0 / hi, 1.0 / 25, n_max))]).astype(int))
    return m[(m >= 1) & (m <= hi)]


def s_of_block(x, lengths=None):
    """Block-average estimate s(m) = m sigma^2(<A>_blk) / sigma^2(A), eqs. (8.14)-(8.16).  Blocks start at the
    first sample; a remainder shorter than one block is dropped.  Returns dict(len, n_blk, s, err) with err the
    Flyvbjerg-Petersen error s (2 / (n_blk - 1))^(1/2)."""
    x = np.asarray(x, float)
    n = len(x)
    lengths = block_lengths(n) if lengths is None else np.asarray(lengths, int)
    var = np.var(x, ddof=1)
    L, nb, s = [], [], []
    for m in lengths:
        k = n // m
        if k < 2 or var <= 0:
            continue
        b = x[:k * m].reshape(k, m).mean(axis=1)
        L.append(m); nb.append(k); s.append(m * np.sum((b - x[:k * m].mean()) ** 2) / (k - 1) / var)
    L, nb, s = np.array(L, int), np.array(nb, int), np.array(s, float)
    return dict(len=L, n_blk=nb, s=s, err=s * np.sqrt(2.0 / np.maximum(nb - 1, 1)))


def inefficiency(x):
    """Statistical inefficiency s of a stationary series (in samples).
    Primary: the intercept at 1/m -> 0 of a straight line through the block points with m >= FIT_MIN_LENGTH x s
    and at least FIT_MIN_BLOCKS blocks, weighted by their Flyvbjerg-Petersen relative errors (Fig. 8.2(c), dashed lines).
    If the points in that range still curve away from the line by more than their errors (a slow weak tail of the
    correlation function, as in an anticorrelated series), the range starts at longer blocks until they do not.
    Cross-check: the plateau of the integrated correlation function (Fig. 8.2(b)).
    Without FIT_MIN_POINTS block points in that range the run is too short for the extrapolation and `converged` is False:
    s is then the intercept of the last line that could be fitted (over blocks shorter than asked for), or without any line
    the larger of the plateau and the largest block value.
    Returns dict(s, s_err, s_tcf, lag, converged, fit=(intercept, slope), fit_mask, blocks, c, n)."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    out = dict(s=1.0, s_err=np.nan, s_tcf=1.0, lag=0, converged=False, fit=(1.0, 0.0), fit_mask=np.zeros(0, bool),
               blocks=dict(len=np.zeros(0, int), n_blk=np.zeros(0, int), s=np.zeros(0), err=np.zeros(0)), c=np.ones(1), n=n)
    if n < 8 or np.var(x) <= 0:
        return out
    c = tcf(x)
    s_c, lag = s_plateau(c)
    B = s_of_block(x)
    s = max(s_c, 1.0)
    mask, fit, ok, settled = np.zeros(len(B['len']), bool), (s, 0.0), False, False
    cut = FIT_MIN_LENGTH * s
    for _ in range(60):                                    # the fit range depends on s and on where the points turn linear
        m = (B['len'] >= cut) & (B['n_blk'] >= FIT_MIN_BLOCKS)
        if m.sum() < FIT_MIN_POINTS:
            break
        w = np.sqrt(np.maximum(B['n_blk'][m] - 1, 1) / 2.0)             # 1 / relative error: a point that reads low by chance must not gain weight
        b, a = np.polyfit(1.0 / B['len'][m], B['s'][m], 1, w=w)      # s(m) = a + b / m
        if not np.isfinite(a) or a <= 0:
            cut *= FIT_GROW
            continue
        mask, fit, ok = m, (float(a), float(b)), True
        chi2 = np.mean(((B['s'][m] - (a + b / B['len'][m])) / np.maximum(a * np.sqrt(2.0 / np.maximum(B['n_blk'][m] - 1, 1)), 1e-12)) ** 2)
        if chi2 > 1.0:                                     # the points still curve away from a line: start at longer blocks
            cut *= FIT_GROW
        elif cut < 0.95 * FIT_MIN_LENGTH * a:              # a line, but over blocks shorter than FIT_MIN_LENGTH x its own intercept
            cut = FIT_MIN_LENGTH * a
        else:
            settled = True
            break
    if ok:
        s = fit[0]
        s_err = s * np.sqrt(2.0 / max(B['n_blk'][mask].max() - 1, 1))
        ok = settled
    else:
        big = B['s'][B['n_blk'] >= FIT_MIN_BLOCKS]
        s = max([s_c] + ([float(big.max())] if len(big) else []))
        s_err = np.nan
    out.update(s=float(s), s_err=float(s_err), s_tcf=float(s_c), lag=int(lag), converged=bool(ok), fit=fit, fit_mask=mask, blocks=B, c=c)
    return out


def run_average(x, ci=0.95, dt_s=None):
    """Run average of a steady window with its error, eqs. (8.11), (8.13), (8.17): sigma(<A>_run) = (s sigma^2(A) / N)^(1/2).
    The interval is mean +- z sigma with z the normal quantile of `ci` (1.96 at 95 %): the average of many correlation
    times is Gaussian by the central limit theorem (A&T p. 282).
    Returns dict(mean, var, n, s, s_err, s_tcf, sem, half, lo, hi, n_ind, t_A, converged, short, ie); t_A = s dt_s / 2 in the
    units of dt_s (None: in samples).  `ie` is the full inefficiency() record for plotting."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 2:
        m = float(x.mean()) if n else np.nan
        return dict(mean=m, var=np.nan, n=n, s=1.0, s_err=np.nan, s_tcf=1.0, sem=np.nan, half=np.nan, lo=np.nan, hi=np.nan,
                    n_ind=float(n), t_A=np.nan, converged=False, short=True, ie=None)
    ie = inefficiency(x)
    var = float(np.var(x, ddof=1))
    s = max(ie['s'], 1e-3)
    sem = float(np.sqrt(s * var / n))
    half = float(stats.norm.ppf(0.5 + ci / 2) * sem)
    m = float(x.mean())
    return dict(mean=m, var=var, n=n, s=s, s_err=ie['s_err'], s_tcf=ie['s_tcf'], sem=sem, half=half, lo=m - half, hi=m + half,
                n_ind=n / s, t_A=0.5 * s * (dt_s if dt_s is not None else 1.0), converged=ie['converged'],
                short=(not ie['converged']) or n / s < SHORT_RUN, ie=ie)


def fluctuation(x, ci=0.95, s=None):
    """Fluctuation <dA^2>_run with its error from eq. (8.26), sigma^2(<dA^2>_run) = 2 t'_A <dA^2>^2 / t_run, taking
    t'_A = t_A (exact for an exponential correlation function, A&T 8.4.2), so that the relative error is (s / N)^(1/2).
    Returns dict(var, sem, half, lo, hi, s, n)."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    s = inefficiency(x)['s'] if s is None else float(s)
    v = float(np.var(x, ddof=1))
    sem = v * np.sqrt(max(s, 1e-3) / n)
    half = float(stats.norm.ppf(0.5 + ci / 2) * sem)
    return dict(var=v, sem=float(sem), half=half, lo=v - half, hi=v + half, s=s, n=n)


def tcf_error(c, s):
    """Standard error of the normalized correlation function, eq. (8.33) with the run length replaced by the number of
    origins left at each lag (A&T p. 289): (s / (N - k))^(1/2) (1 - c(k)).  Zero at k = 0."""
    c = np.asarray(c, float)
    n = len(c)
    return np.sqrt(max(s, 0.0) / np.maximum(n - np.arange(n), 1)) * (1.0 - c)


def block_average(blocks, ci=0.95):
    """Average of a few block averages with its error from eq. (8.25): sigma^2(<A>_run) = sigma^2(<A>_blk) / n_blk, valid when
    the blocks are long against the correlation time.  For profiles, where each stored profile is already LAMMPS's average
    over one output interval.  The variance from n_blk blocks is itself uncertain by (2 / (n_blk - 1))^(1/2), so the
    interval uses Student's t with n_blk - 1 degrees of freedom, which tends to the normal 1.96 for many blocks.
    Returns (mean, half)."""
    b = np.asarray(blocks, float)
    b = b[np.isfinite(b)]
    n = len(b)
    if n < 2:
        return (float(b.mean()) if n else np.nan), np.nan
    return float(b.mean()), float(stats.t.ppf(0.5 + ci / 2, n - 1) * np.std(b, ddof=1) / np.sqrt(n))


# ───────────────────────────────────────────── figures ─────────────────────────────────────────────

COLORS = ['#000000', '#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9']


def _dt_note(r):
    return rf"1 sample = {r['dt_s']:g} $\tau$" if r.get('dt_s') else ''


def panel_c(ax, r, label='', color='k', n_show=14):
    """Fig. 8.2(c) for one quantity: s from block averages (points, Flyvbjerg-Petersen error bars) against the inverse
    block length, the same s from the correlation function (solid, eq. 8.19), and the large-block line with its intercept
    (dashed, eq. 8.22).  Filled points are in the fit.  r = run_average() record."""
    ie = r['ie']
    B, m = ie['blocks'], ie['fit_mask']
    lo = max(1.0, 0.4 * r['s'])                                          # shorter blocks say nothing about the limit
    show = B['len'] >= lo
    xi = 1.0 / B['len']
    pick = np.zeros(len(xi), bool)                                       # thin the points evenly along the axis
    for g in np.linspace(xi[show].min(), xi[show].max(), n_show):
        pick[np.flatnonzero(show)[np.argmin(np.abs(xi[show] - g))]] = True
    for sel, mfc in ((pick & ~m, 'none'), (pick & m, color)):
        ax.errorbar(xi[sel], B['s'][sel], yerr=B['err'][sel], fmt='o', ms=6, mfc=mfc, color=color, capsize=2.5, lw=1.0)
    mm = np.arange(int(np.ceil(lo)), B['len'].max() + 1)
    ax.plot(1.0 / mm, s_of_block_tcf(ie['c'], mm), '-', color=color, lw=1.4)
    if m.any():
        a, b = ie['fit']
        ge = np.array([0.0, xi[m].max()])
        ax.plot(ge, a + b * ge, '--', color=color, lw=1.2)
    ax.set_xlim(0.0, xi[show].max() * 1.04)
    ax.set_ylim(0.0, max(1.9 * r['s'], 1.2 * np.nanmax(B['s'][pick])))
    ax.set_xlabel(r'$1/m$  (inverse block length, samples$^{-1}$)')
    ax.set_title(label + '\n' + rf"$s$ = {r['s']:.3g},  $t_A$ = {r['t_A']:.3g} $\tau$,  $N/s$ = {r['n_ind']:.0f}"
                 + '\n' + _dt_note(r) + (';  run short' if r['short'] else ''))
    return ax


def panel_a(ax, r, label='', color='k'):
    """Fig. 8.2(a): normalized correlation function with the error band of eq. (8.33)."""
    ie = r['ie']
    n = int(min(len(ie['c']) // 2, max(6 * r['s'], 3 * ie['lag'], 20)))
    lag, c, e = np.arange(n), ie['c'][:n], tcf_error(ie['c'], r['s'])[:n]
    ax.plot(lag, c, '-', color=color, lw=1.4)
    ax.fill_between(lag, c - e, c + e, color=color, alpha=0.2, lw=0)
    ax.axhline(0.0, color='0.5', lw=0.6)
    ax.set_xlabel(r'lag $k$  (samples)')
    ax.set_title(label)
    return ax


def panel_b(ax, r, label='', color='k'):
    """Fig. 8.2(b): running integral of c(k); the point is where the plateau is read."""
    ie = r['ie']
    n = int(min(len(ie['c']) // 2, max(6 * r['s'], 3 * ie['lag'], 20)))
    ax.plot(np.arange(n), s_running(ie['c'])[:n], '-', color=color, lw=1.4)
    ax.plot([ie['lag']], [ie['s_tcf']], 'o', color=color, ms=6)
    ax.axhline(r['s'], color=color, ls='--', lw=1.0)
    ax.set_xlabel(r'lag $k$  (samples)')
    ax.set_title(label)
    return ax


def fig_deck(records, title='', panels='c', ncols=3):
    """One figure per deck.  panels = 'c': one Fig. 8.2(c) panel per quantity, ncols to a row.  panels = 'abc': one row
    per quantity with the three panels of Fig. 8.2 side by side.  Block lengths m and lags k count stored samples;
    tau in the titles is the LJ time unit, and each title states the sample spacing in it."""
    import matplotlib.pyplot as plt
    labs = list(records)
    cols = [p for p in 'abc' if p in panels]
    draw = dict(a=panel_a, b=panel_b, c=panel_c)
    ylab = dict(a=r'$c(k)$', b=r'$1+2\sum_{j\leq k}c(j)$', c=r'$s(m)$')
    rc = {'font.size': 11, 'axes.labelsize': 11, 'axes.titlesize': 10, 'xtick.labelsize': 10, 'ytick.labelsize': 10}
    with plt.rc_context(rc):
        if cols == ['c']:
            nc = min(ncols, len(labs))
            nr = int(np.ceil(len(labs) / nc))
            fig, axs = plt.subplots(nr, nc, figsize=(4.6 * nc, 3.9 * nr + 0.5), squeeze=False)
            for k, lab in enumerate(labs):
                ax = axs[k // nc, k % nc]
                panel_c(ax, records[lab], lab, COLORS[k % len(COLORS)])
                if k % nc == 0:
                    ax.set_ylabel(ylab['c'] + r'$\,=m\,\sigma^2(\langle A\rangle_{\rm blk})/\sigma^2(A)$')
            for ax in axs.ravel()[len(labs):]:
                ax.set_visible(False)
        else:
            fig, axs = plt.subplots(len(labs), len(cols), figsize=(4.6 * len(cols), 3.6 * len(labs) + 0.5), squeeze=False)
            for k, lab in enumerate(labs):
                for j, p in enumerate(cols):
                    draw[p](axs[k, j], records[lab], lab, COLORS[k % len(COLORS)])
                    axs[k, j].set_ylabel(ylab[p])
        fig.suptitle(title, fontsize=13)
        fig.tight_layout()
    return fig


# ───────────────────────────── the series behind the reported numbers, per deck ─────────────────────────────

def _win(step, x, step0, step1=None):
    step, x = np.asarray(step, float), np.asarray(x, float)
    m = (step >= step0) & np.isfinite(x) & ((step <= step1) if step1 is not None else True)
    return step[m], x[m]


def _rg_series(path, col=3):
    import uniaxial as uni
    try:
        g = uni.load2c(path, 4)
    except Exception:
        return None
    return None if g is None or len(g) < 8 else (g[:, 0], g[:, col])


def _stress_series(cfg, tag, comps, interior, bath=None):
    """Fine-cadence stress series of a hold or of the permeation drive (decks since 2026-12-18, -var series_freq):
    the sigma<comp>_{polymer,solvent}_series profiles -> (steps, mean over `comps` and over the `interior` bins of the
    total stress, less its mean over the `bath` bins when given = the network stress).  None when the run wrote none."""
    import uniaxial as uni
    acc, steps = None, None
    for c in comps:
        fp, fs = cfg.path(f'sigma{c}_polymer_series', tag), cfg.path(f'sigma{c}_solvent_series', tag)
        if not (fp.exists() and fs.exists()):
            return None
        sp, ss = uni.read_ave_time_file(fp), uni.read_ave_time_file(fs)
        n = min(len(sp), len(ss))
        if n < 16:
            return None
        tot = np.array([x[2] for x in sp[:n]]) + np.array([x[2] for x in ss[:n]])
        k = min(tot.shape[1], len(interior))
        v = np.nanmean(tot[:, :k][:, interior[:k]], axis=1)
        if bath is not None:
            v = v - np.nanmean(tot[:, :k][:, bath[:k]], axis=1)
        steps = np.array([x[0] for x in sp[:n]], float)
        acc = v if acc is None else acc[:len(v)] + v[:len(acc)]
    return steps[:len(acc)], acc / len(comps)


def _thermo_series(cfg, tag, out, s0):
    """thermo_series (temperature, potential and kinetic energy per block) -> three diagnostic series, when the run wrote it."""
    f = cfg.path('thermo_series', tag)
    if not f.exists():
        return
    d = np.atleast_2d(np.loadtxt(f, comments='#'))
    if d.shape[0] < 16 or d.shape[1] < 4:
        return
    for j, lab in ((1, 'temperature'), (2, 'potential energy'), (3, 'kinetic energy')):
        out[lab] = _win(d[:, 0], d[:, j], s0)


def _fixed(masks):
    """one bath mask for a whole series: the bins that are bath bins at the first AND the last profile snapshot."""
    m = np.asarray(masks, bool)
    return m if m.ndim == 1 else (m[0] & m[-1] if (m[0] & m[-1]).any() else m[-1])


def deck_series(deck, level=None):
    """The time series that enter a reported number of one loaded deck (compare.load_deck), cut to the deck's steady window.
    Returns (title, {label: (steps, values)}).  The window is the one the libraries average over: the drift-tested plateau
    window of the piston / plate / shear-stress series (plateau_window), and the steady flux window in permeation.
    `level` picks the strain level by its tag or its index (default: the first)."""
    kind, cfg = deck['kind'], deck['cfg']
    out = {}
    if kind == 'permeation':
        P = deck['P']
        F = P['flux']
        s0 = float(F['win_step0'])
        out[r'$\Delta P$ between the pistons'] = _win(F['step'], F['P_feed_meas'] - F['P_perm_meas'], s0)
        out[r'feed reservoir pressure'] = _win(F['step'], F['P_feed_meas'], s0)
        c = np.asarray(F['count'], float)
        out[r'flux (permeate count increments)'] = _win(c[1:, 0], np.diff(c[:, 1]) / np.diff(c[:, 0]), s0)
        out[r'gel thickness $L_{R_g}$'] = _win(P['L_step'], P['L_rg'], s0)
        fz = (P.get('disp') or {}).get('forcing') or {}
        if fz.get('sig_sup') is not None and fz.get('steps_sup') is not None:
            out[r'support stress'] = _win(fz['steps_sup'], fz['sig_sup'], s0)
        st = ((P.get('mu') or {}).get('stages') or {}).get('drive')
        if st is not None and st.get('drop_frames') is not None:
            out[r'$\mu_s$ feed $-$ permeate'] = (np.asarray(st['drop_steps'], float), np.asarray(st['drop_frames'], float))
        if P.get('interior') is not None:
            g = _stress_series(cfg, None, ('zz',), np.asarray(P['interior'], bool))
            if g is not None:
                out[r'total stress $\sigma_{zz}$, gel interior'] = _win(g[0], g[1], s0)
        _thermo_series(cfg, None, out, s0)
        return f'permeation ({cfg.RUN_ID})', {k: v for k, v in out.items() if len(v[1]) >= 16}
    levels = deck['levels']
    L = levels[0]
    if level is not None:
        L = levels[level] if isinstance(level, int) else next(x for x in levels if str(x.get('lvl')) == str(level))
    tag = L.get('lvl')
    if kind == 'shear':
        S, s0 = L['series'], float(L['PF']['step0'])
        out[r'network shear stress $\sigma^\prime_{xz}$'] = _win(S['step'], S['st_xz'], s0)
        if 'plate_series' in L:
            out[r'plate shear stress'] = _win(L['plate_series']['step'], L['plate_series']['S'], s0)
        out[r'shear strain $\gamma$'] = _win(S['step'], S['gamma'], s0)
        return f'simple shear, $\\gamma$ = {tag} ({cfg.RUN_ID})', out
    s0 = float(L['PF']['step0'])
    if kind == 'isotropic':
        PP = L['plates']
        out[r'mean plate pressure'] = _win(PP['step'], PP['mean'], s0)
        for a in 'xyz':
            out[rf'plate pressure, ${a}$'] = _win(PP['step'], PP[a], s0)
        T = L.get('strain_tab')
        if T is not None and 'V_rg' in T:
            out[r'gel volume $V_{R_g}$'] = _win(T['step'], T['V_rg'], s0)
        A = (L.get('ax') or {}).get('z')
        if A is not None:
            g = _stress_series(cfg, tag, ('xx', 'yy', 'zz'), np.asarray(A['interior'], bool), _fixed(A['bw']))
            if g is not None:
                out[r'network pressure $\Pi$, gel interior'] = _win(g[0], g[1], s0)
        _thermo_series(cfg, tag, out, s0)
        return f'isotropic compression, $\\varepsilon_{{\\rm vol}}$ = {tag} ({cfg.RUN_ID})', out
    out[r'load-piston pressure $F_z/A$'] = _win(L['pfa_step'], L['pfa_P'], s0)
    W = L.get('wet')
    if W is not None:
        out[r'feed reservoir pressure'] = _win(W['step'], W['P_feed_meas'], s0)
        out[r'permeate reservoir pressure'] = _win(W['step'], W['P_perm_meas'], s0)
    g = _rg_series(cfg.path('gel_dimensions_rg', tag))
    if g is not None:
        out[r'gel thickness $L_{R_g}$'] = _win(g[0], g[1], s0, float(np.asarray(L['pfa_step'])[-1]))
    if L.get('interior') is not None and L.get('bw') is not None:
        for c, lab in (('zz', r"network stress $\sigma^\prime_{zz}$, gel interior"), ('xx', r"network stress $\sigma^\prime_{xx}$, gel interior")):
            g = _stress_series(cfg, tag, (c,), np.asarray(L['interior'], bool), _fixed(L['bw']))
            if g is not None:
                out[lab] = _win(g[0], g[1], s0)
    _thermo_series(cfg, tag, out, s0)
    return f'uniaxial compression, $\\varepsilon$ = {tag} ({cfg.RUN_ID})', out


def configs(manuscript='manuscript_figures.ipynb', shear='simple_shear_single.ipynb'):
    """The runs of the paper, as their own notebooks define them, so this analysis never holds a second copy of a Config:
    the CONFIG cell of the manuscript notebook (compression, permeation, sweep, iso_sweep) and the CONFIG cell of the
    simple-shear notebook (shear).  Returns {name: Config}."""
    import json
    import uniaxial as uni, isotropic as iso, compare as cmp, shear as sh

    def cell(nb):
        for c in json.load(open(nb))['cells']:
            src = ''.join(c['source'])
            if c['cell_type'] == 'code' and '#  CONFIG --' in src[:400]:
                return src
        raise ValueError(f'no CONFIG cell in {nb}')

    ns = dict(uni=uni, iso=iso, cmp=cmp, np=np)
    exec(cell(manuscript), ns)
    out = {k: c for k, c in ns['CFG'].items() if hasattr(c, 'RUN_ID')}
    ns = dict(sh=sh, np=np)
    exec(cell(shear), ns)
    out['shear'] = ns['cfg']
    return out


PLOT_DIR = '../../flow_data_local/plots/error_analysis'
_DECKS = {}


def deck_figure(cfg, level=None, panels='c', ci=0.95, save=True, reload=False):
    """Load one run (cached per RUN_ID in this session), take the steady-window series behind its reported numbers
    (deck_series), and draw Fig. 8.2 for each (fig_deck).  Saved to PLOT_DIR/<RUN_ID>[_<level>].png.  Returns the records."""
    import contextlib, io, os
    import matplotlib.pyplot as plt
    import compare as cmp
    if reload or cfg.RUN_ID not in _DECKS:
        with contextlib.redirect_stdout(io.StringIO()):
            _DECKS[cfg.RUN_ID] = cmp.load_deck(cfg, verbose=False)
    title, series = deck_series(_DECKS[cfg.RUN_ID], level)
    rec = analyze_series(series, cfg, ci)
    fig = fig_deck(rec, title, panels)
    if save:
        os.makedirs(PLOT_DIR, exist_ok=True)
        out = os.path.join(PLOT_DIR, f"{cfg.RUN_ID}{'' if level is None else '_' + str(level)}{'' if panels == 'c' else '_' + panels}.png")
        fig.savefig(out, dpi=150, bbox_inches='tight')
        print('saved', out)
    plt.show()
    return rec


def analyze_series(series, cfg, ci=0.95):
    """run_average of every series of deck_series -> {label: record}; each record gains dt_s (sample spacing in LJ time)."""
    rec = {}
    for lab, (st, x) in series.items():
        if len(x) < 16:
            continue
        dt_s = float(np.median(np.diff(st))) * cfg.dt_lj
        r = run_average(x, ci, dt_s)
        r['dt_s'], r['fluct'] = dt_s, fluctuation(x, ci, r['s'])
        rec[lab] = r
    return rec


def table(records, title=''):
    """Print the SI-table rows of analyze_series: variance, s, t_A, independent samples, error of the mean."""
    print(title)
    print(f"  {'quantity':42s} {'<A>':>11s} {'sigma^2(A)':>11s} {'N':>8s} {'dt_s':>6s} {'s':>7s} {'s(tcf)':>7s} {'t_A/LJ':>8s} {'n_ind':>7s} {'sigma(<A>)':>11s} {'naive':>10s}  flag")
    for lab, r in records.items():
        plain = lab.replace('$', '').replace('\\', '')
        print(f"  {plain[:42]:42s} {r['mean']:11.5g} {r['var']:11.3g} {r['n']:8d} {r['dt_s']:6.3g} {r['s']:7.2f} {r['s_tcf']:7.2f} {r['t_A']:8.3g} "
              f"{r['n_ind']:7.0f} {r['sem']:11.3g} {np.sqrt(r['var'] / r['n']):10.3g}  {'run short' if r['short'] else ''}")
