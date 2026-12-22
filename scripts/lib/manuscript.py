"""manuscript.py -- figure finishing for scripts/manuscript_figures.ipynb (2026-11-22).

The analysis libraries draw each figure with its own text and sizes.  This module takes such a
figure after it is drawn and lets the notebook cell change it without touching the library:

    with ms.capture():                      # the library's plt.show() is held back
        fig = cmp.fig_strain_solvent(...)
    ms.finish(fig, name='fig1_strain_solvent', text=TEXT, size=(7.0, 4.2), fonts=dict(label=11))

Every piece of text of a figure has a key (ms.text_items / ms.print_text):

    suptitle                     the figure title
    fig.text.<j>                 text placed on the figure itself (notes under the axes)
    ax<i>.title | .title_left | .title_right | .xlabel | .ylabel
    ax<i>.legend.title | ax<i>.legend.<j>      legend entries, in drawing order
    ax<i>.text.<j>               annotations and text boxes inside the axes
    (ax<i> = fig.axes[i]; a colorbar is an axes of its own, its label is that axes' ylabel or xlabel)

A cell's TEXT dict is the complete list of the figure's text, each written out as it is drawn: edit a
string to change it, delete its line (or set it to '') to remove it, a legend entry with its handle.
None keeps the library's wording.  Because the strings are fixed in the cell, ms.finish prints a
"check" line when one of them carries decimal numbers (a fitted value) that differ from the ones the
library computes now.  ms.print_text(fig) prints the dict of any figure, with its current wording.

Global settings: ms.set_style(...) once at the top of the notebook (STYLE below); each ms.finish
call can override them for one figure.

Figures drawn here rather than in a deck library: fig_displacement_evolution, and fig_stress_profiles
(solvent, polymer and total stress profiles across the cell, with the reservoirs, plates and pistons named),
and fig_gel_volume (with load_gel_volume: the Rg and BB gel-volume curves of an equilibration run).
"""
from __future__ import annotations

import re
from contextlib import contextmanager
from pathlib import Path

import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------------------------
# global settings (ms.set_style changes them; None = leave what the library drew)
# ---------------------------------------------------------------------------------------------
STYLE = dict(
    font_family=None,        # e.g. 'CMU Serif', 'Times New Roman', 'Helvetica'; None keeps the notebooks' font
    mathtext_fontset=None,   # 'cm' | 'stix' | 'dejavusans' | 'dejavuserif' | 'custom'
    font_scale=1.0,          # multiplies every font size the library used (applied before the fixed sizes below)
    size_suptitle=None,      # fixed font sizes in points, per kind of text; None = library size x font_scale
    size_title=None,
    size_label=None,
    size_tick=None,
    size_legend=None,
    size_text=None,          # annotations, text boxes, notes on the figure
    lw_scale=1.0,            # multiplies every line width (curves, not the axes frame)
    ms_scale=1.0,            # multiplies every marker size
    spine_lw=None,           # axes frame line width
    tick_direction=None,     # 'in' | 'out' | 'inout'
    grid=None,               # True / False forces the grid on / off on every axes; None keeps it
    suptitle=True,           # False drops every figure title (journal figures carry it in the caption)
    panel_titles=True,       # False drops every axes title
    dpi=300,                 # of the saved raster files
    formats=('png', 'pdf'),  # one file per format
    transparent=False,
    out_dir=None,            # where ms.finish saves; None = do not save
)


def set_style(**kw):
    """Change the global settings (keys of STYLE).  Returns the settings in force."""
    bad = [k for k in kw if k not in STYLE]
    if bad:
        raise KeyError(f'unknown style key(s) {bad}; known: {list(STYLE)}')
    STYLE.update(kw)
    if STYLE['font_family']:
        plt.rcParams['font.family'] = STYLE['font_family']
        plt.rcParams['mathtext.rm'] = STYLE['font_family']
    if STYLE['mathtext_fontset']:
        plt.rcParams['mathtext.fontset'] = STYLE['mathtext_fontset']
    return dict(STYLE)


@contextmanager
def capture():
    """Hold back plt.show() while a library figure function runs, so the figure can still be edited
    (the inline backend closes a figure once it is shown).  The library's own saved file is unaffected."""
    old = plt.show
    plt.show = lambda *a, **k: None
    try:
        yield
    finally:
        plt.show = old


# ---------------------------------------------------------------------------------------------
# the text of a figure
# ---------------------------------------------------------------------------------------------
def text_items(fig):
    """[(key, artist, kind)] for every piece of text of the figure; kind = suptitle | title | label | legend | text."""
    items = []
    st = getattr(fig, '_suptitle', None)
    if st is not None:
        items.append(('suptitle', st, 'suptitle'))
    for j, t in enumerate(fig.texts):
        if t is not st and t.get_text():
            items.append((f'fig.text.{j}', t, 'text'))
    for i, ax in enumerate(fig.axes):
        p = f'ax{i}'
        for nm, art in (('title', ax.title), ('title_left', ax._left_title), ('title_right', ax._right_title)):
            if art.get_text():
                items.append((f'{p}.{nm}', art, 'title'))
        for nm, art in (('xlabel', ax.xaxis.label), ('ylabel', ax.yaxis.label)):
            if art.get_text():
                items.append((f'{p}.{nm}', art, 'label'))
        leg = ax.get_legend()
        if leg is not None:
            if leg.get_title().get_text():
                items.append((f'{p}.legend.title', leg.get_title(), 'legend'))
            for j, t in enumerate(leg.get_texts()):
                items.append((f'{p}.legend.{j}', t, 'legend'))
        for j, t in enumerate(ax.texts):
            if t.get_text():                      # an arrow-only annotation has no text to edit
                items.append((f'{p}.text.{j}', t, 'text'))
    return items


def text_dict(fig):
    """{key: current string} of the figure, in drawing order."""
    return {k: a.get_text() for k, a, _ in text_items(fig)}


def print_text(fig, name='TEXT'):
    """Print the figure's text as a dict literal to paste into a cell and edit."""
    print(format_text(fig, name))


def format_text(fig, name='TEXT'):
    rows = [f'{name} = {{']
    for k, v in text_dict(fig).items():
        rows.append(f'    {k!r}: {_lit(v)},')
    rows.append('}')
    return '\n'.join(rows)


def _one(s):
    """Literal of a string without newlines: raw when it has backslashes (LaTeX), so it reads as it is typed."""
    if '\\' in s and not s.endswith('\\'):
        q = '"' if '"' not in s else ("'" if "'" not in s else None)
        if q:
            return 'r' + q + s + q
    return repr(s)


def _lit(s):
    """A string literal that keeps backslashes readable (raw) and writes each line break as a separate '\\n' piece."""
    parts = s.split('\n')
    if len(parts) == 1:
        return _one(s)
    return '(' + " '\\n' ".join(_one(p) for p in parts) + ')'


# ---------------------------------------------------------------------------------------------
# finishing
# ---------------------------------------------------------------------------------------------
def _decimals(s):
    """The decimal numbers written in a string (0.123, 6.0): what a fitted value looks like in a title or a text box."""
    return set(re.findall(r'\d+\.\d+', s))


def _handles(ax, leg):
    """Handles to rebuild a legend from: the plotted artists themselves when the legend lists the axes' labeled
    artists in order (so an errorbar keeps its marker and bars), else the legend's own proxy handles (the
    attribute was renamed legendHandles -> legend_handles in matplotlib 3.7)."""
    hs, ls = ax.get_legend_handles_labels()
    if ls == [t.get_text() for t in leg.get_texts()]:
        return list(hs)
    return list(getattr(leg, 'legend_handles', None) or leg.legendHandles)


def finish(fig, name=None, text=None, size=None, fonts=None, limits=None, legends=None, style=None, save=None, show=True):
    """Apply the cell's edits and the global settings to a drawn figure, save it and show it.

    name     file stem under STYLE['out_dir'] (one file per STYLE['formats'])
    text     {key: string | None}: the COMPLETE list of the figure's text.  A string is drawn as written; None keeps the
             library's wording; a key that is NOT in the dict (a deleted line), or set to '', is removed from the figure.
             An empty dict or None leaves all the text as drawn.  ms.print_text(fig) prints the dict of any figure
    size     (width, height) in inches
    fonts    font sizes in points for this figure: dict(suptitle=, title=, label=, tick=, legend=, text=), or
             {key: size} for one piece of text (same keys as `text`)
    limits   {'ax0': dict(xlim=(a, b), ylim=(a, b), xscale='log', xticks=[...], yticks=[...])}
    legends  {'ax0': dict(loc='upper right', ncol=2, frameon=False, ...)}; {'ax0': False} removes that legend
    style    STYLE keys overridden for this figure only
    save     False = do not save this one; None = save when STYLE['out_dir'] is set and name is given
    """
    if fig is None:
        print('nothing to finish (the figure was skipped: see the message above)')
        return None
    S = dict(STYLE, **(style or {}))
    text = dict(text or {})
    fonts = {k: v for k, v in (fonts or {}).items() if v is not None}     # None = the global setting
    kinds = ('suptitle', 'title', 'label', 'tick', 'legend', 'text')
    if size is not None:
        fig.set_size_inches(*size)

    # ---- legends first: a rebuilt legend has new text artists ----
    for key, opt in (legends or {}).items():
        ax = fig.axes[int(key[2:])]
        leg = ax.get_legend()
        if leg is None:
            continue
        if opt is False:
            leg.remove()
            continue
        handles = _handles(ax, leg)
        labels = [t.get_text() for t in leg.get_texts()]
        kw = dict(fontsize=leg.get_texts()[0].get_fontsize() if leg.get_texts() else None, framealpha=leg.get_frame().get_alpha())
        kw.update(opt)
        leg.remove()
        ax.legend(handles, labels, **kw)

    src_handles = {i: _handles(ax, ax.get_legend()) for i, ax in enumerate(fig.axes) if ax.get_legend() is not None}   # before the labels are edited
    leg_fs0 = {(i, j): t.get_fontsize() for i, ax in enumerate(fig.axes) if ax.get_legend() is not None
               for j, t in enumerate(ax.get_legend().get_texts())}        # legend font sizes as the library drew them
    items = text_items(fig)
    known = {k for k, _, _ in items}
    unknown = [k for k in list(text) + [k for k in fonts if k not in kinds] if k not in known]
    if unknown:
        print(f'note: no such text in this figure: {unknown}  (ms.print_text(fig) lists the keys)')
    strict = bool(text)                    # a TEXT dict lists everything: what it leaves out is removed
    gone, stale = [], []
    for key, art, kind in items:
        lib = art.get_text()
        if strict and key not in text:
            text[key] = ''                     # (the legend rebuild below reads this)
            gone.append(key)
        if text.get(key) is not None:
            a, b = _decimals(text[key]), _decimals(lib)
            if (a - b) and (b - a):            # the cell's wording carries numbers the figure no longer computes
                stale.append((key, lib))
            art.set_text(text[key])
        if kind == 'suptitle' and not S['suptitle']:
            art.set_text('')
        if kind == 'title' and not S['panel_titles']:
            art.set_text('')
        fs = fonts.get(key, fonts.get(kind, S.get(f'size_{kind}')))
        art.set_fontsize(fs if fs is not None else art.get_fontsize() * S['font_scale'])
        if S['font_family']:
            art.set_fontfamily(S['font_family'])

    # ---- a legend entry set to '' is dropped: the legend is rebuilt without it, in the same place ----
    for i, ax in enumerate(fig.axes):
        leg = ax.get_legend()
        if leg is None or not any(text.get(f'ax{i}.legend.{j}') == '' for j in range(len(leg.get_texts()))):
            continue
        keep = [(h, t) for h, t in zip(src_handles[i], leg.get_texts()) if t.get_text() != '']
        leg.remove()
        if not keep:
            continue
        kw = dict(loc=leg._loc, ncol=getattr(leg, '_ncols', getattr(leg, '_ncol', 1)), fontsize=keep[0][1].get_fontsize(), framealpha=leg.get_frame().get_alpha())
        if leg._bbox_to_anchor is not None:          # a legend placed outside the axes stays there
            kw['bbox_to_anchor'] = leg.get_bbox_to_anchor().transformed(ax.transAxes.inverted())
        if leg.get_title().get_text():
            kw.update(title=leg.get_title().get_text(), title_fontsize=leg.get_title().get_fontsize())
        new = ax.legend([h for h, _ in keep], [t.get_text() for _, t in keep], **kw)
        if S['font_family']:
            for t in new.get_texts():
                t.set_fontfamily(S['font_family'])

    # ---- a legend whose text changed size is placed again where it covers the least data, unless the library anchored
    #      it (bbox_to_anchor) or the cell's LEGENDS placed it ----
    for i, ax in enumerate(fig.axes):
        leg = ax.get_legend()
        if leg is None or f'ax{i}' in (legends or {}) or leg._bbox_to_anchor is not None:
            continue
        if any(abs(t.get_fontsize() - leg_fs0.get((i, j), t.get_fontsize())) > 0.5 for j, t in enumerate(leg.get_texts())):
            leg._loc = 0          # 'best'

    for i, ax in enumerate(fig.axes):
        fs = fonts.get('tick', S['size_tick'])
        for lab in ax.get_xticklabels() + ax.get_yticklabels():
            lab.set_fontsize(fs if fs is not None else lab.get_fontsize() * S['font_scale'])
            if S['font_family']:
                lab.set_fontfamily(S['font_family'])
        for off in (ax.xaxis.get_offset_text(), ax.yaxis.get_offset_text()):
            off.set_fontsize(fs if fs is not None else off.get_fontsize() * S['font_scale'])
        if S['lw_scale'] != 1.0 or S['ms_scale'] != 1.0:
            for ln in ax.get_lines():
                ln.set_linewidth(ln.get_linewidth() * S['lw_scale'])
                ln.set_markersize(ln.get_markersize() * S['ms_scale'])
        if S['spine_lw'] is not None:
            for sp in ax.spines.values():
                sp.set_linewidth(S['spine_lw'])
        if S['tick_direction']:
            ax.tick_params(which='both', direction=S['tick_direction'])
        if S['grid'] is not None:
            ax.grid(S['grid'])
        opt = dict((limits or {}).get(f'ax{i}', {}))
        for k, fn in (('xscale', ax.set_xscale), ('yscale', ax.set_yscale), ('xlim', ax.set_xlim), ('ylim', ax.set_ylim),
                      ('xticks', ax.set_xticks), ('yticks', ax.set_yticks)):
            if k in opt:
                fn(opt.pop(k))
        if opt:
            ax.set(**opt)

    if gone:
        print('not in TEXT, so not drawn: ' + ', '.join(gone))
    for key, lib in stale:
        print(f'check {key!r}: the numbers written in the cell differ from the ones the figure computes now.  Library text: {_lit(lib)}')

    do_save = (S['out_dir'] is not None and name is not None) if save is None else bool(save)
    if do_save and name is not None and S['out_dir'] is not None:
        out = Path(S['out_dir'])
        out.mkdir(parents=True, exist_ok=True)
        for ext in S['formats']:
            fig.savefig(out / f'{name}.{ext}', dpi=S['dpi'], bbox_inches='tight', transparent=S['transparent'])
        print('saved', out / name, '(' + ', '.join(S['formats']) + ')')
    if show:
        try:
            from IPython.display import display
            display(fig)
        except Exception:
            pass
        plt.close(fig)
    return fig


# ---------------------------------------------------------------------------------------------
# figures drawn here (composites the deck libraries do not have)
# ---------------------------------------------------------------------------------------------
def _gel_cell_frame(ax, kind, pad=0.27):
    """Dress a displacement-against-zeta panel as the cell of the stress-profile figure: feed side on the left, the gel
    band gray between zeta = 1 (feed face) and 0 (permeate face), a blue reservoir strip on either side, the regions and
    the two gel faces named, and the solvent's path drawn as arrows -- one across the gel for the permeation drive, one
    into each face for the re-swelling.  Called after the curves are drawn: it adds head room for the names.
    kind: 'permeation' | 'reswelling'."""
    import uniaxial as uni
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.34 * (hi - lo))
    ax.set_xlim(1.0 + pad, -pad)
    ax.set_xticks([1.0, 0.8, 0.6, 0.4, 0.2, 0.0])
    ax.axvspan(0.0, 1.0, **uni.GEL_SHADE)
    ax.axvspan(1.0, 1.0 + pad, **RESERVOIR_SHADE)
    ax.axvspan(-pad, 0.0, **RESERVOIR_SHADE)
    tr = ax.get_xaxis_transform()
    for x, s in ((1.0 + 0.5 * pad, 'feed\nreservoir'), (0.5, 'gel'), (-0.5 * pad, 'permeate\nreservoir')):
        ax.text(x, 0.972, s, transform=tr, ha='center', va='top', fontsize=16, fontweight='bold', linespacing=1.0, zorder=8)
    if kind == 'permeation':
        faces = ((1.0, '--', 'free gel face'), (0.0, '-', 'support plate (gel pinned)'))
    else:
        faces = ((1.0, '--', 'free gel face (load plate withdrawn)'), (0.0, '--', 'free gel face (support plate withdrawn)'))
    for x, ls, s in faces:
        ax.axvline(x, color='0.15', ls=ls, lw=1.6, zorder=4)
        out = 1 if x > 0.5 else -1                                       # the name goes on the reservoir side (axis inverted: feed left)
        ax.annotate(s, (x, 0.36), xycoords=tr, xytext=(-7 * out, 0), textcoords='offset points', rotation=90,
                    ha='right' if out > 0 else 'left', va='center', fontsize=13, color='0.15', zorder=8)
    col = SPECIES_COLORS['s']
    arrow = dict(arrowstyle='-|>', color=col, lw=2.6, mutation_scale=24, shrinkA=0, shrinkB=0)
    y = 0.80
    if kind == 'permeation':
        ax.annotate('', (-0.62 * pad, y), (1.0 + 0.62 * pad, y), xycoords=tr, textcoords=tr, arrowprops=arrow, zorder=7)
        word = 'solvent flow'
    else:
        ax.annotate('', (0.80, y), (1.0 + 0.62 * pad, y), xycoords=tr, textcoords=tr, arrowprops=arrow, zorder=7)
        ax.annotate('', (0.20, y), (-0.62 * pad, y), xycoords=tr, textcoords=tr, arrowprops=arrow, zorder=7)
        word = 'solvent enters at both faces'
    ax.text(0.5, y, word, transform=tr, ha='center', va='center', fontsize=14, color=col, zorder=8,
            bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='none', alpha=0.9) if kind == 'permeation' else None)


def fig_displacement_evolution(comp=None, perm=None, lvl=None, perm_fit='drive', panels=('compression', 'permeation'),
                               perm_snaps=16, figsize=None):
    """Displacement evolution and its poroelastic fit, one panel per experiment, each drawn as the cell of the
    stress-profile figure (feed reservoir | gel | permeate reservoir, feed on the left; _gel_cell_frame):
      'compression'  the free re-swelling after the uniaxial compression hold (the level's unload): u_z/L since the
                     plates stopped against the material coordinate, dots = profiles, lines = the cos(k pi zeta) fit -> D_c;
      'permeation'   the permeation run: u_z/L_0 since the pressure ramp, dots = profiles, lines = the consolidation fit
                     (support face pinned, feed face free) -> D_c; dotted = the fitted steady state.  perm_fit 'unload'
                     draws the permeation run's own re-swelling instead (runs with a Phase 2c unload).  perm_snaps of the
                     fitted snapshots are drawn, at equal steps of the fitted profile's change (uni._perm_fig_snaps; 0 = all).
                     When the measured drag on the network (support force) overshoots its steady value the title says so.
    comp / perm: decks from cmp.load_deck.  panels picks which are drawn; a panel whose deck is missing, or whose
    network was frozen (no displacement to fit), is left out."""
    import numpy as np
    from matplotlib.colors import Normalize
    from matplotlib.lines import Line2D
    import uniaxial as uni

    Pf = F = None
    if comp is not None and 'compression' in panels:
        cfg, levels = comp['cfg'], comp['levels']
        pick = [L for L in levels if str(L['lvl']) == str(lvl)] if lvl is not None else [L for L in levels if (L.get('unload') or {}).get('prof')]
        L = (pick or levels)[0]
        Pf = (L.get('unload') or {}).get('prof')
    if perm is not None and 'permeation' in panels:
        P = perm['P']
        F = (P.get('unload') or {}).get('Dc') if perm_fit == 'unload' else P.get('Dc')
        if F is None:
            print(f"permeation panel left out: the run has no displacement fit ({'no unload' if perm_fit == 'unload' else 'frozen network or no profiles'})")
    if Pf is None and F is None:
        print('displacement-evolution figure skipped (no re-swelling profiles and no permeation fit)')
        return None
    n = int(Pf is not None) + int(F is not None)
    fig, axes = plt.subplots(1, n, figsize=figsize or (11.0 * n + 1.0, 7.4), squeeze=False, constrained_layout=True)
    axes = list(axes[0])
    tr_of = lambda ax: ax.get_xaxis_transform()
    proxies = [Line2D([0], [0], ls='', marker='o', color='0.35', ms=5, alpha=0.6, label='MD profiles'),
               Line2D([0], [0], color='0.35', lw=1.8, label='poroelastic fit')]
    k = 0
    if Pf is not None:
        ax = axes[k]
        norm, cmap = uni._reswelling_profiles_panel(cfg, ax, Pf, letter='', primary=False)
        ax.set_title(('(a) ' if n > 1 else '') + rf"re-swelling after uniaxial compression:  $D_c={uni.sig(Pf['Dc'])}\ \sigma^2/\tau$, "
                     rf"$R^2={uni.sig(Pf['R2'])}$  (first {Pf['n_tau1_fit']:.1f} $\tau_1$)", fontsize=15)
        ax.set(xlabel=r'material coordinate across the gel,  $\zeta$', ylabel=r'$u_z/L$' + '\n' + r'($+$ = toward the feed side)')
        _gel_cell_frame(ax, 'reswelling')
        ax.legend(handles=proxies, loc='lower left', bbox_to_anchor=(0.97, 0.03), bbox_transform=tr_of(ax), fontsize=13,
                  framealpha=0.95, borderaxespad=0.0)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.02).set_label('time step')
        k += 1
    if F is not None:
        ax = axes[k]
        unl = perm_fit == 'unload'
        zff = np.linspace(0.0, 1.0, 400)
        norm = Normalize(vmin=F['ts'][F['early'][0]], vmax=F['ts'][F['early'][-1]])
        cmap = plt.cm.viridis
        for i in uni._perm_fig_snaps(F, perm_snaps):
            c = cmap(norm(F['ts'][i]))
            ax.plot(F['zl'][i], F['yl'][i], 'o', color=c, ms=2.5, alpha=0.4)
            ax.plot(zff, F['u_model'](zff, F['t_lj'][i]), '-', color=c, lw=1.6)
        ax.plot(zff, F['u_inf'](zff), 'k:', lw=2.2)
        contact = F.get('rigid') == 'contact'
        ax.set(xlabel=r'material coordinate across the gel,  $\zeta$',
               ylabel=(r'$(u_z-u_0)/L_0$' if contact else r'$u_z/L_0$') + '\n' + r'($-$ = toward the permeate side)')
        # the drag on the network the fit was driven with, over its steady value: > 1 = the gel was over-compressed on the way
        fz = F.get('forcing') or {}
        peak = float(np.max(np.cumsum(fz['wj']))) if fz.get('forcing') == 'support' and len(fz.get('wj', [])) else np.nan
        note = ''
        if not unl and np.isfinite(peak) and peak > 1.15:
            note = ('\n' + rf"gel over-compressed in the transient (drag on the network peaks at {peak:.1f}$\times$ its steady value); "
                    + '\n' + r"the fit is driven by the measured drag, so $D_c$ is not affected")
        ax.set_title(('(b) ' if n > 1 else '') + rf"permeation, {'re-swelling' if unl else 'drive'}:  $D_c={uni.sig(F['Dc'])}\ \sigma^2/\tau$"
                     + (rf" [{uni.sig(F['Dc_lo'])}, {uni.sig(F['Dc_hi'])}]" if F.get('Dc_var') else '')
                     + rf", $R^2={uni.sig(F['R2'])}$" + note, fontsize=15)
        ax.grid(alpha=0.3)
        _gel_cell_frame(ax, 'reswelling' if unl else 'permeation')
        ax.legend(handles=proxies + [Line2D([0], [0], color='k', ls=':', lw=2.2, label=r'steady state of the fit ($t\to\infty$)')],
                  loc='lower right', bbox_to_anchor=(0.03, 0.03), bbox_transform=tr_of(ax), fontsize=13, framealpha=0.95, borderaxespad=0.0)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.02).set_label('time step')
    what = [w for w, on in (('re-swelling after uniaxial compression', Pf is not None), ('permeation', F is not None)) if on]
    fig.suptitle('Displacement evolution and the poroelastic fit: ' + ' and '.join(what), fontsize=13, fontweight='bold')
    return fig



# ---------------------------------------------------------------------------------------------
# partial-stress profiles across the cell (two-piston decks)
# ---------------------------------------------------------------------------------------------
SPECIES_COLORS = dict(s='#0072B2', p='#D55E00', t='#222222')   # solvent / polymer / total: Okabe-Ito blue and vermilion + black,
                                                               # distinct under every color-vision deficiency and in gray
RESERVOIR_SHADE = dict(color='#56B4E9', alpha=0.10, lw=0, zorder=0)


def _fade(base, f):
    """Color `base` mixed toward white: f = 0 white, 1 the color itself."""
    from matplotlib.colors import to_rgb
    r, g, b = to_rgb(base)
    return (1 - f * (1 - r), 1 - f * (1 - g), 1 - f * (1 - b))


def fig_stress_profiles(deck, lvl=None, phases=('hold',), comp='zz', n_curves=None, figsize=None):
    """Solvent, polymer and total stress profiles across the cell and their evolution, with the regions named:
    feed reservoir | gel | permeate reservoir (each reservoir shaded from its piston to the gel face), and the feed
    piston, load plate, support plate and permeate piston drawn at their positions at the end of the phase.

    deck      a two-piston deck from cmp.load_deck (compression: one panel per entry of `phases`)
    phases    any of 'hold' (reference -> compressed, plates fixed) and 'unload' (compressed -> re-swollen)
    comp      'zz' | 'xx' | 'yy'
    n_curves  profiles drawn per species over the phase, evenly spaced in time (None = the deck Config's n_curves);
              early ones pale and thin, the last one bold.  Dashed = the eps = 0 reference.
    x is 1 - z/L_z as in the deck's own figures, feed side on the left; limits are just outside the two pistons."""
    import numpy as np
    from matplotlib.lines import Line2D
    import uniaxial as uni

    cfg, R = deck['cfg'], deck['R']
    L = deck['P'] if deck.get('kind') == 'permeation' else None
    if L is None:
        levels = deck['levels']
        L = ([x for x in levels if str(x['lvl']) == str(lvl)] or levels)[0]
    if comp not in L['stress'] or comp not in R['stress']:
        print(f'stress-profile figure skipped (no sigma_{comp} profiles loaded)')
        return None
    panels = []
    for ph in phases:
        D = L.get('U') if ph == 'unload' else L
        if D is None:
            print(f"panel '{ph}' left out: this level has no unload")
            continue
        panels.append((ph, D))
    if not panels:
        return None
    if n_curves is not None:
        cfg = type('C', (), dict(n_curves=int(n_curves)))()        # post_halt reads only n_curves
    n = len(panels)
    fig, axes = plt.subplots(n, 1, figsize=figsize or (13.0, 6.6 * n + 0.6), squeeze=False, constrained_layout=True)
    zx = uni.zn(R, R['z'])
    names = (('s', 'solvent', 's,'), ('p', 'polymer', 'p,'), ('t', 'total', ''))
    for k, (ph, D) in enumerate(panels):
        ax = axes[k, 0]
        S, Rs = D['stress'][comp], R['stress'][comp]
        t_end = float(np.asarray(D['ts'])[-1])
        # ---- the four boundaries at the end of the phase, in plot coordinates ----
        wz = D.get('wetz') or {}
        z_feed = wz['feed_at'](t_end) if callable(wz.get('feed_at')) else R.get('z_feed', np.nan)
        z_perm = wz['perm_at'](t_end) if callable(wz.get('perm_at')) else R.get('z_perm', np.nan)
        xb = {nm: float(uni.zn(R, z)) for nm, z in (('feed', z_feed), ('load', D.get('z_pist', R['z_piston'])),
                                                     ('supp', D.get('z_supp', R['z_support'])), ('perm', z_perm))}
        x_gel = sorted(float(uni.zn(R, z)) for z in (D['z_mem_lo'], D['z_mem_hi']))
        left_is_feed = xb['feed'] < xb['perm']
        ax.axvspan(*x_gel, **uni.GEL_SHADE)
        g_feed, g_perm = (x_gel[0], x_gel[1]) if left_is_feed else (x_gel[1], x_gel[0])     # the gel face on each side
        ax.axvspan(*sorted((xb['feed'], g_feed)), **RESERVOIR_SHADE)                        # solvent only: piston to gel face
        ax.axvspan(*sorted((g_perm, xb['perm'])), **RESERVOIR_SHADE)                        # (the plates stand in it once retracted)
        for nm, ls in (('feed', ':'), ('perm', ':'), ('load', '-.'), ('supp', '-')):
            if np.isfinite(xb[nm]):
                ax.axvline(xb[nm], color='0.15', ls=ls, lw=1.6, zorder=4)
        # ---- curves ----
        top = 0.0
        for key, _, _ in names:
            base = SPECIES_COLORS[key]
            ax.plot(zx, Rs[key + '_m'], '--', color=base, lw=1.8, zorder=3)
            ts, ev = uni.post_halt(cfg, D, D['ts'], S[key])
            m = len(ts)
            for i in range(m):
                last = i == m - 1
                ax.plot(zx, ev[i], '-', color=base if last else _fade(base, 0.25 + 0.45 * i / max(m - 1, 1)),
                        lw=3.0 if last else 1.2, zorder=6 if last else 5)
            inside = (zx > min(x_gel)) & (zx < max(x_gel))
            top = max(top, float(np.nanmax(ev[-1][inside])), float(np.nanmax(np.asarray(Rs[key + '_m'])[inside])))
        ax.axhline(0, color='k', lw=0.8, alpha=0.5, zorder=1)
        pad = 0.02
        lo, hi = min(xb['feed'], xb['perm']) - pad, max(xb['feed'], xb['perm']) + pad
        ax.set_xlim(lo, hi)
        ax.set_ylim(-0.04 * top, 1.30 * top)
        # ---- region and boundary names (text order: feed reservoir, gel, permeate reservoir, then the four boundaries) ----
        tr = ax.get_xaxis_transform()
        for x, s in ((0.5 * (xb['feed'] + g_feed), 'feed\nreservoir'), (0.5 * sum(x_gel), 'gel'),
                     (0.5 * (g_perm + xb['perm']), 'permeate\nreservoir')):
            ax.text(x, 0.965, s, transform=tr, ha='center', va='top', fontsize=19, fontweight='bold', linespacing=1.0, zorder=8)
        for nm, s in (('feed', 'feed piston'), ('load', 'load plate'), ('supp', 'support plate'), ('perm', 'permeate piston')):
            right = (xb[nm] > 0.5 * (lo + hi)) if nm in ('feed', 'perm') else (nm == 'supp') == left_is_feed      # plate names on the reservoir side
            ax.annotate(s, (xb[nm], 0.30), xycoords=tr, xytext=(7 if right else -7, 0), textcoords='offset points', rotation=90,
                        ha='left' if right else 'right', va='center', fontsize=15, color='0.15', zorder=8)
        ax.set_xlabel(r'position across the cell,  $1-z/L_z$' if uni._flipped(R) else r'position across the cell,  $z/L_z$')
        ax.set_ylabel(rf'stress  $\sigma_{{{comp}}}$  (LJ)')
        ax.grid(alpha=0.3)
        letter = f'({chr(97 + k)}) ' if n > 1 else ''
        ax.set_title(letter + (rf"free re-swelling from $\varepsilon={L['eps']:.2f}$" if ph == 'unload' else
                               rf"hold at $\varepsilon={L['eps']:.2f}$" if np.isfinite(L.get('eps', np.nan)) else 'permeation drive'), fontsize=20)
        word = 're-swelling' if ph == 'unload' else 'hold'
        handles = [Line2D([0], [0], color=SPECIES_COLORS[key], lw=3, label=rf'{nm}  $\sigma_{{{sub}{comp}}}$') for key, nm, sub in names]
        handles += [Line2D([0], [0], color='0.35', ls='--', lw=1.8, label=r'reference ($\varepsilon=0$)'),
                    Line2D([0], [0], color='0.6', lw=1.2, label=f'earlier in the {word} (pale)'),
                    Line2D([0], [0], color='0.35', lw=3, label=f'end of the {word} (bold)')]
        ax.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5 * sum(x_gel), 0.035), bbox_transform=tr,
                  ncol=2, fontsize=14, framealpha=0.95, borderaxespad=0.0)       # centered on the gel band, not on the axes
    fig.suptitle(f'Partial and total $\\sigma_{{{comp}}}$ profiles across the cell  |  {deck["cfg"].sim_name}', fontsize=13, fontweight='bold')
    return fig



# ---------------------------------------------------------------------------------------------
# thermodynamic pressure across the permeating membrane, with the drop the moduli of the other decks predict
# ---------------------------------------------------------------------------------------------
GUIDE_COLORS = dict(shear='#CC79A7', iso='#E69F00', total='#009E73')     # Okabe-Ito reddish purple / orange / bluish green


def moduli(decks, g_record=None, g_key='net', verbose=True):
    """G, M and K of the gel, each from its own run with a 95 % interval, and the two predictions they give for the
    fall of the thermodynamic pressure across a membrane under uniaxial strain, dP_th / dP_ext:
        shear route      (4/3) G / M      G: the shear record (shear.save_G_record; g_record, else the newest,
                                          simple_shear/G_record_latest.json), network sigma'_xz / gamma, lowest strain
        isotropic route  1 - K / M        K: iso.K_small_fit of decks['iso_sweep'] (the K line of its stress-strain figure)
    with M = uni.M_small_fit of decks['sweep'] (the M line of its stress-strain figure) in both.  The two are the same
    number when M = K + 4G/3.  G, M and K come from three separate runs, so relative half-widths add in quadrature:
        half[(4/3)G/M] = (4/3)(G/M) sqrt((h_G/G)^2 + (h_M/M)^2),      half[1 - K/M] = (K/M) sqrt((h_K/K)^2 + (h_M/M)^2).
    Neither uses the permeation run.  Both share M, so they are not independent of each other: an error in M moves
    them in opposite directions.  1 - K/M is the difference of two near-equal numbers and is the less precise.
    Returns dict(G, M, K = dict(v, lo, hi, half, src), shear, iso = dict(r, half, lo, hi), closure) -- entries missing
    when a deck or the record is."""
    import json
    import numpy as np
    from pathlib import Path
    import uniaxial as uni
    import isotropic as iso
    out = {}
    sw, io_ = decks.get('sweep'), decks.get('iso_sweep')
    import compare
    compare.check_frames(sw, io_)                       # M and K must be formed with strains of the same frame (2026-12-21)
    if sw is not None:
        F = uni.M_small_fit(sw['cfg'], sw['levels'])
        out['M'] = dict(v=F['M'], lo=F['lo'], hi=F['hi'], half=F['half'], fit=F, dataname=sw['cfg'].DATANAME,
                        src=f"{sw['cfg'].RUN_ID}, first {F['n']} levels, strain {F['e_lo']:.3f}-{F['e_hi']:.3f}")
    if io_ is not None:
        F = iso.K_small_fit(io_['cfg'], io_['R'], io_['levels'])
        out['K'] = dict(v=F['K'], lo=F['lo'], hi=F['hi'], half=F['half'], fit=F, dataname=io_['cfg'].DATANAME,
                        src=f"{io_['cfg'].RUN_ID}, {F['n']} points, {iso.VOL_TXT[uni.strain_frame(io_['cfg'])]} {F['e_lo']:.3f}-{F['e_hi']:.3f}")
    base = next((d['cfg'].base_dir for d in decks.values() if hasattr(d.get('cfg'), 'base_dir')), None)
    p = Path(g_record) if g_record else (Path(base) / 'raw_data' / 'simple_shear' / 'G_record_latest.json' if base else None)
    if p is not None and p.exists():
        rec = json.loads(p.read_text())
        rows = sorted((r for r in rec.get('levels', []) if r.get('G_' + g_key) is not None), key=lambda r: r['gamma'])
        if rows:
            r = rows[0]
            G = float(r['G_' + g_key])
            lo, hi = float(r[f'G_{g_key}_lo']), float(r[f'G_{g_key}_hi'])
            out['G'] = dict(v=G, lo=lo, hi=hi, half=max(G - lo, hi - G), dataname=rec.get('dataname'), path=str(p),
                            src=f"{rec.get('run_id', '?')}, gamma {r['gamma']:.3f}")
    M = out.get('M')
    if M and 'G' in out:
        G = out['G']
        r = 4.0 * G['v'] / (3.0 * M['v'])
        h = r * float(np.hypot(G['half'] / G['v'], M['half'] / M['v']))
        out['shear'] = dict(r=r, half=h, lo=r - h, hi=r + h)
    if M and 'K' in out:
        K = out['K']
        r = 1.0 - K['v'] / M['v']
        h = (K['v'] / M['v']) * float(np.hypot(K['half'] / K['v'], M['half'] / M['v']))
        out['iso'] = dict(r=r, half=h, lo=r - h, hi=r + h)
    if M and 'G' in out and 'K' in out:
        res = M['v'] - out['K']['v'] - 4.0 * out['G']['v'] / 3.0
        h = float(np.sqrt(M['half'] ** 2 + out['K']['half'] ** 2 + (16.0 / 9.0) * out['G']['half'] ** 2))
        out['closure'] = dict(res=res, half=h, ok=bool(abs(res) <= h))
    if verbose:
        for k, name in (('G', 'G (shear deck)'), ('M', 'M (uniaxial sweep)'), ('K', 'K (isotropic sweep)')):
            if k in out:
                q = out[k]
                f = q.get('fit')
                print(f"{name:20s} = {q['v']:.4f} [{q['lo']:.4f}, {q['hi']:.4f}]   {q['src']}"
                      + (f";  measurement half-width {f['half_meas']:.4f} x {f['scale']:.1f} (points not collinear within their intervals)"
                         if f and f['scale'] > 1 else ''))
            else:
                print(f'{name:20s}   not available')
        for k, name in (('shear', '(4/3) G/M'), ('iso', '1 - K/M')):
            if k in out:
                print(f"dP_th/dP_ext = {name:10s} = {out[k]['r']:.3f} ± {out[k]['half']:.3f}")
        if 'closure' in out:
            c = out['closure']
            print(f"closure  M - K - 4G/3 = {c['res']:+.4f} ± {c['half']:.4f}   ({'consistent' if c['ok'] else 'DIFFERENT'})")
        names = {out[k]['dataname'] for k in ('G', 'M', 'K') if k in out and out[k].get('dataname')}
        if len(names) > 1:
            print('NOTE: the three moduli are not all from one data file:')
            for k in ('G', 'M', 'K'):
                if k in out:
                    print(f"  {k}: {out[k]['dataname']}")
    return out


def fig_thermo_pressure(deck, moduli=None, partials='zz', n_curves=None, figsize=None):
    """Thermodynamic pressure P_th = -tr(sigma)/3 and total normal stress sigma^t_zz across the permeation cell, drawn
    as the cell of fig_stress_profiles (feed side on the left).  Every curve has the back pressure removed and is
    divided by the applied pressure drop (uni.partial_norm), so the feed reservoir reads 1 and the permeate 0.

    P_th and sigma^t_zz   steady means over the run's plateau snapshots with their 95 % bands
    partials              the solvent and polymer partials of `partials` ('zz' | 'tr'), translucent: the evolution
                          over the drive (n_curves profiles, None = the deck Config's), the last one a little stronger
    moduli                ms.moduli(DECKS): one straight guide per route from 1 at the feed face down to
                          1 - dP_th/dP_ext at the support, with the band of its 95 % interval"""
    import numpy as np
    from matplotlib.lines import Line2D
    import uniaxial as uni

    cfg, R, L = deck['cfg'], deck['R'], deck['P']
    Nt, Nz = uni.partial_norm(cfg, R, L, 'tr'), uni.partial_norm(cfg, R, L, 'zz')
    if Nt is None or Nz is None:
        print('thermodynamic-pressure figure skipped (sigma_xx / sigma_yy profiles or the applied pressure drop missing)')
        return None
    Np = Nz if partials == 'zz' else Nt
    ecfg = cfg if n_curves is None else type('C', (), dict(n_curves=int(n_curves)))()        # post_halt reads only n_curves
    fig, ax = plt.subplots(figsize=figsize or (13.0, 7.2), constrained_layout=True)
    zx = uni.zn(R, R['z'])
    t_end = float(np.asarray(L['ts'])[-1])
    wz = L.get('wetz') or {}
    z_feed = wz['feed_at'](t_end) if callable(wz.get('feed_at')) else R.get('z_feed', np.nan)
    z_perm = wz['perm_at'](t_end) if callable(wz.get('perm_at')) else R.get('z_perm', np.nan)
    xb = {nm: float(uni.zn(R, z)) for nm, z in (('feed', z_feed), ('supp', R['z_support']), ('perm', z_perm))}
    x_gel = sorted(float(uni.zn(R, z)) for z in (L['z_mem_lo'], L['z_mem_hi']))
    left_is_feed = xb['feed'] < xb['perm']
    g_feed, g_perm = (x_gel[0], x_gel[1]) if left_is_feed else (x_gel[1], x_gel[0])
    ax.axvspan(*x_gel, **uni.GEL_SHADE)
    ax.axvspan(*sorted((xb['feed'], g_feed)), **RESERVOIR_SHADE)
    ax.axvspan(*sorted((g_perm, xb['perm'])), **RESERVOIR_SHADE)
    for nm, ls in (('feed', ':'), ('perm', ':'), ('supp', '-')):
        ax.axvline(xb[nm], color='0.15', ls=ls, lw=1.6, zorder=4)
    for y in (0.0, 1.0):
        ax.axhline(y, color='k', lw=0.8, alpha=0.5, zorder=1)
    # ---- partials: translucent evolution ----
    for key in ('s', 'p'):
        ts, ev = uni.post_halt(ecfg, L, L['ts'], Np[key])
        m = len(ts)
        for i in range(m):
            last = i == m - 1
            ax.plot(zx, ev[i], '-', color=SPECIES_COLORS[key], lw=2.2 if last else 1.1, alpha=0.50 if last else 0.12 + 0.18 * i / max(m - 1, 1),
                    zorder=3)
    # ---- the two totals: steady mean and band ----
    for N, col, lw, zo in ((Nz, GUIDE_COLORS['total'], 2.6, 6), (Nt, SPECIES_COLORS['t'], 3.2, 7)):
        mu, lo, hi = uni.mean_ci(N['t'][L['plat']], cfg.ci_level)
        ax.fill_between(zx, lo, hi, color=col, alpha=0.22, lw=0, zorder=zo - 1)
        ax.plot(zx, mu, '-', color=col, lw=lw, zorder=zo)
    # ---- guides: 1 at the feed face -> 1 - dP_th/dP_ext at the support, with the band of the interval ----
    guides = []
    for key, ls, lab in (('shear', '-.', r'$\frac{4}{3}\frac{G}{M}$'), ('iso', '--', r'$1-\frac{K}{M}$')):
        q = (moduli or {}).get(key)
        if q is None:
            continue
        col = GUIDE_COLORS[key]
        xs = [g_feed, g_perm]
        ax.fill_between(xs, [1.0, 1.0 - q['hi']], [1.0, 1.0 - q['lo']], color=col, alpha=0.20, lw=0, zorder=4)
        ax.plot(xs, [1.0, 1.0 - q['r']], ls, color=col, lw=2.6, zorder=9 if key == 'shear' else 8)
        guides.append(Line2D([0], [0], color=col, ls=ls, lw=2.6,
                             label=lab[:-1] + rf"={q['r']:.2f}\pm{q['half']:.2f}$  ({'shear' if key == 'shear' else 'isotropic'})"))
    pad = 0.02
    lo, hi = min(xb['feed'], xb['perm']) - pad, max(xb['feed'], xb['perm']) + pad
    ax.set_xlim(lo, hi)
    ax.set_ylim(-0.62, 1.42)
    ax.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
    tr = ax.get_xaxis_transform()
    for x, s in ((0.5 * (xb['feed'] + g_feed), 'feed\nreservoir'), (0.5 * sum(x_gel), 'gel'), (0.5 * (g_perm + xb['perm']), 'permeate\nreservoir')):
        ax.text(x, 0.965, s, transform=tr, ha='center', va='top', fontsize=19, fontweight='bold', linespacing=1.0, zorder=9)
    for nm, s in (('feed', 'feed piston'), ('supp', 'support plate'), ('perm', 'permeate piston')):
        right = (xb[nm] > 0.5 * (lo + hi)) if nm != 'supp' else left_is_feed
        ax.annotate(s, (xb[nm], 0.52), xycoords=tr, xytext=(7 if right else -7, 0), textcoords='offset points', rotation=90,
                    ha='left' if right else 'right', va='center', fontsize=15, color='0.15', zorder=9)
    ax.set_xlabel(r'position across the cell,  $1-z/L_z$' if uni._flipped(R) else r'position across the cell,  $z/L_z$')
    ax.set_ylabel(r'$(P-P_{\rm perm})/\Delta P_{\rm ext}$')
    ax.grid(alpha=0.3)
    ax.set_title(rf"permeation drive, $\Delta P_{{\rm ext}}={uni.sig(Nt['dP'])}$", fontsize=20)
    sub = 'zz' if partials == 'zz' else 'th'
    handles = [Line2D([0], [0], color=SPECIES_COLORS['t'], lw=3.2, label=r'thermodynamic pressure  $P_{th}$'),
               Line2D([0], [0], color=GUIDE_COLORS['total'], lw=2.6, label=r'total stress  $\sigma^t_{zz}$'),
               Line2D([0], [0], color=SPECIES_COLORS['s'], lw=2.2, alpha=0.5, label=(r'solvent  $\sigma_{s,zz}$' if sub == 'zz' else r'solvent  $P_{th,s}$')),
               Line2D([0], [0], color=SPECIES_COLORS['p'], lw=2.2, alpha=0.5, label=(r'polymer  $\sigma_{p,zz}$' if sub == 'zz' else r'polymer  $P_{th,p}$'))]
    ax.legend(handles=handles + guides, loc='lower center', bbox_to_anchor=(0.5 * sum(x_gel), 0.035), bbox_transform=tr,
              ncol=2, fontsize=14, framealpha=0.95, borderaxespad=0.0)
    fig.suptitle(f'Thermodynamic pressure and total stress across the permeation cell  |  {cfg.sim_name}', fontsize=13, fontweight='bold')
    return fig



# ---------------------------------------------------------------------------------------------
# gel volume over an equilibration run (slab_with_support deck): the postprocessing script's Rg and BB curves
# ---------------------------------------------------------------------------------------------
EQ_LOCAL = '../../flow_data_local/raw_data/chain_length'      # where the equilibration runs are synced (scripts/ relative)
VOLUME_COLORS = dict(rg='#0072B2', bb='#D55E00')              # Okabe-Ito blue / vermilion


def load_gel_volume(run, root=EQ_LOCAL, dt=0.005):
    """The two gel-volume traces of an equilibration run that scripts/postprocess.sh draws (lib/plot_lammps_log.py,
    convergence figure): gel_volume_rg (step, Rg^3 of the polymer) and gel_volume_bb (the polymer's bounding-box
    volume; no step column, same cadence), each written every 10 k steps.

    run   glob of the run directory's name under `root` (the newest match that holds a gel_volume_rg file wins);
          continuation_* folders are appended.
    Also reads the Rg-plateau bookkeeping from log.lammps when it is there (the deck's RG_HALT lines).
    -> dict(dir, step, t (tau), rg3, bb (None when the file is missing or of another length), rg_n = Rg^3/first,
            bb_n = BB/first, blocks (step, block-mean Rg) | None, detected | None, converged | None (steps)), or None."""
    import re
    import numpy as np
    root = Path(root).expanduser()

    def parts(d):
        return [d] + sorted(d.glob('continuation_*'))

    def find(d, stem):
        return [f for p in parts(d) for f in sorted(p.glob(f'output_files/volume_data/{stem}_*.dat')) + sorted(p.glob(f'{stem}_*.dat'))]

    def read(files):
        rows = []
        for f in files:
            for line in f.read_text().splitlines():
                if line and not line.startswith('#'):
                    try:
                        rows.append([float(x) for x in line.split()])
                    except ValueError:
                        pass
        return np.array(rows) if rows else np.zeros((0, 1))

    dirs = [d for d in sorted(root.glob(run)) if d.is_dir() and find(d, 'gel_volume_rg')]
    if not dirs:
        print(f"no gel_volume_rg file under {root}/{run}.  Copy the run's output_files/volume_data (and log.lammps) from the cluster, e.g.\n"
              f"  scp -r expanse:Documents/lammps_runs/<folder>/<run directory>/output_files/volume_data "
              f"'{root}/<run directory>/output_files/'")
        return None
    d = sorted(dirs, key=lambda p: p.name.rsplit('_', 2)[-2:])[-1]          # newest by the <date>_<time> stamp
    rg = read(find(d, 'gel_volume_rg'))
    bb = read(find(d, 'gel_volume_bb'))[:, 0]
    out = dict(dir=d, step=rg[:, 0], t=rg[:, 0] * dt, rg3=rg[:, 1], rg_n=rg[:, 1] / rg[0, 1], bb=None, bb_n=None,
               blocks=None, detected=None, converged=None)
    if len(bb) == len(rg):
        out.update(bb=bb, bb_n=bb / bb[0])
    elif len(bb):
        print(f'gel_volume_bb has {len(bb)} rows against {len(rg)} of gel_volume_rg: BB curve left out (it has no step column)')
    blocks = []
    for log in [p / 'log.lammps' for p in parts(d)]:
        if not log.exists():
            continue
        for line in log.read_text(errors='replace').splitlines():
            m = re.match(r'>>> RG_BLOCK step (\d+) Rg_block ([\d.]+)', line)
            if m:
                blocks.append((float(m.group(1)), float(m.group(2))))
            m = re.match(r'>>> RG_PLATEAU_DETECTED at step (\d+)', line)
            if m:
                out['detected'] = int(m.group(1))
            m = re.match(r'>>> RG_PLATEAU_CONVERGED at step (\d+)', line)
            if m:
                out['converged'] = int(m.group(1))
    out['blocks'] = np.array(blocks) if blocks else None
    return out


def fig_gel_volume(GV, layout='single', tail=0.3, plateau=True, figsize=None):
    """Gel volume over the equilibration, normalized by its first sample, as in the postprocessing script's convergence
    figure: the Rg-based volume Rg^3 and the bounding-box (BB) volume of the polymer (GV from load_gel_volume).

    layout   'single': both curves on one panel | 'stacked': one panel each on a shared time axis
    tail     fraction of the run, at its end, behind the quoted means (the postprocessing script quotes the last 30 %)
    plateau  True marks the step at which the deck's Rg-halt detected the plateau, when the log has it
    The two differ by color (VOLUME_COLORS) and by line weight (the BB trace is the thin, noisy one)."""
    import numpy as np
    if GV is None:
        return None
    curves = [('rg', GV['rg_n'], r'$R_g^{\,3}$ volume', 2.6)]
    if GV['bb_n'] is not None:
        curves.append(('bb', GV['bb_n'], 'bounding-box (BB) volume', 1.0))
    t = GV['t'] / 1e3
    n0 = int(round(len(t) * (1.0 - tail)))
    stacked = layout == 'stacked' and len(curves) > 1
    n = len(curves) if stacked else 1
    fig, axes = plt.subplots(n, 1, figsize=figsize or (11.0, 4.3 * n + 0.8 if stacked else 6.8), sharex=True,
                             squeeze=False, constrained_layout=True)
    axes = list(axes[:, 0])
    means = []
    for k, (key, y, lab, lw) in enumerate(curves):
        ax = axes[k if stacked else 0]
        ax.plot(t, y, '-', color=VOLUME_COLORS[key], lw=lw, label=lab)
        means.append((ax, rf'{lab}: {y[n0:].mean():.4f}'))
    for ax in axes:
        if plateau and GV['detected'] is not None:
            ax.axvline(GV['detected'] * (GV['t'][0] / GV['step'][0]) / 1e3, color='0.25', ls=':', lw=1.6, label=r'$R_g$ plateau detected')
        ax.set_ylabel('gel volume / initial')
        ax.grid(alpha=0.3)
    for ax in axes:
        rows = [s for a, s in means if a is ax]
        ax.text(*((0.015, 0.06) if stacked else (0.985, 0.25)), f'mean of the last {100 * tail:.0f} %\n' + '\n'.join(rows), transform=ax.transAxes,
                ha='left' if stacked else 'right', va='bottom' if stacked else 'center', fontsize=15, bbox=dict(boxstyle='round', fc='white', ec='0.7', alpha=0.9))
        ax.legend(loc='upper right', fontsize=16, framealpha=0.9)
    axes[-1].set_xlabel(r'time  ($10^3\,\tau$)')
    fig.suptitle('Gel volume over the equilibration  |  ' + GV['dir'].name, fontsize=13, fontweight='bold')
    return fig
