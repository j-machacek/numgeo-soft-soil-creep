# author: Jan Machacek, jan-machacek@outlook.com
# 22.12.2026, J. Machacek - Draw the comparison with CalculiX and PLAXIS
"""Figures of the web site. Called by evaluate.py --plots.

Lines: numgeo, circles: PLAXIS 2026.1, crosses: CalculiX with the UMAT.
Stresses and strains are positive in compression, times in days.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
                     'font.size': 11, 'axes.titlesize': 11, 'legend.fontsize': 9, 'lines.linewidth': 1.8,
                     'svg.hashsalt': 'numgeo', 'axes.axisbelow': True})
ROOT = OUT = None                 # folders with the data and for the figures, set by draw
BLUE, BROWN, DARK, GREY = '#2c5aa0', '#a05a2c', '#152f4c', '#7d8790'
SHADES = ['#8fb4de', '#2c5aa0', '#152f4c', '#a05a2c']
BOTH = [Line2D([], [], color=DARK, label='numgeo'), Line2D([], [], color=DARK, ls='', marker='o', mfc='white', label='PLAXIS')]


def table(name):
    with open(ROOT/f'{name}.csv') as f:
        r = list(csv.reader(f))
    a = np.array([[float(x) for x in l] for l in r[1:]])
    return {h: a[:, i] for i, h in enumerate(r[0])}


def test(name):
    """Element test: time and, for both programs, stresses and strains (%) positive in compression."""
    d = table(f'elements/{name}')
    out = {'t': d['day']}
    for s in ('numgeo', 'plaxis'):
        g = {k: -d[f'{s}_{k}'] for k in ('sxx', 'syy', 'szz', 'sxy')}
        g.update({k: -100*d[f'{s}_{k}'] for k in ('exx', 'eyy', 'ezz', 'gxy')})
        g['p'] = (g['sxx'] + g['syy'] + g['szz'])/3
        g['q'] = g['syy'] - g['sxx']
        g['ev'] = g['exx'] + g['eyy'] + g['ezz']
        out[s] = g
    return out


def both(ax, x, y, xp, yp, color, n=12, log=False, label=None):
    """Line for numgeo, circles for PLAXIS, evenly distributed along the drawn curve."""
    ax.plot(x, y, color=color, label=label)
    u = np.log10(np.maximum(xp, 1e-12)) if log else np.asarray(xp)
    a, b = np.ptp(u) or 1, np.ptp(yp) or 1
    s = np.r_[0, np.cumsum(np.hypot(np.diff(u)/a, np.diff(yp)/b))]
    i = np.unique([np.abs(s - v).argmin() for v in np.linspace(0, s[-1], n)])
    ax.plot(np.asarray(xp)[i], np.asarray(yp)[i], ls='', marker='o', ms=5.5, mfc='white', mec=color, mew=1.2)


def pair(ax, d, x, y, color, sel=slice(None), **kw):
    f = lambda s, k: d['t'] if k == 't' else d[s][k]
    both(ax, f('numgeo', x)[sel], f('numgeo', y)[sel], f('plaxis', x)[sel], f('plaxis', y)[sel], color, **kw)


def legend(ax, handles=True, **kw):
    h, l = ax.get_legend_handles_labels()
    ax.legend(handles=h + (BOTH if handles else []), **kw)


def frame(ax, title, x, y, **kw):
    ax.set(title=title, xlabel=x, ylabel=y, **kw)
    ax.grid(color='#e2e5e8', lw=0.7)


def save(fig, name):
    fig.savefig(OUT/f'{name}.svg', metadata={'Creator': 'J. Machacek', 'Date': None})
    plt.close(fig)


def oedometer():
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(13.4, 4.2), layout='constrained')
    d = test('clay_steps')
    pair(ax, d, 't', 'eyy', BLUE, n=26)
    for x, y, s, h in ((8, 0.95, '100 → 200 kPa', 'left'), (118, 3.75, 'unloading to 100 kPa', 'left'), (118, 5.05, '100 → 300 kPa', 'left')):
        ax.text(x, y, s, fontsize=9.5, color=DARK, ha=h, va='center')
    frame(ax, '(a) Load steps', 'Time (days)', 'Vertical compression (%)', xlim=(0, 215))
    ax.invert_yaxis()
    ax.legend(handles=BOTH, loc='lower left')
    for c, n in zip(SHADES, (110, 130, 160)):
        d = test(f'clay_ocr_{n}')
        pair(bx, d, 't', 'eyy', c, n=11, log=True, label=f'OCR = {n/100:.1f}')
    frame(bx, '(b) Load from 100 to 120 kPa', 'Time (days)', 'Vertical compression (%)', xscale='log', xlim=(0.03, 1e3))
    bx.invert_yaxis()
    legend(bx, loc='lower left')
    d = test('clay_relax')
    t = d['t'] - 0.01
    k = t > 1e-5
    for c, s, l in ((BLUE, 'syy', r'$\sigma_v$'), (BROWN, 'sxx', r'$\sigma_h$')):
        both(cx, t[k], d['numgeo'][s][k], t[k], d['plaxis'][s][k], c, n=12, log=True, label=l)
    frame(cx, '(c) Relaxation after 4 % compression', 'Time after loading (days)', 'Effective stress (kPa)', xscale='log',
          xlim=(1e-4, 2e3), ylim=(0, 320))
    legend(cx, loc='lower left')
    save(fig, 'oedometer')


def rates():
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(13.4, 4.2), layout='constrained')
    for c, n, l in zip(SHADES, ('slow', 'day', 'fast'), ('0.08 %/day', '8 %/day', '800 %/day')):
        pair(ax, test(f'clay_crs_{n}'), 'syy', 'eyy', c, n=11, label=l)
    frame(ax, '(a) Constant rate of strain', r'Vertical effective stress $\sigma_v$ (kPa)', 'Vertical compression (%)',
          xscale='log', xlim=(95, 800))
    ax.set_xticks([100, 200, 400, 800], ['100', '200', '400', '800'])
    ax.minorticks_off()
    ax.invert_yaxis()
    legend(ax, loc='lower left')
    a, b = test('clay_dss'), test('clay_dss_cu')
    k = b['t'] <= 0.1 + 1e-9
    for d, c, l, s in ((a, BLUE, 'constant vertical stress, 1 day', slice(None)), (b, BROWN, 'constant volume, 0.1 days', k)):
        both(bx, d['numgeo']['gxy'][s]*-1, -d['numgeo']['sxy'][s], -d['plaxis']['gxy'][s], -d['plaxis']['sxy'][s], c, label=l)
    frame(bx, '(b) Simple shear', 'Shear strain (%)', 'Shear stress (kPa)', xlim=(0, 15.5), ylim=(0, 50))
    legend(bx, loc='lower right')
    k = b['t'] >= 0.1 - 1e-9
    t = b['t'][k] - 0.1
    both(cx, t, b['numgeo']['syy'][k], t, b['plaxis']['syy'][k], BLUE, label=r'$\sigma_v$')
    both(cx, t, -b['numgeo']['sxy'][k], t, -b['plaxis']['sxy'][k], BROWN, label=r'$\tau$')
    frame(cx, '(c) Constant shear strain after (b)', 'Time after shearing (days)', 'Stress (kPa)', xlim=(-0.2, 10.2), ylim=(0, 75))
    legend(cx, loc='center right', bbox_to_anchor=(1, 0.56), ncol=2)
    save(fig, 'rates')


def haney():
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(13.4, 4.4), layout='constrained')
    lab = ('0.00094 %/min', '0.15 %/min', '1.10 %/min')
    for c, n, l in zip(SHADES, ('slow', 'mid', 'fast'), lab):
        for kind in ('cu', 'eu'):
            d = test(f'haney_{kind}_{n}')
            both(ax, abs(d['numgeo']['eyy']), d['numgeo']['q'], abs(d['plaxis']['eyy']), d['plaxis']['q'], c,
                 label=l if kind == 'cu' else None, n=13)
            pair(bx, d, 'p', 'q', c, n=13)
    ax.axhline(0, color=GREY, lw=0.8)
    bx.axhline(0, color=GREY, lw=0.8)
    sp = np.sin(np.radians(32))
    p = np.array([0, 700])
    bx.plot(p, 6*sp/(3 - sp)*p, color=BROWN, lw=1.2)
    bx.plot(p, -6*sp/(3 + sp)*p, color=BROWN, lw=1.2)
    bx.text(232, 330, 'Mohr–Coulomb', color=BROWN, fontsize=9.5, rotation=52, ha='center', va='center')
    ax.text(6, 270, 'compression', fontsize=9.5, color=DARK, ha='center')
    ax.text(6, -200, 'extension', fontsize=9.5, color=DARK, ha='center')
    frame(ax, '(a) Stress–strain curves', 'Axial strain, absolute value (%)', 'Deviatoric stress $q$ (kPa)', xlim=(0, 12), ylim=(-480, 720))
    legend(ax, loc='upper center', ncol=2)
    frame(bx, '(b) Effective stress paths', 'Mean effective stress $p$ (kPa)', 'Deviatoric stress $q$ (kPa)', xlim=(0, 620), ylim=(-480, 720))
    d = test('haney_creep_cu')
    k = d['t'] > 0.0099
    t = d['t'][k] - 0.01 + 1e-9
    both(cx, t, d['numgeo']['eyy'][k], t, d['plaxis']['eyy'][k], BLUE, n=12, log=False)
    frame(cx, '(c) Creep at $q$ = 250 kPa', 'Time after loading (days)', 'Axial strain (%)', xlim=(-0.1, 6.2), ylim=(0, 0.85))
    cx.legend(handles=BOTH, loc='lower right')
    save(fig, 'undrained')


def other():
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(13.4, 4.2), layout='constrained')
    for c, n, l in ((BLUE, 'stiff_cd', 'compression'), (DARK, 'stiff_cd_ocr', r'compression, $\sigma_p$ = 300 kPa'),
                    (BROWN, 'stiff_ed', 'extension')):
        d = test(n)
        for a, y in ((ax, 'q'), (bx, 'ev')):
            f = 1 if n != 'stiff_ed' else -1
            s = f if y == 'q' else 1
            both(a, abs(d['numgeo']['eyy']), s*d['numgeo'][y], abs(d['plaxis']['eyy']), s*d['plaxis'][y], c, label=l)
    frame(ax, '(a) Drained triaxial tests', 'Axial strain, absolute value (%)', r'$|q|$ (kPa)', xlim=(0, 10), ylim=(0, 360))
    legend(ax, loc='upper left')
    frame(bx, '(b) Volume change', 'Axial strain, absolute value (%)', 'Volumetric compression (%)', xlim=(0, 10))
    bx.invert_yaxis()
    d = test('stiff_rotate')
    i = np.arange(1, len(d['t']) + 1)
    for c, s, l in ((DARK, 'syy', r'$\sigma_y$'), (BLUE, 'sxx', r'$\sigma_x$'), (BROWN, 'sxy', r'$\tau_{xy}$')):
        f = -1 if s == 'sxy' else 1
        both(cx, i, f*d['numgeo'][s], i, f*d['plaxis'][s], c, n=16, label=l)
    frame(cx, '(c) Rotation of the principal stresses', 'Increment (-)', 'Stress (kPa)', xlim=(0, 1100), ylim=(-70, 310))
    legend(cx, loc='upper left', ncol=2)
    save(fig, 'other')


def compression():
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(13.4, 4.2), layout='constrained')
    for c, m, l in ((BLUE, 'A', 'A: load applied within one day'), (BROWN, 'B', 'B: load applied at once')):
        n, p = table(f'oedometer/numgeo-{m}'), table(f'oedometer/plaxis-{m}')
        k, i = n['day'] <= 7.0001, p['day'] <= 7.0001
        both(ax, n['day'][k], n['compression'][k], p['day'][i], p['compression'][i], c, n=24, label=l)
        ends = [np.flatnonzero(n['day'] <= d*(1 + 1.05e-6))[-1] for d in range(1, 8)]
        last = [np.flatnonzero(p['phase'] == (d if m == 'A' else 2*d))[-1] for d in range(1, 8)]
        both(bx, n['sv'][ends], n['compression'][ends], p['sv'][last], p['compression'][last], c, n=50, label=m)
        k, i = n['day'] >= 7.01, p['day'] >= 7.01
        x, y = n['day'][k] - 7, n['compression'][k]
        u, v = p['day'][i] - 7, p['compression'][i]
        both(cx, x, y - n['compression'][ends[-1]], u, v - p['compression'][last[-1]], c, n=11, log=True, label=m)
    frame(ax, '(a) Load steps', 'Time (days)', 'Compression (%)', xlim=(0, 7.1))
    ax.invert_yaxis()
    legend(ax, loc='lower left')
    frame(bx, '(b) End of the load steps', r'Vertical effective stress $\sigma_v$ (kPa)', 'Compression (%)', xscale='log')
    bx.set_xticks([10, 20, 40, 80, 160, 320, 640], ['10', '20', '40', '80', '160', '320', '640'])
    bx.minorticks_off()
    bx.invert_yaxis()
    legend(bx, loc='lower left')
    frame(cx, '(c) Creep at 640 kPa', 'Time after day 7 (days)', 'Compression after day 7 (%)', xscale='log', xlim=(0.1, 130))
    cx.invert_yaxis()
    legend(cx, loc='lower left')
    save(fig, 'compression')


def layer():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.6, 4.4), layout='constrained')
    n, p, w = table('layer/numgeo-creep'), table('layer/plaxis-creep'), table('layer/numgeo-creep-constant-weight')
    for a, keys in ((ax, (('u0', BLUE, 'surface'), ('u5', BROWN, '5 m depth'))), (bx, (('pe5', BLUE, '5 m depth'), ('pe10', BROWN, '10 m depth')))):
        for k, c, l in keys:
            i = p['day'] > 0.9
            both(a, n['day'][1:], n[k][1:], p['day'][i], p[k][i], c, n=16, log=True, label=l)
            a.plot(w['day'][1:], w[k][1:], color=c, lw=1.1, ls='--')
    extra = [BOTH[0], Line2D([], [], color=DARK, ls='--', lw=1.1, label='numgeo, constant unit weight'), BOTH[1]]
    frame(ax, '(a) Settlement', 'Time (days)', 'Settlement (m)', xscale='log', xlim=(1, 1.3e4), ylim=(1.3, -0.03))
    frame(bx, '(b) Excess pore water pressure', 'Time (days)', 'Excess pore water pressure (kPa)', xscale='log', xlim=(1, 1.3e4), ylim=(0, 85))
    for a, loc in ((ax, 'lower left'), (bx, 'upper left')):
        h, _ = a.get_legend_handles_labels()
        a.legend(handles=h + extra, loc=loc)
    save(fig, 'layer')


def embankment():
    fig, ax = plt.subplots(2, 2, figsize=(11.4, 8.4), layout='constrained')
    extra = [BOTH[0], Line2D([], [], color=DARK, ls='--', lw=1.1, label='numgeo, constant unit weight'), BOTH[1]]
    for c, m, l in ((BLUE, 'creep', 'Soft Soil Creep'), (BROWN, 'soft-soil', 'Soft Soil')):
        n, p, w = table(f'embankment/numgeo-{m}'), table(f'embankment/plaxis-{m}'), table(f'embankment/numgeo-{m}-constant-weight')
        for a, k in ((ax[0, 0], 'uyc'), (ax[0, 1], 'pe')):
            i = p['day'] > 4
            both(a, n['day'][1:], n[k][1:], p['day'][i], p[k][i], c, n=16, log=True, label=l)
            a.plot(w['day'][1:], w[k][1:], color=c, lw=1.1, ls='--')
        n, p, w = (table(f'embankment/{s}') for s in (f'numgeo-{m}-surface', f'plaxis-{m}-surface', f'numgeo-{m}-constant-weight-surface'))
        both(ax[1, 0], n['x'], n['uy11000'], p['x'], p['uy11000'], c, n=20, label=l)
        ax[1, 0].plot(w['x'], w['uy11000'], color=c, lw=1.1, ls='--')
        n, p, w = (table(f'embankment/{s}') for s in (f'numgeo-{m}-toe', f'plaxis-{m}-toe', f'numgeo-{m}-constant-weight-toe'))
        both(ax[1, 1], 1000*n['ux11000'], n['y'], 1000*p['ux11000'], p['y'], c, n=14, label=l)
        ax[1, 1].plot(1000*w['ux11000'], w['y'], color=c, lw=1.1, ls='--')
    frame(ax[0, 0], '(a) Settlement below the centre', 'Time (days)', 'Settlement (m)', xscale='log', xlim=(5, 1.3e4), ylim=(0.75, -0.02))
    frame(ax[0, 1], '(b) Excess pore water pressure, centre, 5.5 m depth', 'Time (days)', 'Excess pore water pressure (kPa)', xscale='log', xlim=(5, 1.3e4), ylim=(-2, 45))
    frame(ax[1, 0], '(c) Ground surface after 11 000 days', 'Distance from the centre (m)', 'Settlement (m)', xlim=(0, 40), ylim=(0.75, -0.05))
    frame(ax[1, 1], '(d) Below the toe after 11 000 days', 'Horizontal displacement (mm)', 'Elevation (m)', ylim=(-9.5, 0), xlim=(-30, 70))
    for a, loc in ((ax[0, 0], 'lower left'), (ax[0, 1], 'upper right'), (ax[1, 0], 'lower right')):
        h, _ = a.get_legend_handles_labels()
        a.legend(handles=h + extra, loc=loc)
    save(fig, 'embankment')


def calculix():
    """Eight laboratory tests with the UMAT in CalculiX, native numgeo and PLAXIS SoilTest."""
    fig, axes = plt.subplots(4, 2, figsize=(8.8, 12.8), layout='constrained')
    log = 'Time (days)'
    items = (('clay_steps', 'day', 'eyy', 'Clay, load steps', log, 'Vertical compression (%)'),
             ('clay_ocr_130', 'day', 'eyy', 'Clay, load step at OCR = 1.3', log, 'Vertical compression (%)'),
             ('clay_relax', 'day', 'syy', 'Clay, relaxation', log, 'Vertical stress (kPa)'),
             ('clay_crs_day', 'eyy', 'syy', 'Clay, compression in one day', 'Vertical compression (%)', 'Vertical stress (kPa)'),
             ('clay_dss_cu', 'day', 'sxy', 'Clay, shearing and relaxation', log, 'Shear stress (kPa)'),
             ('haney_cu_mid', 'eyy', 'q', 'Haney clay, undrained', 'Axial compression (%)', 'Deviatoric stress (kPa)'),
             ('stiff_cd', 'eyy', 'q', 'Material 4, drained', 'Axial compression (%)', 'Deviatoric stress (kPa)'),
             ('stiff_rotate', 'day', 'sxy', 'Material 4, rotation', log, 'Shear stress (kPa)'))
    for ax, (name, x, y, title, xl, yl) in zip(axes.flat, items):
        d, c = test(name), table(f'calculix/{name}')
        u = {k: -c[k]*(1 if k[0] == 's' else 100) for k in ('sxx', 'syy', 'sxy', 'eyy')}
        u.update(day=c['day'], q=u['syy'] - u['sxx'])
        flip = -1 if y == 'sxy' else 1
        n, p = d['numgeo'], d['plaxis']
        f = lambda g, k: d['t'] if k == 'day' else g[k]*(flip if k == 'sxy' else 1)
        both(ax, f(n, x), f(n, y), f(p, x), f(p, y), BLUE, n=11, log=x == 'day' and name not in ('clay_steps', 'stiff_rotate'))
        i = np.unique(np.linspace(0, len(c['day']) - 1, 16).astype(int))
        ax.plot(u[x][i], u[y][i]*flip, ls='', marker='x', ms=6, mew=1.6, color=BROWN)
        frame(ax, title, xl, yl)
        if x == 'day' and name not in ('clay_steps', 'stiff_rotate'):
            ax.set_xscale('log')
            ax.set_xlim(left={'clay_ocr_130': 0.1, 'clay_relax': 1e-3, 'clay_dss_cu': 1e-3}[name])
        if y == 'eyy':
            ax.invert_yaxis()
    axes[0, 0].legend(handles=[Line2D([], [], color=BLUE, label='numgeo'),
                               Line2D([], [], color=BROWN, ls='', marker='x', mew=1.6, label='CalculiX with the UMAT'),
                               Line2D([], [], color=BLUE, ls='', marker='o', mfc='white', label='PLAXIS SoilTest')])
    save(fig, 'calculix')


def draw(root, out):
    """Read the unpacked data archive in root and write the figures to out."""
    global ROOT, OUT
    ROOT, OUT = Path(root), Path(out)
    for figure in (calculix, oedometer, rates, haney, other, compression, layer, embankment):
        figure()
