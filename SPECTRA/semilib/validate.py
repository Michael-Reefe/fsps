"""
Validation plots for the semi-empirical library (stage `validate`). Writes to SEMIEMP/validation/:
  coverage.pdf      per library and [M/H]: covered BT nodes on top of the stars (log Teff - logg)
  sources.pdf       which source supplies each node (fraction of 1680-24500 A from empirical data)
  seds.pdf          spliced spectra at representative nodes vs BT-Settl, with zooms on the joins
  lick.pdf/.txt     Lick indices of nodes vs stock FSPS MILES and BT-Settl
  catalogue.pdf     parameter sources and Teff-logg-[Fe/H] of all stars per library
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.ndimage import gaussian_filter1d

from . import interp as I
from . import splice as S

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'SEMIEMP')
VAL = os.path.join(OUT, 'validation')
C_ANG = 299792458e10

LICK = {'Hbeta': (4847.875, 4876.625, 4827.875, 4847.875, 4876.625, 4891.625),
        'Mgb': (5160.125, 5192.625, 5142.625, 5161.375, 5191.375, 5206.375),
        'Fe5270': (5245.65, 5285.65, 5233.15, 5248.15, 5285.65, 5318.15),
        'Fe5335': (5312.125, 5352.125, 5304.625, 5315.875, 5353.375, 5363.375),
        'NaD': (5876.875, 5909.375, 5860.625, 5875.625, 5922.125, 5948.125),
        'Fe4668': (4634.0, 4720.25, 4611.5, 4630.25, 4742.75, 4756.5),
        'Fe4383': (4369.125, 4420.375, 4359.125, 4370.375, 4442.875, 4455.375),
        'CaT2': (8524., 8562., 8474., 8484., 8563., 8577.)}


def lick_index(w, f, d, fwhm=8.4):
    """EW (A) on a 0.5 A grid after smoothing to ~Lick resolution (fixed FWHM, A)."""
    g = np.arange(d[2] - 30, d[5] + 30, 0.5)
    y = np.interp(g, w, f)
    y = gaussian_filter1d(y, fwhm / 2.3548 / 0.5)
    b0, b1, l0, l1, r0, r1 = d
    cl = y[(g >= l0) & (g <= l1)].mean()
    cr = y[(g >= r0) & (g <= r1)].mean()
    xl, xr = 0.5 * (l0 + l1), 0.5 * (r0 + r1)
    k = (g >= b0) & (g <= b1)
    c = cl + (cr - cl) * (g[k] - xl) / (xr - xl)
    return np.trapz(1 - y[k] / c, g[k])


def load_out(z):
    """semi-empirical library cube (F_lambda) at [M/H] = z."""
    w = np.loadtxt(os.path.join(OUT, 'semiemp.lambda'))
    lt, lg = np.loadtxt(os.path.join(OUT, 'logt.dat')), np.loadtxt(os.path.join(OUT, 'logg.dat'))
    fn = os.path.join(OUT, f'semiemp_z{10 ** z * S.ZSUN:.4f}.spectra.bin')
    cube = np.fromfile(fn, dtype=np.float32).reshape((len(w), len(lt), len(lg)), order='F')
    return w, cube / (w ** 2 / C_ANG / (4 * np.pi))[:, None, None], lt, lg


def coverage():
    st = pd.read_csv(os.path.join(OUT, 'stars.csv')).set_index('group')
    with PdfPages(os.path.join(VAL, 'coverage.pdf')) as pdf:
        for name, *_ in I.SEGS:
            s = I.load_stack(name)
            n = np.load(os.path.join(I.STACK_DIR, f'nodes_{name}.npz'))
            lt, lg, zz, cov = n['logt'], n['logg'], n['zz'], n['covered']
            par = s['par']
            fig, axs = plt.subplots(2, 4, figsize=(18, 9), sharex=True, sharey=True)
            for ax, iz in zip(axs.flat, range(len(zz))):
                T, G = np.meshgrid(lt, lg, indexing='ij')
                c = cov[iz]
                ax.scatter(T[c], G[c], s=10, marker='s', c=n['neff'][iz][c], cmap='Greens', vmin=0, vmax=30,
                           label='covered node (colour = N_eff)')
                dz = np.abs(par[:, 2] - zz[iz])
                m = dz < 0.35
                ax.scatter(np.log10(5040. / par[m, 0]), par[m, 1], s=6, c='r', label='stars |d[Fe/H]|<0.35')
                ax.set_title(f'{name}  [M/H]={zz[iz]:+.1f}: {c.sum()} nodes, {m.sum()} stars', fontsize=9)
                ax.set_xlim(4.6, 3.35)
                ax.set_ylim(6.2, -0.7)
            axs.flat[0].legend(fontsize=7)
            axs.flat[-1].axis('off')
            fig.supxlabel('log Teff'); fig.supylabel('logg')
            pdf.savefig(fig); plt.close(fig)


def sources():
    d = np.load(os.path.join(OUT, 'splice_summary.npz'))
    lt, lg, zz, sf, filled = d['logt'], d['logg'], d['zz'], d['src_frac'], d['filled']
    with PdfPages(os.path.join(VAL, 'sources.pdf')) as pdf:
        labs = ['BT-Settl', 'NGSL', 'MILES', 'IRTF-ext', 'IRTF']
        for s in range(1, 5):
            fig, axs = plt.subplots(2, 4, figsize=(18, 9), sharex=True, sharey=True)
            for ax, iz in zip(axs.flat, range(len(zz))):
                T, G = np.meshgrid(lt, lg, indexing='ij')
                f = filled[iz]
                im = ax.scatter(T[f], G[f], s=10, marker='s', c=sf[iz, :, :, s][f], cmap='viridis', vmin=0,
                                vmax=max(sf[..., s].max(), 1e-3))
                ax.set_title(f'[M/H]={zz[iz]:+.1f}', fontsize=9)
                ax.set_xlim(4.6, 3.35); ax.set_ylim(6.2, -0.7)
            axs.flat[-1].axis('off')
            fig.colorbar(im, ax=axs, shrink=0.6, label=f'fraction of 1680-24500 A from {labs[s]}')
            fig.suptitle(f'source map: {labs[s]}')
            pdf.savefig(fig); plt.close(fig)


REP_NODES = [(5800, 4.5, 0.0), (4800, 2.5, 0.0), (4000, 1.5, 0.0), (3600, 1.0, 0.0), (5000, 4.5, 0.0),
             (7000, 4.0, 0.0), (5000, 2.5, -1.0), (6000, 4.0, -1.5), (4500, 2.0, 0.3), (9500, 4.0, 0.0)]


def seds():
    zz = I.bt_nodes()[2]
    with PdfPages(os.path.join(VAL, 'seds.pdf')) as pdf:
        for T, G, Z in REP_NODES:
            iz = int(np.argmin(np.abs(zz - Z)))
            w, cube, lt, lg = load_out(zz[iz])
            wb, cb = S.load_bt_cube(zz[iz])
            it, ig = int(np.argmin(np.abs(lt - np.log10(T)))), int(np.argmin(np.abs(lg - G)))
            f, fb = cube[:, it, ig], cb[:, it, ig]
            if f.max() <= 0:
                continue
            fig = plt.figure(figsize=(16, 10))
            ax = fig.add_subplot(3, 1, 1)
            ax.loglog(wb, fb * wb, lw=.5, c='0.6', label='BT-Settl (alpha=0)')
            ax.loglog(w, f * w, lw=.5, c='k', label='semi-empirical')
            for x in (1680, 3540, 7400, 8100, 24500):
                ax.axvline(x, c='r', lw=.5, ls=':')
            ax.set_xlim(900, 60000); ax.set_ylim(f[w > 2000].max() * w[w > 2000].max() * 1e-4, None)
            ax.legend(fontsize=8)
            ax.set_title(f'Teff {10 ** lt[it]:.0f}  logg {lg[ig]:.1f}  [M/H] {zz[iz]:+.1f}   (lam F_lam)')
            for k, (a, b) in enumerate([(3300, 3800), (7000, 8500), (1700, 3540), (4800, 5400), (20000, 24500)]):
                ax2 = fig.add_subplot(3, 3, 4 + k) if k < 5 else None
                m, mb = (w > a) & (w < b), (wb > a) & (wb < b)
                ax2.plot(wb[mb], fb[mb], lw=.5, c='0.6')
                ax2.plot(w[m], f[m], lw=.6, c='k')
                for x in (3540, 7400, 8100):
                    if a < x < b:
                        ax2.axvline(x, c='r', lw=.5, ls=':')
                ax2.set_title(f'{a}-{b} A', fontsize=8)
            pdf.savefig(fig); plt.close(fig)


def lick():
    """Lick indices of library nodes: semi-empirical vs stock FSPS MILES vs BT-Settl."""
    from . import io_libs as L
    mdir = os.path.join(HERE, '..', 'MILES')
    wm = np.loadtxt(os.path.join(mdir, 'miles.lambda'))
    ltm, lgm = np.loadtxt(os.path.join(mdir, 'logt.dat')), np.loadtxt(os.path.join(mdir, 'logg.dat'))
    zm = {0.0: '0.0190', -0.29: '0.0097', -0.73: '0.0035'}
    rows = []
    zz = I.bt_nodes()[2]
    for Z, ztag in zm.items():
        iz = int(np.argmin(np.abs(zz - Z)))
        w, cube, lt, lg = load_out(zz[iz])
        wb, cb = S.load_bt_cube(zz[iz])
        sp = np.fromfile(os.path.join(mdir, f'imiles_z{ztag}.spectra.bin'), dtype='<f4').reshape(len(lgm), len(ltm), len(wm))
        for T, G in [(5800, 4.5), (5200, 4.5), (4500, 4.5), (5000, 3.0), (4600, 2.5), (4200, 2.0), (3900, 1.5), (6500, 4.0)]:
            it, ig = int(np.argmin(np.abs(lt - np.log10(T)))), int(np.argmin(np.abs(lg - G)))
            jt, jg = int(np.argmin(np.abs(ltm - np.log10(T)))), int(np.argmin(np.abs(lgm - G)))
            f, fb = cube[:, it, ig], cb[:, it, ig]
            fm = sp[jg, jt] * C_ANG / wm ** 2
            if f.max() <= 0 or fm.max() <= 0 or fb.max() <= 0:
                continue
            r = dict(Z=zz[iz], T=T, G=G)
            for n, d in LICK.items():
                r[n + '_semi'] = lick_index(w, f, d)
                r[n + '_bt'] = lick_index(wb, fb, d)
                r[n + '_miles'] = lick_index(wm, fm, d) if d[5] < 7400 else np.nan
            rows.append(r)
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(VAL, 'lick_nodes.csv'), index=False)
    lines = ['Lick indices (8.4 A FWHM) at library nodes: semi-empirical / stock FSPS MILES / BT-Settl',
             '(MILES [Fe/H] 0.0, -0.29, -0.73 compared with the nearest semi-empirical [M/H] node)']
    for _, r in t.iterrows():
        lines.append(f"[M/H] {r['Z']:+.1f} Teff {r['T']} logg {r['G']}: " + '  '.join(
            f"{n} {r[n + '_semi']:.2f}/{r[n + '_miles']:.2f}/{r[n + '_bt']:.2f}" for n in LICK))
    for n in LICK:
        dm = (t[n + '_semi'] - t[n + '_miles']).dropna()
        db = t[n + '_bt'] - t[n + '_miles']
        if len(dm):
            lines.append(f'  {n:7s} semi-MILES median {dm.median():+.2f} (abs {dm.abs().median():.2f});  '
                         f'BT-MILES median {db.median():+.2f} (abs {db.abs().median():.2f})')
    txt = '\n'.join(lines)
    open(os.path.join(VAL, 'lick.txt'), 'w').write(txt + '\n')
    print(txt)
    return t


def catalogue():
    st = pd.read_csv(os.path.join(OUT, 'stars.csv'))
    with PdfPages(os.path.join(VAL, 'catalogue.pdf')) as pdf:
        fig, axs = plt.subplots(1, 3, figsize=(18, 5.5))
        for lib, c in (('miles', 'k'), ('ngsl', 'b'), ('irtf', 'r'), ('irtfx', 'orange')):
            m = st['libs'].str.contains(lib)
            axs[0].scatter(np.log10(st.teff[m]), st.logg[m], s=5, c=c, label=f'{lib} ({m.sum()})', alpha=.6)
            axs[1].scatter(np.log10(st.teff[m]), st.feh[m], s=5, c=c, alpha=.6)
        axs[0].set_xlim(4.7, 3.3); axs[0].set_ylim(6, -1); axs[0].legend(fontsize=8)
        axs[0].set_xlabel('log Teff'); axs[0].set_ylabel('logg'); axs[1].set_xlabel('log Teff'); axs[1].set_ylabel('[Fe/H]')
        axs[1].set_xlim(4.7, 3.3)
        src = pd.concat([st[q + '_src'].fillna('none').value_counts().rename(q) for q in ('teff', 'logg', 'feh')], axis=1).fillna(0)
        src.plot.bar(ax=axs[2]); axs[2].set_title('parameter sources')
        pdf.savefig(fig); plt.close(fig)


def run():
    os.makedirs(VAL, exist_ok=True)
    catalogue()
    coverage()
    sources()
    seds()
    return lick()
