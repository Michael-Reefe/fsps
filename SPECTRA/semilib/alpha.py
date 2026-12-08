"""
[alpha/Fe] -> 0 for the empirical spectra (stage `alpha`).

Response: r(lam) = ln[H(alpha_g) / H(0)] / alpha_g from Husser+2013 PHOENIX-ACES HiRes pairs
(same Teff, logg, [M/H]; alpha_g = +0.2 at [M/H] = -0.5, +0.4 below), each spectrum smoothed to the
library resolution of its segment (resolution.ADOPTED) before the ratio. Linear in alpha:
    F(alpha=0) = F(alpha_star) * exp(-alpha_star * r).
Husser alpha-varied models exist for 3500-8000 K, [M/H] <= -0.5. Outside: Teff held at the cool edge,
ln-response faded to 0 between 8000 K and HOT_TAPER_END (as in the BT-Settl build); [M/H] > -0.5 uses
the -0.5 response (closure-tested against sMILES).

alpha_star: fitted to sMILES aFep00 / MILES where the star is in sMILES (closure test of the method);
else Milone+2011 [Mg/Fe]; else the Milky Way trend.
"""
import os
import re
import glob
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from . import resolution as R
from . import io_libs as L

C_KMS = 299792.458
HUSSER_DIR = os.path.join(L.TEMPLATES, 'PHOENIX-ACES-HiRes')
CACHE = os.path.expanduser('~/.cache/fsps_semiempirical')
ZSETS = [(-0.5, 0.2), (-1.0, 0.4), (-1.5, 0.4), (-2.0, 0.4)]
HOT_TAPER_END = 10000.
TEFF_MIN, TEFF_MAX = 3500., 8000.


def library_grid():
    """Fine wavelength grid used for responses and per-library interpolation:
    0.5 A (1680-3540), 0.5 A (3540-7400; MILES is 0.9 A, kept finer for resampling), 20 km/s beyond."""
    g1 = np.arange(1680., 7400., 0.5)
    n = int(np.log(25000. / 7400.) / np.log1p(20. / C_KMS))
    g3 = 7400. * np.exp(np.arange(n) * np.log1p(20. / C_KMS))
    return np.concatenate([g1, g3[g3 > g1[-1]]])


def smooth_to_library(w, f, grid):
    """Smooth a high-resolution spectrum (w ascending, vacuum) to the adopted library resolution
    segment by segment and sample it on `grid`."""
    out = np.full(len(grid), np.nan)
    cf = np.concatenate([[0.], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(w))])

    def binavg(edges):
        c = np.interp(edges, w, cf)
        return np.diff(c) / np.diff(edges)
    for lo, hi, kind, v in R.ADOPTED:
        m = (grid >= lo) & (grid < hi)
        if not m.any():
            continue
        a, b = max(grid[m][0] - 60., w[0]), min(grid[m][-1] + 60., w[-1])
        if b <= a:
            continue
        if kind == 'fwhm':
            st = 0.05
            e = np.arange(a, b, st)
            y = gaussian_filter1d(binavg(e), v / 2.3548 / st)
            x = 0.5 * (e[1:] + e[:-1])
        else:
            dv = 5.
            e = a * np.exp(np.arange(int(np.log(b / a) / np.log1p(dv / C_KMS))) * np.log1p(dv / C_KMS))
            y = gaussian_filter1d(binavg(e), v / dv)
            x = np.sqrt(e[1:] * e[:-1])
        out[m] = np.interp(grid[m], x, y, left=np.nan, right=np.nan)
    return out


def _husser_files(z, a):
    d = os.path.join(HUSSER_DIR, f'Z{z:+.1f}'.replace('+', '-') if z < 0 else f'Z-{z:.1f}')
    if a:
        d += f'.Alpha={a:+.2f}'
    rx = re.compile(r'lte(\d+)-([\d.]+)-')
    out = {}
    for f in glob.glob(os.path.join(d, 'lte*.fits')):
        m = rx.search(os.path.basename(f))
        out[(float(m.group(1)), float(m.group(2)))] = f
    return out


def build_response_cache(force=False):
    """One npz per [M/H] set: teff, logg, resp[n, ngrid] (float32) on library_grid()."""
    from astropy.io import fits
    grid = library_grid()
    wh = fits.getdata(os.path.join(HUSSER_DIR, 'WAVE_PHOENIX-ACES-AGSS-COND-2011.fits')).astype(float)
    sel = (wh > 1500.) & (wh < 26000.)
    wh = wh[sel]
    for z, ag in ZSETS:
        fn = os.path.join(CACHE, f'alpha_resp_z{z:+.1f}.npz')
        if os.path.exists(fn) and not force:
            continue
        f0, fa = _husser_files(z, 0.0), _husser_files(z, ag)
        keys = sorted(set(f0) & set(fa))
        resp, tt, gg = [], [], []
        for i, k in enumerate(keys):
            h0 = fits.getdata(f0[k]).astype(float)[sel]
            ha = fits.getdata(fa[k]).astype(float)[sel]
            if not (np.all(np.isfinite(h0)) and np.all(np.isfinite(ha))) or h0.max() <= 0 or ha.max() <= 0:
                continue
            s0, sa = smooth_to_library(wh, h0, grid), smooth_to_library(wh, ha, grid)
            with np.errstate(divide='ignore', invalid='ignore'):
                r = np.log(sa / s0) / ag
            r[~np.isfinite(r)] = 0.
            resp.append(r.astype(np.float32))
            tt.append(k[0])
            gg.append(k[1])
            if i % 50 == 0:
                print(f'  [M/H]={z:+.1f}: {i}/{len(keys)}', flush=True)
        np.savez(fn, teff=np.array(tt), logg=np.array(gg), resp=np.array(resp), grid=grid, alpha_grid=ag)
        print(f'wrote {fn}: {len(tt)} models')


class Response:
    """r(lam; Teff, logg, [Fe/H]) on library_grid(): bilinear in (Teff, logg) within each [M/H] set,
    linear in [M/H] between sets, -0.5 set above -0.5, held below -2.0."""

    def __init__(self):
        self.sets = []
        for z, _ in ZSETS:
            d = np.load(os.path.join(CACHE, f'alpha_resp_z{z:+.1f}.npz'))
            self.sets.append((z, d['teff'], d['logg'], d['resp']))
            self.grid = d['grid']

    @staticmethod
    def _at(teff, logg, T, G, Rr):
        tu = np.unique(T)
        t = np.clip(teff, tu[0], tu[-1])
        i = np.clip(np.searchsorted(tu, t) - 1, 0, len(tu) - 2)
        t0, t1 = tu[i], tu[i + 1]
        wt = (t - t0) / (t1 - t0)
        out = 0.
        for tv, wv in ((t0, 1 - wt), (t1, wt)):
            m = T == tv
            gu = np.sort(G[m])
            g = np.clip(logg, gu[0], gu[-1])
            j = np.clip(np.searchsorted(gu, g) - 1, 0, max(len(gu) - 2, 0))
            g0, g1 = gu[j], gu[min(j + 1, len(gu) - 1)]
            wg = 0. if g1 == g0 else (g - g0) / (g1 - g0)
            r0 = Rr[m][np.argmin(np.abs(G[m] - g0))]
            r1 = Rr[m][np.argmin(np.abs(G[m] - g1))]
            out = out + wv * ((1 - wg) * r0 + wg * r1)
        return out

    def __call__(self, teff, logg, feh):
        zs = np.array([s[0] for s in self.sets])
        f = np.clip(feh, zs.min(), zs.max())
        k = np.argsort(np.abs(zs - f))[:2]
        z0, z1 = zs[k[0]], zs[k[1]]
        w1 = 0. if z1 == z0 else np.clip((f - z0) / (z1 - z0), 0, 1)
        r = (1 - w1) * self._at(teff, logg, *self.sets[k[0]][1:]) + w1 * self._at(teff, logg, *self.sets[k[1]][1:])
        if teff > TEFF_MAX:     # fade ln-response to 0 by HOT_TAPER_END (log Teff)
            x = np.clip((np.log10(teff) - np.log10(TEFF_MAX)) / (np.log10(HOT_TAPER_END) - np.log10(TEFF_MAX)), 0, 1)
            r = r * (1 - x)
        return r


FIT_RANGE = (3600., 7350.)
FIT_POLY = 3


def fit_smiles_star(mid, teff, logg, feh, resp, grid):
    """Fit alpha_star from ln(sMILES_aFep00 / MILES) = -alpha * r + Legendre(FIT_POLY).
    Returns dict(alpha, e_alpha, rms_data, rms_resid, rms_resid_poly0) (rms in per cent of ln)."""
    from . import prep as P
    m = (grid > FIT_RANGE[0]) & (grid < FIT_RANGE[1])
    g = grid[m]
    d0 = P.load_star('miles', 's%04d' % mid)
    d1 = P.load_star('smiles_aFep00', 's%04d' % mid)
    fm = np.interp(g, d0['wave'][d0['good']], d0['flux'][d0['good']], left=np.nan, right=np.nan)
    fs = np.interp(g, d1['wave'][d1['good']], d1['flux'][d1['good']], left=np.nan, right=np.nan)
    with np.errstate(divide='ignore', invalid='ignore'):
        y = np.log(fs / fm)
    r = resp(teff, logg, feh)[m]
    ok = np.isfinite(y) & np.isfinite(r)
    if ok.sum() < 500:
        return None
    x = np.linspace(-1, 1, len(g))[ok]
    V = np.polynomial.legendre.legvander(x, FIT_POLY)
    A = np.column_stack([-r[ok], V])
    c, *_ = np.linalg.lstsq(A, y[ok], rcond=None)
    res = y[ok] - A @ c
    cov = np.linalg.inv(A.T @ A) * np.var(res)
    yp = y[ok] - V @ np.linalg.lstsq(V, y[ok], rcond=None)[0]      # data with only the polynomial removed
    return dict(alpha=c[0], e_alpha=np.sqrt(cov[0, 0]), rms_data=100 * np.std(yp), rms_resid=100 * np.std(res),
                amp_resp=100 * np.std(r[ok]))


def mw_alpha(feh):
    """Milky Way [alpha/Fe] trend: 0 at [Fe/H] >= 0, +0.4 at [Fe/H] <= -1, linear between."""
    return float(np.clip(-0.4 * feh, 0., 0.4))


def run_stage(verbose=True):
    """Fit alpha_star for every sMILES star (closure test of the Husser response) and write
    SEMIEMP/validation/alpha_smiles_fit.csv, alpha_closure.{pdf,txt}; returns the fit table indexed by group."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'SEMIEMP')
    val = os.path.join(out, 'validation')
    stars = pd.read_csv(os.path.join(out, 'stars.csv')).set_index('group')
    sm = pd.read_csv(os.path.join(out, 'prep_summary.csv'))
    resp = Response()
    grid = resp.grid
    rows = []
    for _, r in sm[sm.lib == 'miles'].iterrows():
        mid = int(r.key[1:])
        if not os.path.exists(os.path.join(CACHE, 'prep', 'smiles_aFep00', r.key + '.npz')):
            continue
        st = stars.loc[r.group]
        f = fit_smiles_star(mid, st.teff, st.logg, st.feh, resp, grid)
        if f is None:
            continue
        f.update(group=r.group, key=r.key, teff=st.teff, logg=st.logg, feh=st.feh, mgfe_m11=st.mgfe_m11)
        rows.append(f)
    d = pd.DataFrame(rows).set_index('group')
    # a fit is used when the response explains the sMILES correction (data rms well above noise) or
    # the correction is negligible; failures fall back to Milone / MW trend
    d['in_husser_range'] = d.teff.between(TEFF_MIN, TEFF_MAX)
    d['ok'] = d.in_husser_range & np.isfinite(d.alpha) & (d.e_alpha < 0.1) & d.alpha.between(-0.4, 0.8)
    d.to_csv(os.path.join(val, 'alpha_smiles_fit.csv'))
    lines = [f'sMILES closure: {len(d)} stars; Husser range {int(d.in_husser_range.sum())}; fits used {int(d.ok.sum())}']
    m = d.ok
    lines.append(f'  ln(sMILES00/MILES) rms after low-order poly: median {d.loc[m, "rms_data"].median():.2f}%  '
                 f'-> after -alpha*r model: median {d.loc[m, "rms_resid"].median():.2f}%')
    frac = 1 - (d.loc[m, 'rms_resid'] / d.loc[m, 'rms_data']) ** 2
    lines.append(f'  variance of the sMILES correction explained by the Husser response: median {100 * frac.median():.0f}%')
    mm = m & d.mgfe_m11.notna()
    dd = d.loc[mm, 'alpha'] - d.loc[mm, 'mgfe_m11']
    lines.append(f'  fitted alpha - Milone [Mg/Fe] (N={mm.sum()}): median {dd.median():+.3f}, MAD-sigma {1.4826 * (dd - dd.median()).abs().median():.3f}')
    for lo, hi in [(-3, -1), (-1, -0.5), (-0.5, -0.2), (-0.2, 0.6)]:
        s = d[m & d.feh.between(lo, hi)]
        if len(s):
            fr = 1 - (s.rms_resid / s.rms_data) ** 2
            lines.append(f'   [Fe/H] {lo:+.1f}..{hi:+.1f}: N={len(s):3d} alpha median {s.alpha.median():+.2f}  '
                         f'data rms {s.rms_data.median():.2f}% resid {s.rms_resid.median():.2f}% explained {100 * fr.median():.0f}%')
    txt = '\n'.join(lines)
    open(os.path.join(val, 'alpha_closure.txt'), 'w').write(txt + '\n')
    if verbose:
        print(txt)
    with PdfPages(os.path.join(val, 'alpha_closure.pdf')) as pdf:
        fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
        ax[0].scatter(d.feh[m], d.alpha[m], s=6, c=d.teff[m], cmap='coolwarm')
        x = np.linspace(-2.5, 0.5)
        ax[0].plot(x, [mw_alpha(v) for v in x], 'k--', label='MW trend')
        ax[0].set_xlabel('[Fe/H]'); ax[0].set_ylabel('fitted alpha_star'); ax[0].legend()
        ax[1].errorbar(d.mgfe_m11[mm], d.alpha[mm], yerr=d.e_alpha[mm], fmt='.', ms=3, alpha=.6)
        ax[1].plot([-0.3, 0.8], [-0.3, 0.8], 'k:'); ax[1].set_xlabel('Milone+11 [Mg/Fe]'); ax[1].set_ylabel('fitted alpha')
        ax[2].scatter(d.rms_data[m], d.rms_resid[m], s=6, c=d.feh[m], cmap='viridis')
        ax[2].plot([0, 5], [0, 5], 'k:'); ax[2].set_xlabel('sMILES correction rms [%]'); ax[2].set_ylabel('residual after Husser model [%]')
        pdf.savefig(fig); plt.close(fig)
        # examples
        ex = d[m].sort_values('rms_data', ascending=False).index[:4].tolist() + d[m].sample(4, random_state=0).index.tolist()
        from . import prep as P
        mr = (grid > FIT_RANGE[0]) & (grid < FIT_RANGE[1])
        fig, axs = plt.subplots(len(ex), 1, figsize=(14, 2.3 * len(ex)), sharex=True)
        for a, gid in zip(axs, ex):
            r0 = d.loc[gid]
            d0 = P.load_star('miles', r0.key); d1 = P.load_star('smiles_aFep00', r0.key)
            gg = grid[mr]
            y = np.log(np.interp(gg, d1['wave'], d1['flux']) / np.interp(gg, d0['wave'], d0['flux']))
            rr = -r0.alpha * resp(r0.teff, r0.logg, r0.feh)[mr]
            V = np.polynomial.legendre.legvander(np.linspace(-1, 1, len(gg)), FIT_POLY)
            ok = np.isfinite(y)
            c = np.linalg.lstsq(np.column_stack([rr[ok], V[ok]]), y[ok], rcond=None)[0]
            a.plot(gg, 100 * (y - V @ c[1:]), lw=.5, label='sMILES00/MILES')
            a.plot(gg, 100 * c[0] * rr, lw=.5, label='Husser model')
            a.set_ylabel('%'); a.set_title(f'{r0.key} Teff {r0.teff:.0f} logg {r0.logg:.1f} [Fe/H] {r0.feh:+.2f} alpha {r0.alpha:+.2f}', fontsize=8)
            a.legend(fontsize=7, loc='lower right')
        pdf.savefig(fig); plt.close(fig)
    return d
