"""
Husser et al. (2013) PHOENIX-ACES-AGSS-COND HiRes, [alpha/M]=0, used beyond the IRTF range
(IR_JOIN .. 5.5 um, the end of the Husser grid), smoothed to the IRTF resolution (sigma 60 km/s)
and sampled like the IRTF segment (50 km/s).

Input: stellar_templates/PHOENIX-ACES-HiRes/Z{-2.0,-1.5,-1.0,-0.5,-0.0,+0.5}/lte*.fits
       (download list: SPECTRA/husser_ir_urls.txt). Teff 2300-12000 K, logg 0-6.
Cache: ~/.cache/fsps_semiempirical/husser_ir_z{z}.npz  (teff, logg, wave, lnf[n, nwave])
"""
import glob
import os
import re

import numpy as np
from scipy.ndimage import gaussian_filter1d

from .alpha import HUSSER_DIR, CACHE

C_KMS = 299792.458
ZS = (-2.0, -1.5, -1.0, -0.5, 0.0, 0.5)
IR_LO, IR_HI = 23000., 54990.     # A: cached range (starts inside IRTF for the join window)
DV_OUT = 50.                      # km/s output sampling (as the IRTF segment of the output grid)
SIGMA = 60.                       # km/s, adopted IRTF resolution
DV_FINE = 5.                      # km/s, intermediate grid for the convolution


def ir_grid():
    """output-grid points of the 50 km/s log segment (anchored at 7400 A, as splice.output_grid)
    between IR_LO and IR_HI."""
    n = int(np.log(IR_HI / 7400.) / np.log1p(DV_OUT / C_KMS)) + 1
    d = 7400. * np.exp(np.arange(n) * np.log1p(DV_OUT / C_KMS))
    return d[(d >= IR_LO) & (d <= IR_HI)]


def _dirname(z):
    return 'Z' + f'{z:+.1f}'.replace('+0.0', '-0.0')


def files(z):
    rx = re.compile(r'lte(\d+)-([\d.]+)[-+]')
    out = {}
    for f in glob.glob(os.path.join(HUSSER_DIR, _dirname(z), 'lte*.fits')):
        m = rx.search(os.path.basename(f))
        out[(float(m.group(1)), float(m.group(2)))] = f
    return out


def _binavg(x, y, edges):
    c = np.concatenate([[0.], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))])
    return np.diff(np.interp(edges, x, c)) / np.diff(edges)


def reduce_spectrum(wh, fh, grid):
    """HiRes spectrum -> ln flux on `grid`, Gaussian sigma=SIGMA km/s."""
    lo, hi = grid[0] * (1 - 8 * SIGMA / C_KMS), grid[-1] * (1 + 8 * SIGMA / C_KMS)
    m = (wh >= lo * 0.999) & (wh <= min(hi, wh[-1]))
    x, y = wh[m], np.clip(fh[m].astype(float), 0, None)
    n = int(np.log(x[-1] / x[0]) / np.log1p(DV_FINE / C_KMS))
    e = x[0] * np.exp(np.arange(n + 1) * np.log1p(DV_FINE / C_KMS))
    yf = gaussian_filter1d(_binavg(x, y, e), SIGMA / DV_FINE, mode='nearest')
    xf = np.sqrt(e[1:] * e[:-1])
    ge = np.concatenate([[grid[0] ** 1.5 / grid[1] ** 0.5], np.sqrt(grid[1:] * grid[:-1]),
                         [grid[-1] ** 1.5 / grid[-2] ** 0.5]])
    out = _binavg(xf, yf, np.clip(ge, xf[0], xf[-1]))
    return np.log(np.maximum(out, 1e-300 * out.max()))


def build_cache(zs=ZS, force=False, verbose=True):
    from astropy.io import fits
    wh = fits.getdata(os.path.join(HUSSER_DIR, 'WAVE_PHOENIX-ACES-AGSS-COND-2011.fits')).astype(float)
    grid = ir_grid()
    for z in zs:
        fn = os.path.join(CACHE, f'husser_ir_z{z:+.1f}.npz')
        fl = files(z)
        if os.path.exists(fn) and not force:
            d = np.load(fn)
            if len(d['teff']) == len(fl):
                continue
        keys, rows, skipped = [], [], []
        for k in sorted(fl):
            try:                       # incomplete files (download in progress) are skipped
                if os.path.getsize(fl[k]) < 4 * len(wh):
                    raise ValueError('short file')
                f = fits.getdata(fl[k])
                if f.shape != wh.shape or not np.all(np.isfinite(f)):
                    raise ValueError('bad data')
            except Exception:
                skipped.append(os.path.basename(fl[k]))
                continue
            keys.append(k)
            rows.append(reduce_spectrum(wh, f, grid).astype(np.float32))
        lnf = np.array(rows, np.float32).reshape(len(rows), len(grid))
        np.savez(fn, teff=np.array([k[0] for k in keys]), logg=np.array([k[1] for k in keys]),
                 wave=grid, lnf=lnf)
        if verbose:
            tt = sorted(set(k[0] for k in keys))
            print(f'  husser_ir [M/H]={z:+.1f}: {len(keys)} spectra, Teff {tt[0]:.0f}-{tt[-1]:.0f} K'
                  if keys else f'  husser_ir [M/H]={z:+.1f}: no files', flush=True)
            if skipped:
                print(f'    skipped {len(skipped)} unreadable/incomplete file(s), e.g. {skipped[0]}', flush=True)


class HusserIR:
    """ln flux of the cached Husser IR spectra at (Teff, logg, [M/H]): bilinear in (log Teff, logg)
    between grid points, linear in [M/H] between the Husser metallicities; logg clipped to the
    grid. A corner missing from the grid (no model) takes the nearest logg at that Teff.
    Returns None outside the Teff range available at the bracketing metallicities."""

    def __init__(self):
        self.c = {}
        for z in ZS:
            fn = os.path.join(CACHE, f'husser_ir_z{z:+.1f}.npz')
            if os.path.exists(fn):
                d = np.load(fn)
                if len(d['teff']):
                    self.c[z] = dict(lnf=d['lnf'], idx={(t, g): i for i, (t, g) in
                                                        enumerate(zip(d['teff'], d['logg']))},
                                     teff=np.unique(d['teff']), wave=d['wave'])
        self.wave = next(iter(self.c.values()))['wave'] if self.c else None

    def _at_z(self, z, T, g):
        c = self.c.get(z)
        if c is None or not (c['teff'][0] * (1 - 1e-6) <= T <= c['teff'][-1] * (1 + 1e-6)):
            return None
        tt = c['teff']
        T = float(np.clip(T, tt[0], tt[-1]))
        j = np.clip(np.searchsorted(tt, T), 1, len(tt) - 1)
        ta, tb = tt[j - 1], tt[j]
        ft = 0. if tb == ta else (np.log(T) - np.log(ta)) / (np.log(tb) - np.log(ta))
        g = float(np.clip(g, 0., 6.))
        ga, gb = np.floor(g * 2) / 2, min(np.floor(g * 2) / 2 + 0.5, 6.)
        fg = 0. if gb == ga else (g - ga) / (gb - ga)
        out = 0.
        for t_, wt in ((ta, 1 - ft), (tb, ft)):
            avail = np.array(sorted(gg for (t2, gg) in c['idx'] if t2 == t_))
            if not len(avail):
                return None
            for g_, wg in ((ga, 1 - fg), (gb, fg)):
                if wt * wg == 0:
                    continue
                gn = g_ if (t_, g_) in c['idx'] else avail[np.argmin(np.abs(avail - g_))]
                out = out + wt * wg * c['lnf'][c['idx'][(t_, gn)]].astype(float)
        return out

    def __call__(self, T, g, z):
        zs = np.array(sorted(self.c))
        if not len(zs) or z < zs[0] - 1e-6 or z > zs[-1] + 1e-6:
            return None                    # no extrapolation in [M/H]: BT fills
        k = np.where(np.isclose(zs, z))[0]
        if len(k):
            return self._at_z(zs[k[0]], T, g)
        j = np.searchsorted(zs, z)
        za, zb = zs[j - 1], zs[j]
        if np.isclose(z, zb):
            return self._at_z(zb, T, g)
        a, b = self._at_z(za, T, g), self._at_z(zb, T, g)
        if a is None or b is None:
            return None
        f = (z - za) / (zb - za)
        return (1 - f) * a + f * b
