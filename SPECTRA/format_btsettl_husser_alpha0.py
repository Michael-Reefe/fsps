#!/usr/bin/env python
"""
Build an FSPS stellar library from the raw BT-Settl (SVO) grids, corrected to
[alpha/Fe] = 0 at every metallicity using Husser et al. (2013) PHOENIX-ACES
HiRes spectra, and validate every step.

Successor to format_btsettl.ipynb. Same processing:
    (1) air -> vacuum wavelengths (SVO serves air; lambda < 2000 A unchanged)
    (2) flux-conserving resampling onto the standard grid of format_btsettl.ipynb
        (0.9 A in 3500-7430 A, ready for MILES), with one fix: the 5% log
        segment w_6 started at 9000 A, overlapping w_5 (7430-10000 A) and making
        the grid non-monotonic; w_6 now starts above 10000 A
    (3) the stars are placed on their native (log Teff, logg) grid -- the union
        over metallicity of the BT Teff and logg values -- with no interpolation.
        Nodes without a model stay empty (zero flux), which FSPS treats as off
        the grid. The grid is written to logt.dat / logg.dat next to the library
        (FSPS >= 4 reads the grid per library instead of the BaSeL grid, so the
        old Delaunay interpolation onto the BaSeL nodes is no longer needed)
    (4) F_lambda [erg/s/cm2/A] -> FSPS flux moment [erg/s/cm2/Hz/sr]  (x lam^2/c/4pi)
    (5) FSPS binary format (+ btsettl.lambda, btsettl.res, zlegend.dat)
plus the new steps:
    (B) bolometric normalisation: every star scaled to int F dlam = sigma Teff^4,
        because FSPS (getspec.f90) converts library flux to luminosity with
        r^2 = L/(4 pi sigma T^4). PHOENIX spherical (low-g) models quote diluted
        flux, so without this giants enter FSPS 15-35% too faint (logg 1-0).
    (A) alpha correction. The SVO grids follow the Milky Way pattern
        ([M/H] <= -1: alpha = +0.4; -0.5: +0.2; >= 0: 0.0). Each BT star at
        (Teff, logg, [M/H], alpha_BT) is multiplied, BEFORE step (3), by
            R(lam) = H(Teff, logg, [M/H], alpha=0) / H(Teff, logg, [M/H], alpha_BT)
        from the Husser grid (same PHOENIX code family and AGSS09 solar mixture,
        so the ratio is a differential correction). Husser's alpha-varied grid
        covers 3500-8000 K; below it the ratio is held at the edge, above it
        ln R fades to 0 by HOT_TAPER_END, and in logg it is held per Teff
        column. Beyond Husser's red limit
        (5.5 um) R is continued as its median over 4.5-5.5 um; blueward of
        Husser's blue limit R = 1.

Stages (default: all available):
    python format_btsettl_husser_alpha0.py urls       # write Husser download list
    python format_btsettl_husser_alpha0.py bt         # stream BT archives -> cache
    python format_btsettl_husser_alpha0.py husser     # read downloaded Husser -> cache
    python format_btsettl_husser_alpha0.py build      # correct, grid, write, validate
    python format_btsettl_husser_alpha0.py build --no-husser   # preview without alpha
                                       # correction (writes to BT-Settl/preview_uncorrected/)

Disk: the BT .tgz archives (2.4-3.1 GB each) are read as streams, one member at
a time, and never extracted. Only resampled spectra (~80 MB per metallicity)
are cached, in --cache (default ~/.cache/fsps_semiempirical, outside Dropbox).

Run with the jwst_env2 conda env (spectres is used only to validate the rebinning).
"""
import os
import re
import io
import sys
import glob
import json
import time
import tarfile
import gzip
import argparse
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d, median_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# ---------------------------------------------------------------------------
# Paths and settings
# ---------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))           # .../SPECTRA
SPS_HOME = os.path.abspath(os.path.join(HERE, '..'))
BT_DIR = os.path.expanduser('~/Dropbox/Astrophysics/stellar_templates/BT-Settl')
OUT_DIR = os.path.join(SPS_HOME, 'SPECTRA', 'BT-Settl')
HUSSER_URL = ('https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/'
              'PHOENIX-ACES-AGSS-COND-2011')
HUSSER_WAVE_URL = ('https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/'
                   'WAVE_PHOENIX-ACES-AGSS-COND-2011.fits')

LOGZ_OUT = [-2.0, -1.5, -1.0, -0.5, 0.0, 0.3, 0.5]          # output metallicities
ZTAG = {-2.0: '-2', -1.5: '-1.5', -1.0: '-1', -0.5: '-0.5', 0.0: '+0', 0.3: '+0.3', 0.5: '+0.5'}
ZSUN_BT = 0.0134            # Asplund et al. (2009), as in format_btsettl.ipynb
# Husser sets to download: [M/H] -> alpha of the BT grid there (verified at run time)
HUSSER_ALPHA_FOR_Z = {-0.5: 0.2, -1.0: 0.4, -1.5: 0.4, -2.0: 0.4}
# Husser alpha-varied grid: Teff 3500-8000 K expected; download that range
HUSSER_TEFFS = list(range(3500, 7001, 100)) + list(range(7200, 8001, 200))
HUSSER_LOGGS = [x / 2 for x in range(0, 13)]                 # 0.0 .. 6.0
RATIO_CLIP = (0.05, 20.)
RATIO_IR_WINDOW = (45000., 55000.)                           # A, for the > 5.5 um continuation
# Above the hottest Husser alpha node (8000 K) the ratio is NOT held: ln R is faded
# linearly in log Teff to 0 at HOT_TAPER_END. Holding the 8000 K ratio over-corrects
# hotter stars, whose alpha sensitivity is much weaker and whose lines (Mg II 2800,
# Si, C) are narrower -- the 8000 K line wings then imprint spurious NUV bumps.
# Closure test vs genuine BT alpha=0 at [M/H]=-0.5 (logg 4-4.5, 1800-3300 A):
# held ratio is worse than no correction from ~9200 K up (11 kK: 1.1% vs 0.4% rms),
# while the taper is as good or better than both at every Teff.
HOT_TAPER_END = 10000.
C_ANG = 299792458e10
SIGMA_SB = 5.670374e-5

BT_RX = re.compile(r'lte([0-9.]+)([-+]\d\.\d)([-+]\d\.\d)a?([-+]\d\.\d)?\.(BT-[A-Za-z]+)\.')


# ---------------------------------------------------------------------------
# Wavelength grid, air->vac, rebinning
# ---------------------------------------------------------------------------
def make_wavelength_grid():
    """Grid of format_btsettl.ipynb (0.9 A optical), with the w_5/w_6 overlap fixed and, since 2026-12, the
    far UV 900-1680 A on the constant-R grid of semilib.resolution.fuv_grid() (R = 6500 at 2.5 px per FWHM,
    0.055-0.103 A steps; the raw SVO spectra are sampled at <= 0.11 A there), shared with the semi-empirical
    library and the hot-star grids."""
    sys.path.insert(0, HERE)
    from semilib.resolution import fuv_grid, FUV_LO, FUV_HI
    from semilib import husser_ir as H
    w_1 = 90. * 1.05**np.arange(0, int(np.log(800 / 90) / np.log(1.05)))
    w_2 = np.concatenate([np.arange(800., FUV_LO, 0.2), fuv_grid(), np.arange(FUV_HI, 1800., 0.2)])
    w_3 = np.arange(1800., 3500., 0.5)
    w_4 = np.arange(3500., 7400., 0.9)
    # 7400 A - 5.5 um: the 50 km/s log grid of the semi-empirical library (sigma 60 km/s there; the raw SVO
    # spectra are sampled at 2-4 km/s). Before 2026-12: 2 A to 1 um, then 5% steps (no NIR lines at all)
    n = int(np.log(H.IR_HI / 7400.) / np.log1p(H.DV_OUT / 299792.458)) + 1
    w_5 = 7400. * np.exp(np.arange(n) * np.log1p(H.DV_OUT / 299792.458))
    w_5 = w_5[w_5 <= H.IR_HI]
    w_6 = w_5[-1] * 1.05**np.arange(1, int(np.log(9.99e6 / w_5[-1]) / np.log(1.05)))
    w = np.concatenate((w_1, w_2, w_3, w_4, w_5, w_6))
    assert np.all(np.diff(w) > 0), 'wavelength grid not strictly increasing'
    return w


def airtovac(wavelength):
    """As in format_btsettl.ipynb (VALD formula); lambda < 2000 A left unchanged."""
    s = 1e4 / wavelength
    n = 1 + 0.00008336624212083 + 0.02408926869968 / (130.1065924522 - s**2) \
        + 0.0001599740894897 / (38.92568793293 - s**2)
    n = np.where(wavelength < 2000., 1.0, n)
    return wavelength * n


def bin_edges(w):
    e = np.empty(len(w) + 1)
    e[1:-1] = 0.5 * (w[1:] + w[:-1])
    e[0] = w[0] - 0.5 * (w[1] - w[0])
    e[-1] = w[-1] + 0.5 * (w[-1] - w[-2])
    return e


def rebin(win, fin, wout):
    """Flux-conserving resampling (same bin convention as spectres): integral of
    the piecewise-constant input over each output bin / bin width. Output bins
    not fully covered by the input are set to 0 (spectres fill=0)."""
    ein, eout = bin_edges(win), bin_edges(wout)
    C = np.concatenate([[0.], np.cumsum(fin * np.diff(ein))])
    out = np.diff(np.interp(eout, ein, C)) / np.diff(eout)
    out[(eout[:-1] < ein[0]) | (eout[1:] > ein[-1])] = 0.
    return out


# ---------------------------------------------------------------------------
# FSPS grids and MILES
# ---------------------------------------------------------------------------
def miles_grid(d):
    """(logt, logg) grid of the FSPS MILES library in directory d: FSPS >= 4
    stores it as MILES/logt.dat, logg.dat; older trees used BaSeL3.1/basel_*.dat."""
    for lt_f, lg_f in [(os.path.join(d, 'logt.dat'), os.path.join(d, 'logg.dat')),
                       (os.path.join(d, '..', 'BaSeL3.1', 'basel_logt.dat'),
                        os.path.join(d, '..', 'BaSeL3.1', 'basel_logg.dat'))]:
        if os.path.exists(lt_f):
            return np.loadtxt(lt_f), np.loadtxt(lg_f)
    raise FileNotFoundError(f'no MILES logt/logg grid found for {d}')


def load_miles():
    """FSPS default MILES library (with BaSeL outside 3525-7400 A), on its own
    (logt, logg) grid, in FSPS units. Returns wave, {[M/H]: cube (logg, logt, wave)},
    sigma_res (km/s), logt grid, logg grid.
    [M/H] uses Z_sun = 0.019 (the Padova-era normalisation of the MILES zlegend)."""
    d = os.path.join(SPS_HOME, 'SPECTRA/MILES')
    if not os.path.exists(os.path.join(d, 'miles.lambda')):
        d = os.path.expanduser('~/fsps_original/SPECTRA/MILES')
    w = np.loadtxt(os.path.join(d, 'miles.lambda'))
    res = np.loadtxt(os.path.join(d, 'miles.res'))
    lt, lg = miles_grid(d)
    cubes = {}
    for z in np.loadtxt(os.path.join(d, 'zlegend.dat')):
        a = np.fromfile(os.path.join(d, f'imiles_z{z:.4f}.spectra.bin'), dtype=np.float32)
        cubes[np.log10(z / 0.019)] = a.reshape(len(lg), len(lt), len(w))
    return w, cubes, res, lt, lg


# ---------------------------------------------------------------------------
# Stage: BT archives -> cache (streaming, never extracted)
# ---------------------------------------------------------------------------
def parse_bt_header(raw):
    hdr = {}
    for line in raw[:2000].decode('ascii', 'replace').splitlines():
        if not line.startswith('#'):
            break
        m = re.match(r'#\s*(teff|logg|meta|alpha)\s*=\s*([-+0-9.eE]+)', line)
        if m:
            hdr[m.group(1)] = float(m.group(2))
    return hdr


def stage_bt(cache, wave, zs=None):
    os.makedirs(cache, exist_ok=True)
    for logz in (zs or LOGZ_OUT):
        out = os.path.join(cache, f'bt_z{ZTAG[logz]}.npz')
        if os.path.exists(out):
            print(f'[bt] {out} exists, skipping')
            continue
        arch = os.path.join(BT_DIR, f'btsettl_z{ZTAG[logz]}.tgz')
        print(f'[bt] streaming {arch}', flush=True)
        flux, teff, logg, alpha, model, bol_native, bol_rebin, hdr_bad = [], [], [], [], [], [], [], []
        nonmono = 0
        t0 = time.time()
        with tarfile.open(arch, mode='r|gz') as tf:          # sequential stream
            for mem in tf:
                if not mem.isfile():
                    continue
                m = BT_RX.search(os.path.basename(mem.name))
                if m is None:
                    continue
                T, g, z = float(m.group(1)) * 100, -float(m.group(2)), float(m.group(3))
                a = float(m.group(4)) if m.group(4) else 0.0
                raw = tf.extractfile(mem).read()             # in memory only
                h = parse_bt_header(raw)
                ok = (abs(h.get('teff', -1) - T) < 0.5 and abs(h.get('logg', -99) - g) < 1e-6
                      and abs(h.get('meta', -99) - z) < 1e-6 and abs(h.get('alpha', 0.0) - a) < 1e-6
                      and abs(z - logz) < 1e-6)
                if not ok:
                    hdr_bad.append((mem.name, h))
                d = pd.read_csv(io.BytesIO(raw), sep=r'\s+', comment='#', header=None,
                                dtype=np.float64, engine='c').to_numpy()
                del raw
                wl, fl = d[:, 0], d[:, 1]
                keep = wl > 0
                wl, fl = wl[keep], fl[keep]
                if np.any(np.diff(wl) <= 0):
                    # SVO prints wavelengths at limited precision, so distinct
                    # adjacent samples can share a printed value (~19k per file,
                    # with very different fluxes in line cores). Average them:
                    # they are within the print precision of each other.
                    nonmono += 1
                    o = np.argsort(wl, kind='stable')
                    wl, fl = wl[o], fl[o]
                    wl, inv, cnt = np.unique(wl, return_inverse=True, return_counts=True)
                    fl = np.bincount(inv, weights=fl) / cnt
                wv = airtovac(wl)
                o = np.argsort(wv)
                wv, fl = wv[o], fl[o]
                fr = rebin(wv, fl, wave)
                bol_native.append(np.trapz(fl, wl) / (SIGMA_SB * T**4))
                bol_rebin.append(np.trapz(fr, wave) / (SIGMA_SB * T**4))
                flux.append(fr.astype(np.float32))
                teff.append(T); logg.append(g); alpha.append(a); model.append(m.group(5))
        np.savez(out, flux=np.array(flux), teff=np.array(teff), logg=np.array(logg),
                 alpha=np.array(alpha), model=np.array(model), wave=wave,
                 bol_native=np.array(bol_native), bol_rebin=np.array(bol_rebin),
                 hdr_bad=json.dumps([(n, h) for n, h in hdr_bad]), nonmono=nonmono)
        print(f'[bt] {len(teff)} spectra in {time.time()-t0:.0f} s; header mismatches '
              f'{len(hdr_bad)}, files with repeated printed wavelengths (averaged) {nonmono} -> {out}',
              flush=True)


def load_bt(cache, logz):
    d = np.load(os.path.join(cache, f'bt_z{ZTAG[logz]}.npz'), allow_pickle=False)
    return {k: d[k] for k in d.files}


def main_alpha(bt):
    """alpha of the full (all-logg) BT set at this metallicity."""
    vals, counts = np.unique(bt['alpha'][bt['model'] == 'BT-NextGen'], return_counts=True)
    return float(vals[np.argmax(counts)])


# ---------------------------------------------------------------------------
# Stage: Husser
# ---------------------------------------------------------------------------
def husser_dirname(z, a):
    zs = f'{z:+.1f}'.replace('+0.0', '-0.0')
    return f'Z{zs}' + (f'.Alpha={a:+.2f}' if a != 0 else '')


def husser_fname(T, g, z, a):
    zs = f'{z:+.1f}'.replace('+0.0', '-0.0')
    al = f'.Alpha={a:+.2f}' if a != 0 else ''
    return f'lte{T:05d}-{g:.2f}{zs}{al}.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits'


def stage_urls(husser_dir):
    lines = [HUSSER_WAVE_URL]
    for z, a_bt in HUSSER_ALPHA_FOR_Z.items():
        for a in (0.0, a_bt):
            for T in HUSSER_TEFFS:
                for g in HUSSER_LOGGS:
                    lines.append(f'{HUSSER_URL}/{husser_dirname(z, a)}/{husser_fname(T, g, z, a)}')
    fn = os.path.join(HERE, 'husser_hires_urls.txt')
    open(fn, 'w').write('\n'.join(lines) + '\n')
    print(f'[urls] {len(lines)} URLs -> {fn}')
    print('  Some (Teff, logg) combinations do not exist on the server; those 404s are expected.')
    print('  Download (resumable, keeps the server directory layout under --husser-dir):')
    print(f'    mkdir -p {husser_dir} && cd {husser_dir} && \\\n'
          f'    wget -nc -x -nH --cut-dirs=3 -i {fn}')


def stage_husser(cache, wave, husser_dir):
    wf = os.path.join(husser_dir, 'WAVE_PHOENIX-ACES-AGSS-COND-2011.fits')
    if not os.path.exists(wf):
        print(f'[husser] {wf} not found -- download first (stage "urls")')
        return False
    wh = fits.getdata(wf).astype(np.float64)                 # vacuum, A
    assert np.all(np.diff(wh) > 0)
    os.makedirs(cache, exist_ok=True)
    for z, a_bt in HUSSER_ALPHA_FOR_Z.items():
        for a in (0.0, a_bt):
            out = os.path.join(cache, f'husser_z{z:+.1f}_a{a:+.2f}.npz')
            if os.path.exists(out):
                print(f'[husser] {out} exists, skipping')
                continue
            files = sorted(glob.glob(os.path.join(husser_dir, husser_dirname(z, a), '*.fits')))
            flux, teff, logg, bad = [], [], [], []
            for f in files:
                with fits.open(f) as h:
                    hd, data = h[0].header, h[0].data.astype(np.float64)
                T, g = hd['PHXTEFF'], hd['PHXLOGG']
                ok = (abs(hd['PHXM_H'] - z) < 1e-6 and abs(hd.get('PHXALPHA', 0.0) - a) < 1e-6
                      and len(data) == len(wh))
                if not ok:
                    bad.append(os.path.basename(f))
                    continue
                flux.append(rebin(wh, data * 1e-8, wave).astype(np.float32))   # /cm -> /A
                teff.append(T); logg.append(g)
            np.savez(out, flux=np.array(flux), teff=np.array(teff), logg=np.array(logg),
                     wmin=wh[0], wmax=wh[-1], bad=np.array(bad))
            print(f'[husser] [M/H]={z:+.1f} alpha={a:+.2f}: {len(teff)} spectra '
                  f'({len(bad)} rejected) -> {out}', flush=True)
    return True


def load_husser(cache, z, a):
    fn = os.path.join(cache, f'husser_z{z:+.1f}_a{a:+.2f}.npz')
    if not os.path.exists(fn):
        return None
    d = np.load(fn)
    return {k: d[k] for k in d.files}


# ---------------------------------------------------------------------------
# Alpha correction
# ---------------------------------------------------------------------------
class AlphaRatio:
    """R(lam) = H(alpha=0)/H(alpha=a) on the Husser nodes present in both sets,
    evaluated at any (Teff, logg) by bilinear interpolation in (log Teff, logg)
    with the edge held at the cool Teff end and in logg (per Teff column); on the
    hot side ln R fades to 0 between the hottest node and HOT_TAPER_END."""

    def __init__(self, h0, ha, wave):
        k0 = {(int(round(t)), round(float(g), 2)): i for i, (t, g) in enumerate(zip(h0['teff'], h0['logg']))}
        ka = {(int(round(t)), round(float(g), 2)): i for i, (t, g) in enumerate(zip(ha['teff'], ha['logg']))}
        self.nodes = {}
        nclip, ntot = 0, 0
        ir = (wave >= RATIO_IR_WINDOW[0]) & (wave <= RATIO_IR_WINDOW[1])
        blue = wave < float(h0['wmin']) * 1.001
        red = wave > float(h0['wmax']) * 0.999
        for key in sorted(set(k0) & set(ka)):
            f0 = h0['flux'][k0[key]].astype(np.float64)
            fa = ha['flux'][ka[key]].astype(np.float64)
            thr = 1e-12 * max(f0.max(), fa.max())
            valid = (f0 > thr) & (fa > thr) & ~blue & ~red
            R = np.ones_like(f0)
            R[valid] = f0[valid] / fa[valid]
            nclip += np.sum((R < RATIO_CLIP[0]) | (R > RATIO_CLIP[1])); ntot += valid.sum()
            R = np.clip(R, *RATIO_CLIP)
            R[red] = np.median(R[ir & valid]) if np.any(ir & valid) else 1.0
            self.nodes[key] = R
        self.clip_frac = nclip / max(ntot, 1)
        self.teffs = np.array(sorted({k[0] for k in self.nodes}))
        self.loggs_at = {T: np.array(sorted(k[1] for k in self.nodes if k[0] == T)) for T in self.teffs}

    def _at_column(self, T, g):
        gs = self.loggs_at[T]
        gc = float(np.clip(g, gs[0], gs[-1]))
        j = np.searchsorted(gs, gc)
        if j < len(gs) and abs(gs[j] - gc) < 1e-6:
            return self.nodes[(T, round(float(gs[j]), 2))], gc != g, gs[j] == g
        lo, hi = gs[j - 1], gs[j]
        w = (gc - lo) / (hi - lo)
        return ((1 - w) * self.nodes[(T, round(float(lo), 2))] + w * self.nodes[(T, round(float(hi), 2))],
                gc != g, False)

    def __call__(self, T, g):
        """Returns R, mode ('exact' | 'interp' | 'T-held' | 'g-held' | 'Tg-held')."""
        Tc = float(np.clip(T, self.teffs[0], self.teffs[-1]))
        j = np.searchsorted(self.teffs, Tc)
        if j < len(self.teffs) and self.teffs[j] == Tc:
            R, gheld, exact = self._at_column(int(Tc), g)
        else:
            lo, hi = self.teffs[j - 1], self.teffs[j]
            w = (np.log10(Tc) - np.log10(lo)) / (np.log10(hi) - np.log10(lo))
            Rl, gl, _ = self._at_column(int(lo), g)
            Rh, gh, _ = self._at_column(int(hi), g)
            R, gheld, exact = (1 - w) * Rl + w * Rh, (gl or gh), False
        theld = Tc != T
        mode = ('Tg-held' if theld and gheld else 'T-held' if theld else 'g-held' if gheld
                else 'exact' if exact else 'interp')
        if T > self.teffs[-1]:
            # hot side: fade ln R to zero (see HOT_TAPER_END)
            w = np.clip((np.log10(T) - np.log10(self.teffs[-1]))
                        / (np.log10(HOT_TAPER_END) - np.log10(self.teffs[-1])), 0., 1.)
            if w >= 1:
                return np.ones_like(R), 'hot-off'
            R = np.exp((1 - w) * np.log(R))
            mode = 'T-taper'
        return R, mode


# ---------------------------------------------------------------------------
# Output grid: the native BT (log Teff, logg) nodes, no interpolation
# ---------------------------------------------------------------------------
def native_grid(info):
    """Union over metallicity of the Teff and logg values of the stars that are
    written out. Returns (logt, logg), both strictly increasing."""
    T = np.unique(np.concatenate([d['T'][d['good']] for d in info.values()]))
    G = np.unique(np.round(np.concatenate([d['G'][d['good']] for d in info.values()]), 3))
    return np.log10(T), G


def place_on_grid(flux, T, G, logt_grid, logg_grid):
    """Put each star on its own (Teff, logg) node. Returns cube (wave, nlogt, nlogg),
    float32, zero where there is no model."""
    it = np.searchsorted(logt_grid, np.log10(T))
    ig = np.searchsorted(logg_grid, np.round(G, 3))
    assert np.allclose(logt_grid[it], np.log10(T)) and np.allclose(logg_grid[ig], G), 'star off the grid'
    assert len(set(zip(it, ig))) == len(it), 'two stars on one (Teff, logg) node'
    out = np.zeros((flux.shape[1], len(logt_grid), len(logg_grid)), dtype=np.float32)
    out[:, it, ig] = flux.T
    return out


def miles_at(cube_m, lt_m, lg_m, logt, logg):
    """FSPS MILES spectrum at (logt, logg): bilinear in (logt, logg) on the MILES
    grid (as FSPS getspec does); nearest filled corner if a corner is empty."""
    i = int(np.clip(np.searchsorted(lt_m, logt) - 1, 0, len(lt_m) - 2))
    j = int(np.clip(np.searchsorted(lg_m, logg) - 1, 0, len(lg_m) - 2))
    t = np.clip((logt - lt_m[i]) / (lt_m[i + 1] - lt_m[i]), 0, 1)
    u = np.clip((logg - lg_m[j]) / (lg_m[j + 1] - lg_m[j]), 0, 1)
    corners = [(i, j, (1 - t) * (1 - u)), (i + 1, j, t * (1 - u)), (i, j + 1, (1 - t) * u), (i + 1, j + 1, t * u)]
    specs = [cube_m[jj, ii] for ii, jj, _ in corners]
    if all(np.any(f > 0) for f in specs):
        return sum(w * f for (_, _, w), f in zip(corners, specs))
    filled = [(w, f) for (_, _, w), f in zip(corners, specs) if np.any(f > 0)]
    return max(filled, key=lambda x: x[0])[1] if filled else np.zeros(cube_m.shape[-1])


# ---------------------------------------------------------------------------
# Validation helpers
# ---------------------------------------------------------------------------
def contnorm(y, n=301):
    return y / median_filter(y, n, mode='nearest') - 1


def xcorr_lag(wave, f, wm, fm, sig_res_kms, lo=4300., hi=7200.):
    """Lag (km/s) of spectrum f vs MILES fm, after smoothing f to MILES resolution."""
    g = np.arange(lo, hi, 0.25)
    sig = np.interp(g, wm, np.clip(sig_res_kms, 1, None)) / 2.998e5 * g / 0.25
    fi = np.interp(g, wave, f)
    fs = np.array([0.])  # placeholder for variable smoothing
    # variable-sigma smoothing by blocks (sigma varies slowly)
    fs = np.empty_like(fi)
    for b0 in range(0, len(g), 400):
        sl = slice(b0, b0 + 400)
        fs[sl] = gaussian_filter1d(fi, np.median(sig[sl]))[sl]
    a, b = contnorm(fs, 1201), contnorm(np.interp(g, wm, fm), 1201)
    lags = np.arange(-24, 25)
    cc = np.array([np.corrcoef(a[30:-30], np.roll(b, l)[30:-30])[0, 1] for l in lags])
    j = np.argmax(cc)
    if 0 < j < len(lags) - 1:
        y0, y1, y2 = cc[j - 1:j + 2]
        dj = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
    else:
        dj = 0.
    lag_px = lags[j] + dj
    return -lag_px * 0.25 / np.mean(g) * 2.998e5, cc[j]


def plot_rast(ax, x, y, **kw):
    ax.plot(x, y, rasterized=True, **kw)


# ---------------------------------------------------------------------------
# Stage: build
# ---------------------------------------------------------------------------
def stage_build(cache, wave, use_husser, all_template_pages=True, bolnorm=True):
    out_dir = OUT_DIR if use_husser else os.path.join(OUT_DIR, 'preview_uncorrected')
    val = os.path.join(out_dir, 'validation')
    os.makedirs(val, exist_ok=True)
    report = []
    log = lambda s: (print(s, flush=True), report.append(s))
    log(f'Build {time.strftime("%Y-%m-%d %H:%M")}  alpha correction: {use_husser}  '
        f'bolometric normalisation: {bolnorm}')
    log(f'wavelength grid: {len(wave)} points, {wave[0]:.1f}-{wave[-1]:.4g} A, strictly increasing: '
        f'{bool(np.all(np.diff(wave) > 0))}')

    wm, miles, miles_res, lt_m, lg_m = load_miles()
    miles_logz = np.array(sorted(miles))
    cubes_corr, cubes_unc, info = {}, {}, {}
    ratios = {}

    for logz in LOGZ_OUT:
        bt = load_bt(cache, logz)
        a_bt = main_alpha(bt)
        sel = (bt['alpha'] == a_bt) | (bt['model'] == 'BT-Settl')
        F = bt['flux'][sel].astype(np.float64)
        T, G = bt['teff'][sel], bt['logg'][sel]
        log(f'\n[M/H] = {logz:+.1f}: {len(bt["teff"])} BT spectra in archive; using alpha = {a_bt:+.1f} '
            f'({sel.sum()} stars incl. {int(np.sum(bt["model"][sel] == "BT-Settl"))} cloudy BT-Settl); '
            f'header mismatches {len(json.loads(str(bt["hdr_bad"])))}; '
            f'bolometric int(F)/sigmaT^4 native median {np.median(bt["bol_native"]):.4f} '
            f'[{np.percentile(bt["bol_native"], 1):.3f}, {np.percentile(bt["bol_native"], 99):.3f}], '
            f'after rebin median {np.median(bt["bol_rebin"] / bt["bol_native"]):.5f} of native')
        if logz in HUSSER_ALPHA_FOR_Z and abs(HUSSER_ALPHA_FOR_Z[logz] - a_bt) > 1e-6:
            log(f'  WARNING: expected BT alpha {HUSSER_ALPHA_FOR_Z[logz]} at [M/H]={logz}, found {a_bt}')
        modes = np.array(['none'] * len(T), dtype='<U8')
        Fc = F.copy()
        if use_husser and a_bt != 0:
            h0, ha = load_husser(cache, logz, 0.0), load_husser(cache, logz, a_bt)
            assert h0 is not None and ha is not None, f'Husser cache missing for [M/H]={logz}'
            AR = AlphaRatio(h0, ha, wave)
            ratios[logz] = (AR, a_bt)
            log(f'  Husser ratio nodes: {len(AR.nodes)}; Teff {AR.teffs[0]}-{AR.teffs[-1]} K; '
                f'ratio clipped at {RATIO_CLIP} in {AR.clip_frac*100:.3f}% of valid pixels')
            for k in range(len(T)):
                R, modes[k] = AR(T[k], G[k])
                Fc[k] *= R
            u, c = np.unique(modes, return_counts=True)
            log('  correction modes: ' + ', '.join(f'{a}={b}' for a, b in zip(u, c)))
        bolfac = np.ones(len(T))
        if bolnorm:
            # FSPS (getspec.f90) turns library flux into luminosity with
            # r^2 = L/(4 pi sigma T^4), i.e. it assumes int F dlam = sigma T^4.
            # PHOENIX spherical (low-g) models quote diluted flux (int F < sigma T^4
            # by up to ~60% at logg -0.5), so normalise every star. Done AFTER the
            # alpha correction so any bolometric offset carried by R is removed too.
            for arr in (Fc, F):
                integ = np.trapz(arr, wave, axis=1)
                fac = np.where(integ > 0, SIGMA_SB * T**4 / np.where(integ > 0, integ, 1), 1.)
                arr *= fac[:, None]
                if arr is Fc:
                    bolfac = fac
            log(f'  bolometric normalisation to sigma T^4: factor median {np.median(bolfac):.3f}, '
                f'range {bolfac.min():.3f}-{bolfac.max():.3f}; logg<=1 median {np.median(bolfac[G <= 1]):.3f}, '
                f'logg>=4 median {np.median(bolfac[G >= 4]):.3f}')
        good = Fc[:, np.argmin(np.abs(wave - 5000.))] > 0
        if (~good).any():
            log(f'  {int((~good).sum())} stars with zero flux at 5000 A left out (FSPS uses the 5000 A '
                f'flux to flag empty nodes): Teff {np.unique(T[~good]).astype(int).tolist()}')
        info[logz] = dict(T=T, G=G, modes=modes, good=good, a_bt=a_bt, bt=bt, Fc=Fc, F=F,
                          bolfac=bolfac)

    # ---- place every star on the native (log Teff, logg) grid ----
    logt_grid, logg_grid = native_grid(info)
    conv = (wave**2 / C_ANG / (4 * np.pi)).astype(np.float32)
    log(f'\noutput grid: {len(logt_grid)} Teff x {len(logg_grid)} logg nodes (native BT values, '
        f'union over [M/H]); Teff {10**logt_grid[0]:.0f}-{10**logt_grid[-1]:.0f} K, '
        f'logg {logg_grid[0]}-{logg_grid[-1]}  (NB: FSPS ndim_logt={len(logt_grid)}, ndim_logg={len(logg_grid)})')
    for logz in LOGZ_OUT:
        d = info[logz]; g = d['good']
        cube_c = place_on_grid(d['Fc'][g], d['T'][g], d['G'][g], logt_grid, logg_grid)
        cube_u = place_on_grid(d['F'][g], d['T'][g], d['G'][g], logt_grid, logg_grid)
        cube_c *= conv[:, None, None]
        cube_u *= conv[:, None, None]
        filled = cube_c[np.argmin(np.abs(wave - 5000.))] > 0
        # interior holes: empty nodes with filled nodes on both sides in Teff (same logg)
        holes = []
        for j in range(len(logg_grid)):
            f = np.where(filled[:, j])[0]
            if len(f):
                holes += [(10**logt_grid[i], logg_grid[j]) for i in range(f[0], f[-1] + 1) if not filled[i, j]]
        nnf = int(np.sum(~np.isfinite(cube_c))); nneg = int(np.sum(cube_c < 0))
        log(f'  [M/H] = {logz:+.1f}: {int(filled.sum())} of {filled.size} nodes filled; interior holes '
            f'(empty between filled Teff nodes at fixed logg; FSPS falls back to a neighbouring node there): '
            f'{len(holes)}' + (f' {[(int(a), b) for a, b in holes[:12]]}' + (' ...' if len(holes) > 12 else '') if holes else '')
            + f'; non-finite {nnf}, negative {nneg}')
        assert nnf == 0 and nneg == 0, 'non-finite or negative output values'
        cubes_corr[logz], cubes_unc[logz] = cube_c, cube_u
        d['filled'] = filled

    # ---- write FSPS files ----
    for logz in LOGZ_OUT:
        z = 10**logz * ZSUN_BT
        fn = os.path.join(out_dir, f'btsettl_z{z:.4f}.spectra.bin')
        # full float32 precision (the library files are distributed as release assets, not in git);
        # deterministic gzip so that a rebuild with identical inputs gives identical files
        out32 = cubes_corr[logz].astype(np.float32).T
        out32.tofile(fn)
        back = np.fromfile(fn, dtype=np.float32).reshape(cubes_corr[logz].shape, order='F')
        same = np.array_equal(back, out32.T)
        with open(fn, 'rb') as fi, gzip.GzipFile(fn + '.gz', 'wb', compresslevel=6, mtime=0) as fo:
            fo.write(fi.read())
        os.remove(fn)
        log(f'wrote {os.path.basename(fn)}.gz (deterministic gzip); read-back identical: {same}')
    np.savetxt(os.path.join(out_dir, 'btsettl.lambda'), wave, fmt='%12.4f')
    np.savetxt(os.path.join(out_dir, 'zlegend.dat'), 10**np.array(LOGZ_OUT) * ZSUN_BT, fmt='%6.4f')
    np.savetxt(os.path.join(out_dir, 'btsettl.res'), np.full(len(wave), -0.0), fmt='%.1f')
    np.savetxt(os.path.join(out_dir, 'logt.dat'), logt_grid, fmt='%.6f')
    np.savetxt(os.path.join(out_dir, 'logg.dat'), logg_grid, fmt='%.2f')
    log(f'wrote logt.dat ({len(logt_grid)}) and logg.dat ({len(logg_grid)})')
    rt = np.loadtxt(os.path.join(out_dir, 'btsettl.lambda'))
    log(f'btsettl.lambda: {len(rt)} lines, max |written - grid| = {np.max(np.abs(rt - wave)):.2e} A '
        f'(NB: FSPS nspec for this library must equal {len(wave)})')

    # ---- validation ----
    v_rebin(wave, cache, val, log)
    v_coverage(info, ratios, logt_grid, logg_grid, cubes_corr, wave, val, use_husser)
    v_bolometric(info, val)
    v_airvac(info, wave, wm, miles, miles_logz, miles_res, lt_m, lg_m, val, log)
    if use_husser:
        v_ratios(ratios, wave, val)
        v_closure(cache, ratios, wave, val, log)
    v_interp(cubes_corr, logt_grid, logg_grid, wave, val, log)
    v_templates(cubes_corr, cubes_unc, wave, wm, miles, miles_logz, miles_res, lt_m, lg_m,
                logt_grid, logg_grid, val, use_husser, all_template_pages)
    open(os.path.join(val, 'validation_report.txt'), 'w').write('\n'.join(report) + '\n')
    print(f'\nvalidation in {val}')


# ---------------------------------------------------------------------------
# Validation plots
# ---------------------------------------------------------------------------
def v_rebin(wave, cache, val, log):
    """Rebinning vs spectres on a few BT spectra (raw files re-streamed? no: use a
    synthetic high-res spectrum with sharp lines + a Planck continuum)."""
    try:
        import spectres
    except ImportError:
        log('spectres not available: rebin check skipped')
        return
    win = np.arange(3000., 12000., 0.02)
    rng = np.random.default_rng(1)
    f = 1 / win**5 / (np.exp(1.4388e8 / (win * 5000.)) - 1)
    for c in rng.uniform(3100, 11900, 400):
        f *= 1 - 0.6 * np.exp(-0.5 * ((win - c) / 0.15)**2)
    wo = wave[(wave > 3100) & (wave < 11800)]
    a = rebin(win, f, wo)
    b = spectres.spectres(wo, win, f, fill=0., verbose=False)
    rel = np.max(np.abs(a - b) / np.abs(b).max())
    flux_cons = np.trapz(a, wo) / np.trapz(f[(win > wo[0]) & (win < wo[-1])], win[(win > wo[0]) & (win < wo[-1])])
    log(f'rebin check vs spectres (synthetic line spectrum, 3100-11800 A): max |diff|/max = {rel:.2e}; '
        f'flux ratio after/before = {flux_cons:.6f}')


def v_coverage(info, ratios, logt_fsps, logg_fsps, cubes, wave, val, use_husser):
    # logt_fsps/logg_fsps here = the output (native BT) grid
    i5 = np.argmin(np.abs(wave - 5000.))
    with PdfPages(os.path.join(val, 'grid_coverage.pdf')) as pdf:
        for logz, d in info.items():
            fig, axs = plt.subplots(1, 2, figsize=(15, 6.5), sharey=True)
            bt = d['bt']
            for ax in axs:
                LT, LG = np.meshgrid(logt_fsps, logg_fsps, indexing='ij')
                ax.plot(LT.ravel(), LG.ravel(), '.', color='0.85', ms=3, label='output grid (all nodes)')
                filled = cubes[logz][i5] > 0
                ax.plot(LT[filled], LG[filled], 's', mfc='none', mec='k', ms=6, mew=0.7,
                        label=f'output grid, filled ({filled.sum()})')
                ax.invert_xaxis(); ax.invert_yaxis()
                ax.set_xlabel('log Teff')
            # left: original sampling
            ax = axs[0]
            for a in np.unique(bt['alpha']):
                m = (bt['alpha'] == a) & (bt['model'] == 'BT-NextGen')
                big = a == d['a_bt']
                ax.plot(np.log10(bt['teff'][m]), bt['logg'][m], 'o' if big else 'x', ms=4 if big else 6,
                        alpha=0.8, label=f'BT-NextGen alpha={a:+.1f} ({m.sum()})' + (' [used]' if big else ''))
            m = bt['model'] == 'BT-Settl'
            if m.any():
                ax.plot(np.log10(bt['teff'][m]), bt['logg'][m], 'v', ms=4, label=f'BT-Settl cloudy ({m.sum()})')
            if logz in ratios:
                AR, a = ratios[logz]
                kt = np.array([k[0] for k in AR.nodes]); kg = np.array([k[1] for k in AR.nodes])
                ax.plot(np.log10(kt), kg, '+', color='m', ms=9, mew=1.2,
                        label=f'Husser nodes with alpha=0 and {a:+.1f} ({len(kt)})')
                ax.axvspan(np.log10(AR.teffs[0]), np.log10(AR.teffs[-1]), color='m', alpha=0.06)
            ax.set_ylabel('log g')
            ax.set_title(f'[M/H] = {logz:+.1f}: original sampling')
            ax.legend(fontsize=7, loc='lower left')
            # right: correction mode per used BT star
            ax = axs[1]
            for mode, c in [('exact', 'g'), ('interp', 'c'), ('T-held', 'orange'), ('g-held', 'b'),
                            ('Tg-held', 'r'), ('T-taper', 'y'), ('hot-off', 'k'), ('none', '0.5')]:
                m = d['modes'] == mode
                if m.any():
                    ax.plot(np.log10(d['T'][m]), d['G'][m], 'o', color=c, ms=4, label=f'{mode} ({m.sum()})')
            ax.set_title('BT stars used, by alpha-correction mode' if use_husser else 'BT stars used (no alpha correction)')
            ax.legend(fontsize=7, loc='lower left')
            for ax in axs:
                ax.set_xlim(np.log10(75000), np.log10(350)); ax.set_ylim(6.6, -1.2)
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
            # zoom on cool stars
            fig, ax = plt.subplots(figsize=(9, 6.5))
            ax.plot(*[a.ravel() for a in np.meshgrid(logt_fsps, logg_fsps, indexing='ij')], '.', color='0.85', ms=3)
            ax.plot(LT[filled], LG[filled], 's', mfc='none', mec='k', ms=7, mew=0.7, label='output grid, filled')
            ax.plot(np.log10(d['T']), d['G'], 'o', ms=4, label='BT used')
            if logz in ratios:
                ax.plot(np.log10(kt), kg, '+', color='m', ms=10, mew=1.2, label='Husser alpha pair')
            ax.set_xlim(np.log10(12500), np.log10(1900)); ax.set_ylim(6.3, -1.2)
            ax.set_xlabel('log Teff'); ax.set_ylabel('log g'); ax.legend(fontsize=8)
            ax.set_title(f'[M/H] = {logz:+.1f}: cool-star zoom')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


def v_bolometric(info, val):
    fig, axs = plt.subplots(2, 4, figsize=(18, 8), sharex=True, sharey=True)
    for ax, (logz, d) in zip(axs.flat, info.items()):
        bt = d['bt']
        sc = ax.scatter(bt['teff'], bt['bol_native'], c=bt['logg'], s=6, cmap='viridis')
        ax.axhline(1, color='k', lw=0.5)
        ax.set_xscale('log'); ax.set_title(f'[M/H] = {logz:+.1f}')
    axs.flat[-1].axis('off')
    for ax in axs[:, 0]:
        ax.set_ylabel(r'$\int F_\lambda d\lambda / \sigma T^4$ (native)')
    for ax in axs[-1]:
        ax.set_xlabel('Teff (K)')
    fig.colorbar(sc, ax=axs, label='log g')
    fig.suptitle('Native BT files: int F dlam / sigma Teff^4 (low-g spherical models are diluted; '
                 'unless --no-bolnorm every star is rescaled to 1 before gridding, as FSPS assumes)')
    fig.savefig(os.path.join(val, 'bolometric_check.pdf'), bbox_inches='tight'); plt.close(fig)


def nearest_miles(miles_logz, logz):
    return miles_logz[np.argmin(np.abs(miles_logz - logz))]


def v_airvac(info, wave, wm, miles, miles_logz, miles_res, lt_m, lg_m, val, log):
    """Wavelength-scale check: native BT stars (after air->vac) vs MILES at the
    star's (Teff, logg) (bilinear on the MILES grid) and nearest [M/H]."""
    probes = [(5750, 4.5), (5000, 3.0), (4500, 2.0), (4000, 1.5), (6500, 4.0)]
    rows = []
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for logz, d in info.items():
        mz = nearest_miles(miles_logz, logz)
        for Tp, gp in probes:
            k = np.argmin(np.abs(np.log10(d['T']) - np.log10(Tp)) * 10 + np.abs(d['G'] - gp))
            fm = miles_at(miles[mz], lt_m, lg_m, np.log10(d['T'][k]), d['G'][k])
            if not np.any(fm > 0):
                continue
            v, cc = xcorr_lag(wave, d['F'][k], wm, fm, miles_res)
            rows.append((logz, d['T'][k], d['G'][k], v, cc))
    rows = np.array(rows)
    if len(rows):
        sc = ax.scatter(rows[:, 1], rows[:, 3], c=rows[:, 0], cmap='coolwarm', s=25)
        fig.colorbar(sc, label='[M/H]')
        ax.axhline(0, color='k', lw=0.5)
        ax.set_xlabel('Teff (K)'); ax.set_ylabel('velocity offset BT - MILES (km/s)')
        ax.set_title(f'air->vac check (4300-7200 A): median {np.median(rows[:, 3]):+.1f} km/s, '
                     f'median xcorr {np.median(rows[:, 4]):.3f}')
        log(f'\nair->vac check vs MILES: offset median {np.median(rows[:, 3]):+.1f} km/s '
            f'(range {rows[:, 3].min():+.1f} .. {rows[:, 3].max():+.1f}); an air/vac error would be ~ -83 km/s')
    fig.savefig(os.path.join(val, 'airvac_check.pdf'), bbox_inches='tight'); plt.close(fig)


REP_NODES = [(3500, 0.5), (3750, 1.0), (4000, 1.5), (4500, 2.0), (5000, 3.0), (5750, 4.5),
             (4500, 4.5), (3500, 5.0), (6500, 4.0), (8000, 4.0)]


def v_ratios(ratios, wave, val):
    bands = {'Mg b 5150-5200': (5150, 5200), 'Fe 5250-5350': (5250, 5350), 'NUV 2000-3000': (2000, 3000),
             'V 5000-6000': (5000, 6000), 'CaT 8480-8680': (8480, 8680), 'K 20000-24000': (20000, 24000)}
    with PdfPages(os.path.join(val, 'alpha_ratios.pdf')) as pdf:
        for logz, (AR, a) in ratios.items():
            fig, axs = plt.subplots(3, 1, figsize=(13, 11))
            for (T, g) in REP_NODES:
                R, mode = AR(T, g)
                lab = f'{T} K, logg {g} ({mode})'
                plot_rast(axs[0], wave, R, lw=0.5, label=lab)
                m = (wave > 3500) & (wave < 7430)
                plot_rast(axs[1], wave[m], R[m], lw=0.5)
                m = (wave > 1e4) & (wave < 1e5)
                plot_rast(axs[2], wave[m], R[m], lw=0.8, marker='.', ms=2)
            axs[0].set_xscale('log'); axs[0].set_xlim(900, 3e5)
            axs[0].set_title(f'[M/H] = {logz:+.1f}: R = H(alpha=0) / H(alpha={a:+.1f})  '
                             f'(held below {AR.teffs[0]} K; faded to 1 between {AR.teffs[-1]} and '
                             f'{HOT_TAPER_END:.0f} K)')
            axs[0].legend(fontsize=7, ncol=2)
            axs[1].set_title('optical (0.9 A grid)')
            axs[2].set_xscale('log'); axs[2].axvline(55000, color='k', ls='--', lw=0.8)
            axs[2].set_title('1-10 um: continuation beyond Husser red limit (dashed) = median over 4.5-5.5 um')
            for ax in axs:
                ax.axhline(1, color='k', lw=0.4); ax.set_ylabel('R')
            axs[2].set_xlabel('wavelength (A, vacuum)')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
            # band-averaged ratio over the Husser node plane
            fig, axs = plt.subplots(2, 3, figsize=(15, 8.5))
            kt = np.array([k[0] for k in AR.nodes]); kg = np.array([k[1] for k in AR.nodes])
            for ax, (name, (lo, hi)) in zip(axs.flat, bands.items()):
                m = (wave >= lo) & (wave <= hi)
                vals = np.array([np.mean(AR.nodes[k][m]) for k in AR.nodes])
                sc = ax.scatter(np.log10(kt), kg, c=vals, cmap='RdBu_r', s=30,
                                vmin=min(vals.min(), 2 - vals.max()), vmax=max(vals.max(), 2 - vals.min()))
                fig.colorbar(sc, ax=ax); ax.invert_xaxis(); ax.invert_yaxis()
                ax.set_title(f'{name}: mean R'); ax.set_xlabel('log Teff'); ax.set_ylabel('log g')
            fig.suptitle(f'[M/H] = {logz:+.1f}: band-averaged alpha correction on Husser nodes')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


def v_closure(cache, ratios, wave, val, log):
    """Independent test at [M/H] = -0.5, where BT itself provides alpha = 0 AND
    alpha = +0.2 for dwarfs (logg 4.0-4.5): corrected BT(+0.2) vs genuine BT(0).
    Checked in the optical (4000-7400 A, normalised) and in the UV (1800-3300 A,
    21-pixel smoothed, median-normalised), broken down by Teff range."""
    if -0.5 not in ratios:
        return
    bt = load_bt(cache, -0.5)
    AR, a = ratios[-0.5]
    key = lambda i: (int(bt['teff'][i]), float(bt['logg'][i]))
    i0 = {key(i): i for i in np.where((bt['alpha'] == 0) & (bt['model'] == 'BT-NextGen'))[0]}
    ia = {key(i): i for i in np.where((bt['alpha'] == a) & (bt['model'] == 'BT-NextGen'))[0]}
    common = sorted(set(i0) & set(ia))
    opt = (wave > 4000) & (wave < 7400)
    uv = (wave > 1800) & (wave < 3300)
    sm = lambda y: np.convolve(y, np.ones(21) / 21, 'same')

    def rms_uv(f, f0):
        r = np.log(np.clip(sm(f)[uv], 1e-300, None) / np.clip(sm(f0)[uv], 1e-300, None))
        return np.sqrt(np.mean((r - np.median(r))**2))
    res = []
    for k in common:
        f0 = bt['flux'][i0[k]].astype(float); fa = bt['flux'][ia[k]].astype(float)
        R, mode = AR(*k)
        n0 = f0[opt] / np.median(f0[opt]); na = fa[opt] / np.median(fa[opt]); nc = (fa * R)[opt] / np.median((fa * R)[opt])
        res.append((k[0], k[1], np.std(na / n0 - 1), np.std(nc / n0 - 1), rms_uv(fa, f0), rms_uv(fa * R, f0), mode))
    if not res:
        log('closure test: no common alpha=0 / alpha=+0.2 BT nodes at [M/H]=-0.5')
        return
    T = np.array([r[0] for r in res]); G = np.array([r[1] for r in res])
    before, after = np.array([r[2] for r in res]), np.array([r[3] for r in res])
    ubefore, uafter = np.array([r[4] for r in res]), np.array([r[5] for r in res])
    log(f'\nclosure test [M/H]=-0.5 (BT alpha=+0.2 corrected -> 0 vs genuine BT alpha=0, {len(res)} dwarfs; '
        f'medians of per-star rms, before -> after):')
    for lo, hi in [(0, 3500), (3500, 8001), (8001, HOT_TAPER_END), (HOT_TAPER_END, 1e9)]:
        m = (T >= lo) & (T < hi)
        if m.any():
            log(f'  Teff {lo:6.0f}-{min(hi, T.max()):6.0f} K ({m.sum():3d}): optical 4000-7400 '
                f'{np.median(before[m])*100:.2f}% -> {np.median(after[m])*100:.2f}%;  UV 1800-3300 (ln, smoothed) '
                f'{np.median(ubefore[m])*100:.2f}% -> {np.median(uafter[m])*100:.2f}%')
    with PdfPages(os.path.join(val, 'alpha_closure_test.pdf')) as pdf:
        fig, axs = plt.subplots(1, 2, figsize=(15, 5.5))
        for ax, b, af, ttl in [(axs[0], before, after, 'optical 4000-7400 A (normalised)'),
                               (axs[1], ubefore, uafter, 'UV 1800-3300 A (21-pix smoothed, ln)')]:
            for g, mk in [(4.0, 'o'), (4.5, 's')]:
                m = G == g
                ax.plot(T[m], b[m] * 100, mk, mfc='none', color='r', label=f'uncorrected, logg {g}')
                ax.plot(T[m], af[m] * 100, mk, color='g', ms=4, label=f'Husser-corrected, logg {g}')
            ax.axvspan(AR.teffs[-1], HOT_TAPER_END, color='y', alpha=0.15, label='hot-side taper')
            ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('Teff (K)')
            ax.set_ylabel('rms of BT(alpha) / BT(alpha=0) - 1  [%]'); ax.set_title(ttl)
            ax.legend(fontsize=7)
        fig.suptitle('Closure test: BT alpha=+0.2 corrected to 0 with Husser ratio, vs genuine BT alpha=0')
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
        for k in [c for c in common if c[0] in (3500, 4000, 4500, 5000, 5800, 6500)][:8]:
            f0 = bt['flux'][i0[k]].astype(float); fa = bt['flux'][ia[k]].astype(float); R, mode = AR(*k)
            fig, axs = plt.subplots(2, 1, figsize=(13, 7), sharex=True)
            nm = lambda y: y[opt] / np.median(y[opt])
            plot_rast(axs[0], wave[opt], nm(f0), lw=0.6, color='k', label='BT alpha=0 (genuine)')
            plot_rast(axs[0], wave[opt], nm(fa), lw=0.5, color='r', label=f'BT alpha={a:+.1f}')
            plot_rast(axs[0], wave[opt], nm(fa * R), lw=0.5, color='g', label='BT alpha corrected')
            plot_rast(axs[1], wave[opt], nm(fa) / nm(f0) - 1, lw=0.5, color='r')
            plot_rast(axs[1], wave[opt], nm(fa * R) / nm(f0) - 1, lw=0.5, color='g')
            axs[0].legend(fontsize=8); axs[0].set_title(f'{k[0]} K, logg {k[1]}  (ratio mode: {mode})')
            axs[1].axhline(0, color='k', lw=0.4); axs[1].set_ylabel('ratio to genuine - 1')
            axs[1].set_xlabel('wavelength (A, vacuum)')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
        # UV pages incl. hot stars (Mg II 2800 is where a held 8000 K ratio misbehaves)
        uvw = (wave > 1500) & (wave < 3500)
        for k in [c for c in common if c[1] == 4.0 and c[0] in (5000, 6500, 8000, 9200, 11000, 14000, 20000)]:
            f0 = bt['flux'][i0[k]].astype(float); fa = bt['flux'][ia[k]].astype(float); R, mode = AR(*k)
            nrm = np.median(f0[uvw])
            fig, axs = plt.subplots(2, 1, figsize=(13, 7), sharex=True)
            plot_rast(axs[0], wave[uvw], sm(f0)[uvw] / nrm, lw=0.7, color='k', label='BT alpha=0 (genuine)')
            plot_rast(axs[0], wave[uvw], sm(fa)[uvw] / nrm, lw=0.6, color='r', label=f'BT alpha={a:+.1f}')
            plot_rast(axs[0], wave[uvw], sm(fa * R)[uvw] / nrm, lw=0.6, color='g', label='BT alpha corrected')
            plot_rast(axs[1], wave[uvw], sm(fa)[uvw] / sm(f0)[uvw] - 1, lw=0.6, color='r')
            plot_rast(axs[1], wave[uvw], sm(fa * R)[uvw] / sm(f0)[uvw] - 1, lw=0.6, color='g')
            axs[0].legend(fontsize=8); axs[0].set_yscale('log')
            axs[0].set_title(f'UV, 21-pix smoothed: {k[0]} K, logg {k[1]}  (ratio mode: {mode})')
            axs[1].axhline(0, color='k', lw=0.4); axs[1].set_ylabel('ratio to genuine - 1')
            axs[1].set_xlabel('wavelength (A, vacuum)')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


def v_interp(cubes, logt_grid, logg_grid, wave, val, log):
    """The library is no longer interpolated when it is built; FSPS interpolates
    it bilinearly in (log Teff, logg) at run time. Estimate that error by
    predicting each node from its two neighbours (linear in log Teff at fixed
    logg, and linear in logg at fixed Teff) and comparing with the true node.
    The neighbours are two grid steps apart, so this is an upper bound on the
    error midway between nodes."""
    opt = (wave > 4000) & (wave < 7400)
    i5 = np.argmin(np.abs(wave - 5000.))
    with PdfPages(os.path.join(val, 'interp_runtime_error.pdf')) as pdf:
        for logz in [0.0, -1.0]:
            cube = cubes[logz]
            filled = cube[i5] > 0
            fig, axs = plt.subplots(2, 2, figsize=(15, 11))
            for row, (axis, lab) in enumerate([(0, 'log Teff'), (1, 'logg')]):
                res = []
                x = logt_grid if axis == 0 else logg_grid
                for i in range(len(logt_grid)):
                    for j in range(len(logg_grid)):
                        lo, hi = ((i - 1, j), (i + 1, j)) if axis == 0 else ((i, j - 1), (i, j + 1))
                        k = i if axis == 0 else j
                        if k < 1 or k > len(x) - 2 or not (filled[i, j] and filled[lo] and filled[hi]):
                            continue
                        w = (x[k] - x[k - 1]) / (x[k + 1] - x[k - 1])
                        pred = (1 - w) * cube[:, lo[0], lo[1]] + w * cube[:, hi[0], hi[1]]
                        true = cube[:, i, j]
                        a, b = pred[opt] / np.median(pred[opt]), true[opt] / np.median(true[opt])
                        pos = b > 1e-6
                        res.append((logt_grid[i], logg_grid[j], np.std(a[pos] / b[pos] - 1),
                                    np.trapz(pred, wave) / np.trapz(true, wave) - 1))
                res = np.array(res)
                log(f'run-time interpolation error, [M/H]={logz:+.1f}, along {lab} ({len(res)} nodes, '
                    f'neighbours 2 steps apart): optical shape rms median {np.median(res[:, 2])*100:.2f}% '
                    f'(90th pct {np.percentile(res[:, 2], 90)*100:.2f}%); bolometric median |diff| '
                    f'{np.median(np.abs(res[:, 3]))*100:.2f}%')
                for ax, col, clab in [(axs[row, 0], 2, 'optical shape rms [%]'), (axs[row, 1], 3, 'bolometric diff [%]')]:
                    v = res[:, col] * 100
                    sc = ax.scatter(res[:, 0], res[:, 1], c=v, s=18, cmap='magma_r' if col == 2 else 'RdBu_r',
                                    vmin=0 if col == 2 else -np.percentile(np.abs(v), 95),
                                    vmax=np.percentile(v, 95) if col == 2 else np.percentile(np.abs(v), 95))
                    fig.colorbar(sc, ax=ax, label=clab); ax.invert_xaxis(); ax.invert_yaxis()
                    ax.set_xlabel('log Teff'); ax.set_ylabel('log g'); ax.set_title(f'interpolated along {lab}')
            fig.suptitle(f'[M/H] = {logz:+.1f}: node predicted from its two neighbours vs the true node '
                         f'(upper bound on FSPS run-time bilinear interpolation error)')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


def v_templates(cubes_c, cubes_u, wave, wm, miles, miles_logz, miles_res, lt_m, lg_m,
                logt_fsps, logg_fsps, val, use_husser, all_pages):
    # logt_fsps/logg_fsps = the output (native BT) grid; MILES is interpolated to each node
    i5 = np.argmin(np.abs(wave - 5000.))
    # downsampled index for full-range panels
    lw_ = np.log10(wave)
    pick = np.unique(np.searchsorted(lw_, np.linspace(lw_[0], lw_[-1], 4000)).clip(0, len(wave) - 1))
    for logz in LOGZ_OUT:
        mz = nearest_miles(miles_logz, logz)
        cube_m = miles[mz]
        tag = f'{logz:+.1f}'
        # detailed representative pages
        with PdfPages(os.path.join(val, f'templates_detail_z{tag}.pdf')) as pdf:
            for (Tn, gn) in REP_NODES:
                it = np.argmin(np.abs(10**logt_fsps - Tn)); ig = np.argmin(np.abs(logg_fsps - gn))
                fc, fu = cubes_c[logz][:, it, ig], cubes_u[logz][:, it, ig]
                fm = miles_at(cube_m, lt_m, lg_m, logt_fsps[it], logg_fsps[ig])
                if not fc[i5] > 0:
                    continue
                fig = plt.figure(figsize=(14, 10))
                gs = fig.add_gridspec(3, 2, height_ratios=[1.3, 1, 0.6])
                ax = fig.add_subplot(gs[0, :])
                plot_rast(ax, wm, fm, lw=0.6, color='tab:blue', label=f'FSPS MILES+BaSeL [M/H]={mz:+.2f}')
                if use_husser:
                    plot_rast(ax, wave[pick], fu[pick], lw=0.6, color='orange', ls='--', label='BT, uncorrected')
                plot_rast(ax, wave[pick], fc[pick], lw=0.6, color='k', label='BT, final' + (' (alpha=0)' if use_husser else ''))
                ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(900, 3e5)
                pos = fc[fc > 0]; ax.set_ylim(pos.max() * 1e-6, pos.max() * 3)
                ax.set_title(f'[M/H] = {logz:+.1f}   node Teff = {10**logt_fsps[it]:.0f} K, logg = {logg_fsps[ig]}  (MILES interpolated to this node)')
                ax.legend(fontsize=8); ax.set_ylabel('flux moment (erg/s/cm2/Hz)')
                # optical, smoothed to MILES resolution, normalised at 5400-5600
                ax1 = fig.add_subplot(gs[1, :])
                ax2 = fig.add_subplot(gs[2, :], sharex=ax1)
                g = np.arange(3540., 7400., 0.9)
                sig = np.interp(g, wm, np.clip(miles_res, 1, None)) / 2.998e5 * g / 0.9
                def smooth(f):
                    fi = np.interp(g, wave, f); out = np.empty_like(fi)
                    for b0 in range(0, len(g), 300):
                        out[b0:b0 + 300] = gaussian_filter1d(fi, np.median(sig[b0:b0 + 300]))[b0:b0 + 300]
                    return out
                nrm = (g > 5400) & (g < 5600)
                sm, sc_ = np.interp(g, wm, fm), smooth(fc)
                sm, sc_ = sm / np.median(sm[nrm]), sc_ / np.median(sc_[nrm])
                plot_rast(ax1, g, sm, lw=0.6, color='tab:blue', label='MILES')
                if use_husser:
                    su = smooth(fu); su /= np.median(su[nrm])
                    plot_rast(ax1, g, su, lw=0.5, color='orange', ls='--', label='BT uncorrected')
                    plot_rast(ax2, g, su / sm, lw=0.5, color='orange')
                plot_rast(ax1, g, sc_, lw=0.6, color='k', label='BT final (smoothed to MILES LSF)')
                plot_rast(ax2, g, sc_ / sm, lw=0.6, color='k')
                ax1.legend(fontsize=8); ax1.set_ylabel('norm. flux (5400-5600 A)')
                ax2.axhline(1, color='k', lw=0.4); ax2.set_ylabel('BT / MILES'); ax2.set_xlabel('wavelength (A, vacuum)')
                fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
        if not all_pages:
            continue
        # every filled node, 12 per page
        filled = [(i, j) for i in range(len(logt_fsps)) for j in range(len(logg_fsps)) if cubes_c[logz][i5, i, j] > 0]
        with PdfPages(os.path.join(val, f'templates_all_z{tag}.pdf')) as pdf:
            for p0 in range(0, len(filled), 12):
                fig, axs = plt.subplots(3, 4, figsize=(17, 10))
                for ax, (i, j) in zip(axs.flat, filled[p0:p0 + 12]):
                    fc = cubes_c[logz][:, i, j]
                    fm = miles_at(cube_m, lt_m, lg_m, logt_fsps[i], logg_fsps[j])
                    if np.any(fm > 0):
                        plot_rast(ax, wm, fm, lw=0.5, color='tab:blue')
                    if use_husser:
                        plot_rast(ax, wave[pick], cubes_u[logz][pick, i, j], lw=0.5, color='orange', ls='--')
                    plot_rast(ax, wave[pick], fc[pick], lw=0.5, color='k')
                    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(900, 1e5)
                    pos = fc[fc > 0]; ax.set_ylim(pos.max() * 1e-5, pos.max() * 3)
                    ax.set_title(f'{10**logt_fsps[i]:.0f} K, logg {logg_fsps[j]}', fontsize=9)
                    ax.tick_params(labelsize=7)
                for ax in axs.flat[len(filled[p0:p0 + 12]):]:
                    ax.axis('off')
                fig.suptitle(f'[M/H] = {logz:+.1f}: black = BT final, blue = FSPS MILES+BaSeL [M/H]={mz:+.2f}'
                             + (', orange dashed = BT uncorrected' if use_husser else ''), fontsize=11)
                fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('stage', nargs='?', default='all', choices=['all', 'urls', 'bt', 'husser', 'build'])
    ap.add_argument('--cache', default=os.path.expanduser('~/.cache/fsps_semiempirical'))
    ap.add_argument('--husser-dir', default=os.path.expanduser('~/Dropbox/Astrophysics/stellar_templates/PHOENIX-ACES-HiRes'))
    ap.add_argument('--no-husser', action='store_true', help='build without the alpha correction (preview)')
    ap.add_argument('--z', type=float, nargs='*', help='BT stage: only these [M/H]')
    ap.add_argument('--detail-only', action='store_true', help='skip the all-nodes template PDFs')
    ap.add_argument('--no-bolnorm', action='store_true',
                    help='do NOT normalise each star to int F dlam = sigma T^4 (FSPS assumes it)')
    args = ap.parse_args()
    wave = make_wavelength_grid()
    if args.stage == 'urls':
        stage_urls(args.husser_dir); return
    if args.stage in ('all', 'bt'):
        stage_bt(args.cache, wave, args.z)
    have_h = False
    if args.stage in ('all', 'husser') and not args.no_husser:
        have_h = stage_husser(args.cache, wave, args.husser_dir)
    if args.stage in ('all', 'build'):
        use_h = not args.no_husser
        if use_h and not all(load_husser(args.cache, z, a) is not None
                             for z, ab in HUSSER_ALPHA_FOR_Z.items() for a in (0.0, ab)):
            sys.exit('Husser cache incomplete: run the "husser" stage, or use --no-husser for a preview')
        stage_build(args.cache, wave, use_h, not args.detail_only, not args.no_bolnorm)


if __name__ == '__main__':
    main()
