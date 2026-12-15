#!/usr/bin/env python
"""
Rebuild the hot-star libraries used by fsps_dev on the wavelength grid of the semi-empirical
library (SPECTRA/SEMIEMP/semiemp.lambda: 22485 points; 0.9 A in 3540-7400 A, 50 km/s to 5.5 um;
before 2026-12 the 14236-point BT-Settl grid of format_btsettl_husser_alpha0 was used),
replacing the notebooks

    format_brownspec2025.ipynb       -> Hot_spectra/Brown1996/       (TLUSTY, Brown)
    format_wmbasic_leitherer.ipynb   -> Hot_spectra/Leitherer2010/   (WM-Basic + Brown)
    format_powr_ob.ipynb             -> Hot_spectra/PoWR/
    format_powr_wr.ipynb             -> Hot_spectra/PoWR_WN/, PoWR_WC/

Same science and output formats as the notebooks, with these changes:
  * new wavelength grid; flux-conserving rebinning instead of np.interp
  * PoWR optical spectra (line-opt, 3100-10000 A) are in AIR wavelengths
    (He I 4471/4922/5876, He II 4686/5411 sit at their air positions); they are
    converted to vacuum. PoWR UV (line-uv) and Brown/TLUSTY are vacuum already.
    The notebooks never applied air->vac (airtovac was defined but unused).
  * Leitherer: the stitched WM-Basic+Brown spectrum is renormalised to unity
    (FSPS assumes hot libraries integrate to 1; the notebook did not renormalise
    after stitching). The WM-Basic median normalisation now uses only pixels
    with WM-Basic coverage (on the new grid the whole-array median is 0).
  * PoWR: sed / line-uv / line-opt files are matched by model name, not by
    position in three separately sorted lists.
  * Rayleigh-Jeans tail (F_lam ~ lam^-4) appended wherever a model stops short
    of the grid's red end (the notebooks left zeros there).
  * all metallicities in one run.

alpha/Fe: these grids have scaled-solar metal abundances as published (see the
report), except that the PoWR WR grids have processed surface compositions by
construction; no alpha correction is applied here.

    python format_hotstars.py [all|brown|leitherer|powr_ob|powr_wr]

Outputs go to SPECTRA/Hot_spectra/<library>/, validation to
SPECTRA/Hot_spectra/validation/. Run with the jwst_env2 conda env.
"""
import os
import re
import sys
import glob
import time
import gzip
import argparse
import numpy as np
import pandas as pd
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import median_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from semilib import resolution as RES                      # adopted resolution of semiemp.res
from semilib import husser_ir as HIR

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from format_btsettl_husser_alpha0 import make_wavelength_grid, airtovac, rebin, C_ANG, plot_rast

SPS_HOME = os.path.abspath(os.path.join(HERE, '..'))
HOT = os.path.join(SPS_HOME, 'SPECTRA', 'Hot_spectra')
VAL = os.path.join(HOT, 'validation')
# previous outputs, for the regression plots (copy Hot_spectra here before rebuilding in place)
OLD_HOT = os.environ.get('HOT_OLD', os.path.expanduser('~/Dropbox/Astrophysics/fsps_dev/SPECTRA/Hot_spectra'))
GRID_FILE = os.path.join(SPS_HOME, 'SPECTRA', 'SEMIEMP', 'semiemp.lambda')
ST = os.path.expanduser('~/Dropbox/Astrophysics/stellar_templates')
BROWN_DIR = os.path.join(ST, 'brownspec_resamp')
LEITH_DIR = os.path.join(ST, 'galaxy', 'lejeune')
POWR_DIR = os.path.join(ST, 'PoWR')
ZSUN = 0.0134

# Brown / TLUSTY grid (format_brownspec2025.ipynb)
BROWN_TEFF = np.concatenate((np.arange(10000, 13000, 500), np.arange(13000, 20000, 1000),
                             np.arange(20000, 30000, 2000), np.arange(30000, 50000, 2500),
                             np.arange(50000, 120000, 5000), np.arange(120000, 200000, 20000),
                             np.arange(200000, 250000 + 25000, 25000)))
BROWN_LOGG = np.arange(2., 8.75, 0.25)
BROWN_LOGZ = np.array([-2., -1., 0., 0.5])           # z+050 added 2026-12 (tlusty205/specfinal)
# Leitherer 2010 WM-Basic (format_wmbasic_leitherer.ipynb)
LEITH_LOGZ = np.array([-1.3, -0.7, -0.4, 0.0, 0.3])
LEITH_ZSTR = ['m13', 'm07', 'm04', 'p00', 'p03']
# PoWR OB (format_powr_ob.ipynb)
POWR_TEFF = np.arange(15000, 62000, 1000)
POWR_LOGG = np.round(np.arange(2., 4.41, 0.2), 1)
POWR_Z = [('sSMC', 'subsmc', 1 / 31), ('SMC', 'smc', 1 / 7), ('LMC', 'lmc', 1 / 2), ('MW', 'gal', 1.)]
# PoWR WR (format_powr_wr.ipynb)
WR_LOGT = np.round(np.arange(4.65, 5.34, 0.05), 2)
WR_Z = [('sSMC', 1 / 14), ('SMC', 1 / 7), ('LMC', 1 / 2), ('MW', 1.)]

REPORT = []
BAD_COUNTS = {'nonfinite': 0, 'negative': 0}


def log_bad(tag):
    log(f'[{tag}] input pixels dropped as non-finite: {BAD_COUNTS["nonfinite"]}; negative values '
        f'clipped to 0: {BAD_COUNTS["negative"]}')
    BAD_COUNTS['nonfinite'] = BAD_COUNTS['negative'] = 0


def log(s):
    print(s, flush=True)
    REPORT.append(s)


# ---------------------------------------------------------------------------
# shared helpers
# ---------------------------------------------------------------------------
def read2(path, skiprows=0):
    d = pd.read_csv(path, sep=r'\s+', header=None, skiprows=skiprows, comment='#',
                    dtype=np.float64, engine='c').to_numpy()
    return d[:, 0], d[:, 1]


def clean_sorted(w, f):
    o = np.argsort(w, kind='stable')
    w, f = w[o], f[o]
    if np.any(np.diff(w) <= 0):
        w, inv, cnt = np.unique(w, return_inverse=True, return_counts=True)
        f = np.bincount(inv, weights=f) / cnt
    return w, f


def resample_flam(win, fin, wave):
    """Flux-conserving rebin of F_lambda onto the grid, plus a Rayleigh-Jeans tail
    (F_lam ~ lam^-4, matched to the mean over the last 5% of the input) redward
    of the input's red edge."""
    # some inputs carry isolated NaN pixels (e.g. Brown: 1-2 per file at the Lyman
    # edge or the last points) which would poison the cumulative integral, and
    # tiny negative round-off values in the extreme EUV of cooler models
    ok = np.isfinite(win) & np.isfinite(fin)
    BAD_COUNTS['nonfinite'] += int((~ok).sum())
    BAD_COUNTS['negative'] += int(np.sum(fin[ok] < 0))
    win, fin = clean_sorted(win[ok], np.clip(fin[ok], 0, None))
    out = rebin(win, fin, wave)
    red = wave > win[-1]
    if red.any():
        tail = win > 0.95 * win[-1]
        lam0, f0 = np.mean(win[tail]), np.mean(fin[tail])
        out[red] = f0 * (wave[red] / lam0)**-4
    return out


def flam_to_unit_fnu(flam, wave):
    """F_lam -> F_nu (FSPS flux moment, /4pi), normalised to int F_nu dnu = 1
    (computed as int F_nu c/lam^2 dlam, as in the notebooks). Returns (fnu, integral)."""
    fnu = flam * wave**2 / C_ANG / (4 * np.pi)
    integ = np.trapz(fnu * C_ANG / wave**2, wave)
    return (fnu / integ if integ > 0 else fnu), integ


def unit_integral(fnu, wave):
    return np.trapz(fnu * C_ANG / wave**2, wave)


def write_wmb_spec(path, wave, cube):
    """FSPS hot-library text format: wavelength, then for each logg all logt
    (cube shape (wave, nlogt, nlogg), flattened Fortran order); fluxes '%.4e', wavelengths '%.8e' (FSPS
    interpolates with this column: '%.4e' kept only 0.1 A at 1000-9999 A, which repeated wavelengths on the
    R=6500 FUV grid)."""
    flat = cube.reshape(cube.shape[0], cube.shape[1] * cube.shape[2], order='F')
    np.savetxt(path, np.column_stack([wave, flat]), fmt=['%.8e'] + ['%.4e'] * flat.shape[1], delimiter=' ')


def read_wmb_spec(path, nlogt, nlogg):
    op = gzip.open if path.endswith('.gz') else open
    d = np.loadtxt(op(path, 'rt'))
    return d[:, 0], d[:, 1:].reshape(len(d), nlogt, nlogg, order='F')


def planck_unit_fnu(T, wave):
    nu = C_ANG / wave
    b = nu**3 / np.expm1(np.clip(4.799243e-11 * nu / T, 1e-10, 700))
    return b / np.trapz(b * C_ANG / wave**2, wave)


LINES_VAC = [('C IV 1548', 1548.19), ('Si IV 1394', 1393.76), ('He II 1640', 1640.42),
             ('He I 4472', 4472.73), ('He II 4687', 4687.02), ('He I 5877', 5877.25),
             ('He II 5413', 5413.03)]


def line_minimum(wave, f, lc, half=4.):
    m = (wave > lc - half) & (wave < lc + half)
    if m.sum() < 5 or not np.all(f[m] > 0):
        return np.nan, 0.
    c = f[m] / np.median(f[m])
    j = np.argmin(c)
    return wave[m][j] - lc, 1 - c[j]


# ---------------------------------------------------------------------------
# Brown / TLUSTY
# ---------------------------------------------------------------------------
def build_brown(wave):
    """Returns {logz: cube (wave, nT, ng)} of unit-normalised F_nu (zeros where no model)."""
    cubes = {}
    for logz in BROWN_LOGZ:
        zstr = ('z+' if logz >= 0 else 'z-') + f'{abs(logz):.2f}'.replace('.', '')
        files = sorted(glob.glob(os.path.join(BROWN_DIR, zstr, '*.spec')))
        cube = np.zeros((len(wave), len(BROWN_TEFF), len(BROWN_LOGG)))
        integ = []
        for f in files:
            m = re.search(r'T(\d+)g(\d+)z([-+]\d+)\.spec$', os.path.basename(f))
            T, g, z = int(m.group(1)), int(m.group(2)) / 100, int(m.group(3)) / 100
            assert abs(z - logz) < 1e-6, f
            i = np.where(BROWN_TEFF == T)[0][0]
            j = np.where(np.isclose(BROWN_LOGG, g))[0][0]
            w, fl = read2(f)
            fnu, I = flam_to_unit_fnu(resample_flam(w, fl, wave), wave)
            cube[:, i, j] = fnu
            integ.append(I)
        cubes[logz] = cube
        n = int(np.sum(cube[np.argmin(np.abs(wave - 5000.))] > 0))
        log(f'[brown] [M/H]={logz:+.1f}: {len(files)} models, {n} filled nodes of '
            f'{len(BROWN_TEFF)*len(BROWN_LOGG)}; input wavelength range checked; '
            f'unit-normalised (int F_nu dnu = 1)')
    log_bad('brown')
    return cubes


def write_brown(wave, cubes):
    d = os.path.join(HOT, 'Brown1996')
    os.makedirs(d, exist_ok=True)
    for logz, cube in cubes.items():
        write_wmb_spec(os.path.join(d, f'Brown1996z{10**logz*ZSUN:.4f}.spec'), wave, cube)
    np.savetxt(os.path.join(d, 'Brown1996.teff'), np.log10(BROWN_TEFF), fmt='%13.5f')
    np.savetxt(os.path.join(d, 'Brown1996.logg'), BROWN_LOGG, fmt='%13.5f')
    np.savetxt(os.path.join(d, 'Brown1996_zlegend.dat'), 10**BROWN_LOGZ * ZSUN, fmt='%7.4f')
    log(f'[brown] wrote {d}')


# ---------------------------------------------------------------------------
# Leitherer 2010 WM-Basic (+ Brown outside 900-3000 A)
# ---------------------------------------------------------------------------
def read_leitherer(zstr):
    wave_in = np.loadtxt(os.path.join(LEITH_DIR, 'ifa_wave.txt')).ravel()
    specs, cur, hdrs = [], [], []
    for line in open(os.path.join(LEITH_DIR, f'ifa_line_{zstr}.txt')):
        row = [float(x) for x in line.strip().replace('-', ' -').split()]
        if len(row) == 2:
            if cur:
                specs.append(np.array(cur))
            hdrs.append(row)
            cur = []
        elif row:
            cur += row
    if cur:
        specs.append(np.array(cur))
    hdrs = np.array(hdrs)
    assert all(len(s) == len(wave_in) for s in specs), 'WM-Basic spectrum length mismatch'
    return wave_in, hdrs[:, 0], hdrs[:, 1], np.array(specs)


def leitherer_out_grid(all_lt, all_lg):
    d_t, d_g = 0.02, 0.25
    logt_o = np.round(np.arange(d_t * np.round(all_lt.min() / d_t), d_t * np.round(all_lt.max() / d_t) + d_t, d_t), 2)
    logg_o = np.round(np.arange(d_g * np.round(all_lg.min() / d_g), d_g * np.round(all_lg.max() / d_g) + d_g, d_g), 2)
    LT, LG = np.meshgrid(logt_o, logg_o, indexing='ij')
    good = np.zeros(LT.shape, dtype=bool)
    # parameter space kept (as in the notebook)
    for lt, gmax in [(4.40, 3.00), (4.42, 3.00), (4.44, 3.25), (4.46, 3.25), (4.48, 3.25), (4.50, 3.75),
                     (4.52, 3.75), (4.54, 3.75), (4.56, 4.00), (4.58, 4.25), (4.60, 4.25)]:
        good[np.isclose(LT, lt, rtol=1e-4) & (LG < gmax)] = True
    good[(LT >= 4.61) & (LG < 4.50)] = True
    return logt_o, logg_o, good


def build_leitherer(wave, brown):
    # Brown 3-D interpolator inputs (all Z)
    pts_b, val_b = [], []
    i5 = np.argmin(np.abs(wave - 5000.))
    data = {}
    all_lt, all_lg = [], []
    for zs in LEITH_ZSTR:
        w_in, T, g, S = read_leitherer(zs)
        keep = T >= 25000
        data[zs] = (w_in, np.log10(T[keep]), g[keep], S[keep])
        all_lt.append(np.log10(T[keep])); all_lg.append(g[keep])
    logt_o, logg_o, good = leitherer_out_grid(np.concatenate(all_lt), np.concatenate(all_lg))
    log(f'[leitherer] output grid {len(logt_o)} logt ({logt_o[0]}-{logt_o[-1]}) x {len(logg_o)} logg '
        f'({logg_o[0]}-{logg_o[-1]}); {good.sum()} nodes kept')
    cubes, info = {}, {}
    for zi, (zs, logz) in enumerate(zip(LEITH_ZSTR, LEITH_LOGZ)):
        w_in, lt, lg, S = data[zs]
        # WM-Basic: rebin, F_nu, normalise by median over covered pixels
        wmb = np.zeros((len(lt), len(wave)))
        for k in range(len(lt)):
            okw = np.isfinite(S[k])
            BAD_COUNTS['nonfinite'] += int((~okw).sum())
            f = rebin(w_in[okw], np.clip(S[k][okw], 0, None), wave) * wave**2 / C_ANG / (4 * np.pi)
            cov = f > 0
            wmb[k] = f / np.median(f[cov])
        # Brown in 3-D (logT, logg, [M/H]); with the +0.5 grid, +0.3 is interpolated (the notebook
        # relabelled the solar Brown grid as +0.3 when the grid stopped at solar)
        bz = BROWN_LOGZ.copy()
        P, V = [], []
        for kz, z in enumerate(BROWN_LOGZ):
            c = brown[z]
            for i in range(len(BROWN_TEFF)):
                for j in range(len(BROWN_LOGG)):
                    if c[i5, i, j] > 0:
                        P.append((np.log10(BROWN_TEFF[i]), BROWN_LOGG[j], bz[kz])); V.append(c[:, i, j])
        ib = LinearNDInterpolator(np.array(P), np.array(V), fill_value=0.)
        iw = LinearNDInterpolator(np.c_[lt, lg], wmb, fill_value=0.)
        cube = np.zeros((len(wave), len(logt_o), len(logg_o)))
        has_wmb = np.zeros((len(logt_o), len(logg_o)), dtype=bool)
        scales, scales_med, renorm, steps = [], [], [], []
        for i, j in zip(*np.where(good)):
            b = ib(np.array([[logt_o[i], logg_o[j], logz]]))[0]
            wv = iw(np.array([[logt_o[i], logg_o[j]]]))[0]
            assert b.shape == wave.shape and wv.shape == wave.shape
            out = b.copy()
            wg = wv > 0
            if wg.any():
                ok = wg & (b > 0)
                # integrated-flux ratio over the WM-Basic range (grid-independent;
                # the notebook's median of pixel ratios depends on how the grid
                # samples 900-3000 A)
                s = np.trapz(b[ok], wave[ok]) / np.trapz(wv[ok], wave[ok])
                scales_med.append(np.nanmedian(b[ok] / wv[ok]) / s)
                out[wg] = wv[wg] * s
                has_wmb[i, j] = True
                scales.append(s)
                # step at the joins (mean of 10 A either side)
                for edge in (wave[wg].min(), wave[wg].max()):
                    lo = (wave > edge - 10) & (wave < edge - 0.5); hi = (wave > edge + 0.5) & (wave < edge + 10)
                    if lo.any() and hi.any() and np.mean(out[lo]) > 0:
                        steps.append(np.mean(out[hi]) / np.mean(out[lo]))
            I = unit_integral(out, wave)
            if I > 0:
                renorm.append(I)
                out /= I
            cube[:, i, j] = out
        cubes[logz] = cube
        info[logz] = dict(lt=lt, lg=lg, has_wmb=has_wmb, renorm=np.array(renorm), steps=np.array(steps))
        log(f'[leitherer] [M/H]={logz:+.1f}: {len(lt)} WM-Basic models (Teff>=25 kK); {has_wmb.sum()} '
            f'nodes with WM-Basic, {good.sum()-has_wmb.sum()} Brown-only; integral of stitched '
            f'spectrum before renormalisation: median {np.median(renorm):.3f} '
            f'[{np.min(renorm):.3f}, {np.max(renorm):.3f}] (notebook left this unnormalised); '
            f'flux step across WM-Basic/Brown joins: median {np.median(steps):.3f} '
            f'[{np.percentile(steps, 5):.3f}, {np.percentile(steps, 95):.3f}]; notebook median-ratio scale / '
            f'integral scale = {np.median(scales_med):.3f}')
    log_bad('leitherer')
    return cubes, logt_o, logg_o, good, info


def write_leitherer(wave, cubes, logt_o, logg_o):
    d = os.path.join(HOT, 'Leitherer2010')
    os.makedirs(d, exist_ok=True)
    for logz, cube in cubes.items():
        write_wmb_spec(os.path.join(d, f'Leitherer2010z{10**logz*ZSUN:.4f}.spec'), wave, cube)
    np.savetxt(os.path.join(d, 'Leitherer2010.teff'), logt_o, fmt='%13.5f')
    np.savetxt(os.path.join(d, 'Leitherer2010.logg'), logg_o, fmt='%13.5f')
    np.savetxt(os.path.join(d, 'Leitherer2010_zlegend.dat'), 10**LEITH_LOGZ * ZSUN, fmt='%7.4f')
    log(f'[leitherer] wrote {d}')


# ---------------------------------------------------------------------------
# PoWR (OB and WR)
# ---------------------------------------------------------------------------
C_KMS = 299792.458
POWR_SPIKE_CAP = 2.0      # dex above a +-3000 km/s running median: genuine line peaks reach <~2 dex (UV/opt/NIR max
                          # 1.7-2.1, MIR p90 1.4-2.4); larger excesses are formal-integral population-inversion
                          # artefacts on wind H lines (Pf-a 7.46 um up to 10^27 x continuum)
POWR_WARP_SIG = 0.05      # ln-lambda Gaussian width of the line-spectrum -> SED warp (~150 A at 3000 A; 0.02 let
                          # single coarse SED points on WR emission lines pull the warp to 0.3-1.4)
POWR_WARP_MED = 0.05      # half-width of the running median applied to ln(SED / line spectrum) first


def _running_baseline(x, y, hw_kms=3000.):
    """Running median of y over +-hw_kms (x = ln lambda), computed on ~150 km/s block medians (fast)."""
    dv = np.median(np.diff(x)) * C_KMS
    blk = max(1, int(150. / dv))
    nb = len(y) // blk
    if nb < 3:
        return np.full_like(y, np.median(y))
    yb = np.median(y[:nb * blk].reshape(nb, blk), 1)
    xb = x[:nb * blk].reshape(nb, blk).mean(1)
    n = max(3, int(2 * hw_kms / (blk * dv)) | 1)
    return np.interp(x, xb, median_filter(yb, n, mode='nearest'))


def despike_log(w, logf, cap=POWR_SPIKE_CAP):
    """Clip log10 flux to at most `cap` dex above the running baseline. Returns (logf, n_clipped, frac_flux_removed)."""
    base = _running_baseline(np.log(w), logf)
    lim = base + cap
    bad = logf > lim
    if not bad.any():
        return logf, 0, 0.
    out = np.where(bad, lim, logf)
    tot = np.trapz(10**logf, w)
    return out, int(bad.sum()), float(1. - np.trapz(10**out, w) / tot)


def powr_spectrum(sed_path, uv_path, opt_path, sed_skip=0, nir_path=None, mir_path=None):
    """SED + calibrated line spectra (UV 920-3100 A vac, visual 3099-9997 A air, and since 2026-12 NIR 1-3 um
    and MIR 3-10 um vac, given in um). The line spectra are joined as delivered (they are mutually consistent:
    raw steps at 3100 A / 1 um / 3 um < 0.5%), despiked (POWR_SPIKE_CAP), and warped onto the SED by a smooth
    factor exp(s(ln lambda)), s = running median (+-POWR_WARP_MED) then Gaussian (POWR_WARP_SIG) of
    ln(SED / line spectrum averaged over each SED cell). This keeps the line-spectrum detail and continuous
    joins while imposing the SED's broad-band flux (the SED carries more iron-group blanketing in the UV at
    high Z: line/SED up to 1.1-1.3 in 1100-2200 A for MW B stars, a flat ~0.97 elsewhere). The SED is used
    as is outside the line-spectrum range. Returns wave, F_lam, info.
    (Before 2026-12-15 each band was scaled separately by its integral ratio to the SED, which left steps of
    up to 12% at 3100 A for MW models and ~2% at 1 and 3 um.)"""
    ls, lf = read2(sed_path, skiprows=sed_skip)
    good = lf != -100.
    w_sed, f_sed = 10**ls[good], 10**lf[good]
    pieces, rng, nclip, fclip = [], {}, {}, {}
    for name, path in (('uv', uv_path), ('opt', opt_path), ('nir', nir_path), ('mir', mir_path)):
        if path is None:
            continue
        w, lg = read2(path)
        if name == 'opt':
            w = airtovac(w)                                  # line-opt is in air
        elif name in ('nir', 'mir'):
            w = w * 1e4                                      # um -> A (vacuum)
        if pieces:
            k = w > pieces[-1][1].max()                      # trim the overlap with the previous band
            w, lg = w[k], lg[k]
        lg, nclip[name], fclip[name] = despike_log(w, lg)
        pieces.append((name, w, 10**lg))
        rng[name] = (w.min(), w.max())
    wl = np.concatenate([p[1] for p in pieces])
    fl = np.concatenate([p[2] for p in pieces])
    wl, fl = clean_sorted(wl, fl)
    lo, hi = wl.min(), wl.max()
    n = (w_sed > lo) & (w_sed < hi)
    wi, si = w_sed[n], f_sed[n]
    e = np.r_[lo, 0.5 * (wi[1:] + wi[:-1]), hi]
    cf = np.r_[0., np.cumsum(0.5 * (fl[1:] + fl[:-1]) * np.diff(wl))]
    lbar = np.diff(np.interp(e, wl, cf)) / np.diff(e)
    x = np.log(wi)
    ok = (si > 0) & (lbar > 0)
    x, r, de = x[ok], np.log(si[ok] / lbar[ok]), np.diff(e)[ok]
    rm = np.array([np.median(r[np.abs(x - xx) < POWR_WARP_MED]) for xx in x])
    rs = np.array([np.sum(np.exp(-0.5 * ((x - xx) / POWR_WARP_SIG)**2) * rm * de) /
                   np.sum(np.exp(-0.5 * ((x - xx) / POWR_WARP_SIG)**2) * de) for xx in x])
    warp = np.exp(np.interp(np.log(wl), x, rs))
    out = ~((w_sed >= lo) & (w_sed <= hi))
    w, f = clean_sorted(np.r_[w_sed[out], wl], np.r_[f_sed[out], fl * warp])
    info = dict(sed_max=w_sed.max())
    for name in rng:
        m = (wl >= rng[name][0]) & (wl <= rng[name][1])
        info[name] = rng[name]
        info[f'scale_{name}'] = float(np.exp(np.median(np.log(warp[m]))))       # median warp over the band
        info[f'med_{name}'] = float(np.nanmedian(np.interp(wl[m], w_sed, f_sed)) / np.nanmedian(fl[m]))
        info[f'nclip_{name}'] = nclip[name]
        info[f'fclip_{name}'] = fclip[name]
    info['warp_range'] = (float(warp.min()), float(warp.max()))
    return w, f, info


def build_powr_ob(wave):
    cubes, scl, ex = {}, [], {}
    for zname, prefix, zfrac in POWR_Z:
        base = os.path.join(POWR_DIR, 'PoWR', f'Z_{zname}')
        cube = np.zeros((len(wave), len(POWR_TEFF), len(POWR_LOGG)))
        seds = sorted(glob.glob(os.path.join(base, 'sed', '*_sed.txt')))
        n = 0
        for sp in seds:
            m = re.search(r'_([0-9]+)-([0-9]+)_sed\.txt$', os.path.basename(sp))
            mid = f'{m.group(1)}-{m.group(2)}'
            T, g = int(m.group(1)) * 1000, round(int(m.group(2)) / 10, 1)
            uv = glob.glob(os.path.join(base, 'line-uv', f'*_{mid}_line_calib.txt'))
            op = glob.glob(os.path.join(base, 'line-opt', f'*_{mid}_line_calib.txt'))
            nir = glob.glob(os.path.join(base, 'line-nir', f'*_{mid}_line_calib.txt'))
            mir = glob.glob(os.path.join(base, 'line-mir', f'*_{mid}_line_calib.txt'))
            assert len(uv) == 1 and len(op) == 1 and len(nir) == 1 and len(mir) == 1, f'missing line spectra for {sp}'
            if T not in POWR_TEFF or not np.any(np.isclose(POWR_LOGG, g)):
                log(f'[powr_ob] {os.path.basename(sp)} outside the output grid, skipped')
                continue
            w, f, inf = powr_spectrum(sp, uv[0], op[0], nir_path=nir[0], mir_path=mir[0])
            fnu, _ = flam_to_unit_fnu(resample_flam(w, f, wave), wave)
            cube[:, np.where(POWR_TEFF == T)[0][0], np.where(np.isclose(POWR_LOGG, g))[0][0]] = fnu
            scl.append((zname, T, g, inf['scale_uv'], inf['scale_opt'], inf['med_uv'], inf['med_opt']))
            for b in ('uv', 'opt', 'nir', 'mir'):
                if inf.get(f'nclip_{b}', 0):
                    log(f'[powr_ob] Z_{zname} {mid} {b}: {inf[f"nclip_{b}"]} px despiked, {100*inf[f"fclip_{b}"]:.3g}% of band flux removed')
            ex[zname] = inf
            n += 1
        cubes[zfrac] = cube
        log(f'[powr_ob] Z_{zname} (Z/Zsun={zfrac:.3f}): {n} models; line spectra UV '
            f'{ex[zname]["uv"][0]:.0f}-{ex[zname]["uv"][1]:.0f} A (vac), optical '
            f'{ex[zname]["opt"][0]:.0f}-{ex[zname]["opt"][1]:.0f} A (air->vac), SED to {ex[zname]["sed_max"]:.3g} A')
    s = np.array([(x[3], x[4]) for x in scl])
    log(f'[powr_ob] median line-spectrum -> SED warp per band: UV median {np.median(s[:, 0]):.3f} '
        f'[{s[:, 0].min():.3f}, {s[:, 0].max():.3f}], optical median {np.median(s[:, 1]):.3f} '
        f'[{s[:, 1].min():.3f}, {s[:, 1].max():.3f}] (1 = calibrated spectra already on the SED scale); '
        f'notebook median-ratio factors were UV {np.median([x[5] for x in scl]):.3f}, optical '
        f'{np.median([x[6] for x in scl]):.3f}')
    log_bad('powr_ob')
    return cubes, scl


def write_powr_ob(wave, cubes):
    d = os.path.join(HOT, 'PoWR')
    os.makedirs(d, exist_ok=True)
    for zfrac, cube in cubes.items():
        write_wmb_spec(os.path.join(d, f'PoWR_z{zfrac*ZSUN:.4f}.spec'), wave, cube)
    np.savetxt(os.path.join(d, 'PoWR.teff'), np.log10(POWR_TEFF), fmt='%13.5f')
    np.savetxt(os.path.join(d, 'PoWR.logg'), POWR_LOGG, fmt='%13.5f')
    np.savetxt(os.path.join(d, 'PoWR_zlegend.dat'), np.array([z for _, _, z in POWR_Z]) * ZSUN, fmt='%7.4f')
    log(f'[powr_ob] wrote {d}  (FSPS: ndim_wmb_logt/3 = {len(POWR_TEFF)}, ndim_wmb_logg/3 = {len(POWR_LOGG)}, '
        f'nzwmb/3 = {len(POWR_Z)})')


def build_powr_wr(wave):
    out = {}
    for comp in ('WN', 'WC'):
        lib = np.zeros((len(WR_Z), len(WR_LOGT), len(wave)))
        nmod = np.zeros((len(WR_Z), len(WR_LOGT)), dtype=int)
        for kz, (zname, zfrac) in enumerate(WR_Z):
            base = os.path.join(POWR_DIR, f'PoWR_{comp}', f'Z_{zname}')
            params = np.loadtxt(os.path.join(base, 'sed', 'modelparameters.txt'), skiprows=8,
                                dtype=[('name', '<U5'), ('teff', float), ('rtrans', float), ('mass', float),
                                       ('logg', float), ('logl', float), ('logmdot', float), ('vinf', int)])
            seds = glob.glob(os.path.join(base, 'sed', '*_sed.txt'))
            for it, lt in enumerate(WR_LOGT):
                names = params['name'][np.round(np.log10(params['teff']), 2) == lt]
                flams = []
                for nm in names:
                    sp = [s for s in seds if f'_{nm}_sed' in os.path.basename(s)]
                    uv = glob.glob(os.path.join(base, 'line-uv', f'*_{nm}_line_calib.txt'))
                    op = glob.glob(os.path.join(base, 'line-opt', f'*_{nm}_line_calib.txt'))
                    nir = glob.glob(os.path.join(base, 'line-nir', f'*_{nm}_line_calib.txt'))
                    mir = glob.glob(os.path.join(base, 'line-mir', f'*_{nm}_line_calib.txt'))
                    if not (len(sp) == 1 and len(uv) == 1 and len(op) == 1):
                        log(f'[powr_wr] {comp} Z_{zname} model {nm}: files missing, skipped')
                        continue
                    # NIR/MIR line spectra exist only for the MW WNE/WC grids (2026 versions)
                    w, f, inf = powr_spectrum(sp[0], uv[0], op[0], sed_skip=5,
                                            nir_path=nir[0] if len(nir) == 1 else None,
                                            mir_path=mir[0] if len(mir) == 1 else None)
                    for b in ('uv', 'opt', 'nir', 'mir'):
                        if inf.get(f'nclip_{b}', 0):
                            log(f'[powr_wr] {comp} Z_{zname} {nm} {b}: {inf[f"nclip_{b}"]} px despiked, {100*inf[f"fclip_{b}"]:.3g}% of band flux removed')
                    flams.append(resample_flam(w, f, wave))
                if flams:
                    lib[kz, it], _ = flam_to_unit_fnu(np.nanmean(flams, axis=0), wave)
                    nmod[kz, it] = len(flams)
            log(f'[powr_wr] {comp} Z_{zname}: models per logt {list(nmod[kz])}')
        out[comp] = (lib, nmod)
    log_bad('powr_wr')
    return out


def write_powr_wr(wave, out):
    for comp, (lib, _) in out.items():
        d = os.path.join(HOT, f'PoWR_{comp}')
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, f'PoWR_{comp}_Zall.spec'), 'w') as f:
            f.write(' '.join(f'{w:.8e}' for w in wave) + '\n')         # full precision (FSPS interpolates on it)
            for kz, (zname, zfrac) in enumerate(WR_Z):           # ascending Z, as FSPS expects
                for it, lt in enumerate(WR_LOGT):
                    f.write(f' {lt:.2f} {zfrac*ZSUN:.4f}\n')
                    f.write(' '.join(f'{v:.4e}' for v in lib[kz, it]) + '\n')
        np.savetxt(os.path.join(d, f'PoWR_{comp}.teff'), WR_LOGT, fmt='%13.5f')
        log(f'[powr_wr] wrote {d}  (FSPS: ndim_wr = {len(WR_LOGT)}, nzwr = {len(WR_Z)}, nlamwr = {len(wave)})')


# ---------------------------------------------------------------------------
# validation
# ---------------------------------------------------------------------------
def to_old_grid(wave, f, wold):
    return rebin(wave, f, wold)


def v_regression(pdf, name, wave, new_cubes, old_files, nlogt, nlogg, axes_labels, rep):
    """Band ratios new/old (new rebinned onto the old 5547 grid) for every filled
    node, plus overlays at representative nodes."""
    bands = [('EUV 400-900', 400, 900), ('FUV 912-1200', 912, 1200), ('UV 1200-1800', 1200, 1800),
             ('NUV 1800-3000', 1800, 3000), ('opt 3500-7000', 3500, 7000), ('NIR 1-3um', 1e4, 3e4)]
    rows = []
    for key, oldf in old_files.items():
        if not os.path.exists(oldf):
            log(f'[{name}] regression: {oldf} not found')
            continue
        wold, cold = read_wmb_spec(oldf, nlogt, nlogg)
        cnew = new_cubes[key]
        i5 = np.argmin(np.abs(wave - 5000.))
        for i in range(nlogt):
            for j in range(nlogg):
                if not (cnew[i5, i, j] > 0 and cold[np.argmin(np.abs(wold - 5000.)), i, j] > 0):
                    continue
                nn = to_old_grid(wave, cnew[:, i, j], wold)
                r = []
                for _, lo, hi in bands:
                    m = (wold >= lo) & (wold <= hi) & (cold[:, i, j] > 0)
                    r.append(np.sum(nn[m]) / np.sum(cold[m, i, j]) if m.any() else np.nan)
                rows.append([key, i, j] + r)
        # overlays
        for (i, j) in rep:
            if not (cnew[i5, i, j] > 0):
                continue
            fig, axs = plt.subplots(1, 3, figsize=(17, 4.5))
            for ax, (lo, hi) in zip(axs, [(90, 3e5), (900, 1800), (3600, 7000)]):
                mo = (wold > lo) & (wold < hi); mn = (wave > lo) & (wave < hi)
                plot_rast(ax, wold[mo], cold[mo, i, j], lw=0.6, color='tab:orange', label='old (5547 grid)')
                plot_rast(ax, wave[mn], cnew[mn, i, j], lw=0.5, color='k', label='new')
                ax.set_xlim(lo, hi)
                if lo < 100:
                    ax.set_xscale('log'); ax.set_yscale('log')
                    pos = cnew[cnew[:, i, j] > 0, i, j]; ax.set_ylim(pos.max() * 1e-6, pos.max() * 3)
            axs[0].legend(fontsize=8)
            fig.suptitle(f'{name}: {axes_labels(key, i, j)}  (old vs new)')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    if rows:
        R = np.array([r[3:] for r in rows], dtype=float)
        msg = ', '.join(f'{b[0]}: {np.nanmedian(R[:, k]):.3f} [{np.nanpercentile(R[:, k], 5):.3f},'
                        f'{np.nanpercentile(R[:, k], 95):.3f}]' for k, b in enumerate(bands))
        log(f'[{name}] regression new/old band flux ratio over {len(rows)} nodes (median [5,95 pct]): {msg}')
        fig, ax = plt.subplots(figsize=(10, 4.5))
        ax.boxplot([R[np.isfinite(R[:, k]), k] for k in range(len(bands))], showfliers=True)
        ax.set_xticks(range(1, len(bands) + 1)); ax.set_xticklabels([b[0] for b in bands])
        ax.axhline(1, color='k', lw=0.5); ax.set_ylabel('new / old band flux')
        ax.set_title(f'{name}: regression against the previous 5547-point library')
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


def v_lines(pdf, name, wave, spectra):
    """Line-centre offsets (A) of strong hot-star lines in the final products."""
    res = []
    for lab, f in spectra:
        for ln, lc in LINES_VAC:
            dl, depth = line_minimum(wave, f, lc)
            if depth > 0.05:
                res.append((lab, ln, dl, depth))
    if not res:
        return
    fig, ax = plt.subplots(figsize=(10, 4.5))
    names = [l[0] for l in LINES_VAC]
    for k, ln in enumerate(names):
        d = [r[2] for r in res if r[1] == ln]
        ax.plot([k] * len(d), d, 'o', alpha=0.6)
    ax.axhline(0, color='k', lw=0.5)
    ax.axhspan(-0.6, 0.6, color='g', alpha=0.08, label='+/- 0.6 A')
    for k, lc in enumerate([l[1] for l in LINES_VAC]):
        ax.plot(k, -lc * 2.8e-4, 'rx', ms=9, label='air position' if k == 3 else None) if lc > 2000 else None
    ax.set_xticks(range(len(names))); ax.set_xticklabels(names, rotation=20)
    ax.set_ylabel('line minimum - vacuum wavelength (A)'); ax.legend(fontsize=8)
    ax.set_title(f'{name}: wavelength scale check on final spectra (lines deeper than 5%)')
    fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    opt = [r for r in res if '4472' in r[1] or '4687' in r[1] or '5877' in r[1] or '5413' in r[1]]
    if opt:
        log(f'[{name}] optical He-line offsets from vacuum: median {np.median([r[2] for r in opt]):+.2f} A '
            f'over {len(opt)} measurements (air would be ~ -1.3 to -1.6 A)')


def v_norm_planck(pdf, name, wave, spectra):
    """Unit normalisation and Planck sanity (catches F_nu / F_lam mix-ups)."""
    I = np.array([unit_integral(f, wave) for _, f, _ in spectra])
    log(f'[{name}] int F_nu dnu over {len(I)} spectra: min {I.min():.4f}, max {I.max():.4f}')
    fig, axs = plt.subplots(1, 2, figsize=(15, 5))
    for lab, f, T in spectra[:: max(1, len(spectra) // 12)]:
        p = planck_unit_fnu(T, wave)
        m = f > 0
        axs[0].loglog(wave[m], f[m], lw=0.5, label=lab)
        axs[0].loglog(wave, p, lw=0.5, ls=':', color='0.5')
        axs[1].semilogx(wave[m], f[m] / p[m], lw=0.5)
    axs[0].set_xlim(90, 1e6); axs[0].set_ylim(1e-22, 1e-13); axs[0].legend(fontsize=6)
    axs[0].set_title('final spectra (solid) and unit Planck curves (dotted)')
    axs[1].set_xlim(90, 1e6); axs[1].set_ylim(0, 3); axs[1].axhline(1, color='k', lw=0.4)
    axs[1].set_title('model / Planck(Teff): ~1 in the optical/IR, < 1 in the EUV')
    fig.suptitle(f'{name}: normalisation and shape sanity'); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


def v_coverage(pdf, name, panels):
    fig, axs = plt.subplots(1, len(panels), figsize=(5.5 * len(panels), 5), squeeze=False)
    for ax, (title, layers) in zip(axs[0], panels):
        for x, y, kw in layers:
            ax.plot(x, y, **kw)
        ax.invert_xaxis(); ax.invert_yaxis(); ax.set_xlabel('log Teff'); ax.set_ylabel('log g')
        ax.set_title(title, fontsize=10); ax.legend(fontsize=7)
    fig.suptitle(f'{name}: grid coverage'); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


def load_fsps_wmbasic():
    d = os.path.join(HOT)
    lt = np.loadtxt(os.path.join(d, 'WMBASIC.teff'))
    lg = np.loadtxt(os.path.join(d, 'WMBASIC.logg')) if os.path.exists(os.path.join(d, 'WMBASIC.logg')) else np.array([3.5, 4., 4.5])
    zl = np.loadtxt(os.path.join(d, 'WMBASIC_zlegend.dat'))
    out = {}
    for z in zl:
        a = np.loadtxt(os.path.join(d, f'WMBASIC_z{z:.4f}.spec'))
        out[z] = a[:, 1:].reshape(len(a), len(lt), len(lg), order='F')
        wave = a[:, 0]
    return wave, lt, lg, out


def v_vs_wmbasic(pdf, name, wave, get_spec):
    """Compare with FSPS's default WM-Basic library (unit-normalised) at shared nodes."""
    try:
        ww, lt, lg, wmb = load_fsps_wmbasic()
    except Exception as e:
        log(f'[{name}] FSPS default WM-Basic comparison skipped: {e}')
        return
    z_sol = min(wmb, key=lambda z: abs(z - 0.014))
    fig, axs = plt.subplots(2, 3, figsize=(17, 8))
    for ax, (it, ig) in zip(axs.flat, [(1, 0), (3, 1), (5, 1), (7, 2), (9, 2), (10, 2)]):
        if it >= len(lt) or ig >= len(lg):
            ax.axis('off'); continue
        f = get_spec(lt[it], lg[ig])
        fw = wmb[z_sol][:, it, ig]
        if f is None or not np.any(fw > 0):
            ax.axis('off'); continue
        fw = fw / unit_integral(fw, ww)
        m = (wave > 880) & (wave < 2000); mw = (ww > 880) & (ww < 2000)
        plot_rast(ax, ww[mw], fw[mw], lw=0.6, color='tab:blue', label=f'FSPS WM-Basic Z={z_sol}')
        plot_rast(ax, wave[m], f[m], lw=0.4, color='k', label=name)
        ax.set_yscale('log'); ax.set_title(f'{10**lt[it]:.0f} K, logg {lg[ig]}', fontsize=9)
        ax.legend(fontsize=7)
    fig.suptitle(f'{name} vs FSPS default WM-Basic (solar, unit-normalised), 880-2000 A')
    fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# resolution: every hot-star spectrum follows semiemp.res (resolution.ADOPTED; R = 6500 at 900-1680 A, the
# empirical libraries' resolution from 1680 A to 5.5 um, undefined elsewhere)
# ---------------------------------------------------------------------------
def _native_steps(w_in):
    """callable lambda -> sigma (A) of a boxcar of the input's local sampling step."""
    w_in = np.unique(np.asarray(w_in, float))
    st = np.diff(w_in)
    return lambda w: np.interp(w, w_in[1:], st) / np.sqrt(12.)


def brown_native():
    f = sorted(glob.glob(os.path.join(BROWN_DIR, 'z+000', '*.spec')))[0]
    return _native_steps(read2(f)[0])


def leitherer_native():
    wm = np.loadtxt(os.path.join(LEITH_DIR, 'ifa_wave.txt')).ravel()
    fb, fw = brown_native(), _native_steps(wm)
    return lambda w: np.where((w >= wm.min()) & (w <= wm.max()), np.maximum(fw(w), fb(w)), fb(w))


def smooth_unit(wave, cube, native=None, tag=''):
    """Smooth spectra (wave axis first) to the adopted resolution and restore each spectrum's integral
    (int F_nu dnu, computed as int F_nu c/lam^2 dlam). Logs where an input is broader than the target."""
    c = np.asarray(cube, float)
    flat = c.reshape(len(wave), -1)
    I0 = np.trapz(flat * (C_ANG / wave**2)[:, None], wave, axis=0)
    sm = RES.smooth_to_res(wave, flat, wmax=HIR.IR_HI * 1.0001, native_sigma=native)   # .res defined to 5.5 um
    I1 = np.trapz(sm * (C_ANG / wave**2)[:, None], wave, axis=0)
    ok = (I0 > 0) & (I1 > 0)
    sm[:, ok] *= (I0[ok] / I1[ok])[None, :]
    if native is not None:
        bad = []
        for lo, hi, kind, v in RES.ADOPTED:
            m = (wave >= lo) & (wave < min(hi, HIR.IR_HI))
            if not m.any():
                continue
            lam = wave[m]
            sig_t = RES.sigma_kms(lam) / 299792.458 * lam
            frac = np.mean(native(lam) > sig_t)
            if frac > 0:
                bad.append(f'{lo:.0f}-{hi:.0f} A: {100 * frac:.0f}% of pixels')
        if bad:
            log(f'[{tag}] input natively broader than the adopted resolution (not sharpened): ' + '; '.join(bad))
    log(f'[{tag}] smoothed to the adopted resolution (semiemp.res); integral restored (max change '
        f'{np.nanmax(np.abs(I1[ok] / I0[ok] - 1)) if ok.any() else 0:.2e})')
    return sm.reshape(c.shape)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('which', nargs='?', default='all', choices=['all', 'brown', 'leitherer', 'powr_ob', 'powr_wr'])
    args = ap.parse_args()
    wave = np.loadtxt(GRID_FILE)
    os.makedirs(VAL, exist_ok=True)
    log(f'format_hotstars {time.strftime("%Y-%m-%d %H:%M")}: grid {len(wave)} points; all FSPS nspec_wmb* '
        f'and nlamwr must equal {len(wave)}')
    todo = ['brown', 'leitherer', 'powr_ob', 'powr_wr'] if args.which == 'all' else [args.which]
    brown = None
    if 'brown' in todo or 'leitherer' in todo:
        brown = build_brown(wave)
    if 'brown' in todo:
        brown_raw = brown
        brown = {z: smooth_unit(wave, c, brown_native(), f'brown z{z:+.1f}') for z, c in brown_raw.items()}
        write_brown(wave, brown)
        with PdfPages(os.path.join(VAL, 'brown_validation.pdf')) as pdf:
            i5 = np.argmin(np.abs(wave - 5000.))
            LT, LG = np.meshgrid(np.log10(BROWN_TEFF), BROWN_LOGG, indexing='ij')
            v_coverage(pdf, 'Brown/TLUSTY', [(f'[M/H]={z:+.0f}', [(LT.ravel(), LG.ravel(), dict(ls='', marker='.', color='0.85', label='grid')),
                                                               (LT[c[i5] > 0], LG[c[i5] > 0], dict(ls='', marker='s', mfc='none', mec='k', ms=4, label='model present'))])
                                             for z, c in brown.items()])
            specs = [(f'{BROWN_TEFF[i]} K g{BROWN_LOGG[j]}', brown[0.][:, i, j], BROWN_TEFF[i])
                     for i in range(0, len(BROWN_TEFF), 3) for j in [8, 12, 16] if brown[0.][i5, i, j] > 0]
            v_norm_planck(pdf, 'Brown/TLUSTY', wave, specs)
            v_lines(pdf, 'Brown/TLUSTY', wave, [(s[0], s[1]) for s in specs])
            old = {z: os.path.join(OLD_HOT, 'Brown1996', f'Brown1996z{10**z*ZSUN:.4f}.spec.gz') for z in BROWN_LOGZ}
            v_regression(pdf, 'Brown/TLUSTY', wave, brown, old, len(BROWN_TEFF), len(BROWN_LOGG),
                         lambda k, i, j: f'[M/H]={k:+.0f} {BROWN_TEFF[i]} K logg {BROWN_LOGG[j]}',
                         [(4, 8), (13, 8), (20, 10), (30, 14)])
            v_vs_wmbasic(pdf, 'Brown/TLUSTY', wave,
                         lambda lt, lg: brown[0.][:, np.argmin(np.abs(np.log10(BROWN_TEFF) - lt)), np.argmin(np.abs(BROWN_LOGG - lg))])
    if 'leitherer' in todo:
        cubes, logt_o, logg_o, good, info = build_leitherer(wave, brown_raw if 'brown' in todo else brown)
        cubes = {z: smooth_unit(wave, c, leitherer_native(), f'leitherer z{z:+.1f}') for z, c in cubes.items()}
        write_leitherer(wave, cubes, logt_o, logg_o)
        with PdfPages(os.path.join(VAL, 'leitherer_validation.pdf')) as pdf:
            LT, LG = np.meshgrid(logt_o, logg_o, indexing='ij')
            v_coverage(pdf, 'Leitherer2010', [(f'[M/H]={z:+.1f}', [
                (LT.ravel(), LG.ravel(), dict(ls='', marker='.', color='0.85', label='output grid')),
                (LT[good & ~d['has_wmb']], LG[good & ~d['has_wmb']], dict(ls='', marker='s', mfc='none', mec='r', ms=5, label='Brown only')),
                (LT[d['has_wmb']], LG[d['has_wmb']], dict(ls='', marker='s', mfc='none', mec='k', ms=5, label='WM-Basic + Brown')),
                (d['lt'], d['lg'], dict(ls='', marker='x', color='b', label='WM-Basic models'))]) for z, d in info.items()][:3])
            z0 = 0.0
            specs = [(f'{10**logt_o[i]:.0f} K g{logg_o[j]}', cubes[z0][:, i, j], 10**logt_o[i]) for i, j in zip(*np.where(info[z0]['has_wmb']))]
            v_norm_planck(pdf, 'Leitherer2010', wave, specs)
            v_lines(pdf, 'Leitherer2010', wave, [(s[0], s[1]) for s in specs])
            # joins
            fig, axs = plt.subplots(1, 2, figsize=(15, 4.5))
            for lab, f, _ in specs[:: max(1, len(specs) // 8)]:
                for ax, (lo, hi) in zip(axs, [(850, 960), (2850, 3200)]):
                    m = (wave > lo) & (wave < hi); plot_rast(ax, wave[m], f[m], lw=0.6, label=lab)
            for ax, e in zip(axs, (900, 3000)):
                ax.axvline(e, color='k', ls='--', lw=0.6); ax.set_yscale('log')
            axs[0].legend(fontsize=6); fig.suptitle('Leitherer2010: WM-Basic/Brown joins (dashed)')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
            old = {z: os.path.join(OLD_HOT, 'Leitherer2010', f'Leitherer2010z{10**z*ZSUN:.4f}.spec.gz') for z in LEITH_LOGZ}
            v_regression(pdf, 'Leitherer2010', wave, cubes, old, len(logt_o), len(logg_o),
                         lambda k, i, j: f'[M/H]={k:+.1f} {10**logt_o[i]:.0f} K logg {logg_o[j]}',
                         [tuple(x) for x in np.argwhere(info[0.0]['has_wmb'])[::6][:4]])
            v_vs_wmbasic(pdf, 'Leitherer2010', wave,
                         lambda lt, lg: cubes[0.0][:, np.argmin(np.abs(logt_o - lt)), np.argmin(np.abs(logg_o - lg))])
    if 'powr_ob' in todo:
        cubes, scl = build_powr_ob(wave)
        cubes = {z: smooth_unit(wave, c, None, f'powr_ob Z/Zsun={z:.3f}') for z, c in cubes.items()}
        write_powr_ob(wave, cubes)
        with PdfPages(os.path.join(VAL, 'powr_ob_validation.pdf')) as pdf:
            i5 = np.argmin(np.abs(wave - 5000.))
            LT, LG = np.meshgrid(np.log10(POWR_TEFF), POWR_LOGG, indexing='ij')
            v_coverage(pdf, 'PoWR OB', [(f'Z/Zsun={z:.3f}', [(LT.ravel(), LG.ravel(), dict(ls='', marker='.', color='0.85', label='grid')),
                                                           (LT[c[i5] > 0], LG[c[i5] > 0], dict(ls='', marker='s', mfc='none', mec='k', ms=4, label='model present'))])
                                       for z, c in cubes.items()])
            specs = [(f'{POWR_TEFF[i]} K g{POWR_LOGG[j]}', cubes[1.][:, i, j], POWR_TEFF[i])
                     for i in range(0, len(POWR_TEFF), 4) for j in range(0, len(POWR_LOGG), 4) if cubes[1.][i5, i, j] > 0]
            v_norm_planck(pdf, 'PoWR OB', wave, specs)
            v_lines(pdf, 'PoWR OB', wave, [(s[0], s[1]) for s in specs])
            s = np.array([(x[3], x[4]) for x in scl])
            fig, ax = plt.subplots(figsize=(8, 4)); ax.hist(s[:, 0], 40, alpha=0.6, label='UV'); ax.hist(s[:, 1], 40, alpha=0.6, label='optical')
            ax.set_xlabel('median line-spectrum -> SED warp'); ax.legend(); ax.set_title('PoWR OB: median warp per band')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
            fig, axs = plt.subplots(1, 3, figsize=(17, 4.5))
            for lab, f, _ in specs[:: max(1, len(specs) // 8)]:
                for ax, (lo, hi) in zip(axs, [(880, 960), (3000, 3200), (9700, 10400)]):
                    m = (wave > lo) & (wave < hi); plot_rast(ax, wave[m], f[m], lw=0.6, label=lab)
            for ax in axs:
                ax.set_yscale('log')
            axs[0].legend(fontsize=6); fig.suptitle('PoWR OB: joins (SED | UV line spectrum | optical line spectrum | SED)')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
            old = {z: os.path.join(OLD_HOT, 'PoWR', f'PoWR_z{z*ZSUN:.4f}.spec.gz') for z in cubes}
            v_regression(pdf, 'PoWR OB', wave, cubes, old, len(POWR_TEFF), len(POWR_LOGG),
                         lambda k, i, j: f'Z/Zsun={k:.3f} {POWR_TEFF[i]} K logg {POWR_LOGG[j]}',
                         [(5, 2), (15, 7), (25, 10), (35, 12)])
            v_vs_wmbasic(pdf, 'PoWR OB', wave,
                         lambda lt, lg: cubes[1.][:, np.argmin(np.abs(np.log10(POWR_TEFF) - lt)), np.argmin(np.abs(POWR_LOGG - lg))])
    if 'powr_wr' in todo:
        out = build_powr_wr(wave)
        for comp in list(out):
            lib, nmod = out[comp]                              # lib: (nz, nlogt, nwave)
            sm = smooth_unit(wave, np.moveaxis(lib, -1, 0), None, f'powr_wr {comp}')
            out[comp] = (np.moveaxis(sm, 0, -1), nmod)
        write_powr_wr(wave, out)
        with PdfPages(os.path.join(VAL, 'powr_wr_validation.pdf')) as pdf:
            for comp, (lib, nmod) in out.items():
                specs = [(f'{comp} logT {WR_LOGT[i]:.2f}', lib[-1, i], 10**WR_LOGT[i]) for i in range(len(WR_LOGT)) if nmod[-1, i]]
                v_norm_planck(pdf, f'PoWR {comp} (MW)', wave, specs)
                fig, ax = plt.subplots(figsize=(9, 4))
                im = ax.imshow(nmod, aspect='auto', cmap='viridis'); fig.colorbar(im, label='models averaged')
                ax.set_yticks(range(len(WR_Z))); ax.set_yticklabels([z for z, _ in WR_Z])
                ax.set_xticks(range(len(WR_LOGT))); ax.set_xticklabels(WR_LOGT, rotation=60)
                ax.set_title(f'PoWR {comp}: models per (Z, logT) node'); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
                # regression vs old Zall file
                oldf = os.path.join(OLD_HOT, f'PoWR_{comp}', f'PoWR_{comp}_Zall.spec')
                if os.path.exists(oldf):
                    lines = open(oldf).read().split('\n')
                    wold = np.array(lines[0].split(), dtype=float)
                    fig, axs = plt.subplots(1, 2, figsize=(15, 4.5))
                    ratios = []
                    k = 1
                    for kz in range(len(WR_Z)):
                        for it in range(len(WR_LOGT)):
                            fo = np.array(lines[k + 1].split(), dtype=float); k += 2
                            if nmod[kz, it] and fo.max() > 0:
                                nn = rebin(wave, lib[kz, it], wold)
                                m = (wold > 912) & (wold < 3e4) & (fo > 0)
                                ratios.append(np.sum(nn[m]) / np.sum(fo[m]))
                                if kz == len(WR_Z) - 1 and it % 4 == 0:
                                    for ax, (lo, hi) in zip(axs, [(90, 3e5), (3600, 7000)]):
                                        mo = (wold > lo) & (wold < hi); mn = (wave > lo) & (wave < hi)
                                        plot_rast(ax, wold[mo], fo[mo], lw=0.6, color='tab:orange')
                                        plot_rast(ax, wave[mn], lib[kz, it][mn], lw=0.4, color='k')
                    axs[0].set_xscale('log'); axs[0].set_yscale('log'); axs[1].set_yscale('log')
                    fig.suptitle(f'PoWR {comp} MW: old (orange) vs new (black)'); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
                    log(f'[powr_wr] {comp} regression new/old flux 912 A-3 um: median {np.median(ratios):.3f} '
                        f'[{np.min(ratios):.3f}, {np.max(ratios):.3f}] over {len(ratios)} spectra')
    open(os.path.join(VAL, f'report_{args.which}.txt'), 'w').write('\n'.join(REPORT) + '\n')
    print(f'\nreport: {os.path.join(VAL, f"report_{args.which}.txt")}')


if __name__ == '__main__':
    main()
