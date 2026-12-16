"""
Splice the per-library node spectra with the BT-Settl backbone (stage `splice`) and write the FSPS
library (stage `build`).

Per node (log Teff, logg, [M/H]) with a BT-Settl spectrum:
  1. backbone S = BT-Settl (alpha=0, bolometric) smoothed to the adopted library resolution where its
     stored sampling allows (< 10000 A), on the library grid 1680-24500 A
  2. empirical pieces where the node is covered:
        MILES 3540-7400 (scaled to S over 3540-7400)
        NGSL 1680-3540 (scaled to the current S over 3650-4100; blended 3520-3560)
        IRTF-ext 7400-8100 (scaled over 6950-7350; blended 7380-7420)
        IRTF std+ext 8100-24500 (scaled over 8050-8350; blended 8080-8120)
     a BT stretch between empirical pieces is tilted (log-linear) to match both neighbours
  3. 24450-54990 A: Husser+13 PHOENIX-ACES (alpha=0) smoothed to sigma 60 km/s (husser_ir), scaled to
     the current S over 23600-24400 and blended 24410-24490; BT where the node is outside the Husser
     grid (Teff < 2300 or > 12000 K)
  4. BT beyond 1680 / 54990 A scaled to the spectrum at the joins
  5. normalised to int F dlam = sigma Teff^4 and written as FSPS flux moments (x lam^2 / c / 4 pi)
"""
import os
import gzip
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from . import resolution as R
from . import interp as I
from . import husser_ir as H
from .alpha import library_grid

C_ANG = 299792458e10
C_KMS = 299792.458
SIGMA_SB = 5.670374e-5
HERE = os.path.dirname(os.path.abspath(__file__))
BT_DIR = os.path.join(HERE, '..', 'BT-Settl')
OUT_DIR = os.path.join(HERE, '..', 'SEMIEMP')
ZSUN = 0.0134
LIB_LO, LIB_HI = 1680., 24500.     # empirical libraries
OUT_HI = H.IR_HI                   # end of the homogenised (sigma 60 km/s) range: Husser to 5.5 um
HUS_WIN = (23600., 24400.)         # A, window where the Husser piece is scaled to the spectrum
HUS_JOIN, HUS_HALF = 24450., 40.   # A, Husser blended in over 24410-24490
JOIN_WIN = 60.          # A, half width of the windows used to scale BT outside the library range
MIN_RUN = 25            # px; shorter runs of valid interpolated pixels are replaced by tilted BT
# float32 mantissa bits kept in the output files (of 23). 23 = full precision (since 2026-12 the library
# files are distributed as release assets rather than kept in git, so the < 100 MB GitHub limit no longer
# applies; before, 16 bits kept the gzipped files below it)
MANTISSA_BITS = 23


def round_mantissa(a, keep=MANTISSA_BITS):
    """float32 array rounded to nearest with `keep` mantissa bits (the dropped bits are zero, so the
    files compress much better); relative change <= 2^-(keep+1)."""
    a = np.ascontiguousarray(a, dtype=np.float32)
    drop = 23 - keep
    if drop <= 0:
        return a
    b = a.view(np.uint32)
    b = (b + np.uint32(1 << (drop - 1))) & np.uint32((0xFFFFFFFF >> drop) << drop)
    return b.view(np.float32)


def output_grid():
    """BT grid below 1680 A (90-900 A coarse; 900-1680 A the constant-R grid of resolution.fuv_grid(), R = 6500
    at 2.5 px per FWHM) and above 54990 A; inside: 1.0 A (NGSL 3 A FWHM), 2.0 A (NGSL 6.6 A),
    0.9 A (MILES 2.51 A), 50 km/s 7400-54990 A (IRTF and Husser, sigma 60 km/s)."""
    wbt = np.loadtxt(os.path.join(BT_DIR, 'btsettl.lambda'))
    a = np.arange(1680., 3060., 1.0)
    b = np.arange(3060., 3540., 2.0)
    c = np.arange(3540., 7400., 0.9)
    n = int(np.log(OUT_HI / 7400.) / np.log1p(H.DV_OUT / C_KMS)) + 1
    d = 7400. * np.exp(np.arange(n) * np.log1p(H.DV_OUT / C_KMS))
    d = d[d <= OUT_HI]                 # same points as husser_ir.ir_grid()
    inner = np.concatenate([a, b, c, d])
    return np.concatenate([wbt[wbt < LIB_LO], inner, wbt[wbt > inner[-1] * 1.001]])


def output_res(w):
    """sigma (km/s); positive wherever every spectrum is homogenised (R.FUV_LO .. OUT_HI: R = 6500 below
    1680 A, then the empirical libraries' resolution), -0 outside (FSPS convention: undefined)."""
    s = R.sigma_kms(w)
    s[~np.isfinite(s) | (w > OUT_HI * 1.0001)] = -0.0
    return s


def load_bt_cube(logz):
    """BT-Settl FSPS library for one [M/H]: (wave, F_lambda cube [nwave, nlogt, nlogg])."""
    wbt = np.loadtxt(os.path.join(BT_DIR, 'btsettl.lambda'))
    lt = np.loadtxt(os.path.join(BT_DIR, 'logt.dat'))
    lg = np.loadtxt(os.path.join(BT_DIR, 'logg.dat'))
    fn = os.path.join(BT_DIR, f'btsettl_z{10 ** logz * ZSUN:.4f}.spectra.bin')
    # templates are kept uncompressed since the release split (2026-12-16); older gzipped trees still read
    with (open(fn, 'rb') if os.path.exists(fn) else gzip.open(fn + '.gz', 'rb')) as fh:
        cube = np.frombuffer(fh.read(), dtype=np.float32).reshape((len(wbt), len(lt), len(lg)), order='F')
    conv = wbt ** 2 / C_ANG / (4 * np.pi)
    return wbt, cube / conv[:, None, None]


def smooth_bt(wbt, F):
    """Smooth BT spectra (F: [nwave, nnode]) on the BT grid to the adopted resolution wherever it is defined
    (R = 6500 at 900-1680 A on the shared constant-R grid, NGSL/MILES/IRTF values up to OUT_HI), with
    resolution.smooth_to_res (native = one grid step, flux-conserving binning)."""
    # raw SVO sampling <= 0.11 A (median 0.09-0.10) below 1680 A, flux-conservingly binned onto this grid;
    # elsewhere far finer than the target
    return R.smooth_to_res(wbt, F, wmax=OUT_HI * 1.0001,
                           native_sigma=lambda w: np.where(w < R.FUV_HI, 0.10 / np.sqrt(12.), 0.))


def _scale(a, b, w, lo, hi):
    """ratio of integrals of a and b over [lo, hi] (finite pixels in both)."""
    m = (w >= lo) & (w <= hi) & np.isfinite(a) & np.isfinite(b) & (a > 0) & (b > 0)
    if m.sum() < 5:
        return np.nan
    return np.trapz(a[m], w[m]) / np.trapz(b[m], w[m])


def _blend(S, P, w, at, half):
    """S (current) <- P (piece) for w > at, linear blend over at +- half; P assumed finite there."""
    x = np.clip((w - (at - half)) / (2 * half), 0, 1)
    return np.where(np.isfinite(P), (1 - x) * S + x * P, S)


def splice_node(g, bt_s, pieces):
    """g: library grid; bt_s: smoothed BT on g; pieces: dict name -> flux on g (NaN outside/invalid)
    Returns (S, source label array, log)."""
    S = bt_s.copy()
    src = np.zeros(len(g), np.int8)          # 0 BT, 1 NGSL, 2 MILES, 3 IRTF-ext, 4 IRTF, 5 Husser
    info = {}
    pieces = {k: _drop_islands(v) for k, v in pieces.items()}
    M = pieces.get('miles')
    if M is not None:
        k = _scale(S, M, g, 3540., 7400.)
        if np.isfinite(k):
            m = (g >= 3540.) & (g < 7400.) & np.isfinite(M)
            S[m], src[m] = k * M[m], 2
            info['k_miles'] = k
    N = pieces.get('ngsl')
    if N is not None:
        k = _scale(S, N, g, 3650., 4100.)
        if np.isfinite(k):
            m = (g < 3560.) & np.isfinite(N)
            Sn = S.copy()
            Sn[m] = k * N[m]
            x = np.clip((g - 3520.) / 40., 0, 1)              # NGSL below 3520, current S above 3560
            S = np.where(m, (1 - x) * Sn + x * S, S)
            src[(g < 3540.) & m] = 1
            info['k_ngsl'] = k
    X = pieces.get('irtfx')
    if X is not None:
        k = _scale(S, X, g, 6950., 7350.)
        if np.isfinite(k):
            m = (g > 7380.) & (g < 8120.) & np.isfinite(X)
            P = np.where(m, k * X, np.nan)
            S = _blend(S, P, g, 7400., 20.)
            src[(g >= 7400.) & m] = 3
            info['k_irtfx'] = k
    Ir = pieces.get('irtf')
    if Ir is not None:
        k = _scale(S, Ir, g, 8050., 8350.) if X is not None else _scale(S, Ir, g, 8100., 8600.)
        if np.isfinite(k):
            m = (g > 8080.) & np.isfinite(Ir)
            P = np.where(m, k * Ir, np.nan)
            S = _blend(S, P, g, 8100., 20.)
            src[(g >= 8100.) & m] = 4
            info['k_irtf'] = k
    Hu = pieces.get('husser')
    if Hu is not None:
        k = _scale(S, Hu, g, *HUS_WIN)
        if np.isfinite(k):
            m = (g > HUS_JOIN - HUS_HALF) & np.isfinite(Hu)
            P = np.where(m, k * Hu, np.nan)
            S = _blend(S, P, g, HUS_JOIN, HUS_HALF)
            src[(g >= HUS_JOIN) & m] = 5
            info['k_husser'] = k
    # BT stretches between empirical pieces: log-linear tilt to match both neighbours
    emp = src > 0
    if emp.any():
        lab = np.r_[0, np.cumsum(np.abs(np.diff(emp.astype(int))))]
        for L_ in np.unique(lab[~emp]):
            m = (lab == L_) & ~emp
            i0, i1 = np.where(m)[0][[0, -1]]
            left = _anchor(S, bt_s, emp, i0 - 1, -1) if i0 > 0 and emp[i0 - 1] else None
            right = _anchor(S, bt_s, emp, i1 + 1, +1) if i1 + 1 < len(g) and emp[i1 + 1] else None
            if left is None and right is None:
                continue
            if left is None:
                left = right
            if right is None:
                right = left
            t = (np.log(g[m]) - np.log(g[i0])) / max(np.log(g[i1]) - np.log(g[i0]), 1e-9)
            S[m] = bt_s[m] * np.exp(left + (right - left) * t)
    return S, src, info


def _drop_islands(P, min_run=MIN_RUN):
    """blank runs of finite pixels shorter than min_run (isolated survivors between pixels the node
    interpolation left NaN), so each gap is filled by one tilted BT stretch."""
    ok = np.isfinite(P)
    if ok.all() or not ok.any():
        return P
    e = np.diff(np.r_[0, ok.astype(np.int8), 0])
    st, en = np.where(e == 1)[0], np.where(e == -1)[0]
    P = P.copy()
    for a, b in zip(st, en):
        if b - a < min_run:
            P[a:b] = np.nan
    return P


def _anchor(S, bt_s, emp, i, step, n=10):
    """median log(S/BT) over up to n empirical pixels starting at i going outward (skipping
    pixels where either is non-positive); None if no usable pixel."""
    idx = np.arange(i, i + step * n, step)
    idx = idx[(idx >= 0) & (idx < len(S))]
    idx = idx[emp[idx] & (S[idx] > 0) & (bt_s[idx] > 0) & np.isfinite(S[idx])]
    return float(np.median(np.log(S[idx] / bt_s[idx]))) if len(idx) else None


def bin_to(w_in, f_in, w_out):
    """flux-conserving rebin (bin-averaged) of f_in onto w_out (both ascending)."""
    e = np.concatenate([[w_out[0] - 0.5 * (w_out[1] - w_out[0])], 0.5 * (w_out[1:] + w_out[:-1]),
                        [w_out[-1] + 0.5 * (w_out[-1] - w_out[-2])]])
    cf = np.concatenate([[0.], np.cumsum(0.5 * (f_in[1:] + f_in[:-1]) * np.diff(w_in))])
    c = np.interp(e, w_in, cf)
    return np.diff(c) / np.diff(e)


def build(write=True, verbose=True):
    """Splice every BT node at every [M/H]; write semiemp_z*.spectra.bin (+ lambda, res, logt, logg,
    zlegend) to SEMIEMP/, and splice_summary.npz (sources, scale factors) for validation."""
    g = library_grid()
    inlib = (g >= LIB_LO) & (g <= LIB_HI)
    g = g[inlib]
    nlib = len(g)
    H.build_cache(verbose=verbose)
    hus = H.HusserIR()
    hw = H.ir_grid()
    g = np.concatenate([g, hw[hw > g[-1] * (1 + 1e-6)]])      # working grid: library + Husser IR
    wout = output_grid()
    conv = (wout ** 2 / C_ANG / (4 * np.pi))
    nodes = {}
    for name, *_ in I.SEGS:
        d = np.load(os.path.join(I.STACK_DIR, f'nodes_{name}.npz'))
        full = library_grid()
        sel = (full >= d['grid'][0] - 1e-6) & (full <= d['grid'][-1] + 1e-6)
        pos = np.searchsorted(g, full[sel & inlib])
        nodes[name] = dict(idx={tuple(x): i for i, x in enumerate(d['idx'])}, spec=d['spec'],
                           cols=np.where(inlib[sel])[0], pos=pos, zz=d['zz'])
    lt, lg, zz = I.bt_nodes()
    summary = dict(src_frac=np.zeros((len(zz), len(lt), len(lg), 5), np.float32),
                   filled=np.zeros((len(zz), len(lt), len(lg)), bool),
                   kfac=np.full((len(zz), len(lt), len(lg), 5), np.nan, np.float32),
                   husser=np.zeros((len(zz), len(lt), len(lg)), bool))
    nbad = 0
    for iz, z in enumerate(zz):
        wbt, cube = load_bt_cube(z)
        flat = cube.reshape(len(wbt), -1)
        filled = flat[np.argmin(np.abs(wbt - 5000.))] > 0
        Fs = np.zeros_like(flat)
        Fs[:, filled] = smooth_bt(wbt, flat[:, filled].astype(np.float64))
        out = np.zeros((len(wout), flat.shape[1]), np.float32)
        lo_m, hi_m = wout < LIB_LO, wout > g[-1]
        for n in np.where(filled)[0]:
            it, ig = np.unravel_index(n, (len(lt), len(lg)))
            bt_s = np.interp(g, wbt, Fs[:, n])
            pieces = {}
            for name, d in nodes.items():
                j = d['idx'].get((iz, it, ig))
                if j is None:
                    continue
                f = np.full(len(g), np.nan)
                f[d['pos']] = np.exp(d['spec'][j][d['cols']])
                pieces[name] = f
            lh = hus(10 ** lt[it], lg[ig], z) if hus.c else None
            if lh is not None:
                pieces['husser'] = np.interp(g, hw, np.exp(lh - lh.max()), left=np.nan, right=np.nan)
            S, src, info = splice_node(g, bt_s, pieces)
            bad = ~np.isfinite(S)
            if bad.any():
                nbad += 1
                if nbad <= 10:
                    print(f'  non-finite splice at z={z:+.1f} logT={lt[it]:.4f} logg={lg[ig]:.2f}: '
                          f'{bad.sum()} px, {g[bad].min():.0f}-{g[bad].max():.0f} A -> BT', flush=True)
                S[bad], src[bad] = bt_s[bad], 0
            # outside the library range: raw BT scaled at the joins
            spec = np.empty(len(wout))
            spec[~lo_m & ~hi_m] = bin_to(g, S, wout[~lo_m & ~hi_m])
            kl = _scale(S, np.interp(g, wbt, Fs[:, n]), g, LIB_LO, LIB_LO + 2 * JOIN_WIN)
            kh = _scale(S, np.interp(g, wbt, flat[:, n]), g, g[-1] * 0.98, g[-1])
            # below the library: BT smoothed to R = 6500 (900-1680 A; output grid = BT grid there)
            spec[lo_m] = Fs[np.searchsorted(wbt, wout[lo_m]), n] * (kl if np.isfinite(kl) else 1.)
            spec[hi_m] = np.interp(wout[hi_m], wbt, flat[:, n]) * (kh if np.isfinite(kh) else 1.)
            spec = np.clip(spec, 0, None)
            T = 10 ** lt[it]
            spec *= SIGMA_SB * T ** 4 / np.trapz(spec, wout)
            out[:, n] = spec * conv
            summary['filled'][iz, it, ig] = True
            for s in range(5):                                  # fractions of 1680-24500 A
                summary['src_frac'][iz, it, ig, s] = np.mean(src[:nlib] == s)
            summary['husser'][iz, it, ig] = np.any(src == 5)
            for k_, key in enumerate(('k_ngsl', 'k_miles', 'k_irtfx', 'k_irtf', 'k_husser')):
                summary['kfac'][iz, it, ig, k_] = info.get(key, np.nan)
        if verbose:
            sf = summary['src_frac'][iz][summary['filled'][iz]]
            print(f'[M/H]={z:+.1f}: {filled.sum()} nodes; with MILES {np.sum(sf[:, 2] > 0)}, NGSL {np.sum(sf[:, 1] > 0)}, '
                  f'IRTF-ext {np.sum(sf[:, 3] > 0)}, IRTF {np.sum(sf[:, 4] > 0)}, '
                  f'Husser IR {summary["husser"][iz].sum()}', flush=True)
        if write:
            cube_out = out.reshape(len(wout), len(lt), len(lg))
            assert np.all(np.isfinite(cube_out)) and np.all(cube_out >= 0)
            fn = os.path.join(OUT_DIR, f'semiemp_z{10 ** z * ZSUN:.4f}.spectra.bin')
            round_mantissa(cube_out.astype(np.float32).T).tofile(fn)
    if write:
        np.savetxt(os.path.join(OUT_DIR, 'semiemp.lambda'), wout, fmt='%12.4f')
        np.savetxt(os.path.join(OUT_DIR, 'semiemp.res'), output_res(wout), fmt='%.4f')
        np.savetxt(os.path.join(OUT_DIR, 'zlegend.dat'), 10 ** zz * ZSUN, fmt='%6.4f')
        np.savetxt(os.path.join(OUT_DIR, 'logt.dat'), lt, fmt='%.6f')
        np.savetxt(os.path.join(OUT_DIR, 'logg.dat'), lg, fmt='%.2f')
        np.savez(os.path.join(OUT_DIR, 'splice_summary.npz'), wave=wout, logt=lt, logg=lg, zz=zz, **summary)
        print(f'nspec = {len(wout)}')
    return summary
