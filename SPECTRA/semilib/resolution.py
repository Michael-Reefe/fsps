"""
Spectral resolution per segment (stage `resolution`).

Adopted: NGSL FWHM 3.0 A (< 3060 A, E-MILES), 6.6 A (3060-3540 A, measured vs MILES; E-MILES 5.0);
MILES FWHM 2.51 A (3540-7400 A); IRTF sigma 60 km/s (E-MILES) from 7400 A. NGSL G750L (~14 A FWHM)
is not used (IRTF is ~3x sharper there; see SEMIEMP/validation/resolution_report.txt). Confirmation: for stars in two libraries, fit the Gaussian kernel
that broadens the sharper spectrum onto the other (multiplicative Legendre continuum free),
in sliding windows, and convert to the broader library's FWHM using the sharper library's value.
"""
import os
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar

from . import prep as P

C_KMS = P.C_KMS
MILES_FWHM = 2.51
# Far UV (below the empirical libraries): constant resolving power, set by the ULLYSES spectra (FUSE R~20000,
# COS R~18000-19000, STIS E140M R~45800) degraded to what every theory input can support: the coarsest FUV input
# used, Brown/TLUSTY (constant-R steps of 0.11-0.20 A), is sharp enough for R = 6500 at all wavelengths
# (Leitherer2010 WM-Basic, 0.34-0.56 A steps, is not, and is last in the hot-star priority). Below 900 A (no
# empirical data, coarse BT sampling) the resolution is undefined.
FUV_R = 6500.
FUV_LO, FUV_HI = 900., 1680.
FUV_PX_PER_FWHM = 2.5
ADOPTED = [  # (lo, hi, kind, value): FWHM in A ('fwhm'), sigma in km/s ('sigma') or resolving power ('R')
    (FUV_LO, FUV_HI, 'R', FUV_R),        # ULLYSES (FUSE, COS, STIS) and all theory below 1680 A
    (FUV_HI, 3060., 'fwhm', 3.0),        # NGSL G230LB (E-MILES)
    (3060., 3540., 'fwhm', 6.6),         # NGSL G430L: same-star fits vs MILES (E-MILES quotes 5.0)
    (3540., 7400., 'fwhm', MILES_FWHM),  # MILES / sMILES
    (7400., 5.5e5, 'sigma', 60.0),       # IRTF std + ext (E-MILES); NGSL G750L (~14 A) not used
]
# Segment -> library (user decision): NGSL < 3540 | MILES/sMILES 3540-7400 | IRTF > 7400 | BT-Settl elsewhere
SEGMENTS = [(1680., 3540., 'ngsl'), (3540., 7400., 'miles'), (7400., 25000., 'irtf')]


def fit_kernel(wa, fa, wb, fb, lo, hi, npoly=6, step=0.25):
    """sigma (A) of the Gaussian that, applied to a (sharper), best matches b, on a linear grid of
    `step` A in [lo, hi]; continuum = Legendre polynomial of order npoly (refit at each sigma)."""
    g = np.arange(lo, hi, step)
    a = np.interp(g, wa, fa)
    b = np.interp(g, wb, fb)
    x = np.linspace(-1, 1, len(g))
    V = np.polynomial.legendre.legvander(x, npoly)

    def chi(sig):
        am = gaussian_filter1d(a, sig / step) if sig > 0.02 else a
        A = V * am[:, None]
        c, *_ = np.linalg.lstsq(A, b, rcond=None)
        r = b - A @ c
        return np.sum(r[10:-10] ** 2)
    res = minimize_scalar(chi, bounds=(0.0, 12.0), method='bounded', options={'xatol': 0.01})
    return res.x, chi(res.x)


def measure(pairs, windows, sharp_fwhm):
    """pairs: list of (wa, fa, ga, wb, fb, gb); returns DataFrame of broader-library FWHM per window."""
    rows = []
    for i, (wa, fa, ga, wb, fb, gb) in enumerate(pairs):
        for lo, hi in windows:
            if wa[ga].min() > lo or wa[ga].max() < hi or wb[gb].min() > lo or wb[gb].max() < hi:
                continue
            s, _ = fit_kernel(wa[ga], fa[ga], wb[gb], fb[gb], lo, hi)
            fw_a = sharp_fwhm(0.5 * (lo + hi))
            rows.append(dict(star=i, lo=lo, hi=hi, sig_k=s, fwhm_b=np.sqrt(fw_a ** 2 + (2.3548 * s) ** 2)))
    return pd.DataFrame(rows)


def sigma_kms(w):
    """Adopted instrumental sigma (km/s) at wavelengths w (NaN where undefined: below FUV_LO)."""
    w = np.asarray(w, float)
    out = np.full_like(w, np.nan)
    for lo, hi, kind, v in ADOPTED:
        m = (w >= lo) & (w < hi)
        if kind == 'fwhm':
            out[m] = v / 2.3548 / w[m] * C_KMS
        elif kind == 'R':
            out[m] = C_KMS / v / 2.3548
        else:
            out[m] = v
    return out


def fuv_grid():
    """Wavelength grid FUV_LO..FUV_HI (exclusive), uniform in ln lambda with FUV_PX_PER_FWHM pixels per
    FWHM at R = FUV_R; shared by the BT-Settl build, the semi-empirical library and the hot-star grids."""
    dl = 1. / (FUV_PX_PER_FWHM * FUV_R)
    n = int(np.floor(np.log(FUV_HI / FUV_LO) / dl))
    w = FUV_LO * np.exp(np.arange(n + 1) * dl)
    return w[w < FUV_HI * (1 - 1e-9)]


def smooth_to_res(wave, F, wmax=None, native_px=1.0, native_sigma=None):
    """Smooth spectra F[nwave, ...] on `wave` to the adopted resolution, segment by segment of ADOPTED (below
    wmax; nothing where the resolution is undefined). Within a segment the work variable is lambda (constant
    FWHM) or ln lambda (constant sigma / R); the native resolution is taken as a boxcar of `native_px` grid
    steps (flux-conserving binning onto this grid) and the Gaussian adds the difference in quadrature. Each
    segment is extended by 5 sigma into its neighbours. native_sigma: optional callable lambda -> sigma (A) of
    the input's own resolution before it was binned onto this grid (e.g. its sampling step / sqrt(12)); added in
    quadrature to the grid pixel. Where the native width already reaches the target nothing is done (the input
    is then broader than the adopted resolution: such inputs must not be used there). Each (interpolated onto the segment's own spacing) so that
    the convolution has no edge effects; where the grid is not uniform in the work variable it is resampled
    to a uniform one and back. Returns a new float64 array."""
    wave = np.asarray(wave, float)
    F = np.asarray(F, float)
    out = F.copy()
    for lo, hi, kind, v in ADOPTED:
        if wmax is not None and lo >= wmax:
            continue
        hi_ = min(hi, wmax) if wmax is not None else hi
        m = (wave >= lo) & (wave < hi_)
        if m.sum() < 5:
            continue
        logs = kind in ('R', 'sigma')
        u = np.log(wave) if logs else wave
        um = u[m]
        du = np.diff(um)
        step = np.median(du)
        if kind == 'fwhm':
            sig_t = v / 2.3548
        elif kind == 'R':
            sig_t = 1. / v / 2.3548
        else:
            sig_t = v / C_KMS
        sig_n = native_px * step / np.sqrt(12.)
        if native_sigma is not None:
            sa = float(np.median(np.asarray(native_sigma(wave[m]), float) / (wave[m] if logs else 1.)))
            sig_n = np.hypot(sig_n, sa)
        if sig_t <= sig_n:
            continue
        sx = np.sqrt(sig_t ** 2 - sig_n ** 2) / step                     # extra sigma in pixels
        pad = int(np.ceil(5 * sx)) + 2
        uniform = np.max(np.abs(du / step - 1)) < 1e-3
        ug = um if uniform else np.arange(um[0], um[-1] + 0.5 * step, step)
        ue = np.concatenate([ug[0] - step * np.arange(pad, 0, -1), ug, ug[-1] + step * np.arange(1, pad + 1)])
        flat = F.reshape(len(wave), -1)
        ext = np.empty((len(ue), flat.shape[1]))
        for j in range(flat.shape[1]):
            ext[:, j] = np.interp(ue, u, flat[:, j])
        if uniform:
            ext[pad:pad + len(ug)] = flat[m]                              # exact native samples inside
        sm = gaussian_filter1d(ext, sx, axis=0, mode='nearest')[pad:pad + len(ug)]
        if uniform:
            out.reshape(len(wave), -1)[m] = sm
        else:
            o = out.reshape(len(wave), -1)
            for j in range(flat.shape[1]):
                o[m, j] = np.interp(um, ug, sm[:, j])
    return out
