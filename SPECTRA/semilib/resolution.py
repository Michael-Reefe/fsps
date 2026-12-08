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
ADOPTED = [  # (lo, hi, kind, value): FWHM in A ('fwhm') or sigma in km/s ('sigma')
    (0., 3060., 'fwhm', 3.0),            # NGSL G230LB (E-MILES)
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
    """Adopted instrumental sigma (km/s) at wavelengths w."""
    w = np.asarray(w, float)
    out = np.full_like(w, np.nan)
    for lo, hi, kind, v in ADOPTED:
        m = (w >= lo) & (w < hi)
        if kind == 'fwhm':
            out[m] = v / 2.3548 / w[m] * C_KMS
        else:
            out[m] = v
    return out
