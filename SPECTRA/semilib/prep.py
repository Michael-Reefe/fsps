"""
Per-library preparation checks and corrections (stage `prep`):
  * wavelength medium / velocity zero point by cross-correlation against MILES (vacuum),
  * NGSL extinction: E(B-V) fitted from NGSL/MILES vs known E(B-V) (reliability check),
  * IRTF-ext flux units vs NGSL / IRTF std in their overlap.
"""
import os
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
import extinction

from . import io_libs as L

C_KMS = 299792.458
R_V = 3.1


def loglam_grid(w0, w1, dv=10.0):
    """log-uniform grid with velocity step dv km/s."""
    n = int(np.log(w1 / w0) / np.log1p(dv / C_KMS))
    return w0 * np.exp(np.arange(n) * np.log1p(dv / C_KMS))


def resample(w, f, good, wn):
    m = good & np.isfinite(f)
    out = np.interp(wn, w[m], f[m], left=np.nan, right=np.nan)
    # blank resampled points that fall in masked gaps wider than 2 native pixels
    if (~m).any():
        bad = np.interp(wn, w, (~m).astype(float)) > 0.5
        out[bad] = np.nan
    return out


def continuum_divide(w, f, width_kms=3000.):
    """Divide by a running-median-free smooth continuum (Gaussian in velocity) for xcorr."""
    dv = np.median(np.diff(np.log(w))) * C_KMS
    s = gaussian_filter1d(np.nan_to_num(f), width_kms / dv)
    return f / s - 1.0


def xcorr_shift(wa, fa, wb, fb, w0, w1, dv=5.0, vmax=600., smooth_kms=None):
    """Velocity (km/s) to ADD to spectrum a's wavelengths to align it with b
    (positive => a is blueshifted w.r.t. b). Both are resampled onto a common
    log grid in [w0, w1], continuum-divided, optionally smoothed to smooth_kms (sigma)."""
    g = loglam_grid(w0, w1, dv)
    a = np.interp(g, wa, fa)
    b = np.interp(g, wb, fb)
    if smooth_kms:
        a = gaussian_filter1d(a, smooth_kms / dv)
        b = gaussian_filter1d(b, smooth_kms / dv)
    a, b = continuum_divide(g, a), continuum_divide(g, b)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = np.where(ok, a, 0) - np.mean(a[ok]), np.where(ok, b, 0) - np.mean(b[ok])
    nl = int(vmax / dv)
    lags = np.arange(-nl, nl + 1)
    cc = np.array([np.sum(np.roll(a, k) * b) for k in lags])
    k = np.argmax(cc)
    if 0 < k < len(cc) - 1:          # parabolic refinement
        y0, y1, y2 = cc[k - 1], cc[k], cc[k + 1]
        dk = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
    else:
        dk = 0.
    return (lags[k] + dk) * dv, cc.max() / np.sqrt(np.sum(a * a) * np.sum(b * b))


def a_lambda(w, ebv):
    """A_lambda (mag) for E(B-V), Fitzpatrick (1999), R_V=3.1, w in vacuum A."""
    return extinction.fitzpatrick99(np.asarray(w, dtype=float), R_V * ebv, R_V, unit='aa')


def fit_ebv(w, ratio, ivar=None, wmin=3600., wmax=7350.):
    """ratio = observed / dereddened (arbitrary scale): fit ln(ratio) = c - 0.4 ln10 A_lambda(E).
    Linear in (c, E) because A_lambda is linear in E. Returns E, its formal error, residual rms."""
    m = np.isfinite(ratio) & (ratio > 0) & (w > wmin) & (w < wmax)
    y = np.log(ratio[m])
    k = -0.4 * np.log(10) * a_lambda(w[m], 1.0)
    A = np.vstack([np.ones(m.sum()), k]).T
    wt = np.ones(m.sum()) if ivar is None else ivar[m]
    Aw = A * np.sqrt(wt)[:, None]
    coef, *_ = np.linalg.lstsq(Aw, y * np.sqrt(wt), rcond=None)
    res = y - A @ coef
    cov = np.linalg.inv(Aw.T @ Aw) * np.sum(wt * res ** 2) / max(m.sum() - 2, 1)
    return coef[1], np.sqrt(cov[1, 1]), np.std(res)


CACHE = os.path.expanduser('~/.cache/fsps_semiempirical/prep')
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'SEMIEMP')
VAL = os.path.join(OUT, 'validation')
BT_CACHE = os.path.expanduser('~/.cache/fsps_semiempirical')
EBV_OUTLIER = 0.05            # |E_fit - E_MILES| above this (3 sigma): NGSL star not used

# NGSL wavelength-zero-point windows: (lo, hi, reference). 'miles' = MILES vacuum spectrum of the
# same star; 'bt' = BT-Settl template at the star's parameters (vacuum). The 2000 A boundary is
# kept as a discontinuity (STIS/NGSL air-vacuum convention switch).
NGSL_WINDOWS = [(1780., 1990., 'bt'), (2010., 2600., 'bt'), (2600., 3000., 'bt'), (3900., 5500., 'miles'),
                (5900., 7300., 'miles'), (7400., 8300., 'bt'), (8400., 8900., 'bt')]
NGSL_REF_WINDOW = 3            # G430L 3900-5500 vs MILES: per-star velocity


def _bt_library():
    zs = {'+0': 0.0, '-0.5': -0.5, '-1': -1.0, '-1.5': -1.5, '-2': -2.0, '+0.3': 0.3, '+0.5': 0.5}
    return {z: (v, np.load(os.path.join(BT_CACHE, f'bt_z{z}.npz'))) for z, v in zs.items()}


def bt_template(bt, teff, logg, feh):
    """Nearest-[M/H] BT-Settl, inverse-distance mean of the 4 nearest (Teff, logg) models (vacuum)."""
    zk = min(bt, key=lambda k: abs(bt[k][0] - feh))
    B = bt[zk][1]
    dist = np.hypot((B['teff'] - teff) / max(teff * 0.03, 50.), (B['logg'] - logg) / 0.5)
    k = np.argsort(dist)[:4]
    w = 1. / (dist[k] + 0.05)
    return B['wave'], (B['flux'][k] * w[:, None]).sum(0) / w.sum()


def ngsl_velocity_model(ngsl_rows, bt):
    """Population-median velocity (km/s, to ADD to NGSL wavelengths) per window, on the MILES
    vacuum scale, from NGSL stars with a MILES spectrum. Returns (window table, per-star G430L v)."""
    meas = []
    for _, r in ngsl_rows.iterrows():
        wn, fn, en, gn = L.read_ngsl(r.file)
        wm, fm, _, gm = L.read_miles(r.miles_id)
        wt, ft = bt_template(bt, r.teff, r.logg, r.feh)
        o = dict(key=r.key)
        for i, (a, b, ref) in enumerate(NGSL_WINDOWS):
            ok = gn & (wn > a - 60) & (wn < b + 60)
            if ok.sum() < 40:
                o[f'w{i}'] = np.nan
                continue
            if ref == 'miles':
                v, cc = xcorr_shift(wn[ok], fn[ok], wm[gm], fm[gm], a, b, smooth_kms=200., vmax=500.)
            else:
                v, cc = xcorr_shift(wn[ok], fn[ok], wt, ft, a, b, smooth_kms=200., vmax=500.)
            o[f'w{i}'] = v if cc > 0.5 else np.nan
        # BT-vs-MILES zero point, same window as the per-star reference
        a, b, _ = NGSL_WINDOWS[NGSL_REF_WINDOW]
        ok = gn & (wn > a - 60) & (wn < b + 60)
        o['ref_bt'], _ = xcorr_shift(wn[ok], fn[ok], wt, ft, a, b, smooth_kms=200., vmax=500.)
        meas.append(o)
    m = pd.DataFrame(meas).set_index('key')
    bt_zero = np.nanmedian(m[f'w{NGSL_REF_WINDOW}'] - m['ref_bt'])      # add to BT-based velocities
    rows = []
    for i, (a, b, ref) in enumerate(NGSL_WINDOWS):
        v = m[f'w{i}'] + (bt_zero if ref == 'bt' else 0.)
        rows.append(dict(lo=a, hi=b, ref=ref, lam=0.5 * (a + b), v=np.nanmedian(v), n=int(v.notna().sum()),
                         sig=1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))))
    win = pd.DataFrame(rows)
    vstar = m[f'w{NGSL_REF_WINDOW}'] - win.loc[NGSL_REF_WINDOW, 'v']
    return win, vstar, bt_zero, m


def ngsl_dv(w, win):
    """Population velocity correction at wavelengths w (piecewise linear between window
    centres, constant beyond, separately below/above 2000 A)."""
    w = np.asarray(w, float)
    out = np.empty_like(w)
    lo = win[win.hi <= 2000.]
    hi = win[win.lo >= 2000.]
    m = w < 2000.
    out[m] = np.interp(w[m], lo.lam, lo.v) if len(lo) else hi.v.iloc[0]
    out[~m] = np.interp(w[~m], hi.lam, hi.v)
    return out


def save_star(lib, key, **arrs):
    d = os.path.join(CACHE, lib)
    os.makedirs(d, exist_ok=True)
    np.savez(os.path.join(d, f'{key}.npz'), **arrs)


def load_star(lib, key):
    return dict(np.load(os.path.join(CACHE, lib, f'{key}.npz'), allow_pickle=True))


def run():
    """Write cleaned spectra (vacuum, rest frame, dereddened F_lambda, err, good mask) for every
    usable spectrum, plus prep_summary.csv / .txt."""
    os.makedirs(VAL, exist_ok=True)
    a = pd.read_csv(os.path.join(OUT, 'spectra.csv'), low_memory=False)
    s = pd.read_csv(os.path.join(OUT, 'stars.csv')).set_index('group')
    chk = pd.read_csv(os.path.join(VAL, 'ngsl_checks.csv')).set_index('key')
    bt = _bt_library()
    usable = s['teff'].notna() & s['logg'].notna() & s['feh'].notna()
    log = []
    summary = []

    # ---- MILES and sMILES (already dereddened, at rest; air -> vacuum in the reader)
    for _, r in a[a.lib == 'miles'].iterrows():
        if not usable.get(r.group, False):
            continue
        mid = int(r.miles_id)
        w, f, e, g = L.read_miles(mid)
        save_star('miles', 's%04d' % mid, wave=w, flux=f, good=g)
        summary.append(dict(lib='miles', key='s%04d' % mid, group=r.group, ebv_applied=0., v_applied=0.))
        if os.path.exists(L.smiles_file(mid)):
            for afe in L.SMILES_AFE:
                w, f, e, g = L.read_smiles(mid, afe)
                save_star('smiles_' + afe, 's%04d' % mid, wave=w, flux=f, good=g)
    log.append(f'MILES: {sum(1 for x in summary if x["lib"] == "miles")} spectra')

    # ---- NGSL: MILES-overlap stars with consistent fitted E(B-V); + NGSL-IRTF stars (header E(B-V))
    ng = a[a.lib == 'ngsl'][['group', 'key', 'file']].copy()
    ng = ng.join(s[['teff', 'logg', 'feh', 'ebv_miles', 'ebv_irtf', 'miles_id']], on='group')
    ng = ng.join(chk[['ebv_fit']], on='key')
    with_m = ng[ng.ebv_fit.notna() & ng.miles_id.notna() & ng.teff.notna()].copy()
    bad = (with_m.ebv_fit - with_m.ebv_miles).abs() > EBV_OUTLIER
    log.append(f'NGSL: {len(ng)} spectra; {len(with_m)} with MILES; {bad.sum()} dropped for '
               f'|E_fit-E_MILES| > {EBV_OUTLIER}: ' + ', '.join(with_m[bad].key))
    with_m = with_m[~bad]
    win, vstar, bt_zero, meas = ngsl_velocity_model(with_m, bt)
    win.to_csv(os.path.join(VAL, 'ngsl_velocity_windows.csv'), index=False)
    meas.to_csv(os.path.join(VAL, 'ngsl_velocity_per_star.csv'))
    log.append(f'NGSL velocity windows (km/s to add, MILES-vacuum scale; BT zero point {bt_zero:+.1f}):\n' +
               win.to_string(index=False))
    irtf_only = ng[ng.ebv_fit.isna() & ng.ebv_irtf.notna() & ng.teff.notna()]
    for _, r in pd.concat([with_m.assign(src='fit'), irtf_only.assign(src='irtf')]).iterrows():
        wn, fn, en, gn = L.read_ngsl(r.file)
        if r.src == 'fit':
            vs, ebv = vstar.get(r.key, 0.), r.ebv_fit
        else:
            wt, ft = bt_template(bt, r.teff, r.logg, r.feh)
            a0, b0, _ = NGSL_WINDOWS[NGSL_REF_WINDOW]
            ok = gn & (wn > a0 - 60) & (wn < b0 + 60)
            v, _ = xcorr_shift(wn[ok], fn[ok], wt, ft, a0, b0, smooth_kms=200., vmax=500.)
            vs, ebv = v + bt_zero - win.loc[NGSL_REF_WINDOW, 'v'], r.ebv_irtf
        if not np.isfinite(vs):
            vs = 0.
        v = ngsl_dv(wn, win) + vs
        w = wn * (1 + v / C_KMS)
        ded = 10 ** (0.4 * a_lambda(w, ebv))
        save_star('ngsl', r.key, wave=w, flux=fn * ded, err=en * ded, good=gn)
        summary.append(dict(lib='ngsl', key=r.key, group=r.group, ebv_applied=ebv, ebv_src=r.src,
                            v_applied=float(np.median(v)), v_star=vs))
    log.append(f'NGSL kept: {sum(1 for x in summary if x["lib"] == "ngsl")} spectra')

    # ---- IRTF std (use *_ext where present; others had E(B-V) too small to correct)
    for _, r in a[a.lib == 'irtf'].iterrows():
        if not usable.get(r.group, False) or str(r.get('flag', '')) in ('LTdwarf', 'CSstar'):
            continue
        w, f, e, g = L.read_irtf(r.file)
        save_star('irtf', r.key.replace(' ', '_'), wave=w, flux=f, err=e, good=g)
        summary.append(dict(lib='irtf', key=r.key.replace(' ', '_'), group=r.group,
                            ebv_applied=r.ebv_irtf if r.dereddened else 0., v_applied=0.))
    # ---- IRTF extended (dereddened, F_nu -> F_lambda in reader)
    for _, r in a[a.lib == 'irtfx'].iterrows():
        if not usable.get(r.group, False):
            continue
        w, f, e, g = L.read_irtfx(r.file)
        save_star('irtfx', r.key, wave=w, flux=f, err=e, good=g)
        summary.append(dict(lib='irtfx', key=r.key, group=r.group, ebv_applied=np.nan, v_applied=0.))
    sm = pd.DataFrame(summary)
    sm.to_csv(os.path.join(OUT, 'prep_summary.csv'), index=False)
    log.append('kept per library: ' + sm.lib.value_counts().to_dict().__repr__())
    txt = '\n'.join(log)
    open(os.path.join(VAL, 'prep_report.txt'), 'w').write(txt + '\n')
    print(txt)
    return sm


def binned(w, f, edges):
    idx = np.digitize(w, edges)
    out = np.full(len(edges) - 1, np.nan)
    for i in range(1, len(edges)):
        s = f[idx == i]
        s = s[np.isfinite(s)]
        if len(s) > 3:
            out[i - 1] = np.median(s)
    return out
