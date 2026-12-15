"""IUE high-dispersion (NEWSIPS MXHI) spectra of Galactic (and a few Magellanic) O/B stars, read, order-merged and co-added per star and camera, for the ULLYSES-style lines-only splice
(semilib/ullyses.py).

Data: stellar_templates/IUE/highdisp/{swp,lwp,lwr}/*.mxhi.gz (MAST), manifest.csv (spectrum -> star) and
iue_stars.csv (adopted parameters, sources, SIMBAD RV, vsini; built by scoping/build_stars.py).

MXHI facts used (file headers): wavelengths are heliocentric; ABS_CAL is the ripple-corrected, absolutely
calibrated flux (erg/cm2/s/A); NOISE is in the units of NET. Order m: lambda = WAVELENGTH + DELTAW * (pix -
(STARTPIX-1)), valid for NPOINTS pixels from STARTPIX. QUALITY: NEWSIPS nu-flags (negative sums of bits, NEWSIPS
manual Table 3.1); REJECT_FLAGS are dropped, the warning track (-512), negatively extrapolated ITF (-128, very
low flux, e.g. saturated wind troughs) and missing background minor frames (-4) are kept.

Ripple: the NEWSIPS ripple applied to order m is R = sinc^2(alpha_m (m - K_m / lambda)) (NET / RIPPLE), fitted
per order. Orders are merged as an inverse-variance average of ABS_CAL on one ln-lambda grid, dropping pixels with
R < RIP_MIN (amplified edge noise); no per-order level or ripple re-fit. (v2 solved per-order levels from the
overlaps with a global ripple correction: small systematic join offsets chained over ~55 orders and drifted by
several dex end to end, with the ripple correction at its bound for LW. ABS_CAL alone keeps the absolute shape;
the remaining overlap mismatches, ~0.2-0.5 rms in ln, are mostly noise at the order ends and are averaged out by
the inverse-variance weights.)"""
import os
import numpy as np
import pandas as pd

IUE_DIR = os.path.expanduser('~/Dropbox/Astrophysics/stellar_templates/IUE/highdisp')
CACHE = os.path.expanduser('~/.cache/fsps_semiempirical/ullyses/iue')
C_KMS = 299792.458
IUE_R = {'IUE-SWP': 5500., 'IUE-LW': 5500.}       # effective R (FWHM ~55 km/s): fitted to ULLYSES COS for the 15 Magellanic stars in both (nominal ~10000; S/N-limited fit, single spectra = co-adds; LW assumed the same)
CAMS = {'swp': ('swp',), 'lw': ('lwp', 'lwr')}
EDGE_TRIM = 0.03          # fraction of each order's valid range dropped at both ends (lowest sensitivity)
RIP_MIN = 0.25            # pixels where the order's ripple is below this are dropped (amplified edge noise)
WMIN_MAX = {'swp': (1150., 1980.), 'lw': (1900., 3130.)}   # LW < 1900 A: S/N < 1; > ~3180 A: ripple-residual spikes
SPIKE_NSIG = 6.           # merged spectra: narrow positive spikes > this many sigma above a 15-pixel running median masked
VERSION = 5               # bump to invalidate the co-add cache
# 16384 not photometrically corrected, 8192 missing minor frame, 4096 reseau, 2048 permanent ITF artifact,
# 1024 saturated, 256 positively extrapolated ITF, 64 cosmic ray / bright spot, 16 microphonics (LWR),
# 8 potential DMU corruption, 2 uncalibrated (MX data)
REJECT_FLAGS = 16384 | 8192 | 4096 | 2048 | 1024 | 256 | 64 | 16 | 8 | 2


def _canon():
    """{grp: canonical grp}: IUE groups that SIMBAD resolves to the same star (e.g. kap Cnc, 333 and 2409)
    are merged into the lowest group id."""
    st = pd.read_csv(os.path.join(IUE_DIR, 'iue_stars.csv'))
    return {g: int(st.grp[st.name == n].min()) for g, n in zip(st.grp, st.name)}


def stars():
    """One row per star (duplicate groups merged; spectrum counts summed)."""
    st = pd.read_csv(os.path.join(IUE_DIR, 'iue_stars.csv'))
    st['grp'] = st.grp.map(_canon())
    n = st.groupby('grp')[['n_swp', 'n_lw']].sum()
    st = st.drop_duplicates('grp').set_index('grp')
    st[['n_swp', 'n_lw']] = n
    return st.reset_index()


def manifest():
    man = pd.read_csv(os.path.join(IUE_DIR, 'manifest.csv'))
    cm = _canon()
    man['grp'] = [cm.get(g, g) for g in man.grp]
    return man


def _ripple(w, m, K, a):
    return np.sinc(a * (m - K / w)) ** 2


def read_orders(path):
    """[dict(m, w, f, e, good, K, a)] per order, sorted by wavelength; (K, a) = the NEWSIPS ripple of the
    order, fitted to NET/RIPPLE."""
    from astropy.io import fits
    from scipy.optimize import least_squares
    from scipy.ndimage import median_filter
    d = fits.getdata(path, 1)
    cam = 'swp' if os.path.basename(path).lower().startswith('swp') else 'lw'
    pix = np.arange(d['NET'].shape[1])
    out = []
    for r in d:
        s0, n = int(r['STARTPIX']) - 1, int(r['NPOINTS'])
        if n < 20:
            continue
        sl = slice(s0, s0 + n)
        m = int(r['ORDER'])
        w = (r['WAVELENGTH'] + r['DELTAW'] * (pix - s0))[sl].astype(float)
        f = r['ABS_CAL'][sl].astype(float)
        net = r['NET'][sl].astype(float)
        rip = r['RIPPLE'][sl].astype(float)
        # error = NOISE (NET units) x calibration ABS_CAL/NET, the latter smoothed along the order: the pointwise
        # ratio is ~0 where ABS_CAL is ~0 (e.g. extrapolated ITF), which gave ~0 errors that dominated the co-add
        cal = f / np.where(net != 0, net, np.nan)
        okc = np.isfinite(cal) & (cal > 0) & (np.abs(net) > 0.2 * np.nanmedian(np.abs(net)))
        if okc.sum() < 20:
            continue
        ic = np.flatnonzero(okc)
        cal_s = np.interp(np.arange(n), ic, median_filter(cal[okc], size=min(31, okc.sum() // 2 * 2 - 1), mode='nearest'))
        e = np.abs(r['NOISE'][sl].astype(float)) * cal_s
        q = np.abs(r['QUALITY'][sl].astype(int))
        good = ((q & REJECT_FLAGS) == 0) & np.isfinite(f) & np.isfinite(e) & (e > 0) & (w >= WMIN_MAX[cam][0]) & (w <= WMIN_MAX[cam][1])
        k = int(EDGE_TRIM * n)
        good[:k] = False
        good[n - k:] = False
        if good.sum() < 20:                                   # e.g. orders beyond the calibrated range
            continue
        Rn = net / np.where(rip != 0, rip, np.nan)
        okr = np.isfinite(Rn) & (np.abs(net) > 0.2 * np.nanmedian(np.abs(net)))
        if okr.sum() < 20:
            continue
        Rn = Rn / np.nanmax(Rn[okr])
        p = least_squares(lambda p: _ripple(w[okr], m, *p) - Rn[okr], x0=[m * np.mean(w), 0.85]).x
        o = np.argsort(w)
        out.append(dict(m=m, w=w[o], f=f[o], e=e[o], good=good[o], K=p[0], a=p[1]))
    out.sort(key=lambda t: t['w'][0])
    return out


def _overlap_stats(orders):
    """Median ln(order k+1 / order k) in each overlap (pixels on order k's grid): -> array, one per overlap."""
    out = []
    for oa, ob in zip(orders[:-1], orders[1:]):
        lo, hi = max(oa['w'][oa['good']].min(), ob['w'][ob['good']].min()), min(oa['w'][oa['good']].max(), ob['w'][ob['good']].max())
        if hi - lo < 1.0:
            continue
        m = oa['good'] & (oa['w'] > lo) & (oa['w'] < hi)
        gb = np.interp(oa['w'], ob['w'], (~ob['good']).astype(float)) < 0.01
        fb = np.interp(oa['w'], ob['w'], ob['f'])
        m &= gb
        if m.sum() < 20:
            continue
        sa, sb = np.median(oa['f'][m]), np.median(fb[m])
        if sa > 0 and sb > 0:
            out.append(np.log(sb / sa))
    return np.array(out)


def merge_orders(orders):
    """Inverse-variance average of the (NEWSIPS ripple-corrected, absolutely calibrated) orders on one ln-lambda
    grid; pixels where the order's ripple is below RIP_MIN are dropped (edge noise). No per-order levels.
    Returns ((w, f, e, good), diag)."""
    for o in orders:
        o['good'] = o['good'] & (_ripple(o['w'], o['m'], o['K'], o['a']) >= RIP_MIN)
    orders = [o for o in orders if o['good'].sum() >= 20]
    step = np.median([np.median(np.diff(np.log(o['w']))) for o in orders])
    lo = min(o['w'][o['good']].min() for o in orders); hi = max(o['w'][o['good']].max() for o in orders)
    x = np.arange(np.log(lo), np.log(hi) + step, step)
    lam = np.exp(x)
    num = np.zeros(lam.size); den = np.zeros(lam.size)
    for o in orders:
        w, f, e, g = o['w'], o['f'], o['e'], o['good']
        inside = (lam >= w[g].min()) & (lam <= w[g].max())
        gi = inside & (np.interp(lam, w, (~g).astype(float)) < 0.01)
        fi = np.interp(lam, w, np.where(g, f, 0.)); ei = np.interp(lam, w, np.where(g, e, np.inf))
        gi &= np.isfinite(ei) & (ei > 0)
        wt = np.where(gi, 1. / np.where(gi, ei, 1.) ** 2, 0.)
        num += wt * np.where(gi, fi, 0.); den += wt
    ok = den > 0
    f = np.where(ok, num / np.where(ok, den, 1.), 0.)
    e = np.where(ok, 1. / np.sqrt(np.where(ok, den, 1.)), np.inf)
    from scipy.ndimage import median_filter
    idx = np.flatnonzero(ok)
    med = np.full(f.size, np.nan); med[idx] = median_filter(f[idx], size=15, mode='nearest')
    spike = ok & (f - med > SPIKE_NSIG * e) & (f > 1.5 * np.abs(med))
    spike = np.convolve(spike, np.ones(3), 'same') > 0          # and the neighbouring pixels
    ok &= ~spike
    ov = _overlap_stats(orders)
    diag = dict(n_orders=len(orders), overlap_mean=float(ov.mean()) if ov.size else np.nan,
                overlap_rms=float(np.sqrt(np.mean(ov ** 2))) if ov.size else np.nan, n_overlap=int(ov.size),
                n_spike=int(spike.sum()))
    return (lam, f, e, ok), diag


def _ccf_shift(x, y, ok, yref, okref, vmax=40., dv=1.):
    """Velocity (km/s) to add to spectrum y (on ln-lambda grid x) to match yref."""
    from scipy.ndimage import gaussian_filter1d
    step = np.median(np.diff(x)) * C_KMS
    m = ok & okref
    if m.sum() < 200:
        return 0.
    a = np.where(m, y - np.median(y[m]), 0.); b = np.where(m, yref - np.median(yref[m]), 0.)
    a = a - gaussian_filter1d(a, 300. / step); b = b - gaussian_filter1d(b, 300. / step)
    lags = np.arange(-vmax, vmax + dv, dv)
    cc = [np.sum(np.interp(x, x + l / C_KMS, a) * b) for l in lags]
    k = int(np.argmax(cc))
    if 0 < k < len(lags) - 1:
        y0, y1, y2 = cc[k - 1], cc[k], cc[k + 1]
        return float(lags[k] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) * dv)
    return float(lags[k])


def coadd(paths, clip=4.0):
    """Co-add merged spectra: common ln-lambda grid, per-spectrum velocity alignment (CCF against the first-pass
    mean) and level scaling, inverse-variance weights, clip-sigma rejection. Returns (w, f, e, good), diag."""
    specs, diags = [], []
    for p in paths:
        try:
            s, d = merge_orders(read_orders(p))
        except Exception as ex:                                  # unreadable / empty file
            diags.append(dict(file=os.path.basename(p), error=str(ex)[:80]))
            continue
        if s[3].sum() < 500:
            diags.append(dict(file=os.path.basename(p), error='fewer than 500 good pixels'))
            continue
        specs.append(s); diags.append(dict(file=os.path.basename(p), **d))
    if not specs:
        return None, dict(n_used=0, files=diags)
    lo = np.median([s[0][s[3]].min() for s in specs]); hi = np.median([s[0][s[3]].max() for s in specs])
    step = np.median([np.median(np.diff(np.log(s[0]))) for s in specs])
    x = np.arange(np.log(lo), np.log(hi), step)
    lam = np.exp(x)

    def onto(s, v=0., scale=1.):
        w, f, e, g = s
        wv = w * (1 + v / C_KMS)
        fi = np.interp(lam, wv, f) * scale
        ei = np.interp(lam, wv, e) * scale
        gi = (np.interp(lam, wv, (~g).astype(float), left=1., right=1.) < 0.01) & (ei > 0) & (fi > 0)
        return fi, ei, gi

    def mean(gr, mask=None):
        num = np.zeros(len(lam)); den = np.zeros(len(lam))
        for j, (fi, ei, gi) in enumerate(gr):
            m = gi if mask is None else gi & mask[j]
            wgt = np.where(m, 1. / np.where(m, ei, 1.) ** 2, 0.)
            num += wgt * np.where(m, fi, 0.); den += wgt
        ok = den > 0
        return np.where(ok, num / np.where(ok, den, 1.), np.nan), np.where(ok, 1. / np.sqrt(np.where(ok, den, 1.)), np.nan), ok
    grid = [onto(s) for s in specs]
    f0, e0, ok0 = mean(grid)
    used = [d for d in diags if 'error' not in d]
    if len(specs) > 1:
        aligned = []
        for s, (fi, ei, gi), d in zip(specs, grid, used):
            v = _ccf_shift(x, np.log(np.where(gi, fi, 1.)), gi, np.log(np.where(ok0, f0, 1.)), ok0)
            fi2, ei2, gi2 = onto(s, v)
            mm = gi2 & ok0
            sc = float(np.median(f0[mm] / fi2[mm])) if mm.sum() > 100 else 1.
            aligned.append((fi2 * sc, ei2 * sc, gi2)); d.update(shift_kms=v, scale=sc)
        grid = aligned
        f1, e1, ok1 = mean(grid)
        mask = [~(gi & ok1 & (np.abs(fi - f1) > clip * np.hypot(ei, e1))) for fi, ei, gi in grid]
        f0, e0, ok0 = mean(grid, mask)
    return (lam, f0, e0, ok0 & np.isfinite(f0) & (f0 > 0)), dict(n_used=len(specs), files=diags)


def star_spectrum(grp, cam):
    """Cached co-add of one star (manifest group id) and camera ('swp' or 'lw'): (w, f, e, good) or None."""
    os.makedirs(CACHE, exist_ok=True)
    cf = os.path.join(CACHE, f'{int(grp)}_{cam}_v{VERSION}.npz')
    if os.path.exists(cf):
        c = np.load(cf, allow_pickle=True)
        return None if c['w'].size == 0 else (c['w'], c['f'], c['e'], c['good'])
    man = manifest()
    sel = man[(man.grp == int(grp)) & man.instrument_name.str.lower().isin(CAMS[cam])]
    paths = [os.path.join(IUE_DIR, f) for f in sel.file if os.path.exists(os.path.join(IUE_DIR, f))]
    s, d = coadd(paths) if paths else (None, dict(n_used=0, files=[]))
    if s is None:
        np.savez(cf, w=np.array([]), f=np.array([]), e=np.array([]), good=np.array([], bool), diag=np.array(d, dtype=object))
        return None
    np.savez(cf, w=s[0], f=s[1], e=s[2], good=s[3], diag=np.array(d, dtype=object))
    return s


def star_diag(grp, cam):
    cf = os.path.join(CACHE, f'{int(grp)}_{cam}_v{VERSION}.npz')
    return np.load(cf, allow_pickle=True)['diag'].item() if os.path.exists(cf) else None
