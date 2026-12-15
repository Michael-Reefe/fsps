"""
Per-library interpolation onto the BT-Settl (log Teff, logg, [M/H]) nodes (stage `interp`).

For a library segment, every usable star is resampled onto the segment's slice of
alpha.library_grid() (already alpha-corrected, at the library's own resolution) and normalised by its
mean flux in the segment's normalisation window. At a node (theta0 = 5040/Teff, logg0, z0) the
log-flux of all stars is fitted per pixel with a locally weighted linear model

    ln f(lam) = c0(lam) + c1(lam) dtheta + c2(lam) dlogg + c3(lam) dz,

Gaussian weights w = exp(-0.5 [(dtheta/h_t)^2 + (dlogg/h_g)^2 + (dz/h_z)^2]) divided by the star's
parameter-quality factor. The design matrix is the same for every pixel, so a node costs one small
linear solve. c0 is the node spectrum.

Coverage (limited extrapolation only): N_eff = (sum w)^2 / sum w^2 >= NEFF_MIN, and the node inside
the weighted 2-98% range of the stars in theta, logg and [Fe/H] widened by half a bandwidth. Robust
(LOWESS-style bisquare) re-weighting of stars by their residual rms. Bandwidths grow from H0 up to HMAX
(factor 1.4 per step) until a node is covered.
"""
import os
import numpy as np
import pandas as pd

# library segments used for interpolation: (name, source libs, lo, hi, normalisation window)
# overlaps (NGSL to 4200 A, IRTF-ext from 6880 A, IRTF std+ext from 8000 A) are only used to
# scale neighbouring segments onto each other at the splice
SEGS = [
    ('ngsl', ('ngsl',), 1680., 4200., (3650., 4100.)),
    ('miles', ('miles',), 3540., 7400., (5000., 5500.)),
    ('irtfx', ('irtfx',), 6880., 8400., (6950., 7350.)),
    ('irtf', ('irtf', 'irtfx'), 8000., 24500., (8050., 8350.)),
]
STACK_DIR = os.path.expanduser('~/.cache/fsps_semiempirical/stacks')
# Luminosity classes excluded from the stacks, as {class: Teff below which it is excluded}.
# Supergiants (I) sit at the same (Teff, logg) as tip-RGB/AGB giants but have much stronger CO 2.3um
# (D_CO ~1.30 vs ~1.23), which would bias old SSPs; red-supergiant phases of young populations get
# giant/BT spectra instead. Cool bright giants (II, < 4500 K) show the same luminosity effect, weaker
# (vs III+V interpolation: CaT2 +0.64 A, Mgb -0.93 A, Fe4668 -1.75 A, D_CO +0.016); class II above
# 4500 K and class IV match III+V and are kept.
EXCLUDE_LUMCLASS = {'I': np.inf, 'II': 4500.}
# Individual stars whose spectra contradict their adopted parameters (found by comparing each star's
# broad-band colours / TiO 7050 depth with neighbours in (Teff, logg, [Fe/H])).
EXCLUDE_STARS = {
    'NGC 6791 R4': 'adopted 4072 K, but TiO 7050 depth -0.77 (MILES) and irtfx 8200/7150 colour +1.13 '
                   'are those of a ~3400 K giant (neighbours: TiO -0.03, colour -0.15..+0.06)',
    'NGC 6791 R5': 'adopted 4057 K, TiO 7050 depth -0.95 = ~3300 K giant',
    'HD147923': 'MILES colours 1.8 (ln) / 14 sigma off its neighbours at 3600 K, logg 0.8',
}
# Spectral types excluded: S/SC stars (ZrO/YO bands, s-process enhanced; C stars are dropped in prep),
# Mira variables (giants with emission, phase-dependent Teff), and composite spectra ('+...').
EXCLUDE_SPTYPE = {'S star': r'^S|^SC|\dS|\dStoM', 'Mira': r'M\d+(?:\.\d+)?e.*III', 'composite': r'\+\s*\.\.\.'}


def excluded_star(st):
    """reason (str) if star row `st` (stars.csv) is excluded by name, spectral type or C/S flag, else ''."""
    import re
    if st.get('name') in EXCLUDE_STARS:
        return 'listed'
    if 'CSstar' in str(st.get('flags', '')):
        return 'S star'
    sp = st.get('sptype')
    if isinstance(sp, str):
        for k, rx in EXCLUDE_SPTYPE.items():
            if re.search(rx, sp):
                return k
    return ''


SN_MIN = 10.         # per-pixel S/N (15-px running mean) below which a star's pixel is not used

H0 = dict(t=0.015, g=0.25, z=0.20)


def alpha_table(stars, smiles_fit):
    """alpha_star per group: sMILES fit (if the fit is good) > Milone+11 [Mg/Fe] > MW trend."""
    from .alpha import mw_alpha
    a = pd.Series({g: mw_alpha(f) for g, f in stars['feh'].items()}, name='alpha')
    src = pd.Series('mw_trend', index=a.index, name='alpha_src')
    m = stars['mgfe_m11'].notna()
    a[m], src[m] = stars.loc[m, 'mgfe_m11'], 'milone11'
    if smiles_fit is not None:
        ok = smiles_fit['ok']
        a[smiles_fit.index[ok]] = smiles_fit.loc[ok, 'alpha']
        src[smiles_fit.index[ok]] = 'smiles_fit'
    return pd.concat([a, src], axis=1)


def quality(stars):
    q = pd.Series(1.0, index=stars.index)
    q[stars['logg_src'] == 'class'] *= 2.0
    q[stars['feh_src'] == 'assumed'] *= 2.0
    return q


def build_stacks(alpha_tab, verbose=True):
    """Write one npz per segment: grid, keys, groups, par (theta, logg, feh), qual, lnf (float32)."""
    from . import prep as P
    from .alpha import Response, library_grid
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'SEMIEMP')
    stars = pd.read_csv(os.path.join(out, 'stars.csv')).set_index('group')
    sm = pd.read_csv(os.path.join(out, 'prep_summary.csv'))
    qual = quality(stars)
    resp = Response()
    grid = library_grid()
    os.makedirs(STACK_DIR, exist_ok=True)
    rcache = {}
    for name, libs, lo, hi, (n0, n1) in SEGS:
        m = (grid >= lo) & (grid < hi)
        g = grid[m]
        nm = (g >= n0) & (g <= n1)
        rows, keys, grps, par, qq, src = [], [], [], [], [], []
        nexcl, nbad = 0, {}
        for _, r in sm[sm.lib.isin(libs)].iterrows():
            st = stars.loc[r.group]
            if not (np.isfinite(st.teff) and np.isfinite(st.logg) and np.isfinite(st.feh)):
                continue
            if st.teff < EXCLUDE_LUMCLASS.get(str(st.lumclass), -np.inf):
                nexcl += 1
                continue
            why = excluded_star(st)
            if why:
                nbad[why] = nbad.get(why, 0) + 1
                continue
            # stars observed in both IRTF libraries enter the combined IRTF stack once (extended version)
            if name == 'irtf' and r.lib == 'irtf' and ((sm.lib == 'irtfx') & (sm.group == r.group)).any():
                continue
            a_star = float(alpha_tab.loc[r.group, 'alpha'])
            lib = r.lib
            used_smiles = False
            if lib == 'miles' and os.path.exists(os.path.join(P.CACHE, 'smiles_aFep00', r.key + '.npz')):
                d = P.load_star('smiles_aFep00', r.key)
                used_smiles = True
            else:
                d = P.load_star(lib, r.key)
            gd = d['good'].astype(bool) & np.isfinite(d['flux']) & (d['flux'] > 0)
            if gd.sum() < 50:
                continue
            f = np.interp(g, d['wave'][gd], d['flux'][gd], left=np.nan, right=np.nan)
            # blank grid points inside masked gaps of the source spectrum
            gap = np.interp(g, d['wave'], (~gd).astype(float), left=1., right=1.) > 0.5
            f[gap] = np.nan
            # low-S/N pixels (NGSL far-UV of cool stars): masked so they do not enter the fit
            if 'err' in d:
                e = d['err'].astype(float)
                sn = np.where(gd & (e > 0), d['flux'] / np.where(e > 0, e, 1.), 0.)
                sn = np.interp(g, d['wave'], np.convolve(sn, np.ones(15) / 15., mode='same'))
                f[sn < SN_MIN] = np.nan
            if not used_smiles and a_star != 0.:
                k = r.group
                if k not in rcache:
                    rcache[k] = resp(st.teff, st.logg, st.feh)
                f = f * np.exp(-a_star * rcache[k][m])
            norm = np.nanmean(f[nm])
            if not np.isfinite(norm) or norm <= 0:
                continue
            rows.append(np.log(f / norm).astype(np.float32))
            keys.append(r.key)
            grps.append(r.group)
            par.append((5040. / st.teff, st.logg, st.feh))
            qq.append(qual[r.group])
            src.append('smiles' if used_smiles else lib)
        np.savez(os.path.join(STACK_DIR, f'{name}.npz'), grid=g, keys=np.array(keys), groups=np.array(grps),
                 par=np.array(par), qual=np.array(qq), src=np.array(src), lnf=np.array(rows))
        if verbose:
            print(f'stack {name}: {len(keys)} spectra x {len(g)} px ({lo:.0f}-{hi:.0f} A), '
                  f'{nexcl} spectra excluded by luminosity class {EXCLUDE_LUMCLASS}, others {nbad}; sources '
                  f'{pd.Series(src).value_counts().to_dict()}')
HMAX_FACTOR = 4.0
NEFF_MIN = 4.0
RANGE_Q = 0.02        # coverage: weighted 2-98% range of the stars ...
RANGE_PAD = 0.5       # ... widened by this many bandwidths
ROBUST_ITER = 2
ROBUST_C = 6.0        # bisquare scale: 6 x median star residual rms
# per-pixel safeguards (masked pixels: NGSL far-UV of cool stars, IRTF telluric bands): a pixel is
# interpolated only if the stars with valid data there carry >= WFRAC_MIN of the node weight, have
# N_eff >= NEFF_MIN and still bracket the node; otherwise it is left NaN and BT fills it at the splice.
WFRAC_MIN = 0.5
RIDGE = 0.01          # slope ridge, in units of (ln flux change over one bandwidth)^2 x sum of weights


def load_stack(name):
    return dict(np.load(os.path.join(STACK_DIR, f'{name}.npz'), allow_pickle=True))


def bt_nodes():
    """BT-Settl native grid: log Teff, logg, and output [M/H] values."""
    bt = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'BT-Settl')
    lt = np.loadtxt(os.path.join(bt, 'logt.dat'))
    lg = np.loadtxt(os.path.join(bt, 'logg.dat'))
    zz = np.array([-2.0, -1.5, -1.0, -0.5, 0.0, 0.3, 0.5])
    return lt, lg, zz


def run_nodes(name, verbose=True):
    """Interpolate segment `name` at every BT node; saves covered mask, diagnostics and spectra."""
    s = load_stack(name)
    lt, lg, zz = bt_nodes()
    par, lnf, q = s['par'], s['lnf'], s['qual']
    covered = np.zeros((len(zz), len(lt), len(lg)), bool)
    neff = np.zeros(covered.shape, np.float32)
    fac = np.zeros(covered.shape, np.float32)
    spec, idx = [], []
    for iz, z in enumerate(zz):
        for it, t in enumerate(lt):
            th = 5040. / 10 ** t
            # quick reject: no star within 4x the maximal bandwidth in theta
            if not np.any(np.abs(par[:, 0] - th) < H0['t'] * HMAX_FACTOR * 3):
                continue
            for ig, g in enumerate(lg):
                if not np.any((np.abs(par[:, 1] - g) < H0['g'] * HMAX_FACTOR * 3) &
                              (np.abs(par[:, 0] - th) < H0['t'] * HMAX_FACTOR * 3)):
                    continue
                sp, d = node_fit(par, lnf, (th, g, z), qual=q)
                if sp is None:
                    continue
                covered[iz, it, ig] = True
                neff[iz, it, ig], fac[iz, it, ig] = d['neff'], d['fac']
                spec.append(sp.astype(np.float32))
                idx.append((iz, it, ig))
        if verbose:
            print(f'  {name} [M/H]={z:+.1f}: {covered[iz].sum()} nodes covered', flush=True)
    np.savez(os.path.join(STACK_DIR, f'nodes_{name}.npz'), grid=s['grid'], covered=covered, neff=neff, fac=fac,
             idx=np.array(idx), spec=np.array(spec), logt=lt, logg=lg, zz=zz)
    return covered


def leave_one_out(name, max_stars=None, seed=0):
    """Predict every star from the others (excluding all spectra of the same star) at its own
    parameters. Returns DataFrame with per-star residual rms (per cent, ln flux) and coverage."""
    s = load_stack(name)
    par, lnf, q, grp = s['par'], s['lnf'], s['qual'], s['groups']
    order = np.arange(len(par))
    if max_stars and len(order) > max_stars:
        order = np.random.default_rng(seed).choice(order, max_stars, replace=False)
    rows = []
    for i in order:
        keep = grp != grp[i]
        sp, d = node_fit(par[keep], lnf[keep], tuple(par[i]), qual=q[keep])
        r = dict(i=i, key=s['keys'][i], group=grp[i], teff=5040. / par[i, 0], logg=par[i, 1], feh=par[i, 2],
                 covered=sp is not None)
        if sp is not None:
            res = lnf[i] - sp
            ok = np.isfinite(res)
            res = res[ok] - np.mean(res[ok])
            r.update(rms=100 * np.std(res), neff=d['neff'], fac=d['fac'])
        rows.append(r)
    return pd.DataFrame(rows)


def _wq(x, w, q):
    """weighted quantile q (0-1) of x."""
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return np.interp(q * c[-1], c, x[o])


def _bracketed(good, wk, offs, h, pad=None):
    """per pixel: do the stars with valid data there still bracket the node (same rule as the node
    coverage test: weighted RANGE_Q..1-RANGE_Q range widened by RANGE_PAD bandwidths) in every
    parameter? Evaluated once per distinct pattern of valid stars. pad: per-parameter RANGE_PAD."""
    pad = (RANGE_PAD,) * len(h) if pad is None else pad
    packed = np.ascontiguousarray(np.packbits(good, axis=0).T)          # one byte string per pixel
    key = packed.view(np.dtype((np.void, packed.shape[1]))).ravel()
    _, first, inv = np.unique(key, return_index=True, return_inverse=True)
    res = np.zeros(len(first), bool)
    for j, c in enumerate(first):
        wj = wk * good[:, c]
        if wj.sum() <= 0:
            continue
        res[j] = all(_wq(d[wj > 0], wj[wj > 0], RANGE_Q) - pp * hh <= 0
                     <= _wq(d[wj > 0], wj[wj > 0], 1 - RANGE_Q) + pp * hh for d, hh, pp in zip(offs, h, pad))
    return res[inv.ravel()]


def node_fit(par, lnf, node, qual=None, h0=H0, return_diag=False, robust_iter=ROBUST_ITER, pad=None, hmax=None):
    """par: (N, 3) array (theta, logg, feh); lnf: (N, npix) log-normalised fluxes (NaN allowed);
    node: (theta0, logg0, z0). Returns (spectrum ln f or None, diag dict).

    Coverage: N_eff >= NEFF_MIN and, in each of theta, logg, [Fe/H], the node lies inside the weighted
    RANGE_Q..1-RANGE_Q range of the contributing stars widened by RANGE_PAD x bandwidth (limited
    extrapolation, e.g. ~0.12 dex in logg at the main-sequence edge). Robust: stars are re-weighted
    with bisquare weights on their residual rms (LOWESS-style), robust_iter times.
    pad: optional per-parameter (theta, logg, z) coverage padding in bandwidths (default RANGE_PAD for all).
    hmax: optional cap on the bandwidth growth factor (default HMAX_FACTOR)."""
    pad = (RANGE_PAD,) * 3 if pad is None else tuple(pad)
    hmax = HMAX_FACTOR if hmax is None else hmax
    th, gg, zz = par[:, 0] - node[0], par[:, 1] - node[1], par[:, 2] - node[2]
    q = np.ones(len(par)) if qual is None else qual
    fac = 1.0
    while fac <= hmax + 1e-9:
        h = (h0['t'] * fac, h0['g'] * fac, h0['z'] * fac)
        w = np.exp(-0.5 * ((th / h[0]) ** 2 + (gg / h[1]) ** 2 + (zz / h[2]) ** 2)) / q
        if w.max() > 0:
            w[w < 1e-4 * w.max()] = 0.
        sw = w.sum()
        if sw > 0:
            neff = sw ** 2 / np.sum(w ** 2)
            inside = all(_wq(d, w, RANGE_Q) - pp * hh <= 0 <= _wq(d, w, 1 - RANGE_Q) + pp * hh
                         for d, hh, pp in zip((th, gg, zz), h, pad))
            if neff >= NEFF_MIN and inside:
                break
        fac *= 1.4
    else:
        return None, dict(covered=False)
    k = w > 0
    X = np.column_stack([np.ones(k.sum()), th[k], gg[k], zz[k]])
    Y = lnf[k]
    good = np.isfinite(Y)
    Y0 = np.where(good, Y, 0.)
    ngood = good.sum(axis=0)
    w0 = w[k]
    wr = np.ones(len(w0))
    ridge = np.diag([0., h[0] ** 2, h[1] ** 2, h[2] ** 2]) * RIDGE    # penalises (slope x bandwidth)^2
    XX = (X[:, :, None] * X[:, None, :]).reshape(len(X), 16)
    for it in range(robust_iter + 1):
        wk = w0 * wr
        M = good.astype(float) * wk[:, None]                      # (n, p)
        XtWX = (M.T @ XX).reshape(-1, 4, 4)                        # (p, 4, 4)
        XtWy = (M * Y0).T @ X                                      # (p, 4)
        sM = M.sum(axis=0)
        if it == 0:
            # per-pixel coverage, with the kernel weights (as the node coverage test): only pixels where
            # missing data leave too few / one-sided stars are dropped; robust down-weighting does not
            # uncover a pixel
            M0 = good.astype(float) * w0[:, None]
            s0 = M0.sum(axis=0)
            cov = ((ngood >= 6) & (s0 / w0.sum() >= WFRAC_MIN) &
                   (s0 ** 2 / np.maximum((M0 ** 2).sum(axis=0), 1e-300) >= NEFF_MIN))
            if not good.all():          # all valid: identical to the node coverage test, already passed
                cov &= _bracketed(good, w0, (th[k], gg[k], zz[k]), h, pad)
        ok = cov & (sM > 0)
        coef = np.full((lnf.shape[1], 4), np.nan)
        if ok.any():
            A = XtWX[ok] + ridge[None] * sM[ok][:, None, None]
            coef[ok] = np.linalg.solve(A, XtWy[ok][..., None])[..., 0]
        if it == robust_iter:
            # final safeguard: stay within the range spanned by the stars that carry weight at each pixel
            big = good & (wk[:, None] >= 0.05 * wk.max())
            lo = np.where(big, Y0, np.inf).min(axis=0)
            hi = np.where(big, Y0, -np.inf).max(axis=0)
            has = big.any(axis=0)
            coef[~has, 0] = np.nan                                 # no well-weighted star with data
            pad = np.where(has, 0.5 * (hi - lo) + 0.05, 0.)
            lo, hi = np.where(has, lo - pad, 0.), np.where(has, hi + pad, 0.)
            coef[has, 0] = np.clip(coef[has, 0], lo[has], hi[has])
            break
        res = np.where(good & ok[None], Y - X @ np.nan_to_num(coef).T, np.nan)
        res -= np.nanmean(res, axis=1, keepdims=True)              # a star's overall level is free
        rms = np.sqrt(np.nanmean(res ** 2, axis=1))
        s = np.nanmedian(rms[w0 > 0.1 * w0.max()]) if np.any(w0 > 0.1 * w0.max()) else np.nanmedian(rms)
        u = rms / (ROBUST_C * s)
        wr = np.where(np.isfinite(u) & (u < 1), (1 - u ** 2) ** 2, 0.)
    out = coef[:, 0]
    nrej = int(np.sum(wr < 0.1))
    diag = dict(covered=True, fac=fac, neff=neff, nstar=int(k.sum()), nrej=nrej)
    return out, diag
