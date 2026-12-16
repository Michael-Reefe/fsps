"""
ULLYSES (HST/FUSE UV spectra of massive stars in the LMC, SMC and nearby dwarf galaxies) as an empirical
UV library for the hot-star grids (PoWR, Leitherer2010, Brown/TLUSTY) and the main semi-empirical grid.

Choices (see the report, section "ULLYSES"):
  * stars: the 339 ULLYSES massive-star targets outside the Milky Way (the 160 Galactic targets are T Tauri
    stars: accretion, veiling, emission lines; not usable as templates). Atmospheric parameters only from
    Bestenlehner et al. (2025, XShootU XI; FASTWIND pipeline): Teff and logg, values flagged unreliable
    (')') dropped, and stars with SB2 notes excluded. [M/H] is the host mean (LMC -0.30, SMC -0.70 rel. to
    Zsun=0.0134; Bestenlehner's FASTWIND grids are 0.5 and 0.2 Zsun), flagged as assumed (quality factor 2,
    as for 'assumed' [Fe/H] in the main catalogue); notes questioning Teff also give a factor 2.
  * spectra: per star the best coadded (cspec) spectrum per range: FUV 1150-1700 (COS G130M+G160M, else STIS
    E140M/E140H), NUV 1700-3100 (STIS E230M/E230H, else G230LB, else G230L), FUSE 920-1150 (the only
    product). Low-resolution FUV (G140L) and the STIS G430L/G750L optical (R~500, coarser than the hot
    grids' optical and dominated by well-modelled H/He lines) are not used.
  * wavelengths are vacuum and heliocentric (checked with ISM lines, `checks`); stars are shifted to rest
    with the Bestenlehner RV, verified by cross-correlation against PoWR models.
  * extinction: the spectra are not dereddened (checked: fitted E(B-V) against models); only the line
    structure is used, so the continuum is never taken from the data: each spectrum is warped onto the
    model continuum at its own parameters (smooth spline in ln lambda of data/model, wind lines and ISM
    masked) after an approximate dereddening with the Bestenlehner A_V, and the node spectrum is warped
    again onto the grid's own model at the node.
  * ISM: narrow lines at Milky Way to host velocities and the damped Ly-alpha trough (per-star N(HI) fit)
    are masked; masked pixels are filled from the grid's model at the splice. FUSE spectra with heavy H2
    are dropped.
  * alpha/Fe: the Husser response used for all other libraries fades to zero by 10 kK; every ULLYSES star
    is hotter, so the correction is the identity (applied through alpha.Response with alpha_star = 0, the
    near-solar [alpha/Fe] of young MC stars; the MW trend would be wrong for the Magellanic Clouds).
  * resolution: that of semiemp.res: FUSE and FUV at R = 6500 (constant-R library grid, 2.5 px per FWHM),
    NUV at FWHM 3.0 A (as NGSL); the theory grids underneath are at the same resolution.
"""
import os
import hashlib
import re
import glob
import gzip
import json
import warnings
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.special import voigt_profile
from scipy.interpolate import LSQUnivariateSpline

HERE = os.path.dirname(os.path.abspath(__file__))
SPECTRA = os.path.abspath(os.path.join(HERE, '..'))
ULL_DIR = os.path.expanduser('~/Dropbox/Astrophysics/stellar_templates/ULLYSES')
DATA_DIR = os.path.join(ULL_DIR, 'ullyses')
BEST_DIR = os.path.join(ULL_DIR, 'Bestenlehner2025')
RD_DIR = os.path.join(ULL_DIR, 'Roman-Duval+2025')       # ULLYSES target tables (Roman-Duval et al. 2025, Tables 16-25)
CACHE = os.path.expanduser('~/.cache/fsps_semiempirical/ullyses')
OUT = os.path.join(SPECTRA, 'SEMIEMP')
VAL = os.path.join(OUT, 'validation')
HOT = os.path.join(SPECTRA, 'Hot_spectra')
C_KMS = 299792.458
C_ANG = 299792458e10
ZSUN = 0.0134

HOSTS = {'MW': 0.0, 'LMC': -0.30, 'SMC': -0.70, 'Bridge': -1.0, 'SextansA': -1.1, 'NGC3109': -0.9, 'WLM': -0.9, 'LeoP': -1.5,
         'IC1613': -0.9, 'LeoA': -1.4}
# Roman-Duval host names -> keys above; systemic velocities (km/s) used when a star has no RV (refined by the CCF)
RD_HOSTS = {'LMC': 'LMC', 'SMC': 'SMC', 'Magellanic Bridge': 'Bridge', 'NGC 3109': 'NGC3109', 'Sextans A': 'SextansA',
            'IC 1613': 'IC1613', 'WLM': 'WLM', 'Leo A': 'LeoA', 'Leo P': 'LeoP', 'MW': 'MW'}
HOST_V = {'MW': 0., 'LMC': 262., 'SMC': 146., 'Bridge': 180., 'NGC3109': 403., 'SextansA': 324., 'IC1613': -234., 'WLM': -130.,
          'LeoA': 24., 'LeoP': 264.}
QUAL_LIT = 2.0            # weight divisor for Roman-Duval literature parameters (heterogeneous sources: against
                          # Bestenlehner on common stars, median |dTeff| 1100 K and |dlogg| 0.18)
# spectral-type markers excluded for stars parameterised from the literature (as Bestenlehner's excluded list):
# Wolf-Rayet, LBV, emission-line (Oe/Be/B[e]) stars
RD_EXCL = re.compile(r'(WN|WC|WO|LBV|\[e\]|(?<![a-z])e(?![a-z])|pe(?!c)|f\?p)')     # ... and magnetic Of?p
DWARFS = {'WLM': (0.49, -15.46, 0.3), 'NGC3109': (150.78, -26.16, 0.3), 'SextansA': (152.75, -4.69, 0.2),
          'LeoP': (155.44, 18.09, 0.1), 'IC1613': (16.20, 2.13, 0.4), 'LeoA': (149.86, 30.75, 0.1)}
# Bestenlehner Note1 (G3) letters: SB2 suspicion -> excluded; Teff questioned -> quality factor 2
NOTE_SB2 = set('bm')
NOTE_TEFF = set('aijknoqrstux')

# wavelength segments: (name, lo, hi, FWHM [A], library sampling [A])
# segments: (name, lo, hi, output FWHM in A or None = constant R of semiemp.res, unused). The boundaries and
# resolutions are those of semiemp.res (semilib.resolution.ADOPTED): R = 6500 below 1680 A, 3 A (NGSL) to 3060 A
SEGS = [('fuse', 920., 1150., None, None), ('fuv', 1150., 1680., None, None), ('nuv', 1680., 3060., 3.0, None)]
# native FWHM (A) of the products used (instrument handbooks; LSF cores)
NATIVE_FWHM = {'G130M': 0.08, 'G160M': 0.10, 'E140M': 0.03, 'E140H': 0.012, 'E230M': 0.08, 'E230H': 0.03,
               'G230LB': 2.7, 'G230L': 3.2, 'ALL': 0.07}
FUV_PREF = [('G130M', 'G160M'), ('E140M',), ('E140H',)]
NUV_PREF = [('E230M',), ('E230H',), ('G230LB',), ('G230L',)]


# --------------------------------------------------------------------------------------------------
# catalogue
# --------------------------------------------------------------------------------------------------
def _radec(l):
    ra = (int(l[0:2]) + int(l[3:5]) / 60 + float(l[6:13]) / 3600) * 15
    dec = (int(l[16:18]) + int(l[19:21]) / 60 + float(l[22:29]) / 3600) * (-1 if l[15] == '-' else 1)
    return ra, dec


def _f(s):
    s = s.strip()
    try:
        return float(s)
    except ValueError:
        return np.nan


def read_bestenlehner():
    """Tables A1 (SMC) and A2 (LMC) of Bestenlehner+25, plus the excluded lists A3/A4."""
    rows = []
    # (file, galaxy, RV, Teff, f_Teff, logg, f_logg, Note1, AV, alias, SpT, vsini) byte slices (0-based, end exclusive)
    spec = {'tablea1.dat.txt': ('SMC', (111, 114), (115, 120), None, (133, 137), (137, 138), (260, 283), (470, 475),
                                (31, 67), (90, 110), (234, 237)),
            'tablea2.dat.txt': ('LMC', (127, 130), (131, 135), (135, 136), (151, 155), (155, 156), (279, 301), (487, 492),
                                (31, 75), (105, 126), (253, 256))}
    for fn, (gal, rv, te, fte, lg, flg, n1, av, al, sp, vs) in spec.items():
        for l in open(os.path.join(BEST_DIR, fn)):
            l = l.rstrip('\n').ljust(500)
            ra, dec = _radec(l)
            unrel_t = fte is not None and ')' in l[slice(*fte)]
            unrel_g = ')' in l[slice(*flg)]
            rows.append(dict(ra=ra, dec=dec, gal=gal, alias=l[slice(*al)].strip(), sptype=l[slice(*sp)].strip(),
                             rv=_f(l[slice(*rv)]), teff=_f(l[slice(*te)]) * 1e3, logg=_f(l[slice(*lg)]),
                             teff_unrel=unrel_t, logg_unrel=unrel_g, note=l[slice(*n1)].strip(), av=_f(l[slice(*av)]),
                             vsini=_f(l[slice(*vs)])))
    exc = []
    for fn in ('tablea3.dat.txt', 'tablea4.dat.txt'):
        for l in open(os.path.join(BEST_DIR, fn)):
            l = l.rstrip('\n').ljust(170)
            ra, dec = _radec(l)
            exc.append(dict(ra=ra, dec=dec, alias=l[31:80].strip(), note=l[135:143].strip(),
                            sptype=(l[109:134].strip() or l[80:101].strip())))
    return pd.DataFrame(rows), pd.DataFrame(exc)


def read_romanduval():
    """All ULLYSES target tables of Roman-Duval+25 (Tables 16-25): name, coordinates, host, spectral type,
    literature Teff/logg (+ references), vsini, E(B-V), RV, binary flag."""
    from astropy.table import Table
    K = ['ULLYSES', 'RAdeg', 'DEdeg', 'Host', 'SpT', 'Teff', 'r_Teff', 'logg', 'r_logg', 'vsini', 'r_vsini', 'E(B-V)',
         'RVel', 'Binary']
    out = []
    for fn in sorted(glob.glob(os.path.join(RD_DIR, '*_mrt.txt'))):
        t = Table.read(fn, format='ascii.mrt').to_pandas().reindex(columns=K)
        out.append(t)
    d = pd.concat(out, ignore_index=True)
    d.columns = ['name', 'ra', 'dec', 'host', 'sptype', 'teff', 'r_teff', 'logg', 'r_logg', 'vsini', 'r_vsini', 'ebv',
                 'rv', 'binary']
    for c in ('ra', 'dec', 'teff', 'logg', 'vsini', 'ebv', 'rv'):
        d[c] = pd.to_numeric(d[c], errors='coerce').astype(float)
    d['host'] = d.host.map(lambda h: RD_HOSTS.get(str(h).strip(), str(h).strip()))
    d['binary'] = d.binary.astype(str).str.upper().str.startswith('T')
    d['sptype'] = d.sptype.fillna('').astype(str)
    return d


def _host(ra, dec):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra * u.deg, dec * u.deg)
    for h, (r0, d0, rad) in DWARFS.items():
        if c.separation(SkyCoord(r0 * u.deg, d0 * u.deg)).deg < rad:
            return h
    if 60 < ra < 100 and -75 < dec < -60:
        return 'LMC'
    if (ra < 35 or ra > 355) and -77 < dec < -68:
        return 'SMC'
    return 'MW'


def target_files():
    """{target directory name: [file paths]}"""
    out = {}
    for d in sorted(os.listdir(DATA_DIR)):
        p = os.path.join(DATA_DIR, d)
        if os.path.isdir(p):
            out[d] = sorted(glob.glob(os.path.join(p, '*.fits')))
    return out


def file_info(path):
    from astropy.io import fits
    h = fits.getheader(path, 0)
    b = os.path.basename(path)
    return dict(path=path, kind=b.split('_')[-1][:-5], instr=str(h.get('INSTRUME')).strip(),
                grating=str(h.get('DISPERSR')).strip(), ra=h.get('TARG_RA'), dec=h.get('TARG_DEC'),
                targ=str(h.get('TARGNAME')).strip())


def build_catalogue(verbose=True):
    """-> SEMIEMP/ullyses_stars.csv: one row per ULLYSES target, with host, Bestenlehner match,
    adopted parameters, quality factor, chosen products per segment and the reason if not used."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    best, exc = read_bestenlehner()
    bc = SkyCoord(best.ra.values * u.deg, best.dec.values * u.deg)
    ec = SkyCoord(exc.ra.values * u.deg, exc.dec.values * u.deg)
    rdt = read_romanduval()
    rc = SkyCoord(rdt.ra.values * u.deg, rdt.dec.values * u.deg)
    rows = []
    for name, files in target_files().items():
        info = [file_info(f) for f in files]
        if not info:
            continue
        ra, dec = info[0]['ra'], info[0]['dec']
        c = SkyCoord(ra * u.deg, dec * u.deg)
        i, sep, _ = c.match_to_catalog_sky(bc)
        j, sepe, _ = c.match_to_catalog_sky(ec)
        k, sepr, _ = c.match_to_catalog_sky(rc)
        rd = rdt.iloc[int(k)] if sepr.arcsec < 2 else None
        host = rd.host if rd is not None else _host(ra, dec)
        r = dict(name=name, targname=info[0]['targ'], ra=ra, dec=dec, host=host, teff=np.nan, logg=np.nan,
                 feh=HOSTS.get(host, np.nan), feh_src='host_mean', rv=np.nan, rv_src='', av=np.nan, qual=1.0, sptype='',
                 best_alias='', best_note='', par_src='', vsini=np.nan, vsini_src='', use='', why='')
        if rd is not None:
            r['sptype'] = rd.sptype
            if np.isfinite(rd.vsini):
                r['vsini'], r['vsini_src'] = rd.vsini, f'RD25:{rd.r_vsini}'
        cspec = {f['grating']: f['path'] for f in info if f['kind'] == 'cspec'}
        aspec = {f['grating']: f['path'] for f in info if f['kind'] == 'aspec' and f['instr'] == 'FUV'}
        for seg, prefs, pool in (('fuv', FUV_PREF, cspec), ('nuv', NUV_PREF, cspec)):
            for p in prefs:
                if all(g in pool for g in p):
                    r[seg] = ';'.join(pool[g] for g in p)
                    r[seg + '_gr'] = '+'.join(p)
                    break
        if 'ALL' in aspec:
            r['fuse'], r['fuse_gr'] = aspec['ALL'], 'ALL'
        law_rv = FM[host_law(host)]['rv']
        if host == 'MW':
            r['why'] = 'Galactic target (pre-main-sequence star)'
        elif sepe.arcsec < 2:
            e = exc.iloc[int(j)]
            r['why'] = f'Bestenlehner excluded list ({e.sptype}; {e.note or "binary/OeBe/WR"})'
            r['sptype'] = e.sptype
        else:
            bok = False
            if sep.arcsec < 2:
                b = best.iloc[int(i)]
                r.update(best_alias=b.alias, best_note=b.note, sptype=b.sptype, rv=b.rv, rv_src='B25', av=b.av)
                if np.isfinite(b.vsini):
                    r['vsini'], r['vsini_src'] = b.vsini, 'B25'
                notes = set(re.findall(r'(?<![A-Za-z])([a-x])(?![A-Za-z])', b.note))     # single-letter G3 notes
                if notes & NOTE_SB2:
                    r['why'] = f'Bestenlehner note {b.note}: SB2 suspected'
                elif not (np.isfinite(b.teff) and np.isfinite(b.logg)) or b.teff_unrel or b.logg_unrel:
                    r['why'] = 'Bestenlehner Teff/logg missing or flagged unreliable'
                else:
                    r.update(teff=b.teff, logg=b.logg, par_src='B25')
                    r['qual'] = 2.0 * (2.0 if notes & NOTE_TEFF else 1.0)     # assumed [M/H] x Teff note
                    bok = True
            if not bok and not r['why'].startswith('Bestenlehner note'):
                # fallback: literature parameters compiled by Roman-Duval+25 (both Teff and logg required)
                if rd is None or not (np.isfinite(rd.teff) and np.isfinite(rd.logg)):
                    r['why'] = r['why'] or 'no parameters (Bestenlehner or Roman-Duval literature)'
                    if r['why'].startswith('Bestenlehner Teff/logg'):
                        r['why'] += '; no Roman-Duval literature Teff+logg'
                elif rd.binary:
                    r['why'] = f'Roman-Duval: binary ({rd.sptype})'
                elif RD_EXCL.search(rd.sptype):
                    r['why'] = f'Roman-Duval: WR/LBV/emission-line star ({rd.sptype})'
                elif not np.isfinite(HOSTS.get(host, np.nan)):
                    r['why'] = f'no host metallicity ({host})'
                else:
                    r.update(teff=float(rd.teff), logg=float(rd.logg), par_src=f'RD25:{rd.r_teff}', why='',
                             qual=2.0 * QUAL_LIT)
                    if not np.isfinite(r['rv']):
                        r['rv'], r['rv_src'] = (rd.rv, 'RD25') if np.isfinite(rd.rv) else (HOST_V[host], 'host')
                    if not np.isfinite(r['av']) and np.isfinite(rd.ebv):
                        r['av'] = rd.ebv * law_rv
            if not r['why'] and 'fuv' not in r:
                r['why'] = 'no medium-resolution FUV spectrum'
        r['use'] = '' if r['why'] else 'yes'
        rows.append(r)
    df = pd.DataFrame(rows)
    df = pd.concat([df, iue_rows(df)], ignore_index=True)
    os.makedirs(OUT, exist_ok=True)
    df.to_csv(os.path.join(OUT, 'ullyses_stars.csv'), index=False)
    if verbose:
        print(f'ULLYSES targets: {len(df)}; usable: {(df.use == "yes").sum()}')
        print(df.loc[df.use != 'yes', 'why'].str.replace(r' \(.*', '', regex=True).value_counts().to_string())
    return df


IUE_QUAL = {2.0: 2.0, 4.0: 2.0 * QUAL_LIT}   # iue_stars.csv qual (2 spectroscopic analyses, 4 PASTEL) -> weight divisor


def iue_rows(ull):
    """Catalogue rows of the IUE high-dispersion O/B stars (semilib/iue.py; stellar_templates/IUE/highdisp):
    literature Teff/logg (IACOB, Simon-Diaz+17, Huang & Gies 10, Nieva & Przybilla 12, PASTEL), [M/H] = host mean
    (MW solar), SIMBAD RV (else the CCF), no Be/emission-line or SB/EB/composite stars. Magellanic stars that are
    already used ULLYSES targets are skipped (ULLYSES spectra are far better)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from . import iue as IUE
    st = IUE.stars()
    used = ull[ull.use == 'yes']
    uc = SkyCoord(used.ra.values * u.deg, used.dec.values * u.deg) if len(used) else None
    rows = []
    for _, s in st.iterrows():
        r = dict(name=f'IUE {s["name"]}', targname=s['name'], ra=s.ra, dec=s.dec, host=s.host, teff=s.teff, logg=s.logg,
                 feh=HOSTS.get(s.host, np.nan), feh_src='host_mean', rv=s.rv if np.isfinite(s.rv) else HOST_V[s.host],
                 rv_src='SIMBAD' if np.isfinite(s.rv) else 'host', av=np.nan, qual=IUE_QUAL.get(float(s.qual), 4.),
                 sptype=s.sptype, best_alias='', best_note='', par_src=f'IUE:{s.par_src}', vsini=s.vsini,
                 vsini_src=s.vsini_src if isinstance(s.vsini_src, str) else '', use='', why='')
        if s.n_swp > 0:
            r['fuv'], r['fuv_gr'] = f'iue:swp:{int(s.grp)}', 'IUE-SWP'
        if s.n_lw > 0:
            r['nuv'], r['nuv_gr'] = f'iue:lw:{int(s.grp)}', 'IUE-LW'
        if uc is not None and s.host != 'MW':
            _, sep, _ = SkyCoord(s.ra * u.deg, s.dec * u.deg).match_to_catalog_sky(uc)
            if sep.arcsec < 5:
                r['why'] = 'IUE duplicate of a used ULLYSES star'
        r['use'] = '' if r['why'] else 'yes'
        rows.append(r)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------------------
# reading spectra
# --------------------------------------------------------------------------------------------------
def read_product(path):
    from astropy.io import fits
    d = fits.getdata(path, 1)
    w = np.asarray(d['WAVELENGTH'][0], float)
    f = np.asarray(d['FLUX'][0], float)
    e = np.asarray(d['ERROR'][0], float)
    o = np.argsort(w)
    w, f, e = w[o], f[o], e[o]
    good = np.isfinite(w) & np.isfinite(f) & np.isfinite(e) & (e > 0)
    return w, f, e, good


def read_segment(row, seg):
    """Native-resolution spectrum of one star in one segment (several gratings abutted at the S/N
    crossover in their overlap). Returns (w, f, e, good, grating per pixel) or None."""
    paths = row.get(seg)
    if not isinstance(paths, str) or not paths:
        return None
    if paths.startswith('iue:'):                                 # 'iue:<camera>:<group id>' (semilib/iue.py co-add)
        from . import iue as IUE
        _, cam, grp = paths.split(':')
        s = IUE.star_spectrum(int(grp), cam)
        if s is None:
            return None
        w, f, e, g = s
        return w, f, e, g, np.full(len(w), 'IUE-SWP' if cam == 'swp' else 'IUE-LW', dtype=object)
    parts = [read_product(p) for p in paths.split(';')]
    grs = row.get(seg + '_gr', '').split('+')
    if len(parts) == 1:
        w, f, e, g = parts[0]
        return w, f, e, g, np.full(len(w), grs[0], dtype=object)
    (w1, f1, e1, g1), (w2, f2, e2, g2) = parts[:2]
    lo, hi = max(w1[g1].min(), w2[g2].min()), min(w1[g1].max(), w2[g2].max())
    cut = 0.5 * (lo + hi)
    if hi > lo:
        # crossover: where the smoothed S/N of the redder grating overtakes the bluer one
        x = np.linspace(lo, hi, 200)
        s1 = np.interp(x, w1[g1], gaussian_filter1d(np.where(g1, f1 / np.where(e1 > 0, e1, 1), 0), 50)[g1])
        s2 = np.interp(x, w2[g2], gaussian_filter1d(np.where(g2, f2 / np.where(e2 > 0, e2, 1), 0), 50)[g2])
        k = np.where(s2 >= s1)[0]
        cut = x[k[0]] if len(k) else hi
    a, b = w1 < cut, w2 >= cut
    return (np.concatenate([w1[a], w2[b]]), np.concatenate([f1[a], f2[b]]), np.concatenate([e1[a], e2[b]]),
            np.concatenate([g1[a], g2[b]]), np.concatenate([np.full(a.sum(), grs[0], object), np.full(b.sum(), grs[1], object)]))


# --------------------------------------------------------------------------------------------------
# hot-star grids (FSPS text format; cached as npz)
# --------------------------------------------------------------------------------------------------
# --------------------------------------------------------------------------------------------------
# rotational broadening of the hot theory grids (applied before the ULLYSES lines are spliced on)
# --------------------------------------------------------------------------------------------------
ROT_GRIDS = ('powr',)   # (Leitherer2010 left the FSPS hot-star chain 2026-12-15)
# Brown stays unrotated: it also serves BHB/EHB, post-AGB and WD phases (slow rotators)
ROT_EPS = 0.6             # linear limb darkening of the rotation kernel (Gray)
ROT_H = (0.04, 0.3)       # starting kernel widths in (log Teff, logg) for the vsini mixture at a node
ROT_NEFF = 8              # widths grow by 1.4 until the weighted sample has at least this effective size
ROT_DV = 5.               # km/s, ln-lambda step of the convolution grid
ROT_WMAX = 3.0e4          # A; no broadening beyond (grid sampling there is far coarser than any kernel)


def rot_kernel(v, dv=ROT_DV, eps=ROT_EPS):
    """Gray rotation profile for vsini v (km/s) sampled every dv km/s (normalised); delta for v < dv."""
    if not np.isfinite(v) or v < dv:
        return np.array([1.])
    n = int(np.ceil(v / dv))
    x = np.clip(np.arange(-n, n + 1) * dv / v, -1, 1)
    k = 2 * (1 - eps) * np.sqrt(1 - x ** 2) + np.pi * eps / 2 * (1 - x ** 2)
    return k / k.sum()


def rot_sample():
    """(log Teff, logg, vsini) of the template stars (used, parameterised, single, no emission lines)."""
    d = pd.read_csv(os.path.join(OUT, 'ullyses_stars.csv'))
    m = (d.use == 'yes') & np.isfinite(d.vsini) & np.isfinite(d.teff) & np.isfinite(d.logg)
    return np.column_stack([np.log10(d.teff[m]), d.logg[m], d.vsini[m]])


def rot_mixture(logt, logg, sample, dv=ROT_DV):
    """Population rotation kernel at (logt, logg): the weighted mean of the stars' Gray kernels (Gaussian weights
    in log Teff and logg, widths grown until N_eff >= ROT_NEFF). Returns (kernel, weighted median vsini, N_eff)."""
    fac = 1.0
    while True:
        w = np.exp(-0.5 * (((sample[:, 0] - logt) / (ROT_H[0] * fac)) ** 2 + ((sample[:, 1] - logg) / (ROT_H[1] * fac)) ** 2))
        neff = w.sum() ** 2 / max(np.sum(w ** 2), 1e-300)
        if neff >= ROT_NEFF or fac > 20:
            break
        fac *= 1.4
    w = w / w.sum()
    n = int(np.ceil(np.nanmax(sample[:, 2]) / dv)) + 1
    K = np.zeros(2 * n + 1)
    for wi, v in zip(w, sample[:, 2]):
        if wi < 1e-4:
            continue
        k = rot_kernel(v, dv)
        h = len(k) // 2
        K[n - h:n + h + 1] += wi * k
    o = np.argsort(sample[:, 2])
    vmed = float(np.interp(0.5, np.cumsum(w[o]), sample[o, 2]))
    nz = np.nonzero(K)[0]
    h = max(n - nz[0], nz[-1] - n)
    return K[n - h:n + h + 1] / K.sum(), vmed, neff


def rotate_fnu(wave, fnu, K, dv=ROT_DV):
    """Convolve one spectrum (F_nu on `wave`) with kernel K (velocity steps dv) below ROT_WMAX, on a uniform
    ln-lambda grid; resampled back and renormalised to the original integral over wavelength of F_lambda."""
    if len(K) == 1:
        return fnu
    m = (wave > 0) & (wave <= ROT_WMAX)
    lo, hi = np.log(wave[m][0]), np.log(wave[m][-1])
    x = np.arange(lo, hi + 1e-12, dv / C_KMS)
    y = np.interp(x, np.log(wave[m]), fnu[m])
    h = len(K) // 2
    yp = np.concatenate([np.full(h, y[0]), y, np.full(h, y[-1])])
    yc = np.convolve(yp, K[::-1], mode='valid')
    out = fnu.copy()
    out[m] = np.interp(np.log(wave[m]), x, yc)
    flam0 = np.trapz(fnu * C_ANG / wave ** 2, wave)
    flam1 = np.trapz(out * C_ANG / wave ** 2, wave)
    return out * flam0 / flam1


def load_grid_rot(gname, zval):
    """Theory cube of `gname` at zval with the population rotation kernel applied at every node (cached), or the
    theory cube itself for grids not in ROT_GRIDS. Returns (wave, cube, info DataFrame)."""
    wave, cube = load_grid(gname, zval)
    if gname not in ROT_GRIDS:
        return wave, cube, pd.DataFrame()
    cf = os.path.join(CACHE, f'grid_{gname}_rot_z{zval:.4f}.npz')
    smp = rot_sample()
    # keyed on the base cube too, so a regenerated theory grid is never paired with a stale rotated copy
    key = hashlib.sha1(smp.tobytes() + repr((ROT_EPS, ROT_H, ROT_NEFF, ROT_DV, ROT_WMAX)).encode()
                       + np.ascontiguousarray(cube).tobytes() + np.ascontiguousarray(wave).tobytes()).hexdigest()
    if os.path.exists(cf):
        c = np.load(cf, allow_pickle=True)
        if str(c['key']) == key:
            return c['wave'], c['cube'], pd.DataFrame(c['info'].tolist())
    lt, lg, _ = grid_axes(gname)
    i5 = np.argmin(np.abs(wave - 5000.))
    out = cube.copy()
    info = []
    for it, t in enumerate(lt):
        for ig, g in enumerate(lg):
            if not cube[i5, it, ig] > 0:
                continue
            K, vmed, neff = rot_mixture(t, g, smp)
            out[:, it, ig] = rotate_fnu(wave, cube[:, it, ig].astype(float), K).astype(np.float32)
            info.append(dict(logt=t, logg=g, vsini_med=vmed, neff=neff, kernel_halfwidth=len(K) // 2 * ROT_DV))
    np.savez(cf, wave=wave, cube=out, info=np.array(info, dtype=object), key=key)
    return wave, out, pd.DataFrame(info)


GRIDS = {
    'powr': ('PoWR', 'PoWR_z{z}.spec', 'PoWR.teff', 'PoWR.logg', 'PoWR_zlegend.dat'),
    'leitherer': ('Leitherer2010', 'Leitherer2010z{z}.spec', 'Leitherer2010.teff', 'Leitherer2010.logg',
                  'Leitherer2010_zlegend.dat'),
    'brown': ('Brown1996', 'Brown1996z{z}.spec', 'Brown1996.teff', 'Brown1996.logg', 'Brown1996_zlegend.dat'),
}


def grid_axes(gname):
    d, _, ft, fg, fz = GRIDS[gname]
    base = os.path.join(HOT, d)
    return (np.loadtxt(os.path.join(base, ft)), np.loadtxt(os.path.join(base, fg)),
            np.atleast_1d(np.loadtxt(os.path.join(base, fz))))


def load_grid(gname, zval, src_dir=None):
    """(wave, cube[nwave, nlogt, nlogg]) of unit-integral F_nu (FSPS hot-library units) for one
    metallicity of the theory grid (cached as float32 npz)."""
    d, pat, *_ = GRIDS[gname]
    zs = f'{zval:.4f}'
    os.makedirs(CACHE, exist_ok=True)
    cf = os.path.join(CACHE, f'grid_{gname}_z{zs}.npz')
    base = src_dir or os.path.join(HOT, d)
    fn = os.path.join(base, pat.format(z=zs))
    if not os.path.exists(fn):
        fn += '.gz'
    if os.path.exists(cf) and os.path.getmtime(cf) > os.path.getmtime(fn):
        c = np.load(cf)
        return c['wave'], c['cube']
    lt, lg, _ = grid_axes(gname)
    op = gzip.open if fn.endswith('.gz') else open
    arr = pd.read_csv(op(fn, 'rt'), sep=r'\s+', header=None, dtype=np.float64, engine='c').to_numpy()
    wave = arr[:, 0]
    if not np.all(np.diff(wave) > 0):
        raise ValueError(f'{fn}: wavelength column not strictly increasing (written at too low precision?)')
    cube = arr[:, 1:].reshape(len(wave), len(lt), len(lg), order='F').astype(np.float32)
    np.savez(cf, wave=wave, cube=cube)
    return wave, cube


class HotModels:
    """Model F_lambda (arbitrary scale) of a theory grid at (Teff, logg, [M/H]): bilinear in (log Teff,
    logg) inside one cell whose four corners all exist, linear in log flux between the bracketing
    metallicities (no extrapolation), as FSPS does."""

    def __init__(self, gname, rotated=False):
        self.name = gname
        self.rotated = rotated
        self.lt, self.lg, self.z = grid_axes(gname)
        self.logz = np.log10(self.z / ZSUN)
        self.cubes = {}
        self.wave = None

    def cube(self, k):
        if k not in self.cubes:
            if self.rotated:
                self.wave, self.cubes[k], _ = load_grid_rot(self.name, self.z[k])
            else:
                self.wave, self.cubes[k] = load_grid(self.name, self.z[k])
        return self.cubes[k]

    def cell(self, teff, logg):
        lt = np.log10(teff)
        if not (self.lt[0] <= lt <= self.lt[-1] and self.lg[0] <= logg <= self.lg[-1]):
            return None
        i = int(np.clip(np.searchsorted(self.lt, lt) - 1, 0, len(self.lt) - 2))
        j = int(np.clip(np.searchsorted(self.lg, logg) - 1, 0, len(self.lg) - 2))
        t = (lt - self.lt[i]) / (self.lt[i + 1] - self.lt[i])
        u = (logg - self.lg[j]) / (self.lg[j + 1] - self.lg[j])
        return i, j, t, u

    def at_z(self, k, teff, logg):
        c = self.cell(teff, logg)
        if c is None:
            return None
        i, j, t, u = c
        C = self.cube(k)
        i5 = np.argmin(np.abs(self.wave - 5000.))
        if min(C[i5, i, j], C[i5, i + 1, j], C[i5, i, j + 1], C[i5, i + 1, j + 1]) <= 0:
            return None
        return ((1 - t) * (1 - u) * C[:, i, j] + t * (1 - u) * C[:, i + 1, j] + (1 - t) * u * C[:, i, j + 1] +
                t * u * C[:, i + 1, j + 1]).astype(float)

    def nearest(self, teff, logg, logz):
        """F_lambda of the existing node nearest in (log Teff, logg) grid steps, at the nearest metallicity."""
        k = int(np.argmin(np.abs(self.logz - logz)))
        C = self.cube(k)
        i5 = np.argmin(np.abs(self.wave - 5000.))
        have = C[i5] > 0
        dt, dg = np.median(np.diff(self.lt)), np.median(np.diff(self.lg))
        d = ((self.lt[:, None] - np.log10(teff)) / dt) ** 2 + ((self.lg[None, :] - logg) / dg) ** 2
        d[~have] = np.inf
        i, j = np.unravel_index(np.argmin(d), d.shape)
        return C[:, i, j].astype(float) * C_ANG / self.wave ** 2 if np.isfinite(d[i, j]) else None

    def __call__(self, teff, logg, logz):
        k = int(np.clip(np.searchsorted(self.logz, logz) - 1, 0, len(self.logz) - 2))
        x = float(np.clip((logz - self.logz[k]) / (self.logz[k + 1] - self.logz[k]), 0, 1))
        a = self.at_z(k, teff, logg) if x < 1 else None
        b = self.at_z(k + 1, teff, logg) if x > 0 else None
        if (x < 1 and a is None) or (x > 0 and b is None):
            return None
        if a is None:
            fnu = b
        elif b is None:
            fnu = a
        else:
            fnu = np.exp((1 - x) * np.log(np.maximum(a, 1e-300)) + x * np.log(np.maximum(b, 1e-300)))
        return fnu * C_ANG / self.wave ** 2          # -> F_lambda shape


def model_for_star(models, teff, logg, logz, nearest=False):
    """F_lambda of the first theory grid (in the given order) that covers the star; (name, wave, F).
    nearest=True: if none covers it, the nearest existing node (in grid steps of log Teff and logg) of the
    first grid, used only as a continuum shape for the warp."""
    for m in models:
        F = m(teff, logg, logz)
        if F is not None:
            return m.name, m.wave, F
    if nearest:
        m = models[0]
        F = m.nearest(teff, logg, logz)
        if F is not None:
            return m.name + '_nearest', m.wave, F
    return None, None, None


# --------------------------------------------------------------------------------------------------
# ISM, wind lines, Ly-alpha, H2
# --------------------------------------------------------------------------------------------------
# narrow interstellar lines (vacuum A); strong (saturated) lines get a wider velocity margin
ISM_STRONG = [1190.416, 1193.290, 1260.422, 1302.168, 1304.370, 1334.532, 1335.708, 1526.707, 1670.789,
              1199.550, 1200.223, 1200.710, 1206.500, 2344.214, 2374.461, 2382.765, 2586.650, 2600.173,
              2796.354, 2803.531, 1608.451, 1144.938, 1036.337, 1037.018, 1039.230, 988.773, 1031.926, 1037.617,
              977.020, 1083.994, 1048.220, 1066.660, 989.799, 1020.699, 1122.524, 1125.448, 1143.226, 1096.877,
              1063.176, 1121.975, 1152.818]
ISM_WEAK = [1250.578, 1253.805, 1259.518, 1277.245, 1328.833, 1560.309, 1656.928, 1317.217, 1370.132, 1454.842,
            1709.604, 1741.553, 1751.915, 1808.013, 1854.718, 1862.790, 2026.137, 2062.664, 2056.257, 2062.236,
            2066.164, 2576.877, 2594.499, 2606.462, 2852.964, 1548.204, 1550.781, 1393.760, 1402.773, 1238.821,
            1242.804, 1611.200, 2249.877, 2260.780, 1347.240, 1239.925, 1240.395]
# stellar wind / strong photospheric features excluded from the continuum warp: (centre, -dv, +dv) km/s
WIND_LINES = [(1238.821, 3500, 0), (1242.804, 0, 1500), (1393.760, 3500, 0), (1402.773, 0, 1500),
              (1548.204, 3500, 0), (1550.781, 0, 1500), (1640.42, 2500, 1500), (1718.55, 2500, 1500),
              (1175.7, 2500, 1500), (1371.3, 1500, 1500), (1031.926, 3500, 0), (1037.617, 0, 1500),
              (977.02, 2500, 1500), (1215.67, 3000, 3000), (1025.72, 3000, 3000)]
# Lyman-band H2 lines R(0), R(1), P(1) of v'-0 bands (vacuum A), for the FUSE H2 test
H2_LYMAN = [(1108.127, 1108.633, 1110.062), (1092.195, 1092.732, 1094.052), (1077.140, 1077.700, 1078.925),
            (1062.882, 1063.460, 1064.606), (1049.367, 1049.960, 1051.033), (1036.545, 1037.149, 1038.157),
            (1012.810, 1013.434, 1014.325), (1001.824, 1002.449, 1003.294)]
LYA = 1215.670
H2_HEAVY = 0.35         # median residual flux at the H2 R(0)/R(1) line centres below this: heavy H2


def ism_mask(w_rest, rv):
    """True where interstellar absorption (Milky Way at v_helio ~ 0 to the host at ~rv) may fall, for a
    spectrum already shifted to the star's rest frame (w_rest)."""
    bad = np.zeros(len(w_rest), bool)
    # heliocentric velocities -60 .. rv+80 km/s map to stellar-frame velocities -60-rv .. +80
    for lines, pad in ((ISM_STRONG, 100.), (ISM_WEAK, 40.)):
        for lc in lines:
            v = (w_rest / lc - 1) * C_KMS
            bad |= (v > -60. - rv - pad) & (v < 80. + pad)
    return bad


def wind_mask(w):
    bad = np.zeros(len(w), bool)
    for lc, vb, vr in WIND_LINES:
        v = (w / lc - 1) * C_KMS
        bad |= (v > -vb) & (v < vr)
    return bad


def lya_transmission(w_rest, nhi, rv):
    """Damped Ly-alpha transmission of a column N(HI) at the host velocity (~ the star's rest frame,
    offset by the MW/host split: half at the MW (-rv) and half at the host would change the wings by
    << the fit error, so one component at v=0 in the star's frame is used)."""
    gamma = 6.265e8
    lam0 = LYA * 1e-8
    nu = C_ANG / w_rest
    nu0 = C_ANG / LYA
    b = 15e5                                                    # cm/s
    sig = nu0 * b / 2.99792458e10 / np.sqrt(2)
    phi = voigt_profile(nu - nu0, sig, gamma / (4 * np.pi))     # per Hz
    cross = 0.02654 * 0.4164 * phi                              # pi e^2/(m c) f phi
    return np.exp(-np.clip(nhi * cross, 0, 700))


def fit_nhi(w, f, good, model, rv):
    """Fit log N(HI) to data / model over 1150-1400 A with a quadratic in lambda, ISM/wind/core masked.
    Returns (log N, rms)."""
    m = good & (w > 1150.) & (w < 1400.) & ~ism_mask(w, rv) & ~(np.abs(w - LYA) < 6.) & ~wind_mask(w)
    m &= np.isfinite(model) & (model > 0) & (f > 0)
    m[np.abs(w - LYA) < 30.] &= True
    if m.sum() < 100:
        return np.nan, np.nan
    x = (w[m] - 1300.) / 100.
    y = np.log(f[m] / model[m])
    best = (np.inf, np.nan)
    for lnh in np.arange(19.0, 23.01, 0.02):
        t = lya_transmission(w[m], 10 ** lnh, rv)
        ok = t > 1e-3
        if ok.sum() < 50:
            continue
        A = np.column_stack([np.ones(ok.sum()), x[ok], x[ok] ** 2])
        yy = y[ok] - np.log(t[ok])
        c, *_ = np.linalg.lstsq(A, yy, rcond=None)
        r = yy - A @ c
        s = np.sqrt(np.mean(r ** 2)) * np.sqrt(len(r) / ok.sum())   # per used point
        # penalise masking: compare total chi2 incl. the pixels the transmission removes
        chi = np.sum(r ** 2) + np.sum(~ok) * 4 * np.var(r)
        if chi < best[0]:
            best = (chi, lnh)
    return best[1], np.nan


def h2_index(w, f, good, rv_helio):
    """Median over Lyman bands of (flux at the R(0)/R(1) centres) / (local 90th percentile), at the MW
    (v=0) and host (v=rv_helio) velocities, in the heliocentric frame. Low = heavy H2."""
    out = {}
    for tag, v in (('mw', 0.), ('host', rv_helio)):
        vals = []
        for lines in H2_LYMAN:
            for lc in lines[:2]:
                l = lc * (1 + v / C_KMS)
                core = good & (np.abs(w - l) < 0.06)
                loc = good & (np.abs(w - l) < 2.5)
                if core.sum() < 2 or loc.sum() < 20:
                    continue
                ref = np.percentile(f[loc], 90)
                if ref > 0:
                    vals.append(np.median(f[core]) / ref)
        out[tag] = float(np.median(vals)) if len(vals) >= 6 else np.nan
    return out


# --------------------------------------------------------------------------------------------------
# extinction curves (A_lambda / E(B-V)) for the approximate dereddening and the checks
# --------------------------------------------------------------------------------------------------
FM = {'LMC': dict(c1=-0.890, c2=0.998, c3=2.719, c4=0.400, x0=4.579, gam=0.934, rv=3.41),    # Gordon+03 LMC avg
      'SMC': dict(c1=-4.959, c2=2.264, c3=0.389, c4=0.461, x0=4.600, gam=1.000, rv=2.74),    # Gordon+03 SMC bar
      'MW': dict(c1=2.030 - 3.007 * (-0.824 + 4.717 / 3.1), c2=-0.824 + 4.717 / 3.1, c3=3.23, c4=0.41,
                 x0=4.596, gam=0.99, rv=3.1)}                                                 # Fitzpatrick 99, R_V=3.1


def host_law(host):
    """Extinction curve of a host: MW (IUE Galactic stars), LMC, else SMC (SMC, Bridge, dwarf galaxies)."""
    return host if host in ('MW', 'LMC') else 'SMC'


def fm90_alam_ebv(w, law):
    """A_lambda/E(B-V) of a Fitzpatrick & Massa (1990) parametrisation (UV, x = 1/um > 3.3); below
    x=3.3 (lambda > 3030 A) the curve is continued linearly in x to A_V at x=1.82 (only the UV is used)."""
    p = FM[law]
    x = 1e4 / np.asarray(w, float)

    def uv(x):
        d = x ** 2 / ((x ** 2 - p['x0'] ** 2) ** 2 + (x * p['gam']) ** 2)
        fx = np.where(x > 5.9, 0.5392 * (x - 5.9) ** 2 + 0.05644 * (x - 5.9) ** 3, 0.)
        return p['c1'] + p['c2'] * x + p['c3'] * d + p['c4'] * fx + p['rv']
    out = uv(np.maximum(x, 3.3))
    lo = x < 3.3
    if lo.any():
        a33 = uv(np.array([3.3]))[0]
        out[lo] = p['rv'] + (a33 - p['rv']) * (x[lo] - 1.82) / (3.3 - 1.82)
    return out


def mw_alam_ebv(w):
    import extinction
    return extinction.fitzpatrick99(np.asarray(w, float), 3.1, 3.1) / 1.0


# --------------------------------------------------------------------------------------------------
# resolution and resampling
# --------------------------------------------------------------------------------------------------
def degrade(w, f, good, fwhm_in, fwhm_out, grid, step_kms=1.0):
    """Resample onto a fine grid uniform in ln lambda (step_kms), convolve with the Gaussian that takes the
    native resolution fwhm_in (per pixel, A) to the output resolution, and sample at `grid`. fwhm_out: a FWHM
    in A (constant), or None for the constant resolving power of semiemp.res below 1680 A (resolution.FUV_R).
    Masked pixels are interpolated over for the convolution and the output pixel is flagged bad if more than
    20% of its kernel weight came from masked input."""
    from . import resolution as RES
    lam_c = np.median(grid)
    fw_c = lam_c / RES.FUV_R if fwhm_out is None else fwhm_out
    a, b = max(w[good][0], grid[0] - 5 * fw_c), min(w[good][-1], grid[-1] + 5 * fw_c)
    if b <= a + 10 * fw_c:
        return np.full(len(grid), np.nan), np.zeros(len(grid), bool)
    dl = step_kms / C_KMS
    x = np.exp(np.arange(np.log(a), np.log(b), dl))
    fi = np.interp(x, w[good], f[good])
    bad = np.interp(x, w, (~good).astype(float)) > 0.5
    fin = np.median(np.interp(x, w, np.asarray(fwhm_in, float) * np.ones(len(w))) / x)   # native, in ln lambda
    if fwhm_out is None:
        fout = 1. / RES.FUV_R                                                           # constant in ln lambda
        sig = np.sqrt(max(fout ** 2 - fin ** 2, (0.3 * fout) ** 2)) / 2.3548 / dl
        y = gaussian_filter1d(fi, sig)
        bb = gaussian_filter1d(bad.astype(float), sig)
    else:                                                                               # constant FWHM in A:
        u = np.arange(a, b, 0.02)                                                       # work in lambda
        fu = np.interp(u, x, fi); bu = np.interp(u, x, bad.astype(float))
        sig = np.sqrt(max(fwhm_out ** 2 - (fin * lam_c) ** 2, (0.3 * fwhm_out) ** 2)) / 2.3548 / 0.02
        y = np.interp(x, u, gaussian_filter1d(fu, sig))
        bb = np.interp(x, u, gaussian_filter1d(bu, sig))
    out = np.interp(grid, x, y, left=np.nan, right=np.nan)
    ok = np.interp(grid, x, bb, left=1., right=1.) < 0.2
    return out, ok & np.isfinite(out)


def library_wave():
    return np.loadtxt(os.path.join(OUT, 'semiemp.lambda'))


def seg_grid(seg):
    name, lo, hi, fwhm, step = [s for s in SEGS if s[0] == seg][0]
    w = library_wave()
    return w[(w >= lo) & (w < hi)]


# --------------------------------------------------------------------------------------------------
# continuum warp
# --------------------------------------------------------------------------------------------------
WARP_KNOT = 0.05        # knot spacing in ln lambda for the continuum warp spline


def warp_spline(w, ratio_ln, ok, knot=WARP_KNOT, clip=3.0, iters=3):
    """Smooth cubic spline in ln lambda through ln(data/model) on pixels `ok` with iterative clipping.
    Returns the spline evaluated at w (NaN outside the fitted range)."""
    x = np.log(w)
    m = ok & np.isfinite(ratio_ln)
    if m.sum() < 30:
        return np.full(len(w), np.nan)
    xm = x[m]
    for _ in range(iters):
        t = np.arange(xm.min() + knot, xm.max() - knot * 0.5, knot)
        # drop knots without data between them (masked gaps)
        t = t[[np.sum((xm > a - knot) & (xm < a + knot)) > 8 for a in t]] if len(t) else t
        try:
            s = LSQUnivariateSpline(xm, ratio_ln[m], t, k=3)          # w (hence xm) is ascending
        except Exception:
            c = np.polyfit(xm - xm.mean(), ratio_ln[m], 3)
            s = lambda xx, c=c, x0=xm.mean(): np.polyval(c, xx - x0)
        r = ratio_ln[m] - s(xm)
        sd = 1.4826 * np.median(np.abs(r - np.median(r)))
        keep = np.abs(r) < clip * max(sd, 1e-4)
        if keep.all():
            break
        idx = np.where(m)[0]
        m[idx[~keep]] = False
        xm = x[m]
    out = s(x)
    out[(x < xm.min() - 1e-9) | (x > xm.max() + 1e-9)] = np.nan
    return out


# --------------------------------------------------------------------------------------------------
# checks: wavelength medium / frame, stellar RV, extinction, Ly-alpha, H2
# --------------------------------------------------------------------------------------------------
ISM_TEST = {'fuv': [1260.422, 1302.168, 1334.532, 1526.707, 1670.789],
            'nuv': [2344.214, 2382.765, 2586.650, 2600.173, 2796.354, 2803.531]}
AIR_SHIFT_KMS = {2344.214: -87.9, 2382.765: -88.0, 2586.650: -88.0, 2600.173: -88.0, 2796.354: -87.9,
                 2803.531: -87.9}


def _ism_velocity(w, f, good, lc, vlo=-90., vhi=70.):
    """Velocity (km/s, w.r.t. vacuum lc) of the deepest point of the Milky Way ISM component, refined by
    a parabola; None if the line is not clearly detected."""
    v = (w / lc - 1) * C_KMS
    loc = good & (np.abs(v) < 600.)
    m = good & (v > vlo) & (v < vhi)
    if m.sum() < 5 or loc.sum() < 30:
        return None
    ref = np.percentile(f[loc], 90)
    k = np.argmin(f[m])
    if not ref > 0 or f[m][k] > 0.6 * ref:
        return None
    vv, ff = v[m], f[m]
    if 0 < k < len(ff) - 1:
        y0, y1, y2 = ff[k - 1], ff[k], ff[k + 1]
        den = y0 - 2 * y1 + y2
        dk = 0.5 * (y0 - y2) / den if den != 0 else 0.
        return float(vv[k] + dk * (vv[k + 1] - vv[k - 1]) / 2)
    return float(vv[k])


def ccf_velocity(w, f, good, wm, fm, w0, w1, vmax=250., dv=4., smooth_kms=60.):
    """Velocity to ADD to the data (w) to match the model (wm, fm) over [w0, w1]; masked pixels (good=False)
    carry no weight. Both continuum-divided (Gaussian 2500 km/s) and smoothed to smooth_kms."""
    n = int(np.log(w1 / w0) / np.log1p(dv / C_KMS))
    g = w0 * np.exp(np.arange(n) * np.log1p(dv / C_KMS))
    a = np.interp(g, w[good], f[good])
    ma = np.interp(g, w, good.astype(float)) > 0.5
    b = np.interp(g, wm, fm)
    sk = smooth_kms / dv
    a, b = gaussian_filter1d(a, sk), gaussian_filter1d(b, sk)
    a = a / gaussian_filter1d(a, 2500. / dv) - 1
    b = b / gaussian_filter1d(b, 2500. / dv) - 1
    nl = int(vmax / dv)
    lags = np.arange(-nl, nl + 1)
    cc = []
    for k in lags:
        bb = np.roll(b, -k)
        mm = ma & (np.arange(n) >= nl) & (np.arange(n) < n - nl)
        cc.append(np.sum(a[mm] * bb[mm]) / np.sqrt(np.sum(a[mm] ** 2) * np.sum(bb[mm] ** 2) + 1e-300))
    cc = np.array(cc)
    k = int(np.argmax(cc))
    dk = 0.
    if 0 < k < len(cc) - 1:
        y0, y1, y2 = cc[k - 1], cc[k], cc[k + 1]
        dk = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
    return (lags[k] + dk) * dv, float(cc.max())      # >0: data blueshifted w.r.t. the model


def star_models():
    return [HotModels('powr'), HotModels('brown')]      # the FSPS chain: PoWR -> Brown (no Leitherer since 2026-12-15)


def checks(verbose=True):
    """-> validation/ullyses_checks.csv/.txt/.pdf"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    df = pd.read_csv(os.path.join(OUT, 'ullyses_stars.csv'))
    use = df[df.use == 'yes']
    models = star_models()
    rows = []
    for _, r in use.iterrows():
        out = dict(name=r['name'], host=r.host, teff=r.teff, logg=r.logg, rv=r.rv, av=r.av)
        gname, wm, Fm = model_for_star(models, r.teff, r.logg, r.feh)
        out['model'] = gname
        for seg in ('fuv', 'nuv'):
            s = read_segment(r, seg)
            if s is None:
                continue
            w, f, e, good, gr = s
            out[seg + '_gr'] = r.get(seg + '_gr')
            # (1) ISM velocities of the Milky Way component (heliocentric, vacuum rest wavelengths)
            if seg == 'fuv' or str(r.get('nuv_gr')).startswith(('E230', 'IUE')):
                vs = [_ism_velocity(w, f, good, lc) for lc in ISM_TEST[seg]]
                vs = [v for v in vs if v is not None]
                out[seg + '_ism_v'] = np.median(vs) if vs else np.nan
                out[seg + '_ism_n'] = len(vs)
            if Fm is None:
                continue
            # (2) stellar RV: data shifted to rest with the Bestenlehner RV, residual velocity vs the model
            wr = w / (1 + r.rv / C_KMS)
            m = good & ~ism_mask(wr, r.rv) & ~(np.abs(wr - LYA) < 60.)
            if seg == 'fuv':
                dv, cc = ccf_velocity(wr, f, m, wm, Fm, 1260., 1690.)
            else:
                lo = 1720. if str(r.get('nuv_gr')).startswith(('E230', 'IUE')) else 1750.
                dv, cc = ccf_velocity(wr, f, m, wm, Fm, lo, 3050., smooth_kms=60. if lo == 1720. else 250., vmax=400.)
            out[seg + '_drv'], out[seg + '_cc'] = dv, cc
            # (3) extinction: ln(data/model) = c - 0.4 ln10 E(B-V) k_host(lambda) over the segment
            mm = m & ~wind_mask(wr) & (wr > 1250.) & (wr < 3050.)
            if mm.sum() > 200:
                Fi = np.interp(wr, wm, Fm)
                k = fm90_alam_ebv(wr[mm], host_law(r.host))
                y = np.log(np.clip(f[mm], 1e-30, None) / Fi[mm])
                A = np.column_stack([np.ones(mm.sum()), -0.4 * np.log(10) * k])
                c, *_ = np.linalg.lstsq(A, y, rcond=None)
                out[seg + '_ebv_fit'] = c[1]
            if seg == 'fuv':
                Fi = np.interp(wr, wm, Fm)
                lnh, _ = fit_nhi(wr, f, good, Fi, r.rv)
                out['lognhi'] = lnh
        if isinstance(r.get('fuse'), str):
            w, f, e, good = read_product(r.fuse)
            h = h2_index(w, f, good, r.rv)
            out['h2_mw'], out['h2_host'] = h['mw'], h['host']
        rows.append(out)
        if verbose and len(rows) % 20 == 0:
            print(f'  checks: {len(rows)}/{len(use)}', flush=True)
    c = pd.DataFrame(rows)
    c['ebv_best'] = c.av / np.array([FM[host_law(h)]['rv'] for h in c.host])
    c.to_csv(os.path.join(VAL, 'ullyses_checks.csv'), index=False)
    L = []
    for seg in ('fuv', 'nuv'):
        v = c[seg + '_ism_v'].dropna() if seg + '_ism_v' in c else pd.Series(dtype=float)
        if len(v):
            L.append(f'{seg.upper()} Milky Way ISM velocity (vacuum rest wavelengths, heliocentric data): median '
                     f'{v.median():+.1f} km/s, 16-84% {v.quantile(.16):+.1f}..{v.quantile(.84):+.1f} (N={len(v)}); '
                     f'air wavelengths would give {-88 if seg == "nuv" else 0:+d} km/s more negative')
    for seg in ('fuv', 'nuv'):
        if seg + '_drv' in c:
            d = c[[seg + '_drv', seg + '_cc', seg + '_gr']].dropna()
            for gname, dd in d.groupby(seg + '_gr'):
                good = dd[dd[seg + '_cc'] > 0.3]
                L.append(f'{seg.upper()} {gname}: residual stellar velocity after the Bestenlehner RV (CCF vs model): '
                         f'median {good[seg + "_drv"].median():+.1f} km/s, scatter (1.48 MAD) '
                         f'{1.4826 * (good[seg + "_drv"] - good[seg + "_drv"].median()).abs().median():.1f}, '
                         f'N={len(good)} with CCF peak > 0.3 (of {len(dd)})')
    for seg in ('fuv', 'nuv'):
        if seg + '_ebv_fit' in c:
            d = c[[seg + '_ebv_fit', 'ebv_best']].dropna()
            L.append(f'{seg.upper()} extinction fitted to data/model with the host Gordon+03 curve: median E(B-V) '
                     f'{d[seg + "_ebv_fit"].median():+.3f} (16-84% {d[seg + "_ebv_fit"].quantile(.16):+.3f}..'
                     f'{d[seg + "_ebv_fit"].quantile(.84):+.3f}); Bestenlehner A_V/R_V median {d.ebv_best.median():.3f}; '
                     f'correlation {np.corrcoef(d[seg + "_ebv_fit"], d.ebv_best)[0, 1]:.2f} (N={len(d)})')
    if 'lognhi' in c:
        d = c.lognhi.dropna()
        L.append(f'log N(HI) fitted to the damped Ly-alpha: median {d.median():.2f} (16-84% {d.quantile(.16):.2f}..{d.quantile(.84):.2f}, N={len(d)})')
    if 'h2_mw' in c:
        d = c[['h2_mw', 'h2_host']].dropna(how='all')
        heavy = (d.min(axis=1) < H2_HEAVY)
        L.append(f'FUSE H2 index (median residual flux at Lyman-band R(0)/R(1) centres; < {H2_HEAVY} = heavy): '
                 f'{heavy.sum()} of {len(d)} FUSE spectra heavy (MW component median {d.h2_mw.median():.2f}, '
                 f'host {d.h2_host.median():.2f})')
    open(os.path.join(VAL, 'ullyses_checks.txt'), 'w').write('\n'.join(L) + '\n')
    if verbose:
        print('\n'.join(L))
    with PdfPages(os.path.join(VAL, 'ullyses_checks.pdf')) as pdf:
        fig, ax = plt.subplots(2, 2, figsize=(10, 8))
        for seg, col in (('fuv', 'C0'), ('nuv', 'C1')):
            if seg + '_ism_v' in c:
                ax[0, 0].hist(c[seg + '_ism_v'].dropna(), bins=np.arange(-120, 80, 5), alpha=0.6, color=col, label=seg.upper())
            if seg + '_drv' in c:
                ax[0, 1].hist(c.loc[c[seg + '_cc'] > 0.3, seg + '_drv'], bins=np.arange(-150, 150, 8), alpha=0.6, color=col, label=seg.upper())
            if seg + '_ebv_fit' in c:
                ax[1, 0].plot(c.ebv_best, c[seg + '_ebv_fit'], '.', color=col, label=seg.upper())
        ax[0, 0].axvline(-88, ls=':', c='k'); ax[0, 0].set_xlabel('MW ISM velocity, vacuum rest [km/s]'); ax[0, 0].legend()
        ax[0, 0].text(-86, ax[0, 0].get_ylim()[1] * 0.9, 'air', fontsize=8)
        ax[0, 1].set_xlabel('residual stellar velocity after Bestenlehner RV [km/s]'); ax[0, 1].legend()
        x = np.linspace(0, 0.8, 2); ax[1, 0].plot(x, x, 'k:'); ax[1, 0].plot(x, 0 * x, 'k-', lw=0.5)
        ax[1, 0].set_xlabel('Bestenlehner A_V / R_V'); ax[1, 0].set_ylabel('E(B-V) fitted to data/model'); ax[1, 0].legend()
        if 'h2_mw' in c:
            ax[1, 1].hist(c[['h2_mw', 'h2_host']].min(axis=1).dropna(), bins=np.linspace(0, 1, 26))
            ax[1, 1].axvline(H2_HEAVY, c='r', ls=':'); ax[1, 1].set_xlabel('FUSE H2 index (min of MW, host)')
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    return c


# --------------------------------------------------------------------------------------------------
# Lyman series (damped ISM HI) and the BT-Settl models for the coolest stars
# --------------------------------------------------------------------------------------------------
LYMAN = [(1215.670, 0.4164, 6.265e8), (1025.722, 0.07912, 1.897e8), (972.537, 0.02900, 8.127e7),
         (949.743, 0.01394, 4.204e7), (937.803, 0.007799, 2.450e7)]
LYMAN_MASK_T = 0.8        # pixels with ISM HI transmission below this are masked; above it the wing is divided out
H2_KEEP = 0.6             # FUSE spectra kept only if the H2 index (min of MW, host) is at least this


def lyman_transmission(w_rest, nhi, b_kms=15.):
    tau = np.zeros(len(w_rest))
    for lam, fosc, gam in LYMAN:
        nu, nu0 = C_ANG / w_rest, C_ANG / lam
        sig = nu0 * b_kms * 1e5 / 2.99792458e10 / np.sqrt(2)
        tau += nhi * 0.02654 * fosc * voigt_profile(nu - nu0, sig, gam / (4 * np.pi))
    return np.exp(-np.clip(tau, 0, 700))


class BTModels:
    """BT-Settl (alpha=0, bolometric) F_lambda at (Teff, logg, [M/H]) on the BT wavelength grid, for warping
    the ULLYSES stars that no hot grid covers (Teff < 15 kK at logg < 2)."""
    name = 'btsettl'

    def __init__(self):
        from . import splice as Sp
        from . import interp as I
        self.lt, self.lg, self.zz = I.bt_nodes()
        self._load = Sp.load_bt_cube
        self.cubes = {}
        self.wave = None

    def at_z(self, z, teff, logg):
        if z not in self.cubes:
            self.wave, self.cubes[z] = self._load(z)
        C = self.cubes[z]
        lt = np.log10(teff)
        i = int(np.clip(np.searchsorted(self.lt, lt) - 1, 0, len(self.lt) - 2))
        j = int(np.clip(np.searchsorted(self.lg, logg) - 1, 0, len(self.lg) - 2))
        t = np.clip((lt - self.lt[i]) / (self.lt[i + 1] - self.lt[i]), 0, 1)
        u = np.clip((logg - self.lg[j]) / (self.lg[j + 1] - self.lg[j]), 0, 1)
        i5 = np.argmin(np.abs(self.wave - 5000.))
        if min(C[i5, i, j], C[i5, i + 1, j], C[i5, i, j + 1], C[i5, i + 1, j + 1]) <= 0:
            return None
        return ((1 - t) * (1 - u) * C[:, i, j] + t * (1 - u) * C[:, i + 1, j] + (1 - t) * u * C[:, i, j + 1] +
                t * u * C[:, i + 1, j + 1]).astype(float)

    def __call__(self, teff, logg, logz):
        k = int(np.clip(np.searchsorted(self.zz, logz) - 1, 0, len(self.zz) - 2))
        x = float(np.clip((logz - self.zz[k]) / (self.zz[k + 1] - self.zz[k]), 0, 1))
        a, b = self.at_z(self.zz[k], teff, logg), self.at_z(self.zz[k + 1], teff, logg)
        if a is None or b is None:
            return None
        return np.exp((1 - x) * np.log(np.maximum(a, 1e-300)) + x * np.log(np.maximum(b, 1e-300)))


# --------------------------------------------------------------------------------------------------
# prep: per star and segment, rest frame, masks, approximate dereddening, resolution, warp onto the model
# --------------------------------------------------------------------------------------------------
CLIP_LINE = 1.0           # |ln(data/model)| above this outside wind lines: pixel masked
CLIP_WIND_HI = 2.0        # inside wind lines: emission above exp(2) masked
CLIP_FLOOR = 0.02         # saturated wind troughs floored at this fraction of the model continuum
ALPHA_STAR = 0.0          # [alpha/Fe] of young Magellanic Cloud stars (near scaled-solar)
NUV_CCF_MIN = 0.3         # G230LB: per-star velocity from the CCF vs the model; spectrum dropped below this peak
IUE_DRV_MAX = 40.         # km/s; IUE CCF residuals beyond this are not applied (SIMBAD RV kept)


def _alpha_factor(teff, logg, feh, alpha_star, w):
    """exp(-alpha_star r) from the Husser response (alpha.Response); identically 1 for Teff >= 10 kK (the
    response fades to zero there), and r is only defined >= 1680 A, so hotter stars are required."""
    from .alpha import HOT_TAPER_END
    if alpha_star == 0. or teff >= HOT_TAPER_END:
        return np.ones(len(w))
    raise ValueError('ULLYSES star cooler than the alpha-response taper: not expected')


def prep(verbose=True):
    """-> CACHE/stack_{fuse,fuv,nuv}.npz (ln F_lambda on the library grid of each segment, on the model
    continuum at the star's parameters; NaN = masked) and validation/ullyses_prep.csv."""
    df = pd.read_csv(os.path.join(OUT, 'ullyses_stars.csv'))
    chk = pd.read_csv(os.path.join(VAL, 'ullyses_checks.csv')).set_index('name')
    use = df[df.use == 'yes'].reset_index(drop=True)
    hot = star_models()
    bt = BTModels()
    lw = library_wave()
    stacks = {s[0]: dict(lnf=[], names=[], par=[], qual=[], model=[]) for s in SEGS}
    log = []
    for _, r in use.iterrows():
        c = chk.loc[r['name']]
        gname, wm, Fm = model_for_star(hot, r.teff, r.logg, r.feh)
        if Fm is None:
            Fb = bt(r.teff, r.logg, r.feh)
            if Fb is not None:
                gname, wm, Fm = 'btsettl', bt.wave, Fb
        if Fm is None:
            gname, wm, Fm = model_for_star(hot, r.teff, r.logg, r.feh, nearest=True)
        Fm = Fm / np.trapz(Fm, wm)            # every warp model at int F_lambda dlambda = 1 (BT is absolute)
        nhi = 10 ** c.lognhi if np.isfinite(c.get('lognhi', np.nan)) else 10 ** 21.43
        law = host_law(r.host)                    # SMC curve for the SMC, Bridge and the dwarf galaxies; MW for IUE
        ebv = r.av / FM[law]['rv'] if np.isfinite(r.av) else 0.
        afac_note = f'alpha_star={ALPHA_STAR:+.1f} (response is identity for Teff>=10kK)'
        for seg, lo, hi, fwhm, step in SEGS:
            row = dict(name=r['name'], seg=seg, model=gname)
            if seg == 'fuse':
                if not isinstance(r.get('fuse'), str):
                    continue
                h2 = np.nanmin([c.get('h2_mw', np.nan), c.get('h2_host', np.nan)])
                row['h2'] = h2
                if not h2 >= H2_KEEP:
                    row['note'] = 'heavy H2: FUSE dropped'
                    log.append(row)
                    continue
                w, f, e, good = read_product(r.fuse)
                fin = np.full(len(w), NATIVE_FWHM['ALL'])
            else:
                s = read_segment(r, seg)
                if s is None:
                    continue
                w, f, e, good, gr = s
                fin = np.array([NATIVE_FWHM.get(x, 0.1) for x in gr])
                isiue = np.array([str(x).startswith('IUE') for x in gr])
                if isiue.any():                                          # IUE: constant resolving power
                    from . import iue as IUE
                    fin = np.where(isiue, w / np.array([IUE.IUE_R.get(str(x), 1e4) for x in gr]), fin)
            v = r.rv
            if r.get('rv_src') == 'host':          # no stellar RV: host systemic velocity + FUV CCF against the model
                if not (c.get('fuv_cc', 0) > NUV_CCF_MIN and np.isfinite(c.get('fuv_drv', np.nan))):
                    row['note'] = 'no RV and FUV velocity not measurable: dropped'
                    log.append(row)
                    continue
                v = r.rv - c.fuv_drv
                row['dv_extra'] = -c.fuv_drv
            if str(r.get(seg + '_gr')).startswith('IUE') and r.get('rv_src') != 'host':
                if c.get(seg + '_cc', 0) > NUV_CCF_MIN and np.isfinite(c.get(seg + '_drv', np.nan)) and abs(c[seg + '_drv']) < IUE_DRV_MAX:
                    v = r.rv - c[seg + '_drv']
                    row['dv_extra'] = -c[seg + '_drv']
            if seg == 'nuv' and str(r.get('nuv_gr')).startswith('G230L'):
                if not (c.get('nuv_cc', 0) > NUV_CCF_MIN and np.isfinite(c.get('nuv_drv', np.nan))):
                    row['note'] = 'G230LB velocity not measurable: dropped'
                    log.append(row)
                    continue
                v = r.rv - c.nuv_drv              # nuv_drv was the velocity to add after the Bestenlehner shift
                row['dv_extra'] = -c.nuv_drv
            wr = w / (1 + v / C_KMS)
            good = good & (f > 0)
            bad = ism_mask(wr, r.rv)
            T = lyman_transmission(wr, nhi)
            bad |= T < LYMAN_MASK_T
            f = f / np.maximum(T, LYMAN_MASK_T)
            if seg == 'fuse':
                for lines in H2_LYMAN:
                    for lc in lines:
                        vv = (wr / lc - 1) * C_KMS
                        bad |= (vv > -60. - r.rv - 60.) & (vv < 60.)
            f = f * 10 ** (0.4 * ebv * fm90_alam_ebv(wr, law))
            f = f * _alpha_factor(r.teff, r.logg, r.feh, ALPHA_STAR, wr)     # identity: all stars > 10 kK
            g = lw[(lw >= lo) & (lw < hi)]
            fg, okg = degrade(wr, f, good & ~bad, fin, fwhm, g)
            Mg = np.interp(g, wm, Fm)
            okw = okg & ~wind_mask(g) & (Mg > 0)
            W = warp_spline(g, np.log(np.where(okg, fg, 1.) / np.where(Mg > 0, Mg, 1.)), okw)
            fw = fg * np.exp(-W)
            ok = okg & np.isfinite(fw) & (fw > 0)
            # pixel cleaning against the model at the star's parameters: outside wind lines a pixel more
            # than a factor e from the model is noise / a residual ISM core / a detector artefact; inside
            # wind lines only emission above x7.4 is cut, and saturated troughs are floored at 2% of the
            # model continuum (ln of ~0 flux is unstable)
            # the test uses the model broadened to the star's line width: the sharp lines of the unrotated cool
            # grids (BT-Settl, Brown) against rotationally broadened data exceeded the limit in the same pixels in
            # every star, which left systematic holes in the Brown/main FUV nodes (refilled with theory)
            Mc = broaden_to_match(g, Mg, fw, ok & ~wind_mask(g))[0] if seg != 'fuse' and ok.sum() >= 100 else Mg
            R = np.log(np.where(ok, fw, 1.) / np.where(Mc > 0, Mc, 1.))
            wm_ = wind_mask(g)
            cont = np.exp(gaussian_filter1d(np.log(np.maximum(Mg, 1e-300)), 25.))
            fw = np.where(wm_, np.maximum(fw, CLIP_FLOOR * cont), fw)
            ok &= np.where(wm_, R < CLIP_WIND_HI, np.abs(R) < CLIP_LINE)
            row['clipped'] = float(np.mean(okg & ~ok))
            row.update(npix=int(ok.sum()), frac=float(ok.mean()), warp_rms=float(np.nanstd(np.log(fg[okw] / Mg[okw]) - W[okw])) if okw.sum() > 10 else np.nan,
                       ebv=ebv, lognhi=np.log10(nhi), alpha=afac_note)
            log.append(row)
            if ok.sum() < 0.2 * len(g):
                row['note'] = 'fewer than 20% valid pixels: dropped'
                continue
            ln = np.where(ok, np.log(np.where(ok, fw, 1.)), np.nan).astype(np.float32)
            st = stacks[seg]
            st['lnf'].append(ln); st['names'].append(r['name']); st['qual'].append(r.qual)
            st['par'].append((5040. / r.teff, r.logg, r.feh)); st['model'].append(gname)
        if verbose and len(log) % 60 < 3:
            print(f'  prep: {r["name"]}', flush=True)
    os.makedirs(CACHE, exist_ok=True)
    for seg, lo, hi, fwhm, step in SEGS:
        st = stacks[seg]
        g = lw[(lw >= lo) & (lw < hi)]
        np.savez(os.path.join(CACHE, f'stack_{seg}.npz'), grid=g, lnf=np.array(st['lnf']).reshape(-1, len(g)),
                 names=np.array(st['names']), par=np.array(st['par']).reshape(-1, 3), qual=np.array(st['qual']),
                 model=np.array(st['model']))
        if verbose:
            print(f'stack {seg}: {len(st["names"])} stars x {len(g)} px', flush=True)
    pd.DataFrame(log).to_csv(os.path.join(VAL, 'ullyses_prep.csv'), index=False)


def load_stack(seg):
    return dict(np.load(os.path.join(CACHE, f'stack_{seg}.npz'), allow_pickle=True))


# --------------------------------------------------------------------------------------------------
# node interpolation for each target grid
# --------------------------------------------------------------------------------------------------
# stars used for each target grid: (Teff min, Teff max, logg min)
STAR_RULES = {'powr': (15000., np.inf, 2.0), 'leitherer': (15000., np.inf, 2.0),
              'brown': (10000., 15000., 2.0), 'main': (0., 15000., -np.inf)}
HMAX = 2.0                # bandwidth growth cap (main library: 4): ULLYSES wind lines change fast with Teff/logg
Z_EXT = 0.15              # nodes at most this far (dex) outside the eligible stars' [M/H] range, whatever the bandwidth
PAD = (0.5, 0.5, 0.75)    # coverage padding in bandwidths (theta, logg, [M/H]): 0.15 dex in [M/H] lets the
                          # SMC stars ([M/H]=-0.70) reach PoWR's 'SMC' grid at Zsun/7 (-0.85)
SAME_HOST_MIN = 3         # a node needs >= this many stars of its own galaxy ([M/H] within SAME_HOST_DZ of the
SAME_HOST_DZ = 0.2        # node) inside the fitted Gaussian kernel (within SAME_HOST_R sigma in theta, logg at the
SAME_HOST_R = 2.0         # bandwidth actually used): with only two hosts
                          # the [M/H] slope of the local fit is the LMC-SMC difference, so a node supported by the
                          # other galaxy alone is an extrapolation along that slope


def star_subset(par, rule):
    teff = 5040. / par[:, 0]
    return (teff >= rule[0]) & (teff < rule[1]) & (par[:, 1] >= rule[2])


def target_nodes(gname):
    """[(iz, logz, it, ig, logT, logg)] of existing nodes of a target grid."""
    out = []
    if gname == 'main':
        from . import interp as I
        lt, lg, zz = I.bt_nodes()
        summ = np.load(os.path.join(OUT, 'splice_summary.npz'))
        for iz, z in enumerate(zz):
            for it, t in enumerate(lt):
                for ig, g in enumerate(lg):
                    if summ['filled'][iz, it, ig]:
                        out.append((iz, z, it, ig, t, g))
        return out
    lt, lg, z = grid_axes(gname)
    logz = np.log10(z / ZSUN)
    for iz, zv in enumerate(z):
        _, C = load_grid(gname, zv)
        w, _ = load_grid(gname, zv)
        i5 = np.argmin(np.abs(w - 5000.))
        for it, t in enumerate(lt):
            for ig, g in enumerate(lg):
                if C[i5, it, ig] > 0:
                    out.append((iz, logz[iz], it, ig, t, g))
    return out


def run_nodes(gname, verbose=True):
    """Interpolate every segment at every node of target grid `gname` that the rule's stars cover.
    -> CACHE/nodes_{gname}.npz"""
    from . import interp as I
    rule = STAR_RULES[gname]
    stk = {s[0]: load_stack(s[0]) for s in SEGS}
    res = {}
    diag = []
    nohost = []
    for iz, z, it, ig, t, g in target_nodes(gname):
        th = 5040. / 10 ** t
        for seg, *_ in SEGS:
            s = stk[seg]
            if len(s['par']) == 0:
                continue
            m = star_subset(s['par'], rule)
            if m.sum() < 4:
                continue
            p = s['par'][m]
            if not (p[:, 2].min() - Z_EXT - 1e-6 <= z <= p[:, 2].max() + Z_EXT + 1e-6):
                continue
            if not np.any((np.abs(p[:, 0] - th) < 3 * I.H0['t'] * I.HMAX_FACTOR) & (np.abs(p[:, 1] - g) < 3 * I.H0['g'] * I.HMAX_FACTOR)):
                continue
            sp, d = I.node_fit(p, s['lnf'][m], (th, g, z), qual=s['qual'][m], pad=PAD, hmax=HMAX)
            if sp is None:
                continue
            r2 = ((p[:, 0] - th) / (I.H0['t'] * d['fac'])) ** 2 + ((p[:, 1] - g) / (I.H0['g'] * d['fac'])) ** 2
            nsame = int(np.sum((r2 <= SAME_HOST_R ** 2) & (np.abs(p[:, 2] - z) <= SAME_HOST_DZ + 1e-6)))
            if nsame < SAME_HOST_MIN:
                nohost.append((gname, seg, iz, it, ig))
                continue
            res.setdefault((iz, it, ig), {})[seg] = sp.astype(np.float32)
            diag.append(dict(iz=iz, logz=z, it=it, ig=ig, logt=t, logg=g, seg=seg, neff=d['neff'], fac=d['fac'],
                             nstar=d['nstar'], nrej=d['nrej'], nsame=nsame, fvalid=float(np.mean(np.isfinite(sp)))))
    keys = sorted(res)
    out = dict(keys=np.array(keys).reshape(-1, 3))
    for seg, *_ in SEGS:
        n = len(stk[seg]['grid'])
        out['spec_' + seg] = np.array([res[k].get(seg, np.full(n, np.nan, np.float32)) for k in keys]).reshape(-1, n)
        out['grid_' + seg] = stk[seg]['grid']
    np.savez(os.path.join(CACHE, f'nodes_{gname}.npz'), **out)
    dg = pd.DataFrame(diag)
    dg.to_csv(os.path.join(VAL, f'ullyses_nodes_{gname}.csv'), index=False)
    if verbose:
        print(f'{gname}: {len(nohost)} node-segments dropped for < {SAME_HOST_MIN} same-galaxy stars in the kernel', flush=True)
        if len(dg):
            print(f'{gname}: {len(keys)} nodes with a ULLYSES piece; per segment and [M/H]:\n' +
                  dg.groupby(['seg', 'logz']).size().unstack(fill_value=0).to_string(), flush=True)
        else:
            print(f'{gname}: no node covered by the {int(m.sum()) if len(SEGS) else 0} eligible stars '
                  f'(rule Teff {rule[0]:.0f}-{rule[1]:.0f} K, logg >= {rule[2]})', flush=True)
    return dg


def load_nodes(gname):
    d = dict(np.load(os.path.join(CACHE, f'nodes_{gname}.npz')))
    idx = {tuple(k): i for i, k in enumerate(d['keys'])}
    return d, idx


# --------------------------------------------------------------------------------------------------
# splice a node: lines only, on the grid's own continuum
# --------------------------------------------------------------------------------------------------
MIN_RUN = 25              # px; shorter runs of valid empirical pixels are not used
WIND_GAP_MAX = 8.0        # A; ISM-masked gaps inside wind-line windows up to this width are bridged by interpolating
                          # the node's own profile (ln F, linear between 3-px edge medians) instead of the theory
                          # fill (the theory has the wrong or no wind there: a theory core inside an empirical
                          # P Cygni profile). At Cloud velocities the Milky Way and host ISM windows of the
                          # high-ion doublets overlap or nearly touch, so narrowing the masks recovers ~nothing.
EDGE_TAPER = 6            # px; linear blend at the edges of each empirical run


def lines_onto(wave, F, gseg, lnE, knot=WARP_KNOT):
    """F: model F_lambda on `wave`; lnE: empirical ln F_lambda on gseg (subset of wave, NaN = no data).
    Returns (new F, mask of replaced pixels, warp rms). The empirical spectrum is warped onto F's continuum
    (spline of ln(E/F), wind lines excluded) and replaces F on runs of >= MIN_RUN valid pixels."""
    # hot-grid files store wavelengths to 5 significant digits (identical to the library grid below 10^4 A)
    pos = np.clip(np.searchsorted(wave, gseg * (1 - 1e-4)), 0, len(wave) - 1)
    assert np.allclose(wave[pos], gseg, rtol=1e-4, atol=0), 'segment grid not on the library grid'
    E = np.exp(lnE.astype(float))
    M = F[pos]
    ok = np.isfinite(E) & (M > 0)
    if ok.sum() < MIN_RUN:
        return F, np.zeros(len(wave), bool), np.nan
    wmk = wind_mask(gseg)
    okw = ok & ~wmk
    W = warp_spline(gseg, np.log(np.where(ok, E, 1.) / np.where(M > 0, M, 1.)), okw, knot=knot)
    Ew = E * np.exp(-W)
    ok &= np.isfinite(Ew)
    rms = float(np.nanstd(np.log(Ew[okw & ok] / M[okw & ok]))) if (okw & ok).sum() > 10 else np.nan
    # masked pixels are filled with the theory broadened to the node's empirical line width (broaden_to_match).
    # PoWR is already rotationally broadened (fitted extra FWHM ~0), but the main library (BT-Settl) and Brown
    # are not: their sharp lines inside ratio-filled ISM gaps gave ~2x peaks (Si IV / C IV, late-B main nodes)
    Mb, fwhm = broaden_to_match(gseg, M, Ew, ok & ~wmk)
    Ew, ok, bridged = _bridge_wind_gaps(gseg, Ew, ok, wmk, Mb)
    lines_onto.last_bridged = bridged
    e = np.diff(np.r_[0, ok.astype(np.int8), 0])
    st, en = np.where(e == 1)[0], np.where(e == -1)[0]
    wgt = np.zeros(len(gseg))
    for a, b in zip(st, en):
        if b - a < MIN_RUN:
            continue
        x = np.arange(b - a)
        wgt[a:b] = np.clip(np.minimum(x + 1, b - a - x) / EDGE_TAPER, 0, 1)
    # pixels without empirical data inside the segment (ISM / Ly-alpha masks, uncovered pixels) are filled
    # with the theory spectrum broadened to the empirical line width at this node (the theory grids carry
    # no rotational broadening and, in the NUV, are sharper than the 3 A data): Gaussian FWHM chosen to
    # minimise the high-pass rms against the empirical pixels
    first, last = (np.where(ok)[0][[0, -1]] if ok.any() else (0, -1))
    inside = (np.arange(len(gseg)) >= first) & (np.arange(len(gseg)) <= last)
    base = np.where(inside, Mb, M)
    Fn = F.copy()
    Fn[pos] = np.where(wgt > 0, (1 - wgt) * base + wgt * np.where(np.isfinite(Ew), Ew, base), base)
    rep = np.zeros(len(wave), bool)
    rep[pos] = wgt > 0
    lines_onto.last_fwhm = fwhm
    return Fn, rep, rms


GAP_ISLAND = 5            # px
GAP_RATIO_PX = 20         # px per side for the data/theory ratio across a photospheric (non-wind) gap
WIND_TROUGH = 0.85        # the star shows a wind in a line if its data over -1500..-400 km/s of the (blue) component
                          # lie below this fraction of the local continuum: then the masked core is wind-dominated
                          # (absorption-to-emission transition) and is bridged straight in ln F; otherwise the line
                          # is photospheric and the gap keeps the theory core, scaled by the interpolated
                          # data/theory ratio (photospheric Si IV / C IV of B stars)
WIND_FAMILIES = [1031.926, 1238.821, 1371.3, 1393.760, 1548.204, 1640.42, 1718.55, 977.02, 1175.7]   # blue components
WIND_FAMILY_SPAN = 12.0   # A; a gap belongs to the family whose blue component lies at most this far blueward of it
WIND_FAMILY_BLUE = 10.0   # A; ... or at most this far redward (gaps inside the blue absorption trough, ~ -2000 km/s)


def _bridge_wind_gaps(g, Ew, ok, wmk, Mb):
    """ISM-masked gaps (runs of ~ok, absorbing valid islands < GAP_ISLAND px) overlapping wind-line windows, at most WIND_GAP_MAX wide, with
    empirical pixels on both sides: filled using the medians of the 3 pixels on each side, either as
    Mb x exp(linear ln(data/theory) ramp) where the data show no wind trough in that line (photospheric line), or
    as a straight ln F bridge where they do (WIND_TROUGH). Returns (Ew, ok, number of bridged pixels); `last_kinds` records
    ('ratio' | 'bridge', centre) per gap."""
    step = np.median(np.diff(g))
    Ew, ok0 = Ew.copy(), ok.copy()
    ok = ok0.copy()
    lnr = np.log(np.where(ok0, Ew, 1.) / np.maximum(Mb, 1e-300))
    # valid islands shorter than GAP_ISLAND px between masked pixels are treated as part of the gap
    gap = ~ok0
    e = np.diff(np.r_[0, ok0.astype(np.int8), 0])
    for a, b in zip(np.where(e == 1)[0], np.where(e == -1)[0]):
        if b - a < GAP_ISLAND and a > 0 and b < len(g):
            gap[a:b] = True
    ok0 = ~gap
    e = np.diff(np.r_[0, gap.astype(np.int8), 0])
    st, en = np.where(e == 1)[0], np.where(e == -1)[0]
    nb, kinds = 0, []
    for a, b in zip(st, en):
        if a < 3 or b > len(g) - 3 or (b - a) * step > WIND_GAP_MAX or not wmk[a:b].any():
            continue
        if not (ok0[a - 3:a].all() and ok0[b:b + 3].all()):
            continue
        x0, x1 = g[a - 2], g[b + 1]
        # data/theory ratio on each side: median over up to GAP_RATIO_PX valid pixels (3 px picked up single
        # theory lines that the broadened data do not match -> 2-2.5x bumps across the gap, late-B main nodes)
        lv = np.flatnonzero(ok0[max(a - 4 * GAP_RATIO_PX, 0):a]) + max(a - 4 * GAP_RATIO_PX, 0)
        rv = np.flatnonzero(ok0[b:b + 4 * GAP_RATIO_PX]) + b
        r0, r1 = np.median(lnr[lv[-GAP_RATIO_PX:]]), np.median(lnr[rv[:GAP_RATIO_PX]])
        x0, x1 = np.median(g[lv[-GAP_RATIO_PX:]]), np.median(g[rv[:GAP_RATIO_PX]])
        gc = 0.5 * (g[a] + g[b - 1])
        fam = [lb for lb in WIND_FAMILIES if -WIND_FAMILY_BLUE <= gc - lb <= WIND_FAMILY_SPAN]
        windy = False
        if fam:
            lb = max(fam)
            v = (g / lb - 1) * C_KMS
            tr = ok0 & (v > -1500.) & (v < -400.)
            cw = ok0 & ~wmk & (np.abs(g - lb) < 30.)
            if tr.sum() >= 10 and cw.sum() >= 10:
                windy = np.median(Ew[tr]) < WIND_TROUGH * np.median(Ew[cw])
        if not windy:
            Ew[a:b] = Mb[a:b] * np.exp(r0 + (r1 - r0) * (g[a:b] - x0) / (x1 - x0))
            kinds.append(('ratio', float(g[(a + b) // 2])))
        else:
            y0, y1 = np.median(np.log(Ew[a - 3:a])), np.median(np.log(Ew[b:b + 3]))
            Ew[a:b] = np.exp(y0 + (y1 - y0) * (g[a:b] - x0) / (x1 - x0))
            kinds.append(('bridge', float(g[(a + b) // 2])))
        ok[a:b] = True
        nb += b - a
    _bridge_wind_gaps.last_kinds = kinds
    return Ew, ok, nb


BROADEN_FWHM = np.arange(0., 6.01, 0.25)     # trial Gaussian FWHM (A) for the theory fill
BROADEN_EXTRA = 2.0       # A; cap on the fill broadening: segment FWHM + this (FUV 2.5 A ~ v sin i 300 km/s). Where
                          # the theory's line pattern does not match the data, the unconstrained best fit runs to the
                          # largest trial width and smears the fill flat


def broaden_to_match(g, M, E, ok):
    """Theory M broadened by the Gaussian (FWHM from BROADEN_FWHM) whose high-pass line structure best
    matches E on pixels ok. Returns (broadened M, FWHM in A)."""
    step = np.median(np.diff(g))
    lnM = np.log(np.maximum(M, 1e-300))
    if ok.sum() < 100:
        return M, 0.
    seg_fwhm = [sf for sn, lo, hi, sf, st in SEGS if lo <= np.median(g) < hi][0]
    if seg_fwhm is None:                               # FUV: constant R of semiemp.res
        from . import resolution as RES
        seg_fwhm = np.median(g) / RES.FUV_R
    trial = BROADEN_FWHM[BROADEN_FWHM <= seg_fwhm + BROADEN_EXTRA + 1e-9]
    hp = lambda y: y - gaussian_filter1d(y, 10. / step)
    lnE = np.interp(g, g[ok], np.log(E[ok]))
    tE = hp(lnE)[ok]
    best = (np.inf, 0., M)
    for fw in trial:
        Mb = gaussian_filter1d(M, fw / 2.3548 / step) if fw > 0 else M
        r = np.std(tE - hp(np.log(np.maximum(Mb, 1e-300)))[ok])
        if r < best[0]:
            best = (r, fw, Mb)
    return best[2], best[1]


# --------------------------------------------------------------------------------------------------
# write the ULLYSES versions of the hot grids, and update the main library
# --------------------------------------------------------------------------------------------------
HOT_OUT_SUB = 'ULLYSES'   # Hot_spectra/<lib>/ULLYSES/: read by FSPS when compiled with HOT_ULLYSES=1


def inject_hot(gname, write=True, verbose=True):
    """Theory grid + ULLYSES line spectra at the covered nodes -> Hot_spectra/<lib>/ULLYSES/<same names>
    (uncompressed; all metallicities written, unchanged ones copied). Returns a diagnostics DataFrame."""
    import shutil
    d, idx = load_nodes(gname)
    lt, lg, zs = grid_axes(gname)
    sub, pat, *_ = GRIDS[gname]
    odir = os.path.join(HOT, sub, HOT_OUT_SUB)
    os.makedirs(odir, exist_ok=True)
    rows = []
    rinfo = []
    for iz, zv in enumerate(zs):
        wave, cube, ri = load_grid_rot(gname, zv)          # rotationally broadened theory (ROT_GRIDS) as the base
        if len(ri):
            rinfo.append(ri.assign(logz=np.log10(zv / ZSUN)))
        new = cube.astype(np.float64).copy()
        nmod = 0
        for (kz, it, ig), j in idx.items():
            if kz != iz:
                continue
            fnu = new[:, it, ig]
            F = fnu * C_ANG / wave ** 2
            rep_all = np.zeros(len(wave), bool)
            info = dict(grid=gname, logz=np.log10(zv / ZSUN), logt=lt[it], logg=lg[ig])
            for seg, *_ in SEGS:
                lnE = d['spec_' + seg][j]
                if not np.isfinite(lnE).any():
                    continue
                F, rep, rms = lines_onto(wave, F, d['grid_' + seg], lnE)
                info[seg + '_fill_fwhm'] = lines_onto.last_fwhm
                rep_all |= rep
                info[seg + '_frac'] = float(rep[(wave >= d['grid_' + seg][0]) & (wave <= d['grid_' + seg][-1])].mean())
                info[seg + '_rms'] = rms
            fnu_new = F * wave ** 2 / C_ANG
            I = np.trapz(fnu_new * C_ANG / wave ** 2, wave)
            info['integral_before_renorm'] = I
            new[:, it, ig] = fnu_new / I
            nmod += 1
            rows.append(info)
        fn = os.path.join(odir, pat.format(z=f'{zv:.4f}'))
        if write:
            src = os.path.join(HOT, sub, pat.format(z=f'{zv:.4f}'))
            if nmod == 0 and gname not in ROT_GRIDS:
                if os.path.exists(src):
                    shutil.copyfile(src, fn)
                else:
                    with gzip.open(src + '.gz', 'rb') as fi, open(fn, 'wb') as fo:
                        shutil.copyfileobj(fi, fo)
            else:
                flat = new.astype(np.float32).reshape(new.shape[0], new.shape[1] * new.shape[2], order='F')
                buf = '\n'.join(f'{w_:.8e} ' + ' '.join(f'{x:.4e}' for x in row) for w_, row in zip(wave, flat)) + '\n'
                with open(fn, 'wb') as fh:
                    fh.write(buf.encode())
        if verbose:
            print(f'[{gname}] Z={zv:.4f}: {nmod} nodes with ULLYSES lines'
                  f'{" (all nodes rotationally broadened)" if gname in ROT_GRIDS else ""} -> {fn}', flush=True)
    for f in GRIDS[gname][2:]:
        shutil.copyfile(os.path.join(HOT, sub, f), os.path.join(odir, f))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(VAL, f'ullyses_inject_{gname}.csv'), index=False)
    if rinfo:
        pd.concat(rinfo, ignore_index=True).to_csv(os.path.join(VAL, f'ullyses_rotation_{gname}.csv'), index=False)
    return df


def _semiemp_files():
    return sorted(glob.glob(os.path.join(OUT, 'semiemp_z*.spectra.bin')))


def _sha1(fn):
    import hashlib
    h = hashlib.sha1()
    with open(fn, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()


def pristine_dir():
    """Copy of the semi-empirical library without the ULLYSES main-grid pieces. A library file is taken as
    the new pristine base unless it is exactly the file update_main last wrote (hash recorded in
    written.json), so a rebuilt library (stage build + gzip) is picked up automatically and the ULLYSES
    pieces are never applied twice."""
    import shutil
    pd_ = os.path.join(CACHE, 'semiemp_pre_ullyses')
    os.makedirs(pd_, exist_ok=True)
    rec = os.path.join(pd_, 'written.json')
    written = json.load(open(rec)) if os.path.exists(rec) else {}
    for f in _semiemp_files():
        b = os.path.basename(f)
        if written.get(b) != _sha1(f) or not os.path.exists(os.path.join(pd_, b)):
            shutil.copy2(f, pd_)
            written.pop(b, None)
    smry = os.path.join(OUT, 'splice_summary.npz')
    if not os.path.exists(os.path.join(pd_, 'splice_summary.npz')) or \
            os.path.getmtime(smry) > os.path.getmtime(os.path.join(pd_, 'splice_summary.npz')):
        shutil.copy2(smry, pd_)
    json.dump(written, open(rec, 'w'), indent=1)
    return pd_


def _record_written(fn):
    rec = os.path.join(CACHE, 'semiemp_pre_ullyses', 'written.json')
    written = json.load(open(rec)) if os.path.exists(rec) else {}
    written[os.path.basename(fn)] = _sha1(fn)
    json.dump(written, open(rec, 'w'), indent=1)


def apply_main_node(wout, spec, it_ig_z, nodes, ngsl_present, teff):
    """spec: F_lambda of one main-library node on wout (before the sigma T^4 normalisation in splice.build,
    or after it: renormalised here either way). ULLYSES FUSE/FUV pieces always (below 1680 A the library is
    BT-Settl), NUV only where the node has no NGSL piece. Returns (spec, replaced mask)."""
    d, idx = nodes
    j = idx.get(it_ig_z)
    if j is None:
        return spec, np.zeros(len(wout), bool)
    rep_all = np.zeros(len(wout), bool)
    for seg, lo, hi, *_ in SEGS:
        if seg == 'nuv' and ngsl_present:
            continue
        lnE = d['spec_' + seg][j]
        if not np.isfinite(lnE).any():
            continue
        spec, rep, _ = lines_onto(wout, spec, d['grid_' + seg], lnE)
        rep_all |= rep
    spec = spec * 5.670374e-5 * teff ** 4 / np.trapz(spec, wout)
    return spec, rep_all


def update_main(write=True, verbose=True):
    """Apply the ULLYSES main-grid pieces to the semi-empirical library, starting from the pristine copy
    (so re-running never applies them twice). -> SEMIEMP/semiemp_z*.spectra.bin, ullyses_main.csv"""
    from . import interp as I
    from .splice import round_mantissa, ZSUN as ZS
    pre = pristine_dir()
    nodes = load_nodes('main')
    summ = np.load(os.path.join(pre, 'splice_summary.npz'))
    wout = np.loadtxt(os.path.join(OUT, 'semiemp.lambda'))
    conv = wout ** 2 / C_ANG / (4 * np.pi)
    lt, lg, zz = I.bt_nodes()
    rows = []
    for iz, z in enumerate(zz):
        keys = [k for k in nodes[1] if k[0] == iz]
        fn = f'semiemp_z{10 ** z * ZS:.4f}.spectra.bin'
        if not keys:
            continue
        with open(os.path.join(pre, fn), 'rb') as fh:
            cube = np.frombuffer(fh.read(), dtype=np.float32).reshape((len(wout), len(lt), len(lg)), order='F').copy()
        for k in keys:
            _, it, ig = k
            F = cube[:, it, ig].astype(float) / conv
            ngsl = bool(summ['src_frac'][iz, it, ig, 1] > 0)
            Fn, rep = apply_main_node(wout, F, k, nodes, ngsl, 10 ** lt[it])
            cube[:, it, ig] = (Fn * conv).astype(np.float32)
            rows.append(dict(logz=z, logt=lt[it], logg=lg[ig], ngsl=ngsl, n_replaced=int(rep.sum()),
                             wmin=float(wout[rep].min()) if rep.any() else np.nan, wmax=float(wout[rep].max()) if rep.any() else np.nan))
        assert np.all(np.isfinite(cube)) and np.all(cube >= 0)
        if write:
            with open(os.path.join(OUT, fn), 'wb') as fh:
                fh.write(round_mantissa(cube.T).tobytes())          # same layout as splice.build
            _record_written(os.path.join(OUT, fn))
        if verbose:
            print(f'main [M/H]={z:+.1f}: {len(keys)} nodes updated', flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(VAL, 'ullyses_main.csv'), index=False)
    return df


# --------------------------------------------------------------------------------------------------
# validation
# --------------------------------------------------------------------------------------------------
ZOOMS = [('N V 1240', 1220., 1260.), ('Si IV 1400', 1360., 1420.), ('C IV 1550', 1515., 1575.),
         ('He II 1640', 1620., 1660.), ('N IV 1718', 1700., 1730.), ('Mg II 2800', 2770., 2830.)]
# wind-line indices on the warped spectra: (name, line window, continuum windows, kind)
INDICES = [('C IV abs', (1530., 1548.), ((1500., 1520.), (1570., 1590.)), 'abs'),
           ('Si IV abs', (1375., 1392.), ((1350., 1365.), (1415., 1425.)), 'abs'),
           ('He II em', (1636., 1645.), ((1620., 1630.), (1652., 1662.)), 'em')]


def line_index(g, lnf, line, conts, kind):
    f = np.exp(lnf.astype(float))
    m = (g >= line[0]) & (g <= line[1]) & np.isfinite(f)
    c = np.zeros(len(g), bool)
    for a, b in conts:
        c |= (g >= a) & (g <= b) & np.isfinite(f)
    if m.sum() < 0.6 * np.sum((g >= line[0]) & (g <= line[1])) or c.sum() < 10:
        return np.nan
    r = np.mean(f[m]) / np.mean(f[c])
    return 1 - r if kind == 'abs' else r - 1


def theory_at_data_res(w, F):
    """Identity since 2026-12: the theory grids are written at the resolution of semiemp.res, which is the
    resolution the ULLYSES spectra are degraded to (R = 6500 below 1680 A, 3 A above). Kept so that the
    comparisons state explicitly that theory and data are at the same resolution."""
    return np.asarray(F, float)


def _theory_at_nodes(gname):
    d, idx = load_nodes(gname)
    lt, lg, zs = grid_axes(gname)
    th = {}
    for (iz, it, ig), j in idx.items():
        w, C, _ = load_grid_rot(gname, zs[iz])
        th[(iz, it, ig)] = C[:, it, ig].astype(float) * C_ANG / w ** 2
    return d, idx, th, w


def leave_one_out(gname='powr', segs=('fuv', 'nuv')):
    """Predict each eligible star from the others (same rule, bandwidths, padding) at its own parameters and
    compare with the theory grid at the star's parameters, broadened to the data resolution (theory_at_data_res;
    no rotation). Both residuals are taken after removing a smooth warp (lines only). Returns DataFrame."""
    from . import interp as I
    rule = STAR_RULES[gname]
    hm = HotModels(gname)
    hr = HotModels(gname, rotated=True)
    rows = []
    for seg in segs:
        s = load_stack(seg)
        g = s['grid']
        m = star_subset(s['par'], rule)
        P, L, Q, N = s['par'][m], s['lnf'][m], s['qual'][m], s['names'][m]
        wm = wind_mask(g)
        for i in range(len(P)):
            keep = np.arange(len(P)) != i
            sp, dg = I.node_fit(P[keep], L[keep], tuple(P[i]), qual=Q[keep], pad=PAD, hmax=HMAX)
            teff, logg, z = 5040. / P[i, 0], P[i, 1], P[i, 2]
            F, Fr = hm(teff, logg, z), hr(teff, logg, z)
            row = dict(seg=seg, name=N[i], teff=teff, logg=logg, feh=z, covered=sp is not None)
            y = L[i].astype(float)
            Fd = None if F is None else theory_at_data_res(hm.wave, F)      # matched resolution
            Frd = None if Fr is None else theory_at_data_res(hr.wave, Fr)   # ... and rotationally broadened
            for tag, pred in (('loo', sp), ('theory', None if Fd is None else np.log(np.interp(g, hm.wave, Fd))),
                              ('theoryrot', None if Frd is None else np.log(np.interp(g, hr.wave, Frd)))):
                if pred is None:
                    continue
                r = y - pred
                ok = np.isfinite(r)
                if ok.sum() < 200:
                    continue
                sm = warp_spline(g, r, ok & ~wm)
                rr = r - sm
                for part, pm in (('lines', ok & ~wm & np.isfinite(rr)), ('wind', ok & wm & np.isfinite(rr))):
                    if pm.sum() > 30:
                        row[f'{tag}_{part}'] = float(np.sqrt(np.mean(rr[pm] ** 2)))
            rows.append(row)
    return pd.DataFrame(rows)


def validate(verbose=True):
    """Validation products in SEMIEMP/validation/:
       ullyses_coverage.pdf      nodes with ULLYSES pieces (per grid and [M/H]) and the stars
       ullyses_overlay_<grid>.pdf ULLYSES node spectra over the pure theory spectra (FUV, NUV, line zooms)
       ullyses_stars.pdf         examples of prepared stars (data, mask, warp model)
       ullyses_indices.pdf       wind-line indices vs Teff: stars, ULLYSES nodes, theory nodes
       ullyses_loo.csv           leave-one-out vs theory residuals
       ullyses_report.txt        summary"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    L = []
    stars = pd.read_csv(os.path.join(OUT, 'ullyses_stars.csv'))
    use = stars[stars.use == 'yes']
    L.append(f'ULLYSES: {len(stars)} targets; {len(use)} used (LMC {np.sum(use.host == "LMC")}, SMC {np.sum(use.host == "SMC")}); '
             f'excluded: ' + '; '.join(f'{k} {v}' for k, v in stars.loc[stars.use != "yes", "why"].str.replace(r" \(.*", "", regex=True).value_counts().items()))
    pr = pd.read_csv(os.path.join(VAL, 'ullyses_prep.csv'))
    for seg, *_ in SEGS:
        st = load_stack(seg)
        L.append(f'stack {seg}: {len(st["names"])} stars; median valid fraction {pr.loc[pr.seg == seg, "frac"].median():.2f}; '
                 f'median warp residual {pr.loc[pr.seg == seg, "warp_rms"].median():.3f} (ln)')
    # coverage
    with PdfPages(os.path.join(VAL, 'ullyses_coverage.pdf')) as pdf:
        for gname in ('powr', 'main'):
            d, idx = load_nodes(gname)
            if not len(idx):
                continue
            if gname == 'main':
                from . import interp as I
                lt, lg, zz = I.bt_nodes()
            else:
                lt, lg, zv = grid_axes(gname)
                zz = np.log10(zv / ZSUN)
            izs = sorted({k[0] for k in idx})
            fig, axs = plt.subplots(1, len(izs), figsize=(5.5 * len(izs), 4.5), squeeze=False)
            s = load_stack('fuv')
            for ax, iz in zip(axs[0], izs):
                allk = [(it, ig) for (iz_, z, it, ig, t, gg) in target_nodes(gname) if iz_ == iz]
                ax.plot([lt[it] for it, ig in allk], [lg[ig] for it, ig in allk], 's', ms=4, color='0.85', label='grid nodes')
                for seg, col, mk in (('fuv', 'C0', 's'), ('nuv', 'C1', 'x'), ('fuse', 'C2', '+')):
                    kk = [k for k, j in idx.items() if k[0] == iz and np.isfinite(d['spec_' + seg][j]).any()]
                    ax.plot([lt[k[1]] for k in kk], [lg[k[2]] for k in kk], mk, ms=4 if mk == 's' else 6, color=col, mfc='none', label=f'{seg} ({len(kk)})')
                sel = star_subset(s['par'], STAR_RULES[gname]) & (np.abs(s['par'][:, 2] - zz[iz]) < 0.3)
                ax.plot(np.log10(5040. / s['par'][sel, 0]), s['par'][sel, 1], 'k*', ms=6, label=f'stars ({sel.sum()})')
                ax.set_title(f'{gname} [M/H]={zz[iz]:+.2f}'); ax.invert_xaxis(); ax.invert_yaxis()
                ax.set_xlabel('log Teff'); ax.set_ylabel('log g'); ax.legend(fontsize=7)
                if gname == 'main':
                    ax.set_xlim(4.4, 3.9)
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    # overlays
    for gname in ('powr', 'main'):
        d, idx = load_nodes(gname)
        if not len(idx):
            continue
        if gname == 'main':
            from . import interp as I
            lt, lg, zz = I.bt_nodes()
            pre = pristine_dir()
            wout = np.loadtxt(os.path.join(OUT, 'semiemp.lambda'))
            conv = wout ** 2 / C_ANG / (4 * np.pi)
            cubes = {}
            for iz in {k[0] for k in idx}:
                fn = f'semiemp_z{10 ** zz[iz] * ZSUN:.4f}.spectra.bin'
                for tag, base in (('old', pre), ('new', OUT)):
                    with open(os.path.join(base, fn), 'rb') as fh:
                        cubes[(tag, iz)] = np.frombuffer(fh.read(), np.float32).reshape((len(wout), len(lt), len(lg)), order='F')
            keys = sorted(idx)
        else:
            lt, lg, zv = grid_axes(gname)
            zz = np.log10(zv / ZSUN)
            keys = sorted(idx)
            if gname == 'powr':     # representative subset: 4 gravities, every 3rd temperature
                keys = [k for k in keys if np.round(lg[k[2]], 1) in (2.4, 3.0, 3.6, 4.0) and k[1] % 3 == 0]
        sub = GRIDS[gname][0] if gname != 'main' else None
        with PdfPages(os.path.join(VAL, f'ullyses_overlay_{gname}.pdf')) as pdf:
            # first page: description
            fig = plt.figure(figsize=(11, 8.5)); fig.text(0.05, 0.9, f'ULLYSES vs pure theory: {gname}', fontsize=16)
            fig.text(0.05, 0.85, f'{len(idx)} nodes carry ULLYSES pieces; {len(keys)} shown. Orange: theory node spectrum; blue: '
                     'the same node after the ULLYSES lines are spliced on (what FSPS reads with HOT_ULLYSES=1). For PoWR and Leitherer the '
                     'theory is the rotationally broadened grid that the lines are spliced onto. Theory and data are both at the '
                     'resolution of semiemp.res (R = 6500 below 1680 A, FWHM 3 A to 3060 A).', fontsize=10, wrap=True)
            fig.text(0.05, 0.81, 'Flux per unit wavelength, arbitrary units (both normalised identically); ISM-masked / '
                     'uncovered pixels keep the theory spectrum. Zooms: wind and photospheric diagnostics.', fontsize=10)
            pdf.savefig(fig); plt.close(fig)
            for k in keys:
                iz, it, ig = k
                if gname == 'main':
                    w = wout
                    Fo = cubes[('old', iz)][:, it, ig] / conv
                    Fn = cubes[('new', iz)][:, it, ig] / conv
                else:
                    w, Co, _ = load_grid_rot(gname, zv[iz])
                    Fo = Co[:, it, ig].astype(float) * C_ANG / w ** 2
                    Fn = None
                    j = idx[k]
                    Fn = Fo.copy()
                    for seg, *_ in SEGS:
                        lnE = d['spec_' + seg][j]
                        if np.isfinite(lnE).any():
                            Fn, _, _ = lines_onto(w, Fn, d['grid_' + seg], lnE)
                    Fn = Fn / np.trapz(Fn, w) * np.trapz(Fo, w)
                Fo = theory_at_data_res(w, Fo)        # display only: theory at the data resolution
                fig = plt.figure(figsize=(11, 8.5))
                gs = fig.add_gridspec(3, 6, hspace=0.45, wspace=0.35)
                for r_, (lo, hi) in enumerate(((912., 1700.), (1700., 3100.))):
                    ax = fig.add_subplot(gs[r_, :])
                    m = (w >= lo) & (w <= hi)
                    ax.plot(w[m], Fo[m], color='C1', lw=0.6, label='theory (rotated; semiemp.res resolution)' if gname != 'main' else 'library before ULLYSES')
                    ax.plot(w[m], Fn[m], color='C0', lw=0.6, label='ULLYSES lines on theory continuum')
                    ax.set_xlim(lo, hi); ax.set_yscale('log')
                    q = Fo[m][Fo[m] > 0]
                    if len(q):
                        ax.set_ylim(np.percentile(q, 1) * 0.3, q.max() * 2)
                    if r_ == 0:
                        ax.legend(fontsize=8, loc='upper right')
                        ax.set_title(f'{gname}: log Teff {lt[it]:.3f} ({10 ** lt[it] / 1e3:.1f} kK), log g {lg[ig]:.2f}, [M/H] {zz[iz]:+.2f}')
                for c_, (nm, lo, hi) in enumerate(ZOOMS):
                    ax = fig.add_subplot(gs[2, c_])
                    m = (w >= lo) & (w <= hi)
                    ax.plot(w[m], Fo[m], color='C1', lw=0.8); ax.plot(w[m], Fn[m], color='C0', lw=0.8)
                    ax.set_title(nm, fontsize=8); ax.tick_params(labelsize=6)
                pdf.savefig(fig); plt.close(fig)
        if verbose:
            print(f'overlay {gname}: {len(keys)} nodes', flush=True)
    # example stars
    with PdfPages(os.path.join(VAL, 'ullyses_stars.pdf')) as pdf:
        s = load_stack('fuv')
        order = np.argsort(s['par'][:, 0])
        hm = star_models()
        for i in order[::max(1, len(order) // 12)]:
            n = s['names'][i]
            r = use.set_index('name').loc[n]
            gname, wm, Fm = model_for_star(hm, r.teff, r.logg, r.feh, nearest=True)
            fig, ax = plt.subplots(2, 1, figsize=(11, 7))
            g = s['grid']
            Fm = np.interp(g, wm, Fm / np.trapz(Fm, wm)) if Fm is not None else None
            ax[0].plot(g, np.exp(s['lnf'][i]), lw=0.5, label=f'{n}: warped onto {gname}')
            if Fm is not None:
                ax[0].plot(g, Fm, lw=0.5, color='C1', label='model at star parameters')
            ax[0].set_yscale('log'); ax[0].legend(fontsize=8)
            ax[0].set_title(f'{n} ({r.host}, {r.sptype}): Teff {r.teff:.0f} K, log g {r.logg:.2f}; ISM/Lya-masked pixels blank')
            m = (g > 1360) & (g < 1600)
            ax[1].plot(g[m], np.exp(s['lnf'][i][m]), lw=0.6)
            if Fm is not None:
                ax[1].plot(g[m], Fm[m], lw=0.6, color='C1')
            pdf.savefig(fig); plt.close(fig)
    # wind-line indices
    with PdfPages(os.path.join(VAL, 'ullyses_indices.pdf')) as pdf:
        s = load_stack('fuv')
        g = s['grid']
        fig, axs = plt.subplots(len(INDICES), 1, figsize=(6.5, 10), squeeze=False)
        for c_, gname in enumerate(('powr',)):
            d, idx, th, w = _theory_at_nodes(gname)
            lt, lg, zv = grid_axes(gname)
            pos = np.clip(np.searchsorted(w, g * (1 - 1e-4)), 0, len(w) - 1)
            for r_, (nm, line, conts, kind) in enumerate(INDICES):
                ax = axs[r_, c_]
                si = [line_index(g, s['lnf'][i], line, conts, kind) for i in range(len(s['names']))]
                ax.plot(5040. / s['par'][:, 0] / 1e3, si, 'k.', ms=3, label='ULLYSES stars')
                xs, yn, yt = [], [], []
                for k, j in idx.items():
                    xs.append(10 ** lt[k[1]] / 1e3)
                    yn.append(line_index(g, d['spec_fuv'][j], line, conts, kind))
                    yt.append(line_index(g, np.log(np.maximum(th[k][pos], 1e-300)), line, conts, kind))
                ax.plot(xs, yt, 'o', color='C1', ms=3, mfc='none', label='theory nodes')
                ax.plot(xs, yn, 'o', color='C0', ms=3, label='ULLYSES nodes')
                ax.set_title(f'{nm} ({gname})', fontsize=9); ax.set_xlabel('Teff [kK]')
                if r_ == 0:
                    ax.legend(fontsize=7)
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    # leave-one-out
    loo = leave_one_out('powr').assign(grid='powr')
    loo['grid'] = loo.get('grid', 'powr').fillna('powr') if 'grid' in loo else 'powr'
    loo.to_csv(os.path.join(VAL, 'ullyses_loo.csv'), index=False)
    for (gname, seg), dd in loo.groupby(['grid', 'seg']):
        c = dd.dropna(subset=['loo_lines', 'theory_lines'])
        if not len(c):
            continue
        L.append(f'LOO {gname} {seg}: {len(c)} stars predicted from the others vs theory at their parameters; rms (ln, after a '
                 f'smooth warp) photospheric {c.loo_lines.median():.3f} vs {c.theory_lines.median():.3f}; wind lines '
                 f'{c.loo_wind.median():.3f} vs {c.theory_wind.median():.3f}; empirical better for '
                 f'{np.mean(c.loo_lines < c.theory_lines) * 100:.0f}% (photospheric)'
                 + (f', {np.mean(c.loo_wind < c.theory_wind) * 100:.0f}% (wind)' if c.loo_wind.notna().any() else ' (no wind lines in this segment)'))
    for gname in ('powr',):
        inj = pd.read_csv(os.path.join(VAL, f'ullyses_inject_{gname}.csv'))
        L.append(f'{gname}: {len(inj)} nodes updated; integral before renormalisation median {inj.integral_before_renorm.median():.4f} '
                 f'[{inj.integral_before_renorm.min():.4f}, {inj.integral_before_renorm.max():.4f}]; replaced fraction FUV median '
                 f'{inj.fuv_frac.median():.2f}, NUV {inj.nuv_frac.median():.2f}')
    mn = pd.read_csv(os.path.join(VAL, 'ullyses_main.csv'))
    L.append(f'main library: {len(mn)} nodes updated ([M/H] {sorted(mn.logz.unique())}, log Teff {mn.logt.min():.3f}-{mn.logt.max():.3f}, '
             f'log g {sorted(mn.logg.unique())})')
    open(os.path.join(VAL, 'ullyses_report.txt'), 'w').write('\n'.join(L) + '\n')
    if verbose:
        print('\n'.join(L))


def ssp_compare(theory_npz, ull_npz, verbose=True):
    """Young SSPs computed with HOT_ULLYSES theory vs ULLYSES grids (same FSPS build; see the report for
    how they were made) -> validation/ullyses_ssp.pdf and lines appended to ullyses_report.txt."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    a, b = np.load(theory_npz), np.load(ull_npz)
    w, nu = a['wave'], C_ANG / a['wave']
    ages, Z = a['ages'], a['logz']
    L = []
    eb = lambda d, i, j: -np.trapz(d['spec'][i, j], nu) / 10 ** d['lbol'][i, j]
    for i, z in enumerate(Z):
        da = np.array([eb(a, i, j) for j in range(len(ages))]); db = np.array([eb(b, i, j) for j in range(len(ages))])
        def band(s, lo, hi):
            m = (w > lo) & (w < hi)
            return np.trapz(s[m], w[m])
        fu = [band(b['spec'][i, j], 1250, 1700) / band(a['spec'][i, j], 1250, 1700) for j in range(len(ages))]
        nuv = [band(b['spec'][i, j], 1700, 3000) / band(a['spec'][i, j], 1700, 3000) for j in range(len(ages))]
        L.append(f'SSP logzsol {z:+.1f}: int L_nu dnu / L_bol theory {da.min():.4f}-{da.max():.4f}, ULLYSES {db.min():.4f}-{db.max():.4f} '
                 f'(max |difference| {np.max(np.abs(db - da)):.4f}); 1250-1700 A flux ratio ULLYSES/theory {min(fu):.3f}-{max(fu):.3f}, '
                 f'1700-3000 A {min(nuv):.3f}-{max(nuv):.3f} (1-300 Myr)')
    with PdfPages(os.path.join(VAL, 'ullyses_ssp.pdf')) as pdf:
        for i, z in enumerate(Z):
            fig, axs = plt.subplots(3, 1, figsize=(11, 10))
            for j, t in enumerate(ages):
                if t * 1e3 not in (2., 4., 7., 10., 20., 50.):
                    continue
                m = (w > 1150) & (w < 3100)
                col = f'C{j % 10}'
                fa, fb = a['spec'][i, j] * C_ANG / w ** 2, b['spec'][i, j] * C_ANG / w ** 2
                k = np.argmin(np.abs(w - 1500.))
                axs[0].plot(w[m], fa[m] / fa[k], color=col, lw=0.5, alpha=0.6)
                axs[0].plot(w[m], fb[m] / fa[k], color=col, lw=0.5, label=f'{t * 1e3:.0f} Myr')
                axs[1].plot(w[m], np.log10(fb[m] / fa[m]), color=col, lw=0.5)
                mm = (w > 1360) & (w < 1660)
                axs[2].plot(w[mm], fa[mm] / fa[k], color=col, lw=0.6, ls=':')
                axs[2].plot(w[mm], fb[mm] / fa[k], color=col, lw=0.8)
            axs[0].set_yscale('log'); axs[0].legend(fontsize=7, ncol=3)
            axs[0].set_title(f'SSP (Kroupa IMF, MIST v1.2, semiemp + hot grids) logzsol {z:+.1f}: ULLYSES (solid) vs theory (faint)')
            axs[1].set_ylabel('log ULLYSES / theory'); axs[1].set_ylim(-0.6, 0.6)
            axs[2].set_title('Si IV - C IV - He II region: ULLYSES (solid) vs theory (dotted)', fontsize=9)
            for ax in axs:
                ax.set_xlabel('wavelength [A]')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    rp = os.path.join(VAL, 'ullyses_report.txt')
    txt = open(rp).read().rstrip('\n').split('\n')
    txt = [l for l in txt if not l.startswith('SSP logzsol')] + L
    open(rp, 'w').write('\n'.join(txt) + '\n')
    if verbose:
        print('\n'.join(L))
