"""
Readers for the empirical stellar libraries used by format_semiempirical.py.

Every reader returns (wave_vac [A], flam [arbitrary but F_lambda-proportional],
err or None, mask_good [bool]) on the library's own pixel grid. Vacuum
wavelengths throughout (FSPS convention); no rebinning, smoothing,
dereddening or normalisation happens here.
"""
import os
import re
import glob
import numpy as np

TEMPLATES = os.path.expanduser('~/Dropbox/Astrophysics/stellar_templates')
MILES_DIR = os.path.join(TEMPLATES, 'MILES_library_v9.1_ASCII')
SMILES_DIR = os.path.join(TEMPLATES, 'sMILES_Stellar_Library')
NGSL_DIR = os.path.join(TEMPLATES, 'stis_ngsl_v2')
IRTF_DIR = os.path.join(TEMPLATES, 'IRTF_spectralib')
IRTFX_DIR = os.path.join(TEMPLATES, 'IRTF_extended_spectralib')

C_ANG = 299792458e10           # A/s
SMILES_AFE = {'aFem02': -0.2, 'aFep00': 0.0, 'aFep02': 0.2, 'aFep04': 0.4, 'aFep06': 0.6}


def air_to_vac(w):
    """Morton (2000) / IAU air -> vacuum, applied above 2000 A only."""
    w = np.asarray(w, dtype=float)
    out = w.copy()
    m = w >= 2000.
    s2 = (1e4 / w[m]) ** 2
    n = 1 + 8.336624212083e-5 + 2.408926869968e-2 / (1.301065924522e2 - s2) \
        + 1.599740894897e-4 / (3.892568793293e1 - s2)
    out[m] = w[m] * n
    return out


# --------------------------------------------------------------------------- MILES
def miles_file(mid):
    return os.path.join(MILES_DIR, 's%04d' % int(mid))


def read_miles(mid):
    """MILES v9.1: air wavelengths, 0.9 A, relative F_lambda (dereddened)."""
    d = np.loadtxt(miles_file(mid))
    w = air_to_vac(d[:, 0])
    f = d[:, 1]
    return w, f, None, f > 0


def smiles_file(mid, afe='aFep00'):
    return os.path.join(SMILES_DIR, afe, 'm%04dV' % int(mid))


def read_smiles(mid, afe='aFep00'):
    """sMILES: same normalisation/wavelength convention as MILES (air)."""
    d = np.loadtxt(smiles_file(mid, afe))
    w = air_to_vac(d[:, 0])
    f = d[:, 1]
    return w, f, None, f > 0


def smiles_ids():
    return sorted(int(os.path.basename(f)[1:5]) for f in glob.glob(os.path.join(SMILES_DIR, 'aFep00', 'm*V')))


# --------------------------------------------------------------------------- NGSL
def ngsl_files():
    return sorted(glob.glob(os.path.join(NGSL_DIR, 'h_stis_ngsl_*_v2.fits')))


def ngsl_key(path):
    return re.sub(r'h_stis_ngsl_(.*)_v2\.fits', r'\1', os.path.basename(path))


def read_ngsl(path, vacuum=None):
    """NGSL v2: FLAM. Wavelength medium is decided in the prep stage by
    cross-correlation against MILES; pass vacuum=False to convert air->vac."""
    from astropy.io import fits
    with fits.open(path) as h:
        d = h[1].data
        w = np.array(d['WAVELENGTH'], dtype=float)
        f = np.array(d['FLUX'], dtype=float)
        e = np.array(d['STATERR'], dtype=float)
    if vacuum is False:
        w = air_to_vac(w)
    good = np.isfinite(f) & np.isfinite(e) & (e > 0)
    return w, f, e, good


def ngsl_header(path):
    from astropy.io import fits
    h = fits.getheader(path, 0)
    return {k: h.get(k) for k in ('TARGNAME', 'RA', 'DEC', 'DATAQUAL', 'HIPP', 'GRATING', 'MINWAVE', 'MAXWAVE')}


# --------------------------------------------------------------------------- IRTF
def _irtf_header(path):
    hdr = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith('#'):
                break
            m = re.match(r"#\s*([A-Z0-9_()\-]+)\s*=\s*('?)([^'/]*)\2", line)
            if m:
                key, val = m.group(1).strip(), m.group(3).strip()
                try:
                    val = float(val)
                except ValueError:
                    pass
                hdr[key] = val
    return hdr


def irtf_star_name(fname):
    """'F0II_HD6130_ext.txt' -> 'HD6130'; 'M1.5Ib_BD+60_265.txt' -> 'BD+60 265';
    'M3toM4Ia-Iab_RW_Cyg.txt' -> 'RW Cyg'."""
    base = re.sub(r'(_ext)?\.txt$', '', fname)
    base = re.sub(r'_(lines|shape)$', '', base)
    parts = [p for p in base.split('_')[1:] if not re.match(r'^delta-?\d', p)]   # spectral-type qualifiers
    return ' '.join(parts)


def irtf_files():
    """Standard IRTF: one entry per star, preferring the dereddened *_ext file;
    for HD124897 (Arcturus) the 'shape' observation; planets skipped."""
    out = {}
    for f in sorted(os.listdir(IRTF_DIR)):
        if not f.endswith('.txt') or f.startswith('plnt_'):
            continue
        if 'HD124897' in f and '_lines' in f:
            continue
        name = irtf_star_name(f)
        ext = f.endswith('_ext.txt')
        if name not in out or ext:
            out[name] = dict(file=os.path.join(IRTF_DIR, f), dereddened=ext, sptype=f.split('_')[0])
    return out


def read_irtf(path):
    """IRTF std: vacuum microns, W m-2 um-1 -> F_lambda (erg/s/cm2/A) ; -999 missing."""
    d = np.loadtxt(path, comments='#')
    w = d[:, 0] * 1e4
    f = d[:, 1] * 0.1          # W m-2 um-1 -> erg s-1 cm-2 A-1
    e = d[:, 2] * 0.1
    good = (d[:, 1] > -998) & (d[:, 2] > -998) & np.isfinite(f) & (e > 0)
    return w, f, e, good


def irtf_header(path):
    return _irtf_header(path)


def irtfx_files():
    return {os.path.basename(f)[:-4]: f for f in sorted(glob.glob(os.path.join(IRTFX_DIR, '*.txt')))}


def read_irtfx(path):
    """IRTF extended (Villaume+2017): vacuum microns, F_nu (cgs, checked in prep
    against NGSL/IRTF) -> F_lambda."""
    d = np.loadtxt(path, comments='#')
    w = d[:, 0] * 1e4
    fnu, enu = d[:, 1], d[:, 2]
    f = fnu * C_ANG / w ** 2
    e = enu * C_ANG / w ** 2
    good = np.isfinite(f) & np.isfinite(e) & (e > 0) & (fnu != 0)
    return w, f, e, good
