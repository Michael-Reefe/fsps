"""
Master star catalogue for the semi-empirical library (stage `xmatch`).

One row per (library, spectrum). Stars are grouped across libraries by position
(friends-of-friends, MATCH_ARCSEC), and each group gets one adopted set of
atmospheric parameters, [alpha/Fe] and E(B-V), each with its source.

Parameter priority (user): MILES v9.1 > sMILES > NGSL local table >
Koleva & Vazdekis 2012 (NGSL) > Cesetti+2013 (IRTF) > PASTEL median.
"""
import os
import re
import json
import time
import urllib.parse
import urllib.request
import numpy as np
import pandas as pd

from . import io_libs as L

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'SEMIEMP')
CAT_DIR = os.path.join(OUT, 'catalogs')
MATCH_ARCSEC = 10.0
SESAME_URL = 'https://cds.unistra.fr/cgi-bin/nph-sesame/-oI/S?'


# --------------------------------------------------------------------------- helpers
def read_vizier_tsv(fname):
    lines = [l for l in open(os.path.join(CAT_DIR, fname)) if not l.startswith('#') and l.strip()]
    hdr = lines[0].rstrip('\n').split('\t')
    rows = [l.rstrip('\n').split('\t') for l in lines[3:]]
    df = pd.DataFrame(rows, columns=hdr)
    return df.apply(lambda c: c.str.strip())


def num(s):
    return pd.to_numeric(s, errors='coerce')


def sexa_to_deg(ra, dec):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(list(ra), list(dec), unit=(u.hourangle, u.deg))
    return c.ra.deg, c.dec.deg


def norm_name(s):
    """Loose name key: 'HD 006130' / 'HD6130' -> 'HD6130'; 'BD+60 265' -> 'BD+60265'."""
    s = str(s).upper().replace(' ', '').replace('_', '')
    s = re.sub(r'^(HD|HR|HIP|GJ|GL)0+(\d)', r'\1\2', s)
    return s


def sesame(names, cache_file=os.path.join(CAT_DIR, 'sesame_cache.json')):
    """Resolve names via CDS Sesame (SIMBAD); cached. Returns {name: (ra, dec, oid) or None}."""
    cache = json.load(open(cache_file)) if os.path.exists(cache_file) else {}
    todo = [n for n in names if n not in cache]
    for i in range(0, len(todo), 25):
        chunk = todo[i:i + 25]
        url = SESAME_URL + '&'.join(urllib.parse.quote(n) for n in chunk)
        txt = urllib.request.urlopen(url, timeout=300).read().decode('utf-8', 'replace')
        blocks = re.split(r'\n(?=# )', '\n' + txt)
        res = {}
        for b in blocks:
            m = re.match(r'\s*# (.+?)\t', b)
            if not m:
                continue
            nm = m.group(1).strip()
            j = re.search(r'%J ([\d.]+) ([+-][\d.]+)', b)
            o = re.search(r'%@ @(\d+)', b)
            res[nm] = (float(j.group(1)), float(j.group(2)), o.group(1) if o else None) if j else None
        for n in chunk:
            cache[n] = res.get(n)
        json.dump(cache, open(cache_file, 'w'), indent=0)
        time.sleep(0.5)
    return {n: cache.get(n) for n in names}


# --------------------------------------------------------------------------- per library tables
def miles_table():
    """MILES v9.1 params (adopted) + SB06 positions/E(B-V) + Prugniel+11 E(B-V) corrections."""
    # fixed-width table: name [0:18], 'Cl' [18:20], MILES id [23:27]; Teff/logg/[Fe/H] parsed
    # from the right ('--' = missing)
    rv = re.compile(r'(?P<teff>\d{4,5}|--)\s+(?P<logg>-?\d+\.\d+|--)\s+(?P<feh>-?\d+\.\d+|--)\s+(?P<refs>\S+)')
    rows = []
    for l in open(os.path.join(L.MILES_DIR, 'paramsMILES_v9.1.txt')).read().split('\n')[3:]:
        if not l.strip():
            continue
        v = rv.search(l, 27)
        rows.append(dict(name=l[:18].strip(), miles_id=int(l[23:27]),
                         cluster=l[18:20] == 'Cl',
                         teff=num(v.group('teff')), logg=num(v.group('logg')), feh=num(v.group('feh'))))
    p = pd.DataFrame(rows)
    sb = read_vizier_tsv('miles_sb06_catalog.tsv')
    sb['miles_id'] = sb['FileName'].str[1:5].astype(int)
    sb['ra'], sb['dec'] = sexa_to_deg(sb['RAJ2000'], sb['DEJ2000'])
    sb['ebv'] = num(sb['E(B-V)'])
    sb['sptype'] = sb['SpType']
    p = p.merge(sb[['miles_id', 'ra', 'dec', 'ebv', 'sptype']], on='miles_id', how='left')
    ec = read_vizier_tsv('miles_prugniel11_ebvcor.tsv')
    ec['miles_id'] = ec['Miles'].astype(int)
    ec['ebv_corr_p11'] = num(ec['ebvCorr'])
    p = p.merge(ec[['miles_id', 'ebv_corr_p11']], on='miles_id', how='left')
    for afe in ('field', 'clusters'):
        mg = read_vizier_tsv(f'miles_milone11_mgfe_{afe}.tsv')
        mg['miles_id'] = mg['Miles'].str[:4].astype(int)
        mg = mg.rename(columns={'[Mg/Fe]': 'mgfe_m11', 'e_[Mg/Fe]': 'e_mgfe_m11'})
        mg['mgfe_m11'] = num(mg['mgfe_m11'])
        mg['e_mgfe_m11'] = num(mg['e_mgfe_m11'])
        p = p.merge(mg[['miles_id', 'mgfe_m11', 'e_mgfe_m11']], on='miles_id', how='left',
                    suffixes=('', '_' + afe))
        if 'mgfe_m11_' + afe in p:
            p['mgfe_m11'] = p['mgfe_m11'].fillna(p.pop('mgfe_m11_' + afe))
            p['e_mgfe_m11'] = p['e_mgfe_m11'].fillna(p.pop('e_mgfe_m11_' + afe))
    sm = pd.read_csv(os.path.join(L.SMILES_DIR, 'sMILES_Library_Params.txt'), sep=r'\s+')
    sm['miles_id'] = sm['MILESID'].str[1:5].astype(int)
    sm = sm.rename(columns={'Teff(K)': 'teff_smiles', 'logg': 'logg_smiles', '[Fe/H]': 'feh_smiles'})
    p = p.merge(sm[['miles_id', 'teff_smiles', 'logg_smiles', 'feh_smiles']], on='miles_id', how='left')
    p['in_smiles'] = p['teff_smiles'].notna()
    p['lib'] = 'miles'
    p['key'] = p['miles_id'].map(lambda i: 's%04d' % i)
    p['file'] = p['miles_id'].map(L.miles_file)
    return p


def ngsl_table():
    rows = []
    for f in L.ngsl_files():
        h = L.ngsl_header(f)
        rows.append(dict(key=L.ngsl_key(f), file=f, name=h['TARGNAME'], ra=h['RA'], dec=h['DEC'],
                         dataqual=h['DATAQUAL'], hip=h['HIPP']))
    n = pd.DataFrame(rows)
    # local table (user's): TargetName DataQuality FitQuality FITRMS Teff Log(g) Log(Z) alpha
    loc = []
    for l in open(os.path.join(L.NGSL_DIR, 'atmosphere_parameters.txt')).read().split('\n')[1:]:
        t = l.split()
        if not t:
            continue
        loc.append(dict(nkey=t[0].lower(), fitq=t[2] if len(t) > 2 else None,
                        teff_loc=float(t[4]) if len(t) > 4 else np.nan,
                        logg_loc=float(t[5]) if len(t) > 5 else np.nan,
                        logz_loc=float(t[6]) if len(t) > 6 else np.nan,
                        alpha_flag=t[7] if len(t) > 7 else None))
    loc = pd.DataFrame(loc)
    n['nkey'] = n['key'].str.lower()
    n = n.merge(loc, on='nkey', how='left')
    kv = read_vizier_tsv('ngsl_koleva12_param.tsv')
    kv['ra_kv'], kv['dec_kv'] = num(kv['_RA']), num(kv['_DE'])
    for a, b in [('Teff', 'teff_kv'), ('e_Teff', 'e_teff_kv'), ('log(g)', 'logg_kv'), ('e_log(g)', 'e_logg_kv'),
                 ('[Fe/H]', 'feh_kv'), ('e_[Fe/H]', 'e_feh_kv'), ('AV', 'av_kv'), ('S/Nu', 'snu_kv'),
                 ('S/Nb', 'snb_kv'), ('S/Ni', 'sni_kv')]:
        kv[b] = num(kv[a])
    kv['sb_kv'] = kv['SB'] == 'y'
    # match K&V rows to NGSL files by position (K&V names drop/alter BD signs)
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c1 = SkyCoord(n['ra'].values * u.deg, n['dec'].values * u.deg)
    c2 = SkyCoord(kv['ra_kv'].values * u.deg, kv['dec_kv'].values * u.deg)
    idx, sep, _ = c1.match_to_catalog_sky(c2)
    cols = ['teff_kv', 'e_teff_kv', 'logg_kv', 'e_logg_kv', 'feh_kv', 'e_feh_kv', 'av_kv', 'snu_kv', 'snb_kv',
            'sni_kv', 'sb_kv']
    ok = sep.arcsec < MATCH_ARCSEC * 3
    for c in cols:
        n[c] = np.where(ok, kv[c].values[idx], np.nan)
    n['sep_kv'] = sep.arcsec
    n['lib'] = 'ngsl'
    return n


def irtf_table():
    rows = []
    for name, d in L.irtf_files().items():
        h = L.irtf_header(d['file'])
        rows.append(dict(key=name, name=name, file=d['file'], dereddened=d['dereddened'], sptype=d['sptype'],
                         ebv_irtf=h.get('E(B-V)', np.nan) if h.get('E(B-V)', -999) != -999 else np.nan,
                         rv_irtf=h.get('RV', np.nan)))
    t = pd.DataFrame(rows)
    # brown dwarfs (L/T) and C/S stars are not grid material, but are kept and flagged
    t['flag'] = t['sptype'].str.match(r'^[LT]\d').map({True: 'LTdwarf', False: ''})
    t.loc[t['sptype'].str.match(r'^(C|S)[\d\-]'), 'flag'] = 'CSstar'
    ce = read_vizier_tsv('irtf_cesetti13_params.tsv')
    ce['nk'] = ce['Name'].map(norm_name)
    ce['ra_ce'], ce['dec_ce'] = sexa_to_deg(ce['RAJ2000'], ce['DEJ2000'])
    for a, b in [('Teff', 'teff_ce'), ('logg', 'logg_ce'), ('[Fe/H]', 'feh_ce')]:
        ce[b] = num(ce[a])
    t['nk'] = t['name'].map(norm_name)
    t = t.merge(ce[['nk', 'ra_ce', 'dec_ce', 'teff_ce', 'logg_ce', 'feh_ce']], on='nk', how='left')
    t['lib'] = 'irtf'
    return t


def irtfx_table():
    t = pd.DataFrame([dict(key=k, name=k, file=f) for k, f in L.irtfx_files().items()])
    t['lib'] = 'irtfx'
    return t


# --------------------------------------------------------------------------- positions & grouping
def positions(miles, ngsl, irtf, irtfx):
    """Fill ra/dec for IRTF std (Cesetti, else Sesame) and IRTF ext (MILES name, else Sesame)."""
    irtf['ra'], irtf['dec'] = irtf['ra_ce'], irtf['dec_ce']
    mk = {norm_name(n): (r, d) for n, r, d in zip(miles['name'], miles['ra'], miles['dec'])}

    def xname(k):          # IRTF-ext file key -> MILES-like name
        return norm_name(k.replace('-', ' ', 1) if k.startswith(('NGC', 'M71', 'M79')) else k)
    irtfx['ra'] = [mk.get(xname(k), (np.nan, np.nan))[0] for k in irtfx['key']]
    irtfx['dec'] = [mk.get(xname(k), (np.nan, np.nan))[1] for k in irtfx['key']]
    need = [(t, i) for t in (irtf, irtfx) for i in t.index[t['ra'].isna()]]
    names = []
    for t, i in need:
        nm = t.at[i, 'name']
        nm = re.sub(r'^(HD|HR|BD|CD|GL|GJ|G|LHS|LP)([+\-]?\d)', r'\1 \2', nm)
        nm = nm.replace('NGC', 'NGC ').replace('_', ' ')
        names.append(nm)
    res = sesame(sorted(set(names)))
    for (t, i), nm in zip(need, names):
        r = res.get(nm)
        if r:
            t.at[i, 'ra'], t.at[i, 'dec'] = r[0], r[1]
        t.at[i, 'pos_src'] = 'sesame' if r else 'none'
    for t, src in ((miles, 'sb06'), (ngsl, 'fits'), (irtf, 'cesetti'), (irtfx, 'miles_name')):
        if 'pos_src' not in t:
            t['pos_src'] = src
        t['pos_src'] = t['pos_src'].fillna(src)


def group_stars(tabs):
    """Friends-of-friends grouping of all spectra by position."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    allt = pd.concat(tabs, ignore_index=True, sort=False)
    ok = allt['ra'].notna()
    c = SkyCoord(allt.loc[ok, 'ra'].values * u.deg, allt.loc[ok, 'dec'].values * u.deg)
    i1, i2, _, _ = c.search_around_sky(c, MATCH_ARCSEC * u.arcsec)
    idx = np.where(ok)[0]
    parent = list(range(len(allt)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b in zip(idx[i1], idx[i2]):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
    allt['group'] = [find(a) for a in range(len(allt))]
    allt['group'] = allt['group'].rank(method='dense').astype(int)
    return allt


def pastel_lookup(allt):
    """Median PASTEL Teff/logg/[Fe/H] within MATCH_ARCSEC of each group position."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    p = read_vizier_tsv('pastel.tsv')
    for a in ('RAdeg', 'DEdeg', 'Teff', 'logg', '[Fe/H]'):
        p[a] = num(p[a])
    p = p[p['RAdeg'].notna()]
    cp = SkyCoord(p['RAdeg'].values * u.deg, p['DEdeg'].values * u.deg)
    g = allt[allt['ra'].notna()].groupby('group')[['ra', 'dec']].first()
    cg = SkyCoord(g['ra'].values * u.deg, g['dec'].values * u.deg)
    # search_around_sky(cg, cp): first index array refers to cp, second to cg
    i_p, i_g, _, _ = cg.search_around_sky(cp, MATCH_ARCSEC * u.arcsec)
    m = pd.DataFrame({'group': g.index.values[i_g], 'teff': p['Teff'].values[i_p],
                      'logg': p['logg'].values[i_p], 'feh': p['[Fe/H]'].values[i_p]})
    out = m.groupby('group').agg(teff_pa=('teff', 'median'), logg_pa=('logg', 'median'),
                                 feh_pa=('feh', 'median'), n_pa=('teff', 'size'))
    return out


# --------------------------------------------------------------------------- adoption
PARAM_SOURCES = [            # (label, teff col, logg col, feh col) in priority order
    ('miles', 'teff', 'logg', 'feh'),
    ('smiles', 'teff_smiles', 'logg_smiles', 'feh_smiles'),
    ('ngsl_local', 'teff_loc', 'logg_loc', 'logz_loc'),
    ('koleva12', 'teff_kv', 'logg_kv', 'feh_kv'),
    ('cesetti13', 'teff_ce', 'logg_ce', 'feh_ce'),
    ('pastel', 'teff_pa', 'logg_pa', 'feh_pa'),
]


def adopt(allt, pastel):
    """One adopted (Teff, logg, [Fe/H]) per group, each quantity from the
    highest-priority source that has it (sources recorded per quantity)."""
    grp = allt.groupby('group')
    rows = []
    for gid, d in grp:
        r = dict(group=gid)
        # MILES rows first so MILES values win inside a group with several MILES entries
        d = d.sort_values('lib', key=lambda s: s.map({'miles': 0, 'ngsl': 1, 'irtf': 2, 'irtfx': 3}))
        for q, k in (('teff', 1), ('logg', 2), ('feh', 3)):
            r[q], r[q + '_src'] = np.nan, ''
            for src in PARAM_SOURCES:
                if src[0] == 'pastel':
                    v = pastel[src[k]].get(gid, np.nan) if gid in pastel.index else np.nan
                else:
                    col = src[k]
                    v = d[col].dropna().iloc[0] if col in d and d[col].notna().any() else np.nan
                if np.isfinite(v):
                    r[q], r[q + '_src'] = float(v), src[0]
                    break
        sp = d['sptype'].dropna() if 'sptype' in d else pd.Series(dtype=str)
        r['sptype'] = sp.iloc[0] if len(sp) else ''
        r['libs'] = ','.join(sorted(set(d['lib'])))
        r['miles_id'] = d['miles_id'].dropna().iloc[0] if 'miles_id' in d and d['miles_id'].notna().any() else np.nan
        r['name'] = d['name'].iloc[0]
        # E(B-V): MILES SB06 value; NGSL K&V A_V/3.1; IRTF header
        r['ebv_miles'] = d['ebv'].dropna().iloc[0] if 'ebv' in d and d['ebv'].notna().any() else np.nan
        r['ebv_corr_p11'] = d['ebv_corr_p11'].dropna().iloc[0] if 'ebv_corr_p11' in d and d['ebv_corr_p11'].notna().any() else np.nan
        r['ebv_kv'] = d['av_kv'].dropna().iloc[0] / 3.1 if 'av_kv' in d and d['av_kv'].notna().any() else np.nan
        r['ebv_irtf'] = d['ebv_irtf'].dropna().iloc[0] if 'ebv_irtf' in d and d['ebv_irtf'].notna().any() else np.nan
        r['mgfe_m11'] = d['mgfe_m11'].dropna().iloc[0] if 'mgfe_m11' in d and d['mgfe_m11'].notna().any() else np.nan
        r['alpha_flag_ngsl'] = d['alpha_flag'].dropna().iloc[0] if 'alpha_flag' in d and d['alpha_flag'].notna().any() else None
        flags = set(f for f in d.get('flag', pd.Series(dtype=str)).dropna() if f)
        if 'sb_kv' in d and (d['sb_kv'] == 1).any():
            flags.add('SB')
        r['flags'] = ','.join(sorted(flags))
        rows.append(r)
    s = pd.DataFrame(rows).set_index('group')
    fill_from_class(s)
    # bright Pop I field stars with Teff/logg but no spectroscopic [Fe/H] (mostly cool giants,
    # supergiants and B/A stars): adopt solar, flagged so they can be excluded/down-weighted
    m = s['feh'].isna() & s['teff'].notna() & s['logg'].notna()
    s.loc[m, 'feh'], s.loc[m, 'feh_src'] = 0.0, 'assumed'
    return s


def lum_class(sp):
    """MK luminosity class from a spectral type string: 'V', 'IV', 'III', 'II', 'I' or ''."""
    sp = str(sp).replace(' ', '')
    m = re.search(r'(?<![A-Za-z])(Ia|Iab|Ib|O-Ia|I|II|III|IV|V)(?![IVa-z])', re.sub(r'^[OBAFGKMLTCS][\d.+\-]*', '', sp))
    if not m:
        m = re.search(r'(III|II|IV|V|Ia|Iab|Ib|I)', sp[1:])
    if not m:
        return ''
    c = m.group(1)
    if c == 'O-Ia':
        return 'I'
    return 'I' if c.startswith('I') and c not in ('II', 'III', 'IV') else c


def fill_from_class(s):
    """logg for stars with Teff but no logg: per-luminosity-class relation logg(log Teff)
    fitted (2nd order) to catalogue stars of the same class with measured logg and 2500-8000 K;
    targets outside the reference Teff range get the relation's value at the range edge.
    Flagged logg_src='class' (with the relation rms)."""
    s['lumclass'] = s['sptype'].map(lum_class)
    need = s['teff'].notna() & s['logg'].isna()
    for c in ('V', 'IV', 'III', 'II', 'I'):
        ref = s[(s['lumclass'] == c) & s['logg'].notna() & s['teff'].between(2500, 8000) & (s['logg_src'] != 'class')]
        tgt = need & (s['lumclass'] == c)
        if tgt.sum() == 0:
            continue
        if len(ref) < 8:
            print(f'  class {c}: only {len(ref)} reference stars, {tgt.sum()} left without logg')
            continue
        x = np.log10(ref['teff'].values)
        p = np.polyfit(x, ref['logg'].values, 2)
        rms = np.std(ref['logg'].values - np.polyval(p, x))
        xt = np.clip(np.log10(s.loc[tgt, 'teff'].values), x.min(), x.max())
        s.loc[tgt, 'logg'] = np.polyval(p, xt)
        s.loc[tgt, 'logg_src'] = 'class'
        s.loc[tgt, 'logg_class_rms'] = rms
        print(f'  class {c}: {tgt.sum()} stars get logg from {len(ref)} references (rms {rms:.2f} dex)')


def build_catalogue(verbose=True):
    miles, ngsl, irtf, irtfx = miles_table(), ngsl_table(), irtf_table(), irtfx_table()
    positions(miles, ngsl, irtf, irtfx)
    allt = group_stars([miles, ngsl, irtf, irtfx])
    pastel = pastel_lookup(allt)
    stars = adopt(allt, pastel)
    allt.to_csv(os.path.join(OUT, 'spectra.csv'), index=False)
    stars.to_csv(os.path.join(OUT, 'stars.csv'))
    if verbose:
        print(f'spectra: MILES {len(miles)}, NGSL {len(ngsl)}, IRTF {len(irtf)}, IRTF-ext {len(irtfx)}')
        print('missing positions:', allt.groupby('lib')['ra'].apply(lambda s: s.isna().sum()).to_dict())
        print(f'unique stars: {len(stars)}')
        print(stars['libs'].value_counts().to_string())
        for q in ('teff', 'logg', 'feh'):
            print(q, stars[q + '_src'].value_counts().to_dict())
    return allt, stars
