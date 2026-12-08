"""
NGSL vs MILES checks (run before choosing how NGSL is used):
  1. wavelength medium / zero point: xcorr NGSL (as delivered) against MILES (vacuum) 3900-5500 A
  2. E(B-V) reliability: fit E(B-V) from NGSL/MILES and compare with the known values
     (MILES SB06 catalogue, + Prugniel+11 corrections; Koleva & Vazdekis 2012 A_V/3.1; IRTF headers)
Writes SEMIEMP/validation/ngsl_checks.{pdf,csv,txt}.
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from . import io_libs as L
from . import prep as P

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'SEMIEMP')
VAL = os.path.join(OUT, 'validation')


def pairs():
    a = pd.read_csv(os.path.join(OUT, 'spectra.csv'), low_memory=False)
    s = pd.read_csv(os.path.join(OUT, 'stars.csv')).set_index('group')
    n = a[a.lib == 'ngsl'][['group', 'key', 'file', 'dataqual']]
    m = a[a.lib == 'miles'][['group', 'miles_id']]
    p = n.merge(m, on='group')
    p = p.join(s[['name', 'teff', 'logg', 'feh', 'ebv_miles', 'ebv_corr_p11', 'ebv_kv', 'ebv_irtf']], on='group')
    return p.drop_duplicates('key')


def main():
    os.makedirs(VAL, exist_ok=True)
    p = pairs()
    rows = []
    edges = np.arange(3600., 7400., 25.)
    ctr = 0.5 * (edges[1:] + edges[:-1])
    store = {}
    for _, r in p.iterrows():
        wn, fn, en, gn = L.read_ngsl(r.file)
        wm, fm, _, gm = L.read_miles(r.miles_id)
        wm_air = np.loadtxt(L.miles_file(r.miles_id))[:, 0]
        # 1. velocity of NGSL relative to MILES-vacuum and MILES-air (G430L region)
        ok = gn & (wn > 3800) & (wn < 5600)
        v_vac, cc = P.xcorr_shift(wn[ok], fn[ok], wm[gm], fm[gm], 3900., 5500., smooth_kms=150.)
        v_air, _ = P.xcorr_shift(wn[ok], fn[ok], wm_air[gm], fm[gm], 3900., 5500., smooth_kms=150.)
        # 2. E(B-V): NGSL (shifted by v_vac) / MILES, both binned to 25 A
        wn_s = wn * (1 + v_vac / P.C_KMS)
        bn = P.binned(wn_s[gn], fn[gn], edges)
        bm = P.binned(wm[gm], fm[gm], edges)
        ratio = bn / bm
        e, ee, rms = P.fit_ebv(ctr, ratio)
        rows.append(dict(key=r.key, group=r.group, miles_id=r.miles_id, name=r['name'], teff=r.teff, logg=r.logg,
                         feh=r.feh, dataqual=r.dataqual, v_vs_milesvac=v_vac, v_vs_milesair=v_air, cc=cc,
                         ebv_fit=e, e_ebv_fit=ee, fit_rms=rms, ebv_miles=r.ebv_miles,
                         ebv_corr_p11=r.ebv_corr_p11, ebv_kv=r.ebv_kv, ebv_irtf=r.ebv_irtf))
        store[r.key] = (ctr, ratio, e)
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(VAL, 'ngsl_checks.csv'), index=False)

    lines = []
    lines.append(f'NGSL vs MILES checks: {len(d)} NGSL stars with a MILES spectrum\n')
    lines.append('1. wavelength zero point (xcorr 3900-5500 A, km/s to add to NGSL):')
    for c in ('v_vs_milesvac', 'v_vs_milesair'):
        lines.append(f'   {c:15s} median {d[c].median():+7.1f}  MAD-sigma {1.4826 * (d[c] - d[c].median()).abs().median():6.1f}')
    lines.append('   (air vs vacuum differ by ~ +84 km/s at 5000 A; MILES is at rest)\n')
    lines.append('2. E(B-V) from NGSL/MILES (Fitzpatrick99 R_V=3.1, 3600-7350 A, 25 A bins):')
    for ref in ('ebv_miles', 'ebv_kv', 'ebv_irtf'):
        m = d[ref].notna()
        if m.sum() < 3:
            continue
        diff = d.loc[m, 'ebv_fit'] - d.loc[m, ref]
        lines.append(f'   fit - {ref:10s}: N={m.sum():3d}  median {diff.median():+.3f}  '
                     f'MAD-sigma {1.4826 * (diff - diff.median()).abs().median():.3f}  '
                     f'|diff|>0.05: {(diff.abs() > 0.05).sum()}')
    m = d.ebv_corr_p11.notna()
    if m.any():
        lines.append(f'   Prugniel+11 corrected stars in sample: {m.sum()}')
        for _, r in d[m].iterrows():
            lines.append(f'      {r["name"]:14s} fit {r.ebv_fit:+.3f}  MILES {r.ebv_miles:.3f}  P11 corr {r.ebv_corr_p11:+.2f}  K&V {r.ebv_kv:.3f}')
    txt = '\n'.join(lines)
    print(txt)
    open(os.path.join(VAL, 'ngsl_checks.txt'), 'w').write(txt + '\n')

    with PdfPages(os.path.join(VAL, 'ngsl_checks.pdf')) as pdf:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
        ax[0].hist(d.v_vs_milesvac, bins=40, alpha=.6, label='vs MILES vacuum')
        ax[0].hist(d.v_vs_milesair, bins=40, alpha=.6, label='vs MILES air')
        ax[0].set_xlabel('velocity to add to NGSL [km/s]')
        ax[0].legend()
        ax[1].scatter(d.teff, d.v_vs_milesvac, s=8, c=d.feh, cmap='viridis')
        ax[1].set_xscale('log')
        ax[1].set_xlabel('Teff')
        ax[1].set_ylabel('v (vs MILES vac)')
        fig.suptitle('NGSL wavelength zero point')
        pdf.savefig(fig)
        plt.close(fig)
        fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
        for a, ref, lab in zip(ax, ('ebv_miles', 'ebv_kv', 'ebv_irtf'),
                               ('MILES catalogue (SB06)', 'Koleva+12 A_V/3.1', 'IRTF header')):
            m = d[ref].notna()
            a.errorbar(d.loc[m, ref], d.loc[m, 'ebv_fit'], yerr=d.loc[m, 'e_ebv_fit'], fmt='.', ms=4, alpha=.7)
            mc = m & d.ebv_corr_p11.notna()
            a.scatter(d.loc[mc, ref], d.loc[mc, 'ebv_fit'], s=40, facecolor='none', edgecolor='r', label='P11 corrected')
            lim = [-0.1, max(0.6, np.nanmax(d.ebv_fit) + 0.05)]
            a.plot(lim, lim, 'k:')
            a.set_xlabel(f'known E(B-V): {lab}')
            a.set_ylabel('fitted E(B-V) (NGSL/MILES)')
            a.legend(fontsize=8)
        fig.suptitle('E(B-V) reliability check')
        pdf.savefig(fig)
        plt.close(fig)
        # example ratio fits
        keys = list(d.sort_values('ebv_miles', ascending=False).key[:6]) + list(d.sample(6, random_state=1).key)
        fig, axs = plt.subplots(3, 4, figsize=(16, 10))
        for a, k in zip(axs.flat, keys):
            c, ra, e = store[k]
            r0 = d[d.key == k].iloc[0]
            mm = np.isfinite(ra)
            y = ra / np.nanmedian(ra)
            a.plot(c, y, '.', ms=3)
            mod = 10 ** (-0.4 * P.a_lambda(c, e))
            a.plot(c, mod / np.median(mod[mm]) * np.nanmedian(y / (mod / np.median(mod[mm]))), 'r-',
                   label=f'fit {e:.3f}')
            if np.isfinite(r0.ebv_miles):
                mod2 = 10 ** (-0.4 * P.a_lambda(c, r0.ebv_miles))
                a.plot(c, mod2 / np.median(mod2[mm]) * np.nanmedian(y / (mod2 / np.median(mod2[mm]))), 'g--',
                       label=f'MILES {r0.ebv_miles:.3f}')
            a.set_title(f'{r0["name"]} {r0.teff:.0f}K', fontsize=9)
            a.legend(fontsize=7)
        fig.suptitle('NGSL / MILES ratio (normalised) with extinction-curve fits')
        pdf.savefig(fig)
        plt.close(fig)
    return d


if __name__ == '__main__':
    main()
