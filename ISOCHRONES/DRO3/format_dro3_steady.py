#!/usr/bin/env python
"""
Convert the Dorman, Rood & O'Connell (1993; DRO3) horizontal-branch evolutionary
tracks into the blue-HB point sets that FSPS (mod_hb.f90, fbhb > 0) adds to the
MIST isochrones. Supersedes convert_evolutiontracks_to_isochrones.ipynb.

Why not isochrones
------------------
The DRO3 tracks start at the zero-age HB and last 95-235 Myr, while a MIST age bin
at the ages where the blue HB is switched on (log t >= bhb_sbs_time = 9.5) is
0.05 dex = 0.36-2.3 Gyr wide. Over one bin the HB + post-HB population is in
steady state: by the fuel-consumption theorem the number of stars at each point
of a track is proportional to the time a star spends there. So the blue-HB
population at any (old) isochrone age is simply every point of every track,
weighted by

    w_i = p(track) * dt_i,

with dt_i the time interval the point represents along its own track
(dt_i = (t_{i+1} - t_{i-1}) / 2; the first point also carries the 0.2-1.2 Myr
between the ZAHB and the first tabulated model, the last point half an interval),
and p(track) the distribution of ZAHB envelope masses. No interpolation in time
or mass is done: every output point is an original DRO3 model, so the structure
of the tracks is preserved exactly. No absolute ages or initial masses are
needed either (the previous notebook had to guess both).

Track selection and p(track)
----------------------------
Only "blue" tracks are used: ZAHB log Teff > BLUE_ZAHB_LOGT (the red HB is
already in MIST). Within those, p(track) is uniform in envelope mass: each track
represents the envelope-mass interval halfway to its neighbours, because DRO3
spaces its tracks unevenly (densely near the hot end).

The weights are normalised to sum to 1 per composition; mod_hb scales them to
f_bhb * (weight of the MIST HB/AGB/post-AGB stars), i.e. equal star counts.

Output (per composition c = 0..7, the DRO3 table order):
    dro3_comp{c}_steady.dat   one row per point:
        track Mzahb Menv age_zahb dt weight Yc logL logT logg logR Msh logTc logrhoc Y Z
    validation/               plots + report (see validate())

Run with the jwst_env2 env:  python format_dro3_steady.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm

HERE = os.path.dirname(os.path.abspath(__file__))
VAL = os.path.join(HERE, 'validation')
BLUE_ZAHB_LOGT = 3.9          # ~7900 K: blueward of the MIST red HB / instability strip
LOGG_WD = 7.0                 # points beyond this are on the white dwarf cooling track

# DRO3 table columns (ReadMe): M [Fe/H] [O/Fe] Y Age(Myr since ZAHB) Yc logTeff logL logg logR Msh logTc logrhoc
COLS = ['M', 'FeH', 'OFe', 'Y', 'age', 'Yc', 'logT', 'logL', 'logg', 'logR', 'Msh', 'logTc', 'logrhoc']
# compositions in table order (Dorman et al. 1993; Brown et al. 1997 table 2), helium-core masses
COMPS = [  # [Fe/H], Z, Mcore
    (-2.26, 0.0001, 0.495), (-1.48, 0.0006, 0.485), (-0.47, 0.0060, 0.475), (0.00, 0.0169, 0.469),
    (0.39, 0.0400, 0.464), (0.43, 0.0400, 0.454), (0.58, 0.0600, 0.458), (0.71, 0.0600, 0.434)]


def load_tracks():
    t = np.loadtxt(os.path.join(HERE, 'table'))
    out = []
    for feh, z, mc in COMPS:
        c = t[t[:, 1] == feh]
        # a new track starts where the mass changes or the age resets
        br = np.where((np.diff(c[:, 0]) != 0) | (np.diff(c[:, 4]) < 0))[0] + 1
        tracks = []
        for x in np.split(c, br):
            assert np.all(np.diff(x[:, 4]) >= 0), 'age not monotonic within a track'
            tracks.append({k: x[:, i] for i, k in enumerate(COLS)})
        out.append(tracks)
    return out


def time_weights(age):
    """Time represented by each point along one track (sums to the track's age span
    from the ZAHB, age=0, to its last point)."""
    a = np.asarray(age, float)
    if len(a) == 1:
        return np.array([a[0]])
    dt = np.empty_like(a)
    dt[1:-1] = (a[2:] - a[:-2]) / 2
    dt[0] = a[0] + (a[1] - a[0]) / 2          # ZAHB -> first model belongs to the first model
    dt[-1] = (a[-1] - a[-2]) / 2
    return dt


def envelope_mass_weights(menv):
    """Uniform in envelope mass: each track covers half the gap to its neighbours
    (the end tracks cover half a gap on their inner side only)."""
    m = np.asarray(menv, float)
    o = np.argsort(m)
    ms = m[o]
    if len(ms) == 1:
        return np.ones(1)
    edges = np.r_[ms[0], (ms[1:] + ms[:-1]) / 2, ms[-1]]
    w = np.empty_like(m)
    w[o] = np.diff(edges)
    return w / w.sum()


def build(all_tracks):
    results = []
    for ci, ((feh, z, mc), tracks) in enumerate(zip(COMPS, all_tracks)):
        zahb_logt = np.array([tr['logT'][0] for tr in tracks])
        blue = np.where(zahb_logt > BLUE_ZAHB_LOGT)[0]
        menv = np.array([tracks[k]['M'][0] - mc for k in blue])
        ptrack = envelope_mass_weights(menv)
        rows = []
        for k, p in zip(blue, ptrack):
            tr = tracks[k]
            dt = time_weights(tr['age'])
            for i in range(len(tr['age'])):
                rows.append([k + 1, tr['M'][0], tr['M'][0] - mc, tr['age'][i], dt[i], p * dt[i],
                             tr['Yc'][i], tr['logL'][i], tr['logT'][i], tr['logg'][i], tr['logR'][i],
                             tr['Msh'][i], tr['logTc'][i], tr['logrhoc'][i], tr['Y'][i], z])
        rows = np.array(rows)
        rows[:, 5] /= rows[:, 5].sum()
        results.append(dict(feh=feh, z=z, mc=mc, rows=rows, blue=blue, ptrack=ptrack, menv=menv,
                            zahb_logt=zahb_logt))
    return results


HDR = ['track', 'Mzahb', 'Menv', 'age_zahb', 'dt', 'weight', 'Yc', 'logL', 'logT', 'logg', 'logR',
       'Msh', 'logTc', 'logrhoc', 'Y', 'Z']
FMT = ['%5d', '%8.4f', '%8.4f', '%11.5f', '%10.5f', '%12.5e', '%8.4f', '%8.4f', '%8.4f', '%8.4f', '%8.4f',
       '%8.4f', '%8.4f', '%8.4f', '%7.4f', '%7.4f']


def write(results):
    for ci, r in enumerate(results):
        fn = os.path.join(HERE, f'dro3_comp{ci}_steady.dat')
        hdr = (f'DRO3 blue-HB point set for FSPS mod_hb (format_dro3_steady.py)\n'
               f'composition {ci}: [Fe/H] = {r["feh"]:+.2f}, Z = {r["z"]}, Y = {r["rows"][0, 14]}, '
               f'Mcore = {r["mc"]}\n'
               f'{len(r["blue"])} tracks with ZAHB log Teff > {BLUE_ZAHB_LOGT}; weight = p(track) * dt, '
               f'p uniform in Menv; sum(weight) = 1\n'
               f'age_zahb, dt in Myr\n' + ' '.join(HDR))
        np.savetxt(fn, r['rows'], fmt=FMT, header=hdr)
        back = np.loadtxt(fn)
        assert back.shape == r['rows'].shape and np.allclose(back[:, 5], r['rows'][:, 5], rtol=1e-4)


def validate(all_tracks, results):
    os.makedirs(VAL, exist_ok=True)
    rep = []
    log = lambda s: (print(s), rep.append(s))
    log(f'DRO3 -> FSPS blue-HB point sets; blue tracks: ZAHB log Teff > {BLUE_ZAHB_LOGT}; '
        f'p(track) uniform in Menv; weights = p * dt\n')

    # ---- 1. primary: output points on top of the original tracks (logg-logT and logL-logT)
    with PdfPages(os.path.join(VAL, 'points_on_tracks.pdf')) as pdf:
        for ci, (tracks, r) in enumerate(zip(all_tracks, results)):
            rows = r['rows']
            fig, axs = plt.subplots(1, 2, figsize=(17, 7.5))
            for ax, (yk, yc, ylab) in zip(axs, [('logg', 9, 'log g'), ('logL', 7, 'log L/Lsun')]):
                for k, tr in enumerate(tracks):
                    used = k in r['blue']
                    ax.plot(tr['logT'], tr[yk], '-', color='0.55' if used else '0.85', lw=0.8, zorder=1)
                    ax.plot(tr['logT'][0], tr[yk][0], 'o', mfc='none', mec='0.4' if used else '0.8', ms=4, zorder=1)
                sc = ax.scatter(rows[:, 8], rows[:, yc], c=rows[:, 5], s=6, cmap='viridis',
                                norm=LogNorm(vmin=rows[:, 5].max() * 1e-4, vmax=rows[:, 5].max()), zorder=3)
                ax.invert_xaxis()
                if yk == 'logg':
                    ax.invert_yaxis()
                ax.set_xlabel('log Teff'); ax.set_ylabel(ylab)
                ax.axvline(BLUE_ZAHB_LOGT, color='r', ls=':', lw=0.8)
            fig.colorbar(sc, ax=axs, label='weight (fraction of the blue-HB stars)', shrink=0.9)
            fig.suptitle(f'comp{ci} [Fe/H]={r["feh"]:+.2f} Y={rows[0, 14]}: output points (colour = weight) on the '
                         f'original DRO3 tracks (dark grey = used, light grey = red HB, not used; circles = ZAHB; '
                         f'red dotted = ZAHB cut)', fontsize=10)
            pdf.savefig(fig, bbox_inches='tight'); plt.close(fig)
            # zoom per used track: points exactly on the track
        fig, axs = plt.subplots(2, 4, figsize=(18, 9))
        for ax, (tracks, r) in zip(axs.flat, zip(all_tracks, results)):
            rows = r['rows']
            for k in r['blue']:
                tr = tracks[k]
                m = rows[:, 0] == k + 1
                ax.plot(tr['age'], tr['logT'], '-', lw=0.8)
                ax.plot(rows[m, 3], rows[m, 8], '.', ms=2, color='k')
            ax.set_xscale('symlog', linthresh=1); ax.set_xlabel('age since ZAHB (Myr)'); ax.set_ylabel('log Teff')
            ax.set_title(f'[Fe/H]={r["feh"]:+.2f}', fontsize=9)
        fig.suptitle('log Teff along each used track vs time (lines = original, dots = output points)')
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

    # ---- 2. structure checks: every output point is an original model, time conserved
    for ci, (tracks, r) in enumerate(zip(all_tracks, results)):
        rows = r['rows']
        npts_raw = sum(len(tracks[k]['age']) for k in r['blue'])
        exact = 0
        for k in r['blue']:
            tr = tracks[k]; m = rows[:, 0] == k + 1
            exact += np.sum(np.isclose(rows[m, 8], tr['logT']) & np.isclose(rows[m, 9], tr['logg'])
                            & np.isclose(rows[m, 3], tr['age']))
        dtsum = [rows[rows[:, 0] == k + 1, 4].sum() / tracks[k]['age'][-1] for k in r['blue']]
        log(f'comp{ci} [Fe/H]={r["feh"]:+.2f}: {len(r["blue"])}/{len(tracks)} tracks blue, '
            f'{len(rows)} points ({exact}/{npts_raw} identical to the original models); '
            f'sum(dt)/track duration = {min(dtsum):.6f}-{max(dtsum):.6f}; sum(weight) = {rows[:, 5].sum():.6f}')
        assert exact == npts_raw == len(rows) and np.allclose(dtsum, 1) and np.isclose(rows[:, 5].sum(), 1)

    # ---- 3. track selection and p(track)
    with PdfPages(os.path.join(VAL, 'track_selection.pdf')) as pdf:
        fig, axs = plt.subplots(2, 4, figsize=(18, 8.5))
        for ax, (tracks, r) in zip(axs.flat, zip(all_tracks, results)):
            menv_all = np.array([tr['M'][0] - r['mc'] for tr in tracks])
            dur = np.array([tr['age'][-1] for tr in tracks])
            ax.scatter(menv_all, r['zahb_logt'], c=['C0' if k in r['blue'] else '0.7' for k in range(len(tracks))], s=25)
            ax.axhline(BLUE_ZAHB_LOGT, color='r', ls=':')
            ax.set_xscale('log'); ax.set_xlabel('M_env at ZAHB (Msun)'); ax.set_ylabel('ZAHB log Teff')
            a2 = ax.twinx()
            a2.bar(r['menv'], r['ptrack'], width=r['menv'] * 0.15, color='C1', alpha=0.5)
            a2.set_ylabel('p(track)', color='C1')
            ax.set_title(f'[Fe/H]={r["feh"]:+.2f}: blue tracks (C0), p uniform in Menv (bars)', fontsize=9)
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

    # ---- 4. time / phase budget: weights vs the raw time spent in each phase
    log('\nphase budget (fraction of blue-HB weight): core-He burning (Yc>0) | post-HB (Yc=0, logg<7) | '
        'WD cooling (logg>=7); Teff > 10 kK | > 20 kK; mean blue-track lifetime')
    with PdfPages(os.path.join(VAL, 'weight_distributions.pdf')) as pdf:
        fig, axs = plt.subplots(2, 4, figsize=(18, 8.5))
        for ci, (ax, (tracks, r)) in enumerate(zip(axs.flat, zip(all_tracks, results))):
            rows = r['rows']; w = rows[:, 5]
            hb = rows[:, 6] > 0; wd = rows[:, 9] >= LOGG_WD
            tau = np.sum([p * tracks[k]['age'][-1] for k, p in zip(r['blue'], r['ptrack'])])
            log(f'  comp{ci}: {w[hb].sum():.3f} | {w[~hb & ~wd].sum():.3f} | {w[wd].sum():.4f};  '
                f'{w[rows[:, 8] > 4].sum():.3f} | {w[rows[:, 8] > np.log10(2e4)].sum():.3f};  {tau:.0f} Myr')
            bins = np.linspace(3.5, 5.3, 73)
            ax.hist(rows[:, 8], bins=bins, weights=w, color='C0', label='new: time-weighted')
            old = np.loadtxt(os.path.join(HERE, f'isoc_comp{ci}_resamp.dat'))
            ax.hist(old[:, 6], bins=bins, weights=np.full(len(old), 1 / len(old)), histtype='step', color='C3',
                    label='old resamp (per point, all ages)')
            ax.set_xlabel('log Teff'); ax.set_ylabel('fraction'); ax.set_title(f'[Fe/H]={r["feh"]:+.2f}', fontsize=9)
            ax.legend(fontsize=7)
        fig.suptitle('Distribution of blue-HB stars in Teff')
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
        # cumulative weight along each track = cumulative time / duration
        fig, axs = plt.subplots(2, 4, figsize=(18, 8.5))
        for ax, (tracks, r) in zip(axs.flat, zip(all_tracks, results)):
            rows = r['rows']
            for k in r['blue']:
                m = rows[:, 0] == k + 1
                cw = np.cumsum(rows[m, 5]) / rows[m, 5].sum()
                ax.plot(rows[m, 3] / tracks[k]['age'][-1], cw, lw=0.8)
            ax.plot([0, 1], [0, 1], 'k:', lw=0.8)
            ax.set_xlabel('age / track duration'); ax.set_ylabel('cumulative weight along track')
            ax.set_title(f'[Fe/H]={r["feh"]:+.2f} (on the diagonal = weight follows time)', fontsize=9)
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    open(os.path.join(VAL, 'report.txt'), 'w').write('\n'.join(rep) + '\n')
    print(f'\nvalidation in {VAL}')


if __name__ == '__main__':
    tracks = load_tracks()
    assert sum(len(t) for t in tracks) == 136
    res = build(tracks)
    write(res)
    validate(tracks, res)
