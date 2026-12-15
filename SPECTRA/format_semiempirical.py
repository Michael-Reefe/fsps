#!/usr/bin/env python
"""
Build the semi-empirical FSPS stellar library (spec_type 'semiemp', SPECTRA/SEMIEMP/):
MILES/sMILES (a/Fe=0) 3540-7400 A, NGSL below 3540 A, IRTF ext + std 7400-24500 A, each
interpolated onto the native BT-Settl (logT, logg, Z) grid; Husser+13 PHOENIX-ACES (a/Fe=0) at the
IRTF resolution from 2.45 to 5.5 um; BT-Settl a/Fe=0 fills the parameter-space and wavelength gaps. The work is done by the `semilib` package; this
script runs its stages in order.

    cd fsps_dev/SPECTRA
    python format_semiempirical.py all              # every stage
    python format_semiempirical.py interp build     # selected stages, in the order given

Stages (inputs from ~/Dropbox/Astrophysics/stellar_templates/; caches in
~/.cache/fsps_semiempirical/; outputs in SEMIEMP/, reports in SEMIEMP/validation/):
  xmatch     star catalogue: positions (Sesame), friends-of-friends cross-match, adopted
             Teff/logg/[Fe/H] (MILES > sMILES > NGSL > Koleva12 > Cesetti13 > PASTEL)
             -> spectra.csv, stars.csv                              [needs network on first run]
  ngslcheck  NGSL extinction / air-vacuum checks vs MILES -> validation/ngsl_checks.*
  prep       read, vacuum, deredden (NGSL with MILES-fitted E(B-V)), NGSL wavelength
             correction, units -> cached per-star spectra; prep_summary.csv
  resolution prints the adopted sigma(lambda) (the measurements behind it are in
             validation/resolution_report.txt; they are not re-run here)
  alpha      Husser response cache + alpha_star fit for every sMILES star (closure test)
             -> validation/alpha_smiles_fit.csv, alpha_closure.*
  interp     adopted alpha table, per-segment stacks at a/Fe=0 (classes I, and II < 4500 K, excluded), robust local-linear
             interpolation onto BT nodes -> stacks/nodes_{ngsl,miles,irtfx,irtf}.npz
  loo        (optional, slow) leave-one-out per segment -> validation/loo_{seg}.csv, loo.txt
  build      Husser IR cache (PHOENIX-ACES HiRes a/Fe=0, 2.3-5.5 um, sigma 60 km/s; files listed in
             husser_ir_urls.txt), splice at each node (Husser beyond IRTF to 5.5 um), bolometric
             normalisation, FSPS files ->
             semiemp_z*.spectra.bin, semiemp.lambda/.res, logt.dat, logg.dat, zlegend.dat
  validate   coverage, sources, SEDs, Lick indices vs stock FSPS-MILES and BT -> validation/
ULLYSES (semilib/ullyses.py; UV line spectra of LMC/SMC O/B stars for the hot-star grids and the main grid):
  ullxmatch  ULLYSES targets x Bestenlehner+25 parameters (else Roman-Duval+25 literature Teff/logg), host, vsini,
             products per segment -> ullyses_stars.csv
  ullchecks  wavelength medium/frame (ISM lines), stellar RV, extinction, N(HI), FUSE H2 -> validation/ullyses_checks.*
  ullprep    rest frame, ISM/Ly-alpha/H2 masks, approx. dereddening, alpha (identity > 10 kK), resolution,
             warp onto the model continuum -> ~/.cache/fsps_semiempirical/ullyses/stack_*.npz
  ullnodes   local-linear interpolation at the PoWR, Leitherer, Brown and main-grid nodes
  ullinject  PoWR/Leitherer broadened by the population rotation kernel (all nodes, all Z), ULLYSES lines spliced
             on -> Hot_spectra/<lib>/ULLYSES/ (FSPS: HOT_ULLYSES=1; Brown copied unchanged);
             main library updated in place from its pristine copy (run after build + gzip)
  ullvalidate coverage, overlays (ULLYSES over theory), stars, wind-line indices, leave-one-out -> validation/ullyses_*

Run with the jwst_env2 python (numpy/scipy/pandas/astropy/matplotlib).
"""
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(HERE, 'SEMIEMP')
VAL = os.path.join(OUT, 'validation')


def st_xmatch():
    from semilib import catalog
    catalog.build_catalogue()


def st_ngslcheck():
    from semilib import check_ngsl
    check_ngsl.main()


def st_prep():
    from semilib import prep
    prep.run()


def st_resolution():
    from semilib import resolution as R
    print('adopted resolution (lo, hi, kind, value):')
    for row in R.ADOPTED:
        print('   ', row)
    w = np.array([2500., 3300., 5000., 7000., 9000., 15000., 22000.])
    print('sigma [km/s] at', w, '->', np.round(R.sigma_kms(w), 1))


def st_alpha():
    from semilib import alpha
    alpha.build_response_cache()
    alpha.run_stage()


def st_interp():
    from semilib import interp as I
    stars = pd.read_csv(os.path.join(OUT, 'stars.csv')).set_index('group')
    fit = pd.read_csv(os.path.join(VAL, 'alpha_smiles_fit.csv')).set_index('group')
    at = I.alpha_table(stars, fit)
    at.to_csv(os.path.join(OUT, 'alpha_adopted.csv'))
    print(at['alpha_src'].value_counts().to_string())
    I.build_stacks(at)
    for name, *_ in I.SEGS:
        I.run_nodes(name)


def st_loo():
    from semilib import interp as I
    lines = []
    for name, *_ in I.SEGS:
        d = I.leave_one_out(name)
        d.to_csv(os.path.join(VAL, f'loo_{name}.csv'), index=False)
        c = d[d['covered']]
        lines.append(f'{name:6s}: {len(c)}/{len(d)} stars predicted; rms median {c["rms"].median():.2f}%, '
                     f'84th pct {c["rms"].quantile(0.84):.2f}%')
        print(lines[-1], flush=True)
    open(os.path.join(VAL, 'loo.txt'), 'w').write('\n'.join(lines) + '\n')


def st_build():
    from semilib import splice
    splice.build()


def st_validate():
    from semilib import validate
    validate.run()


def st_ullxmatch():
    from semilib import ullyses as U
    U.build_catalogue()


def st_ullchecks():
    from semilib import ullyses as U
    U.checks()


def st_ullprep():
    from semilib import ullyses as U
    U.prep()


def st_ullnodes():
    from semilib import ullyses as U
    for g in ('powr', 'brown', 'main'):              # Leitherer2010 left the FSPS hot-star chain 2026-12-15
        U.run_nodes(g)


def st_ullinject():
    from semilib import ullyses as U
    for g in ('powr', 'brown'):
        U.inject_hot(g)
    U.update_main()


def st_ullvalidate():
    from semilib import ullyses as U
    U.validate()


STAGES = dict(xmatch=st_xmatch, ngslcheck=st_ngslcheck, prep=st_prep, resolution=st_resolution,
              alpha=st_alpha, interp=st_interp, loo=st_loo, build=st_build, validate=st_validate,
              ullxmatch=st_ullxmatch, ullchecks=st_ullchecks, ullprep=st_ullprep, ullnodes=st_ullnodes,
              ullinject=st_ullinject, ullvalidate=st_ullvalidate)
ALL = ['xmatch', 'ngslcheck', 'prep', 'resolution', 'alpha', 'interp', 'build', 'validate',
       'ullxmatch', 'ullchecks', 'ullprep', 'ullnodes', 'ullinject', 'ullvalidate']

if __name__ == '__main__':
    args = sys.argv[1:] or ['--help']
    if args[0] in ('-h', '--help'):
        print(__doc__)
        sys.exit(0)
    todo = ALL if args == ['all'] else args
    bad = [s for s in todo if s not in STAGES]
    if bad:
        sys.exit(f'unknown stage(s) {bad}; choose from {list(STAGES)} or "all"')
    os.makedirs(VAL, exist_ok=True)
    for s in todo:
        t0 = time.time()
        print(f'=== {s} ===', flush=True)
        STAGES[s]()
        print(f'=== {s} done in {time.time() - t0:.0f} s ===', flush=True)
