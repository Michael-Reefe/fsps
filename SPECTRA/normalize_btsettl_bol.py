#!/usr/bin/env python
"""
Bolometric normalisation of the BT-Settl library on the (former BaSeL) logt/logg grid
(SPECTRA/BT-Settl/btsettl_z*.spectra.bin.gz, written by format_btsettl.ipynb).

FSPS (getspec.f90) turns library flux into luminosity with r^2 = L / (4 pi sigma T^4), so each
node must satisfy  int f_nu dnu = sigma T^4 / (4 pi)  in the library units (Harvard flux,
F_nu / 4 pi; see format_btsettl.ipynb). The BT-Settl/PHOENIX spherical models quote the flux
at a radius larger than the one that defines Teff (diluted flux), so without this step giants
enter FSPS too faint (15-35% at logg 1-0 for the native models; more at the lowest-logg nodes of
the interpolated grid) and SSPs lose 5-15% of L_bol. This is step (B) of the rebuilt library
(format_btsettl_husser_alpha0.py on the semiempirical branch).

Each node with a spectrum is multiplied by  sigma T^4 / (4 pi int f_nu dnu);  the grid, the
wavelengths and the spectral shapes are unchanged. Re-running is harmless (factors become 1).

    python normalize_btsettl_bol.py
"""
import os
import gzip
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'BT-Settl')
C_ANG = 299792458e10
SIGMA_SB = 5.670374e-5


def main():
    w = np.loadtxt(os.path.join(D, 'btsettl.lambda'))
    lt = np.loadtxt(os.path.join(D, 'logt.dat'))
    lg = np.loadtxt(os.path.join(D, 'logg.dat'))
    nu = C_ANG / w
    w5000 = np.argmin(np.abs(w - 5000.))
    target = SIGMA_SB * 10 ** (4 * lt) / (4 * np.pi)          # per logt node
    for z in np.loadtxt(os.path.join(D, 'zlegend.dat'), ndmin=1):
        fn = os.path.join(D, f'btsettl_z{z:.4f}.spectra.bin.gz')
        with gzip.open(fn, 'rb') as f:
            # Fortran order (nspec, ndim_logt, ndim_logg) -> C array (logg, logt, wave)
            cube = np.frombuffer(f.read(), dtype=np.float32).reshape(len(lg), len(lt), len(w)).astype(np.float64)
        have = cube[:, :, w5000] > 1e-30
        bol = -np.trapz(cube, nu, axis=2)                     # (logg, logt)
        fac = np.ones_like(bol)
        fac[have] = (target[None, :] * np.ones_like(bol))[have] / bol[have]
        cube *= fac[:, :, None]
        tmp = fn + '.tmp'
        with gzip.open(tmp, 'wb') as f:
            f.write(cube.astype(np.float32).tobytes())
        os.replace(tmp, fn)
        p = np.percentile(fac[have], [0, 5, 50, 95, 100])
        print(f'Z={z:.4f}: {have.sum()} nodes, factor min/5/50/95/max = ' + ' '.join(f'{x:.3f}' for x in p),
              flush=True)


if __name__ == '__main__':
    main()
