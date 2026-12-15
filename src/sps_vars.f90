MODULE SPS_VARS

  ! module to set up most arrays and variables

  IMPLICIT NONE
  SAVE

!-------set the spectral library------!
!NB: semiempirical-branch default is the semi-empirical library (SEMIEMP=1:
!MILES/sMILES + NGSL + IRTF spliced onto BT-Settl, [a/Fe]=0; built by
!SPECTRA/format_semiempirical.py). SEMIEMP and BTSETTL are last in the #if
!chain below, so -DC3K_LR=1 or -DMILES=1 override them; -DSEMIEMP=0 selects
!pure BT-Settl (BTSETTL=1)
#ifndef C3K_LR
#define C3K_LR 0
#endif

#ifndef C3K_HR
#define C3K_HR 0
#endif

#ifndef MILES
#define MILES 0
#endif

#ifndef SEMIEMP
#define SEMIEMP 1
#endif

#ifndef BTSETTL
#define BTSETTL 1
#endif

!-------set the hot spectral libraries------!
#ifndef WMBASIC
#define WMBASIC 0
#endif 

#ifndef TLUSTYOB 
#define TLUSTYOB 0
#endif

!note: the plan with this one is to have it enable
!BOTH the O/B library and the Wolf-Rayet library 
!from PoWR
#ifndef POWR
#define POWR 0
#endif

!Thomas Brown et al. 1996 models (TLUSTY)
! + Claus Leitherer et al. 2010 models (WM-Basic)
#ifndef BROWN
#define BROWN 1
#endif

!Claus Leitherer et al. 2010 models (WM-Basic)
#ifndef LEITH
#define LEITH 0
#endif

!enables marginalizing over the logg axis of the
!Rauch 2003 post-AGB spectra, which FSPS by default
!uses an average spectrum for (I think?)
#ifndef IPAGB_LOGG
#define IPAGB_LOGG 1
#endif

!------set the isochrone library------!
#ifndef MIST
#define MIST 1
#endif

!------choose which MIST isochrone grid is used (only with MIST=1)------!
! MIST_STOCK=1: the original MIST v1.2 isochrones distributed with stock FSPS
!   (ISOCHRONES/MIST_v1.2/isoc_z{m,p}X.XX.dat; 12 [Fe/H] from -2.5 to +0.5,
!   Z_sun=0.0142, [a/Fe]=0 only, so nafe=1 regardless of AFE_FLAG)
! MIST_STOCK=0: the newer upstream MIST grid
!   (ISOCHRONES/MIST/isoc_feh_*_afe_*_vvcrit0.4_full.dat; 13 [Fe/H],
!   Z_sun=0.0185, 5 [a/Fe] when AFE_FLAG=1)
#ifndef MIST_STOCK
#define MIST_STOCK 1
#endif

!------choose theoretical or ULLYSES-augmented hot-star grids------!
! HOT_ULLYSES=1: PoWR and Brown1996 spectra are read from
!   SPECTRA/Hot_spectra/<lib>/ULLYSES/ (empirical ULLYSES UV line spectra of LMC/SMC
!   O/B stars at the nodes they cover, on the grids' own continua; see
!   SPECTRA/semilib/ullyses.py); HOT_ULLYSES=0: the purely theoretical grids
#ifndef HOT_ULLYSES
#define HOT_ULLYSES 1
#endif

!------Leitherer2010 is not part of the hot-star chain (removed 2026-12-15)------!
! With hot_spec_type 'brown' the chain is PoWR -> Brown/TLUSTY -> main library -> nearest Brown.
! Leitherer2010 (WM-Basic, natively ~0.8 A in the FUV, broader than the R=6500 of semiemp.res below
! 1680 A) is no longer read; it remains available only as a stand-alone hot grid (LEITH=1).

#ifndef PADOVA
#define PADOVA 0
#endif

#ifndef PARSEC
#define PARSEC 0
#endif

#ifndef BASTI
#define BASTI 0
#endif

#ifndef GENEVA
#define GENEVA 0
#endif

#ifndef GENEVAR
#define GENEVAR 0
#endif

!note that in the case of BPASS the SSPs are already pre-computed
!so the spectral library, IMF, etc. is fixed in this case.
#ifndef BPASS
#define BPASS 0
#endif

!------use alpha-enhanced models------!
! note: setting this flag=1 requires lots of memory
! check with a developer before attempting to use this feature
#ifndef AFE_FLAG
#define AFE_FLAG 0
#endif
  
!------set the dust emission model------!
#ifndef DL07
#define DL07 1
#endif

#ifndef THEMIS
#define THEMIS 0
#endif

  !--------------------------------------------------------------!
  !--------------------------------------------------------------!

  !note that "SP" actually means double precision; this is a hack
  !to turn the nr routines into DP
  INTEGER, PARAMETER :: SP = KIND(1.d0)

  !------Common parameters that may be altered by the user-------!

  !setup cosmology (WMAP7).  Used only for z(t) relation.
  REAL(SP) :: om0=0.27, ol0=0.73, H0=72.

  !controls the level of output
  !0 = minimal output to screen.
  !1 = lots of output to screen.  useful for debugging.
  INTEGER, PARAMETER :: verbose=0

  !flag specifying TP-AGB normalization scheme
  !0 = default Padova 2007 isochrones
  !1 = Conroy & Gunn 2010 normalization
  !2 = Villaume, Conroy, Johnson 2015 normalization
  INTEGER :: tpagb_norm_type=2

  !turn-on time for BHB and SBS phases, time is in log(yrs)
  REAL(SP), PARAMETER :: bhb_sbs_time=9.5

  !turn on/off convolution of SSP with P(Z) (pz_convol.f90)
  !NB: pz_convol.f90 has not been tested in some time, use with caution
  INTEGER :: pzcon=0

  !the factor by which we increase the time array
  !this should no longer need to be set to anything other than 1
  INTEGER, PARAMETER :: time_res_incr=1

  !whether to interpolate the SSPs in logt (0) or t (1)
  integer :: interpolation_type = 0

  !The log of the minimum age to use when computing CSPs.  The spectrum for
  !this age is taken from the youngest available SSP.  Should be less than ~3
  real(SP) :: tiny_logt = 0.0

  !Use Aringer et al. (2009) Carbon star library if set
  !otherwise use Lancon & Wood (2002) empirical spectra
  INTEGER, PARAMETER :: cstar_aringer=1

  !Use Lancon & Wood (2002) empirical library for TP-AGB
  !stars if this is turned on; else use main grid
  !modhb: kept at 1 to preserve pre-merge behaviour (upstream default is 0)
  INTEGER :: use_lw_tpagb=1
  
  !turn on/off computation of light-weighted stellar ages
  !NB: currently only works with sfh=1,4 options
  INTEGER :: compute_light_ages=0

  !turn on/off the Draine & Li 2007 dust emission model
  INTEGER :: add_dust_emission=1

  !turn on/off the Nenkova et al. 2008 AGN torus dust model
  INTEGER :: add_agn_dust=1

  !turn on/off the AGB circumstellar dust model
  !see Villaume et al. (2014) for details
  INTEGER :: add_agb_dust_model=1

  !turn on/off the WR spectral library
  !if off (0), will use the main default library instead
  INTEGER :: use_wr_spectra=1

  !Use Eldridge 2017 WMBasic library for stars hotter than 25,000 K
  !or this value, whichever is larger
  REAL(SP) :: logt_wmb_hot = 0.0
  REAL(SP) :: logg_wmb_hot = -3.0

  !turn on/off a Cloudy-based nebular emission model (cont+lines)
  !if set to 2, then the nebular emission lines are added at the SSP
  !level, which may be useful if the nebular parameters are fixed
  INTEGER :: add_neb_emission=0
  !turn on/off the nebular continuum component (automatically
  !turned off if the above is set to 0)
  INTEGER  :: add_neb_continuum=1
  !include dust in the Cloudy tables or not
  INTEGER :: cloudy_dust=0

  !turn on/off IGM absorption a la Madau (1995)
  INTEGER :: add_igm_absorption=0

  !turn on/off the X-ray binary (ULX) model from Garofali et al. (in prep)
  INTEGER :: add_xrb_emission=0

  !turn on/off the addition of stellar remnants to the
  !computation of stellar masses
  INTEGER :: add_stellar_remnants=1

  !if set, use a simpler, algorithm to smooth
  !the spectra.  Accurate to ~0.1% and somewhat faster than the
  !correct approach.  NB: one should be careful when choosing
  !to run the slow version, as the accuracy depends on the min/max
  !wavelength parameters.  Contact me if you are intersted in this feature.
  INTEGER :: smoothspec_fast=1

  !if set, smooth the spectrum in velocity space, otherwise
  !smooth in Angstrom space (in all cases the width of the
  !kernel is a sigma, not FWHM)
  INTEGER :: smooth_velocity=1

  !if set, smooth the SSPs within ssp_gen by an instrumental
  !LSF that is specified in data/lsf.dat
  INTEGER :: smooth_lsf=0

  !set attenuation-law for the diffuse ISM
  !0 = power-law attenuation.  See dust_index variable below
  !1 = MW extinction law, parameterized by Cardelli et al. 1989,
  !    with a UV bump strength parameterized by uvb (see params below)
  !2 = Calzetti attenuation law
  !3 = Witt & Gordon 2000 attenuation curve models
  !4 = Kriek & Conroy (2013) attenuation model
  !5 = Gordon et al. (2003) SMC bar extinction
  !6 = Reddy et al. (2015) attenuation
  INTEGER :: dust_type=0

  !IMF definition
  !0 = Salpeter (parameters defined above)
  !1 = Chabrier 2003 (parameters defined above)
  !2 = Kroupa 2001 (three slopes must be specified in imf_alpha)
  !3 = van Dokkum 2008 (parameter must be specified in imf_vdmc)
  !4 = Dave 2008 (parameter specified in imf_mdave)
  !5 = user-defined piece-wise power-law, specified in imf.dat
  INTEGER :: imf_type=2

  !flag specifying zero-point of magnitudes
  !0 = AB system
  !1 = Vega system
  INTEGER  :: compute_vega_mags=0

  !output wavelengths in air (rather than vac) if set to 1
  INTEGER :: vactoair_flag=0

  !flag indicating whether or not the output colors
  !will be redshifted to the age of the Universe corresponding
  !to the age of the SSP or CSP
  !(only works when using compsp.f90 to compute mags)
  !0 = colors redshifted to a fixed redshift, specified in parameter set
  !1 = colors redshifted according to the age of the SSP or CSP
  INTEGER :: redshift_colors=0

  !flag indicating whether to use the Mdot tabulated in the isochrone
  !files (if available) for the AGB dust model.  Note: only use this
  !feature with isochrone files that include Mdot (e.g., MIST)
  INTEGER :: use_isoc_mdot=0

  !flag indicating if the Gaussians used for implementing
  !nebular emission lines should be set up on initialization
  INTEGER :: setup_nebular_gaussians=0

  !Minimum width of Gaussian kernels for initial nebular line widths,
  !in units of pix/HWHM. Make larger for better sampling of the line.
  REAL(SP) :: nebular_smooth_factor=1.

  !flag to include emission lines in the spectrum
  !if not set, the line luminosities are still computed
  INTEGER :: nebemlineinspec=1

  !------------Pre-compiler defintions------------!

  !flag indicating type of isochrones to use
  !and number of metallicities in the set
  !MIST grid selection (see MIST_STOCK above); used by sps_setup
#if (MIST_STOCK)
  INTEGER, PARAMETER :: mist_stock = 1
  CHARACTER(9), PARAMETER :: mist_dir = 'MIST_v1.2'
#else
  INTEGER, PARAMETER :: mist_stock = 0
  CHARACTER(4), PARAMETER :: mist_dir = 'MIST'
#endif
  !hot-star grid sub-directory (see HOT_ULLYSES above); used by sps_setup
#if (HOT_ULLYSES)
  CHARACTER(LEN=*), PARAMETER :: hot_sub = 'ULLYSES/'
#else
  CHARACTER(LEN=*), PARAMETER :: hot_sub = ''
#endif

#if (BASTI)
  REAL(SP), PARAMETER :: zsol = 0.020
  CHARACTER(4), PARAMETER :: isoc_type = 'bsti'
  INTEGER, PARAMETER :: nt=94
  INTEGER, PARAMETER :: nz=10
  INTEGER, PARAMETER :: nafe=1
#elif (GENEVA)
  REAL(SP), PARAMETER :: zsol = 0.020
  CHARACTER(4), PARAMETER :: isoc_type = 'gnva'
  INTEGER, PARAMETER :: nt=51
  INTEGER, PARAMETER :: nz=5
  INTEGER, PARAMETER :: nafe=1
#elif (GENEVAR)
  REAL(SP), PARAMETER :: zsol = 0.0140
  CHARACTER(4), PARAMETER :: isoc_type = 'gnvr'
  INTEGER, PARAMETER :: nt=85
  INTEGER, PARAMETER :: nz=4
  INTEGER, PARAMETER :: nafe=1
#elif (MIST)
  CHARACTER(4), PARAMETER :: isoc_type = 'mist'
  INTEGER, PARAMETER :: nt=107
#if (MIST_STOCK)
  !original MIST v1.2 ([a/Fe]=0 only)
  REAL(SP), PARAMETER :: zsol = 0.0142
  INTEGER, PARAMETER :: nz=12
  INTEGER, PARAMETER :: nafe=1
#else
  !newer upstream MIST grid
  REAL(SP), PARAMETER :: zsol = 0.0185
  INTEGER, PARAMETER :: nz=13
#if (AFE_FLAG)
  INTEGER, PARAMETER :: nafe=5
#else
  INTEGER, PARAMETER :: nafe=1
#endif
#endif
#elif (PARSEC)
  REAL(SP), PARAMETER :: zsol = 0.01524
  CHARACTER(4), PARAMETER :: isoc_type = 'prsc'
  INTEGER, PARAMETER :: nt=93
  INTEGER, PARAMETER :: nz=15
  INTEGER, PARAMETER :: nafe=1
#elif (PADOVA)
  REAL(SP), PARAMETER :: zsol = 0.019
  CHARACTER(4), PARAMETER :: isoc_type = 'pdva'
  INTEGER, PARAMETER :: nt=94
  INTEGER, PARAMETER :: nz=22
  INTEGER, PARAMETER :: nafe=1
#elif (BPASS)
  REAL(SP), PARAMETER :: zsol = 0.020
  CHARACTER(4), PARAMETER :: isoc_type = 'bpss'
  INTEGER, PARAMETER :: nt=43
  INTEGER, PARAMETER :: nz=12
  INTEGER, PARAMETER :: nafe=1
#endif

  !DRO3 blue-HB point sets (Dorman, Rood & O'Connell 1993 tracks in steady
  !state; see ISOCHRONES/DRO3/format_dro3_steady.py), used with fbhb>0
  REAL(SP), PARAMETER :: zsol_dro=0.0169
  INTEGER, PARAMETER :: nm_dro=2500   !max points per composition
  INTEGER, PARAMETER :: nz_dro=8

  !flag indicating type of spectral library to use
  !and number of elements per stellar spectrum
#if (BPASS)
  REAL(SP), PARAMETER :: zsol_spec = 0.020
  CHARACTER(5), PARAMETER :: spec_type = 'bpass'
  INTEGER, PARAMETER :: ndim_logt=1, ndim_logg=1  ! There's no spec lib so let's not waste memory
  INTEGER, PARAMETER :: nzinit=1
  INTEGER, PARAMETER :: nspec_lib=15000
  INTEGER, PARAMETER :: nafeinit=1
  CHARACTER(4), DIMENSION(nafeinit), PARAMETER :: afe_str=''
  CHARACTER(2), DIMENSION(nafeinit), PARAMETER :: afe_str_iso=''
  REAL(SP), DIMENSION(nafeinit), PARAMETER     :: afe_val=0.0
  INTEGER, PARAMETER :: afe_sol_indx=1
#else
#if (MILES)
  REAL(SP), PARAMETER :: zsol_spec = 0.019
  CHARACTER(5), PARAMETER :: spec_type = 'miles'
  INTEGER, PARAMETER :: ndim_logt=68, ndim_logg=19
  INTEGER, PARAMETER :: nzinit=5
  INTEGER, PARAMETER :: nspec_lib=5994
  INTEGER, PARAMETER :: nafeinit=1
  CHARACTER(4), DIMENSION(nafeinit), PARAMETER :: afe_str=''
  CHARACTER(2), DIMENSION(nafeinit), PARAMETER :: afe_str_iso='p0'
  REAL(SP), DIMENSION(nafeinit), PARAMETER     :: afe_val=0.0
  INTEGER, PARAMETER :: afe_sol_indx=1
#elif (C3K_LR)
  REAL(SP), PARAMETER     :: zsol_spec = 0.0185
  CHARACTER(7), PARAMETER :: spec_type = 'c3k_lr'
  INTEGER, PARAMETER      :: ndim_logt=80, ndim_logg=14
  INTEGER, PARAMETER      :: nzinit=13
  INTEGER, PARAMETER      :: nspec_lib=1936
#if (AFE_FLAG)
  ! the assumption here is that the iso and spec afe
  ! grids are identical
  INTEGER, PARAMETER :: nafeinit=5
  CHARACTER(2), DIMENSION(nafeinit), PARAMETER :: &
       afe_str_iso=(/'m2','p0','p2','p4','p6'/)
  CHARACTER(4), DIMENSION(nafeinit), PARAMETER :: &
       afe_str=(/'-0.2','+0.0','+0.2','+0.4','+0.6'/)
  REAL(SP), DIMENSION(nafeinit), PARAMETER     :: &
       afe_val=(/-0.2,0.0,0.2,0.4,0.6/)
  INTEGER, PARAMETER :: afe_sol_indx=2
#else
  INTEGER, PARAMETER :: nafeinit=1
  CHARACTER(2), DIMENSION(nafeinit), PARAMETER :: afe_str_iso='p0'
  CHARACTER(4), DIMENSION(nafeinit), PARAMETER :: afe_str='+0.0'
  REAL(SP), DIMENSION(nafeinit), PARAMETER     :: afe_val=0.0
  INTEGER, PARAMETER :: afe_sol_indx=1
#endif  
#elif (C3K_HR)
  REAL(SP), PARAMETER :: zsol_spec = 0.0185
  CHARACTER(7), PARAMETER :: spec_type = 'c3k_hr'
  INTEGER, PARAMETER      :: ndim_logt=80, ndim_logg=14
  INTEGER, PARAMETER :: nzinit=13
  INTEGER, PARAMETER :: nspec_lib=10992
#if (AFE_FLAG)
  INTEGER, PARAMETER :: nafeinit=5
  CHARACTER(2), DIMENSION(nafeinit), PARAMETER :: &
       afe_str_iso=(/'m2','p0','p2','p4','p6'/)
  CHARACTER(4), DIMENSION(nafeinit), PARAMETER :: &
       afe_str=(/'-0.2','+0.0','+0.2','+0.4','+0.6'/)
  REAL(SP), DIMENSION(nafeinit), PARAMETER     :: &
       afe_val=(/-0.2,0.0,0.2,0.4,0.6/)
  INTEGER, PARAMETER :: afe_sol_indx=2
#else
  INTEGER, PARAMETER :: nafeinit=1
  CHARACTER(2), DIMENSION(nafeinit), PARAMETER :: afe_str_iso='p0'
  CHARACTER(4), DIMENSION(nafeinit), PARAMETER :: afe_str='+0.0'
  REAL(SP), DIMENSION(nafeinit), PARAMETER     :: afe_val=0.0
  INTEGER, PARAMETER :: afe_sol_indx=1
#endif
#elif (SEMIEMP)
  REAL(SP), PARAMETER :: zsol_spec = 0.0134
  CHARACTER(7), PARAMETER :: spec_type = 'semiemp'
  !semi-empirical library on the native BT-Settl (log Teff, logg) grid:
  !NGSL (<3540 A), MILES/sMILES (3540-7400 A) and IRTF (>7400 A) interpolated
  !onto the BT-Settl nodes and spliced onto BT-Settl, all at [a/Fe]=0; read
  !from SPECTRA/SEMIEMP/ (written by SPECTRA/format_semiempirical.py)
  INTEGER, PARAMETER :: ndim_logt=158, ndim_logg=14
  INTEGER, PARAMETER :: nzinit=7
  INTEGER, PARAMETER :: nspec_lib=28728
  INTEGER, PARAMETER :: nafeinit=1
  CHARACTER(4), DIMENSION(nafeinit), PARAMETER :: afe_str='+0.0'
#if (AFE_FLAG && MIST && !MIST_STOCK)
  !AFE_FLAG=1: alpha-enhanced MIST isochrones (nafe=5) are paired with these
  ![a/Fe]=0 spectra (the nafe>1, nafeinit=1 branch in sps_setup). The
  !isochrone file tags and the [a/Fe] values used for interpolation
  !(ztinterp/zfinterp) therefore follow the isochrone grid (nafe), not nafeinit.
  CHARACTER(2), DIMENSION(nafe), PARAMETER :: &
       afe_str_iso=(/'m2','p0','p2','p4','p6'/)
  REAL(SP), DIMENSION(nafe), PARAMETER     :: &
       afe_val=(/-0.2,0.0,0.2,0.4,0.6/)
  INTEGER, PARAMETER :: afe_sol_indx=2
#else
  CHARACTER(2), DIMENSION(nafeinit), PARAMETER :: afe_str_iso='p0'
  REAL(SP), DIMENSION(nafeinit), PARAMETER     :: afe_val=0.0
  INTEGER, PARAMETER :: afe_sol_indx=1
#endif
#elif (BTSETTL)
  REAL(SP), PARAMETER :: zsol_spec = 0.0134
  CHARACTER(7), PARAMETER :: spec_type = 'btsettl'
  !BT-Settl is stored on its native (log Teff, logg) grid (union over
  !metallicity of the model Teff and logg values; empty nodes are zero),
  !read from SPECTRA/BT-Settl/logt.dat and logg.dat
  !(written by SPECTRA/format_btsettl_husser_alpha0.py)
  INTEGER, PARAMETER :: ndim_logt=158, ndim_logg=14
  INTEGER, PARAMETER :: nzinit=7
  INTEGER, PARAMETER :: nspec_lib=31153
  !BT-Settl (and all of the hot-star libraries) are [a/Fe]=0 only;
  !alpha variations are handled with response functions when fitting.
  INTEGER, PARAMETER :: nafeinit=1
  CHARACTER(4), DIMENSION(nafeinit), PARAMETER :: afe_str='+0.0'
#if (AFE_FLAG && MIST && !MIST_STOCK)
  !AFE_FLAG=1: alpha-enhanced MIST isochrones (nafe=5) are paired with these
  ![a/Fe]=0 spectra (the nafe>1, nafeinit=1 branch in sps_setup). The
  !isochrone file tags and the [a/Fe] values used for interpolation
  !(ztinterp/zfinterp) therefore follow the isochrone grid (nafe), not nafeinit.
  CHARACTER(2), DIMENSION(nafe), PARAMETER :: &
       afe_str_iso=(/'m2','p0','p2','p4','p6'/)
  REAL(SP), DIMENSION(nafe), PARAMETER     :: &
       afe_val=(/-0.2,0.0,0.2,0.4,0.6/)
  INTEGER, PARAMETER :: afe_sol_indx=2
#else
  CHARACTER(2), DIMENSION(nafeinit), PARAMETER :: afe_str_iso='p0'
  REAL(SP), DIMENSION(nafeinit), PARAMETER     :: afe_val=0.0
  INTEGER, PARAMETER :: afe_sol_indx=1
#endif
#endif
#endif


  !---------Dimensions of various arrays----------!

  !You must change the number of bands here if
  !filters are added to allfilters.dat
  INTEGER, PARAMETER :: nbands=159
  !number of indices defined in allindices.dat
  INTEGER, PARAMETER :: nindx=30

  !The following parameters should never be changed
  !unless you are changing the libraries

  !max dimension of array for each isochrone
  INTEGER, PARAMETER :: nm=5000
  !max number of lines to read in
  INTEGER, PARAMETER ::  nlines=1000000
  !max number of lines in tabulated SFH, LSF
  INTEGER, PARAMETER :: ntabmax=20000
  !dimensions of BaSeL library
  !INTEGER, PARAMETER :: ndim_logt=80, ndim_logg=14
  !number of O-rich, C-rich AGB spectra (and Aringer C-rich spec)
  INTEGER, PARAMETER :: n_agb_o=9, n_agb_c=5, n_agb_car=9
  !number of post-AGB spectra
#if (IPAGB_LOGG)
  INTEGER, PARAMETER :: ndim_pagb_logt=15, ndim_pagb_logg=4
  INTEGER, PARAMETER :: pagb_do_logg=1
#else
  INTEGER, PARAMETER :: ndim_pagb_logt=15, ndim_pagb_logg=1
  INTEGER, PARAMETER :: pagb_do_logg=0
#endif
  !number of WR spectra
#if (POWR)
  INTEGER, PARAMETER :: ndim_wr=14, nlamwr=28728, nzwr=4
#elif (BROWN)
  INTEGER, PARAMETER :: ndim_wr=14, nlamwr=28728, nzwr=4
#else
  INTEGER, PARAMETER :: ndim_wr=12, nlamwr=1963, nzwr=5
#endif

  !dimensions of hot stellar grid (WMBasic, TLUSTY OSTAR/BSTAR, PoWR, or Brown)
#if (WMBASIC)
  INTEGER, PARAMETER :: ndim_wmb_logt=11,ndim_wmb_logg=3
  INTEGER, PARAMETER :: nzwmb=12, nspec_wmb=5508
  CHARACTER(7), PARAMETER :: hot_spec_type = 'wmbasic'
#elif (TLUSTYOB)
  INTEGER, PARAMETER :: ndim_wmb_logt=26,ndim_wmb_logg=13
  INTEGER, PARAMETER :: nzwmb=6, nspec_wmb=5547
  CHARACTER(8), PARAMETER :: hot_spec_type = 'tlustyob'
#elif (POWR)
  INTEGER, PARAMETER :: ndim_wmb_logt=47,ndim_wmb_logg=13
  INTEGER, PARAMETER :: nzwmb=4, nspec_wmb=28728
  CHARACTER(4), PARAMETER :: hot_spec_type = 'powr'
#elif (BROWN)
  INTEGER, PARAMETER :: ndim_wmb_logt=47,ndim_wmb_logg=27
  !Brown/TLUSTY at [M/H] = -2, -1, 0, +0.5 (the +0.5 grid added 2026-12); hot-star and WR
  !spectra are on the 28728-point semi-empirical grid (SPECTRA/format_hotstars.py; constant-R FUV since 2026-12)
  INTEGER, PARAMETER :: nzwmb=4, nspec_wmb=28728
  CHARACTER(5), PARAMETER :: hot_spec_type = 'brown'
#elif (LEITH)
  INTEGER, PARAMETER :: ndim_wmb_logt=20,ndim_wmb_logg=8
  INTEGER, PARAMETER :: nzwmb=5, nspec_wmb=28728
  CHARACTER(9), PARAMETER :: hot_spec_type = 'leitherer'
#endif 

#if (BROWN)
  !the second hot grid (Leitherer2010) is no longer part of the chain: zero size
  INTEGER, PARAMETER :: ndim_wmb_logt2=0,ndim_wmb_logg2=0
  INTEGER, PARAMETER :: nzwmb2=0, nspec_wmb2=0
  INTEGER, PARAMETER :: ndim_wmb_logt3=47,ndim_wmb_logg3=13
  INTEGER, PARAMETER :: nzwmb3=4, nspec_wmb3=28728
#else
  INTEGER, PARAMETER :: ndim_wmb_logt2=0,ndim_wmb_logg2=0
  INTEGER, PARAMETER :: nzwmb2=0, nspec_wmb2=0
  INTEGER, PARAMETER :: ndim_wmb_logt3=0,ndim_wmb_logg3=0
  INTEGER, PARAMETER :: nzwmb3=0, nspec_wmb3=0
#endif

  !parameters for circumstellar dust models
  INTEGER, PARAMETER :: ntau_dagb=50, nteff_dagb=6
  !number of emission lines and continuum emission points
  INTEGER, PARAMETER :: nemline=166, nlam_nebcont=1963
  !number of metallicity, age, and ionization parameter points
  INTEGER, PARAMETER :: nebnz=11, nebnage=10, nebnip=7
  !number of optical depths for AGN dust models
  INTEGER, PARAMETER :: nagndust=9
  !number of spectral points in the input library
  INTEGER, PARAMETER :: nagndust_spec=125

  INTEGER, PARAMETER :: nspec_xrb=15000
  INTEGER, PARAMETER :: nt_xrb=10
  INTEGER, PARAMETER :: nz_xrb=11

  !------------IMF-related Constants--------------!

  !min/max masses for the IMF
  REAL(SP) :: imf_lower_limit = 0.08, imf_upper_limit=120.
  REAL(SP) :: imf_lower_bound

  !Salpeter IMF index
  REAL(SP) :: salp_ind= 2.35
  !Chabrier 2003 IMF parameters
  REAL(SP), PARAMETER :: chab_mc=0.08, chab_sigma2=0.69*0.69,&
       chab_ind=1.3
  !van Dokkum 2008 IMF parameters
  REAL(SP), PARAMETER :: vd_sigma2=0.69*0.69, vd_ah=0.0443,&
       vd_ind=1.3, vd_al=0.14, vd_nc=25.
  !mass limits for BH and neutron star initial-mass mass relations
  REAL(SP) :: mlim_bh=40.0, mlim_ns=8.5

  !-------------Physical Constants---------------!
  !-------in cgs units where applicable----------!

  ! ---------------------------------------------!
  ! Fundamental Constants (CODATA 2018)
  ! ---------------------------------------------!
  ! Speed of light in Angstrom/s
  REAL(SP), PARAMETER :: clight = 2.99792458e18_sp
  ! Boltzmann constant in erg/K
  REAL(SP), PARAMETER :: boltz  = 1.380649e-16_sp
  ! Planck constant in erg s
  REAL(SP), PARAMETER :: hplanck = 6.62607015e-27_sp
  ! Gravitational constant in cm^3 g^-1 s^-2 (Recommended Value)
  REAL(SP), PARAMETER :: newton = 6.6743e-8_sp

  ! ---------------------------------------------!
  ! Astronomical Constants (IAU 2015 Resolution B3)
  ! ---------------------------------------------!
  ! Nominal Solar Luminosity (erg/s) - Exact
  REAL(SP), PARAMETER :: lsun = 3.828e33_sp
  ! Nominal Solar Mass Parameter (cm^3 s^-2) - Exact
  REAL(SP), PARAMETER :: gmsun = 1.3271244e26_sp
  ! Derived Solar Mass (g)
  REAL(SP), PARAMETER :: msun = gmsun / newton
  ! Derived Solar Radius (cm)
  REAL(SP), PARAMETER :: rsun = 6.957e10_sp

  ! ---------------------------------------------!
  ! Derived Constants
  ! ---------------------------------------------!
  ! Pi (Exact to precision)
  REAL(SP), PARAMETER :: mypi = ACOS(-1.0_sp)

  ! Stefan-Boltzmann constant in cgs: sigma = (2 * pi^5 * k^4) / (15 * c^2 * h^3)
  REAL(SP), PARAMETER :: sigma_sb = (2.0_sp * mypi**5 * boltz**4) / &
                                    (15.0_sp * (clight * 1.0e-8_sp)**2 * hplanck**3)

  !hc^2/sigma_SB 0.105021
  REAL(SP), PARAMETER :: hc2sig  = hplanck * (clight*1.0e-8_sp)**2 / sigma_sb

  !hc/k (Ang*K) 1.4387E8
  REAL(SP), PARAMETER :: hck     = (hplanck * clight) / boltz

  ! gsig4pi corresponds to K = 4 * pi * G * sigma
  ! Such that g = K * M * T^4 / L
  REAL(SP), PARAMETER :: K_const = 4.0_SP * mypi * newton * sigma_sb
  ! FSPS uses gsig4pi in a specific combination of solar units.
  ! g = (K_const * M_sol * T^4) / L_sol * (M/M_sol) / (L/L_sol)
  ! The code expects gsig4pi to be the coefficient for solar units:
  REAL(SP), PARAMETER :: gsig4pi = K_const * msun / lsun

  !cm in a pc
  REAL(SP), PARAMETER :: pc2cm   = 3.08568E18
  !seconds per year
  REAL(SP), PARAMETER :: yr2sc   = 3.15569E7
  !constant to convert mags into propert units (see getmags.f90)
  REAL(SP), PARAMETER :: mag2cgs = LOG10(lsun/4.0/mypi/(pc2cm*pc2cm)/100.0)

  !define large and small numbers.  numbers whose abs values
  !are less than tiny_number are treated as equal to 0.0
  REAL(SP), PARAMETER :: huge_number = 10**(70.d0)
  REAL(SP), PARAMETER :: tiny_number = 10**(-70.d0)
  REAL(SP), PARAMETER :: tiny30      = 10**(-30.0)

  !---------------Common Block-------------------!

  INTEGER :: check_sps_setup = 0

  !IMF parameters for Kroupa 2001 IMF
  !the user does not set these vars explicitly.  They
  !are set in the PARAMS structure below and are
  !copied internally
  REAL(SP), DIMENSION(3) :: imf_alpha=1.3
  !IMF cut-off for van Dokkum parameterization
  !the user does not set this var explicitly.  It
  !is set in the PARAMS structure below and
  !copied internally
  REAL(SP) :: imf_vdmc  = 0.08
  !IMF transition mass for Dave parameterization
  !the user does not set this var explicitly.  It
  !is set in the PARAMS structure below and
  !copied internally
  REAL(SP) :: imf_mdave = 0.5
  !parameters for user-defined IMF
  INTEGER :: n_user_imf = 0
  REAL(SP), DIMENSION(3,100) :: imf_user_alpha=0.

  !environment variable for SPS home directory
  CHARACTER(250) :: SPS_HOME=''
  !name of the filter file, if blank it defaults to allfilters.dat
  CHARACTER(30)  :: alt_filter_file=''

  !Age of Universe in Gyr (set in sps_setup.f90)
  REAL(SP) :: tuniv=0.

  !index in the wavelength array where lambda=5000A, Ly_lim
  INTEGER :: whlam5000,whlylim

  !this specifies the size of the full time grid
  INTEGER, PARAMETER :: ntfull = time_res_incr*nt

  !array of index definitions
  REAL(SP), DIMENSION(7,nindx) :: indexdefined=0.

  !array holding MW extinction curve indices
  INTEGER, DIMENSION(6) :: mwdindex=0

  !array holding Witt & Gordon dust models
  !wgdust(lam,tau,model,homo/clump)
  ! REAL(SP), DIMENSION(nspec,18,6,2) :: wgdust=0.
  REAL(SP), ALLOCATABLE :: wgdust(:,:,:,:)

  !array holding the Gordon et al. (2003) SMC extinction
  ! REAL(SP), DIMENSION(nspec) :: g03smcextn=0.
  REAL(SP), ALLOCATABLE :: g03smcextn(:)

  !Index for P(Z) distribution.  1=closed box;
  !P(Z) = z^zpow*exp(-z/pmetals)  (see pz_convol.f90)
  !pmetals set in PARAMS structure
  REAL(SP) :: zpow2=1.0

  !array holding redshift-age-DL relations
  REAL(SP), DIMENSION(500,3) :: cosmospl=0.

  !array holding tabulated SFH
  REAL(SP), DIMENSION(3,ntabmax) :: sfh_tab=0.
  INTEGER :: ntabsfh=0

  !array of bandpass filters
  ! REAL(SP), DIMENSION(nspec,nbands) :: bands
  REAL(SP), ALLOCATABLE :: bands(:,:)
  !magnitude of the Sun in all filters
  REAL(SP), DIMENSION(nbands) :: magsun,magvega,filter_leff
  !Vega-like star spectrum for Vega magnitude zero-point
  !spectrum of Sun, for absolute mags of Sun
  !(all spectra are on the output wavelength grid of nspec points: the spectral
  ! library's own grid (nspec_lib points) unless a grid was set with use_user_grid=1 /
  ! user_lambda before SPS_SETUP, in which case every library is rebinned onto it)
  INTEGER :: nspec = nspec_lib
  INTEGER :: use_user_grid = 0
  REAL(SP), ALLOCATABLE :: user_lambda(:)
  REAL(SP), ALLOCATABLE :: vega_spec(:),sun_spec(:)
  !common wavelength and frequench arrays
  REAL(SP), ALLOCATABLE :: spec_lambda(:),spec_nu(:)
  !common arrays for resolution (sigma in km/s)
  REAL(SP), ALLOCATABLE :: spec_res(:)

  !arrays for stellar spectral information in HR diagram
  REAL(SP), DIMENSION(ndim_logt) :: speclib_logt=0.
  REAL(SP), DIMENSION(ndim_logg) :: speclib_logg=0.
  ! ---> the speclib (and a few other) arrays become very large when nspec covers a high
  !      resolution wavelength grid -- so large, in fact, that it apparently breaks Apple
  !      Silicon chips' ability to run the code because it can't handle large static arrays.
  !      ...to alleviate this, I've changed some of the worst offenders here into dynamically
  !      allocatable arrays.
  ! REAL(KIND(1.0)), DIMENSION(nspec,nz,nafe,ndim_logt,ndim_logg) :: speclib=0.
  REAL(KIND(1.0)), ALLOCATABLE :: speclib(:,:,:,:,:)
  !length of speclib's [a/Fe] axis: a spectral library without an [a/Fe] grid
  !(nafeinit=1, e.g. BT-Settl) is stored once, not once per isochrone [a/Fe]
  !(with AFE_FLAG=1 that would be 5 identical copies, ~8 GB at nspec=14236)
  INTEGER, PARAMETER :: nafespec = MIN(nafe, nafeinit)

  !arrays for the WMBasic grid
  REAL(SP), DIMENSION(ndim_wmb_logt) :: wmb_logt=0.
  REAL(SP), DIMENSION(ndim_wmb_logg) :: wmb_logg=0.
  ! REAL(KIND(1.0)), DIMENSION(nspec,nz,ndim_wmb_logt,ndim_wmb_logg) :: wmb_spec=0.
  REAL(KIND(1.0)), ALLOCATABLE :: wmb_spec(:,:,:,:)

  REAL(SP), DIMENSION(ndim_wmb_logt2) :: wmb_logt2=0.
  REAL(SP), DIMENSION(ndim_wmb_logg2) :: wmb_logg2=0.
  ! REAL(KIND(1.0)), DIMENSION(nspec,nz,ndim_wmb_logt,ndim_wmb_logg) :: wmb_spec=0.
  REAL(KIND(1.0)), ALLOCATABLE :: wmb_spec2(:,:,:,:)

  REAL(SP), DIMENSION(ndim_wmb_logt3) :: wmb_logt3=0.
  REAL(SP), DIMENSION(ndim_wmb_logg3) :: wmb_logg3=0.
  ! REAL(KIND(1.0)), DIMENSION(nspec,nz,ndim_wmb_logt,ndim_wmb_logg) :: wmb_spec=0.
  REAL(KIND(1.0)), ALLOCATABLE :: wmb_spec3(:,:,:,:)

  !AGB library (Lancon & Mouhcine 2002)
  ! REAL(SP), DIMENSION(nspec,n_agb_o) :: agb_spec_o=0.
  ! REAL(SP), DIMENSION(nspec,n_agb_c) :: agb_spec_c=0.
  REAL(SP), ALLOCATABLE :: agb_spec_o(:,:)
  REAL(SP), ALLOCATABLE :: agb_spec_c(:,:)
  REAL(SP), DIMENSION(nz,n_agb_o)    :: agb_logt_o=0.
  REAL(SP), DIMENSION(n_agb_c)       :: agb_logt_c=0.
  !C-rich library (Aringer et al. 2009)
  REAL(SP), DIMENSION(n_agb_car)       :: agb_logt_car=0.
  ! REAL(SP), DIMENSION(nspec,n_agb_car) :: agb_spec_car=0.
  REAL(SP), ALLOCATABLE :: agb_spec_car(:,:)

  !post-AGB library (Rauch 2003)
  ! REAL(SP), DIMENSION(nspec,ndim_pagb,2) :: pagb_spec=0.
#if (IPAGB_LOGG)
  INTEGER, PARAMETER :: nspec_pagb=5547
#else
  INTEGER, PARAMETER :: nspec_pagb=9281
#endif
  REAL(SP), ALLOCATABLE :: pagb_spec(:,:,:,:)
  REAL(SP), DIMENSION(ndim_pagb_logt)         :: pagb_logt=0.
  REAL(SP), DIMENSION(ndim_pagb_logg)         :: pagb_logg=0.

  !WR library (Smith et al. 2002)
  ! REAL(SP), DIMENSION(nspec,ndim_wr,nz) :: wrn_spec=0.,wrc_spec=0.
  REAL(SP), ALLOCATABLE :: wrn_spec(:,:,:), wrc_spec(:,:,:)
  REAL(SP), DIMENSION(ndim_wr)          :: wrn_logt=0.,wrc_logt=0.

#if (DL07)
  !dust emission model (Draine & Li 2007)
  INTEGER, PARAMETER :: ndim_dustem=1001
  INTEGER, PARAMETER :: numin_dustem=22, nqpah_dustem=7
  CHARACTER(6), PARAMETER :: str_dustem='DL07'
  REAL(SP), DIMENSION(nqpah_dustem), PARAMETER :: &
       qpaharr = (/0.47,1.12,1.77,2.50,3.19,3.90,4.58/)
  REAL(SP), DIMENSION(numin_dustem) :: uminarr = &
       (/0.1,0.15,0.2,0.3,0.4,0.5,0.7,0.8,1.0,1.2,1.5,2.0,&
       2.5,3.0,4.0,5.0,7.0,8.0,12.0,15.0,20.0,25.0/)
#elif (THEMIS)
  !dust emission model (THEMIS; Jones et al. 2013, 2017)
  INTEGER, PARAMETER :: ndim_dustem=576
  INTEGER, PARAMETER :: numin_dustem=37, nqpah_dustem=11
  CHARACTER(6), PARAMETER :: str_dustem='THEMIS'
  REAL(SP), DIMENSION(nqpah_dustem), PARAMETER :: &
       qpaharr = (/0.02,0.06,0.10,0.14,0.17,0.20,0.24,0.28,0.32,0.36,0.40/)/2.2*100
  REAL(SP), DIMENSION(numin_dustem) :: uminarr = &
       (/0.1,0.12,0.15,0.17,0.2,0.25,0.3,0.35,0.4,0.5,0.6,0.7,0.8,1.0,&
       1.2,1.5,1.7, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0,&
       12.0, 15.0, 17.0, 20.0, 25.0, 30.0, 35.0, 40.0, 50.0, 80.0/)
#endif

  REAL(SP), DIMENSION(ndim_dustem)                :: lambda_dustem=0.
  REAL(SP), DIMENSION(ndim_dustem,numin_dustem*2) :: dustem_dustem=0.
  ! REAL(SP), DIMENSION(nspec,nqpah_dustem,numin_dustem*2) :: dustem2_dustem=0.
  REAL(SP), ALLOCATABLE :: dustem2_dustem(:,:,:)

  !circumstellar AGB dust model (Villaume et al. 2015)
  ! REAL(SP), DIMENSION(nspec,2,nteff_dagb,ntau_dagb) :: flux_dagb=0.
  REAL(SP), ALLOCATABLE :: flux_dagb(:,:,:,:)
  REAL(SP), DIMENSION(2,ntau_dagb)                  :: tau1_dagb=0.
  REAL(SP), DIMENSION(2,nteff_dagb)                 :: teff_dagb=0.

  !nebular emission model
  REAL(SP), DIMENSION(nemline) :: nebem_line_pos=0.
  REAL(SP), DIMENSION(nemline,nebnz,nebnage,nebnip) :: nebem_line=0.,xnebem_line=0.
  ! REAL(SP), DIMENSION(nspec,nebnz,nebnage,nebnip) :: nebem_cont=0.,xnebem_cont=0.
  REAL(SP), ALLOCATABLE :: nebem_cont(:,:,:,:), xnebem_cont(:,:,:,:)
  REAL(SP), DIMENSION(nebnz)   :: nebem_logz=0.
  REAL(SP), DIMENSION(nebnage) :: nebem_age=0.
  REAL(SP), DIMENSION(nebnip)  :: nebem_logu=0.
  !minimum resolution (sigma in AA) for nebular lines, based
  !on the resolution of the spectral libraries.
  ! REAL(SP), DIMENSION(nspec)   :: neb_res_min=0.0
  REAL(SP), ALLOCATABLE :: neb_res_min(:)
  ! REAL(SP), DIMENSION(nspec,nemline) :: gaussnebarr=0.0
  REAL(SP), ALLOCATABLE :: gaussnebarr(:,:)

  !arrays for AGN dust
  REAL(SP), DIMENSION(nagndust)       :: agndust_tau=0.
  ! REAL(SP), DIMENSION(nspec,nagndust) :: agndust_spec=0.
  REAL(SP), ALLOCATABLE :: agndust_spec(:,:)

  !arrays for the isochrone data
  !(nz,nafe,nt,nm); allocatable because with AFE_FLAG=1 (nafe=5) these are
  !~2.8 GB, too large for static arrays (allocated in sps_setup)
  REAL(SP), ALLOCATABLE, DIMENSION(:,:,:,:) :: mact_isoc,logl_isoc,&
       logt_isoc,logg_isoc,ffco_isoc,phase_isoc,mini_isoc,lmdot_isoc
  !arrays for the DRO3 blue-HB point sets: one row per original DRO3 model,
  !w_dro = p(track)*dt normalised to 1 per composition
  REAL(SP), DIMENSION(nz_dro,nm_dro) :: mact_dro=0.,logl_dro=0.,&
       logt_dro=0.,logg_dro=0.,w_dro=0.
  INTEGER, DIMENSION(nz_dro) :: npts_dro=0

  !arrays holding the number of mass elements for each isochrone,
  !the age of each isochrone, and the metallicity of each isochrone
  INTEGER, DIMENSION(nz,nafe,nt)  :: nmass_isoc=0
  REAL(SP), DIMENSION(nz,nafe,nt) :: timestep_isoc=0.
  REAL(SP), DIMENSION(nz)    :: zlegend=-99.
  REAL(SP), DIMENSION(nzinit):: zlegendinit=-99.
  REAL(SP), DIMENSION(nz_dro) :: zlegend_dro=-99.
  REAL(SP), DIMENSION(nz_dro) :: ylegend_dro=-99.

  !arrays for the full Z-dep SSP spectra
  !(nspec,ntfull,nz,nafe); allocated in sps_setup
  REAL(SP), ALLOCATABLE, DIMENSION(:,:,:,:) :: spec_ssp_zz
  REAL(SP), DIMENSION(ntfull,nz,nafe)       :: mass_ssp_zz=0.,lbol_ssp_zz=0.
  REAL(SP), DIMENSION(ntfull)               :: time_full=0.

  !arrays for the full (age,metallicity,fbhb,sbss,dell,delt) dependent SSP spectra
  !they are flattened along the metallicity,fbhb,sbss,dell,delt dimensions 
  !dimensions: (nspec,)ntfull,nz,nafe,nfbhb,nsbss,ndell,ndelt
  REAL(SP), ALLOCATABLE :: spec_ssp_itp(:,:,:,:,:,:,:,:)
  REAL(SP), ALLOCATABLE :: mass_ssp_itp(:,:,:,:,:,:,:), lbol_ssp_itp(:,:,:,:,:,:,:)
 
  INTEGER, PARAMETER :: nfbhb=8, nsbss=1, ndell=1, ndelt=1
  REAL(SP), DIMENSION(nfbhb) :: fbhb_legend = (/ 0., 0.01, 0.03, 0.05, 0.1, 0.3, 0.5, 1.0 /)
  REAL(SP), DIMENSION(nsbss) :: sbss_legend = (/ 0. /)
  REAL(SP), DIMENSION(ndell) :: dell_legend = (/ 0. /)
  REAL(SP), DIMENSION(ndelt) :: delt_legend = (/ 0. /)

  !array for ssp weights
  REAL(SP), DIMENSION(ntfull,nz) :: weight_ssp=0.

  !array for young and old ages
  REAL(SP), ALLOCATABLE :: spec_young(:),spec_old(:)

  !array for full BPASS SSPs
  REAL(SP), ALLOCATABLE :: bpass_spec_ssp(:,:,:)        !(nspec,nt,nz)
  REAL(SP), DIMENSION(nt,nz)       :: bpass_mass_ssp=0.

  !arrays for X-ray binaries
  REAL(SP), DIMENSION(nspec_xrb) :: lam_xrb=0.
  REAL(SP), ALLOCATABLE :: spec_xrb(:,:,:)              !(nspec,nt_xrb,nz_xrb)
  REAL(SP), DIMENSION(nt_xrb) :: ages_xrb=0.0
  REAL(SP), DIMENSION(nz_xrb) :: zmet_xrb=0.0

  !------------Define TYPE structures-------------!

  !structure for the set of parameters necessary to generate a model
  TYPE PARAMS
     REAL(SP) :: pagb=1.0,dell=0.,delt=0.,fbhb=0.,sbss=0.,tau=1.0,&
          const=0.,tage=0.,fburst=0.,tburst=11.0,dust1=0.,dust2=0.,&
          logzsol=0.,afe=0.0,zred=0.,pmetals=0.02,imf1=1.3,imf2=2.3,imf3=2.3,&
          vdmc=0.08,dust_clumps=-99.,frac_nodust=0.,dust_index=-0.7,&
          dust_tesc=7.0,frac_obrun=0.,uvb=1.0,mwr=3.1,redgb=1.0,agb=1.0,&
          dust1_index=-1.0,mdave=0.5,sf_start=0.,sf_trunc=0.,sf_slope=0.,&
          duste_gamma=0.01,duste_umin=1.0,duste_qpah=3.5,fcstar=1.0,&
          masscut=150.0,sigma_smooth=0.,agb_dust=1.0,min_wave_smooth=1E3,&
          max_wave_smooth=1E4,gas_logu=-2.0,gas_logz=0.,igm_factor=1.0,&
          fagn=0.0,agn_tau=10.0,frac_xrb=1.0,dust3=0.0
     INTEGER :: zmet=1,afeindx=1,sfh=0,wgp1=1,wgp2=1,wgp3=1,evtype=-1,bhbcomp=1
     INTEGER, DIMENSION(nbands) :: mag_compute=1
     INTEGER, DIMENSION(nt) :: ssp_gen_age=1
     CHARACTER(50) :: imf_filename='', sfh_filename=''
  END TYPE PARAMS

  !a star's spectrum as a weighted sum of library spectra (GETSPEC_REC), so that
  !SSP_GEN can accumulate weights on library nodes instead of building one spectrum
  !per isochrone point:  spec = MAX(coef*SUM_k w(k)*L(lib; i1(k),i2(k),i3(k)), tiny)
  !and, for AGB stars with a dust shell (dlib = cstar+1 > 0),
  !spec = SMOOTH_AGB_IR(spec) * SUM_m dw(m)*flux_dagb(:,dlib,dj(m),dk(m))
  !lib: 1 speclib(:,zmet,iafe,i1,i2)  2 pagb_spec(:,i1,i2,i3)  3 wrn_spec(:,i1,zmet)
  !     4 wrc_spec(:,i1,zmet)  5 agb_spec_o(:,i1)*lam^2/c  6 agb_spec_car(:,i1)
  !     7 agb_spec_c(:,i1)*lam^2/c  8 wmb_spec(:,zmet,i1,i2)  9 wmb_spec2  10 wmb_spec3
  TYPE SPECREC
     INTEGER :: lib=0, n=0, dlib=0
     INTEGER, DIMENSION(4)  :: i1=1, i2=1, i3=1, dj=1, dk=1
     REAL(SP), DIMENSION(4) :: w=0., dw=0.
     REAL(SP) :: coef=0.
  END TYPE SPECREC

  !SSP group cache (used when ssp_cache_on=1, set by the python-fsps driver): per
  !metallicity and isochrone age, the IMF-weighted spectra of groups of stars whose
  !weights scale with fbhb, sbss, redgb, agb, pagb, so that changes of these parameters
  !only recombine the groups; delt, dell, agb_dust only recompute the AGB groups.
  !ssp_regen_level for the next SSP_GEN call: 1 recombine, 2 AGB groups, 3 everything
  INTEGER, PARAMETER :: nsspgrp=12
  INTEGER :: ssp_cache_on=0, ssp_regen_level=3
  TYPE SSPCACHE
     LOGICAL :: valid=.FALSE.
     REAL(KIND(1.0)), ALLOCATABLE :: grp(:,:,:)     !(nspec,nsspgrp,nt)
     REAL(SP), ALLOCATABLE :: wimf(:,:)              !(nm,nt) IMF weights (IMF changes -> level 3)
     REAL(SP), DIMENSION(nt) :: hbw0=0., sumwhb=0.  !HB weight and BHB template weight per age
     INTEGER,  DIMENSION(nt) :: hbmod=0, hasbs=0    !BHB / BS geometry present at this age
  END TYPE SSPCACHE
  TYPE(SSPCACHE), ALLOCATABLE :: ssp_grpcache(:,:)    !(nz,nafe), allocated on first use

  !structure for the output of the compsp routine
  TYPE COMPSPOUT
     REAL(SP) :: age=0.,mass_csp=0.,lbol_csp=0.,sfr=0.,mdust=0.,mformed=0.
     REAL(SP), DIMENSION(nbands)  :: mags=0.
     REAL(SP), ALLOCATABLE        :: spec(:)
     REAL(SP), DIMENSION(nindx)   :: indx=0.
     REAL(SP), DIMENSION(nemline) :: emlines=0.
  END TYPE COMPSPOUT

  ! A structure to hold SFH params converted to intrinsic units
  TYPE SFHPARAMS
     REAL(SP) :: tau=1.0,tage=0.,tburst=0.,sf_trunc=0.,sf_slope=0.,&
          tq=0.,t0=0.,tb=0.
     INTEGER :: type=0,use_simha_limits=0
  END TYPE SFHPARAMS

  TYPE TLSF
     REAL(SP), ALLOCATABLE :: lsf(:)
     REAL(SP) :: minlam=0.,maxlam=0.
  END TYPE TLSF

  TYPE(TLSF) :: lsfinfo

  !-----the following structures are not used in the public code-----!
  !--they are included here because some users of FSPS utilize them--!

  !structure for observational data
  TYPE OBSDAT
     REAL(SP)                    :: zred=0.,logsmass=0.
     REAL(SP), DIMENSION(nbands) :: mags=0.,magerr=0.
     REAL(SP), ALLOCATABLE       :: spec(:),specerr(:)
  END TYPE OBSDAT

  !structure for using P(z) in chi2
  INTEGER, PARAMETER :: npzphot   = 200
  TYPE TPZPHOT
     REAL(SP), DIMENSION(npzphot) :: zz=0.,pz=0.
  END TYPE TPZPHOT

  !used for Powell minimization
  TYPE(OBSDAT) :: powell_data, sedfit_data

  !used for creating a pre-tabulated grid of CSPs as a function
  !of tau and metallicity
  !INTEGER, PARAMETER :: ntaugrid=20
  !REAL(SP), DIMENSION(ntaugrid) :: taugrid=0.0
  !REAL, DIMENSION(nspec,ntfull,ntaugrid,nz) :: csp_grid=0.0
  !INTEGER :: csp_grid_flag=0


END MODULE SPS_VARS
