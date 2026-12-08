SUBROUTINE SPS_SETUP(zin)

  !read in isochrones and spectral libraries for all metallicities.
  !read in band-pass info and the spectrum for Vega.
  !Arrays are stored in a common block defined in sps_vars.f90

  !If zin=-1 then all metallicities are read in, otherwise only the
  !metallicity corresponding to zin in the look-up table zlegend.dat
  !is read.  Specifying only the metallicity of interest results
  !in a much faster setup.

  USE sps_vars
  USE sps_utils
  IMPLICIT NONE
  INTEGER, INTENT(in) :: zin
  INTEGER :: stat=1,n,i,j,m,jj,k,i1,i2,aa,nafei,stat1=1,stat2=1
  INTEGER, PARAMETER :: ntlam=1221,nspec_agb=6146,nspec_aringer=9032
  INTEGER :: n_isoc,z,zmin,zmax,nlam
  INTEGER :: n_isoc_dro
  CHARACTER(1) :: char,sqpah
  CHARACTER(6) :: zstype
  !SPECTRA/ subdirectory of the btsettl / semiemp libraries
  CHARACTER(8) :: libdir='BT-Settl'
  CHARACTER(5) :: zstype5
  CHARACTER(1) :: zstype1
  REAL(SP) :: dumr1,d1,d2,logage,x,a,zero=0.0,d,one=1.0,dz,dlam,junk
  CHARACTER(5), DIMENSION(nz) :: zlegend_str=''
  CHARACTER(5), DIMENSION(nzinit) :: zlegend_str2=''
  CHARACTER(5), DIMENSION(nz_xrb) :: zz_str_xrb=''
  REAL(SP), ALLOCATABLE, DIMENSION(:) :: tspec
  REAL(SP), DIMENSION(ntlam) :: tvega_lam=0.,tvega_spec=0.
  REAL(SP), DIMENSION(ntlam) :: tsun_lam=0.,tsun_spec=0.
  REAL(SP), DIMENSION(nlamwr) :: tlamwr=0.,tspecwr=0.
  REAL(SP), DIMENSION(nlamwr,ndim_wr,nzwr) :: twrc=0.,twrn=0.
  REAL(SP), DIMENSION(nzwr) :: twrzmet=0.
  REAL(SP), DIMENSION(50000) :: readlamb=0.,readband=0.
  REAL(SP), DIMENSION(25) :: wglam=0.
  REAL(SP), DIMENSION(25,18,2,6) :: wgtmp=0.
  REAL(SP), DIMENSION(10000) :: lambda_dagb=0.,fluxin_dagb=0.
  REAL(SP), DIMENSION(14) :: lami=0.
  INTEGER,  DIMENSION(14) :: ind
  REAL(SP), DIMENSION(nlam_nebcont) :: readlambneb=0.,readcontneb=0.
  REAL(SP), DIMENSION(22,n_agb_o)   :: tagb_logt_o
  REAL(SP), DIMENSION(22)           :: tagb_logz_o
  REAL(SP), DIMENSION(nspec_pagb) :: pagb_lam=0.0
  REAL(SP), DIMENSION(nspec_pagb,2,ndim_pagb_logt,ndim_pagb_logg) :: pagb_specinit=0.
  REAL(SP), DIMENSION(nspec_agb)  :: agb_lam=0.0
  REAL(SP), DIMENSION(nspec_aringer)  :: aringer_lam=0.0
  REAL(SP), DIMENSION(nspec_agb,n_agb_o) :: agb_specinit_o=0.
  REAL(SP), DIMENSION(nspec_agb,n_agb_c) :: agb_specinit_c=0.
  REAL(SP), DIMENSION(nspec_aringer,n_agb_car) :: aringer_specinit=0.
  REAL(SP), DIMENSION(nagndust_spec)           :: agndust_lam=0.
  REAL(SP), DIMENSION(nagndust_spec,nagndust)  :: agndust_specinit=0.
  REAL(KIND(1.0)), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: speclibinit
  REAL(SP), ALLOCATABLE, DIMENSION(:,:,:,:) :: wmbsi   !(nspec,nzwmb,ndim_wmb_logt,ndim_wmb_logg)
  REAL(SP), DIMENSION(nzwmb)     :: zwmb=0.
  REAL(SP), DIMENSION(nspec_wmb) :: wmb_lam=0.
  REAL(SP), DIMENSION(nspec_wmb,ndim_wmb_logt,ndim_wmb_logg) :: wmb_specinit=0.
  REAL(SP), ALLOCATABLE, DIMENSION(:,:,:,:) :: wmbsi2   !(nspec,nzwmb2,ndim_wmb_logt2,ndim_wmb_logg2)
  REAL(SP), DIMENSION(nzwmb2)     :: zwmb2=0.
  REAL(SP), DIMENSION(nspec_wmb2) :: wmb_lam2=0.
  REAL(SP), DIMENSION(nspec_wmb2,ndim_wmb_logt2,ndim_wmb_logg2) :: wmb_specinit2=0.
  REAL(SP), ALLOCATABLE, DIMENSION(:,:,:,:) :: wmbsi3   !(nspec,nzwmb3,ndim_wmb_logt3,ndim_wmb_logg3)
  REAL(SP), DIMENSION(nzwmb3)     :: zwmb3=0.
  REAL(SP), DIMENSION(nspec_wmb3) :: wmb_lam3=0.
  REAL(SP), DIMENSION(nspec_wmb3,ndim_wmb_logt3,ndim_wmb_logg3) :: wmb_specinit3=0.
  REAL(SP), DIMENSION(ntabmax)   :: lsflam=0.,lsfsig=0.
  REAL(SP), DIMENSION(30) :: g03lam=0., g03smc=0.
  REAL(SP), DIMENSION(nspec_xrb) :: tspec_xrb
  !native wavelength grid and resolution of the primary spectral library
  REAL(SP), DIMENSION(nspec_lib) :: lib_lambda, lib_res
  REAL(KIND(1.0)), ALLOCATABLE, DIMENSION(:,:,:) :: tmplib
  REAL(SP) :: dv
  INTEGER :: hj, hk

  !---------------------------------------------------------------!
  !---------------------------------------------------------------!


  !output wavelength grid: the primary library's own grid, or the grid set by the
  !user (user_lambda, use_user_grid=1) onto which every library is rebinned
  IF (use_user_grid.EQ.1) THEN
     IF (isoc_type.EQ.'bpss') THEN
        WRITE(*,*) 'SPS_SETUP ERROR: a user wavelength grid is not available with BPASS'
        STOP
     ENDIF
     IF (.NOT.ALLOCATED(user_lambda)) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: use_user_grid=1 but user_lambda is not set'
        STOP
     ENDIF
     nspec = SIZE(user_lambda)
  ELSE
     nspec = nspec_lib
  ENDIF
  IF (ALLOCATED(spec_lambda)) THEN
     IF (SIZE(spec_lambda).NE.nspec) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: the output wavelength grid cannot change after setup'
        STOP
     ENDIF
  ELSE
     ALLOCATE(spec_lambda(nspec),spec_nu(nspec),spec_res(nspec),vega_spec(nspec),&
          sun_spec(nspec),spec_young(nspec),spec_old(nspec),&
          spec_xrb(nspec,nt_xrb,nz_xrb),lsfinfo%lsf(nspec))
     IF (isoc_type.EQ.'bpss') ALLOCATE(bpass_spec_ssp(nspec,nt,nz))
  ENDIF
  spec_lambda=0.; spec_nu=0.; spec_res=0.; vega_spec=0.; sun_spec=0.
  spec_young=0.; spec_old=0.; spec_xrb=0.; lsfinfo%lsf=0.
  !(local work arrays sized by nspec are allocated only now that nspec is known)
  ALLOCATE(tspec(nspec),wmbsi(nspec,nzwmb,ndim_wmb_logt,ndim_wmb_logg),&
       wmbsi2(nspec,nzwmb2,ndim_wmb_logt2,ndim_wmb_logg2),&
       wmbsi3(nspec,nzwmb3,ndim_wmb_logt3,ndim_wmb_logg3))
  tspec=0.; wmbsi=0.; wmbsi2=0.; wmbsi3=0.

  !isochrone and full SSP arrays (allocatable: large when AFE_FLAG=1)
  IF (.NOT.ALLOCATED(mact_isoc)) THEN
     ALLOCATE(mact_isoc(nz,nafe,nt,nm),logl_isoc(nz,nafe,nt,nm),&
          logt_isoc(nz,nafe,nt,nm),logg_isoc(nz,nafe,nt,nm),&
          ffco_isoc(nz,nafe,nt,nm),phase_isoc(nz,nafe,nt,nm),&
          mini_isoc(nz,nafe,nt,nm),lmdot_isoc(nz,nafe,nt,nm))
     ALLOCATE(spec_ssp_zz(nspec,ntfull,nz,nafe))
  ENDIF
  mact_isoc=0.; logl_isoc=0.; logt_isoc=0.; logg_isoc=0.
  ffco_isoc=0.; phase_isoc=0.; mini_isoc=0.; lmdot_isoc=0.
  spec_ssp_zz=0.

  allocate(speclibinit(nspec,nzinit,nafeinit,ndim_logt,ndim_logg))
  speclibinit=0.

  IF (verbose.EQ.1) THEN
     WRITE(*,*)
     WRITE(*,*) '    Setting up SPS...'
  ENDIF

  IF (zin.GT.nz) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: zin GT nz', zin,nz
     STOP
  ENDIF

  !clean out all the common block arrays
  mini_isoc     = 0.
  mact_isoc     = 0.
  logl_isoc     = 0.
  logt_isoc     = 0.
  logg_isoc     = 0.
  ffco_isoc     = 0.
  phase_isoc    = 0.
  nmass_isoc    = 0
  timestep_isoc = 0.
  spec_lambda   = 0.
  vega_spec     = 0.
  sun_spec      = 0.
  ! speclib       = 0.
  speclib_logg  = 0.
  speclib_logt  = 0.
  ! agb_spec_o    = 0.
  agb_logt_o    = 0.
  ! agb_spec_c    = 0.
  agb_logt_c    = 0.
  n_isoc        = 0
  m             = 1


  !----------------------------------------------------------------!
  !--------------Confirm that variables are properly set-----------!
  !----------------------------------------------------------------!

  CALL getenv('SPS_HOME',SPS_HOME)
  IF (LEN_TRIM(SPS_HOME).EQ.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: spsdir environment variable not set!'
     STOP
  ENDIF

  !----------------------------------------------------------------!
  !----------------Read in metallicity values----------------------!
  !----------------------------------------------------------------!

  !units are simply metal fraction by mass (e.g. Z=0.0190 for Zsun)
  IF (isoc_type.EQ.'pdva') THEN
     OPEN(90,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/Padova/Padova2007/zlegend'//&
          '.dat',STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (isoc_type.EQ.'prsc') THEN
     OPEN(90,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/PARSEC/zlegend'//&
          '.dat',STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (isoc_type.EQ.'bsti') THEN
     OPEN(90,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/BaSTI/zlegend'//&
          '.dat',STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (isoc_type.EQ.'mist') THEN
     OPEN(90,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/'//TRIM(mist_dir)//'/zlegend'//&
          '.dat',STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (isoc_type.EQ.'bpss') THEN
     OPEN(90,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/BPASS/zlegend'//&
          '.dat',STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (isoc_type.EQ.'gnva') THEN
     OPEN(90,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/Geneva/zlegend'//&
          '.dat',STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (isoc_type.EQ.'gnvr') THEN 
     OPEN(90,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/Geneva_rot/zlegend'//&
          '.dat',STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: zlegend.dat cannot be opened'
     STOP
  ENDIF

  ! the MIST zlegend.dat file is in a different format
  IF (isoc_type.EQ.'mist'.AND.mist_stock.EQ.1) THEN
     !MIST v1.2: one tag per line, e.g. 'm2.50' = [Fe/H] -2.50
     DO z=1,nz
        READ(90,'(A5)') zlegend_str(z)
        zstype5 = zlegend_str(z)
        READ(zstype5(2:5),'(F4.2)') zlegend(z)
        IF (zstype5(1:1).EQ.'m') zlegend(z) = -zlegend(z)
        zlegend(z) = 10**zlegend(z) * zsol !convert to linear units
     ENDDO
  ELSE IF (isoc_type.EQ.'mist') THEN
     DO z=1,nz
        READ(90,'(A4,F6.2)') zlegend_str(z), zlegend(z)
        zlegend(z) = 10**zlegend(z) * zsol !convert to linear units
     ENDDO
  ELSE
     DO z=1,nz
        READ(90,'(F6.4)') zlegend(z)
     ENDDO
  ENDIF

  CLOSE(90)

  IF (zin.LE.0) THEN
     zmin = 1
     zmax = nz
  ELSE
     zmin = zin
     zmax = zin
  ENDIF

  ! Read in the metallicity and helium fraction for the DRO3 isochrones
  OPEN(90,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/DRO3/zylegend.dat',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
      WRITE(*,*) 'SPS_SETUP ERROR: zylegend.dat cannot be opened'
      STOP
  ENDIF

  DO z=1,nz_dro 
     READ(90,*) junk, zlegend_dro(z), ylegend_dro(z)
  ENDDO 

  !----------------------------------------------------------------!
  !---------------------Read in BPASS SSPs-------------------------!
  !----------------------------------------------------------------!

  IF (isoc_type.EQ.'bpss') THEN

     IF (time_res_incr.NE.1) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: cannot have time_res_incr>1 w/ BPASS models'
        STOP
     ENDIF

     OPEN(91,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/BPASS/bpass.lambda',&
          STATUS='OLD',iostat=stat,ACTION='READ')
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: wavelength grid cannot be opened'
        STOP
     ENDIF
     DO i=1,nspec
        READ(91,*) spec_lambda(i)
     ENDDO
     CLOSE(91)

     OPEN(92,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/BPASS/bpass.mass',&
          STATUS='OLD',iostat=stat,ACTION='READ')
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: wavelength grid cannot be opened'
        STOP
     ENDIF
     DO i=1,nt
        READ(92,*) time_full(i),bpass_mass_ssp(i,:)
     ENDDO
     CLOSE(92)

     OPEN(93,FILE=TRIM(SPS_HOME)//'/ISOCHRONES/BPASS/bpass_v2.2_salpeter100'&
          //'.ssp.bin',FORM='UNFORMATTED',&
          STATUS='OLD',iostat=stat,ACTION='READ',access='direct',&
          recl=nspec*nt*nz*8)
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: failed to find bpass ssp models'
        STOP
     ENDIF

     READ(93,rec=1) bpass_spec_ssp
     CLOSE(93)

  ENDIF

  !----------------------------------------------------------------!
  !-----------------Read in spectral libraries---------------------!
  !----------------------------------------------------------------!

  IF (isoc_type.NE.'bpss') THEN

  IF (spec_type.EQ.'semiemp') libdir = 'SEMIEMP'

  !read in wavelength array and spectral metallicity grid
  IF (spec_type.EQ.'miles') THEN
     OPEN(91,FILE=TRIM(SPS_HOME)//'/SPECTRA/MILES/miles.lambda',&
          STATUS='OLD',iostat=stat,ACTION='READ')
     OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/MILES/zlegend.dat',&
          STATUS='OLD',iostat=stat,ACTION='READ')
     OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/MILES/miles.res',&
          STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (spec_type(1:3).EQ.'c3k') THEN
     OPEN(91,FILE=TRIM(SPS_HOME)//'/SPECTRA/C3K/'//TRIM(spec_type)//'/'//TRIM(spec_type)//'.lambda',&
          STATUS='OLD',iostat=stat,ACTION='READ')
     OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/C3K/'//TRIM(spec_type)//'/'//TRIM(spec_type)//'_zlegend.dat',&
          STATUS='OLD',iostat=stat,ACTION='READ')
     OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/C3K/'//TRIM(spec_type)//'/'//TRIM(spec_type)//'.res',&
          STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (spec_type.EQ.'btsettl'.OR.spec_type.EQ.'semiemp') THEN
     OPEN(91,FILE=TRIM(SPS_HOME)//'/SPECTRA/'//TRIM(libdir)//'/'//TRIM(spec_type)//'.lambda',&
          STATUS='OLD',iostat=stat,ACTION='READ')
     OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/'//TRIM(libdir)//'/zlegend.dat',&
          STATUS='OLD',iostat=stat,ACTION='READ')
     OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/'//TRIM(libdir)//'/'//TRIM(spec_type)//'.res',&
          STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: wavelength grid cannot be opened'
     STOP
  ENDIF
  DO i=1,nspec_lib
     READ(91,*) lib_lambda(i)
  ENDDO
  CLOSE(91)

  !read in spectral resolution
  ! units are km/s (sigma)
  DO i=1,nspec_lib
     READ(94,*) lib_res(i)
  ENDDO
  CLOSE(94)

  IF (use_user_grid.EQ.1) THEN
     spec_lambda = user_lambda
     !resolution on the user grid: the library's sigma, broadened by the binning
     !onto output pixels (a box of width dv km/s, variance dv^2/12) where the library
     !resolution is known (>0); unknown (<=0) stays as in the library
     DO i=1,nspec
        IF (i.EQ.1) THEN
           dv = (spec_lambda(2)-spec_lambda(1))/spec_lambda(1)*clight/1E13
        ELSE IF (i.EQ.nspec) THEN
           dv = (spec_lambda(nspec)-spec_lambda(nspec-1))/spec_lambda(nspec)*clight/1E13
        ELSE
           dv = 0.5*(spec_lambda(i+1)-spec_lambda(i-1))/spec_lambda(i)*clight/1E13
        ENDIF
        spec_res(i) = linterp(lib_lambda,lib_res,MIN(MAX(spec_lambda(i),&
             lib_lambda(1)),lib_lambda(nspec_lib)))
        IF (spec_res(i).GT.0.0) spec_res(i) = SQRT(spec_res(i)**2+dv**2/12.)
     ENDDO
  ELSE
     spec_lambda = lib_lambda
     spec_res    = lib_res
  ENDIF

  !read in primary logg and logt arrays
  IF (spec_type.EQ.'miles') THEN
     OPEN(91,FILE=TRIM(SPS_HOME)//'/SPECTRA/MILES/logt.dat',&
           STATUS='OLD',iostat=stat,ACTION='READ')
     DO i=1,ndim_logt
        READ(91,*) speclib_logt(i)
     ENDDO
     CLOSE(91)
     OPEN(91,FILE=TRIM(SPS_HOME)//'/SPECTRA/MILES/logg.dat',&
           STATUS='OLD',iostat=stat,ACTION='READ')
     DO i=1,ndim_logg
        READ(91,*) speclib_logg(i)
     ENDDO
     CLOSE(91)
  ELSE IF (spec_type(1:3).EQ.'c3k') THEN
     OPEN(91,FILE=TRIM(SPS_HOME)//'/SPECTRA/C3K/'//TRIM(spec_type)//'/logt.dat',&
           STATUS='OLD',iostat=stat,ACTION='READ')
     DO i=1,ndim_logt
        READ(91,*) speclib_logt(i)
     ENDDO
     CLOSE(91)
     OPEN(91,FILE=TRIM(SPS_HOME)//'/SPECTRA/C3K/'//TRIM(spec_type)//'/logg.dat',&
      STATUS='OLD',iostat=stat,ACTION='READ')
     DO i=1,ndim_logg
        READ(91,*) speclib_logg(i)
     ENDDO
     CLOSE(91)
  ELSE IF (spec_type.EQ.'btsettl'.OR.spec_type.EQ.'semiemp') THEN
     !BT-Settl native (log Teff, logg) grid (shared by the semi-empirical library)
     OPEN(91,FILE=TRIM(SPS_HOME)//'/SPECTRA/'//TRIM(libdir)//'/logt.dat',&
           STATUS='OLD',iostat=stat,ACTION='READ')
     DO i=1,ndim_logt
        READ(91,*) speclib_logt(i)
     ENDDO
     CLOSE(91)
     OPEN(91,FILE=TRIM(SPS_HOME)//'/SPECTRA/'//TRIM(libdir)//'/logg.dat',&
           STATUS='OLD',iostat=stat,ACTION='READ')
     DO i=1,ndim_logg
        READ(91,*) speclib_logg(i)
     ENDDO
     CLOSE(91)
  ENDIF
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: spectral library logt/logg grid cannot be opened'
     STOP
  ENDIF

  !loop over [a/Fe]
  DO aa=1,nafeinit

     !read in each metallicity
     DO z=1,nzinit

        !get the absolute Z value for each z
        IF (aa.EQ.1) THEN

           IF (spec_type(1:3).EQ.'c3k') THEN
              READ(93,'(A5)') zlegend_str2(z)
              READ(zlegend_str2(z),'(F5.3)') zlegendinit(z)
              zlegendinit(z) = 10**zlegendinit(z)*zsol_spec
           ELSE
              READ(93,*) zlegendinit(z)
           ENDIF
        ENDIF
        WRITE(zstype,'(F6.4)') zlegendinit(z)

        !read in the spectral library
        IF (spec_type.EQ.'miles') THEN
           OPEN(92,FILE=TRIM(SPS_HOME)//'/SPECTRA/MILES/imiles_z'&
                //zstype//'.spectra.bin',FORM='UNFORMATTED',&
                STATUS='OLD',iostat=stat,ACTION='READ',access='direct',&
                recl=nspec_lib*ndim_logg*ndim_logt*4)
        ELSE IF (spec_type(1:3).EQ.'c3k') THEN
           OPEN(92,FILE=TRIM(SPS_HOME)//'/SPECTRA/C3K/'//TRIM(spec_type)//'/'//TRIM(spec_type)//&
                '_feh'//zlegend_str2(z)//'_afe'//afe_str(aa)//'.spec.bin',&
                FORM='UNFORMATTED',&
                STATUS='OLD',iostat=stat,ACTION='READ',access='direct',&
                recl=nspec_lib*ndim_logg*ndim_logt*4)
        ELSE IF (spec_type.EQ.'btsettl'.OR.spec_type.EQ.'semiemp') THEN
           !BT-Settl and semi-empirical libraries are [a/Fe]=0 only (nafeinit=1)
           OPEN(92,FILE=TRIM(SPS_HOME)//'/SPECTRA/'//TRIM(libdir)//'/'//spec_type//'_z'&
                //zstype//'.spectra.bin',FORM='UNFORMATTED',&
                STATUS='OLD',iostat=stat,ACTION='READ',access='direct',&
                recl=nspec_lib*ndim_logg*ndim_logt*4)
        ENDIF
        IF (stat.NE.0) THEN
           WRITE(*,*) 'SPS_SETUP ERROR: '//spec_type//&
                ' spectral library cannot be opened Z=', zstype
           STOP
        ENDIF

        IF (use_user_grid.EQ.1) THEN
           IF (.NOT.ALLOCATED(tmplib)) ALLOCATE(tmplib(nspec_lib,ndim_logt,ndim_logg))
           READ(92,rec=1) tmplib
           DO i=1,ndim_logt
              DO j=1,ndim_logg
                 IF (MAXVAL(tmplib(:,i,j)).LE.0.0) CYCLE
                 speclibinit(:,z,aa,i,j) = REAL(MAX(rebinarr(lib_lambda,&
                      REAL(tmplib(:,i,j),SP),spec_lambda),0.0_sp),KIND(1.0))
              ENDDO
           ENDDO
        ELSE
           READ(92,rec=1) speclibinit(:,z,aa,:,:)
        ENDIF
        CLOSE(92)

     ENDDO
  ENDDO

  CLOSE(93)

  ALLOCATE(speclib(nspec,nz,nafespec,ndim_logt,ndim_logg))
  speclib = 0.0

  !interpolate the input spectral library to the isochrone grid
  !notice that we're interpolating at fixed Z/Zsol even in cases
  !where the isochrones and spectra might have different Zsol. This might
  !in fact be the best thing to do.  Either way, its not ideal.
  !(the [a/Fe] axis of speclib has length nafespec = MIN(nafe,nafeinit))
  DO aa=1,nafespec
     DO z=1,nz

        i1 = MIN(MAX(locate(LOG10(zlegendinit/zsol_spec),&
             LOG10(zlegend(z)/zsol)),1),nzinit-1)
        dz = (LOG10(zlegend(z)/zsol)-LOG10(zlegendinit(i1)/zsol_spec)) / &
             (LOG10(zlegendinit(i1+1)/zsol_spec)-LOG10(zlegendinit(i1)/zsol_spec))
        dz = MIN(MAX(dz,0.0),1.0) !no extrapolation

        !both isochrones and spectra are solar-scaled
        IF (nafe.EQ.1.AND.nafeinit.EQ.1) THEN
           nafei = 1
        !both isochrones and spectra have [a/Fe] variation
        ELSE IF (nafe.GT.1.AND.nafeinit.GT.1) THEN
           IF (nafe.NE.nafeinit) THEN
              WRITE(*,*) 'SPS_SETUP ERROR: nafe NE nafeinit'
              STOP
           ENDIF
           nafei = aa
        !isochrones are solar-scaled but spectra are not
        ELSE IF (nafe.EQ.1.AND.nafeinit.GT.1) THEN
           nafei = afe_sol_indx
        !isochrones have afe variation but spectra do not
        ELSE IF (nafe.GT.1.AND.nafeinit.EQ.1) THEN
           nafei = 1
        ENDIF

        speclib(:,z,aa,:,:) = (1-dz)*LOG10(speclibinit(:,i1,nafei,:,:)+tiny_number) + &
             dz*LOG10(speclibinit(:,i1+1,nafei,:,:)+tiny_number)

        speclib(:,z,aa,:,:) = 10**speclib(:,z,aa,:,:)
        !(as for the hot-star grids below: nodes missing at a weighted bracketing metallicity)
        DO hj=1,ndim_logt
           DO hk=1,ndim_logg
              IF ((dz.LT.1.0.AND.MAXVAL(speclibinit(:,i1,nafei,hj,hk)).LE.tiny30).OR.&
                   (dz.GT.0.0.AND.MAXVAL(speclibinit(:,i1+1,nafei,hj,hk)).LE.tiny30)) &
                   speclib(:,z,aa,hj,hk) = 0.0
           ENDDO
        ENDDO

     ENDDO
  ENDDO

  DEALLOCATE(speclibinit)


  !--------------Read WMBasic Grid from JJ Eldridge----------------;

  !read in Teff and logg array
  IF (hot_spec_type.EQ.'wmbasic') THEN
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/WMBASIC.teff',&
         STATUS='OLD',iostat=stat1,ACTION='READ')
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/WMBASIC.logg',&
         STATUS='OLD',iostat=stat2,ACTION='READ')
  ELSE IF (hot_spec_type.EQ.'tlustyob') THEN
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/TLUSTY_OB/TLUSTYOB.teff',&
         STATUS='OLD',iostat=stat1,ACTION='READ')
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/TLUSTY_OB/TLUSTYOB.logg',&
         STATUS='OLD',iostat=stat2,ACTION='READ')
  ELSE IF (hot_spec_type.EQ.'powr') THEN
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR/PoWR.teff',&
         STATUS='OLD',iostat=stat1,ACTION='READ')
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR/PoWR.logg',&
         STATUS='OLD',iostat=stat2,ACTION='READ')
  ELSE IF (hot_spec_type.EQ.'brown') THEN 
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Brown1996/Brown1996.teff',&
         STATUS='OLD',iostat=stat1,ACTION='READ')
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Brown1996/Brown1996.logg',&
         STATUS='OLD',iostat=stat2,ACTION='READ')
  ELSE IF (hot_spec_type.EQ.'leitherer') THEN 
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Leitherer2010/Leitherer2010.teff',&
         STATUS='OLD',iostat=stat1,ACTION='READ')
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Leitherer2010/Leitherer2010.logg',&
         STATUS='OLD',iostat=stat2,ACTION='READ')
  ENDIF
  IF (stat1.NE.0.OR.stat2.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /Hot_spectra/*.teff or *.logg file cannot be opened'
     STOP
  ENDIF
  DO i=1,ndim_wmb_logt
     READ(93,*) wmb_logt(i)
  ENDDO
  DO i=1,ndim_wmb_logg
     READ(94,*) wmb_logg(i)
  ENDDO
  CLOSE(93)
  CLOSE(94)

  IF (hot_spec_type.EQ.'brown') THEN 
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Leitherer2010/Leitherer2010.teff',&
         STATUS='OLD',iostat=stat1,ACTION='READ')
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Leitherer2010/Leitherer2010.logg',&
         STATUS='OLD',iostat=stat2,ACTION='READ')
   IF (stat1.NE.0.OR.stat2.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /Hot_spectra/*.teff or *.logg file cannot be opened'
     STOP
   ENDIF
   DO i=1,ndim_wmb_logt2
      READ(93,*) wmb_logt2(i)
   ENDDO
   DO i=1,ndim_wmb_logg2
      READ(94,*) wmb_logg2(i)
   ENDDO  
   CLOSE(93)
   CLOSE(94)

   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR/PoWR.teff',&
         STATUS='OLD',iostat=stat1,ACTION='READ')
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR/PoWR.logg',&
         STATUS='OLD',iostat=stat2,ACTION='READ')
   IF (stat1.NE.0.OR.stat2.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /Hot_spectra/*.teff or *.logg file cannot be opened'
     STOP
   ENDIF
   DO i=1,ndim_wmb_logt3
      READ(93,*) wmb_logt3(i)
   ENDDO
   DO i=1,ndim_wmb_logg3
      READ(94,*) wmb_logg3(i)
   ENDDO  
   CLOSE(93)
   CLOSE(94)
  END IF

  IF (hot_spec_type.EQ.'wmbasic') THEN
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/WMBASIC_zlegend.dat',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (hot_spec_type.EQ.'tlustyob') THEN
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/TLUSTY_OB/TLUSTYOB_zlegend.dat',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (hot_spec_type.EQ.'powr') THEN
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR/PoWR_zlegend.dat',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (hot_spec_type.EQ.'brown') THEN
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Brown1996/Brown1996_zlegend.dat',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE IF (hot_spec_type.EQ.'leitherer') THEN
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Leitherer2010/Leitherer2010_zlegend.dat',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF

  DO z=1,nzwmb

     READ(93,*) zwmb(z)
     WRITE(zstype,'(F6.4)') zwmb(z)

     IF (hot_spec_type.EQ.'wmbasic') THEN
      OPEN(95,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/WMBASIC_z'//&
            zstype//'.spec',STATUS='OLD',iostat=stat,ACTION='READ')
     ELSE IF (hot_spec_type.EQ.'tlustyob') THEN
      OPEN(95,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/TLUSTY_OB/TLUSTYOBz'//&
            zstype//'.spec',STATUS='OLD',iostat=stat,ACTION='READ')
     ELSE IF (hot_spec_type.EQ.'powr') THEN
      OPEN(95,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR/PoWR_z'//&
            zstype//'.spec',STATUS='OLD',iostat=stat,ACTION='READ')
     ELSE IF (hot_spec_type.EQ.'brown') THEN
      OPEN(95,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Brown1996/Brown1996z'//&
            zstype//'.spec',STATUS='OLD',iostat=stat,ACTION='READ')
     ELSE IF (hot_spec_type.EQ.'leitherer') THEN
      OPEN(95,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Leitherer2010/Leitherer2010z'//&
            zstype//'.spec',STATUS='OLD',iostat=stat,ACTION='READ')
     ENDIF
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: /Hot_spectra/*.spec cannot be opened'
        STOP
     ENDIF
     DO i=1,nspec_wmb
      READ(95,*) wmb_lam(i), (wmb_specinit(i,:,j), j=1,ndim_wmb_logg)
     ENDDO
     CLOSE(95)

     !interpolate to the main spectral grid
     !NB: should be smoothing the models first to the resolution of the
     !input spectral grid
     DO i=1,ndim_wmb_logt
        DO j=1,ndim_wmb_logg
         wmbsi(:,z,i,j) = MAX(TOSPEC(wmb_lam,wmb_specinit(:,i,j)),tiny_number)
        ENDDO
     ENDDO

  ENDDO

  CLOSE(93)

  ALLOCATE(wmb_spec(nspec,nz,ndim_wmb_logt,ndim_wmb_logg))
  wmb_spec = 0.0

  !Now interpolate the input spectral library to the isochrone grid
  !notice that we're interpolating at fixed Z/Zsol even in cases
  !where the isochrones and spectra might have different Zsol. This might
  !in fact be the best thing to do.  Either way, its not ideal.
  DO z=1,nz

     i1 = MIN(MAX(locate(LOG10(zwmb/zsol_spec),&
          LOG10(zlegend(z)/zsol)),1),nzwmb-1)
     dz = (LOG10(zlegend(z)/zsol)-LOG10(zwmb(i1)/zsol_spec)) / &
          (LOG10(zwmb(i1+1)/zsol_spec)-LOG10(zwmb(i1)/zsol_spec))
     dz = MIN(MAX(dz,0.0),1.0) !no extrapolation!

     wmb_spec(:,z,:,:) = (1-dz)*LOG10(wmbsi(:,i1,:,:)+tiny_number) + &
          dz*LOG10(wmbsi(:,i1+1,:,:)+tiny_number)
     wmb_spec(:,z,:,:) = 10**wmb_spec(:,z,:,:)

     !a node present at only one of the two bracketing metallicities (where both carry weight)
     !is missing here: the log-interpolation with the empty node would otherwise give a spectrum
     !with its flux suppressed by orders of magnitude that still passes the 'present' test
     DO hj=1,ndim_wmb_logt
        DO hk=1,ndim_wmb_logg
           IF ((dz.LT.1.0.AND.MAXVAL(wmbsi(:,i1,hj,hk)).LE.tiny30).OR.&
                (dz.GT.0.0.AND.MAXVAL(wmbsi(:,i1+1,hj,hk)).LE.tiny30)) wmb_spec(:,z,hj,hk) = 0.0
        ENDDO
     ENDDO

  ENDDO

  IF (hot_spec_type.EQ.'brown') THEN
   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Leitherer2010/Leitherer2010_zlegend.dat',&
         STATUS='OLD',iostat=stat,ACTION='READ')

   DO z=1,nzwmb2

      READ(93,*) zwmb2(z)
      WRITE(zstype,'(F6.4)') zwmb2(z)
      OPEN(95,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Leitherer2010/Leitherer2010z'//&
            zstype//'.spec',STATUS='OLD',iostat=stat,ACTION='READ')
      IF (stat.NE.0) THEN
         WRITE(*,*) 'SPS_SETUP ERROR: /Hot_spectra/*.spec cannot be opened'
         STOP
      ENDIF
      DO i=1,nspec_wmb2
         READ(95,*) wmb_lam2(i), (wmb_specinit2(i,:,j), j=1,ndim_wmb_logg2)
      ENDDO
      CLOSE(95)

      !interpolate to the main spectral grid
      !NB: should be smoothing the models first to the resolution of the
      !input spectral grid
      DO i=1,ndim_wmb_logt2
         DO j=1,ndim_wmb_logg2
            wmbsi2(:,z,i,j) = MAX(TOSPEC(wmb_lam2,wmb_specinit2(:,i,j)),tiny_number)
         ENDDO
      ENDDO

   ENDDO

   CLOSE(93)

   ALLOCATE(wmb_spec2(nspec,nz,ndim_wmb_logt2,ndim_wmb_logg2))
   wmb_spec2 = 0.0

   !Now interpolate the input spectral library to the isochrone grid
   !notice that we're interpolating at fixed Z/Zsol even in cases
   !where the isochrones and spectra might have different Zsol. This might
   !in fact be the best thing to do.  Either way, its not ideal.
   DO z=1,nz

      i1 = MIN(MAX(locate(LOG10(zwmb2/zsol_spec),&
            LOG10(zlegend(z)/zsol)),1),nzwmb2-1)
      dz = (LOG10(zlegend(z)/zsol)-LOG10(zwmb2(i1)/zsol_spec)) / &
            (LOG10(zwmb2(i1+1)/zsol_spec)-LOG10(zwmb2(i1)/zsol_spec))
      dz = MIN(MAX(dz,0.0),1.0) !no extrapolation!

      wmb_spec2(:,z,:,:) = (1-dz)*LOG10(wmbsi2(:,i1,:,:)+tiny_number) + &
            dz*LOG10(wmbsi2(:,i1+1,:,:)+tiny_number)
      wmb_spec2(:,z,:,:) = 10**wmb_spec2(:,z,:,:)

      !a node present at only one of the two bracketing metallicities (where both carry weight)
      !is missing here: the log-interpolation with the empty node would otherwise give a spectrum
      !with its flux suppressed by orders of magnitude that still passes the 'present' test
      DO hj=1,ndim_wmb_logt2
         DO hk=1,ndim_wmb_logg2
            IF ((dz.LT.1.0.AND.MAXVAL(wmbsi2(:,i1,hj,hk)).LE.tiny30).OR.&
                 (dz.GT.0.0.AND.MAXVAL(wmbsi2(:,i1+1,hj,hk)).LE.tiny30)) wmb_spec2(:,z,hj,hk) = 0.0
         ENDDO
      ENDDO

   ENDDO

   OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR/PoWR_zlegend.dat',&
         STATUS='OLD',iostat=stat,ACTION='READ')

   DO z=1,nzwmb3

      READ(93,*) zwmb3(z)
      WRITE(zstype,'(F6.4)') zwmb3(z)
      OPEN(95,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR/PoWR_z'//&
            zstype//'.spec',STATUS='OLD',iostat=stat,ACTION='READ')
      IF (stat.NE.0) THEN
         WRITE(*,*) 'SPS_SETUP ERROR: /Hot_spectra/*.spec cannot be opened'
         STOP
      ENDIF
      DO i=1,nspec_wmb3
         READ(95,*) wmb_lam3(i), (wmb_specinit3(i,:,j), j=1,ndim_wmb_logg3)
      ENDDO
      CLOSE(95)

      !interpolate to the main spectral grid
      !NB: should be smoothing the models first to the resolution of the
      !input spectral grid
      DO i=1,ndim_wmb_logt3
         DO j=1,ndim_wmb_logg3
            wmbsi3(:,z,i,j) = MAX(TOSPEC(wmb_lam3,wmb_specinit3(:,i,j)),tiny_number)
         ENDDO
      ENDDO

   ENDDO

   CLOSE(93)

   ALLOCATE(wmb_spec3(nspec,nz,ndim_wmb_logt3,ndim_wmb_logg3))
   wmb_spec3 = 0.0

   !Now interpolate the input spectral library to the isochrone grid
   !notice that we're interpolating at fixed Z/Zsol even in cases
   !where the isochrones and spectra might have different Zsol. This might
   !in fact be the best thing to do.  Either way, its not ideal.
   DO z=1,nz

      i1 = MIN(MAX(locate(LOG10(zwmb3/zsol_spec),&
            LOG10(zlegend(z)/zsol)),1),nzwmb3-1)
      dz = (LOG10(zlegend(z)/zsol)-LOG10(zwmb3(i1)/zsol_spec)) / &
            (LOG10(zwmb3(i1+1)/zsol_spec)-LOG10(zwmb3(i1)/zsol_spec))
      dz = MIN(MAX(dz,0.0),1.0) !no extrapolation!

      wmb_spec3(:,z,:,:) = (1-dz)*LOG10(wmbsi3(:,i1,:,:)+tiny_number) + &
            dz*LOG10(wmbsi3(:,i1+1,:,:)+tiny_number)
      wmb_spec3(:,z,:,:) = 10**wmb_spec3(:,z,:,:)

      !a node present at only one of the two bracketing metallicities (where both carry weight)
      !is missing here: the log-interpolation with the empty node would otherwise give a spectrum
      !with its flux suppressed by orders of magnitude that still passes the 'present' test
      DO hj=1,ndim_wmb_logt3
         DO hk=1,ndim_wmb_logg3
            IF ((dz.LT.1.0.AND.MAXVAL(wmbsi3(:,i1,hj,hk)).LE.tiny30).OR.&
                 (dz.GT.0.0.AND.MAXVAL(wmbsi3(:,i1+1,hj,hk)).LE.tiny30)) wmb_spec3(:,z,hj,hk) = 0.0
         ENDDO
      ENDDO

   ENDDO

  END IF

  !-----------Read in TP-AGB Library from Lancon & Wood------------;

  !read in AGB Teff array for O-rich spectra
  OPEN(93,FILE=TRIM(SPS_HOME)//'/SPECTRA/AGB_spectra/Orich.teff',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /SPECTRA/AGB_spectra/'//&
          'Orich.teff cannot be opened'
     STOP
  ENDIF
  !burn the header
  READ(93,*) char
  READ(93,*) dumr1, tagb_logz_o
  DO i=1,n_agb_o
     READ(93,*) dumr1, tagb_logt_o(:,i)
  ENDDO
  CLOSE(93)

  !now interpolate the master Teff array to the particular Z array
  DO i=1,nz
     i1 = MIN(MAX(locate(tagb_logz_o,LOG10(zlegend(i)/zsol_spec)),1),22-1)
     dz = (LOG10(zlegend(i)/zsol_spec)-tagb_logz_o(i1)) / &
          (tagb_logz_o(i1+1)-tagb_logz_o(i1))
     agb_logt_o(i,:) = (1-dz)*tagb_logt_o(i1,:)+dz*tagb_logt_o(i1+1,:)

  ENDDO
  agb_logt_o = LOG10(agb_logt_o)

  !read in AGB Teff array for C-rich spectra
  OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/AGB_spectra/Crich.teff',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /SPECTRA/AGB_spectra/'//&
          'Crich.teff cannot be opened'
     STOP
  ENDIF
  !burn the header
  READ(94,*) char
  DO i=1,n_agb_c
     READ(94,*) dumr1, agb_logt_c(i)
  ENDDO
  CLOSE(94)
  agb_logt_c = LOG10(agb_logt_c)

  !read in TP-AGB O-rich spectra
  OPEN(95,FILE=TRIM(SPS_HOME)//'/SPECTRA/AGB_spectra/Orich.spec',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /AGB_spectra/'//&
          'Orich.spec '//'cannot be opened'
     STOP
  ENDIF
  DO i=1,nspec_agb
     READ(95,*) agb_lam(i),agb_specinit_o(i,:)
  ENDDO
  CLOSE(95)

  ALLOCATE(agb_spec_o(nspec,n_agb_o))  
  agb_spec_o = 0.0

  !interpolate to the main spectral grid
  DO i=1,n_agb_o
     agb_spec_o(:,i) = MAX(TOSPEC(agb_lam,agb_specinit_o(:,i)),tiny_number)
  ENDDO

  !read in TP-AGB C-rich spectra
  OPEN(96,FILE=TRIM(SPS_HOME)//'/SPECTRA/AGB_spectra/Crich.spec',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /AGB_spectra/'//&
          'Crich.spec '//'cannot be opened'
     STOP
  ENDIF
  DO i=1,nspec_agb
     READ(96,*) agb_lam(i),agb_specinit_c(i,:)
  ENDDO
  CLOSE(96)

  ALLOCATE(agb_spec_c(nspec,n_agb_c))
  agb_spec_c = 0.0

  !interpolate to the main spectral grid
  DO i=1,n_agb_c
     agb_spec_c(:,i) = MAX(TOSPEC(agb_lam,agb_specinit_c(:,i)),tiny_number)
  ENDDO

  !---------Read in Aringer carbon star library---------!

  !read in Aringer C-rich Teff grid
  OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/AGB_spectra/Crich_Aringer.teff',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /SPECTRA/AGB_spectra/'//&
          'Crich_Aringer.teff cannot be opened'
     STOP
  ENDIF
  !burn the header
  DO i=1,n_agb_car
     READ(94,*) agb_logt_car(i)
  ENDDO
  CLOSE(94)
  agb_logt_car = LOG10(agb_logt_car)

  !read in Aringer C-rich spectra
  OPEN(96,FILE=TRIM(SPS_HOME)//&
       '/SPECTRA/AGB_spectra/Crich_Aringer.spec',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /AGB_spectra/'//&
          'Crich_Aringer.spec '//'cannot be opened'
     STOP
  ENDIF
  DO i=1,nspec_aringer
     READ(96,*) aringer_lam(i),aringer_specinit(i,:)
  ENDDO
  CLOSE(96)

  ALLOCATE(agb_spec_car(nspec,n_agb_car))
  agb_spec_car = 0.0

  !interpolate to the main spectral grid
  DO i=1,n_agb_car
     agb_spec_car(:,i) = MAX(TOSPEC(aringer_lam,aringer_specinit(:,i)),tiny_number)
  ENDDO

  !------------read in post-AGB spectra from Rauch 2003------------;

  !read in post-AGB Teff array
  OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/ipagb.teff',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: Hot_spectra/ipagb.teff cannot be opened'
     STOP
  ENDIF
  DO i=1,ndim_pagb_logt
     READ(94,*) pagb_logt(i)
  ENDDO
  CLOSE(94)
  pagb_logt = LOG10(pagb_logt)

  !read in post-AGB logg array (if necessary)
  IF (pagb_do_logg.EQ.1) THEN
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/Rauch_PAGB/ipagb.logg',&
      STATUS='OLD',iostat=stat,ACTION='READ')
   IF (stat.NE.0) THEN
      WRITE(*,*) 'SPS_SETUP ERROR: Hot_spectra/Rauch_PAGB/ipagb.logg cannot be opened'
      STOP
   ENDIF
   DO i=1,ndim_pagb_logg
      READ(94,*) pagb_logg(i)
   ENDDO
   CLOSE(94)
  ENDIF

  !read in solar metallicity post-AGB spectra
  IF (pagb_do_logg.EQ.0) THEN
   OPEN(97,FILE=TRIM(SPS_HOME)//'&
         /SPECTRA/Hot_spectra/ipagb_solar.spec',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE 
   OPEN(97,FILE=TRIM(SPS_HOME)//'&
         /SPECTRA/Hot_spectra/Rauch_PAGB/ipagb_solar.spec',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /SPECTRA/Hot_spectra/'//&
          'ipagb.spec_solar cannot be opened'
     STOP
  ENDIF
  IF (pagb_do_logg.EQ.0) THEN
   DO i=1,nspec_pagb
      READ(97,*) pagb_lam(i),pagb_specinit(i,2,:,1)
   ENDDO
  ELSE
   DO i=1,nspec_pagb
      READ(97,*) pagb_lam(i),pagb_specinit(i,2,:,1),pagb_specinit(i,2,:,2),&
            pagb_specinit(i,2,:,3),pagb_specinit(i,2,:,4)
   ENDDO
  ENDIF
  CLOSE(97)


  !read in halo metallicity post-AGB spectra
  IF (pagb_do_logg.EQ.0) THEN
   OPEN(97,FILE=TRIM(SPS_HOME)//'&
         /SPECTRA/Hot_spectra/ipagb_halo.spec',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE 
   OPEN(97,FILE=TRIM(SPS_HOME)//'&
         /SPECTRA/Hot_spectra/Rauch_PAGB/ipagb_halo.spec',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: /SPECTRA/Hot_spectra/'//&
          'ipagb.spec_halo cannot be opened'
     STOP
  ENDIF
  IF (pagb_do_logg.EQ.0) THEN
   DO i=1,nspec_pagb
      READ(97,*) pagb_lam(i),pagb_specinit(i,1,:,1)
   ENDDO
  ELSE
   DO i=1,nspec_pagb
      READ(97,*) pagb_lam(i),pagb_specinit(i,1,:,1),pagb_specinit(i,1,:,2),&
            pagb_specinit(i,1,:,3),pagb_specinit(i,1,:,4)
   ENDDO
  ENDIF
  CLOSE(97)

  ALLOCATE(pagb_spec(nspec,2,ndim_pagb_logt,ndim_pagb_logg))
  pagb_spec = 0.0

  !interpolate to the main spectral array
  DO j=1,2
     DO i=1,ndim_pagb_logt
        DO k=1,ndim_pagb_logg
            pagb_spec(:,j,i,k) = MAX(TOSPEC(pagb_lam,pagb_specinit(:,j,i,k)),tiny_number)
        ENDDO
     ENDDO
  ENDDO

  !--------------read in WR spectra from Smith et al.--------------;

  !read in WR-N Teff array
  IF (hot_spec_type.EQ.'powr'.OR.hot_spec_type.EQ.'brown') THEN
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR_WN/PoWR_WN.teff',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/CMFGEN_WN.teff',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: Hot_spectra/CMFGEN_WN.teff cannot be opened'
     STOP
  ENDIF
  DO i=1,ndim_wr
     READ(94,*) wrn_logt(i)
  ENDDO
  CLOSE(94)

  !read in WR-C Teff array
  IF (hot_spec_type.EQ.'powr'.OR.hot_spec_type.EQ.'brown') THEN
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR_WC/PoWR_WC.teff',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE
   OPEN(94,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/CMFGEN_WC.teff',&
         STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: Hot_spectra/CMFGEN_WC.teff cannot be opened'
     STOP
  ENDIF
  DO i=1,ndim_wr
     READ(94,*) wrc_logt(i)
  ENDDO
  CLOSE(94)

  !read in WR-N spectra
  IF (hot_spec_type.EQ.'powr'.OR.hot_spec_type.EQ.'brown') THEN
   OPEN(97,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR_WN/PoWR_WN_Zall'//&
         '.spec',STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE
   OPEN(97,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/CMFGEN_WN_Zall'//&
         '.spec',STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: Hot_spectra/CMFGEN_WN_*.spec '//&
          'cannot be opened'
     STOP
  ENDIF
  READ(97,*) tlamwr
  DO j=1,nzwr
     DO i=1,ndim_wr
        READ(97,*) d1,twrzmet(j)
        READ(97,*) twrn(:,i,j)
     ENDDO
  ENDDO
  CLOSE(97)
  twrzmet = LOG10(twrzmet/zsol_spec)

  ALLOCATE(wrn_spec(nspec,ndim_wr,nz))
  wrn_spec = 0.0

  !interpolate to the main array
  DO j=1,nz
     i1 = MIN(MAX(locate(twrzmet,LOG10(zlegend(j)/zsol_spec)),1),SIZE(twrzmet)-1)
     dz = (LOG10(zlegend(j)/zsol_spec)-twrzmet(i1))/(twrzmet(i1+1)-twrzmet(i1))
     dz = MIN(MAX(dz,0.0),1.)
     DO i=1,ndim_wr
        tspecwr = (1-dz)*LOG10(twrn(:,i,i1)+tiny_number) + &
             dz*LOG10(twrn(:,i,i1+1)+tiny_number)
        wrn_spec(:,i,j) = TOSPECLOG(LOG10(tlamwr),tspecwr)-tiny_number
     ENDDO
  ENDDO

  !read in WR-C spectra
  IF (hot_spec_type.EQ.'powr'.OR.hot_spec_type.EQ.'brown') THEN
   OPEN(97,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/PoWR_WC/PoWR_WC_Zall'//&
         '.spec',STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE
   OPEN(97,FILE=TRIM(SPS_HOME)//'/SPECTRA/Hot_spectra/CMFGEN_WC_Zall'//&
         '.spec',STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: Hot_spectra/CMFGEN_WC_*.spec '//&
          'cannot be opened'
     STOP
  ENDIF
  READ(97,*) tlamwr
  DO j=1,nzwr
     DO i=1,ndim_wr
        READ(97,*) d1,twrzmet(j)
        READ(97,*) twrc(:,i,j)
     ENDDO
  ENDDO
  CLOSE(97)
  twrzmet = LOG10(twrzmet/zsol_spec)

  ALLOCATE(wrc_spec(nspec,ndim_wr,nz))
  wrc_spec = 0.0

  !interpolate to the main array
  DO j=1,nz
     i1 = MIN(MAX(locate(twrzmet,LOG10(zlegend(j)/zsol_spec)),1),SIZE(twrzmet)-1)
     dz = (LOG10(zlegend(j)/zsol_spec)-twrzmet(i1))/(twrzmet(i1+1)-twrzmet(i1))
     dz = MIN(MAX(dz,0.0),1.)
     DO i=1,ndim_wr
        tspecwr = (1-dz)*LOG10(twrc(:,i,i1)+tiny_number) + &
             dz*LOG10(twrc(:,i,i1+1)+tiny_number)
        wrc_spec(:,i,j) = TOSPECLOG(LOG10(tlamwr),tspecwr)-tiny_number
     ENDDO
  ENDDO

  !----------------------------------------------------------------!
  !--------------------Read in isochrones--------------------------!
  !----------------------------------------------------------------!

  DO aa=1,nafe

     !read in all metallicities
     DO z=zmin,zmax

        n_isoc = 0
        WRITE(zstype,'(F6.4)') zlegend(z)

        !open Padova isochrones
        IF (isoc_type.EQ.'pdva') OPEN(97,FILE=TRIM(SPS_HOME)//&
             '/ISOCHRONES/Padova/Padova2007/isoc_z'//&
             zstype//'.dat',STATUS='OLD', IOSTAT=stat,ACTION='READ')
        !open PARSEC isochrones
        IF (isoc_type.EQ.'prsc') OPEN(97,FILE=TRIM(SPS_HOME)//&
             '/ISOCHRONES/PARSEC/isoc_z'//&
             zstype//'.dat',STATUS='OLD', IOSTAT=stat,ACTION='READ')
        !open MIST isochrones
        IF (isoc_type.EQ.'mist'.AND.mist_stock.EQ.1) OPEN(97,FILE=&
             TRIM(SPS_HOME)//'/ISOCHRONES/'//TRIM(mist_dir)//'/isoc_z'//&
             TRIM(zlegend_str(z))//'.dat',STATUS='OLD',&
             IOSTAT=stat,ACTION='READ')
        IF (isoc_type.EQ.'mist'.AND.mist_stock.EQ.0) OPEN(97,FILE=&
             TRIM(SPS_HOME)//'/ISOCHRONES/'//TRIM(mist_dir)//'/isoc_feh_'//&
             TRIM(zlegend_str(z))//'_afe_'&
             //afe_str_iso(aa)//'_vvcrit0.4_full.dat',STATUS='OLD',&
             IOSTAT=stat,ACTION='READ')
        !open BaSTI isochrones
        IF (isoc_type.EQ.'bsti') OPEN(97,FILE=TRIM(SPS_HOME)//&
             '/ISOCHRONES/BaSTI/isoc_z'//zstype//'.dat',STATUS='OLD',&
             IOSTAT=stat,ACTION='READ')
        !open Geneva isochrones
        IF (isoc_type.EQ.'gnva') OPEN(97,FILE=TRIM(SPS_HOME)//&
             '/ISOCHRONES/Geneva/isoc_z'//zstype//'.dat',STATUS='OLD',&
             IOSTAT=stat,ACTION='READ')
        !open Geneva isochrones with rotation
        IF (isoc_type.EQ.'gnvr') OPEN(97,FILE=TRIM(SPS_HOME)//&
             '/ISOCHRONES/Geneva_rot/isoc_z'//zstype//'.dat',STATUS='OLD',&
             IOSTAT=stat,ACTION='READ')

        IF (stat.NE.0) THEN
           WRITE(*,*) 'SPS_SETUP ERROR: isochrone files cannot be opened'
           STOP
        END IF

        DO i=1,nlines

           READ(97,*,IOSTAT=stat) char
           IF (stat.NE.0) GOTO 20

           IF (char.EQ.'#') THEN
              m = 1
           ELSE

              IF (m.EQ.1) n_isoc = n_isoc+1
              BACKSPACE(97)
              IF (m.GT.nm) THEN
                 WRITE(*,*) 'SPS_SETUP ERROR: number of mass points GT nm'
                 STOP
              ENDIF
              IF (isoc_type.EQ.'mist') THEN
                 READ(97,*,IOSTAT=stat) logage,mini_isoc(z,aa,n_isoc,m),&
                      mact_isoc(z,aa,n_isoc,m),logl_isoc(z,aa,n_isoc,m),&
                      logt_isoc(z,aa,n_isoc,m),logg_isoc(z,aa,n_isoc,m),&
                      ffco_isoc(z,aa,n_isoc,m),phase_isoc(z,aa,n_isoc,m),&
                      lmdot_isoc(z,aa,n_isoc,m)
              ELSE
                 READ(97,*,IOSTAT=stat) logage,mini_isoc(z,aa,n_isoc,m),&
                      mact_isoc(z,aa,n_isoc,m),logl_isoc(z,aa,n_isoc,m),&
                      logt_isoc(z,aa,n_isoc,m),logg_isoc(z,aa,n_isoc,m),&
                      ffco_isoc(z,aa,n_isoc,m),phase_isoc(z,aa,n_isoc,m)
                 lmdot_isoc(z,aa,n_isoc,m)=-99.
              ENDIF
              IF (stat.NE.0) GOTO 20
              IF (m.EQ.1) timestep_isoc(z,aa,n_isoc) = logage
              nmass_isoc(z,aa,n_isoc) = nmass_isoc(z,aa,n_isoc)+1
              m = m+1

           ENDIF

        ENDDO

        WRITE(*,*) 'SPS_SETUP ERROR: didnt finish reading in the isochrones!'
        STOP

20      CONTINUE
        CLOSE(97)

        IF (n_isoc.NE.nt) THEN
           WRITE(*,*) 'SPS_SETUP ERROR: number of isochrones NE nt',n_isoc,nt
           STOP
        ENDIF

     ENDDO
  ENDDO

  !this is necessary because Geneva does not extend below 1.0 Msun
  !see imf_weight.f90 for details
  IF (isoc_type.EQ.'gnva') THEN
     imf_lower_bound = MINVAL(mini_isoc(zmin,1,1,1:nmass_isoc(zmin,1,1)))*0.99
  ELSE IF (isoc_type.EQ.'gnvr') THEN 
     imf_lower_bound = 0.80
  ELSE
     imf_lower_bound = imf_lower_limit
  ENDIF

  ENDIF

  !read in the DRO3 (Dorman, Rood & O'Connell 1993) blue-HB point sets: every
  !model of the blue DRO3 tracks with steady-state weights p(track)*dt
  !(written by ISOCHRONES/DRO3/format_dro3_steady.py)
  DO z=1,nz_dro

   WRITE(zstype1, '(I1)') z-1
   OPEN(97, FILE=TRIM(SPS_HOME)//'/ISOCHRONES/DRO3/dro3_comp'//zstype1//'_steady.dat',STATUS='OLD',&
       IOSTAT=stat,ACTION='READ')
   IF (stat.NE.0) THEN
      WRITE(*,*) 'SPS_SETUP ERROR: DRO3 file dro3_comp'//zstype1//'_steady.dat cannot be opened'
      STOP
   ENDIF

   n_isoc_dro = 0
   DO i=1,nlines
      READ(97,*,IOSTAT=stat) char
      IF (stat.NE.0) GOTO 30
      IF (char.EQ.'#') CYCLE
      BACKSPACE(97)
      n_isoc_dro = n_isoc_dro + 1
      IF (n_isoc_dro.GT.nm_dro) THEN
         WRITE(*,*) 'SPS_SETUP ERROR: number of DRO3 points GT nm_dro',z-1,nm_dro
         STOP
      ENDIF
      !columns: track Mzahb Menv age_zahb dt weight Yc logL logT logg logR Msh logTc logrhoc Y Z
      READ(97,*,IOSTAT=stat) junk,mact_dro(z,n_isoc_dro),junk,junk,junk,&
           w_dro(z,n_isoc_dro),junk,logl_dro(z,n_isoc_dro),logt_dro(z,n_isoc_dro),&
           logg_dro(z,n_isoc_dro)
      IF (stat.NE.0) THEN
         WRITE(*,*) 'SPS_SETUP ERROR: bad line in DRO3 file for comp',z-1
         STOP
      ENDIF
   ENDDO
   WRITE(*,*) 'SPS_SETUP ERROR: didnt finish reading the DRO3 file for comp',z-1
   STOP

30 CONTINUE
   CLOSE(97)
   npts_dro(z) = n_isoc_dro
   IF (npts_dro(z).LT.1.OR.ABS(SUM(w_dro(z,1:npts_dro(z)))-1.0).GT.1E-3) THEN
      WRITE(*,*) 'SPS_SETUP ERROR: DRO3 comp',z-1,' has',npts_dro(z),&
           ' points with total weight',SUM(w_dro(z,1:npts_dro(z)))
      STOP
   ENDIF
   !renormalise exactly (the file stores 6 significant digits)
   w_dro(z,1:npts_dro(z)) = w_dro(z,1:npts_dro(z))/SUM(w_dro(z,1:npts_dro(z)))

  ENDDO

  !----------------------------------------------------------------!
  !--------Read in dust emission spectra from Draine & Li----------!
  !----------------------------------------------------------------!
  ALLOCATE(dustem2_dustem(nspec,nqpah_dustem,numin_dustem*2))
  dustem2_dustem = 0.0

  DO k=1,nqpah_dustem
     WRITE(sqpah,'(I1)') k-1
     IF (k-1.EQ.10) THEN
        OPEN(99,FILE=TRIM(SPS_HOME)//'/dust/dustem/'//TRIM(str_dustem)//&
             '_MW3.1_100.dat',STATUS='OLD',iostat=stat,ACTION='READ')
     ELSE
        OPEN(99,FILE=TRIM(SPS_HOME)//'/dust/dustem/'//TRIM(str_dustem)//&
             '_MW3.1_'//sqpah//'0.dat',STATUS='OLD',iostat=stat,ACTION='READ')
     ENDIF
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: error opening dust emission file'
        STOP
     ENDIF
     DO i=1,2  !burn the header
        READ(99,*)
     ENDDO
     DO i=1,ndim_dustem
        READ(99,*,IOSTAT=stat) lambda_dustem(i),dustem_dustem(i,:)
        IF (stat.NE.0) THEN
           WRITE(*,*) 'SPS_SETUP ERROR: error during dust emission read'
           STOP
        ENDIF
     ENDDO
     CLOSE(99)
     lambda_dustem = lambda_dustem*1E4  !convert to Ang

     !now interpolate the dust spectra onto the master wavelength array
     DO j=1,numin_dustem*2
        !the dust models only extend to 1um
        jj = locate(spec_lambda/1E4,one)
        IF (use_user_grid.EQ.1) THEN
           dustem2_dustem(jj:,k,j) = rebinarr(lambda_dustem,&
                dustem_dustem(:,j),spec_lambda(jj:))
        ELSE
           dustem2_dustem(jj:,k,j) = linterparr(lambda_dustem,&
                dustem_dustem(:,j),spec_lambda(jj:))
        ENDIF
     ENDDO

  ENDDO

  !----------------------------------------------------------------!
  !-------------Read in circumstellar AGB dust models--------------!
  !----------------------------------------------------------------!

  !O-rich spectra
  OPEN(99,FILE=TRIM(SPS_HOME)//'/dust/dusty/Orich_dusty.spec',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: error opening dusty models'
     STOP
  ENDIF

  !number of wavelength points in the AGB grid
  READ(99,*) nlam
  !read in the wavelength grid
  READ(99,*,IOSTAT=stat) lambda_dagb(1:nlam)

  lambda_dagb(1:nlam) = lambda_dagb(1:nlam)

  ALLOCATE(flux_dagb(nspec,2,nteff_dagb,ntau_dagb))
  flux_dagb = 0.0

  DO i=1,nteff_dagb
     DO j=1,ntau_dagb
        READ(99,*,IOSTAT=stat) teff_dagb(1,i), tau1_dagb(1,j)
        READ(99,*,IOSTAT=stat) fluxin_dagb(1:nlam)
        IF (stat.NE.0) THEN
           WRITE(*,*) 'SPS_SETUP ERROR: error reading dusty models'
           STOP
        ENDIF
        !interpolate the dust spectra onto the master wavelength array
        jj = MAX(locate(spec_lambda,lambda_dagb(1)),1)
        flux_dagb(jj:,1,i,j) = linterparr(lambda_dagb(1:nlam),&
             fluxin_dagb(1:nlam),spec_lambda(jj:))
     ENDDO
  ENDDO
  CLOSE(99)

  !C-rich spectra
  OPEN(99,FILE=TRIM(SPS_HOME)//'/dust/dusty/Crich_dusty.spec',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: error opening dusty models'
     STOP
  ENDIF

  !number of wavelength points in the AGB grid
  READ(99,*) nlam
  !read in the wavelength grid
  READ(99,*,IOSTAT=stat) lambda_dagb(1:nlam)

  DO i=1,nteff_dagb
     DO j=1,ntau_dagb
        READ(99,*,IOSTAT=stat) teff_dagb(2,i), tau1_dagb(2,j)
        READ(99,*,IOSTAT=stat) fluxin_dagb(1:nlam)
        IF (stat.NE.0) THEN
           WRITE(*,*) 'SPS_SETUP ERROR: error reading dusty models'
           STOP
        ENDIF
        !interpolate the dust spectra onto the master wavelength array
        jj = MAX(locate(spec_lambda,lambda_dagb(1)),1)
        flux_dagb(jj:,2,i,j) = linterparr(lambda_dagb(1:nlam),&
             fluxin_dagb(1:nlam),spec_lambda(jj:))
     ENDDO
  ENDDO
  CLOSE(99)

  !----------------------------------------------------------------!
  !--------------------Set up AGN dust model-----------------------!
  !----------------------------------------------------------------!

  !models from Nenkova et al. 2008

  OPEN(99,FILE=TRIM(SPS_HOME)//'/dust/Nenkova08_y010_torusg_n10_q2.0.dat',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: error opening AGN dust models'
     STOP
  ENDIF

  !burn the header
  DO i=1,3
     READ(99,*)
  ENDDO

  !read in the optical depths
  READ(99,*) agndust_tau

  DO i=1,nagndust_spec
     READ(99,*) agndust_lam(i),agndust_specinit(i,:)
  ENDDO

  ALLOCATE(agndust_spec(nspec,nagndust))
  agndust_spec = 0.0

  i1 = MAX(locate(spec_lambda,agndust_lam(1)),1)
  i2 = locate(spec_lambda,agndust_lam(nagndust_spec))
  DO i=1,nagndust
     agndust_spec(i1:i2,i) = 10**linterparr(LOG10(agndust_lam),&
          LOG10(agndust_specinit(:,i)+tiny30),LOG10(spec_lambda(i1:i2)))-tiny30
  ENDDO


  !----------------------------------------------------------------!
  !----------------Set up nebular emission arrays------------------!
  !----------------------------------------------------------------!

  ALLOCATE(neb_res_min(nspec))
  neb_res_min = 0.0

  IF (isoc_type.EQ.'mist'.OR.isoc_type.EQ.'pdva'.OR.&
     isoc_type.EQ.'prsc'.OR.isoc_type.EQ.'bpss') THEN

     !read in nebular continuum arrays.  Units are Lsun/Hz/Q
     IF (cloudy_dust.EQ.1) THEN
        OPEN(99,FILE=TRIM(SPS_HOME)//'/nebular/ZAU_WD_'//isoc_type//'.cont',&
             STATUS='OLD',iostat=stat,ACTION='READ')
     ELSE
        OPEN(99,FILE=TRIM(SPS_HOME)//'/nebular/ZAU_ND_'//isoc_type//'.cont',&
             STATUS='OLD',iostat=stat,ACTION='READ')
     ENDIF
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: nebular cont file cannot be opened. '
        STOP
     ENDIF
     !burn the header
     READ(99,*)

     ALLOCATE(nebem_cont(nspec,nebnz,nebnage,nebnip))
     nebem_cont = 0.0

     !read the wavelength array
     READ(99,*) readlambneb
     DO i=1,nebnz
        DO j=1,nebnage
           DO k=1,nebnip
              READ(99,*,iostat=stat) nebem_logz(i),nebem_age(j),nebem_logu(k)
              READ(99,*,iostat=stat) readcontneb
              !interpolate onto the main wavelength grid
              !some values in the table are 0.0, set a floor of 1E-95
              nebem_cont(:,i,j,k) = linterparr(readlambneb,&
                   LOG10(readcontneb+10**(-95.d0)),spec_lambda)
           ENDDO
        ENDDO
     ENDDO
     CLOSE(99)

     !read in nebular emission line luminosities.  Units are Lsun/Q
     IF (cloudy_dust.EQ.1) THEN
        OPEN(99,FILE=TRIM(SPS_HOME)//'/nebular/ZAU_WD_'//isoc_type//'.lines',&
             STATUS='OLD',iostat=stat,ACTION='READ')
     ELSE
        OPEN(99,FILE=TRIM(SPS_HOME)//'/nebular/ZAU_ND_'//isoc_type//'.lines',&
             STATUS='OLD',iostat=stat,ACTION='READ')
     ENDIF
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: nebular line file cannot be opened. Only available for Padova or MIST isochrones.'
        STOP
     ENDIF
     !burn the header
     READ(99,*)
     !read the wavelength array
     READ(99,*) nebem_line_pos
     DO i=1,nebnz
        DO j=1,nebnage
           DO k=1,nebnip
              READ(99,*,iostat=stat) nebem_logz(i),nebem_age(j),nebem_logu(k)
              READ(99,*,iostat=stat) nebem_line(:,i,j,k)
           ENDDO
        ENDDO
     ENDDO
     CLOSE(99)

     !convert the nebem_age array to log(age), and log the emission arrays
     nebem_age  = LOG10(nebem_age)
     nebem_line = LOG10(nebem_line + 10**(-95.d0))

     !define the minimum resolution of the emission lines
     !based on the resolution of the spectral library,
     !but at least 2 pixels. Units are sigma in AA
     DO i=1,nemline
        j = MIN(MAX(locate(spec_lambda,nebem_line_pos(i)),1),nspec-1)
        dlam = spec_lambda(j+1)-spec_lambda(j) ! pixel size in AA
        ! minimum sigma corresponds to 2 pixels per fwhm (i.e. 2/2.35 pixels per sigma)
        dlam = dlam*2/2.355*nebular_smooth_factor
        neb_res_min(i) = max(dlam, nebem_line_pos(i) * ABS(spec_res(j))/clight*1E13)
        !write(*, *) i, dlam, neb_res_min(i), spec_res(j)
     ENDDO

     ALLOCATE(gaussnebarr(nspec,nemline))
     gaussnebarr = 0.0

     !set up a "master" array of normalized Gaussians
     !this makes the code much faster
     IF (setup_nebular_gaussians.EQ.1) THEN
        DO i=1,nemline
         ! Smoothing is handled by smoothspec on the combined stars+neb after the SSP/CSP is generated!
         !   IF (smooth_velocity.EQ.1) THEN
         !      !smoothing variable is km/s
         !      dlam = nebem_line_pos(i)*nebular_smooth_init/clight*1E13
         !   ELSE
         !      !smoothing variable is A
         !      dlam = nebular_smooth_init
         !   ENDIF
         !  !broaden the line to at least the pixel width
         !  !of the spectrum (x2).
         !  dlam = MAX(dlam,neb_res_min(i)*2)
           !broaden the line by the library resolution at this wavelength
           !or by the sigma corresponding to 2 pixels/FWHM, whichever is larger.
           dlam = neb_res_min(i)
           gaussnebarr(:,i) = 1/SQRT(2*mypi)/dlam*&
                EXP(-(spec_lambda-nebem_line_pos(i))**2/2/dlam**2) / &
                clight*nebem_line_pos(i)**2
        ENDDO
     ENDIF

  ENDIF

  !----------------------------------------------------------------!
  !------------------Set up X-ray nebular --------------------!
  !----------------------------------------------------------------!

  IF (isoc_type.EQ.'bpss') THEN
      !read in nebular continuum arrays.  Units are Lsun/Hz/Q
      IF (cloudy_dust.EQ.1) THEN
         OPEN(99,FILE=TRIM(SPS_HOME)//'/nebular/ZAU_WX_WD_'//isoc_type//'.cont',&
               STATUS='OLD',iostat=stat,ACTION='READ')
      ELSE
         OPEN(99,FILE=TRIM(SPS_HOME)//'/nebular/ZAU_WX_ND_'//isoc_type//'.cont',&
               STATUS='OLD',iostat=stat,ACTION='READ')
      ENDIF
      IF (stat.NE.0) THEN
         WRITE(*,*) 'SPS_SETUP ERROR: nebular cont file cannot be opened. '
         STOP
      ENDIF
      !burn the header
      READ(99,*)

      ALLOCATE(xnebem_cont(nspec,nebnz,nebnage,nebnip))
      xnebem_cont = 0.0

      !read the wavelength array
      READ(99,*) readlambneb
      DO i=1,nebnz
         DO j=1,nebnage
            DO k=1,nebnip
               READ(99,*,iostat=stat) nebem_logz(i),nebem_age(j),nebem_logu(k)
               READ(99,*,iostat=stat) readcontneb
               !interpolate onto the main wavelength grid
               !some values in the table are 0.0, set a floor of 1E-95
               xnebem_cont(:,i,j,k) = linterparr(readlambneb,&
                     LOG10(readcontneb+10**(-95.d0)),spec_lambda)
            ENDDO
         ENDDO
      ENDDO
      CLOSE(99)

      !read in nebular emission line luminosities.  Units are Lsun/Q
      IF (cloudy_dust.EQ.1) THEN
         OPEN(99,FILE=TRIM(SPS_HOME)//'/nebular/ZAU_WX_WD_'//isoc_type//'.lines',&
               STATUS='OLD',iostat=stat,ACTION='READ')
      ELSE
         OPEN(99,FILE=TRIM(SPS_HOME)//'/nebular/ZAU_WX_ND_'//isoc_type//'.lines',&
               STATUS='OLD',iostat=stat,ACTION='READ')
      ENDIF
      IF (stat.NE.0) THEN
         WRITE(*,*) 'SPS_SETUP ERROR: nebular line file cannot be opened. Only available for Padova or MIST isochrones.'
         STOP
      ENDIF
      !burn the header
      READ(99,*)
      !read the wavelength array
      READ(99,*) nebem_line_pos
      DO i=1,nebnz
         DO j=1,nebnage
            DO k=1,nebnip
               READ(99,*,iostat=stat) nebem_logz(i),nebem_age(j),nebem_logu(k)
               READ(99,*,iostat=stat) xnebem_line(:,i,j,k)
            ENDDO
         ENDDO
      ENDDO
      CLOSE(99)

      !convert the nebem_age array to log(age), and log the emission arrays
      nebem_age  = LOG10(nebem_age)
      xnebem_line = LOG10(xnebem_line+10**(-95.d0))
   ENDIF


  !----------------------------------------------------------------!
  !------------------Set up X-ray binary arrays--------------------!
  !----------------------------------------------------------------!

  OPEN(98,FILE=TRIM(SPS_HOME)//'/SPECTRA/xrb/xsp.lambda',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: xsp.lambda cannot be opened'
     STOP
  ENDIF

  DO i=1,nspec_xrb
     READ(98,*) lam_xrb(i)
  ENDDO

  CLOSE(98)

  ages_xrb = LOG10((/1.0,2.0,3.0,4.0,5.0,8.0,10.0,12.6,16.0,20.0/))+6.0
  zmet_xrb = (/-1.3,-1.0,-0.8,-0.7,-0.5,-0.4,-0.3,-0.2,+0.0,+0.2,+0.3/)

  zz_str_xrb = (/'-1.30','-1.00','-0.80','-0.70','-0.50','-0.40','-0.30','-0.20','+0.00','+0.20','+0.30'/)

  DO j=1,nz_xrb
     OPEN(98,FILE=TRIM(SPS_HOME)//'/SPECTRA/xrb/xsp_feh'//zz_str_xrb(j)&
          //'.spec',STATUS='OLD',iostat=stat,ACTION='READ')
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: xsp_feh'//zz_str_xrb(j)//&
             '.spec cannot be opened'
        STOP
     ENDIF
     DO i=1,nt_xrb
        READ(98,*) tspec_xrb
        !interpolate to the main wavelength array
        spec_xrb(:,i,j) = MAX(TOSPEC(lam_xrb,tspec_xrb),tiny_number)
     ENDDO
     CLOSE(98)
  ENDDO

  !convert to Lsun/Hz/Msun
  spec_xrb = spec_xrb * lsun

  !----------------------------------------------------------------!
  !-------------------Set up magnitude info------------------------!
  !----------------------------------------------------------------!

  !read in Vega-like star (lambda, Flambda)
  !(this is actually a Kurucz (1992) model for Vega)
  OPEN(98,FILE=TRIM(SPS_HOME)//'/SPECTRA/A0V_KURUCZ_92.SED',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: SPECTRA/A0V_KURUCZ_92.SED cannot be opened'
     STOP
  ENDIF
  !burn the header
  READ(98,*)
  DO i=1,ntlam
     READ(98,*) tvega_lam(i), tvega_spec(i)
  ENDDO
  CLOSE(98)

  !interpolate the Vega spectrum onto the wavelength grid
  !and convert to fnu
  jj = locate(vega_spec,tvega_lam(ntlam))
  vega_spec(:jj) = 10**linterparr(LOG10(tvega_lam),&
          LOG10(tvega_spec+tiny_number),LOG10(spec_lambda(:jj)))
  vega_spec = vega_spec*spec_lambda**2
  vega_spec(jj+1:) = tiny_number

  !read in Solar spectrum; units are fnu, flux is appropriate for
  !deriving absolute magnitudes.  spectrum from STScI, extrapolated
  !beyond 2.5um with a blackbody.
  OPEN(98,FILE=TRIM(SPS_HOME)//'/SPECTRA/SUN_STScI.SED',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  IF (stat.NE.0) THEN
     WRITE(*,*) 'SPS_SETUP ERROR: SPECTRA/SUN_STScI.SED cannot be opened'
     STOP
  END IF
  DO i=1,ntlam
     READ(98,*) tsun_lam(i), tsun_spec(i)
  ENDDO
  CLOSE(98)

  !interpolate the Solar spectrum onto the wavelength grid
  jj = locate(sun_spec,tsun_lam(ntlam))
  sun_spec(:jj) = 10**linterparr(LOG10(tsun_lam),&
          LOG10(tsun_spec+tiny_number),LOG10(spec_lambda(:jj)))
  sun_spec(jj+1:) = tiny_number

  !read in and set up band-pass filters
  IF (TRIM(alt_filter_file).EQ.'') THEN
     OPEN(99,FILE=TRIM(SPS_HOME)//'/data/allfilters.dat',&
          STATUS='OLD',iostat=stat,ACTION='READ')
  ELSE
     OPEN(99,FILE=TRIM(SPS_HOME)//'/data/'//TRIM(alt_filter_file),&
          STATUS='OLD',iostat=stat,ACTION='READ')
  ENDIF
  READ(99,*)


  ALLOCATE(bands(nspec,nbands))
  bands = 0.0

  !loop over all the transmission filters
  DO i=1,nbands

     jj=0
     readlamb = 0.0
     readband = 0.0
     DO j=1,50000
        READ(99,*,iostat=stat) d1,d2
        IF (stat.NE.0) GOTO 909
        IF (jj.EQ.0) THEN
           jj = jj+1
           readlamb(jj) = d1
           !force the transmission to be GE 0
           readband(jj) = MAX(d2,0.0)
        ELSE
           !only read unique lambda points
           IF (readlamb(jj).NE.d1) THEN
              jj = jj+1
              readlamb(jj) = d1
              !force the transmission to be GE 0
              readband(jj) = MAX(d2,0.0)
           ENDIF
        ENDIF
     ENDDO

909  CONTINUE

     IF (j.GE.50000) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: did not finish reading in filter ',i
        STOP
     ENDIF
     IF (jj.EQ.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: error during filter definition read-in',i
        STOP
     ENDIF

     !interpolate the filter onto the master wavelength array
     i1 = MAX(locate(spec_lambda,readlamb(1)),1)
     i2 = locate(spec_lambda,readlamb(jj))
     IF (i1.NE.i2) bands(i1:i2,i) = &
          linterparr(readlamb(1:jj),readband(1:jj),spec_lambda(i1:i2))

     !normalize
     dumr1 = TSUM(spec_lambda,bands(:,i)/spec_lambda)
     !in this case the band is entirely outside the wavelength array
     IF (dumr1.LE.tiny_number) dumr1=1.0
     bands(:,i) = bands(:,i) / dumr1
     bands(:,i) = MAX(bands(:,i),0.0)  !force no negative values

     !compute absolute magnitude of the Sun
     magsun(i) = TSUM(spec_lambda,sun_spec*bands(:,i)/spec_lambda)
     IF (magsun(i).LT.2*tiny_number) THEN
        magsun(i) = 99.0
     ELSE
        magsun(i) = -2.5*LOG10(magsun(i)) - 48.60
     ENDIF

     !compute mags of Vega
     magvega(i) = TSUM(spec_lambda,vega_spec*bands(:,i)/spec_lambda)
     IF (magvega(i).LE.tiny_number) THEN
        magvega(i) = 99.0
     ELSE
        magvega(i) = -2.5 * LOG10(magvega(i)) - 48.60
     ENDIF

     !put Sun magnitudes in the Vega system if keyword is set
     IF (compute_vega_mags.EQ.1.AND.magsun(i).NE.99.0) &
          magsun(i) = (magsun(i)-magsun(1)) - &
          (magvega(i)-magvega(1)) + magsun(1)

  ENDDO
  CLOSE(99)

  !only execute this loop for the standard filter list
  IF (TRIM(alt_filter_file).EQ.'') THEN
     !normalize the IRAC, PACS, SPIRE, and IRAS photometry to nu*fnu=const
     !Note: this turns out to be irrelevant and is the result of rather
     !confusing documentation on the IRAC website
     lami = (/3.550,4.493,5.731,7.872,70.0,100.0,160.0,250.0,350.0,500.0,&
          12.0,25.0,60.0,100.0/)*1E4
     ind=(/53,54,55,56,95,96,97,98,99,100,101,102,103,104/)
     DO j=1,14
        IF (ind(j).GT.nbands) THEN
           WRITE(*,*) 'SPS_SETUP ERROR: trying to index a filter that does not exist!'
           EXIT
        ENDIF
        d = TSUM(spec_lambda,(spec_lambda/lami(j))**(-1.0)*bands(:,ind(j))/&
             spec_lambda)
        bands(:,ind(j)) = bands(:,ind(j)) / MAX(d,tiny_number)
     ENDDO

     !normalize the MIPS photometry to a BB (beta=2)
     !this part is *not* irrelevant.
     lami(1:3) = (/23.68,71.42,155.9/)*1E4
     ind(1:3)  = (/90,91,92/)
     DO j=1,3
        IF (ind(j).GT.nbands) THEN
           WRITE(*,*) 'SPS_SETUP ERROR: trying to index a filter that does not exist!'
           EXIT
        ENDIF
        d = TSUM(spec_lambda,(spec_lambda/lami(j))**(-2.0)*bands(:,ind(j))/&
             spec_lambda)
        bands(:,ind(j)) = bands(:,ind(j)) / MAX(d,tiny_number)
     ENDDO
  ENDIF

  !compute the effective wavelength of each filter
  !NB: These are sometimes referred to as "pivot" wavelengths
  ! in the literature.  See Bessell & Murphy 2012 A.2.1 for details'
  DO i=1,nbands
     filter_leff(i) = TSUM(spec_lambda,spec_lambda*bands(:,i)) / &
          TSUM(spec_lambda,bands(:,i)/spec_lambda)
     filter_leff(i) = SQRT(filter_leff(i))
  ENDDO

  !----------------------------------------------------------------!
  !---------------Set up extinction curve indices------------------!
  !----------------------------------------------------------------!

  !these are the breakpoints for the CCM89 MW parameterization
  DO j=1,nspec
     x = 1E4/spec_lambda(j)
     IF (x.GT.12.) mwdindex(6)=j
     IF (x.GE.8.)  mwdindex(5)=j
     IF (x.GE.5.9) mwdindex(4)=j
     IF (x.GE.3.3) mwdindex(3)=j
     IF (x.GE.1.1) mwdindex(2)=j
     IF (x.GE.0.1) mwdindex(1)=j
  ENDDO

  !----------------------------------------------------------------!
  !----------Set up Witt & Gordon 2000 attenuation curves----------!
  !----------------------------------------------------------------!

  !read in the WG00 dust model attenuation curves
  OPEN(99,FILE=TRIM(SPS_HOME)//'/dust/alldirty_h.dat',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  READ(99,*)
  READ(99,*)
  READ(99,*)
  DO i=1,18
     DO j=1,25
        READ(99,*) wglam(j), d1,wgtmp(j,i,1,:)
     ENDDO
  ENDDO
  CLOSE(99)
  OPEN(99,FILE=TRIM(SPS_HOME)//'/dust/alldirty_c.dat',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  READ(99,*)
  READ(99,*)
  READ(99,*)
  DO i=1,18
     DO j=1,25
        READ(99,*) wglam(j), d1,wgtmp(j,i,2,:)
     ENDDO
  ENDDO
  CLOSE(99)

  !interpolate the WG00 models onto the spectral grid
  ALLOCATE(wgdust(nspec,18,6,2))
  wgdust = 0.0

  DO k=1,2
     DO i=1,18
        DO j=1,6
           DO n=1,nspec
              IF (spec_lambda(n).GT.wglam(25)) THEN
                 wgdust(n,i,j,k)=0.0
              ELSE IF (spec_lambda(n).LT.wglam(1)) THEN
                 wgdust(n,i,j,k) = wgtmp(1,i,k,j)
              ELSE
                 wgdust(n,i,j,k) = linterp(wglam,wgtmp(:,i,k,j),&
                      spec_lambda(n))
              ENDIF
           ENDDO
        ENDDO
     ENDDO
  ENDDO

  !set up Gordon et al. (2003) SMC bar extinction curve

  OPEN(99,FILE=TRIM(SPS_HOME)//'/dust/Gordon03_table4.dat',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  DO i=1,30
     !the data are in reverse wavelength order
     READ(99,*) g03lam(30-i+1),d1,g03smc(30-i+1)
  ENDDO
  CLOSE(99)
  g03lam = g03lam*1E4 !convert from um to A

  ALLOCATE(g03smcextn(nspec))
  g03smcextn = 0.0

  DO n=1,nspec
     IF (spec_lambda(n).GT.g03lam(30)) THEN
        g03smcextn(n)=0.0
     ELSE IF (spec_lambda(n).LT.g03lam(1)) THEN
        g03smcextn(n) = g03smc(1)
     ELSE
        g03smcextn(n) = linterp(g03lam,g03smc,spec_lambda(n))
     ENDIF
     !write(34,*) spec_lambda(n),g03smcextn(n)
  ENDDO

  !----------------------------------------------------------------!
  !--------------set up the redshift-age-DL relations--------------!
  !----------------------------------------------------------------!

  DO i=1,500
     a = (i-1)/499.*(1-1/1001.)+1/1001.
     cosmospl(i,1) = 1/a-1  !redshift
     cosmospl(i,2) = get_tuniv(cosmospl(i,1))   ! Tuniv in Gyr
     cosmospl(i,3) = get_lumdist(cosmospl(i,1)) ! Lum Dist in pc
  ENDDO

  !set Tuniv
  tuniv = get_tuniv(zero)

  !----------------------------------------------------------------!
  !-----------------read in index definitions----------------------!
  !----------------------------------------------------------------!

  OPEN(99,FILE=TRIM(SPS_HOME)//'/data/allindices.dat',&
       STATUS='OLD',iostat=stat,ACTION='READ')
  DO i=1,4  !burn the header
     READ(99,*)
  ENDDO
  DO i=1,nindx
     READ(99,*,IOSTAT=stat) indexdefined(:,i)
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: error during index definition read'
        STOP
     ENDIF
     !convert the Lick indices from air to vacuum wavelengths
     IF (i.LE.25) THEN
        indexdefined(1:6,i) = airtovac(indexdefined(1:6,i))
     ENDIF
  ENDDO
  CLOSE(99)

  !----------------------------------------------------------------!
  !-----------------set up expanded time array---------------------!
  !----------------------------------------------------------------!

  IF (isoc_type.NE.'bpss') THEN

     DO i=1,ntfull
        IF (MOD(i-1,time_res_incr).EQ.0) THEN
           time_full(i) = timestep_isoc(zmin,1,(i-1)/time_res_incr+1)
        ELSE
           IF ((i-1)/time_res_incr+2.LT.nt) THEN
              d1 = (timestep_isoc(zmin,1,(i-1)/time_res_incr+2) - &
                   timestep_isoc(zmin,1,(i-1)/time_res_incr+1))/time_res_incr
           ENDIF
           time_full(i) = timestep_isoc(zmin,1,(i-1)/time_res_incr+1)+d1
           time_full(i) = time_full(i-1)+d1
        ENDIF
     ENDDO

  ENDIF

  !----------------------------------------------------------------!
  !------------------------set up the LSF--------------------------!
  !----------------------------------------------------------------!

  IF (smooth_lsf.EQ.1) THEN

     OPEN(99,FILE=TRIM(SPS_HOME)//'/data/lsf.dat',&
       STATUS='OLD',iostat=stat,ACTION='READ')
     IF (stat.NE.0) THEN
        WRITE(*,*) 'SPS_SETUP ERROR: lsf.dat cannot be opened'
        STOP
     ENDIF

     DO i=1,ntabmax
        READ(99,*,iostat=stat) lsflam(i),lsfsig(i)
        IF (stat.NE.0) GOTO 910
        IF (i.EQ.1) lsfinfo%minlam=lsflam(i)
     ENDDO

     WRITE(*,*) 'SPS_SETUP ERROR: read to end of lsf.dat file'
     STOP

910  CONTINUE

     lsfinfo%maxlam = lsflam(i-1)

     !interpolate onto the main wavelength array
     DO n=1,nspec
        IF (spec_lambda(n).GE.lsfinfo%minlam.AND.&
             spec_lambda(n).LE.lsfinfo%maxlam) THEN
           lsfinfo%lsf(n) = linterp(lsflam(1:i-1),lsfsig(1:i-1),&
                spec_lambda(n))
        ENDIF
     ENDDO

  ENDIF


  !----------------------------------------------------------------!
  !----------------------------------------------------------------!
  !----------------------------------------------------------------!

  whlam5000 = locate(spec_lambda,5000.d0)
  whlylim   = locate(spec_lambda,912.d0)
  !define the frequency array
  spec_nu   = clight / spec_lambda

  !set flag indicating that sps_setup has been run, initializing
  !important common block vars/arrays
  check_sps_setup = 1

  IF (verbose.EQ.1) THEN
     WRITE(*,*) '      ...done'
     WRITE(*,*)
  ENDIF

END SUBROUTINE SPS_SETUP
