SUBROUTINE GETSPEC(pset,mact,logt,lbol,logg,phase,ffco,lmdot,wght,spec)

  ! Routine to return the spectrum of a star with an input logg,logt
  ! the phase flag determines if the star is a WR, P-AGB, or TP-AGB star
  ! ffco specifies the chemical composition of WR and TP-AGB stars

  ! This subroutine is a major bottleneck.  The spectra must be
  ! recomputed each time the IMF or isochrone parameters change.

  USE sps_vars
  USE sps_utils, ONLY: locate
  IMPLICIT NONE

  REAL(SP), INTENT(in) :: mact,logt,lbol,logg,phase,ffco,wght,lmdot
  TYPE(PARAMS), INTENT(in) :: pset
  REAL(SP), INTENT(inout), DIMENSION(nspec) :: spec  
  REAL(SP), DIMENSION(nspec) :: ispec
  REAL(SP) :: t,u,r2,test1,test2,test3,test4,loggi,teffi,rwr,twr,logt_cut,logg_cut
  INTEGER  :: klo,jlo,mlo,flag
  LOGICAL  :: brown_alt, in_powr, in_leith

  !---------------------------------------------------------------!
  !---------------------------------------------------------------!

  spec  = tiny_number
  ispec = tiny_number
  flag  = 0
  logt_cut = MAX(wmb_logt(1),logt_wmb_hot)
  logg_cut = MAX(wmb_logg(1),logg_wmb_hot)

  !compute radius squared (cm^2) 
  !we need to re-compute logg becuase we modify the logt,logl of AGB stars
  loggi = LOG10( gsig4pi*mact/lbol ) + 4*logt
  r2    = mact*msun*newton/10**loggi

  !post-AGB non-LTE model spectra from Rauch 2003
  !the H-Ni composition spectra are used here.
  !this library has two Zs, Solar and 0.1Solar, simply use one or the other
  IF (phase.EQ.6.0.AND.logt.GE.4.699.AND.hot_spec_type.NE.'brown') THEN
    
     flag = flag+1
     jlo = MIN(MAX(locate(pagb_logt,logt),1),ndim_pagb_logt-1)
     t   = (logt-pagb_logt(jlo)) / &
          (pagb_logt(jlo+1)-pagb_logt(jlo))
     t = MIN(MAX(t,0.0),1.0) !no extrapolation
     klo = 1
     IF (zlegend(pset%zmet)/zsol.GT.0.5) klo=2 

     IF (pagb_do_logg.EQ.1) THEN

      mlo = MIN(MAX(locate(pagb_logg,loggi),1),ndim_pagb_logg-1)
      u   = (loggi-pagb_logg(mlo))  / (pagb_logg(mlo+1)-pagb_logg(mlo))
      u   = MIN(MAX(u,0.0),1.0) !no extrapolation in logg

      !pagb_spec is (nspec, Z: klo, logt: jlo, logg: mlo)
      test1 = pagb_spec(whlam5000,klo,jlo,mlo)
      test2 = pagb_spec(whlam5000,klo,jlo+1,mlo)
      test3 = pagb_spec(whlam5000,klo,jlo,mlo+1)
      test4 = pagb_spec(whlam5000,klo,jlo+1,mlo+1)
 
      !if all four components are zero, set the flag to zero
      IF ((test1.LE.tiny30.AND.test2.LE.tiny30.AND.&
           test3.LE.tiny30.AND.test4.LE.tiny30)) flag=0
 
      !catch stars that fall off part of the grid
      !the flux at 5000A should never be zero unless a spec is missing
      IF ((test1.LE.tiny30.OR.test2.LE.tiny30.OR.&
           test3.LE.tiny30.OR.test4.LE.tiny30).AND.flag.EQ.1) THEN
 
         IF (verbose.EQ.99) & 
              WRITE(*,'(" GETSPEC WARNING: Part of the '//&
              'point is off the grid: Z=",I2,'//&
              '" logT=",F5.2," logg=",F5.2," phase=",I2," lg IMF*L=",F5.2)') &
              pset%zmet,logt,loggi,INT(phase),LOG10(wght*lbol)
 
         !this is a very crude hack.  just pick one of the spectra
         IF (test1.GT.tiny30) spec = pagb_spec(:,klo,jlo,mlo)
         IF (test2.GT.tiny30) spec = pagb_spec(:,klo,jlo+1,mlo)
         IF (test3.GT.tiny30) spec = pagb_spec(:,klo,jlo,mlo+1)
         IF (test4.GT.tiny30) spec = pagb_spec(:,klo,jlo+1,mlo+1)
 
      ELSE

         spec = ((1-t)*(1-u)*pagb_spec(:,klo,jlo,mlo) + &
               t*(1-u)*pagb_spec(:,klo,jlo+1,mlo) + &
               (1-t)*u*pagb_spec(:,klo,jlo,mlo+1) + &
               t*u*pagb_spec(:,klo,jlo+1,mlo+1))

      ENDIF

      !the post-agb library is normalized to unity
      spec = spec*lbol

     ELSE

      spec = lbol*((1-t)*pagb_spec(:,klo,jlo,1) + t*pagb_spec(:,klo,jlo+1,1))

     ENDIF

  !WR library from Smith et al. 2002 (CMFGEN)
  !NB: there is currently no log(g) dependence in the WR spectra
  ELSE IF (phase.EQ.9.0.AND.use_wr_spectra.EQ.1) THEN
     
     IF (isoc_type.EQ.'mist') THEN
        !below is from Maeder (1990)
        !terminal velocity = 3000 km/s = 3E8 cm/s
        !kappa_es = 0.2*(1+X) cm2/g; assume X=0.73 (Solar)
        rwr = SQRT(r2)+3*0.2*(1+0.73)*ABS(10**lmdot)/8./mypi/3E8/yr2sc*msun
        twr = 10**logt*SQRT(SQRT(r2)/rwr)
        !this is from Smith et al. 2002
        twr = LOG10( 0.6*10**logt + 0.4*twr )
     ELSE
        twr = logt
     ENDIF

     IF (ffco.LT.10) THEN

        !WN spectra
        flag = flag+1
        jlo  = MIN(MAX(locate(wrn_logt,twr),1),ndim_wr-1)
        t    = (twr-wrn_logt(jlo))/(wrn_logt(jlo+1)-wrn_logt(jlo))
        t    = MIN(MAX(t,0.0),1.0) !no extrapolation

        test1 = wrn_spec(whlam5000,jlo,pset%zmet)
        test2 = wrn_spec(whlam5000,jlo+1,pset%zmet)

        !if both components are zero, set the flag to zero
        IF ((test1.LE.tiny30.AND.test2.LE.tiny30)) flag=0

       !catch stars that fall off part of the grid
       !the flux at 5000A should never be zero unless a spec is missing
       IF ((test1.LE.tiny30.OR.test2.LE.tiny30).AND.flag.EQ.1) THEN

          IF (verbose.EQ.99) & 
               WRITE(*,'(" GETSPEC WARNING: Part of the '//&
               'point is off the grid: Z=",I2,'//&
               '" logT=",F5.2," logg=",F5.2," phase=",I2," lg IMF*L=",F5.2)') &
               pset%zmet,logt,loggi,INT(phase),LOG10(wght*lbol)

          !this is a very crude hack.  just pick one of the spectra
          IF (test1.GT.tiny30) spec = wrn_spec(:,jlo,pset%zmet)
          IF (test2.GT.tiny30) spec = wrn_spec(:,jlo+1,pset%zmet)

       ELSE

        !the WR library is normalized to unity
        spec = ((1-t)*wrn_spec(:,jlo,pset%zmet)+&
             t*wrn_spec(:,jlo+1,pset%zmet))

       ENDIF

       !the WR library is normalized to unity
       spec = spec*lbol

     ELSE IF (ffco.GE.10) THEN
     
        !WC spectra
        flag = flag+1
        jlo  = MIN(MAX(locate(wrc_logt,twr),1),ndim_wr-1)
        t    = (twr-wrc_logt(jlo))/(wrc_logt(jlo+1)-wrc_logt(jlo))
        t    = MIN(MAX(t,0.0),1.0) !no extrapolation

        test1 = wrc_spec(whlam5000,jlo,pset%zmet)
        test2 = wrc_spec(whlam5000,jlo+1,pset%zmet)

        !if both components are zero, set the flag to zero
        IF ((test1.LE.tiny30.AND.test2.LE.tiny30)) flag=0

        !catch stars that fall off part of the grid
        !the flux at 5000A should never be zero unless a spec is missing
        IF ((test1.LE.tiny30.OR.test2.LE.tiny30).AND.flag.EQ.1) THEN

          IF (verbose.EQ.99) & 
               WRITE(*,'(" GETSPEC WARNING: Part of the '//&
               'point is off the grid: Z=",I2,'//&
               '" logT=",F5.2," logg=",F5.2," phase=",I2," lg IMF*L=",F5.2)') &
               pset%zmet,logt,loggi,INT(phase),LOG10(wght*lbol)

          !this is a very crude hack.  just pick one of the spectra
          IF (test1.GT.tiny30) spec = wrc_spec(:,jlo,pset%zmet)
          IF (test2.GT.tiny30) spec = wrc_spec(:,jlo+1,pset%zmet)

        ELSE

          spec = ((1-t)*wrc_spec(:,jlo,pset%zmet)+&
               t*wrc_spec(:,jlo+1,pset%zmet))

        ENDIF

        !the WR library is normalized to unity
        spec = spec*lbol

     ENDIF

  !O-rich TP-AGB spectra, from Lancon & Mouhcine 2002
  ELSE IF (phase.EQ.5.0.AND.logt.LT.3.6.AND.ffco.LE.1.0 &
       .AND.use_lw_tpagb.EQ.1) THEN
     
     flag = flag+1
     jlo  = MAX(MIN(locate(agb_logt_o(pset%zmet,:),logt),n_agb_o-1),1)
     t    = (logt - agb_logt_o(pset%zmet,jlo)) / &
          (agb_logt_o(pset%zmet,jlo+1)-agb_logt_o(pset%zmet,jlo))
     t    = MIN(MAX(t,0.0),1.0) !no extrapolation

     !The spectra are Fdlambda, need to convert to Fdnu and 
     !interpolate in Teff.
     spec = lbol*spec_lambda*spec_lambda/clight * &
          ( (1-t)*agb_spec_o(:,jlo) + t*(agb_spec_o(:,jlo+1)) )

  !C-rich TP-AGB spectra
  ELSE IF (phase.EQ.5.0.AND.logt.LT.3.6.AND.ffco.GT.1.0) THEN
     
     flag = flag+1

     !use Aringer et al. (2009) synthetic spectra
     IF (cstar_aringer.EQ.1) THEN 
        jlo  = MAX(MIN(locate(agb_logt_car,logt),n_agb_car-1),1)
        t    = (logt - agb_logt_car(jlo)) / &
             (agb_logt_car(jlo+1)-agb_logt_car(jlo))
        t    = MIN(MAX(t,0.0),1.0) !no extrapolation
        !The spectra are Fnu/Lbol
        spec = lbol*( (1-t)*agb_spec_car(:,jlo) + t*(agb_spec_car(:,jlo+1)) )

     !use LW02 empirical spectra
     ELSE
        jlo  = MAX(MIN(locate(agb_logt_c,logt),n_agb_c-1),1)
        t    = (logt - agb_logt_c(jlo)) / &
             (agb_logt_c(jlo+1)-agb_logt_c(jlo))
        t    = MIN(MAX(t,0.0),1.0)
        !The spectra are Fdlambda, need to convert to Fdnu and 
        !interpolate in Teff.
        spec = lbol*spec_lambda*spec_lambda/clight * &
             ( (1-t)*agb_spec_c(:,jlo) + t*(agb_spec_c(:,jlo+1)) )
     ENDIF

  !use WMBasic grid from JJ Eldridge for T>25,000K MS stars
  !--> with hot_spec_type 'brown', stars at T >= logt_cut and logg >= logg_cut take hot-star spectra:
  !    MS stars (0), blue stragglers (7), other hot post-MS stars (2-4: blue supergiants, extreme HB)
  !    try Leitherer2010 first (WM-Basic + Brown), then PoWR (non-LTE, winds; covers
  !    15-25 kK and the holes of the Leitherer grid), then Brown/TLUSTY; modified-HB
  !    stars (8) and post-AGB stars (6) use
  !    Brown/TLUSTY (post-AGB above 50 kK at any logg, and down to logt_cut where
  !    logg >= logg_cut). PoWR and Leitherer2010 are used only inside their (logT, logg)
  !    range and only where all four bracketing models exist; Brown is used where all four
  !    exist, else the main library, else the single Brown model of the original fallback,
  !    else the nearest Brown model, so that no star is dropped.
  ELSE IF ((phase.EQ.0.0.AND.logt.GE.logt_cut.AND.loggi.GE.logg_cut)&
     .OR.(phase.EQ.6.0.AND.hot_spec_type.EQ.'brown'.AND.(logt.GT.4.699&
          .OR.(logt.GE.logt_cut.AND.loggi.GE.logg_cut)))&
     .OR.((phase.EQ.2.0.OR.phase.EQ.3.0.OR.phase.EQ.4.0).AND.logt.GE.logt_cut&
          .AND.loggi.GE.logg_cut.AND.hot_spec_type.EQ.'brown')&
     .OR.(phase.EQ.7.0.AND.logt.GT.logt_cut.AND.hot_spec_type.EQ.'brown')&
     .OR.(phase.EQ.8.0.AND.logt.GT.logt_cut.AND.hot_spec_type.EQ.'brown')) THEN

     brown_alt = (hot_spec_type.EQ.'brown').AND.((phase.EQ.0.0).OR.(phase.EQ.7.0)&
          .OR.(phase.EQ.2.0).OR.(phase.EQ.3.0).OR.(phase.EQ.4.0))
     !(logT, logg) inside the PoWR / Leitherer grids (the grids exist only for 'brown')
     in_powr  = .FALSE.
     in_leith = .FALSE.
     IF (brown_alt) THEN
        in_powr  = logt.GE.wmb_logt3(1).AND.logt.LE.wmb_logt3(ndim_wmb_logt3)&
             .AND.loggi.GE.wmb_logg3(1).AND.loggi.LE.wmb_logg3(ndim_wmb_logg3)
        in_leith = logt.GE.wmb_logt2(1).AND.logt.LE.wmb_logt2(ndim_wmb_logt2)&
             .AND.loggi.GE.wmb_logg2(1).AND.loggi.LE.wmb_logg2(ndim_wmb_logg2)
     ENDIF

     ! --- First, the wmb_spec2 grid (Leitherer2010: WM-Basic + Brown) ---
     IF (in_leith) CALL HOTGRID(wmb_spec2,wmb_logt2,wmb_logg2,.TRUE.)

     ! --- Second, if that didn't work, the wmb_spec3 grid (PoWR) ---
     IF (in_powr.AND.(flag.EQ.0)) CALL HOTGRID(wmb_spec3,wmb_logt3,wmb_logg3,.TRUE.)

     ! --- If that still returned no spectra, fall back to the wmb_spec grid (Brown1996) ---
     IF (flag.EQ.0) THEN
        IF (hot_spec_type.EQ.'brown') THEN
           CALL HOTGRID(wmb_spec,wmb_logt,wmb_logg,.TRUE.)
           IF (flag.EQ.0) THEN
              !hole in the Brown/TLUSTY grid: the main library (which includes the
              !4pi^2 r^2 factor, so no lbol below), but only within its temperature
              !range: above it the main library would clamp to its hottest node and
              !lose a factor (T_node/T)^4 of the luminosity
              IF (logt.LE.speclib_logt(ndim_logt)) CALL MAINLIB()
              IF (flag.EQ.0) THEN
                 !nothing in the main library either: the original Brown fallback
                 CALL HOTGRID(wmb_spec,wmb_logt,wmb_logg,.FALSE.)
                 IF (flag.EQ.0) CALL NEAREST_BROWN()
                 !all hot spectra libraries are normalized to unity
                 spec = spec*lbol
              ENDIF
           ELSE
              spec = spec*lbol
           ENDIF
        ELSE
           CALL HOTGRID(wmb_spec,wmb_logt,wmb_logg,.FALSE.)
           spec = spec*lbol
        ENDIF
     ELSE
        !PoWR or Leitherer2010 (normalized to unity)
        spec = spec*lbol
     ENDIF

  !use the primary library for the rest of the isochrone
  ELSE

     CALL MAINLIB()

  ENDIF

  !make sure the spectrum never has any zeros or negative numbers
  spec = MAX(spec,tiny_number)
  
  IF (verbose.EQ.1) THEN
     IF (flag.EQ.0..AND.wght.GT.0.0) THEN
        WRITE(*,'(" GETSPEC WARNING: point entirely off the grid: Z=",I2,'//&
             '" logT=",F5.2," logg=",F5.2," phase=",I2," lg IMF*L=",F5.2)') &
            pset%zmet,logt,loggi,INT(phase),LOG10(wght*lbol)
     ENDIF
  ENDIF

  IF (flag.GT.1) THEN
     WRITE(*,'(" GETSPEC ERROR: isochrone point assigned *two* spectra!")') 
  ENDIF

  !add circumstellar dust around AGB stars
  IF ((phase.EQ.4.OR.phase.EQ.5) &
       .AND.add_agb_dust_model.EQ.1.AND.pset%agb_dust.GT.tiny_number) THEN
     CALL ADD_AGB_DUST(pset%agb_dust,spec,mact,&
          logt,LOG10(lbol),logg,zlegend(pset%zmet),ffco,lmdot)
  ENDIF


  !pure blackbody; no longer used but kept here for posterity
  !teffi = 10**logt
  !spec = 15/mypi*lbol/clight*&
  !     (hck/teffi)*(hck/teffi)*(hck/teffi)*(hck/teffi) / &
  !     (spec_lambda*spec_lambda*spec_lambda)/ ( &
  !     EXP(hck/spec_lambda/teffi)-1 )

CONTAINS

  SUBROUTINE MAINLIB()
    !the primary spectral library (speclib), bilinear in (logT, logg)
    flag = flag+1

    !find the subgrid containing point i
    jlo = MIN(MAX(locate(speclib_logt,logt),1),ndim_logt-1)
    klo = MIN(MAX(locate(speclib_logg,loggi),1),ndim_logg-1)
    t   = (logt-speclib_logt(jlo))/(speclib_logt(jlo+1)-speclib_logt(jlo))
    t   = MIN(MAX(t,0.0),1.0) !no extrapolation
    u   = (loggi-speclib_logg(klo))/(speclib_logg(klo+1)-speclib_logg(klo))
    u   = MIN(MAX(u,0.0),1.0) !no extrapolation

    test1 = speclib(whlam5000,pset%zmet,pset%afeindx,jlo,klo)
    test2 = speclib(whlam5000,pset%zmet,pset%afeindx,jlo+1,klo)
    test3 = speclib(whlam5000,pset%zmet,pset%afeindx,jlo,klo+1)
    test4 = speclib(whlam5000,pset%zmet,pset%afeindx,jlo+1,klo+1)

    !if all four components are zero, set the flag to zero
    IF ((test1.LE.tiny30.AND.test2.LE.tiny30.AND.&
         test3.LE.tiny30.AND.test4.LE.tiny30)) flag=0

    !catch stars that fall off part of the grid
    !the flux at 5000A should never be zero unless a spec is missing
    IF ((test1.LE.tiny30.OR.test2.LE.tiny30.OR.&
         test3.LE.tiny30.OR.test4.LE.tiny30).AND.flag.EQ.1) THEN

       IF (verbose.EQ.99) CALL OFFGRID_WARN()

       !this is a very crude hack.  just pick one of the spectra
       IF (test1.GT.tiny30) ispec = speclib(:,pset%zmet,pset%afeindx,jlo,klo)
       IF (test2.GT.tiny30) ispec = speclib(:,pset%zmet,pset%afeindx,jlo+1,klo)
       IF (test3.GT.tiny30) ispec = speclib(:,pset%zmet,pset%afeindx,jlo,klo+1)
       IF (test4.GT.tiny30) ispec = speclib(:,pset%zmet,pset%afeindx,jlo+1,klo+1)

    ELSE

       !bilinear interpolation
       ispec = (1-t)*(1-u)*speclib(:,pset%zmet,pset%afeindx,jlo,klo) + &
            t*(1-u)*speclib(:,pset%zmet,pset%afeindx,jlo+1,klo) + &
            t*u*speclib(:,pset%zmet,pset%afeindx,jlo+1,klo+1) + &
            (1-t)*u*speclib(:,pset%zmet,pset%afeindx,jlo,klo+1)

    ENDIF

    !at long last the extra factor of 4pi (below) has been found!
    !see p244-245 of Collins' "Fundamentals of Stellar Astrophysics"
    spec = 4*mypi*4*mypi*r2/lsun * ispec

  END SUBROUTINE MAINLIB

  SUBROUTINE HOTGRID(g,gt,gg,all4)
    !one of the hot-star (logT, logg) grids, bilinear; spectra normalized to unity
    !all4=.TRUE. : used only if all four bracketing models exist, otherwise flag=0
    !              (so that the next library in the chain is tried)
    !all4=.FALSE.: the original GETSPEC behaviour (single-model 'crude hack' where
    !              only some of the four exist; flag=0 if none exists)
    REAL(KIND(1.0)), DIMENSION(:,:,:,:), INTENT(in) :: g
    REAL(SP), DIMENSION(:), INTENT(in) :: gt, gg
    LOGICAL, INTENT(in) :: all4

    flag = flag+1
    jlo = MIN(MAX(locate(gt,logt),1),SIZE(gt)-1)
    klo = MIN(MAX(locate(gg,loggi),1),SIZE(gg)-1)
    t   = (logt-gt(jlo)) / (gt(jlo+1)-gt(jlo))
    t   = MIN(MAX(t,0.0),1.0) !no extrapolation
    u   = (loggi-gg(klo)) / (gg(klo+1)-gg(klo))
    u   = MIN(MAX(u,0.0),1.0) !no extrapolation in logg

    test1 = g(whlam5000,pset%zmet,jlo,klo)
    test2 = g(whlam5000,pset%zmet,jlo+1,klo)
    test3 = g(whlam5000,pset%zmet,jlo,klo+1)
    test4 = g(whlam5000,pset%zmet,jlo+1,klo+1)

    IF (all4) THEN
       IF (test1.GT.tiny30.AND.test2.GT.tiny30.AND.test3.GT.tiny30.AND.test4.GT.tiny30) THEN
          spec = (1-t)*(1-u)*g(:,pset%zmet,jlo,klo) + &
               t*(1-u)*g(:,pset%zmet,jlo+1,klo) + &
               t*u*g(:,pset%zmet,jlo+1,klo+1) + &
               (1-t)*u*g(:,pset%zmet,jlo,klo+1)
       ELSE
          flag = 0
       ENDIF
       RETURN
    ENDIF

    !if all four components are zero, set the flag to zero
    IF ((test1.LE.tiny30.AND.test2.LE.tiny30.AND.&
         test3.LE.tiny30.AND.test4.LE.tiny30)) flag=0

    !catch stars that fall off part of the grid
    IF ((test1.LE.tiny30.OR.test2.LE.tiny30.OR.&
         test3.LE.tiny30.OR.test4.LE.tiny30).AND.flag.EQ.1) THEN
       IF (verbose.EQ.99) CALL OFFGRID_WARN()
       !this is a very crude hack.  just pick one of the spectra
       IF (test1.GT.tiny30) spec = g(:,pset%zmet,jlo,klo)
       IF (test2.GT.tiny30) spec = g(:,pset%zmet,jlo+1,klo)
       IF (test3.GT.tiny30) spec = g(:,pset%zmet,jlo,klo+1)
       IF (test4.GT.tiny30) spec = g(:,pset%zmet,jlo+1,klo+1)
    ELSE IF (flag.EQ.1) THEN
       spec = (1-t)*(1-u)*g(:,pset%zmet,jlo,klo) + &
            t*(1-u)*g(:,pset%zmet,jlo+1,klo) + &
            t*u*g(:,pset%zmet,jlo+1,klo+1) + &
            (1-t)*u*g(:,pset%zmet,jlo,klo+1)
    ENDIF

  END SUBROUTINE HOTGRID

  SUBROUTINE NEAREST_BROWN()
    !nearest Brown/TLUSTY model with data, distance in units of the grid steps (~0.02 dex in
    !logT, 0.25 in logg)
    INTEGER :: jj, kk, jb, kb
    REAL(SP) :: dd, dbest
    dbest = HUGE(1.0_sp)
    jb = 0
    kb = 0
    DO jj=1,ndim_wmb_logt
       DO kk=1,ndim_wmb_logg
          IF (wmb_spec(whlam5000,pset%zmet,jj,kk).LE.tiny30) CYCLE
          dd = ((logt-wmb_logt(jj))/0.02)**2 + ((loggi-wmb_logg(kk))/0.25)**2
          IF (dd.LT.dbest) THEN
             dbest = dd
             jb = jj
             kb = kk
          ENDIF
       ENDDO
    ENDDO
    IF (jb.GT.0) THEN
       spec = wmb_spec(:,pset%zmet,jb,kb)
       flag = 1
    ENDIF
  END SUBROUTINE NEAREST_BROWN

  SUBROUTINE OFFGRID_WARN()
    WRITE(*,'(" GETSPEC WARNING: Part of the '//&
         'point is off the grid: Z=",I2,'//&
         '" logT=",F5.2," logg=",F5.2," phase=",I2," lg IMF*L=",F5.2)') &
         pset%zmet,logt,loggi,INT(phase),LOG10(wght*lbol)
  END SUBROUTINE OFFGRID_WARN

END SUBROUTINE GETSPEC
