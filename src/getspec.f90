SUBROUTINE GETSPEC(pset,mact,logt,lbol,logg,phase,ffco,lmdot,wght,spec)

  ! Routine to return the spectrum of a star with an input logg,logt
  ! the phase flag determines if the star is a WR, P-AGB, or TP-AGB star
  ! ffco specifies the chemical composition of WR and TP-AGB stars

  ! The work is split in two: GETSPEC_REC decides which library spectra (and
  ! weights) make up the star, SPECREC_EVAL builds the spectrum from them.
  ! SSP_GEN uses the recipes directly to accumulate weights on library nodes.

  USE sps_vars
  IMPLICIT NONE

  REAL(SP), INTENT(in) :: mact,logt,lbol,logg,phase,ffco,wght,lmdot
  TYPE(PARAMS), INTENT(in) :: pset
  REAL(SP), INTENT(inout), DIMENSION(nspec) :: spec
  TYPE(SPECREC) :: rec

  CALL GETSPEC_REC(pset,mact,logt,lbol,logg,phase,ffco,lmdot,wght,rec)
  CALL SPECREC_EVAL(pset,rec,spec)

END SUBROUTINE GETSPEC

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

SUBROUTINE SPECREC_EVAL(pset,rec,spec)

  !spectrum of one star from its recipe (as the original GETSPEC)

  USE sps_vars
  IMPLICIT NONE
  TYPE(PARAMS), INTENT(in) :: pset
  TYPE(SPECREC), INTENT(in) :: rec
  REAL(SP), INTENT(out), DIMENSION(nspec) :: spec
  REAL(SP), DIMENSION(nspec) :: ls, dusty
  INTEGER :: k

  spec = 0.
  DO k=1,rec%n
     CALL LIBSPEC(pset,rec%lib,rec%i1(k),rec%i2(k),rec%i3(k),ls)
     spec = spec + rec%w(k)*ls
  ENDDO
  spec = rec%coef*spec

  !make sure the spectrum never has any zeros or negative numbers
  spec = MAX(spec,tiny_number)

  !circumstellar dust around AGB stars
  IF (rec%dlib.GT.0) THEN
     CALL SMOOTH_AGB_IR(spec)
     dusty = 0.
     DO k=1,4
        dusty = dusty + rec%dw(k)*flux_dagb(:,rec%dlib,rec%dj(k),rec%dk(k))
     ENDDO
     spec = spec * dusty
  ENDIF

END SUBROUTINE SPECREC_EVAL

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

SUBROUTINE LIBSPEC(pset,lib,i1,i2,i3,spec)

  !one library spectrum (see TYPE SPECREC in sps_vars for the codes)

  USE sps_vars
  IMPLICIT NONE
  TYPE(PARAMS), INTENT(in) :: pset
  INTEGER, INTENT(in) :: lib,i1,i2,i3
  REAL(SP), INTENT(out), DIMENSION(nspec) :: spec
  INTEGER :: iafe

  iafe = MIN(pset%afeindx,nafespec)
  SELECT CASE (lib)
  CASE (1)
     spec = speclib(:,pset%zmet,iafe,i1,i2)
  CASE (2)
     spec = pagb_spec(:,i1,i2,i3)
  CASE (3)
     spec = wrn_spec(:,i1,pset%zmet)
  CASE (4)
     spec = wrc_spec(:,i1,pset%zmet)
  CASE (5)
     spec = spec_lambda*spec_lambda/clight*agb_spec_o(:,i1)
  CASE (6)
     spec = agb_spec_car(:,i1)
  CASE (7)
     spec = spec_lambda*spec_lambda/clight*agb_spec_c(:,i1)
  CASE (8)
     spec = wmb_spec(:,pset%zmet,i1,i2)
  CASE (9)
     spec = wmb_spec2(:,pset%zmet,i1,i2)
  CASE (10)
     spec = wmb_spec3(:,pset%zmet,i1,i2)
  CASE DEFAULT
     spec = 0.
  END SELECT

END SUBROUTINE LIBSPEC

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

SUBROUTINE LIBAXPY(pset,lib,i1,i2,i3,w,acc)

  !acc = acc + w * (library spectrum), without a temporary copy

  USE sps_vars
  IMPLICIT NONE
  TYPE(PARAMS), INTENT(in) :: pset
  INTEGER, INTENT(in) :: lib,i1,i2,i3
  REAL(SP), INTENT(in) :: w
  REAL(SP), INTENT(inout), DIMENSION(nspec) :: acc
  INTEGER :: iafe

  iafe = MIN(pset%afeindx,nafespec)
  SELECT CASE (lib)
  CASE (1)
     acc = acc + w*speclib(:,pset%zmet,iafe,i1,i2)
  CASE (2)
     acc = acc + w*pagb_spec(:,i1,i2,i3)
  CASE (3)
     acc = acc + w*wrn_spec(:,i1,pset%zmet)
  CASE (4)
     acc = acc + w*wrc_spec(:,i1,pset%zmet)
  CASE (5)
     acc = acc + w*spec_lambda*spec_lambda/clight*agb_spec_o(:,i1)
  CASE (6)
     acc = acc + w*agb_spec_car(:,i1)
  CASE (7)
     acc = acc + w*spec_lambda*spec_lambda/clight*agb_spec_c(:,i1)
  CASE (8)
     acc = acc + w*wmb_spec(:,pset%zmet,i1,i2)
  CASE (9)
     acc = acc + w*wmb_spec2(:,pset%zmet,i1,i2)
  CASE (10)
     acc = acc + w*wmb_spec3(:,pset%zmet,i1,i2)
  END SELECT

END SUBROUTINE LIBAXPY

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

SUBROUTINE GETSPEC_REC(pset,mact,logt,lbol,logg,phase,ffco,lmdot,wght,rec)

  ! Which library spectra, with which weights, make up the spectrum of a star
  ! (the logic of the original GETSPEC; see SPECREC in sps_vars)

  USE sps_vars
  USE sps_utils, ONLY: locate
  IMPLICIT NONE

  REAL(SP), INTENT(in) :: mact,logt,lbol,logg,phase,ffco,wght,lmdot
  TYPE(PARAMS), INTENT(in) :: pset
  TYPE(SPECREC), INTENT(out) :: rec
  REAL(SP) :: t,u,r2,test1,test2,test3,test4,loggi,rwr,twr,logt_cut,logg_cut
  INTEGER  :: klo,jlo,mlo,flag,iafe
  LOGICAL  :: brown_alt, in_powr, in_leith
  INTEGER  :: bjlo, bklo
  REAL(SP) :: bt1, bt2, bt3, bt4

  !---------------------------------------------------------------!
  !---------------------------------------------------------------!

  rec%lib  = 0
  rec%n    = 0
  rec%dlib = 0
  rec%coef = 0.
  ![a/Fe] index into speclib (length nafespec; 1 for libraries without an [a/Fe] grid)
  iafe  = MIN(pset%afeindx,nafespec)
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

        test1 = pagb_spec(whlam5000,klo,jlo,mlo)
        test2 = pagb_spec(whlam5000,klo,jlo+1,mlo)
        test3 = pagb_spec(whlam5000,klo,jlo,mlo+1)
        test4 = pagb_spec(whlam5000,klo,jlo+1,mlo+1)

        IF ((test1.LE.tiny30.AND.test2.LE.tiny30.AND.&
             test3.LE.tiny30.AND.test4.LE.tiny30)) flag=0

        IF ((test1.LE.tiny30.OR.test2.LE.tiny30.OR.&
             test3.LE.tiny30.OR.test4.LE.tiny30).AND.flag.EQ.1) THEN
           IF (verbose.EQ.99) CALL OFFGRID_WARN()
           !this is a very crude hack.  just pick one of the spectra
           IF (test1.GT.tiny30) CALL SET1(2,klo,jlo,mlo)
           IF (test2.GT.tiny30) CALL SET1(2,klo,jlo+1,mlo)
           IF (test3.GT.tiny30) CALL SET1(2,klo,jlo,mlo+1)
           IF (test4.GT.tiny30) CALL SET1(2,klo,jlo+1,mlo+1)
        ELSE
           rec%lib = 2
           rec%n   = 4
           rec%i1  = klo
           rec%i2  = (/jlo,jlo+1,jlo,jlo+1/)
           rec%i3  = (/mlo,mlo,mlo+1,mlo+1/)
           rec%w   = (/(1-t)*(1-u),t*(1-u),(1-t)*u,t*u/)
        ENDIF

        !the post-agb library is normalized to unity
        rec%coef = lbol

     ELSE

        rec%lib = 2
        rec%n   = 2
        rec%i1  = klo
        rec%i2(1:2) = (/jlo,jlo+1/)
        rec%i3  = 1
        rec%w(1:2)  = (/1-t,t/)
        rec%coef = lbol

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
        IF ((test1.LE.tiny30.AND.test2.LE.tiny30)) flag=0
        IF ((test1.LE.tiny30.OR.test2.LE.tiny30).AND.flag.EQ.1) THEN
           IF (verbose.EQ.99) CALL OFFGRID_WARN()
           IF (test1.GT.tiny30) CALL SET1(3,jlo,1,1)
           IF (test2.GT.tiny30) CALL SET1(3,jlo+1,1,1)
        ELSE
           CALL SET2(3,jlo,t)
        ENDIF
        !the WR library is normalized to unity
        rec%coef = lbol

     ELSE IF (ffco.GE.10) THEN

        !WC spectra
        flag = flag+1
        jlo  = MIN(MAX(locate(wrc_logt,twr),1),ndim_wr-1)
        t    = (twr-wrc_logt(jlo))/(wrc_logt(jlo+1)-wrc_logt(jlo))
        t    = MIN(MAX(t,0.0),1.0) !no extrapolation
        test1 = wrc_spec(whlam5000,jlo,pset%zmet)
        test2 = wrc_spec(whlam5000,jlo+1,pset%zmet)
        IF ((test1.LE.tiny30.AND.test2.LE.tiny30)) flag=0
        IF ((test1.LE.tiny30.OR.test2.LE.tiny30).AND.flag.EQ.1) THEN
           IF (verbose.EQ.99) CALL OFFGRID_WARN()
           IF (test1.GT.tiny30) CALL SET1(4,jlo,1,1)
           IF (test2.GT.tiny30) CALL SET1(4,jlo+1,1,1)
        ELSE
           CALL SET2(4,jlo,t)
        ENDIF
        !the WR library is normalized to unity
        rec%coef = lbol

     ENDIF

  !O-rich TP-AGB spectra, from Lancon & Mouhcine 2002
  ELSE IF (phase.EQ.5.0.AND.logt.LT.3.6.AND.ffco.LE.1.0 &
       .AND.use_lw_tpagb.EQ.1) THEN

     flag = flag+1
     jlo  = MAX(MIN(locate(agb_logt_o(pset%zmet,:),logt),n_agb_o-1),1)
     t    = (logt - agb_logt_o(pset%zmet,jlo)) / &
          (agb_logt_o(pset%zmet,jlo+1)-agb_logt_o(pset%zmet,jlo))
     t    = MIN(MAX(t,0.0),1.0) !no extrapolation
     !The spectra are Fdlambda; LIBSPEC converts to Fdnu
     CALL SET2(5,jlo,t)
     rec%coef = lbol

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
        CALL SET2(6,jlo,t)
        rec%coef = lbol

     !use LW02 empirical spectra
     ELSE
        jlo  = MAX(MIN(locate(agb_logt_c,logt),n_agb_c-1),1)
        t    = (logt - agb_logt_c(jlo)) / &
             (agb_logt_c(jlo+1)-agb_logt_c(jlo))
        t    = MIN(MAX(t,0.0),1.0)
        !The spectra are Fdlambda; LIBSPEC converts to Fdnu
        CALL SET2(7,jlo,t)
        rec%coef = lbol
     ENDIF

  !use WMBasic grid from JJ Eldridge for T>25,000K MS stars
  !--> with hot_spec_type 'brown', stars at T >= logt_cut and logg >= logg_cut take hot-star spectra:
  !    MS stars (0), blue stragglers (7), other hot post-MS stars (2-4: blue supergiants, extreme HB)
  !    try PoWR first (non-LTE, winds), then Leitherer2010 (WM-Basic + Brown; fills holes in the
  !    PoWR grid at 35-57 kK), then Brown/TLUSTY; modified-HB stars (8) and post-AGB stars (6) use
  !    Brown/TLUSTY (post-AGB above 50 kK at any logg, as before; down to logt_cut since 2026-12,
  !    where the main library had been used)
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
     in_powr = .FALSE.
     in_leith = .FALSE.
     IF (brown_alt) THEN
        in_powr  = logt.GE.wmb_logt3(1).AND.logt.LE.wmb_logt3(ndim_wmb_logt3)&
             .AND.loggi.GE.wmb_logg3(1).AND.loggi.LE.wmb_logg3(ndim_wmb_logg3)
        in_leith = logt.GE.wmb_logt2(1).AND.logt.LE.wmb_logt2(ndim_wmb_logt2)&
             .AND.loggi.GE.wmb_logg2(1).AND.loggi.LE.wmb_logg2(ndim_wmb_logg2)
     ENDIF

     ! --- First, try to grab a spectrum from the wmb_spec3 grid (PoWR), within its (logT, logg) range ---
     IF (in_powr) THEN
        flag = flag+1
        jlo = MIN(MAX(locate(wmb_logt3,logt),1),ndim_wmb_logt3-1)
        klo = MIN(MAX(locate(wmb_logg3,loggi),1),ndim_wmb_logg3-1)
        t   = (logt-wmb_logt3(jlo)) / (wmb_logt3(jlo+1)-wmb_logt3(jlo))
        t   = MIN(MAX(t,0.0),1.0) !no extrapolation (this means >50K -> 50K)
        u   = (loggi-wmb_logg3(klo)) / (wmb_logg3(klo+1)-wmb_logg3(klo))
        u   = MIN(MAX(u,0.0),1.0) !no extrapolation in logg
        test1 = wmb_spec3(whlam5000,pset%zmet,jlo,klo)
        test2 = wmb_spec3(whlam5000,pset%zmet,jlo+1,klo)
        test3 = wmb_spec3(whlam5000,pset%zmet,jlo,klo+1)
        test4 = wmb_spec3(whlam5000,pset%zmet,jlo+1,klo+1)
        CALL HOT4ALL(10)
     END IF

     ! --- Second, if that didn't work, try the wmb_spec2 grid (Leitherer2010), within its range ---
     IF (in_leith.AND.(flag.EQ.0)) THEN
        flag = flag+1
        jlo = MIN(MAX(locate(wmb_logt2,logt),1),ndim_wmb_logt2-1)
        klo = MIN(MAX(locate(wmb_logg2,loggi),1),ndim_wmb_logg2-1)
        t   = (logt-wmb_logt2(jlo)) / (wmb_logt2(jlo+1)-wmb_logt2(jlo))
        t   = MIN(MAX(t,0.0),1.0) !no extrapolation (this means >50K -> 50K)
        u   = (loggi-wmb_logg2(klo)) / (wmb_logg2(klo+1)-wmb_logg2(klo))
        u   = MIN(MAX(u,0.0),1.0) !no extrapolation in logg
        test1 = wmb_spec2(whlam5000,pset%zmet,jlo,klo)
        test2 = wmb_spec2(whlam5000,pset%zmet,jlo+1,klo)
        test3 = wmb_spec2(whlam5000,pset%zmet,jlo,klo+1)
        test4 = wmb_spec2(whlam5000,pset%zmet,jlo+1,klo+1)
        CALL HOT4ALL(9)
     END IF

     ! --- If that still returned no spectra, fall back to the wmb_spec grid (Brown1996) ---
     IF (flag.EQ.0) THEN
        flag = flag+1
        jlo = MIN(MAX(locate(wmb_logt,logt),1),ndim_wmb_logt-1)
        klo = MIN(MAX(locate(wmb_logg,loggi),1),ndim_wmb_logg-1)
        t   = (logt-wmb_logt(jlo)) / (wmb_logt(jlo+1)-wmb_logt(jlo))
        t   = MIN(MAX(t,0.0),1.0) !no extrapolation (this means >50K -> 50K)
        u   = (loggi-wmb_logg(klo)) / (wmb_logg(klo+1)-wmb_logg(klo))
        u   = MIN(MAX(u,0.0),1.0) !no extrapolation in logg
        test1 = wmb_spec(whlam5000,pset%zmet,jlo,klo)
        test2 = wmb_spec(whlam5000,pset%zmet,jlo+1,klo)
        test3 = wmb_spec(whlam5000,pset%zmet,jlo,klo+1)
        test4 = wmb_spec(whlam5000,pset%zmet,jlo+1,klo+1)
        IF (hot_spec_type.EQ.'brown') THEN
           !Brown only where all four corners exist; otherwise the main library (e.g. hot,
           !low-logg stars in holes of the TLUSTY grid); only if that has no spectrum either,
           !the single nearest Brown model (the original fallback)
           bjlo = jlo; bklo = klo; bt1 = test1; bt2 = test2; bt3 = test3; bt4 = test4
           CALL HOT4ALL(8)
           IF (flag.EQ.0) THEN
              !(only within the main library's temperature range: above it the main library
              !would clamp to its hottest node and lose a factor (T_node/T)^4 of the luminosity,
              !e.g. in the sparse Brown columns above ~70 kK)
              IF (logt.LE.speclib_logt(ndim_logt)) CALL MAINLIB()
              IF (flag.EQ.0) THEN
                 jlo = bjlo; klo = bklo; test1 = bt1; test2 = bt2; test3 = bt3; test4 = bt4
                 flag = 1
                 CALL HOT4(8)
                 !still nothing (no Brown model at any corner): the nearest Brown model in
                 !(logT, logg), so that no star is dropped
                 IF (rec%n.EQ.0) CALL NEAREST_BROWN()
                 rec%coef = lbol
              ENDIF
           ELSE
              rec%coef = lbol
           ENDIF
        ELSE
           CALL HOT4(8)
           !all hot spectra libraries are normalized to unity
           rec%coef = lbol
        ENDIF
     ELSE
        !PoWR or Leitherer2010 (normalized to unity)
        rec%coef = lbol
     ENDIF

  !use the primary library for the rest of the isochrone
  ELSE

     CALL MAINLIB()

  ENDIF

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
     CALL ADD_AGB_DUST_REC(pset%agb_dust,mact,logt,LOG10(lbol),logg,&
          zlegend(pset%zmet),ffco,lmdot,rec)
  ENDIF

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

    test1 = speclib(whlam5000,pset%zmet,iafe,jlo,klo)
    test2 = speclib(whlam5000,pset%zmet,iafe,jlo+1,klo)
    test3 = speclib(whlam5000,pset%zmet,iafe,jlo,klo+1)
    test4 = speclib(whlam5000,pset%zmet,iafe,jlo+1,klo+1)

    !if all four components are zero, set the flag to zero
    IF ((test1.LE.tiny30.AND.test2.LE.tiny30.AND.&
         test3.LE.tiny30.AND.test4.LE.tiny30)) flag=0

    !catch stars that fall off part of the grid
    !the flux at 5000A should never be zero unless a spec is missing
    IF ((test1.LE.tiny30.OR.test2.LE.tiny30.OR.&
         test3.LE.tiny30.OR.test4.LE.tiny30).AND.flag.EQ.1) THEN
       IF (verbose.EQ.99) CALL OFFGRID_WARN()
       !this is a very crude hack.  just pick one of the spectra
       IF (test1.GT.tiny30) CALL SET1(1,jlo,klo,1)
       IF (test2.GT.tiny30) CALL SET1(1,jlo+1,klo,1)
       IF (test3.GT.tiny30) CALL SET1(1,jlo,klo+1,1)
       IF (test4.GT.tiny30) CALL SET1(1,jlo+1,klo+1,1)
    ELSE IF (flag.EQ.1) THEN
       CALL SET4(1)
    ENDIF

    !at long last the extra factor of 4pi (below) has been found!
    !see p244-245 of Collins' "Fundamentals of Stellar Astrophysics"
    rec%coef = 4*mypi*4*mypi*r2/lsun

  END SUBROUTINE MAINLIB

  SUBROUTINE SET1(lib,a,b,c)
    !a single library spectrum (the 'crude hack' for partially missing grid cells)
    INTEGER, INTENT(in) :: lib,a,b,c
    rec%lib = lib
    rec%n   = 1
    rec%i1(1) = a
    rec%i2(1) = b
    rec%i3(1) = c
    rec%w(1)  = 1.0
  END SUBROUTINE SET1

  SUBROUTINE SET2(lib,j,tt)
    !linear interpolation between two spectra of a 1-D library
    INTEGER, INTENT(in) :: lib,j
    REAL(SP), INTENT(in) :: tt
    rec%lib = lib
    rec%n   = 2
    rec%i1(1:2) = (/j,j+1/)
    rec%i2(1:2) = 1
    rec%i3(1:2) = 1
    rec%w(1:2)  = (/1-tt,tt/)
  END SUBROUTINE SET2

  SUBROUTINE SET4(lib)
    !bilinear interpolation on a (logT,logg) grid, nodes in the original order
    INTEGER, INTENT(in) :: lib
    rec%lib = lib
    rec%n   = 4
    rec%i1  = (/jlo,jlo+1,jlo+1,jlo/)
    rec%i2  = (/klo,klo,klo+1,klo+1/)
    rec%i3  = 1
    rec%w   = (/(1-t)*(1-u),t*(1-u),t*u,(1-t)*u/)
  END SUBROUTINE SET4

  SUBROUTINE HOT4(lib)
    !one of the hot-star (logT,logg) grids: tests as in the original GETSPEC
    INTEGER, INTENT(in) :: lib
    !if all four components are zero, set the flag to zero
    IF ((test1.LE.tiny30.AND.test2.LE.tiny30.AND.&
         test3.LE.tiny30.AND.test4.LE.tiny30)) flag=0
    !catch stars that fall off part of the grid
    IF ((test1.LE.tiny30.OR.test2.LE.tiny30.OR.&
         test3.LE.tiny30.OR.test4.LE.tiny30).AND.flag.EQ.1) THEN
       IF (verbose.EQ.99) CALL OFFGRID_WARN()
       !this is a very crude hack.  just pick one of the spectra
       IF (test1.GT.tiny30) CALL SET1(lib,jlo,klo,1)
       IF (test2.GT.tiny30) CALL SET1(lib,jlo+1,klo,1)
       IF (test3.GT.tiny30) CALL SET1(lib,jlo,klo+1,1)
       IF (test4.GT.tiny30) CALL SET1(lib,jlo+1,klo+1,1)
    ELSE IF (flag.EQ.1) THEN
       CALL SET4(lib)
    ELSE
       !all four zero: the original GETSPEC leaves a zero spectrum
       rec%lib = lib
       rec%n   = 0
    ENDIF
  END SUBROUTINE HOT4

  SUBROUTINE HOT4ALL(lib)
    !a hot-star grid that is followed by another one in the chain (PoWR, Leitherer2010): used
    !only if all four corners exist; otherwise flag=0 so that the next grid is tried (instead of
    !the single-spectrum fallback, which the last grid in the chain, Brown, keeps)
    INTEGER, INTENT(in) :: lib
    IF (test1.GT.tiny30.AND.test2.GT.tiny30.AND.test3.GT.tiny30.AND.test4.GT.tiny30) THEN
       CALL SET4(lib)
    ELSE
       flag = 0
       rec%lib = lib
       rec%n   = 0
    ENDIF
  END SUBROUTINE HOT4ALL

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
       CALL SET1(8,jb,kb,1)
       flag = 1
    ENDIF
  END SUBROUTINE NEAREST_BROWN

  SUBROUTINE OFFGRID_WARN()
    WRITE(*,'(" GETSPEC WARNING: Part of the '//&
         'point is off the grid: Z=",I2,'//&
         '" logT=",F5.2," logg=",F5.2," phase=",I2," lg IMF*L=",F5.2)') &
         pset%zmet,logt,loggi,INT(phase),LOG10(wght*lbol)
  END SUBROUTINE OFFGRID_WARN

END SUBROUTINE GETSPEC_REC
