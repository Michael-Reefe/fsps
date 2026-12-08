!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  Routine to calculate the evolution of a single stellar          !
!  population from a set of input theoretical isochrones and a     !
!  heterogeneous library of stellar spectra.  The code also allows !
!  for variation in the horizontal branch morphology, TP-AGB       !
!  phase, and the blue straggler population.  The output is a      !
!  time-dependent spectrum from the far-UV to the far-IR.          !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!   PARAMETER RANGES:
!   1.  if (fbhb,sbs)<1E-3 then (fbhb,sbs)=0.0
!   2.  if abs(delt)>0.5 then abs(delt)=0.5
!
!-----------------------------------------------------------!
!-----------------------------------------------------------!

SUBROUTINE SSP_GEN(pset,mass_ssp,lbol_ssp,spec_ssp)

  USE sps_vars
  USE sps_utils
  IMPLICIT NONE

  INTEGER :: i=1, j=1, stat,ii,klo,khi !,tlo,thi
  !weight given to the entire horizontal branch
  REAL(SP) :: hb_wght,dt,tco,wlmax
  !array of IMF weights
  REAL(SP), DIMENSION(nm) :: wght
  !SSP spectrum
  REAL(SP), INTENT(inout), DIMENSION(nspec,ntfull) :: spec_ssp
  REAL(SP), DIMENSION(nspec,ntfull) :: tspec_ssp
  !Mass and Lbol info
  REAL(SP), INTENT(inout), DIMENSION(ntfull) :: mass_ssp, lbol_ssp

  !temp arrays for the isochrone data
  REAL(SP), DIMENSION(nt,nm) :: mini,mact,logl,logt,logg,&
       ffco,phase,lmdot

  !arrays holding the number of mass elements for each
  !isochrone and the age of each isochrone
  INTEGER, DIMENSION(nt)     :: nmass
  REAL(SP), DIMENSION(nt)    :: time
  REAL(SP), DIMENSION(nspec) :: tspec
  !structure containing all necessary parameters
  !(TYPE objects defined in sps_vars.f90)
  TYPE(PARAMS), INTENT(in) :: pset
  !CHARACTER(2) :: istr,istr2

  !--- group cache (ssp_cache_on=1; see SSPCACHE in sps_vars) ---
  LOGICAL :: use_cache, hbmod_act, hbmod_geo
  LOGICAL, DIMENSION(nsspgrp) :: need
  INTEGER :: lev, nm0, nmb, g, k, m, ir
  REAL(SP) :: fe, bscoef, hbw_geo, mhbmax, u
  REAL(SP), DIMENSION(nsspgrp) :: coefg
  REAL(SP), DIMENSION(nm) :: w0, r_mini, r_mact, r_logl, r_logt, r_logg, r_phase
  REAL(SP), DIMENSION(nspec,nsspgrp) :: gsp
  TYPE(SPECREC) :: rec
  !accumulator: hash of (group, library node[, dust node]) -> weight
  INTEGER, PARAMETER :: hcap=131071
  INTEGER(8), DIMENSION(hcap), SAVE :: hkey=-1_8
  REAL(SP),   DIMENSION(hcap), SAVE :: hval=0.
  INTEGER,    DIMENSION(hcap), SAVE :: hslot=0
  INTEGER :: nslot

  !-----------------------------------------------------------!
  !--------------------------Setup----------------------------!
  !-----------------------------------------------------------!

  IF (check_sps_setup.EQ.0) THEN
     WRITE(*,*) 'SSP_GEN ERROR0: '//&
          'SPS_SETUP must be run once before calling SSP_GEN. '
     STOP
  ENDIF

  !reset arrays
  spec_ssp = 0.
  mass_ssp = 0.
  lbol_ssp = 0.

  !test metallicity range
  IF (pset%zmet.LT.1.OR.pset%zmet.GT.nz) THEN
     WRITE(*,*) 'SSP_GEN ERROR: metallicity outside of range',pset%zmet
     STOP
  ENDIF

  !test DRO3 blue-HB composition index
  IF (pset%bhbcomp.LT.1.OR.pset%bhbcomp.GT.nz_dro) THEN
     WRITE(*,*) 'SSP_GEN ERROR: bhbcomp outside of range',pset%bhbcomp
     STOP
  ENDIF

  !test afe range
  IF (pset%afeindx.LT.1.OR.pset%afeindx.GT.nafe) THEN
     WRITE(*,*) 'SSP_GEN ERROR: afe outside of range',pset%afeindx
     STOP
  ENDIF

  IF (isoc_type.EQ.'bpss') THEN

     !the BPASS SSPs are stored in a master array so simply
     !pull the relevant metallicity model into spec_ssp
     spec_ssp = bpass_spec_ssp(:,:,pset%zmet)
     mass_ssp = bpass_mass_ssp(:,pset%zmet)

  ELSE

     IF (imf_type.NE.0.AND.imf_type.NE.1.AND.imf_type.NE.2.&
          .AND.imf_type.NE.3.AND.imf_type.NE.4.AND.imf_type.NE.5) THEN
        WRITE(*,*) 'SSP_GEN ERROR: IMF type outside of range',imf_type
        STOP
     ENDIF

     !dump IMF parameters into common block
     imf_alpha(1) = pset%imf1
     imf_alpha(2) = pset%imf2
     imf_alpha(3) = pset%imf3
     imf_vdmc     = pset%vdmc
     imf_mdave    = pset%mdave

     !read in user-defined IMF (this needs to be done here rather than
     !in sps_setup because the user can change the IMF without having
     !to re-run the setup
     IF (imf_type.EQ.5) THEN
        IF (TRIM(pset%imf_filename).EQ.'') THEN
           OPEN(13,FILE=TRIM(SPS_HOME)//'/data/imf.dat',ACTION='READ',STATUS='OLD')
        ELSE
           OPEN(13,FILE=TRIM(SPS_HOME)//'/data/'//TRIM(pset%imf_filename),&
                ACTION='READ',STATUS='OLD')
        ENDIF
        DO i=1,100
           READ(13,*,IOSTAT=stat) imf_user_alpha(1,i),imf_user_alpha(2,i),&
                imf_user_alpha(3,i)
           IF (stat.NE.0) GOTO 29
        ENDDO
        WRITE(*,*) 'SSP_GEN ERROR: didnt finish reading in the imf file'
        STOP
29      CONTINUE
        CLOSE(13)
        n_user_imf = i-1
        !define the upper and lower IMF limits
        imf_lower_limit = imf_user_alpha(1,1)
        imf_upper_limit = imf_user_alpha(2,n_user_imf)
     ENDIF

     !transfer isochrones into temporary arrays
     mini  = mini_isoc(pset%zmet,pset%afeindx,:,:)  !initial mass
     mact  = mact_isoc(pset%zmet,pset%afeindx,:,:)  !actual (present) mass
     logl  = logl_isoc(pset%zmet,pset%afeindx,:,:)  !log(Lbol)
     logt  = logt_isoc(pset%zmet,pset%afeindx,:,:)  !log(Teff)
     logg  = logg_isoc(pset%zmet,pset%afeindx,:,:)  !log(g)
     ffco  = ffco_isoc(pset%zmet,pset%afeindx,:,:)  !is the TP-AGB star C-rich or O-rich?
     phase = phase_isoc(pset%zmet,pset%afeindx,:,:) !flag indicating phase of evolution
     lmdot = lmdot_isoc(pset%zmet,pset%afeindx,:,:) !log Mdot
     nmass = nmass_isoc(pset%zmet,pset%afeindx,:)   !number of elements per isochrone
     time  = timestep_isoc(pset%zmet,pset%afeindx,:)!age of each isochrone in log(yr)


     !write for control
     IF (verbose.EQ.1) THEN
        WRITE(*,*)
        WRITE(*,'("   Log(Z/Zsol): ",F6.3)') LOG10(zlegend(pset%zmet)/0.019)
        WRITE(*,'("   Fraction of blue HB stars: ",F6.3)') pset%fbhb
        WRITE(*,'("   Ratio of BS to HB stars  : ",F6.3)') pset%sbss
        WRITE(*,'("   Shift to TP-AGB [log(Teff),log(Lbol)]: ",F5.2,1x,F5.2)') &
             pset%delt, pset%dell
        IF (imf_type.EQ.2) THEN
           WRITE(*,'("   IMF: ",I1,", slopes= ",3F4.1)') &
                imf_type,imf_alpha
        ELSE IF (imf_type.EQ.3) THEN
           WRITE(*,'("   IMF: ",I1,", cut-off= ",F4.2)') imf_type,imf_vdmc
        ELSE
           WRITE(*,'("   IMF: ",I1)') imf_type
        ENDIF
     ENDIF

     !-----------------------------------------------------------!
     !---------------------Generate SSPs-------------------------!
     !-----------------------------------------------------------!

     !group cache: only for isochrones whose HB modification is the MIST/BaSTI one,
     !and only when every age is requested
     use_cache = ssp_cache_on.EQ.1.AND.(isoc_type.EQ.'mist'.OR.isoc_type.EQ.'bsti')&
          .AND.MINVAL(pset%ssp_gen_age).EQ.1
     lev = 3
     IF (use_cache) THEN
        IF (.NOT.ALLOCATED(ssp_grpcache)) ALLOCATE(ssp_grpcache(nz,nafe))
        lev = ssp_regen_level
        IF (.NOT.ssp_grpcache(pset%zmet,pset%afeindx)%valid) lev = 3
        IF (.NOT.ALLOCATED(ssp_grpcache(pset%zmet,pset%afeindx)%grp)) THEN
           ALLOCATE(ssp_grpcache(pset%zmet,pset%afeindx)%grp(nspec,nsspgrp,nt))
           ALLOCATE(ssp_grpcache(pset%zmet,pset%afeindx)%wimf(nm,nt))
           lev = 3
        ENDIF
        !groups to (re)compute: all, or the E-AGB and TP-AGB ones (5-8)
        need = lev.GE.3
        IF (lev.EQ.2) need(5:8) = .TRUE.
     ENDIF

     !loop over each isochrone
     DO i=1,nt

        !flag that allows us to compute only a subset of models
        IF (pset%ssp_gen_age(i).EQ.0) CYCLE

        !reset arrays
        hb_wght  = 0.
        wght     = 0.

        IF (verbose.EQ.1) &
             WRITE(*,'("age=",F5.2)') time(i)

        !compute IMF-based weights (cached between calls with the group cache:
        !any change of the IMF triggers a full regeneration)
        IF (use_cache.AND.lev.LT.3) THEN
           wght = ssp_grpcache(pset%zmet,pset%afeindx)%wimf(:,i)
        ELSE
           CALL IMF_WEIGHT(mini(i,:),wght,nmass(i))
           IF (use_cache) ssp_grpcache(pset%zmet,pset%afeindx)%wimf(:,i) = wght
        ENDIF

        IF (use_cache) THEN
           !keep the unmodified isochrone and IMF weights for the geometry pass
           w0      = wght
           nm0     = nmass(i)
           r_mini  = mini(i,:)
           r_mact  = mact(i,:)
           r_logl  = logl(i,:)
           r_logt  = logt(i,:)
           r_logg  = logg(i,:)
           r_phase = phase(i,:)
        ENDIF
        nmb = nmass(i)

        !modify the horizontal branch
        !need the hb weight for the blue stragglers too
        IF (pset%fbhb.GT.0.0.OR.pset%sbss.GT.1E-3) &
             CALL MOD_HB(pset%fbhb,i,mini,mact,logl,logt,logg,phase,&
             wght,hb_wght,nmass,time(i),&
          npts_dro(pset%bhbcomp),mact_dro(pset%bhbcomp,:),logl_dro(pset%bhbcomp,:),&
          logt_dro(pset%bhbcomp,:),logg_dro(pset%bhbcomp,:),w_dro(pset%bhbcomp,:))
        !were blue HB points added (and the low-mass phases 3-6 scaled by 1-fbhb)?
        hbmod_act = nmass(i).GT.nmb

        !add in blue stragglers
        IF (time(i).GE.bhb_sbs_time.AND.pset%sbss.GT.1E-3) &
             CALL ADD_BS(pset%sbss,i,mini,mact,logl,logt,logg,phase,&
             wght,hb_wght,nmass)

        !modify the TP-AGB stars and Post-AGB stars
        CALL MOD_GB(pset%zmet,i,time,pset%delt,pset%dell,pset%pagb,&
             pset%redgb,pset%agb,nmass(i),logl,logt,phase,wght)

        ii = 1 + (i-1)*time_res_incr

        !compute IMF-weighted mass of the SSP
        mass_ssp(ii) = SUM(wght(1:nmass(i))*mact(i,1:nmass(i)))

        !add in remant masses
        IF (add_stellar_remnants.EQ.1) THEN
           CALL ADD_REMNANTS(mass_ssp(ii),MAXVAL(mini(i,:)))
        ENDIF

        !compute IMF-weighted bolometric luminosity (actually log(Lbol))
        lbol_ssp(ii) = LOG10(SUM(wght(1:nmass(i))*10**logl(i,1:nmass(i))))

        !compute SSP spectrum
        spec_ssp(:,ii) = 0.
        !normalisation of the weight passed to GETSPEC (used there only in warning
        !messages); computed once per isochrone rather than once per star, which was
        !O(nmass^2) calls to pow and ~20% of the SSP time
        IF (.NOT.use_cache.OR.lev.GE.2) &
             wlmax = MAXVAL(wght(1:nmass(i))*10**logl(i,1:nmass(i)))

        IF (use_cache) THEN

           !coefficients of the groups for the actual parameters
           fe = 0.
           IF (hbmod_act) fe = pset%fbhb
           bscoef = 0.
           IF (time(i).GE.bhb_sbs_time.AND.pset%sbss.GT.1E-3) bscoef = pset%sbss*hb_wght
           coefg = (/1.0_sp, pset%redgb, pset%redgb*(1-fe), pset%redgb, &
                pset%redgb*(1-fe), pset%redgb, pset%agb*pset%redgb*(1-fe), &
                pset%agb*pset%redgb, pset%pagb*(1-fe), pset%pagb, fe, bscoef/)

           IF (lev.GE.2) THEN

              !geometry pass: the isochrone with blue HB and BS points always present
              !(placeholder fbhb=0.5, sbss=1) and only the spectral effects of MOD_GB
              !(delt, dell); weights are recovered without the parameter factors
              mini(i,:)  = r_mini
              mact(i,:)  = r_mact
              logl(i,:)  = r_logl
              logt(i,:)  = r_logt
              logg(i,:)  = r_logg
              phase(i,:) = r_phase
              nmass(i)   = nm0
              wght       = w0
              hbw_geo    = 0.
              CALL MOD_HB(0.5_sp,i,mini,mact,logl,logt,logg,phase,&
                   wght,hbw_geo,nmass,time(i),&
                   npts_dro(pset%bhbcomp),mact_dro(pset%bhbcomp,:),&
                   logl_dro(pset%bhbcomp,:),logt_dro(pset%bhbcomp,:),&
                   logg_dro(pset%bhbcomp,:),w_dro(pset%bhbcomp,:))
              hbmod_geo = nmass(i).GT.nm0
              nmb = nmass(i)
              IF (time(i).GE.bhb_sbs_time) &
                   CALL ADD_BS(1.0_sp,i,mini,mact,logl,logt,logg,phase,&
                   wght,hbw_geo,nmass)
              CALL MOD_GB(pset%zmet,i,time,pset%delt,pset%dell,1.0_sp,&
                   1.0_sp,1.0_sp,nmass(i),logl,logt,phase,wght)

              !mass limit of the stars MOD_HB scales by (1-fbhb), as in MOD_HB
              mhbmax = -1.0
              DO j=1,nm
                 IF (r_phase(j).GE.3.0.AND.r_phase(j).LE.5.0) mhbmax = MAX(mhbmax,r_mini(j))
              ENDDO
              mhbmax = mhbmax + 2E-3

              nslot = 0
              DO j=1,nmass(i)
                 IF (.NOT.((pset%evtype.EQ.-1.OR.pset%evtype.EQ.phase(i,j))&
                      .AND.mini(i,j).LT.pset%masscut)) CYCLE
                 !group and weight without the parameter factors
                 IF (j.LE.nm0) THEN
                    u = w0(j)
                 ELSE IF (phase(i,j).EQ.8.0) THEN
                    u = wght(j)/0.5_sp
                 ELSE IF (phase(i,j).EQ.7.0.AND.hbw_geo.GT.0.0) THEN
                    u = wght(j)/hbw_geo
                 ELSE
                    u = 0.
                 ENDIF
                 g = SSPGROUP(phase(i,j), hbmod_geo.AND.j.LE.nm0.AND.mini(i,j).LE.mhbmax)
                 IF (.NOT.need(g).OR.u.LE.0.0) CYCLE
                 CALL GETSPEC_REC(pset,mact(i,j),logt(i,j),10**logl(i,j),logg(i,j),&
                      phase(i,j),ffco(i,j),lmdot(i,j),u/MAX(wlmax,tiny_number),rec)
                 !a star with a non-finite spectrum is dropped, as GETSPEC's MAX(spec,tiny)
                 !does in the per-star sum (e.g. blue stragglers that ADD_BS places at
                 !negative masses in the oldest isochrones)
                 IF (.NOT.(rec%coef.EQ.rec%coef.AND.ABS(rec%coef).LT.HUGE(1.0_sp))) CYCLE
                 IF (ANY(.NOT.(rec%w(1:rec%n).EQ.rec%w(1:rec%n)))) CYCLE
                 IF (rec%dlib.GT.0) THEN
                    IF (ANY(.NOT.(rec%dw.EQ.rec%dw))) CYCLE
                 ENDIF
                 IF (rec%dlib.EQ.0) THEN
                    DO k=1,rec%n
                       CALL HADD(HKEYOF(g,rec%lib,rec%i1(k),rec%i2(k),rec%i3(k),0,1,1),&
                            u*rec%coef*rec%w(k))
                    ENDDO
                 ELSE
                    DO k=1,rec%n
                       DO m=1,4
                          CALL HADD(HKEYOF(g,rec%lib,rec%i1(k),rec%i2(k),rec%i3(k),&
                               rec%dlib,rec%dj(m),rec%dk(m)),u*rec%coef*rec%w(k)*rec%dw(m))
                       ENDDO
                    ENDDO
                 ENDIF
              ENDDO

              !group spectra from the accumulated weights; store them
              DO g=1,nsspgrp
                 IF (need(g)) gsp(:,g) = 0.
              ENDDO
              CALL HEVAL()
              DO g=1,nsspgrp
                 IF (need(g)) ssp_grpcache(pset%zmet,pset%afeindx)%grp(:,g,i) = &
                      REAL(gsp(:,g),KIND(1.0))
              ENDDO

           ENDIF

           !SSP = sum of the groups x coefficients (groups not recomputed now are
           !taken straight from the cache)
           DO g=1,nsspgrp
              IF (coefg(g).EQ.0.0) CYCLE
              IF (lev.GE.2.AND.need(g)) THEN
                 spec_ssp(:,ii) = spec_ssp(:,ii) + coefg(g)*gsp(:,g)
              ELSE
                 spec_ssp(:,ii) = spec_ssp(:,ii) + &
                      coefg(g)*ssp_grpcache(pset%zmet,pset%afeindx)%grp(:,g,i)
              ENDIF
           ENDDO
           spec_ssp(:,ii) = MAX(spec_ssp(:,ii),tiny_number)
           CYCLE

        ENDIF

        DO j=1,nmass(i)

           tco = ffco(i,j)
           IF (phase(i,j).EQ.5.AND.tco.GT.1.0) THEN
              !dilute the C star fraction
              !IF (1.0.GE.pset%fcstar) tco = 1.0
           ENDIF

           CALL GETSPEC(pset,mact(i,j),logt(i,j),&
                10**logl(i,j),logg(i,j),phase(i,j),tco,lmdot(i,j),&
                wght(j)/wlmax,tspec)

           !only construct SSPs for particular evolutionary
           !phases if evtype NE -1
           IF ((pset%evtype.EQ.-1.OR.pset%evtype.EQ.phase(i,j))&
                .AND.mini(i,j).LT.pset%masscut) &
                spec_ssp(:,ii) = wght(j)*tspec + spec_ssp(:,ii)

        ENDDO

     ENDDO

     IF (use_cache) ssp_grpcache(pset%zmet,pset%afeindx)%valid = .TRUE.

  ENDIF

  !-------------------------------------------------------------!
  !-now interpolate the SSPs to fill out the expanded time grid-!
  !-------------------------------------------------------------!

  IF (time_res_incr.GT.1) THEN
     DO j=1,ntfull
        IF (MOD(j-1,time_res_incr).EQ.0) CYCLE
        klo = MAX(MIN(locate(time,time_full(j)),nt-1),1)
        dt  = (time_full(j)-time(klo))/(time(klo+1)-time(klo))
        klo = 1+(klo-1)*time_res_incr
        khi = klo+time_res_incr
        spec_ssp(:,j) = 10**( (1-dt)*LOG10(spec_ssp(:,klo)) + &
             dt*LOG10(spec_ssp(:,khi)))
        lbol_ssp(j)   = (1-dt)*lbol_ssp(klo)   + dt*lbol_ssp(khi)
        mass_ssp(j)   = (1-dt)*mass_ssp(klo)   + dt*mass_ssp(khi)
     ENDDO
  ENDIF

  !-------------------------------------------------------------!
  !-------add the nebular emission model at the SSP level-------!
  !-------------------------------------------------------------!

  IF (add_neb_emission.EQ.2) THEN
     CALL ADD_NEBULAR(pset,spec_ssp,tspec_ssp)
     spec_ssp = tspec_ssp
  ENDIF

  !-------------------------------------------------------------!
  !---------------add X-ray binaries the SSP level--------------!
  !-------------------------------------------------------------!

  IF (add_xrb_emission.EQ.1) THEN
     CALL ADD_XRB(pset,spec_ssp,tspec_ssp)
     spec_ssp = tspec_ssp
  ENDIF

  !-------------------------------------------------------------!
  !--------now smooth by an instrumental LSF if provided--------!
  !-------------------------------------------------------------!

  IF (smooth_lsf.EQ.1) THEN
     DO j=1,ntfull
        CALL SMOOTHSPEC(spec_lambda,spec_ssp(:,j),99.d0,lsfinfo%minlam,&
             lsfinfo%maxlam,lsfinfo%lsf)
     ENDDO
  ENDIF


CONTAINS

  INTEGER FUNCTION SSPGROUP(ph, low)
    !group of an isochrone point; the group coefficients are set in the main loop:
    ! 1 other phases  2 RGB  3/4 CHeB  5/6 E-AGB  7/8 TP-AGB  9/10 post-AGB
    ! (odd/even: low-mass stars scaled by 1-fbhb / not), 11 blue HB, 12 blue stragglers
    REAL(SP), INTENT(in) :: ph
    LOGICAL, INTENT(in) :: low
    SELECT CASE (NINT(ph))
    CASE (2)
       SSPGROUP = 2
    CASE (3)
       SSPGROUP = 4
       IF (low) SSPGROUP = 3
    CASE (4)
       SSPGROUP = 6
       IF (low) SSPGROUP = 5
    CASE (5)
       SSPGROUP = 8
       IF (low) SSPGROUP = 7
    CASE (6)
       SSPGROUP = 10
       IF (low) SSPGROUP = 9
    CASE (8)
       SSPGROUP = 11
    CASE (7)
       SSPGROUP = 12
    CASE DEFAULT
       SSPGROUP = 1
    END SELECT
  END FUNCTION SSPGROUP

  INTEGER(8) FUNCTION HKEYOF(gg,lib,a,b,c,dl,dj,dk)
    INTEGER, INTENT(in) :: gg,lib,a,b,c,dl,dj,dk
    HKEYOF = gg
    HKEYOF = HKEYOF*16 + lib
    HKEYOF = HKEYOF*1024 + a
    HKEYOF = HKEYOF*1024 + b
    HKEYOF = HKEYOF*64 + c
    HKEYOF = HKEYOF*4 + dl
    HKEYOF = HKEYOF*16 + dj
    HKEYOF = HKEYOF*64 + dk
  END FUNCTION HKEYOF

  SUBROUTINE HDECODE(key,gg,lib,a,b,c,dl,dj,dk)
    INTEGER(8), INTENT(in) :: key
    INTEGER, INTENT(out) :: gg,lib,a,b,c,dl,dj,dk
    INTEGER(8) :: x
    x  = key
    dk = INT(MOD(x,64_8)); x = x/64
    dj = INT(MOD(x,16_8)); x = x/16
    dl = INT(MOD(x,4_8));  x = x/4
    c  = INT(MOD(x,64_8)); x = x/64
    b  = INT(MOD(x,1024_8)); x = x/1024
    a  = INT(MOD(x,1024_8)); x = x/1024
    lib = INT(MOD(x,16_8)); x = x/16
    gg = INT(x)
  END SUBROUTINE HDECODE

  SUBROUTINE HADD(key,w)
    !hval(key) += w (open addressing, linear probing)
    INTEGER(8), INTENT(in) :: key
    REAL(SP), INTENT(in) :: w
    INTEGER :: h
    h = INT(MOD(key,INT(hcap,8))) + 1
    DO
       IF (hkey(h).EQ.key) THEN
          hval(h) = hval(h) + w
          RETURN
       ELSE IF (hkey(h).LT.0) THEN
          IF (nslot.GE.hcap-1) THEN
             WRITE(*,*) 'SSP_GEN ERROR: node accumulator full'
             STOP
          ENDIF
          hkey(h) = key
          hval(h) = w
          nslot = nslot+1
          hslot(nslot) = h
          RETURN
       ENDIF
       h = h+1
       IF (h.GT.hcap) h = 1
    ENDDO
  END SUBROUTINE HADD

  SUBROUTINE HEVAL()
    !add the accumulated library nodes into the group spectra gsp, then clear the table.
    !Nodes with a dust shell are first summed per (group, DUSTY node), then smoothed above
    !3um and multiplied by the DUSTY flux ratio (both linear, so this equals the sum over stars)
    INTEGER :: s, gg, lib, a, b, c, dl, dj, dk, nc, ic, ck
    INTEGER, DIMENSION(nslot) :: sl, sa, sb, sc3, nxt
    INTEGER, DIMENSION(nslot) :: cg, cdl, cdj, cdk, head
    !combo index of each (group, dusty node): group<=16, dl<=3, dj<16, dk<64
    INTEGER, DIMENSION(0:16*4*16*64-1) :: cidx
    REAL(SP), DIMENSION(nspec) :: tmp
    nc = 0
    cidx = 0
    DO s=1,nslot
       CALL HDECODE(hkey(hslot(s)),gg,lib,a,b,c,dl,dj,dk)
       IF (dl.EQ.0) THEN
          CALL LIBAXPY(pset,lib,a,b,c,hval(hslot(s)),gsp(:,gg))
       ELSE
          ck = ((gg*4+dl)*16+dj)*64+dk
          ic = cidx(ck)
          IF (ic.EQ.0) THEN
             nc = nc+1
             cg(nc) = gg
             cdl(nc) = dl
             cdj(nc) = dj
             cdk(nc) = dk
             head(nc) = 0
             cidx(ck) = nc
             ic = nc
          ENDIF
          !prepend slot s to the list of combo ic
          sl(s) = lib
          sa(s) = a
          sb(s) = b
          sc3(s) = c
          nxt(s) = head(ic)
          head(ic) = s
       ENDIF
    ENDDO
    DO ic=1,nc
       tmp = 0.
       s = head(ic)
       DO WHILE (s.GT.0)
          CALL LIBAXPY(pset,sl(s),sa(s),sb(s),sc3(s),hval(hslot(s)),tmp)
          s = nxt(s)
       ENDDO
       CALL SMOOTH_AGB_IR(tmp)
       gsp(:,cg(ic)) = gsp(:,cg(ic)) + tmp*flux_dagb(:,cdl(ic),cdj(ic),cdk(ic))
    ENDDO
    DO s=1,nslot
       hkey(hslot(s)) = -1_8
       hval(hslot(s)) = 0.
    ENDDO
    nslot = 0
  END SUBROUTINE HEVAL

END SUBROUTINE SSP_GEN


