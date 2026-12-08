FUNCTION COMPUTE_TAU1(cstar,mact,logt,logl,logg,zz,lmdot)

  !routine to compute tau at 1um from input
  !stellar parameters.  See Villaume et al. (2015)
  
  USE sps_vars
  IMPLICIT NONE
  INTEGER, INTENT(in) :: cstar
  REAL(SP), INTENT(in)  :: mact,logt,logl,logg, zz,lmdot
  REAL(SP) :: compute_tau1, radius, period, vexp, vexp_max
  REAL(SP) :: rin, delta, kappa, delta_agb, mdot

  !-----------------------------------------------------------!
  !write(*,*) 'in function: ', cstar
  !dust-to-gas ratio depends on C/O
  IF (cstar.EQ.1) THEN
     delta_agb = 0.0025
  ELSE
     delta_agb = 0.01
  ENDIF

  !extinction coefficient depends on grain composition (C/O)
  IF (cstar.EQ.1) THEN
     !sum of AmC and SiC (90%+10%)
     kappa = 3200.
  ELSE
     !Sil
     kappa = 3000.
  ENDIF
  
  !stellar radius in solar units
  radius = SQRT(mact*msun*newton/10**logg) / rsun
 
  !fundamental pulsation period in days
  period = 10**( -2.07 + 1.94*LOG10(radius)-0.9*LOG10(mact) )
  
  !expansion velocity in km/s
  vexp     = -13.5 + 0.056*period
  !metallicity dependent maximum (Bressan et al. 1998)
  !this implicitly introduces a (strong) metallicity
  !dependence on the dust-to-gas ratio (see below)
  !vexp_max = 6.5*zz/0.008 + 0.00226*period
  vexp     = MAX(MIN(vexp,15.0),3.0)

  !mass-loss rate in Msun/yr
  IF (use_isoc_mdot.EQ.1) THEN
     IF (isoc_type.NE.'mist') THEN
        WRITE(*,*) 'ADD_AGB_DUST ERROR: use_isoc_mist=1 but isoc_type NE MIST!'
        STOP
     ENDIF
     !use Mdot from the isochrone files
     mdot = MIN(10**lmdot,1E-4)
  ELSE
     !see Vassiliadis & Wood (1993) for details
     IF (period.LT.500.) THEN
        IF (mact.LT.2.5) THEN
           mdot = 10**(-11.4+0.0123*period)
        ELSE
           mdot = 10**(-11.4+0.0125*(period-100*(mact-2.5)))
        ENDIF
     ELSE
        !superwind phase
        mdot = 10**logl/vexp*1.93E3*yr2sc/clight
     ENDIF
  ENDIF

  !inner radius (assuming Td=1100K for C-rich and 
  !Td=700 for O-rich) in cm
  IF (cstar.EQ.1) THEN
    rin = 1.92E12 * (10**logl)**0.5
  ELSE 
    rin = 4.74E12 * (10**logl)**0.5
  ENDIF

  !dust-to-gas ratio
  delta = delta_agb * vexp**2 / 225. * (10**logl/1E4)**(-0.6)

  !finally, compute tau (and convert to cgs)
  compute_tau1 = kappa * delta * (mdot*msun/yr2sc) &
       / rin / (4*mypi) / (vexp*1E5)

  !WRITE(*,'(13ES11.2)') mact,logl,logg,radius,period,mdot,rin,&
  !     vexp,delta,compute_tau1

END FUNCTION COMPUTE_TAU1

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

SUBROUTINE ADD_AGB_DUST(weight,tspec,mact,logt,logl,logg,zz,&
     tco,lmdot)

  !routine to add a circumstellar dust shell to AGB stars
  !computes the optical depth at 1um from stellar parameters
  !then looks up the corresponding DUSTY model given the C/O
  !ratio and Teff (ADD_AGB_DUST_REC), smooths the stellar spectrum
  !above 3um to the resolution of the DUSTY models and applies the shell

  USE sps_vars
  IMPLICIT NONE

  REAL(SP), DIMENSION(nspec), INTENT(inout) :: tspec
  REAL(SP), INTENT(in)  :: weight,mact,logt,logl,logg,zz,tco,lmdot
  REAL(SP), DIMENSION(nspec) :: dusty
  TYPE(SPECREC) :: rec
  INTEGER :: k

  CALL ADD_AGB_DUST_REC(weight,mact,logt,logl,logg,zz,tco,lmdot,rec)
  IF (rec%dlib.EQ.0) RETURN

  !the stellar spectrum is smoothed to sigma=10000 km/s above 3um (the resolution of the
  !DUSTY models) before applying the shell. This used to be
  !  CALL SMOOTHSPEC(spec_lambda,tspec,10000.d0,30000.d0,100000000.d0)
  !which costs O(npix x kernel) exponentials per AGB star and dominated SSP generation
  !(>99% of the time on a 50 km/s grid to 5.5um); SMOOTH_AGB_IR does the same convolution
  !on a coarse log grid (same effective sigma) at ~1e-3 of the cost.
  CALL SMOOTH_AGB_IR(tspec)
  dusty = 0.
  DO k=1,4
     dusty = dusty + rec%dw(k)*flux_dagb(:,rec%dlib,rec%dj(k),rec%dk(k))
  ENDDO
  tspec = tspec * dusty

END SUBROUTINE ADD_AGB_DUST

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

SUBROUTINE ADD_AGB_DUST_REC(weight,mact,logt,logl,logg,zz,tco,lmdot,rec)

  !DUSTY shell for an AGB star: sets rec%dlib (=cstar+1; 0 if no shell),
  !rec%dj, rec%dk (Teff, tau1 grid nodes) and rec%dw (bilinear weights)

  USE sps_vars
  USE sps_utils, ONLY: locate
  IMPLICIT NONE

  REAL(SP), INTENT(in)  :: weight,mact,logt,logl,logg,zz,tco,lmdot
  TYPE(SPECREC), INTENT(inout) :: rec
  INTEGER :: cstar,jlo,klo
  REAL(SP) :: tau1,dj,dk, compute_tau1, loggi

  !-----------------------------------------------------------!

  rec%dlib = 0

  IF (tco.GT.1) THEN
     cstar=1
  ELSE
     cstar=0
  ENDIF

  !we need to recompute loggi here because the BaSTI
  !isochrones do not come with logg pre-tabulated
  IF (isoc_type.EQ.'bsti') THEN
     loggi = LOG10( gsig4pi*mact/10**logl ) + 4*logt
  ELSE
     loggi = logg
  ENDIF
  !compute tau1 based on input stellar parameters
  tau1 = compute_tau1(cstar,mact,logt,logl,loggi,zz,lmdot)

  !allow the user to manually adjust the tau1 value
  !by an overall scale factor
  tau1 = tau1*weight

  IF (tau1.LE.tiny_number) RETURN

  !find dusty model given tau1,tco,Teff
  jlo = MIN(MAX(locate(teff_dagb(cstar+1,:),10**logt),1),&
       nteff_dagb-1)
  klo = MIN(MAX(locate(tau1_dagb(cstar+1,:),LOG10(tau1)),1),ntau_dagb-1)

  dj   = (10**logt-teff_dagb(cstar+1,jlo)) / &
       (teff_dagb(cstar+1,jlo+1)-teff_dagb(cstar+1,jlo))
  dk   = (LOG10(tau1)-tau1_dagb(cstar+1,klo)) / &
       (tau1_dagb(cstar+1,klo+1)-tau1_dagb(cstar+1,klo))

  !don't allow extrapolation off the grid
  dj = MIN(MAX(dj,-1.0),1.0)
  dk = MIN(MAX(dk,-1.0),1.0)

  !bilinear interpolation (the DUSTY spectra are flux_out/flux_in)
  rec%dlib = cstar+1
  rec%dj   = (/jlo,jlo+1,jlo+1,jlo/)
  rec%dk   = (/klo,klo,klo+1,klo+1/)
  rec%dw   = (/(1-dj)*(1-dk),dj*(1-dk),dj*dk,(1-dj)*dk/)

END SUBROUTINE ADD_AGB_DUST_REC

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

SUBROUTINE SMOOTH_AGB_IR(spec)

  !Gaussian smoothing in velocity (sigma = sig_agb km/s) of spec(lambda >= lmin_agb),
  !equivalent to SMOOTHSPEC(spec_lambda,spec,sig_agb,lmin_agb,1E8) but computed on a
  !coarse ln(lambda) grid of step dv_agb km/s:
  !  1. average the (piecewise-linear) spectrum into the coarse bins (exact integrals)
  !  2. convolve with a Gaussian of sigma_g = sqrt(sig^2 - dv^2/4), so that the binning
  !     (box, variance dv^2/12) and the linear interpolation back (triangle, dv^2/6)
  !     restore an effective sigma of sig_agb
  !  3. linearly interpolate back onto spec_lambda for lambda >= lmin_agb
  !Pixels below lmin_agb are unchanged; the kernel is truncated at +/-4 sigma and
  !renormalised at the ends of the grid (as SMOOTHSPEC). Weights are set up on the first call.

  USE sps_vars
  USE sps_utils, ONLY: locate
  IMPLICIT NONE

  REAL(SP), DIMENSION(nspec), INTENT(inout) :: spec
  REAL(SP), PARAMETER :: sig_agb=10000., dv_agb=2500., lmin_agb=30000.
  INTEGER,  SAVE :: init=0, nc=0, nk=0, ifst=0, i1=0
  REAL(SP), ALLOCATABLE, SAVE :: ke(:), ker(:), wfine(:), dce(:)
  INTEGER,  ALLOCATABLE, SAVE :: je(:), jfine(:)
  REAL(SP), ALLOCATABLE, SAVE :: fe(:)
  REAL(SP), DIMENSION(nspec) :: cum
  REAL(SP), ALLOCATABLE :: ce(:), bavg(:), sm(:)
  REAL(SP) :: ckms, dln, lo, sg, ws, s
  INTEGER :: i, j, k, n

  !---------------------------------------------------------------!

  IF (init.EQ.0) THEN
     ckms = clight/1E13
     dln  = LOG(1+dv_agb/ckms)
     !coarse bin edges from 5 sigma below lmin_agb to the end of the grid
     lo = lmin_agb*EXP(-5*sig_agb/ckms)
     nc = INT(LOG(spec_lambda(nspec)/lo)/dln)          !number of coarse bins
     ALLOCATE(ke(nc+1),je(nc+1),fe(nc+1),dce(nc))
     DO j=1,nc+1
        ke(j) = lo*EXP((j-1)*dln)
        !fine pixel below the edge, and fractional position (for the cumulative integral)
        je(j) = MIN(MAX(locate(spec_lambda,ke(j)),1),nspec-1)
        fe(j) = (ke(j)-spec_lambda(je(j)))/(spec_lambda(je(j)+1)-spec_lambda(je(j)))
        fe(j) = MIN(MAX(fe(j),0.0),1.0)
     ENDDO
     DO j=1,nc
        dce(j) = ke(j+1)-ke(j)
     ENDDO
     ifst = je(1)
     !Gaussian kernel on the coarse grid
     sg = SQRT(sig_agb**2-dv_agb**2/4.)/dv_agb             !in coarse pixels
     nk = CEILING(4*sg)
     ALLOCATE(ker(-nk:nk))
     DO k=-nk,nk
        ker(k) = EXP(-0.5*(k/sg)**2)
     ENDDO
     !fine pixels to replace: lambda >= lmin_agb; coarse bin centres at sqrt(ke(j)*ke(j+1))
     i1 = MIN(MAX(locate(spec_lambda,lmin_agb),1),nspec)
     IF (spec_lambda(i1).LT.lmin_agb) i1 = i1+1
     n = MAX(nspec-i1+1,0)
     ALLOCATE(jfine(n),wfine(n))
     DO i=1,n
        s = LOG(spec_lambda(i1+i-1)/lo)/dln - 0.5          !position in units of bin centres
        j = MIN(MAX(INT(FLOOR(s))+1,1),nc-1)
        jfine(i) = j
        wfine(i) = MIN(MAX(s-(j-1),0.0),1.0)
     ENDDO
     init = 1
  ENDIF

  IF (nc.LT.2.OR.i1.GT.nspec) RETURN

  !1. cumulative trapezoidal integral from pixel ifst, then bin averages
  cum(ifst) = 0.
  DO i=ifst+1,nspec
     cum(i) = cum(i-1) + 0.5*(spec(i)+spec(i-1))*(spec_lambda(i)-spec_lambda(i-1))
  ENDDO
  ALLOCATE(ce(nc+1),bavg(nc),sm(nc))
  DO j=1,nc+1
     ce(j) = cum(je(j)) + fe(j)*(cum(je(j)+1)-cum(je(j)))
  ENDDO
  DO j=1,nc
     bavg(j) = (ce(j+1)-ce(j))/dce(j)
  ENDDO

  !2. convolution, renormalised where the kernel runs off the grid
  DO j=1,nc
     s  = 0.
     ws = 0.
     DO k=MAX(-nk,1-j),MIN(nk,nc-j)
        s  = s  + ker(k)*bavg(j+k)
        ws = ws + ker(k)
     ENDDO
     sm(j) = s/ws
  ENDDO

  !3. back onto the fine grid
  DO i=1,nspec-i1+1
     j = jfine(i)
     spec(i1+i-1) = (1-wfine(i))*sm(j) + wfine(i)*sm(j+1)
  ENDDO

  DEALLOCATE(ce,bavg,sm)

END SUBROUTINE SMOOTH_AGB_IR
