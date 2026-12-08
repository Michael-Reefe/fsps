FUNCTION LINTERPARR(xin,yin,xout)

  !routine to linearly interpolate a function yin(xin) at xout

  USE sps_vars
  USE sps_utils, ONLY: locate
  IMPLICIT NONE
  REAL(SP), DIMENSION(:), INTENT(in) :: xin,yin
  REAL(SP), INTENT(in), DIMENSION(:) :: xout
  REAL(SP), DIMENSION(SIZE(xout)) :: linterparr
  INTEGER :: klo,n,n2,i

  !---------------------------------------------------------------!
  !---------------------------------------------------------------!

  n   = SIZE(xin)
  n2  = SIZE(xout)

  DO i=1,n2
     klo = MAX(MIN(locate(xin,xout(i)),n-1),1)
     linterparr(i) = yin(klo) + (yin(klo+1)-yin(klo))*&
          (xout(i)-xin(klo))/(xin(klo+1)-xin(klo))
  ENDDO

END FUNCTION LINTERPARR

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

FUNCTION REBINARR(xin,yin,xout)

  !flux-conserving resampling of yin(xin) onto the points xout (both ascending):
  !each output point gets the mean of the piecewise-linear yin over its bin
  !(edges halfway between neighbouring xout), i.e. an average where xout is coarser
  !than xin and (to second order) an interpolation where it is finer. Output bins
  !that reach outside [xin(1),xin(n)] fall back to LINTERPARR.

  USE sps_vars
  USE sps_utils, ONLY: locate, linterparr
  IMPLICIT NONE
  REAL(SP), DIMENSION(:), INTENT(in) :: xin,yin
  REAL(SP), INTENT(in), DIMENSION(:) :: xout
  REAL(SP), DIMENSION(SIZE(xout)) :: rebinarr
  REAL(SP), DIMENSION(SIZE(xin)) :: cum
  REAL(SP) :: e1, e2
  INTEGER :: n, n2, i

  n  = SIZE(xin)
  n2 = SIZE(xout)
  rebinarr = linterparr(xin,yin,xout)
  IF (n.LT.2.OR.n2.LT.2) RETURN

  cum(1) = 0.
  DO i=2,n
     cum(i) = cum(i-1) + 0.5*(yin(i)+yin(i-1))*(xin(i)-xin(i-1))
  ENDDO

  DO i=1,n2
     IF (i.EQ.1) THEN
        e1 = xout(1) - 0.5*(xout(2)-xout(1))
     ELSE
        e1 = 0.5*(xout(i-1)+xout(i))
     ENDIF
     IF (i.EQ.n2) THEN
        e2 = xout(n2) + 0.5*(xout(n2)-xout(n2-1))
     ELSE
        e2 = 0.5*(xout(i)+xout(i+1))
     ENDIF
     IF (e1.LT.xin(1).OR.e2.GT.xin(n).OR.e2.LE.e1) CYCLE
     rebinarr(i) = (cumat(e2)-cumat(e1)) / (e2-e1)
  ENDDO

CONTAINS

  REAL(SP) FUNCTION CUMAT(x)
    !exact integral of the piecewise-linear yin from xin(1) to x
    REAL(SP), INTENT(in) :: x
    INTEGER :: k
    REAL(SP) :: yx
    k  = MAX(MIN(locate(xin,x),n-1),1)
    yx = yin(k) + (yin(k+1)-yin(k))*(x-xin(k))/(xin(k+1)-xin(k))
    CUMAT = cum(k) + 0.5*(yin(k)+yx)*(x-xin(k))
  END FUNCTION CUMAT

END FUNCTION REBINARR

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

FUNCTION TOSPEC(xin,yin)

  !a spectrum yin(xin) on the output grid spec_lambda: linear interpolation (as
  !FSPS always did) on the library's own grid, flux-conserving rebinning when the
  !output grid was set by the user (use_user_grid=1)

  USE sps_vars
  USE sps_utils, ONLY: linterparr, rebinarr
  IMPLICIT NONE
  REAL(SP), DIMENSION(:), INTENT(in) :: xin,yin
  REAL(SP), DIMENSION(nspec) :: tospec

  IF (use_user_grid.EQ.1) THEN
     tospec = rebinarr(xin,yin,spec_lambda)
  ELSE
     tospec = linterparr(xin,yin,spec_lambda)
  ENDIF

END FUNCTION TOSPEC

!------------------------------------------------------------!
!------------------------------------------------------------!
!------------------------------------------------------------!

FUNCTION TOSPECLOG(lxin,lyin)

  !as TOSPEC for a spectrum given as log10(y) vs log10(lambda): log-log interpolation
  !on the library's own grid (as FSPS always did), flux-conserving rebinning of y on
  !a user grid

  USE sps_vars
  USE sps_utils, ONLY: linterparr, rebinarr
  IMPLICIT NONE
  REAL(SP), DIMENSION(:), INTENT(in) :: lxin,lyin
  REAL(SP), DIMENSION(nspec) :: tospeclog

  IF (use_user_grid.EQ.1) THEN
     tospeclog = rebinarr(10**lxin,10**lyin,spec_lambda)
  ELSE
     tospeclog = 10**linterparr(lxin,lyin,LOG10(spec_lambda))
  ENDIF

END FUNCTION TOSPECLOG
