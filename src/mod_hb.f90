SUBROUTINE MOD_HB(f_bhb,t,mini,mact,logl,logt,logg,phase, &
     wght,hb_wght,nmass,hbtime,npts_hb,macthb,loglhb,logthb,logghb,whb)

  !routine to modify the horizontal branch to include bluer 
  !stars.  The fiducial HB stars are identified and then a fraction
  !f_bhb uniformly redistributed from the red clump to 10^4 K 
  !We also want to be able to call this routine when f_bhb=0 
  !in order to count the weight of stars on the HB.

  !see e.g. Sarajedini et al. 2007.  This treatment of BHB 
  !produces spectra similar to the Maraston 2005 models
  !see also Jimenez et al. 2004

  !Note that the parameter bhb_sbs_time, set in sps_vars.f90,
  !sets the turn-on time for this modification.

  USE sps_vars
  USE sps_utils, ONLY : imf, funcint
  IMPLICIT NONE

  REAL(SP), INTENT(inout), DIMENSION(nt,nm) :: mini,mact,&
       logl,logt,logg,phase
  !DRO3 blue-HB point set for the chosen composition (see sps_setup.f90 and
  !ISOCHRONES/DRO3/format_dro3_steady.py): npts_hb points, each an original
  !DRO3 model, with weights whb (sum = 1) proportional to p(track)*dt
  INTEGER, INTENT(in) :: npts_hb
  REAL(SP), INTENT(in), DIMENSION(nm_dro) :: macthb,loglhb,logthb,logghb,whb
  REAL(SP), INTENT(inout), DIMENSION(nm) :: wght
  REAL(SP), DIMENSION(nm) :: tphase=0.0
  INTEGER, INTENT(inout), DIMENSION(nt) :: nmass
  REAL(SP), INTENT(inout) :: hb_wght
  INTEGER, INTENT(in) :: t
  REAL(SP), INTENT(in) :: f_bhb, hbtime

  !number of blue HB to add per HB star
  !(not important b/c their total weight remains fixed)
  INTEGER, PARAMETER :: nhb=10
  INTEGER :: j, i, k, flip=0, tnhb
  REAL(SP) :: tgrad=0.,hblum=-999.,minteff=1E6
  REAL(SP) :: hb_wght0, hb_wght_f0, hb_wght_f1, mhbmax
  !tolerance on initial mass for a phase 3-6 point to count as part of the
  !current HB/AGB/post-AGB population (see mhbmax below)
  REAL(SP), PARAMETER :: dm_hb=2E-3
  REAL(SP), DIMENSION(nhb) :: dumarr=0.
  LOGICAL :: do_mod

  !---------------------------------------------------------------!
  !---------------------------------------------------------------!

  hblum    = -999.
  flip     = 0
  hb_wght  = 0.
  hb_wght0 = 0.
  tphase   = phase(t,:)

  !we need to count the total number of HB stars in 
  !these isochrones.  Also the minimum Teff for the HB
  IF (isoc_type.EQ.'bsti'.OR.isoc_type.EQ.'mist') THEN
     !MIST v2.5 isochrones include the white dwarf cooling sequence
     !(progenitor initial masses up to ~8 Msun) labelled as phase 6.
     !Those stars must not be counted as HB/AGB stars, otherwise they
     !dominate hb_wght0 (by ~150x at 10 Gyr) and the DRO3 blue HB weights
     !below are inflated accordingly. Only count phase 3-6 points whose
     !initial mass lies within dm_hb of the CHeB/AGB (phase 3-5) stars.
     !For the old (v1.2) MIST isochrones this reproduces the previous
     !hb_wght0 exactly.
     mhbmax = -1.0
     DO i=1,nm
        IF (tphase(i).GE.3.0.AND.tphase(i).LE.5.0) mhbmax = MAX(mhbmax,mini(t,i))
     ENDDO
     mhbmax = mhbmax + dm_hb
     tnhb = 0
     minteff=1E6
     DO i=1,nm
        IF (tphase(i).GE.3.0.AND.tphase(i).LE.6.0.AND.mini(t,i).LE.mhbmax) THEN
           tnhb=tnhb+1
           hb_wght0=hb_wght0+wght(i)
           !need this delta(mass) cut to remove the stars 
           !descending from the TRGB in the MIST models
           IF (logt(t,i).LT.minteff.AND.(mini(t,i+1)-mini(t,i)).GT.1E-6)  &
                minteff=logt(t,i)
        ENDIF
     ENDDO
     i=1
  ENDIF

  IF (isoc_type.EQ.'pdva') THEN

      DO j=2,nm

        IF (flip.NE.-1) THEN 
        
           tgrad = (logl(t,j)-logl(t,j-1)) / (mini(t,j)-mini(t,j-1))
           
           !if the lum jump is negative and large, we're on the HB
           IF (tgrad.LE.-5E2.AND.logl(t,j-1).GT.2.5) THEN
              flip = 1
              hblum = logl(t,j)
           ENDIF
        
           IF (flip.EQ.1) THEN

              !modify the HB
              !once lum increases by 0.1 dex we've left the HB
              IF (ABS(logl(t,j)-hblum).LT.0.1) THEN 

                 !keep track of total HB weight
                 hb_wght  = hb_wght+wght(j)
                 
                 !Blue HB stars have to be old
                 IF (f_bhb.GT.1E-3.AND.hbtime.GE.bhb_sbs_time) THEN

                    !add blue HB stars (their mass and Lbol remain the same)
                    mini(t,nmass(t)+1:nmass(t)+nhb)  = dumarr+mini(t,j)
                    mact(t,nmass(t)+1:nmass(t)+nhb)  = dumarr+mact(t,j)
                    logl(t,nmass(t)+1:nmass(t)+nhb)  = dumarr+logl(t,j)
                    phase(t,nmass(t)+1:nmass(t)+nhb) = dumarr+8.
                    DO i=1,nhb
                       !distribute Teff uniformly to high T
                       logt(t,nmass(t)+i) = logt(t,j)+(4.2-logt(t,j))*i/REAL(nhb)
                       !logt(t,nmass(t)+i) = 4.0+(4.3-4.0)*i/REAL(nhb)
                       !compute logg
                       logg(t,nmass(t)+i) = LOG10( gsig4pi*mact(t,nmass(t)+i)/&
                            10**logl(t,nmass(t)+i) ) + 4*logt(t,nmass(t)+i) 

                    ENDDO
                    wght(nmass(t)+1:nmass(t)+nhb)   = dumarr + &
                         f_bhb*wght(j)/nhb
                    !modify the weight of the existing HB stars
                    wght(j)   = wght(j) * (1-f_bhb)                 
                    !update number of stars in the isochrone
                    nmass(t) = nmass(t)+nhb
                 ENDIF

              ELSE 
                 flip = -1
              ENDIF
           
           ENDIF
        
        ENDIF
      
      ENDDO

   ELSE IF (isoc_type.EQ.'bsti'.OR.isoc_type.EQ.'mist') THEN

      !Blue HB stars have to be old (hbtime >= bhb_sbs_time);
      !if f_bhb<1E-4, then the default MIST HB is used
      do_mod = f_bhb.GT.1E-4.AND.hbtime.GE.bhb_sbs_time

      !the DRO3 blue HB needs a MIST HB population to replace
      do_mod = do_mod.AND.hb_wght0.GT.0.0.AND.npts_hb.GT.0.AND.mhbmax.GT.0.0

      IF (do_mod) THEN

         !Steady-state blue HB from the DRO3 tracks (Dorman, Rood & O'Connell 1993).
         !The tracks last ~0.1-0.25 Gyr from the ZAHB, much less than one isochrone
         !age bin, so the HB + post-HB population at any (old) isochrone age is in
         !steady state: by the fuel-consumption theorem the number of stars at each
         !point of a track is proportional to the time spent there. The point set
         !(every original DRO3 model of the blue tracks, weights whb = p(track)*dt,
         !summing to 1) is therefore the same at every age >= bhb_sbs_time, and no
         !absolute ages or initial masses are needed. f_bhb of the MIST HB/AGB/
         !post-AGB stars (weight hb_wght0) are replaced by this population with the
         !same number of stars.
         IF (nmass(t)+npts_hb.GT.nm) THEN
            WRITE(*,*) 'MOD_HB ERROR: number of mass points GT nm', nmass(t)+npts_hb, nm
            STOP
         ENDIF
         DO k=1,npts_hb
            nmass(t) = nmass(t)+1
            !the HB stars descend from stars with the current HB initial mass;
            !using it keeps MAXVAL(mini) and the masscut test unchanged
            mini(t,nmass(t))  = mhbmax - dm_hb
            mact(t,nmass(t))  = macthb(k)
            logl(t,nmass(t))  = loglhb(k)
            logt(t,nmass(t))  = logthb(k)
            logg(t,nmass(t))  = logghb(k)
            phase(t,nmass(t)) = 8.0
            wght(nmass(t))    = f_bhb*hb_wght0*whb(k)
         ENDDO

      ENDIF

      !reduce the original MIST HB/AGB/post-AGB stars by (1-f_bhb) and
      !count the total HB weight (original + blue HB)
      hb_wght_f0 = 0.
      hb_wght_f1 = 0.
      DO j=1,nmass(t)
         IF (phase(t,j).GE.3.0.AND.phase(t,j).LE.6.0.AND.mini(t,j).LE.mhbmax) THEN 
            IF (do_mod) wght(j) = (1-f_bhb)*wght(j)
            hb_wght_f0 = hb_wght_f0 + wght(j)
         ELSE IF (phase(t,j).EQ.8.0) THEN
            hb_wght_f1 = hb_wght_f1 + wght(j)
         ENDIF
      ENDDO

      hb_wght = hb_wght_f0 + hb_wght_f1

   ENDIF

  IF (nmass(t).GT.nm) THEN
     WRITE(*,*) 'MOD_HB ERROR: number of mass points GT nm', nmass(t), nm
     STOP
  ENDIF

  RETURN

END SUBROUTINE MOD_HB
