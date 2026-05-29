
      SUBROUTINE XSVCFL(ear, ne, tlow, thigh, slope, abun, dens, z, 
     &                  itype, switch, ifl, photar)

      INTEGER ne, ifl, itype, switch
      REAL ear(0:ne), abun(*), photar(ne)
      REAL tlow, thigh, slope, dens, z

c  XSPEC model subroutine to calculate cooling flow spectrum
c  Arguments :
c       ear    R        i: model energy ranges
c       ne     I        i: number of model energies
c       tlow   R        i: low end of temperature range
c       thigh  R        i: high end of temperature range
c       slope  R        i: slope of emission measure distribution
c       abun   R        i: abundances
c       dens   R        i: density (cm^-3)
c       z      R        i: redshift
c       itype  I        i: type of plasma emission file
c                            1 = R-S
c                            2 = Mekal
c                            3 = Meka
c       switch I        i: 0==calculate, 1==interpolate
c       ifl    I        i: dataset number (unused at present)
c       photar R        r: spectrum

c  Norm is mass accretion rate in units of Msun/yr

c  kaa  3/24/88
c  kaa 12/21/92    attempt to speed up and fix intermittent errors.
c                  NB the workphot array is used to store the R-S data
c                  as read in and not after rebinning to the ear array
c                  as in other routines.
c                  Following a couple of bug fixes from daw this now gives
c                  results for slope=0 consistent with rmj's model.
c  kaa   9/3/94    modified for FITS format files
C  kaa   9/6/96    use of dynamic memory - shares loadrs routine with R-S model
C  kaa  10/3/96    replaced loadrs by more general ldpfil call
C  kaa  10/4/96    generalized to handle both R-S and Mekal based CF models
C                  - assumes that we are not going to be running both at the
C                    same time.
C  kaa  10/11/96   uses SUMDEM routine to do actual summation and rebinning
C                  now does calculate option as well but calculation is done
C                  on temperatures in tabulated grid and bolometric luminosity
C                  is calculated using tabulated data

      INCLUDE '../../inc/xspec.inc'


      REAL norm, tstep, factor, tmin, tmax, altlow, althigh
      REAL deltat, tbot

      INTEGER i, status, nmtval, itmin, itmax, itsave

      LOGICAL qinit

      CHARACTER*72 contxt
      CHARACTER*255 wrtstr

C Pointers to local arrays
C    itval        Tabulated temperatures
C    ibolo        Bolometric luminosity for each temperature
C    idem         Emission measure for each temperature

      INTEGER itval, ibolo, idem

      SAVE qinit, itval, nmtval, ibolo, idem, itsave

      DATA qinit /.TRUE./
      DATA itsave /-1/


      IF ( z .LE. 0. ) THEN
         CALL xwrite('z must be non-zero for cooling flow models', 10)
         RETURN
      ENDIF

      IF ( switch .EQ. 1 .AND. itype .EQ. 3 ) THEN
         CALL xwrite('XSVCFL: This error should not occur', 2)
         RETURN
      ENDIF

C Check whether we need to reinitialize. If so this is either the first
C time through or we have switched between plasma emission models.

      IF ( itype .NE. itsave ) THEN
         qinit = .TRUE.
         itsave = itype
      ENDIF

C On initialization find the tabulated temperatures and calculate the
C bolometric luminosities for each temperature.

      IF ( qinit ) THEN

         CALL pfltmp(itype, itval, nmtval, status)
         IF ( status .NE. 0 ) RETURN

C Get the memory for the bolometric luminosities and emission measures

         CALL udmget(nmtval, 6, ibolo, status)
         contxt = 'Failed to get memory for bolometric luminosities'
         IF ( status .NE. 0 ) GOTO 100

         CALL udmget(nmtval, 6, idem, status)
         contxt = 'Failed to get memory for DEMs'
         IF ( status .NE. 0 ) GOTO 100

      ENDIF

C Calculate the bolometric luminosities

      CALL pflbol(itype, abun, MEMR(ibolo), status)
      IF ( status .NE. 0 ) RETURN

C  Now calculate the DEMs. For efficiency we perform the
c  function evaluations at tabulated temperatures. The integral
c  is an extended trapezium rule over the tabulated temperatures
c  within the range then simple trapezium rules to handle the bits
c  left over at the end. The integration is performed in log T space.

c  Find the index for the tabulated temperatures immediately above the 
c  minimum and below the maximum. tmin and tmax are the log T corresponding
c  to these. tbot is the log of the lowest tabulated T.

c  NB this assumes that the temperatures are logarithmically evenly 
C  distributed

      altlow = log(tlow)
      althigh = log(thigh)
      deltat = (log(MEMR(itval+nmtval-1))-log(MEMR(itval)))/(nmtval-1)
      tbot = log(MEMR(itval))
      itmin = (altlow-tbot)/deltat + 2
      itmax = (althigh-tbot)/deltat + 1
      tmin = tbot + deltat*(itmin-1)
      tmax = tbot + deltat*(itmax-1)

c  Fix up the norm. z factors are the luminosity distance.

      norm = 3.16e-15 / (z*(1+z/2.))**2

c  norm is C/4piD^2 in Mushotzky & Szymkowiak - uses :
c	L = (5/2) (Mdot/mu/m(H)) k dT
c  and :
c   3.16e-15 = (5/2) (1.989e33/3.15e7) (1/0.6) (1/1.66e-24)
c              (1/4pi) (6000 3.09e24)^-2 (1.38e-16/1.60e-9)
c  
c  The z -> Mpc conversion assumes H0=50, z0=0.

      DO i = 1, nmtval
         MEMR(idem+i-1) = 0.
      ENDDO

c  Now loop over the tabulated temperatures required for the
c  function evaluation.

      DO i = (itmin-1), (itmax+1)

c  Calculate the weighting factor in the integral (this is
c  a bit messy !).

         factor = deltat
         IF (i .EQ. itmin-1) THEN
            factor = factor*(1.+(tmin-altlow)/deltat)/2
         ELSEIF (i .EQ. itmin) THEN
            factor = factor*(1.+(altlow-tmin+deltat)/deltat)/2
         ELSEIF (i .EQ. itmax) THEN
            factor = factor*(1.+(tmax+deltat-althigh)/deltat)/2
         ELSEIF (i .EQ. itmax+1) THEN
            factor = factor*(1.+(althigh-tmax)/deltat)/2
         ENDIF

c  calculate the emission-weighting for this temperature. This
c  includes the division by the bolometric emissivity and an
c  extra factor of T since we are integrating in log space.

         tstep = 1.16e7*MEMR(itval+i-1)
         MEMR(idem+i-1) = (tstep/1.e7)**slope * tstep * factor
     &                      * norm / MEMR(ibolo+i-1)

      ENDDO

C  Now call the routine that does the actual calculation of the
C  spectrum

      CALL sumdem(itype, switch, ear, ne, abun, dens, z, nmtval, 
     &            MEMR(itval), MEMR(idem), ifl, photar, status)
      IF ( status .NE. 0 ) GOTO 100

      qinit = .FALSE.

 100  CONTINUE
      IF ( status .NE. 0 ) THEN
         WRITE(wrtstr,'(''Error '', i3, '' in XSVCFL'')') status
         CALL xwrite(wrtstr, 10)
         CALL xwrite(contxt, 10)
      ENDIF

      END
