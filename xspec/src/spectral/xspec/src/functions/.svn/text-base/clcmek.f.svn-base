
      SUBROUTINE clcmek(itype, ear, ne, param, ifl, photar)

      INTEGER ne, ifl, itype
      REAL ear(0:ne), param(17), photar(ne)

c XSPEC subroutine to calculate the Mewe plasma emission spectrum.
c Arguments
c    itype  I        i: Type - 2 = Mewe-Kaastra-Liedahl
c                              3 = Mewe-Kaastra
c    ear    R        i: energy ranges
c    ne     I        i: number of energy ranges
c    param  R        i: model parameters
c    ifl    I        i: dataset number
c    photar R        r: model spectrum

c parameters :
c       1.........kT (keV)
c	2.........nH (cm^-3)           fixed at 1 for most applications
c       3.........He abundance
c       4.........C     "
c       5.........N     "
c       6.........O     "
c       7.........Ne    "
c       8.........Na    "
c       9.........Mg    "
c      10.........Al    "
c      11.........Si    "
c      12.........S     "
c      13.........Ar    "
c      14.........Ca    "
c      15.........Fe    "
c      16.........Ni    "
c      17.........Redshift

      INCLUDE '../../inc/xspec.inc'

      INTEGER NOEL, NUMION
      PARAMETER (NOEL=15, NUMION=207)

      INTEGER iez

      REAL abun(NOEL)
      REAL xz(NUMION), sion(NUMION), alfa(NUMION)

      REAL t, h, ed, zfac, dfact
      INTEGER i, ie, ierr, oldne

      CHARACTER contxt*127

      SAVE iez, oldne

      DATA iez, oldne /-1,-1/

      ierr = 0

c fill energy array in source frame.

      IF ( Ne .NE. oldne ) THEN
         CALL udmget(Ne+1, 6, iez, ierr)
         contxt = 'Failed to get memory for ez'
         IF ( ierr .NE. 0 ) GOTO 999
         oldne = Ne
      ENDIF
      zfac = 1.0 + param(17)
      DO ie = 0, ne
         MEMR(iez+ie) = ear(ie) * zfac
      ENDDO

c reset flux

      DO ie = 1, ne
         photar(ie) = 0.
      ENDDO
      t = param(1)
      h = param(2)
      abun(1) = 1.
      DO i = 2, NOEL
         abun(i) = param(i+1)
      ENDDO

c calculate the output emissivity

      IF ( itype .EQ. 2 ) THEN

         CALL fmekal(MEMR(iez), MEMR(iez+1), photar, ne, 1., h, t, 
     &               abun, ed)

      ELSEIF ( itype .EQ. 3 ) THEN

         CALL fline(MEMR(iez), MEMR(iez+1), photar, ne, 1, 1, 1, 
     &              1, 1., h, t, abun, 0., 0., xz, sion, alfa, ed)

      ENDIF

c convert 1e-4 ph/m**2/s/keV to ph/cm**2/s/bin for XSPEC
c also correct for the effect that input normalisation is n_en_H V / d**2
c (output of fline is ~ n_H n_H V / d**2)
c 119.64 factor is to give meka model is the same normalisation as
c the R-S model (factor = 4 * pi * (3.096)**2)
c 1/zfac is time dilation.

      dfact = 119.64 / h / h / ed / zfac
      DO ie = 1,ne
         photar(ie) = dfact * photar(ie) 
     &                 * (MEMR(iez+ie) - MEMR(iez+ie-1)) 
      ENDDO

 999  CONTINUE
      IF ( ierr .NE. 0 ) THEN
         CALL xwrite(contxt, 10)
      ENDIF

      RETURN
      END

