
      SUBROUTINE smdem0(itype, ear, ne, abun, dens, z,
     &                  ninputt, inputt, dem, ifl, photar, status)

      INTEGER itype, ne, ninputt, ifl, status
      REAL ear(0:*), abun(*), inputt(*), dem(*), photar(*)
      REAL dens, z

c  Subroutine to calculate the summed emission from plasma with a
c  DEM given by the input array. This routine handles the case of
c  the model being calculated
c  Arguments :
c       itype   I        i: type of plasma emission file
c                             2 = Mekal
c                             3 = Meka
c       ear     R        i: model energy ranges
c       ne      I        i: number of model energies
c       abun    R        i: abundances
c       dens    R        i: density (cm^-3)
c       z       R        i: redshift
c       ninputt I        i: number of temperatures
c       inputt  R        i: temperatures
c       dem     R        i: emission measures for input temperatures
c       ifl     I        i: dataset number (unused at present)
c       photar  R        r: spectrum
c       status  I        r: 0==OK

      INCLUDE '../../inc/xspec.inc'

      INTEGER iphotmp

      REAL tparam(17)

      INTEGER i, j, oldne

      CHARACTER contxt*127

      SAVE iphotmp, oldne

      DATA iphotmp, oldne/2*0/

C Get the memory for the temporary array

      IF ( iphotmp .EQ. 0 .OR. Ne. NE. oldne ) THEN
         CALL udmget(Ne, 6, iphotmp, status)
         contxt = 'Failed to get memory for photmp'
         IF ( status .NE. 0 ) GOTO 999
         oldne = Ne
      ENDIF
         
C Set the parameters for the calculation

      tparam(2) = dens
      DO i = 3, 16
         tparam(i) = abun(i-2)
      ENDDO
      tparam(17) = z

C Initialize the output array

      DO i = 1, ne
         photar(i) = 0.
      ENDDO

C Loop over temperatures

      DO i = 1, ninputt

         IF ( dem(i) .NE. 0. ) THEN

            tparam(1) = inputt(i)
 
            CALL clcmek(itype, ear, ne, tparam, ifl, MEMR(iphotmp))

C Add the current contribution into the total model

            DO j = 1, ne
               photar(j) = photar(j) + dem(i) * MEMR(iphotmp+j-1)
            ENDDO

         ENDIF

      ENDDO

 999  CONTINUE
      IF ( status .NE. 0 ) CALL xwrite(contxt, 10)

      RETURN
      END


