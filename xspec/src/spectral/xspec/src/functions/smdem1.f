
      SUBROUTINE smdem1(itype, ear, ne, abun, dens, z,
     &                  ninputt, inputt, dem, ifl, photar, status)

      INTEGER itype, ne, ninputt, ifl, status
      REAL ear(0:*), abun(*), inputt(*), dem(*), photar(*)
      REAL dens, z

c Subroutine to calculate the summed emission from plasma with a 
c DEM given by the input array. This routine handles the case of 
c the model being interpolated 
c Arguments : 
c       itype     I       i: type of plasma emission file 
c                                 2 = Mekal 
c                                 3 = Meka 
c       ear       R       i: model energy ranges 
c       ne        I       i: number of model energies 
c       abun      R       i: abundances 
c       dens      R       i: density (cm^-3) 
c       z         R       i: redshift 
c       ninputt   I       i: number of temperatures 
c       inputt    R       i: temperatures 
c       dem       R       i: emission measures for input temperatures 
c       ifl       I       i: dataset number (unused at present) 
c       photar    R       r: spectrum 
c       status    I       r: 0==OK


      INCLUDE '../../inc/xspec.inc'


      REAL wght(2), dpar, zf

      INTEGER i, j, k, l, nin, nmtval, nesave
      INTEGER ncomp, ioff, itsave, nrc(2)

      LOGICAL qinit

      CHARACTER*72 contxt
      CHARACTER*255 wrtstr

C Pointers to local arrays
C    itval        Tabulated temperatures
C    iefil        Tabulated energies
C    istart       Work array for inibin/erebin
C    iend         Work array for inibin/erebin
C    ifstart      Work array for inibin/erebin
C    ifend        Work array for inibin/erebin
C    itabs        Tabulated spectra
C    itssm        Interpolated and summed tabular spectrum
C    isum         Work array for total summed spectrum


      INTEGER itval, iefil, istart, iend, ifstart, ifend
      INTEGER itabs, itssm, isum

      SAVE qinit, itval, nmtval, nin, ncomp
      SAVE istart, iend, ifstart, ifend, iefil, nesave
      SAVE itabs, itssm, isum

      DATA istart, iend, ifstart, ifend/-1,-1,-1,-1/
      DATA itssm, isum/-1,-1/
      DATA qinit /.TRUE./
      DATA nesave, itsave /0,-1/

C Check whether we need to reinitialize. If so this is either the first
C time through or we have switched between plasma emission models.

      IF ( itype .NE. itsave ) THEN
         qinit = .TRUE.
         itsave = itype
      ENDIF

C If the first time through then load the model file. If this file has
C already been loaded then LDPFIL just returns the pointers to the 
C appropriate memory.

      IF ( qinit ) THEN

         CALL ldpfil(itype, itval, nmtval, iefil, nin, itabs,
     &               ncomp, status)
         IF ( status .NE. 0 ) RETURN

         IF ( itype .EQ. 1 .AND. ncomp .NE. 13 ) THEN
            CALL xwrite('R-S file read does not have 12 elements', 5)
            RETURN
         ENDIF
         IF ( itype .EQ. 2 .AND. ncomp .NE. 15 ) THEN
            CALL xwrite('Mekal file read does not have 14 elements', 5)
            RETURN
         ENDIF

C get the memory for the work array which accumulates the spectrum for a
C given temperature

         CALL udmget(nin, 6, itssm, status)
         contxt = 'Failed to get memory for summed model spectra'
         IF ( status .NE. 0 ) GOTO 999

C get the memory for the work array which accumulates the total spectrum

         CALL udmget(nin, 6, isum, status)
         contxt = 'Failed to get memory for total model spectrum'
         IF ( status .NE. 0 ) GOTO 999

      ENDIF

c allocate or reallocate memory for inibin/erebin work arrays

      IF ( qinit .OR. (ne .NE. nesave) ) THEN
         CALL udmget(ne, 6, istart, status)
         contxt = 'Failed to get memory for smdem1 work array'
         IF ( status .NE. 0 ) GOTO 999
         CALL udmget(ne, 6, iend, status)
         contxt = 'Failed to get memory for smdem1 work array'
         IF ( status .NE. 0 ) GOTO 999
         CALL udmget(ne, 6, ifstart, status)
         contxt = 'Failed to get memory for smdem1 work array'
         IF ( status .NE. 0 ) GOTO 999
         CALL udmget(ne, 6, ifend, status)
         contxt = 'Failed to get memory for smdem1 work array'
         IF ( status .NE. 0 ) GOTO 999
         nesave = ne
      ENDIF

c  initialize rebinning

      CALL inibin(nin, MEMR(iefil), ne, ear(0), MEMR(istart), 
     &            MEMR(iend), MEMR(ifstart), MEMR(ifend), z)

C  initialize the total spectrum

      DO l = 0, nin-1
         MEMR(isum+l) = 0.
      ENDDO

C  loop round temperatures

      DO i = 1, ninputt

         IF ( dem(i) .EQ. 0. ) GOTO 100

C  find which records need to be interpolated for this temperature

         IF ( inputt(i) .LT. MEMR(itval) ) THEN
            WRITE (wrtstr, '(a,g12.5)')
     &    ' Warning: temperature < minimum in model file: ', 
     &                               MEMR(itval)
            CALL xwrite(wrtstr, 10)
            nrc(1) = 1
            nrc(2) = 1
         ELSEIF ( inputt(i) .GT. MEMR(itval+nmtval-1) ) THEN
            WRITE (wrtstr, '(a,g12.5)')
     &    ' Warning: temperature > maximum in model file: ', 
     &                            MEMR(itval+nmtval-1)
            CALL xwrite(wrtstr, 10)
            nrc(1) = nmtval
            nrc(2) = nmtval
         ELSE
            nrc(2) = 1
            DO WHILE ( inputt(i) .GE. MEMR(itval+nrc(2)-1) )
               nrc(2) = nrc(2) + 1
            ENDDO
            nrc(1) = nrc(2) - 1
            IF ( inputt(i) .EQ. MEMR(itval+nrc(1)-1) ) nrc(2) = nrc(1)
         ENDIF

         WRITE(wrtstr, '(a, f6.2, a, f6.2, a, f6.2)' ) 
     &       'Interpolating between ', MEMR(itval+nrc(1)-1), 
     &       ' and ', MEMR(itval+nrc(2)-1), ' for ', inputt(i)
         CALL xwrite(wrtstr, 15)

c calculate the interpolated spectrum

         dpar = MEMR(itval+nrc(2)-1) 
     &        - MEMR(itval+nrc(1)-1)

         IF (dpar .GT. 0.) THEN
            wght(1)=(MEMR(itval+nrc(2)-1)-inputt(i))/dpar
            wght(2)=(inputt(i)-MEMR(itval+nrc(1)-1))/dpar
            DO l = 0, nin-1
               MEMR(itssm+l) = 0.
            ENDDO
            DO k = 1, 2
               ioff = itabs + nin*ncomp*(nrc(k)-1)
               DO l = 0, nin-1
                  MEMR(itssm+l) = MEMR(itssm+l) 
     &                                + wght(k)*MEMR(ioff+l)
               ENDDO
               DO j = 1, ncomp-1
                  ioff = ioff + nin
                  DO l = 0, nin-1
                     MEMR(itssm+l) = MEMR(itssm+l) 
     &                               + wght(k)*abun(j)*MEMR(ioff+l)
                  ENDDO
               ENDDO
            ENDDO
         ELSE
            ioff = itabs + nin*ncomp*(nrc(1)-1)
            DO l = 0, nin-1
               MEMR(itssm+l) = MEMR(ioff+l)
            ENDDO
            DO j = 1, ncomp-1
               ioff = ioff + nin
               DO l = 0, nin-1
                  MEMR(itssm+l) = MEMR(itssm+l) 
     &                               + abun(j)*MEMR(ioff+l)
               ENDDO
            ENDDO
         ENDIF

c  Now add this component into the total spectrum

         DO l = 0, nin-1
            MEMR(isum+l) = MEMR(isum+l) + dem(i) * MEMR(itssm+l)
         ENDDO

 100     CONTINUE

      ENDDO
         
c  Rebin the spectrum onto the output energies

      CALL erebin(nin, MEMR(isum), ne, MEMR(istart), MEMR(iend), 
     &            MEMR(ifstart), MEMR(ifend), photar)
      
c correct for time dilation

      IF (z .NE. 0) THEN
         zf = 1./(1.+z)
         DO i = 1, ne
            photar(i) = photar(i) * zf
         ENDDO
      ENDIF

      qinit = .FALSE.

 999  CONTINUE
      IF ( status .NE. 0 ) THEN
         WRITE(wrtstr,'(''Error '', i3, '' in SMDEM1'')') status
         CALL xwrite(wrtstr, 10)
         CALL xwrite(contxt, 10)
      ENDIF

      END
