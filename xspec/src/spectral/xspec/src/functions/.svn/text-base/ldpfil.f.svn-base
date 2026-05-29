
      SUBROUTINE ldpfil(itype, itval, nmtval, iefil, nin, itabs, 
     &                  ncomp, status)

      INTEGER itype, itval, nmtval, iefil, nin, itabs, ncomp, status

C Subroutine to read the R-S or Mekal tables into memory. Returns the pointers
C to the arrays and sizes of arrays

C Parameters :
C     itype      I         i: type of plasma emission file
c                            1 = R-S
c                            2 = Mekal
C     itval      I         r: Pointer to array of tabulated temperatures
C     nmtval     I         r: Number of temperatures
C     iefil      I         r: Pointer to array of tabulated energies
C     nin        I         r: Number of energy ranges
C     itabs      I         r: Pointer to array of model spectra
C     ncomp      I         r: Number of spectra for each temperature

      INCLUDE '../../inc/xspec.inc'

      INTEGER iunit, index, ioff, icol, i, j, lenn
      INTEGER sitval(2), snmtval(2), siefil(2), snin(2)
      INTEGER sitabs(2), sncomp(2)

      CHARACTER contxt*255, comment*72, wrtstr*255, filenm*255

      LOGICAL qfirst(2), qanyf

      SAVE    sitval, snmtval, siefil, snin, sitabs, sncomp
      SAVE    qfirst

      INTEGER lenact
      CHARACTER fgdatd*128
      EXTERNAL fgdatd, lenact

      DATA qfirst /.true.,.true./

      status = 0

C if this the first time through then read in the data

      IF ( qfirst(itype) ) THEN

         filenm = fgdatd()
         lenn = lenact(filenm)
         IF ( itype .EQ. 1 ) THEN
            filenm = filenm(1:lenn)//'raysmith.mod'
         ELSEIF ( itype .EQ. 2 ) THEN
            filenm = filenm(1:lenn)//'mekal.mod'
         ENDIF

c open input FITS file

         CALL getlun(iunit)
         CALL xsftop(iunit, filenm, 0, index, status)
         contxt = 'Failed to open '//filenm(:lenact(filenm))
         IF ( status .NE. 0 ) GOTO 100

c go to the second extension to get the number of additional parameters
C and the tabulated temperatures

         CALL ftmahd(iunit, 2, index, status)
         contxt = 'Failed to go to second extension'
         IF ( status .NE. 0 ) GOTO 100

c Get the number of additional parameters - ncomp is set to this + 1

         CALL ftgkyj(iunit, 'NADDPARM', ncomp, comment, status)
         contxt = 
     &     'Failed to read NADDPARM keyword in plasma emission file'
         IF ( status .NE. 0 ) GOTO 100

         ncomp = ncomp + 1

c get the number of tabulated temperatures

         CALL ftgcno(iunit, .true., 'NUMBVALS', icol, status)
         contxt = 'Failed to find NUMBVALS column'
         IF ( status .NE. 0 ) GOTO 100
         CALL ftgcvj(iunit, icol, 1, 1, 1, 0, nmtval, qanyf, status)
         contxt = 'Failed to read the NUMBVALS column'
         IF ( status .NE. 0 ) GOTO 100

         WRITE(wrtstr, '(i4,a)') nmtval, ' tabulated temperatures'
         CALL xwrite(wrtstr, 15)

c get the memory for the tabulated temperatures

         itval = -1
         CALL udmget(nmtval, 6, itval, status)
         contxt = 
     &     'Failed to get memory for array of plasma temperatures'
         IF ( status .NE. 0 ) GOTO 100

c get the tabulated temperatures

         CALL ftgcno(iunit, .true., 'VALUE', icol, status)
         contxt = 'Failed to find VALUE column'
         IF ( status .NE. 0 ) GOTO 100
         CALL ftgcve(iunit, icol, 1, 1, nmtval, 0., MEMR(itval), qanyf, 
     &               status)
         contxt = 'Failed to read the VALUE column'
         IF ( status .NE. 0 ) GOTO 100
         
c go to the energies (third) extension

         CALL ftmahd(iunit, 3, index, status)
         contxt = 'Failed to go to third extension'
         IF ( status .NE. 0 ) GOTO 100

c get the number of energies, note that nin is set to be the number of
c bins so we end up with nin+1 energies.

         CALL ftgkyj(iunit, 'NAXIS2', nin, comment, status)
         contxt = 'Failed to read NAXIS2 keyword'
         IF ( status .NE. 0 ) GOTO 100

c get the memory for the tabulated energies

         iefil = -1
         CALL udmget((nin+1), 6, iefil, status)
         contxt = 'Failed to get memory for array of plasma energies'
         IF ( status .NE. 0 ) GOTO 100

c load the energies

         CALL ftgcve(iunit, 1, 1, 1, nin, 0., MEMR(iefil), qanyf, 
     &               status) 
         contxt = 'Failed to read ENERG_LO column'
         IF ( status .NE. 0 ) GOTO 100

         CALL ftgcve(iunit, 2, nin, 1, 1, 0., MEMR(iefil+nin), qanyf, 
     &               status) 
         contxt = 'Failed to read ENERG_HI column'
         IF ( status .NE. 0 ) GOTO 100

c move to the fourth extension to read the model spectra

         CALL ftmahd(iunit, 4, index, status)
         contxt = 'Failed to go to fourth extension'
         IF ( status .NE. 0 ) GOTO 100

c get the memory for the model spectra

         itabs = -1
         CALL udmget((nin*NCOMP*nmtval), 6, itabs, status)
         contxt = 
     &     'Failed to get memory for array of plasma model spectra'
         IF ( status .NE. 0 ) GOTO 100

C read in the model spectra

         ioff = 0
         DO j = 1, nmtval

            CALL ftgcve(iunit, 2, j, 1, nin, 0., MEMR(itabs+ioff), 
     &                  qanyf, status)
            contxt = 'Failed to read second column in model spectra'
            IF ( status .NE. 0 ) GOTO 100
            ioff = ioff + nin

            DO i = 1, NCOMP-1

               CALL ftgcve(iunit, i+2, j, 1, nin, 0., 
     &                     MEMR(itabs+ioff), qanyf, status)
               WRITE(contxt,'(a,i3,a)') 'Failed to read column ', i+2, 
     &                                  ' in model spectra'
               IF ( status .NE. 0 ) GOTO 100
               ioff = ioff + nin

            ENDDO

         ENDDO

         CALL ftclos(iunit, status)
         contxt = 'Failed to close FITS file'
         IF ( status .NE. 0 ) GOTO 100
         CALL frelun(iunit)

C save the pointers and sizes

         sitval(itype) = itval
         snmtval(itype) = nmtval
         siefil(itype) = iefil
         snin(itype) = nin
         sitabs(itype) = itabs
         sncomp(itype) = ncomp

         qfirst(itype) = .FALSE.

      ELSE

C If not the first time into this routine then just return the pointers
C and sizes that have been SAVEd

         itval = sitval(itype)
         nmtval = snmtval(itype)
         iefil = siefil(itype)
         nin = snin(itype)
         itabs = sitabs(itype)
         ncomp = sncomp(itype)
         status = 0

      ENDIF

 100  CONTINUE
      IF ( status .NE. 0 ) THEN
         WRITE(wrtstr,'(''FITSIO error '', i3, '' in LDPFIL'')') status 
         CALL xwrite(wrtstr, 10)
         CALL xwrite(contxt, 10)
      ENDIF

      RETURN
      END
