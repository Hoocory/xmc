
      SUBROUTINE fninit()

c Subroutine to initialize the FUNCTION object.

      INTEGER lfil, ierr

      CHARACTER contxt*72, filenm*255

      CHARACTER trfnam*128
      EXTERNAL  trfnam

      ierr = 0

c Initialize the directory for the data files. Use the XSPEC_MDATA_DIR
c environmental variable if it is set otherwise look in the manager
c directory.

      CALL trlog('XSPEC_MDATA_DIR', 15, filenm, lfil)
      IF ( lfil .EQ. 0 ) THEN
         filenm = trfnam('$XANADU,spectral/xspec/manager,')
      ENDIF
      CALL fpdatd(filenm)

c  initialize the Solar abundance table in use

      CALL fpsolr('angr', ierr)
      contxt = 'Failed to set Solar abundance table'
      IF ( ierr .NE. 0 ) GOTO 99999

c  initialize the photoelectric cross-sections in use

      CALL fpxsct('bcmc', ierr)
      contxt = 'Failed to set photoelectric cross-section'
      IF ( ierr .NE. 0 ) GOTO 99999

99999 CONTINUE
      IF ( ierr .NE. 0 ) THEN
         CALL xwrite(contxt)
         WRITE(contxt,'(a,i4)') ' Error = ', ierr
         CALL xwrite(contxt)
      ENDIF

      RETURN
      END
