c Input routines for the FUNCTION object.

c Data types
c  CHARACTER*4        solar       The Solar abundance table in use.
c  CHARACTER*4        xsect       The photoelectric cross-sections in use.
c  CHARACTER*128      datdir      Directory for data files used.
c  REAL               solfil      Solar abundance table read in from a file

c Input routines
c       fpsolr          load the Solar abundance table in use.
c       fpxsct          load the cross-sections in use.
c       fpslfl          load the values of the 'file' Solar abundance table.
c       fpdatd          load the data file directory.

c *****************************************************************************
      SUBROUTINE fpsolr(cvalue, ierr)

      INCLUDE 'func.inc'

      CHARACTER cvalue*4
      INTEGER ierr

c Load the Solar abundance table in use
c Arguments :
c      cvalue   C*4    r: The Solar abundance table
c      ierr     I      r: !=0 => invalid input

      IF ( cvalue .NE. 'angr' .AND. 
     &     cvalue .NE. 'feld' .AND.
     &     cvalue .NE. 'aneb' .AND.
     &     cvalue .NE. 'file' )  THEN
         ierr = 1
      ELSE
         solar = cvalue
         ierr = 0
      ENDIF
      RETURN
      END

c *****************************************************************************
      SUBROUTINE fpxsct(cvalue, ierr)

      INCLUDE 'func.inc'

      CHARACTER cvalue*4
      INTEGER ierr

c Load the photoelectric cross-sections in use.
c Arguments :
c      cvalue   C*4    r: The cross-sections used.
c      ierr     I      r: !=0 => invalid input

      IF ( cvalue .NE. 'bcmc' .AND. 
     &     cvalue .NE. 'vern' .AND.
     &     cvalue .NE. 'obcm' )  THEN
         ierr = 1
      ELSE
         xsect = cvalue
         ierr = 0
      ENDIF


      RETURN
      END

c *****************************************************************************
      SUBROUTINE fpslfl(rvalue, nvalue, ierr)

      INCLUDE 'func.inc'

      REAL rvalue(18)
      INTEGER nvalue, ierr

c Load the values of the file Solar abundance table
c Arguments :
c     rvalue     R       i: The values to be loaded
c     nvalue     I       i: Number of values being passed
c     ierr       I       o: 0 = OK
c                           1 = incompatible number of values

      INTEGER i

      ierr = 0
      IF ( nvalue .NE. 18 ) THEN
         ierr = 1
         RETURN
      ENDIF

      DO i = 1, 18
         solfil(i) = rvalue(i)
      ENDDO

      RETURN
      END

c *****************************************************************************
      SUBROUTINE fpdatd(cvalue)

      INCLUDE 'func.inc'

      CHARACTER cvalue*(*)

c Load the data file directory in use
c Arguments :
c      cvalue   C*(*)    i: The data file directory

      datdir = cvalue(1:MIN(len(cvalue),len(datdir)))
      RETURN
      END


