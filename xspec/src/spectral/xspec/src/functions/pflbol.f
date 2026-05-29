
      SUBROUTINE pflbol(itype, abun, bolo, status)

      INTEGER itype, status
      REAL abun(*), bolo(*)

C Subroutine to return the bolometric luminosities for the tabulated 
C temperatures from one of the plasma emission table files.

C Arguments :
C    itype       I        i: type of plasma emission file
C                               1 = R-S
C                               2 = Mekal
C    abun        R        i: elemental abundances
C    bolo        R        r: bolometric luminosities
C    status      I        r: 0==OK

      INCLUDE '../../inc/xspec.inc'

      INTEGER iefil, itabs, itval

      INTEGER MKEL, RSEL
      PARAMETER (MKEL=14, RSEL=12)

      REAL andgrv(MKEL), nabun(MKEL)

      INTEGER rselt(RSEL)
      INTEGER nin, ncomp, nmtval
      INTEGER i, j, k, ioff

      CHARACTER*2 celt(MKEL)

      REAL fgabnd
      EXTERNAL fgabnd

      DATA andgrv /9.77e-2, 3.63e-4, 1.12e-4, 8.51e-4, 1.23e-4,
     &             2.14e-6, 3.80e-5, 2.95e-6, 3.55e-5, 1.62e-5, 
     &             3.63e-6, 2.29e-6, 4.68e-5, 1.78e-6/
      DATA celt   /'He',    'C ',    'N ',    'O ',    'Ne',
     &             'Na',    'Mg',    'Al',    'Si',    'S ',
     &             'Ar',    'Ca',    'Fe',    'Ni'/
      DATA rselt /1, 2, 3, 4, 5, 7, 9, 10, 11, 12, 13, 14/

c set abundances - the we use the Anders & Grevesse abundance
c scale internally so shift from the Solar abundance table in use.

      IF ( itype .EQ. 1 ) THEN
         DO i = 1, RSEL
            nabun(i) = abun(i) * fgabnd(celt(rselt(i))) 
     &                         / andgrv(rselt(i))
         ENDDO
      ELSE
         DO i = 1, MKEL
            nabun(i) = abun(i) * fgabnd(celt(i)) / andgrv(i)
         ENDDO
      ENDIF

C Call ldpfil to either set up the table arrays or just get the pointers
C if they are already set up.

      CALL ldpfil(itype, itval, nmtval, iefil, nin, itabs, 
     &            ncomp, status)
      IF ( status .NE. 0 ) RETURN

      DO j = 1, nmtval

         bolo(j) = 0.

C Sum over the H contribution

         ioff = itabs + nin*ncomp*(j-1)
         DO i = 0, nin-1
            bolo(j) = bolo(j) + MEMR(ioff+i)
     &                     *0.5*(MEMR(iefil+i)+MEMR(iefil+i+1))
         ENDDO

C Sum over the other elements

         DO k = 1, ncomp-1
            ioff = ioff + nin
            DO i = 0, nin-1
               bolo(j) = bolo(j) + nabun(k)*MEMR(ioff+i)
     &                     *0.5*(MEMR(iefil+i)+MEMR(iefil+i+1))
            ENDDO
         ENDDO

      ENDDO


      RETURN
      END
