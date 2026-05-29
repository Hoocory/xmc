
      SUBROUTINE pfltmp(itype, itval, nmtval, status)

      INTEGER itype, itval, nmtval, status

C Subroutine to return the tabulated temperatures from one of the
C plasma emission table files.

C Arguments :
C    itype       I        i: type of plasma emission file
C                               1 = R-S
C                               2 = Mekal
C    itval       I        r: pointer to the array of temperatures
C    nmtval      I        r: number of temperatures
C    status      I        r: 0==OK

      INTEGER iefil, nin, itabs, ncomp

C Call ldpfil to either set up the table arrays or just get the pointers
C if they are already set up.

      CALL ldpfil(itype, itval, nmtval, iefil, nin, itabs, 
     &            ncomp, status)

      RETURN
      END




