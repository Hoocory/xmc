
      SUBROUTINE xszgau(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(3), photar(ne), photer(ne)

C---
C XSPEC model subroutine
C Simple gaussian line profile
C---
C see ADDMOD for parameter descriptions
C number of model parameters:3
C       1       EL      line energy (in energy units, e.g. keV)
C       2       W	line wiflh (sigma) (in energy units)
C	3 	redshift
C intrinsic energy range: none
C       N.B. the line may have significant flux at unphysical (i.e. negative)
C            energies when EL<~W.
C algorithm:
C       n(E) = (1./(sqrt(2pi*W*W)) * exp(-0.5*((E-EL)/W)**2)) dE
C       N.B. the norm is equal to the total integrated number of counts in
C            the line.
C       If W is less than or equal to zero, the line is treated as a delta
C            function.
C       N.B. when the energy spacing is much greater than W and the stepsize
C            for EL then the partial derivative determinations can lead
C            to fit error conditions.  The solution is to increase the
C            stepsize for EL
C---
C Just calls gaussian line model with redshifted energies.

      INCLUDE '../../inc/xspec.inc'

      INTEGER iez

      REAL zfac

      INTEGER oldne, ierr, ie

      CHARACTER contxt*72

      SAVE iez, oldne

      DATA iez, oldne /-1,-1/

c fill energy array in source frame.

      IF ( Ne .NE. oldne ) THEN
         CALL udmget(Ne+1, 6, iez, ierr)
         contxt = 'Failed to get memory for ez'
         IF ( ierr .NE. 0 ) GOTO 999
         oldne = Ne
      ENDIF
      zfac = 1.0 + param(3)
      DO ie = 0, ne
         MEMR(iez+ie) = ear(ie) * zfac
      ENDDO

c Calculate gaussian

      CALL xsgaul(MEMR(iez), ne, param, ifl, photar)

c Include time dilation factor

      DO ie = 1, ne
         photar(ie) = photar(ie) / zfac
      ENDDO

 999  CONTINUE
      IF ( ierr .NE. 0 ) THEN
         CALL xwrite(contxt, 10)
      ENDIF

      RETURN
      END
