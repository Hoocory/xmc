
      SUBROUTINE xsgaul(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(2), photar(ne), photer(ne)

C---
C XSPEC model subroutine
C Simple gaussian line profile
C---
C see ADDMOD for parameter descriptions
C number of model parameters:2
C       1       EL      line energy (in energy units, e.g. keV)
C       2       W	line width (sigma) (in energy units)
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
C 17 Dec 1983 - rashafer
C 1.1: An attempt to use simple linear interpolation for the
C      response to better handle very narrow lines.  This
C      is not strictly correct, and effectively the lines will have
C      widths of order of the ear spacing at that point.
C 4/19/98  kaa  Reverted to putting whole line in a single bin if the
C               width is small. This means for lines with width < ear
C               spacing the energy can only be determined to the ear
C               spacing. This change is necessary to determine line widths
C               correctly using high resolution spectroscopy.
C---

      REAL crtsig
      PARAMETER (crtsig=6.0)
      REAL el, w, emin, emax, winv, alow, erf, ahi
      REAL emidie, emidje, delta
      INTEGER ie, ielow, je

c Set the line energy, width and the energy range over which the
c line will be calculated (essentially +/- 6 sigma)

      el = param(1)
      w = max(0., param(2))
      emin = el - crtsig*w
      emax = el + crtsig*w

c Initialize the model array

      DO ie = 1, ne
         photar(ie) = 0.
      ENDDO

c If the line calculation energies lie outside the response energy range
c then give up

      IF ( (emax.LT.ear(0)) .OR. (emin.GE.ear(ne)) ) RETURN

c If there is part of the gaussian below the response energy range then
c store that in alow.

      ielow = 0
      IF (w.GT.0.) THEN
         winv = 1./w/sqrt(2.)
         IF (emin.LE.ear(0)) THEN
            alow = 0.5*erf(winv*(ear(0)-el))
            ielow = -1
            ie = 1
         ELSE
            alow = -0.5
         ENDIF
      ENDIF

c loop through energies till the start of the line is found

      IF (ielow.EQ.0) THEN
         ie = 1
         DO WHILE (ear(ie).LE.emin)
            ie = ie + 1
            IF (ie.GT.ne) RETURN
         ENDDO
         ielow = ie
      ENDIF

c integrate the gaussian for the energy ranges covering the line

      DO WHILE (ear(ie).LT.emax)
         ahi = 0.5*erf(winv*(ear(ie)-el))
         photar(ie) = ahi - alow
         alow = ahi
         ie = ie + 1
         IF (ie.GT.ne) RETURN
      ENDDO

c if all of the model was in a single bin

      IF (ie.EQ.ielow) THEN
         photar(ie) = 1.0
      ELSE
         photar(ie) = 0.5 - alow
      ENDIF

      RETURN
      END


