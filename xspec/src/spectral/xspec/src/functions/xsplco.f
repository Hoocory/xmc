      SUBROUTINE xsplco(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(2), photar(ne), photer(ne)

C---
C XSPEC model subroutine
C power law with high energy exponential cutoff, uses simple
C 2 point approximation to the integral
C---
C see ADDMOD for parameter descriptions
C number of model parameters: 2
C	1	photin	powerlaw photon index
C	2	cutoff	energy of exponential cutoff (in energy
C		units, e.g. keV).
C intrinsic energy range:
C	Emin=epsilon(>0),Emax=infinity
C algorithm:
C	n(E)= E**(-photin) * exp(-E/cutoff) dE
C---
C 17 Dec 1983 - rashafer
C---
      REAL*4 phoinn, cutinv, elow, alow, ehi, ahi
      INTEGER*4 ie
C---
      phoinn = -param(1)
      cutinv = 1./param(2)
      elow = ear(0)
      alow = exp(phoinn*log(elow)-elow*cutinv)
      DO ie = 1, ne
         ehi = ear(ie)
         ahi = exp(phoinn*log(ehi)-ehi*cutinv)
         photar(ie) = 0.5*(alow+ahi)*(ehi-elow)
         elow = ehi
         alow = ahi
      ENDDO
      RETURN
      END
