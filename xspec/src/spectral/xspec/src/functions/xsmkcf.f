      SUBROUTINE XSMKCF(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(5), photar(ne), photer(ne)

c  XSPEC model subroutine to calculate cooling flow spectrum
c  from sum of MEKAL spectra.
c  Parameters :
c        1..................low temperature
c        2..................high temperature
c        3..................abundance
c        4..................redshift
c        5..................switch(0=calculate MEKAL model, 
c                                  1=interpolate MEKAL model)

c  Norm is mass accretion rate in units of Msun/yr

c  kaa 8/3/93      based on XSCFLW.

      REAL vparam(18)
      INTEGER i

c Set the parameters for the call to the subroutine with variable
c abundances

      vparam(1) = param(1)
      vparam(2) = param(2)
      DO i = 3, 16
         vparam(i) = param(3)
      ENDDO
      vparam(17) = param(4)
      vparam(18) = param(5)

c Call the MEKA cooling flow routine with variable abundances

      CALL xsvmcf(ear, ne, vparam, ifl, photar)

      RETURN
      END
