      SUBROUTINE XSVMCF(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(18), photar(ne), photer(ne)

c  XSPEC model subroutine to calculate cooling flow spectrum
c  from sum of MEKAL spectra. Variable abundances.
c  Parameters :
c        1..................low temperature
c        2..................high temperature
c        3..................He abundance
c        4..................C     "
c        5..................N     "
c        6..................O     "
c        7..................Ne    "
c        8..................Na    "
c        9..................Mg    "
c       10..................Al    "
c       11..................Si    "
c       12..................S     "
c       13..................Ar    "
c       14..................Ca    "
c       15..................Fe    "
c       16..................Ni    "
c       17..................redshift
c       18..................switch(0=calculate MEKAL model, 
c                                  1=interpolate MEKAL model)

c  Norm is mass accretion rate in units of Msun/yr

c  kaa 8/3/93      based on XSCFLW.
c      10/4/96     added in slow and fast options
      
      INTEGER switch

      switch = NINT(param(18))

      CALL xsvcfl(ear, ne, param(1), param(2), 0., param(3), 1.,
     &            param(17), 2, switch, ifl, photar)

      RETURN
      END






