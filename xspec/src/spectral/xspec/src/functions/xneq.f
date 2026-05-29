      subroutine xneq(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c     Jan 97    Nonequlibrium ionization models with constant electron
c               temperature
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    temperature t(keV)
c		(2):    heavy metal abundance (with respect to solar)
c               (3):    ionization parameter (cm^-3 s^-1)
c		(4):	redshift z
c
c
      real vparam(15)
      integer i
      vparam(1) = param(1)
      vparam(2) = 1.0
      vparam(3) = 1.0
      DO i = 4, 13
         vparam(i) = param(2)
      ENDDO
      vparam(14) = param(3)
      vparam(15) = param(4)

c Call the xsneq subroutine for variable abundances.

      call xsneq(ear, ne, vparam, ifl, photar)
      return
      end




