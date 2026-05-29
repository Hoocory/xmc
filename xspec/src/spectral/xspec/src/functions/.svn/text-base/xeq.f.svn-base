      subroutine xeq(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c     March 95  Equlibrium ionization models 
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    temperature t(keV)
c		(2):    heavy metal abundance
c		(3):	redshift z
c
c
      real vparam(13)
      integer i
      vparam(1) = param(1)
      vparam(2) = 1.0
      DO i = 3, 12
         vparam(i) = param(2)
      ENDDO
      vparam(13) = param(3)

c Call the xseq subroutine for variable abundances.

      call xseq(ear, ne, vparam, ifl, photar)
      return
      end




