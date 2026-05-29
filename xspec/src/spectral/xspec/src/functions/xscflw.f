
      SUBROUTINE XSCFLW(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(5), photar(ne), photer(ne)

c  XSPEC model subroutine to calculate cooling flow spectrum
c  Parameters :
c        1..................emission measure distribution
c        2..................low temperature
c        3..................high temperature
c        4..................abundance
c        5..................redshift

c  Norm is mass accretion rate in units of Msun/yr

c  kaa  3/24/88
c  kaa 12/21/92    attempt to speed up and fix intermittent errors.
c                  NB the workphot array is used to store the R-S data
c                  as read in and not after rebinning to the ear array
c                  as in other routines.
c                  Following a couple of bug fixes from daw this now gives
c                  results for slope=0 consistent with rmj's model.
c  kaa   9/3/94    modified for FITS format files
C  kaa   9/6/96    use of dynamic memory - shares loadrs routine with R-S model
C  kaa  10/3/96    replaced loadrs by more general ldpfil call
C  kaa  10/4/96    now just does a call to XSVCFL

      REAL abun(12)

      INTEGER i

C Set abundances - assume He to be Solar

      abun(1) = 1.
      DO i = 2, 12
         abun(i) = param(4)
      ENDDO

C Call the routine to calculate the CF

      CALL xsvcfl(ear, ne, param(2), param(3), param(1), abun, 1.,
     &            param(5), 1, 1, ifl, photar)

      RETURN
      END


