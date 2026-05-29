      subroutine tbgrain(ear, ne, par, ifl, photar, photer)
      implicit none
      INTEGER ne, ifl
      REAL ear(0:ne), par(6), photar(ne), photer(ne)
c
c     Compute X-ray absorptivity of cold gas using the formalism given
c     by Wilms, Allen, and McCray, ApJ, 2000, in press
c
c     This version allows to vary the grain and h2 parameters
c
c     The parameters are
c
c     par( 1)   hydrogen column (1E22/cm^2)
c     par( 2)   fraction of h in h2 (default: 0.2)
c     par( 3)   density of dust (default: 1 g/cm^3)
c     par( 4)   minimum thickness, mum (0.025)
c     par( 5)   maximum thickness, mum (0.25)
c     par( 6)   PL index with implicit minus sign (3.5)
c
c     Depletion et al. are still at their default values
c

      real param(42)
c
c     Preset other values with their defaults
c
      INTEGER NELE
      PARAMETER (NELE=18)

      CHARACTER*2 celts(NELE)
      DATA celts /'H ', 'He', 'C ', 'N ', 'O ', 'Ne', 'Na', 'Mg',
     &           'Al', 'Si', 'S ', 'Cl', 'Ar', 'Ca', 'Cr', 'Fe',
     &           'Co', 'Ni'/

      REAL fggrain
      EXTERNAL fggrain

      INTEGER i


c     H column
      param( 1)=par(1)
c     helium      (2)
      param( 2)=1.
c     carbon      (6)
      param( 3)=1.
c     nitrogen    (7)
      param( 4)=1.
c     oxygen      (8)
      param( 5)=1.
c     neon        (10)
      param( 6)=1.
c     sodium      (11)
      param( 7)=1.
c     magnesium   (12)
      param( 8)=1.
c     aluminium   (13)
      param( 9)=1.
c     silicon     (14)
      param(10)=1.
c     sulphur     (16)
      param(11)=1.
c     chlorine    (17)
      param(12)=1.
c     argon       (18)
      param(13)=1.
c     calcium     (20)
      param(14)=1.
c     chromium    (24)
      param(15)=1.
c     iron        (26)
      param(16)=1.
c     cobalt      (27)
      param(17)=1.
c     nickel      (28)
      param(18)=1.
c     param(19): fraction of hydrogen existing in molecular form
      param(19)=par(2)

c     param(20): density of dust in g/cm^3
      param(20)=par(3)

c     if param(21) = param(22): use single size grain
c       param(21): minimum thickness of dust (mum)
      param(21)=par(4)
c       param(22): maximum thickness of dust (mum)
      param(22)=par(5)
c     param(23): PL index for dust size distribution (implicit minus-sign!)
      param(23)=par(6)
c
c     param(24..41): depletion factor (ratio of GAS to total ISM abundance)
      do i=1,NELE
         param(23+i)=fggrain(celts(i))
      enddo

c     Redshift
      param(42)=0.

c     Compute the absorption
      call tbvabs(ear,ne,param,ifl,photar,photer)

c     ... that's all, folks!
      end 
