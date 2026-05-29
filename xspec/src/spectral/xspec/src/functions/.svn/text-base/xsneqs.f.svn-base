      subroutine xneqs(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c     Aug 23,99 subroutine hunt used instead of ibine for distribution of
c               lines into bins.
c     Aug 9,99  Nonequlibrium ionization models with constant electron
c               temperature, with a distribution of ionization timescales
c               appropriate for a plane parallel shock or its section.
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    temperature t(keV)
c		(2):    heavy metal abundance (with respect to solar)
c                     ionization range bounded by:
c               (3):    ionization parameter taul(cm^-3 s)
c               (4):    ionization parameter tauu(cm^-3 s)
c		(5):	redshift z
c
c
      real vparam(16)
      integer i
      vparam(1) = param(1)
      vparam(2) = 1.0
      vparam(3) = 1.0
      DO i = 4, 13
         vparam(i) = param(2)
      ENDDO
      vparam(14) = param(3)
      vparam(15) = param(4)
      vparam(16) = param(5)

c Call the xsneqs subroutine for variable abundances.

      call xsneqs(ear, ne, vparam, ifl, photar)
      return
      end
*
*
*
      subroutine xsneqs(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c
c     Aug 9,99  Nonequlibrium ionization models with constant electron
c               temperature, with a distribution of ionization timescales
c               appropriate for a plane parallel shock or its section.
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    temperature t(keV)
c               (2):    hydrogen density in cm^-3
c		(3..13): abundances of He,C,N,O,Ne,Mg,Si,S,Ca,Fe,Ni
c                                  with respect to solar values
c                     ionization range bounded by:
c               (14):   ionization parameter taul(cm^-3 s)
c               (15):   ionization parameter tauu(cm^-3 s)
c		(16):	redshift z
c
c               Parameter (2) should be usually set to one. Its only use
c               in the code is to set hydrogen abundance to zero; in this
c               case this parameter should be set to zero. It is not the
c               density parameter.
c
      integer ntempr
      parameter ( ntempr = 2 )
      real t, tprev, tempr(ntempr)
      real tau, taup
      real taul, taulp
      integer nzones
      parameter ( nzones = 200 )
      real taus(nzones), weight(nzones)
      real taumin, deltau, taui, tauim1
      integer n
      integer izone
      real z, zf, zprev
      real pj
*        Conversion factors.
      real keV, boltz, tconv
      parameter ( keV = 1.60219e-9, boltz = 1.38062e-16 )
      parameter ( tconv = keV/boltz )
      integer nion,nionp
      parameter (nion=157,nionp=nion+2)
      real ei(nionp)
*
*          nelem         -  number of heavy elements
*          ielem         -  curent index of elements (2 for He^++,
*                           3-12 for heavy elements
*          istart, iend  -  dummy integer indexes
      integer nelem, nelemp
      parameter (nelem=10,nelemp=nelem+2)
      integer nlines(3:nelemp), ielem, istart, iend
c             nmax  = maximum allowed number of bins
c             workphot(nmax,ielem) = bin fluxes for each element ielem 
c             (lines + continuum, in photons/sec) for solar abundances.
      integer nmax
      parameter ( nmax = 10000 )
      real earold(0:nmax)
      real workphot(nmax,nelemp)
*        nline - number of lines, el(iline) - energy of line iline in keV
      integer nline, iline
      parameter (nline=566)
      real el(nline)
c
c			xline(iline) = line luminosity of line iline
c	xline(iline) = lines
c
      real xline(nline)
      integer nmaxfe
      parameter ( nmaxfe = 146000 )
      real elfe(nmaxfe), xlinefe(nmaxfe)
      integer nfe
      integer ifreq, ibine, l, j
      logical qtmp
      common /elin/ el
      data nlines / 15, 15, 15, 20, 22, 48, 70, 71, 157, 133 /
      data qtmp /.true./
      t = tconv*param(1)
      taul = amin1( param(14), param(15) )
      tau = amax1( param(14), param(15) )
      z = param(16)
      zf = 1./(1. + z)
      do 10 l = 0, ne
         if( ear(l) .ne. earold(l) ) qtmp = .true.
 10   continue
      if( t .ne. tprev .or. tau .ne. taup .or. z .ne. zprev 
     .                   .or. taul .ne. taulp .or. qtmp )then
         if( taul .eq. 0 )then
            n=200
            taumin = 1.e8
            deltau = alog10(tau/taumin)/float(n-1)
            tauim1 = 0.0
            do 4 izone=1,n
               taui = taumin*10**( float(izone-1)*deltau )
               weight(izone) = ( taui - tauim1 )/tau
               taus(izone) = 0.5*(taui+tauim1)
               tauim1 = taui
 4          continue
          else
            n=40
            deltau = ( tau - taul )/float(n)
            tauim1 = taul
            do 5 izone=1,n
               taui = taul + float(izone)*deltau
               weight(izone) = 0.025
               taus(izone) = 0.5*(taui+tauim1)
               tauim1 = taui
 5          continue
         endif
*           Ionic concentrations for solar abundances.
         tempr(1) = t
         tempr(2) = t
         call ionsneqs(tempr,ntempr,taus,n,weight,ei)
*           Continua.
         call continua(t,ei,ear,ne,z,workphot)
*           Line emission.
         call emisl(t,ei,xline)
*           Add lines into energy bins.
         istart = 1
         iend = 0
         do 2000 ielem=3,nelemp
           iend = iend + nlines(ielem)
	   do 1200 iline=istart,iend           
              call hunt(zf*el(iline),ear,ne,ifreq)
	      if( ifreq .ne. 0) workphot(ifreq,ielem) =
     .	      workphot(ifreq,ielem) + xline(iline)/(keV*el(iline))
1200       continue
           istart = iend + 1
 2000    continue
*           Ne- to Li-like Fe ions
         call felines(t,ei(104),elfe,xlinefe,nfe)
*           Add Fe L-shell lines.
         do 3200 iline=1,nfe
           call hunt(zf*elfe(iline),ear,ne,ifreq)
	   if( ifreq .ne. 0) workphot(ifreq,11) = 
     .	      workphot(ifreq,11) + xlinefe(iline)/(keV*elfe(iline))
 3200    continue
         tprev = t
         taulp = taul
         taup = tau
         zprev = z
         do 20 l = 0, ne
            earold(l) = ear(l)
 20      continue
         qtmp = .false.
      endif
c        Zero out the spectrum
      DO l = 1, ne
         photar(l) = 0.0
      ENDDO
*        All elements weighted by their abundances.
      DO j = 1, nelemp
         pj = param(j+1)
         DO l = 1, ne
               photar(l)=photar(l)+pj*workphot(l,j)
         ENDDO
      ENDDO
*        Correct for redshift.
      DO l = 1, ne
         photar(l) = 1.e14*photar(l)*zf
      ENDDO
      RETURN
      END
*
*
*
      subroutine ionsneqs(tmp,ntmp,tau,n,weight,fout)
*
*        Nonequilibrium ionization ionic concentrations for solar
*        abundances, with a distribution of ionization timescales.
*
*        Input:  tmp    -   temperatures (K)
*                ntmp   -   number of temperatures
*                tau    -   ionization timescales  (cm^-3 s)
*                n      -   number of ionization timescales
*                weight -   ionization timescale weights
*        Output: fout   -   ionic concentrations
*
      real tmp(*), tau(*), weight(*), fout(*)
      integer ntmp
      integer nion,nionp,ion
      parameter (nion=157,nionp=nion+2)
      real abund(nionp)
      integer n
      logical qini
      data qini /.true./
      data abund/ 12.00, 10.99, 7*8.56, 8*8.05, 9*8.93,
     . 11*8.09, 13*7.58, 15*7.55, 17*7.21, 21*6.36,
     . 27*7.67, 29*6.25 / 
      if( qini )then
         do 1 ion=1,nionp
            abund(ion) = 10**(abund(ion)-12.00)
 1       continue
         call eigeno
         qini = .false.
      endif
      do 10 ion = 1, nionp
         fout(ion) = 0.0
 10   continue
      call noneq(tmp,ntmp,tau,n,weight,fout)
      do 20 ion = 1, nionp
         fout(ion) = abund(ion)*fout(ion)
 20   continue
      return
      end
