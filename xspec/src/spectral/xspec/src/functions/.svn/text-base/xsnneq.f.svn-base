      subroutine xsnneq(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c     Aug 23,99 subroutine hunt used instead of ibine for distribution of
c               lines into bins.
c     feb 98    Non-equlibrium ionization models with two electron
c               temperatures (final and ionization-timescale averaged)
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    temperature t(keV)
c               (2):    hydrogen density in cm^-3
c		(3..13): abundances of He,C,N,O,Ne,Mg,Si,S,Ca,Fe,Ni
c                                  with respect to solar values
c               (14):   ionization timescale tau (cm^-3 s)
c               (15):   tau-averaged temperature tav(keV)
c		(16):	redshift z
c
c               Parameter (2) should be usually set to one. Its only use
c               in the code is to set hydrogen abundance to zero; in this
c               case this parameter should be set to zero. It is not the
c               density parameter.
c
      real t, tprev
      real tau, taup
      real tav, tavprev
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
      tau = param(14)
      tav = tconv*param(15)
      z = param(16)
      zf = 1./(1. + z)
      do 10 l = 0, ne
         if( ear(l) .ne. earold(l) ) qtmp = .true.
 10   continue
      if( t .ne. tprev .or. tau .ne. taup .or. tav .ne. tavprev 
     .                         .or. z .ne. zprev .or. qtmp )then
*           Ionic concentrations for solar abundances.
         call ionsneq(tav,tau,ei)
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
         taup = tau
         tavprev = tav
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
