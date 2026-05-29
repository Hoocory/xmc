      subroutine xshock(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c     Aug 23,99 subroutine hunt used instead of ibine for distribution of
c               lines into bins.
c     Aug 99    Plane-parallel shock models with unequal ion and electron 
c               temperatures. May be used to model a shock section.
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    postshock temperature t(keV)
c               (2):    postshock electron temperature t_e(keV)
c		(3):    heavy metal abundance (with respect to solar)
c               (4):    ionization parameter taul(cm^-3 s)
c               (5):    ionization parameter tauu(cm^-3 s)
c		(6):	redshift z
c
c
      real vparam(17)
      integer i
      vparam(1) = param(1)
      vparam(2) = param(2)
      vparam(3) = 1.0
      vparam(4) = 1.0
      DO i = 5, 14
         vparam(i) = param(3)
      ENDDO
      vparam(15) = param(4)
      vparam(16) = param(5)
      vparam(17) = param(6)

c Call the xsshock subroutine for variable abundances.

      call xsshock(ear, ne, vparam, ifl, photar)
      return
      end
*
*
*
      subroutine xsshock(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c     Aug 99    Plane-parallel shock models with unequal ion and electron 
c               temperatures. May be used to model a shock section.
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    postshock temperature t(keV)
c               (2):    postshock electron temperature t_e(keV)
c               (3):    hydrogen density in cm^-3
c		(4..14): abundances of He,C,N,O,Ne,Mg,Si,S,Ca,Fe,Ni
c                                  with respect to solar values
c               (15):   ionization parameter taul(cm^-3 s)
c               (16):   ionization parameter tauu(cm^-3 s)
c		(17):	redshift z
c
c               Parameter (3) should be usually set to one. Its only use
c               in the code is to set hydrogen abundance to zero; in this
c               case this parameter should be set to zero. It is not the
c               density parameter.
c
      real ts, tprevs
      real tau0, tau0p
      real taul, taulp
      real tse, tsep, beta
      real z, zf, zprev
      real pj
      integer nem, iem, ntt
      parameter ( nem = 400 )
      parameter ( ntt = 5 )
      integer ntempr, npt
      parameter ( ntempr = 200 )
      real tempr(ntempr), tau(ntempr)
*        Conversion factors.
      real keV, boltz, tconv
      parameter ( keV = 1.60219e-9, boltz = 1.38062e-16 )
      parameter ( tconv = keV/boltz )
c
c       the lower and upper limiting values of log temperature,
c               the increment in log temp., and the number of 
c               temperature values in the ionization tables.
c
      real tll,tlu,dtl
      integer nt, lt, it
      parameter (tll=4.0e0,tlu=9.0e0,dtl=4.0e-3,nt=1251)
      integer ion, iion
      integer nion,nionp
      parameter (nion=157,nionp=nion+2)
      real ei(nionp,nt)
      real delarr(nt), fout(nionp)
      real eitot, sumem, sumt, dela
      integer ntemp, ntmp
      parameter ( ntemp = 300 )
      real t(ntemp)
      real emb, eme, emz, delem, deleml
      real eisum(nionp,ntemp)
      real tt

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
      real xline(nline), xlinetot(nline)
      integer nmaxfe
      parameter ( nmaxfe = 146000 )
      real elfe(nmaxfe), xlinefe(nmaxfe), xlinefetot(nmaxfe)
      real taumin, deltau, tauim1, taui, tausiz
      integer nfe, n
      integer ifreq, ibine, l, j, i, izone
      logical qtmp
      common /elin/ el
      data nlines / 15, 15, 15, 20, 22, 48, 70, 71, 157, 133 /
      data qtmp /.true./
*
      ts = tconv*amax1( param(1), param(2) )
      tse = tconv*amin1( param(1), param(2) )
      beta = tse/ts
      taul = amin1( param(15), param(16) )
      tau0 = amax1( param(15), param(16) )
      z = param(17)
      zf = 1./(1. + z)
      do 10 l = 0, ne
         if( ear(l) .ne. earold(l) ) qtmp = .true.
 10   continue
      if( ts .ne. tprevs .or. tau0 .ne. tau0p .or. tse .ne. tsep
     .      .or. taul .ne. taulp .or. z .ne. zprev .or. qtmp )then
*           Ionic concentrations for solar abundances.
*           Zero out ionization fractions and emission measures.
         do 198 it = 1,nt
            delarr(it) = 0.0
            do 199 ion = 1,nionp
               ei(ion,it) = 0.0
 199        continue
 198     continue
      if( taul .eq. 0.0 )then
         n=200
         taumin = 1.e8
         deltau = alog10(tau0/taumin)/float(n-1)
         tauim1 = 0.0
       else
         n=20
         deltau = ( tau0 - taul )/float(n)
         tauim1 = taul
      endif         
      do 4 izone=1,n
         if( taul .eq. 0.0 )then
            taui = taumin*10**( float(izone-1)*deltau )
            delem = ( taui - tauim1 )/tau0
          else
            taui = taul + float(izone)*deltau
            delem = ( taui - tauim1 )/( tau0 - taul )
         endif
         tausiz = 0.5*(taui+tauim1)
         tauim1 = taui
         call shock(ts,tausiz,beta,tempr,tau,npt)
         call ionsneqr(tempr,tau,npt,fout)
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c       calculate temperature index
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
            lt=(alog10(tempr(npt))-tll)/dtl+1.5
            if (lt.lt.1)  lt=1
            if (lt.gt.nt) lt=nt
            it = lt
            do 1200 iion=1,nionp
 1200       ei(iion,it)=fout(iion)*delem+ei(iion,it)
            delarr(it) = delarr(it) + delem
 200     continue
 4    continue
*          Rebin temperature zones for spectral calculations.
        ntmp = 0
        do 115 i=1,nt-ntt+1,ntt
           eitot = 0.0
           do 116 it=i,i+ntt-1
              if( delarr(it) .gt. 0.0 ) eitot = 1.0
 116       continue
           if( eitot .gt. 0.0 )then
              ntmp = ntmp + 1
              sumem = 0.0
              sumt = 0.0
              do 117 ion=1,nionp
                 eisum(ion,ntmp) = 0.0
 117          continue
              do 118 it=i,i+ntt-1
                 tt=it-1
                 tt=tll+dtl*tt
                 tt=10.0e0**tt
                 dela = delarr(it)
                 sumem = dela + sumem
                 sumt = dela*tt + sumt
                 do 119 ion=1,nionp
                    eisum(ion,ntmp) = ei(ion,it) + eisum(ion,ntmp)
 119             continue
 118          continue
              t(ntmp) = sumt/sumem
           endif
 115    continue
*          Calculate spectra.
*           Continua.
         call contm(t,eisum,ntmp,ear,ne,z,workphot)
*           Zero out lines.
         do 630 iline = 1,nline
            xlinetot(iline) = 0.0
 630     continue
         do 640 iline = 1,nmaxfe
            xlinefetot(iline) = 0.0
 640     continue
*           Line emission.
         do 110 it = 1, ntmp
            call emisl(t(it),eisum(1,it),xline)
*             Ne- to Li-like Fe ions
            call felines(t(it),eisum(104,it),elfe,xlinefe,nfe)
            do 120 iline=1,nline
               xlinetot(iline) = xlinetot(iline) + xline(iline)
 120        continue
            do 130 iline=1,nfe
               xlinefetot(iline) = xlinefetot(iline) + xlinefe(iline)
 130        continue
 110     continue
*           Add lines into energy bins.
         istart = 1
         iend = 0
         do 2000 ielem=3,nelemp
           iend = iend + nlines(ielem)
           do 2200 iline=istart,iend           
              call hunt(zf*el(iline),ear,ne,ifreq)
              if( ifreq .ne. 0) workphot(ifreq,ielem) =
     .        workphot(ifreq,ielem) + xlinetot(iline)/(keV*el(iline))
2200       continue
           istart = iend + 1
 2000    continue
*           Add Fe L-shell lines.
         do 3200 iline=1,nfe
           call hunt(zf*elfe(iline),ear,ne,ifreq)
           if( ifreq .ne. 0) workphot(ifreq,11) = 
     .       workphot(ifreq,11) + xlinefetot(iline)/(keV*elfe(iline))
 3200    continue
         tprevs = ts
         taulp = taul
         tau0p = tau0
         tsep = tse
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
         pj = param(j+2)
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
      subroutine shock(tshock,taus,beta,tempr,tau,npt)

      real tshock, taus, beta, tempr(*), tau(*)
      integer npt
*
*        Provides temperature and ionization timescale for shock models.
*
*        INPUT:  tshock -  mean temperature at the shock (K)
*                taus   -  ionization parameter nt (s/cm^3)
*                beta   -  electron/mean temperature ratio at the shock
*        OUTPUT: tempr  -  temperatures (K)
*                tau    -  ionization timescale (s/cm^3)
*                npt    -  number of points
*
      real tmin, tmax, taumax, heabun, xmu, xmue, convn, r
      real delf1, tl1, delf, sum, tf, tl, tiz
      integer k, l, i
      real elrat
      external elrat
*        
      tmin=1.0
      tmax=1.0
      npt=2
      tempr(1) = tmin
      tempr(2) = tmax
      tau(1) = 0.0
      tau(2) = 1.0
      taumax = tau(npt)
      if( beta .lt. 1. )then
         heabun = 1.0/10**1.01
         xmu = (1.+4.*heabun)/(2.+3*heabun)
         xmue = (1.+2.*heabun)/(1.+4*heabun)
         convn = 1./(xmu*xmue)
         r = convn*taus/tshock**1.5
         k = 1
         tau(k) = 0.0
         tempr(k) = beta*tmax
         delf1 = 0.01
         tl1 = elrat(r,delf1,beta)*tmax
         do 30 l=2,100
            delf = float(l)*0.01
            tl = elrat(r,delf,beta)*tmax
            if( abs((tl-tempr(k))/tl) .gt. 0.02 )then
               k = k + 1
               tempr(k) = tl1
               tau(k) = delf1
            endif
            delf1 = delf
            tl1 = tl
 30      continue
         k = k + 1
         delf = 1.0
         tempr(k) = elrat(r,delf,beta)*tmin
         tau(k) = taumax
         npt = k
      endif
*
      go to 19
*      tauh = 0.5*tau(npt)
*      call locate(tau,npt,tauh,j)
*      if( (tauh-tau(j))/(tau(j+1)-tau(j)) .lt. 0.5 )then
*         nh = j
*       else
*         nh = j + 1
*      endif
*      if( nh .eq. 1 .or. nh .eq. npt )then
         sum = 0.0
         do 40 i = 2,npt
            sum = sum + 0.5*(tempr(i-1)+tempr(i))*(tau(i)-tau(i-1))
 40      continue
         tiz = sum/tau(npt)
*         tau(1) = 0.0
*         tau(2) = tau(npt)
*         tempr(1) = 2.*tiz - tempr(npt)
*         tempr(2) = tempr(npt)
**         tempr(1) = tempr(2)
*         npt = 2
         tf = tempr(npt)
*         npt = 5
         npt = 11
         do 42 i=1,npt
            tau(i) = float(i-1)/float(npt-1)*taumax
            tempr(i) = tf + 2.*(tiz-tf)*(1.-float(i-1)/float(npt-1))
 42      continue
*         tm = 0.5*( tf + tiz )
*         ti = 2.*tiz - tm
*         tempr(3) = tf
*         tempr(2) = 2.*tm - tf
*         tempr(1) = 2.*ti - tempr(2)
*         tau(2) = 0.5*taumax
*         tau(3) = taumax
*         tau(1) = 0.0
*         npt = 3
*       else
*         tf = tempr(npt)
*         sum = 0.0
*         do 45 i = nh+1,npt
*            sum = sum + 0.5*(tempr(i-1)+tempr(i))*(tau(i)-tau(i-1))
* 45      continue
*         tm = sum/( tau(npt) - tau(nh) )
*         sum = 0.0
*         do 50 i = 2,nh
*            sum = sum + 0.5*(tempr(i-1)+tempr(i))*(tau(i)-tau(i-1))
* 50      continue
*         ti = sum/tau(nh)
*         tempr(3) = tf
*         tempr(2) = 2.*tm - tf
*         tempr(1) = 2.*ti - tempr(2)
*
*         tauh=tau(nh)
*         tau(2) = tauh
*         tau(3) = taumax
*         tau(1) = 0.0
*         npt = 3
*      endif
 19   continue
*        Normalize temperature and ionization timescale to physical units.
      do 20 i = 1,npt
         tempr(i) = tshock*tempr(i)
         tau(i) = taus*tau(i)
 20   continue
      return
      end
*
*
*

