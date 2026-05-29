      subroutine xsedov(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c     Aug 23,99 subroutine hunt used instead of ibine for distribution of
c               lines into bins.
c     Dec 98    Sedov model
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    postshock temperature t(keV)
c               (2):    postshock electron temperature t_e(keV)
c		(3):    heavy metal abundance (with respect to solar)
c               (4):    ionization parameter (cm^-3 s)
c		(5):	redshift z
c
c
      real vparam(16)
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

c Call the xssedov subroutine for variable abundances.

      call xssedov(ear, ne, vparam, ifl, photar)
      return
      end
*
*
*
      subroutine xssedov(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c     Dec 98    Sedov models
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    postshock temperature t(keV)
c               (2):    postshock electron temperature t_e(keV)
c               (3):    hydrogen density in cm^-3
c		(4..14): abundances of He,C,N,O,Ne,Mg,Si,S,Ca,Fe,Ni
c                                  with respect to solar values
c               (15):   ionization timescale tau (cm^-3 s)
c		(16):	redshift z
c
c               Parameter (3) should be usually set to one. Its only use
c               in the code is to set hydrogen abundance to zero; in this
c               case this parameter should be set to zero. It is not the
c               density parameter.
c
      real ts, tprevs
      real tau0, tau0p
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
      integer nfe
      integer ifreq, ibine, l, j, i
      logical qtmp
      common /elin/ el
      data nlines / 15, 15, 15, 20, 22, 48, 70, 71, 157, 133 /
      data qtmp /.true./
*
      ts = tconv*amax1( param(1), param(2) )
      tse = tconv*amin1( param(1), param(2) )
      beta = tse/ts
*      tau0 = (param(3)+2.*param(4)*10**(10.99-12.00))*param(15)
      tau0 = 0.25*param(15)
      z = param(16)
      zf = 1./(1. + z)
      do 10 l = 0, ne
         if( ear(l) .ne. earold(l) ) qtmp = .true.
 10   continue
      if( ts .ne. tprevs .or. tau0 .ne. tau0p .or. tse .ne. tsep
     .            .or. z .ne. zprev .or. qtmp )then
*           Ionic concentrations for solar abundances.
*           Zero out ionization fractions and emission measures.
         do 198 it = 1,nt
            delarr(it) = 0.0
            do 199 ion = 1,nionp
               ei(ion,it) = 0.0
 199        continue
 198     continue
         deleml = 3./float(nem/2-1)
         do 200 iem = 1, nem/2-1
            emb = 10**( -4. + float(iem-1)*deleml )
            eme = 10**( -4. + float(iem)*deleml )
            emz = 0.5*( emb + eme )
            delem = eme - emb
            call sedov(emz,ts,tau0,beta,tempr,tau,npt)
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
         deleml = (4.+alog10(0.9))/float(nem/2-1)
         do 210 iem = 1, nem/2-1
            emb = 1. - 10**( -4. + float(iem)*deleml )
            eme = 1. - 10**( -4. + float(iem-1)*deleml )
            emz = 0.5*( emb + eme )
            delem = eme - emb
            call sedov(emz,ts,tau0,beta,tempr,tau,npt)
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
            do 1210 iion=1,nionp
 1210       ei(iion,it)=fout(iion)*delem+ei(iion,it)
            delarr(it) = delarr(it) + delem
 210    continue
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
      REAL FUNCTION ELRAT(R,DELTIM,ELRATI)
*
*        Calculates electron/mean temperature ratio for adiabatic process with
*        Coulomb collisions between ions and electrons. 
*        Relative accuracy of the fit - 7x10**-5 (max. dev.).
*        INPUT: R       - total particle density/mean temperature^3/2 (cgs)
*               DELTIM  - elapsed time (s)
*               ELRATI  - initial electron/mean temperature ratio
*
      REAL R, DELTIM, ELRATI
      REAL TOT,EOT,OOS,OON,COULMB,CONST
      REAL RT,X0,SX0,Y0,Y,Z
      PARAMETER ( TOT = 2./3. )
      PARAMETER ( EOT = 8./3. )
      PARAMETER ( OOS = 1./7. )
      PARAMETER ( OON = 1./9. )
      PARAMETER ( COULMB = 30.0 )
      PARAMETER ( CONST = 2.*COULMB/503. )
      IF( ELRATI .EQ. 1.0 )THEN
         RT = ELRATI
         GO TO 999
      ENDIF
      X0 = ELRATI
      SX0 = SQRT(X0)
      IF( X0 .GT. 0.01 )THEN
         Y0 = ALOG( (1.+SX0)/(1.-SX0) ) - TOT*SX0*(X0+3.) 
       ELSE
         Y0 = 2.*SX0*X0**2*( 0.2 + X0*( OOS + X0*OON ) )
      ENDIF    
      Y = CONST*DELTIM*R + Y0
      IF( Y .LT. 3.95 )THEN
         Z = (2.5*Y)**0.4
         RT = Z*(1.0000271+Z*(-0.28649804+Z*(0.58116559E-02+Z*(
     .          -0.22288787E-02+Z*(0.48568998E-02-Z*0.78976963E-03)))))
       ELSE
         RT = ( TANH( 0.5*(Y+EOT) ) )**2
      ENDIF
 999  ELRAT = RT
      RETURN
      END
*
*
*
      subroutine sedov(emz,tshock,taus,beta,tempr,tau,npt)

      real emz, tshock, taus, beta, tempr(*), tau(*)
      integer npt
*
*        Provides temperature and ionization timescale for Sedov models.
*
*        INPUT:  emz    -  fractional emission measure (instead of 
*                          fractional radius)
*                tshock -  mean temperature at the shock (K)
*                taus   -  ionization parameter nt (s/cm^3)
*                beta   -  electron/mean temperature ratio at the shock
*        OUTPUT: tempr  -  temperatures (K)
*                tau    -  ionization timescale (s/cm^3)
*                npt    -  number of points
*

      integer n
      parameter ( n = 1000 )
      real temprp(11), taup(11)
      real em(n),v(n),rksi(n),zeta(n),p(n),rho(n),g(n),t(n)
      real tmin, tmax, pp, zetaiz, delt, rhop, zetap, gp
      real taumax, heabun, xmu, xmue, convn, r, delg, delf, tl1
      real gp1, tl, sum, tiz, tf
      integer lenn, iz, iz1, k, nptp, i, j, l, lun, block, ierr, hdutyp
      character*255 pathd, filenm
      logical qini, qanyf
      real elrat
      character fgdatd*255
      integer lenact
      external lenact, fgdatd, elrat
      save qini
      data qini /.true./
*        Read Sedov solution.
      if( qini )then
         pathd = fgdatd()
         lenn = lenact(pathd)
         filenm = pathd(:lenn) // 'sedov.fits'
         CALL getlun(lun)
         CALL ftopen(lun, filenm, 0, block, ierr)
         CALL ftmrhd(lun, 1, hdutyp, ierr)
         CALL ftgcve(lun, 1, 1, 1, n, 0.0, em, qanyf, ierr)
         CALL ftgcve(lun, 2, 1, 1, n, 0.0, v, qanyf, ierr)
         CALL ftgcve(lun, 3, 1, 1, n, 0.0, rksi, qanyf, ierr)
         CALL ftgcve(lun, 4, 1, 1, n, 0.0, zeta, qanyf, ierr)
         CALL ftgcve(lun, 5, 1, 1, n, 0.0, p, qanyf, ierr)
         CALL ftgcve(lun, 6, 1, 1, n, 0.0, rho, qanyf, ierr)
         CALL ftgcve(lun, 7, 1, 1, n, 0.0, g, qanyf, ierr)
         CALL ftgcve(lun, 8, 1, 1, n, 0.0, t, qanyf, ierr)
         CALL ftclos(lun, ierr)
         CALL frelun(lun)

cc         open(unit=8,file=pathd(:lenn) // 'sedov.dat',
cc     *                          status='old',form='formatted')
cc         read(8,900) 
cc     *      (em(i),v(i),rksi(i),zeta(i),p(i),rho(i),g(i),t(i),i=1,n)
cc 900     format(8E12.5)
cc         close(8)
         qini = .false.
      endif
*        
         call locate(em,n,emz,iz)
         iz1 = iz + 1
         pp = (emz-em(iz))/(em(iz1)-em(iz))
         tmin=(1.-pp)*p(iz)/rho(iz) + pp*p(iz1)/rho(iz1)
         zetaiz=(1.-pp)*zeta(iz) +pp*zeta(iz1)
         tmax=1./zetaiz**3
         npt = 11
*         npt=int( alog(tmax/tmin)/alog(1.02) ) + 2
*         npt=int( alog(tmax/tmin)/alog(1.05) ) + 2
         delt=(tmin-tmax)/float(npt-1)
         do 10 i = 1, npt
            tempr(i) = tmax + float(i-1)*delt
            rhop = (tempr(i)/tmax)**1.5
            call locate(rho,n,rhop,j)
            pp = (rhop-rho(j))/(rho(j+1)-rho(j))
            zetap = zeta(j)*(1.-pp) + zeta(j+1)*pp
            gp = g(j)*(1.-pp) + g(j+1)*pp
            tau(i) = max(zetaiz**2.5*gp,0.0)
 10      continue
         taumax = tau(npt)
*      if( beta .lt. 1. )then
*           Assumes cosmic H and He abundances (only trace of heavy
*                                                   elements).
         heabun = 1.0/10**1.01
         xmu = (1.+4.*heabun)/(2.+3*heabun)
         xmue = (1.+2.*heabun)/(1.+4*heabun)
         convn = 1./(xmu*xmue)
         r = 4.*convn*taus*zetaiz**7*(1./zetaiz**2.5-1.)/tshock**1.5
         delg=0.1*tau(npt)/zetaiz**2.5
         k = 1
         tau(k) = 0.0
         tempr(k) = beta*tmax
         gp = float(1)*delg
         call locate(g,n,gp,j)
         pp = (gp-g(j))/(g(j+1)-g(j))
         zetap = zeta(j)*(1.-pp) + zeta(j+1)*pp
         rhop = rho(j)*(1.-pp) + rho(j+1)*pp
         delf = (1./zetap**2.5-1.)/(1./zetaiz**2.5-1.)
         tl1 = elrat(r,delf,beta)*tmax*rhop**(2./3.)
         gp1 = gp
         do 30 l=2,10
            gp = float(l)*delg
            call locate(g,n,gp,j)
            pp = (gp-g(j))/(g(j+1)-g(j))
            zetap = zeta(j)*(1.-pp) + zeta(j+1)*pp
            rhop = rho(j)*(1.-pp) + rho(j+1)*pp
            delf = (1./zetap**2.5-1.)/(1./zetaiz**2.5-1.)
            tl = elrat(r,delf,beta)*tmax*rhop**(2./3.)
            k = k + 1
            tempr(k) = tl1
            tau(k) = zetaiz**2.5*gp1
            tl1 = tl
            gp1 = gp
 30      continue
         k = k + 1
         delf = 1.0
         tempr(k) = elrat(r,delf,beta)*tmin
         tau(k) = taumax
         npt = k
*      endif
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
         nptp = 11
         taup(1) = 0.0
         temprp(1) = tempr(1)
         do 42 i=2,nptp-1
            taup(i) = float(i-1)/float(nptp-1)*taumax
            call locate(tau,npt,taup(i),j)
            pp = (taup(i)-tau(j))/(tau(j+1)-tau(j))
            temprp(i) = tempr(j)*(1.-pp) + tempr(j+1)*pp
 42      continue
         taup(nptp) = taumax
         temprp(nptp) = tempr(npt)
         npt = nptp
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
      SUBROUTINE LOCATE( XX, N, X, J )

      REAL XX(*)
      REAL X
      INTEGER N, J

      INTEGER JL, JU, JM

      JL = 0
      JU = N + 1
  10  IF( JU - JL .GT. 1 )THEN
         JM = ( JU + JL )/2
         IF( (XX(N).GT.XX(1)) .EQV. (X.GT.XX(JM)) )THEN
            JL = JM
          ELSE
            JU = JM
         ENDIF
         GO TO 10
      ENDIF
*        Routine altered here.
      J = MAX(JL,1)
      RETURN
      END
*
*
*
      subroutine ionsneqr(tempr,tau,n,fout)
*
*        Calculates ionization fractions fout at electron temperature
*        tempr(n) and ionization parameter tau(n), for electron 
*        temperatures tempr given in a tabular form as a function of 
*        ionization parameter tau. 
*
*        INPUT:  tempr  -  electron temperature (K)
*                tau    -  ionization parameter (integral of electron
*                          density over time) (s cm^-3) 
*                n      -  number of elements in TEMPR and TAU (must be
*                          larger than 1)
*        OUTPUT: fout   -  ionization fractions
*
*        Note that first element of tau should be zero.
*
        integer n, i, j, k
        integer max, min
        real alog10
c
c	these are parameters for the ionization states of the elements
c		nz = z of ion
c		nzp = z + 1
c		nzm = z - 1
c		nelem = total number of elements
c		ielem = current element
        integer nz,nzm,nzp,nelem,ielem
        parameter(nelem=10)
        integer nzz(nelem),iun(nelem),iunit
c	the z of each element
        data nzz/6,7,8,10,12,14,16,20,26,28/
c	the unit no. for reading the ionization file
        data iun/50,51,52,53,54,55,56,57,58,59/
c
c	the lower and upper limiting values of log temperature,
c		the increment in log temp., and the number of 
c		temperature values in the ionization tables.
c
        real tll,tlu,dtl
        integer nt
        parameter (tll=4.0e0,tlu=9.0e0,dtl=4.0e-3,nt=1251)
c
c	the largest values of nz and nzp
c	
        integer nzmax,nzpmax
        parameter(nzmax=28,nzpmax=nzmax+1)
c
c	these are:
c		the matrix of right eigenvectors
c		the matrix of left eigenvectors
c		the set of eigenvalues
c		equilibrium ionization fractions
c		ionization fractions
c		equilibrium ionization fractions (no first ion)
c		ionization fractions (no first ion)
c		ionization fractions with equilibrium subtracted
c		a working array
c		a working number
c
c		all are double precision to increase the accuracy
c		of the ionization calculation
        double precision vr(nzmax,nzmax),vl(nzmax,nzmax),eig(nzmax),
     1      feq(nzpmax),f(nzpmax),feqs(nzmax),fs(nzmax),fspec(nzmax),
     2      work(nzmax),sum, dble, dexp
        equivalence (feq(2),feqs(1)),(f(2),fs(1))
c	index for temperature value in ionization files
        integer it
c       maximum number of timesteps
        integer ntmax
        parameter ( ntmax = 1000 )
c	the ionization table temperature indices at each timestep
        integer lt(ntmax)
c	the ionization parameter and electron temperature at each timestep
        real tau(*),tempr(*)
c	current total number of ions
c	array for storing ionizations for output
        real fout(*)
        integer nion,nionp
        parameter (nion=157,nionp=nion+2)
        integer ion, ionout
*        abund - solar abundances from Anders and Grevesse
      real abund(nionp)
      logical qini, qanyf
      integer status, ioff
      data qini /.true./
      data abund/ 12.00, 10.99, 7*8.56, 8*8.05, 9*8.93,
     . 11*8.09, 13*7.58, 15*7.55, 17*7.21, 21*6.36,
     . 27*7.67, 29*6.25 / 
      if ( qini ) then
         call eigeno
         do 1 ion=1,nionp
            abund(ion) = 10**(abund(ion)-12.00)
 1       continue
         qini = .false.
      endif
        fout(1) = 1.0
        fout(2) = 1.0
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	calculate temperature index
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      do 300 k=2,n
         it=(alog10(0.5*(tempr(k)+tempr(k-1)))-tll)/dtl+1.5
         it=max(1,it)
         lt(k-1)=min(nt,it)
300   continue
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	loop over elements
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
           ionout=2
           do 1500 ielem=1,nelem
              nz=nzz(ielem)
              nzm=nz-1
              nzp=nz+1
              iunit=iun(ielem)
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	start neutral
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
              f(1)=1.0d0
              do 400 i=2,nzp
400           f(i)=0.0d0
              do 1000 k=1,n-1
                it=lt(k)
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	read in data for correct temperature
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
                CALL ftgcvd(iunit, 1, it, 1, nzp, 0.d0, feq, 
     &                      qanyf, status)
                CALL ftgcvd(iunit, 2, it, 1, nz, 0.d0, eig, 
     &                      qanyf, status)
                ioff = 1
                DO j = 1, nz
                   CALL ftgcvd(iunit, 3, it, ioff, nz, 0.d0, vr(1,j), 
     &                         qanyf, status)
                   CALL ftgcvd(iunit, 4, it, ioff, nz, 0.d0, vl(1,j), 
     &                         qanyf, status)
                   ioff = ioff + nz
                ENDDO
cc                read(iunit,rec=it) (feq(i),i=1,nzp),(eig(i),i=1,nz),
cc     1            ((vr(i,j),i=1,nz),j=1,nz),((vl(i,j),i=1,nz),j=1,nz)
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	decompose into eigenvectors
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
                do 500 i=1,nz
500             work(i)=fs(i)-feqs(i)
                do 700 i=1,nz
                   fspec(i)=0.0d0
                   do 600 j=1,nz
600                   fspec(i)=fspec(i)+vl(j,i)*work(j)
700             continue
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	propagate forward
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
                do 800 i=1,nz
800                work(i)=fspec(i)*dexp(eig(i)*dble((tau(k+1)-tau(k))))
                sum=0.0d0
                do 900 i=1,nz
                   fs(i)=0.0d0
                   do 850 j=1,nz
                      fs(i)=fs(i)+work(j)*vr(i,j)
850                continue
                   fs(i)=fs(i)+feqs(i)
                   if (fs(i).lt.0.0d0) fs(i)=0.0d0
900                sum=sum+fs(i)
                f(1)=1.0d0-sum
                if (f(1).lt.0.0d0) f(1)=0.0d0
1000          continue
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	store ion fractions in output array
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
           do 1100 i=1,nzp
1100          fout(ionout+i)=f(i)
           ionout=ionout+nzp
1500       continue
*
*           Rescale ionization fractions by cosmic abundances
*
         do 5 ion=1,nionp
            fout(ion) = abund(ion)*fout(ion)
 5       continue
      return
      end
*
*
*
        subroutine contm(t,ei,nt,ear,ne,z,workphot)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c	This subroutine calculates X-ray continua for a set of
c                                            temperatures.
c
c	Input:  t          -   electron temperatures (K)
c               nt         -   number of temperatures
c               ei         -   ionic concentrations by number 
c                              (but could also be
c                              emission integral of each ion)
c                              Hydrogen and helium are completely ionized.
c                              1:       H^+
c                              2:       He^++
c                              3-9:     C ions (including neutrals)
c                              10-17:   N
c                              18-26:   O
c                              27-37:   Ne
c                              38-50:   Mg
c                              51-65:   Si
c                              66-82:   S
c                              83-103:  Ca
c                              104-130: Fe
c                              131-159: Ni
c               ear         -  energy bins
c               ne          -  number of energy bins
c               z           -  redshift
c       Output: workphot(ibin,ielem)    -  bin continuum fluxes for each 
c                               element ielem (-1 for H^+, 0 for He^++,
c                               1-10 for heavy elements)
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
*       t     = temperature (K)
*       ei    = ionization fractions
        real keV
        parameter ( keV = 1.60219e-9 )
        integer ne
        real ear(0:ne)
        integer nion,nionp
        parameter (nion=157,nionp=nion+2)
        integer nt, it
        real ei(nionp,*)
        real t(*), z
c       nfreq = total number of continuum frequency points
c       ifreq = current index of continuum frequency point
c	xfreq = dummy real variable
c	freq(nfreq) = grid of photon energies (keV)c		
        integer nfreq, ifreq
        parameter (nfreq=69)
        real freq(nfreq)
*
*          nelem         -  number of heavy elements
*          ielem         -  curent index of elements (-1 for H^+,
*                           0 for He^++, 1-10 for heavy elements
        integer nelem, ielem
        parameter (nelem=10)
c
c	accumulated spectra
c
c			cont(ifreq,ielem) = continnum only xray spectrum
c					(ergs/sec/keV)
c	cont(ifreq,ielem) = continuum
c
       real cont(nfreq,-1:nelem)

      INTEGER numcmbins
      integer nmax
      parameter ( nmax = 10000 )
      INTEGER zstart(nmax),indexin(nmax)
      REAL wl(nmax),wr(nmax)
      real workphot(nmax,-1:nelem)

c        energies in keV at which continuum is calculated
      data freq /.0544,.069,.086,.1,.122,.123,.166,.167,.217,.218,
     *  .3,.33,.34,.36,.37,.488,.49,.522,.523,.666,.668,.706,.708,
     *  .87,.872,1.,1.156,1.158,1.359,1.365,1.582,1.75,1.77,
     *  1.949,1.97,2.04,2.05,2.39,2.44,2.66,2.68,3.223,3.225,
     *  3.48,3.5,5.128,5.13,5.43,5.5,6.1,6.9,7.7,8.82,8.83,9.27,9.28,
     *  10.27,10.29,10.78,10.8,13.6,17.1,21.5,27.7,34.2,43.0,54.1,
     *  68.1,85.8/

c	   zero out spectra
        do 100 ifreq=1,nfreq
           do 110 ielem = -1, nelem
              cont(ifreq,ielem)=0.0
 110       continue
 100    continue
*          Continuum emission
        do 115 it = 1, nt
           call emisc(t(it),ei(1,it),cont,freq)
 115    continue
        do 120 ifreq=1,nfreq
           do 130 ielem = -1, nelem
              cont(ifreq,ielem)=cont(ifreq,ielem)/(keV*freq(ifreq))
 130       continue
 120    continue
*          Initialize rebinning
        call znibin(nfreq,freq,ne,ear(1),z,
     &            numcmbins,indexin,zstart,wl,wr)
        do 20 ielem = -1,nelem
          call zrebin(cont(1,ielem),workphot(1,ielem),ne,numcmbins,
     &               indexin,wl,wr,zstart,freq)
 20     continue
        return
        end

