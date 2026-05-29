      subroutine xsneq(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c     aug 95    Non-equlibrium ionization models with constant electron
c               temperature
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    temperature t(keV)
c               (2):    hydrogen density in cm^-3
c		(3..13): abundances of He,C,N,O,Ne,Mg,Si,S,Ca,Fe,Ni
c                                  with respect to solar values
c               (14):   ionization timescale tau (cm^-3 s^-1)
c		(15):	redshift z
c
c               Parameter (2) should be usually set to one. Its only use
c               in the code is to set hydrogen abundance to zero; in this
c               case this parameter should be set to zero. It is not the
c               density parameter.
c
      real t, tprev
      real tau, taup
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

      save ei, xline
      save tprev, taup, zprev

      data nlines / 15, 15, 15, 20, 22, 48, 70, 71, 157, 133 /
      data qtmp /.true./
      data tprev, taup, zprev / 3*0. /


      t = tconv*param(1)
      tau = param(14)
      z = param(15)
      zf = 1./(1. + z)
      do 10 l = 0, ne
         if( ear(l) .ne. earold(l) ) qtmp = .true.
 10   continue

      if( t .ne. tprev .or. tau .ne. taup .or. z .ne. zprev 
     .                                         .or. qtmp )then

* if the temperature or the tau have not changed then don't recalculate
* the ionization fractions and emission lines

         if ( t .ne. tprev .or. tau .ne. taup ) then

*           Ionic concentrations for solar abundances.
            call ionsneq(t,tau,ei)
*           Line emission.
            call emisl(t,ei,xline)
*           Ne- to Li-like Fe ions
            call felines(t,ei(104),elfe,xlinefe,nfe)

         endif

*           Continua.
         call continua(t,ei,ear,ne,z,workphot)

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

*           Add Fe L-shell lines.
         do 3200 iline=1,nfe
           call hunt(zf*elfe(iline),ear,ne,ifreq)
	   if( ifreq .ne. 0) workphot(ifreq,11) = 
     .	      workphot(ifreq,11) + xlinefe(iline)/(keV*elfe(iline))
 3200    continue

         tprev = t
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
      subroutine ionsneq(tmp,taup,fout)
*
*        Nonequilibrium ionization ionic concentrations for solar
*        abundances.
*
*        Input:  tmp    -   temperature (K)
*                taup   -   ionization timescale  (cm^-3 s^-1)
*        Output: fout   -   ionic concentrations
*
      real taup
      real tmp, fout(*)
      real tau(1), tempr(2), weight(1)
      integer nion,nionp,ion
      parameter (nion=157,nionp=nion+2)
      real abund(nionp)
      integer n, nt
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
      n = 1
      tau(1) = taup
      weight(1) = 1.0
      do 10 ion = 1, nionp
         fout(ion) = 0.0
 10   continue
      nt = 2
      tempr(1) = tmp
      tempr(2) = tmp
      call noneq(tempr,nt,tau,n,weight,fout)
      do 20 ion = 1, nionp
         fout(ion) = abund(ion)*fout(ion)
 20   continue
      return
      end
*
*
*
      subroutine noneq(tempr,ntp,tau,n,weight,fout)
*
*        Calculates ionization fractions fout at electron temperatures
*        tempr and a set of ionization parameters tau(i), i=1,..,n,
*        where each tau is given equal weight. Electron temperature is
*        assumed to be linear function of tau.
*
*        INPUT:  tempr  -  electron temperatures (K)
*                ntp    -  number of temperatures
*                tau    -  ionization parameter (integral of electron
*                          density over time) (s cm^-3) 
*                n      -  number of elements in TAU 
*                weight -  ionization parameter weights
*        OUTPUT: fout   -  ionization fractions
*
        integer n, i, j, k, l, ntp
        integer max, min
        real alog10
c       maximum number of timesteps
        integer ntmax
        parameter ( ntmax = 11 )
c	the ionization table temperature indices at each timestep
	integer lt(ntmax)
        real del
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
        double precision vr(nzmax,nzmax,ntmax),vl(nzmax,nzmax,ntmax),
     .   eig(nzmax,ntmax), feqb(nzpmax,ntmax),feq(nzpmax),f(nzpmax),
     .   feqs(nzmax),fs(nzmax),fspec(nzmax),work(nzmax),sum,dble,dexp
	equivalence (feq(2),feqs(1)),(f(2),fs(1))
c	index for temperature value in ionization files
	integer it
c	ionization parameter and electron temperature
	real tau(*),weight(*),tempr(*)
c	current total number of ions
c	array for storing ionizations for output
	integer ionout
	real fout(*)
        real fract
        logical qanyf
        integer status, ioff

        del = 1./float(ntp-1)
        fout(1) = 1.0
        fout(2) = 1.0
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	calculate temperature index
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      do 300 k=2,ntp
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
c	read in data for correct temperatures
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
              do 350 k = 1, ntp-1
                 it = lt(k)
                 CALL ftgcvd(iunit, 1, it, 1, nzp, 0.d0, feqb(1,k), 
     &                       qanyf, status)
                 CALL ftgcvd(iunit, 2, it, 1, nz, 0.d0, eig(1,k), 
     &                       qanyf, status)
                 ioff = 1
                 DO j = 1, nz
                    CALL ftgcvd(iunit, 3, it, ioff, nz, 0.d0, vr(1,j,k), 
     &                          qanyf, status)
                    CALL ftgcvd(iunit, 4, it, ioff, nz, 0.d0, vl(1,j,k), 
     &                          qanyf, status)
                    ioff = ioff + nz
                 ENDDO

cc                 read(iunit,rec=it) (feqb(i,k),i=1,nzp),
cc     .            (eig(i,k),i=1,nz), ((vr(i,j,k),i=1,nz),j=1,nz),
cc     .                                 ((vl(i,j,k),i=1,nz),j=1,nz)
 350          continue
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
	      do 1000 k=1,n
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	start neutral
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
	         f(1)=1.0d0
	         do 400 i=2,nzp
400	         f(i)=0.0d0
                 do 950 l = 1, ntp-1
                    do 960 i = 1, nzp
                       feq(i) = feqb(i,l)
 960                continue
c
c	decompose into eigenvectors
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
                    do 500 i=1,nz
 500                work(i)=fs(i)-feqs(i)
                    do 700 i=1,nz
                       fspec(i)=0.0d0
                       do 600 j=1,nz
 600                      fspec(i)=fspec(i)+vl(j,i,l)*work(j)
 700                continue
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	propagate forward
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
                    do 800 i=1,nz
 800                work(i)=fspec(i)*dexp(eig(i,l)*dble(del*tau(k)))
		    sum=0.0d0
                    do 900 i=1,nz
                       fs(i)=0.0d0
                       do 850 j=1,nz
 850                   fs(i)=fs(i)+work(j)*vr(i,j,l)
                       fs(i)=fs(i)+feqs(i)
                       if (fs(i).lt.0.0d0) fs(i)=0.0d0
 900                sum=sum+fs(i)
                    f(1)=1.0d0-sum
                    if (f(1).lt.0.0d0) f(1)=0.0d0
 950             continue
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	store ion fractions in output array
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
                 fract = weight(k)
                 do 1100 i=1,nzp
1100	            fout(ionout+i)=fract*f(i)+fout(ionout+i)
1000	   continue
	   ionout=ionout+nzp
1500	   continue
      return
      end
*
*
*
        subroutine eigeno
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	open ionization eigenvector files
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c		ionization eigenvector files
c
c			each record gives
c			feq = equilibrium ionization fractions
c			eig = eigenvalues for ionization
c			vr = matrix of right eigenvectors
c			vl = matrix of left  eigenvectors
c
c			file eigenc  (unit 50)
c			file eigenn  (unit 51)
c			file eigeno  (unit 52)
c			file eigenne (unit 53)
c			file eigenmg (unit 54)
c			file eigensi (unit 55)
c			file eigens  (unit 56)
c			file eigenca (unit 57)
c			file eigenfe (unit 58)
c			file eigenni (unit 59)
c
c
c	these are parameters for the ionization states of the elements
c		nz = z of ion
c		nzp = z + 1
c		nelem = total number of elements
	integer nz,nzp,nelem
	parameter(nelem=10)
	integer nzz(nelem)
        integer ielem,lrec,ierr,lenn,block,hdutyp
        character filenm*255, cz(nelem)*2
        logical qini
        character*255 pathd
        character fgdatd*255
        integer lenact
        external lenact, fgdatd

        data qini /.true./
c	the z of each element
	data nzz/6,7,8,10,12,14,16,20,26,28/
        data cz/'c ','n ','o ','ne','mg','si','s ','ca','fe','ni'/

        if ( .NOT.qini ) return

        qini = .false.

        pathd = fgdatd()
        lenn = lenact(pathd)

        DO ielem = 1, nelem

           nz = nzz(ielem)
           nzp = nz + 1
           lrec=8*(nzp+nz+2*nz*nz)
cc           filenm = pathd(:lenn) // 'eigen' // 
cc     &              cz(ielem)(:lenact(cz(ielem)))
cc           CALL openwr(ielem+49, filenm, 'old', 'du', ' ', lrec, 1, 
cc     &                 ierr)

           filenm = pathd(:lenn) // 'eigen' // 
     &              cz(ielem)(:lenact(cz(ielem))) // '.fits'
           CALL ftopen(ielem+49, filenm, 0, block, ierr)
          CALL ftmrhd(ielem+49, 1, hdutyp, ierr)


        ENDDO

        return
        end
*
*
*
      subroutine eigenc
*        Close ionization eigenvector files

      integer nelem
      parameter(nelem=10)

      integer ielem, ierr

      DO ielem = 1, nelem
         CALL ftclos(ielem+49, ierr)
      ENDDO

      return
      end
