*      program test
*      integer ne
*      integer mult
*      parameter ( mult = 4 )
*      parameter ( ne = mult*126 )
*      integer ne
*      real ear(0:ne),param(13),worksp(100),photar(ne)
*      integer ifreq
*      real xfreq
*      data param /3.0,11*1.,0.0/
*      read(*,*) param(1)
c
c	initialize ear
*	do 100 ifreq=0,ne
*           xfreq=ifreq
c	      standard log frequency scale
*100	ear(ifreq)=10.0**(xfreq/(mult*50.0) - 1.)
*      call xstest(ear,ne,param,worksp,photar)
*      do 200 ifreq=1,ne-1
*         print 900, ear(ifreq), photar(ifreq)
* 900     format(F10.4,E15.5)
* 200  continue
*      stop
*      end
*
*
*
      subroutine xseq(ear,ne,param,ifl,photar)
      integer ne, ifl
      real ear(0:ne),param(*),photar(ne)
c
c     Aug 23,99 subroutine hunt used instead of ibine for distribution of
c               lines into bins.
c     feb 95 Equlibrium ionization models 
c		additive model for XSPEC to use with general models.
c		parameters (param):
c               (1):    temperature t(keV)
c		(2..12): abundances of He,C,N,O,Ne,Mg,Si,S,Ca,Fe,Ni
c                                  with respect to solar values
c		(13):	redshift z
c
c
      real t, tprev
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
      z = param(13)
      zf = 1./(1. + z)
      do 10 l = 0, ne
         if( ear(l) .ne. earold(l) ) qtmp = .true.
 10   continue
      if( t .ne. tprev .or. z .ne. zprev .or. qtmp )then
*           Ionic concentrations for solar abundances.
         call ions(t,ei)
*           Continua.
         call continua(t,ei,ear,ne,z,workphot)
*           Line emission (except for collisional excitation of Ne-like 
*           to Li-like Fe lines other than K alpha).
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
*           Ne- to Li-like Fe ions (except Kalpha).
         call felines(t,ei(104),elfe,xlinefe,nfe)
*           Add Fe lines.
         do 3200 iline=1,nfe
           call hunt(zf*elfe(iline),ear,ne,ifreq)
	   if( ifreq .ne. 0) workphot(ifreq,11) = 
     .	      workphot(ifreq,11) + xlinefe(iline)/(keV*elfe(iline))
 3200    continue
         tprev = t
         zprev = z
         do 20 l = 0, ne
            earold(l) = ear(l)
 20      continue
         qtmp = .false.
      endif
c        Accumulate the spectrum
*        Hydrogen continuum (free-free + bound)
      DO l = 1, ne
         photar(l) = workphot(l,1)
      ENDDO
*        Remaining elements weighted by their abundances.
      DO j = 2, nelemp
         pj = param(j)
         DO l = 1, ne
               photar(l)=photar(l)+pj*workphot(l,j)
         ENDDO
      ENDDO
*        Correct for redshift and rescale.
      DO l = 1, ne
         photar(l) = 1.e14*photar(l)*zf
      ENDDO
      RETURN
      END
*
*
*
      subroutine ions(t,f)
*
*        Equilibrium ionization ionic concentrations for solar
*        abundances
*
*        Input:  t   -   temperature (K)
*        Output: f   -   ionic concentrations
*

c
c	the lower and upper limiting values of log temperature,
c		the increment in log temp., and the number of 
c		temperature values in the ionization tables.
c
	real tll,tlu,dtl
	integer nt
	parameter (tll=4.0e0,tlu=9.0e0,dtl=4.0e-3,nt=1251)
c	index for temperature value in ionization files
	integer it
        real rit, p, q
        integer nion,nionp
        parameter (nion=157,nionp=nion+2)
	integer ion, lun, block, ierr, hdutyp
	real feq(nt,nionp)
      logical qini, qanyf
      real t, f(*)
      character*255 pathd, filenm
      integer lenn
      character fgdatd*255
      integer lenact
      external lenact, fgdatd
*        abund - solar abundances from Anders and Grevesse
      real abund(nionp)
      integer max, min
      data qini /.true./
*      data abund/ 1.0, 0.11, 7*4.79e-4, 8*8.51e-5, 9*8.51e-4,
*     . 11*1.29e-4, 13*3.89e-5, 15*3.72e-5, 17*1.58e-5, 21*2.29e-6,
*     . 27*3.89e-5, 29*1.82e-6 / 
      data abund/ 12.00, 10.99, 7*8.56, 8*8.05, 9*8.93,
     . 11*8.09, 13*7.58, 15*7.55, 17*7.21, 21*6.36,
     . 27*7.67, 29*6.25 / 
      if ( qini ) then
         pathd = fgdatd()
         lenn = lenact(pathd)
         filenm = pathd(:lenn) // 'ioneq.fits'
         call getlun(lun)
         call ftopen(lun, filenm, 0, block, ierr)
         call ftmrhd(lun, 1, hdutyp, ierr)
         DO ion = 1, nionp
            CALL ftgcve(lun, 1, ion, 1, nt, 0.0, feq(1,ion), qanyf, 
     &                  ierr)
         ENDDO
         CALL ftclos(lun, ierr)
         CALL frelun(lun)

cc         open(60,file=pathd(:lenn) // 'ioneq.dat',
cc     .        status='old',form='unformatted')
cc         read(60)feq
cc         close(60)
*
*           Rescale ionization fractions by cosmic abundances
*
         do 5 ion=1,nionp
            abund(ion) = 10**(abund(ion)-12.00)
            do 6 it=1,nt
               feq(it,ion) = abund(ion)*feq(it,ion)
 6          continue
 5       continue
         qini = .false.
      endif
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c	Linear interpolation.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc      
      rit=(alog10(t)-tll)/dtl+1.00001
      it=int(rit)
      p=rit-float(it)
      q=1.-p
      if( it .gt. 0 .and. it .lt. nt )then
         do 10 ion=1,nionp
            f(ion)=q*feq(it,ion)+p*feq(it+1,ion)
 10      continue
       else
         it=max(it,1)
         it=min(it,nt)
         do 20 ion=1,nionp
            f(ion)=feq(it,ion)
 20      continue
      endif
      return
      end
