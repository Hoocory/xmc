*
*        Last modified Aug 23, 1999 (kjb) - subroutine hunt added.
*
      integer function ibine(e,ear,ne)
c   returns # of bin which contains energy e
      integer ne
      real e,ear(*)
      
      do ibine=0,ne-1
         if (e .lt. ear(ibine+1))return
      enddo
      ibine=0
      return
      end
*
*
*
      subroutine hunt(e,ear,ne,jlo)
c   returns # of bin which contains energy e
      integer ne, jlo
      real e,ear(*)
      integer inc,jhi,jm
      if( e .lt. ear(1) .or. e .ge. ear(ne) )then
         jlo = 0
         return
      endif
      if( jlo .le. 0 .or. jlo .gt. ne )then
         jlo = 0
         jhi = ne + 1
         go to 3
      endif
      inc = 1
      if( e .ge. ear(jlo) )then
 1       jhi = jlo + inc
         if( jhi .gt. ne )then
            jhi = ne + 1
          elseif( e .ge. ear(jhi) )then
            jlo=jhi
            inc = inc + inc
            go to 1
         endif
       else
         jhi = jlo
 2       jlo = jhi - inc
         if( jlo .lt. 1 )then
            jlo = 0
          elseif( e .lt. ear(jlo) )then
            jhi = jlo
            inc = inc + inc
            go to 2
         endif
      endif
 3    if( jhi-jlo .eq. 1 )then
         if( e .eq. ear(1) ) jlo=1
         return
      endif
      jm = ( jhi + jlo )/2
      if( e .ge. ear(jm) )then
         jlo = jm
       else
         jhi = jm
      endif
      go to 3
      end
*
*
*
	subroutine continua(t,ei,ear,ne,z,workphot)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c	This subroutine calculates X-ray continua.
c
c	Input:  t          -   electron temperature (K)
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
	real ei(nionp)
	real t,z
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
      parameter ( nmax = 20000 )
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
 110	   continue
 100    continue
*          Continuum emission
	call emisc(t,ei,cont,freq)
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

      subroutine zrebin(specin,specout,numoutbins,numcmbins,
     $     indexin,wl,wr,zstart,ein)
*     $     indexin,wl,wr,zstart)
c  calculates area under continuum for output bins
c   requires znibin be called first to initialize weight and index arrays

      real ein(*)
      real specin(*),specout(*),wl(*),wr(*)
      INTEGER indexin(*),zstart(*)

      INTEGER icmb,iout,numcmbins,numoutbins

      real area(0:20000)
      real small, r1mach
      real s1,s2,wrr,wll
      real log

      small = r1mach(1)
      area(0)=0.0
c   first calculate the area in each interval
      do icmb=1,numcmbins
*            Interpolation for exponential function.
         s1=specin(indexin(icmb))
         s2=specin(indexin(icmb)+1)
         wrr=wr(icmb)
         wll=wl(icmb)
*           Should be rewritten for the case of s2=s1
         if( s2 .gt. small )then
         area(icmb)= ( s1**(1.-wrr)*s2**wrr-s1**(1.-wll)*s2**wll )/
     .    log(s2/s1)*(ein(indexin(icmb)+1)-ein(indexin(icmb)))
         else
            area(icmb)=0.0
         endif
*         area(icmb)=wl(icmb)*specin(indexin(icmb))+
*     $        wr(icmb)*specin(indexin(icmb)+1)
      enddo
c   now sum up the intervals appropriate for each output bin
      do iout=1,numoutbins
         specout(iout)=area(zstart(iout))
         if (zstart(iout)+1 .lt. zstart(iout+1)) then
            do icmb=zstart(iout)+1,zstart(iout+1)-1
               specout(iout)=specout(iout)+area(icmb)
            enddo
         endif
      enddo
      return
      end

      subroutine znibin(numinbins,ein,numoutbins,eout,z,
     $     numcmbins,indexin,zstart,wl,wr)
c   sets up arrays needed to calculate counts from continua in model bins
c    note that this assumes that the inputs are the continuum heights
c    sampled at energies, ein, (rather than integrated over ein bins)

      real ein(*),eout(*),wl(*),wr(*)
      INTEGER indexin(*),zstart(*)

      INTEGER istopout,lastin,numinbins,numoutbins,numcmbins
      INTEGER iin,iout,icmb
      real z,zf

      real ecmb(20000)
      INTEGER indexout(20000)
      INTEGER type_last


      if (z .ne. -1.0) then
         zf=1.0/(1.0+z)
      else
         call xwrite(' *ERROR: ZNIBIN: Infinite negative redshift ', 2)
         zf=0.0
      endif

      icmb=1
      iin=1
      iout=1
c   first, point iin at first relevant input energy
      if (zf*ein(1) .gt. eout(numoutbins)) then
         call xwrite(
     $    ' *ERROR*: ZNIBIN: input range all above output range',
     $        5)
         return
      endif

      if (eout(1) .lt. zf*ein(1)) goto 1100
 1000 continue
      if (eout(1) .lt. zf*ein(iin+1)) goto 1200
      iin=iin+1
      if (iin .gt. numinbins) then
         call xwrite(
     $    ' *ERROR*: ZNIBIN: input range all below output range',
     $        5)
         return
      endif
      goto 1000

c comes here if output range starts before beginning of input range
 1100 continue
      call xwrite(
     $  ' *WARNING*: ZNIBIN: some low energy bins before stored model',
     $     2)
 1110 continue
      if (eout(iout) .lt. zf*ein(1)) goto 1200
      zstart(iout)=0
      iout=iout+1
      goto 1110

c  starting places fixed up - now work on ending
 1200 continue
      istopout=numoutbins
      if (eout(istopout) .lt. zf*ein(numinbins)) goto 2000
      call xwrite(
     $  ' *WARNING*: ZNIBIN: some high energy bins after stored model',
     $     2)
 1210 continue
      if (eout(istopout) .lt. zf*ein(numinbins)) goto 2000
      zstart(istopout)=0
      istopout=istopout-1
      goto 1210

c  ends of ranges fixed up, now generate combined info
 2000 continue
 2010 continue
      type_last=1
      if (zf*ein(iin) - eout(iout)) 2100,2200,2300

c   eout > ein - next combined bin is ein
 2100 continue
      ecmb(icmb)=zf*ein(iin)
c     type(icmb)=1
      type_last=1
      lastin=iin
      indexin(icmb)=lastin
      indexout(icmb)=iout
      icmb=icmb+1
      iin=iin+1
      goto 2010

c   eout = ein - next combined bin is either - advance both
 2200 continue
      ecmb(icmb)=zf*ein(iin)
c     type(icmb)=1
      if (type_last .eq. 1) zstart(iout)=icmb
      type_last=2
      lastin=iin
      indexin(icmb)=lastin
      indexout(icmb)=iout
      icmb=icmb+1
      iin=iin+1
      iout=iout+1
      if (iout .gt. istopout) goto 3000
      goto 2010

c   ein > eout - next combined bin is eout
 2300 continue
      ecmb(icmb)=eout(iout)
      if (type_last .eq. 1) zstart(iout)=icmb
c     type(icmb)=2
      type_last=2
      indexin(icmb)=lastin
      indexout(icmb)=iout
      icmb=icmb+1
      iout=iout+1
      if (iout .gt. istopout) goto 3000
      goto 2010

 3000 continue
      numcmbins=icmb-2
      ecmb(icmb+1)=eout(iout+1) 
c   now calculate the weighting factors for the endpoints
      do icmb=1,numcmbins
         call wghts(zf*ein(indexin(icmb)),
     $        ecmb(icmb),
     $        ecmb(icmb+1),
     $        zf*ein(indexin(icmb)+1),
     $        wl(icmb),wr(icmb))
      enddo
      return
      end

      subroutine wghts(e1,el,er,e2,wl,wr)
c   calculates weights to multiply continuum samples (at e1 and e2)
c    in order to determine area under continuum between el and er

      real e1,el,er,e2,wl,wr

*      wr=(0.5/(e2-e1))*(er**2-2.0*e1*(er-el)-el**2)
*      wl=(er-el)-wr
*        Weights for exponential interpolation.
      wr=(er-e1)/(e2-e1)
      wl=(el-e1)/(e2-e1)
      return
      end
* ======================================================================
* NIST Guide to Available Math Software.
* Fullsource for module R1MACH from package BLAS.
* Retrieved from NETLIB on Tue Dec 13 08:57:38 1994.
* ======================================================================
      REAL FUNCTION R1MACH(I)
C
C  SINGLE-PRECISION MACHINE CONSTANTS
C
C  R1MACH(1) = B**(EMIN-1), THE SMALLEST POSITIVE MAGNITUDE.
C
C  R1MACH(2) = B**EMAX*(1 - B**(-T)), THE LARGEST MAGNITUDE.
C
C  R1MACH(3) = B**(-T), THE SMALLEST RELATIVE SPACING.
C
C  R1MACH(4) = B**(1-T), THE LARGEST RELATIVE SPACING.
C
C  R1MACH(5) = LOG10(B)
C
C  TO ALTER THIS FUNCTION FOR A PARTICULAR ENVIRONMENT,
C  THE DESIRED SET OF DATA STATEMENTS SHOULD BE ACTIVATED BY
C  REMOVING THE C FROM COLUMN 1.
C
C  FOR IEEE-ARITHMETIC MACHINES (BINARY STANDARD), THE FIRST
C  SET OF CONSTANTS BELOW SHOULD BE APPROPRIATE.
C
C  WHERE POSSIBLE, DECIMAL, OCTAL OR HEXADECIMAL CONSTANTS ARE USED
C  TO SPECIFY THE CONSTANTS EXACTLY.  SOMETIMES THIS REQUIRES USING
C  EQUIVALENT INTEGER ARRAYS.  IF YOUR COMPILER USES HALF-WORD
C  INTEGERS BY DEFAULT (SOMETIMES CALLED INTEGER*2), YOU MAY NEED TO
C  CHANGE INTEGER TO INTEGER*4 OR OTHERWISE INSTRUCT YOUR COMPILER
C  TO USE FULL-WORD INTEGERS IN THE NEXT 5 DECLARATIONS.
C
C  COMMENTS JUST BEFORE THE END STATEMENT (LINES STARTING WITH *)
C  GIVE C SOURCE FOR R1MACH.
C
      INTEGER SMALL(2)
      INTEGER LARGE(2)
      INTEGER RIGHT(2)
      INTEGER DIVER(2)
      INTEGER LOG10(2)
      INTEGER SC
*        Define i (february 1995 - kjb)
      integer i
C/6S
C/7S
      SAVE SMALL, LARGE, RIGHT, DIVER, LOG10, SC
C/
      REAL RMACH(5)
C
      EQUIVALENCE (RMACH(1),SMALL(1))
      EQUIVALENCE (RMACH(2),LARGE(1))
      EQUIVALENCE (RMACH(3),RIGHT(1))
      EQUIVALENCE (RMACH(4),DIVER(1))
      EQUIVALENCE (RMACH(5),LOG10(1))
C
C     MACHINE CONSTANTS FOR IEEE ARITHMETIC MACHINES, SUCH AS THE AT&T
C     3B SERIES, MOTOROLA 68000 BASED MACHINES (E.G. SUN 3 AND AT&T
C     PC 7300), AND 8087 BASED MICROS (E.G. IBM PC AND AT&T 6300).
C
      DATA SMALL(1) /     8388608 /
      DATA LARGE(1) /  2139095039 /
      DATA RIGHT(1) /   864026624 /
      DATA DIVER(1) /   872415232 /
      DATA LOG10(1) /  1050288283 /, SC/987/
C
C     MACHINE CONSTANTS FOR AMDAHL MACHINES.
C
C      DATA SMALL(1) /    1048576 /
C      DATA LARGE(1) / 2147483647 /
C      DATA RIGHT(1) /  990904320 /
C      DATA DIVER(1) / 1007681536 /
C      DATA LOG10(1) / 1091781651 /, SC/987/
C
C     MACHINE CONSTANTS FOR THE BURROUGHS 1700 SYSTEM.
C
C      DATA RMACH(1) / Z400800000 /
C      DATA RMACH(2) / Z5FFFFFFFF /
C      DATA RMACH(3) / Z4E9800000 /
C      DATA RMACH(4) / Z4EA800000 /
C      DATA RMACH(5) / Z500E730E8 /, SC/987/
C
C     MACHINE CONSTANTS FOR THE BURROUGHS 5700/6700/7700 SYSTEMS.
C
C      DATA RMACH(1) / O1771000000000000 /
C      DATA RMACH(2) / O0777777777777777 /
C      DATA RMACH(3) / O1311000000000000 /
C      DATA RMACH(4) / O1301000000000000 /
C      DATA RMACH(5) / O1157163034761675 /, SC/987/
C
C     MACHINE CONSTANTS FOR FTN4 ON THE CDC 6000/7000 SERIES.
C
C      DATA RMACH(1) / 00564000000000000000B /
C      DATA RMACH(2) / 37767777777777777776B /
C      DATA RMACH(3) / 16414000000000000000B /
C      DATA RMACH(4) / 16424000000000000000B /
C      DATA RMACH(5) / 17164642023241175720B /, SC/987/
C
C     MACHINE CONSTANTS FOR FTN5 ON THE CDC 6000/7000 SERIES.
C
C      DATA RMACH(1) / O"00564000000000000000" /
C      DATA RMACH(2) / O"37767777777777777776" /
C      DATA RMACH(3) / O"16414000000000000000" /
C      DATA RMACH(4) / O"16424000000000000000" /
C      DATA RMACH(5) / O"17164642023241175720" /, SC/987/
C
C     MACHINE CONSTANTS FOR CONVEX C-1.
C
C      DATA RMACH(1) / '00800000'X /
C      DATA RMACH(2) / '7FFFFFFF'X /
C      DATA RMACH(3) / '34800000'X /
C      DATA RMACH(4) / '35000000'X /
C      DATA RMACH(5) / '3F9A209B'X /, SC/987/
C
C     MACHINE CONSTANTS FOR THE CRAY 1, XMP, 2, AND 3.
C
C      DATA RMACH(1) / 200034000000000000000B /
C      DATA RMACH(2) / 577767777777777777776B /
C      DATA RMACH(3) / 377224000000000000000B /
C      DATA RMACH(4) / 377234000000000000000B /
C      DATA RMACH(5) / 377774642023241175720B /, SC/987/
C
C     MACHINE CONSTANTS FOR THE DATA GENERAL ECLIPSE S/200.
C
C     NOTE - IT MAY BE APPROPRIATE TO INCLUDE THE FOLLOWING LINE -
C     STATIC RMACH(5)
C
C      DATA SMALL/20K,0/,LARGE/77777K,177777K/
C      DATA RIGHT/35420K,0/,DIVER/36020K,0/
C      DATA LOG10/40423K,42023K/, SC/987/
C
C     MACHINE CONSTANTS FOR THE HARRIS SLASH 6 AND SLASH 7.
C
C      DATA SMALL(1),SMALL(2) / '20000000, '00000201 /
C      DATA LARGE(1),LARGE(2) / '37777777, '00000177 /
C      DATA RIGHT(1),RIGHT(2) / '20000000, '00000352 /
C      DATA DIVER(1),DIVER(2) / '20000000, '00000353 /
C      DATA LOG10(1),LOG10(2) / '23210115, '00000377 /, SC/987/
C
C     MACHINE CONSTANTS FOR THE HONEYWELL DPS 8/70 SERIES.
C
C      DATA RMACH(1) / O402400000000 /
C      DATA RMACH(2) / O376777777777 /
C      DATA RMACH(3) / O714400000000 /
C      DATA RMACH(4) / O716400000000 /
C      DATA RMACH(5) / O776464202324 /, SC/987/
C
C     MACHINE CONSTANTS FOR THE IBM 360/370 SERIES,
C     THE XEROX SIGMA 5/7/9 AND THE SEL SYSTEMS 85/86.
C
C      DATA RMACH(1) / Z00100000 /
C      DATA RMACH(2) / Z7FFFFFFF /
C      DATA RMACH(3) / Z3B100000 /
C      DATA RMACH(4) / Z3C100000 /
C      DATA RMACH(5) / Z41134413 /, SC/987/
C
C     MACHINE CONSTANTS FOR THE INTERDATA 8/32
C     WITH THE UNIX SYSTEM FORTRAN 77 COMPILER.
C
C     FOR THE INTERDATA FORTRAN VII COMPILER REPLACE
C     THE Z'S SPECIFYING HEX CONSTANTS WITH Y'S.
C
C      DATA RMACH(1) / Z'00100000' /
C      DATA RMACH(2) / Z'7EFFFFFF' /
C      DATA RMACH(3) / Z'3B100000' /
C      DATA RMACH(4) / Z'3C100000' /
C      DATA RMACH(5) / Z'41134413' /, SC/987/
C
C     MACHINE CONSTANTS FOR THE PDP-10 (KA OR KI PROCESSOR).
C
C      DATA RMACH(1) / "000400000000 /
C      DATA RMACH(2) / "377777777777 /
C      DATA RMACH(3) / "146400000000 /
C      DATA RMACH(4) / "147400000000 /
C      DATA RMACH(5) / "177464202324 /, SC/987/
C
C     MACHINE CONSTANTS FOR PDP-11 FORTRANS SUPPORTING
C     32-BIT INTEGERS (EXPRESSED IN INTEGER AND OCTAL).
C
C      DATA SMALL(1) /    8388608 /
C      DATA LARGE(1) / 2147483647 /
C      DATA RIGHT(1) /  880803840 /
C      DATA DIVER(1) /  889192448 /
C      DATA LOG10(1) / 1067065499 /, SC/987/
C
C      DATA RMACH(1) / O00040000000 /
C      DATA RMACH(2) / O17777777777 /
C      DATA RMACH(3) / O06440000000 /
C      DATA RMACH(4) / O06500000000 /
C      DATA RMACH(5) / O07746420233 /, SC/987/
C
C     MACHINE CONSTANTS FOR PDP-11 FORTRANS SUPPORTING
C     16-BIT INTEGERS  (EXPRESSED IN INTEGER AND OCTAL).
C
C      DATA SMALL(1),SMALL(2) /   128,     0 /
C      DATA LARGE(1),LARGE(2) / 32767,    -1 /
C      DATA RIGHT(1),RIGHT(2) / 13440,     0 /
C      DATA DIVER(1),DIVER(2) / 13568,     0 /
C      DATA LOG10(1),LOG10(2) / 16282,  8347 /, SC/987/
C
C      DATA SMALL(1),SMALL(2) / O000200, O000000 /
C      DATA LARGE(1),LARGE(2) / O077777, O177777 /
C      DATA RIGHT(1),RIGHT(2) / O032200, O000000 /
C      DATA DIVER(1),DIVER(2) / O032400, O000000 /
C      DATA LOG10(1),LOG10(2) / O037632, O020233 /, SC/987/
C
C     MACHINE CONSTANTS FOR THE SEQUENT BALANCE 8000.
C
C      DATA SMALL(1) / $00800000 /
C      DATA LARGE(1) / $7F7FFFFF /
C      DATA RIGHT(1) / $33800000 /
C      DATA DIVER(1) / $34000000 /
C      DATA LOG10(1) / $3E9A209B /, SC/987/
C
C     MACHINE CONSTANTS FOR THE UNIVAC 1100 SERIES.
C
C      DATA RMACH(1) / O000400000000 /
C      DATA RMACH(2) / O377777777777 /
C      DATA RMACH(3) / O146400000000 /
C      DATA RMACH(4) / O147400000000 /
C      DATA RMACH(5) / O177464202324 /, SC/987/
C
C     MACHINE CONSTANTS FOR THE VAX UNIX F77 COMPILER.
C
C      DATA SMALL(1) /       128 /
C      DATA LARGE(1) /    -32769 /
C      DATA RIGHT(1) /     13440 /
C      DATA DIVER(1) /     13568 /
C      DATA LOG10(1) / 547045274 /, SC/987/
C
C     MACHINE CONSTANTS FOR THE VAX-11 WITH
C     FORTRAN IV-PLUS COMPILER.
C
C      DATA RMACH(1) / Z00000080 /
C      DATA RMACH(2) / ZFFFF7FFF /
C      DATA RMACH(3) / Z00003480 /
C      DATA RMACH(4) / Z00003500 /
C      DATA RMACH(5) / Z209B3F9A /, SC/987/
C
C     MACHINE CONSTANTS FOR VAX/VMS VERSION 2.2.
C
C      DATA RMACH(1) /       '80'X /
C      DATA RMACH(2) / 'FFFF7FFF'X /
C      DATA RMACH(3) /     '3480'X /
C      DATA RMACH(4) /     '3500'X /
C      DATA RMACH(5) / '209B3F9A'X /, SC/987/
C
C  ***  ISSUE STOP 777 IF ALL DATA STATEMENTS ARE COMMENTED...
      IF (SC .NE. 987) THEN
*        *** CHECK FOR AUTODOUBLE ***
         SMALL(2) = 0
         RMACH(1) = 1E13
         IF (SMALL(2) .NE. 0) THEN
*           *** AUTODOUBLED ***
            IF (      SMALL(1) .EQ. 1117925532
     *          .AND. SMALL(2) .EQ. -448790528) THEN
*              *** IEEE BIG ENDIAN ***
               SMALL(1) = 1048576
               SMALL(2) = 0
               LARGE(1) = 2146435071
               LARGE(2) = -1
               RIGHT(1) = 1017118720
               RIGHT(2) = 0
               DIVER(1) = 1018167296
               DIVER(2) = 0
               LOG10(1) = 1070810131
               LOG10(2) = 1352628735
            ELSE IF ( SMALL(2) .EQ. 1117925532
     *          .AND. SMALL(1) .EQ. -448790528) THEN
*              *** IEEE LITTLE ENDIAN ***
               SMALL(2) = 1048576
               SMALL(1) = 0
               LARGE(2) = 2146435071
               LARGE(1) = -1
               RIGHT(2) = 1017118720
               RIGHT(1) = 0
               DIVER(2) = 1018167296
               DIVER(1) = 0
               LOG10(2) = 1070810131
               LOG10(1) = 1352628735
            ELSE IF ( SMALL(1) .EQ. -2065213935
     *          .AND. SMALL(2) .EQ. 10752) THEN
*              *** VAX WITH D_FLOATING ***
               SMALL(1) = 128
               SMALL(2) = 0
               LARGE(1) = -32769
               LARGE(2) = -1
               RIGHT(1) = 9344
               RIGHT(2) = 0
               DIVER(1) = 9472
               DIVER(2) = 0
               LOG10(1) = 546979738
               LOG10(2) = -805796613
            ELSE IF ( SMALL(1) .EQ. 1267827943
     *          .AND. SMALL(2) .EQ. 704643072) THEN
*              *** IBM MAINFRAME ***
               SMALL(1) = 1048576
               SMALL(2) = 0
               LARGE(1) = 2147483647
               LARGE(2) = -1
               RIGHT(1) = 856686592
               RIGHT(2) = 0
               DIVER(1) = 873463808
               DIVER(2) = 0
               LOG10(1) = 1091781651
               LOG10(2) = 1352628735
            ELSE
               WRITE(*,9010)
               STOP 777
               END IF
         ELSE
            RMACH(1) = 1234567.
            IF (SMALL(1) .EQ. 1234613304) THEN
*              *** IEEE ***
               SMALL(1) = 8388608
               LARGE(1) = 2139095039
               RIGHT(1) = 864026624
               DIVER(1) = 872415232
               LOG10(1) = 1050288283
            ELSE IF (SMALL(1) .EQ. -1271379306) THEN
*              *** VAX ***
               SMALL(1) = 128
               LARGE(1) = -32769
               RIGHT(1) = 13440
               DIVER(1) = 13568
               LOG10(1) = 547045274
            ELSE IF (SMALL(1) .EQ. 1175639687) THEN
*              *** IBM ***
               SMALL(1) = 1048576
               LARGE(1) = 2147483647
               RIGHT(1) = 990904320
               DIVER(1) = 1007681536
               LOG10(1) = 1091781651
            ELSE
               WRITE(*,9020)
               STOP 777
               END IF
            END IF
         SC = 987
         END IF
C
C  ***  ISSUE STOP 776 IF ALL DATA STATEMENTS ARE OBVIOUSLY WRONG...
      IF (RMACH(4) .GE. 1.0) STOP 776
*C/6S
*C     IF (I .LT. 1  .OR.  I .GT. 5)
*C    1   CALL SETERR(24HR1MACH - I OUT OF BOUNDS,24,1,2)
*C/7S
*      IF (I .LT. 1  .OR.  I .GT. 5)
*     1   CALL SETERR('R1MACH - I OUT OF BOUNDS',24,1,2)
*C/
C
      IF (I .LT. 1 .OR. I .GT. 5) THEN
         WRITE(*,*) 'R1MACH(I): I =',I,' is out of bounds.'
         STOP
         END IF
      R1MACH = RMACH(I)
      RETURN
 9010 FORMAT(/42H Adjust autodoubled R1MACH by getting data/
     *42H appropriate for your machine from D1MACH.)
 9020 FORMAT(/46H Adjust R1MACH by uncommenting data statements/
     *30H appropriate for your machine.)
C
* /* C source for R1MACH -- remove the * in column 1 */
*#include <stdio.h>
*#include <float.h>
*#include <math.h>
*
*float r1mach_(long *i)
*{
*       switch(*i){
*         case 1: return FLT_MIN;
*         case 2: return FLT_MAX;
*         case 3: return FLT_EPSILON/FLT_RADIX;
*         case 4: return FLT_EPSILON;
*         case 5: return log10(FLT_RADIX);
*         }
*
*       fprintf(stderr, "invalid argument: r1mach(%ld)\n", *i);
*       exit(1);
*       return 0; /* for compilers that complain of missing return values */
*       }
      END
