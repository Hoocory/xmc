
c ------------------------------------------------------------------- c
c       warm absorber

	subroutine xsabsori(ear,ne,param,ifl, photar, photer)

        INTEGER ne, ifl
        REAL    ear(0:ne), param(*), photar(ne), photer(ne)
        
c
c     PARAMETERS
c		1 	gamma - photon index of power spectrum
c               2       nh - Hydrogen column of the absorper in units of 10^22
c		3	temp  - absorber temperature in K
c		4  	xi    - absorber ionization state = L/nR^2
c               5       z     - redshift
c               6       ab0   - iron abundance relative to the 
c                               solar iron abundance
c	algorithm:
c		a(x) = a(x)*exp(-Nh*sigma(x))
c
	integer*4   n,nl
	real        gamma,nh,temp,xi,z_red,ab0
	real        warmaby,spectrg
        real        xh,xl,sph,spl,ah,al
	logical     firstflag

c	set up constants
	gamma=param(1)
        nh=param(2)
        temp=param(3)
        xi=param(4)
        z_red=param(5)
        ab0=log10(param(6))

c	set that this is the first call of warmab
	firstflag=.true.

c  calculate the absorpted spectrum at all grid enegies

c  set the first low bin value
        xl=ear(0)/511.*(1+z_red)
        al=exp(-nh*warmaby(xl,gamma,temp,xi,0.,ab0,firstflag,.true.))
        spl=spectrg(gamma,xl*511.)

	do n=1,ne,1
c  limits for absorption significance
           if((xl.gt..019).and.(al.gt..998))then
              goto 10
           else
c  derredened high bin border
              xh=ear(n)/511.*(1+z_red)
c  power law spectrum at high bin border
              sph=spectrg(gamma,xh*511.)
c  absorption at high bin border
              ah=exp(-nh*warmaby(xh,gamma,temp,xi,0.,ab0,firstflag,
     &                           .true.))
c  multiplicative binned model 
              photar(n)=(sph*ah+spl*al)/(sph+spl)
c  set low bin value
              xl=xh
              al=ah
              spl=sph
           endif
	enddo
 10     nl=n
        do n=nl,ne,1
           photar(n)=1.
        enddo

	return
	end 

c ------------------------------------------------------------------- c

c	calculates the form of the input photon spectrum - power law
	function  spectrg(gamma,x0)

	real      x0,gamma,spectrg

	spectrg=x0**(-gamma)

	return
	end

c ------------------------------------------------------------------- c

**==warmaby.spg  processed by SPAG 4.50J  at 11:24 on 27 Feb 1996

c -------------------------------------------------------------------

      FUNCTION WARMABY(X0,Gamma,Temp,Xi,Ab_,Ab0,Firstflag,qHHe)

      REAL WARMABY , X0 , Gamma , Temp , Xi , Ab_ , Ab0
      LOGICAL Firstflag, qHHe

      INCLUDE '../../inc/xspec.inc'

      REAL clcwrm2
      REAL aw(20), abo(20), e(800)
      INTEGER z(20), iab0, imax
      INTEGER isigma, iion, iint, iarec, inum, iratio, ierr
      CHARACTER*72 contxt

C Common block is used to share memory between WARMABY and WARMABJ
C called by XSPEXRIV

      COMMON /aprmdt/ isigma, iion, z, aw, abo, e, iab0, imax

      SAVE iint, iarec, inum, iratio

      DATA iint, iarec, inum, iratio /4*-1/

      ierr = 0

C Get the memory for the arrays required by CLCWRM2

      IF ( isigma .EQ. -1 ) THEN
         CALL udmget(20*30*800, 6, isigma, ierr)
         contxt = 'Failed to get memory for sigma array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF
      IF ( iion .EQ. -1 ) THEN
         CALL udmget(20*30*10, 6, iion, ierr)
         contxt = 'Failed to get memory for iion array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF
      IF ( iint .EQ. -1 ) THEN
         CALL udmget(20*30, 6, iint, ierr)
         contxt = 'Failed to get memory for iint array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF
      IF ( iarec .EQ. -1 ) THEN
         CALL udmget(20*30, 6, iarec, ierr)
         contxt = 'Failed to get memory for arec array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF
      IF ( inum .EQ. -1 ) THEN
         CALL udmget(20*30, 7, inum, ierr)
         contxt = 'Failed to get memory for num array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF
      IF ( iratio .EQ. -1 ) THEN
         CALL udmget(20*30, 7, iratio, ierr)
         contxt = 'Failed to get memory for ratio array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF

C Call the routine to do the calculation

      WARMABY = CLCWRM2(X0,Gamma,Temp,Xi,Ab_,Ab0,Firstflag,qHHe,
     &                  MEMR(isigma),MEMR(iion),MEMR(iint),MEMR(iarec),
     &                  MEMD(inum),MEMD(iratio),z,aw,abo,e,iab0,
     &                  imax)

 999  CONTINUE
      IF ( ierr .NE. 0 ) THEN
         CALL xwrite(contxt, 10)
         WARMABY = 0.
      ENDIF

      RETURN
      END
 
c -------------------------------------------------------------------
 
      FUNCTION CLCWRM2(X0,Gamma,Temp,Xi,Ab_,Ab0,Firstflag,qHHe,sigma,
     &                 ion,int,arec,num,ratio,z,aw,abo,e,iab0,imax)

c 	calculate cross-sections using Daltabuit and Cox, use cosmic
c       abundances, and radiative recombination rates from
c       Aldrovandi and Pequignot 1973 and explicit formula
c       for recombination to hydrogenlike atoms
c       result in units of 10^-22
      IMPLICIT NONE
      REAL CLCWRM2 , X0 , Gamma , Temp , Xi , Ab_ , Ab0
      REAL t4 , z2 , e1 , e2 , re , rp , ab_d
      REAL aw(20) , abo(20) , ab(20) , ion(20,30,*) , y
      REAL int(20,*) , arec(20,*)
      REAL denom , xp , sigmaeff , e(800) , sigma(20,30,*)
      REAL*8 num(20,*) , sum , ratio(20,*) , mult , mul(30) , xil
      INTEGER z(20) , i , j , imax , n , k , iab0
      CHARACTER*4 fgsolr0
      LOGICAL Firstflag, qHHe

      REAL fgabnd, spectrg
      CHARACTER fgsolr*4, el_name*2
      EXTERNAL fgsolr, el_name, fgabnd, spectrg
c
      DATA fgsolr0/'    '/
      SAVE ab , fgsolr0

C If necessary load the arrays from the iond_mm.dat and mansig.dat
C files

      CALL ldapmr(z, aw, abo, ion, sigma, e, iab0, imax)

C initialize other arrays
 
      if((fgsolr().ne.fgsolr0).or.firstflag)then
         fgsolr0=fgsolr()
         do i=1,imax
            abo(i)=fgabnd(el_name(z(i)))
         enddo
c  insert external iron abundance (ab0)
         ab_d = 10.**Ab_
         DO 100 i = 1 , imax
            IF ( z(i).GT.2 ) THEN
               ab(i) = abo(i)*ab_d
            ELSE
               IF ( qHHe ) THEN
                  ab(i) = abo(i)
               ELSE
                  ab(i) = 0.
               ENDIF
            ENDIF
 100     CONTINUE
         IF ( iab0.GT.0 ) ab(iab0) = ab(iab0)*10.**Ab0
      endif

       IF ( Firstflag ) THEN
         IF ( Xi.GT.1.E-20 ) THEN
c  normalized temperature
            t4 = Temp*.0001
c  calculate recombination coefficients - radiative and dielectric
c  from Aldrovandi+Pequignot 1973 Astro, astrophys 25 137
            DO 120 i = 1 , imax , 1
               DO 110 j = 1 , z(i) - 1 , 1
                  e1 = EXP(-ion(i,j,5)/t4)
                  e2 = EXP(-ion(i,j,7)/t4)
                  arec(i,j) = ion(i,j,2)*(t4**(-ion(i,j,3)))
     &                        + ion(i,j,4)*(t4**(-1.5))
     &                        *e1*(1.+ion(i,j,6)*e2)
 110           CONTINUE
c  do radiative recomb to hydrogenic ion NB assumed gaunt factor=1
c  from Gould+Thakur 1970 ann phys 61 351.
               z2 = z(i)**2
               y = 15.8*z2/t4
               arec(i,z(i)) = 1.033E-3*z2*(1.735+LOG(y)+1/(6.*y))
     &                        /SQRT(t4)
 120        CONTINUE
c  first normalise photon spectrum
            denom = 0.
            DO 140 k = 1 , 720 , 1
               denom = denom + e(k)*spectrg(Gamma,e(k))*(e(k+1)-e(k))
 140        CONTINUE
            denom = 1/denom
c  calculate the photoionization integrals and population balance
            DO 160 i = 1 , imax , 1
               DO 150 j = 1 , z(i) , 1
                  int(i,j) = 0.0
c  do integral in log10 (eV) from lowest energy
c  to the maximum energy- use same energy grid
c  as the cross-sections are defined on
                  DO 145 k = 1 , 720 , 1
                     int(i,j) = int(i,j) + sigma(i,j,k)*
     &                          spectrg(Gamma,e(k))*(e(k+1)-e(k))
 145              CONTINUE
                  int(i,j) = int(i,j)*denom
c  const=7.958d-2/2.43d+4
                  ratio(i,j) = DLOG(3.2749D-6*int(i,j)/arec(i,j))
 150           CONTINUE
 160        CONTINUE
c  calculate population numbers
c  set sum=1 as the sum=1+A21+A32A21+....
c  complicated because floating range limit
            DO 220 i = 1 , imax , 1
               xil = DLOG(DBLE(Xi))
               mult = 0.D0
               DO 170 j = z(i) , 1 , -1
                  mul(j) = 0.D0
                  DO 165 n = j , 1 , -1
                     mul(j) = mul(j) + ratio(i,n)
 165              CONTINUE
                  mul(j) = mul(j) + j*xil
                  IF ( mul(j).GT.mult ) mult = mul(j)
 170           CONTINUE
               DO 180 j = z(i) , 1 , -1
                  mul(j) = mul(j) - mult
 180           CONTINUE
               sum = 0.D0
               DO 190 j = z(i) , 1 , -1
                  sum = sum + DEXP(mul(j))
 190           CONTINUE
               sum = sum + DEXP(-mult)
               num(i,1) = -mult - DLOG(sum)
               DO 200 j = 2 , z(i) + 1 , 1
                  num(i,j) = num(i,j-1) + ratio(i,j-1) + xil
 200           CONTINUE
               DO 210 j = 1 , z(i) + 1 , 1
                  num(i,j) = DEXP(num(i,j))
 210           CONTINUE
 220        CONTINUE
         ELSE
            DO 240 i = 1 , imax , 1
               num(i,1) = 1.
               DO 230 j = 2 , z(i) + 1 , 1
                  num(i,j) = 0.
 230           CONTINUE
 240        CONTINUE
         ENDIF
         Firstflag = .FALSE.
      ENDIF
c ------------------------------------------------------------------- c
 
      xp = X0*5.11E5
      sigmaeff = 0.
      IF ( xp.LT.e(721) ) THEN
c  pick closest energy bin
         k = 1
         DO WHILE ( e(k).LT.xp )
            k = k + 1
         ENDDO
         re = (xp-e(k-1))/(e(k)-e(k-1))
         DO 300 i = 1 , imax , 1
            DO 260 j = 1 , z(i) , 1
               sigmaeff = sigmaeff + SNGL(num(i,j))*ab(i)
     &                    *(sigma(i,j,k-1)
     &                    +re*(sigma(i,j,k)-sigma(i,j,k-1)))
 260        CONTINUE
 300     CONTINUE
      ELSE
         re = (xp/e(721))**(-3)
         DO 350 i = 1 , imax , 1
            rp = ab(i)*re
            DO 320 j = 1 , z(i) , 1
               sigmaeff = sigmaeff + SNGL(num(i,j))*sigma(i,j,721)*rp
 320        CONTINUE
 350     CONTINUE
      ENDIF
      sigmaeff = sigmaeff*6.6E-5
 
      CLCWRM2 = sigmaeff
 
      RETURN
      END
 
