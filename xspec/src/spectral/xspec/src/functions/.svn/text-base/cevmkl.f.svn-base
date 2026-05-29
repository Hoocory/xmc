
      SUBROUTINE cevmkl(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(19), photar(ne), photer(ne)

c
c XSPEC model subroutine to calculate Continous Emission
c Measure of the form :
c   Q(T) = Norm*(T/Tmax)^alpha  
c See, for example, Schmitt et al. ApJ 365, 704 (1990), 
c but note that this program yields Schmitt's alpha - 1.0.
c
c This program calls 'vmeka' thus allowing one to vary the elemental
c abundances.
c 
c Parameters:
c    param(1) = slope of CEM, alpha
c    param(2) = maximum temperature, tmax
c    param(3) = nH (cm^-3)  Fixed at 1 for most applications
c    param(4) = He abundance
c    param(5) = C   "
c    param(6) = N   "
c    param(7) = O   "
c    param(8) = Ne  "
c    param(9) = Na  "
c    param(10)= Mg  "
c    param(11)= Al  "
c    param(12)= Si  "
c    param(13)= S   "
c    param(14)= Ar  "
c    param(15)= Ca  "
c    param(16)= Fe  "
c    param(17)= Ni  " 
c    param(18) = redshift used in the Mewe-Kaastra plasma model
c    param(19) = switch(0=calculate MEKAL model, 1=interpolate MEKAL model)
c
c K. P. Singh    April 22, 1994
c
c Disclaimer: Any resemblance to a real program is purely
c             coincidental
c
c
c Declare variables:

      INCLUDE '../../inc/xspec.inc'

      INTEGER itarr, idem


      REAL alpha, tmax, logtemp, k, max

      INTEGER switch, i, nt, ntsave, ierr

      CHARACTER contxt*127

      SAVE itarr, idem, ntsave

      DATA ntsave/-1/

      ierr = 0

c Initialize values:

      k = 8.6171e-8
      alpha = param(1)
      tmax = param(2)
      max = log10(tmax/k)
      nt = (max - 5.5)*10 + 1


      IF ( nt .NE. ntsave ) THEN
         CALL udmget(nt, 6, itarr, ierr)
         contxt = 'Failed to get memory for tarr'
         IF ( ierr .NE. 0 ) GOTO 999
         CALL udmget(nt, 6, idem, ierr)
         contxt = 'Failed to get memory for dem'
         IF ( ierr .NE. 0 ) GOTO 999
         ntsave = nt
      ENDIF

c Integrate contributions in form:
c    f = (sum over i) Wi * Fi * logdeltT
c where
c   Wi= (Ti/Tmax)^alpha and Fi is F(Ti) from meka:
c
c it is important to do this in uniform Log(T) steps.
c
c I am shuffling the definitions of Fi and photar
c temporarily for ease.
c
c Note: Doing the stepping from logT=log(Tmax) in nt 0.1 steps.
c       This suggestion from Chris Done to ensure that changing
c       Tmax by less than 0.1 gives a change in chi-squared.

      DO i = nt, 1, -1

         logtemp = max - 0.1*(i-1)

         MEMR(itarr+i-1)=(10**logtemp)*k
         MEMR(idem+i-1) = ((MEMR(itarr+i-1)/tmax)**alpha) * 0.1

      ENDDO

      switch = NINT(param(19))

      CALL sumdem(2, switch, ear, ne, param(4), param(3), param(18),
     &            nt, MEMR(itarr), MEMR(idem), ifl, photar, ierr)


 999  CONTINUE
      IF ( ierr .NE. 0 ) THEN
         CALL xwrite(contxt, 10)
      ENDIF

      return
      end 



