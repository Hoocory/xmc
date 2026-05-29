      SUBROUTINE xslaor (ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(5), photar(ne), photer(ne)

c  This subroutine calculates line profiles from an accretion disk around
c  a Kerr BH.

c  Parameters :
c     1:    Rest frame energy of line
c     2:    Power-law dependence of emission
c     3:    Inner radius of disk (in gravl radii)  >= 1.235
c     4:    Outer radius of disk (in gravl radii)  =< 400
c     5:    Inclination angle of disk (degrees, 0=face on)

c  The transfer function is read from the file ari.bin
c  The Radii are in the range 1.23 to 400, inclinations are from 0 to 1.
c  There are 31 tabulated inclinations in steps of 0.033 from 0 to 1.

c  kaa 1/17/95 modified to use FITS file.
C  kaa 9/6/96  added dynamic memory

c  Tabulated data:
c     nrad         Number of radii
c     nteta        Number of inclinations
c     NENRGY       Number of energies
c     radpt        Radii (in gravl radii)
c     inclpt       cos(inclination)
c     ebin         Energies (units of rest energy of line)
c     trspt        Transfer function

      INCLUDE '../../inc/xspec.inc'

      INTEGER nrad, irad, nteta, iincl, nenrgy, iebin, iefil
      INTEGER ibin, itrs, istart, iend, ifstart, ifend


      INTEGER ilun, ier, index, lenn, nesave

      LOGICAL qfirst, qanyf

      CHARACTER*255 wrtstr, contxt, ctemp, laorfl
      CHARACTER comment*60

      INTEGER lenact
      CHARACTER fgdatd*128, trfnam*255
      EXTERNAL lenact, fgdatd, trfnam

      SAVE nrad, irad, nteta, iincl, nenrgy, iebin, iefil
      SAVE ibin, itrs, istart, iend, ifstart, ifend, nesave
      SAVE qfirst

      DATA qfirst/.TRUE./

      ier = 0

c If the first time round then read in the data 

      IF ( qfirst ) THEN

         CALL getlun(ilun)
         laorfl = fgdatd()
         lenn = lenact(laorfl)
         laorfl = laorfl(1:lenn)//'ari.mod'
         CALL xsftop(ilun, laorfl, 0, index, ier)
         ctemp = trfnam(laorfl)
         WRITE(contxt, '(a,a)') 'Failed to open ', 
     &                          ctemp(:lenact(ctemp))
         IF ( ier .NE. 0 ) GOTO 999

C Go to the second extension to get the radii

         CALL ftmahd(ilun, 2, index, ier)

         CALL ftgkyj(ilun, 'NAXIS2', nrad, comment, ier)
         contxt = ' Failed to get size of RADIUS data'
         IF ( ier .NE. 0 ) GOTO 999

         irad = -1
         CALL udmget(nrad, 6, irad, ier)
         contxt = ' Failed to get memory for RADIUS data'
         IF ( ier .NE. 0 ) GOTO 999

         CALL ftgcve(ilun, 1, 1, 1, nrad, 0., MEMR(irad), qanyf, ier)
         contxt = ' Failed to read RADIUS data'
         IF ( ier .NE. 0 ) GOTO 999

C Go to the third extension to get the angles

         CALL ftmahd(ilun, 3, index, ier)

         CALL ftgkyj(ilun, 'NAXIS2', nteta, comment, ier)
         contxt = ' Failed to get size of ANGLE data'
         IF ( ier .NE. 0 ) GOTO 999

         iincl = -1
         CALL udmget(nteta, 6, iincl, ier)
         contxt = ' Failed to get memory for ANGLE data'
         IF ( ier .NE. 0 ) GOTO 999

         CALL ftgcve(ilun, 1, 1, 1, nteta, 0., MEMR(iincl), qanyf, ier)
         contxt = ' Failed to read ANGLE data'
         IF ( ier .NE. 0 ) GOTO 999

C Go to the fourth extension to get the energies

         CALL ftmahd(ilun, 4, index, ier)

         CALL ftgkyj(ilun, 'NAXIS2', nenrgy, comment, ier)
         contxt = ' Failed to get size of ENERGY data'
         IF ( ier .NE. 0 ) GOTO 999

         iebin = -1
         CALL udmget(nenrgy, 6, iebin, ier)
         contxt = ' Failed to get memory for ENERGY data'
         IF ( ier .NE. 0 ) GOTO 999

         CALL ftgcve(ilun, 1, 1, 1, nenrgy, 0., MEMR(iebin), qanyf, 
     &               ier)
         contxt = ' Failed to read ENERGY data'
         IF ( ier .NE. 0 ) GOTO 999

c Get the memory for the efilpt array

         iefil = -1
         CALL udmget((nenrgy+3), 6, iefil, ier)
         contxt = ' Failed to get memory for observed energy array'
         IF ( ier .NE. 0 ) GOTO 999

c Go to the fifth extension to read the transfer function

         CALL ftmahd(ilun, 5, index, ier)

         itrs = -1
         CALL udmget((nrad*nteta*nenrgy), 6, itrs, ier)
         contxt = ' Failed to get memory for transfer function data'
         IF ( ier .NE. 0 ) GOTO 999

         CALL ftgcve(ilun, 1, 1, 1, (nrad*nteta*nenrgy), 0., 
     &               MEMR(itrs), qanyf, ier)
         contxt = ' Failed to read transfer function'
         IF ( ier .NE. 0 ) GOTO 999

         CALL ftclos(ilun, ier)
         CALL frelun(ilun)

c  Get the memory for the bin array

         ibin = -1
         CALL udmget((nenrgy+2), 6, ibin, ier)
         contxt = ' Failed to get memory for total model spectrum'
         IF ( ier .NE. 0 ) GOTO 999

      ENDIF

c allocate or reallocate memory for inibin/erebin work arrays

      IF ( qfirst .OR. (ne .NE. nesave) ) THEN
         CALL udmget(ne, 6, istart, ier)
         contxt = 'Failed to get memory for xslaor work array'
         IF ( ier .NE. 0 ) GOTO 999
         CALL udmget(ne, 6, iend, ier)
         contxt = 'Failed to get memory for xslaor work array'
         IF ( ier .NE. 0 ) GOTO 999
         CALL udmget(ne, 6, ifstart, ier)
         contxt = 'Failed to get memory for xslaor work array'
         IF ( ier .NE. 0 ) GOTO 999
         CALL udmget(ne, 6, ifend, ier)
         contxt = 'Failed to get memory for xslaor work array'
         IF ( ier .NE. 0 ) GOTO 999
         nesave = ne
      ENDIF

C call the subroutine to do the actual calculation

      CALL laorsb(ear, ne, param, nenrgy, nrad, nteta, MEMR(iefil), 
     &            MEMR(iebin), MEMR(irad), MEMR(iincl), MEMR(itrs), 
     &            MEMR(ibin), MEMR(istart), MEMR(iend), MEMR(ifstart), 
     &            MEMR(ifend), photar)


     
      qfirst = .FALSE.

 999  CONTINUE

      IF ( ier .NE. 0 ) THEN
         CALL xwrite(contxt, 5)
         WRITE(wrtstr, '(a,i4,a)') 'FITSIO error = ', ier, ' in XSLAOR'
         CALL xwrite(wrtstr, 5)
         CALL ftclos(ilun, ier)
         CALL frelun(ilun)
      ENDIF

      RETURN
      END

C-------------------------------------------------------------------------

      SUBROUTINE laorsb(ear, ne, param, nenrgy, nrad, nteta, efil, 
     &                  ebin, rad, incl, trs, bin, start, end, fstart, 
     &                  fend, photar)


      INTEGER ne, nenrgy, nrad, nteta

      REAL param(5), ear(0:ne), photar(ne)
      REAL efil(0:*), ebin(*), rad(*), incl(*), trs(*), bin(*)
      REAL start(*), end(*), fstart(*), fend(*)

C Subroutine to do the actual calculation of the LAOR model
C Parameters :
C       ear      r           i: energies for output
C       ne       i           i: number of energies
C       param    r           i: model parameters
C       nenrgy   i           i: number of tabulated energies
C       nrad     i           i: number of tabulated radii
C       nteta    i           i: number of tabulated inclination angles
C       efil     r           i: energies on which model is calculated
C       ebin     r           i: tabulated energies (relative to line center)
C       rad      r           i: tabulated radii
C       incl     r           i: tabulated inclination angles
C       trs      r           i: tabulated transfer function
C       bin      r           w: workspace for accumulating model spectrum
C       start    r           w: workspace array used for rebinning
C       end      r           w: workspace array used for rebinning
C       fstart   r           w: workspace array used for rebinning
C       fend     r           w: workspace array used for rebinning
C       photar   r           r: final model spectrum

      REAL smo(3)
      REAL inclin, r, wlow, whgh, ems, spm, area

      INTEGER i, j, ioff, inclow, iro, iri, ismo


c Initialize the flux array and set the observed energies.
c Note the use of the high energy bin and the low energy
c bin to suppress error messages from the interpolation
c program.

      efil(0) = 0.
      efil(1) = (3*ebin(1)-ebin(2)) * param(1) / 2.
      DO i = 2, nenrgy
         efil(i) = (ebin(i-1)+ebin(i)) * param(1) / 2.
      ENDDO
      efil(nenrgy+1) = (3*ebin(nenrgy)-ebin(nenrgy-1)) * param(1) / 2.
      efil(nenrgy+2) = 1.e6
      DO i = 1, nenrgy+2
         bin(i) = 0.
      ENDDO

c  selecting the integer values of the radial bins which are at the inner and
c  outer disk boundary (according to inner and outer radii)

      iro=1
      iri=nrad

      DO i=1,nrad-1
         IF(param(4).LE.rad(i).AND.param(4).GT.rad(i+1)) iro=i
         IF(param(3).LE.rad(i).AND.param(3).GT.rad(i+1)) iri=i
      ENDDO


c Set the cos(inclination) variable.

      inclin = cos(param(5)*3.14159/180.)

c  find the tabulated inclinations above and below that requested
c  and the associated weights

      i = 1
      DO WHILE( inclin.GT.incl(i) .AND. i.LT.nteta )
         i = i + 1
      ENDDO
      inclow = i - 1
      wlow = (incl(inclow+1)-inclin)/(incl(inclow+1)-incl(inclow))
      whgh = (inclin-incl(inclow))/(incl(inclow+1)-incl(inclow))

c Summing the profiles of individual rings according according to a given
c weight function

      area=0.
      DO j=iro,iri
         r=rad(j)
         IF(j.EQ.iro) THEN
            r=(rad(iro)+rad(iro+1))/2.
            area=param(4)**2-r**2
         ELSE
            IF(j.EQ.iri) THEN
               r=(rad(iri-1)+rad(iri))/2.
               area=r**2-param(3)**2
            ELSE
               area=((rad(j-1)+rad(j))/2.)**2-
     &           ((rad(j)+rad(j+1))/2.)**2
            ENDIF
         ENDIF

c  ems-the radial weight function

         ems=area*r**(-param(2))

c  sum in the required transfer functions

         ioff = ((j-1)*nteta + inclow - 1)*nenrgy

         DO i=1,nenrgy
            bin(i+1) = bin(i+1) + wlow*trs(ioff+i)*ems
         ENDDO

         ioff = ioff + nenrgy
         DO i=1,nenrgy
            bin(i+1) = bin(i+1) + whgh*trs(ioff+i)*ems
         ENDDO

      ENDDO

c  Perform 3-pt smoothing to reduce the small wiggles which result
c  from the finite number of radial bins

      DO i = 1, 2
         smo(i) = bin(i+1)
      ENDDO
      ismo = 3
      DO i = 2, nenrgy-1
         smo(ismo) = bin(i+2)
         ismo = ismo + 1
         IF(ismo.EQ.4) ismo = 1
         bin(i+1) = 0.
         DO j = 1, 3
            bin(i+1) = bin(i+1) + smo(j)
         ENDDO
         bin(i+1) = bin(i+1)/3.
      ENDDO

c  Rebin onto passed energies

      CALL inibin((nenrgy+2), efil, ne, ear, start, end,
     &            fstart, fend, 0)
      CALL erebin((nenrgy+2), bin, ne, start, end, fstart, fend, photar)

c normalise values to total

      spm = 0.
      DO i = 1, ne
         spm = spm + photar(i)
      ENDDO
      IF ( (spm .NE. 0.) .AND. (spm .NE. 1.) ) THEN
         DO i = 1, ne
            photar(i) = photar(i)/spm
         ENDDO
      ENDIF

      RETURN
      END




