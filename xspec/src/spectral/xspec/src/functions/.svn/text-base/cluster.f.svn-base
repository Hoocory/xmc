 
      SUBROUTINE cluster (ear, ne, param, photar,photer)

      INCLUDE '../../inc/xspec.inc'

      INTEGER ne 
      REAL    ear(0:*), param(4), photar(ne), photer(ne)

c First cut at an XSPEC model to do spatial/spectral fitting of ASCA
c cluster data. Simplified version for testing purposes

c Mixes up spectra from separate regions using the the PSF and the
c specified surface brightness profile.

c      photar(i,E)  =  Sum  photar(j,E) * fact(i,j,E)
c                       j

c where

c      fact(i,j,E) = gis_eff(E) * Sum ( xrt_eff(x,y,E) * frac(x,y,i)
c                                 x,y

c                                      * sb(x,y) * psf_weight(x,y,j,E) )

c where gis_eff(E) is the GIS efficiency, xrt_eff(x,y,E) the telescope
c efficiency for pixel (x,y), frac(x,y,i) is the fraction of pixel (x,y)
c that lies within the region for datagroup i, sb(x,y) is the total surface
c brightness in pixel (x,y), and psf_weight(x,y,j,E) is the PSF contribution
c from pixel (x,y) to the region for datagroup j.



c    model parameters :
c                   1        Alpha
c                   2        Beta
c                   3        Core
c                   4        Switch   = 0  => beta model
c                                     = 1  => two power law

c Arguments :
c    ear      r        i: Energy ranges
c    neear    i        i: Number of elements in ear array
c    ne       i        i: Number of elements in photar array
c    param    r        i: Model parameters
c    photar   r      i/r: Model flux
c    photer   r      i/r: Model variance 


      INTEGER MAXMAP, NINST, NDIM, NPSFE
      PARAMETER (MAXMAP=64, NINST=4, NDIM=63, NPSFE=10)

      REAL  core, beta, alpha
      REAL  xoptic(NINST), yoptic(NINST)
      REAL  xcen(NINST), ycen(NINST)
      REAL  score, sbeta, salpha

      INTEGER nreg, ierr
      INTEGER switch, sswtch, nesave

      CHARACTER wrtstr*255

      LOGICAL qinst(NINST)
      LOGICAL qfirst, qnewsb, qerr

C Pointers for local memory

      INTEGER iregfrc, iioff, iieoff, iine, iwork, ifact, iwmap
      INTEGER ipsf, ibad, ipsfe, iweight, ivtmp 

      SAVE    iregfrc, iioff, iieoff, iine, iwork, ifact, iwmap
      SAVE    ipsf, ibad, ipsfe, iweight, ivtmp

      SAVE qfirst, qerr, score, sbeta, salpha, sswtch 
      SAVE nreg, xcen, ycen, xoptic, yoptic, qinst
      SAVE nesave

      DATA qfirst /.TRUE./

c set the parameter values

         alpha = param(1)
         beta  = param(2)
         core  = param(3)
         switch = NINT(param(4))

c Get the number of regions, grab the memory, and set 
c up the arrays

      IF ( qfirst ) THEN

         CALL gtnreg(MAXMAP, NINST, NDIM, NPSFE, nreg, iregfrc, iioff, 
     &               iieoff, iine, iwmap, ipsf, ibad, ipsfe, iweight, 
     &               ierr)
         IF ( ierr .NE. 0 ) RETURN

         WRITE(wrtstr, '(i2,a)') nreg, ' regions in use'
         CALL xwrite(wrtstr, 15)

         CALL cstreg(MAXMAP, MAXMAP*4, nreg, xcen, ycen, 
     &               MEMI(iioff), MEMI(iieoff), MEMI(iine), xoptic, 
     &               yoptic, MEMR(iregfrc), MEMI(iwmap), qinst, 
     &               ierr)
         IF ( ierr .NE. 0 ) RETURN

         qnewsb = .TRUE.

c If not the initial invocation then find out whether surface brightness
c parameters have changed

      ELSE

         qnewsb = .FALSE.
         IF ( ABS(score-core)    .GT. 1.e-6 .OR. 
     &        ABS(sbeta-beta)    .GT. 1.e-6 .OR.
     &        ABS(salpha-alpha)  .GT. 1.e-6 .OR.
     &        ABS(sswtch-switch) .GT. 1.e-6 ) qnewsb = .TRUE.


      ENDIF

C Get the memory for the work and fact arrays if necessary

      IF ( qfirst .OR. ne.NE.nesave ) THEN

         CALL udmget(ne*nreg, 6, ifact, ierr)
         IF ( ierr .NE. 0 ) THEN
            CALL xwrite('Failed to get memory for fact array', 10)
            RETURN
         ENDIF
         CALL udmget(ne, 6, iwork, ierr)
         IF ( ierr .NE. 0 ) THEN
            CALL xwrite('Failed to get memory for work array', 10)
            RETURN
         ENDIF
         nesave = ne
         qnewsb = .TRUE.

         qerr = photer(1).ge.0.
         IF(qerr)THEN
            CALL udmget(ne, 6, ivtmp, ierr)
            IF ( ierr .NE. 0 ) THEN
               CALL xwrite('Failed to get memory for work array', 10)
               RETURN
            ENDIF
         ENDIF
            

      ENDIF

c If the surface brightness has changed then need to recalculate the
c fact array

      IF ( qnewsb ) THEN

         CALL clcfac(MAXMAP, NDIM, NPSFE, nreg, ne, xcen, ycen, 
     &               MEMI(iioff), MEMI(iieoff), MEMI(iine), xoptic, 
     &               yoptic, MEMR(iregfrc), qinst, alpha, beta, core, 
     &               switch, param,  ear, MEMR(ipsf), MEMR(ibad), 
     &               MEMR(ipsfe),MEMR(iweight), MEMR(ifact), -1, ierr)

         qnewsb = .FALSE.
         IF(ierr.ne.0) return

         score = core
         sbeta = beta
         salpha = alpha
         sswtch = switch

      ENDIF

C Do the actual calculation

      CALL doclus(ne, nreg, qinst, MEMI(iioff), MEMI(iine), 
     &            MEMR(ifact), MEMR(iwork), photar,
     &            qerr, MEMR(ivtmp), photer)

      qfirst = .FALSE.

      RETURN
      END

c ************************************************************************

      SUBROUTINE gtnreg(MAXMAP, NINST, NDIM, NPSFE, nreg, iregfrc, 
     &                  iioff, iieoff, iine, iwmap, ipsf, ibad, ipsfe, 
     &                  iweight, ierr)

      INTEGER MAXMAP, NINST, NDIM, NPSFE, nreg, iregfrc, iioff
      INTEGER iieoff, iine, iwmap, ipsf, ibad, ipsfe, iweight, ierr

c Subroutine to calculate how many regions are in use and grab the appropriate
C memory

c Arguments :
C    MAXMAP   i        i: size of the map required
C    NINST    i        i: number of instruments required
C    NDIM     i        i: size of tabulated PSF
C    NPSFE    i        i: number of energies for tabulated PSF
c    nreg     i        o: number of regions
C    iregfrc  i        o: pointer for the regfrc array
C    iioff    i        o: pointer for the ioff array
C    iieoff   i        o: pointer for the ieoff array
C    iine     i        o: pointer for the ine array
C    iwmap    i        o: pointer for the wmap array
C    ipsf     i        o: pointer for the psf array
C    ibad     i        o: pointer for the bad array
C    ipsfe    i        o: pointer for the psfe array
C    iweight  i        o: pointer for the weight array
C    ier      i        o: error flag

c Internal variables

      INTEGER jreg, i 

      CHARACTER filter*80, wrtstr*255

c External functions called

      INTEGER   dgndst
      CHARACTER dgfilt*80
      EXTERNAL  dgndst, dgfilt

      nreg = 0

c  loop over the datasets

      DO i = 1, dgndst()

c  read the filter information to find out which spatial region
c  this dataset contains

         filter = dgfilt(1, i)
         READ(filter,*,iostat=ierr) jreg
         WRITE(wrtstr,'(a,i4,a,i4)') 
     &      'Failed to decode filter for file ', i, 
     &      ' : iostat = ', ierr
         IF ( ierr .NE. 0 ) GOTO 999
         nreg = MAX(nreg, jreg)

      ENDDO

C  Get the memory

      CALL udmget(MAXMAP*MAXMAP*NINST*nreg, 6, iregfrc, ierr)
      wrtstr = 'Failed to get memory for regfrc'
      IF ( ierr .NE. 0 ) GOTO 999

      CALL udmget(NINST*nreg, 4, iioff, ierr)
      wrtstr = 'Failed to get memory for ioff'
      IF ( ierr .NE. 0 ) GOTO 999

      CALL udmget(NINST*nreg, 4, iieoff, ierr)
      wrtstr = 'Failed to get memory for ieoff'
      IF ( ierr .NE. 0 ) GOTO 999

      CALL udmget(NINST*nreg, 4, iine, ierr)
      wrtstr = 'Failed to get memory for ine'
      IF ( ierr .NE. 0 ) GOTO 999

      CALL udmget(MAXMAP*MAXMAP*64, 4, iwmap, ierr)
      wrtstr = 'Failed to get memory for wmap'
      IF ( ierr .NE. 0 ) GOTO 999

      CALL udmget(NDIM*NDIM*NPSFE, 6, ipsf, ierr)
      wrtstr = 'Failed to get memory for psf'
      IF ( ierr .NE. 0 ) GOTO 999

      CALL udmget(NDIM*NDIM, 6, ibad, ierr)
      wrtstr = 'Failed to get memory for bad'
      IF ( ierr .NE. 0 ) GOTO 999

      CALL udmget(NPSFE, 6, ipsfe, ierr)
      wrtstr = 'Failed to get memory for psfe'
      IF ( ierr .NE. 0 ) GOTO 999

      CALL udmget(NPSFE*nreg, 6, iweight, ierr)
      wrtstr = 'Failed to get memory for weight'
      IF ( ierr .NE. 0 ) GOTO 999

 999  CONTINUE
      IF ( ierr .NE. 0 ) CALL xwrite(wrtstr, 10)

      RETURN
      END

c ************************************************************************

      SUBROUTINE cstreg(MAXMAP, NWMAP, nreg, xcen, ycen, ioff, 
     &                  ieoff, ine, xoptic, yoptic, regfrc, wmap, 
     &                  qinst, ierr)

      INTEGER NINST
      PARAMETER (NINST=4)

      INTEGER MAXMAP, NWMAP, nreg

      REAL    regfrc(MAXMAP, MAXMAP, nreg, *)
      REAL    xcen(NINST), ycen(NINST), xoptic(NINST), yoptic(NINST)

      INTEGER ioff(nreg, *), ieoff(nreg, *)
      INTEGER ine(nreg, *), wmap(NWMAP, *)
      INTEGER ierr

      LOGICAL qinst(NINST)

c Subroutine to read the WMAP info from the data files and set the
c various arrays

c Arguments :
C    MAXMAP   i        i: max size of map
C    NWMAP    i        i: WMAP size
c    nreg     i        i: number of regions
c    xcen     r        o: The x-axis position of the center of emission
c    ycen     r        o: The y-axis position of the center of emission
c    ioff     i        o: The offsets for each region in the photar, fact,
c                           and weight arrays
c    ieoff    i        o: The offsets for each region in the ear array
c    ine      i        o: The number of energy bins for each region
c    xoptic   r        o: The x-axis position of the optical axis
c    yoptic   r        o: The y-axis position of the optical axis
c    regfrc   r        o: The fraction of each map pixel in each observed 
c                           region
C    wmap     r        w: workspace for WMAP
c    qinst    l        o: Whether data has been read in for this instrument
c    ierr     i        o: 0 = OK

c Internal variables

      REAL xmap, ymap

      INTEGER npix(NINST)
      INTEGER jreg, i, iunit, index, nx, ny, ix, iy
      INTEGER ixpos, iypos, jx, jy, inst, j

      CHARACTER filter*80, wrtstr*255, comment*80
      CHARACTER instrume*80

      LOGICAL qanyf

c External functions called

      INTEGER   dgndst, rgdtse, rgbear, rgnenr
      CHARACTER dgfilt*80, fgflnm*255
      EXTERNAL  dgndst, dgfilt, rgdtse, rgbear, rgnenr
      EXTERNAL  fgflnm

c Names of the ASCA instruments and sizes of the maps used

      INTEGER     nmap(NINST)
      CHARACTER*4 iname(NINST)
      SAVE nmap, iname
      DATA nmap  /40, 40, 64, 64/
      DATA iname / 'SIS0', 'SIS1', 'GIS2', 'GIS3'/

      ierr = 0
      DO inst = 1, NINST
         npix(inst) = 0
         xcen(inst) = 0
         ycen(inst) = 0
         DO jreg = 1, nreg
            ioff(jreg,inst) = 0
            ieoff(jreg,inst) = 0
            ine(jreg,inst) = 0
         ENDDO
      ENDDO

c  loop over the datasets

      DO i = 1, dgndst()

c  open the spectrum file 

         CALL getlun(iunit)
         CALL xsftop(iunit, fgflnm(i), 0, index, ierr)

c  find out which instrument this file is from and set the arrays
c  appropriately

         CALL ftgkys(iunit, 'INSTRUME', instrume, comment, ierr)
         DO j = 1, NINST
            IF ( instrume(1:4) .EQ. iname(j) ) inst = j
         ENDDO
         qinst(inst) = .TRUE.

c  read the WMAP and set the optical axis position

         CALL ftgkyj(iunit, 'NAXIS1', nx, comment, ierr)
         CALL ftgkyj(iunit, 'NAXIS2', ny, comment, ierr)
         CALL ftgkye(iunit, 'CRVAL1', xmap, comment, ierr)
         CALL ftgkye(iunit, 'CRVAL2', ymap, comment, ierr)
         CALL ftgkye(iunit, 'OPTIC1', xoptic(inst), comment, ierr)
         xoptic(inst) = xoptic(inst)/4.
         CALL ftgkye(iunit, 'OPTIC2', yoptic(inst), comment, ierr)
         yoptic(inst) = yoptic(inst)/4.
         CALL ftg2dj(iunit, 0, -1, NWMAP, nx, ny, wmap, qanyf, ierr)
         CALL ftclos(iunit, ierr)
         CALL frelun(iunit)

         IF ( ierr .NE. 0 ) THEN
            CALL xwrite('Failed to read WMAP info ', 10)
            WRITE(wrtstr, '(a,i4)') 'FITSIO error ', ierr
            RETURN
         ENDIF

         filter = dgfilt(1, i)
         READ(filter,*,iostat=ierr) jreg

         ioff(jreg,inst) = rgdtse(i)
         ieoff(jreg,inst) = rgbear(i)
         ine(jreg,inst) = rgnenr(i)

c Calculate the REGFRC array which stores what fraction of 
c map pixel (1'*1' for GIS and 0.864'*0.864' for SIS) lies in 
c this region

         DO iy = 1, nmap(inst)
            DO ix = 1, nmap(inst)
               regfrc(ix,iy,jreg,inst) = 0.

               DO jy = 1, 4
                  iypos = (jy+(iy-1)*4) - ymap + 1
                  DO jx = 1, 4
                     ixpos = (jx+(ix-1)*4) - xmap + 1
                     IF (  ixpos .GE. 1 .AND. iypos .GE. 1 .AND.
     &                     ixpos .LE. nx .AND. iypos .LE. ny ) THEN
                        IF ( wmap(ixpos,iypos) .NE. -1 ) THEN
                           regfrc(ix,iy,jreg,inst) = 
     &                          regfrc(ix,iy,jreg,inst) + 1./16.
                           xcen(inst) = xcen(inst) + ixpos + xmap - 1
                           ycen(inst) = ycen(inst) + iypos + ymap - 1
                           npix(inst) = npix(inst) + 1
                        ENDIF
                     ENDIF
                  ENDDO
               ENDDO

            ENDDO
         ENDDO

c End loop over the datasets

      ENDDO

c Calculate the center of emission from the WMAP

      DO inst = 1, NINST
         IF ( qinst(inst) ) THEN

            xcen(inst) = xcen(inst) / npix(inst)
            ycen(inst) = ycen(inst) / npix(inst)
            WRITE(wrtstr,'(a,f7.2,a,f7.2,a,a)') 'Cluster center at ', 
     &                                xcen(inst), ',', ycen(inst), 
     &                                ' in ', iname(inst)
            CALL xwrite(wrtstr, 10)

            xcen(inst) = xcen(inst) / 4.
            ycen(inst) = ycen(inst) / 4.

         ENDIF
      ENDDO

      RETURN
      END

c **************************************************************************

      SUBROUTINE clcfac(MAXMAP, NDIM, NPSFE, nreg, ne, xcen, ycen, 
     &                  ioff, ieoff, ine, xoptic, yoptic, regfrc, 
     &                  qinst, alpha, beta, core, switch, param,ear,psf, 
     &                  bad, psfe, weight, fact, mkey, ierr)

      INTEGER NINST
      PARAMETER (NINST=4)

      INTEGER MAXMAP, NDIM, NPSFE, ne, nreg, mkey 

      REAL    ear(0:*), fact(ne, *), param(*)
      REAL    regfrc(MAXMAP, MAXMAP, nreg, *)
      REAL    xcen(NINST), ycen(NINST), xoptic(NINST), yoptic(NINST)
      REAL    psf(NDIM, NDIM, *), bad(NDIM, *), psfe(*), weight(NPSFE,*)
      REAL    alpha, beta, core

      INTEGER ioff(nreg, *), ieoff(nreg, *)
      INTEGER ine(nreg, *)
      INTEGER ierr, switch

      LOGICAL qinst(NINST)


c Subroutine to calculate the FACT array which gives the mixing between
c different regions.

c Arguments :
c    MAXMAP   i        i: maximum size of map
C    NDIM     i        i: size of tabulated PSF
C    NPSFE    i        i: number of energies for tabulated PSF
c    nreg     i        i: number of regions
c    ne       i        i: number of energies
c    xcen     r        i: The x-axis position of the center of emission
c    ycen     r        i: The y-axis position of the center of emission
c    ioff     i        i: The offsets for each region in the photar, fact,
c                           and weight arrays
c    ieoff    i        i: The offsets for each region in the ear array
c    ine      i        i: The number of energy bins for each region
c    xoptic   r        i: The x-axis position of the optical axis
c    yoptic   r        i: The y-axis position of the optical axis
c    regfrc   r        i: The fraction of each map pixel in each observed 
c                           region
c    qinst    l        i: Whether data has been read in for this instrument
c-   alpha    r        i: Inner surface brightness slope
c-   beta     r        i: Outer surface brightness slope
c-   core     r        i: Core radius
c-   switch   r        i: Surface brightness model : 0 => beta model
c                                                    1 => two power law
c    ear      r        i: Energies
c    fact     r        o: Mixing array
c    mkey     i        i: user-defined model key, 0 if not user defined.
c    ierr     i        o: 0 = OK

c Local variables

      REAL PI
      INTEGER NR
      PARAMETER (PI=3.141596, NR=10)

      REAL    x, y, xoff, yoff, theta, phi, effec
      REAL    sbint, dist2, xpsf, ypsf, dele, energy

      INTEGER ireg, jreg, ie0, ix, iy, jx, jy, i, ie
      INTEGER ipsfe, ielt, notok, inst, icen

      CHARACTER wrtstr*255

      LOGICAL qinreg

c External functions

      DOUBLE PRECISION get_gis_eff
      REAL    ascxrt

      EXTERNAL ascxrt, get_gis_eff

c Sizes of the maps used

      INTEGER     nmap(NINST)
      SAVE nmap
      DATA nmap  /40, 40, 64, 64/


      icen = (NDIM+1)/2
      DO ipsfe = 1, NPSFE
         psfe(ipsfe) = ipsfe + 0.5
      ENDDO

c get working memory if the model is user defined with mdefine

       IF(mkey.gt.0)THEN
          CALL XP_AMEM(NR*NR, IERR)
          if(ierr.ne.0)return
       ENDIF

c Initialize fact array

      DO inst = 1, NINST
         IF ( qinst(inst) ) THEN
            DO jreg = 1, nreg
               DO ireg = 1, nreg
                  ie0 = ioff(ireg, inst)
                  DO ie = 1, ine(ireg, inst)
                     fact(ie+ie0, jreg) = 0.
                  ENDDO
               ENDDO
            ENDDO
         ENDIF
      ENDDO

c Loop over the instrument that are in use

      DO inst = 1, NINST

         IF ( .NOT.qinst(inst) ) GOTO 300

c Loop around the source map pixels

         DO iy = 1, nmap(inst)
            y = iy - ycen(inst)
            yoff = iy - yoptic(inst)
            DO ix = 1, nmap(inst)
               x = ix - xcen(inst)
               xoff = ix - xoptic(inst)

c Check whether this source map pixel lies in any regions

               qinreg = .FALSE.
               DO ireg = 1, nreg
                  IF ( regfrc(ix,iy,ireg,inst) .GT. 1./32. ) 
     &                  qinreg = .TRUE.
               ENDDO
               IF ( .NOT.qinreg ) GOTO 200

c Calculate the (theta,phi) coordinates of this pixel wrt the
c optical axis

               theta = SQRT(xoff*xoff + yoff*yoff)
               IF ( xoff .EQ. 0.0 ) THEN
                  phi = 90.
                  IF ( yoff .LT. 0.0 ) phi = 270.
               ELSE
                  phi = (180./PI)*ATAN(ABS(yoff)/ABS(xoff))
                  IF ( xoff .LT. 0 ) THEN
                     IF ( yoff .GT. 0. ) THEN
                       phi = phi + 90.
                     ELSE
                        phi = phi + 180.
                     ENDIF
                  ELSE
                     IF ( yoff .LT. 0. ) phi = phi + 270.
                  ENDIF
               ENDIF

c If the pixel is > 17' from the optical axis then ignore it

               IF ( theta .GT. 17. ) GOTO 200

c Calculate the flux in this pixel by integrating the surface 
c brightness profile.

               sbint = 0.
               IF ( switch .EQ. 0 ) THEN
                  DO jx = 1, 10
                     DO jy = 1, 10
                        dist2 = (x-(jx-5.5)*0.1)**2
     &                        + (y-(jy-5.5)*0.1)**2
                        sbint = sbint + 
     &                     0.01*(1+dist2/core**2)**(-3*beta+0.5)
                     ENDDO
                  ENDDO
               ELSEIF ( switch .EQ. 1 ) THEN
                  DO jx = 1, 10
                     DO jy = 1, 10
                        dist2 = SQRT( (x-(jx-5.5)*0.1)**2
     &                               +(y-(jy-5.5)*0.1)**2 )/core
                        sbint = sbint +
     &                     0.01*(dist2**(-alpha)*exp(-dist2)+
     &                           dist2**(-beta)*(1.0-exp(-dist2)))
                     ENDDO
                  ENDDO
               ENDIF

c Calculate the PSF array for this pixel at the tabulated
c energies

               IF ( inst .GE. 3 ) THEN
                  DO i = 1, NPSFE
                     CALL make_psf(psfe(i), theta, phi, .FALSE., 
     &                             psf(1,1,i), bad, notok)
                     IF ( notok .NE. 0 ) THEN
                        WRITE(wrtstr,'(a,f7.2,1x,f7.2)') 
     &                         'PSF not read for ', theta, phi
                        CALL xwrite(wrtstr,10)
                        GOTO 200
                     ENDIF
                  ENDDO
               ENDIF

c Initialize the weightings

               DO jreg = 1, nreg
                  DO i = 1, NPSFE
                     weight(i, jreg) = 0.
                  ENDDO
               ENDDO

c Loop around the target map pixels

               DO jy = 1, nmap(inst)
                  ypsf = ICEN - iy + jy
                  DO jx = 1, nmap(inst)
                     xpsf = ICEN - ix + jx

c Loop over the target regions

                     DO jreg = 1, nreg

c Find whether this pixel makes any contribution to the current region
c - if not to next target region

                        IF ( regfrc(jx,jy,jreg,inst) .GE. 1./32. ) THEN

c Sum up the weightings for this region

                           DO i = 1, NPSFE

                              weight(i, jreg) = weight(i, jreg) 
     &                              + psf(xpsf,ypsf,i) 
     &                              * regfrc(jx,jy,jreg,inst)

                           ENDDO


                        ENDIF

                     ENDDO

c end loop on target pixels

                  ENDDO
               ENDDO

c Sum the contribution from this source pixel into the appropriate
c element of the fact array. Interpolate on the weight array to get
c the PSF contribution at each energy. Multiply by the XRT effective 
c area for this source pixel.


               DO ireg = 1, nreg

                  IF ( regfrc(ix,iy,ireg,inst) .LT. 1./32. ) GOTO 100

                  ipsfe = 0
                  ielt = ieoff(ireg,inst)
                  ie0 = ioff(ireg,inst)

                  DO ie = 1, ine(ireg,inst)

                     energy = (ear(ielt+ie-1)+ear(ielt+ie))/2.
                     IF ( (ipsfe .LT. NPSFE) .AND.
     &                    (energy .GT. psfe(ipsfe+1)) ) THEN
                        ipsfe = ipsfe+1
                        IF ( ipsfe .LT. NPSFE )
     &                     dele = psfe(ipsfe+1) - psfe(ipsfe)
                     ENDIF

                     effec = sbint * regfrc(ix,iy,ireg,inst) *
     &                  ascxrt(ear(ielt+ie-1),ear(ielt+ie),theta,0.)

                     IF ( ipsfe .EQ. 0 ) THEN

                        DO jreg = 1, nreg
                           fact(ie+ie0,jreg) = fact(ie+ie0,jreg) 
     &                            + weight(1, jreg) * effec
                        ENDDO

                     ELSEIF ( ipsfe .EQ. NPSFE ) THEN

                        DO jreg = 1, nreg
                           fact(ie+ie0,jreg) = fact(ie+ie0,jreg) 
     &                            + weight(NPSFE, jreg) * effec
                        ENDDO

                     ELSE

                        DO jreg = 1, nreg
                           fact(ie+ie0,jreg) = fact(ie+ie0,jreg) +
     &                  ( weight(ipsfe,jreg)*(psfe(ipsfe+1)-energy) +
     &                    weight(ipsfe+1,jreg)*(energy-psfe(ipsfe)) )
     &                                   * effec / dele
                        ENDDO

                     ENDIF

                  ENDDO

 100              CONTINUE

               ENDDO
        
 200           CONTINUE

c end loop over source pixels

            ENDDO
         ENDDO

c if the instrument is the GIS then calculate the efficiency and multiply
c it into the fact array - assumes that we have the same number of energy
c bins for each region.

         IF ( inst .GE. 3 ) THEN

            ielt = ieoff(1, inst)

            DO ie = 1, ine(1, inst)

               effec = REAL(get_gis_eff(DBLE(ear(ielt+ie-1)),
     &                                  DBLE(ear(ielt+ie)),10.7d0,0))

               DO ireg = 1, nreg

                  ie0 = ioff(ireg, inst)      

                  DO jreg = 1, nreg

                     fact(ie+ie0, jreg) = effec * fact(ie+ie0, jreg)

                  ENDDO

               ENDDO

            ENDDO

         ENDIF


c end loop over instruments

 300     CONTINUE

      ENDDO

      IF(mkey.gt.0) CALL XP_FMEM(IERR)

      RETURN
      END

c **************************************************************************

      SUBROUTINE doclus(ne, nreg, qinst, ioff, ine, fact, work, photar,
     &                  qerr, vtmp, photer)

      INTEGER NINST
      PARAMETER (NINST=4)

      INTEGER ne, nreg

      REAL fact(ne, *), work(*), photar(*), photer(*), vtmp(*)
      INTEGER ioff(nreg, *), ine(nreg, *)
      LOGICAL qinst(NINST), qerr

C Parameters :
C    ne       i        i: number of energies
C    nreg     i        i: number of regions
c    qinst    l        i: Whether data has been read in for this instrument
c    ioff     i        i: The offsets for each region in the photar, fact,
c                           and weight arrays
c    ine      i        i: The number of energy bins for each region
c    fact     r        i: Mixing array
C    work     r        w: workspace array
C    photar   r      i/r: model spectrum

      INTEGER ie, inst, je0, ie0, ireg, jreg

c Store the input spectrum in the work array and initialize the 
c output array

      DO ie = 1, ne
         work(ie) = photar(ie)
         photar(ie) = 0.
      ENDDO
c
c process model variance 
c
      IF(qerr)THEN
        DO ie = 1, ne
           vtmp(ie) = photer(ie)
           photer(ie) = 0.
        ENDDO
      ENDIF

c Loop around the possible instruments

      DO inst = 1, NINST

         IF ( qinst(inst) ) THEN

c Loop around the output regions

            DO jreg = 1, nreg

               je0 = ioff(jreg, inst)

c then sum up from each inner region

               DO ireg = 1, nreg

                  ie0 = ioff(ireg, inst)

                  DO ie = 1, ine(jreg, inst)

                     photar(je0+ie) = photar(je0+ie) 
     &                     + work(ie0+ie)*fact(ie+ie0, jreg)
                 
                     if(qerr) photer(je0+ie) = photer(je0+ie)
     &                     + vtmp(ie0+ie)*fact(ie+ie0, jreg)**2 

                  ENDDO

               ENDDO

            ENDDO

         ENDIF

      ENDDO

      RETURN
      END
