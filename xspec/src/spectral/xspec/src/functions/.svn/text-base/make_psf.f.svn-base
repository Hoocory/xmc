
      subroutine MAKE_PSF (E, theta, phi, qsmooth, psf, bad, notok)

      INTEGER NDIM, NE, NP
      PARAMETER (NDIM=63, NE=10, NP=11)

      REAL E, theta, phi, psf(NDIM,*), bad(NDIM,*)
      INTEGER notok
      LOGICAL qsmooth

      INCLUDE '../../inc/xspec.inc'

      INTEGER ierr
      CHARACTER contxt*72

      INTEGER iallpsf, iwork, iwork1, iagood
      SAVE    iallpsf, iwork, iwork1, iagood

      DATA    iallpsf, iwork, iwork1, iagood/4*-1/

C Get the memory for the big arrays required by RMAKE_PSF

      IF ( iallpsf .EQ. -1 ) THEN
         CALL udmget(NDIM*NDIM*NE*NP, 6, iallpsf, ierr)
         contxt = 'Failed to get memory for allpsf array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF
      IF ( iwork .EQ. -1 ) THEN
         CALL udmget(NDIM*NDIM, 6, iwork, ierr)
         contxt = 'Failed to get memory for work array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF
      IF ( iwork1 .EQ. -1 ) THEN
         CALL udmget(NDIM*NDIM, 6, iwork1, ierr)
         contxt = 'Failed to get memory for work1 array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF
      IF ( iagood .EQ. -1 ) THEN
         CALL udmget(NDIM*NDIM*NP, 1, iagood, ierr)
         contxt = 'Failed to get memory for good array'
         IF ( ierr .NE. 0 ) GOTO 999
      ENDIF

      CALL RMAKE_PSF (E, theta, phi, qsmooth, psf, bad, notok, 
     &                MEMR(iallpsf), MEMR(iwork), MEMR(iwork1),
     &                MEMB(iagood))

 999  CONTINUE
      IF ( ierr .NE. 0 ) CALL xwrite(contxt, 10)

      RETURN
      END

**XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

      subroutine RMAKE_PSF (E, theta, phi, qsmooth, psf, bad, notok,
     &                      allpsf, work, work1, agood)


c Input: real E - energy, keV; real theta - off-axis distance, arcmin;
c real phi - position angle, deg (in the det coords, counterclockwise
c from the det x axis);logical qsmooth - if true then use smoothed PSF.
c Output: real psf(NDIM,NDIM) - PSF image with the
c peak brightness at the center of the central pixel, with the pixel
c size pix arcmin (now NDIM=63 and pix=1'), normalized to 1 within the 6'
c radius; real bad(NDIM,NDIM) contains the values of "badness" of the
c psf in each pixel, in the range 0 (ok) to 1 (bad), which are the
c weights in the output image of the zones outside the detector
c calibrated area (r<irdetmax=20'). notok=1 if theta or phi was out of
c range or the data were not read, otherwise notok=0.
c 
c The program uses fitsio library, and uses the file unit ifi=66. 
c
c This function reads a set of preprocessed normalized Asca GIS Cyg X-1
c images each of NDIM x NDIM size, corresp. to NE energy bands and NP
c positions (the filename is set in the code), and interpolates between
c them to model the PSF image at a given position in the focal plane
c and energy. Array thetas contains the values of theta sampled by the
c data, nphis has the number of phi values sampled for each of those
c thetas, phis has those values of phi (its undefined values are set to
c 0), and npoint has the sequential number of the data image (in the
c range 1:NP) corresp. to that theta,phi in the data array. 
c
c The algorythm is to interpolate between 4 bracketing positions. We
c first find the values from the array thetas which bracket the theta we
c need, make images for each of those thetas corresponding to the phi we
c need, and then interpolate between those 2 images to get the needed
c theta. For each of the bracketing theta, if the needed phi is between
c the sampled phis, then interpolate between them, otherwise,
c interpolate between the real image and its reflection in either the x
c axis or the 45 deg diagonal. Here "interpolation" means just the
c linear interpolation between fluxes in the corresponding pixels of
c the data images.
c 
c Please look at the accompanying README file for the description of
c limitations and uncertainties.
c
c Maxim Markevitch <maxim@astro.isas.ac.jp>, 14 Dec 1994


      integer NDIM,NE,NP,nthetas,nphismax,ifi,irdetmax
      real pix
      parameter (NDIM=63, pix=4*0.2456, NE=10, NP=11, nthetas=6,
     ~    nphismax=3, ifi=66, irdetmax=20**2)
      character*1 a30*30
      character filenm*255
      real psf(NDIM,*), work(NDIM,*), work1(NDIM,*), en(NE),
     ~    thetas(nthetas), phis(nphismax,nthetas), nphis(nthetas),
     ~    allpsf(NDIM,NDIM,NE,*), bad(NDIM,*),
     ~    fth,fth1,fe,fe1,fp,fp1,theta,phi,E,phi0
      integer npoint(nphismax,nthetas), idetcent(2,NP), notok,
     ~    i,j,ii,jj,iret,ir,irot,isym,ip,ip0,ip1,ith0,ith1,ie0,ie1,junk
      logical first_time, asym, told1, told2,
     ~    anyf, agood(NDIM,NDIM,*), qsmooth

      character wrtstr*255

      data en/1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5/
      DATA thetas/1.8, 3.8, 6.0, 8.1, 13.0, 17.0/
      DATA nphis/1, 1, 2, 1, 3, 3/
      DATA phis/5., 0., 0., 10., 0., 0., 9.,19., 0., 35., 0., 0.,
     ~          0.,22.,40., 0.,18.,39./
      DATA npoint/ 1,  0,  0, 2,  0,  0, 3,  4,  0, 5,  0,  0,
     ~             6,  7,  8, 9, 10, 11/
      DATA idetcent/30, 32, 30, 34, 28, 33, 28, 28, 27, 28, 21, 34, 
     ~              21, 29, 20, 22, 16, 29, 16, 28, 20, 20/
      DATA first_time, told1, told2/.true., .false., .false./


      if (first_time) then

c\/\/\/\/\/ here is the filename to change:
c
c allpsf.nosm.fits has the non-smoothed images, and allpsf.sm2.fits has
c the images smoothed to the final resolution of gaussian sigma = 2 GIS
c pixels, to compensate for the GIS energy-dependent detector resol.

        IF ( qsmooth ) THEN
           filenm = 
     &        '$XANADU,spectral/xspec/manager,allpsf.sm2.fits'
        ELSE
           filenm =
     &        '$XANADU,spectral/xspec/manager,allpsf.nosm.fits'
        ENDIF

c       CALL getlun(ifi)
c       CALL frelun(ifi)

        call xsftop (ifi, filenm, 0, junk, iret)

ccccccccccccccccccccccccccccccccccccc


        
        call FTGPVE (ifi,0,1,NDIM*NDIM*NE*NP,0.,allpsf,anyf,iret)

	   
        call FTCLOS (ifi,iret)

        if (iret.eq.0) then
          CALL xwrite(' make_psf v1.0, psf data read', 10)
        else
          CALL xwrite(' make_psf: error reading psf data', 10)
          call FTGERR (iret,a30)
          wrtstr = '           '//a30
          CALL xwrite(wrtstr, 10)
          notok=1
          return
        end if 


c the array agood will be false where the pixel in the data image is
c farther than rdetmax from the detector center:
        do ip=1,NP
          do i=1,NDIM
            do j=1,NDIM
              ir=(i-idetcent(1,ip))**2+(j-idetcent(2,ip))**2
              agood(i,j,ip)=(ir.le.irdetmax)
            end do
          end do
        end do

        first_time=.false.
      end if


      if (theta.lt.0.or.theta.gt.thetas(nthetas)) then
        WRITE(wrtstr,'(a,f7.1,a,f4.1)') ' make_psf: theta=', theta,
     &              'is out of allowed range, 0-', thetas(nthetas)
        CALL xwrite(wrtstr, 10)
        notok=1
        return
      end if


c convert phi to 0-45 deg interval (phi0 will be the converted angle):

c this many 90 deg rotations:
      irot=phi/90
      if (irot.lt.0.or.irot.gt.3) then
        WRITE(wrtstr, '(a,f7.1,a)') ' make_psf: phi=', phi, 
     &                    ' is out of allowed range, 0-360'
        CALL xwrite(wrtstr, 10)
        notok=1
        return
      end if

c if isym is odd, also symmetry with respect to the diagonal:
      isym=phi/45
      asym=(int(isym/2)*2.lt.isym)
      if (.not.asym) then
        phi0=phi-90.*irot
      else
        phi0=90.-(phi-90.*irot)
      end if


c between which energies to interpolate:

      if (E.le.en(1)) then
c everything below 1.5 kev is 1.5 kev:
        ie0=1
        ie1=1
        fe=0
        fe1=1
        if (.not.told1) then
          WRITE(wrtstr, '(a,f6.1,a)') '  make_psf: E=', E, 
     &                                ' below 1.5 keV; use 1.5 keV'
          CALL xwrite(wrtstr, 10)
          told1=.true.
        end if
      else
        if (E.ge.en(NE)) then
c everything above 10.5 kev is 10.5 kev:
          ie0=NE
          ie1=NE
          fe=0
          fe1=1
          if (.not.told2) then
            WRITE(wrtstr, '(a,f6.1,a)') ' make_psf: E=', E,
     &                                  ' above 10.5 keV; use 10.5 keV'
            CALL xwrite(wrtstr, 10)
            told2=.true.
          end if
        else
          i=1
          do while (.not.(E.ge.en(i).and.E.lt.en(i+1)))
            i=i+1
          end do
          ie0=i
          ie1=i+1
          fe=(E-en(ie0))/(en(ie1)-en(ie0))
          fe1=1-fe
        end if
      end if



c Now interpolate between positions:


c the array bad will contain sum of the weights of the areas outside 20'
c of the 4 data images used in the interpolation, that is, "badness" of
c the output psf values.
      do i=1,NDIM
        do j=1,NDIM
          bad(i,j)=0
          work1(i,j)=0
        end do
      end do

      if (theta.le.thetas(1)) then
c will interpolate between the first theta and its centrally-symmetric
c image:
        ith0=1
        ith1=1
        fth=(theta+thetas(1))/(2*thetas(1))
        fth1=1-fth
      else
c between which real thetas to interp.:
        i=1
        do while (.not.(theta.ge.thetas(i).and.theta.le.thetas(i+1)))
          i=i+1
        end do
        ith0=i
        ith1=i+1
        fth=(theta-thetas(ith0))/(thetas(ith1)-thetas(ith0))
        fth1=1-fth
      end if


c interpolate between phis for each of the 2 bracketing thetas (between
c points ip0 and ip1). for the lower theta thetas(ith0), the result will
c be stored in the array work, and for the upper theta thetas(ith1),
c the array psf:

c lower theta:

      if (phi0.lt.phis(1,ith0)) then
c phi0 is between 0 and the first of phis. interp between the image
c corresp. to the first of phis and the same image reflected with resp.
c to x-axis:
        ip0=npoint(1,ith0)
        ip1=ip0
        fp=(phi0+phis(1,ith0))/(2*phis(1,ith0))
        fp1=1-fp
        
        do i=1,NDIM
          do j=1,NDIM
            call ROTSYM (i,j,irot,asym,ii,jj)
            work(i,j)=
     ~          fe1*(fp1*allpsf(ii,NDIM+1-jj,ie0,ip0)
     ~          +fp*allpsf(ii,jj,ie0,ip1))
     ~          +fe*(fp1*allpsf(ii,NDIM+1-jj,ie1,ip0)
     ~          +fp*allpsf(ii,jj,ie1,ip1))
c det center distance check:
            if (.not.agood(ii,NDIM+1-jj,ip0)) work1(i,j)=work1(i,j)+fp1
            if (.not.agood(ii,jj,ip1)) work1(i,j)=work1(i,j)+fp
          end do
        end do
      else
        if (phi0.ge.phis(nphis(ith0),ith0)) then
c phi0 is between the largest of phis and 45 deg. interp between the
c image corresp. to the largest phis and the same image reflected with
c resp. to the diagonal:
          ip0=npoint(nphis(ith0),ith0)
          ip1=ip0
          fp=(phi0-phis(nphis(ith0),ith0))/
     ~        (2*(45-phis(nphis(ith0),ith0)))
          fp1=1-fp
          
          do i=1,NDIM
            do j=1,NDIM
              call ROTSYM (i,j,irot,asym,ii,jj)
              work(i,j)=
     ~            fe1*(fp1*allpsf(ii,jj,ie0,ip0)
     ~            +fp*allpsf(jj,ii,ie0,ip1))
     ~            +fe*(fp1*allpsf(ii,jj,ie1,ip0)
     ~            +fp*allpsf(jj,ii,ie1,ip1))
c det center distance check:
              if (.not.agood(ii,jj,ip0)) work1(i,j)=work1(i,j)+fp1
              if (.not.agood(jj,ii,ip1)) work1(i,j)=work1(i,j)+fp
            end do
          end do
        else
c between 2 real points:
          i=1
          do while (.not.(phi0.ge.phis(i,ith0).and.
     ~        phi0.le.phis(i+1,ith0)))
            i=i+1
          end do
          ip0=npoint(i,ith0)
          ip1=npoint(i+1,ith0)
          fp=(phi0-phis(i,ith0))/(phis(i+1,ith0)-phis(i,ith0))
          fp1=1-fp
          
          do i=1,NDIM
            do j=1,NDIM
              call ROTSYM (i,j,irot,asym,ii,jj)
              work(i,j)=
     ~            fe1*(fp1*allpsf(ii,jj,ie0,ip0)
     ~            +fp*allpsf(ii,jj,ie0,ip1))
     ~            +fe*(fp1*allpsf(ii,jj,ie1,ip0)
     ~            +fp*allpsf(ii,jj,ie1,ip1))
c det center distance check:
              if (.not.agood(ii,jj,ip0)) work1(i,j)=work1(i,j)+fp1
              if (.not.agood(ii,jj,ip1)) work1(i,j)=work1(i,j)+fp
            end do
          end do
        end if
      end if
      
      
c the same for upper theta (except the special case of ith1=1,
c where we interpolate between theta and -theta):
      
      if (ith1.gt.1) then
        if (phi0.lt.phis(1,ith1)) then
c phi0 is between 0 and the first of phis. interp between the image
c corresp. to the first phis and the same image reflected with resp.
c to x-axis:
          ip0=npoint(1,ith1)
          ip1=ip0
          fp=(phi0+phis(1,ith1))/(2*phis(1,ith1))
          fp1=1-fp
          
          do i=1,NDIM
            do j=1,NDIM
              call ROTSYM (i,j,irot,asym,ii,jj)
              psf(i,j)=
     ~            fe1*(fp1*allpsf(ii,NDIM+1-jj,ie0,ip0)
     ~            +fp*allpsf(ii,jj,ie0,ip1))
     ~            +fe*(fp1*allpsf(ii,NDIM+1-jj,ie1,ip0)
     ~            +fp*allpsf(ii,jj,ie1,ip1))
c det center distance check:
              if (.not.agood(ii,NDIM+1-jj,ip0)) bad(i,j)=bad(i,j)+fp1
              if (.not.agood(ii,jj,ip1)) bad(i,j)=bad(i,j)+fp
            end do
          end do
        else
          if (phi0.ge.phis(nphis(ith1),ith1)) then
c phi0 is between the largest of phis and 45 deg. interp between the
c image corresp. to the largest phis and the same image reflected with
c resp. to the diagonal:
            ip0=npoint(nphis(ith1),ith1)
            ip1=ip0
            fp=(phi0-phis(nphis(ith1),ith1))/
     ~          (2*(45-phis(nphis(ith1),ith1)))
            fp1=1-fp

            do i=1,NDIM
              do j=1,NDIM
                call ROTSYM (i,j,irot,asym,ii,jj)
                psf(i,j)=
     ~              fe1*(fp1*allpsf(ii,jj,ie0,ip0)
     ~              +fp*allpsf(jj,ii,ie0,ip1))
     ~              +fe*(fp1*allpsf(ii,jj,ie1,ip0)
     ~              +fp*allpsf(jj,ii,ie1,ip1))
c det center distance check:
                if (.not.agood(ii,jj,ip0)) bad(i,j)=bad(i,j)+fp1
                if (.not.agood(jj,ii,ip1)) bad(i,j)=bad(i,j)+fp
              end do
            end do
          else
c between 2 real points:
            i=1
            do while (.not.(phi0.ge.phis(i,ith1).and.
     ~          phi0.le.phis(i+1,ith1)))
              i=i+1
            end do
            ip0=npoint(i,ith1)
            ip1=npoint(i+1,ith1)
            fp=(phi0-phis(i,ith1))/(phis(i+1,ith1)-phis(i,ith1))
            fp1=1-fp

            do i=1,NDIM
              do j=1,NDIM
                call ROTSYM (i,j,irot,asym,ii,jj)
                psf(i,j)=
     ~              fe1*(fp1*allpsf(ii,jj,ie0,ip0)
     ~              +fp*allpsf(ii,jj,ie0,ip1))
     ~              +fe*(fp1*allpsf(ii,jj,ie1,ip0)
     ~              +fp*allpsf(ii,jj,ie1,ip1))
c det center distance check:
                if (.not.agood(ii,jj,ip0)) bad(i,j)=bad(i,j)+fp1
                if (.not.agood(ii,jj,ip1)) bad(i,j)=bad(i,j)+fp
              end do
            end do
          end if
        end if
      end if


c now interpolate between thetas:


      if (ith1.gt.1) then
c real thetas:
        do i=1,NDIM
          do j=1,NDIM
            psf(i,j)= fth1*work(i,j) +fth*psf(i,j)
            bad(i,j)=fth1*work1(i,j)+fth*bad(i,j)
          end do
        end do
      else
c central symmetry:
        do i=1,NDIM
          do j=1,NDIM
            psf(i,j)= fth1*work(NDIM+1-i,NDIM+1-j) +fth*work(i,j)
            bad(i,j)=fth1*work1(NDIM+1-i,NDIM+1-j)+fth*work1(i,j)
          end do
        end do
      end if


      notok=0

      end
*XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

      subroutine ROTSYM (i,j,irot,asym,ii,jj)

c (i,j) is the point in the output image, to which to add the flux
c taken from the (ii,jj) point of the stored psf. (i,j), irot, asym is
c input, (ii,jj) is output. This function makes the needed number of 90
c deg rotations and symmetry with resp. to 45 deg diagonal if needed.


      logical asym
      integer NDIM,i,j,ii,jj,irot,junk
      parameter (NDIM=63)


      if (irot.eq.0) then
        ii=i
        jj=j
      else
        if (irot.eq.1) then
          ii=j
          jj=NDIM+1-i
        else
          if (irot.eq.2) then
            ii=NDIM+1-i
            jj=NDIM+1-j
          else
            ii=NDIM+1-j
            jj=i
          end if
        end if
      end if

      if (asym) then
        junk=ii
        ii=jj
        jj=junk
      end if


      end
