
      SUBROUTINE pileup (ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(4), photar(ne), photer(ne)

c John Davis' forwarding-folding algorithm for dealing with pile-up.
c This assumes that the input photar array has been multiplied by
c the effective areas. The model parameters are the frame time (sec)
c and the number of pile-ups to consider.

c Model parameters are :
c   1     frame time
c   2     max number of piled up photons
c   3     g0 - good event fraction
c   4     alpha - grade migration factor

c Arguments :
c    ear      r        i: Energy ranges
c    ne       i        i: Number of elements in photar array
c    param    r        i: Model parameters
c    ifl      i        i: Data set
c    photar   r      i/r: Model flux
c    photer   r      i/r: Model flux errors

c Calculates the expression
c
c    exp(-tau/g0 Int dE' S'(E') ) [(exp(tau F)-1)/(tau F)] o S'(E)
c
c where tau is the frame time, S' is the input, and F is the functional 
c defined by
c
c   F o f(E) = alpha Int_0^E dE' S'(E') f(E-E')
c
c The expression [(exp(tau F)-1)/(tau F)] is expanded in an infinite
c series
c
c   Sum_p  (tau F)^(p-1)/p!

      INCLUDE '../../inc/xspec.inc'

      INTEGER ioutar, itmpar, iconv

      INTEGER status
      CHARACTER contxt*72

c Grab the memory we need

      CALL udmget(ne, 7, ioutar, status)
      contxt = 'Failed to get memory for outar'
      IF ( status .NE. 0 ) GOTO 999

      CALL udmget(ne, 7, itmpar, status)
      contxt = 'Failed to get memory for tmpar'
      IF ( status .NE. 0 ) GOTO 999

      CALL udmget(ne, 7, iconv, status)
      contxt = 'Failed to get memory for conv'
      IF ( status .NE. 0 ) GOTO 999

c Run the pile-up calculation

      CALL dopile(param(1), NINT(param(2)), param(3), param(4), ne, 
     &            ear, ifl, photar, MEMD(ioutar), MEMD(itmpar), 
     &            MEMD(iconv))

c Free the temporary memory

      CALL udmfre(ioutar, 7, status)
      contxt = 'Failed to free memory for outar'
      IF ( status .NE. 0 ) GOTO 999

      CALL udmfre(itmpar, 7, status)
      contxt = 'Failed to free memory for tmpar'
      IF ( status .NE. 0 ) GOTO 999

      CALL udmfre(iconv, 7, status)
      contxt = 'Failed to free memory for conv'
      IF ( status .NE. 0 ) GOTO 999

 999  CONTINUE
      IF ( status .NE. 0 ) THEN
         CALL xwrite(contxt, 10)
      ENDIF


      RETURN
      END

c **********************************************************************
      SUBROUTINE dopile(frame, npiled, g0, alpha, ne, ear, ifl, photar, 
     &                  outar, tmpar, conv)

      INTEGER ne, ifl, npiled
      REAL ear(0:ne), photar(ne), frame, g0, alpha
      DOUBLE PRECISION outar(ne), tmpar(ne), conv(ne)

c Subroutine to do the actual pile-up calculation. Split out from the
c main routine to make dynamic memory easier to handle. 

      DOUBLE PRECISION factor, pnorm
      INTEGER ie, je, ipile

c Find the sum of the input array and calculate the exponential
c factor. 

      pnorm = 0.d0
      DO ie = 1, ne
         pnorm = pnorm + DBLE(photar(ie))
      ENDDO
cd
      WRITE(*,*) 'Pileup: input model count rate/frame = ', 
     &           pnorm * frame
cd
      pnorm = -1 * frame * pnorm / g0
      pnorm = EXP(pnorm)

c Set the output array and the temporary arrays for the single photon case

      DO ie = 1, ne
         outar(ie) = DBLE(photar(ie))
         tmpar(ie) = outar(ie)
      ENDDO

      factor = 1.0d0

c Loop round pile-ups

      DO ipile = 2, npiled

c Do the convolution (should probably do an fft here but use BFI for now).

         DO ie = 1, ne
            conv(ie) = 0.
            DO je = 1, ie
               conv(ie) = conv(ie) + DBLE(photar(je))*tmpar(ie-je+1)
            ENDDO
         ENDDO

c Set the latest iteration of the temporary array

         factor = factor * DBLE(alpha * frame/float(ipile))
         DO ie = 1, ne
            tmpar(ie) = factor*conv(ie)
         ENDDO

c and add it to the summation

         DO ie = 1, ne
            outar(ie) = outar(ie) + tmpar(ie)
         ENDDO

      ENDDO

c Now multiply by the exponential term and return

      DO ie = 1, ne
         photar(ie) = SNGL(outar(ie) * pnorm)
      ENDDO


      pnorm = 0.d0
      DO ie = 1, ne
         pnorm = pnorm + DBLE(photar(ie))
      ENDDO
cd
      WRITE(*,*) 'Pileup: output model count rate/frame = ', 
     &           pnorm * frame
cd

      RETURN
      END


