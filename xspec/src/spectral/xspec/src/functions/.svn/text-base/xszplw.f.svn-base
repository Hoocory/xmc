
      SUBROUTINE xszplw(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(3), photar(ne), photer(ne)

C---
C simple single power law spectral model for XSPEC programs
C---
C see ADDMOD for parameter descriptions
C number of parameters: 2
C	1	PHOTON power law index: 'index', no range limit
C		nominal values 1.5, 0.0, 5.0, 0.001
C	2	REDSHIFT
C no intrinsic energy range limit
C no special meaning to coeficient
C model form N(E) = (E*(1+Z))**(-index)
C---
C 14 aug 1983 - rashafer
C 28 dec 2000 - kaa    calls standard power-law with redshifted energies
C---


      INCLUDE '../../inc/xspec.inc'

      INTEGER iez

      REAL zfac

      INTEGER oldne, ierr, ie

      CHARACTER contxt*72

      SAVE iez, oldne

      DATA iez, oldne /-1,-1/

c fill energy array in source frame.

      IF ( Ne .NE. oldne ) THEN
         CALL udmget(Ne+1, 6, iez, ierr)
         contxt = 'Failed to get memory for ez'
         IF ( ierr .NE. 0 ) GOTO 999
         oldne = Ne
      ENDIF
      zfac = 1.0 + param(2)
      DO ie = 0, ne
         MEMR(iez+ie) = ear(ie) * zfac
      ENDDO

c Calculate power-law

      CALL xspwlw(MEMR(iez), ne, param, ifl, photar)

c Include time dilation factor

      DO ie = 1, ne
         photar(ie) = photar(ie) / zfac
      ENDDO

 999  CONTINUE
      IF ( ierr .NE. 0 ) THEN
         CALL xwrite(contxt, 10)
      ENDIF

      RETURN
      END


