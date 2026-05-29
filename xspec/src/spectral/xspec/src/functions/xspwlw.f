
      SUBROUTINE xspwlw(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(1), photar(ne), photer(ne)

C---
C simple single power law spectral model for XSPEC programs
C---
C see ADDMOD for parameter descriptions
C number of parameters: 1
C	1	PHOTON power law index: 'index', no range limit
C		nominal values 1.5, 0.0, 5.0, 0.001
C no intrinsic energy range limit
C no special meaning to coeficient
C model form N(E) = E**(-index)
C---
C 14 aug 1983 - rashafer
C---
      DOUBLE PRECISION a, b, alphan, alphni
      INTEGER i
C---

      alphan = 1.d0 - DBLE(param(1))

C  special case of index=1, then must use logarithmic integral

      IF (alphan .EQ. 0.d0) THEN
         b = LOG(DBLE(ear(0)))
         DO i = 1, ne
            a = LOG(DBLE(ear(i)))
            photar(i) = SNGL(a - b)
            b = a
         ENDDO

C  boring old standard integral

      ELSE
         alphni = 1.d0/alphan
         b = alphni*(DBLE(ear(0))**alphan)
         DO i = 1, ne
            a = alphni*(DBLE(ear(i))**alphan)
            photar(i) = SNGL(a - b)
            b = a
         ENDDO
      ENDIF

      RETURN
      END
