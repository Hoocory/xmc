      SUBROUTINE xsbplw(ear, ne, param, ifl, photar, photer)

      INTEGER ne, ifl
      REAL ear(0:ne), param(3), photar(ne), photer(ne)

C---
C Simple broken power law spectral model for XSPEC programs
C---
C see ADDMOD for parameter descriptions
C number of parameters: 1
C	1	IND1 - PHOTON power law index (E<BreakE)
C		nominal values 1.5, 0.0, 5.0, 0.001
C	2	BreakE - Break point of the energy (keV)
C	3	IND2 - second photon index (E>BreakE)
C no intrinsic energy range limit
C no special meaning to coeficient
C model form N(E) = (E**-IND1) [E<Break E]
C		  = (BreakE)**(Ind2-Ind1) * E**-Ind2 [E>Break E]
C---
C 14 aug 1983 - rashafer
C modified from XSPWLW 3 Oct 1984
C--
      REAL*4 alphan, breake, a, b, anorm, alphni, del
      INTEGER*4 i, j
C---
      alphan = 1. - param(1)
      breake = param(2)
      i = 0
      IF (ear(0).LT.breake) THEN
C **     **the lower index range applies**
         IF (alphan.EQ.0) THEN
C           special case of index=1, then must use logarythmic integral
            b = alog(ear(0))
            i = 1
            DO WHILE ((i.LE.ne) .AND. (ear(i).LT.breake))
               a = alog(ear(i))
               photar(i) = a - b
               b = a
               i = i + 1
            ENDDO
         ELSE
C           boring old standard integral
            alphni = 1./alphan
            b = alphni*(ear(0)**alphan)
            i = 1
            DO WHILE ((i.LE.ne) .AND. (ear(i).LT.breake))
               a = alphni*(ear(i)**alphan)
               photar(i) = a - b
               b = a
               i = i + 1
            ENDDO
         ENDIF
      ENDIF
      IF (i.LE.ne) THEN
C **     **the higher range index now applies
         IF (i.GT.0) THEN
            IF (alphan.EQ.0) THEN
               a = alog(breake)
            ELSE
               a = alphni*(breake**alphan)
            ENDIF
            del = a - b
         ENDIF
         alphan = 1. - param(3)
         anorm = breake**(param(3)-param(1))
         IF (alphan.EQ.0) THEN
            b = anorm*alog(ear(i))
            IF (i.GT.0) photar(i) = del + b - anorm*alog(breake)
            DO j = i + 1, ne
               a = anorm*alog(ear(j))
               photar(j) = a - b
               b = a
            ENDDO
         ELSE
            alphni = anorm/alphan
            b = alphni*(ear(i)**alphan)
            IF (i.GT.0) photar(i) = del + b - alphni*(breake**alphan)
            DO j = i + 1, ne
               a = alphni*(ear(j)**alphan)
               photar(j) = a - b
               b = a
            ENDDO
         ENDIF
      ENDIF
      RETURN
      END
