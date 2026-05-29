**==trns.spg  processed by SPAG 4.50J  at 18:37 on  9 Feb 1995
      FUNCTION TRNS(E,Idev)
      IMPLICIT NONE
      REAL TRNS , E
      INTEGER Idev
 
c     E : energy (keV)   0.150-10.000
c     idev : sensor ID ( 0 : SIS0, 1: SIS1, 2: GIS2, 3:GIS3 )
c
c     orginaly coded by Y. Tawara
c              moddified by H.Awaki  ( Apr.19.'93 )
 
      REAL*8 MYLER , ALMNM , work , tstrns
c     thickness of myler and alminuum (unit : cm)
      REAL*8 mylth(0:3), alth(0:3), mesh(0:3)

      DATA mylth/0.22D-4 , 0.22D-4 , 0.54D-4 , 0.54D-4/
      DATA alth /0.28D-5 , 0.28D-5 , 0.37D-5 , 0.37D-5/
      DATA mesh /0.942 , 0.942 , 0.942 , 0.942/

 
      work = E*1.0D3
      IF ( work.GT.0.0 ) THEN
         tstrns = mesh(Idev)
     &            *EXP(-mylth(Idev)*1.41D0*MYLER(work)-alth(Idev)
     &            *2.69D0*ALMNM(work))
      ELSE
         tstrns = 1.0D-20
      ENDIF
      TRNS = tstrns
      RETURN
      END
**==myler.spg  processed by SPAG 4.50J  at 18:37 on  9 Feb 1995
 
 
      FUNCTION MYLER(E)
      IMPLICIT NONE
      REAL*8 MYLER , E
 
      REAL*8 norm , alpha
 
      IF ( E.LE.283.84D0 ) THEN
         norm = 1.8871D+9
         alpha = -2.3434
      ELSEIF ( E.LE.531.7D0 ) THEN
         norm = 3.5631D+10
         alpha = -2.4406
      ELSEIF ( E.LE.1560.0D0 ) THEN
         norm = 2.6550D+11
         alpha = -2.6547
      ELSE
         norm = 5.2462D+12
         alpha = -3.05
      ENDIF
      MYLER = norm*E**alpha
      RETURN
      END
**==almnm.spg  processed by SPAG 4.50J  at 18:37 on  9 Feb 1995
 
      FUNCTION ALMNM(E)
      IMPLICIT NONE
      REAL*8 ALMNM , E
 
      REAL*8 norm , alpha , e1
 
c . . > e1 is the cross point of two functions,
c         norm1*E**alpha1 and norm2*E**alpha2
 
      e1 = 243.534D0
      IF ( E.LE.e1 ) THEN
         norm = 2.2377D+7
         alpha = -1.1203
      ELSEIF ( E.LE.1559.9D0 ) THEN
         norm = 7.6486D10
         alpha = -2.601
      ELSE
         norm = 2.6897D12
         alpha = -2.7469
      ENDIF
      ALMNM = norm*E**alpha
      RETURN
      END
 
 
