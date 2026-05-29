**==ea.spg  processed by SPAG 4.50J  at 15:31 on 22 Dec 1994
      FUNCTION EA(E,Theta,Phi)
      IMPLICIT NONE
      REAL EA , E , Theta , Phi
 
c********************************************************************
c*                                                                  *
c*    function : reading the XRT_Response file, named fname,        *
c*               and then calculate the XRT effective are in given  *
c*               energy;E, off-axis angle;theta, and                *
c*               azimuthal angle;phi                                *
c*                                                                  *
c*    input    : E       -- energy (keV)                            *
c*               theta   -- off-axis angle (mm)                     *
c*               phi     -- azimuthal angle (degree)                *
c*                                                                  *
c*    output   : EA      -- XRT effective area within the circle    *
c*                          of 12mm diameter                        *
c*                                                                  *
c*                              coded by H. Awaki                   *
c*                            awaki@cr.scphys.kyoto-u.ac.jp         *
c*                                                                  *
c*                                                                  *
c*    called libraries                                              *
c*      libfitsio.a, libftools.a, libhost.a                         *
c*                                                                  *
c*                                                                  *
c*    ver 1.0   first release                                       *
c*        1.1   fitsio routine is modified                          *
c*        1.2   a bug about interporation was fixed  (Nov.16,'93)   *
c*        1.2a  fitsio bug (ftclos)                                 *
c*        1.3   can read new format in xrt_ea.fits                  *
c*                                                                  *
c********************************************************************
 
      INTEGER icon
      CHARACTER fname*255
      INTEGER rd_flag
 
      INTEGER eorder(1200)
      INTEGER iw , it , ip , ie , i , j
 
      REAL rspt(2) , rspp(2) , wghtt(2) , wghtp(2)

      DATA rd_flag/1/
 
c      write (6,*) e,theta,phi
      IF ( rd_flag.EQ.1 ) THEN
         fname = '$XANADU,spectral/xspec/manager,xrt_ea.fits'
         CALL RDRESP(20,fname,icon)
         IF ( icon.NE.0 ) THEN
            CALL xwrite('Unable to open XRT effective area file',10)
            ea = 0.
            RETURN
         ENDIF
         CALL ORDER(eorder)
         rd_flag = 0
      ENDIF
 
c . . >
      it = Theta + 1
      it = MIN(20,it)
      ip = 4 - ABS(MOD(Phi+360.0,90.0)/15.0-3)
      IF ( ip.GE.4 ) ip = ip - 1
      iw = MAX(1,IFIX(E*100+0.001))
c      ie = eorder(iw)+(eorder(iw+1)-eorder(iw))*(E*100-iw)-1
      iw = MIN(1199,iw)
      ie = eorder(iw)
 
c      write (6,'(3(f8.2,i4))') e,ie,theta,it,phi,ip
      DO 100 j = 1 , 2
         DO 50 i = 1 , 2
            CALL GETSMRSP(ie,E,it-1+i,ip-1+j,rspt(i))
            CALL GETWGHTT(Theta,it-1+i,wghtt(i))
 50      CONTINUE
         CALL WGHAVE(rspt,wghtt,2,rspp(j))
         CALL GETWGHTP(Phi,ip-1+j,wghtp(j))
 100  CONTINUE
 
      CALL WGHAVE(rspp,wghtp,2,EA)
 
      RETURN
      END
**==getsmrsp.spg  processed by SPAG 4.50J  at 15:31 on 22 Dec 1994
 
      SUBROUTINE GETSMRSP(Ie,E,It,Ip,Smrsp)
      IMPLICIT NONE
C*** Start of declarations inserted by SPAG
      INTEGER i , icon
C*** End of declarations inserted by SPAG
      INTEGER Ie , It , Ip
      REAL E , Smrsp
 
      INCLUDE 'xrtrsp.inc'
 
      REAL xwrk(20) , ywrk(20)
      INTEGER nm , imt
      REAL ea_crt
      INTEGER iemin , iemax

      DATA nm, imt, ea_crt/3, 1, 130.0/
 
      IF ( (RSP(Ie,It,Ip).LE.ea_crt) .AND. (E.GT.2.4 .OR. E.LT.2.1) )
     &     THEN
         iemin = MAX(1,Ie-nm)
         IF ( iemin.EQ.1 ) THEN
            iemax = 2*nm + 1
         ELSE
            iemax = MIN(NENgy,Ie+nm)
         ENDIF
         IF ( iemax.EQ.NENgy ) iemin = NENgy - 2*nm - 1
         DO 50 i = iemin , iemax
            xwrk(i-iemin+1) = ENGy(i)
            ywrk(i-iemin+1) = RSP(i,It,Ip)
 50      CONTINUE
 
         CALL SMOOTH(xwrk,ywrk,iemax-iemin+1,E,Smrsp,imt)
 
      ELSE
         Ie = MAX(1,Ie)
c         write (6,*) e, engy(ie), engy(ie+1)
         CALL EA_INTERP(ENGy(Ie),ENGy(Ie+1),RSP(Ie,It,Ip),
     &                  RSP(Ie+1,It,Ip),E,Smrsp,icon)
      ENDIF
      RETURN
      END
**==getwghtt.spg  processed by SPAG 4.50J  at 15:31 on 22 Dec 1994
 
      SUBROUTINE GETWGHTT(Th,It,Wght)
      IMPLICIT NONE
      REAL Th , Wght
      INTEGER It
 
      INCLUDE 'xrtrsp.inc'
 
      IF ( THEta(It).EQ.Th ) THEN
         Wght = 1.0E6
      ELSE
         Wght = 1.0/ABS(THEta(It)-Th)
      ENDIF
      RETURN
      END
**==getwghtp.spg  processed by SPAG 4.50J  at 15:31 on 22 Dec 1994
 
      SUBROUTINE GETWGHTP(Ph,Ip,Wght)
      IMPLICIT NONE
      REAL Ph , Wght
      INTEGER Ip
 
      INCLUDE 'xrtrsp.inc'
      REAL wph
 
      wph = 45.0 - ABS(MOD(Ph+360.0,90.0)-45.0)
      IF ( PHI(Ip).EQ.wph ) THEN
         Wght = 1.0E6
      ELSE
         Wght = 1.0/ABS(PHI(Ip)-wph)
      ENDIF
      RETURN
      END
**==rdresp.spg  processed by SPAG 4.50J  at 15:31 on 22 Dec 1994
 
 
      SUBROUTINE RDRESP(Unt,Fname,Icon)
      IMPLICIT NONE
C*** Start of declarations inserted by SPAG
      INTEGER i , j , k , nn
C*** End of declarations inserted by SPAG
      INTEGER Unt , Icon
      CHARACTER Fname*(*)
 
c**************************************************************
c*                                                            *
c*    subroutine rdresp                                       *
c*   read XRT response matrix named 'fname' on the unit,'unt' *
c*                                                            *
c*    UNT (IN): unit number                                   *
c*    FNAME(IN): filne name of the RSP matrix                 *
c*    ICON(OUT): 0  normal end                                *
c*               else return code from ftool libraly          *
c*                                                            *
c*    Oct 16,'93    removed mid      H.Awaki                  *
c**************************************************************
 
      INCLUDE 'xrtrsp.inc'
 
c . . > ftools
      INTEGER block , extnum , htype
      INTEGER MAXCL
      PARAMETER (MAXCL=512)
      INTEGER nrows , tfields , varidat
      CHARACTER*70 tform(MAXCL) , ttype(MAXCL) , tunit(MAXCL)
      CHARACTER*70 extname
 
      INTEGER dtype(MAXCL) , repeat(MAXCL) , width
      LOGICAL anyf
 
      CHARACTER cmess*80
      INTEGER icon1
 
      CHARACTER*40 TASkname
      COMMON /TASK  / TASkname
 
      TASkname = 'xrt_ea'
 
      Icon = 0
 
c . . > step 1 open the FITS file, read only(0)
      CALL xsftop(Unt,Fname,0,block,Icon)
 
      IF ( Icon.NE.0 ) THEN
         cmess = 'unnable to open the XRT rsp file :'//Fname(1:46)
         GOTO 200
      ENDIF
 
c . . > move to the extension number
      extnum = 2
      CALL FTMAHD(Unt,extnum,htype,Icon)
      IF ( Icon.NE.0 ) THEN
         WRITE (cmess,99001) 'rd_resp: error moving to ext # :' , extnum
         CALL xwrite(cmess,10)
         GOTO 200
      ENDIF
 
      IF ( htype.EQ.2 ) THEN
c . . . . > read data format . .
         CALL FTGHBN(Unt,MAXCL,nrows,tfields,ttype,tform,tunit,extname,
     &               varidat,Icon)
         IF ( Icon.NE.0 ) THEN
            WRITE (cmess,99001) 'FTGHBN : status =' , Icon
            CALL xwrite(cmess,10)
            GOTO 200
         ENDIF
 
         DO 50 i = 1 , tfields
            CALL FTBNFM(tform(i),dtype(i),repeat(i),width,Icon)
 50      CONTINUE
 
c . . . . FILE FOMAT
c        300E : real*4   : ENERG_LO (keV)
c        300E : real*4   : ENERG_HI (keV)
c         21E : real*4   : THETA    (arcmin)
c          4E : real*4   : PHI      (degree)
c      25200E : real*4   : EFFAREA  (cm2)
 
c . . . . old version
c         1E  : real*4   : energy (keV)
c         1I  : integer*2: off-axis angle (aarcmin)
c         1I  : integer*2: azimuthal angle (degree)
c         1E  : real*4   : effective area (cm2)
 
         nn = 0
c . . . . . > read one line
         CALL FTGCVE(Unt,1,1,1,repeat(1),0.0,ENGy,anyf,Icon)
         CALL FTGCVE(Unt,3,1,1,repeat(3),0.0,THEta,anyf,Icon)
         CALL FTGCVE(Unt,4,1,1,repeat(4),0.0,PHI,anyf,Icon)
         DO 100 i = 1 , repeat(4)
            DO 80 j = 1 , repeat(3)
               DO 60 k = 1 , repeat(1)
                  nn = nn + 1
                  CALL FTGCVE(Unt,5,1,nn,1,0.0,RSP(k,j,i),anyf,Icon)
 60            CONTINUE
 80         CONTINUE
            NENgy = repeat(1)
            NTHeta = repeat(3)
            nphi = repeat(4)
 100     CONTINUE
      ENDIF
 
 200  CONTINUE
c     IF ( Icon.NE.0 ) CALL xwrite(cmess,10)
      icon1 = 0
      CALL FTCLOS(Unt,icon1)
      IF ( Icon.EQ.0 ) Icon = icon1
      RETURN
99001 FORMAT (a,i4)
      END
**==order.spg  processed by SPAG 4.50J  at 15:31 on 22 Dec 1994
 
      SUBROUTINE ORDER(Eorder)
      IMPLICIT NONE
      INTEGER Eorder(*)
 
      INCLUDE 'xrtrsp.inc'
 
      REAL en
      INTEGER i , j
 
      j = 1
      DO 100 i = 1 , 1200
         en = i*0.01 + 0.0001
         j = MAX(1,j-10)
         DO WHILE ( ENGy(j).LT.en )
            j = j + 1
         ENDDO
         Eorder(i) = j - 1
 100  CONTINUE
      RETURN
      END
**==interp.spg  processed by SPAG 4.50J  at 15:31 on 22 Dec 1994
 
 
      SUBROUTINE EA_INTERP(X1,X2,Y1,Y2,X,Y,Icn)
      IMPLICIT NONE
      REAL X1 , X2 , Y1 , Y2 , X , Y
      INTEGER Icn
 
      Icn = -1
      IF ( X1.NE.X2 ) THEN
         Icn = 0
         Y = (Y2-Y1)*(X-X1)/(X2-X1) + Y1
      ENDIF
      RETURN
      END
**==smooth.spg  processed by SPAG 4.50J  at 15:31 on 22 Dec 1994
 
      SUBROUTINE SMOOTH(X,Y,Ny,Xx,Smy,Imt)
      IMPLICIT NONE
      REAL X(*) , Y(*) , Smy , Xx
      INTEGER Ny , Imt
 
      INTEGER i
      REAL*8 sumy , sumx2 , sumx , sumxy , wghty , sumx4 , sumx3 , 
     &       sumx2y
      REAL*8 deta , detb , detc , det , a , b , c
 
      sumy = 0.0
      sumx2 = 0.0
      sumx = 0.0
      sumxy = 0.0
      wghty = 0.0
      sumx4 = 0.0
      sumx3 = 0.0
      sumx2y = 0.0
 
      IF ( Imt.EQ.0 ) THEN
         DO 50 i = 1 , Ny
            sumy = sumy + Y(i)
            wghty = wghty + 1.0
 50      CONTINUE
         Smy = sumy/wghty
      ELSEIF ( Imt.EQ.1 ) THEN
         DO 100 i = 1 , Ny
            sumy = sumy + Y(i)
            sumx = sumx + X(i)
            sumxy = sumxy + X(i)*Y(i)
            sumx2 = sumx2 + X(i)*X(i)
 100     CONTINUE
         deta = Ny*sumxy - sumx*sumy
         detb = sumy*sumx2 - sumx*sumxy
         det = Ny*sumx2 - sumx*sumx
         a = deta/det
         b = detb/det
         Smy = a*Xx + b
      ELSEIF ( Imt.EQ.2 ) THEN
         DO 150 i = 1 , Ny
            sumy = sumy + Y(i)
            sumx = sumx + X(i)
            sumxy = sumxy + X(i)*Y(i)
            sumx2 = sumx2 + X(i)*X(i)
            sumx2y = sumx2y + X(i)*X(i)*Y(i)
            sumx3 = sumx3 + X(i)*X(i)*X(i)
            sumx4 = sumx4 + X(i)*X(i)*X(i)*X(i)
 150     CONTINUE
c            write (6,*) sumx,sumx2,sumx3,sumx4,sumy,sumxy,sumx2y
         det = sumx4*sumx2*Ny + 2*sumx3*sumx*sumx2 - sumx2*sumx2*sumx2 - 
     &         sumx4*sumx*sumx - Ny*sumx3*sumx3
         deta = sumx2y*sumx2*Ny + sumx3*sumx*sumy + sumx2*sumxy*sumx - 
     &          sumx2*sumx2*sumy - sumx*sumx*sumx2y - sumx3*sumxy*Ny
         detb = sumx4*sumxy*Ny + sumx2y*sumx*sumx2 + sumx2*sumx3*sumy - 
     &          sumx2*sumxy*sumx2 - sumx*sumy*sumx4 - Ny*sumx2y*sumx3
         detc = sumx4*sumx2*sumy + sumx3*sumxy*sumx2 + 
     &          sumx2y*sumx3*sumx - sumx2y*sumx2*sumx2 - 
     &          sumx3*sumx3*sumy - sumx4*sumxy*sumx
c            write (6,*) DET,DETA,DETB,DETC
         a = deta/det
         b = detb/det
         c = detc/det
         Smy = a*Xx*Xx + b*Xx + c
      ENDIF
 
      RETURN
      END
**==wghave.spg  processed by SPAG 4.50J  at 15:31 on 22 Dec 1994
 
      SUBROUTINE WGHAVE(X,W,N,Ave)
      IMPLICIT NONE
C*** Start of declarations inserted by SPAG
      INTEGER i
C*** End of declarations inserted by SPAG
      REAL X(*) , W(*) , Ave
      INTEGER N
 
      REAL sum , wsum
 
      sum = 0.0
      wsum = 0.0
 
      DO 100 i = 1 , N
         sum = sum + X(i)*W(i)
         wsum = wsum + W(i)
 100  CONTINUE
      Ave = sum/wsum
      RETURN
      END
 
 
 
 
 
 
