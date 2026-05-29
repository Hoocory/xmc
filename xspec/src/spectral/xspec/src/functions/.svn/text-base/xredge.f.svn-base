
      SUBROUTINE xredge(ear, ne, param, ifl, photar, photer)
c
c Input variable
      INTEGER ne, ifl
      REAL ear(0:ne), param(2), photar(ne), photer(ne)
c
c	recedge	
c		see ADDITIVE for parameter descriptions
c	number of model parameters: 2
c		1	edgeE	the threshold energy
c		2	KT      plasma temperature
c	algorithm
c		m(e) = 0. for E<edgeE
c		m(e) = (1/KT)*exp(-(E-edgeE)/KT)) dE
c the norm is equal to the integrated number of counts under the line
c
      REAL*4 norm, kt, edge
      REAL*4 pold, pnew, ratio, edgetres, edgetres0
      REAl*4 efine(10), einc , pfintot, edgefin,pfin
      INTEGER*4 ie, i, j
      LOGICAl qedge
c
c
c If E > edgeE
      edge = param(1)
      kt= param(2)
      IF(kt.EQ.0)kt=0.001
      norm=1/kt
c
      edgetres0=(ear(0)-edge)/kt
      IF (edgetres0.GT.0) THEN
          pold=norm*exp(-edgetres0)
          qedge=.true.
      ELSE
          qedge=.FALSE.
      ENDIF
c
c calculate  ear(0)
      DO ie= 1, ne
         edgetres=(ear(ie)-edge)/kt
         IF(qedge) THEN
            ratio=1.
            pnew=norm*ratio*exp(-edgetres)
            photar(ie)=norm*0.5*(pold+pnew)*(ear(ie)-ear(ie-1))
            pold=pnew
         ELSEIF( edgetres. GT. 0.0) THEN
            qedge=.TRUE.  
            einc=ear(ie)-ear(ie-1)/10.
            do i=1,10
               efine(i)=ear(ie-1)+(i-1)*einc
               edgefin=(efine(i)-edge)/kt
               pfintot=0.
               j=0
               IF(edgefin.GT.0)THEN
                 pfin=norm*exp(-edgefin)
                 pfintot=pfintot+pfin
                 j=j+1
               ENDIF
            enddo
            pfintot=pfintot/float(j)
            photar(ie)=norm*pfintot*(ear(ie)-ear(ie-1))
            pold=pfintot
         ELSE
             photar(ie)= 0.
         ENDIF
      ENDDO
      RETURN
      END

