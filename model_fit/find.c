void find(xx,n,x,j)
float xx[],x;
int n,*j;
{
   int ascnd,ju,jm,jl;

   jl=0;
   ju=n-1;
   ascnd=xx[n-1]>xx[0];
   while (ju-jl > 1) {
      jm=(ju+jl) >> 1;
      if ((x > xx[jm])== ascnd)
         jl=jm;
      else
         ju=jm;
   }
   *j=jl;
}

void findd(xx,n,x,j)
double xx[],x;
int n,*j;
{
   int ascnd,ju,jm,jl;

   jl=0;
   ju=n-1;
   ascnd=xx[n-1]>xx[0];
   if (ascnd) {
     if (x >= xx[ju]) {
      *j=ju;
      return;  
     }  
     if (x <= xx[jl]) {
      *j=jl;
      return;  
     }
   } else {
     if (x <= xx[ju]) {
      *j=ju;
      return;
     }
     if (x >= xx[jl]) {
      *j=jl;
      return;
     }
   }
   while (ju-jl > 1) {
      jm=(ju+jl) >> 1;
      if ((x > xx[jm])== ascnd)
         jl=jm;
      else
         ju=jm;
   }
   *j=jl;
}

void findl(xx,n,x,j)
float xx[],x;
int n,*j;
{
   int ascnd,ju,jm,jl;

   jl=0;
   ju=n-1;
   ascnd=xx[n-1]>xx[0];
   if (ascnd) {
     if (x >= xx[ju]) {
      *j=ju;
      return;
     }
     if (x <= xx[jl]) {
      *j=jl;
      return;
     }
   } else {
     if (x <= xx[ju]) {
      *j=ju;
      return;
     }
     if (x >= xx[jl]) {
      *j=jl;
      return;
     }
   }
   while (ju-jl > 1) {
      jm=(ju+jl) >> 1;
      if ((x > xx[jm])== ascnd)
         jl=jm;
      else
         ju=jm;
   }
   *j=jl;
}

void findu(xx,n,x,j)
float xx[],x;
int n,*j;
{
   int ascnd,ju,jm,jl;

   jl=0;
   ju=n-1;
   ascnd=xx[n-1]>xx[0];
   if (ascnd) {
     if (x >= xx[ju]) {
      *j=ju;
      return;
     }
     if (x <= xx[jl]) {
      *j=jl;
      return;
     }
   } else {
     if (x <= xx[ju]) {
      *j=ju;
      return;
     }
     if (x >= xx[jl]) {
      *j=jl;
      return;
     }
   }
   while (ju-jl > 1) {
      jm=(ju+jl) >> 1;
      if ((x > xx[jm])== ascnd)
         jl=jm;
      else
         ju=jm;
   }
   *j=ju;
}


void findc(xx,n,x,j)
float xx[],x;
int n,*j;
{
   int ascnd,ju,jm,jl;
   double v;

   jl=0;
   ju=n-1;
   ascnd=xx[n-1]>xx[0];
   if (ascnd) {
     if (x >= xx[ju]) {
      *j=ju;
      return;
     }
     if (x <= xx[jl]) {
      *j=jl;
      return;
     }
   } else {
     if (x <= xx[ju]) {
      *j=ju;
      return;
     }
     if (x >= xx[jl]) {
      *j=jl;
      return;
     }
   }
   while (ju-jl > 1) {
      jm=(ju+jl) >> 1;
      if ((x > xx[jm])== ascnd)
         jl=jm;
      else
         ju=jm;
   }
   v=(x-xx[jl])/(xx[jl+1]-xx[jl]);
   if (v>=0.5) *j=jl+1;
   else *j=jl; 
}

