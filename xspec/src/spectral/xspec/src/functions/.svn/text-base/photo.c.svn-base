#ifndef g77Fortran
#define g77Fortran
#endif

#include "cfortran.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <sys/malloc.h>

FCALLSCSUB6(photo,PHOTO,photo,FLOATV,INT,FLOATV,INT,FLOATV,FLOATV);

#define sqr(X) ((X)*(X))
#define cube(X) ((X)*(X)*(X))
#define PI_ (3.141592653589793)
#define SMALL (1.e-6)
#define a0 (5.29177249e-9)          /* Bohr radius [cm] */
#define ccc (2.99792458e10)         /* speed of light [cm/s] */
#define eee (4.8032068e-10)         /* electron charge [esu] */
#define hhh (6.6260755e-27)         /* Planck's constant [cgs] */
#define me (9.1093897e-28)          /* electron mass [g] */
#define re (2.81794092e-13)         /* classical electron radius: e^2/m c^2 */
#define ge (2.)                     /* gyromagnetic ratio for the electron */
#define meeV (5.1099906e5)          /* electron mass [eV] */
#define eVtoergs (1.60217733e-12)   /* convert eV to ergs */
#define ergstoeV (1./eVtoergs)      /* convert ergs to eV */
#define AMconv (4.13413733134e16)   /* convert Einstein A_ij A.U.'s -> s^-1 */
#define TEMPERATURES (30)
#define EPS 1.0e-5
#define JMAX 22
#define JMAXP JMAX+1
#define K 5
#define FUNC(x) ((*func)(x))
#define SWAP(a,b) {double temp=(a);(a)=(b);(b)=temp;}
#define PI (3.141592653589793)

/* START */

void nrerror(error_text)
char error_text[];
{
   void exit();

   /*fprintf(stderr,"Numerical Recipes run-time error...\n");
   fprintf(stderr,"%s\n",error_text);
   fprintf(stderr,"...now exiting to system...\n");
   exit(1);*/
}


double *dvector(nl,nh)
int nl,nh;
{
   double *v;

   v=(double *)malloc((unsigned) (nh-nl+1)*sizeof(double));
   if (!v) nrerror("allocation failure in dvector()");
   return v-nl;
}

void free_dvector(v,nl,nh)
double *v;
int nl,nh;
{
   free((char*) (v+nl));
}

void free_matrix(m,nrl,nrh,ncl,nch)
double **m;
int nrl,nrh,ncl,nch;
{
   int i;

   for(i=nrh;i>=nrl;i--) free((char*) (m[i]+ncl));
   free((char*) (m+nrl));
}

double **convert_matrix(a,nrl,nrh,ncl,nch)
double *a;
int nrl,nrh,ncl,nch;
{
   int i,j,nrow,ncol;
   double **m;

   nrow=nrh-nrl+1;
   ncol=nch-ncl+1;
   m = (double **) malloc((unsigned) (nrow)*sizeof(double*));
   if (!m) nrerror("allocation failure in convert_matrix()");
   m -= nrl;
   for(i=0,j=nrl;i<=nrow-1;i++,j++) m[j]=a+ncol*i-ncl;
   return m;
}

void free_convert_matrix(b,nrl,nrh,ncl,nch)
double **b;
int nrl,nrh,ncl,nch;
{
   free((char*) (b+nrl));
}

double qromb(func,a,b)
double a,b;
double (*func)();
{
   double ss,dss,trapzd();
   double s[JMAXP+1],h[JMAXP+1];
   int j;
   void polint(),nrerror();

   h[1]=1.0;
   for (j=1;j<=JMAX;j++) {
      s[j]=trapzd(func,a,b,j);
      if (j >= K) {
         polint(&h[j-K],&s[j-K],K,0.0,&ss,&dss);
         if (fabs(dss) < EPS*fabs(ss)) return ss;
      }
      /*printf("%2d     %e\n",j,ss);*/
      s[j+1]=s[j];
      h[j+1]=0.25*h[j];
   }
   nrerror("Too many steps in routine QROMB");
   /*     printf("not accurate\n");*/
   return ss;
}

double trapzd(func,a,b,n)
double a,b;
double (*func)();                           /* ANSI: double (*func)(double); */
int n;
{
   double x,tnm,sum,del;
   static double s;
   static int it;
   int j;

   if (n == 1) {
      it=1;
      return (s=0.5*(b-a)*(FUNC(a)+FUNC(b)));
   } else {
      tnm=it;
      del=(b-a)/tnm;
      x=a+0.5*del;
      for (sum=0.0,j=1;j<=it;j++,x+=del) sum += FUNC(x);
      it *= 2;
      s=0.5*(s+(b-a)*sum/tnm);
      return s;
   }
}

void polint(xa,ya,n,x,y,dy)
double xa[],ya[],x,*y,*dy;
int n;
{
   int i,m,ns=1;
   double den,dif,dift,ho,hp,w;
   double *c,*d,*vector();
   void nrerror(),free_vector();

   dif=fabs(x-xa[1]);
   c=vector(1,n);
   d=vector(1,n);
   for (i=1;i<=n;i++) {
      if ( (dift=fabs(x-xa[i])) < dif) {
         ns=i;
         dif=dift;
      }
      c[i]=ya[i];
      d[i]=ya[i];
   }
   *y=ya[ns--];
   for (m=1;m<n;m++) {
      for (i=1;i<=n-m;i++) {
         ho=xa[i]-x;
         hp=xa[i+m]-x;
         w=c[i+1]-d[i];
         if ( (den=ho-hp) == 0.0) nrerror("Error in routine POLINT");
         den=w/den;
         d[i]=hp*den;
         c[i]=ho*den;
      }
      *y += (*dy=(2*ns < (n-m) ? c[ns+1] : d[ns--]));
   }
   free_vector(d,1,n);
   free_vector(c,1,n);
}

void spline(x,y,n,yp1,ypn,y2)
double x[],y[],yp1,ypn,y2[];
int n;
{
   int i,k;
   double p,qn,sig,un,*u,*vector();
   void free_vector();

   u=vector(1,n-1);
   if (yp1 > 0.99e30)
      y2[1]=u[1]=0.0;
   else {
      y2[1] = -0.5;
      u[1]=(3.0/(x[2]-x[1]))*((y[2]-y[1])/(x[2]-x[1])-yp1);
   }
   for (i=2;i<=n-1;i++) {
      sig=(x[i]-x[i-1])/(x[i+1]-x[i-1]);
      p=sig*y2[i-1]+2.0;
      y2[i]=(sig-1.0)/p;
      u[i]=(y[i+1]-y[i])/(x[i+1]-x[i]) - (y[i]-y[i-1])/(x[i]-x[i-1]);
      u[i]=(6.0*u[i]/(x[i+1]-x[i-1])-sig*u[i-1])/p;
   }
   if (ypn > 0.99e30)
      qn=un=0.0;
   else {
      qn=0.5;
      un=(3.0/(x[n]-x[n-1]))*(ypn-(y[n]-y[n-1])/(x[n]-x[n-1]));
   }
   y2[n]=(un-qn*u[n-1])/(qn*y2[n-1]+1.0);
   for (k=n-1;k>=1;k--)
      y2[k]=y2[k]*y2[k+1]+u[k];
   free_vector(u,1,n-1);
}

void splint(xa,ya,y2a,n,x,y)
double xa[],ya[],y2a[],x,*y;
int n;
{
   int klo,khi,k;
   double h,b,a;
   void nrerror();

   klo=1;
   khi=n;
   while (khi-klo > 1) {
      k=(khi+klo) >> 1;
      if (xa[k] > x) khi=k;
      else klo=k;
   }
   h=xa[khi]-xa[klo];
   if (h == 0.0) nrerror("Bad XA input to routine SPLINT");
   a=(xa[khi]-x)/h;
   b=(x-xa[klo])/h;
   *y=a*ya[klo]+b*ya[khi]+((a*a*a-a)*y2a[klo]+(b*b*b-b)*y2a[khi])*(h*h)/6.0;
}

void gaussj(a,n,b,m)
double **a,**b;
int n,m;
{
   int *indxc,*indxr,*ipiv;
   int i,icol,irow,j,k,l,ll,*ivector();
   double big,dum,pivinv;
   void nrerror(),free_ivector();

   indxc=ivector(1,n);
   indxr=ivector(1,n);
   ipiv=ivector(1,n);
   for (j=1;j<=n;j++) ipiv[j]=0;
   for (i=1;i<=n;i++) {
      big=0.0;
      for (j=1;j<=n;j++)
         if (ipiv[j] != 1)
            for (k=1;k<=n;k++) {
               if (ipiv[k] == 0) {
                  if (fabs(a[j][k]) >= big) {
                     big=fabs(a[j][k]);
                     irow=j;
                     icol=k;
                  }
               } else if (ipiv[k] > 1) nrerror("GAUSSJ: Singular Matrix-1");
            }
      ++(ipiv[icol]);
      if (irow != icol) {
         for (l=1;l<=n;l++) SWAP(a[irow][l],a[icol][l])
         for (l=1;l<=m;l++) SWAP(b[irow][l],b[icol][l])
      }
      indxr[i]=irow;
      indxc[i]=icol;
      if (a[icol][icol] == 0.0) nrerror("GAUSSJ: Singular Matrix-2");
      pivinv=1.0/a[icol][icol];
      a[icol][icol]=1.0;
      for (l=1;l<=n;l++) a[icol][l] *= pivinv;
      for (l=1;l<=m;l++) b[icol][l] *= pivinv;
      for (ll=1;ll<=n;ll++)
         if (ll != icol) {
            dum=a[ll][icol];
            a[ll][icol]=0.0;
            for (l=1;l<=n;l++) a[ll][l] -= a[icol][l]*dum;
            for (l=1;l<=m;l++) b[ll][l] -= b[icol][l]*dum;
         }
   }
   for (l=n;l>=1;l--) {
      if (indxr[l] != indxc[l])
         for (k=1;k<=n;k++)
            SWAP(a[k][indxr[l]],a[k][indxc[l]]);
   }
   free_ivector(ipiv,1,n);
   free_ivector(indxr,1,n);
   free_ivector(indxc,1,n);
}

double voigt(alpha,v)
double alpha,v;
{
  int i;
  double *a,*b,*c;
  double v2,v3,fac1,fac2;
  double p1,p2,p3,p4,p5,p6,p7;
  double o1,o2,o3,o4,o5,o6,o7;
  double q1,q2;
  double r1,r2;
  double H;
 
  a=dvector(1,7);
  b=dvector(1,7);
  c=dvector(1,7);

  a[1]=122.607931777104326;
  a[2]=214.382388694706425;
  a[3]=181.928533092181549;
  a[4]=93.155580458134410;
  a[5]=30.180142196210589;   
  a[6]=5.912626209773153;
  a[7]=0.564189583562615;

  b[1]=122.607931773875350;
  b[2]=352.730625110963558;
  b[3]=457.334478783897737;
  b[4]=348.703917719495792;
  b[5]=170.354001821091472;
  b[6]=53.992906912940207;
  b[7]=10.479857114260399;
  
  c[1]=0.5641641;
  c[2]=0.8718681;
  c[3]=1.474395;
  c[4]=-19.57862;
  c[5]=802.4513;
  c[6]=-4850.316;
  c[7]=8031.468;
  
  if (alpha <= .001 && v >= 2.5) {
    v2   = v * v;
    v3   = 1.0;
    fac1 = c[1];
    fac2 = c[1] * (v2 - 1.0);
      
    for (i=1;i<=7;++i) {
      v3     = v3 * v2;
      fac1 = fac1 + c[i] / v3;
      fac2 = fac2 + c[i] / v3 * (v2 - (double) i);
    }
    
    H = exp(-v2) * (1. + sqr(alpha) * (1. - 2.*v2)) + fac1 * (alpha/v2);
    
  } else { 
    p1 = alpha;
    o1 = -v;
    p2 = (p1 * alpha + o1 * v);
    o2 = (o1 * alpha - p1 * v);
    p3 = (p2 * alpha + o2 * v);
    o3 = (o2 * alpha - p2 * v);
    p4 = (p3 * alpha + o3 * v);
    o4 = (o3 * alpha - p3 * v);
    p5 = (p4 * alpha + o4 * v);
    o5 = (o4 * alpha - p4 * v);
    p6 = (p5 * alpha + o5 * v);
    o6 = (o5 * alpha - p5 * v);
    p7 = (p6 * alpha + o6 * v);
    o7 = (o6 * alpha - p6 * v);
    
    q1 = a[1] + p1 * a[2] + p2 * a[3] + p3 * a[4] +
      p4 * a[5] + p5 * a[6] + p6 * a[7];
    r1 =        o1 * a[2] + o2 * a[3] + o3 * a[4] +
      o4 * a[5] + o5 * a[6] + o6 * a[7];
    q2 = b[1] + p1 * b[2] + p2 * b[3] + p3 * b[4] +
      p4 * b[5] + p5 * b[6] + p6 * b[7] + p7;
    r2 =        o1 * b[2] + o2 * b[3] + o3 * b[4] +
      o4 * b[5] + o5 * b[6] + o6 * b[7] + o7;
    
    H = (q1 * q2 + r1 * r2) / (q2 * q2 + r2 * r2);
  }

  free_dvector(a,1,7);
  free_dvector(b,1,7);
  free_dvector(c,1,7);
  
  return H;
}

void mrqmin(x,y,sig,ndata,a,ma,lista,mfit,covar,alpha,chisq,funcs,alamda)
double x[],y[],sig[],a[],**covar,**alpha,*chisq,*alamda;
int ndata,ma,lista[],mfit;
void (*funcs)();
{
   int k,kk,j,ihit;
   static double *da,*atry,**oneda,*beta,ochisq;
   double *vector(),**matrix();
   void mrqcof(),gaussj(),covsrt(),nrerror(),free_matrix(),free_vector();

   if (*alamda < 0.0) {
      oneda=matrix(1,mfit,1,1);
      atry=vector(1,ma);
      da=vector(1,ma);
      beta=vector(1,ma);
      kk=mfit+1;
      for (j=1;j<=ma;j++) {
         ihit=0;
         for (k=1;k<=mfit;k++)
            if (lista[k] == j) ihit++;
	 if (ihit == 0) lista[kk++]=j;
         else if (ihit > 1) nrerror("Bad LISTA permutation in MRQMIN-1");
      }
      if (kk != ma+1) nrerror("Bad LISTA permutation in MRQMIN-2");
      *alamda=0.001;
      mrqcof(x,y,sig,ndata,a,ma,lista,mfit,alpha,beta,chisq,funcs);
      ochisq=(*chisq);
   }
   for (j=1;j<=mfit;j++) {
      for (k=1;k<=mfit;k++) covar[j][k]=alpha[j][k];
      covar[j][j]=alpha[j][j]*(1.0+(*alamda));
      oneda[j][1]=beta[j];
   }
   gaussj(covar,mfit,oneda,1);
   for (j=1;j<=mfit;j++)
      da[j]=oneda[j][1];
   if (*alamda == 0.0) {
      covsrt(covar,ma,lista,mfit);
      free_vector(beta,1,ma);
      free_vector(da,1,ma);
      free_vector(atry,1,ma);
      free_matrix(oneda,1,mfit,1,1);
      return;
   }
   for (j=1;j<=ma;j++) atry[j]=a[j];
   for (j=1;j<=mfit;j++)
      atry[lista[j]] = a[lista[j]]+da[j];
   mrqcof(x,y,sig,ndata,atry,ma,lista,mfit,covar,da,chisq,funcs);
   if (*chisq < ochisq) {
      *alamda *= 0.1;
      ochisq=(*chisq);
      for (j=1;j<=mfit;j++) {
         for (k=1;k<=mfit;k++) alpha[j][k]=covar[j][k];
         beta[j]=da[j];
         a[lista[j]]=atry[lista[j]];
      }
   } else {
      *alamda *= 10.0;
      *chisq=ochisq;
      }
   return;
}

void mrqcof(x,y,sig,ndata,a,ma,lista,mfit,alpha,beta,chisq,funcs)
double x[],y[],sig[],a[],**alpha,beta[],*chisq;
int ndata,ma,lista[],mfit;
void (*funcs)();   /* ANSI: void (*funcs)(double,double *,double *,double *,int); */
{
   int k,j,i;
   double ymod,wt,sig2i,dy,*dyda,*vector();
   void free_vector();

   dyda=vector(1,ma);
   for (j=1;j<=mfit;j++) {
      for (k=1;k<=j;k++) alpha[j][k]=0.0;
      beta[j]=0.0;
   }
   *chisq=0.0;
   for (i=1;i<=ndata;i++) {
      (*funcs)(x[i],a,&ymod,dyda,ma);
      sig2i=1.0/(sig[i]*sig[i]);
      dy=y[i]-ymod;
      for (j=1;j<=mfit;j++) {
         wt=dyda[lista[j]]*sig2i;
         for (k=1;k<=j;k++)
            alpha[j][k] += wt*dyda[lista[k]];
         beta[j] += dy*wt;
     }
      (*chisq) += dy*dy*sig2i;
   }
   for (j=2;j<=mfit;j++)
      for (k=1;k<=j-1;k++) alpha[k][j]=alpha[j][k];
   free_vector(dyda,1,ma);
}

void covsrt(covar,ma,lista,mfit)
double **covar;
int ma,lista[],mfit;
{
   int i,j;
   double swap;

   for (j=1;j<ma;j++)
      for (i=j+1;i<=ma;i++) covar[i][j]=0.0;
   for (i=1;i<mfit;i++)
      for (j=i+1;j<=mfit;j++) {
         if (lista[j] > lista[i])
            covar[lista[j]][lista[i]]=covar[i][j];
         else
            covar[lista[i]][lista[j]]=covar[i][j];
      }
   swap=covar[1][1];
   for (j=1;j<=ma;j++) {
      covar[1][j]=covar[j][j];
      covar[j][j]=0.0;
   }
   covar[lista[1]][lista[1]]=swap;
   for (j=2;j<=mfit;j++) covar[lista[j]][lista[j]]=covar[1][j];
   for (j=2;j<=ma;j++)
      for (i=1;i<=j-1;i++) covar[i][j]=covar[j][i];
}

/* FINISH */


struct VERNER_STRUCT {
  double Eth;
  double Emax;
  double Ezero;
  double s0;
  double ya;
  double P;
  double yw;
  double y0;
  double y1;
};

double GAMMA=1.7;
double L_EMIN,L_EMAX; /* intrinsic luminosity [eV] range */
double LNORM=1.; /* L(E)=LNORM*exp(-GAMMA) */

int SPECBINS; /* total # of bins */

double *E_array,*E_spectrum,*abs_spectrum,*exc_spectrum,*rec_spectrum;
double *int_array,*int_array2;

double *Tvec,*Yvec,*Yvec2;

double L(double E);         /* nuclear power-law continuum */
double vernerph(struct VERNER_STRUCT verner, double E); /* verner photoionization sigma */
double excitsigma(double E0, double OSCILLATOR,double DELTANUD,double ALPHA, double E);
double maxwell(double Te, double kT, double NORM);
double recombination(struct VERNER_STRUCT vioniz, double kT, double E);
double integrand(double E);
double loglinestrength(double logkT);
double gauss(double s,double x);   /* norm. gaussian: 1/sqrt(2*PI)/s e^(-x^2/2*s^2) */

int photo
(float *ear,int ne,float *param,int ifl,float *photar,float *photer);

/*main(int argc, char *argv[])
{
  int i;
  int ne=10000;
  int ifl;
  float ear[ne],param[56];
  float photar[ne];
  float photer[ne];
  FILE *output;

  param[0]=1.7;   
  param[1]=1.e14; 
  param[2]=13.6;
  param[3]=1e5;
  param[4]=0.1;   
  param[5]=200.;
  param[6]=400.;
  param[7]=1.44e7;
  param[8]= 8.e17;
  param[9]= 4.;
  param[10]= 9.e17;
  param[11]= 4.;
  param[12]= 6.e17;
  param[13]= 4.;
  param[14]= 6.e17;
  param[15]= 4.;
  param[16]= 1.e18;
  param[17]= 4.;
  param[18]= 1.1e18;
  param[19]= 4.;
  param[20]= 3.e17;
  param[21]= 4.;
  param[22]= 2.5e17;
  param[23]= 4.;
  param[24]= 2.e17;
  param[25]= 4.;
  param[26]= 2.e17;
  param[27]= 4.;
  param[28]= 0.;
  param[29]= 4.;
  param[30]= 0.;
  param[31]= 4.;
  param[32]= 2.e17;
  param[33]= 4.;
  param[34]= 2.e17;
  param[35]= 4.;
  param[36]= 0.;
  param[37]= 4.;
  param[38]= 0.;
  param[39]= 4.;
  param[40]= 0.;
  param[41]= 4.;
  param[42]= 0.;
  param[43]= 4.;
  param[44]= 0.;
  param[45]= 4.;
  param[46]= 0.;
  param[47]= 4.;
  param[48]= 0.;
  param[49]= 4.;
  param[50]= 0.;
  param[51]= 4.;
  param[52]= 0.; 
  param[53]= 2.; 
  param[54]= 1.; 
  param[55]=0.00001;
  param[56]=10000.;
  param[57]=40000.;
  param[58]=1.;

  for (i=1;i<=ne;++i) ear[i]=2.5*((double) i)/((double) ne);

  photo(ear,ne,param,ifl,photar,photer);

  output=fopen("output.qdp","w");
  for (i=1;i<=ne;++i) fprintf(output,"%e   %e\n",ear[i],photar[i]);
  fclose(output);  

  return;
}*/


int photo
(float *ear,int ne,float *param,int ifl,float *photar,float *photer)
{
  //ear[0] -> ear[ne]   in keV
  //photar[0] -> photar[ne-1]  
  //photar[i] = [photons/cm^2/s] for bin ear[i] -> ear[i+1]
  //param[0]->param[TOTAL-1]   gives XSPEC parameters from 1 to TOTAL.

  struct VERNER_STRUCT ionizsigma[27][27];

  struct HYDROGEN_STRUCT {
    double lambda[8];
    double f[8];
    double A[8];
    double b[8]; /* branching ratios? */
  };
  struct HYDROGEN_STRUCT hydrogen[27];
  
  struct HELIUM_STRUCT {
    double lambda[11];
    double f[11];
    double A[11];
    double b[11]; /* branching ratios? */
  };
  struct HELIUM_STRUCT helium[27];
  
  struct H_REC_STRUCT {
    double T[TEMPERATURES+1];
    double lines[6][TEMPERATURES+1];
    double rrc[TEMPERATURES+1];
    double C[TEMPERATURES+1];
  };
  struct H_REC_STRUCT H_rec[27];
  
  struct HE_REC_STRUCT {
    double T[TEMPERATURES];
    double lines[9][TEMPERATURES+1];
    double rrc[TEMPERATURES+1];
    double C[TEMPERATURES+1];
  };
  struct HE_REC_STRUCT He_rec[27];
  
  struct HIGHER_ORDER_STRUCT {
    double lambda[101];
    double f[101];
  };
  struct HIGHER_ORDER_STRUCT highn[27][3];

  double kT,RECNORM;

  double grounddeg[3],leveldeg[3][11],freedeg[3];

  int verbose;

  double earlo,earhi;
  
  double *Labsorb;

  double *tau;
  double **Nion,**Tion;

  int HIGHN=50;

  double **Hcrosssection,**Hecrosssection,**Hionizsigmaconv,**Heionizsigmaconv,*ionizsigmatemp,*spectrumtemp,*tau_exc;

  double f_COVERING, sigmav_rad, sigmav_trans;

  double EBIN,EMIN,EMAX; /* range of spectrum in [eV] */
  
  int ELEMENTS=11;

  double E0,DELTANUD,ALPHA,OSCILLATOR;

  int ijunk;
  double djunk;
  char sjunk[50];
  int i,j,k,n;
  double L_X,D;
  int element,electron;
  int LINE;
  double WAVE,AMtemp,fMtemp;
  double Eth,Emax,Ezero,s0,ya,P,yw,y0,y1;
  double ga;
  int type;
  double Etemp,Ttemp,atemp,btemp,ctemp,dtemp,etemp,ftemp,itemp,rtemp,rrctemp,Ctemp;
  double R,strength;

  int *list;
  double intMIN,intMAX,THRESHOLD;

  char name[]="LMODDIR";
  char *LMODDIR;

  double **H_excite, **He_excite;
  double **R_ionize;

  double redshift;
  int fileincr;

  double V,Vlim,Hlow=1.e-5,Elo,Ehi; /* Voigt function param.'s */
  double SUMlo,SUMhi;

  double *ABUND,*oshe,oscillatornorm;

  int klo,khi,DIST,jlow,jhigh;
  double crosstemp,spectemp;

  double E_redshift;

  FILE *vernerphoto,*linedat,*highnfile,*H_recfile,*He_recfile,*specfile;
  char *vernerphoto_name,*linedat_name,*highnfile_name,*H_recfile_name,*He_recfile_name,*specfile_name;

  /* FILE NAMES */
  vernerphoto_name=malloc(200);
  linedat_name=malloc(200);
  highnfile_name=malloc(200);
  H_recfile_name=malloc(200);
  He_recfile_name=malloc(200);
  specfile_name=malloc(20);

  /* Initialize the model array */
  for (i=0;i<ne;++i) photar[i] = 0.;

  Nion=dmatrix(1,26,1,2);
  Tion=dmatrix(1,26,1,2);
  for (i=1;i<=26;++i) for (j=1;j<=2;++j) {Nion[i][j]=0.;Tion[i][j]=0.;}

  //  printf("Reading in Parameters ...\n");
  GAMMA = param[0];
  L_X = 1.e30*param[1];  /* convert to [1e30 ergs/s] to [ergs/s] */
  L_EMIN = param[2];
  L_EMAX = param[3];
  f_COVERING = param[4];
  sigmav_rad = 1e5*param[5]; /* convert [km/s] to [cm/s] */
  sigmav_trans = 1e5*param[6]; /* convert [km/s] to [cm/s] */
  D = 3.e18*param[7];  /* convert [pc] to [cm] */
  Nion[6][2] = param[8];
  Tion[6][2] = param[9];
  Nion[6][1] = param[10];
  Tion[6][1] = param[11];
  Nion[7][2] = param[12];
  Tion[7][2] = param[13];
  Nion[7][1] = param[14];
  Tion[7][1] = param[15];
  Nion[8][2] = param[16];
  Tion[8][2] = param[17];
  Nion[8][1] = param[18];
  Tion[8][1] = param[19];
  Nion[10][2] = param[20];
  Tion[10][2] = param[21];
  Nion[10][1] = param[22];
  Tion[10][1] = param[23];
  Nion[12][2] = param[24];
  Tion[12][2] = param[25];
  Nion[12][1] = param[26];
  Tion[12][1] = param[27];
  Nion[13][2] = param[28];
  Tion[13][2] = param[29];
  Nion[13][1] = param[30];
  Tion[13][1] = param[31];
  Nion[14][2] = param[32];
  Tion[14][2] = param[33];
  Nion[14][1] = param[34];
  Tion[14][1] = param[35];
  Nion[16][2] = param[36];
  Tion[16][2] = param[37];
  Nion[16][1] = param[38];
  Tion[16][1] = param[39];
  Nion[18][2] = param[40];
  Tion[18][2] = param[41];
  Nion[18][1] = param[42];
  Tion[18][1] = param[43];
  Nion[20][2] = param[44];
  Tion[20][2] = param[45];
  Nion[20][1] = param[46];
  Tion[20][1] = param[47];
  Nion[26][2] = param[48];
  Tion[26][2] = param[49];
  Nion[26][1] = param[50];
  Tion[26][1] = param[51];
  redshift = param[52];
  type = (int) param[53];
  fileincr = (int) param[54];
  EMIN=param[55];
  EMAX=param[56];
  SPECBINS=(int) param[57];
  verbose = (int) param[58];
  /* see above for SPECBINS,EMAX,EMIN definition */

  ABUND=dvector(1,30);
  oshe=dvector(1,30);
  E_array=dvector(1,SPECBINS);       /* energy axis */
  E_spectrum=dvector(1,SPECBINS);    /* spectrum */
  abs_spectrum=dvector(1,SPECBINS);    /* pure absorption spectrum */
  exc_spectrum=dvector(1,SPECBINS);    /* photoexcitation spectrum */
  rec_spectrum=dvector(1,SPECBINS);    /* recombination spectrum */
  tau=dvector(1,SPECBINS);           /* total opacity in all ions */
  tau_exc=dvector(1,SPECBINS);           /* total opacity in all ions */
  Labsorb=dvector(1,SPECBINS);    
  int_array=dvector(1,SPECBINS);  
  int_array2=dvector(1,SPECBINS); 
  Hcrosssection=dmatrix(1,26,1,SPECBINS);
  Hecrosssection=dmatrix(1,26,1,SPECBINS);
  Hionizsigmaconv=dmatrix(1,26,1,SPECBINS);
  Heionizsigmaconv=dmatrix(1,26,1,SPECBINS);
  ionizsigmatemp=dvector(1,SPECBINS);
  spectrumtemp=dvector(1,SPECBINS);
  H_excite=dmatrix(1,26,1,6);
  He_excite=dmatrix(1,26,1,9);
  R_ionize=dmatrix(1,26,1,2);
  list=ivector(1,ELEMENTS);
  Tvec=dvector(1,TEMPERATURES);
  Yvec=dvector(1,TEMPERATURES);
  Yvec2=dvector(1,TEMPERATURES);

  // printf("Reading in Abundances and He-like Oscillator Strengths ...\n");
  ABUND[1]=1.;       oshe[1]=cube(10.)*.00312;
  ABUND[2]=9.77e-2;  oshe[2]=cube(10.)*.00312;
  ABUND[3]=1.45e-11; oshe[3]=cube(10.)*.00312;
  ABUND[4]=1.15e-11; oshe[4]=cube(10.)*.00312;
  ABUND[5]=3.98e-8;  oshe[5]=cube(10.)*.00312;
  ABUND[6]=3.63e-4;  oshe[6]=cube(10.)*.00312;
  ABUND[7]=1.12e-4;  oshe[7]=cube(10.)*.00313;
  ABUND[8]=4.89e-4;  oshe[8]=cube(10.)*.00314;
  ABUND[9]=3.63e-8;  oshe[9]=cube(10.)*.00315;
  ABUND[10]=1.23e-4; oshe[10]=cube(10.)*.00316;
  ABUND[11]=2.14e-8; oshe[11]=cube(10.)*.00318;
  ABUND[12]=3.80e-5; oshe[12]=cube(10.)*.00319;
  ABUND[13]=2.95e-6; oshe[13]=cube(10.)*.00320;
  ABUND[14]=3.55e-5; oshe[14]=cube(10.)*.00320;
  ABUND[15]=2.82e-7; oshe[15]=cube(10.)*.00320;
  ABUND[16]=1.62e-5; oshe[16]=cube(10.)*.00320;
  ABUND[17]=3.16e-7; oshe[17]=cube(10.)*.00321;
  ABUND[18]=3.63e-6; oshe[18]=cube(10.)*.00321;
  ABUND[19]=1.32e-7; oshe[19]=cube(10.)*.00321;
  ABUND[20]=2.29e-6; oshe[20]=cube(10.)*.00321;
  ABUND[21]=1.26e-9; oshe[21]=cube(10.)*.00321;
  ABUND[22]=9.77e-8; oshe[22]=cube(10.)*.00321;
  ABUND[23]=1.00e-8; oshe[23]=cube(10.)*.00321;
  ABUND[24]=4.68e-7; oshe[24]=cube(10.)*.00321;
  ABUND[25]=2.45e-7; oshe[25]=cube(10.)*.00321;
  ABUND[26]=4.68e-5; oshe[26]=cube(10.)*.00321;
  ABUND[27]=8.32e-8; oshe[27]=cube(10.)*.00321;
  ABUND[28]=1.78e-6; oshe[28]=cube(10.)*.00321;
  ABUND[29]=1.62e-8; oshe[29]=cube(10.)*.00321;
  ABUND[30]=3.98e-8; oshe[30]=cube(10.)*.00321;

  /* C,N,O,Ne,Mg,Al,Si,S,Ar,Ca,Fe */
  list[1]=6;
  list[2]=7;
  list[3]=8;
  list[4]=10;
  list[5]=12;
  list[6]=13;
  list[7]=14;
  list[8]=16;
  list[9]=18;
  list[10]=20;
  list[11]=26;

  /* uniformly-spaced energy bin size */
  EBIN=(EMAX-EMIN)/((double) SPECBINS);
  for (i=1;i<=SPECBINS;++i) {
    E_array[i]=((double) i-0.5)*EBIN+EMIN;
  }
  
  LMODDIR=getenv(name);
  //printf("LMODDIR = %s\n",LMODDIR);

  /* for velocity convolution out to >= 4 sigma */
  DIST=(int) (4.*sigmav_rad/ccc*EMAX/EBIN); /*  +/-4 sigma */
  if (verbose) printf("DIST = %d\n",DIST);
  
  /* Normalize intrinsic power law */
  if (GAMMA != 2.) LNORM=L_X*ergstoeV*(2.-GAMMA)/(pow(L_EMAX,2.-GAMMA)-pow(L_EMIN,2.-GAMMA)); 
  else LNORM=L_X*ergstoeV/log(L_EMAX/L_EMIN);

  //printf("Reading in Photoionization Cross Sections (Verner) ... \n");
  sprintf(vernerphoto_name,"%s/photo_dat/verner_photo.dat",LMODDIR);
  vernerphoto=fopen(vernerphoto_name,"r");
  while (fscanf(vernerphoto,"%d%d%lf%lf%lf%lf%lf%lf%lf%lf%lf",&element,&electron,&Eth,&Emax,&Ezero,&s0,&ya,&P,&yw,&y0,&y1)!=EOF) {
    ionizsigma[element][electron].Eth=Eth;
    ionizsigma[element][electron].Emax=Emax;
    ionizsigma[element][electron].Ezero=Ezero;
    ionizsigma[element][electron].s0=s0;
    ionizsigma[element][electron].ya=ya;
    ionizsigma[element][electron].P=P;
    ionizsigma[element][electron].yw=yw;
    ionizsigma[element][electron].y0=y0;
    ionizsigma[element][electron].y1=y1;
  }
  fclose(vernerphoto);
  if (verbose) printf("Determining Velocity-Convolved Photoionization Cross Sections and Opacity ...\n");
  /* Photoionization opacity */
  for (element=1;element<=26;++element) {
    for (electron=1;electron<=2;++electron) {
      if (Nion[element][electron]) {
	/* FIXME!:  Need to convolve with velocity distribution */
	for (k=1;k<=SPECBINS;++k) ionizsigmatemp[k]=vernerph(ionizsigma[element][electron],E_array[k]);
	THRESHOLD=ionizsigma[element][electron].Eth;
	/* To convolve only near photoelectric edge to speed up calculation */
	klo=(int) (((THRESHOLD-EMIN+0.5*EBIN)/EBIN)-4.*(double) DIST);
	//khi=(int) (((1.1*THRESHOLD-EMIN+0.5*EBIN)/EBIN)+4.*(double) DIST);
	khi=klo+10*DIST;
	if (khi<1) klo=1;
	if (khi>SPECBINS) khi=SPECBINS;
	if (electron==1) {
	  for (k=klo;k<=khi;++k) {
	    if (k<=DIST) {jlow = 1;      jhigh = k+DIST;} 
	    else         {jlow = k-DIST; jhigh = k+DIST;}
	    if (jlow<1) jlow=1;
	    if (jhigh>SPECBINS) jhigh=SPECBINS;
	    for (n=jlow;n<=jhigh;++n) {
	      crosstemp=EBIN/(E_array[k])*gauss(sigmav_rad/ccc,(E_array[n]-E_array[k])/E_array[k])*ionizsigmatemp[n];
	      Hionizsigmaconv[element][k]+=crosstemp;
	    }
	  }
	  for (k=khi+1;k<SPECBINS;++k) Hionizsigmaconv[element][k]=ionizsigmatemp[k];
	  for (k=1;k<=SPECBINS;++k) tau[k]+=Nion[element][electron]*Hionizsigmaconv[element][k];
	} else if (electron==2) {
	  for (k=klo;k<=khi;++k) {
	    if (k<=DIST) {jlow = 1;      jhigh = k+DIST;} 
	    else         {jlow = k-DIST; jhigh = k+DIST;}
	    if (jlow<1) jlow=1;
	    if (jhigh>SPECBINS) jhigh=SPECBINS;
	    for (n=jlow;n<=jhigh;++n) {
	      crosstemp=EBIN/(E_array[k])*gauss(sigmav_rad/ccc,(E_array[n]-E_array[k])/E_array[k])*ionizsigmatemp[n];
	      Heionizsigmaconv[element][k]+=crosstemp;
	    }
	  }
	  for (k=khi+1;k<SPECBINS;++k) Heionizsigmaconv[element][k]=ionizsigmatemp[k];
	  for (k=1;k<=SPECBINS;++k) tau[k]+=Nion[element][electron]*Heionizsigmaconv[element][k];
	}
      }
    }
  }

  if (verbose) printf("Determining LOW-n Photoexcitation Cross Sections & Opacity ...\n");
  grounddeg[1]=2.;
  freedeg[1]=1.;
  for (i=1;i<=6;++i) leveldeg[1][i]=6.;
  grounddeg[2]=1.;
  freedeg[2]=2.;
  for (i=3;i<=8;++i) leveldeg[2][i]=3.;
  sprintf(linedat_name,"%s/photo_dat/line.dat",LMODDIR);
  linedat=fopen(linedat_name,"r");
  while(fscanf(linedat,"%s%d%d%d%s%lf%s%lf%lf",sjunk,&element,&electron,&LINE,sjunk,&WAVE,sjunk,&AMtemp,&fMtemp) != EOF) {
    if (electron == 1) {
      hydrogen[element].lambda[LINE]=WAVE;
      hydrogen[element].A[LINE]=AMtemp;
      hydrogen[element].f[LINE]=fMtemp;
      if (Nion[element][electron] && fMtemp && LINE <= 4) {
	E0=1000.*12.3984244/hydrogen[element].lambda[LINE];
	OSCILLATOR=hydrogen[element].f[LINE];
	ga=leveldeg[electron][LINE]*hydrogen[element].A[LINE]/(3.*grounddeg[electron]*hydrogen[element].f[LINE]);
	DELTANUD=sqrt(2.)*sigmav_rad/ccc*(E0*eVtoergs/hhh);
	ALPHA=ga/(4.*PI_*DELTANUD);
	for (k=1;k<=SPECBINS;++k) {
	  Hcrosssection[element][k]+=excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	  tau[k]+=Nion[element][electron]*excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	  tau_exc[k]+=Nion[element][electron]*excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	}
      }
    } else if (electron == 2) {
      helium[element].lambda[LINE]=WAVE;
      helium[element].A[LINE]=AMtemp;
      helium[element].f[LINE]=fMtemp;
      if (Nion[element][electron] && fMtemp  && LINE <= 6) {
	E0=1000.*12.3984244/helium[element].lambda[LINE];
	OSCILLATOR=helium[element].f[LINE];
	ga=leveldeg[electron][LINE]*helium[element].A[LINE]/(3.*grounddeg[electron]*helium[element].f[LINE]);
	DELTANUD=sqrt(2.)*sigmav_rad/ccc*(E0*eVtoergs/hhh);
	ALPHA=ga/(4.*PI_*DELTANUD);
	for (k=1;k<=SPECBINS;++k) {
	  Hecrosssection[element][k]+=excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	  tau[k]+=Nion[element][electron]*excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	  tau_exc[k]+=Nion[element][electron]*excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	}
      }
    }
  }
  fclose(linedat);

  if (verbose) printf("Determining HIGH-n Photoexcitation Cross Sections & Opacity ...\n");
  sprintf(highnfile_name,"%s/photo_dat/highn.dat",LMODDIR);
  highnfile=fopen(highnfile_name,"r");
  while (fscanf(highnfile,"%d%d%d%lf%lf",&element,&electron,&n,&Etemp,&ftemp)!=EOF) {
    highn[element][electron].lambda[n]=12.3984244/Etemp*1000.;
    highn[element][electron].f[n]=ftemp;
  }
  fclose(highnfile);
  for (i=1;i<=ELEMENTS;++i) {
    element=list[i];
    /* for both H- and He-like ions */
    for (electron=1;electron<=2;++electron) {
      if (Nion[element][electron]) {
	if (electron==1) oscillatornorm=1.6; /* Bethe-Salpeter p. 265 */
	if (electron==2) oscillatornorm=oshe[element]; /* defined above */
	for (n=6;n<=HIGHN;++n) {
	  OSCILLATOR=oscillatornorm/cube((double) n);
	  E0=12.3984244/highn[element][electron].lambda[n]*1000.;
	  DELTANUD=sqrt(2.)*sigmav_rad/ccc*(E0*eVtoergs/hhh); /* global */
	  /* taking classical value for "ga=gamma" from p. 112-114 B+D */
	  ga=2.47*pow(10.,-22.)*sqr(E0*eVtoergs/hhh);
	  ALPHA=ga/(4.*PI_*DELTANUD); /* global */
	  /* Determine sumMIN sumMAX to speed up calculation */
	  Vlim=sqrt(ALPHA/sqrt(PI_)/(Hlow*voigt(ALPHA,0.)));
	  if (E0-Vlim*(hhh*DELTANUD*ergstoeV)>EMIN) {
	    Elo=E0-Vlim*(hhh*DELTANUD*ergstoeV);
	  } else Elo=(1.+SMALL)*EMIN;
	  if (E0+Vlim*(hhh*DELTANUD*ergstoeV)<EMAX) {
	    Ehi=E0+Vlim*(hhh*DELTANUD*ergstoeV);
	  } else Ehi=(1.-SMALL)*EMAX;
	  SUMlo=(int) ((Elo-EMIN+0.5*EBIN)/EBIN);
	  if ((Elo-EMIN+0.5*EBIN)/EBIN-(double) SUMlo >= 0.5) ++SUMlo;	  
	  SUMhi=(int) ((Ehi-EMIN+0.5*EBIN)/EBIN);
	  if ((Ehi-EMIN+0.5*EBIN)/EBIN-(double) SUMlo >= 0.5) ++SUMhi;	  
	  for (k=SUMlo;k<=SUMhi;++k) {
	    if (element==1) Hcrosssection[element][k]+=excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	    if (element==2) Hecrosssection[element][k]+=excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	    tau[k]+=Nion[element][electron]*excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	    tau_exc[k]+=Nion[element][electron]*excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k]);
	  }
	}
      }
    }
  }



  /************************************************************************/
  /* Determine integrand term for rate integrals: Labsorb */
  for (k=1;k<=SPECBINS;++k) {
    if (tau[k] > 1.e-6) Labsorb[k]=L(E_array[k])*(1.-exp(-tau[k]))/tau[k];
    else Labsorb[k]=L(E_array[k]);
    abs_spectrum[k]=L(E_array[k])*exp(-tau[k]);
  }

  /************************************************************************/

  /************************************************************************/
  /*                Determine Emission Line spectrum                      */
  /************************************************************************/
  if (verbose) printf("Determining LOW-n Photoexcitation Rates (n<=5) \n");
  /* hydrogenic */      
  for (j=1;j<=ELEMENTS;++j) {
    electron=1;
    if (Nion[list[j]][electron]) {
      for (LINE=1;LINE<=4;++LINE) {
	OSCILLATOR=hydrogen[list[j]].f[LINE];
	if (OSCILLATOR) {
	  E0=1000.*12.3984244/hydrogen[list[j]].lambda[LINE];
	  ga=leveldeg[electron][LINE]*hydrogen[list[j]].A[LINE]/(3.*grounddeg[electron]*hydrogen[list[j]].f[LINE]);
	  DELTANUD=sqrt(2.)*sigmav_rad/ccc*(E0*eVtoergs/hhh);
	  ALPHA=ga/(4.*PI_*DELTANUD);
	  //printf("%e  %e  %e  %e  %e  %e  %e\n",ga,leveldeg[electron][LINE],hydrogen[list[j]].A[LINE],grounddeg[electron],hydrogen[list[j]].f[LINE],DELTANUD,ALPHA);
	  for (k=1;k<=SPECBINS;++k) {
	    int_array[k]=excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k])*Labsorb[k];
	  }
	  spline(E_array,int_array,SPECBINS,1.e40,1.e40,int_array2);
	  /* to speed up integration, narrow the range in energies */
	  Vlim=sqrt(ALPHA/sqrt(PI_)/(Hlow*voigt(ALPHA,0.)));
	  if (E0-Vlim*(hhh*DELTANUD*ergstoeV)>EMIN) {
	    Elo=E0-Vlim*(hhh*DELTANUD*ergstoeV);
	  } else Elo=(1.+SMALL)*EMIN;
	  if (E0+Vlim*(hhh*DELTANUD*ergstoeV)<EMAX) {
	    Ehi=E0+Vlim*(hhh*DELTANUD*ergstoeV);
	  } else Ehi=(1.-SMALL)*EMAX;
	  H_excite[list[j]][LINE]=f_COVERING*Nion[list[j]][electron]*qromb(integrand,Elo,Ehi);
	  //printf("H_excite[%2d][%2d]=%e\n",list[j],LINE,H_excite[list[j]][LINE]);
	  if (type>=2) {
	    k=(int) ((E0-EMIN+0.5*EBIN)/EBIN);
	    if ((E0-EMIN+0.5*EBIN)/EBIN-(double) k >= 0.5) ++k;
	    exc_spectrum[k]+=H_excite[list[j]][LINE]/EBIN;
	    //printf("excit(E0) = %e\n",excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E0));
	  }
	}
      }
    }
  }
  /* heliumlike */
  for (i=1;i<=ELEMENTS;++i) {
    element=list[i];
    electron=2;
    if (Nion[element][electron]) {
      for (LINE=3;LINE<=6;++LINE) {
	OSCILLATOR=helium[element].f[LINE];
	if (OSCILLATOR) {
	  E0=1000.*12.3984244/helium[element].lambda[LINE];
	  ga=leveldeg[electron][LINE]*helium[element].A[LINE]/(3.*grounddeg[electron]*helium[element].f[LINE]);
	  DELTANUD=sqrt(2.)*sigmav_rad/ccc*(E0*eVtoergs/hhh);
	  ALPHA=ga/(4.*PI_*DELTANUD);
	  //printf("%e  %e  %e  %e  %e  %e  %e\n",ga,leveldeg[electron][LINE],helium[element].A[LINE],grounddeg[electron],helium[element].f[LINE],DELTANUD,ALPHA);
	  for (k=1;k<=SPECBINS;++k) {
	    int_array[k]=excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k])*Labsorb[k];
	  }
	  spline(E_array,int_array,SPECBINS,1.e40,1.e40,int_array2);
	  /* to speed up integration, narrow the range in energies */
	  Vlim=sqrt(ALPHA/sqrt(PI_)/(Hlow*voigt(ALPHA,0.)));
	  if (E0-Vlim*(hhh*DELTANUD*ergstoeV)>EMIN) {
	    Elo=E0-Vlim*(hhh*DELTANUD*ergstoeV);
	  } else Elo=(1.+SMALL)*EMIN;
	  if (E0+Vlim*(hhh*DELTANUD*ergstoeV)<EMAX) {
	    Ehi=E0+Vlim*(hhh*DELTANUD*ergstoeV);
	  } else Ehi=(1.-SMALL)*EMAX;
	  He_excite[element][LINE]=f_COVERING*Nion[element][electron]*qromb(integrand,Elo,Ehi);
	  //printf("He_excite[%2d][%2d]=%e\n",element,LINE,He_excite[element][LINE]);
	  if (type>=2) {
	    k=(int) ((E0-EMIN+0.5*EBIN)/EBIN);
	    if ((E0-EMIN+0.5*EBIN)/EBIN-(double) k >= 0.5) ++k;
	    exc_spectrum[k]+=He_excite[element][LINE]/EBIN;
	  }
	}
      }
    }
  }  

  if (verbose) printf("Determining HIGH-n Photoexcitation Rates (n>5)\n");
  /* Hydrogenic and Heliumlike */
  for (i=1;i<=ELEMENTS;++i) {
    element=list[i];
    for (electron=1;electron<=2;++electron) {
      if (Nion[element][electron]) {
	if (electron==1) oscillatornorm=1.6; /* Bethe-Salpeter p. 265 */
	if (electron==2) oscillatornorm=oshe[element]; /* defined above */
	for (n=6;n<=HIGHN;++n) {
	  OSCILLATOR=oscillatornorm/cube((double) n);
	  E0=12.3984244/highn[element][electron].lambda[n]*1000.;
	  DELTANUD=sqrt(2.)*sigmav_rad/ccc*(E0*eVtoergs/hhh); /* global */
	  /* taking classical value for "ga=gamma" from p. 112-114 B+D */
	  ga=2.47*pow(10.,-22.)*sqr(E0*eVtoergs/hhh);
	  ALPHA=ga/(4.*PI_*DELTANUD); /* global */
	  /* to speed up integration, narrow the range in energies */
	  Vlim=sqrt(ALPHA/sqrt(PI_)/(Hlow*voigt(ALPHA,0.)));
	  if (E0-Vlim*(hhh*DELTANUD*ergstoeV)>EMIN) {
	    Elo=E0-Vlim*(hhh*DELTANUD*ergstoeV);
	  } else Elo=(1.+SMALL)*EMIN;
	  if (E0+Vlim*(hhh*DELTANUD*ergstoeV)<EMAX) {
	    Ehi=E0+Vlim*(hhh*DELTANUD*ergstoeV);
	  } else Ehi=(1.-SMALL)*EMAX;
	  SUMlo=(int) ((Elo-EMIN+0.5*EBIN)/EBIN);
	  if ((Elo-EMIN+0.5*EBIN)/EBIN-(double) SUMlo >= 0.5) ++SUMlo;	  
	  SUMhi=(int) ((Ehi-EMIN+0.5*EBIN)/EBIN);
	  if ((Ehi-EMIN+0.5*EBIN)/EBIN-(double) SUMlo >= 0.5) ++SUMhi;	  
	  for (k=1;k<SUMlo;++k) int_array[k]=0.;
	  for (k=SUMlo;k<=SUMhi;++k) {
	    int_array[k]=excitsigma(E0,OSCILLATOR,DELTANUD,ALPHA,E_array[k])*Labsorb[k];
	  }
	  for (k=SUMhi+1;k<=SPECBINS;++k) int_array[k]=0.;
	  /* integration */
	  spline(E_array,int_array,SPECBINS,1.e40,1.e40,int_array2);
	  strength=f_COVERING*Nion[element][electron]*qromb(integrand,Elo,Ehi);
	  /* summation */
	  //for (k=SUMlo;k<=SUMhi;++k) strength+=EBIN*int_array[k];
	  //strength=f_COVERING*Nion[element][electron]*strength;
	  //printf("Highn_excite %2d %2d %2d %e\n",element,electron,n,strength);
	  if (type>=2) {
	    k=(int) ((E0-EMIN+0.5*EBIN)/EBIN);
	    if ((E0-EMIN+0.5*EBIN)/EBIN-(double) k >= 0.5) ++k;
	    exc_spectrum[k]+=strength/EBIN;
	  }
	}
      }
    }
  }

  if (verbose) printf("Determining Photoionization Rates ...\n");
  /* Photoionization Rates */
  for (i=1;i<=ELEMENTS;++i) {
    element=list[i];
    for (electron=1;electron<=2;++electron) {
      if (Nion[element][electron]) {
	if (electron==1) {
	  for (k=1;k<=SPECBINS;++k) int_array[k]=Hionizsigmaconv[element][k]*Labsorb[k];
	} else if (electron==2) {
	  for (k=1;k<=SPECBINS;++k) int_array[k]=Heionizsigmaconv[element][k]*Labsorb[k];
	}
	spline(E_array,int_array,SPECBINS,1.e40,1.e40,int_array2);
	R_ionize[element][electron]=f_COVERING*Nion[element][electron]*qromb(integrand,1.001*EMIN,0.999*EMAX);
	//	printf("R_ionize[%2d][%2d]=%e   %e   %e   %e\n",element,electron,R_ionize[element][electron],vernerph(ionizsigma[element][electron],E_array[3000]),Labsorb[3000],integrand(1.1*EMIN));
      }
    }
  }

  if (verbose) printf("Determining Recombination Line/RRC Strengths & EM's ...\n");
  //printf("             ... hydrogenic ...\n");
  sprintf(H_recfile_name,"%s/photo_dat/H_recombination.dat",LMODDIR);
  H_recfile=fopen(H_recfile_name,"r");
  k=1;
  while (fscanf(H_recfile,"%d%lf%lf%lf%lf%lf%lf%lf%lf",&element,&Ttemp,&atemp,&btemp,&ctemp,&dtemp,&etemp,&rrctemp,&Ctemp)!=EOF) {
    H_rec[element].T[k]=Ttemp;
    H_rec[element].lines[1][k]=atemp;
    H_rec[element].lines[2][k]=btemp;
    H_rec[element].lines[3][k]=ctemp;
    H_rec[element].lines[4][k]=dtemp;
    H_rec[element].lines[5][k]=etemp;
    H_rec[element].rrc[k]=rrctemp;
    H_rec[element].C[k]=Ctemp;
    ++k;
    if (k==TEMPERATURES+1) k=1;
  }
  for (i=1;i<=ELEMENTS;++i) {
    element=list[i];
    electron=1;
    if (Nion[element][electron]) {
      R=R_ionize[element][electron];
      for (k=1;k<=TEMPERATURES;++k) {
	Tvec[k]=log10(H_rec[element].T[k]);
      }
      /* Now calculate each line strength for given ion kT */
      for (LINE=1;LINE<=5;++LINE) {
	for (k=1;k<=TEMPERATURES;++k) {
	  Yvec[k]=log10(H_rec[element].lines[LINE][k]);
	}
	spline(Tvec,Yvec,TEMPERATURES,1.e40,1.e40,Yvec2);
	strength=pow(10.,loglinestrength(log10(Tion[element][electron])));
	E0=12.3984244/hydrogen[element].lambda[LINE]*1000.;
	k=(int) ((E0-EMIN+0.5*EBIN)/EBIN);
	if ((E0-EMIN+0.5*EBIN)/EBIN-(double) k >= 0.5) ++k;
	if (type>=2) rec_spectrum[k]+=R*strength/EBIN;
      }
      /* RRC strength */
      kT=Tion[element][electron];
      for (k=1;k<=TEMPERATURES;++k) Yvec[k]=log10(H_rec[element].rrc[k]);
      spline(Tvec,Yvec,TEMPERATURES,1.e40,1.e40,Yvec2);
      //printf("Hydrogen rrc  %e  %e\n",Tion[element][electron],pow(10.,loglinestrength(log10(Tion[element][electron]))));
      strength=pow(10.,loglinestrength(log10(Tion[element][electron])));
      E0=12.3984244/hydrogen[element].lambda[6/*rrc*/]*1000.;
      k=(int) ((E0-EMIN+0.5*EBIN)/EBIN);
      /* normalize "recombination" */
      for (k=1;k<=SPECBINS;++k) int_array[k]=recombination(ionizsigma[element][electron],kT,E_array[k]);
      spline(E_array,int_array,SPECBINS,1.e40,1.e40,int_array2);
      THRESHOLD=ionizsigma[element][electron].Eth;
      intMIN=1.00001*THRESHOLD;
      intMAX=100.*THRESHOLD;
      if (intMAX>EMAX) intMAX=EMAX;
      RECNORM=qromb(integrand,intMIN,intMAX);
      if (type>=2) {
	for (k=1;k<=SPECBINS;++k) {
	  rec_spectrum[k]+=R*strength/RECNORM*recombination(ionizsigma[element][electron],kT,E_array[k]);
	  /*	if (E_array[k]>THRESHOLD) 
		printf("REC:  %d  %d    %e  %e  %e  %e  %e  %e  %e\n",element,electron,RECNORM,THRESHOLD,E_array[k],R,strength,kT,recombination(ionizsigma[element][electron],kT,E_array[k]));*/
	}
      }
    /* C-coefficient magnitude */
      for (k=1;k<=TEMPERATURES;++k) {
      Yvec[k]=log10(H_rec[element].C[k]);
      }
      spline(Tvec,Yvec,TEMPERATURES,1.e40,1.e40,Yvec2);
      //printf("Hydrogen C-coef %e  %e\n",Tion[element][electron],pow(10.,loglinestrength(log10(Tion[element][electron]))));
      strength=pow(10.,loglinestrength(log10(Tion[element][electron])));
      if (verbose) printf("Z=%2d z=%d  kT=%5.2lf eV   EM_(i+1) = %e   EM = %e\n",element,electron,kT,R/strength,1.2/(ABUND[element]*0.5)*R/strength);
    }
  }
  fclose(H_recfile);

  //printf("             ... heliumlike ...\n");
  /* Heliumlike */
  sprintf(He_recfile_name,"%s/photo_dat/He_recombination.dat",LMODDIR);
  He_recfile=fopen(He_recfile_name,"r");
  k=1;
  while (fscanf(He_recfile,"%d%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf",&element,&Ttemp,&ftemp,&itemp,&rtemp,&btemp,&ctemp,&dtemp,&etemp,&rrctemp,&Ctemp)!=EOF) {
    He_rec[element].T[k]=Ttemp;
    He_rec[element].lines[1][k]=ftemp;
    He_rec[element].lines[2][k]=itemp;
    He_rec[element].lines[3][k]=rtemp;
    He_rec[element].lines[4][k]=btemp;
    He_rec[element].lines[5][k]=ctemp;
    He_rec[element].lines[6][k]=dtemp;
    He_rec[element].lines[7][k]=etemp;
    He_rec[element].rrc[k]=rrctemp;
    He_rec[element].C[k]=Ctemp;
    ++k;
    if (k==TEMPERATURES+1) k=1;
  }
  for (i=1;i<=ELEMENTS;++i) {
    element=list[i];
    electron=2;
    if (Nion[element][electron]) {
      R=R_ionize[element][electron];
      for (k=1;k<=TEMPERATURES;++k) {
	Tvec[k]=log10(He_rec[element].T[k]);
      }
      /* Now calculate each line strength for given ion kT */
      for (LINE=1;LINE<=7;++LINE) {
	for (k=1;k<=TEMPERATURES;++k) {
	  Yvec[k]=log10(He_rec[element].lines[LINE][k]);
	}
	spline(Tvec,Yvec,TEMPERATURES,1.e40,1.e40,Yvec2);
	//printf("Helium line %e  %e\n",Tion[element][electron],pow(10.,loglinestrength(log10(Tion[element][electron]))));
	strength=pow(10.,loglinestrength(log10(Tion[element][electron])));
	E0=12.3984244/helium[element].lambda[LINE]*1000.;
	k=(int) ((E0-EMIN+0.5*EBIN)/EBIN);
	if ((E0-EMIN+0.5*EBIN)/EBIN-(double) k >= 0.5) ++k;
	if (type>=2) rec_spectrum[k]+=R*strength/EBIN;
      }
      /* RRC strength */
      kT=Tion[element][electron];
      for (k=1;k<=TEMPERATURES;++k) {
	Yvec[k]=log10(He_rec[element].rrc[k]);
      }
      spline(Tvec,Yvec,TEMPERATURES,1.e40,1.e40,Yvec2);
      //printf("Helium rrc  %e  %e\n",Tion[element][electron],pow(10.,loglinestrength(log10(Tion[element][electron]))));
      strength=pow(10.,loglinestrength(log10(Tion[element][electron])));
      //printf("RRC:  %2d  %2d   %e\n",element,electron,strength);
      E0=12.3984244/helium[element].lambda[9/*rrc*/]*1000.;
      k=(int) ((E0-EMIN+0.5*EBIN)/EBIN);
      /* normalize "recombination" */
      for (k=1;k<=SPECBINS;++k) {
	int_array[k]=recombination(ionizsigma[element][electron],kT,E_array[k]);
      }
      spline(E_array,int_array,SPECBINS,1.e40,1.e40,int_array2);
      THRESHOLD=ionizsigma[element][electron].Eth;
      intMIN=1.00001*THRESHOLD;
      intMAX=100.*THRESHOLD;
      if (intMAX>EMAX) intMAX=EMAX;
      RECNORM=qromb(integrand,intMIN,intMAX);
      if (type>=2) {
	for (k=1;k<=SPECBINS;++k) {
	  rec_spectrum[k]+=R*strength/RECNORM*recombination(ionizsigma[element][electron],kT,E_array[k]);
	}
      }
      /* C-coefficient magnitude */
      for (k=1;k<=TEMPERATURES;++k) {
	Yvec[k]=log10(He_rec[element].C[k]);
      }
      spline(Tvec,Yvec,TEMPERATURES,1.e40,1.e40,Yvec2);
      //printf("Helium C-coef  %e  %e\n",Tion[element][electron],pow(10.,loglinestrength(log10(Tion[element][electron]))));
      strength=pow(10.,loglinestrength(log10(Tion[element][electron])));
      if (verbose) printf("Z=%2d z=%d  kT=%5.2lf eV   EM_(i+1) = %e   EM = %e\n",element,electron,kT,R/strength,1.2/(ABUND[element]*0.5)*R/strength);
    }
  }
  fclose(He_recfile);

  if (verbose) printf("Converting spectrum to photar[] using convolution.\n");
  
  /* radiative decay after photoexcitation */
  if (sigmav_trans && type==2) {
    DIST=(int) (4.*sigmav_trans/ccc*EMAX/EBIN); /*  +/-4 sigma */
    for (k=1;k<=SPECBINS;++k) {
      spectrumtemp[k]=exc_spectrum[k]; 
      exc_spectrum[k]=0.;
    }
    klo=1;
    khi=SPECBINS;
    for (k=klo;k<=khi;++k) {
      if (k<=DIST) {jlow = 1;      jhigh = k+DIST;} 
      else         {jlow = k-DIST; jhigh = k+DIST;}
      if (jlow<1) jlow=1;
      if (jhigh>SPECBINS) jhigh=SPECBINS;
      for (n=jlow;n<=jhigh;++n) {
	spectemp=EBIN/(E_array[k])*gauss(sigmav_trans/ccc,(E_array[n]-E_array[k])/E_array[k])*spectrumtemp[n];
	exc_spectrum[k]+=spectemp;
      }
    }
  }
  if (sigmav_rad && type>=4) {
    DIST=(int) (4.*sigmav_rad/ccc*EMAX/EBIN); /*  +/-4 sigma */
    for (k=1;k<=SPECBINS;++k) {
      spectrumtemp[k]=exc_spectrum[k]; 
      exc_spectrum[k]=0.;
    }
    klo=1;
    khi=SPECBINS;
    for (k=klo;k<=khi;++k) {
      if (k<=DIST) {jlow = 1;      jhigh = k+DIST;} 
      else         {jlow = k-DIST; jhigh = k+DIST;}
      if (jlow<1) jlow=1;
      if (jhigh>SPECBINS) jhigh=SPECBINS;
      for (n=jlow;n<=jhigh;++n) {
	spectemp=EBIN/(E_array[k])*gauss(sigmav_rad/ccc,(E_array[n]-E_array[k])/E_array[k])*spectrumtemp[n];
	exc_spectrum[k]+=spectemp;
      }
    }
  }
  /* recombination */
  if (sigmav_trans && (type==2 || type==3)) {
    DIST=(int) (4.*sigmav_trans/ccc*EMAX/EBIN); /*  +/-4 sigma */
    for (k=1;k<=SPECBINS;++k) {
      spectrumtemp[k]=rec_spectrum[k]; 
      rec_spectrum[k]=0.;
    }
    klo=1;
    khi=SPECBINS;
    for (k=klo;k<=khi;++k) {
      if (k<=DIST) {jlow = 1;      jhigh = k+DIST;} 
      else         {jlow = k-DIST; jhigh = k+DIST;}
      if (jlow<1) jlow=1;
      if (jhigh>SPECBINS) jhigh=SPECBINS;
      for (n=jlow;n<=jhigh;++n) {
	spectemp=EBIN/(E_array[k])*gauss(sigmav_trans/ccc,(E_array[n]-E_array[k])/E_array[k])*spectrumtemp[n];
	rec_spectrum[k]+=spectemp;
      }
    }
  }
  if (sigmav_rad && type>=4) {
    DIST=(int) (4.*sigmav_rad/ccc*EMAX/EBIN); /*  +/-4 sigma */
    for (k=1;k<=SPECBINS;++k) {
      spectrumtemp[k]=rec_spectrum[k]; 
      rec_spectrum[k]=0.;
    }
    klo=1;
    khi=SPECBINS;
    for (k=klo;k<=khi;++k) {
      if (k<=DIST) {jlow = 1;      jhigh = k+DIST;} 
      else         {jlow = k-DIST; jhigh = k+DIST;}
      if (jlow<1) jlow=1;
      if (jhigh>SPECBINS) jhigh=SPECBINS;
      for (n=jlow;n<=jhigh;++n) {
	spectemp=EBIN/(E_array[k])*gauss(sigmav_rad/ccc,(E_array[n]-E_array[k])/E_array[k])*spectrumtemp[n];
	rec_spectrum[k]+=spectemp;
      }
    }
  }

  if (type==1) {  
    for (k=1;k<=SPECBINS;++k) E_spectrum[k]=abs_spectrum[k];
  }
  else if (type==2) {
    for (k=1;k<=SPECBINS;++k) E_spectrum[k]=rec_spectrum[k]+exc_spectrum[k];
  }
  else if (type==3) {
    for (k=1;k<=SPECBINS;++k) E_spectrum[k]=rec_spectrum[k];
  }
  else if (type==4) {
    for (k=1;k<=SPECBINS;++k) {
      if (tau[k]>=1.e-6) {
	E_spectrum[k]=abs_spectrum[k]+f_COVERING*abs_spectrum[k]*tau_exc[k]+rec_spectrum[k]*(1.-exp(-tau[k]))/tau[k];
      } else E_spectrum[k]=abs_spectrum[k]+f_COVERING*abs_spectrum[k]*tau_exc[k]+rec_spectrum[k];
    }
  }
  else if (type==5) {
    for (k=1;k<=SPECBINS;++k) {
      E_spectrum[k]=abs_spectrum[k]+f_COVERING*L(E_array[k])*tau_exc[k]+rec_spectrum[k];
    }
  }

  sprintf(specfile_name,"spectrum_%d.qdp",fileincr);
  specfile=fopen(specfile_name,"w");
  for (k=1;k<=SPECBINS;++k)  {
    E_spectrum[k]=E_spectrum[k]/4/PI_/sqr(D);
    fprintf(specfile,"%e   %e\n",E_array[k]/*eV*/,E_spectrum[k]/*ph/cm^2/s/eV*/);
  }
  fclose(specfile);

  j=1;
  for (i=0;i<ne;++i) {
    //    E_redshift=(1.+redshift)*1000.*(ear[i]+ear[i+1])/2.;
    earlo=(1.+redshift)*1000.*ear[i];
    earhi=(1.+redshift)*1000.*ear[i+1];
    while (E_array[j]<earlo && j<SPECBINS) ++j;
    while (E_array[j]<earhi && j<SPECBINS) {
      photar[i]+=EBIN*E_spectrum[j];//ph/cm^2/s in bin
      ++j;
    }
  }
  
  free_dvector(ABUND,1,30);
  free_dvector(oshe,1,30);
  free_dvector(E_array,1,SPECBINS);       
  free_dvector(abs_spectrum,1,SPECBINS);    
  free_dvector(exc_spectrum,1,SPECBINS);    
  free_dvector(rec_spectrum,1,SPECBINS);    
  free_dvector(E_spectrum,1,SPECBINS);    
  free_dvector(tau,1,SPECBINS);           
  free_dvector(tau_exc,1,SPECBINS);           
  free_dvector(Labsorb,1,SPECBINS);    
  free_dvector(int_array,1,SPECBINS);  
  free_dvector(int_array2,1,SPECBINS); 
  free_dmatrix(Nion,1,26,1,2);
  free_dmatrix(Tion,1,26,1,2);
  free_dmatrix(Hcrosssection,1,26,1,SPECBINS);
  free_dmatrix(Hecrosssection,1,26,1,SPECBINS);
  free_dmatrix(Hionizsigmaconv,1,26,1,SPECBINS);
  free_dmatrix(Heionizsigmaconv,1,26,1,SPECBINS);
  free_dvector(ionizsigmatemp,1,SPECBINS);
  free_dmatrix(H_excite,1,26,1,6);
  free_dmatrix(He_excite,1,26,1,9);
  free_dmatrix(R_ionize,1,26,1,2);
  free_ivector(list,1,ELEMENTS);
  free_dvector(Tvec,1,TEMPERATURES);
  free_dvector(Yvec,1,TEMPERATURES);
  free_dvector(Yvec2,1,TEMPERATURES);

  if (verbose) printf("Done!\n");
  
  return;
}

double L(double E /*[eV]*/)
{
  double answer;

  if (E<=L_EMAX && E>=L_EMIN) answer=LNORM*pow(E,-GAMMA);
  else answer=0.;
  return answer;
}

/* For convolution: Normalized gaussian profile centered at 0. with s=sigma */
double gauss(double s,double x) 
{
  double answer=0.;

  answer=1./sqrt(2.*PI)/s*exp(-sqr((x)/s)/2.);  
  return answer;
}

// ground-state photoionization cross-section from Verner
double vernerph(struct VERNER_STRUCT verner, double E)
{
  double answer=0.;
  double Eth,Emax,Ezero,s0,ya,P,yw,y0,y1;
  double F,x,y;

  Eth=verner.Eth;
  Emax=verner.Emax;
  if (E>=Eth && E<=Emax) {
    Ezero=verner.Ezero;
    s0=verner.s0;
    ya=verner.ya;
    P=verner.P;
    yw=verner.yw;
    y0=verner.y0;
    y1=verner.y1;

    x=E/Ezero-y0;
    y=sqrt(sqr(x)+sqr(y1));
    F=(sqr(x-1.)+sqr(yw))*pow(y,0.5*P-5.5)*pow(1.+sqrt(y/ya),-P);
    answer=1.e-18*s0*F;
  }
  return answer;
}

/* Photoexcitation cross section [cm^2] from ground.
   global: E0, DELTANUD, OSCILLATOR, ALPHA */
double excitsigma(double E0, double OSCILLATOR,double DELTANUD,double ALPHA, double E)
{
  double answer;
  double V;

  V=(E-E0)/(hhh*DELTANUD*ergstoeV);  
  answer=PI_*re*ccc*OSCILLATOR/sqrt(PI_)/DELTANUD*voigt(ALPHA,V);
  return answer;
}

/* Maxwellian electron distribution */
double maxwell(double Te, double kT, double NORM)
{
  double answer;

  answer=NORM*sqrt(Te)*exp(-Te/kT);
  return answer;
}

/* Recombination-to-ground distribution (needs to be normalized) */
double recombination(struct VERNER_STRUCT vioniz, double kT, double E)
{
  double Te,THRESHOLD,answer;
  
  THRESHOLD=vioniz.Eth;
  Te=E-THRESHOLD;
  if (Te > 0.)   answer=/*grounddeg[electron]/(ge*freedeg[electron])*ccc*/sqrt(2.*Te/meeV)*maxwell(Te,kT,1.)*sqr(E)/(meeV*Te)*vernerph(vioniz,E);
  else answer=0.;
  return answer;
}

/* For calculating recombination line strengths */
double loglinestrength(double logkT)
{
  double answer;

  splint(Tvec,Yvec,Yvec2,TEMPERATURES,logkT,&answer);
  return answer;
}

/* integrand for photoionization rate or photoexcitation rate */
double integrand(double E)
{
  double answer;

  splint(E_array,int_array,int_array2,SPECBINS,E,&answer);
  return answer;
}
