#include <math.h>
#include "model_fit.h"

#define NMAX 10000
#define ALPHA 1.0
#define BETA 0.5
#define GAMMA 2.0

#define GET_PSUM for (j=1;j<=ndim;j++) { for (i=1,sum=0.0;i<=mpts;i++)\
				      if (frozen[i-1]!=1 && frozen[j]!=1)\
	                              {sum += p[i][j]; psum[j]=sum;}}


void amoeba(p,y,ndim,ftol,funk,nfunk,F,stepp,model,data,mc,mo,mode,back,frozen)
float **p,y[],ftol,(*funk)();
int ndim,*nfunk; float F;
float stepp[];
photon_struct *model;
photon_struct *data;
mc_struct *mc;
model_struct *mo;
mode_struct *mode;
photon_struct *back;
int frozen[];
{
	int i,j,ilo,ihi,inhi,mpts=ndim+1;
	float ytry,yyy,ysave,sum,rtol,amotry(),*psum,*ppp,*vector();
	void nrerror(),free_vector();
	int k; int next;
	int juststarted;

	/* initialize */
	juststarted=0;
	ilo=1;
	rtol=0.0;


	psum=vector(1,ndim);
	ppp=vector(1,ndim);
	*nfunk=0;
	next=0;
	for (j=1;j<=ndim;j++) if (frozen[j]==0) {next=j+1; goto jump;}
 jump:
	GET_PSUM
	for (;;) {


	  /* slowly increase simulation size */
	  if (mode->overfactorincrease!=1) {
	    if (juststarted==0) {
	  mode->overfactor=1.0;
	  juststarted=1;
	    } else {
	  mode->overfactor=y[ilo]/rtol*10.;
	  if (y[ilo]/rtol*10. < 1) mode->overfactor=1.0;
	    }
	  printf("over: %f\n",mode->overfactor);

model->beta=(int*)realloc(model->beta,((data->nphotons*mode->overfactor))*sizeof(int));
model->y=(int*)realloc(model->y,((data->nphotons*mode->overfactor))*sizeof(int));
model->ph=(int*)realloc(model->ph,((data->nphotons*mode->overfactor))*sizeof(int));
model->rgs=(int*)realloc(model->rgs,((data->nphotons*mode->overfactor))*sizeof(int));
model->c=(unsigned long*)realloc(model->c,((data->nphotons*mode->overfactor))*sizeof(unsigned long));
model->nphotons=0;
mo->pho.lambda=(float*)realloc(mo->pho.lambda,((data->nphotons*mode->overfactor))*sizeof(float)); 
mo->pho.phi=(float*)realloc(mo->pho.phi,((data->nphotons*mode->overfactor))*sizeof(float)); 
mo->pho.psi=(float*)realloc(mo->pho.psi,((data->nphotons*mode->overfactor))*sizeof(float)); 
mo->pho.sc=(int*)realloc(mo->pho.sc,((data->nphotons*mode->overfactor))*sizeof(int)); 
	  }


		ilo=1;
		ihi = y[1]>y[next] ? (inhi=next,1) : (inhi=1,next);
		for (i=1;i<=mpts;i++) {
		  if (frozen[i-1]!=1) {
			if (y[i] < y[ilo]) ilo=i;
			if (y[i] > y[ihi]) {
				inhi=ihi;
				ihi=i;
			} else if (y[i] > y[inhi])
				if (i != ihi) inhi=i;
		  }
		}
/*  		rtol=2.0*fabs(y[ihi]-y[ilo])/(fabs(y[ihi])+fabs(y[ilo])); */
		  /* get error on minima */
	    for (j=1;j<=ndim;j++) { ppp[j]=p[ilo][j];}
           yyy=(float)(*funk)(ppp+1,ndim,stepp,model,data,mc,mo,mode,back,frozen);
	   ftol=fabs(yyy-y[ilo]);
	   /* end get error on minima */
		rtol=fabs(y[ihi]-y[ilo]);
		if (mode->decon==0) {
		  if (rtol < ftol) {printf("%f %f %f %f\n",rtol,ftol,y[ihi],y[ilo]); break; }
		} else {
		if (y[ilo] < ftol) break;
		}	  
/*  	       if (*nfunk >= NMAX) nrerror("Too many iterations in AMOEBA"); */
		if (*nfunk >= NMAX) break;
		if (rtol < F*y[ilo]) {
		  printf("me %f %f\n",y[ihi],y[ilo]);
				for (i=1;i<=mpts;i++) {
				  if (frozen[i-1]!=1) {
					if (i != ilo) {
						for (j=1;j<=ndim;j++) {
						  if (frozen[j]!=1) {
				     psum[j]=-2.0*p[i][j]+3.0*p[ilo][j];
							p[i][j]=psum[j];
						  } else {
						    psum[j]=p[ilo][j];
						  }
						}
					y[i]=(float)(*funk)(psum+1,ndim,stepp,model,data,mc,mo,mode,back,frozen);
					}
				  }
				}
				*nfunk += ndim;
				GET_PSUM
				  }
else {
  printf("r %f %f\n",y[ihi],y[ilo]);
		ytry=amotry(p,y,psum,ndim,funk,ihi,nfunk,-ALPHA,stepp,model,data,mc,mo,mode,back,frozen);
		if (ytry <= y[ilo]){
 printf("e %f %f\n",y[ihi],y[ilo]);
 ytry=amotry(p,y,psum,ndim,funk,ihi,nfunk,GAMMA,stepp,model,data,mc,mo,mode,back,frozen);}
		else if (ytry >= y[inhi]) {
		  printf("c %f %f\n",y[ihi],y[ilo]);
			ysave=y[ihi];
			ytry=amotry(p,y,psum,ndim,funk,ihi,nfunk,BETA,stepp,model,data,mc,mo,mode,back,frozen);
			if (ytry >= ysave) {
			  printf("mc %f %f\n",y[ihi],y[ilo]);
				for (i=1;i<=mpts;i++) {
				  if (frozen[i-1]!=1) {
					if (i != ilo) {
						for (j=1;j<=ndim;j++) {
						  if (frozen[j]!=1) {
							psum[j]=0.5*(p[i][j]+p[ilo][j]);
							p[i][j]=psum[j];
						  } else {
						    psum[j]=p[ilo][j];}
						}
						y[i]=(float)(*funk)(psum+1,ndim,stepp,model,data,mc,mo,mode,back,frozen);
					}
				  }
				}
				*nfunk += ndim;
				GET_PSUM
				  }
		}
}
	}
	free_vector(psum,1,ndim);
}

float amotry(p,y,psum,ndim,funk,ihi,nfunk,fac,stepp,model,data,mc,mo,mode,back,frozen)
float **p,*y,*psum,(*funk)(),fac;
int ndim,ihi,*nfunk;
float stepp[];
photon_struct *model;
photon_struct *data;
mc_struct *mc;
model_struct *mo;
mode_struct *mode;
photon_struct *back;
int frozen[];
{
	int j; int froze;
	float fac1,fac2,ytry,*ptry,*vector();
	void nrerror(),free_vector();

	ptry=vector(1,ndim);
/*  	fac1=(1.0-fac)/ndim; */
	froze=0;
	for (j=1;j<=ndim;j++) if (frozen[j]==0) froze++; 
	fac1=(1.0-fac)/froze;
	fac2=fac1-fac;
	for (j=1;j<=ndim;j++) {
	  if (frozen[j]!=1) {
	  ptry[j]=psum[j]*fac1-p[ihi][j]*fac2;
	  } else {
	  ptry[j]=p[ihi][j];
	  }
	}
	ytry=(float)(*funk)(ptry+1,ndim,stepp,model,data,mc,mo,mode,back,frozen);
	++(*nfunk);
	if (ytry < y[ihi]) {
		y[ihi]=ytry;
		for (j=1;j<=ndim;j++) {
		  if (frozen[j]!=1) {
			psum[j] += ptry[j]-p[ihi][j];
			p[ihi][j]=ptry[j];
		  }
		}
	}
	free_vector(ptry,1,ndim);
	return ytry;
}

#undef ALPHA
#undef BETA
#undef GAMMA
#undef NMAX
