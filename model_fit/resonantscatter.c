#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include "nr.h"
#include "nrutil.h"
#include <limits.h>
#include <math.h>
#include "model_fit.h"
#include "xmc_random.h"

void resonantscatter (float *r, float *lambda, float *theta, float *phi, model_struct *mo,int *sc)
{

  float ll,vt,lastr,mfp,crosssection,pick,prob,rtemp,T,n,fractionalabundance;
  int line;
  int lowT,highT;
  float fracT;
  int osccheck[NUMOSC];
  float origlambda;
  float dlambda;
  int idum;
  float tt;
  float tdlambda;
  float nsteps;
  float origr;
  float catomicweight;
  
  T=1e8;
  origr=*r;
  *sc=0;
  idum=(int)(xmc_random()*32767);
  mfp=((float)MAXR)/((float)NRS);
  for (line=0;line<NUMOSC;line++) osccheck[line]=0;
  /* Need to know density profile and distance*/
  lastr=*r;
  origlambda=*lambda;
  /* first find closest line and set to that wavelength */
  dlambda=50.; tdlambda=0.;
  for (line=0;line<NUMOSC;line++) {
    /* assume if within 50mA it is not continuum to allow for wavelength
       mismatches*/
    ll=mo->osc.wavelength[line];
    if (fabs(ll-origlambda/(1+mo->res.redshift)) < 0.05) {
      if (fabs(ll-origlambda/(1+mo->res.redshift)) < dlambda) {
	*lambda=ll*(1+mo->res.redshift);
	dlambda=fabs(ll-origlambda/(1+mo->res.redshift));
	catomicweight=mo->osc.atomicweight[line]/(1.0+5.0/9.0*mo->res.machnumber*mo->res.machnumber/MU*
						  mo->osc.atomicweight[line]);
	tdlambda=gasdev(&idum)*ll*sqrt(3*K_BOLTZ*T/catomicweight/MP/C_LIGHT/C_LIGHT);
      }
    }
  }

  /* first scatter by thermal width */
  *lambda=*lambda+tdlambda*(1+mo->res.redshift);
  fprintf(mo->res.fileptr,"%d %f %f\n",0,*lambda,*r);
  nsteps=0;

  /* MOVE THROUGH CLUSTER */

  while (fabs(*r) < mo->res.maxr) {
  

    for (line=0;line<NUMOSC;line++) {
      ll=mo->osc.wavelength[line];
      /*ignore if opt depth negligible*/
      if (osccheck[line]==1) goto jump1;
      /*ignore right away if far from line */
      if (fabs(ll-*lambda/(1+mo->res.redshift)) > 0.1) {
	osccheck[line]=1; goto jump1;
      }

      if (fabs(*r) < (float)MAXR*((float)NRS-1)/((float)NRS)) {T=mo->res.temperature[(int)(fabs(*r))*NRS/MAXR+1];} else {T=0.;}
      
      /* T grid runs from logT of 4.0 to 8.0 steps of 0.1*/
      /* Lookup abundances from Arnaud and Rothenflug */
      lowT=(int)(((log10(T))-4.0)*10.0);
      highT=lowT+1;
      fracT=(((log10(T)-4.0)*10.0)-lowT);
      if (lowT < 0) lowT=0;
      if (highT > 40) highT=40; 
      fractionalabundance=*(mo->abund.fractionalabundance+mo->osc.atomicnumber[line]*NUMTS*NUMELEMENTS+mo->osc.ionnumber[line]*NUMTS+lowT)
	*(1-fracT)+*(mo->abund.fractionalabundance+mo->osc.atomicnumber[line]*NUMTS*NUMELEMENTS+mo->osc.ionnumber[line]*NUMTS+lowT)*fracT;

      /* crosssection in 10e-13 cm^2 times abundance * fractional abundance*/
      if (fabs(*r) < (float)MAXR*((float)NRS-1)/((float)NRS)) {
	crosssection=1.06/(1.0/RY*12.398/(ll/(1.+mo->res.redshift))*1000.)*mo->osc.f[line]*sqrt(catomicweight/(T/1e4))*mo->osc.abundance[line]*fractionalabundance*mo->res.elementalabundance[mo->osc.atomicnumber[line]]*mo->res.abundancescale[(int)(fabs(*r))*NRS/MAXR+1]; } else {crosssection=0.;}
      
      dlambda=gasdev(&idum)*ll*sqrt(3*K_BOLTZ*T/catomicweight/MP/C_LIGHT/C_LIGHT);
      /* multiply by thermal factor*/
      
      /* wrong thermal factor */
      /*  crosssection=crosssection* */
      /*  exp(-((ll+dlambda)-(*lambda)/(1+mo->res.redshift))* */
      /*  ((ll+dlambda)-(*lambda)/(1+mo->res.redshift)) */
      /*  /2./(ll)/(ll)/(3*K_BOLTZ*T/catomicweight/MP/C_LIGHT/C_LIGHT)); */
      crosssection=crosssection*
	exp(-((ll)-(*lambda)/(1+mo->res.redshift))*
	    ((ll)-(*lambda)/(1+mo->res.redshift))
	    /2./(ll)/(ll)/(3*K_BOLTZ*T/catomicweight/MP/C_LIGHT/C_LIGHT));
      
      if (fabs(*r) < (float)MAXR*((float)NRS-1)/((float)NRS)) {n=mo->res.density[(int)(fabs(*r)*((float)NRS)/((float)MAXR))+1]/MU/MP;} else {n=0.;}
      prob=1-exp(-n*crosssection*mo->res.D*1e-13*mfp*M_PI/180./3600.);
      /* If optical depth becomes negligible jump out (assumes density decreases) */
      if (prob<0.000001) osccheck[line]=1;
      
      /* warn if should have double scattered within density structure */
      /*  if (prob>0.9) fprintf(stderr,"warning: optical depth very high %f %e %f\n",ll,crosssection,mo->osc.f[line]); */
      
      
      /* scatter */
      if (xmc_random() < prob) {
	mo->scatter=mo->scatter+1;
	*sc+=1;
	/* change trajectory */
	*theta = xmc_theta_random ();
	*phi = xmc_phi_random ();
	lastr=fabs(*r);
	nsteps=0;
	/* scatter in frequency too */
	*lambda=(ll+dlambda)*(1+mo->res.redshift);
	fprintf(mo->res.fileptr,"%d %f %f\n",*sc,*lambda,lastr); 

      }



 
    jump1:;
    }

    nsteps=nsteps+1;
    *r=1.0/sqrt(fabs(lastr*lastr+mfp*mfp*nsteps*nsteps-2*mfp*nsteps*lastr*cos(*theta)))*(lastr*lastr+mfp*mfp*nsteps*nsteps-2*mfp*nsteps*lastr*cos(*theta));
    
    
  }
  *r=fabs(lastr);

 temp1: ;
}
