/* toy mc */
#include "../model_fit/model_fit.h"
#include "../model_fit/xmc_random.h"
#include <limits.h>
#include "../model_fit/nrutil.h"
#include "../model_fit/nr.h"

int toymc(event,mc)
     event_struct *event;
     mc_struct *mc;
{

  int beta_index, y_index, ph_index, goodphoton,idum;
  float lambda,pick; 
  float *pcumdist; float phshift; int node;
  int closestphlambda;
  

  lambda=HC/event->lambda;
  event->rgs=1;
  goodphoton=1;
  
  /* Gaussian PSF */
  
  idum=(int)(xmc_random ()*32767);
  beta_index=(int)(1000+(event->phi+gasdev(&idum)*45.*ARCSEC)/ARCSEC);
  y_index=(int)(1000+(event->psi+gasdev(&idum)*45.*ARCSEC)/ARCSEC);


  /* CCD response */

	  hunt(mc->lambdagrid_ph-1,mc->nphwav,lambda,&closestphlambda);
	  if (closestphlambda==mc->nphwav) {closestphlambda--;}
	  else if (closestphlambda!=0) {closestphlambda--;
	  if (((float)drand48()) < (fabs(*(mc->lambdagrid_ph+closestphlambda)-lambda))/
	      (fabs(*(mc->lambdagrid_ph+closestphlambda)-
		    *(mc->lambdagrid_ph+closestphlambda+1))))
	    closestphlambda++;}
	  pcumdist=mc->phresponse[0]+closestphlambda*mc->nph; 
     pick=((float)drand48());
     if (pick < *(pcumdist+mc->nph-1)) {
	hunt(pcumdist-1,mc->nph,pick,&ph_index);
	if (ph_index==mc->nph) ph_index--;
	if (ph_index) ph_index--;
     } else goto redo;
     /* shift pulseheight */
     phshift=((lambda)-(*(mc->lambdagrid_ph+closestphlambda)));
     ph_index=ph_index+phshift;

     if (((float)drand48()) < (fabs(phshift-(int)phshift)))
	 ph_index++;
     if (ph_index<0 || ph_index>mc->nph) goto redo;


 goodphoton=0;
 redo:
 if (goodphoton==0) {
 event->beta=beta_index;
 event->ph=ph_index;
 event->y=y_index;
 return(0); }
 else {
   event->beta=0;
   event->ph=0;
   event->y=0;
   event->rgs=0;
   return(1);
 }




}
