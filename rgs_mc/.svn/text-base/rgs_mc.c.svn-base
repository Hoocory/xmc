#include "rgs_mc.h"
#include "../model_fit/xmc_random.h"
#include <limits.h>
#include <sys/time.h>

int montecarlo_sas(event,mc)
    event_struct *event; mc_struct *mc;
{
  int i,k;  unsigned long j;
  float lambda,delta_phi,delta_psi;
  float pick,total;
  int closestbeta, closestlambda, closestphlambda;
  int closestphi, closestpsi, closesty;
  float betashift, yshift; 
  float *bcumdist, *ycumdist, *pcumdist;
  int goodphoton;
  float delta_alpha; int beta_index, y_index, ph_index;
  int node; float phshift;
  float x,y,z,x_prime,y_prime,z_prime;
  struct timeval tp, tpb, tpa,tpc; 
  struct timezone tzp; 
  float tempa;

  goodphoton=1; /* 0=good 1=bad */
  lambda=event->lambda;
  if (xmc_random () < mc->rgsfraction) event->rgs=1; else event->rgs=2;

  if (event->rgs==mc->smallrgs) {
    if (xmc_random () > mc->smallrgsfactor) goto redo;
  }
  /* BORESIGHT */
  if (mc->boresight==1) {
    x=-cos(-event->phi);
    y=-sin(event->psi);
    z=-sin(-event->phi);
    if (event->rgs==1) {
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
    } else {
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
    }
    delta_phi=atan(-z_prime/(-x_prime)); 
    if (delta_phi>mc->maxphi || delta_phi<mc->minphi) goto redo;
    delta_psi=-asin(-y_prime); 
    if (delta_psi>mc->maxpsi || delta_psi<mc->minpsi) goto redo;
    delta_alpha=7495.0/6700.0*delta_phi;
  } else {
    delta_phi=event->phi;
    delta_psi=event->psi;
    delta_alpha=7495.0/6700.0*delta_phi;
  }
  

  if (xmc_random () > mc->largefraction[event->rgs-1]) {
    /* BETA SA*/

    find(mc->lambdagrid_beta,mc->nbetawav,lambda,&closestlambda);
    if (closestlambda!=mc->nbetawav-1) {
      if (xmc_random () < (fabs(*(mc->lambdagrid_beta+closestlambda)-lambda))/
	  (fabs(*(mc->lambdagrid_beta+closestlambda)-
		*(mc->lambdagrid_beta+closestlambda+1))))
	closestlambda++;
    }
    find(mc->phigrid,mc->nphi,delta_phi,&closestphi);
    if (closestphi!=mc->nphi-1) {
      if (xmc_random () < (fabs(*(mc->phigrid+closestphi)-delta_phi))/
	  (fabs(*(mc->phigrid+closestphi)-*(mc->phigrid+closestphi+1))))
	closestphi++;
    }
    bcumdist=mc->betaresponse[event->rgs-1]+closestlambda*mc->nbeta+closestphi*mc->nbetawav*mc->nbeta;
    /*  PICK BETA */
    pick = xmc_random ();
    if (pick < *(bcumdist+mc->nbeta-1)) {
      find(bcumdist,mc->nbeta,pick,&beta_index);
    }  else goto redo;
    /*  SHIFT BETA */

    if (event->rgs==1) {
      betashift=-(cos(*(mc->betas+beta_index))-
		  cos(ALPHA_RGS1+
		      *(mc->phigrid+closestphi)*7495.0/6700.0))/
	sin(*(mc->betas+beta_index))*
	(lambda-*(mc->lambdagrid_beta+closestlambda))/
	(*(mc->lambdagrid_beta+closestlambda))+
	sin(ALPHA_RGS1+
	    *(mc->phigrid+closestphi)*7495.0/6700.0)/
	sin(*(mc->betas+beta_index))*(delta_phi-*(mc->phigrid+closestphi))*7495.0/6700.0;
    } else {
      betashift=-(cos(*(mc->betas+beta_index))-
		  cos(ALPHA_RGS2+
		      *(mc->phigrid+closestphi)*7495.0/6700.0))/
	sin(*(mc->betas+beta_index))*
	(lambda-*(mc->lambdagrid_beta+closestlambda))/
	(*(mc->lambdagrid_beta+closestlambda))+
	sin(ALPHA_RGS2+
	    *(mc->phigrid+closestphi)*7495.0/6700.0)/
	sin(*(mc->betas+beta_index))*(delta_phi-*(mc->phigrid+closestphi))*7495.0/6700.0;
    }
    
    find(mc->betas,mc->nbeta,*(mc->betas+beta_index)+betashift,&closestbeta);

    if (closestbeta!=mc->nbeta-1) {
      if (xmc_random () < 
	  (fabs(*(mc->betas+closestbeta)-(*(mc->betas+beta_index)+betashift))/
	   (fabs(*(mc->betas+closestbeta)-*(mc->betas+closestbeta+1)))))
	closestbeta++;
    }
    beta_index=closestbeta;
    if (beta_index>=mc->nbeta || beta_index<0) goto redo;

    /* CROSS DISPERSION SA */
    find(mc->psigrid,mc->npsi,delta_psi,&closestpsi);
    if (closestpsi!=mc->npsi-1) {
      if (xmc_random () < (fabs(*(mc->psigrid+closestpsi)-delta_psi))/
	  (fabs(*(mc->psigrid+closestpsi)-*(mc->psigrid+closestpsi+1))))
	closestpsi++;
    }
    ycumdist=mc->yresponse[event->rgs-1]+beta_index*mc->nxdsp+closestpsi*mc->nbeta*mc->nxdsp;
    pick = xmc_random ();
    if (pick < *(ycumdist+mc->nxdsp-1)) {
      find(ycumdist,mc->nxdsp,pick,&y_index);  
    } else goto redo;
    yshift=(delta_psi-*(mc->psigrid+closestpsi));
    find(mc->ys,mc->nxdsp,*(mc->ys+y_index)+yshift,&closesty);
    if (closesty!=mc->nxdsp-1) {
      if (xmc_random () < (fabs(*(mc->ys+closesty)-(*(mc->ys+y_index)+yshift))/
			   (fabs(*(mc->ys+closesty)-*(mc->ys+closesty+1)))))
	closesty++;
    }
    y_index=closesty;
    if (y_index>=mc->nxdsp || y_index<0) goto redo;

  } else {
    /* BETA LA*/

    find(mc->lambdagrid_beta,mc->nbetawav,lambda,&closestlambda);
    if (closestlambda!=mc->nbetawav-1) {
      if (xmc_random () < (fabs(*(mc->lambdagrid_beta+closestlambda)-lambda))/
	  (fabs(*(mc->lambdagrid_beta+closestlambda)-
		*(mc->lambdagrid_beta+closestlambda+1))))
	closestlambda++;
    }
    find(mc->phigrid,mc->nphi,delta_phi,&closestphi);
    if (closestphi!=mc->nphi-1) {
      if (xmc_random () < (fabs(*(mc->phigrid+closestphi)-delta_phi))/
	  (fabs(*(mc->phigrid+closestphi)-*(mc->phigrid+closestphi+1))))
	closestphi++;
    }
    bcumdist=mc->labetaresponse[event->rgs-1]+closestlambda*mc->nbeta+closestphi*mc->nbetawav*mc->nbeta;
    /*  PICK BETA */
    pick = xmc_random ();
    if (pick < *(bcumdist+mc->nbeta-1)) {
      find(bcumdist,mc->nbeta,pick,&beta_index);  
    }  else goto redo;
    /*  SHIFT BETA */
    
    
    if (event->rgs==1) {
      betashift=-(cos(*(mc->betas+beta_index))-
		  cos(ALPHA_RGS1+
		      *(mc->phigrid+closestphi)*7495.0/6700.0))/
	sin(*(mc->betas+beta_index))*
	(lambda-*(mc->lambdagrid_beta+closestlambda))/
	(*(mc->lambdagrid_beta+closestlambda))+
	sin(ALPHA_RGS1+
	    *(mc->phigrid+closestphi)*7495.0/6700.0)/
	sin(*(mc->betas+beta_index))*(delta_phi-*(mc->phigrid+closestphi))*7495.0/6700.0;
    } else {
      betashift=-(cos(*(mc->betas+beta_index))-
		  cos(ALPHA_RGS2+
		      *(mc->phigrid+closestphi)*7495.0/6700.0))/
	sin(*(mc->betas+beta_index))*
	(lambda-*(mc->lambdagrid_beta+closestlambda))/
	(*(mc->lambdagrid_beta+closestlambda))+
	sin(ALPHA_RGS2+
	    *(mc->phigrid+closestphi)*7495.0/6700.0)/
	sin(*(mc->betas+beta_index))*(delta_phi-*(mc->phigrid+closestphi))*7495.0/6700.0;
    }
    find(mc->betas,mc->nbeta,*(mc->betas+beta_index)+betashift,&closestbeta);
    if (closestbeta!=mc->nbeta-1) {
      if (xmc_random () < 
	  (fabs(*(mc->betas+closestbeta)-(*(mc->betas+beta_index)+betashift))/
	   (fabs(*(mc->betas+closestbeta)-*(mc->betas+closestbeta+1)))))
	closestbeta++;
    }
    beta_index=closestbeta;
    if (beta_index>=mc->nbeta || beta_index<0) goto redo;
    
    /* CROSS DISPERSION LA */
    
    find(mc->psigrid,mc->npsi,delta_psi,&closestpsi);
    if (closestpsi!=mc->npsi-1) {
      if (xmc_random () < (fabs(*(mc->psigrid+closestpsi)-delta_psi))/
	  (fabs(*(mc->psigrid+closestpsi)-*(mc->psigrid+closestpsi+1))))
	closestpsi++;
    }
    ycumdist=mc->layresponse[event->rgs-1]+closestlambda*mc->nxdsp+closestpsi*mc->nbetawav*mc->nxdsp;
    pick = xmc_random ();
    if (pick < *(ycumdist+mc->nxdsp-1)) {
	  find(ycumdist,mc->nxdsp,pick,&y_index);  
    } else goto redo;
    yshift=(delta_psi-*(mc->psigrid+closestpsi));
    find(mc->ys,mc->nxdsp,*(mc->ys+y_index)+yshift,&closesty);
    if (closesty!=mc->nxdsp-1) {
      if (xmc_random () < (fabs(*(mc->ys+closesty)-(*(mc->ys+y_index)+yshift))/
			   (fabs(*(mc->ys+closesty)-*(mc->ys+closesty+1)))))
	closesty++;
    }
    y_index=closesty;
    if (y_index>=mc->nxdsp || y_index<0) goto redo;

  }
  
  /* EXPOSURE MAP */

  if (xmc_random () >= *(mc->expo[event->rgs-1]+beta_index+mc->nbeta*y_index)) 
    goto redo;
  /* PULSE HEIGHT */
  find(mc->lambdagrid_ph,mc->nphwav,lambda,&closestphlambda);
  if (closestphlambda!=mc->nphwav-1) {
    if (xmc_random () < (fabs(*(mc->lambdagrid_ph+closestphlambda)-lambda))/
	(fabs(*(mc->lambdagrid_ph+closestphlambda)-
	      *(mc->lambdagrid_ph+closestphlambda+1))))
      closestphlambda++;
  }
  node=mc->tbetan[event->rgs-1]*beta_index*mc->betarebin+mc->torign[event->rgs-1];
  if (node <0) node=0;
  if (node >17) node=17;
  pcumdist=mc->phresponse[event->rgs-1]+closestphlambda*mc->nph+node*mc->nphwav*mc->nph; 
  pick = xmc_random ();
  if (pick < *(pcumdist+mc->nph-1)) {
    find(pcumdist,mc->nph,pick,&ph_index);
  } else goto redo;
  /* shift pulseheight */

  phshift=(HC/(lambda)-HC/(*(mc->lambdagrid_ph+closestphlambda)))*1000./mc->phrebin; 
  ph_index=ph_index+phshift;

  if (xmc_random () < (fabs(phshift-(int)phshift)))
    ph_index++;
  if (ph_index<0 || ph_index>=mc->nph) goto redo;
 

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

