#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include "../model_fit/xmc_random.h"
#include "../model_fit/model_fit.h"

extern EMap_Bilinear_Interp_Type MNC_Bilinear_Interp;

int montecarlo_acis(event,mc)
    event_struct *event; mc_struct *mc;
{
  int goodphoton;
  int ph_index,x_index,y_index,psf_index,rr;
  float r,rarcm,rs,phi;
  float lambda;
  int closestviglambda,closestarealambda;
  float *pcumdist;
  float pick;
  float phshift;
  double theta, mnc[3], len;
  float vfactor;
  int instrument;
  int kk,map_index;
  float dphi,dpsi;

  goodphoton=1; /* 0=good 1=bad */
  lambda=HC/event->lambda;   //keV

  instrument=0;

  dphi=event->phi; 
  dpsi=event->psi;

  (void) emap_bilinear_interp (&MNC_Bilinear_Interp, dphi, dpsi, mnc);
  len = sqrt(mnc[0]*mnc[0] + mnc[1]*mnc[1] + mnc[2]*mnc[2]);
  mnc[0] /= len;
  if ( mnc[0]<0 ) mnc[0]=-mnc[0];
  theta=acos(mnc[0])/ARCMIN;
  //printf("theta %f\n",theta);

  /* MIRROR/FILTER EFFICIENCY */
  findc(mc->lambdagrid_area,mc->nareawav,lambda,&closestarealambda);
  if (xmc_random() > *(mc->mirrorarea[instrument]+closestarealambda)) goto redo;

  /* VIGNETTING */
  r=theta*60; //arcsec
  findc(mc->rgrid_vig,mc->nrs_vig,r,&rr);
  findc(mc->lambdagrid_vig,mc->nvigwav,lambda,&closestviglambda);
  vfactor=*(mc->vigresponse[instrument]+closestviglambda*mc->nrs_vig+rr); 
  if (xmc_random()>vfactor) goto redo;

  /* PSF: 1D psf */
  rarcm=theta;
  findc(mc->offrgrid_psf,mc->noffr_psf,rarcm,&rr);
  pcumdist=mc->psfresponse[instrument]+(closestviglambda+rr*mc->npsfwav)*mc->nrs_psf;
  pick=xmc_random();
  if (pick < *(pcumdist+mc->nrs_psf-1)) {
    findc(pcumdist,mc->nrs_psf,pick,&psf_index);
  } else goto redo;

  /* shift psf */
  rs=*(mc->rgrid_psf+psf_index);
  phi=2*M_PI*xmc_random();
  x_index=(int)floor((dphi/ARCSEC+rs*cos(phi))/mc->betarebin+mc->betaref+0.5);
  y_index=(int)floor((dpsi/ARCSEC+rs*sin(phi))/mc->yrebin+mc->xdspref+0.5);
    
  /* EXPOSURE MAP */
  if (x_index<0 || y_index<0 || x_index>=mc->nbeta || y_index>=mc->nxdsp) goto redo;
  map_index=x_index+y_index*mc->nbeta;
  if (xmc_random() > *(mc->expo[instrument]+map_index)) goto redo;

  if ((kk=*(mc->acisdetmap+map_index))<0) goto redo;
  /* QE x acis absorption */  
  if (xmc_random() > *(mc->acisqe[kk]+closestarealambda)) goto redo;
  /* CCD redistribution */
  pcumdist=mc->phresponse[kk]+closestarealambda*mc->nph; 

  pick=xmc_random();
  if (pick < *(pcumdist+mc->nph-1)) {
    findc(pcumdist,mc->nph,pick,&ph_index);
  } else goto redo;

  /* shift pulseheight */
  ph_index=(int)floor((ph_index+mc->lambdaphref*mc->phperev)/mc->phrebin+0.5);
  goodphoton=0;
 redo:;
  if (goodphoton==0) {
    event->beta=x_index;  
    event->ph=ph_index;
    event->y=y_index;
    event->rgs=instrument;
    return(0); 
  } else {
    event->beta=0;
    event->ph=0;
    event->y=0;
    event->rgs=0;
    return(1);
  }
}
