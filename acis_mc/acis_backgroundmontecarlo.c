#include "../model_fit/model_fit.h"
#include "../model_fit/xmc_random.h"

int acis_backgroundmontecarlo(event_struct *event, model_struct *mo, mc_struct *mc,mode_struct *mode) {
  
  float pick;
  int l_index, k, nc=0;
  int phshift; int ph_index;
  float *pcumdist; float lambda; 
  int closestphlambda; int kk, map_index;
  
  event->rgs=0;
  event->beta=(int)(mc->nbeta*xmc_random_d());
  event->y=(int)(mc->nxdsp*xmc_random_d());
  map_index=event->beta+event->y*mc->nbeta;
  if (xmc_random() > *(mc->expo[event->rgs]+map_index)) goto bad;
  if ((kk=*(mc->acisdetmap+map_index))<0) goto bad;

  /* CHOOSE THE COMPONENT */
  findl(mo->epicb[mode->backgroundset].cfrac,4,xmc_random(),&nc);

  if (nc==0) {
    findl(mo->epicb[mode->backgroundset].particlearray,mc->nph,xmc_random(),&l_index); 
    lambda=l_index/mc->phperev+mc->lambdaphref; 
  } else if (nc==1) {
    findl(mo->epicb[mode->backgroundset].particlearray2,mc->nph,xmc_random(),&l_index); 
    lambda=l_index/mc->phperev+mc->lambdaphref; 
  } else if (nc==2) {
    /* DETECTOR NOISE MONTE CARLO */
    findl(mo->epicb[mode->backgroundset].noisearray,mc->nph,xmc_random(),&l_index);  
    lambda=l_index/mc->phperev+mc->lambdaphref; 
  } else {
    /* EMISSION LINE MONTE CARLO */
    pick=xmc_random();
    findl(mo->epicb[mode->backgroundset].clinenorm,mode->acisnline,pick,&l_index); 
    lambda=mo->epicb[mode->backgroundset].linearray[l_index];
  }
  findc(mc->lambdagrid_ph,mc->nphwav,lambda,&closestphlambda);
  pcumdist=mc->phresponse[kk]+closestphlambda*mc->nph;
  pick=xmc_random ();
  if (pick < *(pcumdist+mc->nph-1)) {
    findc(pcumdist,mc->nph,pick,&ph_index);
  } else goto bad;

  /* shift pulseheight */
  ph_index=(int)floor((ph_index+mc->lambdaphref*mc->phperev)/mc->phrebin+0.5); 
 
  event->ph=ph_index;


  return(0);
 bad:;
  return(1);


}
