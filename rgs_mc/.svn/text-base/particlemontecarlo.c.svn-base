#include "../model_fit/model_fit.h"
#include "../model_fit/xmc_random.h"
#include <limits.h>

int particlemontecarlo (event_struct *event, model_struct *mo, mc_struct *mc,mode_struct *mode) {

  int i;
  float pick;
  float picka;
  float emax;
  float cc;
  float total;int l_index,x_index;
  int node;
  int phshift; int ph_index;
  float *pcumdist; float lambda; 
  int closestphlambda;
  

  picka = xmc_random ();

  if (picka < mo->rgsb[mode->backgroundset].particlenorm) {


    /* PARTICLE MONTECARLO */
    if (xmc_random () < 0.5) event->rgs=1; else event->rgs=2; 


    /* CHOOSE BETA: */
    hunt(mo->rgsb[mode->backgroundset].betaarray-1,mc->nbeta,xmc_random(),&l_index);  
    if (l_index==mc->nbeta) l_index--;
    if (l_index) l_index--;
    event->beta=l_index;

    /* CHOOSE XDISP: */
    hunt(mo->rgsb[mode->backgroundset].xdsparray-1,mc->nxdsp,xmc_random(),&l_index);  
    if (l_index==mc->nxdsp) l_index--;
    if (l_index) l_index--;
    event->y=l_index;

    /* CHECK EXPOSURE MAP */
    if (event->beta >= mc->nbeta || event->beta <0 || 
	event->y >=mc->nxdsp || event->y <0) goto bad;
    if (xmc_random() >= *(mc->expo[event->rgs-1]+event->beta+mc->nbeta*event->y)) goto bad;

    /* CHOOSE PH: */
    hunt(mo->rgsb[mode->backgroundset].pharray-1,mc->nph,xmc_random(),&l_index);  
    if (l_index==mc->nph) l_index--;
    if (l_index) l_index--;
    event->ph=l_index;


  } else  {

    picka = xmc_random ();

    if (picka>mo->rgsb[mode->backgroundset].noisecalib) {

      /* READOUT NOISE MONTE CARLO */
      if (xmc_random () < 0.5) event->rgs=1; else event->rgs=2; 

      /* UNIFORM IN BETA*/

    redonoisebeta:;
      event->beta = mc->nbeta * xmc_random ();

      node=mc->tbetan[event->rgs-1]*event->beta*mc->betarebin+mc->torign[event->rgs-1];
      if (node <0) node=0;
      if (node >17) node=17;

      if (event->rgs==1 && node!=2) {
	if (xmc_random () < 0.7) goto redonoisebeta;    
      }
      if (event->rgs==2 && node!=2 && node!=3) {
	if (xmc_random () < 0.6) goto redonoisebeta;
	if (node==0) {
	  if (xmc_random () < 0.4) goto redonoisebeta;	      
	}
      }

      /* UNIFORM IN Y */
      event->y = mc->nxdsp * xmc_random ();

      /* CHECK EXPO MAP */
      if (event->beta >= mc->nbeta || event->beta <0 || 
	  event->y >=mc->nxdsp || event->y <0) goto bad;
      if (xmc_random() >= *(mc->expo[event->rgs-1]+event->beta+mc->nbeta*event->y)) goto bad;

      /* NOISE PH DISTRIBUTION*/
      hunt(mo->rgsb[mode->backgroundset].noisearray-1,mc->nph,xmc_random(),&l_index);  
      if (l_index==mc->nph) l_index--;
      if (l_index) l_index--;
      event->ph=l_index;




    } else {



      /* CALIBRATION SOURCE MONTE CARLO */

      hunt(mo->rgsb[mode->backgroundset].calibarray-1,NCALIB,xmc_random(),&l_index);  
      if (l_index==NCALIB) l_index--;
      if (l_index) l_index--;
      pick = xmc_random ();
      if (pick < 0.5) l_index=-l_index;
      if (l_index==0  && pick>=0.25) goto bad;
      hunt(mo->rgsb[mode->backgroundset].calibarrayx-1,NCALIB,xmc_random(),&x_index);  
      if (x_index==NCALIB) x_index--;
      if (x_index) x_index--;
      pick = xmc_random ();
      if (pick < 0.5) x_index=-x_index;
      if (x_index==0 && pick>=0.25) goto bad;

      picka = xmc_random ();

      if (picka<mo->rgsb[mode->backgroundset].norm[0]) {

	event->rgs=1;
	event->beta=(2.0-mc->torign[event->rgs-1])/(mc->tbetan[event->rgs-1]*mc->betarebin)+l_index*7500./6700.;
	event->y=mo->rgsb[mode->backgroundset].xdspc+x_index;
	lambda=mo->rgsb[mode->backgroundset].llow;

      } else if (picka<mo->rgsb[mode->backgroundset].norm[0]+mo->rgsb[mode->backgroundset].norm[1]) {

	event->rgs=1;
	event->beta=(4.0-mc->torign[event->rgs-1])/(mc->tbetan[event->rgs-1]*mc->betarebin)+l_index*7500./6700.;
	event->y=mo->rgsb[mode->backgroundset].xdspc+x_index;
	lambda=mo->rgsb[mode->backgroundset].lhigh;


      } else if (picka<mo->rgsb[mode->backgroundset].norm[0]+mo->rgsb[mode->backgroundset].norm[1]+mo->rgsb[mode->backgroundset].norm[2]) {

	event->rgs=1;
	event->beta=(12.0-mc->torign[event->rgs-1])/(mc->tbetan[event->rgs-1]*mc->betarebin)+l_index*7500./6700.;
	event->y=mo->rgsb[mode->backgroundset].xdspc+x_index;
	lambda=mo->rgsb[mode->backgroundset].llow;

      } else if (picka<mo->rgsb[mode->backgroundset].norm[0]+mo->rgsb[mode->backgroundset].norm[1]+mo->rgsb[mode->backgroundset].norm[2]+mo->rgsb[mode->backgroundset].norm[3]) {

	event->rgs=1;
	event->beta=(14.0-mc->torign[event->rgs-1])/(mc->tbetan[event->rgs-1]*mc->betarebin)+l_index*7500./6700.;
	event->y=mo->rgsb[mode->backgroundset].xdspc+x_index;
	lambda=mo->rgsb[mode->backgroundset].lhigh;

      } else if (picka<mo->rgsb[mode->backgroundset].norm[0]+mo->rgsb[mode->backgroundset].norm[1]+mo->rgsb[mode->backgroundset].norm[2]+mo->rgsb[mode->backgroundset].norm[3]+mo->rgsb[mode->backgroundset].norm[4]) {
	
	event->rgs=2;
	event->beta=(2.0-mc->torign[event->rgs-1])/(mc->tbetan[event->rgs-1]*mc->betarebin)+l_index*7500./6700.;
	event->y=mo->rgsb[mode->backgroundset].xdspc+x_index;
	lambda=mo->rgsb[mode->backgroundset].llow;

      } else if (picka<mo->rgsb[mode->backgroundset].norm[0]+mo->rgsb[mode->backgroundset].norm[1]+mo->rgsb[mode->backgroundset].norm[2]+mo->rgsb[mode->backgroundset].norm[3]+mo->rgsb[mode->backgroundset].norm[4]+mo->rgsb[mode->backgroundset].norm[5]) {

	event->rgs=2;
	event->beta=(4.0-mc->torign[event->rgs-1])/(mc->tbetan[event->rgs-1]*mc->betarebin)+l_index*7500./6700.;
	event->y=mo->rgsb[mode->backgroundset].xdspc+x_index;
	lambda=mo->rgsb[mode->backgroundset].lhigh;


      } else if (picka<mo->rgsb[mode->backgroundset].norm[0]+mo->rgsb[mode->backgroundset].norm[1]+mo->rgsb[mode->backgroundset].norm[2]+mo->rgsb[mode->backgroundset].norm[3]+mo->rgsb[mode->backgroundset].norm[4]+mo->rgsb[mode->backgroundset].norm[5]+mo->rgsb[mode->backgroundset].norm[6]) {

	event->rgs=2;
	event->beta=(12.0-mc->torign[event->rgs-1])/(mc->tbetan[event->rgs-1]*mc->betarebin)+l_index*7500./6700.;
	event->y=mo->rgsb[mode->backgroundset].xdspc+x_index;
	lambda=mo->rgsb[mode->backgroundset].llow;

      } else {

	event->rgs=2;
	event->beta=(14.0-mc->torign[event->rgs-1])/(mc->tbetan[event->rgs-1]*mc->betarebin)+l_index*7500./6700.;
	event->y=mo->rgsb[mode->backgroundset].xdspc+x_index;
	lambda=mo->rgsb[mode->backgroundset].lhigh;

      } 

 




      if (event->beta >= mc->nbeta || event->beta <0 || 
	  event->y >=mc->nxdsp || event->y <0) goto bad;

      if (xmc_random () >= *(mc->expo[event->rgs-1]+event->beta+mc->nbeta*event->y)) goto bad;

      hunt(mc->lambdagrid_ph-1,mc->nphwav,lambda,&closestphlambda);
      if (closestphlambda==mc->nphwav) {closestphlambda--;}
      else if (closestphlambda!=0) {closestphlambda--;
	if (xmc_random () < (fabs(*(mc->lambdagrid_ph+closestphlambda)-lambda))/
	    (fabs(*(mc->lambdagrid_ph+closestphlambda)-
		  *(mc->lambdagrid_ph+closestphlambda+1))))
	  closestphlambda++;}
      node=mc->tbetan[event->rgs-1]*event->beta*mc->betarebin+mc->torign[event->rgs-1];
      if (node <0) node=0;
      if (node >17) node=17;
      pcumdist=mc->phresponse[event->rgs-1]+closestphlambda*mc->nph+node*mc->nphwav*mc->nph;
      pick = xmc_random ();
      if (pick < *(pcumdist+mc->nph-1)) {
	hunt(pcumdist-1,mc->nph,pick,&ph_index);
	if (ph_index==mc->nph) ph_index--;
	if (ph_index) ph_index--;
      } else goto bad;
      /* shift pulseheight */
      phshift=(HC/(lambda)-HC/(*(mc->lambdagrid_ph+closestphlambda)))*1000./mc->phrebin;
      ph_index=ph_index+phshift;
      event->ph=ph_index;
      if (event->ph<0 || event->ph>=mc->nph) goto bad;
      /*       fprintf(stderr,"s%e %e %d %d %d\n",lambda,*(mc->lambdagrid_ph+closestphlambda),phshift,ph_index,closestphlambda); */

    }
  }

  return(0);
 bad:;
  return(1);
 

}
