#include "../model_fit/model_fit.h"
#include "epic.h"

int montecarlo_epic(event,mc)
    event_struct *event; mc_struct *mc;
{
  int goodphoton;
  int ph_index,x_index,y_index,psf_index,psf_index2,rr;
  float r,rs,rarcm;
  float lambda;
  int closestphlambda,closestpsflambda,closestviglambda,closestrgaviglambda,closestarealambda;
  float *pcumdist;
  float pick;
  float phshift;
  float phi;
  float vfactor;
  int instrument;
  float tempf1;
  int kk;
  float x,y,z,dphi,dpsi,x_prime,y_prime,z_prime;

  goodphoton=1; /* 0=good 1=bad */
  lambda=HC/event->lambda;

  /* DETERMINE WHICH INSTRUMENT FIRST */
  /* XRT 1 = MOS 1 */
  /* XRT 2 = MOS 2 */
  /* XRT 3 = PN */

  tempf1=((float)drand48());
  if (tempf1<mc->peakfrac[0]) instrument=0;
  else if (tempf1<mc->peakfrac[1]) instrument=1; 
  else instrument=2;


  /* BORESIGHT */
      x=-cos(-event->phi);
      y=-sin(event->psi);
      z=-sin(-event->phi);
      if (instrument==0) {
      x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
      y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
      z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
      } else if (instrument==1) {
      x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
      y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
      z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
      } else {
      x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
      y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
      z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
      }

        dphi=atan(-z_prime/(-x_prime)); 
      if (dphi>mc->maxphi || dphi<mc->minphi) goto redo;
        dpsi=-asin(-y_prime); 
      if (dpsi>mc->maxpsi || dpsi<mc->minpsi) goto redo;

 
  /* MIRROR/FILTER EFFICIENCY */
	  hunt(mc->lambdagrid_area-1,mc->nareawav,lambda,&closestarealambda);
	  if (closestarealambda==mc->nareawav) {closestarealambda--;}
	  else if (closestarealambda!=0) {closestarealambda--;
	  if (((float)drand48()) < (fabs(*(mc->lambdagrid_area+closestarealambda)-lambda))/
	      (fabs(*(mc->lambdagrid_area+closestarealambda)-
		    *(mc->lambdagrid_area+closestarealambda+1))))
	    closestarealambda++;}
	  pick=((float)drand48());
	  if (pick>*(mc->mirrorarea[instrument]+closestarealambda)) goto redo;

  /* VIGNETTING */

	  r=sqrt(dphi*dphi+dpsi*dpsi)/ARCSEC;
	  rarcm=r/60.;
	  hunt(mc->rgrid_vig-1,mc->nrs_vig,r,&rr);
	  if (rr==mc->nrs_vig) {rr--;} 
	  else if (rr!=0) {rr--;
	    if (((float)drand48()) < (fabs(*(mc->rgrid_vig+rr)-r))/
	      (fabs(*(mc->rgrid_vig+rr)-
		    *(mc->rgrid_vig+rr+1))))
	      rr++;}

 	  hunt(mc->lambdagrid_vig-1,mc->nvigwav,lambda,&closestviglambda);
	  if (closestviglambda==mc->nvigwav) {closestviglambda--;}
	  else if (closestviglambda!=0) {closestviglambda--;
	  if (((float)drand48()) < (fabs(*(mc->lambdagrid_vig+closestviglambda)-lambda))/
	      (fabs(*(mc->lambdagrid_vig+closestviglambda)-
		    *(mc->lambdagrid_vig+closestviglambda+1))))
	    closestviglambda++;}
	  vfactor=*(mc->vigresponse[instrument]+closestviglambda*mc->nrs_vig+rr); 

	  if ((float)drand48()>vfactor) goto redo;

     /* RGA VIGNETTING (should go later after PSF?)*/

	  if (instrument==0 || instrument==1) {
 	  hunt(mc->lambdagrid_rgavig-1,mc->nrgavigwav,lambda,&closestrgaviglambda);
	  if (closestrgaviglambda==mc->nrgavigwav) {closestrgaviglambda--;}
	  else if (closestrgaviglambda!=0) {closestrgaviglambda--;
	  if (((float)drand48()) < (fabs(*(mc->lambdagrid_rgavig+closestrgaviglambda)-lambda))/
	      (fabs(*(mc->lambdagrid_rgavig+closestrgaviglambda)-
		    *(mc->lambdagrid_rgavig+closestrgaviglambda+1))))
	    closestrgaviglambda++;}
	  /* CHECK SIGN OF THIS */
/* 	  vfactor=(*(mc->rgavigresponse[instrument]+closestrgaviglambda))*(1-6700./7500.*(dphi)/(1.58*DEGREE)*cos(dpsi));  */
	  vfactor=(*(mc->rgavigresponse[instrument]+closestrgaviglambda))*(1+6700./7500.*(dphi)/(1.58*DEGREE)*cos(dpsi)); 

	  if ((float)drand48()>vfactor) goto redo;
	  }




  /* PSF: 2D psf */
	  hunt(mc->lambdagrid_psf-1,mc->npsfwav,lambda,&closestpsflambda);
	  if (closestpsflambda==mc->npsfwav) {closestpsflambda--;}
	  else if (closestpsflambda!=0) {closestpsflambda--;
	  if (((float)drand48()) < (fabs(*(mc->lambdagrid_psf+closestpsflambda)-lambda))/
	      (fabs(*(mc->lambdagrid_psf+closestpsflambda)-
		    *(mc->lambdagrid_psf+closestpsflambda+1))))
	    closestpsflambda++;}

	  hunt(mc->offrgrid_psf-1,mc->noffr_psf,rarcm,&rr);
	  if (rr==mc->noffr_psf) {rr--;}
	  else if (rr!=0) {rr--;
	  if (((float)drand48()) < (fabs(*(mc->offrgrid_psf+rr)-rarcm))/
	      (fabs(*(mc->offrgrid_psf+rr)-
		    *(mc->offrgrid_psf+rr+1))))
	    rr++;}	  

	  
	  // [instrument]
	  //fprintf(stderr, "rr %i lambd %i \n", rr, closestpsflambda);
	  //rr=5;
	  //closestpsflambda=6;

	  pcumdist=mc->psfresponse[0]+(closestpsflambda*mc->nrs_psf*(mc->nrs_psf+1))+(rr*mc->npsfwav*mc->nrs_psf*(mc->nrs_psf+1)); 
	  
	  pick=((float)drand48());
	  if (pick < *(pcumdist+mc->nrs_psf-1)) {
	    hunt(pcumdist-1,mc->nrs_psf,pick,&psf_index);
	    if (psf_index==mc->nrs_psf) psf_index--;
	    if (psf_index) psf_index--;
	  } else goto redo;

	  //psf_index+1 is due to structure of psf file
	  pcumdist=mc->psfresponse[0]+(closestpsflambda*mc->nrs_psf*(mc->nrs_psf+1))+(rr*mc->npsfwav*mc->nrs_psf*(mc->nrs_psf+1))+(psf_index+1)*mc->nrs_psf;
	  pick=((float)drand48());
	  if (pick < *(pcumdist+mc->nrs_psf-1)) {
	    hunt(pcumdist-1,mc->nrs_psf,pick,&psf_index2);
	    if (psf_index2==mc->nrs_psf) psf_index2--;
	    if (psf_index2) psf_index2--;
	  } else goto redo;

	  /* shift psf */
	  x=*(mc->rgrid_psf+psf_index);
	  y=*(mc->rgrid_psf+psf_index2);
	  phi=atan(dpsi/dphi);

	    //2*M_PI*((float)drand48());
	  /*     x_index=(int)((dphi/ARCSEC+rs*cos(phi))+1000)/5; */
	  /*      y_index=(int)((dpsi/ARCSEC+rs*sin(phi))+1000)/5; */
	  //x_index=(int)((dphi/ARCSEC+rs*cos(phi))+1000);
	  //y_index=(int)((dpsi/ARCSEC+rs*sin(phi))+1000);

	  if (((float)drand48())<0.5) {x=-x;}
	  if (((float)drand48())<0.5) {y=-y;}
	  x_index=(int)((dphi/ARCSEC+y*cos(phi)-x*sin(phi))+1000);
	  y_index=(int)((dpsi/ARCSEC+y*sin(phi)+x*cos(phi))+1000);

	  //fprintf(stderr, "dphi %f dpsi %f xi %i yi %i \n", dphi/ARCSEC, dpsi/ARCSEC,x_index, y_index);

    
     /* EXPOSURE MAP */
     if (x_index<0 || y_index<0 || x_index>=2000 || y_index>=2000) goto redo;
/*      if (x_index<0 || y_index<0 || x_index>=400 || y_index>=400) goto redo; */
     if (((float)drand48()) > *(mc->expo[instrument]+x_index+y_index*mc->nbeta))goto redo;


     /* CCD redistribution and QE */
     // MOS
     if (instrument==0 || instrument==1) {
       hunt(mc->lambdagrid_ph-1,mc->nphwav,lambda,&closestphlambda);
       if (closestphlambda==mc->nphwav) {closestphlambda--;}
       else if (closestphlambda!=0) {closestphlambda--;
	 if (((float)drand48()) < (fabs(*(mc->lambdagrid_ph+closestphlambda)-lambda))/
	     (fabs(*(mc->lambdagrid_ph+closestphlambda)-
		   *(mc->lambdagrid_ph+closestphlambda+1))))
	   closestphlambda++;}
       
       if (instrument==0) {
	 if ((x_index-1012.65)*(x_index-1012.65)+(y_index-991.75)*(y_index-991.75) < 237.16) {
	   kk=0;
	 } else if ((x_index-1012.65)*(x_index-1012.65)+(y_index-991.75)*(y_index-991.75) < 1568.16) {
	   kk=1;
	 } else {
	   kk=2;
	 }
	 pcumdist=mc->phresponse[kk]+closestphlambda*mc->nph; 
       } else if (instrument==1) {
	 if ((x_index-1000.55)*(x_index-1000.55)+(y_index-1001.65)*(y_index-1001.65) < 237.16) {
	   kk=0;
	 } else if ((x_index-1000.55)*(x_index-1000.55)+(y_index-1001.65)*(y_index-1001.65) < 1568.16) {
	   kk=1;
	 } else {
	   kk=2;
	 }
	 pcumdist=mc->phresponse[3+kk]+closestphlambda*mc->nph; 
       }
       pick=((float)drand48());
       if (pick < *(pcumdist+mc->nph-1)) {
	 hunt(pcumdist-1,mc->nph,pick,&ph_index);
	 if (ph_index==mc->nph) ph_index--;
	 if (ph_index) ph_index--;
       } else goto redo;
       /* shift pulseheight */
       //phshift=((lambda)-(*(mc->lambdagrid_ph+closestphlambda))+mc->lambdaphref)*mc->phperev;
       phshift=((lambda)-(*(mc->lambdagrid_ph+closestphlambda))+mc->lambdaphref+mc->lambdaphwid)*mc->phperev;
     
     // PN
     } else {
       
       hunt(mc->lambdagrid_ph_pn-1,mc->nphwav,lambda,&closestphlambda);
       if (closestphlambda==mc->nphwav) {closestphlambda--;}
       else if (closestphlambda!=0) {closestphlambda--;
	 if (((float)drand48()) < (fabs(*(mc->lambdagrid_ph_pn+closestphlambda)-lambda))/
	     (fabs(*(mc->lambdagrid_ph_pn+closestphlambda)-
		   *(mc->lambdagrid_ph_pn+closestphlambda+1))))
	   closestphlambda++;}
       
       kk=(int)(10-(abs((float)y_index-1050)/80));
       if (kk<0) kk=0;
       if (kk>9) kk=9;
       
       pcumdist=mc->phresponse[6+kk]+closestphlambda*mc->nph; 
       pick=((float)drand48());
       if (pick < *(pcumdist+mc->nph-1)) {
	 hunt(pcumdist-1,mc->nph,pick,&ph_index);
	 if (ph_index==mc->nph) ph_index--;
	 if (ph_index) ph_index--;
       } else goto redo;
       /* shift pulseheight */
       //phshift=(((lambda)-(*(mc->lambdagrid_ph_pn+closestphlambda)))+mc->lambdaphref_pn)*mc->phperev;
       phshift=((lambda)-(*(mc->lambdagrid_ph_pn+closestphlambda))+mc->lambdaphref_pn+mc->lambdaphwid)*mc->phperev;
     }
     


     ph_index=ph_index+phshift;

     if (((float)drand48()) < (fabs(phshift-(int)phshift)))
	 ph_index++;
     if (ph_index<0 || ph_index>=mc->nph) goto redo;

     ph_index=ph_index/mc->phrebin;

/*      printf("%f %f\n",dphi/ARCSEC,dpsi/ARCSEC); */


 goodphoton=0;
 redo:;
 if (goodphoton==0) {
 event->beta=x_index;
 event->ph=ph_index;
 event->y=y_index;
 event->rgs=instrument;
 return(0); }
 else {
   event->beta=0;
   event->ph=0;
   event->y=0;
   event->rgs=0;
   return(1);
 }
}
