#include "../model_fit/model_fit.h"
#include "../model_fit/xmc_random.h"
#include <limits.h>

int epic_backgroundmontecarlo(event_struct *event, model_struct *mo, mc_struct *mc,mode_struct *mode) {
  
  int i;
  float pick;
  float picka;
  float emax;
  float cc;
  float total;int l_index,x_index;
  int node;
  int phshift; int ph_index;
  float *pcumdist; float energy,lambda; 
  int closestphlambda; int cuk;	 int kk;
  float xx, yy,rr,ww;
  
  
  
  
  picka = xmc_random ();

  



  /* PARTICLE MONTE CARLO */
  if (picka<mo->epicb[mode->backgroundset].particlefrac) {
    
    
    hunt(mo->epicb[mode->backgroundset].particlearray-1,mc->nph,xmc_random(),&l_index);  
    if (l_index==mc->nph) l_index--;
    if (l_index) l_index--;
    event->ph=l_index;
    
    event->beta=(int)(2000*xmc_random());
    event->y=(int)(2000*xmc_random());
   
    if (event->beta < 0 || event->beta >=2000 ||
	event->y < 0 || event->y >= 2000) goto bad;
    
    if (xmc_random() < mo->epicb[mode->backgroundset].particlenorm[1]) {
      if (xmc_random() < mo->epicb[mode->backgroundset].particlenorm[0]) {
	event->rgs=0;
      } else {
	event->rgs=1;
      }

    } else {
      event->rgs=2;
    }

    if (xmc_random() > *(mc->expo[event->rgs]+event->beta+event->y*mc->nbeta)) 
      goto bad;



  } else {
    picka = xmc_random ();

   
    if (picka < mo->epicb[mode->backgroundset].noisefrac) {
      /* DETECTOR NOISE MONTE CARLO */

      hunt(mo->epicb[mode->backgroundset].noisearray-1,mc->nph,xmc_random(),&l_index);  
      if (l_index==mc->nph) l_index--;
      if (l_index) l_index--;
      event->ph=l_index;
     
      event->beta=(int)(2000*xmc_random());
      event->y=(int)(2000*xmc_random());
     
      if (event->beta < 0 || event->beta >=2000 ||
	  event->y < 0 || event->y >= 2000) goto bad;
     
      if (xmc_random() < mo->epicb[mode->backgroundset].noisenorm[1]) {
	if (xmc_random() < mo->epicb[mode->backgroundset].noisenorm[0]) {
	  event->rgs=0;
	} else {
	  event->rgs=1;
	}
       
      } else {
	event->rgs=2;
      }
     
      if (xmc_random() > *(mc->expo[event->rgs]+event->beta+event->y*mc->nbeta)) goto bad;
     
     
     
     
    } else {
      /* EMISSION LINE MONTE CARLO */


      cuk=0;
     
      picka = xmc_random ();
      if (picka < mo->epicb[mode->backgroundset].linenorm[0]) {
       
       
	energy=1.486;
	if (xmc_random () < mo->epicb[mode->backgroundset].linenorm[2]) {
	  if (xmc_random () < mo->epicb[mode->backgroundset].linenorm[1]) {
	    event->rgs=0;
	  } else {
	    event->rgs=1;
	  }
	} else {
	  event->rgs=2;
	}
       

      } else if (picka<mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]) {
       
	energy=1.740;
	if (xmc_random () < mo->epicb[mode->backgroundset].linenorm[4]) {
	  event->rgs=0;
	} else {
	  event->rgs=1;
	}
       
      } else if (picka < mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]+mo->epicb[mode->backgroundset].linenorm[5]) {
       
	energy=2.112;
	if (xmc_random () < mo->epicb[mode->backgroundset].linenorm[6]) {
	  event->rgs=0;
	} else {
	  event->rgs=1;
	}



      } else if (picka<mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]+mo->epicb[mode->backgroundset].linenorm[5]+mo->epicb[mode->backgroundset].linenorm[7]) {
       
	energy=5.410;
	if (xmc_random () < mo->epicb[mode->backgroundset].linenorm[9]) {
	  if (xmc_random () < mo->epicb[mode->backgroundset].linenorm[8]) {
	    event->rgs=0;
	  } else {
	    event->rgs=1;
	  }
	} else {
	  event->rgs=2;
	}


      } else if (picka<mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]+mo->epicb[mode->backgroundset].linenorm[5]+mo->epicb[mode->backgroundset].linenorm[7]+mo->epicb[mode->backgroundset].linenorm[10]) {
       
	energy=5.895;
	if (xmc_random () < mo->epicb[mode->backgroundset].linenorm[11]) {
	  event->rgs=0;
	} else {
	  event->rgs=1;
	}
       
      } else if (picka<mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]+mo->epicb[mode->backgroundset].linenorm[5]+mo->epicb[mode->backgroundset].linenorm[7]+mo->epicb[mode->backgroundset].linenorm[10]+mo->epicb[mode->backgroundset].linenorm[12]) {
       
	energy=6.400;
	if (xmc_random () < mo->epicb[mode->backgroundset].linenorm[14]) {
	  if (xmc_random () < mo->epicb[mode->backgroundset].linenorm[13]) {
	    event->rgs=0;
	  } else {
	    event->rgs=1;
	  }
	} else {
	  event->rgs=2;
	}
       
      } else if (picka<mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]+mo->epicb[mode->backgroundset].linenorm[5]+mo->epicb[mode->backgroundset].linenorm[7]+mo->epicb[mode->backgroundset].linenorm[10]+mo->epicb[mode->backgroundset].linenorm[12]+mo->epicb[mode->backgroundset].linenorm[15]) {
       
	energy=7.475;
	event->rgs=2;
       
      } else if (picka<mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]+mo->epicb[mode->backgroundset].linenorm[5]+mo->epicb[mode->backgroundset].linenorm[7]+mo->epicb[mode->backgroundset].linenorm[10]+mo->epicb[mode->backgroundset].linenorm[12]+mo->epicb[mode->backgroundset].linenorm[15]+mo->epicb[mode->backgroundset].linenorm[16]) {
       
	energy=8.048;
	event->rgs=2;
	cuk=1;
       
      } else if (picka<mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]+mo->epicb[mode->backgroundset].linenorm[5]+mo->epicb[mode->backgroundset].linenorm[7]+mo->epicb[mode->backgroundset].linenorm[10]+mo->epicb[mode->backgroundset].linenorm[12]+mo->epicb[mode->backgroundset].linenorm[15]+mo->epicb[mode->backgroundset].linenorm[16]+mo->epicb[mode->backgroundset].linenorm[17]) {
       
	energy=8.630;
	event->rgs=2;
       
      } else if (picka<mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]+mo->epicb[mode->backgroundset].linenorm[5]+mo->epicb[mode->backgroundset].linenorm[7]+mo->epicb[mode->backgroundset].linenorm[10]+mo->epicb[mode->backgroundset].linenorm[12]+mo->epicb[mode->backgroundset].linenorm[15]+mo->epicb[mode->backgroundset].linenorm[16]+mo->epicb[mode->backgroundset].linenorm[17]+mo->epicb[mode->backgroundset].linenorm[18]) {
       
	energy=8.905;
	event->rgs=2;
	cuk=1;
       
      } else if (picka<mo->epicb[mode->backgroundset].linenorm[0]+mo->epicb[mode->backgroundset].linenorm[3]+mo->epicb[mode->backgroundset].linenorm[5]+mo->epicb[mode->backgroundset].linenorm[7]+mo->epicb[mode->backgroundset].linenorm[10]+mo->epicb[mode->backgroundset].linenorm[12]+mo->epicb[mode->backgroundset].linenorm[15]+mo->epicb[mode->backgroundset].linenorm[16]+mo->epicb[mode->backgroundset].linenorm[17]+mo->epicb[mode->backgroundset].linenorm[18]+mo->epicb[mode->backgroundset].linenorm[19]) {
       
	energy=9.700;
	if (xmc_random () <mo->epicb[mode->backgroundset].linenorm[20]) {
	  event->rgs=0;
	} else {
	  event->rgs=1;
	}


      } else {
	energy=11.442;
	if (xmc_random () <mo->epicb[mode->backgroundset].linenorm[21]) {
	  event->rgs=0;
	} else {
	  event->rgs=1;
	}
       
      }
     
     
      event->beta=(int)(2000*xmc_random());
      event->y=(int)(2000*xmc_random());
     
      if (event->beta < 0 || event->beta >=2000 ||
	  event->y < 0 || event->y >= 2000) goto bad;
      if (xmc_random () > *(mc->expo[event->rgs]+event->beta+event->y*mc->nbeta)) goto bad;
     

      lambda=energy;
      /* CCD redistribution and QE */
      if (event->rgs==0 || event->rgs==1) {
	hunt(mc->lambdagrid_ph-1,mc->nphwav,lambda,&closestphlambda);
	if (closestphlambda==mc->nphwav) {closestphlambda--;}
	else if (closestphlambda!=0) {closestphlambda--;
	if (((float)drand48()) < (fabs(*(mc->lambdagrid_ph+closestphlambda)-lambda))/
	    (fabs(*(mc->lambdagrid_ph+closestphlambda)-
		  *(mc->lambdagrid_ph+closestphlambda+1))))
	  closestphlambda++;}
	if (event->rgs==0) {
	  pcumdist=mc->phresponse[0]+closestphlambda*mc->nph; 
	} else if (event->rgs==1) {
	  pcumdist=mc->phresponse[1]+closestphlambda*mc->nph; 
	}
	pick=((float)drand48());
	if (pick < *(pcumdist+mc->nph-1)) {
	  hunt(pcumdist-1,mc->nph,pick,&ph_index);
	  if (ph_index==mc->nph) ph_index--;
	  if (ph_index) ph_index--;
	} else goto bad;
	/* shift pulseheight KA Added correctional factor*/
	// phshift=((lambda)-(*(mc->lambdagrid_ph+closestphlambda))+mc->lambdaphref)*mc->phperev;
	phshift=((lambda)-(*(mc->lambdagrid_ph+closestphlambda))+mc->lambdaphref+mc->lambdaphwid)*mc->phperev;
      } else {
	
	hunt(mc->lambdagrid_ph_pn-1,mc->nphwav,lambda,&closestphlambda);
	if (closestphlambda==mc->nphwav) {closestphlambda--;}
	else if (closestphlambda!=0) {closestphlambda--;
	if (((float)drand48()) < (fabs(*(mc->lambdagrid_ph_pn+closestphlambda)-lambda))/
	    (fabs(*(mc->lambdagrid_ph_pn+closestphlambda)-
		  *(mc->lambdagrid_ph_pn+closestphlambda+1)))) 
	  closestphlambda++;}
	/* kk=(int)(9-(abs(event->y-211)/(82.57/5.))); */
	kk=(int)(10-(abs((float)(event->y)/5-211)/(82.57/5.)));
	if (kk<0) kk=0;
	if (kk>9) kk=9;
	pcumdist=mc->phresponse[2+kk]+closestphlambda*mc->nph; 
	pick=((float)drand48());
	
	if (pick < *(pcumdist+mc->nph-1)) {
	  hunt(pcumdist-1,mc->nph,pick,&ph_index);
	  if (ph_index==mc->nph) ph_index--;
	  if (ph_index) ph_index--;
	} else goto bad;
	/* shift pulseheight */
	//KA  changed
	//phshift=(((lambda)-(*(mc->lambdagrid_ph_pn+closestphlambda)))+mc->lambdaphref_pn)*mc->phperev;
	 phshift=((lambda)-(*(mc->lambdagrid_ph_pn+closestphlambda))+mc->lambdaphref_pn+mc->lambdaphwid)*mc->phperev;
      }
      
      ph_index=ph_index+phshift;

      if (((float)drand48()) < (fabs(phshift-(int)phshift)))
	ph_index++;
      if (ph_index<0 || ph_index>=mc->nph) goto bad;
     
      ph_index=ph_index/mc->phrebin;
     
      event->ph=ph_index;
      
      if (cuk==1) {
       
	xx=(float)event->beta-1000.0;
	yy=(float)event->y-1000.0;
	rr=sqrt((xx-mo->epicb[mode->backgroundset].cukcenter[0])*(xx-mo->epicb[mode->backgroundset].cukcenter[0])+
		(yy-mo->epicb[mode->backgroundset].cukcenter[1])*(yy-mo->epicb[mode->backgroundset].cukcenter[1]));
	ww=fabs(xx-mo->epicb[mode->backgroundset].cukcenter[0]);
       
	if (ww<mo->epicb[mode->backgroundset].cukwidth && rr<mo->epicb[mode->backgroundset].cukcircle) goto bad;
       
       
      }




    }
   
  }



  return(0);
 bad:;
  return(1);


}
