#include "../model_fit/model_fit.h"
#include <limits.h>

int particlemontecarlo_chandra(event_struct *event, model_struct *mo, mc_struct *mc) {

  int i;
  float pick;
  float emax;
  float cc;
  float total;int l_index,x_index;
  int node;
  int phshift; int ph_index;
  float *pcumdist; float lambda; 
  int closestphlambda;
  double x,y;
  int ccd;
  JDMVector_Type mnc;
  Marx_Chip_To_MNC_Type *chip2mnc;
  int good;
  

  good=0;
  pick = xmc_random ();
   if (pick < mo->rgsb.norm[0]) ccd=4; 
   else if (pick< mo->rgsb.norm[0]+mo->rgsb.norm[1]) ccd=5; 
   else if (pick< mo->rgsb.norm[0]+mo->rgsb.norm[1]+
	    mo->rgsb.norm[2]) ccd=6;
   else if (pick< mo->rgsb.norm[0]+mo->rgsb.norm[1]+
	    mo->rgsb.norm[2]+mo->rgsb.norm[3]) ccd=7;
   else if (pick< mo->rgsb.norm[0]+mo->rgsb.norm[1]+
	    mo->rgsb.norm[2]+mo->rgsb.norm[3]+
	    mo->rgsb.norm[4]) ccd=8; 
   else ccd=9;
   
   /* PARTICLE PH DISTRIBUTION*/

   if (ccd==4 || ccd==6 || ccd==8 || ccd==9) {

     pick = xmc_random ();
     if (pick > *(mo->rgsb.pharray+mc->nph-1)) goto bad;
     hunt(mo->rgsb.pharray-1,mc->nph,pick,&l_index);  
     if (l_index==mc->nph) l_index--;
     if (l_index) l_index--;
     event->ph=l_index;
   } else if (ccd==7) {

     pick = xmc_random ();
     if (pick > *(mo->rgsb.noisearray+mc->nph-1)) goto bad;
     hunt(mo->rgsb.noisearray-1,mc->nph,pick,&l_index);  
     if (l_index==mc->nph) l_index--;
     if (l_index) l_index--;
     event->ph=l_index;

   } else {

     pick = xmc_random ();
     if (pick > *(mo->rgsb.ph2array+mc->nph-1)) goto bad;
     hunt(mo->rgsb.ph2array-1,mc->nph,pick,&l_index);  
     if (l_index==mc->nph) l_index--;
     if (l_index) l_index--;
     event->ph=l_index;

   }

   x = ( (xmc_random()*1024) - 1.0) + JDMrandom ();
   y = ( (xmc_random()*1024) - 1.0) + JDMrandom ();
       chip2mnc = mc->Chip_To_Mncs[ccd - (mc->The_Detector.first_chip_id)]; 
      if (-1 == marx_chip_to_mnc (chip2mnc, x, y, &mnc))
           good=1; 
       if (-1 == marx_mnc_to_fpc (mc->The_Detector.fp_coord_info, &mnc, &x, &y))           good=1; 
    x = x + 0.5;
    y = y + 0.5;
    event->beta=(unsigned long)((x-750)/mc->betarebin);
    event->y=(unsigned long)((((y-3604+(mc->DetOffset_Z)/(0.024))))/mc->yrebin);
    event->rgs=1;

    if (good==1) goto bad;

return(0);
 bad:;
return(1);


 }
