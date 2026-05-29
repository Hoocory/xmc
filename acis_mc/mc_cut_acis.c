#include "../rgs_mc/rgs_mc.h"
#include <limits.h>

int mc_cut_acis(event,mc)
     event_struct *event; mc_struct *mc;
{
 double t;

 if (mc->cutp==1) {
/* PH CUT */  
   t=event->ph*mc->phrebin/mc->phperev; // ph * EWID  (keV)
   if ((t < mc->energycutlow) || (t > mc->energycuthigh)) {
     goto bad;
   }
 }

 if (mc->cutb==1) {
/* PHI CUT */  
   t=(event->beta-mc->betaref)*mc->betarebin*ARCSEC; // in rad
   if (mc->acutb==0) {
     if ((t < mc->rphicutlow[0]) || (t > mc->rphicuthigh[0])) {
       goto bad;
     }
   } else {  // ANTI PHI CUT
     if ((t > mc->rphicutlow[0]) && (t < mc->rphicuthigh[0])) {
       goto bad;
     } 
   }
 }

 if (mc->cuty==1) {
/* PSI CUT */
   t=(event->y-mc->xdspref)*mc->yrebin*ARCSEC;  // in rad
   if (mc->acuty==0) {
     if ((t < mc->rpsicutlow[0]) || (t > mc->rpsicuthigh[0])) {
       goto bad;
     }
   } else {
     if ((t > mc->rpsicutlow[0]) && (t < mc->rpsicuthigh[0])) {
       goto bad;
     }
   } 
 }

 good:;
		 return(0);
 bad:;
		 return(1);
}
