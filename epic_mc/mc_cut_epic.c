#include "../rgs_mc/rgs_mc.h"
#include <limits.h>

int mc_cut_epic(event,mc)
     event_struct *event; mc_struct *mc;
{



 if (mc->cutp==1) {
/* PH CUT */

   if (mc->cutp_pn==1) {

     if (event->rgs==0 || event->rgs==1) {
if ((event->ph*mc->phrebin/mc->phperev < mc->energycutlow) ||
    (event->ph*mc->phrebin/mc->phperev > mc->energycuthigh)) {
goto bad;
}
     } else {

if ((event->ph*mc->phrebin/mc->phperev < mc->energycutlow_pn) ||
    (event->ph*mc->phrebin/mc->phperev > mc->energycuthigh_pn)) {
goto bad;
}


     }

   } else {

if ((event->ph*mc->phrebin/mc->phperev < mc->energycutlow) ||
    (event->ph*mc->phrebin/mc->phperev > mc->energycuthigh)) {
goto bad;
}


   }
 }




 if (mc->cutb==1) {

/* PHI CUT */
   if (event->rgs==0) {
/* if ((event->beta*5.0*ARCSEC-1000.0*ARCSEC < mc->rphicutlow[0]) || */
/*     (event->beta*5.0*ARCSEC-1000.0*ARCSEC > mc->rphicuthigh[0])) { */
/* goto bad; */
if ((event->beta*1.0*ARCSEC-1000.0*ARCSEC < mc->rphicutlow[0]) ||
    (event->beta*1.0*ARCSEC-1000.0*ARCSEC > mc->rphicuthigh[0])) {
goto bad;
}
   } else if (event->rgs==1) {
/* if ((event->beta*5.0*ARCSEC-1000.0*ARCSEC < mc->rphicutlow[1]) || */
/*     (event->beta*5.0*ARCSEC-1000.0*ARCSEC > mc->rphicuthigh[1])) { */
/* goto bad; */
if ((event->beta*1.0*ARCSEC-1000.0*ARCSEC < mc->rphicutlow[1]) ||
    (event->beta*1.0*ARCSEC-1000.0*ARCSEC > mc->rphicuthigh[1])) {
goto bad;
 }
   } else {
/* if ((event->beta*5.0*ARCSEC-1000.0*ARCSEC < mc->rphicutlow[2]) || */
/*     (event->beta*5.0*ARCSEC-1000.0*ARCSEC > mc->rphicuthigh[2])) { */
/* goto bad; */
if ((event->beta*1.0*ARCSEC-1000.0*ARCSEC < mc->rphicutlow[2]) ||
    (event->beta*1.0*ARCSEC-1000.0*ARCSEC > mc->rphicuthigh[2])) {
goto bad;
 }
   }

   if (mc->acutb==1) {

   if (event->rgs==0) {
/* if ((event->beta*5.0*ARCSEC-1000.0*ARCSEC > mc->rphicutlow[0]) && */
/*     (event->beta*5.0*ARCSEC-1000.0*ARCSEC < mc->rphicuthigh[0])) { */
/* goto bad; */
if ((event->beta*1.0*ARCSEC-1000.0*ARCSEC > mc->rphicutlow[0]) &&
    (event->beta*1.0*ARCSEC-1000.0*ARCSEC < mc->rphicuthigh[0])) {
goto bad;
}
   } else if (event->rgs==1) {
/* if ((event->beta*5.0*ARCSEC-1000.0*ARCSEC > mc->rphicutlow[1]) && */
/*     (event->beta*5.0*ARCSEC-1000.0*ARCSEC < mc->rphicuthigh[1])) { */
/* goto bad; */
if ((event->beta*1.0*ARCSEC-1000.0*ARCSEC > mc->rphicutlow[1]) &&
    (event->beta*1.0*ARCSEC-1000.0*ARCSEC < mc->rphicuthigh[1])) {
goto bad;
 }
   } else {
/* if ((event->beta*5.0*ARCSEC-1000.0*ARCSEC > mc->rphicutlow[2]) && */
/*     (event->beta*5.0*ARCSEC-1000.0*ARCSEC < mc->rphicuthigh[2])) { */
/* goto bad; */
if ((event->beta*1.0*ARCSEC-1000.0*ARCSEC > mc->rphicutlow[2]) &&
    (event->beta*1.0*ARCSEC-1000.0*ARCSEC < mc->rphicuthigh[2])) {
goto bad;
 }
   }



   }
 }


 if (mc->cuty==1) {
/* PSI CUT */
   if (event->rgs==0) {
/* if ((event->y*5.0*ARCSEC-1000.0*ARCSEC < mc->rpsicutlow[0]) || */
/*     (event->y*5.0*ARCSEC-1000.0*ARCSEC > mc->rpsicuthigh[0])) { */
/* goto bad; */
if ((event->y*1.0*ARCSEC-1000.0*ARCSEC < mc->rpsicutlow[0]) ||
    (event->y*1.0*ARCSEC-1000.0*ARCSEC > mc->rpsicuthigh[0])) {
goto bad;
}
   } else if (event->rgs==1) {
/* if ((event->y*5.0*ARCSEC-1000.0*ARCSEC < mc->rpsicutlow[1]) || */
/*     (event->y*5.0*ARCSEC-1000.0*ARCSEC > mc->rpsicuthigh[1])) { */
/* goto bad; */
if ((event->y*1.0*ARCSEC-1000.0*ARCSEC < mc->rpsicutlow[1]) ||
    (event->y*1.0*ARCSEC-1000.0*ARCSEC > mc->rpsicuthigh[1])) {
goto bad;
 }
   } else {
/* if ((event->y*5.0*ARCSEC-1000.0*ARCSEC < mc->rpsicutlow[2]) || */
/*     (event->y*5.0*ARCSEC-1000.0*ARCSEC > mc->rpsicuthigh[2])) { */
/* goto bad; */
if ((event->y*1.0*ARCSEC-1000.0*ARCSEC < mc->rpsicutlow[2]) ||
    (event->y*1.0*ARCSEC-1000.0*ARCSEC > mc->rpsicuthigh[2])) {
goto bad;
 }
   }

   if (mc->acuty==1) {
   if (event->rgs==0) {
/* if ((event->y*5.0*ARCSEC-1000.0*ARCSEC > mc->rpsicutlow[0]) && */
/*     (event->y*5.0*ARCSEC-1000.0*ARCSEC < mc->rpsicuthigh[0])) { */
/* goto bad; */
if ((event->y*1.0*ARCSEC-1000.0*ARCSEC > mc->rpsicutlow[0]) &&
    (event->y*1.0*ARCSEC-1000.0*ARCSEC < mc->rpsicuthigh[0])) {
goto bad;
}
   } else if (event->rgs==1) {
/* if ((event->y*5.0*ARCSEC-1000.0*ARCSEC > mc->rpsicutlow[1]) && */
/*     (event->y*5.0*ARCSEC-1000.0*ARCSEC < mc->rpsicuthigh[1])) { */
/* goto bad; */
if ((event->y*1.0*ARCSEC-1000.0*ARCSEC > mc->rpsicutlow[1]) &&
    (event->y*1.0*ARCSEC-1000.0*ARCSEC < mc->rpsicuthigh[1])) {
goto bad;
 }
   } else {
/* if ((event->y*5.0*ARCSEC-1000.0*ARCSEC > mc->rpsicutlow[2]) && */
/*     (event->y*5.0*ARCSEC-1000.0*ARCSEC < mc->rpsicuthigh[2])) { */
/* goto bad; */
if ((event->y*1.0*ARCSEC-1000.0*ARCSEC > mc->rpsicutlow[2]) &&
    (event->y*1.0*ARCSEC-1000.0*ARCSEC < mc->rpsicuthigh[2])) {
goto bad;
 }
   }




   }
 }












 good:;

		 return(0);

 bad:;

		 return(1);


     }
