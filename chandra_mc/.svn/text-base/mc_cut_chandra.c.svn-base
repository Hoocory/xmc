#include "../rgs_mc/rgs_mc.h"
#include "chandra.h"
#include "../model_fit/xmc_random.h"
#include <limits.h>

/* CHANDRA MULTI-D CUTS (one of the most confusing codes ever written) */
int mc_cut_chandra(event,mc)
     event_struct *event; mc_struct *mc;
{
  float yprime,xprime,yhprime,ymprime,xmprime,xhprime,angleheg,anglemeg,phv,dphv;
  float lowhphicut, lowmphicut, highhphicut, highmphicut,phi0,psi0;


  if (event->beta*mc->betarebin > 6239 ||
      event->beta*mc->betarebin < 0) goto bad;
  if (event->y*mc->yrebin > 1023 ||
      event->y*mc->yrebin < 0)  goto bad;
  if (event->ph*mc->phrebin > 8191 ||
      event->ph*mc->phrebin < 0) goto bad;
  /* temporarily avoid all problems with CCD gaps by removing them */
  if (event->beta*mc->betarebin <= 2) goto bad;
  if (event->beta*mc->betarebin >= 1024 &&
      event->beta*mc->betarebin <= 1042) goto bad;
  if (event->beta*mc->betarebin >= 2066 &&
      event->beta*mc->betarebin <= 2082) goto bad;
  if (event->beta*mc->betarebin >= 3106 &&
      event->beta*mc->betarebin <= 3126) goto bad;
  if (event->beta*mc->betarebin >= 4148 &&
      event->beta*mc->betarebin <= 4164) goto bad;
  if (event->beta*mc->betarebin >= 5188 &&
      event->beta*mc->betarebin <= 5206) goto bad;
  if (event->beta*mc->betarebin >= 6228) goto bad;



  xprime=(((event->beta*mc->betarebin)+750)-4096.5)*0.495*ARCSEC;
  yprime=(-1.0)*((((event->y*mc->yrebin+3604-(mc->DetOffset_Z)/(0.024)))-4096.5))*0.495*ARCSEC;

  angleheg=-5.0*M_PI/180.;
  anglemeg=5.0*M_PI/180.;
  phi0=(mc->phicutlow+mc->phicuthigh)/2.0;
  psi0=(mc->psicutlow+mc->psicuthigh)/2.0;

  yhprime=(yprime-psi0)*cos(angleheg)-
    (xprime-phi0)*sin(angleheg);
  ymprime=(yprime-psi0)*cos(anglemeg)-
    (xprime-phi0)*sin(anglemeg);
  xhprime=(yprime-psi0)*sin(angleheg)+
    (xprime-phi0)*cos(angleheg);
  xmprime=(yprime-psi0)*sin(anglemeg)+
    (xprime-phi0)*cos(anglemeg);

  lowhphicut= (mc->phicutlow-phi0)*cos(angleheg);
  highhphicut= (mc->phicuthigh-phi0)*cos(angleheg);
  lowmphicut= (mc->phicutlow-phi0)*cos(anglemeg);
  highmphicut= (mc->phicuthigh-phi0)*cos(anglemeg);


skipb:

 if (mc->cutp==1) {
/* PH CUT */

if ((HC/(event->ph*mc->phrebin/1000.) < mc->energycutlow) ||
    (HC/(event->ph*mc->phrebin/1000.) > mc->energycuthigh)) {
goto bad;
}
 }


 if (mc->cuty==1) {
/* Y CUT */

if (((yhprime < mc->psicutlow-psi0) ||
    (yhprime > mc->psicuthigh-psi0))  &&
    ((ymprime < mc->psicutlow-psi0) ||
    (ymprime > mc->psicuthigh-psi0)))
 {
goto bad;
}


/* if (((yprime < mc->psicutlow) || */
/*     (yprime > mc->psicuthigh))) { */
/* goto bad; */
/* } */

 }


 /* BETA CUTS AND BANANA CUTS */


 if (mc->cutban==1 && mc->bananawidth>0.) {
 
   phv=event->ph/1000.*mc->phrebin-mc->phrebin*xmc_random();
   dphv=sqrt((phv+1.0)/2.0)*mc->bananawidth;


   /* STANDARD ZERO ORDER BANANA CUT */
   if (mc->zeroorder==1) {

     if (xhprime>mc->phicuthigh-phi0 ||
	 xhprime<mc->phicutlow-phi0) {
       goto bad0h;
     }
     goto passbanana;
   bad0h:;
       if (xmprime>mc->phicuthigh-phi0 ||
      	 xmprime<mc->phicutlow-phi0) {
       goto bad0m;
     }
       goto passbanana;
   bad0m:;

/*      if (xprime>mc->phicuthigh || */
/*  	 xprime<mc->phicutlow) {  */
/*         goto bad0; */
/*      } */
/*    goto passbanana; */

/*  bad0:; */
 
  } 

   /* STANDARD FIRST ORDER BANANA CUT */
   if (mc->firstorder==1) {
     /*HEG +1*/
     if (xhprime>0) {
     if (((D_HEG/1.0*(sin(xhprime*10061.62/8632.48)-sin((lowhphicut))) <
	 MAX(HC/(phv+dphv),MAX(mc->energycutlow,mc->wavecutlow))) || 
      (D_HEG/1.0*(sin(xhprime*10061.62/8632.48)-sin((highhphicut))) >
       MIN(HC/(phv-dphv),MIN(mc->energycuthigh,mc->wavecuthigh)))) ||
	 yhprime < mc->psicutlow-psi0 ||
	 (yhprime > mc->psicuthigh-psi0))
     {
       goto bad1h;
     }
     } else {
	 /*HEG -1*/
     if (((-D_HEG/1.0*(sin(xhprime*10061.62/8632.48)-sin((highhphicut))) <
	  MAX(HC/(phv+dphv),MAX(mc->energycutlow,mc->wavecutlow))) || 
      (-D_HEG/1.0*(sin(xhprime*10061.62/8632.48)-sin((lowhphicut))) >
       MIN(HC/(phv-dphv),MIN(mc->energycuthigh,mc->wavecuthigh)))) ||
		 yhprime < mc->psicutlow-psi0 ||
	 (yhprime > mc->psicuthigh-psi0))
     {
       goto bad1h;
     }
     }
     goto passbanana;
   bad1h:;
     /* MEG +1*/
     if (xmprime>0) {
     if (((D_MEG/1.0*(sin(xmprime*10061.62/8632.48)-sin((lowmphicut))) <
	 MAX(HC/(phv+dphv),MAX(mc->energycutlow,mc->wavecutlow))) || 
      (D_MEG/1.0*(sin(xmprime*10061.62/8632.48)-sin((highmphicut))) >
       MIN(HC/(phv-dphv),MIN(mc->energycuthigh,mc->wavecuthigh)))) ||
 		 ymprime < mc->psicutlow-psi0 ||
	 (ymprime > mc->psicuthigh-psi0))
     {
       goto bad1m;
     }
     } else {
	 /*MEG -1*/
     if (((-D_MEG/1.0*(sin(xmprime*10061.62/8632.48)-sin((highmphicut))) <
	 MAX(HC/(phv+dphv),MAX(mc->energycutlow,mc->wavecutlow))) || 
       (-D_MEG/1.0*(sin(xmprime*10061.62/8632.48)-sin((lowmphicut))) >
	 MIN(HC/(phv-dphv),MIN(mc->energycuthigh,mc->wavecuthigh)))) ||
  		 ymprime < mc->psicutlow-psi0 ||
	 (ymprime > mc->psicuthigh-psi0))
    {
       goto bad1m;
     }
     }
     goto passbanana;
   bad1m:;
   }

   /* STANDARD THIRD ORDER (EVEN THOUGH WE CALL IT SECOND) BANANA CUT */
   if (mc->secondorder==1) {
     /*HEG +3*/
     if (xhprime>0) {
     if (((D_HEG/3.0*(sin(xhprime*10061.62/8632.48)-sin((lowhphicut))) <
	  MAX(HC/(phv+dphv),MAX(mc->energycutlow,mc->wavecutlow))) || 
      (D_HEG/3.0*(sin(xhprime*10061.62/8632.48)-sin((highhphicut))) >
       MIN(HC/(phv-dphv),MIN(mc->energycuthigh,mc->wavecuthigh)))) ||
	 yhprime < mc->psicutlow-psi0 ||
	 (yhprime > mc->psicuthigh-psi0))

     {
       goto bad2h;
     }
     } else {
	 /*HEG -3*/
     if (((-D_HEG/3.0*(sin(xhprime*10061.62/8632.48)-sin((highhphicut))) <
	  MAX(HC/(phv+dphv),MAX(mc->energycutlow,mc->wavecutlow))) || 
      (-D_HEG/3.0*(sin(xhprime*10061.62/8632.48)-sin((lowhphicut))) >
       MIN(HC/(phv-dphv),MIN(mc->energycuthigh,mc->wavecuthigh)))) ||
 	 yhprime < mc->psicutlow-psi0 ||
	 (yhprime > mc->psicuthigh-psi0))
    {
       goto bad2h;
     }
     }
     goto passbanana;
   bad2h:;
     /* MEG +3*/
     if (xmprime>0) {
     if (((D_MEG/3.0*(sin(xmprime*10061.62/8632.48)-sin((lowmphicut))) <
	  MAX(HC/(phv+dphv),MAX(mc->energycutlow,mc->wavecutlow))) || 
      (D_MEG/3.0*(sin(xmprime*10061.62/8632.48)-sin((highmphicut))) >
	 MIN(HC/(phv-dphv),MIN(mc->energycuthigh,mc->wavecuthigh)))) ||
		 ymprime < mc->psicutlow-psi0 ||
	 (ymprime > mc->psicuthigh-psi0))
     {
       goto bad2m;
     }
     } else {
	 /*MEG -3*/
     if (((-D_MEG/3.0*(sin(xmprime*10061.62/8632.48)-sin((highmphicut))) <
	  MAX(HC/(phv+dphv),MAX(mc->energycutlow,mc->wavecutlow))) || 
      (-D_MEG/3.0*(sin(xmprime*10061.62/8632.48)-sin((lowmphicut))) >
	 MIN(HC/(phv-dphv),MIN(mc->energycuthigh,mc->wavecuthigh)))) ||
	    ymprime < mc->psicutlow-psi0 ||
	 (ymprime > mc->psicuthigh-psi0)) 
     {
       goto bad2m;
     }
     }
     goto passbanana;
   bad2m:;
   }

   goto bad;

 passbanana:;
   goto good;
 }



 good:;

		 return(0);

 bad:;

		 return(1);


     }
