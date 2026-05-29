#include "rgs_mc.h"
#include "../model_fit/xmc_random.h"
#include <limits.h>

int mc_cut_sas(event,mc)
     event_struct *event; mc_struct *mc;
{

int order; float dphv, phv;



skipb:

 if (mc->cutp==1) {
/* PH CUT */

if ((mc->phs[event->ph] < mc->energycutlow) ||
    (mc->phs[event->ph] > mc->energycuthigh)) {
goto bad;
}
 }
 if (mc->cuty==1) {
/* Y CUT */
   if (event->rgs==1) {

if ((mc->ys[event->y] < mc->rpsicutlow[0]) ||
    (mc->ys[event->y] > mc->rpsicuthigh[0])) {
goto bad;
}
   } else {
if ((mc->ys[event->y] < mc->rpsicutlow[1]) ||
    (mc->ys[event->y] > mc->rpsicuthigh[1])) {
goto bad;
}
   }
 }
 if (mc->cutban==1 && mc->bananawidth>0.) {

   phv=HC/mc->phs[event->ph];
   dphv=sqrt((phv+1.0)/2.0)*mc->bananawidth;
   phv=HC/((mc->phs[event->ph]+0.07)/1.043)-1.0/mc->phperev/1000.0*xmc_random();
   /* STANDARD FIRST ORDER BANANA CUT */
   if (mc->firstorder==1) {
   if (event->rgs==1) {
if (
((-D_SPACING)/(1.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->phicutlow)) < HC/(phv+dphv)) ||
((-D_SPACING)/(1.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->phicuthigh)) > HC/(phv-dphv)))
  goto bad1;
   } else {
if (
((-D_SPACING)/(1.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->phicutlow)) < HC/(phv+dphv)) ||
((-D_SPACING)/(1.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->phicuthigh)) > HC/(phv-dphv))) 
  goto bad1;
   }   
   
/* BETA CUT FIRST ORDER */
 if (mc->cutb==1) {

order=1;
 if (mc->firstorder==1) {
   if (event->rgs==1) {

if (
((-D_SPACING)/((float)order)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->rphicutlow[0])) > MAX(mc->wavecutlow,mc->energycutlow)) &&
((-D_SPACING)/((float)order)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->rphicuthigh[0])) < MIN(mc->wavecuthigh,mc->energycuthigh))) 
  goto good;
   } else {
if (
((-D_SPACING)/((float)order)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->rphicutlow[1])) > MAX(mc->wavecutlow,mc->energycutlow) &&
((-D_SPACING)/((float)order)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->rphicuthigh[1])) < MIN(mc->wavecuthigh,mc->energycuthigh)))) 
  goto good;
   }			
 }
 goto bad;
 }
 goto good;
   }

  

 bad1:
 if (mc->secondorder==1) {
   if (event->rgs==1) {
if (
((-D_SPACING)/(2.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->phicutlow)) < HC/(phv+dphv)) ||
((-D_SPACING)/(2.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->phicuthigh)) > HC/(phv-dphv)))
  goto bad;
   } else {
if (
((-D_SPACING)/(2.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->phicutlow)) < HC/(phv+dphv)) ||
((-D_SPACING)/(2.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->phicuthigh)) > HC/(phv-dphv))) 
  goto bad;
   }		

 if (mc->cutb==1) {

order=2;
   if (event->rgs==1) {

if (
((-D_SPACING)/((float)order)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->rphicutlow[0])) > MAX(mc->wavecutlow,mc->energycutlow)) &&
((-D_SPACING)/((float)order)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->rphicuthigh[0])) < MIN(mc->wavecuthigh,mc->energycuthigh))) 
  goto good;
   } else {
if (
((-D_SPACING)/((float)order)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->rphicutlow[1])) > MAX(mc->wavecutlow,mc->energycutlow) &&
((-D_SPACING)/((float)order)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->rphicuthigh[1])) < MIN(mc->wavecuthigh,mc->energycuthigh)))) 
  goto good;
   }		
   goto bad;
 }
 goto good;

 } else {
   goto bad;
 }

 }

 /* ANTI BANANA CUT */
 if (mc->cutban==1 && mc->bananawidth<0.) {

   phv=HC/mc->phs[event->ph];
   dphv=sqrt(phv)*fabs(mc->bananawidth);
   phv=HC/((mc->phs[event->ph]+0.07)/1.043);
   /* STANDARD FIRST ORDER BANANA CUT */
   if (mc->firstorder==1) {
   if (event->rgs==1) {
if (
((-D_SPACING)/(1.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->phicutlow)) < HC/(phv+dphv)) ||
((-D_SPACING)/(1.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->phicuthigh)) > HC/(phv-dphv)))
  goto good1;
   } else {
if (
((-D_SPACING)/(1.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->phicutlow)) < HC/(phv+dphv)) ||
((-D_SPACING)/(1.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->phicuthigh)) > HC/(phv-dphv))) 
  goto good1;
   }
   goto bad;
   }

 good1:
 if (mc->secondorder==1) {
   if (event->rgs==1) {
if (
((-D_SPACING)/(2.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->phicutlow)) < HC/(phv+dphv)) ||
((-D_SPACING)/(2.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS1+7495.0/6700.0*mc->phicuthigh)) > HC/(phv-dphv)))
  goto good;
   } else {
if (
((-D_SPACING)/(2.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->phicutlow)) < HC/(phv+dphv)) ||
((-D_SPACING)/(2.0)*(cos(mc->betas[event->beta])-cos(ALPHA_RGS2+7495.0/6700.0*mc->phicuthigh)) > HC/(phv-dphv))) 
  goto good;
   }		
   goto bad;
 }
 goto good;
		
 } else {
   goto good;
 }

 goto bad;






 good:;

		 return(0);

 bad:;

		 return(1);


     }
