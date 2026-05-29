#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include "model_fit.h"

int make_model(float params[],int nparams, float stepp[], model_struct *mo, mode_struct *mode,photon_struct *data,photon_struct *back,mc_struct *mc) {
  int itemp;
  int i,j,k,ne,np,nbm; float total;
  float photoarr[NMODELENERGIES];
  float tphotoarr[NMODELENERGIES];
  float t2photoarr[NMODELENERGIES];
  float iaphotoarr[NMODELENERGIES];
  float tparams[PARAMSPERMODEL];
  float iaparams[PARAMSPERMODEL];
  float ttparams[PARAMSPERMODEL];
  unsigned long jj; 
  int kk; float temp;  
  float tempf,totala,totalb,totalc;
  int tempd;
  float flux,norm,temperature,dtemperature,temp1;
  int temp2,temp3;
  float tempf2,tempf1,tempf3;
  int d,h,ooo;
  unsigned long ppp;
  int good;
  char tempstring[4096];

  mo->usmc=0; 
  tempd=0;
  //mode->backgroundcomp=-1;
  ne=NMODELENERGIES;
  itemp=0;

  /* fix ratios of first two norms */
  if (mo->fixratiofrom!=-1) {
    
   /* first find all the norms */
    total=0;
    for (i=2;i<mo->ncomponents;i++) {

	  d=0; h=0;
	  while (1) {
	    if (d==mo->normpos[i]) break;
	    if (mo->tied[d]==0) h++;
	    d++;
	  }

	  total+=params[h];
    }

  /* then change the second norm */
	  d=0; h=0;
	  while (1) {
	    if (d==mo->normpos[1]) break;
	    if (mo->tied[d]==0) h++;
	    d++;
	  }
	  

	  params[h]=(1-total)*(mo->fixratiovalue)/(1.0+mo->fixratiovalue);
  }

  np=0; nbm=0;
  for (i=0;i<mo->nparams;i++) {
    if (mo->tied[i]==0) {mo->params[i]=params[np]; 
    mo->stepp[i]=stepp[np]; np++;}
  }
  for (i=0;i<mo->nparams;i++) {
    if (mo->tied[i]>0) {mo->params[i]=mo->params[mo->tied[i]]; 
    mo->stepp[i]=mo->stepp[mo->tied[i]];}
  }
  for (i=0;i<mo->nparams;i++) {
    if (mo->params[i]<mo->paraml[i] ||
	mo->params[i]>mo->paramu[i]) {
        //printf("LIMIT: %d %f %f %f %f\n",i,mo->params[i],mo->paraml[i],mo->paramu[i],mo->stepp[i]);
	goto badparam; 
    }
  }

  /* SET SOLAR ABUNDANCES */
/*     cpsolr_("angr",&itemp); */
   itemp=0;
/*     sprintf(tempstring,"angr"); */
/*     printf("|%s|\n",tempstring); */
/*     charptr=tempstring; */
/*      stabnd_("angr ",&itemp); */
/*     fpsolr_("angr",&itemp); */
   np=0;
   for (i=0;i<mo->ncomponents;i++) {
    for (j=0;j<NMODELENERGIES;j++) { *(mo->modellambdagrid[i]+j)=1.;}

     /*RGS BACKGROUND MODEL */

    if (mo->comp[i].aspec==-mo->rgsback) {

      mo->rgsb[nbm].theta=mo->params[np]; np++;
      mo->rgsb[nbm].sigmagrat=mo->params[np];np++;
      mo->rgsb[nbm].sigmamirr=mo->params[np];np++;
      mo->rgsb[nbm].xdspc=mo->params[np]/mc->yrebin;np++;
      mo->rgsb[nbm].llow=mo->params[np];np++;
      mo->rgsb[nbm].lhigh=mo->params[np];np++;
      mo->rgsb[nbm].sigmab=mo->params[np]/mc->betarebin;np++;
      mo->rgsb[nbm].sigmax=mo->params[np]/mc->yrebin;np++;
      mo->rgsb[nbm].particlenorm=mo->params[np];np++;
      mo->rgsb[nbm].noisecalib=mo->params[np];np++;
      mo->rgsb[nbm].norm[0]=mo->params[np];np++;
      mo->rgsb[nbm].norm[1]=mo->params[np];np++;
      mo->rgsb[nbm].norm[2]=mo->params[np];np++;
      mo->rgsb[nbm].norm[3]=mo->params[np];np++;
      mo->rgsb[nbm].norm[4]=mo->params[np];np++;
      mo->rgsb[nbm].norm[5]=mo->params[np];np++;
      mo->rgsb[nbm].norm[6]=mo->params[np];np++;
      if (mo->rgsb[nbm].norm[0]+mo->rgsb[nbm].norm[1]+mo->rgsb[nbm].norm[2]+
          mo->rgsb[nbm].norm[3]+mo->rgsb[nbm].norm[4]+mo->rgsb[nbm].norm[5]+
          mo->rgsb[nbm].norm[6]>1.0) goto badparam;
      mo->rgsb[nbm].noisetheta=mo->params[np]/mc->phrebin; np++;
      mo->rgsb[nbm].scatterfrac=mo->params[np]; np++;
      
      
      if (mode->backgroundset==nbm) {
      /* Cross Dispersion Particle Distribution */
      for (j=0;j<mc->nxdsp;j++) {
        *(mo->rgsb[nbm].xdsparray+j)=exp(-(*(mc->ys+j)-0.0)*(*(mc->ys+j)-0.0)/2/mo->rgsb[nbm].sigmagrat/mo->rgsb[nbm].sigmagrat)/mo->rgsb[nbm].sigmagrat*mo->rgsb[nbm].scatterfrac+
         		exp(-(*(mc->ys+j)-0.0)*(*(mc->ys+j)-0.0)/2/mo->rgsb[nbm].sigmamirr/mo->rgsb[nbm].sigmamirr)/mo->rgsb[nbm].sigmamirr;
      }
      
      total=0;
      for (j=0;j<mc->nxdsp;j++) total+=*(mo->rgsb[nbm].xdsparray+j);
      for (j=0;j<mc->nxdsp;j++) *(mo->rgsb[nbm].xdsparray+j)/=total;
      for (j=1;j<mc->nxdsp;j++) *(mo->rgsb[nbm].xdsparray+j)=*(mo->rgsb[nbm].xdsparray+j-1)+
         		      *(mo->rgsb[nbm].xdsparray+j);
      
      
      /* Beta particle distribution */
      for (j=0;j<mc->nbeta;j++) *(mo->rgsb[nbm].betaarray+j)=exp(-(*(mc->betas+j)-0.027)*(*(mc->betas+j)-0.027)/2/mo->rgsb[nbm].sigmagrat/mo->rgsb[nbm].sigmagrat)/mo->rgsb[nbm].sigmagrat*mo->rgsb[nbm].scatterfrac+
         		exp(-(*(mc->betas+j)-0.0)*(*(mc->betas+j)-0.0)/2/mo->rgsb[nbm].sigmamirr/mo->rgsb[nbm].sigmamirr)/mo->rgsb[nbm].sigmamirr;
      
      total=0;
      for (j=0;j<mc->nbeta;j++) total+=*(mo->rgsb[nbm].betaarray+j);
      for (j=0;j<mc->nbeta;j++) *(mo->rgsb[nbm].betaarray+j)/=total;
      for (j=1;j<mc->nbeta;j++) *(mo->rgsb[nbm].betaarray+j)=*(mo->rgsb[nbm].betaarray+j-1)+
			      *(mo->rgsb[nbm].betaarray+j);

      for (j=0;j<NCALIB;j++) {*(mo->rgsb[nbm].calibarray+j)=exp(-((j)*(j))/2/mo->rgsb[nbm].sigmab/mo->rgsb[nbm].sigmab);
      }
      total=0;
      for (j=0;j<NCALIB;j++) total+=*(mo->rgsb[nbm].calibarray+j);
      for (j=0;j<NCALIB;j++) *(mo->rgsb[nbm].calibarray+j)/=total;
      for (j=1;j<NCALIB;j++) *(mo->rgsb[nbm].calibarray+j)=*(mo->rgsb[nbm].calibarray+j-1)+
        		      *(mo->rgsb[nbm].calibarray+j);
      for (j=0;j<NCALIB;j++) {*(mo->rgsb[nbm].calibarrayx+j)=exp(-((j)*(j))/2/mo->rgsb[nbm].sigmax/mo->rgsb[nbm].sigmax);
      }
      total=0;
      for (j=0;j<NCALIB;j++) total+=*(mo->rgsb[nbm].calibarrayx+j);
      for (j=0;j<NCALIB;j++) *(mo->rgsb[nbm].calibarrayx+j)/=total;
      for (j=1;j<NCALIB;j++) *(mo->rgsb[nbm].calibarrayx+j)=*(mo->rgsb[nbm].calibarrayx+j-1)+
         		      *(mo->rgsb[nbm].calibarrayx+j);
      
      *(mo->rgsb[nbm].pharray+0)=0.;
      for (j=1;j<mc->nph;j++) {*(mo->rgsb[nbm].pharray+j)=pow(j*mc->phrebin,mo->rgsb[nbm].theta);}
     
      total=0;
      for (j=0;j<mc->nph;j++) total+=*(mo->rgsb[nbm].pharray+j);
      for (j=0;j<mc->nph;j++) *(mo->rgsb[nbm].pharray+j)/=total;
      for (j=1;j<mc->nph;j++) *(mo->rgsb[nbm].pharray+j)+=*(mo->rgsb[nbm].pharray+j-1);
      
      *(mo->rgsb[nbm].noisearray+0)=0.;
      for (j=1;j<mc->nph;j++) {*(mo->rgsb[nbm].noisearray+j)=exp(-j/mo->rgsb[nbm].noisetheta);}
     
      total=0;
      for (j=0;j<mc->nph;j++) total+=*(mo->rgsb[nbm].noisearray+j);
      for (j=0;j<mc->nph;j++) *(mo->rgsb[nbm].noisearray+j)/=total;
      for (j=1;j<mc->nph;j++) *(mo->rgsb[nbm].noisearray+j)+=*(mo->rgsb[nbm].noisearray+j-1);
      }
      nbm++;


    } else if (mo->comp[i].aspec==-mo->epicback) {

      mo->epicb[nbm].particleslope=mo->params[np]; np++;
      mo->epicb[nbm].particlenorm[0]=mo->params[np]; np++;
      mo->epicb[nbm].particlenorm[1]=mo->params[np]; np++;
      mo->epicb[nbm].particlefrac=mo->params[np]; np++;
      mo->epicb[nbm].noiseexp=mo->params[np]; np++;
      mo->epicb[nbm].noisenorm[0]=mo->params[np]; np++;
      mo->epicb[nbm].noisenorm[1]=mo->params[np]; np++;
      mo->epicb[nbm].noisefrac=mo->params[np]; np++;
      mo->epicb[nbm].cukcircle=mo->params[np]; np++;
      mo->epicb[nbm].cukwidth=mo->params[np]; np++;
      mo->epicb[nbm].cukcenter[0]=mo->params[np]; np++;
      mo->epicb[nbm].cukcenter[1]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[0]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[1]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[2]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[3]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[4]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[5]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[6]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[7]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[8]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[9]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[10]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[11]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[12]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[13]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[14]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[15]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[16]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[17]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[18]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[19]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[20]=mo->params[np]; np++;
      mo->epicb[nbm].linenorm[21]=mo->params[np]; np++;
      
      
      if (mo->epicb[nbm].linenorm[0]+mo->epicb[nbm].linenorm[3]+mo->epicb[nbm].linenorm[5]+mo->epicb[nbm].linenorm[7]+mo->epicb[nbm].linenorm[10]+mo->epicb[nbm].linenorm[12]+mo->epicb[nbm].linenorm[15]+mo->epicb[nbm].linenorm[16]+mo->epicb[nbm].linenorm[17]+mo->epicb[nbm].linenorm[18]+mo->epicb[nbm].linenorm[19]>1.0) goto badparam;
      
      if (mode->backgroundset==nbm) {
        *(mo->epicb[nbm].noisearray+0)=0.;
        for (j=1;j<mc->nph;j++) {*(mo->epicb[nbm].noisearray+j)=exp(-j/(mo->epicb[nbm].noiseexp/1000.0*mc->phperev));}
       
        total=0;
        for (j=0;j<mc->nph;j++) total+=*(mo->epicb[nbm].noisearray+j);
        for (j=0;j<mc->nph;j++) *(mo->epicb[nbm].noisearray+j)/=total;
        for (j=1;j<mc->nph;j++) *(mo->epicb[nbm].noisearray+j)+=*(mo->epicb[nbm].noisearray+j-1);
       
        *(mo->epicb[nbm].particlearray+0)=0.;
        for (j=1;j<mc->nph;j++) {*(mo->epicb[nbm].particlearray+j)=pow(j*mc->phrebin,mo->epicb[nbm].particleslope);}
       
        total=0;
        for (j=0;j<mc->nph;j++) total+=*(mo->epicb[nbm].particlearray+j);
        for (j=0;j<mc->nph;j++) *(mo->epicb[nbm].particlearray+j)/=total;
        for (j=1;j<mc->nph;j++) *(mo->epicb[nbm].particlearray+j)+=*(mo->epicb[nbm].particlearray+j-1);
      }
      nbm++;

    } else if (mo->comp[i].aspec==-mo->acisback) {

      /*chandra background model */
      /*
       mo->rgsb.norm[0]=mo->params[np];np++;
       mo->rgsb.norm[1]=mo->params[np];np++;
       mo->rgsb.norm[2]=mo->params[np];np++;
       mo->rgsb.norm[3]=mo->params[np];np++;
       mo->rgsb.norm[4]=mo->params[np];np++;
       if (mo->rgsb.norm[0]+mo->rgsb.norm[1]+mo->rgsb.norm[2]+mo->rgsb.norm[3]+
           mo->rgsb.norm[4]>1.0) goto badparam;
       */

      //enhsin 
      mo->epicb[nbm].particleslope=mo->params[np]; np++;
      mo->epicb[nbm].particlefrac=mo->params[np]; np++;
      mo->epicb[nbm].particleslope2=mo->params[np]; np++;
      mo->epicb[nbm].particlefrac2=mo->params[np]; np++;
      mo->epicb[nbm].noiseexp=mo->params[np]; np++;
      mo->epicb[nbm].noisefrac=mo->params[np]; np++;
      for (j=0;j<ACISNLINE-1;j++) {
        mo->epicb[nbm].linenorm[j]=mo->params[np]; np++;
      }
      if (mode->backgroundset==nbm) {
        mo->epicb[nbm].cfrac[0]=0.0;
        mo->epicb[nbm].cfrac[1]=mo->epicb[nbm].cfrac[0]+mo->epicb[nbm].particlefrac; 
        mo->epicb[nbm].cfrac[2]=mo->epicb[nbm].cfrac[1]+mo->epicb[nbm].particlefrac2; 
        mo->epicb[nbm].cfrac[3]=mo->epicb[nbm].cfrac[2]+mo->epicb[nbm].noisefrac; 
        if (mo->epicb[nbm].cfrac[3]>1.0) goto badparam;
        
        mo->epicb[nbm].clinenorm[0]=0.0;
        for (j=0;j<mode->acisnline-1;j++) {
          mo->epicb[nbm].clinenorm[j+1]=mo->epicb[nbm].clinenorm[j]+mo->epicb[nbm].linenorm[j];
        }
        if (mo->epicb[nbm].clinenorm[mode->acisnline-1]>1.0) goto badparam;
        for (j=mode->acisnline-1;j<ACISNLINE-1;j++) {
          mo->epicb[nbm].clinenorm[j+1]=1.0; 
        }

        *(mo->epicb[nbm].noisearray+0)=0.;
        for (j=1;j<mc->nph;j++) {*(mo->epicb[nbm].noisearray+j)=exp(-(j/mc->phperev+mc->lambdaphref)*mc->phrebin/(mo->epicb[nbm].noiseexp/1000.0));}
      
        total=0.;
        for (j=0;j<mc->nph;j++) total+=*(mo->epicb[nbm].noisearray+j);
        for (j=0;j<mc->nph;j++) *(mo->epicb[nbm].noisearray+j)/=total;
        for (j=1;j<mc->nph;j++) *(mo->epicb[nbm].noisearray+j)+=*(mo->epicb[nbm].noisearray+j-1);
      
        *(mo->epicb[nbm].particlearray+0)=0.;
        for (j=1;j<mc->nph;j++) {*(mo->epicb[nbm].particlearray+j)=pow((j/mc->phperev+mc->lambdaphref)*mc->phrebin,mo->epicb[nbm].particleslope);}
       
        total=0.;
        for (j=0;j<mc->nph;j++) total+=*(mo->epicb[nbm].particlearray+j);
        for (j=0;j<mc->nph;j++) *(mo->epicb[nbm].particlearray+j)/=total;
        for (j=1;j<mc->nph;j++) *(mo->epicb[nbm].particlearray+j)+=*(mo->epicb[nbm].particlearray+j-1);

        *(mo->epicb[nbm].particlearray2+0)=0.;
        for (j=1;j<mc->nph;j++) {*(mo->epicb[nbm].particlearray2+j)=pow((j/mc->phperev+mc->lambdaphref)*mc->phrebin,mo->epicb[nbm].particleslope2);}

        total=0.;
        for (j=0;j<mc->nph;j++) total+=*(mo->epicb[nbm].particlearray2+j);
        for (j=0;j<mc->nph;j++) *(mo->epicb[nbm].particlearray2+j)/=total;
        for (j=1;j<mc->nph;j++) *(mo->epicb[nbm].particlearray2+j)+=*(mo->epicb[nbm].particlearray2+j-1);
      }

      nbm++;

    } else if (mo->comp[i].aspec==-mo->photon) {
   
    /* PHOTON MODEL */
      mo->ptu[i]=9;
      mo->ptv[i]=mo->params[np]; np++;
      mo->pta[i]=mo->params[np]; np++;
      mo->ptb[i]=mo->params[np]; np++;
      mo->ptr[i]=mo->params[np]; np++;

    } else if (mo->comp[i].aspec==-mo->trbetars) {

    /* T vs. Radius n=beta model resonant scattering */

      float ttparams[100];
      float tttparams[100];

      mo->res.tcool=mo->params[np]; np++;
      mo->res.thot=mo->params[np]; np++;
      mo->res.tvrexp=mo->params[np]; np++;
      mo->res.tvralpha=mo->params[np]; np++;
      mo->res.elementalabundance[2]=mo->params[np];
      ttparams[1]=mo->params[np]; np++;
      mo->res.elementalabundance[6]=mo->params[np];
      ttparams[2]=mo->params[np]; np++;
      mo->res.elementalabundance[7]=mo->params[np];
      ttparams[3]=mo->params[np]; np++;
      mo->res.elementalabundance[8]=mo->params[np];
      ttparams[4]=mo->params[np]; np++;
      mo->res.elementalabundance[10]=mo->params[np];
      ttparams[5]=mo->params[np]; np++;
      mo->res.elementalabundance[11]=mo->params[np];
      ttparams[6]=mo->params[np]; np++;
      mo->res.elementalabundance[12]=mo->params[np];
      ttparams[7]=mo->params[np]; np++;
      mo->res.elementalabundance[14]=mo->params[np];
      ttparams[8]=mo->params[np]; np++;
      mo->res.elementalabundance[16]=mo->params[np];
      ttparams[9]=mo->params[np]; np++;
      mo->res.elementalabundance[18]=mo->params[np];
      ttparams[10]=mo->params[np]; np++;
      mo->res.elementalabundance[20]=mo->params[np];
      ttparams[11]=mo->params[np]; np++;
      mo->res.elementalabundance[26]=mo->params[np];
      ttparams[12]=mo->params[np]; np++;
      mo->res.elementalabundance[28]=mo->params[np];
      ttparams[13]=mo->params[np]; np++;
      mo->res.redshift=mo->params[np];
      ttparams[14]=mo->params[np]; np++;

      mo->res.rcool=0.;
      mo->res.beta=mo->params[np]; np++;
      mo->res.rc=mo->params[np]*ARCSEC; np++;
      mo->pta[i]=mo->params[np]; np++;
      mo->ptb[i]=mo->params[np]; np++;
      mo->res.maxr=mo->params[np]; np++;
      if (mo->res.maxr > MAXR) mo->res.maxr=MAXR;
      mo->res.n0=mo->params[np]; np++;
      mo->res.rcsize=mo->params[np]*PARSEC*1000.; np++;
      mo->res.rsswitch=mo->params[np]; np++;
      mo->res.nh=mo->params[np]; np++;
      mo->res.machnumber=mo->params[np]; np++;
      if (mo->res.rsswitch==1) {
        xmc_output_path(tempstring,"rs.txt");
        mo->res.fileptr=fopen(tempstring,"w");
      }
      mo->res.atomicfix=mo->params[np]; np++;
      mo->res.D=mo->res.rcsize/mo->res.rc;

      mo->ptu[i]=10;


      for (j=0;j<NMODELENERGIES;j++) {*(mo->modellambdagrid[i]+j)=0;}
      
      tempf3=0;
      tempf1=0;
      for (k=0;k<MAXR;k++) {
        tempf1+=pow((1+((float)k)/(mo->res.rc/ARCSEC)*((float)k)/(mo->res.rc/ARCSEC)),-3.0*mo->res.beta)*((float)k)*((float)k)/(mo->res.rc/ARCSEC)/(mo->res.rc/ARCSEC);
      }


      for (kk=0;kk<((int)mo->res.tvrexp)+1;kk++) {
	
	if (kk<((int)mo->res.tvrexp)) {
	    ooo=kk;
	    ppp=kk+1;
	    temp=mo->res.tcool+(mo->res.thot-
				mo->res.tcool)*pow(((float)kk)/mo->res.tvrexp,
						mo->res.tvralpha);
	} else {
	    ooo=(int)mo->res.tvrexp;
	    ppp=MAXR;
	    temp=mo->res.thot;
	}


        tttparams[0]=mo->res.nh;
        callmodel("wabs",mo->energygrid,&ne,tttparams,tphotoarr,mo);
        ttparams[0]=temp;
        callmodel("vapec",mo->energygrid,&ne,ttparams,photoarr,mo);

    /*fix bad lines */
    if (mo->res.atomicfix==1) {
      /* fix number 1 */
/*      *(photoarr+3317)=*(photoarr+3317)*3.80; */
/*      *(photoarr+3623)=*(photoarr+3623)*1.91; */
      /* fix number 2 */

      /* zero redshift fix */
/*        *(photoarr+2814)=*(photoarr+2814)*0.0; */
/*        *(photoarr+3317)=*(photoarr+3317)*1.88; */
/*        *(photoarr+3039)=*(photoarr+3039)*0.68; */
/*        *(photoarr+3611)=*(photoarr+3611)*1.1; */
/*        *(photoarr+3623)=*(photoarr+3623)*1.1; */

      /* new fix */
      {float aa,bb,cc;
      float restwave;  int redshiftfactor;
	int restbin; float factor;
      
      restbin=2814; restwave=14.210; factor=0.0;

      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
 
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;

       restbin=3317; restwave=16.000; factor=1.88;

      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;

       restbin=3039; restwave=15.015; factor=0.68;
      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;

       restbin=3611; restwave=17.050; factor=1.1;

      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;

       restbin=3623; restwave=17.090; factor=1.1;

      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;



      }
    }
    /* temporary:  find bad apec lines */
/*      if (kk==0) { */
/*      { */
/*        FILE *fileptr; */
/*        int qq; */
/*      fileptr=fopen("vapec.txt","w"); */
/*      for (qq=0;qq<ne;qq++) { */
/*        fprintf(fileptr,"%d %f %f\n",qq,*(mo->energygrid+qq),*(photoarr+qq)); */
/*      } */
/*      fclose(fileptr); */
/*      }} */



    for (jj=ooo;jj<ppp;jj++) {

      k=jj;
    /* have to put array into both the total and individual arrays*/
    for (j=0;j<NMODELENERGIES;j++)
      mo->res.tempwave[k][j]=photoarr[j]*MAX(tphotoarr[j],0);

    total=0;
    for (j=0;j<NMODELENERGIES;j++) total+=photoarr[j]*MAX(tphotoarr[j],0);
    for (j=0;j<NMODELENERGIES;j++) mo->res.tempwave[k][j]=mo->res.tempwave[k][j]/total;
    for (j=1;j<NMODELENERGIES;j++) mo->res.tempwave[k][j]+=mo->res.tempwave[k][j-1];

    /* weight the one by (int_shell density**2 dV)/(int_total density**2 dV)*/
    tempf2=pow((1+((float)k)/(mo->res.rc/ARCSEC)*((float)k)/(mo->res.rc/ARCSEC)),-3.0*mo->res.beta)*((float)k)*((float)k)/(mo->res.rc/ARCSEC)/(mo->res.rc/ARCSEC);
    tempf=tempf2/tempf1;
    tempf3+=tempf2;
     for (j=0;j<NMODELENERGIES;j++) {*(mo->modellambdagrid[i]+j)+=tempf*
				     photoarr[j]*MAX(tphotoarr[j],0);
     }
     total=0;
     for (j=0;j<NMODELENERGIES;j++) total+=photoarr[j]*MAX(tphotoarr[j],0);
     (mo->ptrgrid[i][k])=pow((1+((float)k)/(mo->res.rc/ARCSEC)*((float)k)/(mo->res.rc/ARCSEC)),-3.0*mo->res.beta)*((float)k)*((float)k)*total/(mo->res.rc/ARCSEC)/(mo->res.rc/ARCSEC);
    }

      }

      total=0;
      for (k=0;k<MAXR;k++) total+=(mo->ptrgrid[i][k]);
      for (k=0;k<MAXR;k++) (mo->ptrgrid[i][k])/=total;
      for (k=1;k<MAXR;k++) (mo->ptrgrid[i][k])+=(mo->ptrgrid[i][k-1]);
    }
   
   



   
    if (mo->comp[i].aspec>=0) {
    
    /* MULTIPLICATIVE MODELS */
    for (k=0;k<mo->comp[i].nmspec;k++) {
    for (j=0;j<mo->xs[mo->comp[i].mspec[k]].nparam;j++)
      {tparams[j]=mo->params[np]; np++;}
    callmodel(mo->xs[mo->comp[i].mspec[k]].name1,
	      mo->energygrid,&ne,tparams,photoarr,mo);
    for (j=0;j<NMODELENERGIES;j++) {*(mo->modellambdagrid[i]+j)=MAX(photoarr[j],0)*(*(mo->modellambdagrid[i]+j));

     }
    }
    
    /* ADDITIVE MODEL */
    for (j=0;j<mo->xs[mo->comp[i].aspec].nparam;j++)
    {tparams[j]=mo->params[np]; np++;
      /* Save temperature/redshift for resonant scattering */
      /* very bad way to program this in */
      if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"kT")==0) {
        mo->res.temp=mo->params[np-1]*ERGKEV/K_BOLTZ;
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"T_ambient")==0) {
        mo->res.temp=mo->params[np-1]*ERGKEV/K_BOLTZ;
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"z")==0) {
        mo->res.redshift=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Redshift")==0) {
        mo->res.redshift=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Abundanc")==0) {
        for (k=0;k<NUMELEMENTS+4;k++) mo->res.elementalabundance[k]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"He")==0) { 
        for (k=0;k<NUMELEMENTS+4;k++) mo->res.elementalabundance[k]=0.;
        mo->res.elementalabundance[2]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"C")==0) { 
        mo->res.elementalabundance[6]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"N")==0) { 
        mo->res.elementalabundance[7]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"O")==0) { 
        mo->res.elementalabundance[8]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Ne")==0) { 
        mo->res.elementalabundance[10]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Na")==0) { 
        mo->res.elementalabundance[11]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Mg")==0) { 
        mo->res.elementalabundance[12]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Al")==0) { 
        mo->res.elementalabundance[13]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Si")==0) { 
        mo->res.elementalabundance[14]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"S")==0) { 
        mo->res.elementalabundance[16]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Ar")==0) { 
        mo->res.elementalabundance[18]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Ca")==0) { 
        mo->res.elementalabundance[20]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Fe")==0) { 
        mo->res.elementalabundance[26]=mo->params[np-1];
      } else if (strcmp(mo->xs[mo->comp[i].aspec].param[j].name,"Ni")==0) { 
        mo->res.elementalabundance[28]=mo->params[np-1];
      } 

    }


    /* luminosity per temperature model */
    if (mo->comp[i].aspec!=mo->multiphase) {
      if (strcmp(mo->xs[mo->comp[i].aspec].name1,"lt")==0) {

    for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=0.;
    }
    

    /* recalculate emission measure */

    if (mo->ltabundance[0]!=tparams[8] ||
	mo->ltabundance[1]!=tparams[9] ||
	mo->ltabundance[2]!=tparams[10] ||
	mo->ltabundance[3]!=tparams[11] || 
	mo->ltabundance[8]!=tparams[7]) {
    for (temp2=0;temp2<6;temp2++) {
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2]+j)=0.;
     }
      for (temp3=0;temp3<6;temp3++) {
      temp1=6.3333+((float)temp2)/3.+((float)temp3-3.)*0.0555;
    temperature=pow(10,temp1)*K_BOLTZ/ERGKEV;
    dtemperature=(pow(10,(temp1+0.0555/2.))-pow(10,(temp1-0.0555/2.)))*K_BOLTZ/ERGKEV;
    getcfunc(mo,tphotoarr,tparams,&temperature,&dtemperature,&flux,&norm);
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2]+j)+=tphotoarr[j];
    }
      }
    }
    mo->ltabundance[0]=tparams[8];
    mo->ltabundance[1]=tparams[9];
    mo->ltabundance[2]=tparams[10];
    mo->ltabundance[3]=tparams[11];
    mo->ltabundance[8]=tparams[7];
    }
      

    /* multiply by relative emission measures */
    for (temp2=0;temp2<6;temp2++) {
     if (tparams[temp2] != 0.) {
   for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=photoarr[j]+(*(mo->ltphoto[temp2]+j))*tparams[temp2];
   }
     }
    }
      
      
      
    } else if (strcmp(mo->xs[mo->comp[i].aspec].name1,"lth")==0) {

    for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=0.;
    }
    

    /* recalculate emission measure */

    if (mo->ltabundance[0]!=tparams[8] ||
	mo->ltabundance[1]!=tparams[9] ||
	mo->ltabundance[2]!=tparams[10] ||
	mo->ltabundance[3]!=tparams[11] || 
	mo->ltabundance[8]!=tparams[7] ||
	mo->ltabundance[9]!=tparams[6]) {
    for (temp2=0;temp2<6;temp2++) {
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2]+j)=0.;
     }
      for (temp3=0;temp3<3;temp3++) {

    temperature=tparams[6]*pow(0.5,5.0-((float)temp2)-((float)temp3)/3.);
    dtemperature=fabs(tparams[6]*pow(0.5,5.0-((float)temp2)-((float)temp3)/3.)-tparams[6]*pow(0.5,5.0-((float)temp2)-((float)temp3+1.0)/3.));
    if (temp2==5 && temp3>0) goto skiplth;
    if (temp2==5 && temp3==0) dtemperature=tparams[6];

    getcfunc(mo,tphotoarr,tparams,&temperature,&dtemperature,&flux,&norm);
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2]+j)+=tphotoarr[j];
    }
      skiplth:;
      }
    }
    mo->ltabundance[0]=tparams[8];
    mo->ltabundance[1]=tparams[9];
    mo->ltabundance[2]=tparams[10];
    mo->ltabundance[3]=tparams[11];
    mo->ltabundance[8]=tparams[7];
    mo->ltabundance[9]=tparams[6];
    }
      

    /* multiply by relative emission measures */
    for (temp2=0;temp2<6;temp2++) {
     if (tparams[temp2] != 0.) {
   for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=photoarr[j]+(*(mo->ltphoto[temp2]+j))*tparams[temp2];
   }
     }
    }
      
      
      

      } else if (strcmp(mo->xs[mo->comp[i].aspec].name1,"lta")==0) {


    for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=0.;
    }
    

    /* recalculate emission measure */

    if (mo->ltabundance[0]!=tparams[8] ||
	mo->ltabundance[1]!=tparams[9] ||
	mo->ltabundance[2]!=tparams[10] ||
	mo->ltabundance[3]!=tparams[11] ||
	mo->ltabundance[4]!=tparams[12] ||
	mo->ltabundance[5]!=tparams[13] ||
	mo->ltabundance[6]!=tparams[14] ||
	mo->ltabundance[7]!=tparams[15] ||
	mo->ltabundance[8]!=tparams[7])  {
    for (temp2=0;temp2<6;temp2++) {
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2]+j)=0.;
     }
      for (temp3=0;temp3<6;temp3++) {
      temp1=6.3333+((float)temp2)/3.+((float)temp3-3.)*0.0555;
    temperature=pow(10,temp1)*K_BOLTZ/ERGKEV;
    dtemperature=(pow(10,(temp1+0.0555/2.))-pow(10,(temp1-0.0555/2.)))*K_BOLTZ/ERGKEV;
    getcfunca(mo,tphotoarr,tparams,&temperature,&dtemperature,&flux,&norm);
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2]+j)+=tphotoarr[j];
    }
      }
    }
    mo->ltabundance[0]=tparams[8];
    mo->ltabundance[1]=tparams[9];
    mo->ltabundance[2]=tparams[10];
    mo->ltabundance[3]=tparams[11];
    mo->ltabundance[4]=tparams[12];
    mo->ltabundance[5]=tparams[13];
    mo->ltabundance[6]=tparams[14];
    mo->ltabundance[7]=tparams[15];
    mo->ltabundance[8]=tparams[7];
    }
      

    /* multiply by relative emission measures */
    for (temp2=0;temp2<6;temp2++) {
     if (tparams[temp2] != 0.) {
   for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=photoarr[j]+(*(mo->ltphoto[temp2]+j))*tparams[temp2];
   }
     }
    }
      
      
         } else if (strcmp(mo->xs[mo->comp[i].aspec].name1,"ltha")==0) {


    for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=0.;
    }
    

    /* recalculate emission measure */

    if (mo->ltabundance[0]!=tparams[8] ||
	mo->ltabundance[1]!=tparams[9] ||
	mo->ltabundance[2]!=tparams[10] ||
	mo->ltabundance[3]!=tparams[11] ||
	mo->ltabundance[4]!=tparams[12] ||
	mo->ltabundance[5]!=tparams[13] ||
	mo->ltabundance[6]!=tparams[14] ||
	mo->ltabundance[7]!=tparams[15] ||
	mo->ltabundance[8]!=tparams[7]  ||
	mo->ltabundance[9]!=tparams[6])  {
    for (temp2=0;temp2<6;temp2++) {
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2]+j)=0.;
     }
      for (temp3=0;temp3<3;temp3++) {

    temperature=tparams[6]*pow(0.5,5.0-((float)temp2)-((float)temp3)/3.);
    dtemperature=fabs(tparams[6]*pow(0.5,5.0-((float)temp2)-((float)temp3)/3.)-tparams[6]*pow(0.5,5.0-((float)temp2)-((float)temp3+1.0)/3.));
    if (temp2==5 && temp3>0) goto skipltha;
    if (temp2==5 && temp3==0) dtemperature=tparams[6];

    getcfunca(mo,tphotoarr,tparams,&temperature,&dtemperature,&flux,&norm);
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2]+j)+=tphotoarr[j];
    }
      skipltha:;
      }
    }
    mo->ltabundance[0]=tparams[8];
    mo->ltabundance[1]=tparams[9];
    mo->ltabundance[2]=tparams[10];
    mo->ltabundance[3]=tparams[11];
    mo->ltabundance[4]=tparams[12];
    mo->ltabundance[5]=tparams[13];
    mo->ltabundance[6]=tparams[14];
    mo->ltabundance[7]=tparams[15];
    mo->ltabundance[8]=tparams[7];
    mo->ltabundance[9]=tparams[6];
    }
      

    /*intrinsic absorber*/
    iaparams[0]=tparams[0];
    iaparams[1]=tparams[8];

     for (j=0;j<NMODELENERGIES;j++) {
       iaphotoarr[j]=1.0;
     }

     if (iaparams[0]>0.0) {
     callmodel("zwabs",
	       mo->energygrid,&ne,iaparams,iaphotoarr,mo);
     for (j=0;j<NMODELENERGIES;j++) {
       if (iaphotoarr[j]>0.) {
	 /* convert to (1-exp(-t))/t instead of exp(-t) */
       iaphotoarr[j]=(1-iaphotoarr[j])/(-log(iaphotoarr[j]));
	 } else {
       iaphotoarr[j]=0.;
	 }
	 }
     }


    /* multiply by relative emission measures */
    for (temp2=1;temp2<6;temp2++) {
     if (tparams[temp2] != 0.) {
   for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=photoarr[j]+(*(mo->ltphoto[temp2]+j))*tparams[temp2]*iaphotoarr[j];
   }
     }
    }

   } else if (strcmp(mo->xs[mo->comp[i].aspec].name1,"ltiso")==0) {


    for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=0.;
    }
    

    /* recalculate emission measure */


     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[0]+j)=0.;
     }

     ttparams[0]=0.0;
     ttparams[1]=0.0;
     ttparams[2]=0.0;
     ttparams[3]=0.0;
     ttparams[4]=0.0;
     ttparams[5]=0.0;
     ttparams[6]=tparams[0]*tparams[10];
     ttparams[7]=tparams[1];
     ttparams[8]=tparams[2];
     ttparams[9]=tparams[3]*tparams[9]*tparams[11];
     ttparams[10]=tparams[4]*tparams[9]*tparams[11];
     ttparams[11]=tparams[5]*tparams[9]*tparams[11];
     ttparams[12]=tparams[6]*tparams[9]*tparams[11];
     ttparams[13]=tparams[7]*tparams[9]*tparams[11];
     ttparams[14]=tparams[8]*tparams[9]*tparams[11];
     ttparams[15]=tparams[9]*tparams[11];

     temperature=tparams[0]*tparams[10];
     dtemperature=1.0;


    getcfunca(mo,tphotoarr,ttparams,&temperature,&dtemperature,&flux,&norm);
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[0]+j)+=tphotoarr[j];
    }
    


    /* multiply by relative emission measures */
   for (j=0;j<NMODELENERGIES;j++) {
     photoarr[j]=photoarr[j]+(*(mo->ltphoto[0]+j));
   }
 

      } else if (strcmp(mo->xs[mo->comp[i].aspec].name1,"ltpo")==0) {

	
	  ttparams[7]=tparams[3];
	  ttparams[8]=tparams[4];
	  ttparams[9]=tparams[5];
	  ttparams[10]=tparams[6];
	  ttparams[11]=tparams[7];
	  ttparams[12]=tparams[8];
	  ttparams[13]=tparams[9];
	  ttparams[14]=tparams[10];
	  ttparams[15]=tparams[11];


	

    for (j=0;j<NMODELENERGIES;j++) {
      photoarr[j]=0.;
    }

    if (mo->ltabundance[0]!=tparams[4] ||
	mo->ltabundance[1]!=tparams[5] ||
	mo->ltabundance[2]!=tparams[6] ||
	mo->ltabundance[3]!=tparams[7] ||
	mo->ltabundance[4]!=tparams[8] ||
	mo->ltabundance[5]!=tparams[9] ||
	mo->ltabundance[6]!=tparams[10] ||
	mo->ltabundance[7]!=tparams[11] ||
	mo->ltabundance[8]!=tparams[3] ||
	mo->ltabundance[9]!=tparams[0] ||
	mo->ltabundance[10]!=tparams[1] ||
	mo->ltabundance[11]!=tparams[2])  {
    
    for (temp2=0;temp2<6;temp2++) {
      for (temp3=0;temp3<6;temp3++) {

     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2*6+temp3]+j)=0.;
     }

      temp1=6.3333+((float)temp2)/3.+((float)temp3-3.)*0.0555;
    temperature=pow(10,temp1)*K_BOLTZ/ERGKEV;
    dtemperature=(pow(10,(temp1+0.0555))-pow(10,(temp1-0.0555)))*K_BOLTZ/ERGKEV;

    if (temperature > tparams[1] && temperature < tparams[2]) {
    getcfunca(mo,tphotoarr,ttparams,&temperature,&dtemperature,&flux,&norm);
     for (j=0;j<NMODELENERGIES;j++) {
       *(mo->ltphoto[temp2*6+temp3]+j)=tphotoarr[j];
     }
    }

      }
    }
    mo->ltabundance[0]=tparams[4];
    mo->ltabundance[1]=tparams[5];
    mo->ltabundance[2]=tparams[6];
    mo->ltabundance[3]=tparams[7];
    mo->ltabundance[4]=tparams[8];
    mo->ltabundance[5]=tparams[9];
    mo->ltabundance[6]=tparams[10];
    mo->ltabundance[7]=tparams[11];
    mo->ltabundance[8]=tparams[3];
    mo->ltabundance[9]=tparams[0];
    mo->ltabundance[10]=tparams[1];
    mo->ltabundance[11]=tparams[2];
    }
	 
	
    /* multiply by relative emission measures */
    for (temp2=0;temp2<6;temp2++) {
      for (temp3=0;temp3<6;temp3++) {
      temp1=6.3333+((float)temp2)/3.+((float)temp3-3.)*0.0555;
    temperature=pow(10,temp1)*K_BOLTZ/ERGKEV;
   for (j=0;j<NMODELENERGIES;j++) {
     if (tparams[0]!=(-1.0)) {
      photoarr[j]=photoarr[j]+(*(mo->ltphoto[temp2*6+temp3]+j))*
	((tparams[0]+1)*pow((temperature/tparams[2]),tparams[0])*
	 (pow(tparams[2],tparams[0])*(tparams[2]-tparams[1]))/
	 (pow(tparams[2],tparams[0]+1)-pow(tparams[1],tparams[0]+1)));
     } else {
      photoarr[j]=photoarr[j]+(*(mo->ltphoto[temp2*6+temp3]+j))*
	(pow((temperature/tparams[2]),tparams[0])*
	 (tparams[2]-tparams[1])/
	 (-log(tparams[1]/tparams[2])));
     }
   }
      }
    }
      

	
	    

       } else {

    
 
	 if (strcmp(mo->xs[mo->comp[i].aspec].name1,"usmc")==0) { 
	   mo->usmc=1;
	   good=make_model_userspectralmc(tparams,mo);
	   if (good==1) goto badparam;

	 } else {
           callmodel(mo->xs[mo->comp[i].aspec].name1,
		     mo->energygrid,&ne,tparams,photoarr,mo);
	 }


    if (strcmp(mo->xs[mo->comp[i].aspec].name1,"vapec")) {

      {
	float aa,bb,cc;
      float restwave;  int redshiftfactor;
	int restbin; float factor;
      
      restbin=2814; restwave=14.210; factor=0.0;

      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
 
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;

       restbin=3317; restwave=16.000; factor=1.88;

      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;

       restbin=3039; restwave=15.015; factor=0.68;
      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;

       restbin=3611; restwave=17.050; factor=1.1;

      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;

       restbin=3623; restwave=17.090; factor=1.1;

      redshiftfactor=(int)((mo->res.redshift*restwave)/(
	((float)(mc->maxwave)-((float)(mc->minwave)))/
	((float)NMODELENERGIES)));
      aa=*(photoarr+restbin+redshiftfactor-1);
      bb=*(photoarr+restbin+redshiftfactor);
      cc=*(photoarr+restbin+redshiftfactor+1);
 if (aa>=bb && aa>=cc) *(photoarr+restbin+redshiftfactor-1)=
			 *(photoarr+restbin+redshiftfactor-1)*factor;
 if (bb>=aa && bb>=cc) *(photoarr+restbin+redshiftfactor)=
			 *(photoarr+restbin+redshiftfactor)*factor;
 if (cc>=aa && cc>=bb) *(photoarr+restbin+redshiftfactor+1)=
			 *(photoarr+restbin+redshiftfactor+1)*factor;



      }
    }
       
       }
      
    } else {

      /* MULTIPHASE MODEL */

     /* Ambient gas */
      tempd=1;
      goto jump7;
    jump8:;

      mo->res.nhcool=mo->params[np-1];
      mo->res.rcool=mo->params[np-2];

      if (mo->params[np-19]<mo->params[np-20]) goto badparam;
      tparams[0]=mo->params[np-19];
      tparams[1]=1.0;
      tparams[2]=mo->params[np-16];
      tparams[3]=mo->params[np-15];
      tparams[4]=mo->params[np-14];
      tparams[5]=mo->params[np-13];
      tparams[6]=mo->params[np-12];
      tparams[7]=mo->params[np-11];
      tparams[8]=mo->params[np-10];
      tparams[9]=mo->params[np-9];
      tparams[10]=mo->params[np-8];
      tparams[11]=mo->params[np-7];
      tparams[12]=mo->params[np-6];
      tparams[13]=mo->params[np-5];
      tparams[14]=mo->params[np-4];
      tparams[15]=mo->params[np-3];
      tparams[16]=mo->params[np-18];
      tparams[17]=0.0;
    callmodel("vmekal",
	      mo->energygrid,&ne,tparams,photoarr,mo);

    if (mo->params[np-17]>0.) {

    /* Cooling flow perturbation */
      tparams[0]=mo->params[np-20];
      tparams[1]=mo->params[np-19];
      tparams[2]=mo->params[np-16];
      tparams[3]=mo->params[np-15];
      tparams[4]=mo->params[np-14];
      tparams[5]=mo->params[np-13];
      tparams[6]=mo->params[np-12];
      tparams[7]=mo->params[np-11];
      tparams[8]=mo->params[np-10];
      tparams[9]=mo->params[np-9];
      tparams[10]=mo->params[np-8];
      tparams[11]=mo->params[np-7];
      tparams[12]=mo->params[np-6];
      tparams[13]=mo->params[np-5];
      tparams[14]=mo->params[np-4];
      tparams[15]=mo->params[np-3];
      tparams[16]=mo->params[np-18];
      tparams[17]=0.0;
     callmodel("vmcflow",
	       mo->energygrid,&ne,tparams,tphotoarr,mo);

     

    } else {
      tphotoarr[j]=0.;
    }
    
    
     /* CALCULATE RELATIVE NORMS */
    totalb=0; 
    for (k=0;k<MAXR;k++) {
totalb+=pow((1+((float)k)/(mo->res.rc/ARCSEC)*((float)k)/(mo->res.rc/ARCSEC)),-3.0*mo->res.beta)*((float)k)*((float)k);
    }
    totalc=0; 
    for (k=0;k<mo->res.rcool;k++) {
totalc+=pow((1+((float)k)/(mo->res.rc/ARCSEC)*((float)k)/(mo->res.rc/ARCSEC)),-3.0*mo->res.beta)*((float)k)*((float)k);
    }
    if (mo->res.rcool<=0) {
      totalc=totalb;
    }


     /* INTRINSIC ABSORPTION */
    if (mo->params[np-17]>0.) {
     if (mo->res.nhcool > 0.) {
       tparams[0]=mo->res.nhcool;
       tparams[1]=mo->params[np-18];
     callmodel("zwabs",
	       mo->energygrid,&ne,tparams,t2photoarr,mo);
     for (j=0;j<NMODELENERGIES;j++) {
       if (t2photoarr[j]>0.) {
	 /* convert to (1-exp(-t))/t instead of exp(-t) */
       t2photoarr[j]=(1-t2photoarr[j])/(-log(t2photoarr[j]));
	 } else {
       t2photoarr[j]=0.;
	 }
	 }
     for (j=0;j<NMODELENERGIES;j++) {
       tphotoarr[j]=tphotoarr[j]*t2photoarr[j];
	 } 

     }
    }
      tempf=fabs(3236.*(mo->res.n0/0.001)*(mo->res.n0/0.001)*pow((mo->res.rcsize/(0.25*1e6*PARSEC)),3)*exp(tgamma(-1.5+3.0*mo->res.beta))/exp(tgamma(3.0*mo->res.beta))*totalc/totalb);


      totala=0; 
      for (j=0;j<NMODELENERGIES;j++) {
        totala+=photoarr[j];
     
      }
      total=0;
      for (j=0;j<NMODELENERGIES;j++) {
        total+=tphotoarr[j]*mo->params[np-17]/tempf*4*M_PI*(6000.*mo->params[np-18]*(1+mo->params[np-18]/2.))*(6000.*mo->params[np-18]*(1+mo->params[np-18]/2.));
      }
      
      if (params[np-20]<0) {total=totala;}
      fprintf(stderr,"Cooling Fraction: %f\n",total/totala);
      if (total > totala) goto badparam;
     
      for (j=0;j<NMODELENERGIES;j++) {
        mo->res.ambient[j]=photoarr[j];
        photoarr[j]=photoarr[j]*(1-total/totala)+tphotoarr[j]*mo->params[np-17]/tempf*4*M_PI*(6000.*mo->params[np-18]*(1+mo->params[np-18]/2.))*(6000.*mo->params[np-18]*(1+mo->params[np-18]/2.));
      }
      
      for (j=0;j<mo->xs[mo->comp[i].spat].nparam;j++) {
        np++;
      }
    }
    
    if (tempd==1) {
      for (j=0;j<NMODELENERGIES;j++) {(mo->res.ambient[j])=(mo->res.ambient[j])*(*(mo->modellambdagrid[i]+j)); }
    }
    
    if (mo->comp[i].nmspec>0) {
      for (j=0;j<NMODELENERGIES;j++) {*(mo->modellambdagrid[i]+j)=*(mo->modellambdagrid[i]+j)*photoarr[j]; 
      }
    } else {
      for (j=0;j<NMODELENERGIES;j++) {*(mo->modellambdagrid[i]+j)=photoarr[j];
      }
    }


    if (tempd==1) {
      total=0;
      for (j=0;j<NMODELENERGIES;j++) {total+=(mo->res.ambient[j]);}
      for (j=0;j<NMODELENERGIES;j++) {(mo->res.ambient[j])=(mo->res.ambient[j])/total;}
      for (j=1;j<NMODELENERGIES;j++) {(mo->res.ambient[j])+=(mo->res.ambient[j-1]);}
      goto jump9;
    }
    
    /* SPATIAL MODELS */
    for (j=0;j<mo->xs[mo->comp[i].spat].nparam;j++) {
      np++;
    }
    if (strcmp(mo->xs[mo->comp[i].spat].name1,"point")==0) {
      mo->pta[i]=mo->params[np-2];
      mo->ptb[i]=mo->params[np-1];
      mo->ptu[i]=1;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"beta")==0) {
      mo->pta[i]=mo->params[np-3];
      mo->ptb[i]=mo->params[np-2];
      for (k=0;k<MAXRBETA;k++) (mo->ptrgrid[i][k])=pow((1+((float)k)/mo->params[np-4]*((float)k)/mo->params[np-4]),-3.0*mo->params[np-5])*((float)k)*((float)k);
      for (k=0;k<MAXRBETA;k++) if (k>mo->params[np-1]+1) mo->ptrgrid[i][k]=0.;
      total=0;
      for (k=0;k<MAXRBETA;k++) total+=(mo->ptrgrid[i][k]);
      for (k=0;k<MAXRBETA;k++) (mo->ptrgrid[i][k])/=total;
      for (k=1;k<MAXRBETA;k++) (mo->ptrgrid[i][k])+=(mo->ptrgrid[i][k-1]);
      mo->ptu[i]=5;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"betaen")==0) {
      mo->pta[i]=mo->params[np-4];
      mo->ptb[i]=mo->params[np-3];
      for (k=0;k<MAXRBETA;k++) (mo->ptrgrid[i][k])=pow((1+((float)k)/mo->params[np-5]*((float)k)/mo->params[np-5]),-3.0*mo->params[np-6])*((float)k)*((float)k);
      for (k=0;k<MAXRBETA;k++) if (k>mo->params[np-2]+1 || k<mo->params[np-1]) mo->ptrgrid[i][k]=0.;
      total=0;
      for (k=0;k<MAXRBETA;k++) total+=(mo->ptrgrid[i][k]);
      for (k=0;k<MAXRBETA;k++) (mo->ptrgrid[i][k])/=total;
      for (k=1;k<MAXRBETA;k++) (mo->ptrgrid[i][k])+=(mo->ptrgrid[i][k-1]);
      mo->ptu[i]=5;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"betars")==0) {
    jump7:;
      if (tempd==1) {
        for (j=0;j<mo->xs[mo->comp[i].spat].nparam;j++) {
         np++;
        }
      }
      mo->res.rcool=0.;
      mo->pta[i]=mo->params[np-7];
      mo->ptb[i]=mo->params[np-6];
      for (k=0;k<MAXR;k++) (mo->ptrgrid[i][k])=pow((1+((float)k)/mo->params[np-8]*((float)k)/mo->params[np-8]),-3.0*mo->params[np-9])*((float)k)*((float)k);
      for (k=0;k<MAXR;k++) if (k>mo->params[np-5]) mo->ptrgrid[i][k]=0.;
      total=0;
      for (k=0;k<MAXR;k++) total+=(mo->ptrgrid[i][k]);
      for (k=0;k<MAXR;k++) (mo->ptrgrid[i][k])/=total;
      for (k=1;k<MAXR;k++) (mo->ptrgrid[i][k])+=(mo->ptrgrid[i][k-1]);
      mo->ptu[i]=6;
      mo->res.beta=mo->params[np-9];
      mo->res.rc=mo->params[np-8]*ARCSEC;
      mo->res.maxr=mo->params[np-5];
      if (mo->res.maxr > MAXR) mo->res.maxr=MAXR;
      mo->res.n0=mo->params[np-4];
      mo->res.rcsize=mo->params[np-3]*PARSEC*1000.;
      mo->res.rsswitch=mo->params[np-2];
      mo->res.machnumber=mo->params[np-1];
      if (mo->res.rsswitch==1) {
        xmc_output_path(tempstring,"rs.txt");
        mo->res.fileptr=fopen(tempstring,"w");
      }

      mo->res.D=mo->res.rcsize/mo->res.rc;
      if (tempd==1) {
       for (j=0;j<mo->xs[mo->comp[i].spat].nparam;j++) {
        np--;
       }
       goto jump8;
      }
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"sphere")==0) {
      mo->pta[i]=mo->params[np-3];
      mo->ptb[i]=mo->params[np-2];
      mo->ptr[i]=mo->params[np-1];
      mo->ptu[i]=3;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"image")==0) {
      mo->ptv[i]=mo->params[np-4];
      mo->pta[i]=mo->params[np-3];
      mo->ptb[i]=mo->params[np-2];
      mo->ptr[i]=mo->params[np-1];
      mo->ptu[i]=8;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"shell")==0) {
      mo->pta[i]=mo->params[np-3];
      mo->ptb[i]=mo->params[np-2];
      mo->ptr[i]=mo->params[np-1];
      mo->ptu[i]=4;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"fshell")==0) {
      mo->pta[i]=mo->params[np-4];
      mo->ptb[i]=mo->params[np-3];
      mo->ptr[i]=mo->params[np-2];
      mo->ptv[i]=mo->params[np-1];
      if (mo->ptv[i] < mo->ptr[i]) goto badparam;
      mo->ptu[i]=13;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"spatgauss")==0) {
      mo->pta[i]=mo->params[np-3];
      mo->ptb[i]=mo->params[np-2];
      mo->ptr[i]=exp(mo->params[np-1]);
      mo->ptu[i]=11;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"sgauss")==0) {
      mo->pta[i]=mo->params[np-3];
      mo->ptb[i]=mo->params[np-2];
      mo->ptr[i]=exp(mo->params[np-1]);
      mo->ptu[i]=14;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"plspgau")==0) {
      mo->pta[i]=mo->params[np-6];
      mo->ptb[i]=mo->params[np-5];
      mo->ptr[i]=mo->params[np-4];
      mo->ptc[i]=mo->params[np-3];
      mo->ptp[i]=mo->params[np-2];
      mo->ptu[i]=12;
    } else if (strcmp(mo->xs[mo->comp[i].spat].name1,"uniform")==0) {
      mo->ptu[i]=2;
    }
    }
    jump9:;
   
   
    if ((nbm-1)==mode->backgroundset && mode->backgroundcomp==-1)  mode->backgroundcomp=i;
    //  printf("nbm %d %d %d\n",nbm,mode->backgroundset,mode->backgroundcomp); 
    /* NORMALIZATION */
    if (i>0) {
      mo->frac[i]=mo->params[np];
      mo->normpos[i]=np;
      np++;
    }

    /* MAKE CUMULATIVE DISTRIBUTION */

    if ((mo->comp[i].aspec>=0 && mo->usmc==0) || mo->comp[i].aspec==-mo->trbetars) {
    total=0;

    /* TEMP MISUNDERSTOOD FIX */
/*      *(mo->modellambdagrid[i])=0; */
    /* TEMP MISUNDERSTOOD FIX */

    for (j=0;j<NMODELENERGIES;j++) {
    if (*(mo->modellambdagrid[i]+j)<0) *(mo->modellambdagrid[i]+j)=0;
      total+=*(mo->modellambdagrid[i]+j);
    }
    mo->relnorm[i]=total;
    for (j=0;j<NMODELENERGIES;j++) 
     *(mo->modellambdagrid[i]+j)/=total;
    for (j=1;j<NMODELENERGIES;j++) 
     *(mo->modellambdagrid[i]+j)+=*(mo->modellambdagrid[i]+j-1);

    } else {
      mo->relnorm[i]=1.0;
    }


   

   }

   mo->cfrac[mo->ncomponents-1]=1.;
   for (i=mo->ncomponents-1;i>0;i--) {
     mo->cfrac[i-1]=mo->cfrac[i]-mo->frac[i];   
   }
   mo->frac[0]=mo->cfrac[0];
   if (mo->frac[0]<0) {
    //fprintf(stderr,"LIMIT: Normalization ");
    //for (i=0;i<mo->ncomponents;i++) fprintf(stderr,"%f ",mo->frac[i]); 
    //fprintf(stderr,"\n"); 
    goto badparam;
   }
   mo->norm[0]=((float)mo->ntot)/mc->maxea/(mo->rgsmul*mo->gtifrac)/mo->time/mo->relnorm[0]*mo->frac[0]/mode->overfactor;
   mo->normstep[0]=0.;
   for (i=1;i<mo->ncomponents;i++) {
     mo->norm[i]=((float)mo->ntot)/mc->maxea/(mo->rgsmul*mo->gtifrac)/mo->time/mo->relnorm[i]*mo->frac[i]/mode->overfactor;
     mo->normstep[i]=((float)mo->ntot)/mc->maxea/(mo->rgsmul*mo->gtifrac)/mo->time/mo->relnorm[i]*
     mo->stepp[mo->normpos[i]]/mode->overfactor;
   }

   /* resonant scattering setup */
   for (i=0;i<mo->ncomponents;i++) {
     mo->scatter=0;
   if (mo->ptu[i]==6) {
      for (k=1;k<=NRS;k++) {
	(mo->res.density[k])=mo->res.n0*pow((1+((float)k)*((float)MAXR)/((float)NRS)/(mo->res.rc/ARCSEC)*((float)k)*((float)MAXR)/((float)NRS)/(mo->res.rc/ARCSEC)),-1.5*mo->res.beta)*MU*MP;
      mo->res.temperature[k]=mo->res.temp;
      mo->res.abundancescale[k]=1.0;
      }
   }
   if (mo->ptu[i]==10) {
      for (k=1;k<=NRS;k++) {
	(mo->res.density[k])=mo->res.n0*pow((1+((float)k)*((float)MAXR)/((float)NRS)/(mo->res.rc/ARCSEC)*((float)k)*((float)MAXR)/((float)NRS)/(mo->res.rc/ARCSEC)),-1.5*mo->res.beta)*MU*MP;
      mo->res.abundancescale[k]=1.0;

	    temp=mo->res.tcool+(mo->res.thot-mo->res.tcool)*pow(((float)k)/mo->res.tvrexp,
						mo->res.tvralpha);

      if (k < mo->res.tvrexp) {
	mo->res.temperature[k]=(mo->res.tcool+mo->res.thot*pow(((float)k)/mo->res.tvrexp,mo->res.tvralpha))*ERGKEV/K_BOLTZ;
      } else {
 	mo->res.temperature[k]=mo->res.thot*ERGKEV/K_BOLTZ;
      }
      }
   }
  
   }

   return(0);
 badparam:;
   return(1);


}


 
