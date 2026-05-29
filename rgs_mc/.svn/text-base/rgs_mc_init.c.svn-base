#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <sys/time.h>
#include <limits.h>
#include "fitsio.h"
#include "fitsio2.h"
#include "rgs_mc.h"

init_montecarlo_sas(mc) 
     mc_struct *mc;
{
  struct timeval tp;
  struct timezone tzp;
  time_t clock;
  int seed;

  /*Seed Random Number */
  gettimeofday(&tp,&tzp);
  seed=-1*(long)tp.tv_usec;
/*    seed=12345; */
  srand(seed);  
  srand48(seed);  
  srandom(seed);

  /*allocate and fill the response tensors */
  
  read_response_sas(mc);
  return;
}


read_response_sas(mc)
     mc_struct *mc;
{
FILE *pbp; int i,j,r; char input_exposure_file[4096];
 char tempstring[4096]; char *charptr; fitsfile *fptr;
 int status; long naxes[3]; int nfound; 
int anynull; float nullval;int k;
float tempf;
char temps2[4096];
char temps1[4096];
int ii,jj,kk, newbeta,newy,newph;
float *tempptr;
    

 status=0; 
 if (getenv("RESPONSE_DIR")==NULL) {
   fprintf(stderr,"Need to set up the environment variable:  RESPONSE_DIR\n");
   exit(1);
 }

 if (getenv("RGS_BETAREBIN")==NULL) {
   fprintf(stderr,"Need to set up the environment variable: BETAREBIN\n");
   exit(1);
 }
 if (getenv("RGS_PHREBIN")==NULL) {
   fprintf(stderr,"Need to set up the environment variable: PHREBIN\n");
   exit(1);
 }
 if (getenv("RGS_YREBIN")==NULL) {
   fprintf(stderr,"Need to set up the environment variable: YREBIN\n");
   exit(1);
 }
 if (getenv("MAXPHOTONS")==NULL) {
   fprintf(stderr,"Need to set up the environment variable: MAXPHOTONS\n");
   exit(1);
 }

 mc->betarebin=atoi(getenv("RGS_BETAREBIN"));
 mc->yrebin=atoi(getenv("RGS_YREBIN"));
 mc->phrebin=atoi(getenv("RGS_PHREBIN"));
 mc->maxphotons=(unsigned long)atol(getenv("MAXPHOTONS"));

 if ((mc->phresponse=(float **) malloc((unsigned) 2*sizeof(float*)))==NULL) {
   fprintf(stderr,"can't allocate ph response!\n");exit(1);
 }
 for (r=1;r<=2;r++) {
    sprintf(tempstring,"%s/rgs%d_response.fit+0",getenv("RESPONSE_DIR"),r);
   charptr=(char*)malloc(4096*sizeof(char));
    if (fits_open_file(&fptr,tempstring,READONLY,&status)) {
       goto badfile;}
   if (fits_read_key(fptr,TSTRING,"DATE",temps1,temps2,&status))
    goto badfile;
   if (fits_close_file(fptr,&status))
    goto badfile;
  fprintf(stderr,"Reading response for XMM-RGS %d from %s.\n",r,temps1);

 /*beta small angle response*/
    sprintf(tempstring,"%s/rgs%d_response.fit+1",getenv("RESPONSE_DIR"),r);
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,3,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"BETA_REF",&mc->betaref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"BETA_WID",&mc->betawid,charptr,&status))
    goto badfile;
  mc->nbeta=naxes[0];
  if (fits_read_key(fptr,TFLOAT,"WAV_REF",&mc->betawavref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"WAV_WID",&mc->betawavwid,charptr,&status))
    goto badfile;
  mc->nbetawav=naxes[1];
  if (fits_read_key(fptr,TFLOAT,"PHI_REF",&mc->phiref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"PHI_WID",&mc->phiwid,charptr,&status))
    goto badfile;
  mc->nphi=naxes[2];
  if (fits_read_key(fptr,TFLOAT,"EFF-AREA",&mc->saea[r-1],charptr,&status))
    goto badfile;
  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate beta response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1]*naxes[2],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;

  if (mc->betarebin!=1) {
  /* rebin beta response */
  newbeta=naxes[0]/mc->betarebin;
  if (naxes[0]/mc->betarebin-((float)naxes[0])/((float)mc->betarebin) !=0)
    newbeta=newbeta+1;

  if ((mc->betaresponse[r-1]=(float*)malloc(newbeta*naxes[1]*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate beta response!\n");exit(1);
  }
  for (ii=0;ii<mc->nbetawav;ii++) {
    for (jj=0;jj<mc->nphi;jj++) {
      for (kk=0;kk<newbeta;kk++) {
/*  	if (kk!=newbeta-1) { */
/*        *(mc->betaresponse[r-1]+newbeta*ii+newbeta*mc->nbetawav*jj+kk)= */
/*  	*(tempptr+mc->nbeta*ii+mc->nbeta*jj*mc->nbetawav+(kk+1)*mc->betarebin); */
/*  	} else { */
/*        *(mc->betaresponse[r-1]+newbeta*ii+newbeta*mc->nbetawav*jj+kk)= */
/*  	*(tempptr+mc->nbeta*ii+mc->nbeta*jj*mc->nbetawav+(mc->nbeta-1)); */
/*  	  } */
      *(mc->betaresponse[r-1]+newbeta*ii+newbeta*mc->nbetawav*jj+kk)=
	*(tempptr+mc->nbeta*ii+mc->nbeta*jj*mc->nbetawav+(kk)*mc->betarebin);
       }
    }
  }
  mc->nbeta=newbeta;
  free(tempptr);
  free(charptr);
  /* end rebin beta response */
  } else {
    mc->betaresponse[r-1]=tempptr;
  }


 /*beta large angle response*/
    sprintf(tempstring,"%s/rgs%d_response.fit+2",getenv("RESPONSE_DIR"),r);
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,3,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"BETA_REF",&mc->betaref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"BETA_WID",&mc->betawid,charptr,&status))
    goto badfile;
  mc->nbeta=naxes[0];
  if (fits_read_key(fptr,TFLOAT,"WAV_REF",&mc->betawavref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"WAV_WID",&mc->betawavwid,charptr,&status))
    goto badfile;
  mc->nbetawav=naxes[1];
  if (fits_read_key(fptr,TFLOAT,"PHI_REF",&mc->phiref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"PHI_WID",&mc->phiwid,charptr,&status))
    goto badfile;
  mc->nphi=naxes[2];
  if (fits_read_key(fptr,TFLOAT,"EFF-AREA",&mc->laea[r-1],charptr,&status))
    goto badfile;
  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate beta response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1]*naxes[2],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;


  if (mc->betarebin!=1) {
  /* rebin beta response */
  newbeta=naxes[0]/mc->betarebin;
  if (naxes[0]/mc->betarebin-((float)naxes[0])/((float)mc->betarebin) !=0)
    newbeta=newbeta+1;

  if ((mc->labetaresponse[r-1]=(float*)malloc(newbeta*naxes[1]*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate beta response!\n");exit(1);
  }
  for (ii=0;ii<mc->nbetawav;ii++) {
    for (jj=0;jj<mc->nphi;jj++) {
      for (kk=0;kk<newbeta;kk++) {
/*  	if (kk!=newbeta-1) { */
/*        *(mc->betaresponse[r-1]+newbeta*ii+newbeta*mc->nbetawav*jj+kk)= */
/*  	*(tempptr+mc->nbeta*ii+mc->nbeta*jj*mc->nbetawav+(kk+1)*mc->betarebin); */
/*  	} else { */
/*        *(mc->betaresponse[r-1]+newbeta*ii+newbeta*mc->nbetawav*jj+kk)= */
/*  	*(tempptr+mc->nbeta*ii+mc->nbeta*jj*mc->nbetawav+(mc->nbeta-1)); */
/*  	  } */
      *(mc->labetaresponse[r-1]+newbeta*ii+newbeta*mc->nbetawav*jj+kk)=
	*(tempptr+mc->nbeta*ii+mc->nbeta*jj*mc->nbetawav+(kk)*mc->betarebin);

      }
    }
  }
  mc->nbeta=newbeta;
  free(tempptr);
  free(charptr);
  /* end rebin beta response */
  } else {
    mc->labetaresponse[r-1]=tempptr;
  }

  /*xdsp small angle response */
   sprintf(tempstring,"%s/rgs%d_response.fit+3",getenv("RESPONSE_DIR"),r);
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,3,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"XDSP_REF",&mc->xdspref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"XDSP_WID",&mc->xdspwid,charptr,&status))
    goto badfile;
  mc->nxdsp=naxes[0];
  if (fits_read_key(fptr,TFLOAT,"BETA_REF",&mc->betaref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"BETA_WID",&mc->betawid,charptr,&status))
    goto badfile;
  mc->nbeta=naxes[1];
  if (fits_read_key(fptr,TFLOAT,"PSI_REF",&mc->psiref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"PSI_WID",&mc->psiwid,charptr,&status))
    goto badfile;
  mc->npsi=naxes[2];
  if (fits_read_key(fptr,TFLOAT,"SCALE",&tempf,charptr,&status))
    goto badfile;
 mc->saea[r-1]=mc->saea[r-1]*tempf;
  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate xdsp response\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1]*naxes[2],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;

  if (mc->betarebin!=1 || mc->yrebin!=1) {
  /* rebin xdsp response */
  newbeta=naxes[1]/mc->betarebin;
  if (naxes[1]/mc->betarebin-((float)naxes[1])/((float)mc->betarebin) !=0)
    newbeta=newbeta+1;
  newy=naxes[0]/mc->yrebin;
  if (naxes[0]/mc->yrebin-((float)naxes[0])/((float)mc->yrebin) !=0)
    newy=newy+1;
  if ((mc->yresponse[r-1]=(float*)malloc(newbeta*newy*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate xdsp response!\n");exit(1);
  }
  for (ii=0;ii<newbeta;ii++) {
    for (jj=0;jj<mc->npsi;jj++) {
      for (kk=0;kk<newy;kk++) {
/*  	if (kk!=newy-1) { */
/*        *(mc->yresponse[r-1]+newy*ii+newbeta*newy*jj+kk)= */
/*  	*(tempptr+mc->nxdsp*ii*mc->betarebin+mc->nxdsp*mc->nbeta*jj+(kk+1)*mc->yrebin);  */
/*  	} else { */
/*        *(mc->yresponse[r-1]+newy*ii+newbeta*newy*jj+kk)= */
/*  	*(tempptr+mc->nxdsp*ii*mc->betarebin+mc->nxdsp*mc->nbeta*jj+mc->nxdsp-1); */
/*  	} */
     *(mc->yresponse[r-1]+newy*ii+newbeta*newy*jj+kk)=
	*(tempptr+mc->nxdsp*ii*mc->betarebin+mc->nxdsp*mc->nbeta*jj+(kk)*mc->yrebin); 

       
      }
    }
  }
  mc->nbeta=newbeta;
  mc->nxdsp=newy;
  free(tempptr);
  free(charptr);
  /* end rebin xdsp response */
  } else {
    mc->yresponse[r-1]=tempptr;
  }

  /*xdsp large angle response */
   sprintf(tempstring,"%s/rgs%d_response.fit+4",getenv("RESPONSE_DIR"),r);
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,3,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"XDSP_REF",&mc->xdspref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"XDSP_WID",&mc->xdspwid,charptr,&status))
    goto badfile;
  mc->nxdsp=naxes[0];
  if (fits_read_key(fptr,TFLOAT,"WAV_REF",&mc->betawavref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"WAV_WID",&mc->betawavwid,charptr,&status))
    goto badfile;
  mc->nbetawav=naxes[1];
  if (fits_read_key(fptr,TFLOAT,"PSI_REF",&mc->psiref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"PSI_WID",&mc->psiwid,charptr,&status))
    goto badfile;
  mc->npsi=naxes[2];
  if (fits_read_key(fptr,TFLOAT,"SCALE",&tempf,charptr,&status))
    goto badfile;
 mc->laea[r-1]=mc->laea[r-1]*tempf;
  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate xdsp response\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1]*naxes[2],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;

  if ( mc->yrebin!=1) {
  /* rebin xdsp response */
  newy=naxes[0]/mc->yrebin;
  if (naxes[0]/mc->yrebin-((float)naxes[0])/((float)mc->yrebin) !=0)
    newy=newy+1;
  if ((mc->layresponse[r-1]=(float*)malloc(mc->nbetawav*newy*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate xdsp response!\n");exit(1);
  }
  for (ii=0;ii<mc->nbetawav;ii++) {
    for (jj=0;jj<mc->npsi;jj++) {
      for (kk=0;kk<newy;kk++) {
/*  	if (kk!=newy-1) { */
/*        *(mc->yresponse[r-1]+newy*ii+newbeta*newy*jj+kk)= */
/*  	*(tempptr+mc->nxdsp*ii*mc->betarebin+mc->nxdsp*mc->nbeta*jj+(kk+1)*mc->yrebin);  */
/*  	} else { */
/*        *(mc->yresponse[r-1]+newy*ii+newbeta*newy*jj+kk)= */
/*  	*(tempptr+mc->nxdsp*ii*mc->betarebin+mc->nxdsp*mc->nbeta*jj+mc->nxdsp-1); */
/*  	} */
     *(mc->layresponse[r-1]+newy*ii+mc->nbetawav*newy*jj+kk)=
	*(tempptr+mc->nxdsp*ii+mc->nxdsp*mc->nbetawav*jj+(kk)*mc->yrebin); 

       
      }
    }
  }
  mc->nxdsp=newy;
  free(tempptr);
  free(charptr);
  /* end rebin xdsp response */
  } else {
    mc->layresponse[r-1]=tempptr;
  }

  /* add effective areas */
/*    printf("Warning: dividing sa scattering by a factor of two\n"); */
/*    mc->saea[r-1]=mc->saea[r-1]/2.; */
/*    printf("Warning: using the same cross dispersion for sa and la\n"); */
  mc->ea[r-1]=mc->saea[r-1]+mc->laea[r-1];
  mc->largefraction[r-1]=mc->laea[r-1]/(mc->saea[r-1]+mc->laea[r-1]);
  fprintf(stderr,"Peak LA area: %f ; Peak SA area %f\n",mc->laea[r-1],mc->saea[r-1]);

  /* pulseheight response */
   sprintf(tempstring,"%s/rgs%d_response.fit+5",getenv("RESPONSE_DIR"),r);
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,3,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"WAV_REF",&mc->phwavref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"WAV_WID",&mc->phwavwid,charptr,&status))
    goto badfile;
  mc->nph=naxes[0];
  mc->nphwav=naxes[1];
  mc->nccd=naxes[2];
  if (fits_read_key(fptr,TFLOAT,"SCALE",&tempf,charptr,&status))
    goto badfile;
 mc->ea[r-1]=mc->ea[r-1]*tempf;
 mc->phea[r-1]=tempf;
  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate ph response\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1]*naxes[2],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;

   if (fits_close_file(fptr,&status))
    goto badfile;
 

 if (mc->phrebin != 1) {
  /* rebin ph response */
  newph=naxes[0]/mc->phrebin;
  if (naxes[0]/mc->phrebin-((float)naxes[0])/((float)mc->phrebin) !=0)
    newph=newph+1;

  if ((mc->phresponse[r-1]=(float*)malloc(newph*naxes[1]*naxes[2]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate ph response!\n");exit(1);
  }
  for (ii=0;ii<mc->nphwav;ii++) {
    for (jj=0;jj<mc->nccd;jj++) {
      for (kk=0;kk<newph;kk++) {
/*  	if (kk!=newph-1) { */
/*        *(mc->phresponse[r-1]+newph*ii+newph*mc->nphwav*jj+kk)= */
/*  	*(tempptr+mc->nph*ii+mc->nph*jj*mc->nphwav+(kk+1)*mc->phrebin);  */
/*        } else { */
/*        *(mc->phresponse[r-1]+newph*ii+newph*mc->nphwav*jj+kk)= */
/*  	*(tempptr+mc->nph*ii+mc->nph*jj*mc->nphwav+mc->nph-1);  */
/*        } */
      *(mc->phresponse[r-1]+newph*ii+newph*mc->nphwav*jj+kk)=
	*(tempptr+mc->nph*ii+mc->nph*jj*mc->nphwav+(kk)*mc->phrebin); 


      }
    }
}
  mc->nph=newph;
  free(tempptr);
  free(charptr);
  /* end rebin ph response */
 } else {
   mc->phresponse[r-1]=tempptr;
 }

 }
   goto goodfile;
 badfile: ;
   fprintf(stderr,"Error reading response.\n");
 goodfile: ;


  /*make response grids*/

   mc->xdspwid=mc->xdspwid*mc->yrebin;
   mc->betawid=mc->betawid*mc->betarebin;

 mc->ys=(float*)malloc(sizeof(float)*mc->nxdsp);
  for (i=0;i<mc->nxdsp;i++) *(mc->ys+i)=
			  mc->xdspref+mc->xdspwid*
			   ((float)i);
 mc->lambdagrid_beta=(float*)malloc(sizeof(float)*mc->nbetawav);
  for (i=0;i<mc->nbetawav;i++) *(mc->lambdagrid_beta+i)=
			  mc->betawavref+mc->betawavwid*
			   ((float)i);
 mc->lambdagrid_ph=(float*)malloc(sizeof(float)*mc->nphwav);
  for (i=0;i<mc->nphwav;i++) *(mc->lambdagrid_ph+i)=
			  mc->phwavref+mc->phwavwid*
			   ((float)i);
 mc->phigrid=(float*)malloc(sizeof(float)*mc->nphi);
  for (i=0;i<mc->nphi;i++) {*(mc->phigrid+i)=
			  mc->phiref+mc->phiwid*
			   ((float)i);}
 mc->betas=(float*)malloc(sizeof(float)*mc->nbeta);
  for (i=0;i<mc->nbeta;i++) *(mc->betas+i)=
			  mc->betaref+((float)i)*
			  mc->betawid;

 mc->psigrid=(float*)malloc(sizeof(float)*mc->npsi);
 /* note minus sign because of SAS convention */
  for (i=0;i<mc->npsi;i++) *(mc->psigrid+i)=
			  -(mc->psiref+mc->psiwid*((float)i));
  mc->phs=(float*)malloc(sizeof(float)*mc->nph);
  *(mc->phs+0)=(float)LONG_MAX;
  for (i=1;i<mc->nph;i++) *(mc->phs+i)=
			  0.+HC/((float)i)*1000./mc->phrebin;
 

  mc->mincutphi=mc->phiref-60*ARCSEC;
  mc->maxcutphi=mc->phiref+(mc->nphi-1)*mc->phiwid-60*ARCSEC;
  mc->mincutpsi=mc->psiref+80*ARCSEC;
  mc->maxcutpsi=mc->psiref+(mc->npsi-1)*mc->psiwid+80*ARCSEC;
  mc->minphi=-60*ARCSEC-30.0*60.*ARCSEC;
  mc->maxphi=-60*ARCSEC+30.0*60.*ARCSEC;
  mc->minpsi=80*ARCSEC-30.0*60.*ARCSEC;
  mc->maxpsi=80*ARCSEC+30.0*60.*ARCSEC;
  mc->energycutlow=0.;
  mc->energycuthigh=1000.;
  mc->wavecutlow=0.;
  mc->wavecuthigh=1000.;
  mc->phicutlow=mc->mincutphi*2;
  mc->phicuthigh=mc->maxcutphi*2;
  mc->psicutlow=mc->mincutpsi*2;
  mc->psicuthigh=mc->maxcutpsi*2;
  mc->rphicutlow[0]=mc->mincutphi*2;
  mc->rphicuthigh[0]=mc->maxcutphi*2;
  mc->rpsicutlow[0]=mc->mincutpsi*2;
  mc->rpsicuthigh[0]=mc->maxcutpsi*2;
  mc->rphicutlow[1]=mc->mincutphi*2;
  mc->rphicuthigh[1]=mc->maxcutphi*2;
  mc->rpsicutlow[1]=mc->mincutpsi*2;
  mc->rpsicuthigh[1]=mc->maxcutpsi*2;

  mc->bananawidth=0.;
  mc->cutb=0;
  mc->cutp=0;
  mc->cutban=0;
  mc->secondorder=0;
  mc->firstorder=1;
  mc->cuty=0;
  mc->maxtime=0;
  mc->betashift[0]=0.;
  mc->betashift[1]=0.;
  mc->yshift[0]=0.;
  mc->yshift[1]=0.;


  if ((mc->expo[0]=(float*)malloc((mc->nbeta)*(mc->nxdsp)*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate exposure map\n");exit(1);
  }
  if ((mc->expo[1]=(float*)malloc((mc->nbeta)*(mc->nxdsp)*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate exposure map\n");exit(1);
  }

  for (i=0;i<mc->nbeta;i++) {
    for (k=0;k<mc->nxdsp;k++) {
  *(mc->expo[0]+i+mc->nbeta*k)=1.0;
  *(mc->expo[1]+i+mc->nbeta*k)=1.0;
    }
  }
  mc->timergs[0]=0.;
  mc->timergs[1]=0.;
  if (mc->ea[0]>mc->ea[1]) {
    mc->maxea=mc->ea[0];
    mc->smallrgs=2;
    mc->smallrgsfactor=mc->ea[1]/mc->ea[0];
  } else {
    mc->maxea=mc->ea[1];
    mc->smallrgs=1;
    mc->smallrgsfactor=mc->ea[0]/mc->ea[1];    
  }
  mc->boresight=1;
  mc->phperev=1.0/mc->phrebin;
  mc->mincutwave=mc->betawavref;
  mc->maxcutwave=mc->betawavref+(mc->betawavwid)*(mc->nbetawav-1);
  mc->minwave=HC/12.0;
  mc->maxwave=HC/0.1;

  mc->oldxdsp=0;

}

read_expo_file_sas(filename,mc) 
     char *filename;
     mc_struct *mc;
{
  fitsfile *fptr;
  char header[2880],*pos;
  int bitpix,i,j,nfound,anynull;
  float nullval;
  long naxes[2];
  int status; 
  char *charptr;
  float bref, xref;
  int boff, xoff;
  float bfoff, xfoff; float max;
  float *tempptr;
  float temp;
char temps2[4096];
char temps1[4096];
  float bwid,xwid;
  int r;
int ii,jj;
float sum,counter;
char tempstring[4096]; 
char *ffptr; 
float crval[2];
float cdelt[2];

  status=0; 
  charptr=(char*)malloc(4096*sizeof(char));
  sprintf(tempstring,"%s+0",filename);
  ffptr=tempstring;
 if (fits_open_file(&fptr,ffptr,READONLY,&status)) goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"BETA_REF",&bref,charptr,&status)) {

    status=0;
    if (fits_close_file(fptr,&status))
    goto badfile;
 if (fits_open_file(&fptr,ffptr,READONLY,&status)) {
goto badfile;
 }
 if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;

    if (fits_read_keys_flt(fptr,"CRVAL",1,2,crval,&nfound,&status)) {
      printf("error1\n");
      goto badfile;
    }
    bref=crval[0];
    xref=crval[1];
    if (fits_read_keys_flt(fptr,"CDELT",1,2,cdelt,&nfound,&status)) {
      printf("error2\n");
      goto badfile;
    }
    bwid=cdelt[0];
    xwid=cdelt[1];
    goto donewithnew;
  }

  if (fits_read_key(fptr,TFLOAT,"XDSP_REF",&xref,charptr,&status)) 
      goto badfile;
 
  if (fits_read_key(fptr,TFLOAT,"BETA_WID",&bwid,charptr,&status)) 
      goto badfile;
  if (fits_read_key(fptr,TFLOAT,"XDSP_WID",&xwid,charptr,&status)) 
      goto badfile;

 donewithnew:;
   if (fits_read_key(fptr,TSTRING,"INSTRUME",temps1,temps2,&status))
    goto badfile;
   charptr=temps1;
   r=-1;
 if (strcmp(charptr,"RGS1")==0) r=0;
 if (strcmp(charptr,"RGS2")==0) r=1;
if (r==-1) goto badfile;
  if (fits_read_key(fptr,TFLOAT,"T_BETA_N",&mc->tbetan[r],charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"T_ORIG_N",&mc->torign[r],charptr,&status))
    goto badfile;

 fprintf(stderr,"Reading exposure map for rgs %d.\n",r+1);
  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate exposure map\n");exit(1);
  }

  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;

  if (mc->timergs[r]==0.) {
  for (i=0;i<mc->nbeta;i++) {
    for (j=0;j<mc->nxdsp;j++) {
      *(mc->expo[r]+i+mc->nbeta*j)=0.0;
    }
  }
  }
  if (mc->maxtime!=0.) {
  for (i=0;i<mc->nbeta;i++) {
    for (j=0;j<mc->nxdsp;j++) {
      *(mc->expo[r]+i+mc->nbeta*j)=
	*(mc->expo[r]+i+mc->nbeta*j)*mc->maxtime;
    }
    }
  }

  max=0;
  for (i=0;i<mc->nbeta;i++) {
    for (j=0;j<mc->nxdsp;j++) {
      sum=0; counter=0;
for (ii=0;ii<mc->betarebin;ii++) {
for (jj=0;jj<mc->yrebin;jj++) {

/* average over bins */
if (i*mc->betarebin+ii<naxes[0] && (j*mc->yrebin+jj)<naxes[1]) {
   sum+=*(tempptr+i*mc->betarebin+ii+naxes[0]*(j*mc->yrebin+jj));
   counter=counter+1;
}
}}
sum=sum/counter;

      *(mc->expo[r]+i+mc->nbeta*j)+=MAX(sum,0.);
      if (*(mc->expo[r]+i+mc->nbeta*j)>max) max=*(mc->expo[r]+i+mc->nbeta*j);
    }
  }
  mc->timergs[r]=max;

  if (mc->timergs[r]>mc->maxtime) {
  if (r==0) {
  for (i=0;i<mc->nbeta;i++) {
    for (j=0;j<mc->nxdsp;j++) {
      *(mc->expo[1]+i+mc->nbeta*j)=*(mc->expo[1]+i+mc->nbeta*j)/mc->timergs[r]*mc->maxtime;  
    }
  }
  }
  if (r==1) {
  for (i=0;i<mc->nbeta;i++) {
    for (j=0;j<mc->nxdsp;j++) {
      *(mc->expo[0]+i+mc->nbeta*j)=*(mc->expo[0]+i+mc->nbeta*j)/mc->timergs[r]*mc->maxtime;  
    }
  }
  }
  mc->maxtime=mc->timergs[r];
  }

  for (i=0;i<mc->nbeta;i++) {
    for (j=0;j<mc->nxdsp;j++) {
      *(mc->expo[r]+i+mc->nbeta*j)=*(mc->expo[r]+i+mc->nbeta*j)/mc->maxtime;   
    }
  }
  free(tempptr);
/*    free(charptr); */
  fprintf(stderr,"Total Exposure: %f\n",mc->maxtime);
  return;
 badfile: ;
  fprintf(stderr,"Could not read file.\n");
/*    free(tempptr); */
/*    free(charptr); */
}




