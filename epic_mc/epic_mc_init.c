#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <sys/time.h>
#include <fitsio.h>
#include <fitsio2.h>
#include "epic.h"
#include "../model_fit/model_fit.h"



init_montecarlo_epic(mc,mode)
     mc_struct *mc; mode_struct *mode;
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
    struct timeval tp;
  struct timezone tzp;
  time_t clock;
  int seed;
  float scale;
  char mosrevs[14][4]={"101","164","256","310","335","363","432","536","633","725","832","925","1021"};

  gettimeofday(&tp,&tzp);
  seed=-1*(long)tp.tv_usec;
  srand(seed);
  srand48(seed);  
  srandom(seed);


 if (getenv("XMCDIR")==NULL) {
   fprintf(stderr,"Need to set up the environment variable:  XMCDIR\n");
   exit(1);
 }
 if (getenv("MAXPHOTONS")==NULL) {
   fprintf(stderr,"Need to set up the environment variable: MAXPHOTONS\n");
   exit(1);
 }

 mc->maxphotons=(unsigned long)atol(getenv("MAXPHOTONS"));


 fprintf(stderr,"Reading Mirror Efficiency.\n");
 /* MIRROR EFFICIENCY FILE 1*/
    if (mode->instrumentmode[2]==0) sprintf(tempstring,"%s/FTxEFA_m1_thin1.fits+0",getenv("XMCDATADIR"));
    if (mode->instrumentmode[2]==1) sprintf(tempstring,"%s/FTxEFA_m1_thin2.fits+0",getenv("XMCDATADIR"));
    if (mode->instrumentmode[2]==2) sprintf(tempstring,"%s/FTxEFA_m1_medium.fits+0",getenv("XMCDATADIR"));
    if (mode->instrumentmode[2]==3) sprintf(tempstring,"%s/FTxEFA_m1_thick.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,1,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdaarearef,charptr,&status))
    goto badfile;
 if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdaareawid,charptr,&status))
    goto badfile;
 if (fits_read_key(fptr,TFLOAT,"PEAK",&mc->peakfrac[0],charptr,&status))
    goto badfile;
   if ((tempptr=(float*)malloc(naxes[0]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate mirror efficiency response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->mirrorarea[0]=tempptr;
  mc->nareawav=naxes[0];

 /* MIRROR EFFICIENCY FILE 2*/
    if (mode->instrumentmode[2]==0) sprintf(tempstring,"%s/FTxEFA_m2_thin1.fits+0",getenv("XMCDATADIR"));
    if (mode->instrumentmode[2]==1) sprintf(tempstring,"%s/FTxEFA_m2_thin2.fits+0",getenv("XMCDATADIR"));
    if (mode->instrumentmode[2]==2) sprintf(tempstring,"%s/FTxEFA_m2_medium.fits+0",getenv("XMCDATADIR"));
    if (mode->instrumentmode[2]==3) sprintf(tempstring,"%s/FTxEFA_m2_thick.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
   if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,1,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdaarearef,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdaareawid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"PEAK",&mc->peakfrac[1],charptr,&status))
    goto badfile;
  if ((tempptr=(float*)malloc(naxes[0]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate mirror efficiency response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->mirrorarea[1]=tempptr;
  mc->nareawav=naxes[0];
 /* MIRROR EFFICIENCY FILE 1*/
    if (mode->instrumentmode[2]==0) sprintf(tempstring,"%s/FTxEFA_pn_thin1.fits+0",getenv("XMCDATADIR"));
    if (mode->instrumentmode[2]==1) sprintf(tempstring,"%s/FTxEFA_pn_thin2.fits+0",getenv("XMCDATADIR"));
    if (mode->instrumentmode[2]==2) sprintf(tempstring,"%s/FTxEFA_pn_medium.fits+0",getenv("XMCDATADIR"));
    if (mode->instrumentmode[2]==3) sprintf(tempstring,"%s/FTxEFA_pn_thick.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,1,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdaarearef,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdaareawid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"PEAK",&mc->peakfrac[2],charptr,&status))
    goto badfile;
  if ((tempptr=(float*)malloc(naxes[0]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate mirror efficiency response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->mirrorarea[2]=tempptr;
  mc->nareawav=naxes[0];



  fprintf(stderr,"Reading Vignetting.\n");
  /* VIGNETTING FOR XRT 1*/
    sprintf(tempstring,"%s/vig_XRT1.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status)) goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdavigref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdavigwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RREF",&mc->rvigref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RWID",&mc->rvigwid,charptr,&status))
    goto badfile;

  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate vig response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->vigresponse[0]=tempptr;
  mc->nvigwav=naxes[1];
  mc->nrs_vig=naxes[0];
  free(charptr);

  /* VIGNETTING FOR XRT 2*/
    sprintf(tempstring,"%s/vig_XRT2.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status)) goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdavigref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdavigwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RREF",&mc->rvigref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RWID",&mc->rvigwid,charptr,&status))
    goto badfile;

  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate vig response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->vigresponse[1]=tempptr;
  mc->nvigwav=naxes[1];
  mc->nrs_vig=naxes[0];
  free(charptr);

  /* VIGNETTING FOR XRT 3*/
    sprintf(tempstring,"%s/vig_XRT3.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status)) goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdavigref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdavigwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RREF",&mc->rvigref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RWID",&mc->rvigwid,charptr,&status))
    goto badfile;

  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate vig response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->vigresponse[2]=tempptr;
  mc->nvigwav=naxes[1];
  mc->nrs_vig=naxes[0];
  free(charptr);

 
  fprintf(stderr,"Reading RGA vignetting.\n");
   sprintf(tempstring,"%s/rgavig_m1.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,1,naxes,&nfound,&status)) goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdargavigref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdargavigwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"SCALE",&scale,charptr,&status))
    goto badfile;
 
  if ((tempptr=(float*)malloc(naxes[0]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate vig response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->rgavigresponse[0]=tempptr;
  mc->nrgavigwav=naxes[0];
  free(charptr);
  mc->peakfrac[0]=mc->peakfrac[0]*scale;

   sprintf(tempstring,"%s/rgavig_m2.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,1,naxes,&nfound,&status)) goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdargavigref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdargavigwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"SCALE",&scale,charptr,&status))
    goto badfile;
  
  if ((tempptr=(float*)malloc(naxes[0]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate vig response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->rgavigresponse[1]=tempptr;
  mc->nrgavigwav=naxes[0];
 free(charptr);
  mc->peakfrac[1]=mc->peakfrac[1]*scale;

  fprintf(stderr,"Reading PSF.\n");
 /* PSF FILE 1*/


  //sprintf(tempstring,"%s/ee_XRT1.fits+0",getenv("XMCDATADIR"));
  sprintf(tempstring,"%s/XRT1_PSF_xycprobs.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdapsfref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdapsfwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TINT,"NE",&mc->npsfwav,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RREF",&mc->rpsfref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RWID",&mc->rpsfwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"OFFRREF",&mc->offr_psfref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"OFFRWID",&mc->offr_psfwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TINT,"NOFFR",&mc->noffr_psf,charptr,&status))
    goto badfile;  

  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate psf response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->psfresponse[0]=tempptr;
  //mc->npsfwav=naxes[1];
  mc->nrs_psf=naxes[0];
  fprintf(stderr,"NAXES[0] %ld \n", naxes[0]);
  fprintf(stderr,"NAXES[1] %ld \n", naxes[1]);

  fprintf(stderr,"npsfwav %i \n", mc->npsfwav);
  fprintf(stderr,"noffr_psf %i \n", mc->noffr_psf);


  free(charptr);
 


 /* PSF FILE 2*/
  /*    sprintf(tempstring,"%s/ee_XRT2.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdapsfref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdapsfwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RREF",&mc->rpsfref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RWID",&mc->rpsfwid,charptr,&status))
    goto badfile;

  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate psf response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->psfresponse[1]=tempptr;
  mc->npsfwav=naxes[1];
  mc->nrs_psf=naxes[0];
  free(charptr);*/
 
 /* PSF FILE 3*/
  /*
    sprintf(tempstring,"%s/ee_XRT3.fits+0",getenv("XMCDATADIR"));
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdapsfref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdapsfwid,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RREF",&mc->rpsfref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RWID",&mc->rpsfwid,charptr,&status))
    goto badfile;

  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate psf response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->psfresponse[2]=tempptr;
  mc->npsfwav=naxes[1];
  mc->nrs_psf=naxes[0];
  free(charptr); */


 
  fprintf(stderr,"Reading Pulseheight Redistribution+QE File.\n");
  if ((mc->phresponse=(float **) malloc((unsigned) NEPICPH*sizeof(float*)))==NULL) {
   fprintf(stderr,"can't allocate ph response!\n");exit(1);
  }
  /* MOS 1 PH REDISTRIBUTION FILES */
  
  for (k=0;k<3;k++) { //loop MOS regions

    sprintf(tempstring,"%s/QExRMF_M1_%s_%d.fits+0",getenv("XMCDATADIR"),mosrevs[mode->instrumentmode[0]],k);

    fprintf(stderr,"Reading %s.\n",tempstring);
    charptr=(char*)malloc(4096*sizeof(char));
    if (fits_open_file(&fptr,tempstring,READONLY,&status))
      goto badfile;
    if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
      goto badfile;
    if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdaphref,charptr,&status))
    goto badfile;
    if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdaphwid,charptr,&status))
      goto badfile;
    if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
      fprintf(stderr,"can't allocate ph response!\n");exit(1);
    }
    if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		      tempptr,&anynull,&status)) 
      goto badfile;
    if (fits_close_file(fptr,&status))
      goto badfile;
    mc->phresponse[k]=tempptr;
    mc->nphwav=naxes[1];
    mc->nph=naxes[0];
    free(charptr);
  }
  /* MOS 2 PH REDISTRIBUTION FILES */
  for (k=0;k<3;k++) { //loop MOS regions
    sprintf(tempstring,"%s/QExRMF_M2_%s_%d.fits+0",getenv("XMCDATADIR"),mosrevs[mode->instrumentmode[0]],k);

    fprintf(stderr,"Reading %s.\n",tempstring);
    charptr=(char*)malloc(4096*sizeof(char));
    if (fits_open_file(&fptr,tempstring,READONLY,&status))
      goto badfile;
    if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
      goto badfile;
    if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdaphref,charptr,&status))
      goto badfile;
    if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdaphwid,charptr,&status))
      goto badfile;
    if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
      fprintf(stderr,"can't allocate ph response!\n");exit(1);
    }
    if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		      tempptr,&anynull,&status)) 
      goto badfile;
    if (fits_close_file(fptr,&status))
      goto badfile;
    mc->phresponse[3+k]=tempptr;
    mc->nphwav=naxes[1];
    mc->nph=naxes[0];
    free(charptr);
  }
  /* PN PH REDISTRIBUTION FILE */
    for (k=0;k<10;k++) {
      if (mode->instrumentmode[1]==0) sprintf(tempstring,"%s/QExRMF_pn_ef_Y%d.fits+0",getenv("XMCDATADIR"),k);
      if (mode->instrumentmode[1]==1) sprintf(tempstring,"%s/QExRMF_pn_ff_Y%d.fits+0",getenv("XMCDATADIR"),k);
      fprintf(stderr,"Reading %s.\n",tempstring);
      charptr=(char*)malloc(4096*sizeof(char));
      if (fits_open_file(&fptr,tempstring,READONLY,&status))
	goto badfile;
      if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
	goto badfile;
      if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdaphref_pn,charptr,&status))
	goto badfile;
      if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdaphwid,charptr,&status))
	goto badfile;
      if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
	fprintf(stderr,"can't allocate ph response!\n");exit(1);
      }
      if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
			tempptr,&anynull,&status)) 
	goto badfile;
      if (fits_close_file(fptr,&status))
	goto badfile;
      mc->phresponse[6+k]=tempptr;
      fprintf(stderr,"no5 %e \n",*(tempptr+5));
      mc->nphwav=naxes[1];
      mc->nph=naxes[0];
      //fprintf(stderr,"phwid %f \n",mc->lambdaphwid);
      //fprintf(stderr,"phref_pn %f \n",mc->lambdaphref_pn);
      //fprintf(stderr,"nphwav %i \n",mc->nphwav);
      //fprintf(stderr,"nph %i \n",mc->nph);
      free(charptr);
    }



  mc->maxea=(mc->peakfrac[0]+mc->peakfrac[1]+mc->peakfrac[2]);
  mc->peakfrac[0]=mc->peakfrac[0]/mc->maxea;
  mc->peakfrac[1]=mc->peakfrac[0]+(mc->peakfrac[1])/mc->maxea;
  mc->peakfrac[2]=1.0;
  printf("Total Effective Area: %f\n",mc->maxea);

  /* make grids */
 mc->lambdagrid_ph=(float*)malloc(sizeof(float)*mc->nphwav);
  for (i=0;i<mc->nphwav;i++) *(mc->lambdagrid_ph+i)=
			  mc->lambdaphref+mc->lambdaphwid*
			   ((float)i);
 mc->lambdagrid_ph_pn=(float*)malloc(sizeof(float)*mc->nphwav);
  for (i=0;i<mc->nphwav;i++) *(mc->lambdagrid_ph_pn+i)=
			  mc->lambdaphref_pn+mc->lambdaphwid*
			   ((float)i);
  mc->lambdagrid_psf=(float*)malloc(sizeof(float)*mc->npsfwav);
  for (i=0;i<mc->npsfwav;i++) *(mc->lambdagrid_psf+i)=
			  mc->lambdapsfref+mc->lambdapsfwid*
			   ((float)i);
  mc->rgrid_psf=(float*)malloc(sizeof(float)*mc->nrs_psf);
  for (i=0;i<mc->nrs_psf;i++)  *(mc->rgrid_psf+i)=
			  mc->rpsfref+mc->rpsfwid*
			   ((float)i);
  mc->offrgrid_psf=(float*)malloc(sizeof(float)*mc->noffr_psf);
  for (i=0;i<mc->noffr_psf;i++)  *(mc->offrgrid_psf+i)=
			  mc->offr_psfref+mc->offr_psfwid*
			   ((float)i);
  mc->lambdagrid_area=(float*)malloc(sizeof(float)*mc->nareawav);
  for (i=0;i<mc->nareawav;i++) *(mc->lambdagrid_area+i)=
			  mc->lambdaarearef+mc->lambdaareawid*
			   ((float)i);
 
 mc->lambdagrid_vig=(float*)malloc(sizeof(float)*mc->nvigwav);
  for (i=0;i<mc->nvigwav;i++) *(mc->lambdagrid_vig+i)=
			  mc->lambdavigref+mc->lambdavigwid*
			   ((float)i);

 mc->rgrid_vig=(float*)malloc(sizeof(float)*mc->nrs_vig);
  for (i=0;i<mc->nrs_vig;i++) *(mc->rgrid_vig+i)=
			  mc->rvigref+mc->rvigwid*
			   ((float)i);

 mc->lambdagrid_rgavig=(float*)malloc(sizeof(float)*mc->nrgavigwav);
  for (i=0;i<mc->nrgavigwav;i++) *(mc->lambdagrid_rgavig+i)=
			  mc->lambdargavigref+mc->lambdargavigwid*
			   ((float)i);



 mc->phrebin=1.0;
 mc->phperev=1.0/mc->lambdaphwid;
 mc->maxcutphi=1000*ARCSEC-60*ARCSEC;
 mc->mincutphi=-1000*ARCSEC-60*ARCSEC;
 mc->maxcutpsi=1000*ARCSEC+80*ARCSEC;
 mc->mincutpsi=-1000*ARCSEC+80*ARCSEC;
  mc->minphi=-60*ARCSEC-30.0*60.*ARCSEC;
  mc->maxphi=-60*ARCSEC+30.0*60.*ARCSEC;
  mc->minpsi=80*ARCSEC-30.0*60.*ARCSEC;
  mc->maxpsi=80*ARCSEC+30.0*60.*ARCSEC;
 mc->mincutwave=HC/12.0;
 mc->maxcutwave=HC/0.1;
 mc->minwave=HC/12.0;
 mc->maxwave=HC/0.1;
 mc->firstorder=1;
 mc->secondorder=1;
 mc->zeroorder=1;
 mc->phicutlow=-M_PI-60*ARCSEC;
 mc->phicuthigh=M_PI-60*ARCSEC;
 mc->psicutlow=-M_PI+80*ARCSEC;
 mc->psicuthigh=M_PI+80*ARCSEC;
  mc->bananawidth=0.;
  mc->cutb=0;
  mc->cutp=0;
  mc->cutp_pn=0;
  mc->cutban=0;
  mc->acuty=0;
  mc->cuty=0;
  mc->acutb=0;
  mc->energycutlow=0.;
  mc->energycuthigh=1000.;
  mc->wavecutlow=0.;
  mc->wavecuthigh=1000.;
/*   mc->nbeta=400; */
/*   mc->nxdsp=400; */
  mc->nbeta=2000;
  mc->nxdsp=2000;

  if ((mc->expo[0]=(float*)malloc((mc->nbeta)*(mc->nxdsp)*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate exposure map\n");exit(1);
  }
  if ((mc->expo[1]=(float*)malloc((mc->nbeta)*(mc->nxdsp)*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate exposure map\n");exit(1);
  }
  if ((mc->expo[2]=(float*)malloc((mc->nbeta)*(mc->nxdsp)*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate exposure map\n");exit(1);
  }

  for (i=0;i<mc->nbeta;i++) {
    for (k=0;k<mc->nxdsp;k++) {
  *(mc->expo[0]+i+mc->nbeta*k)=1.0;
  *(mc->expo[1]+i+mc->nbeta*k)=1.0;
  *(mc->expo[2]+i+mc->nbeta*k)=1.0;
    }
  }
  mc->timergs[0]=0.;
  mc->timergs[1]=0.;
  mc->timergs[2]=0.;
 
  return(1);
 badfile:;
  fprintf(stderr,"Error Reading File\n");
}


read_expo_file_epic(filename,mc) 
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
 int offset1, offset2;

  status=0; 
  charptr=(char*)malloc(4096*sizeof(char));
  sprintf(tempstring,"%s+0",filename);
  ffptr=tempstring;
 if (fits_open_file(&fptr,ffptr,READONLY,&status)) goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;
 
 if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;

    if (fits_read_keys_flt(fptr,"CRVAL",1,2,crval,&nfound,&status)) {
      printf("error1\n");
      goto badfile;
    }

 donewithnew:;
   if (fits_read_key(fptr,TSTRING,"INSTRUME",temps1,temps2,&status))
    goto badfile;
   charptr=temps1;
   r=-1;
 if (strcmp(charptr,"EMOS1")==0) r=0;
 if (strcmp(charptr,"EMOS2")==0) r=1;
 if (strcmp(charptr,"EPN")==0) r=2;
if (r==-1) goto badfile;
 
 if (r==0) fprintf(stderr,"Reading exposure map for EPIC-MOS 1.\n");
 if (r==1) fprintf(stderr,"Reading exposure map for EPIC-MOS 2.\n");
 if (r==2) fprintf(stderr,"Reading exposure map for EPIC-PN.\n");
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

/*   offset1=(int)((crval[0]+2*20+20000)/20); */
/*   offset2=(int)((crval[1]+2*20+20000)/20); */
  

/*   max=0; */
/*   for (i=0;i<mc->nbeta;i++) { */
/*     for (j=0;j<mc->nxdsp;j++) { */
/*       sum=0; counter=0; */
/* for (ii=-2;ii<3;ii++) { */
/* for (jj=-2;jj<3;jj++) { */

/* if (i*5-offset1+ii<naxes[0] && (j*5-offset2+jj)<naxes[1] && */
/*     i*5-offset1+ii>=0 && (j*5-offset2+jj)>=0) { */
/*     sum+=*(tempptr+i*5-offset1+ii+naxes[0]*(j*5-offset2+jj)); */
/*    counter=counter+1; */
/*  } else { */
/*   counter=counter+1; */
/*  }  */
 
/*  } */
/*  } */
/* sum=sum/counter; */

/*  if (r==0) { */
/*    *(mc->expo[r]+(mc->nxdsp-1-j)+mc->nbeta*(i))+=MAX(sum,0.); */
/*    if (*(mc->expo[r]+(mc->nxdsp-1-j)+mc->nbeta*(i))>max) max=*(mc->expo[r]+(mc->nxdsp-1-j)+mc->nbeta*(i)); */
/*  } */
/*  if (r==1) { */
/*    *(mc->expo[r]+(i)+mc->nbeta*(j))+=MAX(sum,0.); */
/*    if (*(mc->expo[r]+(i)+mc->nbeta*(j))>max) max=*(mc->expo[r]+(i)+mc->nbeta*(j)); */
/*  } */
/*  if (r==2) { */
/*    *(mc->expo[r]+(mc->nbeta-i-1)+mc->nbeta*(mc->nxdsp-1-j))+=MAX(sum,0.); */
/*       if (*(mc->expo[r]+(mc->nbeta-1-i)+mc->nbeta*(mc->nxdsp-1-j))>max) max=*(mc->expo[r]+(mc->nbeta-1-i)+mc->nbeta*(mc->nxdsp-j-1)); */
/*  } */


/*     } */
/*   } */

  offset1=(int)((crval[0]+20000)/20);
  offset2=(int)((crval[1]+20000)/20);
  

  max=0;
  for (i=0;i<mc->nbeta;i++) {
    for (j=0;j<mc->nxdsp;j++) {
      sum=0; counter=0;
      
      
      if (i-offset1<naxes[0] && (j-offset2)<naxes[1] &&
	  i-offset1>=0 && (j-offset2)>=0) {
	sum+=*(tempptr+i-offset1+naxes[0]*(j-offset2));
	counter=counter+1;
      } else {
	counter=counter+1;
      } 
      
      
      sum=sum/counter;
      
      if (r==0) {
	*(mc->expo[r]+(mc->nxdsp-1-j)+mc->nbeta*(i))+=MAX(sum,0.);
	if (*(mc->expo[r]+(mc->nxdsp-1-j)+mc->nbeta*(i))>max) max=*(mc->expo[r]+(mc->nxdsp-1-j)+mc->nbeta*(i));
      }
      if (r==1) {
	*(mc->expo[r]+(i)+mc->nbeta*(j))+=MAX(sum,0.);
	if (*(mc->expo[r]+(i)+mc->nbeta*(j))>max) max=*(mc->expo[r]+(i)+mc->nbeta*(j));
      }
      if (r==2) {
	*(mc->expo[r]+(mc->nbeta-i-1)+mc->nbeta*(mc->nxdsp-1-j))+=MAX(sum,0.);
	if (*(mc->expo[r]+(mc->nbeta-1-i)+mc->nbeta*(mc->nxdsp-1-j))>max) max=*(mc->expo[r]+(mc->nbeta-1-i)+mc->nbeta*(mc->nxdsp-j-1));
      }
      
      
    }
  }





  mc->timergs[r]=max;

  if (mc->timergs[r]>mc->maxtime) {
    if (r==0) { //MOS1
      for (i=0;i<mc->nbeta;i++) {
	for (j=0;j<mc->nxdsp;j++) {
	  *(mc->expo[1]+i+mc->nbeta*j)=*(mc->expo[1]+i+mc->nbeta*j)/mc->timergs[r]*mc->maxtime;  
	  *(mc->expo[2]+i+mc->nbeta*j)=*(mc->expo[2]+i+mc->nbeta*j)/mc->timergs[r]*mc->maxtime;  
	}
      }
    }
    if (r==1) { //MOS2
      for (i=0;i<mc->nbeta;i++) {
	for (j=0;j<mc->nxdsp;j++) {
	  *(mc->expo[0]+i+mc->nbeta*j)=*(mc->expo[0]+i+mc->nbeta*j)/mc->timergs[r]*mc->maxtime;  
	  *(mc->expo[2]+i+mc->nbeta*j)=*(mc->expo[2]+i+mc->nbeta*j)/mc->timergs[r]*mc->maxtime;  
	}
      }
    }
    if (r==2) { //PN
      for (i=0;i<mc->nbeta;i++) {
	for (j=0;j<mc->nxdsp;j++) {
	  *(mc->expo[0]+i+mc->nbeta*j)=*(mc->expo[0]+i+mc->nbeta*j)/mc->timergs[r]*mc->maxtime;  
	  *(mc->expo[1]+i+mc->nbeta*j)=*(mc->expo[1]+i+mc->nbeta*j)/mc->timergs[r]*mc->maxtime;  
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



