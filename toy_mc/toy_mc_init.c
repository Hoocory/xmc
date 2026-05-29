#include "fitsio.h"
#include "fitsio2.h"
#include <sys/time.h>
#include "../model_fit/model_fit.h"
/* toy_mc_init */

init_montecarlo_toymc(mc) 
     mc_struct *mc;
{
  struct timeval tp;
  struct timezone tzp;
  time_t clock;
  int seed;

  /*Seed Random Number */
  gettimeofday(&tp,&tzp);
  seed=-1*(long)tp.tv_sec;
  srandom(seed);
    srand(seed); 

  /*allocate and fill the response tensors */
  
  read_response_toymc(mc);
  return;
}

read_response_toymc(mc)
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

   r=1;

   sprintf(tempstring,"%s/toy_mc/mos1_medium.fits+0",getenv("XMCDIR"));//,r);
   charptr=(char*)malloc(4096*sizeof(char));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"AREA",&mc->ea[0],charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->phwavref,charptr,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->phwavwid,charptr,&status))
    goto badfile;
  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate ph response!\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;
  mc->phresponse[0]=tempptr;
  mc->nphwav=naxes[1];
  mc->nph=naxes[0];
    free(charptr);

   goto goodfile;
 badfile: ;
   fprintf(stderr,"Error reading response.\n");
 goodfile: ;



 mc->lambdagrid_ph=(float*)malloc(sizeof(float)*mc->nphwav);
  for (i=0;i<mc->nphwav;i++) *(mc->lambdagrid_ph+i)=
			  mc->phwavref+mc->phwavwid*
			   ((float)i);
  mc->phs=(float*)malloc(sizeof(float)*mc->nph);
  *(mc->phs+0)=(float)LONG_MAX;
  for (i=1;i<mc->nph;i++) *(mc->phs+i)=
			  0.+HC/((float)i)*1000./mc->phrebin;

  mc->phrebin=15.0;
  mc->phperev=1.0;
 mc->maxea=100.;
 mc->maxphi=M_PI;
 mc->minphi=-M_PI;
 mc->maxpsi=M_PI;
 mc->minpsi=-M_PI;
 mc->minwave=HC/10.0;
 mc->maxwave=HC/0.1;
 mc->firstorder=1;
 mc->secondorder=1;
 mc->zeroorder=1;
 mc->phicutlow=-M_PI;
 mc->phicuthigh=M_PI;
 mc->psicutlow=-M_PI;
 mc->psicuthigh=M_PI;
  mc->bananawidth=0.;
  mc->cutb=0;
  mc->cutp=0;
  mc->cutban=0;
  mc->energycutlow=0.;
  mc->energycuthigh=1000.;
  mc->wavecutlow=0.;
  mc->wavecuthigh=1000.;

}
