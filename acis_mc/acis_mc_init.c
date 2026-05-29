#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <fitsio.h>
#include <math.h>
#include "../model_fit/model_fit.h"

extern EMap_Bilinear_Interp_Type MNC_Bilinear_Interp;

int init_montecarlo_acis(mc,mode)
     mc_struct *mc; mode_struct *mode;
{
  int i, j, k, m ,n, ccd;
  char tempstring[4096], kw[32], tempchar[2]; 
  fitsfile *fptr;
  int status=0, nfound, anynull; long naxes[3]; float nullval; 
  float *tempptr;
  double mnc_ll[3], mnc_lr[3], mnc_ul[3], mnc_ur[3];
  double x_0=1.0, y_0=1.0, dx=8096.0, dy=8096.0;
  float minphi, maxphi, minpsi, maxpsi;
  int psf_index, rr, closestpsflambda;
  float *pcumdist, pick=0.95, lambda=2.0, dphi[4], dpsi[4], rs[4], maxqe;
  double theta, mnc[3], len;
  int offset1, offset2, *tempptri;
  double obstime=0;
  int acisdet[10], nrmf, NREG, cti=1;

  if (getenv("XMCDIR")==NULL) {
    fprintf(stderr,"Need to set up the environment variable:  XMCDIR\n");
    exit(1);
  }
  if (getenv("MAXPHOTONS")==NULL) {
    fprintf(stderr,"Need to set up the environment variable: MAXPHOTONS\n");
    exit(1);
  }
  if (getenv("ACISNREG")==NULL) {
    fprintf(stderr,"Need to set up the environment variable: ACISNREG\n");
    exit(1);
  }
 
  mc->maxphotons=(unsigned long)atol(getenv("MAXPHOTONS"));
  NREG=atoi(getenv("ACISNREG"));
 
  fprintf(stderr,"Reading Mirror Efficiency.\n");
  /* MIRROR EFFICIENCY FILE*/
  sprintf(tempstring,"%s/efarea_hrma.fits+0",getenv("XMCDATADIR2"));
  if (fits_open_file(&fptr,tempstring,READONLY,&status)) { 
    printf("bad %d %s\n",status, tempstring);
    goto badfile;
  }
  if (fits_read_keys_lng(fptr,"NAXIS",1,1,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdaarearef,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdaareawid,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"PEAK",&mc->peakfrac[0],NULL,&status))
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


  fprintf(stderr,"Reading Vignetting.\n");
  /* VIGNETTING */
  sprintf(tempstring,"%s/vig_hrma.fits+0",getenv("XMCDATADIR2"));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status)) goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdavigref,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdavigwid,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RREF",&mc->rvigref,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RWID",&mc->rvigwid,NULL,&status))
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

 
  fprintf(stderr,"Reading PSF.\n");
  /* PSF */
  sprintf(tempstring,"%s/ee_hrma.fits+0",getenv("XMCDATADIR2"));
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
    goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdapsfref,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdapsfwid,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TINT,"NE",&mc->npsfwav,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RREF",&mc->rpsfref,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"RWID",&mc->rpsfwid,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"OFFRREF",&mc->offr_psfref,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TFLOAT,"OFFRWID",&mc->offr_psfwid,NULL,&status))
    goto badfile;
  if (fits_read_key(fptr,TINT,"NOFFR",&mc->noffr_psf,NULL,&status))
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
  mc->nrs_psf=naxes[0];


  sprintf(tempstring,"%s+0",mode->acisdetfile);
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
      goto badfile;
  fprintf(stderr,"Reading detector map for CHANDRA-ACIS.\n");
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;
  if (fits_read_key(fptr,TDOUBLE,"TSTART",&obstime,NULL,&status)) {
    fprintf(stderr,"No TSTART keyword\n");
    goto badfile;
  }
  if (fits_read_key(fptr,TINT,"CTI",&cti,NULL,&status)) {
    fprintf(stderr,"No CTI keyword\n");
    goto badfile;
  }
  if (fits_read_key(fptr,TSTRING,"DETNAM",tempstring,NULL,&status)) {
     fprintf(stderr,"No DETNAM keyword\n");
     goto badfile;
  } else {
   for (i=0;i<=9;i++) acisdet[i]=0;
   for (i=0;i<(int)strlen(tempstring);i++) {
     sprintf(tempchar,"%c",tempstring[i]);
     acisdet[atoi(tempchar)]=1;
   }
  }
  printf("tstart: %g ccd:%s cti: %d\n",obstime, tempstring,cti);
  if ((tempptri=(int*)malloc(naxes[0]*naxes[1]*sizeof(int)))==NULL)  {
    fprintf(stderr,"can't allocate detector map\n");exit(1);
  }
  if (fits_read_img(fptr,TINT,1,naxes[0]*naxes[1],&nullval,
                    tempptri,&anynull,&status))
    goto badfile;


  sprintf (kw, "MINPHI");
  if (0 != fits_read_key (fptr, TFLOAT, kw, &minphi, NULL, &status))
    goto badfile;
  sprintf (kw, "MAXPHI");
  if (0 != fits_read_key (fptr, TFLOAT, kw, &maxphi, NULL, &status))
    goto badfile;
  sprintf (kw, "MINPSI");
  if (0 != fits_read_key (fptr, TFLOAT, kw, &minpsi, NULL, &status))
    goto badfile;
  sprintf (kw, "MAXPSI");
  if (0 != fits_read_key (fptr, TFLOAT, kw, &maxpsi, NULL, &status))
    goto badfile;

  mc->nbeta=(int)floor((maxphi-minphi)/ARCSEC+0.5);
  mc->nxdsp=(int)floor((maxpsi-minpsi)/ARCSEC+0.5);
  mc->betaref=floor(-minphi/ARCSEC+0.5);
  mc->xdspref=floor(-minpsi/ARCSEC+0.5);
  printf("nbeta:%4ld nxdsp:%4ld betaref:%4.0f xdspref:%4.0f\n",mc->nbeta,mc->nxdsp,mc->betaref,mc->xdspref);

  if ((mc->acisdetmap=(int*)malloc((mc->nbeta)*(mc->nxdsp)*sizeof(int)))==NULL)  {
    fprintf(stderr,"can't allocate detector map\n");exit(1);
  }
  offset1=(int)(mc->betaref-naxes[0]/2.0);
  offset2=(int)(mc->xdspref-naxes[1]/2.0);
  for (i=0;i<mc->nbeta;i++) {
    for (j=0;j<mc->nxdsp;j++) {
      *(mc->acisdetmap+(i)+mc->nbeta*(j))=*(tempptri+i-offset1+naxes[0]*(j-offset2));
    }
  }
  free(tempptri);

  for (i=1;i<=3;i++) {
        sprintf (kw, "MNC_LL%d", i);
        if (0 != fits_read_key (fptr, TDOUBLE, kw, &mnc_ll[i-1], NULL, &status))
          goto badfile;
        sprintf (kw, "MNC_LR%d", i);
        if (0 != fits_read_key (fptr, TDOUBLE, kw, &mnc_lr[i-1], NULL, &status))
          goto badfile;
        sprintf (kw, "MNC_UL%d", i);
        if (0 != fits_read_key (fptr, TDOUBLE, kw, &mnc_ul[i-1], NULL, &status))
          goto badfile;
        sprintf (kw, "MNC_UR%d", i);
        if (0 != fits_read_key (fptr, TDOUBLE, kw, &mnc_ur[i-1], NULL, &status))
          goto badfile;
  }
  if (fits_close_file(fptr,&status))
    goto badfile;

  x_0=(x_0-4096.5)/RAD2DETPX;
  y_0=(y_0-4096.5)/RAD2DETPX;
  dx/=RAD2DETPX;
  dy/=RAD2DETPX;
  (void) emap_bilinear_init (&MNC_Bilinear_Interp,x_0, y_0, dx, dy,
                               3,mnc_ll, mnc_lr, mnc_ul, mnc_ur);



  fprintf(stderr,"Reading Pulseheight Redistribution+QE File.\n");
  /* PH REDISTRIBUTION FILES */
  n=0;
  m=0;
  for (ccd=0;ccd<10;ccd++) if (acisdet[ccd]) m++;
  nrmf=NREG*m;
  if ((mc->phresponse=(float **) malloc(nrmf*sizeof(float*)))==NULL) {
   fprintf(stderr,"can't allocate ph response!\n");exit(1);
  }
  if ((mc->acisqe=(float **) malloc(nrmf*sizeof(float*)))==NULL) {
   fprintf(stderr,"can't allocate acisqe!\n");exit(1);
  }


  m=0;
  maxqe=0.0;
  for (ccd=0;ccd<10;ccd++) { 
   if (acisdet[ccd]) {
     double *abs_time;
     float *abs, *qe, qe0=0.0;
     int ntime, t0, colnum;
     int naxis[3];
     long felem;
     double frac1=1.0, frac2=0.0;
    
     mc->acisdetnum[ccd]=m;
 
     /* ACIS CONTAMINATION */
     sprintf(tempstring,"%s/CONTAM/abs_c%d_time.fits+0",getenv("XMCDATADIR2"),ccd);
     fprintf(stderr,"Reading %s.\n",tempstring);
     if (fits_open_file(&fptr,tempstring,READONLY,&status))
       goto badfile;
     if (fits_read_key(fptr,TINT,"NAXIS1",&ntime,NULL,&status))
       goto badfile;
     if ((abs_time=(double*)malloc(ntime*sizeof(double)))==NULL) exit(1);
     if (fits_read_img(fptr,TDOUBLE,1,ntime,&nullval,abs_time,&anynull,&status))
       goto badfile;
     if (fits_close_file(fptr,&status))
       goto badfile;

     findd(abs_time,ntime,obstime,&t0);
     if (t0<ntime-1) {
       frac2=(obstime-abs_time[t0])/(abs_time[t0+1]-abs_time[t0]);
       frac1=1.0-frac2;
     }
     free(abs_time);
     
     for (k=1;k<=NREG;k++) { //loop ACIS regions
       float *rmf;
       if (cti==1) sprintf(tempstring,"%s/RMF/RMF_c%d_%d.fits+0",getenv("XMCDATADIR2"),ccd,k);
       else sprintf(tempstring,"%s/RMF_nocti/RMF_c%d_%d.fits+0",getenv("XMCDATADIR2"),ccd,k);
       fprintf(stderr,"Reading %s.\n",tempstring);
       if (fits_open_file(&fptr,tempstring,READONLY,&status))
         goto badfile;
       if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
         goto badfile;
       if (fits_read_key(fptr,TFLOAT,"EREF",&mc->lambdaphref,NULL,&status))
       goto badfile;
       if (fits_read_key(fptr,TFLOAT,"EWID",&mc->lambdaphwid,NULL,&status))
         goto badfile;
       if ((rmf=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL) {
         fprintf(stderr,"can't allocate ph response!\n");exit(1);
       }
       if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,rmf,&anynull,&status))
         goto badfile;
       if (fits_close_file(fptr,&status))
         goto badfile;
       mc->phresponse[n]=rmf;
       mc->nphwav=naxes[1];
       mc->nph=naxes[0];


       sprintf(tempstring,"%s/CONTAM/abs_c%d_%d.fits+1",getenv("XMCDATADIR2"),ccd,k);
       //fprintf(stderr,"Reading %s.\n",tempstring);
       if (fits_open_file(&fptr,tempstring,READONLY,&status))
         goto badfile;
       if (fits_get_colnum(fptr,0,"ACISABS", &colnum, &status))
         goto badfile;
       if (fits_read_tdim(fptr,colnum,2,naxis,naxes,&status))
         goto badfile;
       if ((abs=(float*)malloc(mc->nareawav*sizeof(float)))==NULL) exit(1);
       felem=(long)mc->nareawav*t0+1;
       if (fits_read_col(fptr,TFLOAT,colnum,1,felem,mc->nareawav,NULL,abs,&anynull,&status))
         goto badfile;
       if (t0<ntime-1) {
         float *abs2;
         felem+=mc->nareawav;
         if ((abs2=(float*)malloc(mc->nareawav*sizeof(float)))==NULL) exit(1);
         if (fits_read_col(fptr,TFLOAT,colnum,1,felem,mc->nareawav,NULL,abs2,&anynull,&status))
           goto badfile;
         for (i=0;i<mc->nareawav;i++) abs[i]=frac1*abs[i]+frac2*abs2[i];
         free(abs2);   
       }
       if (fits_close_file(fptr,&status))
         goto badfile;
       
       sprintf(tempstring,"%s/QE/QE_c%d_%d.fits+0",getenv("XMCDATADIR2"),ccd,k);
       //fprintf(stderr,"Reading %s.\n",tempstring);
       if (fits_open_file(&fptr,tempstring,READONLY,&status))
         goto badfile;
       if ((qe=(float*)malloc(mc->nareawav*sizeof(float)))==NULL) exit(1);
       if (fits_read_img(fptr,TFLOAT,1,mc->nareawav,&nullval,qe,&anynull,&status))
         goto badfile;
       if (fits_read_key(fptr,TFLOAT,"PEAK",&qe0,NULL,&status))
         goto badfile;
       if (fits_close_file(fptr,&status))
         goto badfile;
       if (qe0>maxqe) maxqe=qe0;
       for (i=0;i<mc->nareawav;i++) qe[i]=qe[i]*abs[i];
       free(abs);
       mc->acisqe[n]=qe;
       n++;
     }
     m++;
   } else mc->acisdetnum[ccd]=-1;
  }
  for (k=0;k<nrmf;k++) {  
    for (i=0;i<mc->nareawav;i++) {
     *(mc->acisqe[k]+i)=*(mc->acisqe[k]+i)/maxqe;
    }
  }

  mc->maxea=mc->peakfrac[0]*maxqe;
  mc->peakfrac[0]=1.0;
  printf("Total Effective Area: %f\n",mc->maxea);
  printf("Max QE: %f\n",maxqe);
  mc->boresight=-1;

  
  /* make grids */
  mc->lambdagrid_ph=(float*)malloc(sizeof(float)*mc->nphwav);
  for (i=0;i<mc->nphwav;i++) *(mc->lambdagrid_ph+i)=
                          mc->lambdaphref+mc->lambdaphwid*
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


  dphi[0]=minphi; dpsi[0]=minpsi; 
  dphi[1]=maxphi; dpsi[1]=minpsi; 
  dphi[2]=maxphi; dpsi[2]=maxpsi; 
  dphi[3]=minphi; dpsi[3]=maxpsi; 
  for (i=0;i<4;i++) {
    (void) emap_bilinear_interp (&MNC_Bilinear_Interp, dphi[i], dpsi[i], mnc);
    len = sqrt(mnc[0]*mnc[0] + mnc[1]*mnc[1] + mnc[2]*mnc[2]);
    mnc[0] /= len;
    if ( mnc[0]<0 ) mnc[0]=-mnc[0];
    theta=acos(mnc[0])*180.0*60.0/M_PI;
    findc(mc->lambdagrid_psf,mc->npsfwav,lambda,&closestpsflambda);
    findc(mc->offrgrid_psf,mc->noffr_psf,theta,&rr);
    pcumdist=mc->psfresponse[0]+(closestpsflambda+rr*mc->npsfwav)*mc->nrs_psf;
    findc(pcumdist,mc->nrs_psf,pick,&psf_index);
    rs[i]=*(mc->rgrid_psf+psf_index)*ARCSEC;  //in rad
    //printf("theta %f psf %f arcmin\n",theta,rs[i]/ARCSEC/60.0);
  }

  mc->phrebin=1.0;
  mc->phperev=1.0/mc->lambdaphwid;   // (keV)-1
  mc->mincutphi=minphi; //in rad 
  mc->maxcutphi=maxphi;
  mc->mincutpsi=minpsi; 
  mc->maxcutpsi=maxpsi;
  printf("phicut: %4.0f %4.0f   psicut: %4.0f %4.0f\n",mc->mincutphi/ARCSEC,mc->maxcutphi/ARCSEC,mc->mincutpsi/ARCSEC,mc->maxcutpsi/ARCSEC); 
  mc->mincutphi=(rs[0]>rs[3])?(minphi-rs[0]):(minphi-rs[3]); //in rad 
  mc->maxcutphi=(rs[1]>rs[2])?(maxphi+rs[1]):(maxphi+rs[2]);
  mc->mincutpsi=(rs[0]>rs[1])?(minpsi-rs[0]):(minpsi-rs[1]); 
  mc->maxcutpsi=(rs[2]>rs[3])?(maxpsi+rs[2]):(maxpsi+rs[3]);
  printf("phicut: %4.0f %4.0f   psicut: %4.0f %4.0f\n",mc->mincutphi/ARCSEC,mc->maxcutphi/ARCSEC,mc->mincutpsi/ARCSEC,mc->maxcutpsi/ARCSEC); 
#ifdef MPI
  mc->minphi=atof(getenv("MINPHI"))*ARCSEC; 
  mc->maxphi=atof(getenv("MAXPHI"))*ARCSEC; 
  mc->minpsi=atof(getenv("MINPSI"))*ARCSEC; 
  mc->maxpsi=atof(getenv("MAXPSI"))*ARCSEC; 
#endif
#ifndef MPI
  mc->minphi=mc->mincutphi; 
  mc->maxphi=mc->maxcutphi; 
  mc->minpsi=mc->mincutpsi; 
  mc->maxpsi=mc->maxcutpsi;
#endif
  if (mode->instrumentmode[0]==1) {  //ACIS-S
    mc->mincutwave=HC/8.5;  
    mc->maxcutwave=HC/0.25;
  } else {  //ACIS-I
    mc->mincutwave=HC/10.5;  
    mc->maxcutwave=HC/0.25;
  }
  mc->minwave=HC/10.5;
  mc->maxwave=HC/0.25;
  mc->firstorder=1;
  mc->secondorder=1;
  mc->zeroorder=1;
  mc->phicutlow=-M_PI+0*ARCSEC;
  mc->phicuthigh=M_PI+0*ARCSEC;
  mc->psicutlow=-M_PI+0*ARCSEC;
  mc->psicuthigh=M_PI+0*ARCSEC;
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
  mc->betarebin=1;
  mc->yrebin=1; 

  if ((mc->expo[0]=(float*)malloc((mc->nbeta)*(mc->nxdsp)*sizeof(float)))==NULL) {
    fprintf(stderr,"can't allocate exposure map\n");exit(1);
  }

  for (i=0;i<mc->nbeta;i++) {
    for (k=0;k<mc->nxdsp;k++) {
     *(mc->expo[0]+i+mc->nbeta*k)=1.0;
    }
  }
  mc->timergs[0]=0.;


  if (mode->instrumentmode[0]==1) mode->acisnline=9; else mode->acisnline=ACISNLINE;
  printf("min_e: %f max_e: %f nline: %d\n",HC/mc->maxcutwave,HC/mc->mincutwave,mode->acisnline); 

  return 0;
 badfile:;
  fprintf(stderr,"Error Reading File\n");
  return 1;
}


int read_expo_file_acis(filename,mc) 
     char *filename;
     mc_struct *mc;
{
  fitsfile *fptr;
  int i, j, r;
  int status=0, nfound, anynull; long naxes[2]; float nullval;
  float max;
  float *tempptr;
  float sum,counter;
  char tempstring[4096]; 
  int offset1, offset2;

  sprintf(tempstring,"%s+0",filename);
  if (fits_open_file(&fptr,tempstring,READONLY,&status))
      goto badfile;
  if (fits_read_keys_lng(fptr,"NAXIS",1,2,naxes,&nfound,&status))
    goto badfile;

  fprintf(stderr,"Reading exposure map for CHANDRA-ACIS.\n");
  if ((tempptr=(float*)malloc(naxes[0]*naxes[1]*sizeof(float)))==NULL)	{
    fprintf(stderr,"can't allocate exposure map\n");exit(1);
  }
  if (fits_read_img(fptr,TFLOAT,1,naxes[0]*naxes[1],&nullval,
		    tempptr,&anynull,&status)) 
    goto badfile;
  if (fits_close_file(fptr,&status))
    goto badfile;

  r=0;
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

  offset1=(int)(mc->betaref-naxes[0]/2.0);
  offset2=(int)(mc->xdspref-naxes[1]/2.0);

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
      *(mc->expo[r]+(i)+mc->nbeta*(j))+=MAX(sum,0.);
      if (*(mc->expo[r]+(i)+mc->nbeta*(j))>max) max=*(mc->expo[r]+(i)+mc->nbeta*(j));
    }
  }

  mc->timergs[r]=max; 
  mc->maxtime=mc->timergs[r];
  
  for (i=0;i<mc->nbeta;i++) {
    for (j=0;j<mc->nxdsp;j++) {
      *(mc->expo[r]+i+mc->nbeta*j)=*(mc->expo[r]+i+mc->nbeta*j)/mc->maxtime; 
    }
  }
  fprintf(stderr,"Total Exposure: %f\n",mc->maxtime);
 
  free(tempptr);

  return 0;

 badfile: ;
  fprintf(stderr,"Could not read file.\n");
 return 1;
}



