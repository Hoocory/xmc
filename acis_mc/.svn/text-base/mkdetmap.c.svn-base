#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <fitsio.h>
#include "pixlib.h"
#include "stack.h"
#include "liberr.h"
#include "acis.h"

#define nbeta 2000
#define nxdsp 2000

/* get_asol_avgs is from ciao 4.2 dmclib.c */
int get_asol_avgs (char* asolfile, double *dsimy, double *dsimz, double *dsimtheta);

int main (int argc, char **argv)
{
    char tempstring[4096], tempchar[2], *detnam;
    fitsfile *fptr;
    long naxes[2];
    short m, ccd;
    int status=0, i, j;
    int pix;
    char detector[100];
    double sim[3];
    double dsimy = 0, dsimz = 0, dsimtheta = 0;
    double tel_rotate[3] = { 0.0, 0.0, 0.0 };
    double sim_displace[3] = { 0.0, 0.0, 0.0 };
    double sim_rotate[3] = { 0.0, 0.0, 0.0 };
    char geompar[]="geom";
    char asolfile[4096], infile[4096];     // DM input file specification, used to read header info 
    double fpc[2], mnc_ray[3];
    double chipmin=-14.5, chipmax=1039.5;
    short ccd_id = 1;
    double chip[2],lsi[3];
    short *detmap;
    short acisdet[10],acisdetnum[10];
    double mnc_ll[3], mnc_lr[3], mnc_ul[3], mnc_ur[3];
    double x_0=1.0, y_0=1.0, dx=8096.0, dy=8096.0;
    char kw[32];
    double minphi=4096.5, minpsi=4096.5, maxphi=4096.5, maxpsi=4096.5; 
    double obstime=0.0;
    int NREG, DX, DY, NX, NY, cti=1; 
 
    if (getenv("ACISNREG")==NULL || getenv("ACISDX")==NULL || getenv("ACISDY")==NULL) {
      fprintf(stderr,"Need to set up the environment variable: ACISNREG, ACISDX, ACISDY\n");
      exit(1);
    }
    if ( (pix = pix_init_pixlib("Chandra", geompar)) != PIX_GOOD ) {
      fprintf(stderr,"ERROR: Could not initialize pixlib\n");
      exit(1);
    }
    NREG=atoi(getenv("ACISNREG"));
    DX=atoi(getenv("ACISDX"));
    DY=atoi(getenv("ACISDY"));
    NX=1024/DX;
    NY=1024/DY;

    if ( argc < 3 ) {
      fprintf(stderr,"Usage ./mkdetmap infile asolfile detnum(opt) outfile(opt)\n");
      fprintf(stderr,"e.g.  ./mkdetmap evt2.fits asol.fits 01236 detnummap.fits\n");
      return -1;
    }
    strcpy(infile,argv[1]);
    strcpy(asolfile,argv[2]);

    sprintf(tempstring,"%s+1",infile);
    if (fits_open_file(&fptr,tempstring,READONLY,&status)) {
      fprintf(stderr,"Error Reading Infile\n");
      return -1;
    }
    if (fits_read_key(fptr,TDOUBLE,"TSTART",&obstime,NULL,&status)) {
      fprintf(stderr,"No TSTART keyword\n");
      return -1;
    }
    if (fits_read_key(fptr,TSTRING,"CTI_APP",tempstring,NULL,&status)) {
      fprintf(stderr,"No CTI_APP keyword\n");
      return -1;
    } else {
      if(strcmp(tempstring,"NNNNNNNNNN")==0) cti=0;
    }   

    if (fits_read_key(fptr,TSTRING,"DETNAM",tempstring,NULL,&status)) {
      fprintf(stderr,"No DETNAM keyword\n");
      return -1;
    }
    strcpy(detector,tempstring);
    printf("%s\n",detector);   
    if ( argc > 3 ) { 
      detnam=argv[3];
    } else {
      detnam=tempstring;
      detnam=strtok(detnam,"-");
      detnam=strtok(NULL,"-");
    }
    for (i=0;i<=9;i++) acisdet[i]=0;
    for (i=0;i<(int)strlen(detnam);i++) {
      sprintf(tempchar,"%c",detnam[i]);
      acisdet[atoi(tempchar)]=1;
    }
    m=0;
    for (ccd=0;ccd<10;ccd++) {
      if (acisdet[ccd]) {
         acisdetnum[ccd]=m;
         m++;
      } else acisdetnum[ccd]=-1;
     }


    if (fits_read_key(fptr,TDOUBLE,"SIM_X",&sim[0],NULL,&status)) {
      fprintf(stderr,"No SIM_X keyword\n");
      return -1;
    }
    if (fits_read_key(fptr,TDOUBLE,"SIM_Y",&sim[1],NULL,&status)) {
      fprintf(stderr,"No SIM_Y keyword\n");
      return -1;
    }
    if (fits_read_key(fptr,TDOUBLE,"SIM_Z",&sim[2],NULL,&status)) {
      fprintf(stderr,"No SIM_Z keyword\n");
      return -1;
    }
    if (fits_close_file(fptr,&status)) return -1;
    pix_set_detector(detector);
    pix_set_aimpoint_by_value(sim);

    get_asol_avgs(asolfile, &dsimy, &dsimz, &dsimtheta);
    sim_displace[1] -= dsimy;
    sim_displace[2] -= dsimz;
    sim_rotate[0]   += dsimtheta;
    pix_set_mirror( tel_rotate+1, sim_displace, sim_rotate);
    printf("Asol alignments: dy=%g\tdz=%g\tdtheta=%g\n",sim_displace[1], sim_displace[2], sim_rotate[0]);

    if ((detmap=(short*)malloc(nbeta*nxdsp*sizeof(short)))==NULL) {
     fprintf(stderr,"can't allocate detector map\n");exit(1);
    }

    for (i=0;i<nbeta;i++) {
    for (j=0;j<nxdsp;j++) {
      fpc[0]=(i-nbeta/2)/DETPX2AS+4096.5;  
      fpc[1]=(j-nxdsp/2)/DETPX2AS+4096.5;  
      (void) pix_fpc_to_mnc(fpc, mnc_ray);
      if (pix_fpc_to_chip(fpc, &ccd_id, chip)) {
        double mnc_zero[3] = { 0.0, 0.0, 0.0 };
        pix_ray_to_detector(mnc_zero, mnc_ray, &ccd_id, chip, lsi);
      }

      if (acisdetnum[ccd_id]<0 || chip[0]<chipmin || chip[1]<chipmin || chip[0]>chipmax || chip[1]>chipmax ) {
        detmap[i+nbeta*j]=-1;
      } else {  
        chip[0]-=0.5;
        chip[1]-=0.5;
        if (chip[0]>=1024) chip[0]=1023.5;
        if (chip[1]>=1024) chip[1]=1023.5;
        if (chip[0]<0) chip[0]=0.0;
        if (chip[1]<0) chip[1]=0.0;
        detmap[i+nbeta*j]=(short)acisdetnum[ccd_id]*NREG+(short)(chip[0]/DX)*NY+(short)(chip[1]/DY);
      }
    }
    }
    if ( argc > 4 )  
     sprintf(tempstring,"%s",argv[4]);
    else
     sprintf(tempstring,"detnummap.fits");

    (void) remove(tempstring);
    naxes[0]=nbeta;
    naxes[1]=nxdsp;
    if (0 != fits_create_file (&fptr, tempstring, &status)) {
       fits_report_error (stderr, status);
       return -1;
    }
    if (0 != fits_create_img (fptr, SHORT_IMG, 2, naxes, &status)) {
       fits_report_error (stderr, status);
       (void) fits_close_file (fptr, &status);
       return -1;
    }
    if (0 != fits_write_img (fptr, TSHORT,
                           1, naxes[0]*naxes[1],
                           detmap, &status)) {
       fits_report_error (stderr, status);
       (void) fits_close_file (fptr, &status);
       return -1;
    }

    fpc[0]=x_0; fpc[1]=y_0;
    (void) pix_fpc_to_mnc (fpc, mnc_ll);
    fpc[0]=x_0+dx; fpc[1]=y_0;
    (void) pix_fpc_to_mnc (fpc, mnc_lr);
    fpc[0]=x_0; fpc[1]=y_0+dy;
    (void) pix_fpc_to_mnc (fpc, mnc_ul);
    fpc[0]=x_0+dx; fpc[1]=y_0+dy;
    (void) pix_fpc_to_mnc (fpc, mnc_ur);

    for (i = 1; i <= 3; i++) {
        sprintf (kw, "MNC_LL%d", i);
        if (0 != fits_update_key (fptr, TDOUBLE, kw, &mnc_ll[i-1], NULL, &status))
          return -1;
        sprintf (kw, "MNC_LR%d", i);
        if (0 != fits_update_key (fptr, TDOUBLE, kw, &mnc_lr[i-1], NULL, &status))
          return -1;
        sprintf (kw, "MNC_UL%d", i);
        if (0 != fits_update_key (fptr, TDOUBLE, kw, &mnc_ul[i-1], NULL, &status))
          return -1;
        sprintf (kw, "MNC_UR%d", i);
        if (0 != fits_update_key (fptr, TDOUBLE, kw, &mnc_ur[i-1], NULL, &status))
          return -1;
    }

    for (ccd=0;ccd<10;ccd++) {
      if (acisdet[ccd]) {
       chip[0]=1;  chip[1]=1; 
       (void) pix_chip_to_fpc(ccd, chip, fpc);
       minphi=(fpc[0]<minphi)?fpc[0]:minphi;
       maxphi=(fpc[0]>maxphi)?fpc[0]:maxphi;
       minpsi=(fpc[1]<minpsi)?fpc[1]:minpsi;
       maxpsi=(fpc[1]>maxpsi)?fpc[1]:maxpsi;
       chip[0]=1024;  chip[1]=1024; 
       (void) pix_chip_to_fpc(ccd, chip, fpc);
       minphi=(fpc[0]<minphi)?fpc[0]:minphi;
       maxphi=(fpc[0]>maxphi)?fpc[0]:maxphi;
       minpsi=(fpc[1]<minpsi)?fpc[1]:minpsi;
       maxpsi=(fpc[1]>maxpsi)?fpc[1]:maxpsi;
      } 
    }
    minphi=(minphi-4096.5)/RAD2DETPX; 
    maxphi=(maxphi-4096.5)/RAD2DETPX; 
    minpsi=(minpsi-4096.5)/RAD2DETPX; 
    maxpsi=(maxpsi-4096.5)/RAD2DETPX; 
    sprintf (kw, "MINPHI");
    if (0 != fits_update_key (fptr, TDOUBLE, kw, &minphi, NULL, &status))
      return -1;
    sprintf (kw, "MINPSI");
    if (0 != fits_update_key (fptr, TDOUBLE, kw, &minpsi, NULL, &status))
      return -1;
    sprintf (kw, "MAXPHI");
    if (0 != fits_update_key (fptr, TDOUBLE, kw, &maxphi, NULL, &status))
      return -1;
    sprintf (kw, "MAXPSI");
    if (0 != fits_update_key (fptr, TDOUBLE, kw, &maxpsi, NULL, &status))
      return -1;

    printf("phi: %7.1f %7.1f psi: %7.1f %7.1f\n", minphi*RAD2DETPX*DETPX2AS, maxphi*RAD2DETPX*DETPX2AS, minpsi*RAD2DETPX*DETPX2AS, maxpsi*RAD2DETPX*DETPX2AS);
    sprintf (kw, "TSTART");
    if (0 != fits_update_key (fptr, TDOUBLE, kw, &obstime, NULL, &status))
      return -1;
    sprintf (kw, "CTI");
    if (0 != fits_update_key (fptr, TINT, kw, &cti, NULL, &status))
      return -1;
    sprintf (kw, "DETNAM");
    if (0 != fits_update_key (fptr, TSTRING, kw, detnam, NULL, &status))
      return -1;

    if (0 != fits_close_file (fptr, &status)) {
       fits_report_error (stderr, status);
       return -1;
    }

    pix_close_pixlib();

   return 0;
}



/*---------------------------------------------------------------------------

   Copyright (C) 2000-2007,2009  Smithsonian Astrophysical Observatory 

   FILE NAME:           dmclib.c

   DEVELOPMENT:         AXAF Science Center DataModel Tools
                        jcm@cfa.harvard.edu (Initial version)

   DESCRIPTION:         dmcoords program routines manipulating structures
 
 ----------------------------------------------------------------------------*/

int get_asol_avgs(char* asolfile, double *dsimy, double *dsimz, double *dsimtheta) {

  dmBlock      *inBlock    = NULL;    /* pointer to input data block */

  dmDescriptor *dyCol = NULL;
  dmDescriptor *dzCol = NULL;
  dmDescriptor *dthetaCol = NULL;

  Stack asol_stack;
  char * current_asol = NULL ;
  long asol_count;
  int retval = 0;

  double dySum = 0;
  double dzSum = 0;
  double dthetaSum = 0;

  long ii = 0;
  int pass = 0;

  /* Initialize stack */
  asol_stack = stk_build( asolfile );

  /* Get a count of the number of files in stack */
  asol_count = stk_count( asol_stack );

  /* Check that stack is non-empty */
  current_asol = stk_read_next( asol_stack );

  if (!current_asol || !strlen(current_asol)) {
    err_msg( "ERROR: Stack %s does not contain any aspect solution files.\n",
             asolfile);
    free(current_asol);
    return(-1);
  }


  for (pass = 0; pass < asol_count; pass++) {

    if (pass > 0) current_asol = stk_read_next( asol_stack );

    inBlock = dmTableOpen( current_asol );

    if ( inBlock == NULL ) {
      err_msg("ERROR: Could not open file '%s'.\n", current_asol );
      free(current_asol);
      return (-1);
    }

    dyCol =  dmTableOpenColumn( inBlock, "DY" );
      if ( dyCol == NULL )
        {
          err_msg("ERROR: Column DY was not found in file %s.\n",
                  current_asol );
          dmTableClose( inBlock );
          free(current_asol);
          return (-1);
      }


    dzCol =  dmTableOpenColumn( inBlock, "DZ" );
      if ( dzCol == NULL )
        {
          err_msg("ERROR: Column DZ was not found in file %s.\n",
                  current_asol );
          dmTableClose( inBlock );
          free(current_asol);
          return (-1);
      }

    dthetaCol =  dmTableOpenColumn( inBlock, "DTHETA" );
      if ( dthetaCol == NULL )
        {
          err_msg("ERROR: Column DTHETA was not found in file %s.\n",
                  current_asol );
          dmTableClose( inBlock );
          free(current_asol);
          return (-1);
      }


    if ( (retval = dmTableSetRow(inBlock, 1)) == dmNOMOREROWS ) {
      err_msg("ERROR: File %s does not have any rows.\n", current_asol );
      dmTableClose( inBlock );
      free(current_asol);
      return(-1);
    }


    do {
      dySum += dmGetScalar_d( dyCol );
      dzSum += dmGetScalar_d( dzCol );
      dthetaSum += dmGetScalar_d( dthetaCol );
      ii++;

      retval = dmTableNextRow( inBlock );

    } while ( retval != dmNOMOREROWS );

    dmTableClose( inBlock );
    free(current_asol);

  } /* end: for asol stk loop */

  *dsimy = dySum/ii;
  *dsimz = dzSum/ii;
  *dsimtheta = dthetaSum/ii;

  stk_close ( asol_stack ) ;

  return dsNOERR;
}

