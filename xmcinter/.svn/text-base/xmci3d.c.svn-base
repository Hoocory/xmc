#include <stdio.h>
#include <string.h>
#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <sys/types.h>
#include <sys/time.h>
#include <sys/resource.h>
#include <sys/dir.h>
#include "xmcinter.h"
#include "xmcistat.h"
#include "xmci3d.h"
#include <plplot.h>
#include "fitsio.h"
#include <fitsio2.h>
#include <float.h>
#include <gsl/gsl_fit.h>
#include <gsl/gsl_multifit.h>
#define MIN(x,y) (x < y ? x : y)
#define MAX(x,y) (x > y ? x : y)

struct coord_struct{
  float xpix,ypix,zpix;
  float xval,yval,zval;
  float xdel,ydel,zdel;
};

float Volume(float R, float r) 
{
  return 4/3*pow(R,3)*PI*pow(((pow(R,2)-pow(r,2))/pow(R,2)),1.5);
}

float Volsh(float R, float r)
{
  return 4/3*PI*(pow(R,3)-pow(r,3));
}

void get3Dvols(int nrbins,float *Lrad,float *V)
{
  int i,j,k,l;
  float Vneg;
  // Calculate volumes for Annuli,Sphere intersections V[an,sph]
  
  for (i=nrbins+1;i>0;i--) {
    for (j=i;j<nrbins+1;j++) {
      //printf("--------V %i %i -------\n",i,j);
      Vneg=0.;
      for (k=j;k>i-1;k--) {
	for (l=j;l>k-1;l--) {
	  Vneg+=*(V+k*(nrbins+1)+l);
	  //printf("V %i %i  = %f \n",k,l,*(V+k*(nrbins+1)+l));
	}
      }
      *(V+i*(nrbins+1)+j)=Volume(Lrad[j],Lrad[i-1])-Vneg;
      //printf("V %i %i = I %i %i %f = %f \n",i,j,i-1,j,-Vneg,*(V+i*(nrbins+1)+j));
    }
  }
  return;
}


void threedee(struct env_struct *env, struct data_struct *data)
{
  float xwid,ywid,bin;
  float phi_p,psi_p,phi_b,psi_b;
  int niter,nblobs,nparams,iter,iblob;
  int inorm, isigma, nmodpars, *numbers;
  float norm, lnsigma, parval;
  int xsize,ysize,x,y,xmi,xma,ymi,yma;
  int *mods;
  char filename[4096];
  char **parnames;
  float *grid, *pgrid, *sgrid, *agrid, *mgrid, *cgridl, *cgridh, *cgrids;
  float *phi, *psi;
  float avrg, *median, lim;

  FILE *fileptr;
  float phio3D,psio3D,rlim,dr,r;
  int i,j,k,n,nrbins,rb,rbn,rbo,Nloops;
  float *V, *Rad, *Lrad, *zprop, zlim, *r2bins, *r3bins, *rTbins;
  float znew, zold, rold;
  float stata, statb, dz, z;
  float xmean, ymean, zmean;
  float xdisp, ydisp, zdisp, nbl;

  time_t t1;
  (void) time(&t1);
  srandom((long) t1);
  
  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  xsize=(int)(xwid/bin); ysize=(int)(ywid/bin);
  lim=(1-(float)((*env).clev)/100)/2.;
  numbers=(*env).numbers;
   
  Nloops=(*env).Nloops3D;
  rlim=(*env).rlim3D;
  nrbins=(*env).nrbins3D;
  phio3D=(*env).phio3D; psio3D=(*env).psio3D;

  dr=rlim/(float)nrbins;
  Rad=(float*)calloc(nrbins,sizeof(float));
  Lrad=(float*)calloc(nrbins+1,sizeof(float)); 
  phi=(float*)malloc(nblobs*sizeof(float));
  psi=(float*)malloc(nblobs*sizeof(float));
  zprop=(float*)calloc(nblobs*niter,sizeof(float));
  r2bins=(float*)calloc(nrbins,sizeof(float));
  r3bins=(float*)calloc(nrbins,sizeof(float));
  rTbins=(float*)calloc(nrbins,sizeof(float));
  V=(float*)calloc(pow(nrbins+1,2),sizeof(float));
  
  inorm=*(mods+(nmodpars-1));
  isigma=*(mods+2);
  
  for (i=0;i<nrbins;i++) {
    Rad[i]=(float)i*dr+dr/2.;
    Lrad[i+1]=(float)(i+1)*dr;
  }
  
  get3Dvols(nrbins,Lrad,V);
  
  statb=10000000000;
  
  // filter blobs
  printf("Filter Blobs (%f,%f)->%f \n",phio3D,psio3D,rlim);
  for(iter=0;iter<niter;iter++) {
    //printf("Iter %i \n",iter);
    getphipsi(env,data,iter,phi,psi);
    for (iblob=0;iblob<nblobs;iblob++) {
      //printf("Blob %i \n",iblob);
      r=pow(pow(phi[iblob]-phio3D,2)+pow(psi[iblob]-psio3D,2),0.5);
      if (r>rlim) { 
	*(data->bad+(iter*nblobs+iblob))=1;
      }
    }
  }
  // prepare random z distribution
  xmean=0;ymean=0;zmean=0;
  xdisp=0;ydisp=0;zdisp=0;nbl=0;
  printf("Prepare Random \n");
  for (iter=0;iter<niter;iter++) {
    getphipsi(env,data,iter,phi,psi);
    for (iblob=0;iblob<nblobs;iblob++) {
      if(*(data->bad+(iter*nblobs+iblob))==1) {continue;}
      zlim=pow((pow(rlim,2)-pow((phi[iblob]-phio3D),2)-
		pow((psi[iblob]-psio3D),2)),0.5);
      *(zprop+iter*nblobs+iblob)=(float)random()/(float)RAND_MAX*2*zlim-zlim;
      nbl++;
      xmean+=phi[iblob];ymean+=psi[iblob];zmean+=*(zprop+iter*nblobs+iblob);
      xdisp+=pow(phi[iblob]-phio3D,2);
      ydisp+=pow(psi[iblob]-psio3D,2); 
      zdisp+=pow(*(zprop+iter*nblobs+iblob),2);
					    
      //printf("Z %f \n",*(zprop+iter*nblobs+iblob));
    }
  }
  printf("MEANS: %f  %f  %f  \n",xmean/nbl,ymean/nbl,zmean/nbl);
  printf("DISPS: %f  %f  %f  \n",pow(xdisp/nbl,0.5),pow(ydisp/nbl,0.5),pow(zdisp/nbl,0.5));
  
  // calc x-y radius once
  printf("Calculate X-Y proj radius, %i bins \n",nrbins);
  for (iter=0;iter<niter;iter++) {
    getphipsi(env,data,iter,phi,psi);
    for (iblob=0;iblob<nblobs;iblob++) {
      if(*(data->bad+(iter*nblobs+iblob))==1) {continue;}
      r=pow(pow(phi[iblob]-phio3D,2)+pow(psi[iblob]-psio3D,2),0.5);
      rb=(int)(r/dr);
      //printf("rb %i  nrbins %i \n",rb,nrbins);
      //if (rb<nrbins) {
      r2bins[rb]+=1;
      //}
    }
  }

  printf("Calculate X-Y-Z radius, %i bins \n",nrbins);
  // calc xyz for initial
  for (iter=0;iter<niter;iter++) {
    getphipsi(env,data,iter,phi,psi);
    for (iblob=0;iblob<nblobs;iblob++) { 
      if(*(data->bad+(iter*nblobs+iblob))==1) {continue;}
      z=*(zprop+iter*nblobs+iblob);
      r=pow((pow((phi[iblob]-phio3D),2)+pow((psi[iblob]-psio3D),2)+pow(z,2)),0.5);
      rb=(int)(r/dr);
      r3bins[rb]+=1;
    }
  }
 

  printf("START LOOP, %i iterations \n",Nloops);
  
  // loop
  for (k=0;k<Nloops;k++) {
    zmean=0;zdisp=0;
    for (n=0;n<niter;n++) {
      getphipsi(env,data,n,phi,psi);
      //printf("ITER %i  deconvolution.%i \n",k,numbers[n]);
      for (iblob=0;iblob<nblobs;iblob++) { 

	if(*(data->bad+(n*nblobs+iblob))==1) {continue;}  

	stata=0;
	//NEW STEP
	dz=pow((pow(rlim,2)-pow((phi[iblob]-phio3D),2)-
		pow((psi[iblob]-psio3D),2)),0.5)/(float)nrbins;
	z=*(zprop+n*nblobs+iblob)+(float)random()/(float)RAND_MAX*
	  (float)nrbins/1.5*dz-(float)nrbins/3.*dz;
	//printf("Z %f \n",z);
	r=pow((pow((phi[iblob]-phio3D),2)+pow((psi[iblob]-psio3D),2)+
	       pow(z,2)),0.5);
	for(;r>=rlim;) {
	  //printf("OUCH! %i %i %f \n",n,iblob,r);
	  z=(float)random()/(float)RAND_MAX*2.*dz*(float)nrbins-
	    dz*(float)nrbins;
	  r=pow((pow((phi[iblob]-phio3D),2)+pow((psi[iblob]-psio3D),2)+
		 pow(z,2)),0.5);
	}

	zold=*(zprop+n*nblobs+iblob);
	*(zprop+n*nblobs+iblob)=z;
	rold=pow((pow((phi[iblob]-phio3D),2)+pow((psi[iblob]-psio3D),2)+
		  pow(zold,2)),0.5);
	rbo=(int)(rold/dr);
	rbn=(int)(r/dr);
	r3bins[rbo]-=1;
	r3bins[rbn]+=1;

	for (i=0;i<nrbins;i++) {
	  rTbins[i]=0;
	}
	//for (j=0;j<nrbins;j++) {
	//  for (i=j;i<nrbins;i++) {
	//    rTbins[j]+=r3bins[i]* 
	//      *(V+(i+1)*(nrbins+1)+(j+1))/Volsh(Lrad[i+1],Lrad[i]);
	//  }
	//}
	for (j=0;j<nrbins;j++) {
	  for (i=j;i<nrbins;i++) {
	    rTbins[j]+=r3bins[i]* 
	      *(V+(j+1)*(nrbins+1)+(i+1))/Volsh(Lrad[i+1],Lrad[i]);
	  }
	}

	for (j=0;j<nrbins;j++) {
	  stata+=pow((r2bins[j]-rTbins[j]),2)/(r2bins[j]+rTbins[j]);
	}
	
	//if stata>statb:
	//    print exp(-(stata-statb))
	if (stata<statb) {  
	  //|| (stata>statb && (float)random()/(float)RAND_MAX<exp(-(stata-statb)))) {
	  statb=stata;
	} else {
	  *(zprop+n*nblobs+iblob)=zold;
	  r3bins[rbo]+=1;
	  r3bins[rbn]-=1;
	}
	
	//printf("stat %f \n",stata);
	//print stata/nrbins, statb/nrbins
	zmean+=*(zprop+n*nblobs+iblob);
	zdisp+=pow(*(zprop+n*nblobs+iblob),2);
      }
      //printf("stat %f \n",stata);
    }
    printf("MEANS: %f  %f  %f  \n",xmean/nbl,ymean/nbl,zmean/nbl);
    printf("DISPS: %f  %f  %f  \n",pow(xdisp/nbl,0.5),pow(ydisp/nbl,0.5),pow(zdisp/nbl,0.5));
    
    //if fmod(k,10)==0:
    printf("STATs: %i : %f %f \n",k+1,stata/(float)nrbins,statb/(float)nrbins);
    //printf r2bins
    //  print r3bins
    //  print rTbins
  }
  plsdev("psc");
  sprintf(filename,"threedee%i-%i.ps",numbers[0],numbers[niter-1]);
  plsfnam(filename);
  plinit();
  plbop();
  pladv(0);
  plvpor(0.0, 1.0, 0.0, 0.9);
  plwind(-1.0, 1.0, -1.0, 1.5);
  plw3d(1.0, 1.0, 1.2, phio3D-rlim, phio3D+rlim, psio3D-rlim, psio3D+rlim,
  	-rlim, rlim, 33., 24.);
  plbox3("bnstu", "phi axis", 0.0, 0,
  	 "bnstu", "psi axis", 0.0, 0,
  	 "bcdmnstuv", "z axis", 0.0, 4);
  plcol0(1);
  plschr(1.5,1.0);
  plmtex("t", 1.0, 0.5, 0.5, "3D deprojected blobs");
  PLFLT *xpoints, *ypoints, *zpoints;
  xpoints=(PLFLT*)calloc(nblobs,sizeof(PLFLT));
  ypoints=(PLFLT*)calloc(nblobs,sizeof(PLFLT));
  zpoints=(PLFLT*)calloc(nblobs,sizeof(PLFLT));
  for (i=0;i<niter;i++) {
    k=-1;
    getphipsi(env,data,i,phi,psi);
    for (j=0;j<nblobs;j++) {
      if(*(data->bad+(i*nblobs+j))==1) {continue;}  
      k++;
      *(xpoints+k)=phi[j];
      *(ypoints+k)=psi[j];
      *(zpoints+k)=*(zprop+i*nblobs+j);
    }
    plpoin3(k,xpoints,ypoints,zpoints,1);
  }
  plcol0(2);
  pleop();
  plend();
  printf("Wrote to %s \n",filename);
  
  for (iter=0;iter<niter;iter++) {
    sprintf(filename,"z.%i",numbers[iter]);
    fileptr=fopen(filename,"w");
    for (iblob=0;iblob<nblobs;iblob++) {
      if(*(data->bad+(iter*nblobs+iblob))==1) {
	if ((*env).readz==0) {
	  fprintf(fileptr,"nan \n");
	} else {
	  fprintf(fileptr,"%10e \n",*(data->z+(iter*nblobs+iblob)));
	}
      } else {  
	fprintf(fileptr,"%10e \n",*(zprop+iter*nblobs+iblob));
      }
    }
  }      
  free(Rad);
  free(Lrad);
  free(phi);
  free(psi);
  free(zprop);
  free(r2bins);
  free(r3bins);
  free(rTbins);
  free(V);
  free(xpoints);free(ypoints);free(zpoints);
  return;
}



// =================== READ IN Z-DATA? ========================
void readz(struct env_struct *env, struct data_struct *data)
{
  int niter, nblobs;
  long iter, iblob;
  unsigned long i;
  char tempstring[4096];
  char *tempptr1, *filename;
  char line[4096];
  FILE *indafilz, *fileptr;
  int nstep, *numbers;
  fitsfile *fptr; 
  int status;

  
  nstep=-1;
  niter=(*env).niter; nblobs=(*env).nblobs; 
  numbers=(*env).numbers;
  (*data).z=(float*)calloc(niter*nblobs,sizeof(float));
  (*env).readz=1;
  for (iter=0;iter<niter;iter++) {
    sprintf(tempstring,"z.%d",numbers[iter]);
    indafilz=fopen(tempstring,"r");
    if (indafilz==NULL) {
      printf("Missing file z.%i. Exiting! \n",numbers[iter]); 
      (*env).readz=0; break; }
    printf("z.%d \n",numbers[iter]);
    for (iblob=0;iblob<nblobs;iblob++) {
      fgets(line,4096,indafilz);
      tempptr1=strtok(line," ");
      *(data->z+(iter*nblobs+iblob))=atof(tempptr1);
    }
    fclose(indafilz);
  }
  return;
}


void plot3dfits(struct env_struct *env, float *grid, char *filename) 
{
  float xwid,ywid,zwid,bin;
  fitsfile *fptr; 
  int status,xsize,ysize,zsize,i,j,k,atthk;
  char tempstring[4096],keyname[8],comment[8],svalue[8];
  long naxes[3];
  float value;
  float posra,posdec,posang;
  float phio, psio;
  float *invgrid; 
  // NO atthk.fits supplied / make phi/psi coords
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    atthk=0;
  } else {atthk=1;}
  posang=(*env).posang-PI/2.;
  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  zwid=(*env).zwid;
  //printf("xwid %f  ywid %f  zwid %f  bin %f \n",xwid, ywid, zwid, bin);
  posra=(*env).posra; posdec=(*env).posdec;
  phio=(*env).phio; psio=(*env).psio;
  //printf("rintf %f \n",rintf(xwid/bin));
  
  xsize=(int)(rintf(xwid/bin)); ysize=(int)(rintf(ywid/bin));
  zsize=(int)(rintf(zwid/bin));
  printf("xsize %i  ysize %i  zsize %i  \n",xsize, ysize, zsize);
  invgrid=(float*)malloc(xsize*ysize*zsize*sizeof(float));

  for (i=0;i<xsize;i++){
    for (j=0;j<ysize;j++){
      for (k=0;k<zsize;k++) {
	if (fabs(*(grid+i*ysize*zsize+j*zsize+k))==FLT_MAX) {
	  *(grid+i*ysize*zsize+j*zsize+k)=NaN;}
	*(invgrid+k*xsize*ysize+j*xsize+i)=*(grid+i*ysize*zsize+j*zsize+k);

      }}}

  status=0;
  sprintf(tempstring,"!output/%s",filename);
  fits_create_file(&fptr,tempstring,&status);
  naxes[0]=xsize; naxes[1]=ysize; naxes[2]=zsize;
  fits_create_img(fptr,FLOAT_IMG,3,naxes,&status);
  fits_write_img(fptr,TFLOAT,1,xsize*ysize*zsize,invgrid,&status);

  sprintf(comment, " ");
  sprintf(keyname, "CTYPE1"); sprintf(svalue, "RA---TAN");
  if (!atthk) {sprintf(svalue, "Phi");}
  fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
  sprintf(keyname, "CRPIX1"); value=xwid/2./bin+1;
    
  fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
  sprintf(keyname, "CRVAL1"); value=posra+(1/cos(posdec/180*PI))*((-phio)*cos(posang)-(psio)*sin(posang))/3600.;
  if (!atthk) {value=phio;}
  fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
  sprintf(keyname, "CUNIT1"); sprintf(svalue, "deg");
  if (!atthk) {sprintf(svalue, "Phi");}
  fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);  
  sprintf(keyname, "CDELT1"); value=-bin/3600;
  if (!atthk) {value=bin;}
  fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
  sprintf(keyname, "CTYPE2"); sprintf(svalue, "DEC--TAN");
  if (!atthk) {sprintf(svalue, "Psi");}
  fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
  sprintf(keyname, "CRPIX2"); value=ywid/2./bin+1;
  fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
  sprintf(keyname, "CRVAL2"); value=posdec-((-phio)*sin(posang)+(psio)*cos(posang))/3600.;
  if (!atthk) {value=psio;}
  fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
  sprintf(keyname, "CUNIT2"); sprintf(svalue, "deg");
  if (!atthk) {sprintf(svalue, "Psi");}
  fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);  
  sprintf(keyname, "CDELT2"); value=bin/3600;
  if (!atthk) {value=bin;}
  fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
  sprintf(keyname, "CTYPE3"); sprintf(svalue, "Z--TAN");
  if (!atthk) {sprintf(svalue, "Z");}
  fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
  sprintf(keyname, "CRPIX3"); value=zwid/2./bin+1;
  fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
  sprintf(keyname, "CRVAL3"); value=0;
  if (!atthk) {value=0;}
  fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
  sprintf(keyname, "CUNIT3"); sprintf(svalue, "deg");
  if (!atthk) {sprintf(svalue, "Z");}
  fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);  
  sprintf(keyname, "CDELT3"); value=bin/3600;
  if (!atthk) {value=bin;}
  fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
  fits_close_file(fptr,&status);

  free(invgrid);
  return;
}

void plot3dps(struct env_struct *env, float *grid, int xsize, int ysize, int zsize, char *filename) 
{
  int npix, x, y, z, i,mycol;
  int mred, mgreen, mblue;
  float rlim, phio, psio, min, max, angle;
  char tempstring[4096];
  PLFLT h, s, l, p_r, p_g, p_b;
  PLFLT *xpoints, *ypoints, *zpoints;
  rlim=(*env).rlim3D;
  phio=(*env).phio3D; psio=(*env).psio3D;
  npix=xsize*ysize*zsize;
  time_t t1;
  (void) time(&t1);
  srandom((long) t1);
  float *newgrid;
  int sscale;
  newgrid=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  angle=24;
  //for (angle=10;angle<180;angle++) {
  plsdev("psc");
  //sprintf(tempstring,"%s-ang%04i",filename,(int)angle);
  sprintf(tempstring,"%s.ps",filename);
  plsfnam(tempstring);
  plinit();
  plbop();
  pladv(0);
  plvpor(0.0, 0.75, 0.0, 1.0);
  plwind(-1.0, 1.0, -1.0, 1.5);
  //angle 24
  plw3d(1.0, 1.0, 1.2, 0, xsize, 0, ysize,
	0, zsize, 33, angle);
  plbox3("bnstu", "phi axis", 0.0, 0,
  	 "bnstu", "psi axis", 0.0, 0,
  	 "bcdmnstuv", "z axis", 0.0, 4);
  plcol0(1);
  plschr(1.5,1.0);
  plmtex("t", 1.0, 0.5, 0.5, "3D cluster map");
    
  xpoints=(PLFLT*)calloc(20,sizeof(PLFLT));
  ypoints=(PLFLT*)calloc(20,sizeof(PLFLT));
  zpoints=(PLFLT*)calloc(20,sizeof(PLFLT));
  min=FLT_MAX;max=0;
  for (x=0;x<xsize;x++) {
    for (y=0;y<ysize;y++) {
      for (z=0;z<zsize;z++) {
	if (min>*(grid+x*ysize*zsize+y*zsize+z)) {
	  min=*(grid+x*ysize*zsize+y*zsize+z); }
	if (max<*(grid+x*ysize*zsize+y*zsize+z)) {
	  max=*(grid+x*ysize*zsize+y*zsize+z); }
      }}}
  printf("min %10e  max %10e \n",min,max);
  sscale=0;
  if (max/min>100) {sscale=1;}
  if (max/min>10000) {sscale=2;}
  printf("scale %i \n",sscale);

  for (x=0;x<xsize;x++) {
    for (y=0;y<ysize;y++) {
      for (z=0;z<zsize;z++) {
	if (sscale==0) {
	  *(newgrid+x*ysize*zsize+y*zsize+z)=
	    (*(grid+x*ysize*zsize+y*zsize+z)-min)/(max-min);
	} else if (sscale==1) {
	  *(newgrid+x*ysize*zsize+y*zsize+z)=
	    (sqrt(*(grid+x*ysize*zsize+y*zsize+z))-sqrt(min))/(sqrt(max)-sqrt(min));
	} else if (sscale==2) {
	  *(newgrid+x*ysize*zsize+y*zsize+z)=
	    (log10(*(grid+x*ysize*zsize+y*zsize+z))-log10(min))/(log10(max)-log10(min));
	}
      }}}
    
  coltab2();
    
    
  for (x=xsize-1;x>-1;x--) {
    for (y=ysize-1;y>-1;y--) {
      for (z=0;z<zsize;z++) {
	//if (x<xsize/2 && y<ysize/2 && z>zsize/2) {continue;}


	h=180+*(newgrid+x*ysize*zsize+y*zsize+z)*180;
	s=*(newgrid+x*ysize*zsize+y*zsize+z);
	l=*(newgrid+x*ysize*zsize+y*zsize+z);

	plHLS_RGB(h, l, s, &p_r, &p_g, &p_b);
	plscol0(1,(int)(255*p_r),(int)(255*p_g),(int)(255*p_b));
	plcol0(1);
	plwid(2);

	for (i=0;i<(int)(l*6)+1;i++) {
	  *(xpoints)=(PLFLT)x+(float)random()/(float)RAND_MAX-0.5;
	  *(ypoints)=(PLFLT)y+(float)random()/(float)RAND_MAX-0.5;
	  *(zpoints)=(PLFLT)z+(float)random()/(float)RAND_MAX-0.5;
	  *(xpoints+1)=*(xpoints);
	  *(ypoints+1)=*(ypoints);
	  *(zpoints+1)=*(zpoints);
	  if (l>(float)random()/(float)RAND_MAX) {
	    plline3(2,xpoints,ypoints,zpoints);
	  }
	}


      }
    }
  }
    
    
  plcol0(2);
  pleop();
  plend();
  printf("Wrote to %s \n",tempstring);
  //}  
  free(newgrid);free(xpoints);free(ypoints);free(zpoints);

}



// ================= PLOT LUMINOSITY ======================
void plot3dlum(struct env_struct *env, struct data_struct *data, int seq)
{
  float xwid,ywid,zwid,bin;
  float phi_p,psi_p,z_p,phi_b,psi_b,z_b,phic,psic,zc;
  int niter,nblobs,nparams,i,iter,iblob;
  int inorm, isigma,nmodpars;
  float norm, lnsigma;
  int xsize,ysize,zsize,x,y,z,xmi,xma,ymi,yma,zmi,zma;
  int *mods;
  char filename[4096];
  float *grid, *pgrid, *sgrid, *agrid, *mgrid, *cgridl, *cgridh, *cgrids;
  float *phi, *psi;
  float avrg, *median, lim;
  float phio, psio;
  int iphi, ipsi;

  phio=(*env).phio; psio=(*env).psio;
  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  zwid=(*env).zwid;
  phic=xwid/2.; psic=ywid/2.;zc=zwid/2.;
  // NO atthk.fits supplied / make -60 80 center
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    phic=phic-phio; psic=psic-psio;
  }

  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  xsize=(int)(xwid/bin); ysize=(int)(ywid/bin);
  zsize=(int)(zwid/bin); 
  lim=(1-(float)((*env).clev)/100)/2.;
  //printf("LUM before mallocs \n");
  grid=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  phi=(float*)malloc(nblobs*sizeof(float));
  psi=(float*)malloc(nblobs*sizeof(float));
  agrid=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  mgrid=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  cgridl=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  cgridh=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  cgrids=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  sgrid=(float*)malloc(niter*xsize*ysize*zsize*sizeof(float));
  median=(float*)malloc(niter*sizeof(float));
  //float grid[xsize][ysize];
  //float phi[nblobs], psi[nblobs];
  //printf("LUM after mallocs \n");

  iphi=*(mods+0); ipsi=*(mods+1);
  inorm=*(mods+(nmodpars-1));
  isigma=*(mods+2);

  for (iter=0;iter<niter;iter++) {
    for (x=0; x<xsize; x++) {
      for (y=0; y<ysize; y++) {
	for (z=0; z<zsize; z++) {*(grid+x*ysize*zsize+y*zsize+z)=0;}}}
    rotatesky(env,data,iter,phi,psi,iphi,ipsi);
    printf("3D-PLOTTING ITER: %i -- %i BLOBS  %i X %i X %i \n", *((*env).numbers+iter), nblobs, xsize, ysize, zsize);
    for (iblob=0;iblob<nblobs;iblob++) {

      if (fmod((float)iblob,(float)nblobs/10)==0) {
	printf("%i % \n",(int)(100*(float)iblob/(float)nblobs));
      }
      if (*(data->bad+(iter*nblobs+iblob))==1) {continue;}
      phi_b=*(phi+iblob); psi_b=*(psi+iblob); 
      z_b=*(data->z+(iter*nblobs+iblob));
      if (isnan(z_b)) {
	//printf("BIG NAN! %i %i \n",iter,iblob);
	continue; }
      //printf("PHI PSI Z %f %f %f \n",phi_b,psi_b,z_b);
      lnsigma=*(data->decon+(iter*nblobs*nparams+iblob*nparams+isigma));
      norm=*(data->decon+(iter*nblobs*nparams+iblob*nparams+inorm));
      get3dsubgrid(phi_b,psi_b,z_b,lnsigma,bin,phic,psic,zc,xsize,ysize,zsize,&xmi,&xma,&ymi,&yma,&zmi,&zma);
      for (x=xmi;x<xma;x++) {
	for (y=ymi;y<yma;y++) {
	  for (z=zmi;z<zma;z++) {
	    phi_p=x*bin-phic;
	    psi_p=y*bin-psic;
	    z_p=z*bin-zc;
	    *(grid+x*ysize*zsize+y*zsize+z)+=norm*gauss3d(phi_p,psi_p,z_p,phi_b,psi_b,z_b,lnsigma);
	  }
	}
      }
    }
    if (seq) {
      printf("DO 3D SEQUENCE %i - %i \n", *((*env).numbers), *((*env).numbers+iter));
      for (x=0;x<xsize;x++) {
	for (y=0;y<ysize;y++) {
	  for (z=0;z<zsize;z++) {
	    *(sgrid+iter*xsize*ysize*zsize+x*ysize*zsize+y*zsize+z)=
	      *(grid+x*ysize*zsize+y*zsize+z);
	  }
	}
      }
      if (iter!=0) {
	for (x=0;x<xsize;x++) {
	  for (y=0;y<ysize;y++) {
	    for (z=0;z<zsize;z++) {
	      avrg=0;
	      for (i=0;i<iter;i++) {
		avrg+=*(sgrid+i*xsize*ysize*zsize+x*ysize*zsize+y*zsize+z);
		*(median+i)=
		  *(sgrid+i*xsize*ysize*zsize+x*ysize*zsize+y*zsize+z);
	      }
	      *(agrid+x*ysize*zsize+y*zsize+z)=avrg/((float)(iter+1));
	      mysort(median,iter+1);
	      *(mgrid+x*ysize*zsize+y*zsize+z)=
		*(median+(int)((float)(iter)/2));
	      *(cgridl+x*ysize*zsize+y*zsize+z)=
		*(median+((int)((float)(iter)*lim)));
	      *(cgridh+x*ysize*zsize+y*zsize+z)=
		*(median+((int)((float)(iter)*(1.-lim))));
	      *(cgrids+x*ysize*zsize+y*zsize+z)=
		*(cgridh+x*ysize*zsize+y*zsize+z)-
		*(cgridl+x*ysize*zsize+y*zsize+z);
	    }
	  }
	}
	if (seq==1 || seq==2 && iter==niter-1) { 
	  sprintf(filename,"3D_Lum.%04i-%04i_ave.fits",*((*env).numbers),*((*env).numbers+iter));
	  plot3dfits(env, agrid, filename);
	  sprintf(filename,"3D_Lum.%04i-%04i_med.fits",*((*env).numbers),*((*env).numbers+iter));
	  //plot3dps(env,mgrid,xsize,ysize,zsize,filename);
	  plot3dfits(env, mgrid, filename);
	  sprintf(filename,"3D_Lum.%04i-%04i_clo.fits",*((*env).numbers),*((*env).numbers+iter));
	  plot3dfits(env, cgridl, filename);
	  sprintf(filename,"3D_Lum.%04i-%04i_chi.fits",*((*env).numbers),*((*env).numbers+iter));
	  plot3dfits(env, cgridh, filename);
	  sprintf(filename,"3D_Lum.%04i-%04i_csi.fits",*((*env).numbers),*((*env).numbers+iter));
	  plot3dfits(env, cgrids, filename);
	}
      }
    }
    if (seq==0 || seq==1 || seq==2 && iter==niter-1) { 
      sprintf(filename,"3D_Lum.%04i.fits",*((*env).numbers+iter));
      plot3dfits(env, grid, filename);
    }
  }
  
  free(grid);
  free(phi);free(psi);free(sgrid);
  free(agrid);free(mgrid);free(cgridl);free(cgridh);free(cgrids);
}


void plot3dmass(struct env_struct *env, struct data_struct *data) {
  int i,j,k,l,parameter;
  char *tempptr;
  extern int errno; 
  char tempstring[4096],keyname[8],comment[8],svalue[8];
  char filenames[10000], filename[4096];
  char line[4096], *tempptr1;
  long naxes[3];
  int naxis, status;
  float xwid, ywid, bin;
  int xsize,ysize,zsize;
  long fpixel[3];
  fpixel[0]=1; fpixel[1]=1; fpixel[2]=1;
  int nullis=1;
  int x,y,z,nfiles;
  float value, tempfl;
  fitsfile *fptr; 
  float *invgrid, *grid, *pressure, *density, temp[100];
  float *dp_dx, *dp_dy, *dp_dz, *divgrad_p, *mass, *oneoverrho;
  float *dr_dx, *dr_dy, *dr_dz, *n_elec, *rho_T;
  float *density2D, *rhoT2D, *pressure2D, *knormt;
  float *entropy, *entropy2D;
  float *divdeltapoverrho;
  FILE *indafile;
  struct coord_struct *coords;
  coords=(struct coord_struct*)malloc(9*sizeof(float));
  float delt;
  float redshift, abun, DA, DAcm, AU, pcAU, kpcCm, arcsecKpc, arcsecCm;
  float ergsKeV;
  float Msun, G, mp, me;
  float NZ, NA, MU;
  float Ne, Knorm, KnormTOT, Dens;
  float p0, rho0, r0, en0;
  int atthk;
  float NN, Vi;

  // NO atthk.fits supplied / 
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    atthk=0; } else {atthk=1;}
  
  rho0=pow(10,-27); 
  p0=pow(10,-10);
  r0=pow(10,22);
  en0=pow(10,-14);

  redshift=0.183; 
  DA=444.677; /* h-1 Mpc LambdaCDM*/
  //DA=408.4851150; /* h-1 EdS*/
  abun=0.28;
  ergsKeV=1.60218*pow(10,-9);

  AU=1.49597892*pow(10,13); // cm
  pcAU=648000/PI; // pc -> AU
  arcsecKpc=DA*pow(10,6)/pcAU/1000; // 1 arcsec = 2.994 kpc LCDM 
  arcsecCm=arcsecKpc*1000*pcAU*AU; 
  kpcCm=1000*pcAU*AU; 
  DAcm=DA*pow(10,6)*pcAU*AU;
  mp=1.67265*pow(10,-24); // g
  me=9.10953*pow(10,-28); // g
  G=6.672*pow(10,-8); // cm3 g-1 s-2
  Msun=1.989*pow(10,33); // g

  NZ=(1+0.2064*abun)/(1+0.099149*abun); // Anders & Grevesse 
  NA=(1+0.4128*abun)/(1+0.099149*abun); // abundances
  
  MU=(me+1/NZ*NA*mp)/(1+1/NZ)/mp; // mean particle weight
  printf("arcsecKpc %5.5e   \n", arcsecKpc);
  printf("arcsecCm %5.5e  DAcm %5.5e  \n", arcsecCm, DAcm);
  printf("NA %f  NZ %f  MU %f \n", NA, NZ, MU);
  
  //printf("start1 \n"); 
  sprintf(tempstring,"t-bandmaps.txt");
  indafile=fopen(tempstring,"r");
  if (indafile==NULL) {
    printf("Missing file t-bandmaps.txt Exiting! \n"); 
    return; }
  i=-1;
  //printf("start12 \n"); 
  for (fgets(line,4096,indafile);!feof(indafile);fgets(line,4096,indafile)) {
    i++;
    //printf("start %i \n",i); 
    tempptr1=strtok(line," ");
    sprintf(filenames+100*i,"%s",tempptr1);
    tempptr1=strtok(NULL," ");
    temp[i]=atof(tempptr1);
    //printf("%s %f \n",filenames+100*i,temp[i]);
    nfiles=i;
  } 
  fclose(indafile);
  // Check grid size
  sprintf(tempstring,"%s+0",filenames);
  status=0;
  fits_open_image(&fptr, tempstring, 0, &status);
  if (status!=0) {printf("File does not exist! \n");return;}
  fits_get_img_dim(fptr, &naxis, &status);
  fits_get_img_size(fptr, 3, naxes, &status);
  fits_close_file(fptr,&status);
  
  printf("xsize %i  ysize %i  zsize %i \n",naxes[0],naxes[1],naxes[2]);
  xsize=naxes[0]; ysize=naxes[1]; zsize=naxes[2];
  
  grid=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  invgrid=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  knormt=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  n_elec=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  density=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  pressure=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  oneoverrho=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  entropy=(float*)calloc(xsize*ysize*zsize,sizeof(float));

  rho_T=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dp_dx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dp_dy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dp_dz=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dr_dx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dr_dy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dr_dz=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  divgrad_p=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  divdeltapoverrho=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  mass=(float*)calloc(xsize*ysize,sizeof(float));
  rhoT2D=(float*)calloc(xsize*ysize,sizeof(float));
  density2D=(float*)calloc(xsize*ysize,sizeof(float));
  pressure2D=(float*)calloc(xsize*ysize,sizeof(float));
  entropy2D=(float*)calloc(xsize*ysize,sizeof(float));
  float normband, normtot;

  for (l=0;l<nfiles+1;l++) {
    sprintf(tempstring,"%s+0",filenames+100*l);
    status=0;
    fits_open_image(&fptr, tempstring, 0, &status);
    if (status!=0) {printf("File does not exist! \n");return;}
    fits_get_img_dim(fptr, &naxis, &status);
    fits_get_img_size(fptr, 3, naxes, &status);
    
    sprintf(keyname,"CRPIX1");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    (*coords).xpix=value;
    sprintf(keyname,"CRVAL1");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    (*coords).xval=value;
    sprintf(keyname,"CDELT1");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    (*coords).xdel=value;  
    sprintf(keyname,"CRPIX2");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    (*coords).ypix=value;
    sprintf(keyname,"CRVAL2");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    (*coords).yval=value;
    sprintf(keyname,"CDELT2");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    (*coords).ydel=value;  
    sprintf(keyname,"CRPIX3");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    (*coords).zpix=value;
    sprintf(keyname,"CRVAL3");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    (*coords).zval=value;
    sprintf(keyname,"CDELT3");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    (*coords).zdel=value;  
      
    if (fabs((*coords).xdel)!=fabs((*coords).ydel)) {
      printf("xdel != ydel in fitsfile \n"); break;
    }
    if (atthk) {
      delt=fabs((*coords).xdel)*3600*arcsecCm; //deg -> cm
    } else {
      delt=fabs((*coords).xdel)*arcsecCm;  //arcsec -> cm
    }
    printf ("delt %5.5e \n",delt);
      
    status=0;
      
    fits_read_pix(fptr,TFLOAT,fpixel,naxes[0]*naxes[1]*naxes[2],
		  &nullis, invgrid, &nullis, &status);
    for (i=0;i<xsize;i++){
      for (j=0;j<ysize;j++){
	for (k=0;k<zsize;k++) {
	  Knorm=*(invgrid+k*xsize*ysize+j*xsize+i);
	  *(knormt+i*ysize*zsize+j*zsize+k)+=Knorm;
	}}}
      
    fits_close_file(fptr,&status);
  }
  normtot=0;tempfl=0;
  for (l=0;l<nfiles+1;l++) {
    sprintf(tempstring,"%s+0",filenames+100*l);
    status=0;
    fits_open_image(&fptr, tempstring, 0, &status);
    fits_get_img_dim(fptr, &naxis, &status);
    fits_get_img_size(fptr, 3, naxes, &status);
      
    fits_read_pix(fptr,TFLOAT,fpixel,naxes[0]*naxes[1]*naxes[2],
		  &nullis, invgrid, &nullis, &status);
    //fits_get_errstatus(status, tempstring);
      
    printf("Temp band: %f \n",temp[l]);
    printf("%s \n",tempstring);
    normband=0;
      
      
    for (i=0;i<xsize;i++){
      for (j=0;j<ysize;j++){
	for (k=0;k<zsize;k++) {
	  *(grid+i*ysize*zsize+j*zsize+k)=*(invgrid+k*xsize*ysize+j*xsize+i);
	  Knorm=*(grid+i*ysize*zsize+j*zsize+k);
	  KnormTOT=*(knormt+i*ysize*zsize+j*zsize+k);
	  normband+=Knorm*8; //125;
	  // OOOOBS! remove pow(5,3) factor, should be in Lum maps
	  // Is that 5arcsec ^ 3 ? anyway now its 2!
	  Ne=Knorm*sqrt(NZ*4*PI*pow(DAcm/r0*(1+redshift),2)*pow(2,3)/(pow(delt/r0,3)*pow(10,-14))/r0)/(sqrt(KnormTOT)); // cm-3
	  // same here, remove pow(2,3) factor
	    
	  Vi=Knorm*(NZ*4*PI*pow(DAcm/r0*(1+redshift),2)*pow(2,3)/pow(10,-14))/pow(Ne,2);
	    
	  *(n_elec+i*ysize*zsize+j*zsize+k)+=Ne;
	    
	  NN=Ne*Vi;

	  //printf("NN = %e \n", NN);
	    
	  Dens=(Ne*me+Ne*NA/NZ*mp)/rho0;
	    
	  *(density+i*ysize*zsize+j*zsize+k)=
	    *(density+i*ysize*zsize+j*zsize+k)+Dens;// g cm-3
	    
	  if (i==xsize/2 && j==ysize/2 && k==zsize/2) {
	    tempfl+=Ne; //(Ne*me+Ne*NA/NZ*mp);
	    
	    printf("Ne %f \n", Ne);
	    //printf("%5.5e ", Knorm);
	  }
	  //printf("%10e \n",*(grid+i*ysize*zsize+j*zsize+k));
	  *(pressure+i*ysize*zsize+j*zsize+k)=
	    *(pressure+i*ysize*zsize+j*zsize+k)+
	    Dens*ergsKeV*temp[l]/(MU*mp)*rho0/p0;
	  if (NN==0.) {continue;}
	  //printf("Ne %e exp s %e \n", Ne, pow(Ne,-2./3.)*ergsKeV*temp[l]);
	  *(entropy+i*ysize*zsize+j*zsize+k)=
	    *(entropy+i*ysize*zsize+j*zsize+k)+
	    NN/pow(10,20)*log( pow(Ne,-2./3.)*ergsKeV*temp[l] );
	  //printf("NN %f \n",NN/pow(10,20));
	  //printf("log %f \n",log( pow(Ne,-2./3.)*ergsKeV*temp[l]));
	  //printf("s %e \n",NN/pow(10,20)*log( pow(Ne,-2./3.)*ergsKeV*temp[l]));
	    
	}}}  
    fits_close_file(fptr,&status);
    normtot+=normband;
    printf("bandnorm %5.5e \n",normband);
  }
  printf("TOTNORM/arcsec3 %5.5e \n",normtot/pow(300,3));
  printf("RhoGAS %5.5e\n",tempfl);
  //printf("RhoGAS %5.5e\n",*(density+37*ysize*zsize+30*zsize+30));
  for (i=0;i<xsize;i++){
    for (j=0;j<ysize;j++){
      for (k=0;k<zsize;k++) {
	*(oneoverrho+i*ysize*zsize+j*zsize+k)=1/(*(density+i*ysize*zsize+j*zsize+k));
      }}}

  if (atthk) {
    (*env).bin=fabs((*coords).xdel*3600);
  } else {
    (*env).bin=fabs((*coords).xdel);
  }
  
  (*env).xwid=((*coords).xpix-1)*(*env).bin*2; 
  (*env).ywid=((*coords).ypix-1)*(*env).bin*2; 
  (*env).zwid=((*coords).zpix-1)*(*env).bin*2; 

  printf("xwid %f  ywid %f  zwid %f \n",(*env).xwid,(*env).ywid,(*env).zwid);
  printf("delt/r0 %5.5e \n",delt/r0);

  gradients(pressure,dp_dx,dp_dy,dp_dz,xsize,ysize,zsize,0,0,0,delt/r0);

  sprintf(filename,"3D_oneoverrho.fits");
  plot3dfits(env, oneoverrho, filename);
  sprintf(filename,"3D_Ne.fits");
  plot3dfits(env, n_elec, filename);
  sprintf(filename,"3D_pressure.fits");
  plot3dfits(env, pressure, filename);
  sprintf(filename,"3D_entropy.fits");
  plot3dfits(env, entropy, filename);
  sprintf(filename,"3D_dp_dx.fits");
  plot3dfits(env, dp_dx, filename);
  sprintf(filename,"3D_dp_dy.fits");
  plot3dfits(env, dp_dy, filename);
  sprintf(filename,"3D_dp_dz.fits");
  plot3dfits(env, dp_dz, filename);

  //divgrad(dp_dx,dp_dy,dp_dz,divgrad_p,xsize,ysize,zsize,delt/r0);

  divdeltaover(dp_dx,dp_dy,dp_dz,oneoverrho,divdeltapoverrho,xsize,ysize,zsize,delt/r0);

  //gradients(oneoverrho,dr_dx,dr_dy,dr_dz,xsize,ysize,zsize,0,0,0,delt/r0);
  
    
  for (i=0;i<xsize;i++){
    for (j=0;j<ysize;j++){
      for (k=0;k<zsize;k++) {
	//printf("divdelta %e \n",*(divdeltapoverrho+i*ysize*zsize+j*zsize+k));
	*(rho_T+i*ysize*zsize+j*zsize+k)=-1/(4*PI*G)*(*(divdeltapoverrho+i*ysize*zsize+j*zsize+k))/pow(r0,2)*p0/rho0;
	//(*(divgrad_p+i*ysize*zsize+j*zsize+k)/(*(density+i*ysize*zsize+j*zsize+k))+
	// ((*(dp_dx+i*ysize*zsize+j*zsize+k))*(*(dr_dx+i*ysize*zsize+j*zsize+k))+
	//  (*(dp_dy+i*ysize*zsize+j*zsize+k))*(*(dr_dy+i*ysize*zsize+j*zsize+k))+
	//  (*(dp_dz+i*ysize*zsize+j*zsize+k))*(*(dr_dz+i*ysize*zsize+j*zsize+k))))
	///pow(r0,2)*p0/rho0;

	*(mass+i*ysize+j)=
	  *(mass+i*ysize+j)-1/(4*PI*G)*(*(divdeltapoverrho+i*ysize*zsize+j*zsize+k))*pow(delt,3)/Msun/pow(r0,2)*p0/rho0;
	//(*(divgrad_p+i*ysize*zsize+j*zsize+k)/(*(density+i*ysize*zsize+j*zsize+k))+
	//((*(dp_dx+i*ysize*zsize+j*zsize+k))*(*(dr_dx+i*ysize*zsize+j*zsize+k))+
	// (*(dp_dy+i*ysize*zsize+j*zsize+k))*(*(dr_dy+i*ysize*zsize+j*zsize+k))+
	// (*(dp_dz+i*ysize*zsize+j*zsize+k))*(*(dr_dz+i*ysize*zsize+j*zsize+k))))
	//*pow(delt,3)/Msun/pow(r0,2)*p0/rho0;
      }}}



  for (i=0;i<xsize;i++){
    for (j=0;j<ysize;j++){
      for (k=0;k<zsize;k++) {
	*(density+i*ysize*zsize+j*zsize+k)=(*(density+i*ysize*zsize+j*zsize+k))*rho0;
	*(density2D+i*ysize+j)=*(density2D+i*ysize+j)+
	  *(density+i*ysize*zsize+j*zsize+k)*delt ;
	*(rhoT2D+i*ysize+j)=*(rhoT2D+i*ysize+j)+
	  *(rho_T+i*ysize*zsize+j*zsize+k)*delt ; 
	*(pressure2D+i*ysize+j)=*(pressure2D+i*ysize+j)+
	  *(pressure+i*ysize*zsize+j*zsize+k)*delt ; 
	*(entropy2D+i*ysize+j)=*(entropy2D+i*ysize+j)+
	  *(entropy+i*ysize*zsize+j*zsize+k)*delt ; 
      }}}

  sprintf(filename,"rhogas2D.fits");
  plotfits(env, density2D, filename);
  sprintf(filename,"rhoT2D.fits");
  plotfits(env, rhoT2D, filename);
  sprintf(filename,"Mass_T.fits");
  plotfits(env, mass, filename);
  sprintf(filename,"pressure2D.fits");
  plotfits(env, pressure2D, filename);
  sprintf(filename,"entropy2D.fits");
  plotfits(env, entropy2D, filename);

  sprintf(filename,"3D_rhogas.fits");
  plot3dfits(env, density, filename);
  sprintf(filename,"3D_rhoTOT.fits");
  plot3dfits(env, rho_T, filename);

  sprintf(filename,"3D_dr_dx.fits");
  plot3dfits(env, dr_dx, filename);
  sprintf(filename,"3D_dr_dy.fits");
  plot3dfits(env, dr_dy, filename);
  sprintf(filename,"3D_dr_dz.fits");
  plot3dfits(env, dr_dz, filename);

  sprintf(filename,"3D_divdeltapoverrho.fits");
  plot3dfits(env, divdeltapoverrho, filename);
  sprintf(filename,"3D_divgrad_p.fits");
  plot3dfits(env, divgrad_p, filename);

  sprintf(filename,"mass3d.ps");
  radial(env, rho_T, filename, delt, xsize, ysize, zsize, 3);
  sprintf(filename,"gasmass3d.ps");
  radial(env, density, filename, delt, xsize, ysize, zsize, 3);
  sprintf(filename,"mass2d.ps");
  radial(env, rhoT2D, filename, delt, xsize, ysize, zsize, 2);
  sprintf(filename,"gasmass2d.ps");
  radial(env, density2D, filename, delt, xsize, ysize, zsize, 2);
  sprintf(filename,"density.ps");
  radial(env, rho_T, filename, delt, xsize, ysize, zsize, 6);
  sprintf(filename,"gasdensity.ps");
  radial(env, density, filename, delt, xsize, ysize, zsize, 6); 

  //velocity(env,density,dp_dx,dp_dy,dp_dz,xsize,ysize,zsize);

}

void radial(struct env_struct *env, float *map, char *filename, float delt,
	    int xsize,int ysize,int zsize,int dim) {
  int i,j,k;
  int rbins=20, index;
  float *M_r, *Num, Msun;
  float Rmax;
  float xo, yo, zo;
  float bin;
  float r;

  printf("xsize %i  ysize %i  zsize %i \n",xsize,ysize,zsize);
  printf("delt %5.5e \n",delt);
  M_r=(float*)calloc(rbins,sizeof(float));
  Num=(float*)calloc(rbins,sizeof(float));
  Msun=1.989*pow(10,33);
  float arcsecKpc=2.15585; // LCDM
  //float arcsecKpc=1.98039; // EdS

  //nrbins=(*env).nrbins3D;
  //phio=(*env).phio3D; psio=(*env).psio3D;
  //xo=30;yo=31;zo=30;
  xo=75;yo=75;zo=75;
  //bin=5; Rmax=30;
  bin=2; Rmax=75;

  if (dim==6) {
    for (i=0;i<xsize;i++){
      for (j=0;j<ysize;j++){
	for (k=0;k<zsize;k++) {
	  r=sqrt(pow((float)i-xo,2)+pow((float)j-yo,2)+pow((float)k-zo,2));
	  index=(int)(r/Rmax*(float)rbins);
	  //if (index==0) {printf("%i %i %i \n",i,j,k);}
	  if (r<Rmax) {
	    *(M_r+index)=*(M_r+index)+(*(map+i*ysize*zsize+j*zsize+k));
	    *(Num+index)=*(Num+index)+1;
	  }
	}}}
    for (i=0;i<rbins;i++) {
      *(M_r+i)=*(M_r+i)/(*(Num+i));
      printf("%i  %f \n",i,*(Num+i));
    }   
  } 
    

  if (dim==3) {
    for (i=0;i<xsize;i++){
      for (j=0;j<ysize;j++){
	for (k=0;k<zsize;k++) {
	  //printf("%i %i %i \n",i,j,k);
	  r=sqrt(pow((float)i-xo,2)+pow((float)j-yo,2)+pow((float)k-zo,2));
	  index=(int)(r/Rmax*(float)rbins);
	  //printf("r %f  index %i \n",r,index);
	  if (r<Rmax) {
	    *(M_r+index)=*(M_r+index)+(*(map+i*ysize*zsize+j*zsize+k))*
	      pow(delt,3)/Msun;
	  }
	}}}
    for (i=1;i<rbins;i++) {
      *(M_r+i)=*(M_r+i)+(*(M_r+i-1));
    }
  }
  if (dim==2) {
    for (i=0;i<xsize;i++){
      for (j=0;j<ysize;j++){
	r=sqrt(pow((float)i-xo,2)+pow((float)j-yo,2));
	index=(int)(r/Rmax*(float)rbins);
	if (r<Rmax) {
	  *(M_r+index)=*(M_r+index)+(*(map+i*ysize+j))*
	    pow(delt,2)/Msun;
	}
      }}  
    for (i=1;i<rbins;i++) {
      *(M_r+i)=*(M_r+i)+(*(M_r+i-1));
    }
  }



  printf("%s \n",filename);

  printf("RXMC=[");
  for (i=1;i<rbins+1;i++) {
    printf("%f , ",(float)i*Rmax/(float)rbins*bin*arcsecKpc);
  }
  printf("]\n");
  printf("MXMC=[");
  for (i=0;i<rbins;i++) {
    printf("%5.5e , ",*(M_r+i));
  }
  printf("]\n");
  
}

float threepoint(float v1, float v2, float v3, float delt) {
  double x[3];
  double y[3];
  double c0, c1, cov00, cov01, cov11, chisq;
  y[0]=(double)v1; y[1]=(double)v2; y[2]=(double)v3;
  x[0]=0; x[1]=(double)delt; x[2]=(double)delt*2;
  //printf("x1 x2 %5.5e %5.5e \n",x[1],x[2]);

  gsl_fit_linear (x, 1, y, 1, 3, &c0, &c1, &cov00, &cov01, &cov11, 
		  &chisq);

  //printf ("# best fit: Y = %g + %g X\n", c0, c1);
  //printf ("# chisq = %g\n", chisq);

  return (float)c1;
}
float fivepoint(float v1, float v2, float v3, float v4, float v5, float delt) {
  double x[5];
  double y[5];
  double c0, c1, cov00, cov01, cov11, chisq;
  y[0]=(double)v1; y[1]=(double)v2; y[2]=(double)v3; y[3]=(double)v4; y[4]=(double)v5;
  x[0]=0; x[1]=(double)delt; x[2]=(double)delt*2; x[3]=(double)delt*3; x[4]=(double)delt*4;

  gsl_fit_linear (x, 1, y, 1, 5, &c0, &c1, &cov00, &cov01, &cov11, 
		  &chisq);

  //printf ("# best fit: Y = %g + %g X\n", c0, c1);
  //printf ("# chisq = %g\n", chisq);

  return (float)c1;
} 

float sevenpoint(float v1, float v2, float v3, float v4, float v5, float v6, float v7, float delt) {
  double x[5];
  double y[5];
  double c0, c1, cov00, cov01, cov11, chisq;
  y[0]=(double)v1; y[1]=(double)v2; y[2]=(double)v3; y[3]=(double)v4; y[4]=(double)v5;
  y[5]=(double)v6; y[6]=(double)v7;
  x[0]=0; x[1]=(double)delt; x[2]=(double)delt*2; x[3]=(double)delt*3; 
  x[4]=(double)delt*4; x[5]=(double)delt*5; x[6]=(double)delt*6; 

  gsl_fit_linear (x, 1, y, 1, 5, &c0, &c1, &cov00, &cov01, &cov11, 
		  &chisq);

  //printf ("# best fit: Y = %g + %g X\n", c0, c1);
  //printf ("# chisq = %g\n", chisq);

  return (float)c1;
} 


float cubefit(float *M1, float *f, int ii, int jj, int kk, int xs, int ys, int zs, float delt) {
  double x[5];
  double YY[125];
  int n;
  int el;
  double chisq;
  x[0]=0; x[1]=(double)delt; x[2]=(double)delt*2;
  x[3]=(double)delt*3; x[4]=(double)delt*4;
  int i,j,k;

  //printf("ijk %i %i %i \n",ii,jj,kk);
  gsl_matrix *X, *cov;
  gsl_vector *y, *w, *c;
  
  n = 125;

  X = gsl_matrix_alloc (n, 4);
  y = gsl_vector_alloc (n);
  w = gsl_vector_alloc (n);

  c = gsl_vector_alloc (4);
  cov = gsl_matrix_alloc (4, 4);
  //printf("all matrices allocated !\n");
  for (i=0;i<5;i++) {
    for (j=0;j<5;j++) {
      for (k=0;k<5;k++) {
	el=i*5*5+j*5+k;
	//printf("ijk %i %i %i \n",i,j,k);
	YY[el]=(double)(*(M1+(ii-2+i)*ys*zs+(jj-2+j)*zs+(kk-2+k)));
	//printf("x y z %e %e %e \n",x[i],x[j],x[k]);
	//printf("func %e \n", YY[el]);
	gsl_matrix_set (X, el, 0, 1.0);
	gsl_matrix_set (X, el, 1, x[i]);
	gsl_matrix_set (X, el, 2, x[j]);
	gsl_matrix_set (X, el, 3, x[k]);
      
	gsl_vector_set (y, el, YY[el]);
	gsl_vector_set (w, i, 1.0);
      }}}
  //printf("all matrices set !\n");
  {
    gsl_multifit_linear_workspace * work 
      = gsl_multifit_linear_alloc (n, 4);
    gsl_multifit_linear (X, y, c, cov,
			 &chisq, work);
    gsl_multifit_linear_free (work);
  }
  //printf("fit done !\n");
  for (i=0;i<4;i++) {
    
    *(f+i)=(float)(gsl_vector_get(c,(i)));
    
  }
  //printf("Y = %f x + %f y + %f z + %f \n",*(f+1),*(f+2),*(f+3),*(f+0));
  //printf("got vector !\n");
  //#define C(i) (gsl_vector_get(c,(i)))
  //#define COV(i,j) (gsl_matrix_get(cov,(i),(j)))

  //{
  //  printf ("# best fit: F = %g + %g X + %g Y + %g Z \n", 
  //         C(0), C(1), C(2), C(3));

  //printf ("# covariance matrix:\n");
  //printf ("[ %+.5e, %+.5e, %+.5e  \n",
  //            COV(0,0), COV(0,1), COV(0,2));
  //printf ("  %+.5e, %+.5e, %+.5e  \n", 
  //           COV(1,0), COV(1,1), COV(1,2));
  //printf ("  %+.5e, %+.5e, %+.5e ]\n", 
  //           COV(2,0), COV(2,1), COV(2,2));
  //printf ("# chisq = %g\n", chisq);
  //}
  //return 0;
  gsl_matrix_free(X);
  gsl_vector_free(y);
  gsl_vector_free(w);
  gsl_vector_free(c);
  gsl_matrix_free(cov);
  
}

 




int gradients(float *map, float *d_dx, float *d_dy, float *d_dz, int xsize, int ysize, int zsize,
	      int xo, int yo, int zo, float delt) {
  int i,j,k;

  float *f;
  f=(float*)calloc(4, sizeof(float));

  printf("gr delt %5.5e \n",delt);
  printf("xsize %i \n",xsize);
  for (i=3+xo;i<xsize+xo-3;i++){
    printf(": %i \n",i);
    for (j=3+yo;j<ysize+yo-3;j++){
      for (k=3+zo;k<zsize+zo-3;k++) {

	cubefit(map, f, i,j,k, xsize,ysize,zsize, delt);
	*(d_dx+i*ysize*zsize+j*zsize+k)=*(f+1);
	*(d_dy+i*ysize*zsize+j*zsize+k)=*(f+2);
	*(d_dz+i*ysize*zsize+j*zsize+k)=*(f+3);
	  
	/* *(d_dx+i*ysize*zsize+j*zsize+k)=
	   threepoint(*(map+(i-1)*ysize*zsize+j*zsize+k), 
	   *(map+i*ysize*zsize+j*zsize+k),
	   *(map+(i+1)*ysize*zsize+j*zsize+k),delt);
	   *(d_dy+i*ysize*zsize+j*zsize+k)=
	   threepoint(*(map+i*ysize*zsize+(j-1)*zsize+k), 
	   *(map+i*ysize*zsize+j*zsize+k),
	   *(map+i*ysize*zsize+(j+1)*zsize+k),delt);
	   *(d_dz+i*ysize*zsize+j*zsize+k)=
	   threepoint(*(map+i*ysize*zsize+j*zsize+(k-1)), 
	   *(map+i*ysize*zsize+j*zsize+k),
	   *(map+i*ysize*zsize+j*zsize+(k+1)),delt); */ 
	/* *(d_dx+i*ysize*zsize+j*zsize+k)=
	   fivepoint(*(map+(i-2)*ysize*zsize+j*zsize+k), *(map+(i-1)*ysize*zsize+j*zsize+k),
	   *(map+i*ysize*zsize+j*zsize+k),
	   *(map+(i+1)*ysize*zsize+j*zsize+k),*(map+(i+2)*ysize*zsize+j*zsize+k),delt);
	   *(d_dy+i*ysize*zsize+j*zsize+k)=
	   fivepoint(*(map+i*ysize*zsize+(j-2)*zsize+k), *(map+i*ysize*zsize+(j-1)*zsize+k),
	   *(map+i*ysize*zsize+j*zsize+k),
	   *(map+i*ysize*zsize+(j+1)*zsize+k),*(map+i*ysize*zsize+(j+2)*zsize+k), delt);
	   *(d_dz+i*ysize*zsize+j*zsize+k)=
	   fivepoint(*(map+i*ysize*zsize+j*zsize+(k-2)), *(map+i*ysize*zsize+j*zsize+(k-1)),
	   *(map+i*ysize*zsize+j*zsize+k),
	   *(map+i*ysize*zsize+j*zsize+(k+1)),*(map+i*ysize*zsize+j*zsize+(k+2)),delt); */

	/* *(d_dx+i*ysize*zsize+j*zsize+k)=
	   sevenpoint(*(map+(i-3)*ysize*zsize+j*zsize+k), 
	   *(map+(i-2)*ysize*zsize+j*zsize+k),
	   *(map+(i-1)*ysize*zsize+j*zsize+k),
	   *(map+i*ysize*zsize+j*zsize+k),
	   *(map+(i+1)*ysize*zsize+j*zsize+k),
	   *(map+(i+2)*ysize*zsize+j*zsize+k),
	   *(map+(i+3)*ysize*zsize+j*zsize+k),delt);
	   *(d_dy+i*ysize*zsize+j*zsize+k)=
	   sevenpoint(*(map+i*ysize*zsize+(j-3)*zsize+k), 
	   *(map+i*ysize*zsize+(j-2)*zsize+k), 
	   *(map+i*ysize*zsize+(j-1)*zsize+k),
	   *(map+i*ysize*zsize+j*zsize+k),
	   *(map+i*ysize*zsize+(j+1)*zsize+k),
	   *(map+i*ysize*zsize+(j+2)*zsize+k), 
	   *(map+i*ysize*zsize+(j+3)*zsize+k), delt);
	   *(d_dz+i*ysize*zsize+j*zsize+k)=
	   sevenpoint(*(map+i*ysize*zsize+j*zsize+(k-3)), 
	   *(map+i*ysize*zsize+j*zsize+(k-2)), 
	   *(map+i*ysize*zsize+j*zsize+(k-1)),
	   *(map+i*ysize*zsize+j*zsize+k),
	   *(map+i*ysize*zsize+j*zsize+(k+1)),
	   *(map+i*ysize*zsize+j*zsize+(k+2)),
	   *(map+i*ysize*zsize+j*zsize+(k+3)),delt); */

      }}}
  free(f);
  return;
}
 
int divgrad(float *d_dx, float *d_dy, float *d_dz, float *divgrad, int xsize, int ysize, int zsize, float delt) {
  int i,j,k;
  float *f;
  f=(float*)calloc(4, sizeof(float));

  printf("dg delt %5.5e \n",delt);
  printf("xsize %i \n",xsize);
  for (i=6;i<xsize-6;i++){
    printf(": %i \n",i);
    for (j=6;j<ysize-6;j++){
      for (k=6;k<zsize-6;k++) {
	/**(divgrad+i*ysize*zsize+j*zsize+k)=
	   threepoint(*(d_dx+(i-1)*ysize*zsize+j*zsize+k), 
	   *(d_dx+i*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+1)*ysize*zsize+j*zsize+k),delt) +
	   threepoint(*(d_dy+i*ysize*zsize+(j-1)*zsize+k), 
	   *(d_dy+i*ysize*zsize+j*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+1)*zsize+k),delt) + 
	   threepoint(*(d_dz+i*ysize*zsize+j*zsize+(k-1)), 
	   *(d_dz+i*ysize*zsize+j*zsize+k),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+1)),delt);*/
	//printf(" %5.5e %5.5e \n",*(divgrad+i*ysize*zsize+j*zsize+k),FLT_MIN);


	/* *(divgrad+i*ysize*zsize+j*zsize+k)=
	   fivepoint(*(d_dx+(i-2)*ysize*zsize+j*zsize+k), 
	   *(d_dx+(i-1)*ysize*zsize+j*zsize+k),
	   *(d_dx+i*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+1)*ysize*zsize+j*zsize+k),*(d_dx+(i+2)*ysize*zsize+j*zsize+k),delt) +
	   fivepoint(*(d_dy+i*ysize*zsize+(j-2)*zsize+k), *(d_dy+i*ysize*zsize+(j-1)*zsize+k),
	   *(d_dy+i*ysize*zsize+j*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+1)*zsize+k),*(d_dy+i*ysize*zsize+(j+2)*zsize+k),delt) + 
	   fivepoint(*(d_dz+i*ysize*zsize+j*zsize+(k-2)),*(d_dz+i*ysize*zsize+j*zsize+(k-1)), 
	   *(d_dz+i*ysize*zsize+j*zsize+k),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+1)),*(d_dz+i*ysize*zsize+j*zsize+(k+2)),delt); */

	/**(divgrad+i*ysize*zsize+j*zsize+k)=
	   sevenpoint(*(d_dx+(i-3)*ysize*zsize+j*zsize+k), 
	   *(d_dx+(i-2)*ysize*zsize+j*zsize+k), 
	   *(d_dx+(i-1)*ysize*zsize+j*zsize+k),
	   *(d_dx+i*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+1)*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+2)*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+3)*ysize*zsize+j*zsize+k),delt) +
	   sevenpoint(*(d_dy+i*ysize*zsize+(j-3)*zsize+k), 
	   *(d_dy+i*ysize*zsize+(j-2)*zsize+k), 
	   *(d_dy+i*ysize*zsize+(j-1)*zsize+k),
	   *(d_dy+i*ysize*zsize+j*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+1)*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+2)*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+3)*zsize+k),delt) + 
	   sevenpoint(*(d_dz+i*ysize*zsize+j*zsize+(k-3)),
	   *(d_dz+i*ysize*zsize+j*zsize+(k-2)),
	   *(d_dz+i*ysize*zsize+j*zsize+(k-1)), 
	   *(d_dz+i*ysize*zsize+j*zsize+k),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+1)),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+2)),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+3)),delt);*/

	cubefit(d_dx, f, i,j,k, xsize,ysize,zsize, delt);
	*(divgrad+i*ysize*zsize+j*zsize+k)=(*(f+1));
	cubefit(d_dy, f, i,j,k, xsize,ysize,zsize, delt);
	*(divgrad+i*ysize*zsize+j*zsize+k)+=(*(f+2));
	cubefit(d_dz, f, i,j,k, xsize,ysize,zsize, delt);
	*(divgrad+i*ysize*zsize+j*zsize+k)+=(*(f+3));
      }}}
  free(f);
  return;
}


int divdeltaover(float *di_dx, float *di_dy, float *di_dz, float *oneover, float *divdelta, int xsize, int ysize, int zsize, float delt) {
  int i,j,k;
  float *d_dx, *d_dy, *d_dz;
  float *f;
  f=(float*)calloc(4, sizeof(float));

  printf("ddo delt %5.5e \n",delt);
  

  d_dx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  d_dy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  d_dz=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  
  for (i=0;i<xsize;i++){

    for (j=0;j<ysize;j++){
      for (k=0;k<zsize;k++) {
	*(d_dx+i*ysize*zsize+j*zsize+k)=(*(di_dx+i*ysize*zsize+j*zsize+k))* 
	  (*(oneover+i*ysize*zsize+j*zsize+k));
	*(d_dy+i*ysize*zsize+j*zsize+k)=(*(di_dy+i*ysize*zsize+j*zsize+k))* 
	  (*(oneover+i*ysize*zsize+j*zsize+k));
	*(d_dz+i*ysize*zsize+j*zsize+k)=(*(di_dz+i*ysize*zsize+j*zsize+k))* 
	  (*(oneover+i*ysize*zsize+j*zsize+k));
	//printf("ddx %e \n", *(d_dx+i*ysize*zsize+j*zsize+k));
      }}}
  printf("xsize %i \n",xsize);
  for (i=6;i<xsize-6;i++){
    printf(": %i \n",i);       
    for (j=6;j<ysize-6;j++){
      for (k=6;k<zsize-6;k++) {
	/**(divgrad+i*ysize*zsize+j*zsize+k)=
	   threepoint(*(d_dx+(i-1)*ysize*zsize+j*zsize+k), 
	   *(d_dx+i*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+1)*ysize*zsize+j*zsize+k),delt) +
	   threepoint(*(d_dy+i*ysize*zsize+(j-1)*zsize+k), 
	   *(d_dy+i*ysize*zsize+j*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+1)*zsize+k),delt) + 
	   threepoint(*(d_dz+i*ysize*zsize+j*zsize+(k-1)), 
	   *(d_dz+i*ysize*zsize+j*zsize+k),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+1)),delt);*/
	//printf(" %5.5e %5.5e \n",*(divgrad+i*ysize*zsize+j*zsize+k),FLT_MIN);
	/**(divdelta+i*ysize*zsize+j*zsize+k)=
	   fivepoint(*(d_dx+(i-2)*ysize*zsize+j*zsize+k), *(d_dx+(i-1)*ysize*zsize+j*zsize+k),
	   *(d_dx+i*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+1)*ysize*zsize+j*zsize+k),*(d_dx+(i+2)*ysize*zsize+j*zsize+k),delt) +
	   fivepoint(*(d_dy+i*ysize*zsize+(j-2)*zsize+k), *(d_dy+i*ysize*zsize+(j-1)*zsize+k),
	   *(d_dy+i*ysize*zsize+j*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+1)*zsize+k),*(d_dy+i*ysize*zsize+(j+2)*zsize+k),delt) + 
	   fivepoint(*(d_dz+i*ysize*zsize+j*zsize+(k-2)),*(d_dz+i*ysize*zsize+j*zsize+(k-1)), 
	   *(d_dz+i*ysize*zsize+j*zsize+k),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+1)),*(d_dz+i*ysize*zsize+j*zsize+(k+2)),delt);*/
	/* *(divdelta+i*ysize*zsize+j*zsize+k)=
	   sevenpoint(*(d_dx+(i-3)*ysize*zsize+j*zsize+k), 
	   *(d_dx+(i-2)*ysize*zsize+j*zsize+k), 
	   *(d_dx+(i-1)*ysize*zsize+j*zsize+k),
	   *(d_dx+i*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+1)*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+2)*ysize*zsize+j*zsize+k),
	   *(d_dx+(i+3)*ysize*zsize+j*zsize+k),delt) +
	   sevenpoint(*(d_dy+i*ysize*zsize+(j-3)*zsize+k),
	   *(d_dy+i*ysize*zsize+(j-2)*zsize+k), 
	   *(d_dy+i*ysize*zsize+(j-1)*zsize+k),
	   *(d_dy+i*ysize*zsize+j*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+1)*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+2)*zsize+k),
	   *(d_dy+i*ysize*zsize+(j+3)*zsize+k),delt) + 
	   sevenpoint(*(d_dz+i*ysize*zsize+j*zsize+(k-3)),
	   *(d_dz+i*ysize*zsize+j*zsize+(k-2)),
	   *(d_dz+i*ysize*zsize+j*zsize+(k-1)), 
	   *(d_dz+i*ysize*zsize+j*zsize+k),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+1)),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+2)),
	   *(d_dz+i*ysize*zsize+j*zsize+(k+3)),delt); */

	cubefit(d_dx, f, i,j,k, xsize,ysize,zsize, delt);
	*(divdelta+i*ysize*zsize+j*zsize+k)=(*(f+1));
	cubefit(d_dy, f, i,j,k, xsize,ysize,zsize, delt);
	*(divdelta+i*ysize*zsize+j*zsize+k)+=(*(f+2));
	cubefit(d_dz, f, i,j,k, xsize,ysize,zsize, delt);
	*(divdelta+i*ysize*zsize+j*zsize+k)+=(*(f+3));

      }}}
  free(f);
  return;
}


//====================== PLOT ANY PARAMETER ========================
void plot3dpar(struct env_struct *env, struct data_struct *data, int par, int seq)
{
  float xwid,ywid,zwid,bin;
  float phi_p,psi_p,phi_b,psi_b,z_p,z_b,phic,psic,zc;
  int niter,nblobs,nparams,i,iter,iblob;
  int inorm, isigma,nmodpars;
  float norm, lnsigma, parval;
  int xsize,ysize,zsize,x,y,z,xmi,xma,ymi,yma,zmi,zma;
  int *mods;
  char filename[4096];
  char **parnames;
  float *grid, *pgrid, *sgrid, *agrid, *mgrid, *cgridl, *cgridh, *cgrids;
  float *phi, *psi;
  float avrg, *median, lim;
  int nnans, flipper=0;
  float phio, psio;
  int iphi, ipsi;
  phio=(*env).phio; psio=(*env).psio;
  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  zwid=(*env).zwid;
  phic=xwid/2.; psic=ywid/2.; zc=zwid/2.;

  // NO atthk.fits supplied / make -60 80 center
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    phic=phic-phio; psic=psic-psio;
  }

  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  if (par<0 || par>=(*env).npars) {return;}
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  xsize=(int)(xwid/bin); ysize=(int)(ywid/bin);
  zsize=(int)(zwid/bin);
  parnames=(*env).parnames;
  lim=(1-(float)((*env).clev)/100)/2.;
  //printf("lim %f \n",lim);
  pgrid=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  grid=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  agrid=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  mgrid=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  cgridl=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  cgridh=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  cgrids=(float*)malloc(xsize*ysize*zsize*sizeof(float));
  sgrid=(float*)malloc(niter*xsize*ysize*zsize*sizeof(float));
  phi=(float*)malloc(nblobs*sizeof(float));
  psi=(float*)malloc(nblobs*sizeof(float));
  median=(float*)malloc(niter*sizeof(float));
  
  iphi=*(mods+0); ipsi=*(mods+1);
  inorm=*(mods+(nmodpars-1));
  isigma=*(mods+2);
  printf("PLOTTING FOR %s \n",*(parnames+par));

  for (iter=0;iter<niter;iter++) {
    for (x=0; x<xsize; x++) {
      for (y=0; y<ysize; y++) {
	for (z=0; z<zsize; z++) {
	  *(grid+x*ysize*zsize+y*zsize+z)=0;
	  *(pgrid+x*ysize*zsize+y*zsize+z)=0;}}}
    rotatesky(env,data,iter,phi,psi,iphi,ipsi);
    printf("3D-PLOTTING %s : %i -- %i BLOBS  %i X %i X %i\n", *(parnames+par),*((*env).numbers+iter), nblobs, xsize, ysize, zsize);
    for (iblob=0;iblob<nblobs;iblob++) {
      if (fmod((float)iblob,(float)nblobs/10)==0) {
	printf("%i % \n",(int)(100*(float)iblob/(float)nblobs));
      }
      if (*(data->bad+(iter*nblobs+iblob))==1) {continue;}
      phi_b=phi[iblob]; psi_b=psi[iblob];
      z_b=*(data->z+(iter*nblobs+iblob));
      if (isnan(z_b)) {
	continue; }
      lnsigma=*(data->decon+(iter*nblobs*nparams+iblob*nparams+isigma));
      parval=*(data->decon+(iter*nblobs*nparams+iblob*nparams+par));
      // This is for making maps of the sigma of a param
      if ((*env).sigmaplot==1) {
	parval=*(data->sigma+(iter*nblobs*nparams+iblob*nparams+par));
      }
      norm=*(data->decon+(iter*nblobs*nparams+iblob*nparams+inorm));
      get3dsubgrid(phi_b,psi_b,z_b,lnsigma,bin,phic,psic,zc,xsize,ysize,zsize,&xmi,&xma,&ymi,&yma,&zmi,&zma);
      for (x=xmi;x<xma;x++) {
	for (y=ymi;y<yma;y++) {
	  for (z=zmi;z<zma;z++) {
	    phi_p=x*bin-phic;
	    psi_p=y*bin-psic;
	    z_p=z*bin-zc;
	    *(grid+x*ysize*zsize+y*zsize+z)+=norm*gauss3d(phi_p,psi_p,z_p,phi_b,psi_b,z_b,lnsigma);
	    *(pgrid+x*ysize*zsize+y*zsize+z)+=norm*parval*gauss3d(phi_p,psi_p,z_p,phi_b,psi_b,z_b,lnsigma);
	  }
	}
      }
    }
    for (x=0;x<xsize;x++) {
      for (y=0;y<ysize;y++) {
	for (z=0;z<zsize;z++) {
	  *(pgrid+x*ysize*zsize+y*zsize+z)=
	    *(pgrid+x*ysize*zsize+y*zsize+z)/
	    *(grid+x*ysize*zsize+y*zsize+z);
	}
      }
    }
    // IF SEQ is FLAGGED do AVERAGES and MEDIANS and CONF
    if (seq) {
      printf("DO SEQUENCE %i - %i \n", *((*env).numbers), *((*env).numbers+iter));
      for (x=0;x<xsize;x++) {
	for (y=0;y<ysize;y++) {
	  for (z=0;z<zsize;z++) {
	    *(sgrid+iter*xsize*ysize*zsize+x*ysize*zsize+y*zsize+z)=
	      *(pgrid+x*ysize*zsize+y*zsize+z);
	  }
	}
      }
      if (iter!=0) {
	for (x=0;x<xsize;x++) {
	  for (y=0;y<ysize;y++) {
	    for (z=0;z<zsize;z++) {
	      avrg=0;
	      nnans=0;
	      for (i=0;i<iter+1;i++) {
		// check and exclude NaN:s
		if (isnan(*(sgrid+i*xsize*ysize*zsize+x*ysize*zsize+y*zsize+z))) 
		  {nnans+=1;} 
		else {avrg+=*(sgrid+i*xsize*ysize*zsize+x*ysize*zsize+y*zsize+z);}
		median[i]=*(sgrid+i*xsize*ysize*zsize+x*ysize*zsize+y*zsize+z);
		if (isnan(median[i])) {
		  if (flipper) {median[i]=FLT_MAX;flipper=0;}
		  else {median[i]=-FLT_MAX;flipper=1;}
		}
	      }
	      //printf("AVG %f \n",avrg);
	      
	      *(agrid+x*ysize*zsize+y*zsize+z)=avrg/((float)(iter+1-nnans));
	      mysort(median,iter+1);
	      *(mgrid+x*ysize*zsize+y*zsize+z)=*(median+(int)((float)(iter)/2));
	      *(cgridl+x*ysize*zsize+y*zsize+z)=*(median+((int)((float)(iter)*lim)));
	      *(cgridh+x*ysize*zsize+y*zsize+z)=*(median+((int)((float)(iter)*(1.-lim))));
	      *(cgrids+x*ysize*zsize+y*zsize+z)=
		*(cgridh+x*ysize*zsize+y*zsize+z)-
		*(cgridl+x*ysize*zsize+y*zsize+z);
	      //printf("LO %i \n",((int)((float)(iter)*lim)));
	      //printf("HI %i \n",((int)((float)(iter)*(1.-lim))));
	      //printf("IT %i \n",iter+1);
	    }
	  }
	}
	//for (i=0;i<iter+1;i++) {
	//  printf("MED%i %f \n",i,*(median+i));
	//}
	if (seq==1 || seq==2 && iter==niter-1) { 
	  sprintf(filename,"3D_%s.%04i-%04i_ave.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  plot3dfits(env, agrid, filename);
	  sprintf(filename,"3D_%s.%04i-%04i_med.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  //plot3dps(env,mgrid,xsize,ysize,zsize,filename);
	  plot3dfits(env, mgrid, filename);
	  sprintf(filename,"3D_%s.%04i-%04i_clo.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  plot3dfits(env, cgridl, filename);
	  sprintf(filename,"3D_%s.%04i-%04i_chi.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  plot3dfits(env, cgridh, filename);
	  sprintf(filename,"3D_%s.%04i-%04i_csi.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  plot3dfits(env, cgrids, filename);
	}
      }
    }
    // JUST PLOT THE SINGLE ITER
    if (seq==0 || seq==1 || seq==2 && iter==niter-1) { 
      sprintf(filename,"3D_%s.%04i.fits",*(parnames+par),*((*env).numbers+iter));
      plot3dfits(env, pgrid, filename);
    }
  }
  free(grid);free(pgrid);
  free(phi);free(psi);free(sgrid);
  free(agrid);free(mgrid);free(cgridl);free(cgridh);free(cgrids);
}



void get3dsubgrid(float phi_b,float psi_b,float z_b,float lnsigma,float bin,float phic,float psic,float zc,int xsize,int ysize,int zsize,int *xmi,int *xma,int *ymi,int *yma, int *zmi, int *zma)
{
  float dist,cval,val,rb,rrb,dpix,sigma;
  dist=2500.;
  sigma=exp(lnsigma);
  dist=5*sigma;
  dpix=dist/bin;
  
  *xmi=(int)((phi_b+phic)/bin-dpix);  *xma=(int)((phi_b+phic)/bin+dpix);
  *ymi=(int)((psi_b+psic)/bin-dpix);  *yma=(int)((psi_b+psic)/bin+dpix);
  *zmi=(int)((z_b+zc)/bin-dpix);  *zma=(int)((z_b+zc)/bin+dpix);
  if (*xmi<0) {*xmi=0;}
  if (*xma>xsize) {*xma=xsize;}
  if (*ymi<0) {*ymi=0;}
  if (*yma>ysize) {*yma=ysize;}
  if (*zmi<0) {*zmi=0;}
  if (*zma>zsize) {*zma=zsize;}
}

float gauss3d(float phi_p, float psi_p, float z_p, float phi_b, float psi_b, float z_b, float lnsigma)
{
  float r, sigma;
  r=pow((pow(phi_p-phi_b,2)+pow(psi_p-psi_b,2)+pow(z_p-z_b,2)),0.5);
  sigma=exp(lnsigma);
  return exp(-(pow(r,2))/(2*pow(sigma,2)))/(pow(2*PI,3/2)*pow(sigma,3));
}















     
int velocity(struct env_struct *env, float *density, float *dp_dx, float *dp_dy, float *dp_dz, int xsize, int ysize, int zsize) { 
  float *vx, *vy, *vz;
  float *bx, *by, *bz, *gradb, tempfl;
  float *vabs, *babs;
  float *vtwo, *btwo;
  float *vxtwo, *bxtwo, *mass;
  float vmin, vmax, bmin, bmax, vstep, bstep;
  float statnew, statold, stat1;
  int i,j,k,l,x,y,z;
  char filename[4096];
  float delt=1;

  vx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  vy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  vz=(float*)calloc(xsize*ysize*zsize,sizeof(float));

  bx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  by=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  bz=(float*)calloc(xsize*ysize*zsize,sizeof(float));

  gradb=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  mass=(float*)calloc(xsize*ysize,sizeof(float));

  vabs=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  babs=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  vtwo=(float*)calloc(xsize*ysize,sizeof(float));
  btwo=(float*)calloc(xsize*ysize,sizeof(float));
  vxtwo=(float*)calloc(xsize*ysize,sizeof(float));
  bxtwo=(float*)calloc(xsize*ysize,sizeof(float));

  vmin=-0.8; vmax=0.8; bmin=-10.5; bmax=10.5;
  vstep=(vmax-vmin)/2; bstep=(bmax-bmin)/2;

  for (i=0;i<xsize;i++){
    for (j=0;j<ysize;j++){
      for (k=0;k<zsize;k++) {
	*(vx+i*ysize*zsize+j*zsize+k)=(float)random()/(float)RAND_MAX*(vmax-vmin)+vmin;
	*(vy+i*ysize*zsize+j*zsize+k)=(float)random()/(float)RAND_MAX*(vmax-vmin)+vmin;
	*(vz+i*ysize*zsize+j*zsize+k)=(float)random()/(float)RAND_MAX*(vmax-vmin)+vmin;
	*(bx+i*ysize*zsize+j*zsize+k)=(float)random()/(float)RAND_MAX*(bmax-bmin)+bmin;
	*(by+i*ysize*zsize+j*zsize+k)=(float)random()/(float)RAND_MAX*(bmax-bmin)+bmin;
	*(bz+i*ysize*zsize+j*zsize+k)=(float)random()/(float)RAND_MAX*(bmax-bmin)+bmin;
      }}}


  for (l=0; l<1000000000; l++) {
    stat1=compuvstat(density, dp_dx, dp_dy, dp_dz, bx, by, bz, vx, vy, vz,
		     xsize, ysize, zsize, xsize, ysize, zsize, 0, 0, 0);
    printf("ITERATION: %i    STAT: %f \n",l,stat1);

    for (i=0;i<xsize;i++){
      stat1=compuvstat(density, dp_dx, dp_dy, dp_dz, bx, by, bz, vx, vy, vz,
		       xsize, ysize, zsize, xsize, ysize, zsize, 0, 0, 0);
      printf("PIXEL ROW %i   STAT: %f \n",i,stat1);
      for (j=0;j<ysize;j++){
	for (k=0;k<zsize;k++) {
	  //printf("\n NEW PIXEL! %i %i %i \n",i,j,k);
	  statold=compuvstat(density, dp_dx, dp_dy, dp_dz, bx, by, bz, vx, vy, vz,
			     xsize, ysize, zsize,
			     MIN(5,xsize-i+2), MIN(5,ysize-j+2), MIN(5,zsize-k+2), 
			     MAX(0,i-2),MAX(0,j-2),MAX(0,k-2));

	  tempfl=*(vx+i*ysize*zsize+j*zsize+k);
	  *(vx+i*ysize*zsize+j*zsize+k)+=(float)random()/(float)RAND_MAX*vstep*2-vstep;
	  statnew=compuvstat(density, dp_dx, dp_dy, dp_dz, bx, by, bz, vx, vy, vz,
			     xsize, ysize, zsize,
			     MIN(5,xsize-i+2), MIN(5,ysize-j+2), MIN(5,zsize-k+2), 
			     MAX(0,i-2),MAX(0,j-2),MAX(0,k-2));
	  if (statnew>statold) {*(vx+i*ysize*zsize+j*zsize+k)=tempfl;} else {statold=statnew;}
	  tempfl=*(vy+i*ysize*zsize+j*zsize+k);
	  *(vy+i*ysize*zsize+j*zsize+k)+=(float)random()/(float)RAND_MAX*vstep*2-vstep;
	  statnew=compuvstat(density, dp_dx, dp_dy, dp_dz, bx, by, bz, vx, vy, vz,
			     xsize, ysize, zsize,
			     MIN(5,xsize-i+2), MIN(5,ysize-j+2), MIN(5,zsize-k+2), 
			     MAX(0,i-2),MAX(0,j-2),MAX(0,k-2));
	  if (statnew>statold) {*(vy+i*ysize*zsize+j*zsize+k)=tempfl;} else {statold=statnew;}
	  tempfl=*(vz+i*ysize*zsize+j*zsize+k);
	  *(vz+i*ysize*zsize+j*zsize+k)+=(float)random()/(float)RAND_MAX*vstep*2-vstep;
	  statnew=compuvstat(density, dp_dx, dp_dy, dp_dz, bx, by, bz, vx, vy, vz,
			     xsize, ysize, zsize,
			     MIN(5,xsize-i+2), MIN(5,ysize-j+2), MIN(5,zsize-k+2), 
			     MAX(0,i-2),MAX(0,j-2),MAX(0,k-2));
	  if (statnew>statold) {*(vz+i*ysize*zsize+j*zsize+k)=tempfl;} else {statold=statnew;}
	  tempfl=*(bx+i*ysize*zsize+j*zsize+k);
	  *(bx+i*ysize*zsize+j*zsize+k)+=(float)random()/(float)RAND_MAX*bstep*2-bstep;
	  statnew=compuvstat(density, dp_dx, dp_dy, dp_dz, bx, by, bz, vx, vy, vz,
			     xsize, ysize, zsize,
			     MIN(5,xsize-i+2), MIN(5,ysize-j+2), MIN(5,zsize-k+2), 
			     MAX(0,i-2),MAX(0,j-2),MAX(0,k-2));
	  if (statnew>statold) {*(bx+i*ysize*zsize+j*zsize+k)=tempfl;} else {statold=statnew;}
	  tempfl=*(by+i*ysize*zsize+j*zsize+k);
	  *(by+i*ysize*zsize+j*zsize+k)+=(float)random()/(float)RAND_MAX*bstep*2-bstep;
	  statnew=compuvstat(density, dp_dx, dp_dy, dp_dz, bx, by, bz, vx, vy, vz,
			     xsize, ysize, zsize,
			     MIN(5,xsize-i+2), MIN(5,ysize-j+2), MIN(5,zsize-k+2), 
			     MAX(0,i-2),MAX(0,j-2),MAX(0,k-2));
	  if (statnew>statold) {*(by+i*ysize*zsize+j*zsize+k)=tempfl;} else {statold=statnew;}
	  tempfl=*(bz+i*ysize*zsize+j*zsize+k);
	  *(bz+i*ysize*zsize+j*zsize+k)+=(float)random()/(float)RAND_MAX*bstep*2-bstep;
	  statnew=compuvstat(density, dp_dx, dp_dy, dp_dz, bx, by, bz, vx, vy, vz,
			     xsize, ysize, zsize,
			     MIN(5,xsize-i+2), MIN(5,ysize-j+2), MIN(5,zsize-k+2), 
			     MAX(0,i-2),MAX(0,j-2),MAX(0,k-2));
	  if (statnew>statold) {*(bz+i*ysize*zsize+j*zsize+k)=tempfl;} else {statold=statnew;}
	}}}


    divgrad(bx,by,bz,gradb,xsize,ysize,zsize,delt);

    for (i=0;i<xsize;i++) {
      for (j=0;j<ysize;j++) {
	*(btwo+i*ysize+j)=0;*(vtwo+i*ysize+j)=0;
	*(bxtwo+i*ysize+j)=0;*(vxtwo+i*ysize+j)=0;
	*(mass+i*ysize+j)=0;
	for (k=0;k<zsize;k++) {
	  *(babs+i*ysize*zsize+j*zsize+k)=
	    sqrt(pow(*(bx+i*ysize*zsize+j*zsize+k),2)+
		 pow(*(by+i*ysize*zsize+j*zsize+k),2)+
		 pow(*(bz+i*ysize*zsize+j*zsize+k),2));
	  *(btwo+i*ysize+j)+=*(babs+i*ysize*zsize+j*zsize+k);
	  *(bxtwo+i*ysize+j)+=*(bx+i*ysize*zsize+j*zsize+k);
	  *(vabs+i*ysize*zsize+j*zsize+k)=
	    sqrt(pow(*(vx+i*ysize*zsize+j*zsize+k),2)+
		 pow(*(vy+i*ysize*zsize+j*zsize+k),2)+
		 pow(*(vz+i*ysize*zsize+j*zsize+k),2));
	  *(vtwo+i*ysize+j)+=*(vabs+i*ysize*zsize+j*zsize+k);
	  *(vxtwo+i*ysize+j)+=*(vx+i*ysize*zsize+j*zsize+k);
	  *(mass+i*ysize+j)+=*(gradb+i*ysize*zsize+j*zsize+k);
	}}}

    sprintf(filename,"3D_b_magnitude_%i.fits",l);
    plot3dfits(env, babs, filename);
    sprintf(filename,"3D_v_magnitude_%i.fits",l);
    plot3dfits(env, vabs, filename);
    sprintf(filename,"2D_b_magnitude_%i.fits",l);
    plotfits(env, btwo, filename);
    sprintf(filename,"2D_v_magnitude_%i.fits",l);
    plotfits(env, vtwo, filename);
    sprintf(filename,"2D_bx_%i.fits",l);
    plotfits(env, bxtwo, filename);
    sprintf(filename,"2D_vx_%i.fits",l);
    plotfits(env, vxtwo, filename);
    sprintf(filename,"2D_mass_%i.fits",l);
    plotfits(env, mass, filename);
    
    
    
  }
}


float compuvstat(float *density, float *dp_dx, float *dp_dy, float *dp_dz, 
		 float *bx, float *by, float *bz,
		 float *vx, float *vy, float *vz,
		 int xsize, int ysize, int zsize,
		 int xs, int ys, int zs,
		 int xo, int yo, int zo) {
  //printf("%i %i %i %i %i %i %i %i %i \n",xsize,ysize,zsize,xs,ys,zs,xo,yo,zo);

  float delt=1;
  float statbb, statb1, statb2, statb3;
  float statv0, statv1, statv2, statv3;
  float tempfl1, tempfl2;
  int i,j,k;
  float *dvx_dx, *dvx_dy, *dvx_dz;
  float *dvy_dx, *dvy_dy, *dvy_dz;
  float *dvz_dx, *dvz_dy, *dvz_dz;
  float *dbx_dx, *dbx_dy, *dbx_dz;
  float *dby_dx, *dby_dy, *dby_dz;
  float *dbz_dx, *dbz_dy, *dbz_dz;
  dbx_dx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dbx_dy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dbx_dz=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dby_dx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dby_dy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dby_dz=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dbz_dx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dbz_dy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dbz_dz=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dvx_dx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dvx_dy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dvx_dz=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dvy_dx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dvy_dy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dvy_dz=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dvz_dx=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dvz_dy=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  dvz_dz=(float*)calloc(xsize*ysize*zsize,sizeof(float));
  gradients(vx,dvx_dx,dvx_dy,dvx_dz,xs,ys,zs,xo,yo,zo,delt);
  gradients(vy,dvy_dx,dvy_dy,dvy_dz,xs,ys,zs,xo,yo,zo,delt);
  gradients(vz,dvz_dx,dvz_dy,dvz_dz,xs,ys,zs,xo,yo,zo,delt);
  gradients(bx,dbx_dx,dbx_dy,dbx_dz,xs,ys,zs,xo,yo,zo,delt);
  gradients(by,dby_dx,dby_dy,dby_dz,xs,ys,zs,xo,yo,zo,delt);
  gradients(bz,dbz_dx,dbz_dy,dbz_dz,xs,ys,zs,xo,yo,zo,delt);
  
  statb1=0; statb2=0; statb3=0; statbb=0; statv0=0; statv1=0; statv2=0; statv3=0;
  for (i=2+xo;i<xs+xo-2;i++){
    for (j=2+yo;j<ys+yo-2;j++){
      for (k=2+zo;k<zs+zo-2;k++) {
	statb1=statb1+pow((*(dbz_dy+i*ysize*zsize+j*zsize+k)) - (*(dby_dz+i*ysize*zsize+j*zsize+k)),2);
	statb2=statb2+pow((*(dbx_dz+i*ysize*zsize+j*zsize+k)) - (*(dbz_dx+i*ysize*zsize+j*zsize+k)),2);
	statb3=statb3+pow((*(dby_dx+i*ysize*zsize+j*zsize+k)) - (*(dbx_dy+i*ysize*zsize+j*zsize+k)),2);
	statbb=statbb+*(dbx_dx+i*ysize*zsize+j*zsize+k)+*(dby_dy+i*ysize*zsize+j*zsize+k)+
	  *(dbz_dz+i*ysize*zsize+j*zsize+k);
	
	statv0=statv0+pow(*(dvx_dx+i*ysize*zsize+j*zsize+k)+*(dvy_dy+i*ysize*zsize+j*zsize+k)+
			  *(dvz_dz+i*ysize*zsize+j*zsize+k),2);
	statv1=statv1+pow(((*(vx+i*ysize*zsize+j*zsize+k))*(*dvx_dx+i*ysize*zsize+j*zsize+k))+
			  ((*(vy+i*ysize*zsize+j*zsize+k))*(*dvx_dy+i*ysize*zsize+j*zsize+k))+
			  ((*(vz+i*ysize*zsize+j*zsize+k))*(*dvx_dz+i*ysize*zsize+j*zsize+k))+
			  (1/(*density+i*ysize*zsize+j*zsize+k)*(*dp_dx+i*ysize*zsize+j*zsize+k))-
			  (*(bx+i*ysize*zsize+j*zsize+k)),2);
	statv2=statv2+pow(((*(vx+i*ysize*zsize+j*zsize+k))*(*dvy_dx+i*ysize*zsize+j*zsize+k))+
			  ((*(vy+i*ysize*zsize+j*zsize+k))*(*dvy_dy+i*ysize*zsize+j*zsize+k))+
			  ((*(vz+i*ysize*zsize+j*zsize+k))*(*dvy_dz+i*ysize*zsize+j*zsize+k))+
			  (1/(*density+i*ysize*zsize+j*zsize+k)*(*dp_dy+i*ysize*zsize+j*zsize+k))-
			  (*(by+i*ysize*zsize+j*zsize+k)),2);
	statv3=statv3+pow(((*(vx+i*ysize*zsize+j*zsize+k))*(*dvz_dx+i*ysize*zsize+j*zsize+k))+
			  ((*(vy+i*ysize*zsize+j*zsize+k))*(*dvz_dy+i*ysize*zsize+j*zsize+k))+
			  ((*(vz+i*ysize*zsize+j*zsize+k))*(*dvz_dz+i*ysize*zsize+j*zsize+k))+
			  (1/(*density+i*ysize*zsize+j*zsize+k)*(*dp_dz+i*ysize*zsize+j*zsize+k))-
			  (*(bz+i*ysize*zsize+j*zsize+k)),2);
	
      }}}
  //printf("statb1 %f  statb2 %f  statb3 %f \n", statb1, statb2, statb3);
  //printf("statv1 %f  statv2 %f  statv3 %f \n", statv1, statv2, statv3);
  //printf("statv0 %f  statbb %f  \n", statv0, statbb);
  //printf("statTOT %f  \n", statb1+statb2+statb3+statv0+statv1+statv2+statv3);
  free(dbx_dx);free(dbx_dy);free(dbx_dz);
  free(dby_dx);free(dby_dy);free(dby_dz);
  free(dbz_dx);free(dbz_dy);free(dbz_dz);
  free(dvx_dx);free(dvx_dy);free(dvx_dz);
  free(dvy_dx);free(dvy_dy);free(dvy_dz);
  free(dvz_dx);free(dvz_dy);free(dvz_dz);  
  
  return statb1+statb2+statb3+statv0+statv1+statv2+statv3;

}
