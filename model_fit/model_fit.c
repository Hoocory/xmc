#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include "nr.h"
#include "nrutil.h"
#include <limits.h>
#include "model_fit.h"
#include "xmc_random.h"
#include <fitsio.h>
#include <fitsio2.h>
#include <sys/types.h>
#include <sys/time.h>
#include <sys/resource.h>
#include <readline/readline.h>
#include <readline/history.h>
#include "cpgplot.h"
#include "mpiexists.h"
#ifdef MPI
#include <mpi.h>
#endif

/* Modern 64-bit compilers need readline prototypes so char * returns are not truncated. */
#define XMC_LINE_HAS_TEXT(line) ((line) != NULL && strcmp((line), "") != 0)

EMap_Bilinear_Interp_Type MNC_Bilinear_Interp;
/*acis instrumental lines*/
char *acislname[]={"Alka","SiKa","SiKb","AuMa","AuMb","AuMc","RuLa","RuLb","NiKa1","CuKa","NiKb","AuLl","AuLa1"};
float acislenergy[]={1.487,1.740,1.836,2.123,2.200,2.404,2.559,2.683,7.478,8.048,8.265,8.494,9.713};

double cmfunc(float*,int,float*,photon_struct*,photon_struct*,mc_struct*,model_struct*,mode_struct*,photon_struct*,int*);

int make_model(float*,int,float*,model_struct*,mode_struct*,photon_struct*,photon_struct*,mc_struct*);

void write_anim(photon_struct*, int*, int*, mc_struct*,mode_struct*);

int get_photon(float params[],int nparams, event_struct *event, model_struct *mo,
               int nc,int *sc, mc_struct *mc,float *rc) {
  int l_index; float r,thetaangle,phiangle,sinthetaangle;
  int r_index;
  unsigned long pickd; int idum=1;
  int good;
  float tempx, tempy;

  *sc=0;
  if (mo->comp[nc].aspec>=0 || mo->comp[nc].aspec==-mo->cluster ||
      mo->comp[nc].aspec==-mo->photon || mo->comp[nc].aspec==-mo->trbetars) {

    if (mo->comp[nc].aspec!=-mo->cluster && mo->comp[nc].aspec!=-mo->photon 
       && mo->comp[nc].aspec!=-mo->trbetars) {
  /* CHOOSE WAVELENGTH  */
      if (mo->usmc==1) { 
        good=get_photon_userspectralmc(event,mo);
        if (good==1) goto badphoton;
      } else {
        hunt(mo->modellambdagrid[nc]-1,NMODELENERGIES,xmc_random(),&l_index);  
        if (l_index==NMODELENERGIES) l_index--;
        if (l_index) l_index--;
        event->lambda=*(mo->lambdagrid+l_index)+(xmc_random()*((float)mc->maxwave-(float)mc->minwave)/((float)NMODELENERGIES));
        if (mo->vbroaden!=0.) {
          event->lambda=event->lambda+gasdev(&idum)*(mo->vbroaden)/(C_LIGHT/1e5)*(event->lambda);
        }
      }
    }
    
  /* CHOOSE PHI AND PSI */
    if (mo->ptu[nc]==1) {
      event->phi=mo->pta[nc]*ARCSEC;
      event->psi=mo->ptb[nc]*ARCSEC;
    } else
    if (mo->ptu[nc]==2) {
      /*      event->phi=mc->minphi+(mc->maxphi-mc->minphi)*xmc_random();
	      event->psi=mc->minpsi+(mc->maxpsi-mc->minpsi)*xmc_random(); */
      //      fprintf(stderr, "maxphi, maxpsi %f %f\n",mc->maxphi,mc->maxpsi);
      // edited 2015-08-31 to only choose phi/psi within user-specified cuts
      event->phi=mc->phicutlow+(mc->phicuthigh-mc->phicutlow)*xmc_random();
      event->psi=mc->psicutlow+(mc->psicuthigh-mc->psicutlow)*xmc_random();
    } else 
    if (mo->ptu[nc]==3) {
      phiangle = xmc_phi_random ();
      sinthetaangle = xmc_sintheta_random ();
/*       r=sqrt((((float)random())/LONG_MAX))*mo->ptr[nc]; */
      r=pow(xmc_random(),1.0/3.0)*mo->ptr[nc];
      event->phi=(mo->pta[nc]+r*sin(phiangle)*sinthetaangle)*ARCSEC;
      event->psi=(mo->ptb[nc]+r*cos(phiangle)*sinthetaangle)*ARCSEC;
    } else 
    if (mo->ptu[nc]==4) {
      phiangle = xmc_phi_random ();
      sinthetaangle = xmc_sintheta_random ();
      r=mo->ptr[nc];
      event->phi=(mo->pta[nc]+r*sin(phiangle)*sinthetaangle)*ARCSEC;
      event->psi=(mo->ptb[nc]+r*cos(phiangle)*sinthetaangle)*ARCSEC;
    } else
    if (mo->ptu[nc]==5) {
      phiangle = xmc_phi_random ();
      sinthetaangle = xmc_sintheta_random ();
      hunt(mo->ptrgrid[nc]-1,MAXRBETA,xmc_random(),&l_index);  
      if (l_index==MAXRBETA) l_index--;
      if (l_index) l_index--;
      r=(float)l_index;
      event->phi=(mo->pta[nc]+r*sin(phiangle)*sinthetaangle)*ARCSEC;
      event->psi=(mo->ptb[nc]+r*cos(phiangle)*sinthetaangle)*ARCSEC;
    } else
    if (mo->ptu[nc]==6) {
      phiangle = xmc_phi_random ();
      thetaangle = xmc_theta_random ();
      sinthetaangle = sin(thetaangle);
      hunt(mo->ptrgrid[nc]-1,MAXR,xmc_random(),&l_index);  
      if (l_index==MAXR) l_index--;
      if (l_index) l_index--;
      r=(float)l_index;
      if (r > mo->res.rcool && mo->res.rcool > 0.) {
	hunt(mo->res.ambient-1,NMODELENERGIES,xmc_random(),&l_index);  
	if (l_index==NMODELENERGIES) l_index--;
	if (l_index) l_index--;
	event->lambda=*(mo->lambdagrid+l_index)+((float)xmc_random()*((float)mc->maxwave-(float)mc->minwave)/((float)NMODELENERGIES));
      }
      if (mo->res.rsswitch==1) {
        resonantscatter(&r,&event->lambda,&thetaangle,&phiangle,mo,sc);
      }
      event->phi=(mo->pta[nc]+r*sin(phiangle)*sinthetaangle)*ARCSEC;
      event->psi=(mo->ptb[nc]+r*cos(phiangle)*sinthetaangle)*ARCSEC;
    } else
    if (mo->ptu[nc]==8) {
      if (mo->ptv[nc]==0) {
	pickd=(unsigned long)(xmc_random()*(float)(mo->es.nphotons[0]));
      } else {
	pickd=(unsigned long)(xmc_random()*(float)mo->es.nphotons[mo->ptv[nc]]+(float)mo->es.nphotons[mo->ptv[nc]-1]);
      }
/*        r=sqrt((*(mo->es.psi+pickd))*(*(mo->es.psi+pickd))+(*(mo->es.phi+pickd))*(*(mo->es.phi+pickd))); */
/*        phiangle=atan2(-(*(mo->es.psi+pickd))*ARCSEC,(*(mo->es.phi+pickd))*ARCSEC); */
/*        event->phi=(mo->pta[nc]+r*cos(phiangle+mo->ptr[nc]*M_PI/180.-M_PI/2.))*ARCSEC; */
/*        event->psi=(mo->ptb[nc]+r*sin(phiangle+mo->ptr[nc]*M_PI/180.-M_PI/2.))*ARCSEC; */
      event->phi=(*(mo->es.phi+pickd)*ARCSEC);
      event->psi=(*(mo->es.psi+pickd)*ARCSEC);
    } else
    if (mo->ptu[nc]==9) {
      if (mo->ptv[nc]==0) {
	pickd=(unsigned long)(xmc_random()*(float)mo->es.nphotons[0]);
      } else {
	pickd=(unsigned long)(xmc_random()*(float)mo->es.nphotons[mo->ptv[nc]])+(float)mo->es.nphotons[mo->ptv[nc]-1];
	}
      event->phi=(*(mo->es.phi+pickd)*ARCSEC);
      event->psi=(*(mo->es.psi+pickd)*ARCSEC);
      event->lambda=(*(mo->es.lambda+pickd));
    } else

    /* t vs r model */
    if (mo->ptu[nc]==10) {
      phiangle = xmc_phi_random ();
      thetaangle = xmc_theta_random ();
      sinthetaangle = sin(thetaangle);
      hunt(mo->ptrgrid[nc]-1,MAXR,xmc_random(),&r_index);  
      if (r_index==MAXR) r_index--;
      if (r_index) r_index--;
      r=(float)r_index;
      /* choose wavelength*/
      hunt(mo->res.tempwave[r_index]-1,NMODELENERGIES,xmc_random(),&l_index);  
      if (l_index==NMODELENERGIES) l_index--;
      if (l_index) l_index--;
      event->lambda=*(mo->lambdagrid+l_index)+((float)xmc_random()*((float)mc->maxwave-(float)mc->minwave)/((float)NMODELENERGIES));
      
      /* resonant scatter*/
      if (mo->res.rsswitch==1) {
	resonantscatter(&r,&event->lambda,&thetaangle,&phiangle,mo,sc);
      }

      event->phi=(mo->pta[nc]+r*sin(phiangle)*sinthetaangle)*ARCSEC;
      event->psi=(mo->ptb[nc]+r*cos(phiangle)*sinthetaangle)*ARCSEC;
      
    } else

    if (mo->ptu[nc]==11) {
      r=gasdev(&idum);
      phiangle = xmc_phi_random ();
      event->phi=(mo->pta[nc]+mo->ptr[nc]*r*cos(phiangle))*ARCSEC;
      event->psi=(mo->ptb[nc]+mo->ptr[nc]*r*sin(phiangle))*ARCSEC;
    } else

    if (mo->ptu[nc]==12) {
      r=gasdev(&idum);
      phiangle = xmc_phi_random ();
      event->phi=(mo->pta[nc]+mo->ptc[nc]*cos(mo->ptp[nc])+mo->ptr[nc]*r*cos(phiangle))*ARCSEC;
      event->psi=(mo->ptb[nc]+mo->ptc[nc]*sin(mo->ptp[nc])+mo->ptr[nc]*r*sin(phiangle))*ARCSEC;

    } else
    if (mo->ptu[nc]==13) {
      phiangle = xmc_phi_random ();
      sinthetaangle = xmc_sintheta_random ();
      r=pow((xmc_random()*(pow(mo->ptv[nc],3.0)-pow(mo->ptr[nc],3.0))+
	     pow(mo->ptr[nc],3.0)),1.0/3.0);
      event->phi=(mo->pta[nc]+r*sin(phiangle)*sinthetaangle)*ARCSEC;
      event->psi=(mo->ptb[nc]+r*cos(phiangle)*sinthetaangle)*ARCSEC;
    } else
    if (mo->ptu[nc]==14) {
      r=gasdev(&idum);
      tempx=r*mo->ptr[nc];
      r=gasdev(&idum);
      tempy=r*mo->ptr[nc];
      event->phi=(mo->pta[nc]+tempx)*ARCSEC;
      event->psi=(mo->ptb[nc]+tempy)*ARCSEC;
    }

    *rc=r;
  }
  else {
    event->lambda=-1.0;
    if (mo->comp[nc].aspec==-mo->rgsback ||
	mo->comp[nc].aspec==-mo->acisback || 
	mo->comp[nc].aspec==-mo->epicback) event->lambda=-2.0;
     event->phi=0.0;
    event->psi=0.0;

  }

  return(0);
 badphoton:;
  return(1);

}

void allocate_model (model_struct *mo,mc_struct *mc,mode_struct *mode) {
 int i, j; float tenergygrid[NMODELENERGIES+1];
// long ii;
// float tempf1,tempf2;
// char tempstring[4096], line[4096];
// FILE *indafile;

 for (i=0;i<10;i++) {
 mo->rgsb[i].betaarray=(float*)malloc(mc->nbeta*sizeof(float)); 
 mo->rgsb[i].calibarray=(float*)malloc(NCALIB*sizeof(float)); 
 mo->rgsb[i].calibarrayx=(float*)malloc(NCALIB*sizeof(float)); 
 mo->rgsb[i].xdsparray=(float*)malloc(mc->nxdsp*sizeof(float)); 
 mo->rgsb[i].pharray=(float*)malloc(mc->nph*sizeof(float)); 
 mo->rgsb[i].ph2array=(float*)malloc(mc->nph*sizeof(float)); 
 mo->rgsb[i].noisearray=(float*)malloc(mc->nph*sizeof(float)); 
 }

/*  if (mode->instrument==3 || mode->instrument==1) { */
 for (i=0;i<10;i++) {
   mo->epicb[i].particlearray=(float*)malloc(mc->nph*sizeof(float)); 
   mo->epicb[i].noisearray=(float*)malloc(mc->nph*sizeof(float));
   if (mode->instrument==1)  {
    for (j=0;j<ACISNLINE;j++) {
      mo->epicb[i].linearray[j]=acislenergy[j];
    }
    mo->epicb[i].particlearray2=(float*)malloc(mc->nph*sizeof(float));
   }
 }
/*  } */
 /*if (mode->instrument==1) {
   ii=0;
   sprintf(tempstring,"%s/chandra_mc/s1.txt",getenv("XMCDIR"));
   indafile=fopen(tempstring,"r");
   while (fgets(line,4096,indafile)) {
     sscanf(line,"%f %f",&tempf1,&tempf2);
     // using the name ph2array for s1 chips 
     if ((((int)tempf1)%mc->phrebin)==0 && 
         ii<mc->nph) {
     *(mo->rgsb.ph2array+ii)=tempf2;
      ii++;
     }
   }
   fclose(indafile);

   ii=0;
   sprintf(tempstring,"%s/chandra_mc/s2.txt",getenv("XMCDIR"));
   indafile=fopen(tempstring,"r");
   while (fgets(line,4096,indafile)) {
      sscanf(line,"%f %f",&tempf1,&tempf2);
      // using the name pharray for front illuminated chips 
      if ((((int)tempf1)%mc->phrebin)==0 && 
          ii<mc->nph) {
      *(mo->rgsb.pharray+ii)=tempf2;
       ii++;
      }
   }
   fclose(indafile);

   ii=0;
   sprintf(tempstring,"%s/chandra_mc/s3.txt",getenv("XMCDIR"));
   indafile=fopen(tempstring,"r");
   while (fgets(line,4096,indafile)) {
      sscanf(line,"%f %f",&tempf1,&tempf2);
      // using the name noisearray for s3 illuminated chips 
      if ((((int)tempf1)%mc->phrebin)==0 && 
          ii<mc->nph) {
        *(mo->rgsb.noisearray+ii)=tempf2;
        ii++;
      }
   }
   fclose(indafile);
 } */

 for (i=0;i<36;i++) {
   mo->ltphoto[i]=(float*)malloc(NMODELENERGIES*sizeof(float));
 }
 mo->ltabundance[0]=-1.;
 mo->ltabundance[1]=-1.;
 mo->ltabundance[2]=-1.;
 mo->ltabundance[3]=-1.;
 mo->ltabundance[4]=-1.;
 mo->ltabundance[5]=-1.;
 mo->ltabundance[6]=-1.;
 mo->ltabundance[7]=-1.;
 mo->ltabundance[8]=-1.;
 mo->ltabundance[9]=-1.;
 mo->ltabundance[10]=-1.;
 mo->ltabundance[11]=-1.;

/*  mo->ltiphoto=(float*)malloc(NMODELENERGIES*1000*7*sizeof(float)); */

 for (i=0;i<NCOMP;i++) {
   mo->modellambdagrid[i]=(float*)malloc(NMODELENERGIES*sizeof(float));
 }

 for (i=0;i<NMODELENERGIES;i++) 
   mo->lambdagrid[i]=mc->minwave+(mc->maxwave-mc->minwave)*((float)i)/(NMODELENERGIES-1);
   for (i=1;i<NMODELENERGIES;i++) {
     mo->energygrid[i]=(HC/mo->lambdagrid[i-1]+HC/mo->lambdagrid[i])/2.;
   }
   mo->energygrid[0]=mo->energygrid[1]-(mo->energygrid[2]-mo->energygrid[1]);
   mo->energygrid[NMODELENERGIES]=mo->energygrid[NMODELENERGIES-1]+
                                 (mo->energygrid[NMODELENERGIES-1]-mo->energygrid[NMODELENERGIES-2]);
   for (i=0;i<NMODELENERGIES+1;i++) {
     tenergygrid[i]=mo->energygrid[NMODELENERGIES+1-1-i];
   }
   for (i=0;i<NMODELENERGIES+1;i++) {
      mo->energygrid[i]=tenergygrid[i];
   }
   /* extra grid points for cluster cooling */
   for (i=1;i<NMODELENERGIES+1;i++) {
     mo->energygrid[NMODELENERGIES+i]=mo->energygrid[NMODELENERGIES]+(mo->energygrid[NMODELENERGIES]-mo->energygrid[NMODELENERGIES-1])*3.0*((float)i);
   }
}


int realmain(int seed) {
  mc_struct mc;
  photon_struct model;
  photon_struct data;
  photon_struct modela;
  photon_struct modelb;
  photon_struct bootdata;
  model_struct mo;
  mode_struct mode;
  photon_struct back;
  float minw,maxw,posx,posy;
  int lineidva;
  unsigned long nbad;
  double annealfactor;
  int win;
  unsigned long mmm;
  float initfrac;
  unsigned long prbit;
  unsigned long nlsteps;
  float threshold;
  double tempcm,prtempcm,prmasterstat,masterstat;
  float x,y,z,x_prime,y_prime,z_prime; 
  unsigned long i,k; long ndiv,step,mindiv,maxdiv,id; 
  int skipaa;
  float params[MAXPARAMS]; float cparams[MAXPARAMS]; int nparams; float  dW;
  float FF;
  int firsttime;
  int errfac; float tempff[MAXPARAMS],tempfg[MAXPARAMS], tempfh[MAXPARAMS]; int tempfi[MAXPARAMS]; int ffstep;
  float stepp[MAXPARAMS];
  int frozen[MAXPARAMS];
  float minstp[MAXPARAMS];
  float maxstp[MAXPARAMS];
  int parstp[MAXPARAMS];
  int logstp[MAXPARAMS];
  int numstp[MAXPARAMS];
  int ng, kk, totalsteps,concen;
  FILE *indafile, *indafilm, *indafils, *indafilc, *indafilst, *fileptr; FILE *inbafile;
  long templd1;
  float *deconvolvearray,*deconvolve2array, *deconvolve5array, *deconvolve3array, *deconvolve4array, *tempdeconvolve,*temp3deconvolve, *tempphi,*temppsi,*templambda;
  double *meanvalue, *sigmavalue; double sumf, flocal, flocal2;
  int *changed;
  double templf1; int ndiml, ndimg;
  int *trgs, *ty, *tph, *tbeta;
  float *twave, *txdsp, *tazim;
  int *tbinned_a;
  int *tbinned_b;
  long *tbinned_c;
  char line[4096]; char line2[4096];
  int tempx,tempy,tempph,temprgs;
  char temps1[4096];
  char temps2[4096];
  char temps3[4096];
  char tempstring[4096];
  float tempf1,tempf2,tempf3,tempf4,tempf5,tempf6;
  int tempd1,tempd2,tempd3, d,e,f,g,h,ia,ib,ii,jj,mm,nn,ybest,ysecondbest; 
  int c;
  int nxspec, filecounter; char *tempptr1, *tempptr2;
  float ovstep,cuovstep; int ndstep, cundstep;
  char *tempptr[2];
  int ndelimeters,nmodels, mspec, aspec, spat, special, background, recognized;
  int tempncomponents;
  int reclength,idum;
  long mode_verb, mode_event;
  int mod[MAXMODELS];
  int del[MAXMODELS];
  comp_struct tempcomp[NCOMP];
  float **p; float *yt; int batch; int notredoall;
  unsigned long jjjj;
  float ftol; 
  int nfunk; float ymin,ysecondmin; int ilow; float pick;
  float **pa; 
  char *tempptr3, *tempptr4;
  unsigned long cut; int good; event_struct tev;
  int rgsmode; float tempmax;
  double tempdoub; int nobackgrounddecon;
  float cmval[10000];
  float dcmval[10000];
  float cmmatrix[100][100];
  float par1val[1000];
  float par2val[1000];
//  int itemp;
  int lastbatch;
  struct timeval tp, tpa; 
  struct timezone tzp; 
  float frac, kstemp,kssig,cmtemp,cmsig;
  int nb;
  float preoversim;
  unsigned long nel;
 
  #ifdef MPI
  MPI_Status mpistatus;
  int mpistep;
  int mpistepo;
  int mpimessage;

  MPI_Comm_size(MPI_COMM_WORLD, &mode.mpisize);
  MPI_Comm_rank(MPI_COMM_WORLD, &mode.mpirank);
  mpimessage=0;

  int tempdd5;
  char *tempptr5;
  int tempmode[4096];
  char temps4[4096];
  #endif

  /* Initialize structures to zero to prevent garbage pointer access */
  memset(&model, 0, sizeof(photon_struct));
  memset(&data, 0, sizeof(photon_struct));
  memset(&mo, 0, sizeof(model_struct));
  memset(&mc, 0, sizeof(mc_struct));
  memset(&mode, 0, sizeof(mode_struct));
  memset(&back, 0, sizeof(photon_struct));

  srand(seed);
  srand48(seed);
  idum=-random();
  fprintf(stderr, "%i %f %f %f\n",idum,gasdev(&idum),xmc_random(),drand48());

  tempcm=0.;

/*   sprintf(tempstring,"%s/spectral/manager/                                                                                                                                                                                    ",getenv("HEADAS")); */
/*   fpsolr_("angr",&itemp); */
/*   printf("aa: %d\n",itemp); */
 /*  sprintf(tempstring,"%s/xspec/spectral/xspec/manager/                                                                                                                                                                                    ",getenv("XMCDIR")); */
/*   fpdatd_(tempstring); */
/*   fpxsct_("bcmc",&itemp); */
  fninit_(); 

/* Allocate resonant scatter arrays*/
  mo.res.dmdensity=dmatrix(1,2,1,NRS);
  mo.res.hydro=dmatrix(1,5,1,NRS);
  mo.res.dmgrid=dvector(1,NRS);

/*    for (c=0;c<NRS+1;c++) { */
/*      if (((mo.res.tempwave[c])=(float*)malloc(sizeof(float)*NMODELENERGIES))==NULL) { */
/*        fprintf(stderr,"can't allocate cluster response.\n");} */
/*    } */

/* ALLOCATE STATISTICS */
  pa=matrix(0,MAXEPARAMS-1,0,MAXPARAMS-1);
  p=matrix(1,MAXPARAMS+1,1,MAXPARAMS);
  yt=vector(1,MAXPARAMS);


#ifdef MPI
  for (mpistepo=0;mpistepo<mode.mpisize;mpistepo++) {
    if (mode.mpirank==0) fprintf(stderr,"\n"); 
    if (mode.mpirank==0) fprintf(stderr," X-ray Instrument (0=XMM-RGS, 1=Chandra, 2=Toy, 3=EPIC): ");
    if (mode.mpirank==0) {
      tempptr2=readline(""); 
      if (tempptr2==NULL) return(1);
      sprintf(temps1,"%s",tempptr2); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) tempmode[0]=atoi(tempptr2); 
      for (mpistep=1;mpistep<mode.mpisize;mpistep++) {
        MPI_Send(&tempmode[0],1,MPI_INT,mpistep,4096,MPI_COMM_WORLD);
	//mpimessage++;
      }
    } else {
      MPI_Recv(&tempmode[0],1,MPI_INT,0,4096,MPI_COMM_WORLD,&mpistatus);
    }
    if (tempmode[0]!=0 && tempmode[0]!=1 && tempmode[0]!=2 && tempmode[0]!=3) {
      fprintf(stderr,"Invalid instrument number.\n");
      return(1);
    }
    if (tempmode[0]==1) {
     if (mode.mpirank==0) {
       fprintf(stderr," Detector map: ");
       tempptr2=readline("");
       if (tempptr2==NULL) return(1);
       tempptr1=strtok(tempptr2," ");
       if (tempptr1==NULL) return(1);
       strcpy(temps2,tempptr1);
       MPI_Send(temps2,strlen(temps2),MPI_CHAR,mpistepo,3,MPI_COMM_WORLD);
       fprintf(stderr," Aimpoint (0=ACIS-I, 1=ACIS-S): ");
       tempptr2=readline("");
       if (XMC_LINE_HAS_TEXT(tempptr2)) tempmode[1]=atoi(tempptr2); else return (1);
       if (tempmode[1]!=0 && tempmode[1]!=1) return (1);
       MPI_Send(&tempmode[1],1,MPI_INT,mpistepo,4,MPI_COMM_WORLD);
     }
    }
    if (tempmode[0]==3) {
      if (mode.mpirank==0) fprintf(stderr," MOS Revolution (0=101, 1=164, 2=256, 3=310, 4=335, 5=363, 6=432, 7=536, 8=633, 9=725, 10=832, 11=925, 12=1021): ");
      if (mode.mpirank==0) {
	tempptr2=readline(""); 
	if (tempptr2==NULL) return(1);
	sprintf(temps1,"%s",tempptr2);
        if (XMC_LINE_HAS_TEXT(tempptr2)) tempmode[1]=atoi(tempptr2);
        for (mpistep=1;mpistep<mode.mpisize;mpistep++) {
          MPI_Send(&tempmode[1],1,MPI_INT,mpistep,4096,MPI_COMM_WORLD);
          //mpimessage++;
        }
      } else {
        MPI_Recv(&tempmode[1],1,MPI_INT,0,4096,MPI_COMM_WORLD,&mpistatus);
      }
      if (tempmode[1]<0 || tempmode[1]>12) return(1);

      if (mode.mpirank==0)  fprintf(stderr," PN Observing Mode (0=Extended Frame, 1=Full Frame): ");
      if (mode.mpirank==0) {
        tempptr2=readline("");
        if (tempptr2==NULL) return(1);
        sprintf(temps1,"%s",tempptr2);
        if (XMC_LINE_HAS_TEXT(tempptr2)) tempmode[2]=atoi(tempptr2);
        for (mpistep=1;mpistep<mode.mpisize;mpistep++) {
          MPI_Send(&tempmode[2],1,MPI_INT,mpistep,4096,MPI_COMM_WORLD);
          //mpimessage++;
        }
      } else {
        MPI_Recv(&tempmode[2],1,MPI_INT,0,4096,MPI_COMM_WORLD,&mpistatus);
      }
      if (tempmode[2]<0 || tempmode[2]>1) return(1);

      if (mode.mpirank==0)  fprintf(stderr," Filter (0=Thin1, 1=Thin2, 2=Medium, 3=Thick): ");
      if (mode.mpirank==0) {
        tempptr2=readline("");
        if (tempptr2==NULL) return(1);
        sprintf(temps1,"%s",tempptr2);
        if (XMC_LINE_HAS_TEXT(tempptr2)) tempmode[3]=atoi(tempptr2);
        for (mpistep=1;mpistep<mode.mpisize;mpistep++) {
          MPI_Send(&tempmode[3],1,MPI_INT,mpistep,4096,MPI_COMM_WORLD);
          //mpimessage++;
        }
      } else {
        MPI_Recv(&tempmode[3],1,MPI_INT,0,4096,MPI_COMM_WORLD,&mpistatus);
      }
      if (tempmode[3]<0 || tempmode[3]>3) return(1);
    }
    if (mode.mpirank==mpistepo) {
      mode.instrument=tempmode[0];
      mode.instrumentmode[0]=tempmode[1];
      mode.instrumentmode[1]=tempmode[2];
      mode.instrumentmode[2]=tempmode[3];    
      if (mode.instrument==1) {
        MPI_Recv(mode.acisdetfile,4096,MPI_CHAR,0,3,MPI_COMM_WORLD,&mpistatus);
        MPI_Recv(&mode.instrumentmode[0],1,MPI_INT,0,4,MPI_COMM_WORLD,&mpistatus);
      }
    }


    if (mode.mpirank==0)  fprintf(stderr," Device Type (/XWINDOW, /PS, /NULL): ");
    if (mode.mpirank==0) {
      tempptr4=readline(""); 
      if (tempptr4==NULL) return(1);
      sprintf(temps2,"%s",tempptr4);
      for (mpistep=1;mpistep<mode.mpisize;mpistep++) {
	MPI_Send(temps2,strlen(temps2),MPI_CHAR,mpistep,4096,MPI_COMM_WORLD);
	//mpimessage++;
      }
    } else {
      MPI_Recv(temps2,4096,MPI_CHAR,0,4096,MPI_COMM_WORLD,&mpistatus);
      tempptr4=temps2; 
    }
    if (mode.mpirank==mpistepo) {
      tempptr3=strdup(tempptr4);
    }
    tempptr2=tempptr3;
  }

  printf("settings: %d %d %d %d %d\n",mode.mpirank,mode.instrument,mode.instrumentmode[0],mode.instrumentmode[1],mode.instrumentmode[2]);
  printf("window: %d %s\n",mode.mpirank,tempptr2);
#endif


#ifndef MPI
  fprintf(stderr,"\n"); 
  fprintf(stderr," X-ray Instrument (0=XMM-RGS, 1=Chandra, 2=Toy, 3=EPIC): ");

  tempptr2=readline(""); 
  if (tempptr2==NULL) return(1);
  if (XMC_LINE_HAS_TEXT(tempptr2)) mode.instrument=atoi(tempptr2);
  if (mode.instrument!=0 && mode.instrument!=1 && mode.instrument!=2 && mode.instrument!=3) {
    fprintf(stderr,"Invalid instrument number.\n");
    return(1);
  }
  if (mode.instrument==1) { //enhsin
    fprintf(stderr," Detector map: ");
    tempptr2=readline("");
    if (tempptr2==NULL) return(1);
    tempptr1=strtok(tempptr2," ");
    if (tempptr1==NULL) return(1);
    strcpy(mode.acisdetfile,tempptr1);
    fprintf(stderr," Aimpoint (0=ACIS-I, 1=ACIS-S): ");
    tempptr2=readline("");
    //    tempptr2=readline("");
    if (XMC_LINE_HAS_TEXT(tempptr2)) mode.instrumentmode[0]=atoi(tempptr2); else return(1);
    if (mode.instrumentmode[0]!=0 && mode.instrumentmode[0]!=1) return(1);
  }
  if (mode.instrument==3) {

    fprintf(stderr," MOS Revolution (0=101, 1=164, 2=256, 3=310, 4=335, 5=363, 6=432, 7=536, 8=633, 9=725, 10=832, 11=925, 12=1021): ");
    tempptr2=readline(""); 
    if (tempptr2==NULL) return(1);

    if (XMC_LINE_HAS_TEXT(tempptr2)) mode.instrumentmode[0]=atoi(tempptr2);
    if (mode.instrumentmode[0]<0 || mode.instrumentmode[0]>12) return(1);
    fprintf(stderr," PN Observing Mode (0=Extended Frame, 1=Full Frame): ");

    tempptr2=readline(""); 
    if (tempptr2==NULL) return(1);
    if (XMC_LINE_HAS_TEXT(tempptr2)) mode.instrumentmode[1]=atoi(tempptr2);
    if (mode.instrumentmode[1]<0 || mode.instrumentmode[1]>1) return(1);
    fprintf(stderr," Filter (0=Thin1, 1=Thin2, 2=Medium, 3=Thick): ");

    tempptr2=readline(""); 
    if (tempptr2==NULL) return(1);
    if (XMC_LINE_HAS_TEXT(tempptr2)) mode.instrumentmode[2]=atoi(tempptr2);
    if (mode.instrumentmode[2]<0 || mode.instrumentmode[2]>3) return(1);
  }

  tempptr4=readline(" Device Type (/XWINDOW, /PS, /NULL): ");  
  if (tempptr4==NULL) return(1);
  tempptr2=strdup(tempptr4);

#endif



  if (cpgopen(tempptr2) < 1)
    return(1);
  cpgpap(9,0.6666);
  cpgvsiz(0.0,9.0,0.0,6.0); 
  cpgeras();
  cpgsubp(3,2);
  cpgscf(4);
  cpgsch(1.5);
  cpgslw(3);

/* INIT INSTRUMENT MONTE CARLO */


  fprintf(stderr,"\n");
  fprintf(stderr,"----------------------------------------------------------------------\n");
  fprintf(stderr,"                X-Ray Monte Carlo               \n");
  fprintf(stderr,"                 version 0.2.21                 \n");
  fprintf(stderr,"----------------------------------------------------------------------\n");

   
  if (mode.instrument==0) { 
     fprintf(stderr,"Instrument set to: Simultaneous XMM-RGS 1 and 2.\n"); 
     init_montecarlo_sas(&mc);
  }
  if (mode.instrument==1) {
    fprintf(stderr,"Instrument set to: Chandra-HETG-ACIS-S.\n");
    //init_montecarlo_chandra(&mc); 
    init_montecarlo_acis(&mc,&mode);
  }
  if (mode.instrument==2) {
    fprintf(stderr,"Instrument set to: Toy CCD w/ gaussian PSF Monte Carlo.\n");
    init_montecarlo_toymc(&mc); 
  }
  if (mode.instrument==3) {
    fprintf(stderr,"Instrument set to: XMM-EPIC.\n");
    init_montecarlo_epic(&mc,&mode);
  }
  randomct();
  
/*ALLOCATE PHOTONS*/
  model.beta=(int*)malloc(ALLOCSIZE*sizeof(int));
  model.y=(int*)malloc(ALLOCSIZE*sizeof(int));
  model.ph=(int*)malloc(ALLOCSIZE*sizeof(int));
  model.rgs=(int*)malloc(ALLOCSIZE*sizeof(int));
  model.c=(unsigned long*)malloc(ALLOCSIZE*sizeof(unsigned long));
  model.wave=(float*)malloc(ALLOCSIZE*sizeof(float));
  model.azim=(float*)malloc(ALLOCSIZE*sizeof(float));
  model.xdsp=(float*)malloc(ALLOCSIZE*sizeof(float));
  model.recalculate=(int*)malloc(ALLOCSIZE*sizeof(int));
  model.binned_a=(int*)malloc(ALLOCSIZE*sizeof(int));
  model.binned_b=(int*)malloc(ALLOCSIZE*sizeof(int));
  model.binned_c=(long*)malloc(ALLOCSIZE*sizeof(long));
  modela.beta=(int*)malloc(ALLOCSIZE*sizeof(int));
  modela.y=(int*)malloc(ALLOCSIZE*sizeof(int));
  modela.ph=(int*)malloc(ALLOCSIZE*sizeof(int));
  modela.rgs=(int*)malloc(ALLOCSIZE*sizeof(int));
  modela.c=(unsigned long*)malloc(ALLOCSIZE*sizeof(unsigned long));
  modela.wave=(float*)malloc(ALLOCSIZE*sizeof(float));
  modela.azim=(float*)malloc(ALLOCSIZE*sizeof(float));
  modela.xdsp=(float*)malloc(ALLOCSIZE*sizeof(float));
  modelb.beta=(int*)malloc(ALLOCSIZE*sizeof(int));
  modelb.y=(int*)malloc(ALLOCSIZE*sizeof(int));
  modelb.ph=(int*)malloc(ALLOCSIZE*sizeof(int));
  modelb.rgs=(int*)malloc(ALLOCSIZE*sizeof(int));
  modelb.c=(unsigned long*)malloc(ALLOCSIZE*sizeof(unsigned long));
  modelb.wave=(float*)malloc(ALLOCSIZE*sizeof(float));
  modelb.azim=(float*)malloc(ALLOCSIZE*sizeof(float));
  modelb.xdsp=(float*)malloc(ALLOCSIZE*sizeof(float));
  data.beta=(int*)malloc(ALLOCSIZE*sizeof(int));
  data.y=(int*)malloc(ALLOCSIZE*sizeof(int));
  data.ph=(int*)malloc(ALLOCSIZE*sizeof(int));
  data.rgs=(int*)malloc(ALLOCSIZE*sizeof(int));
  data.c=(unsigned long*)malloc(ALLOCSIZE*sizeof(unsigned long));
  data.wave=(float*)malloc(ALLOCSIZE*sizeof(float));
  data.azim=(float*)malloc(ALLOCSIZE*sizeof(float));
  data.xdsp=(float*)malloc(ALLOCSIZE*sizeof(float));
  data.recalculate=(int*)malloc(ALLOCSIZE*sizeof(int));
  data.binned_a=(int*)malloc(ALLOCSIZE*sizeof(int));
  data.binned_b=(int*)malloc(ALLOCSIZE*sizeof(int));
  data.binned_c=(long*)malloc(ALLOCSIZE*sizeof(long));
  back.beta=(int*)malloc(ALLOCSIZE*sizeof(int));
  back.y=(int*)malloc(ALLOCSIZE*sizeof(int));
  back.ph=(int*)malloc(ALLOCSIZE*sizeof(int));
  back.rgs=(int*)malloc(ALLOCSIZE*sizeof(int));
  mo.pho.lambda=(float*)malloc(ALLOCSIZE*sizeof(float));
  mo.pho.phi=(float*)malloc(ALLOCSIZE*sizeof(float));
  mo.pho.psi=(float*)malloc(ALLOCSIZE*sizeof(float));
  mo.pho.sc=(int*)malloc(ALLOCSIZE*sizeof(int));
  mo.es.phi=(float*)malloc(ALLOCSIZE*sizeof(float));
  mo.es.psi=(float*)malloc(ALLOCSIZE*sizeof(float));
  mo.es.lambda=(float*)malloc(ALLOCSIZE*sizeof(float));
  mo.es.totalphotons=0;
  mo.es.nmodels=0;
  model.nphotons=0;
  data.nphotons=0;
  back.nphotons=0;
  mode.fastmode=0;
  mode.fastmode_data=-1;
  mo.prparflag=0;
  allocate_model(&mo,&mc,&mode);
  resonantscattersetup(&mo);
  mode.dphi=0;
  mode.dpsi=0;
  mode.drot=0; mode.cosdrot=1; mode.sindrot=0;
  mode.freenorm=0;
  mode.switchstat=0;
  mode.freenormvalue=4;
  mode.freenormstep=-1;
  mode.backgroundcomp=-1;
  
/*  Default parameters */
  i=0; ia=0; ib=0; ilow=0; 
  dW=0.0001;
  FF=0.0;
  lineidva=0;
  nparams=0;
  prbit=0;
  errfac=10;
  mode_verb=0;
  mode_event=0;
  mo.time=10000;
  mo.gtifrac=1.0;
  mc.rgsfraction=0.5;
  mode.sim=0;
  mode.decon=0;
  mode.cdecon=0;
  mode.print=0;
  rgsmode=0;
  //mo.rgsmul=2.0;
  mo.vbroaden=0.0;
  batch=0;
  nobackgrounddecon=0;
  mode.bit=31;
  mode.prhigh=mc.maxcutwave;
  mode.prlow=mc.mincutwave;
  mode.bootstrap=0;
  mode.overfactor=1.0;
  mode.overfactorincrease=1.0;
  mode.adapflag=0;

  if (mode.instrument==0) {
    mo.rgsmul=2;
  } else {
    mo.rgsmul=1;
  }
  if (mode.instrument==2 || mode.instrument==3 || mode.instrument==1) { 
    mode.binsize[0]=0.1;
    mode.binsize[1]=10;
    mode.binsize[2]=M_PI/180*10;
  } else {
    mode.binsize[0]=0.1;
    mode.binsize[1]=6.68298*2;
    mode.binsize[2]=1;
  }
  mode.binsizemode=0;
  mode.chimode=1;
  mode.randomization=1.0;
  mode.annealinitt=0.5;
  mode.annealmint=0.1;
  mode.annealpower=4.0;
  mode.redshift=0.0;
  mode.selectedchi=10.0;
  mode.selectedweight=0.0;
  lastbatch=0;
  mo.fixratiovalue=0.;
  mo.fixratioto=-1;
  mo.fixratiofrom=-1;
  mode.markovchain=0;
  mode.flux=0;
  mode.chibit=1;
/*     mode.runninginit=0; */

  minw=0; maxw=0; posx=0; posy=0;
  nlsteps=0; threshold=0;
  inbafile=NULL;

/*  Get XSPEC parameters */
    
  sprintf(tempstring,"%s/model_fit/model.par",getenv("XMCDIR"));
  indafile=fopen(tempstring,"r");
  /* WARNING SOMETHING IS MESSED UP ABOUT NXSPEC=0, MEMORY LEAK? */
  nxspec=1;
  while (fgets(line,4096,indafile)) {
    if (nxspec >= MAXMODELS) {
      fprintf(stderr, "Error: Too many models. Max allowed is %d.\n", MAXMODELS);
      break;
    }
    sscanf(line,"%s %d %f %f %s %s %d",temps1,&tempd1,&tempf1,&tempf2,temps2,
           temps3,&tempd2); 
    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "%s", temps1);
    fprintf(stderr,"%s\n",mo.xs[nxspec].name1);
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "%s", temps2);
    if (strcmp(temps3,"add")==0) mo.xs[nxspec].type=0;
    if (strcmp(temps3,"mul")==0) mo.xs[nxspec].type=1;
    if (tempd1 > PARAMSPERMODEL) {
      fprintf(stderr, "Error: Too many parameters. Max allowed is %d.\n", PARAMSPERMODEL);
      break;
    }
    mo.xs[nxspec].nparam=tempd1;
    for (c=0;c<tempd1;c++) {
      fgets(line,4096,indafile);
      sscanf(line,"%s %s %f %f %f %f %f %f",temps1,temps2,&tempf1,&tempf2,
             &tempf3,&tempf4,&tempf5,&tempf6);
      if ((strcmp(temps2,"\"")==0)) {
        sscanf(line,"%s %s %s %f %f %f %f %f %f",temps1,temps2,temps3,&tempf1,&tempf2,&tempf3,&tempf4,&tempf5,&tempf6);
        sprintf(temps2," ");
      }
      if ((strcmp(temps1,"$switch")==0)) {
       sscanf(line,"%s %f",temps1,&tempf1);
       sprintf(temps2," ");
       tempf6=0.0;
       tempf2=0.0;
       tempf5=10.0;
      }
      
      /* mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
      snprintf(mo.xs[nxspec].param[c].name, sizeof(mo.xs[nxspec].param[c].name), "%s", temps1);
      /*fprintf(stderr,"%d %s\n",c,mo.xs[nxspec].param[c].name); */
      snprintf(mo.xs[nxspec].param[c].unit, sizeof(mo.xs[nxspec].param[c].unit), "%s", temps2);
      mo.xs[nxspec].param[c].def=tempf1;
      mo.xs[nxspec].param[c].defstep=tempf6;
      mo.xs[nxspec].param[c].llimit=tempf2;
      mo.xs[nxspec].param[c].ulimit=tempf5;
    }
    fgets(line,4096,indafile);
    nxspec++;
  }
  fclose(indafile);

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "point");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "point");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=2;
    /*  mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "phi");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "arcsec");
    mo.xs[nxspec].param[0].def=-60.;
    mo.xs[nxspec].param[0].defstep=mc.maxphi/ARCSEC/10./100.;
    mo.xs[nxspec].param[0].llimit=2*mc.minphi/ARCSEC;
    mo.xs[nxspec].param[0].ulimit=2*mc.maxphi/ARCSEC;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "psi");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=80.;
    mo.xs[nxspec].param[1].defstep=mc.maxpsi/ARCSEC/10./100.;
    mo.xs[nxspec].param[1].llimit=2*mc.minpsi/ARCSEC;
    mo.xs[nxspec].param[1].ulimit=2*mc.maxpsi/ARCSEC;
    nxspec++;
 
    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "uniform");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "uniform");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=0;
    /*  mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    nxspec++;
 
    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "sphere");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "sphere");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=3;
    /*     mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "phi");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "arcsec");
    mo.xs[nxspec].param[0].def=-60.;
    mo.xs[nxspec].param[0].defstep=mc.maxphi/ARCSEC/10./100.;
    mo.xs[nxspec].param[0].llimit=2*mc.minphi/ARCSEC;
    mo.xs[nxspec].param[0].ulimit=2*mc.maxphi/ARCSEC;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "psi");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=80.;
    mo.xs[nxspec].param[1].defstep=mc.maxpsi/ARCSEC/10./100.;
    mo.xs[nxspec].param[1].llimit=2*mc.minpsi/ARCSEC;
    mo.xs[nxspec].param[1].ulimit=2*mc.maxpsi/ARCSEC;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "radius");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=60.;
    mo.xs[nxspec].param[2].defstep=60./100.;
    mo.xs[nxspec].param[2].llimit=0./ARCSEC;
    mo.xs[nxspec].param[2].ulimit=6000./ARCSEC;
    nxspec++;


    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "shell");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "shell");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=3;
/*      mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "phi");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "arcsec");
    mo.xs[nxspec].param[0].def=-60.;
    mo.xs[nxspec].param[0].defstep=mc.maxphi/ARCSEC/10./100.;
    mo.xs[nxspec].param[0].llimit=2*mc.minphi/ARCSEC;
    mo.xs[nxspec].param[0].ulimit=2*mc.maxphi/ARCSEC;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "psi");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=80.;
    mo.xs[nxspec].param[1].defstep=mc.maxpsi/ARCSEC/10./100.;
    mo.xs[nxspec].param[1].llimit=2*mc.minpsi/ARCSEC;
    mo.xs[nxspec].param[1].ulimit=2*mc.maxpsi/ARCSEC;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "radius");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=60.;
    mo.xs[nxspec].param[2].defstep=60./100.;
    mo.xs[nxspec].param[2].llimit=0./ARCSEC;
    mo.xs[nxspec].param[2].ulimit=6000./ARCSEC;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "fshell");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "fshell");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=4;
/*      mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "phi");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "arcsec");
    mo.xs[nxspec].param[0].def=-60.;
    mo.xs[nxspec].param[0].defstep=mc.maxphi/ARCSEC/10./100.;
    mo.xs[nxspec].param[0].llimit=2*mc.minphi/ARCSEC;
    mo.xs[nxspec].param[0].ulimit=2*mc.maxphi/ARCSEC;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "psi");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=80.;
    mo.xs[nxspec].param[1].defstep=mc.maxpsi/ARCSEC/10./100.;
    mo.xs[nxspec].param[1].llimit=2*mc.minpsi/ARCSEC;
    mo.xs[nxspec].param[1].ulimit=2*mc.maxpsi/ARCSEC;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "in rad");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=30.;
    mo.xs[nxspec].param[2].defstep=60./100.;
    mo.xs[nxspec].param[2].llimit=0./ARCSEC;
    mo.xs[nxspec].param[2].ulimit=6000./ARCSEC;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "out rad");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), "arcsec");
    mo.xs[nxspec].param[3].def=60.;
    mo.xs[nxspec].param[3].defstep=60./100.;
    mo.xs[nxspec].param[3].llimit=0./ARCSEC;
    mo.xs[nxspec].param[3].ulimit=6000./ARCSEC;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "spatgauss");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "spatgauss");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=3;
/*      mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "phi");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "arcsec");
    mo.xs[nxspec].param[0].def=-60.;
    mo.xs[nxspec].param[0].defstep=mc.maxphi/ARCSEC/10./100.;
    mo.xs[nxspec].param[0].llimit=2*mc.minphi/ARCSEC;
    mo.xs[nxspec].param[0].ulimit=2*mc.maxphi/ARCSEC;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "psi");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=80.;
    mo.xs[nxspec].param[1].defstep=mc.maxpsi/ARCSEC/10./100.;
    mo.xs[nxspec].param[1].llimit=2*mc.minpsi/ARCSEC;
    mo.xs[nxspec].param[1].ulimit=2*mc.maxpsi/ARCSEC;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "ln sigma");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=1.;
    mo.xs[nxspec].param[2].defstep=1.;
    mo.xs[nxspec].param[2].llimit=-10.0;
    mo.xs[nxspec].param[2].ulimit=10.0;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "plspgau");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "plspgau");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=6;
/*      mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "phi_0");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "arcsec");
    mo.xs[nxspec].param[0].def=-60.;
    mo.xs[nxspec].param[0].defstep=mc.maxphi/ARCSEC/10./100.;
    mo.xs[nxspec].param[0].llimit=2*mc.minphi/ARCSEC;
    mo.xs[nxspec].param[0].ulimit=2*mc.maxphi/ARCSEC;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "psi_0");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=80.;
    mo.xs[nxspec].param[1].defstep=mc.maxpsi/ARCSEC/10./100.;
    mo.xs[nxspec].param[1].llimit=2*mc.minpsi/ARCSEC;
    mo.xs[nxspec].param[1].ulimit=2*mc.maxpsi/ARCSEC;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "sigma");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=60.;
    mo.xs[nxspec].param[2].defstep=60./100.;
    mo.xs[nxspec].param[2].llimit=0./ARCSEC;
    mo.xs[nxspec].param[2].ulimit=6000./ARCSEC;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "radius");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), "arcsec");
    mo.xs[nxspec].param[3].def=60.;
    mo.xs[nxspec].param[3].defstep=60./100.;
    mo.xs[nxspec].param[3].llimit=0./ARCSEC;
    mo.xs[nxspec].param[3].ulimit=6000./ARCSEC;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "azimuth");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), "arcsec");
    mo.xs[nxspec].param[4].def=M_PI;
    mo.xs[nxspec].param[4].defstep=0.1;
    mo.xs[nxspec].param[4].llimit=0.;
    mo.xs[nxspec].param[4].ulimit=2*M_PI;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "crosscut");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), "arcsec");
    mo.xs[nxspec].param[5].def=60.;
    mo.xs[nxspec].param[5].defstep=60./100.;
    mo.xs[nxspec].param[5].llimit=0./ARCSEC;
    mo.xs[nxspec].param[5].ulimit=6000./ARCSEC;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "sgauss");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "sgauss");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=3;
    /*      mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "phi");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "arcsec");
    mo.xs[nxspec].param[0].def=-60.;
    mo.xs[nxspec].param[0].defstep=(mc.maxphi-mc.minphi)/ARCSEC/10./100.;
    mo.xs[nxspec].param[0].llimit=mc.minphi/ARCSEC-100.0;
    mo.xs[nxspec].param[0].ulimit=mc.maxphi/ARCSEC+100.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "psi");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=80.;
    mo.xs[nxspec].param[1].defstep=(mc.maxpsi-mc.minpsi)/ARCSEC/10./100.;
    mo.xs[nxspec].param[1].llimit=mc.minpsi/ARCSEC-100.0;
    mo.xs[nxspec].param[1].ulimit=mc.maxpsi/ARCSEC+100.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "ln sigma");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=1.;
    mo.xs[nxspec].param[2].defstep=1.;
    mo.xs[nxspec].param[2].llimit=-10.0;
    mo.xs[nxspec].param[2].ulimit=10.0;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "monochrom");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "monochrom");
    mo.xs[nxspec].type=0;
    mo.xs[nxspec].nparam=1;
    /*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "Wavelength");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "Angstroms");
    mo.xs[nxspec].param[0].def=15.;
    mo.xs[nxspec].param[0].defstep=5.;
    mo.xs[nxspec].param[0].llimit=mc.minwave;
    mo.xs[nxspec].param[0].ulimit=mc.maxwave;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "back");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "back");
    mo.xs[nxspec].type=4;
    mo.xs[nxspec].nparam=0;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "rgsback");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "rgsback");
    mo.xs[nxspec].type=5;
    mo.xs[nxspec].nparam=19;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "Ph Gamma");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=-0.35;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=-100.0;
    mo.xs[nxspec].param[0].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "SigmaGrat");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=0.013;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "SigmaMirr");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=0.16;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "Xdspctr");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=37.;
    mo.xs[nxspec].param[3].defstep=0.;
    mo.xs[nxspec].param[3].llimit=-100000.0;
    mo.xs[nxspec].param[3].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "Al K");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), "A");
    mo.xs[nxspec].param[4].def=8.338;
    mo.xs[nxspec].param[4].defstep=0.;
    mo.xs[nxspec].param[4].llimit=-100000.0;
    mo.xs[nxspec].param[4].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "F K");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), "A");
    mo.xs[nxspec].param[5].def=18.319;
    mo.xs[nxspec].param[5].defstep=0.;
    mo.xs[nxspec].param[5].llimit=-100000.0;
    mo.xs[nxspec].param[5].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), "Sigmab");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), "pix");
    mo.xs[nxspec].param[6].def=82.;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.0;
    mo.xs[nxspec].param[6].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "Sigmax");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), "pix");
    mo.xs[nxspec].param[7].def=39.;
    mo.xs[nxspec].param[7].defstep=0.0;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "Particle");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=0.75;
    mo.xs[nxspec].param[8].defstep=0.2;
    mo.xs[nxspec].param[8].llimit=0.0;
    mo.xs[nxspec].param[8].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "Cal/Noi");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=0.43;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "Caliba");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=0.18;
    mo.xs[nxspec].param[10].defstep=0.00;
    mo.xs[nxspec].param[10].llimit=0.0;
    mo.xs[nxspec].param[10].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "Calibb");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=0.10;
    mo.xs[nxspec].param[11].defstep=0.00;
    mo.xs[nxspec].param[11].llimit=0.0;
    mo.xs[nxspec].param[11].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[12].name, sizeof(mo.xs[nxspec].param[12].name), "Calibc");
    snprintf(mo.xs[nxspec].param[12].unit, sizeof(mo.xs[nxspec].param[12].unit), " ");
    mo.xs[nxspec].param[12].def=0.10;
    mo.xs[nxspec].param[12].defstep=0.0;
    mo.xs[nxspec].param[12].llimit=0.0;
    mo.xs[nxspec].param[12].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[13].name, sizeof(mo.xs[nxspec].param[13].name), "Calibd");
    snprintf(mo.xs[nxspec].param[13].unit, sizeof(mo.xs[nxspec].param[13].unit), " ");
    mo.xs[nxspec].param[13].def=0.11;
    mo.xs[nxspec].param[13].defstep=0.0;
    mo.xs[nxspec].param[13].llimit=0.0;
    mo.xs[nxspec].param[13].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[14].name, sizeof(mo.xs[nxspec].param[14].name), "Calibe");
    snprintf(mo.xs[nxspec].param[14].unit, sizeof(mo.xs[nxspec].param[14].unit), " ");
    mo.xs[nxspec].param[14].def=0.14;
    mo.xs[nxspec].param[14].defstep=0.00;
    mo.xs[nxspec].param[14].llimit=0.0;
    mo.xs[nxspec].param[14].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[15].name, sizeof(mo.xs[nxspec].param[15].name), "Calibf");
    snprintf(mo.xs[nxspec].param[15].unit, sizeof(mo.xs[nxspec].param[15].unit), " ");
    mo.xs[nxspec].param[15].def=0.13;
    mo.xs[nxspec].param[15].defstep=0.00;
    mo.xs[nxspec].param[15].llimit=0.0;
    mo.xs[nxspec].param[15].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[16].name, sizeof(mo.xs[nxspec].param[16].name), "Calibg");
    snprintf(mo.xs[nxspec].param[16].unit, sizeof(mo.xs[nxspec].param[16].unit), " ");
    mo.xs[nxspec].param[16].def=0.12;
    mo.xs[nxspec].param[16].defstep=0.00;
    mo.xs[nxspec].param[16].llimit=0.0;
    mo.xs[nxspec].param[16].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[17].name, sizeof(mo.xs[nxspec].param[17].name), "Noise");
    snprintf(mo.xs[nxspec].param[17].unit, sizeof(mo.xs[nxspec].param[17].unit), "eV");
    mo.xs[nxspec].param[17].def=500.;
    mo.xs[nxspec].param[17].defstep=0.;
    mo.xs[nxspec].param[17].llimit=0.0;
    mo.xs[nxspec].param[17].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[18].name, sizeof(mo.xs[nxspec].param[18].name), "Gratfrac");
    snprintf(mo.xs[nxspec].param[18].unit, sizeof(mo.xs[nxspec].param[18].unit), " ");
    mo.xs[nxspec].param[18].def=0.20;
    mo.xs[nxspec].param[18].defstep=0.0;
    mo.xs[nxspec].param[18].llimit=0.0;
    mo.xs[nxspec].param[18].ulimit=1.0;
    mo.rgsback=nxspec;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "acisback");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "acisback");
    mo.xs[nxspec].type=5;   
 /* mo.xs[nxspec].nparam=5;
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "CCD 4");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=0.07;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=0.0;
    mo.xs[nxspec].param[0].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "CCD 5");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=0.40;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "CCD 6");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=0.07;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "CCD 7");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=0.32;
    mo.xs[nxspec].param[3].defstep=0.0;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "CCD 8");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), " ");
    mo.xs[nxspec].param[4].def=0.07;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=1.0;
 */ 
    mo.xs[nxspec].nparam=6+ACISNLINE-1;
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "Pa1 Gamma");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=-0.1;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=-100.0;
    mo.xs[nxspec].param[0].ulimit=0.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "Pa1 Frac");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=0.77;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "Pa2 Gamma");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=4.0;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "Pa2 Frac");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=0.06;
    mo.xs[nxspec].param[3].defstep=0.0;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "Noise Exp");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), "eV");
    mo.xs[nxspec].param[4].def=100.0;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=5000.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "No/Line");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=0.006;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=1.0;
    for (i=6;i<6+ACISNLINE-1;i++) {
      strcpy(mo.xs[nxspec].param[i].name,acislname[i-6]);
      snprintf(mo.xs[nxspec].param[i].unit, sizeof(mo.xs[nxspec].param[i].unit), " ");
      mo.xs[nxspec].param[i].def=0.0;
      mo.xs[nxspec].param[i].defstep=0.0;
      mo.xs[nxspec].param[i].llimit=0.0;
      mo.xs[nxspec].param[i].ulimit=1.0;
    }
    mo.acisback=nxspec;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "epicback");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "epicback");
    mo.xs[nxspec].type=5;
    mo.xs[nxspec].nparam=34;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "Pa Gamma");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=-0.2;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=-100.0;
    mo.xs[nxspec].param[0].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "Pa M1/2");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=0.5;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "Pa M/PN");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=0.5;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "Pa Frac");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=0.5;
    mo.xs[nxspec].param[3].defstep=0.5;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "Noise Exp");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), "eV");
    mo.xs[nxspec].param[4].def=500.0;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=5000.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "No M1/2");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=0.5;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), "No M/PN");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), " ");
    mo.xs[nxspec].param[6].def=0.5;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.0;
    mo.xs[nxspec].param[6].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "No/Line");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=0.5;
    mo.xs[nxspec].param[7].defstep=0.0;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "CuK rad");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=100.0;
    mo.xs[nxspec].param[8].defstep=0.0;
    mo.xs[nxspec].param[8].llimit=0.0;
    mo.xs[nxspec].param[8].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "CuK width");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=50.0;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "CuK x");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=0.0;
    mo.xs[nxspec].param[10].defstep=0.0;
    mo.xs[nxspec].param[10].llimit=-1000.0;
    mo.xs[nxspec].param[10].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "CuK y");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=0.0;
    mo.xs[nxspec].param[11].defstep=0.0;
    mo.xs[nxspec].param[11].llimit=-1000.0;
    mo.xs[nxspec].param[11].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[12].name, sizeof(mo.xs[nxspec].param[12].name), "AlK");
    snprintf(mo.xs[nxspec].param[12].unit, sizeof(mo.xs[nxspec].param[12].unit), " ");
    mo.xs[nxspec].param[12].def=0.05;
    mo.xs[nxspec].param[12].defstep=0.0;
    mo.xs[nxspec].param[12].llimit=0.0;
    mo.xs[nxspec].param[12].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[13].name, sizeof(mo.xs[nxspec].param[13].name), "AlK M1/2");
    snprintf(mo.xs[nxspec].param[13].unit, sizeof(mo.xs[nxspec].param[13].unit), " ");
    mo.xs[nxspec].param[13].def=0.5;
    mo.xs[nxspec].param[13].defstep=0.0;
    mo.xs[nxspec].param[13].llimit=0.0;
    mo.xs[nxspec].param[13].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[14].name, sizeof(mo.xs[nxspec].param[14].name), "AlK M/PN");
    snprintf(mo.xs[nxspec].param[14].unit, sizeof(mo.xs[nxspec].param[14].unit), " ");
    mo.xs[nxspec].param[14].def=0.5;
    mo.xs[nxspec].param[14].defstep=0.0;
    mo.xs[nxspec].param[14].llimit=0.0;
    mo.xs[nxspec].param[14].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[15].name, sizeof(mo.xs[nxspec].param[15].name), "SiK M");
    snprintf(mo.xs[nxspec].param[15].unit, sizeof(mo.xs[nxspec].param[15].unit), " ");
    mo.xs[nxspec].param[15].def=0.05;
    mo.xs[nxspec].param[15].defstep=0.0;
    mo.xs[nxspec].param[15].llimit=0.0;
    mo.xs[nxspec].param[15].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[16].name, sizeof(mo.xs[nxspec].param[16].name), "SiK M1/2");
    snprintf(mo.xs[nxspec].param[16].unit, sizeof(mo.xs[nxspec].param[16].unit), " ");
    mo.xs[nxspec].param[16].def=0.5;
    mo.xs[nxspec].param[16].defstep=0.0;
    mo.xs[nxspec].param[16].llimit=0.0;
    mo.xs[nxspec].param[16].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[17].name, sizeof(mo.xs[nxspec].param[17].name), "AuM M");
    snprintf(mo.xs[nxspec].param[17].unit, sizeof(mo.xs[nxspec].param[17].unit), " ");
    mo.xs[nxspec].param[17].def=0.05;
    mo.xs[nxspec].param[17].defstep=0.0;
    mo.xs[nxspec].param[17].llimit=0.0;
    mo.xs[nxspec].param[17].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[18].name, sizeof(mo.xs[nxspec].param[18].name), "AuM M1/2");
    snprintf(mo.xs[nxspec].param[18].unit, sizeof(mo.xs[nxspec].param[18].unit), " ");
    mo.xs[nxspec].param[18].def=0.5;
    mo.xs[nxspec].param[18].defstep=0.0;
    mo.xs[nxspec].param[18].llimit=0.0;
    mo.xs[nxspec].param[18].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[19].name, sizeof(mo.xs[nxspec].param[19].name), "CrK");
    snprintf(mo.xs[nxspec].param[19].unit, sizeof(mo.xs[nxspec].param[19].unit), " ");
    mo.xs[nxspec].param[19].def=0.05;
    mo.xs[nxspec].param[19].defstep=0.0;
    mo.xs[nxspec].param[19].llimit=0.0;
    mo.xs[nxspec].param[19].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[20].name, sizeof(mo.xs[nxspec].param[20].name), "CrK M1/2");
    snprintf(mo.xs[nxspec].param[20].unit, sizeof(mo.xs[nxspec].param[20].unit), " ");
    mo.xs[nxspec].param[20].def=0.5;
    mo.xs[nxspec].param[20].defstep=0.0;
    mo.xs[nxspec].param[20].llimit=0.0;
    mo.xs[nxspec].param[20].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[21].name, sizeof(mo.xs[nxspec].param[21].name), "CrK M/PN");
    snprintf(mo.xs[nxspec].param[21].unit, sizeof(mo.xs[nxspec].param[21].unit), " ");
    mo.xs[nxspec].param[21].def=0.5;
    mo.xs[nxspec].param[21].defstep=0.0;
    mo.xs[nxspec].param[21].llimit=0.0;
    mo.xs[nxspec].param[21].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[22].name, sizeof(mo.xs[nxspec].param[22].name), "MnK M");
    snprintf(mo.xs[nxspec].param[22].unit, sizeof(mo.xs[nxspec].param[22].unit), " ");
    mo.xs[nxspec].param[22].def=0.05;
    mo.xs[nxspec].param[22].defstep=0.0;
    mo.xs[nxspec].param[22].llimit=0.0;
    mo.xs[nxspec].param[22].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[23].name, sizeof(mo.xs[nxspec].param[23].name), "MnK M1/2");
    snprintf(mo.xs[nxspec].param[23].unit, sizeof(mo.xs[nxspec].param[23].unit), " ");
    mo.xs[nxspec].param[23].def=0.5;
    mo.xs[nxspec].param[23].defstep=0.0;
    mo.xs[nxspec].param[23].llimit=0.0;
    mo.xs[nxspec].param[23].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[24].name, sizeof(mo.xs[nxspec].param[24].name), "FeK");
    snprintf(mo.xs[nxspec].param[24].unit, sizeof(mo.xs[nxspec].param[24].unit), " ");
    mo.xs[nxspec].param[24].def=0.05;
    mo.xs[nxspec].param[24].defstep=0.0;
    mo.xs[nxspec].param[24].llimit=0.0;
    mo.xs[nxspec].param[24].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[25].name, sizeof(mo.xs[nxspec].param[25].name), "FeK M1/2");
    snprintf(mo.xs[nxspec].param[25].unit, sizeof(mo.xs[nxspec].param[25].unit), " ");
    mo.xs[nxspec].param[25].def=0.5;
    mo.xs[nxspec].param[25].defstep=0.0;
    mo.xs[nxspec].param[25].llimit=0.0;
    mo.xs[nxspec].param[25].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[26].name, sizeof(mo.xs[nxspec].param[26].name), "FeK M/PN");
    snprintf(mo.xs[nxspec].param[26].unit, sizeof(mo.xs[nxspec].param[26].unit), " ");
    mo.xs[nxspec].param[26].def=0.5;
    mo.xs[nxspec].param[26].defstep=0.0;
    mo.xs[nxspec].param[26].llimit=0.0;
    mo.xs[nxspec].param[26].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[27].name, sizeof(mo.xs[nxspec].param[27].name), "NiK PN");
    snprintf(mo.xs[nxspec].param[27].unit, sizeof(mo.xs[nxspec].param[27].unit), " ");
    mo.xs[nxspec].param[27].def=0.05;
    mo.xs[nxspec].param[27].defstep=0.0;
    mo.xs[nxspec].param[27].llimit=0.0;
    mo.xs[nxspec].param[27].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[28].name, sizeof(mo.xs[nxspec].param[28].name), "CuKa PN");
    snprintf(mo.xs[nxspec].param[28].unit, sizeof(mo.xs[nxspec].param[28].unit), " ");
    mo.xs[nxspec].param[28].def=0.05;
    mo.xs[nxspec].param[28].defstep=0.0;
    mo.xs[nxspec].param[28].llimit=0.0;
    mo.xs[nxspec].param[28].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[29].name, sizeof(mo.xs[nxspec].param[29].name), "Zn PN");
    snprintf(mo.xs[nxspec].param[29].unit, sizeof(mo.xs[nxspec].param[29].unit), " ");
    mo.xs[nxspec].param[29].def=0.05;
    mo.xs[nxspec].param[29].defstep=0.0;
    mo.xs[nxspec].param[29].llimit=0.0;
    mo.xs[nxspec].param[29].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[30].name, sizeof(mo.xs[nxspec].param[30].name), "CuKb PN");
    snprintf(mo.xs[nxspec].param[30].unit, sizeof(mo.xs[nxspec].param[30].unit), " ");
    mo.xs[nxspec].param[30].def=0.05;
    mo.xs[nxspec].param[30].defstep=0.0;
    mo.xs[nxspec].param[30].llimit=0.0;
    mo.xs[nxspec].param[30].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[31].name, sizeof(mo.xs[nxspec].param[31].name), "AuLa M");
    snprintf(mo.xs[nxspec].param[31].unit, sizeof(mo.xs[nxspec].param[31].unit), " ");
    mo.xs[nxspec].param[31].def=0.05;
    mo.xs[nxspec].param[31].defstep=0.0;
    mo.xs[nxspec].param[31].llimit=0.0;
    mo.xs[nxspec].param[31].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[32].name, sizeof(mo.xs[nxspec].param[32].name), "AuLa M1/2");
    snprintf(mo.xs[nxspec].param[32].unit, sizeof(mo.xs[nxspec].param[32].unit), " ");
    mo.xs[nxspec].param[32].def=0.5;
    mo.xs[nxspec].param[32].defstep=0.0;
    mo.xs[nxspec].param[32].llimit=0.0;
    mo.xs[nxspec].param[32].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[33].name, sizeof(mo.xs[nxspec].param[33].name), "AuLb M1/2");
    snprintf(mo.xs[nxspec].param[33].unit, sizeof(mo.xs[nxspec].param[33].unit), " ");
    mo.xs[nxspec].param[33].def=0.5;
    mo.xs[nxspec].param[33].defstep=0.0;
    mo.xs[nxspec].param[33].llimit=0.0;
    mo.xs[nxspec].param[33].ulimit=1.0;
    mo.epicback=nxspec;
    nxspec++;

    /* CLUSTER MODELS */

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "beta");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "beta");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=5;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "Beta");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=0.8;
    mo.xs[nxspec].param[0].defstep=0.1/100.;
    mo.xs[nxspec].param[0].llimit=0.16666;
    mo.xs[nxspec].param[0].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "r_c");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=60.;
    mo.xs[nxspec].param[1].defstep=10./100.;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=10000.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "phi");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=-60.;
    mo.xs[nxspec].param[2].defstep=60./100.;
    mo.xs[nxspec].param[2].llimit=2*mc.minphi/ARCSEC;
    mo.xs[nxspec].param[2].ulimit=2*mc.maxphi/ARCSEC;
    //mo.xs[nxspec].param[2].llimit=-1000.0;
    //mo.xs[nxspec].param[2].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "psi");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), "arcsec");
    mo.xs[nxspec].param[3].def=80.;
    mo.xs[nxspec].param[3].defstep=15./100.;
    mo.xs[nxspec].param[3].llimit=2*mc.minpsi/ARCSEC;
    mo.xs[nxspec].param[3].ulimit=2*mc.maxpsi/ARCSEC;
    //mo.xs[nxspec].param[3].llimit=-200.0;
    //mo.xs[nxspec].param[3].ulimit=200.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "r_max");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), "arcsec");
    mo.xs[nxspec].param[4].def=10000.;
    mo.xs[nxspec].param[4].defstep=0./100.;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=100000.0;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "betaen");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "betaen");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=6;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "Beta");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=0.8;
    mo.xs[nxspec].param[0].defstep=0.1/100.;
    mo.xs[nxspec].param[0].llimit=0.16666;
    mo.xs[nxspec].param[0].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "r_c");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=60.;
    mo.xs[nxspec].param[1].defstep=10./100.;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=10000.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "phi");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=-60.;
    mo.xs[nxspec].param[2].defstep=60./100.;
    mo.xs[nxspec].param[2].llimit=-1000.0;
    mo.xs[nxspec].param[2].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "psi");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), "arcsec");
    mo.xs[nxspec].param[3].def=80.;
    mo.xs[nxspec].param[3].defstep=15./100.;
    mo.xs[nxspec].param[3].llimit=-200.0;
    mo.xs[nxspec].param[3].ulimit=200.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "r_max");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), "arcsec");
    mo.xs[nxspec].param[4].def=10000.;
    mo.xs[nxspec].param[4].defstep=0.;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "r_min");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), "arcsec");
    mo.xs[nxspec].param[5].def=0.;
    mo.xs[nxspec].param[5].defstep=0.;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=100000.0;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "betars");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "betars");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=9;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "beta");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=0.8;
    mo.xs[nxspec].param[0].defstep=0.0/100.;
    mo.xs[nxspec].param[0].llimit=0.16666;
    mo.xs[nxspec].param[0].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "theta_c");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=60.;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=10000.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "phi");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=-60.;
    mo.xs[nxspec].param[2].defstep=0./100.;
    mo.xs[nxspec].param[2].llimit=-1000.0;
    mo.xs[nxspec].param[2].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "psi");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), "arcsec");
    mo.xs[nxspec].param[3].def=80.;
    mo.xs[nxspec].param[3].defstep=0./100.;
    mo.xs[nxspec].param[3].llimit=-200.0;
    mo.xs[nxspec].param[3].ulimit=200.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "r_max");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), "arcsec");
    mo.xs[nxspec].param[4].def=10000.;
    mo.xs[nxspec].param[4].defstep=0.;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "n_0");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), "cm^-3");
    mo.xs[nxspec].param[5].def=0.001;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.00;
    mo.xs[nxspec].param[5].ulimit=1000000.;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), "r_c");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), "kpc");
    mo.xs[nxspec].param[6].def=100.;
    mo.xs[nxspec].param[6].defstep=0.;
    mo.xs[nxspec].param[6].llimit=0.00;
    mo.xs[nxspec].param[6].ulimit=1000000.;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "rs");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=0.;
    mo.xs[nxspec].param[7].defstep=0.;
    mo.xs[nxspec].param[7].llimit=0.00;
    mo.xs[nxspec].param[7].ulimit=1.;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "mach");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=0.;
    mo.xs[nxspec].param[8].defstep=0.;
    mo.xs[nxspec].param[8].llimit=0.00;
    mo.xs[nxspec].param[8].ulimit=10.;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "trbetars");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "trbetars");
    mo.xs[nxspec].type=5;
    mo.xs[nxspec].nparam=29;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "kT_cool");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "keV");
    mo.xs[nxspec].param[0].def=0.5;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=0.0;
    mo.xs[nxspec].param[0].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "kT_hot");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "keV");
    mo.xs[nxspec].param[1].def=1.0;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "r_cool");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=0.;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "alpha");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=1.;
    mo.xs[nxspec].param[3].defstep=0.0;
    mo.xs[nxspec].param[3].llimit=-1000.0;
    mo.xs[nxspec].param[3].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "He");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), " ");
    mo.xs[nxspec].param[4].def=1.0;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "C");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=1.0;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), "N");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), " ");
    mo.xs[nxspec].param[6].def=1.0;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.0;
    mo.xs[nxspec].param[6].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "O");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=1.0;
    mo.xs[nxspec].param[7].defstep=0.0;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "Ne");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=1.0;
    mo.xs[nxspec].param[8].defstep=0.0;
    mo.xs[nxspec].param[8].llimit=0.0;
    mo.xs[nxspec].param[8].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "Mg");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=1.0;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "Al");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=1.0;
    mo.xs[nxspec].param[10].defstep=0.0;
    mo.xs[nxspec].param[10].llimit=0.0;
    mo.xs[nxspec].param[10].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "Si");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=1.0;
    mo.xs[nxspec].param[11].defstep=0.0;
    mo.xs[nxspec].param[11].llimit=0.0;
    mo.xs[nxspec].param[11].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[12].name, sizeof(mo.xs[nxspec].param[12].name), "S");
    snprintf(mo.xs[nxspec].param[12].unit, sizeof(mo.xs[nxspec].param[12].unit), " ");
    mo.xs[nxspec].param[12].def=1.0;
    mo.xs[nxspec].param[12].defstep=0.0;
    mo.xs[nxspec].param[12].llimit=0.0;
    mo.xs[nxspec].param[12].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[13].name, sizeof(mo.xs[nxspec].param[13].name), "Ar");
    snprintf(mo.xs[nxspec].param[13].unit, sizeof(mo.xs[nxspec].param[13].unit), " ");
    mo.xs[nxspec].param[13].def=1.0;
    mo.xs[nxspec].param[13].defstep=0.0;
    mo.xs[nxspec].param[13].llimit=0.0;
    mo.xs[nxspec].param[13].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[14].name, sizeof(mo.xs[nxspec].param[14].name), "Ca");
    snprintf(mo.xs[nxspec].param[14].unit, sizeof(mo.xs[nxspec].param[14].unit), " ");
    mo.xs[nxspec].param[14].def=1.0;
    mo.xs[nxspec].param[14].defstep=0.0;
    mo.xs[nxspec].param[14].llimit=0.0;
    mo.xs[nxspec].param[14].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[15].name, sizeof(mo.xs[nxspec].param[15].name), "Fe");
    snprintf(mo.xs[nxspec].param[15].unit, sizeof(mo.xs[nxspec].param[15].unit), " ");
    mo.xs[nxspec].param[15].def=1.0;
    mo.xs[nxspec].param[15].defstep=0.0;
    mo.xs[nxspec].param[15].llimit=0.0;
    mo.xs[nxspec].param[15].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[16].name, sizeof(mo.xs[nxspec].param[16].name), "Ni");
    snprintf(mo.xs[nxspec].param[16].unit, sizeof(mo.xs[nxspec].param[16].unit), " ");
    mo.xs[nxspec].param[16].def=1.0;
    mo.xs[nxspec].param[16].defstep=0.0;
    mo.xs[nxspec].param[16].llimit=0.0;
    mo.xs[nxspec].param[16].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[17].name, sizeof(mo.xs[nxspec].param[17].name), "z");
    snprintf(mo.xs[nxspec].param[17].unit, sizeof(mo.xs[nxspec].param[17].unit), " ");
    mo.xs[nxspec].param[17].def=0.0;
    mo.xs[nxspec].param[17].defstep=0.0;
    mo.xs[nxspec].param[17].llimit=0.0;
    mo.xs[nxspec].param[17].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[18].name, sizeof(mo.xs[nxspec].param[18].name), "beta");
    snprintf(mo.xs[nxspec].param[18].unit, sizeof(mo.xs[nxspec].param[18].unit), " ");
    mo.xs[nxspec].param[18].def=0.8;
    mo.xs[nxspec].param[18].defstep=0.0/100.;
    mo.xs[nxspec].param[18].llimit=0.16666;
    mo.xs[nxspec].param[18].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[19].name, sizeof(mo.xs[nxspec].param[19].name), "theta_c");
    snprintf(mo.xs[nxspec].param[19].unit, sizeof(mo.xs[nxspec].param[19].unit), "arcsec");
    mo.xs[nxspec].param[19].def=60.;
    mo.xs[nxspec].param[19].defstep=0.0;
    mo.xs[nxspec].param[19].llimit=0.0;
    mo.xs[nxspec].param[19].ulimit=10000.0;
    snprintf(mo.xs[nxspec].param[20].name, sizeof(mo.xs[nxspec].param[20].name), "phi");
    snprintf(mo.xs[nxspec].param[20].unit, sizeof(mo.xs[nxspec].param[20].unit), "arcsec");
    mo.xs[nxspec].param[20].def=-60.;
    mo.xs[nxspec].param[20].defstep=0./100.;
    mo.xs[nxspec].param[20].llimit=-1000.0;
    mo.xs[nxspec].param[20].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[21].name, sizeof(mo.xs[nxspec].param[21].name), "psi");
    snprintf(mo.xs[nxspec].param[21].unit, sizeof(mo.xs[nxspec].param[21].unit), "arcsec");
    mo.xs[nxspec].param[21].def=80.;
    mo.xs[nxspec].param[21].defstep=0./100.;
    mo.xs[nxspec].param[21].llimit=-200.0;
    mo.xs[nxspec].param[21].ulimit=200.0;
    snprintf(mo.xs[nxspec].param[22].name, sizeof(mo.xs[nxspec].param[22].name), "r_max");
    snprintf(mo.xs[nxspec].param[22].unit, sizeof(mo.xs[nxspec].param[22].unit), "arcsec");
    mo.xs[nxspec].param[22].def=10000.;
    mo.xs[nxspec].param[22].defstep=0.;
    mo.xs[nxspec].param[22].llimit=0.0;
    mo.xs[nxspec].param[22].ulimit=100000.0;
    snprintf(mo.xs[nxspec].param[23].name, sizeof(mo.xs[nxspec].param[23].name), "n_0");
    snprintf(mo.xs[nxspec].param[23].unit, sizeof(mo.xs[nxspec].param[23].unit), "cm^-3");
    mo.xs[nxspec].param[23].def=0.001;
    mo.xs[nxspec].param[23].defstep=0.0;
    mo.xs[nxspec].param[23].llimit=0.00;
    mo.xs[nxspec].param[23].ulimit=1000000.;
    snprintf(mo.xs[nxspec].param[24].name, sizeof(mo.xs[nxspec].param[24].name), "r_c");
    snprintf(mo.xs[nxspec].param[24].unit, sizeof(mo.xs[nxspec].param[24].unit), "kpc");
    mo.xs[nxspec].param[24].def=100.;
    mo.xs[nxspec].param[24].defstep=0.;
    mo.xs[nxspec].param[24].llimit=0.00;
    mo.xs[nxspec].param[24].ulimit=1000000.;
    snprintf(mo.xs[nxspec].param[25].name, sizeof(mo.xs[nxspec].param[25].name), "rs");
    snprintf(mo.xs[nxspec].param[25].unit, sizeof(mo.xs[nxspec].param[25].unit), " ");
    mo.xs[nxspec].param[25].def=0.;
    mo.xs[nxspec].param[25].defstep=0.;
    mo.xs[nxspec].param[25].llimit=0.00;
    mo.xs[nxspec].param[25].ulimit=1.;
    snprintf(mo.xs[nxspec].param[26].name, sizeof(mo.xs[nxspec].param[26].name), "N_H");
    snprintf(mo.xs[nxspec].param[26].unit, sizeof(mo.xs[nxspec].param[26].unit), " ");
    mo.xs[nxspec].param[26].def=0.;
    mo.xs[nxspec].param[26].defstep=0.;
    mo.xs[nxspec].param[26].llimit=0.00;
    mo.xs[nxspec].param[26].ulimit=100.;
    snprintf(mo.xs[nxspec].param[27].name, sizeof(mo.xs[nxspec].param[27].name), "mach");
    snprintf(mo.xs[nxspec].param[27].unit, sizeof(mo.xs[nxspec].param[27].unit), " ");
    mo.xs[nxspec].param[27].def=0.;
    mo.xs[nxspec].param[27].defstep=0.;
    mo.xs[nxspec].param[27].llimit=0.00;
    mo.xs[nxspec].param[27].ulimit=10.;
    snprintf(mo.xs[nxspec].param[28].name, sizeof(mo.xs[nxspec].param[28].name), "atomic");
    snprintf(mo.xs[nxspec].param[28].unit, sizeof(mo.xs[nxspec].param[28].unit), " ");
    mo.xs[nxspec].param[28].def=0.;
    mo.xs[nxspec].param[28].defstep=0.;
    mo.xs[nxspec].param[28].llimit=0.00;
    mo.xs[nxspec].param[28].ulimit=10.;
    mo.trbetars=nxspec;
    nxspec++;


    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "mphase");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "mphase");
    mo.xs[nxspec].type=0;
    mo.xs[nxspec].nparam=20;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "T_min");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "keV");
    mo.xs[nxspec].param[0].def=1.;
    mo.xs[nxspec].param[0].defstep=0.005;
    mo.xs[nxspec].param[0].llimit=-1.0;
    mo.xs[nxspec].param[0].ulimit=10000.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "T_ambient");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "keV");
    mo.xs[nxspec].param[1].def=8.;
    mo.xs[nxspec].param[1].defstep=0.005;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=10000.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "z");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=0.1;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0001;
    mo.xs[nxspec].param[2].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "mdot0");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), "m_sun/yr");
    mo.xs[nxspec].param[3].def=300.;
    mo.xs[nxspec].param[3].defstep=0.5;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=10000000000000000000000.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "He");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), " ");
    mo.xs[nxspec].param[4].def=1.0;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "C");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=0.33;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), "N");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), " ");
    mo.xs[nxspec].param[6].def=0.33;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.0;
    mo.xs[nxspec].param[6].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "O");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=0.33;
    mo.xs[nxspec].param[7].defstep=0.01/6.;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "Ne");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=0.33;
    mo.xs[nxspec].param[8].defstep=0.01/6.;
    mo.xs[nxspec].param[8].llimit=0.0;
    mo.xs[nxspec].param[8].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "Na");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=0.33;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "Mg");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=0.33;
    mo.xs[nxspec].param[10].defstep=0.01/6.;
    mo.xs[nxspec].param[10].llimit=0.0;
    mo.xs[nxspec].param[10].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "Al");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=0.33;
    mo.xs[nxspec].param[11].defstep=0.0;
    mo.xs[nxspec].param[11].llimit=0.0;
    mo.xs[nxspec].param[11].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[12].name, sizeof(mo.xs[nxspec].param[12].name), "Si");
    snprintf(mo.xs[nxspec].param[12].unit, sizeof(mo.xs[nxspec].param[12].unit), " ");
    mo.xs[nxspec].param[12].def=0.33;
    mo.xs[nxspec].param[12].defstep=0.0;
    mo.xs[nxspec].param[12].llimit=0.0;
   mo.xs[nxspec].param[12].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[13].name, sizeof(mo.xs[nxspec].param[13].name), "S");
    snprintf(mo.xs[nxspec].param[13].unit, sizeof(mo.xs[nxspec].param[13].unit), " ");
    mo.xs[nxspec].param[13].def=0.33;
    mo.xs[nxspec].param[13].defstep=0.0;
    mo.xs[nxspec].param[13].llimit=0.0;
    mo.xs[nxspec].param[13].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[14].name, sizeof(mo.xs[nxspec].param[14].name), "Ar");
    snprintf(mo.xs[nxspec].param[14].unit, sizeof(mo.xs[nxspec].param[14].unit), " ");
    mo.xs[nxspec].param[14].def=0.33;
    mo.xs[nxspec].param[14].defstep=0.0;
    mo.xs[nxspec].param[14].llimit=0.0;
    mo.xs[nxspec].param[14].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[15].name, sizeof(mo.xs[nxspec].param[15].name), "Ca");
    snprintf(mo.xs[nxspec].param[15].unit, sizeof(mo.xs[nxspec].param[15].unit), " ");
    mo.xs[nxspec].param[15].def=0.33;
    mo.xs[nxspec].param[15].defstep=0.0;
    mo.xs[nxspec].param[15].llimit=0.0;
    mo.xs[nxspec].param[15].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[16].name, sizeof(mo.xs[nxspec].param[16].name), "Fe");
    snprintf(mo.xs[nxspec].param[16].unit, sizeof(mo.xs[nxspec].param[16].unit), " ");
    mo.xs[nxspec].param[16].def=0.33;
    mo.xs[nxspec].param[16].defstep=0.01/6.;
    mo.xs[nxspec].param[16].llimit=0.0;
    mo.xs[nxspec].param[16].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[17].name, sizeof(mo.xs[nxspec].param[17].name), "Ni");
    snprintf(mo.xs[nxspec].param[17].unit, sizeof(mo.xs[nxspec].param[17].unit), " ");
    mo.xs[nxspec].param[17].def=0.33;
    mo.xs[nxspec].param[17].defstep=0.0;
    mo.xs[nxspec].param[17].llimit=0.0;
    mo.xs[nxspec].param[17].ulimit=1000.0;
    snprintf(mo.xs[nxspec].param[18].name, sizeof(mo.xs[nxspec].param[18].name), "r_cool");
    snprintf(mo.xs[nxspec].param[18].unit, sizeof(mo.xs[nxspec].param[18].unit), "arcsec");
    mo.xs[nxspec].param[18].def=100.;
    mo.xs[nxspec].param[18].defstep=0.0;
    mo.xs[nxspec].param[18].llimit=0.0;
    mo.xs[nxspec].param[18].ulimit=1000000.0;
    snprintf(mo.xs[nxspec].param[19].name, sizeof(mo.xs[nxspec].param[19].name), "nh_cool");
    snprintf(mo.xs[nxspec].param[19].unit, sizeof(mo.xs[nxspec].param[19].unit), "1e22 cm^-2");
    mo.xs[nxspec].param[19].def=0.;
    mo.xs[nxspec].param[19].defstep=0.0;
    mo.xs[nxspec].param[19].llimit=0.0;
    mo.xs[nxspec].param[19].ulimit=1000000.0;
    mo.multiphase=nxspec;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "image");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "image");
    mo.xs[nxspec].type=2;
    mo.xs[nxspec].nparam=4;
/*      mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "eventset");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=0.;
    mo.xs[nxspec].param[0].defstep=0.;
    mo.xs[nxspec].param[0].llimit=0.;
    mo.xs[nxspec].param[0].ulimit=((float)NCOMP)/ARCSEC;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "phi");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=-60.;
    mo.xs[nxspec].param[1].defstep=mc.maxphi/ARCSEC/10./100.;
    mo.xs[nxspec].param[1].llimit=mc.minphi/ARCSEC;
    mo.xs[nxspec].param[1].ulimit=mc.maxphi/ARCSEC;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "psi");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=80.;
    mo.xs[nxspec].param[2].defstep=mc.maxpsi/ARCSEC/10./100.;
    mo.xs[nxspec].param[2].llimit=mc.minpsi/ARCSEC;
    mo.xs[nxspec].param[2].ulimit=mc.maxpsi/ARCSEC;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "roll");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), "deg");
    mo.xs[nxspec].param[3].def=0.;
    mo.xs[nxspec].param[3].defstep=10.;
    mo.xs[nxspec].param[3].llimit=0.;
    mo.xs[nxspec].param[3].ulimit=360.;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "photon");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "photon");
    mo.xs[nxspec].type=5;
    mo.xs[nxspec].nparam=4;
/*      mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "eventset");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=0.;
    mo.xs[nxspec].param[0].defstep=0.;
    mo.xs[nxspec].param[0].llimit=0.;
    mo.xs[nxspec].param[0].ulimit=((float)NCOMP)/ARCSEC;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "phi");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), "arcsec");
    mo.xs[nxspec].param[1].def=-60.;
    mo.xs[nxspec].param[1].defstep=mc.maxphi/ARCSEC/10./100.;
    mo.xs[nxspec].param[1].llimit=mc.minphi/ARCSEC;
    mo.xs[nxspec].param[1].ulimit=mc.maxphi/ARCSEC;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "psi");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), "arcsec");
    mo.xs[nxspec].param[2].def=80.;
    mo.xs[nxspec].param[2].defstep=mc.maxpsi/ARCSEC/10./100.;
    mo.xs[nxspec].param[2].llimit=mc.minpsi/ARCSEC;
    mo.xs[nxspec].param[2].ulimit=mc.maxpsi/ARCSEC;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "roll");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), "deg");
    mo.xs[nxspec].param[3].def=0.;
    mo.xs[nxspec].param[3].defstep=10.;
    mo.xs[nxspec].param[3].llimit=0.;
    mo.xs[nxspec].param[3].ulimit=360.;
    mo.photon=nxspec;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "lt");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "lt");
    mo.xs[nxspec].type=0;
    mo.xs[nxspec].nparam=12;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "0.17 keV");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=1.0;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=0.0;
    mo.xs[nxspec].param[0].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "0.37 keV");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=1.0;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "0.78 keV");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=1.0;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "1.70 keV");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=1.0;
    mo.xs[nxspec].param[3].defstep=0.0;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "3.70 keV");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), " ");
    mo.xs[nxspec].param[4].def=1.0;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "8.00 keV");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=1.0;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), " keV");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), " ");
    mo.xs[nxspec].param[6].def=0.0;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.0;
    mo.xs[nxspec].param[6].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "switch");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=1.0;
    mo.xs[nxspec].param[7].defstep=0.0;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "z");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=0.;
    mo.xs[nxspec].param[8].defstep=0.0;
    mo.xs[nxspec].param[8].llimit=0.0000;
    mo.xs[nxspec].param[8].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "O");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=0.33;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "Mg");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=0.33;
    mo.xs[nxspec].param[10].defstep=0.0;
    mo.xs[nxspec].param[10].llimit=0.0;
    mo.xs[nxspec].param[10].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "Fe");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=0.33;
    mo.xs[nxspec].param[11].defstep=0.0;
    mo.xs[nxspec].param[11].llimit=0.0;
    mo.xs[nxspec].param[11].ulimit=20.0;
    nxspec++;


    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "lth");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "lth");
    mo.xs[nxspec].type=0;
    mo.xs[nxspec].nparam=12;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "1/32 T");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=1.0;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=0.0;
    mo.xs[nxspec].param[0].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "1/16 T");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=1.0;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "1/8 T");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=1.0;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "1/4 T");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=1.0;
    mo.xs[nxspec].param[3].defstep=0.0;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "1/2 T");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), " ");
    mo.xs[nxspec].param[4].def=1.0;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "1 T");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=1.0;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), "kT");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), "keV");
    mo.xs[nxspec].param[6].def=5.0;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.01;
    mo.xs[nxspec].param[6].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "switch");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=1.0;
    mo.xs[nxspec].param[7].defstep=0.0;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "z");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=0.;
    mo.xs[nxspec].param[8].defstep=0.0;
    mo.xs[nxspec].param[8].llimit=0.0000;
    mo.xs[nxspec].param[8].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "O");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=0.33;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "Mg");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=0.33;
    mo.xs[nxspec].param[10].defstep=0.0;
    mo.xs[nxspec].param[10].llimit=0.0;
    mo.xs[nxspec].param[10].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "Fe");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=0.33;
    mo.xs[nxspec].param[11].defstep=0.0;
    mo.xs[nxspec].param[11].llimit=0.0;
    mo.xs[nxspec].param[11].ulimit=20.0;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "lta");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "lta");
    mo.xs[nxspec].type=0;
    mo.xs[nxspec].nparam=16;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "0.17 keV");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=1.0;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=0.0;
    mo.xs[nxspec].param[0].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "0.37 keV");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=1.0;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "0.78 keV");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=1.0;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "1.70 keV");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=1.0;
    mo.xs[nxspec].param[3].defstep=0.0;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "3.70 keV");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), " ");
    mo.xs[nxspec].param[4].def=1.0;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "8.00 keV");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=1.0;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), " keV");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), " ");
    mo.xs[nxspec].param[6].def=0.0;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.0;
    mo.xs[nxspec].param[6].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "switch");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=1.0;
    mo.xs[nxspec].param[7].defstep=0.0;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "z");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=0.;
    mo.xs[nxspec].param[8].defstep=0.0;
    mo.xs[nxspec].param[8].llimit=0.0000;
    mo.xs[nxspec].param[8].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "C");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=0.33;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "N");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=0.33;
    mo.xs[nxspec].param[10].defstep=0.0;
    mo.xs[nxspec].param[10].llimit=0.0;
    mo.xs[nxspec].param[10].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "O");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=0.33;
    mo.xs[nxspec].param[11].defstep=0.0;
    mo.xs[nxspec].param[11].llimit=0.0;
    mo.xs[nxspec].param[11].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[12].name, sizeof(mo.xs[nxspec].param[12].name), "Ne");
    snprintf(mo.xs[nxspec].param[12].unit, sizeof(mo.xs[nxspec].param[12].unit), " ");
    mo.xs[nxspec].param[12].def=0.33;
    mo.xs[nxspec].param[12].defstep=0.0;
    mo.xs[nxspec].param[12].llimit=0.0;
    mo.xs[nxspec].param[12].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[13].name, sizeof(mo.xs[nxspec].param[13].name), "Mg");
    snprintf(mo.xs[nxspec].param[13].unit, sizeof(mo.xs[nxspec].param[13].unit), " ");
    mo.xs[nxspec].param[13].def=0.33;
    mo.xs[nxspec].param[13].defstep=0.0;
    mo.xs[nxspec].param[13].llimit=0.0;
    mo.xs[nxspec].param[13].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[14].name, sizeof(mo.xs[nxspec].param[14].name), "Si");
    snprintf(mo.xs[nxspec].param[14].unit, sizeof(mo.xs[nxspec].param[14].unit), " ");
    mo.xs[nxspec].param[14].def=0.33;
    mo.xs[nxspec].param[14].defstep=0.0;
    mo.xs[nxspec].param[14].llimit=0.0;
    mo.xs[nxspec].param[14].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[15].name, sizeof(mo.xs[nxspec].param[15].name), "Fe");
    snprintf(mo.xs[nxspec].param[15].unit, sizeof(mo.xs[nxspec].param[15].unit), " ");
    mo.xs[nxspec].param[15].def=0.33;
    mo.xs[nxspec].param[15].defstep=0.0;
    mo.xs[nxspec].param[15].llimit=0.0;
    mo.xs[nxspec].param[15].ulimit=20.0;
    nxspec++;

     snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "ltha");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "ltha");
    mo.xs[nxspec].type=0;
    mo.xs[nxspec].nparam=16;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "N_H intr");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "1e22 cm-2");
    mo.xs[nxspec].param[0].def=1.0;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=0.0;
    mo.xs[nxspec].param[0].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "1/16 T");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=1.0;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "1/8 T");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=1.0;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "1/4 T");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=1.0;
    mo.xs[nxspec].param[3].defstep=0.0;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "1/2 T");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), " ");
    mo.xs[nxspec].param[4].def=1.0;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "1 T");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=1.0;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=100.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), "kT");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), "keV");
    mo.xs[nxspec].param[6].def=5.0;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.01;
    mo.xs[nxspec].param[6].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "switch");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=1.0;
    mo.xs[nxspec].param[7].defstep=0.0;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "z");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=0.;
    mo.xs[nxspec].param[8].defstep=0.0;
    mo.xs[nxspec].param[8].llimit=0.0000;
    mo.xs[nxspec].param[8].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "C");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=0.33;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "N");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=0.33;
    mo.xs[nxspec].param[10].defstep=0.0;
    mo.xs[nxspec].param[10].llimit=0.0;
    mo.xs[nxspec].param[10].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "O");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=0.33;
    mo.xs[nxspec].param[11].defstep=0.0;
    mo.xs[nxspec].param[11].llimit=0.0;
    mo.xs[nxspec].param[11].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[12].name, sizeof(mo.xs[nxspec].param[12].name), "Ne");
    snprintf(mo.xs[nxspec].param[12].unit, sizeof(mo.xs[nxspec].param[12].unit), " ");
    mo.xs[nxspec].param[12].def=0.33;
    mo.xs[nxspec].param[12].defstep=0.0;
    mo.xs[nxspec].param[12].llimit=0.0;
    mo.xs[nxspec].param[12].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[13].name, sizeof(mo.xs[nxspec].param[13].name), "Mg");
    snprintf(mo.xs[nxspec].param[13].unit, sizeof(mo.xs[nxspec].param[13].unit), " ");
    mo.xs[nxspec].param[13].def=0.33;
    mo.xs[nxspec].param[13].defstep=0.0;
    mo.xs[nxspec].param[13].llimit=0.0;
    mo.xs[nxspec].param[13].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[14].name, sizeof(mo.xs[nxspec].param[14].name), "Si");
    snprintf(mo.xs[nxspec].param[14].unit, sizeof(mo.xs[nxspec].param[14].unit), " ");
    mo.xs[nxspec].param[14].def=0.33;
    mo.xs[nxspec].param[14].defstep=0.0;
    mo.xs[nxspec].param[14].llimit=0.0;
    mo.xs[nxspec].param[14].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[15].name, sizeof(mo.xs[nxspec].param[15].name), "Fe");
    snprintf(mo.xs[nxspec].param[15].unit, sizeof(mo.xs[nxspec].param[15].unit), " ");
    mo.xs[nxspec].param[15].def=0.33;
    mo.xs[nxspec].param[15].defstep=0.0;
    mo.xs[nxspec].param[15].llimit=0.0;
    mo.xs[nxspec].param[15].ulimit=20.0;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "ltiso");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "ltiso");
    mo.xs[nxspec].type=0;
    mo.xs[nxspec].nparam=12;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
 
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "kT");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), "keV");
    mo.xs[nxspec].param[0].def=5.0;
    mo.xs[nxspec].param[0].defstep=0.0;
    mo.xs[nxspec].param[0].llimit=0.01;
    mo.xs[nxspec].param[0].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "switch");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=1.0;
    mo.xs[nxspec].param[1].defstep=0.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "z");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=0.;
    mo.xs[nxspec].param[2].defstep=0.0;
    mo.xs[nxspec].param[2].llimit=0.0000;
    mo.xs[nxspec].param[2].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "C/Fe");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=0.33;
    mo.xs[nxspec].param[3].defstep=0.0;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "N/Fe");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), " ");
    mo.xs[nxspec].param[4].def=0.33;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0;
    mo.xs[nxspec].param[4].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "O/Fe");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=0.33;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), "Ne/Fe");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), " ");
    mo.xs[nxspec].param[6].def=0.33;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.0;
    mo.xs[nxspec].param[6].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "Mg/Fe");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=0.33;
    mo.xs[nxspec].param[7].defstep=0.0;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "Si/Fe");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=0.33;
    mo.xs[nxspec].param[8].defstep=0.0;
    mo.xs[nxspec].param[8].llimit=0.0;
    mo.xs[nxspec].param[8].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "Fe");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=0.33;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "Rel T");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=0.5;
    mo.xs[nxspec].param[10].defstep=0.5;
    mo.xs[nxspec].param[10].llimit=0.0;
    mo.xs[nxspec].param[10].ulimit=1.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "Rel A");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=1.0;
    mo.xs[nxspec].param[11].defstep=1.0;
    mo.xs[nxspec].param[11].llimit=0.0;
    mo.xs[nxspec].param[11].ulimit=20.0;
    nxspec++;

    snprintf(mo.xs[nxspec].name1, sizeof(mo.xs[nxspec].name1), "ltpo");
    snprintf(mo.xs[nxspec].name2, sizeof(mo.xs[nxspec].name2), "ltpo");
    mo.xs[nxspec].type=0;
    mo.xs[nxspec].nparam=12;
/*       mo.xs[nxspec].param=(param_struct*)malloc(mo.xs[nxspec].nparam*sizeof(param_struct));  */
    snprintf(mo.xs[nxspec].param[0].name, sizeof(mo.xs[nxspec].param[0].name), "alpha");
    snprintf(mo.xs[nxspec].param[0].unit, sizeof(mo.xs[nxspec].param[0].unit), " ");
    mo.xs[nxspec].param[0].def=1.0;
    mo.xs[nxspec].param[0].defstep=1.0;
    mo.xs[nxspec].param[0].llimit=-10.0;
    mo.xs[nxspec].param[0].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[1].name, sizeof(mo.xs[nxspec].param[1].name), "T min");
    snprintf(mo.xs[nxspec].param[1].unit, sizeof(mo.xs[nxspec].param[1].unit), " ");
    mo.xs[nxspec].param[1].def=0.0;
    mo.xs[nxspec].param[1].defstep=1.0;
    mo.xs[nxspec].param[1].llimit=0.0;
    mo.xs[nxspec].param[1].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[2].name, sizeof(mo.xs[nxspec].param[2].name), "T max");
    snprintf(mo.xs[nxspec].param[2].unit, sizeof(mo.xs[nxspec].param[2].unit), " ");
    mo.xs[nxspec].param[2].def=3.0;
    mo.xs[nxspec].param[2].defstep=1.0;
    mo.xs[nxspec].param[2].llimit=0.0;
    mo.xs[nxspec].param[2].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[3].name, sizeof(mo.xs[nxspec].param[3].name), "switch");
    snprintf(mo.xs[nxspec].param[3].unit, sizeof(mo.xs[nxspec].param[3].unit), " ");
    mo.xs[nxspec].param[3].def=1.0;
    mo.xs[nxspec].param[3].defstep=0.0;
    mo.xs[nxspec].param[3].llimit=0.0;
    mo.xs[nxspec].param[3].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[4].name, sizeof(mo.xs[nxspec].param[4].name), "z");
    snprintf(mo.xs[nxspec].param[4].unit, sizeof(mo.xs[nxspec].param[4].unit), " ");
    mo.xs[nxspec].param[4].def=0.;
    mo.xs[nxspec].param[4].defstep=0.0;
    mo.xs[nxspec].param[4].llimit=0.0000;
    mo.xs[nxspec].param[4].ulimit=10.0;
    snprintf(mo.xs[nxspec].param[5].name, sizeof(mo.xs[nxspec].param[5].name), "C");
    snprintf(mo.xs[nxspec].param[5].unit, sizeof(mo.xs[nxspec].param[5].unit), " ");
    mo.xs[nxspec].param[5].def=0.33;
    mo.xs[nxspec].param[5].defstep=0.0;
    mo.xs[nxspec].param[5].llimit=0.0;
    mo.xs[nxspec].param[5].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[6].name, sizeof(mo.xs[nxspec].param[6].name), "N");
    snprintf(mo.xs[nxspec].param[6].unit, sizeof(mo.xs[nxspec].param[6].unit), " ");
    mo.xs[nxspec].param[6].def=0.33;
    mo.xs[nxspec].param[6].defstep=0.0;
    mo.xs[nxspec].param[6].llimit=0.0;
    mo.xs[nxspec].param[6].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[7].name, sizeof(mo.xs[nxspec].param[7].name), "O");
    snprintf(mo.xs[nxspec].param[7].unit, sizeof(mo.xs[nxspec].param[7].unit), " ");
    mo.xs[nxspec].param[7].def=0.33;
    mo.xs[nxspec].param[7].defstep=0.0;
    mo.xs[nxspec].param[7].llimit=0.0;
    mo.xs[nxspec].param[7].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[8].name, sizeof(mo.xs[nxspec].param[8].name), "Ne");
    snprintf(mo.xs[nxspec].param[8].unit, sizeof(mo.xs[nxspec].param[8].unit), " ");
    mo.xs[nxspec].param[8].def=0.33;
    mo.xs[nxspec].param[8].defstep=0.0;
    mo.xs[nxspec].param[8].llimit=0.0;
    mo.xs[nxspec].param[8].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[9].name, sizeof(mo.xs[nxspec].param[9].name), "Mg");
    snprintf(mo.xs[nxspec].param[9].unit, sizeof(mo.xs[nxspec].param[9].unit), " ");
    mo.xs[nxspec].param[9].def=0.33;
    mo.xs[nxspec].param[9].defstep=0.0;
    mo.xs[nxspec].param[9].llimit=0.0;
    mo.xs[nxspec].param[9].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[10].name, sizeof(mo.xs[nxspec].param[10].name), "Si");
    snprintf(mo.xs[nxspec].param[10].unit, sizeof(mo.xs[nxspec].param[10].unit), " ");
    mo.xs[nxspec].param[10].def=0.33;
    mo.xs[nxspec].param[10].defstep=0.0;
    mo.xs[nxspec].param[10].llimit=0.0;
    mo.xs[nxspec].param[10].ulimit=20.0;
    snprintf(mo.xs[nxspec].param[11].name, sizeof(mo.xs[nxspec].param[11].name), "Fe");
    snprintf(mo.xs[nxspec].param[11].unit, sizeof(mo.xs[nxspec].param[11].unit), " ");
    mo.xs[nxspec].param[11].def=0.33;
    mo.xs[nxspec].param[11].defstep=0.0;
    mo.xs[nxspec].param[11].llimit=0.0;
    mo.xs[nxspec].param[11].ulimit=20.0;
    nxspec++;

    fprintf(stderr,"Loaded %d astrophysical models.\n",nxspec);


  fprintf(stderr,"----------------------------------------------------------------------\n");
    /* PARSER */
    /* CURRENTLY CANNOT HANDLE PARENTHESES */

  using_history(); 
  while (1) { 
#ifdef MPI
    if (mode.mpirank==0) {
      tempptr4=readline("XMC> "); 
      if (tempptr4==NULL) {fprintf(stderr,"\n"); fprintf(stderr,"Exiting XMC\n");exit(1);}
      sprintf(temps2,"%s",tempptr4);
      printf("sending %s to 1 and up \n",temps2); 
      for (mpistep=1;mpistep<mode.mpisize;mpistep++) {
        MPI_Send(temps2,strlen(temps2),MPI_CHAR,mpistep,4096,MPI_COMM_WORLD);
      }
      //MPI_Recv(temps2,4096,MPI_CHAR,0,4096,MPI_COMM_WORLD,&mpistatus);
    } else {
      MPI_Recv(temps2,4096,MPI_CHAR,0,4096,MPI_COMM_WORLD,&mpistatus);
      tempptr4=temps2;
      //printf("received %s \n",temps2); 
    }

#endif
#ifndef MPI
    tempptr4=readline("XMC> "); 
#endif
    if (tempptr4==NULL) {fprintf(stderr,"\n"); fprintf(stderr,"Exiting XMC\n");exit(1);}
        add_history(tempptr4);  
    if (!XMC_LINE_HAS_TEXT(tempptr4)) goto done;
    tempptr2=strdup(tempptr4);
    fprintf(stderr,"\n");

    /* GET COMMAND */
    tempptr1=strtok(tempptr4," ");

    
    /* BATCH MODE */
    if ((strstr("run",tempptr1)!=NULL)) {
      tempptr1=strtok(NULL," ");
      batch=1;
#ifdef MPI
      if (mode.mpirank==0) {
        inbafile=fopen(tempptr1,"r");
        if (inbafile==NULL) {
          fprintf(stderr,"File does not exist.\n");
          batch=0;
          goto badcommand;
        }
      } else {
        printf("skipping open file, go to receive \n");
      }
#endif
#ifndef MPI
      inbafile=fopen(tempptr1,"r");
      if (inbafile==NULL) {
        fprintf(stderr,"File does not exist.\n");
        batch=0;
        goto badcommand;
      }
#endif
#ifdef MPI
    
      if (mode.mpirank==0) {
        while(fgets(line2,4096,inbafile)) {
   /* check if we should send to specific processors */
          d=strlen(line2); 
          if (d==1) { goto done; }
          tempptr4=strncpy(temps1,line2,d-1);
          temps1[d-1]='\0';
          strcpy(temps4,temps1);   
          sprintf(temps2,"sho\0");
          tempptr5=temps1;
          tempptr1=strtok(tempptr5," ");
          //printf("%s \n", tempptr5); 
          tempdd5=atoi(tempptr1);
          //printf("dd5 %d\n",tempdd5);
          if (atoi(tempptr1)!=0) {
            tempptr4=tempptr5+2;
            sprintf(temps3,"%s\0",tempptr4);
          }
          for (mpistep=1;mpistep<mode.mpisize;mpistep++) {
            if (tempdd5!=0) {
              if ((tempdd5-1)==mpistep) {
                //printf("Sending3 %s to process %d\n",temps3,mpistep); 
                MPI_Send(temps3,strlen(temps3),MPI_CHAR,mpistep,4096,MPI_COMM_WORLD);
              }
              if ((tempdd5-1)!=mpistep) {
                //printf("Sending2 %s to process %d\n",temps2,mpistep); 
                MPI_Send(temps2,strlen(temps2),MPI_CHAR,mpistep,4096,MPI_COMM_WORLD);
              }
            } else {
              //printf("Sending1 %s to process %d\n",temps4,mpistep);
              MPI_Send(temps4,strlen(temps4),MPI_CHAR,mpistep,4096,MPI_COMM_WORLD);
            }
          }
          if (tempdd5!=0) {
            if ((tempdd5-1)!=0) {
              //printf("Sending03 %s to process 0\n",temps2);
              tempptr4=temps2;
            }
            if ((tempdd5-1)==0) {
              //printf("Sending02 %s to process 0\n",temps3);
              tempptr4=temps3;
            }
          } else {
            //printf("Sending01 %s to process 0\n",temps4);
            tempptr4=temps4;
          } 
       
          tempptr2=strdup(tempptr4);
          fprintf(stderr,"P%i %s\n",mode.mpirank,tempptr2);
          tempptr1=strtok(tempptr4," ");
           
          goto batchskip;
        batchreturn: ;
        }
        fclose(inbafile);
      } else {
      batchslavereturn:;
      
        for(i=0;i<4096;i++) {line2[i]='\0';}
        //printf("skipping open file, go to receive 3 \n"); 
        MPI_Recv(line2,4096,MPI_CHAR,0,4096,MPI_COMM_WORLD,&mpistatus);
        //printf("line2 %s \n",line2);
        //mpimessage++;
        d=strlen(line2);
        if (d==1) { goto done; }
        sprintf(temps1,"");
        tempptr4=strcpy(temps1,line2);
        temps1[d]='\0';
        tempptr4=temps1;
        add_history((char*)temps1); 
        tempptr2=strdup(tempptr4);
        fprintf(stderr,"P%i %s\n",mode.mpirank,tempptr2);
        tempptr1=strtok(tempptr4," ");
        goto batchskip;
      }
#endif

#ifndef MPI
      while(fgets(line2,4096,inbafile)) {
        d=strlen(line2);
        if (d==1) { goto done; }
        tempptr4=strncpy(temps1,line2,d-1);
        temps1[d-1]='\0';
        tempptr4=temps1;
        add_history((char*)temps1); 
        tempptr2=strdup(tempptr4);
        fprintf(stderr,"%s\n",tempptr2);
        tempptr1=strtok(tempptr4," ");
        goto batchskip;
      batchreturn: ;
      }
      fclose(inbafile);
#endif
      batch=0;
      lastbatch=1;
      goto done;
    } //end BATCH MODE
    
    batchskip: ;

 
    /* EXPOSURE */
    if (strstr("exposure",tempptr1)!=NULL) {
          tempptr1=strtok(NULL," ");
	  if (tempptr1==NULL) goto badcommand;
	  if (mode.instrument==0) {
           read_expo_file_sas(tempptr1,&mc);
	  }
	  if (mode.instrument==1) {
           (void) read_expo_file_acis(tempptr1,&mc);
	  }
	  if (mode.instrument==3) {
           read_expo_file_epic(tempptr1,&mc);
	  }
	  mo.time=mc.maxtime;
	  goto done;
    }
 
    /* QUIT */
    if ((strstr("exit",tempptr1)!=NULL) || 
	(strstr("quit",tempptr1)!=NULL)) {
        cpgclos();
	return(1);
    }

    /* HELP */
    if ((strstr("help",tempptr1)!=NULL) || 
	(strstr("?",tempptr1)!=NULL)) {
 
      fprintf(stderr,"ALLOWED COMMANDS IN XMC: <argument(default)>\n");
      fprintf(stderr,"---------------------------------------------------------------------\n");
      fprintf(stderr,"BASIC COMMANDS\n");
      fprintf(stderr," model <model string>\n");
      fprintf(stderr," data <data file name>\n");
      fprintf(stderr," background <background data file name>\n");
      fprintf(stderr," fit \n");
      fprintf(stderr," error <parameter number string>\n");
      fprintf(stderr," compare \n");
      fprintf(stderr," simulate \n");
      fprintf(stderr," set\n");
      fprintf(stderr," show\n");
      fprintf(stderr," grid <parameter#> <min value> <max value> <steps>...\n");
      fprintf(stderr," freeze <parameter number>\n");
      fprintf(stderr," tie <parameter number> <parameter number>\n");
      fprintf(stderr," untie <parameter number> <parameter number>\n");
      fprintf(stderr," newpar <parameter number> <parameter value>\n");
      fprintf(stderr," newstep <parameter number> <step value>\n");
      fprintf(stderr," newfraction <parameter number> <step value>\n");
      fprintf(stderr," newstepfraction <parameter number> <step value>\n");
      fprintf(stderr," time <integration time(1000.)>\n");
      fprintf(stderr," bootstrap <number of trials>\n");
      fprintf(stderr," quit/exit\n");
      fprintf(stderr," help/?\n");
      fprintf(stderr," run <batch file name>\n");
      fprintf(stderr," force <all parameter values>...\n");
      fprintf(stderr," statistic <chi/cm>\n");
      fprintf(stderr," modelnames\n");
      fprintf(stderr," writedata\n");
      fprintf(stderr," writemodel\n");
      fprintf(stderr," oversimulate\n");
      fprintf(stderr," randomization\n");
      fprintf(stderr,"DISPLAY COMMANDS\n");
      fprintf(stderr," createct \n");
      fprintf(stderr," clear\n");
      fprintf(stderr," plotrange <low in A> <high in A>\n");
      fprintf(stderr," binsize[0] <width in A>\n");
      fprintf(stderr,"RGS SPECIFIC COMMANDS\n");
      fprintf(stderr," exposure <filename>\n");
      fprintf(stderr," extract <phi> <psi> <dE at 1 keV> <filenumber>\n");
      fprintf(stderr," extractm <phi> <psi> <dE at 1 keV> <filenumber>\n");
      fprintf(stderr," extractb <phi> <psi> <dE at 1 keV> <filenumber>\n");
      fprintf(stderr," eventspatial <filename>\n");
      fprintf(stderr," eventspectralspatial <filename>\n");
      fprintf(stderr," location <attitude history filename>\n");
      fprintf(stderr," ecut <minwave> <maxwave>\n");
      fprintf(stderr," wcut <minwave> <maxwave>\n");
      fprintf(stderr," psicut <minpsi> <maxpsi>\n");
      fprintf(stderr," phicut <minphi> <maxphi>\n");
      fprintf(stderr," bcut <dE at 1 keV> \n");
      fprintf(stderr," firstorder <switch> \n");
      fprintf(stderr," secondorder <switch> \n");
      fprintf(stderr," bit <bit ordering mask(31)>\n");
      fprintf(stderr," gti <good time interval fraction(1.0)>\n");
      fprintf(stderr," removeexposure\n");
      fprintf(stderr," removedata\n");
      fprintf(stderr," removebackground\n");
      fprintf(stderr," rgsset <rgsnumber(0)>\n");
      fprintf(stderr," deconvolve\n");
      fprintf(stderr,"---------------------------------------------------------------------\n");

      goto done;
    }

    /* RANDOMCT */
    if (strstr("createct",tempptr1)!=NULL) {
      randomct();
      goto done;
    }
 
    /* LOADCT */
    if (strstr("loadct",tempptr1)!=NULL) {
      { int reversed;
       tempptr1=strtok(NULL," ");
       if (tempptr1==NULL) {  goto badcommand;}
       tempptr2=strtok(NULL," ");
       if (tempptr2==NULL) {  goto badcommand;}
       tempptr3=strtok(NULL," ");
       if (tempptr3==NULL)  reversed=0; else reversed=1;
       loadct(tempptr1,tempptr2,&reversed);
      goto done;
      }
    }
 
    /* FORCE */
    if (strstr("force",tempptr1)!=NULL) {
      for (c=0;c<nparams;c++) {
      tempptr1=strtok(NULL," ,");
      if (tempptr1==NULL) {
        fprintf(stderr,"Not enough parameters.\n");
        goto badcommand;
      }
      params[c]=atof(tempptr1);
      }
      goto done;
    }
  
    /* EXTRACT */
    if (strstr("extract",tempptr1)!=NULL) {
      if (data.nphotons==0) goto badcommand;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) {  goto badcommand;}
      tempf1=atof(tempptr1)*ARCSEC;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) {  goto badcommand;}
      tempf2=atof(tempptr1)*ARCSEC;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) {  goto badcommand;}
      tempf3=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      tempd2=0;
      tempd3=0;
      if (tempptr1!=NULL) {
      tempd1=atoi(tempptr1);
      extract(&data,&model,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&model.nphotons);
      tempd2=1;
      tempd3=1;
      extract(&data,&model,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&model.nphotons);
      } else {
      tempd1=0;
      extract(&data,&model,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&model.nphotons);
      tempd2=1;
      tempd3=1;
      extract(&data,&model,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&model.nphotons);
      }
      goto done;
    }

    if (strstr("flux",tempptr1)!=NULL) {
      tempf1=0.5*(mc.phicutlow+mc.phicuthigh);
      tempf2=0.5*(mc.psicutlow+mc.psicuthigh);
      tempf3=0.1;
      tempd1=0;
      tempd2=1;
      tempd3=1;
      mode.flux=1;
      plot_model(&mo,&model,&mode,&mc);
      extract(&data,&model,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&model.nphotons);
      mode.flux=0;
     goto done;
    }

    /* EXTRACT */
    if (strstr("extractm",tempptr1)!=NULL) {
      if (model.nphotons==0) goto badcommand;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) {  goto badcommand;}
      tempf1=atof(tempptr1)*ARCSEC;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) {  goto badcommand;}
      tempf2=atof(tempptr1)*ARCSEC;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) {  goto badcommand;}
      tempf3=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      tempd2=0;
      tempd3=0;
      if (tempptr1!=NULL) {
      tempd1=atoi(tempptr1);
      extract(&model,&data,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&data.nphotons);
      tempd2=1;
      tempd3=1;
      extract(&data,&model,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&model.nphotons);
      } else {
      tempd1=0;
      extract(&model,&data,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&data.nphotons);
      tempd2=1;
      tempd3=1;
      extract(&data,&model,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&model.nphotons);
      }
      goto done;
    }

    if (strstr("binsize",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1!=NULL) {
        mode.binsize[0]=atof(tempptr1);
        if (mode.chimode==1 || mode.chimode==3) {
          FF=0.07*(0.1/mode.binsize[0]);
        }
        if (mode.chimode==2) {
          FF=0.07*(0.1/mode.binsize[0]);
        }
        tempptr1=strtok(NULL," ");
        if (tempptr1!=NULL) {
          mode.binsize[1]=atof(tempptr1);
          tempptr1=strtok(NULL," ");
          if (tempptr1!=NULL) mode.binsize[2]=atof(tempptr1);
        }
    
        if (mode.instrument==2 || mode.instrument==3 || mode.instrument==1) { 
          if (mode.binsizemode==0) {
            fprintf(stderr,"Changed energy bin size to %f keV.\n",mode.binsize[0]);
            fprintf(stderr,"Changed radial bin size to %f arcseconds.\n",mode.binsize[1]);
            fprintf(stderr,"Changed azimuthal bin size to %f radians.\n",mode.binsize[2]);
          } else {
            fprintf(stderr,"Changed energy bin size to %f keV.\n",mode.binsize[0]);
            fprintf(stderr,"Changed x (phi) bin size to %f arcseconds.\n",mode.binsize[1]);
            fprintf(stderr,"Changed y (psi) bin size to %f arcseconds.\n",mode.binsize[2]);
          }
        } else {
            fprintf(stderr,"Changed wavelength bin size to %f Angstroms.\n",mode.binsize[0]);
            fprintf(stderr,"Changed cross-dispersion bin size to %f arcseconds.\n",mode.binsize[1]);
            fprintf(stderr,"Changed pulseheight bin size to %f keV.\n",mode.binsize[2]);
         mode.binsize[2]=mode.binsize[2]/mc.phrebin;
        }
        goto done;
      } else {
        goto badcommand;
      }
    }


    if (strstr("bintype",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
       if (tempptr1!=NULL) {
         mode.binsizemode=atoi(tempptr1);
       } else {
         goto badcommand;
       }
       if (mode.binsizemode==0) fprintf(stderr,"Changed bin type to radial.\n");
       else if (mode.binsizemode==1) {   
         fprintf(stderr,"Changed bin type to x-y.\n");
         mode.binsize[1]=10;
         mode.binsize[2]=10;
       }
       else goto badcommand;
       goto done;
    }

    if (strstr("findbin",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1!=NULL) {
        tempf1=atof(tempptr1)*ARCSEC;
       } else {
         goto badcommand;
       }
      tempptr1=strtok(NULL," ");
      if (tempptr1!=NULL) {
        tempf2=atof(tempptr1)*ARCSEC;
      } else {
        goto badcommand;
      }
 
      tempptr1=strtok(NULL," ");
      if (tempptr1!=NULL) {
        tempf3=atof(tempptr1);
      } else {
        goto badcommand;
      }
 
      findbin2(tempf1,tempf2,tempf3,mode.bintree); 
      goto done;
    }

    if (strstr("adaptivebin",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
 
      if (tempptr1!=NULL) {
        mode.ctsperbin=atoi(tempptr1);
      } else {
        goto badcommand;
      }
 
      mode.adapratio[0]=1;
      mode.adapratio[1]=1;
      mode.adapratio[2]=1;
 
      tempptr1=strtok(NULL," ");
      if (tempptr1!=NULL) {
        mode.adapratio[0]=atof(tempptr1);
      } else {
        goto skipadapratio;
      }
 
      tempptr1=strtok(NULL," ");
      if (tempptr1!=NULL) {
      mode.adapratio[1]=atof(tempptr1);
      } else {
        goto badcommand;
      }
 
      tempptr1=strtok(NULL," ");
      if (tempptr1!=NULL) {
      mode.adapratio[2]=atof(tempptr1);
      } else {
        goto badcommand;
      }
 
    skipadapratio:;
      mode.adapflag=0;
      tempf1=0.5*(mc.phicutlow+mc.phicuthigh);
      tempf2=0.5*(mc.psicutlow+mc.psicuthigh);
      tempf3=0.1;
      tempd1=0;
      tempd2=0;
      tempd3=0;
      extract(&data,&model,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&model.nphotons);
 /*     tempd1=1; */
/*      tempd2=0; */
/*      tempd3=0; */
/*      extract(&model,&data,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&data.nphotons); */

      mode.bintree=(struct bin_struct*)calloc(1000000,sizeof(struct bin_struct));

      if (mode.instrument==2 || mode.instrument==3 || mode.instrument==1) {
	if (mode.binsizemode==0) {
   	  mode.bintree->xc=0.25*sqrt( (mc.phicuthigh-mc.phicutlow)*(mc.phicuthigh-mc.phicutlow)+
	   		           (mc.psicuthigh-mc.psicutlow)*(mc.psicuthigh-mc.psicutlow));
	  mode.bintree->yc=M_PI;
	  mode.bintree->xw=0.5*sqrt( (mc.phicuthigh-mc.phicutlow)*(mc.phicuthigh-mc.phicutlow)+
	         	       (mc.psicuthigh-mc.psicutlow)*(mc.psicuthigh-mc.psicutlow));
	  mode.bintree->yw=2*M_PI;
          /*      mode.bintree->xc=750.*ARCSEC; */
 	  /* 	mode.bintree->yc=M_PI;   */
 	  /* 	mode.bintree->xw=1500.*ARCSEC; */
 	  /* 	mode.bintree->yw=2*M_PI;     */
	} else {
          /* 	mode.bintree->xc=(0.5*(mc.phicutlow+mc.phicuthigh)); */
          /* 	mode.bintree->yc=(0.5*(mc.psicutlow+mc.psicuthigh)); */
          mode.bintree->xw=((mc.phicuthigh-mc.phicutlow));
          mode.bintree->yw=((mc.psicuthigh-mc.psicutlow));
	  mode.bintree->xc=0.0;
	  mode.bintree->yc=0.0;
          /* 	  mode.bintree->xw=2000.*ARCSEC; */
          /* 	  mode.bintree->yw=2000.*ARCSEC; */
	}

/*       mode.bintree->Ec=(HC/mc.maxwave+HC/mc.minwave)*0.5; */
/*       mode.bintree->Ew=(HC/mc.minwave-HC/mc.maxwave); */
	mode.bintree->Ec=(HC/mc.maxwave*(1+mode.redshift)+HC/mc.minwave*(1+mode.redshift))*0.5;
        mode.bintree->Ew=(HC/mc.minwave*(1+mode.redshift)-HC/mc.maxwave*(1+mode.redshift));

        printf(" XW %f ratio: %f\n", mode.bintree->xw/ARCSEC,mode.adapratio[0]);
        printf(" XC %f \n", mode.bintree->xc/ARCSEC);
        if (mode.binsizemode==0) {
          printf(" YW %f ratio: %f\n", mode.bintree->yw,mode.adapratio[1]);
          printf(" YC %f \n", mode.bintree->yc);
        } else {
          printf(" YW %f ratio: %f\n", mode.bintree->yw/ARCSEC,mode.adapratio[1]);
          printf(" YC %f \n", mode.bintree->yc/ARCSEC);
        }
        printf(" EW %f ratio: %f\n", mode.bintree->Ew,mode.adapratio[2]);
        printf(" EC %f \n", mode.bintree->Ec);
      } else {
/*       mode.bintree->xc=0.5*(mc.psicutlow+mc.psicuthigh); */
        mode.bintree->xw=(mc.psicuthigh-mc.psicutlow);
/*       mode.bintree->yc=mc.nph/2.; */
/*       mode.bintree->yw=mc.nph; */
/*       mode.bintree->Ec=(mc.maxwave+mc.minwave)*0.5; */
/*       mode.bintree->Ew=(mc.maxwave-mc.minwave); */
	mode.bintree->xc=0.0;
/* 	mode.bintree->xw=320.*ARCSEC; */
        mode.bintree->yc=mc.nph/2.;
        mode.bintree->yw=mc.nph;
        mode.bintree->Ec=(mc.maxwave/(1+mode.redshift)+mc.minwave/(1+mode.redshift))*0.5;
        mode.bintree->Ew=(mc.maxwave/(1+mode.redshift)-mc.minwave/(1+mode.redshift));
        
        printf(" XW %f ratio: %f\n", mode.bintree->xw/ARCSEC,mode.adapratio[0]);
        printf(" XC %f \n", mode.bintree->xc/ARCSEC);
        printf(" YW %f ratio: %f\n", mode.bintree->yw,mode.adapratio[1]);
        printf(" YC %f \n", mode.bintree->yc);
        printf(" EW %f ratio: %f\n", mode.bintree->Ew,mode.adapratio[2]);
        printf(" EC %f \n", mode.bintree->Ec); 
      }
 
      mode.seqbins=0;mode.nadapbins=0;
      if (mode.instrument==2 || mode.instrument==3 || mode.instrument==1) {
	makebins(data.xdsp,data.azim,data.wave,data.nphotons,mode.bintree,0,mode.ctsperbin,&mode.nadapbins,&mode.adapratio[0],&mode.adapratio[1],&mode.adapratio[2]); 
      } else {
	makebins(data.xdsp,data.azim,data.wave,data.nphotons,mode.bintree,0,mode.ctsperbin,&mode.nadapbins,&mode.adapratio[0],&mode.adapratio[1],&mode.adapratio[2]); 
      }
      mode.nadapbins++;
      countbins(mode.bintree, &mode.seqbins);
      mode.adapflag=1;
      mode.bintree=(struct bin_struct*)realloc(mode.bintree,mode.nadapbins*sizeof(struct bin_struct));
      fprintf(stderr,"Made %ld %i bins.\n",mode.nadapbins,mode.seqbins);

      goto done;
    } // end adaptivebin

    
    if (strstr("statistic",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (strstr("chisquared",tempptr1)!=NULL) {
        mode.chimode=1;
        dW=50.0;
        FF=0.01*(0.1/mode.binsize[0]);
        goto done;
      }
      if (strstr("both",tempptr1)!=NULL) {
        mode.chimode=2;
        dW=50.0*0.336;
        FF=0.01*(0.1/mode.binsize[0]);
        goto done;
      }
      if (strstr("poisson",tempptr1)!=NULL) {
        mode.chimode=3;
        dW=50.0;
        FF=0.01*(0.1/mode.binsize[0]);
        goto done;
      }
      mode.chimode=0;
      dW=0.336;
      FF=1.0;
     
      goto done;
    }


    /* CLEAR */
    if (strstr("clear",tempptr1)!=NULL) {
      goto done;
    }

/*      makem:; */
    if (strstr("model",tempptr1)!=NULL) {
     /* GET MODELS */
     nmodels=0;
     while (1) {
       tempptr1=strtok(NULL,"*+");
       if (tempptr1==NULL) break;
       if (nmodels>=MAXMODELS) {
         fprintf(stderr,"Too many model terms.\n");
         goto badcommand;
       }
       recognized=0;
       reclength=999;
       for (c=0;c<nxspec;c++) {
         if (strstr(mo.xs[c].name1,tempptr1)!=NULL) { 
           if ((strstr(mo.xs[c].name1,tempptr1)-mo.xs[c].name1)<reclength) {
           mod[nmodels]=c;
           recognized++;
           if (reclength!=999) recognized--;
           reclength=(strstr(mo.xs[c].name1,tempptr1)-mo.xs[c].name1);
           }
         }
       }
       if (recognized!=1) {
         fprintf(stderr,"Unrecognized or ambiguous model: %s\n",tempptr1);
         goto badcommand;
       }
       nmodels++;
     }
 
     /* GET DELIMETERS */
     ndelimeters=0;
     tempncomponents=1;
     while (1) {
       tempptr[0]=strstr(tempptr2,"*");
       tempptr[1]=strstr(tempptr2,"+"); 
       if (tempptr[0]==NULL && 
           tempptr[1]==NULL) break; 
       if (ndelimeters>=MAXMODELS-1) {
         fprintf(stderr,"Too many model delimiters.\n");
         goto badcommand;
       }
       tempptr1=tempptr2+strlen(tempptr2);
       for (c=0;c<2;c++) if (tempptr[c]<tempptr1 && tempptr[c]!=NULL) {
         tempptr1=tempptr[c];
         del[ndelimeters]=c;
         tempptr2=tempptr[c]+1;
         if (c==1) {
           tempncomponents++;
           if (tempncomponents>NCOMP) {
             fprintf(stderr,"Too many model components.\n");
             goto badcommand;
           }
         }
       }
       ndelimeters++;
     }
     del[ndelimeters]=1;
     if ((nmodels-ndelimeters)!=1) {
       fprintf(stderr,"Misunderstood model: Delimeters= %d Models= %d.\n",ndelimeters,nmodels);
       goto badcommand; 
     }
  
     /* FORMULATE MODELS */
     /* Keep parsing transactional so invalid models do not corrupt the active model. */
     for (c=0;c<NCOMP;c++) {
       tempcomp[c].aspec = -1;
       tempcomp[c].spat = -1;
       tempcomp[c].nmspec = 0;
       for (e=0;e<MULMODELS;e++) tempcomp[c].mspec[e] = -1;
     }
     d=0;
     for (c=0;c<tempncomponents;c++) {
       mspec=0; aspec=0; spat=0; special=0; background=0;
       while (1) {
         if (mo.xs[mod[d]].type==0) { tempcomp[c].aspec=mod[d]; aspec++; }
         if (mo.xs[mod[d]].type==1) {
           if (mspec>=MULMODELS) {
             fprintf(stderr,"Too many multiplicative models in component.\n");
             goto badcommand;
           }
           tempcomp[c].mspec[mspec]=mod[d]; mspec++;
         }
         if (mo.xs[mod[d]].type==2) { tempcomp[c].spat=mod[d]; spat++;}
         if (mo.xs[mod[d]].type==4) {tempcomp[c].aspec=-1; background++;}/* Background */
         if (mo.xs[mod[d]].type==5) {tempcomp[c].aspec=-mod[d]; special++;}/* Spectral spatial models*/
 
         if (d>=ndelimeters || del[d]==1) {d++;break;}
         d++;
       }
       tempcomp[c].nmspec=mspec;
       if (background>0) {
         if (background!=1 || special!=0 || aspec!=0 || spat!=0) {
           fprintf(stderr,"Misunderstood model: Background= %d SpectralSpatial= %d Additive= %d Spatial= %d.\n",background,special,aspec,spat);
           goto badcommand;
         }
       } else if (special>0) {
         if (special!=1 || aspec!=0 || spat!=0) {
           fprintf(stderr,"Misunderstood model: SpectralSpatial= %d Additive= %d Spatial= %d.\n",special,aspec,spat);
           goto badcommand;
         }
       } else if (aspec!=1 || spat!=1) {
         fprintf(stderr,"Misunderstood model: Additive= %d Spatial= %d.\n",aspec,spat);
         goto badcommand; 
       }
     }
     mo.ncomponents=tempncomponents;
     for (c=0;c<NCOMP;c++) mo.comp[c]=tempcomp[c];
 
     /* SETUP PARAMETERS */
     d=0;
     for (c=0;c<mo.ncomponents;c++) {
       /* MULTIPLICATIVE */
       if (mo.comp[c].aspec>=0 || mo.comp[c].aspec<-1) {
         for (e=0;e<mo.comp[c].nmspec;e++) {
           for (f=0;f<mo.xs[mo.comp[c].mspec[e]].nparam;f++) {
             params[d]=mo.xs[mo.comp[c].mspec[e]].param[f].def;
             stepp[d]=MAX(mo.xs[mo.comp[c].mspec[e]].param[f].defstep*100.,0);
             mo.paraml[d]=mo.xs[mo.comp[c].mspec[e]].param[f].llimit;
             mo.paramu[d]=mo.xs[mo.comp[c].mspec[e]].param[f].ulimit;
             d++;
           }
         }
       /* ADDITIVE */
         if (mo.comp[c].aspec>=0) {
           for (f=0;f<mo.xs[mo.comp[c].aspec].nparam;f++) {
             params[d]=mo.xs[mo.comp[c].aspec].param[f].def;
             stepp[d]=MAX(mo.xs[mo.comp[c].aspec].param[f].defstep*100.,0);
             mo.paraml[d]=mo.xs[mo.comp[c].aspec].param[f].llimit;
             mo.paramu[d]=mo.xs[mo.comp[c].aspec].param[f].ulimit;
             d++;
           }
         }
         if (mo.comp[c].aspec<-1) {
           for (f=0;f<mo.xs[abs(mo.comp[c].aspec)].nparam;f++) {
             params[d]=mo.xs[abs(mo.comp[c].aspec)].param[f].def;
             stepp[d]=MAX(mo.xs[abs(mo.comp[c].aspec)].param[f].defstep,0);
             mo.paraml[d]=mo.xs[abs(mo.comp[c].aspec)].param[f].llimit;
             mo.paramu[d]=mo.xs[abs(mo.comp[c].aspec)].param[f].ulimit;
             d++;
           }
         }
       /* SPATIAL */
         if (mo.comp[c].aspec>=0) {
           for (f=0;f<mo.xs[mo.comp[c].spat].nparam;f++) {
             params[d]=mo.xs[mo.comp[c].spat].param[f].def;
             stepp[d]=MAX(mo.xs[mo.comp[c].spat].param[f].defstep*100.,0);
             mo.paraml[d]=mo.xs[mo.comp[c].spat].param[f].llimit;
             mo.paramu[d]=mo.xs[mo.comp[c].spat].param[f].ulimit;
             d++;
           }
         }
       }
       if (c>0) {
         mo.normpos[c]=d;
         mo.paraml[d]=0.;
         mo.paramu[d]=1.;
         d++;
       }
     }
     if (mode.freenorm==1) {
       params[d]=mode.freenormvalue;
       stepp[d]=mode.freenormstep;
       mo.paramu[d]=12.0;
       mo.paraml[d]=-12.0;
       d++;
     }
     nparams=d;
     mo.nparams=nparams;
     for (c=0;c<nparams;c++) mo.tied[c]=0;
    make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
     mo.ntot=10000;
     for (c=0;c<mo.ncomponents;c++) {
       mo.frac[c]=1.0/mo.ncomponents;
       if (c!=0) {
         params[mo.normpos[c]]=mo.frac[c];
         stepp[mo.normpos[c]]=mo.frac[c];
       }
     }
     make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
     goto show;
    } //end MODELS

/* SHOW PARAMETERS */
    if (strstr("show",tempptr1)!=NULL) {
    show:;
      make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
      fprintf(stderr,"---------------------------------------------------------------------\n");
      fprintf(stderr,"  C#   P#   T#    Model       Name       Unit      Value       Step  \n");
      fprintf(stderr,"---------------------------------------------------------------------\n");
      d=0;
      for (c=0;c<mo.ncomponents;c++) {
       /* MULTIPLICATIVE */
       if (mo.comp[c].aspec>=0) {
        for (e=0;e<mo.comp[c].nmspec;e++) {
         for (f=0;f<mo.xs[mo.comp[c].mspec[e]].nparam;f++) {
           if (mo.tied[d]==0) {
             fprintf(stderr,"%4d %4d %4d %10s %10s %10s %10f %10f\n",c+1,d+1,0,
               mo.xs[mo.comp[c].mspec[e]].name1,
               mo.xs[mo.comp[c].mspec[e]].param[f].name,
               mo.xs[mo.comp[c].mspec[e]].param[f].unit,
               mo.params[d],
               mo.stepp[d]);
               d++; 
           } else {
               fprintf(stderr,"%4d    x %4d %10s %10s %10s %10f %10f\n",c+1,mo.tied[d]+1,
               mo.xs[mo.comp[c].mspec[e]].name1,
               mo.xs[mo.comp[c].mspec[e]].param[f].name,
               mo.xs[mo.comp[c].mspec[e]].param[f].unit,
               mo.params[mo.tied[d]],
               mo.stepp[mo.tied[d]]);
               d++;
           }
         }
        }
       }
       /* ADDITIVE */
       if (mo.comp[c].aspec>=0) {
         for (f=0;f<mo.xs[mo.comp[c].aspec].nparam;f++) {
           if (mo.tied[d]==0) {
             fprintf(stderr,"%4d %4d %4d %10s %10s %10s %10f %10f\n",c+1,d+1,0,
             mo.xs[mo.comp[c].aspec].name1,
             mo.xs[mo.comp[c].aspec].param[f].name,
             mo.xs[mo.comp[c].aspec].param[f].unit,
             mo.params[d],
             mo.stepp[d]);
    	    d++; 
           } else {
             fprintf(stderr,"%4d    x %4d %10s %10s %10s %10f %10f\n",c+1,mo.tied[d]+1,
             mo.xs[mo.comp[c].aspec].name1,
             mo.xs[mo.comp[c].aspec].param[f].name,
             mo.xs[mo.comp[c].aspec].param[f].unit,
             mo.params[mo.tied[d]],
             mo.stepp[mo.tied[d]]);
  	    d++;
           }
         }
       }
       /* Spectral-Spatial Models*/
       if (mo.comp[c].aspec<-1) {
         for (f=0;f<mo.xs[abs(mo.comp[c].aspec)].nparam;f++) {
           if (mo.tied[d]==0) {
  	    fprintf(stderr,"%4d %4d %4d %10s %10s %10s %10f %10f\n",c+1,d+1,0,
             mo.xs[abs(mo.comp[c].aspec)].name1,
             mo.xs[abs(mo.comp[c].aspec)].param[f].name,
             mo.xs[abs(mo.comp[c].aspec)].param[f].unit,
             mo.params[d],
             mo.stepp[d]);
             d++; 
           } else {
             fprintf(stderr,"%4d    x %4d %10s %10s %10s %10f %10f\n",c+1,mo.tied[d]+1,
             mo.xs[abs(mo.comp[c].aspec)].name1,
             mo.xs[abs(mo.comp[c].aspec)].param[f].name,
             mo.xs[abs(mo.comp[c].aspec)].param[f].unit,
             mo.params[mo.tied[d]],
             mo.stepp[mo.tied[d]]);
    	    d++;
           }
         }
       }	 
       /* SPATIAL */
       if (mo.comp[c].aspec>=0) {
         for (f=0;f<mo.xs[mo.comp[c].spat].nparam;f++) {
           if (mo.tied[d]==0) {
             fprintf(stderr,"%4d %4d %4d %10s %10s %10s %10f %10f\n",c+1,d+1,0,
             mo.xs[mo.comp[c].spat].name1,
             mo.xs[mo.comp[c].spat].param[f].name,
             mo.xs[mo.comp[c].spat].param[f].unit,
             mo.params[d],
             mo.stepp[d]);
             d++; 
           } else {
      	    fprintf(stderr,"%4d    x %4d %10s %10s %10s %10f %10f\n",c+1,mo.tied[d]+1,
             mo.xs[mo.comp[c].spat].name1,
             mo.xs[mo.comp[c].spat].param[f].name,
             mo.xs[mo.comp[c].spat].param[f].unit,
             mo.params[mo.tied[d]],
             mo.stepp[mo.tied[d]]);
    	    d++;
           }
         }
       }
      
       /* RGSFIX */
       if (c==0) {
         fprintf(stderr,"%4d    0    0       norm                       %10f %10f\n",
                c+1,mo.norm[c],mo.normstep[c]); 
 
         if (mo.ncomponents>1) {
           initfrac=0.;
    	  for (e=1;e<(mo.ncomponents);e++)
             initfrac+=mo.params[mo.normpos[e]];
           initfrac=1.0-initfrac;
         } else {
           initfrac=1.0;
         }
 
         fprintf(stderr,"%4d    0    0       frac                       %10f %10f\n",
                c+1,initfrac,0.0); 
       } else {
         fprintf(stderr,"%4d %4d %4d       norm                       %10f %10f\n",
                c+1,d+1,0,mo.norm[c],mo.normstep[c]);
         if (mo.tied[d]==0) {
           fprintf(stderr,"%4d %4d %4d       frac                       %10f %10f\n",
           c+1,d+1,0,mo.params[d],mo.stepp[d]);
           d++; 
         } else {
           fprintf(stderr,"%4d %4d %4d       frac                       %10f %10f\n",
                c+1,mo.tied[d]+1,0,mo.params[mo.tied[d]],mo.stepp[mo.tied[d]]);
           d++;
         }
       }
      } //end for
      fprintf(stderr,"---------------------------------------------------------------------\n");
      fprintf(stderr,"Time = %f s     Over Simulate = %f \n",mo.time,mode.overfactor);
      if (mode.freenorm==1) fprintf(stderr,"Gen Photons = %f +/- %f \n",params[d],stepp[d]);
      fprintf(stderr,"---------------------------------------------------------------------\n");
      goto done;
    } //end show

/* SHOW PARAMETERS */
    if (strstr("showscientific",tempptr1)!=NULL) {
     make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
     fprintf(stderr,"------------------------------------------------------------------------\n");
     fprintf(stderr,"  C#   P#   T#    Model       Name       Unit      Value       Step  \n");
     fprintf(stderr,"------------------------------------------------------------------------\n");
     d=0;
     for (c=0;c<mo.ncomponents;c++) {
       /* MULTIPLICATIVE */
       if (mo.comp[c].aspec>=0) {
        for (e=0;e<mo.comp[c].nmspec;e++) {
         for (f=0;f<mo.xs[mo.comp[c].mspec[e]].nparam;f++) {
           if (mo.tied[d]==0) {
             fprintf(stderr,"%4d %4d %4d %10s %10s %10s %10e %10e\n",c+1,d+1,0,
             mo.xs[mo.comp[c].mspec[e]].name1,
             mo.xs[mo.comp[c].mspec[e]].param[f].name,
             mo.xs[mo.comp[c].mspec[e]].param[f].unit,
             mo.params[d],
             mo.stepp[d]);
             d++; 
           } else {
             fprintf(stderr,"%4d    x %4d %10s %10s %10s %10e %10e\n",c+1,mo.tied[d]+1,
             mo.xs[mo.comp[c].mspec[e]].name1,
             mo.xs[mo.comp[c].mspec[e]].param[f].name,
             mo.xs[mo.comp[c].mspec[e]].param[f].unit,
             mo.params[mo.tied[d]],
             mo.stepp[mo.tied[d]]);
             d++;
           }
         }
        }
       }
       /* ADDITIVE */
       if (mo.comp[c].aspec>=0) {
         for (f=0;f<mo.xs[mo.comp[c].aspec].nparam;f++) {
           if (mo.tied[d]==0) {
             fprintf(stderr,"%4d %4d %4d %10s %10s %10s %10e %10e\n",c+1,d+1,0,
             mo.xs[mo.comp[c].aspec].name1,
             mo.xs[mo.comp[c].aspec].param[f].name,
             mo.xs[mo.comp[c].aspec].param[f].unit,
             mo.params[d],
             mo.stepp[d]);
             d++; 
           } else {
             fprintf(stderr,"%4d    x %4d %10s %10s %10s %10e %10e\n",c+1,mo.tied[d]+1,
             mo.xs[mo.comp[c].aspec].name1,
             mo.xs[mo.comp[c].aspec].param[f].name,
             mo.xs[mo.comp[c].aspec].param[f].unit,
             mo.params[mo.tied[d]],
             mo.stepp[mo.tied[d]]);
             d++;
           }
         }
       }
       /* Spectral-Spatial Models*/
       if (mo.comp[c].aspec<-1) {
         for (f=0;f<mo.xs[abs(mo.comp[c].aspec)].nparam;f++) {
           if (mo.tied[d]==0) {
             fprintf(stderr,"%4d %4d %4d %10s %10s %10s %10e %10e\n",c+1,d+1,0,
             mo.xs[abs(mo.comp[c].aspec)].name1,
             mo.xs[abs(mo.comp[c].aspec)].param[f].name,
             mo.xs[abs(mo.comp[c].aspec)].param[f].unit,
             mo.params[d],
             mo.stepp[d]);
             d++; 
           } else {
             fprintf(stderr,"%4d    x %4d %10s %10s %10s %10e %10e\n",c+1,mo.tied[d]+1,
             mo.xs[abs(mo.comp[c].aspec)].name1,
             mo.xs[abs(mo.comp[c].aspec)].param[f].name,
             mo.xs[abs(mo.comp[c].aspec)].param[f].unit,
             mo.params[mo.tied[d]],
             mo.stepp[mo.tied[d]]);
             d++;
           }
         }
       }	 
       /* SPATIAL */
       if (mo.comp[c].aspec>=0) {
         for (f=0;f<mo.xs[mo.comp[c].spat].nparam;f++) {
           if (mo.tied[d]==0) {
  	    fprintf(stderr,"%4d %4d %4d %10s %10s %10s %10e %10e\n",c+1,d+1,0,
             mo.xs[mo.comp[c].spat].name1,
             mo.xs[mo.comp[c].spat].param[f].name,
             mo.xs[mo.comp[c].spat].param[f].unit,
             mo.params[d],
             mo.stepp[d]);
             d++; 
           } else {
             fprintf(stderr,"%4d    x %4d %10s %10s %10s %10e %10e\n",c+1,mo.tied[d]+1,
             mo.xs[mo.comp[c].spat].name1,
             mo.xs[mo.comp[c].spat].param[f].name,
             mo.xs[mo.comp[c].spat].param[f].unit,
             mo.params[mo.tied[d]],
             mo.stepp[mo.tied[d]]);
             d++;
           }
         }
       }
      
       if (c==0) {
         fprintf(stderr,"%4d    0    0       norm                       %10e %10e\n",
                c+1,mo.norm[c],mo.normstep[c]); 
 
         if (mo.ncomponents>1) {
           initfrac=0.;
   	  for (e=1;e<(mo.ncomponents);e++)
             initfrac+=mo.params[mo.normpos[e]];
           initfrac=1.0-initfrac;
         } else {
           initfrac=1.0;
         }
 
         fprintf(stderr,"%4d    0    0       frac                       %10e %10e\n",
                c+1,initfrac,0.0); 
       } else {
         fprintf(stderr,"%4d %4d %4d       norm                       %10e %10e\n",
                c+1,d+1,0,mo.norm[c],mo.normstep[c]);
         if (mo.tied[d]==0) {
           fprintf(stderr,"%4d %4d %4d       frac                       %10e %10e\n",
                c+1,d+1,0,mo.params[d],mo.stepp[d]);
           d++; 
         } else {
           fprintf(stderr,"%4d %4d %4d       frac                       %10e %10e\n",
                c+1,mo.tied[d]+1,0,mo.params[mo.tied[d]],mo.stepp[mo.tied[d]]);
           d++;
         }
       }
     } //end for
     fprintf(stderr,"------------------------------------------------------------------------\n");
     fprintf(stderr,"Time = %f s     Over Simulate = %f \n",mo.time,mode.overfactor);
     fprintf(stderr,"------------------------------------------------------------------------\n");
     goto done;
    } //end showscientific


/* TIE PARAMETERS */
    if (strstr("tie",tempptr1)!=NULL && strcmp("untie",tempptr1)!=0) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      c=atoi(tempptr1);
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      d=atoi(tempptr1);
      if (d<c) {
        fprintf(stderr,"Tie the norms from the lowest to the highest.\n");
        goto badcommand;
      }
      for (e=1;e<mo.ncomponents;e++) {
        if (c-1==mo.normpos[e]) {
          fprintf(stderr,"Can't tie normalizations.\n");
          goto badcommand;
        }
      }
      mo.tied[c-1]=d-1;
      f=0;
      for (e=0;e<mo.nparams;e++) {
        if (mo.tied[e]==0) {params[f]=mo.params[e]; 
        stepp[f]=mo.stepp[e];
        f++;}
      }
      nparams--;
      make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
      fprintf(stderr,"Tied %d to %d.\n",c,d);
      goto done;      
    }

/* UNTIE PARAMETERS */
    if (strstr("untie",tempptr1)!=NULL && strcmp("tie",tempptr1)!=0) {
      tempptr1=strtok(NULL," ");
      c=atoi(tempptr1);
      params[c-1]=mo.params[mo.tied[c-1]];
      stepp[c-1]=mo.stepp[mo.tied[c-1]];
      mo.tied[c-1]=0;
      f=0;
      for (e=0;e<mo.nparams;e++) {
       if (mo.tied[e]==0) {params[f]=mo.params[e]; 
         stepp[f]=mo.stepp[e]; 
         f++;
       }
      }
      nparams++;
      make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
      fprintf(stderr,"Untied %d.\n",c);
      goto done;
    }
 
/* NEWPAR COMMAND */
    if (strstr("newpar",tempptr1)!=NULL) {
           tempptr1=strtok(NULL," ");
       if (tempptr1==NULL) goto badcommand;
           c=atoi(tempptr1);
           tempptr1=strtok(NULL," ");
       if (tempptr1==NULL) goto badcommand;
           tempf1=atof(tempptr1);
 
           /* First the first normalization */
           if (c==0) {
             mo.norm[0]=tempf1;
               tempf2=0;
               for (e=0;e<mo.ncomponents;e++) {
               tempf2+=mo.norm[e]*mo.relnorm[e]*mc.maxea*(mo.rgsmul*mo.gtifrac)*mo.time;
               }
               mo.ntot=((unsigned long)tempf2);
               if (mo.ncomponents>1) {
               for (e=1;e<mo.ncomponents;e++) {
               params[mo.normpos[e]]=mo.norm[e]*mo.relnorm[e]*mc.maxea*(mo.rgsmul*mo.gtifrac)*mo.time/((float)mo.ntot);
               }
               }
               goto skipn;
           }
 
           /* Then deal with tying properly */
           d=0; h=0;
           while (1) {
             if (d==c-1) break;
             if (mo.tied[d]==0) h++;
             d++;
           }
 
           /* Then check if it corresponds with any norm */
           for (d=1;d<mo.ncomponents;d++) {
             if (mo.normpos[d]==c-1) {
               mo.norm[d]=tempf1;
               tempf2=0;
               for (e=0;e<mo.ncomponents;e++) {
               tempf2+=mo.norm[e]*mo.relnorm[e]*mc.maxea*(mo.rgsmul*mo.gtifrac)*mo.time;
               }
               mo.ntot=((unsigned long)tempf2);
               if (mo.ncomponents>1) {
               for (e=1;e<mo.ncomponents;e++) {
               params[h]=mo.norm[e]*mo.relnorm[e]*mc.maxea*(mo.rgsmul*mo.gtifrac)*mo.time/((float)mo.ntot);
               }
               }
        	      goto skipn;
             }
           }
 
           params[h]=tempf1;
     skipn: ;
           make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
           fprintf(stderr,"Changed parameter %d to %f.\n",c,tempf1);
       goto done;
    } //end newpar

/* NEWFRAC COMMAND */
    if (strstr("newfraction",tempptr1)!=NULL) {
           tempptr1=strtok(NULL," ");
       if (tempptr1==NULL) goto badcommand;
           c=atoi(tempptr1);
           tempptr1=strtok(NULL," ");
       if (tempptr1==NULL) goto badcommand;
           tempf1=atof(tempptr1);
 
           /* Then deal with tying properly */
           d=0; h=0;
           while (1) {
             if (d==c-1) break;
             if (mo.tied[d]==0) h++;
             d++;
           }
 
           for (d=1;d<mo.ncomponents;d++) {
             if (mo.normpos[d]==(c-1)) {
               params[h]=tempf1;
               goto donefrac;
             }
           }
           fprintf(stderr,"Can't change this fraction.\n");
           goto badcommand;
     donefrac:;
           make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
           fprintf(stderr,"Changed fraction %d to %f.\n",c,tempf1);
       goto done;
    }


/* NEWSTEP COMMAND */
    if (strstr("newstep",tempptr1)!=NULL) {
          tempptr1=strtok(NULL," ");
          if (tempptr1==NULL) goto badcommand;
	  c=atoi(tempptr1);
          tempptr1=strtok(NULL," ");
	  if (tempptr1==NULL) goto badcommand;
	  tempf1=atof(tempptr1);
	  d=0; h=0;
	  while (1) {
	    if (d==c-1) break;
	    if (mo.tied[d]==0) h++;
	    d++;
	  }
	  stepp[h]=tempf1;
	             make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
	  fprintf(stderr,"Changed step %d to %f.\n",c,tempf1);
      goto done;
    }

/* NEWFRAC COMMAND */
    if (strstr("newstepfraction",tempptr1)!=NULL) {
          tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	  c=atoi(tempptr1);
          tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	  tempf1=atof(tempptr1);


	  /* Then deal with tying properly */
	  d=0; h=0;
	  while (1) {
	    if (d==c-1) break;
	    if (mo.tied[d]==0) h++;
	    d++;
	  }
	  for (d=1;d<mo.ncomponents;d++) {
	    if (mo.normpos[d]==(c-1)) {
	      stepp[h]=tempf1;
	      goto donefracstep;
	    }
	  }
	  fprintf(stderr,"Can't change this fraction step.\n");
	  goto badcommand;
    donefracstep:;
	  fprintf(stderr,"Changed fraction step %d to %f.\n",c,tempf1);
      goto done;
    }

/* FREEZE */
    if (strstr("freeze",tempptr1)!=NULL) {
         tempptr1=strtok(NULL," ");
          if (tempptr1==NULL) goto badcommand;
	  c=atoi(tempptr1);
	  tempf1=0.0;
	  d=0; h=0;
	  while (1) {
	    if (d==c-1) break;
	    if (mo.tied[d]==0) h++;
	    d++;
	  }
	  stepp[h]=tempf1;
	             make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
	  fprintf(stderr,"Changed step %d to %f.\n",c,tempf1);
goto done;
    }

/* TIME */
    if (strstr("time",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      tempf1=atof(tempptr1);
      mo.time=tempf1;
      fprintf(stderr,"Integration time set to %f.\n",tempf1);
      goto done;
    }

/* READ PHOTONS */
    if (strstr("data",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      data.beta=(int*)realloc(data.beta,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
      data.y=(int*)realloc(data.y,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
      data.ph=(int*)realloc(data.ph,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
      data.rgs=(int*)realloc(data.rgs,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
      data.c=(unsigned long*)realloc(data.c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(unsigned long));	 
      data.wave=(float*)realloc(data.wave,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
      data.azim=(float*)realloc(data.azim,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
      data.xdsp=(float*)realloc(data.xdsp,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
      data.recalculate=(int*)realloc(data.recalculate,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
      data.binned_a=(int*)realloc(data.binned_a,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
      data.binned_b=(int*)realloc(data.binned_b,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
      data.binned_c=(long*)realloc(data.binned_c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(long));	 
      if (strcmp(tempptr1,"none")==0) {
        data.nphotons=0; 
        goto done;
      }
      cut=0;

     {
      fitsfile *fptr;
      char *filename;
      int status;
      long nrows;
      int ncols;
      short int nulli;
      int bcolnum,fcolnum,xcolnum,pcolnum;
      long i,j,k; int rgs;
      short int beta,xdsp;
      float nullf;
      float cbeta, cxdsp, cpi,roll;
      long nulll,flag,pi,mask;
      int anynul; char *charptr;

      /* fitsfile format */
      status=0; rgs=0;
      charptr=(char*)malloc(4096*sizeof(char));
      sprintf(tempstring,"%s+0",tempptr1);
      filename=tempstring;
      fits_open_file(&fptr,filename,READONLY,&status);
      if (status!=0) goto textfile;

      /* RGS FILES */
      if (mode.instrument==0) {
        sprintf(tempstring,"INSTRUME");
        charptr=tempstring;
        ffgky(fptr,TSTRING,charptr,temps2,temps3,&status);
        if (status!=0) goto abort;
        charptr=temps2;
        if (strcmp(charptr,"RGS1")==0) rgs=1;
        if (strcmp(charptr,"RGS2")==0) rgs=2;
        if (rgs==0) goto abort;
        fits_close_file(fptr,&status);
        if (status!=0) goto abort;
        sprintf(tempstring,"%s+1",tempptr1);
        filename=tempstring;
        fits_open_file(&fptr,filename,READONLY,&status);
        if (status!=0) goto abort;
        ffgnrw(fptr,&nrows,&status);
        if (status!=0) goto abort;
        ffgncl(fptr,&ncols,&status);
        if (status!=0) goto abort;
          sprintf(tempstring,"BETA_CHANNEL");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&bcolnum,&status);
        if (status!=0) goto abort;
        sprintf(tempstring,"XDSP_CHANNEL");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&xcolnum,&status);
        if (status!=0) goto abort;
        sprintf(tempstring,"FLAG");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&fcolnum,&status);
        if (status!=0) goto abort;
        sprintf(tempstring,"PI");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
        if (status!=0) goto abort;
        j=1; k=1; nulli=-1; nulll=-1; 
        for (i=1;i<=nrows;i++) {
          ffgcvi(fptr,bcolnum,i,j,k,nulli,&beta,&anynul,&status);
          if (status!=0) goto abort;
          ffgcvi(fptr,xcolnum,i,j,k,nulli,&xdsp,&anynul,&status);
          if (status!=0) goto abort;
          ffgcvj(fptr,fcolnum,i,j,k,nulll,&flag,&anynul,&status);
          if (status!=0) goto abort;
          ffgcvj(fptr,pcolnum,i,j,k,nulll,&pi,&anynul,&status);
          if (status!=0) goto abort;
          mask=1<< (21);
          if ((mask & flag)>0) {
            cut++; goto skip; }
          mask=1<< (24);
          if ((mask & flag)>0) {
            cut++; goto skip; }
          mask=1<< (23);
          if ((mask & flag)>0) {
            cut++; goto skip; }
          mask=1<< (27);
          if ((mask & flag)>0) {
            cut++; goto skip; }
          mask=1<< (19);
          if ((mask & flag)>0) {
            cut++; goto skip; }
          if (beta>3399 || beta<1) {
            cut++; goto skip; }
          if (xdsp>169 || xdsp<1) {
            cut++; goto skip; }
          if (pi>4095 || pi<0) {
            cut++; goto skip; }
          mask=1<< (18);
          if ((mask & flag)>0) {
            cut++; goto skip; }
    
          if ( data.nphotons >= mc.maxphotons) {
           fprintf(stderr,"Too many photons.\n");
           goto tomphff;
          }
    
          tev.rgs=rgs;
          tev.beta=(beta-1)/mc.betarebin;
          tev.y=(xdsp-1)/mc.yrebin;
          tev.ph=pi/mc.phrebin;
          good=mc_cut_sas(&tev,&mc);
          if (good==0) {
           /* reallocate */
            if (data.nphotons%ALLOCSIZE==0  && data.nphotons!=0) {
              data.beta=(int*)realloc(data.beta,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
              data.y=(int*)realloc(data.y,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
              data.ph=(int*)realloc(data.ph,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
              data.rgs=(int*)realloc(data.rgs,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
              data.c=(unsigned long*)realloc(data.c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(unsigned long));	 
              data.wave=(float*)realloc(data.wave,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
              data.azim=(float*)realloc(data.azim,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
              data.xdsp=(float*)realloc(data.xdsp,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
              data.recalculate=(int*)realloc(data.recalculate,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
              data.binned_a=(int*)realloc(data.binned_a,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
              data.binned_b=(int*)realloc(data.binned_b,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
              data.binned_c=(long*)realloc(data.binned_c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(long));	 
            }
            *(data.beta+data.nphotons)=(beta-1)/mc.betarebin;
            *(data.y+data.nphotons)=(xdsp-1)/mc.yrebin;
            *(data.ph+data.nphotons)=pi/mc.phrebin;
            *(data.rgs+data.nphotons)=rgs;
            data.nphotons++;
          } else {
            cut++;
          }
          skip: ;
        } //end for
      
      tomphff: ;
        fits_close_file(fptr,&status);

        fprintf(stderr,"Used %lu photons / Removed %lu photons.\n",data.nphotons,cut);
        data.beta=(int*)realloc(data.beta,(data.nphotons)*sizeof(int));
        data.y=(int*)realloc(data.y,(data.nphotons)*sizeof(int));
        data.ph=(int*)realloc(data.ph,(data.nphotons)*sizeof(int));
        data.rgs=(int*)realloc(data.rgs,(data.nphotons)*sizeof(int));
        data.c=(unsigned long*)realloc(data.c,(data.nphotons)*sizeof(unsigned long));
        data.wave=(float*)realloc(data.wave,(data.nphotons)*sizeof(float));
        data.azim=(float*)realloc(data.azim,(data.nphotons)*sizeof(float));
        data.xdsp=(float*)realloc(data.xdsp,(data.nphotons)*sizeof(float));
        data.recalculate=(int*)realloc(data.recalculate,(data.nphotons)*sizeof(int));
        data.binned_a=(int*)realloc(data.binned_a,data.nphotons*sizeof(int));	 
        data.binned_b=(int*)realloc(data.binned_b,data.nphotons*sizeof(int));	 
        data.binned_c=(long*)realloc(data.binned_c,data.nphotons*sizeof(long));	 
        model.beta=(int*)realloc(model.beta,((data.nphotons*mode.overfactor))*sizeof(int));
        model.y=(int*)realloc(model.y,((data.nphotons*mode.overfactor))*sizeof(int));
        model.ph=(int*)realloc(model.ph,((data.nphotons*mode.overfactor))*sizeof(int));
        model.rgs=(int*)realloc(model.rgs,((data.nphotons*mode.overfactor))*sizeof(int));
        model.c=(unsigned long*)realloc(model.c,((data.nphotons*mode.overfactor))*sizeof(unsigned long));
        model.wave=(float*)realloc(model.wave,(data.nphotons*mode.overfactor)*sizeof(float));
        model.azim=(float*)realloc(model.azim,(data.nphotons*mode.overfactor)*sizeof(float));
        model.xdsp=(float*)realloc(model.xdsp,(data.nphotons*mode.overfactor)*sizeof(float));
        model.recalculate=(int*)realloc(model.recalculate,(data.nphotons*mode.overfactor)*sizeof(int));
	fprintf(stderr, "Reallocate recalculate %f \n", data.nphotons*mode.overfactor);
        model.binned_a=(int*)realloc(model.binned_a,((data.nphotons*mode.overfactor))*sizeof(int));	 
        model.binned_b=(int*)realloc(model.binned_b,((data.nphotons*mode.overfactor))*sizeof(int));	 
        model.binned_c=(long*)realloc(model.binned_c,((data.nphotons*mode.overfactor))*sizeof(long));	 
        mo.pho.lambda=(float*)realloc(mo.pho.lambda,((data.nphotons*mode.overfactor))*sizeof(float)); 
        mo.pho.phi=(float*)realloc(mo.pho.phi,((data.nphotons*mode.overfactor))*sizeof(float)); 
        mo.pho.psi=(float*)realloc(mo.pho.psi,((data.nphotons*mode.overfactor))*sizeof(float)); 
        mo.pho.sc=(int*)realloc(mo.pho.sc,((data.nphotons*mode.overfactor))*sizeof(int)); 
      } /* END RGS INSTRUMENT */

      if (mode.instrument==1) {
        /* CHANDRA FILES */ //enhsin
        sprintf(tempstring,"%s+1",tempptr1);
        filename=tempstring;
        fits_open_file(&fptr,filename,READONLY,&status);
        if (status!=0) goto abort;
        ffgnrw(fptr,&nrows,&status);
        if (status!=0) goto abort;
        ffgncl(fptr,&ncols,&status);
        if (status!=0) goto abort;
        
        if (fits_read_key(fptr,TFLOAT,"ROLL_PNT",&roll,charptr,&status))
            goto abort;

        sprintf(tempstring,"x");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&bcolnum,&status);
        if (status!=0) goto abort;
        sprintf(tempstring,"y");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&xcolnum,&status);
        if (status!=0) goto abort;
        sprintf(tempstring,"energy");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
        if (status!=0) goto abort;

        rgs=0;
        j=1; k=1; nullf=-1.0; 
        for (i=1;i<=nrows;i++) {
          ffgcve(fptr,bcolnum,i,j,k,nullf,&cbeta,&anynul,&status);
          if (status!=0) goto abort;
          ffgcve(fptr,xcolnum,i,j,k,nullf,&cxdsp,&anynul,&status);
          if (status!=0) goto abort;
          ffgcve(fptr,pcolnum,i,j,k,nullf,&cpi,&anynul,&status);  // in eV
          if (status!=0) goto abort;
            
          /*
          float tempcbeta,tempcxdsp; 
          tempcbeta=cbeta;
          tempcxdsp=cxdsp;
          cbeta=4096.5+(cos(roll/180*M_PI)*(tempcbeta-4096.5)-sin(roll/180*M_PI)*(tempcxdsp-4096.5));
          cxdsp=4096.5+(sin(roll/180*M_PI)*(tempcbeta-4096.5)+cos(roll/180*M_PI)*(tempcxdsp-4096.5));
         
           
          //  cbeta=-(cbeta-4096.5)+4096.5; 
          //  cbeta=cbeta-750-431; 
          cbeta=cbeta-750;
          cxdsp=cxdsp-3604+(mc.DetOffset_Z)/(0.024);
         
          tev.rgs=1;
          tev.beta=((int)cbeta)/mc.betarebin;
          tev.y=((int)cxdsp)/mc.yrebin;
          tev.ph=((int)cpi)/mc.phrebin;
          */ 

          if ( data.nphotons >= mc.maxphotons) {
           fprintf(stderr,"Too many photons.\n");
           goto tomphffc;
          }
          float tempcbeta,tempcxdsp; 
          tempcbeta=cbeta;
          tempcxdsp=cxdsp;
          cbeta=(cos(roll/180*M_PI)*(tempcbeta-4096.5)-sin(roll/180*M_PI)*(tempcxdsp-4096.5))*DETPX2AS;
          cxdsp=(sin(roll/180*M_PI)*(tempcbeta-4096.5)+cos(roll/180*M_PI)*(tempcxdsp-4096.5))*DETPX2AS;

          tev.rgs=rgs;
          tev.beta=((int)floor(cbeta/mc.betarebin+mc.betaref)+0.5);
          tev.y=((int)floor(cxdsp/mc.yrebin+mc.xdspref)+0.5);
          tev.ph=((int)floor(cpi/1000*mc.phperev/mc.phrebin+0.5));
    
          
          /* WARNING PUT IN CUTS HERE */
          if (tev.beta >= mc.nbeta || tev.beta < 0 || tev.y >= mc.nxdsp || tev.y < 0 ) {
             good=1;
          } else {
            /* good=mc_cut_chandra(&tev,&mc); */
            good=mc_cut_acis(&tev,&mc);
          }
 
          if (good==0) {
            /* reallocate */
             if (data.nphotons%ALLOCSIZE==0  && data.nphotons!=0) {
               data.beta=(int*)realloc(data.beta,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
               data.y=(int*)realloc(data.y,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
               data.ph=(int*)realloc(data.ph,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
               data.rgs=(int*)realloc(data.rgs,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
               data.c=(unsigned long*)realloc(data.c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(unsigned long));	 
               data.wave=(float*)realloc(data.wave,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
               data.azim=(float*)realloc(data.azim,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
               data.xdsp=(float*)realloc(data.xdsp,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
               data.recalculate=(int*)realloc(data.recalculate,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
               data.binned_a=(int*)realloc(data.binned_a,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
               data.binned_b=(int*)realloc(data.binned_b,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
               data.binned_c=(long*)realloc(data.binned_c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(long));	 
             }
             *(data.beta+data.nphotons)=tev.beta;
             *(data.y+data.nphotons)=tev.y;
             *(data.ph+data.nphotons)=tev.ph;

             *(data.rgs+data.nphotons)=rgs;
             data.nphotons++;
          } else {
            cut++;
          }
        }
      
        tomphffc: ;
        fits_close_file(fptr,&status);
  
        fprintf(stderr,"Used %lu photons / Removed %lu photons.\n",data.nphotons,cut);
        data.beta=(int*)realloc(data.beta,(data.nphotons)*sizeof(int));
        data.y=(int*)realloc(data.y,(data.nphotons)*sizeof(int));
        data.ph=(int*)realloc(data.ph,(data.nphotons)*sizeof(int));
        data.rgs=(int*)realloc(data.rgs,(data.nphotons)*sizeof(int));
        data.c=(unsigned long*)realloc(data.c,(data.nphotons)*sizeof(unsigned long));
        data.wave=(float*)realloc(data.wave,(data.nphotons)*sizeof(float));
        data.azim=(float*)realloc(data.azim,(data.nphotons)*sizeof(float));
        data.xdsp=(float*)realloc(data.xdsp,(data.nphotons)*sizeof(float));
        data.recalculate=(int*)realloc(data.recalculate,(data.nphotons)*sizeof(int));
        data.binned_a=(int*)realloc(data.binned_a,data.nphotons*sizeof(int));	 
        data.binned_b=(int*)realloc(data.binned_b,data.nphotons*sizeof(int));	 
        data.binned_c=(long*)realloc(data.binned_c,data.nphotons*sizeof(long));	 
        model.beta=(int*)realloc(model.beta,((data.nphotons*mode.overfactor))*sizeof(int));
        model.y=(int*)realloc(model.y,((data.nphotons*mode.overfactor))*sizeof(int));
        model.ph=(int*)realloc(model.ph,((data.nphotons*mode.overfactor))*sizeof(int));
        model.rgs=(int*)realloc(model.rgs,((data.nphotons*mode.overfactor))*sizeof(int));
        model.c=(unsigned long*)realloc(model.c,((data.nphotons*mode.overfactor))*sizeof(unsigned long));
        model.wave=(float*)realloc(model.wave,(data.nphotons*mode.overfactor)*sizeof(float));
        model.azim=(float*)realloc(model.azim,(data.nphotons*mode.overfactor)*sizeof(float));
        model.xdsp=(float*)realloc(model.xdsp,(data.nphotons*mode.overfactor)*sizeof(float));
        model.recalculate=(int*)realloc(model.recalculate,(data.nphotons*mode.overfactor)*sizeof(int));
	fprintf(stderr,"Reallocate 2 %f \n", data.nphotons*mode.overfactor);

	model.binned_a=(int*)realloc(model.binned_a,((data.nphotons*mode.overfactor))*sizeof(int));	 
        model.binned_b=(int*)realloc(model.binned_b,((data.nphotons*mode.overfactor))*sizeof(int));	 
        model.binned_c=(long*)realloc(model.binned_c,((data.nphotons*mode.overfactor))*sizeof(long));	 
        mo.pho.lambda=(float*)realloc(mo.pho.lambda,((data.nphotons*mode.overfactor))*sizeof(float)); 
        mo.pho.phi=(float*)realloc(mo.pho.phi,((data.nphotons*mode.overfactor))*sizeof(float)); 
        mo.pho.psi=(float*)realloc(mo.pho.psi,((data.nphotons*mode.overfactor))*sizeof(float)); 
        mo.pho.sc=(int*)realloc(mo.pho.sc,((data.nphotons*mode.overfactor))*sizeof(int)); 
      } /* END CHANDRA INSTRUMENT */

    /* BEGINNING EPIC INSTRUMENT */
      if (mode.instrument==3) {
        sprintf(tempstring,"%s+1",tempptr1);
        filename=tempstring;
        fits_open_file(&fptr,filename,READONLY,&status);
        if (status!=0) goto abort;
        
        sprintf(tempstring,"INSTRUME");
        charptr=tempstring;
         ffgky(fptr,TSTRING,charptr,temps2,temps3,&status);
        if (status!=0) goto abort;
        charptr=temps2;
         rgs=-1;
         if (strcmp(charptr,"EMOS1")==0) rgs=0;
         if (strcmp(charptr,"EMOS2")==0) rgs=1;
         if (strcmp(charptr,"EPN")==0) rgs=2;
        if (rgs==-1) goto abort;
        ffgnrw(fptr,&nrows,&status);
        if (status!=0) goto abort;
        ffgncl(fptr,&ncols,&status);
        if (status!=0) goto abort;
        
        sprintf(tempstring,"detx");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&bcolnum,&status);
        if (status!=0) goto abort;
        sprintf(tempstring,"dety");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&xcolnum,&status);
        if (status!=0) goto abort;
        sprintf(tempstring,"pi");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
        if (status!=0) goto abort;
        
        j=1; k=1; nullf=-1.0; 
        for (i=1;i<=nrows;i++) {
          ffgcve(fptr,bcolnum,i,j,k,nullf,&cbeta,&anynul,&status);
          if (status!=0) goto abort;
          ffgcve(fptr,xcolnum,i,j,k,nullf,&cxdsp,&anynul,&status);
          if (status!=0) goto abort;
          ffgcve(fptr,pcolnum,i,j,k,nullf,&cpi,&anynul,&status);
          if (status!=0) goto abort;
  
          if ( data.nphotons >= mc.maxphotons) {
            fprintf(stderr,"Too many photons.\n");
            goto tomphffe;
          }
          tev.rgs=rgs;
          if (rgs==0) {
           /*  tev.beta=((int)(-cxdsp/20+1000)/5); */
          /*  tev.y=((int)(cbeta/20+1000)/5); */
          /*  tev.ph=((int)(cpi/1000*mc.phperev)); */
          tev.beta=((int)(-cxdsp/20+1000));
          tev.y=((int)(cbeta/20+1000));
          tev.ph=((int)(cpi/1000*mc.phperev));
          }
          if (rgs==1) {
         /*  tev.beta=((int)(cbeta/20+1000)/5); */
        /*   tev.y=((int)(cxdsp/20+1000)/5); */
        /*   tev.ph=((int)(cpi/1000*mc.phperev)); */
          tev.beta=((int)(cbeta/20+1000));
          tev.y=((int)(cxdsp/20+1000));
          tev.ph=((int)(cpi/1000*mc.phperev));
          }
          if (rgs==2) {
        /*   tev.beta=((int)(-cbeta/20+1000)/5); */
        /*   tev.y=((int)(-cxdsp/20+1000)/5); */
        /*   tev.ph=((int)(cpi/1000*mc.phperev)); */
          tev.beta=((int)(-cbeta/20+1000));
          tev.y=((int)(-cxdsp/20+1000));
          tev.ph=((int)(cpi/1000*mc.phperev));
          }

          /* WARNING PUT IN CUTS HERE */
          good=mc_cut_epic(&tev,&mc);
                  
          if (good==0) {
            /* reallocate */
             if (data.nphotons%ALLOCSIZE==0  && data.nphotons!=0) {
               data.beta=(int*)realloc(data.beta,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
               data.y=(int*)realloc(data.y,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
               data.ph=(int*)realloc(data.ph,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
               data.rgs=(int*)realloc(data.rgs,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
               data.c=(unsigned long*)realloc(data.c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(unsigned long));	 
               data.wave=(float*)realloc(data.wave,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
               data.azim=(float*)realloc(data.azim,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
               data.xdsp=(float*)realloc(data.xdsp,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
               data.recalculate=(int*)realloc(data.recalculate,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
               data.binned_a=(int*)realloc(data.binned_a,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
               data.binned_b=(int*)realloc(data.binned_b,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
               data.binned_c=(long*)realloc(data.binned_c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(long));	 
             }
             if (rgs==0) {
               /* 	*(data.beta+data.nphotons)=((int)(-cxdsp/20+1000)/5); */
               /* 	*(data.y+data.nphotons)=((int)(cbeta/20+1000)/5); */
               /* 	*(data.ph+data.nphotons)=((int)(cpi/1000*mc.phperev)); */
               	*(data.beta+data.nphotons)=((int)(-cxdsp/20+1000));
               	*(data.y+data.nphotons)=((int)(cbeta/20+1000));
               	*(data.ph+data.nphotons)=((int)(cpi/1000*mc.phperev));
             }
             if (rgs==1) {
               /* 	*(data.beta+data.nphotons)=((int)(cbeta/20+1000)/5); */
               /* 	*(data.y+data.nphotons)=((int)(cxdsp/20+1000)/5); */
               /* 	*(data.ph+data.nphotons)=((int)(cpi/1000*mc.phperev)); */
               	*(data.beta+data.nphotons)=((int)(cbeta/20+1000));
               	*(data.y+data.nphotons)=((int)(cxdsp/20+1000));
               	*(data.ph+data.nphotons)=((int)(cpi/1000*mc.phperev));
             }
             if (rgs==2) {
               /* 	*(data.beta+data.nphotons)=((int)(-cbeta/20+1000)/5); */
               /* 	*(data.y+data.nphotons)=((int)(-cxdsp/20+1000)/5); */
               /* 	*(data.ph+data.nphotons)=((int)(cpi/1000*mc.phperev)); */
          	*(data.beta+data.nphotons)=((int)(-cbeta/20+1000));
          	*(data.y+data.nphotons)=((int)(-cxdsp/20+1000));
          	*(data.ph+data.nphotons)=((int)(cpi/1000*mc.phperev));
             }
             *(data.rgs+data.nphotons)=rgs;
             data.nphotons++;
           } else {
             cut++;
           }
         /*  skipc: ; */
        }
    
    tomphffe: ;
        fits_close_file(fptr,&status);
        fprintf(stderr,"Used %lu photons / Removed %lu photons.\n",data.nphotons,cut);
        data.beta=(int*)realloc(data.beta,(data.nphotons)*sizeof(int));
        data.y=(int*)realloc(data.y,(data.nphotons)*sizeof(int));
        data.ph=(int*)realloc(data.ph,(data.nphotons)*sizeof(int));
        data.rgs=(int*)realloc(data.rgs,(data.nphotons)*sizeof(int));
        data.c=(unsigned long*)realloc(data.c,(data.nphotons)*sizeof(unsigned long));
        data.wave=(float*)realloc(data.wave,(data.nphotons)*sizeof(float));
        data.azim=(float*)realloc(data.azim,(data.nphotons)*sizeof(float));
        data.xdsp=(float*)realloc(data.xdsp,(data.nphotons)*sizeof(float));
        data.recalculate=(int*)realloc(data.recalculate,(data.nphotons)*sizeof(int));
        data.binned_a=(int*)realloc(data.binned_a,data.nphotons*sizeof(int));	 
        data.binned_b=(int*)realloc(data.binned_b,data.nphotons*sizeof(int));	 
        data.binned_c=(long*)realloc(data.binned_c,data.nphotons*sizeof(long));	 
        model.beta=(int*)realloc(model.beta,((data.nphotons*mode.overfactor))*sizeof(int));
        model.y=(int*)realloc(model.y,((data.nphotons*mode.overfactor))*sizeof(int));
        model.ph=(int*)realloc(model.ph,((data.nphotons*mode.overfactor))*sizeof(int));
        model.rgs=(int*)realloc(model.rgs,((data.nphotons*mode.overfactor))*sizeof(int));
        model.c=(unsigned long*)realloc(model.c,((data.nphotons*mode.overfactor))*sizeof(unsigned long));
        model.wave=(float*)realloc(model.wave,(data.nphotons*mode.overfactor)*sizeof(float));
        model.azim=(float*)realloc(model.azim,(data.nphotons*mode.overfactor)*sizeof(float));
        model.xdsp=(float*)realloc(model.xdsp,(data.nphotons*mode.overfactor)*sizeof(float));
	fprintf(stderr, "Recalculate 3 %f \n", data.nphotons*mode.overfactor);
        model.recalculate=(int*)realloc(model.recalculate,(data.nphotons*mode.overfactor)*sizeof(int));
        model.binned_a=(int*)realloc(model.binned_a,((data.nphotons*mode.overfactor))*sizeof(int));	 
        model.binned_b=(int*)realloc(model.binned_b,((data.nphotons*mode.overfactor))*sizeof(int));	 
        model.binned_c=(long*)realloc(model.binned_c,((data.nphotons*mode.overfactor))*sizeof(long));	 
        mo.pho.lambda=(float*)realloc(mo.pho.lambda,((data.nphotons*mode.overfactor))*sizeof(float)); 
        mo.pho.phi=(float*)realloc(mo.pho.phi,((data.nphotons*mode.overfactor))*sizeof(float)); 
        mo.pho.psi=(float*)realloc(mo.pho.psi,((data.nphotons*mode.overfactor))*sizeof(float)); 
        mo.pho.sc=(int*)realloc(mo.pho.sc,((data.nphotons*mode.overfactor))*sizeof(int)); 
      } /* END EPIC INSTRUMENT */

      win=0;
      fprintf(stderr,"plotting data %lu \n", data.nphotons);
      write_anim(&data,&win,&(mode.print),&mc,&mode);
      goto done;
     
     
      abort:;
      fprintf(stderr,"Error with status: %d\n",status);
      goto badcommand;
     
      textfile:;
      /* textfile format */
      fits_close_file(fptr,&status);
      indafile=fopen(tempptr1,"r");
      if (indafile==NULL) {
        fprintf(stderr,"File does not exist.\n");
        goto badcommand;
      }
      while(fgets(line,4096,indafile)) {
       sscanf(line,"%d %d %d %d %lf",&temprgs,&tempx,&tempy,&tempph,&tempdoub);     
       if ( data.nphotons >= mc.maxphotons) {
         fprintf(stderr,"Too many photons.\n");
         goto tomph;
          }
       tev.rgs=temprgs;
       tev.beta=(tempx-1)/mc.betarebin;
       tev.y=(tempy-1)/mc.yrebin;
       tev.ph=tempph/mc.phrebin;
       good=mc_cut_sas(&tev,&mc);
       if (good==0) {
         /* reallocate */
          if (data.nphotons%ALLOCSIZE==0  && data.nphotons!=0) {
             data.beta=(int*)realloc(data.beta,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
             data.y=(int*)realloc(data.y,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
             data.ph=(int*)realloc(data.ph,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
             data.rgs=(int*)realloc(data.rgs,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));
             data.c=(unsigned long*)realloc(data.c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(unsigned long));	 
             data.wave=(float*)realloc(data.wave,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
             data.azim=(float*)realloc(data.azim,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
             data.xdsp=(float*)realloc(data.xdsp,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
             data.recalculate=(int*)realloc(data.recalculate,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
             data.binned_a=(int*)realloc(data.binned_a,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
             data.binned_b=(int*)realloc(data.binned_b,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
             data.binned_c=(long*)realloc(data.binned_c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(long));	 
          }
          *(data.beta+data.nphotons)=(tempx-1)/mc.betarebin;
          *(data.y+data.nphotons)=(tempy-1)/mc.yrebin;
          *(data.ph+data.nphotons)=tempph/mc.phrebin;
          *(data.rgs+data.nphotons)=temprgs;
          data.nphotons++;
        } else {
          cut++;
        }
      }
      tomph:;
      fclose(indafile);
      fprintf(stderr,"Used %lu photons / Removed %lu photons.\n",data.nphotons,cut);
      data.beta=(int*)realloc(data.beta,(data.nphotons)*sizeof(int));
      data.y=(int*)realloc(data.y,(data.nphotons)*sizeof(int));
      data.ph=(int*)realloc(data.ph,(data.nphotons)*sizeof(int));
      data.rgs=(int*)realloc(data.rgs,(data.nphotons)*sizeof(int));
      data.c=(unsigned long*)realloc(data.c,(data.nphotons)*sizeof(unsigned long));
      data.wave=(float*)realloc(data.wave,(data.nphotons)*sizeof(float));
      data.azim=(float*)realloc(data.azim,(data.nphotons)*sizeof(float));
      data.xdsp=(float*)realloc(data.xdsp,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(float));	 
      data.recalculate=(int*)realloc(data.recalculate,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
      data.binned_a=(int*)realloc(data.binned_a,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
      data.binned_b=(int*)realloc(data.binned_b,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(int));	 
      data.binned_c=(long*)realloc(data.binned_c,ALLOCSIZE*(data.nphotons/ALLOCSIZE+1)*sizeof(long));	 
      model.beta=(int*)realloc(model.beta,((data.nphotons*mode.overfactor))*sizeof(int));
      model.y=(int*)realloc(model.y,((data.nphotons*mode.overfactor))*sizeof(int));
      model.ph=(int*)realloc(model.ph,((data.nphotons*mode.overfactor))*sizeof(int));
      model.rgs=(int*)realloc(model.rgs,((data.nphotons*mode.overfactor))*sizeof(int));
      model.c=(unsigned long*)realloc(model.c,((data.nphotons*mode.overfactor))*sizeof(unsigned long));
      model.wave=(float*)realloc(model.wave,(data.nphotons*mode.overfactor)*sizeof(float));
      model.azim=(float*)realloc(model.azim,(data.nphotons*mode.overfactor)*sizeof(float));
      model.xdsp=(float*)realloc(model.xdsp,(data.nphotons*mode.overfactor)*sizeof(float));
      model.recalculate=(int*)realloc(model.recalculate,(data.nphotons*mode.overfactor)*sizeof(int));
      fprintf(stderr, "recalculate 4 %f \n", data.nphotons*mode.overfactor);
      model.binned_a=(int*)realloc(model.binned_a,((data.nphotons*mode.overfactor))*sizeof(int));	 
      model.binned_b=(int*)realloc(model.binned_b,((data.nphotons*mode.overfactor))*sizeof(int));	 
      model.binned_c=(long*)realloc(model.binned_c,((data.nphotons*mode.overfactor))*sizeof(long));	 
      mo.pho.lambda=(float*)realloc(mo.pho.lambda,((data.nphotons*mode.overfactor))*sizeof(float)); 
      mo.pho.phi=(float*)realloc(mo.pho.phi,((data.nphotons*mode.overfactor))*sizeof(float)); 
      mo.pho.psi=(float*)realloc(mo.pho.psi,((data.nphotons*mode.overfactor))*sizeof(float)); 
      mo.pho.sc=(int*)realloc(mo.pho.sc,((data.nphotons*mode.overfactor))*sizeof(int)); 
      
      win=0;
      fprintf(stderr, "plotting data2 %lu \n", data.nphotons);
      write_anim(&data,&win,&(mode.print),&mc,&mode);
      goto done;
     }
    } // end READ PHOTONS

/* READ BACKGROUND PHOTONS */
    if (strstr("background",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
back.beta=(int*)realloc(back.beta,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.y=(int*)realloc(back.y,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.ph=(int*)realloc(back.ph,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.rgs=(int*)realloc(back.rgs,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
      if (strcmp(tempptr1,"none")==0) {
      back.nphotons=0; 
      goto done;
      }
   cut=0;

    {
      fitsfile *fptr;
      char *filename;
      int status;
      long nrows;
      int ncols;
      short int nulli;
      int bcolnum,fcolnum,xcolnum,pcolnum;
      long i,j,k; int rgs;
      short int beta,xdsp;
      long nulll,flag,pi,mask;
      int anynul; char *charptr;

    /* fitsfile format */
rgs=0;
sprintf(tempstring,"%s+0",tempptr1);
filename=tempstring;
fits_open_file(&fptr,filename,READONLY,&status);
if (status!=0) goto textfileb;
sprintf(tempstring,"INSTRUME");
charptr=tempstring;
 ffgky(fptr,TSTRING,charptr,temps2,temps3,&status);
if (status!=0) goto abortb;
charptr=temps2;
 if (strcmp(charptr,"RGS1")==0) rgs=1;
 if (strcmp(charptr,"RGS2")==0) rgs=2;
if (rgs==0) goto abortb;
fits_close_file(fptr,&status);
if (status!=0) goto abortb;
sprintf(tempstring,"%s+1",tempptr1);
filename=tempstring;
fits_open_file(&fptr,filename,READONLY,&status);
if (status!=0) goto abortb;
ffgnrw(fptr,&nrows,&status);
if (status!=0) goto abortb;
ffgncl(fptr,&ncols,&status);
if (status!=0) goto abortb;
  sprintf(tempstring,"BETA_CHANNEL");
charptr=tempstring;
ffgcnn(fptr,CASEINSEN,charptr,temps2,&bcolnum,&status);
if (status!=0) goto abortb;
sprintf(tempstring,"XDSP_CHANNEL");
charptr=tempstring;
ffgcnn(fptr,CASEINSEN,charptr,temps2,&xcolnum,&status);
if (status!=0) goto abortb;
sprintf(tempstring,"FLAG");
charptr=tempstring;
ffgcnn(fptr,CASEINSEN,charptr,temps2,&fcolnum,&status);
if (status!=0) goto abortb;
sprintf(tempstring,"PI");
charptr=tempstring;
ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
if (status!=0) goto abortb;
j=1; k=1; nulli=-1; nulll=-1; 
 for (i=1;i<=nrows;i++) {
ffgcvi(fptr,bcolnum,i,j,k,nulli,&beta,&anynul,&status);
if (status!=0) goto abortb;
ffgcvi(fptr,xcolnum,i,j,k,nulli,&xdsp,&anynul,&status);
if (status!=0) goto abortb;
ffgcvj(fptr,fcolnum,i,j,k,nulll,&flag,&anynul,&status);
if (status!=0) goto abortb;
ffgcvj(fptr,pcolnum,i,j,k,nulll,&pi,&anynul,&status);
if (status!=0) goto abortb;
 mask=1<< (21);
 if ((mask & flag)>0) {
   cut++; goto skipb; }
 mask=1<< (24);
 if ((mask & flag)>0) {
   cut++; goto skipb; }
 mask=1<< (23);
 if ((mask & flag)>0) {
   cut++; goto skipb; }
 mask=1<< (27);
 if ((mask & flag)>0) {
   cut++; goto skipb; }
 mask=1<< (19);
 if ((mask & flag)>0) {
   cut++; goto skipb; }
 if (beta>3399 || beta<1) {
   cut++; goto skipb; }
 if (xdsp>169 || xdsp<1) {
   cut++; goto skipb; }
 if (pi>4095 || pi<0) {
   cut++; goto skipb; }
 mask=1<< (18);
 if ((mask & flag)>0) {
   cut++; goto skipb; }


     if ( back.nphotons >= mc.maxphotons) {
       fprintf(stderr,"Too many photons.\n");
       goto tomphffb;
        }

     tev.rgs=rgs;
     tev.beta=(beta-1)/mc.betarebin;
     tev.y=(xdsp-1)/mc.yrebin;
     tev.ph=pi/mc.phrebin;
     good=mc_cut_sas(&tev,&mc);
     if (good==0) {
       /* reallocate */
        if (back.nphotons%ALLOCSIZE==0  && back.nphotons!=0) {
back.beta=(int*)realloc(back.beta,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.y=(int*)realloc(back.y,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.ph=(int*)realloc(back.ph,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.rgs=(int*)realloc(back.rgs,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
       }
     *(back.beta+back.nphotons)=(beta-1)/mc.betarebin;
     *(back.y+back.nphotons)=(xdsp-1)/mc.yrebin;
     *(back.ph+back.nphotons)=pi/mc.phrebin;
     *(back.rgs+back.nphotons)=rgs;
     back.nphotons++;
     } else {
     cut++;
     }



 skipb:;

 }
    
    tomphffb: ;
   fits_close_file(fptr,&status);
    fprintf(stderr,"Used %lu photons / Removed %lu photons.\n",back.nphotons,cut);
back.beta=(int*)realloc(back.beta,(back.nphotons)*sizeof(int));
back.y=(int*)realloc(back.y,(back.nphotons)*sizeof(int));
back.ph=(int*)realloc(back.ph,(back.nphotons)*sizeof(int));
back.rgs=(int*)realloc(back.rgs,(back.nphotons)*sizeof(int));

    goto done;


 abortb: ;
 fprintf(stderr,"Error with status: %d\n",status);
 goto badcommand;



    textfileb: ;
    /* textfile format */
   fits_close_file(fptr,&status);
    indafile=fopen(tempptr1,"r");
    if (indafile==NULL) {
      fprintf(stderr,"File does not exist.\n");
      goto badcommand;
    }
    while(fgets(line,4096,indafile)) {
     sscanf(line,"%d %d %d %d %lf",&temprgs,&tempx,&tempy,&tempph,&tempdoub);     
     if ( back.nphotons >= mc.maxphotons) {
       fprintf(stderr,"Too many photons.\n");
       goto tompha;
        }
     tev.rgs=temprgs;
     tev.beta=(tempx-1)/mc.betarebin;
     tev.y=(tempy-1)/mc.yrebin;
     tev.ph=tempph/mc.phrebin;
     good=mc_cut_sas(&tev,&mc);
     if (good==0) {
       /* reallocate */
        if (back.nphotons%ALLOCSIZE==0  && back.nphotons!=0) {
back.beta=(int*)realloc(back.beta,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.y=(int*)realloc(back.y,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.ph=(int*)realloc(back.ph,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.rgs=(int*)realloc(back.rgs,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
       }
     *(back.beta+back.nphotons)=(tempx-1)/mc.betarebin;
     *(back.y+back.nphotons)=(tempy-1)/mc.yrebin;
     *(back.ph+back.nphotons)=tempph/mc.phrebin;
     *(back.rgs+back.nphotons)=temprgs;
     back.nphotons++;
     } else {
     cut++;
     }
    }
    tompha: ;
    fclose(indafile);
    fprintf(stderr,"Used %lu photons / Removed %lu photons.\n",back.nphotons,cut);
       /* reallocate */
        if (back.nphotons%ALLOCSIZE==0  && back.nphotons!=0) {
back.beta=(int*)realloc(back.beta,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.y=(int*)realloc(back.y,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.ph=(int*)realloc(back.ph,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
back.rgs=(int*)realloc(back.rgs,ALLOCSIZE*(back.nphotons/ALLOCSIZE+1)*sizeof(int));
	}
    goto done;
    }
    } //end  READ BACKGROUND PHOTONS

    // reset eventspatial
    //if (strstr("reseteventspatial",tempptr1)!=NULL) {
    //  for (i=mo.es.nmodels-1;i>=0;i--) {
    //mo.es.nphotons[i]=0;
    //  }
    //  mo.es.nmodels=0;
    //}
    /* image events file */
    if (strstr("eventspatial",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
cut=0; mo.es.nphotons[mo.es.nmodels]=0;
mo.es.phi=(float*)realloc(mo.es.phi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
mo.es.psi=(float*)realloc(mo.es.psi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
mo.es.lambda=(float*)realloc(mo.es.lambda,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
    indafile=fopen(tempptr1,"r");
    if (indafile==NULL) {
      fprintf(stderr,"File does not exist.\n");
      goto badcommand;
    }
    while(fgets(line,4096,indafile)) {
     sscanf(line,"%f %f",&tempf1,&tempf2);     
     if ( mo.es.totalphotons >= mc.maxphotons) {
       fprintf(stderr,"Too many photons.\n");
       goto done;
        }
       /* reallocate */
        if (mo.es.totalphotons%ALLOCSIZE==0  && mo.es.totalphotons!=0) {
mo.es.phi=(float*)realloc(mo.es.phi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
mo.es.psi=(float*)realloc(mo.es.psi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
mo.es.lambda=(float*)realloc(mo.es.lambda,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
	}

    *(mo.es.phi+mo.es.totalphotons)=tempf1;
    *(mo.es.psi+mo.es.totalphotons)=tempf2;
    *(mo.es.lambda+mo.es.totalphotons)=15.0;
    mo.es.nphotons[mo.es.nmodels]++;
    mo.es.totalphotons++;


    }
    fprintf(stderr,"Used %lu photons / Removed %lu photons.\n",mo.es.nphotons[mo.es.nmodels],cut);
        if (mo.es.totalphotons%ALLOCSIZE==0  && mo.es.totalphotons!=0) {
mo.es.phi=(float*)realloc(mo.es.phi,mo.es.totalphotons*sizeof(int));
mo.es.psi=(float*)realloc(mo.es.psi,mo.es.totalphotons*sizeof(int));
mo.es.lambda=(float*)realloc(mo.es.lambda,mo.es.totalphotons*sizeof(int));
	}
    fprintf(stderr,"Assigned photons to set %d.\n",mo.es.nmodels);

    mo.es.nmodels++;
    goto done;
    } //end eventspatial

    /* image events file */
    if (strstr("eventspectralspatial",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
    indafile=fopen(tempptr1,"r");
    if (indafile==NULL) {
      fprintf(stderr,"File does not exist.\n");
      goto badcommand;
    }
cut=0; mo.es.nphotons[mo.es.nmodels]=0;
mo.es.phi=(float*)realloc(mo.es.phi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
mo.es.psi=(float*)realloc(mo.es.psi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
mo.es.lambda=(float*)realloc(mo.es.lambda,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));


    while(fgets(line,4096,indafile)) {
     sscanf(line,"%f %f %f",&tempf1,&tempf2,&tempf3);     
     if ( mo.es.totalphotons >= mc.maxphotons) {
       fprintf(stderr,"Too many photons.\n");
       goto done;
        }
       /* reallocate */
        if (mo.es.totalphotons%ALLOCSIZE==0  && mo.es.totalphotons!=0) {
mo.es.phi=(float*)realloc(mo.es.phi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
mo.es.psi=(float*)realloc(mo.es.psi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
mo.es.lambda=(float*)realloc(mo.es.lambda,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
	}

    *(mo.es.phi+mo.es.totalphotons)=tempf1;
    *(mo.es.psi+mo.es.totalphotons)=tempf2;
    *(mo.es.lambda+mo.es.totalphotons)=tempf3;
    mo.es.nphotons[mo.es.nmodels]++;
    mo.es.totalphotons++;

    }
    fprintf(stderr,"Used %lu photons / Removed %lu photons.\n",mo.es.nphotons[mo.es.nmodels],cut);
        if (mo.es.totalphotons%ALLOCSIZE==0  && mo.es.totalphotons!=0) {
mo.es.phi=(float*)realloc(mo.es.phi,mo.es.totalphotons*sizeof(int));
mo.es.psi=(float*)realloc(mo.es.psi,mo.es.totalphotons*sizeof(int));
mo.es.lambda=(float*)realloc(mo.es.lambda,mo.es.totalphotons*sizeof(int));
	}
    fprintf(stderr,"Assigned photons to set %d.\n",mo.es.nmodels);

    mo.es.nmodels++;
    goto done;
    } //end eventspectralspatial

    // reset eventspatial
    if (strstr("resetevents",tempptr1)!=NULL) {
      for (i=mo.es.nmodels;i>0;i--) {
        printf("I like %lu \n",i);
        mo.es.nphotons[i]=0;
      }
      mo.es.nmodels=0;
    }


/*FIT*/
    if (strstr("fit",tempptr1)!=NULL) {
    mode.output_mode=1*0+2*0+4*1+8*mode_verb+
         16*0+32*0+64*0+
         128*0+256*0;
    mode.sim=0;
    mode.decon=0;
    mode.iteration=1;
    frozen[0]=0;
    for (ia=0;ia<nparams;ia++) if (stepp[ia]==0) frozen[ia+1]=1;
        else frozen[ia+1]=0;

      for (ia=1;ia<=nparams+1;ia++) {
	for (ib=1;ib<=nparams;ib++) {
	  p[ia][ib]=params[ib-1];
	  if (ia==ib+1) p[ia][ib]+=stepp[ib-1];
	}
      }
      ftol=dW*1.0;
	  yt[1]=(float)cmfunc(p[1]+1,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);
      for (ia=2;ia<=nparams+1;ia++) {

	if (stepp[ia-2]!=0) {
	  yt[ia]=(float)cmfunc(p[ia]+1,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen); } else {
	    yt[ia]=yt[1];
	    }

      }

      FF=0.;
      amoeba(p,yt,nparams,ftol,&cmfunc,&nfunk,FF,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);

     ymin=LARGE/2.;
     for (ib=1;ib<=nparams+1;ib++) {
       printf("%f\n",yt[ib]); if (yt[ib]<ymin) {ilow=ib;ymin=yt[ib];}}
     for (ib=1;ib<=nparams;ib++) {
       stepp[ib-1]=0.;
        for (ia=1;ia<=nparams+1;ia++) {
	      if (fabs(p[ia][ib]-p[ilow][ib]) > stepp[ib-1]
		  && frozen[ia]==0)
	        stepp[ib-1]=fabs(p[ia][ib]-p[ilow][ib]);
        }
      }
     for (ia=1;ia<=nparams;ia++) {params[ia-1]=p[ilow][ia];}
     make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
    for (ia=0;ia<=nparams;ia++) frozen[ia]=0;
      goto show;
    } //end fit


    /* DECONVOLVE */
    if (strstr("deconvolve",tempptr1)!=NULL) {
      mode.output_mode=1*0+2*0+4*1+8*mode_verb+
           16*0+32*0+64*0+
           128*0+256*0;
      mode.sim=0;
      mode.decon=1;
      if (nobackgrounddecon==1) mode.decon=2;
      mode.prcm=LARGE;
      mode.iteration=1;
      frozen[0]=0;
      for (ia=0;ia<nparams;ia++) if (stepp[ia]==0) frozen[ia+1]=1;
          else frozen[ia+1]=0;
      
      while (1) {
        tempcm=cmfunc(params,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);
        mode.prcm=tempcm;
        if (mode.prcm<(dW)) break;
      }
      
      make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
      for (ia=0;ia<=nparams;ia++) frozen[ia]=0;
      goto done;
    }

    /* DECONVOLVE */
    if (strstr("deconvolvec",tempptr1)!=NULL) {
      mode_verb=1;
      mode.output_mode=1*0+2*0+4*1+8*mode_verb+
                  16*mode_event+32*mode_event+
                  64*0+128*0+256*0;
      nbad=0;
      dW=0.00001;
      concen=0;

      tempptr1=strtok(NULL," "); //numblob1
      if (tempptr1==NULL) goto badcommand;
      ndiv=atoi(tempptr1);
      tempptr1=strtok(NULL," "); //numblob2
      if (tempptr1==NULL) goto badcommand;
      maxdiv=atoi(tempptr1);
      tempptr1=strtok(NULL," ");//starting iteration
      if (tempptr1==NULL) {
	skipaa=0;
	firsttime=1;
      } else {
        skipaa=atoi(tempptr1);
        firsttime=0;
      }
      //fprintf(stderr,"skipaa = %d\n",skipaa);
      
      ndstep=0;
      mindiv=ndiv;
      ovstep=0.0; 
      mode.fastmode_data=0;
      preoversim=mode.overfactor;

      mode.sim=0;
      mode.decon=0;
      mode.cdecon=1;
      mode.prcm=LARGE;
      mode.iteration=1;
      mode.fastmode=0;
      filecounter=0;

      frozen[0]=0;
      for (ia=0;ia<nparams;ia++) if (stepp[ia]==0) frozen[ia+1]=1;
          else frozen[ia+1]=0;
      for (ia=0;ia<nparams;ia++) { cparams[ia]=params[ia]; }
      deconvolvearray=(float*)malloc(ndiv*(nparams+mo.ncomponents)*sizeof(float));
      deconvolve2array=(float*)malloc(ndiv*(nparams+mo.ncomponents)*sizeof(float));
      deconvolve3array=(float*)malloc(ndiv*(nparams+mo.ncomponents)*sizeof(float));
      deconvolve4array=(float*)malloc(ndiv*(nparams+mo.ncomponents)*sizeof(float));
      deconvolve5array=(float*)malloc(ndiv*(nparams+mo.ncomponents)*sizeof(float));
      meanvalue=(double*)calloc(nparams*ndiv,sizeof(double));
      sigmavalue=(double*)calloc(nparams*ndiv,sizeof(double));
      sumf=0;
      changed=(int*)calloc(nparams*ndiv,sizeof(int));

      /* basic run through */
      while (1) {
        annealfactor=MIN(((float)filecounter)/600.0,1.0);

      skippart3:;
        if (filecounter!=0){
          cundstep=ndstep;
          cuovstep=ovstep;
          ndiv=ndiv+ndstep;
          mode.overfactor=mode.overfactor*(1.0+ovstep);

          /*  mode.overfactor=MIN(pow(10.0,(((float)((int)(filecounter/3)))*0.01-2.0+log10(preoversim))),preoversim); */
          mode.overfactor=preoversim;
         /* deconvolvearray=(float*)realloc(deconvolvearray,ndiv*(nparams+mo.ncomponents)*sizeof(float)); */
        } else {
          cundstep=mindiv;
          cuovstep=0.0;
          /*       mode.overfactor=MIN(pow(10.0,(((float)filecounter)/600.0*200.0)*0.01-2.0+log10(preoversim)),preoversim); */
          mode.overfactor=preoversim;
        }
        if (firsttime==0) {
          filecounter=(int)(skipaa*3.0);
	  //	  fprintf(stderr,"filecounter = %i",filecounter);
          annealfactor=MIN(((float)filecounter)/600.0,1.0);
          /*    mode.overfactor=MIN(pow(10.0,(((float)filecounter)/600.0*200.0)*0.01-2.0+log10(preoversim)),preoversim); */
          mode.overfactor=preoversim;
	  // read starting iteration files(?)
	  #ifdef MPI 
	  if (mode.mpirank==0) {
            sprintf(tempstring,"deconvolution.%d",skipaa);
            xmc_output_path(tempstring,tempstring);
            indafile=fopen(tempstring,"r");
            sprintf(tempstring,"sigma.%d",skipaa);
            xmc_output_path(tempstring,tempstring);
            indafils=fopen(tempstring,"r");
            sprintf(tempstring,"mean.%d",skipaa);
            xmc_output_path(tempstring,tempstring);
            indafilm=fopen(tempstring,"r");
            sprintf(tempstring,"changed.%d",skipaa); 
            xmc_output_path(tempstring,tempstring);
            indafilc=fopen(tempstring,"r"); 
            sprintf(tempstring,"statistic.%d",skipaa); 
            xmc_output_path(tempstring,tempstring);
            indafilst=fopen(tempstring,"r"); 
            fgets(line,4096,indafilst);
            sscanf(line,"%lf %f %f %ld %lf %lf\n",&templf1,&tempf1,&tempf1,&templd1,&tempf3,&tempf4);
            fclose(indafilst);
	  }
	  #endif
	  #ifndef MPI
          sprintf(tempstring,"deconvolution.%d",skipaa);
          xmc_output_path(tempstring,tempstring);
          indafile=fopen(tempstring,"r");
          sprintf(tempstring,"sigma.%d",skipaa);
          xmc_output_path(tempstring,tempstring);
          indafils=fopen(tempstring,"r");
          sprintf(tempstring,"mean.%d",skipaa);
          xmc_output_path(tempstring,tempstring);
          indafilm=fopen(tempstring,"r");
          sprintf(tempstring,"changed.%d",skipaa); 
          xmc_output_path(tempstring,tempstring);
          indafilc=fopen(tempstring,"r"); 
          sprintf(tempstring,"statistic.%d",skipaa); 
          xmc_output_path(tempstring,tempstring);
          indafilst=fopen(tempstring,"r"); 
          fgets(line,4096,indafilst);
          sscanf(line,"%lf %f %f %ld %f %f\n",&templf1,&tempf1,&tempf1,&templd1,&tempf3,&tempf4);
          fclose(indafilst);
	  #endif
        }
    

   limit1a:;
        if (filecounter==0 || firsttime==0) {
          tempdeconvolve=(float*)malloc(((nparams+mo.ncomponents)*sizeof(float)));
          for (ia=0;ia<nparams;ia++) {
	    if (stepp[ia]<0) {
#ifndef MPI
	      tempf2 = xmc_random ();
#endif
#ifdef MPI
	      if (mode.mpirank==0) {
	        tempf2 = xmc_random ();
	        for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&tempf2,1,MPI_FLOAT,mpistep,99,MPI_COMM_WORLD);
	      } else {
	        MPI_Recv(&tempf2,1,MPI_FLOAT,0,99,MPI_COMM_WORLD,&mpistatus);
	      }
#endif
            }     
	    *(tempdeconvolve+ia)=tempf2;     
          }  
        }
        mode.maxphoton=0; 
        for (step=0;step<ndiv;step++) {
          notredoall=0;
    
          if (firsttime==0) {
            #ifdef MPI
            ffstep=0;
            if (mode.mpirank==0) {
              fgets(line,4096,indafile);
              tempptr1=strtok(line," ");
              for (i=1; tempptr1!=NULL; i++) {tempff[i]=atof(tempptr1); tempptr1=strtok(NULL," ");}
              fgets(line,4096,indafils);
              tempptr1=strtok(line," ");
              for (i=1; tempptr1!=NULL; i++) {tempfh[i]=atof(tempptr1); tempptr1=strtok(NULL," ");}
              fgets(line,4096,indafilm);
              tempptr1=strtok(line," ");
              for (i=1; tempptr1!=NULL; i++) {tempfg[i]=atof(tempptr1); tempptr1=strtok(NULL," ");}
              fgets(line,4096,indafilc); 
              tempptr1=strtok(line," ");
              for (i=1; tempptr1!=NULL; i++) {tempfi[i]=atoi(tempptr1); tempptr1=strtok(NULL," ");}
            }
            #endif
            #ifndef MPI
            fgets(line,4096,indafile);
            tempptr1=strtok(line," ");
            for (i=1; tempptr1!=NULL; i++) {tempff[i]=atof(tempptr1); tempptr1=strtok(NULL," ");}
              ffstep=0;
            fgets(line,4096,indafils);
            tempptr1=strtok(line," ");
            for (i=1; tempptr1!=NULL; i++) {tempfh[i]=atof(tempptr1); tempptr1=strtok(NULL," ");}
            fgets(line,4096,indafilm);
            tempptr1=strtok(line," ");
            for (i=1; tempptr1!=NULL; i++) {tempfg[i]=atof(tempptr1); tempptr1=strtok(NULL," ");}
            fgets(line,4096,indafilc); 
            tempptr1=strtok(line," ");
            for (i=1; tempptr1!=NULL; i++) {tempfi[i]=atoi(tempptr1); tempptr1=strtok(NULL," ");}
            #endif
          }
    
    limit1:;
          for (ia=0;ia<nparams;ia++) {
            if (step>=ndiv-cundstep) {
	      if (stepp[ia]>=0) {
#ifndef MPI
	        tempf1 = xmc_random ();
#endif
#ifdef MPI
	        if (mode.mpirank==0) {
	          tempf1 = xmc_random ();
	          for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&tempf1,1,MPI_FLOAT,mpistep,99,MPI_COMM_WORLD);
	        } else {
	          MPI_Recv(&tempf1,1,MPI_FLOAT,0,99,MPI_COMM_WORLD,&mpistatus);
	        }
#endif
	        params[ia]=cparams[ia]-stepp[ia]+(2*stepp[ia])*
	        tempf1;
	      } else {
	         params[ia]=cparams[ia]-stepp[ia]+(2*stepp[ia])*
	           (*(tempdeconvolve+ia));
	      }

     
	      /* TEMP NEW */
	      if (firsttime==0) {
	       if (stepp[ia]!=0) {
	         ffstep++;
	         flocal=pow((1.02),(double)(skipaa+1));
                 /* sumf=(1-pow(1.02,(double)(skipaa+1+1)))/(1-1.02)-1.0;  */
	         sumf=(1-pow(1.02,(double)(skipaa+1+1)))/(1-1.02); 
	       
	       #ifndef MPI
	         params[ia]=*(tempff+ffstep);
	         *(meanvalue+step*nparams+ia)=*(tempfg+ffstep)*(sumf);
	         *(sigmavalue+step*nparams+ia)=(*(tempfh+ffstep))*(*(tempfh+ffstep))*(sumf)+(*(meanvalue+step*nparams+ia))*(*(meanvalue+step*nparams+ia))/(sumf);
	         *(changed+step*nparams+ia)=(*(tempfi+ffstep));
	         if (*(changed+step*nparams+ia)==0 && stepp[ia]>0) {
	           *(meanvalue+step*nparams+ia)=params[ia]*sumf;
	           *(sigmavalue+step*nparams+ia)=params[ia]*params[ia]*sumf;
	         }
	       #endif
	       #ifdef MPI 
	         MPI_Barrier(MPI_COMM_WORLD);
	         if (mode.mpirank==0) {
	           params[ia]=*(tempff+ffstep);
	           tempf1=params[ia];
	           for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&tempf1,1,MPI_FLOAT,mpistep,55,MPI_COMM_WORLD);
	         } else {
	           MPI_Recv(&tempf1,1,MPI_FLOAT,0,55,MPI_COMM_WORLD,&mpistatus);
	           params[ia]=tempf1;
	         }
	         MPI_Barrier(MPI_COMM_WORLD);
	         if (mode.mpirank==0) {
	           *(meanvalue+step*nparams+ia)=*(tempfg+ffstep)*(sumf);
	           templf1=*(meanvalue+step*nparams+ia);
	           for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&templf1,1,MPI_DOUBLE,mpistep,56,MPI_COMM_WORLD);
	         } else {
	           MPI_Recv(&templf1,1,MPI_DOUBLE,0,56,MPI_COMM_WORLD,&mpistatus);
	           *(meanvalue+step*nparams+ia)=templf1;
	         }
	         MPI_Barrier(MPI_COMM_WORLD);
	         if (mode.mpirank==0) {
	           *(sigmavalue+step*nparams+ia)=(*(tempfh+ffstep))*(*(tempfh+ffstep))*(sumf)+(*(meanvalue+step*nparams+ia))*(*(meanvalue+step*nparams+ia))/(sumf);
	           templf1=*(sigmavalue+step*nparams+ia);
	           for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&templf1,1,MPI_DOUBLE,mpistep,57,MPI_COMM_WORLD);
	         } else {
	           MPI_Recv(&templf1,1,MPI_DOUBLE,0,57,MPI_COMM_WORLD,&mpistatus);
	           *(sigmavalue+step*nparams+ia)=templf1;
	         }
	         MPI_Barrier(MPI_COMM_WORLD);
	         if (mode.mpirank==0) {
	           *(changed+step*nparams+ia)=(*(tempfi+ffstep));
	           tempd1=(*(tempfi+ffstep));
	           for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&tempd1,1,MPI_INT,mpistep,58,MPI_COMM_WORLD);
	         } else {
	           MPI_Recv(&tempd1,1,MPI_INT,0,58,MPI_COMM_WORLD,&mpistatus);
	           *(changed+step*nparams+ia)=tempd1;
	         }
	         MPI_Barrier(MPI_COMM_WORLD);
	         if (*(changed+step*nparams+ia)==0 && stepp[ia]>0) {
	           *(meanvalue+step*nparams+ia)=params[ia]*sumf;
	           *(sigmavalue+step*nparams+ia)=params[ia]*params[ia]*sumf;
	         }
	       #endif
	       }
	      }

 	      *(deconvolvearray+step*(nparams+mo.ncomponents)+ia)=params[ia];
            } else {
              params[ia]=*(deconvolvearray+step*(nparams+mo.ncomponents)+ia);
            }
          }
	  
	  //added karl 20091018, enhsin 201001
          if (step==0) {
            if (mode.freenorm==0) nel=(data.nphotons*mode.overfactor); else nel=pow(10,params[nparams-1])*(mc.maxea*mo.rgsmul*mo.gtifrac*mo.time*mode.overfactor);
            mode.currnormvalue=nel;
            model.beta=(int*)realloc(model.beta,(nel)*sizeof(int));
            model.y=(int*)realloc(model.y,(nel)*sizeof(int));
            model.ph=(int*)realloc(model.ph,(nel)*sizeof(int));
            model.rgs=(int*)realloc(model.rgs,(nel)*sizeof(int));
            model.c=(unsigned long*)realloc(model.c,(nel)*sizeof(unsigned long));
            model.wave=(float*)realloc(model.wave,(nel)*sizeof(float));
            model.azim=(float*)realloc(model.azim,(nel)*sizeof(float));
            model.xdsp=(float*)realloc(model.xdsp,(nel)*sizeof(float));
            model.recalculate=(int*)realloc(model.recalculate,(nel)*sizeof(int));
            model.binned_a=(int*)realloc(model.binned_a,(nel)*sizeof(int));
            model.binned_b=(int*)realloc(model.binned_b,(nel)*sizeof(int));
            model.binned_c=(long*)realloc(model.binned_c,(nel)*sizeof(long));
            model.nphotons=0;
            mo.pho.lambda=(float*)realloc(mo.pho.lambda,(nel)*sizeof(float));
            mo.pho.phi=(float*)realloc(mo.pho.phi,(nel)*sizeof(float));
            mo.pho.psi=(float*)realloc(mo.pho.psi,(nel)*sizeof(float));
            mo.pho.sc=(int*)realloc(mo.pho.sc,(nel)*sizeof(int));
          }
          mode.minphoton=(unsigned long)(((float)step)/((float)ndiv)*(nel));
          mode.maxphoton=(unsigned long)(((float)step+1)/((float)ndiv)*(nel));
          // fprintf(stderr, "recalculate 6.5 %i %d %d\n", nel, filecounter, firsttime);

          if (step==ndiv-1) mode.fastmode=1; else mode.fastmode=0;
          tempcm=cmfunc(params,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);    
          if (tempcm>=LARGE/2 && firsttime!=0 && step==0) { tempcm=prtempcm; free(tempdeconvolve); goto limit1a;}
          if (tempcm>=LARGE/2 && firsttime!=0) { tempcm=prtempcm; goto limit1;}
          for (ib=0;ib<mo.ncomponents;ib++)
          *(deconvolvearray+step*(nparams+mo.ncomponents)+nparams+ib)=(float)(mo.norm[ib]);
        } //end for
        prtempcm=tempcm;

        //if (filecounter%300==0 && filecounter!=0) {
	if ((filecounter%300==0 || filecounter/3==skipaa) && filecounter/3!=0) {
	//if (filecounter!=0) { // write spectrum every iteration
	 fprintf(stderr,"filecounter/3 = %d ",filecounter/3);	 
	 fprintf(stderr,"skipaa = %d\n",skipaa);
         tempf1=0.5*(mc.phicutlow+mc.phicuthigh);
         tempf2=0.5*(mc.psicutlow+mc.psicuthigh);
         tempf3=0.1;
         tempd1=0;
         tempd2=0;
         tempd3=0;
         extract(&data,&model,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&model.nphotons);
         //tempd1=(int)((float)filecounter/300.0);
	 tempd1=(int)((float)filecounter/3.0); //make this the actual iteration number
         tempd2=0;
         tempd3=0;
         extract(&model,&data,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&data.nphotons);
        }
	
        if (firsttime==0) {
	#ifndef MPI
          fclose(indafile);
          fclose(indafils);
          fclose(indafilm);
          fclose(indafilc); 
        #endif
	#ifdef MPI
          if (mode.mpirank==0) {
            fclose(indafile);
            fclose(indafils);
            fclose(indafilm);
            fclose(indafilc); 
          }
        #endif
        }

        if (filecounter==0 || firsttime==0) {
          free(tempdeconvolve);
        }
       /* END REGENERATE */


/*        fprintf(stderr,"here1 %d %f %f\n",filecounter,*(deconvolvearray+0),mode.overfactor);  */

        /* OUTPUT */
        if (filecounter%3==0) {
          if (firsttime==0) {
            firsttime=1;
            goto skipcomp;
          }
          if (filecounter!=0) {
             for (ia=0;ia<ndiv;ia++) {
               for (ib=0;ib<nparams;ib++) {
                 if (*(deconvolve5array+ia*(nparams+mo.ncomponents)+ib) != *(deconvolvearray+ia*(nparams+mo.ncomponents)+ib)
             	) *(changed+ia*(nparams)+ib)+=1;
               }
             }
          }
      /*	deconvolve5array=(float*)realloc(deconvolve5array,ndiv*(nparams+mo.ncomponents)*sizeof(float)); */
      	  for (ia=0;ia<ndiv;ia++) {
       	    for (ib=0;ib<nparams;ib++) {
       	     *(deconvolve5array+ia*(nparams+mo.ncomponents)+ib)=*(deconvolvearray+ia*(nparams+mo.ncomponents)+ib);
       	    }
       	    for (ib=0;ib<mo.ncomponents;ib++) {
       	     *(deconvolve5array+ia*(nparams+mo.ncomponents)+nparams+ib)=*(deconvolvearray+ia*(nparams+mo.ncomponents)+nparams+ib);
       	    }
	  }
          flocal=pow((1.02),(double)(filecounter/3+1));
          flocal2=pow((1.02),(double)(filecounter/3+1));
	  sumf=sumf+flocal;
          for (ia=0;ia<ndiv;ia++) {
             for (ib=0;ib<nparams;ib++) {
 	       *(meanvalue+ia*nparams+ib)+=(double)(*(deconvolvearray+ia*(nparams+mo.ncomponents)+ib))*
  	        flocal;
 	       *(sigmavalue+ia*nparams+ib)+=((double)(*(deconvolvearray+ia*(nparams+mo.ncomponents)+ib)))*
 	         ((double)(*(deconvolvearray+ia*(nparams+mo.ncomponents)+ib)))*
 	         flocal;
	     }
          }

   skipcomp:;
#ifdef MPI
          sprintf(tempstring,"statistic.%d",filecounter/3);
          xmc_output_path(tempstring,tempstring);
          MPI_Barrier(MPI_COMM_WORLD);
          if (mode.mpirank==0) {
            fileptr=fopen(tempstring,"w");
            fprintf(fileptr,"%lf %f %f %ld %lf %lf\n",mode.chi,mode.dof,mode.overfactor,ndiv,annealfactor,mode.poisson_chi);
            fclose(fileptr);
          }
          for (mpistep=1;mpistep<mode.mpisize;mpistep++) {
            MPI_Barrier(MPI_COMM_WORLD);
            if (mode.mpirank==mpistep) {
              fileptr=fopen(tempstring,"a");
              fprintf(fileptr,"%lf %f %f %ld %lf %lf\n",mode.chi,mode.dof,mode.overfactor,ndiv,annealfactor,mode.poisson_chi);
              fclose(fileptr);
            }
          }
          if (mode.mpirank!=0) goto skipoutputstep; 
#endif
          sprintf(tempstring,"deconvolution.%d",filecounter/3);
          xmc_output_path(tempstring,tempstring);
          fileptr=fopen(tempstring,"w");
          for (id=0;id<ndiv;id++) {
            for (ia=0;ia<nparams;ia++) {
            if (stepp[ia]!=0) fprintf(fileptr,"%10e ",*(deconvolvearray+id*(nparams+mo.ncomponents)+ia));
            }
            for (ib=0; ib<mo.ncomponents;ib++) {
            fprintf(fileptr,"%10e ",*(deconvolvearray+id*(nparams+mo.ncomponents)+nparams+ib));
            }
            fprintf(fileptr,"\n");
          }
          fclose(fileptr);
  
          /* NOTE NOT STORING OVER FACTOR PROPERLY IF CHANGE DURING ITERATION */
#ifndef MPI
          sprintf(tempstring,"statistic.%d",filecounter/3);
          xmc_output_path(tempstring,tempstring);
          fileptr=fopen(tempstring,"w");
          fprintf(fileptr,"%lf %f %f %ld %lf %lf\n",tempcm,mode.dof,mode.overfactor,ndiv,annealfactor,mode.poisson_chi);
          fclose(fileptr);
#endif
          sprintf(tempstring,"mean.%d",filecounter/3);
          xmc_output_path(tempstring,tempstring);
          fileptr=fopen(tempstring,"w");
          for (ia=0;ia<ndiv;ia++) {
              for (ib=0;ib<nparams;ib++) {
                if (stepp[ib]!=0) fprintf(fileptr,"%10e ",*(meanvalue+ia*nparams+ib)/sumf);
              }
              fprintf(fileptr,"\n");
          }
          fclose(fileptr);

          sprintf(tempstring,"changed.%d",filecounter/3);
          xmc_output_path(tempstring,tempstring);
          fileptr=fopen(tempstring,"w");
          for (ia=0;ia<ndiv;ia++) {
              for (ib=0;ib<nparams;ib++) {
                if (stepp[ib]!=0) fprintf(fileptr,"%d ",*(changed+ia*nparams+ib));
              }
              fprintf(fileptr,"\n");
          }
          fclose(fileptr);

          sprintf(tempstring,"sigma.%d",filecounter/3);
          xmc_output_path(tempstring,tempstring);
          fileptr=fopen(tempstring,"w");
          for (ia=0;ia<ndiv;ia++) {
              for (ib=0;ib<nparams;ib++) {
                tempf1=sqrt((*(sigmavalue+ia*nparams+ib)/sumf-((*(meanvalue+ia*nparams+ib))*(*(meanvalue+ia*nparams+ib))/sumf/sumf)));
                if (isnan(tempf1)) tempf1=0.;
                if (stepp[ib]!=0) fprintf(fileptr,"%10e ",tempf1);
              }
              fprintf(fileptr,"\n");
          }
          fclose(fileptr);

        skipoutputstep:;
        } /* END OUTPUT */
/*        fprintf(stderr,"here2 %d %f %f\n",filecounter,*(deconvolvearray+0),mode.overfactor);  */

       /* SAVE PARAMETERS AND STATISTIC */

        if (filecounter%3==0) {
	 /* SAVE PARAMETERS */
/* 	deconvolve4array=(float*)realloc(deconvolve4array,ndiv*(nparams+mo.ncomponents)*sizeof(float)); */

	  for (ia=0;ia<ndiv;ia++) {
	    for (ib=0;ib<nparams;ib++) {
	      *(deconvolve4array+ia*(nparams+mo.ncomponents)+ib)=*(deconvolvearray+ia*(nparams+mo.ncomponents)+ib);
	    }
	    for (ib=0;ib<mo.ncomponents;ib++) {
	      *(deconvolve4array+ia*(nparams+mo.ncomponents)+nparams+ib)=*(deconvolvearray+ia*(nparams+mo.ncomponents)+nparams+ib);
	    }
	  }
        }

        if (filecounter%3==1) {
	 /* SAVE PARAMETERS AND STATISTIC */
    	  prmasterstat=tempcm;

/* 	deconvolve2array=(float*)realloc(deconvolve2array,ndiv*(nparams+mo.ncomponents)*sizeof(float)); */

	  for (ia=0;ia<ndiv;ia++) {
	    for (ib=0;ib<nparams;ib++) {
	      *(deconvolve2array+ia*(nparams+mo.ncomponents)+ib)=*(deconvolvearray+ia*(nparams+mo.ncomponents)+ib);
	    }
	    for (ib=0;ib<mo.ncomponents;ib++) {
	      *(deconvolve2array+ia*(nparams+mo.ncomponents)+nparams+ib)=*(deconvolvearray+ia*(nparams+mo.ncomponents)+nparams+ib);
	    }
	  }
	  /* THEN GO BACK TO PREVIOUS LOCAL PARAMETERS */
	  for (ia=0;ia<ndiv;ia++) {
	    for (ib=0;ib<nparams;ib++) {
	      *(deconvolvearray+ia*(nparams+mo.ncomponents)+ib)=*(deconvolve4array+ia*(nparams+mo.ncomponents)+ib);
	    }
	    for (ib=0;ib<mo.ncomponents;ib++) {
	      *(deconvolvearray+ia*(nparams+mo.ncomponents)+nparams+ib)=*(deconvolve4array+ia*(nparams+mo.ncomponents)+nparams+ib);
	    }
	  }
        }

        if (filecounter%3==2) {
	  /* JUST SAVE STATISTIC */
	  masterstat=tempcm;
        }
 
/*        fprintf(stderr,"here3 %d %f %f\n",filecounter,*(deconvolvearray+0),mode.overfactor);  */

 	/* SIMULTANEOUS MARKOV STEP */
       
        if (filecounter%3==0) {
          /* SKIP GLOBAL PARAMETERS THE FIRST TIME */
        }

        if (filecounter%3==1) {
          ndimg=0;
          for (ia=0;ia<nparams;ia++) {
            if (stepp[ia]<0) ndimg++;
          }

   limit2:;
          temp3deconvolve=(float*)malloc(((nparams+mo.ncomponents)*sizeof(float)));
          tempd1=0;
          for (ia=0;ia<nparams;ia++) {
          if (stepp[ia]<0) {
      markovsout:;
#ifndef MPI
            tempf2=gasdev(&idum);
#endif
#ifdef MPI
	    if (mode.mpirank==0) {
	      tempf2=gasdev(&idum);
              for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&tempf2,1,MPI_FLOAT,mpistep,99,MPI_COMM_WORLD);
	    } else {
	      MPI_Recv(&tempf2,1,MPI_FLOAT,0,99,MPI_COMM_WORLD,&mpistatus);
	    }
#endif
	    /* XYZ : global parameters, below is number of times before it uses the sigma */
	    if (*(changed+ia)<3) {
	      /* XYZ : global parameters, 3.0 is the default proposal step */
	      tempf1=tempf2*(fabs(stepp[ia])*2.0/5.0);
	    } else {
	      tempf1=tempf2*sqrt((*(sigmavalue+ia)/sumf-((*(meanvalue+ia))*(*(meanvalue+ia))/sumf/sumf)))*2.4/sqrt((float)ndimg);	 
	    }

	    params[ia]=*(deconvolvearray+0+ia)+tempf1;

     greadjustparm:;

  	    if (params[ia]>cparams[ia]+fabs(stepp[ia])) {
	      params[ia]=params[ia]-2*fabs(stepp[ia]);
              goto greadjustparm;
            }
            if (params[ia]<cparams[ia]-fabs(stepp[ia])) {
	      params[ia]=params[ia]+2*fabs(stepp[ia]);
              goto greadjustparm;
            }

	    *(temp3deconvolve+ia)=(params[ia]-*(deconvolvearray+0+ia));
	    tempd1++;
          }
          }


          if (ndimg>0) {

            if (mode.freenorm==0) {
              nel=(data.nphotons*mode.overfactor);
            } else {
              nel=pow(10,params[nparams-1])*(mc.maxea*mo.rgsmul*mo.gtifrac*mo.time*mode.overfactor);
              model.beta=(int*)realloc(model.beta,(nel)*sizeof(int));
              model.y=(int*)realloc(model.y,(nel)*sizeof(int));
              model.ph=(int*)realloc(model.ph,(nel)*sizeof(int));
              model.rgs=(int*)realloc(model.rgs,(nel)*sizeof(int));
              model.c=(unsigned long*)realloc(model.c,(nel)*sizeof(unsigned long));
              model.wave=(float*)realloc(model.wave,(nel)*sizeof(float));
              model.azim=(float*)realloc(model.azim,(nel)*sizeof(float));
              model.xdsp=(float*)realloc(model.xdsp,(nel)*sizeof(float));
              model.recalculate=(int*)realloc(model.recalculate,(nel)*sizeof(int));
              model.binned_a=(int*)realloc(model.binned_a,(nel)*sizeof(int));
              model.binned_b=(int*)realloc(model.binned_b,(nel)*sizeof(int));
              model.binned_c=(long*)realloc(model.binned_c,(nel)*sizeof(long));
              model.nphotons=0;
              mo.pho.lambda=(float*)realloc(mo.pho.lambda,(nel)*sizeof(float));
              mo.pho.phi=(float*)realloc(mo.pho.phi,(nel)*sizeof(float));
              mo.pho.psi=(float*)realloc(mo.pho.psi,(nel)*sizeof(float));
              mo.pho.sc=(int*)realloc(mo.pho.sc,(nel)*sizeof(int));
            }
            //fprintf(stderr, "recalculate 7 %i %d %d\n", nel, filecounter, firsttime);
            mode.currnormvalue=nel;

/* 	deconvolve3array=(float*)realloc(deconvolve3array,ndiv*(nparams+mo.ncomponents)*sizeof(float)); */
    	    for (ia=0;ia<ndiv;ia++) {
	      for (ib=0;ib<nparams;ib++) {
	        *(deconvolve3array+ia*(nparams+mo.ncomponents)+ib)=*(deconvolvearray+ia*(nparams+mo.ncomponents)+ib);
	      }
	      for (ib=0;ib<mo.ncomponents;ib++) {
	        *(deconvolve3array+ia*(nparams+mo.ncomponents)+nparams+ib)=*(deconvolvearray+ia*(nparams+mo.ncomponents)+nparams+ib);
	      }
	    }

            prtempcm=tempcm;
            model.nphotons=0;
            mode.maxphoton=0;
            mode.fastmode=0;
            for (step=0;step<ndiv;step++) {
              mode.minphoton=mode.maxphoton;
              mode.maxphoton=(unsigned long)(((float)step+1)/((float)ndiv)*(nel));
              notredoall=0;
        
              for (ia=0;ia<nparams;ia++) {
                if (stepp[ia]<0) *(deconvolvearray+step*(nparams+mo.ncomponents)+ia)=
                        	 *(deconvolvearray+step*(nparams+mo.ncomponents)+ia)+*(temp3deconvolve+ia);
                params[ia]=*(deconvolvearray+step*(nparams+mo.ncomponents)+ia);
              }
        
              if (step==ndiv-1) mode.fastmode=1; else mode.fastmode=0;
              tempcm=cmfunc(params,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen); 

              if (tempcm>=LARGE/2) {
	        for (ia=0;ia<ndiv;ia++) {
	          for (ib=0;ib<nparams;ib++) {
	            *(deconvolvearray+ia*(nparams+mo.ncomponents)+ib)=*(deconvolve3array+ia*(nparams+mo.ncomponents)+ib);
	          }

	          for (ib=0;ib<mo.ncomponents;ib++) {
	            *(deconvolvearray+ia*(nparams+mo.ncomponents)+nparams+ib)=*(deconvolve3array+ia*(nparams+mo.ncomponents)+nparams+ib);
	          }
	        }

                tempcm=prtempcm;
                free(temp3deconvolve);
                goto limit2;
              }

              for (ib=0;ib<mo.ncomponents;ib++)
              *(deconvolvearray+step*(nparams+mo.ncomponents)+nparams+ib)=(float)(mo.norm[ib]);
            }
          }
        }

	  /* GLOBAL CONSIDERATION OF NEW POINT */
        if (filecounter%3==2) {
          tempcm=masterstat;
          prtempcm=prmasterstat;
          /*        printf("XXXXXXX: %lf %lf\n",masterstat,prmasterstat); */
          
          if (ndimg>0) {
#ifndef MPI
	    tempf1 = xmc_random ();
#endif
#ifdef MPI
	    if (mode.mpirank==0) {
	      tempf1 = xmc_random ();
	      for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&tempf1,1,MPI_FLOAT,mpistep,99,MPI_COMM_WORLD);
	    } else {
	      MPI_Recv(&tempf1,1,MPI_FLOAT,0,99,MPI_COMM_WORLD,&mpistatus);
	    }
#endif
            if (tempcm>prtempcm && tempf1>(exp(-(tempcm-prtempcm)/2.0*annealfactor))) {
                 for (ia=0;ia<ndiv;ia++) {
                   for (ib=0;ib<nparams;ib++) {
                     *(deconvolvearray+ia*(nparams+mo.ncomponents)+ib)=*(deconvolve2array+ia*(nparams+mo.ncomponents)+ib);
                   }
                   for (ib=0;ib<mo.ncomponents;ib++) {
                     *(deconvolvearray+ia*(nparams+mo.ncomponents)+nparams+ib)=*(deconvolve2array+ia*(nparams+mo.ncomponents)+nparams+ib);
                   }
                 }
                 tempcm=prtempcm;
            } else {
/*        for (ia=0;ia<nparams;ia++) { */
/*        if (stepp[ia]<0) {*(changed+ia)+=1;} */
/*      } */
              prtempcm=tempcm;
            }
          }
          free(temp3deconvolve);
        }

/*      fprintf(stderr,"here4 %d %f %f\n",filecounter,*(deconvolvearray+0),mode.overfactor);  */

   /* PART II: LOCAL PARAMETERS */

        if (filecounter%3==0 || filecounter%3==1) {
       /* XYZ :   20 below means the blob parameters are changed every tenth time*/
         if (filecounter!=-1) {  
           ndiml=0;
           for (ia=0;ia<nparams;ia++) {
             if (stepp[ia]>0) ndiml++;
           }

   skippart1:;
           if (mode.freenorm==0) nel=(data.nphotons*mode.overfactor); else nel=pow(10,params[nparams-1])*(mc.maxea*mo.rgsmul*mo.gtifrac*mo.time*mode.overfactor);
           mode.currnormvalue=nel;
           mode.minphoton=nel;
           for (step=ndiv-1;step>=0;step--) {
            if (step!=0) mode.fastmode=2; else mode.fastmode=3;
            mode.maxphoton=mode.minphoton;
            mode.minphoton=(unsigned long)(((float)step)/((float)ndiv)*(nel));
             /* need to record: phi,psi,lambda,beta,y,ph,rgs and params */
            templambda=(float*)malloc((mode.maxphoton-mode.minphoton)*sizeof(float));
            tempphi=(float*)malloc((mode.maxphoton-mode.minphoton)*sizeof(float));
            temppsi=(float*)malloc((mode.maxphoton-mode.minphoton)*sizeof(float));
            trgs=(int*)malloc((mode.maxphoton-mode.minphoton)*sizeof(int));
            tbeta=(int*)malloc((mode.maxphoton-mode.minphoton)*sizeof(int));
            ty=(int*)malloc((mode.maxphoton-mode.minphoton)*sizeof(int));
            tph=(int*)malloc((mode.maxphoton-mode.minphoton)*sizeof(int));
            twave=(float*)malloc((mode.maxphoton-mode.minphoton)*sizeof(float));
            tazim=(float*)malloc((mode.maxphoton-mode.minphoton)*sizeof(float));
            txdsp=(float*)malloc((mode.maxphoton-mode.minphoton)*sizeof(float));
            tempdeconvolve=(float*)malloc(((nparams+mo.ncomponents)*sizeof(float)));
            tbinned_a=(int*)malloc((nel)*sizeof(int));
            tbinned_b=(int*)malloc((nel)*sizeof(int));
            tbinned_c=(long*)malloc((nel)*sizeof(long));
            for (i=mode.minphoton;i<mode.maxphoton;i++) {
              *(templambda+i-mode.minphoton)=*(mo.pho.lambda+i);
              *(tempphi+i-mode.minphoton)=*(mo.pho.phi+i);
              *(temppsi+i-mode.minphoton)=*(mo.pho.psi+i);
              *(trgs+i-mode.minphoton)=*(model.rgs+i);
              *(tbeta+i-mode.minphoton)=*(model.beta+i);
              *(ty+i-mode.minphoton)=*(model.y+i);
              *(tph+i-mode.minphoton)=*(model.ph+i);
              *(twave+i-mode.minphoton)=*(model.wave+i);
              *(tazim+i-mode.minphoton)=*(model.azim+i);
              *(txdsp+i-mode.minphoton)=*(model.xdsp+i);
              *(tbinned_a+i-mode.minphoton)=*(model.binned_a+i);
              *(tbinned_b+i-mode.minphoton)=*(model.binned_b+i);
              *(tbinned_c+i-mode.minphoton)=*(model.binned_c+i);
            }
            for (ia=0;ia<nparams+mo.ncomponents;ia++) {
              *(tempdeconvolve+ia)=*(deconvolvearray+step*(nparams+mo.ncomponents)+ia);
            }
            notredoall=0;

     limit3:;
            for (ia=0;ia<nparams;ia++) {

    markovout:;

              /* NORMAL MARKOV STEP */
              if (stepp[ia]>=0) {
#ifndef MPI
                tempf2=gasdev(&idum); 
#endif
#ifdef MPI
	        if (mode.mpirank==0) {
 	          tempf2=gasdev(&idum); 
                  for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&tempf2,1,MPI_FLOAT,mpistep,99,MPI_COMM_WORLD);
	        } else {
	          MPI_Recv(&tempf2,1,MPI_FLOAT,0,99,MPI_COMM_WORLD,&mpistatus);
	        }
#endif
	        /* XYZ:   3 is the number of times that it doesn't use the sigma */
	        if (*(changed+nparams*step+ia)<3) {
	          /* XYZ:  3.0 below is the default step for the blob proposal before it starts using the sigma */
                  tempf1=tempf2*(stepp[ia]*2.0/10.0);
	        } else {
	        /* modified proposal distribution */
	          tempf1=tempf2*sqrt((*(sigmavalue+nparams*step+ia)/sumf-((*(meanvalue+nparams*step+ia))*(*(meanvalue+nparams*step+ia))/sumf/sumf)))*2.4/sqrt((float)ndiml);		 
	        }

                params[ia]=*(deconvolvearray+step*(nparams+mo.ncomponents)+ia)+tempf1;

                /*   if (params[ia]>cparams[ia]+stepp[ia] || */
                /*    params[ia]<cparams[ia]-stepp[ia]) { */
                /*  goto markovout; */
                /*   } */
 
      readjustparm:;

                if (params[ia]>cparams[ia]+stepp[ia]) {
                 params[ia]=params[ia]-2*stepp[ia];
                 goto readjustparm;
                }
          
                if (params[ia]<cparams[ia]-stepp[ia]) {
                 params[ia]=params[ia]+2*stepp[ia];
                 goto readjustparm;
                }
 
  	        *(deconvolvearray+step*(nparams+mo.ncomponents)+ia)=params[ia]; 

              } else {
	        params[ia]=*(deconvolvearray+step*(nparams+mo.ncomponents)+ia);
	      }
            }

            tempcm=cmfunc(params,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);
            if (tempcm>=LARGE/2) {
              for (ia=0;ia<nparams+mo.ncomponents;ia++) {
                *(deconvolvearray+step*(nparams+mo.ncomponents)+ia)=*(tempdeconvolve+ia);
              }
              tempcm=prtempcm;
              goto limit3;
            }
            for (ib=0;ib<mo.ncomponents;ib++) {
              *(deconvolvearray+step*(nparams+mo.ncomponents)+nparams+ib)=(float)(mo.norm[ib]);
            }
#ifndef MPI
            tempf1 = xmc_random ();
#endif
#ifdef MPI
            if (mode.mpirank==0) {
              tempf1 = xmc_random ();
              for (mpistep=1;mpistep<mode.mpisize;mpistep++) MPI_Send(&tempf1,1,MPI_FLOAT,mpistep,99,MPI_COMM_WORLD);
            } else {
              MPI_Recv(&tempf1,1,MPI_FLOAT,0,99,MPI_COMM_WORLD,&mpistatus);
            }
#endif
    /*  fprintf(stderr,"Local condidering: %d %f %f\n",mode.mpirank,tempcm,prtempcm); */
            if (tempcm>prtempcm && tempf1>(exp(-(tempcm-prtempcm)/2.0*(float)ndiv*annealfactor))) {
              for (i=mode.minphoton;i<mode.maxphoton;i++) {
                *(mo.pho.lambda+i)=*(templambda+i-mode.minphoton);
                *(mo.pho.phi+i)=*(tempphi+i-mode.minphoton);
                *(mo.pho.psi+i)=*(temppsi+i-mode.minphoton);
                *(model.rgs+i)=*(trgs+i-mode.minphoton);
                *(model.beta+i)=*(tbeta+i-mode.minphoton);
                *(model.y+i)=*(ty+i-mode.minphoton);
                *(model.ph+i)=*(tph+i-mode.minphoton);
                *(model.wave+i)=*(twave+i-mode.minphoton);
                *(model.azim+i)=*(tazim+i-mode.minphoton);
                *(model.xdsp+i)=*(txdsp+i-mode.minphoton);
                *(model.binned_a+i)=*(tbinned_a+i-mode.minphoton);
                *(model.binned_b+i)=*(tbinned_b+i-mode.minphoton);
                *(model.binned_c+i)=*(tbinned_c+i-mode.minphoton);
              }
              for (ia=0;ia<nparams+mo.ncomponents;ia++) {
                *(deconvolvearray+step*(nparams+mo.ncomponents)+ia)=*(tempdeconvolve+ia);
              }
              tempcm=prtempcm;
            } else {
              /*     for (ia=0;ia<nparams;ia++) { */
              /*        if (stepp[ia]>0) {*(changed+nparams*step+ia)+=1;} */
              /*     } */
              prtempcm=tempcm;
            }

            free(templambda);
            free(tempphi);
            free(temppsi);
            free(tbeta);
            free(tph);
            free(twave);
            free(tazim);
            free(txdsp);
            free(trgs);
            free(ty);
            free(tbinned_a);
            free(tbinned_b);
            free(tbinned_c);
            free(tempdeconvolve);
           }
         }
        }
        /*  fprintf(stderr,"here5 %d %f %f\n",filecounter,*(deconvolvearray+0),mode.overfactor);  */
        filecounter++;
      } //end while
   
      free(deconvolvearray);
      mode.cdecon=0;
      goto done;
    } //end DECONVOLVE

/*GENERATE PHOTONS MODE*/
    if (strstr("simulate",tempptr1)!=NULL) {
      mode.sim=1;
      mode.decon=0;
      mode.iteration=0;
      mode.output_mode=1*0+2*0+4*1+8*0+
           16*mode_event+32*0+64*0+
           128*0+256*1;
      gettimeofday(&tp,&tzp); 
      cmfunc(params,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);
      tpa=tp; gettimeofday(&tp,&tzp); 
      float sim_t=(tp.tv_sec-tpa.tv_sec)+(tp.tv_usec-tpa.tv_usec)/1000000.0;
      fprintf(stderr,"Generated %lu photons (%lu photons/sec).\n",data.nphotons,(unsigned long)((float)data.nphotons/sim_t));
      fprintf(stderr,"sim t: %f sec.\n",sim_t);
      goto done;
    }

/*COMPARE*/
    if (strstr("compare",tempptr1)!=NULL) {
      mode.output_mode=1*0+2*0+4*1+8*mode_verb+
       16*mode_event+32*mode_event+
       64*0+128*0+256*0;
      mode.iteration=0;
      mode.sim=0;
      mode.decon=0;
      if (data.nphotons<=0) {fprintf(stderr,"No photons to compare with.\n");
      goto badcommand;}
      cmfunc(params,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);
      goto done;
    }


/*BOOTSTRAP*/
    if (strstr("bootstrap",tempptr1)!=NULL) {
      mode.output_mode=1*0+2*0+4*1+8*mode_verb+
       16*mode_event+32*mode_event+
       64*0+128*0+256*0;
      mode.iteration=0;
      mode.sim=0;
      mode.decon=0;
      mode.bootstrap=1;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      c=atoi(tempptr1);
      if (c>10000 || c<20) {
	fprintf(stderr,"Number of bootstraps must be between 20 and 10000\n");
	goto badcommand;
      }
      bootdata.beta=(int*)malloc(data.nphotons*sizeof(int));
      bootdata.y=(int*)malloc(data.nphotons*sizeof(int));
      bootdata.ph=(int*)malloc(data.nphotons*sizeof(int));
      bootdata.rgs=(int*)malloc(data.nphotons*sizeof(int));
      bootdata.c=(unsigned long*)malloc(data.nphotons*sizeof(unsigned long));
      bootdata.nphotons=data.nphotons;
      /* save data temporarily */
      for (i=0;i<data.nphotons;i++) {
	*(bootdata.beta+i)=*(data.beta+i);
	*(bootdata.y+i)=*(data.y+i);
	*(bootdata.ph+i)=*(data.ph+i);
	*(bootdata.rgs+i)=*(data.rgs+i);
      }   

      for (tempd1=0;tempd1<c;tempd1++) {
	/* bootstrap data */

	for (i=0;i<((unsigned long)(data.nphotons));i++) {
	  k=(unsigned long)(data.nphotons*xmc_random());
	  *(data.beta+i)=*(bootdata.beta+k);
	  *(data.y+i)=*(bootdata.y+k);
	  *(data.rgs+i)=*(bootdata.rgs+k);
	  *(data.ph+i)=*(bootdata.ph+k);
	}


	/* bootstrap model */

	for (i=0;i<((unsigned long)(data.nphotons*mode.overfactor));i++) {
	  k=(unsigned long)(data.nphotons*xmc_random());
	  *(model.beta+i)=*(bootdata.beta+k);
	  *(model.y+i)=*(bootdata.y+k);
	  *(model.rgs+i)=*(bootdata.rgs+k);
	  *(model.ph+i)=*(bootdata.ph+k);
	}
	model.nphotons=((unsigned long)(data.nphotons*mode.overfactor));
	
      cmval[tempd1]=cmfunc(params,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);
      if (tempd1>0) dcmval[tempd1-1]=fabs(cmval[tempd1]-cmval[tempd1-1]);
      }

      mode.bootstrap=0;

      sortfloat(c,cmval);
      sortfloat(c-1,dcmval);
fprintf(stderr,"---------------------------------------------------------------------\n");
fprintf(stderr,"Significance  CM value     dCM value\n");
fprintf(stderr,"---------------------------------------------------------------------\n");
      for (tempf1=0.1;tempf1<1.0;tempf1=tempf1+0.1) {
        fprintf(stderr,"%8f      %8f     %8f\n",tempf1,
		  cmval[(int)(c*tempf1)]+(cmval[(int)(c*tempf1)+1]-
					  cmval[(int)(c*tempf1)])*
		  (tempf1-((int)(c*tempf1))/((float)c))/
	       (((int)(c*tempf1)+1)/((float)c)-((int)(c*tempf1))/((float)c)),
		  dcmval[(int)((c-1)*tempf1)]+(dcmval[(int)((c-1)*tempf1)+1]-
					  dcmval[(int)((c-1)*tempf1)])*
		  (tempf1-((int)((c-1)*tempf1))/((float)(c-1)))/
	       (((int)((c-1)*tempf1)+1)/((float)(c-1))-((int)((c-1)*tempf1))/((float)(c-1))));
      }

fprintf(stderr,"---------------------------------------------------------------------\n");

      /* restoredata */
      for (i=0;i<data.nphotons;i++) {
	*(data.beta+i)=*(bootdata.beta+i);
	*(data.y+i)=*(bootdata.y+i);
	*(data.ph+i)=*(bootdata.ph+i);
	*(data.rgs+i)=*(bootdata.rgs+i);
      }   
      free(bootdata.beta);
      free(bootdata.y);
      free(bootdata.ph);
      free(bootdata.rgs);

      goto done;
    } //end BOOTSTRAP

/*GRID*/
    if (strstr("grid",tempptr1)!=NULL) {

      ng=0;
      while (1) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) break;
      c=atoi(tempptr1);
        if (c==0) { fprintf(stderr,"Currently can't grid this norm.\n"); 
        goto badcommand;} 

      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      minstp[ng]=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      maxstp[ng]=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (atoi(tempptr1)<0) logstp[ng]=1; else logstp[ng]=0;
      numstp[ng]=abs(atoi(tempptr1));
      
      if (c!=-1) {
	  g=0; h=0;
	  while (1) {
	    if (g==c-1) break;
	    if (mo.tied[g]==0) h++;
	    g++;
	  }
	  parstp[ng]=h;
      } else {
	  parstp[ng]=-1;
      }
      ng++;
      }

      if (ng==1 || ng==2) {
/*  	IDL_ExecuteStr("window,7,xsize=500,ysize=500,title='Confidence Region',ypos=20"); */
      }

      mode.output_mode=1*0+2*0+4*0+8*0+
       16*mode_event+32*mode_event+
       64*0+128*0+256*0;
      mode.iteration=0;
      mode.sim=0;
      mode.decon=0;
      totalsteps=numstp[0];
      ymin=LARGE; ybest=0; ysecondbest=0; ysecondmin=LARGE;
      if (ng>1) {
      for (ii=1;ii<ng;ii++) totalsteps*=numstp[ii];
      }
      for (ii=0;ii<totalsteps;ii++) {
	for (jj=0;jj<ng;jj++) {
	  tempd1=ii;
	  for (kk=0;kk<(ng-jj-1);kk++) {
	  tempd1=tempd1 / numstp[(ng-1)-kk];
	  }
  	  if (jj>0) tempd1=tempd1%numstp[jj];
	  if (logstp[jj]==0) {
	    if (parstp[jj]!=-1) {
	params[parstp[jj]]=minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)
	  /(numstp[jj]-1); 
	    } else {
	mo.fixratiovalue=minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)
	  /(numstp[jj]-1); 
	mo.fixratioto=1;
	mo.fixratiofrom=0;
	    }

	  } else {
	    if (parstp[jj]!=-1) {
	params[parstp[jj]]=pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1)));
	    } else {
	mo.fixratiovalue=pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1)));
	mo.fixratioto=1;
	mo.fixratiofrom=0;
	    }

	  }
	if (ng==2) {
	  if (jj==0) {
if (parstp[jj]!=-1) par1val[tempd1]=params[parstp[jj]]; else par1val[tempd1]=mo.fixratiovalue;
ia=tempd1;}
	  if (jj==1) {
if (parstp[jj]!=-1) par2val[tempd1]=params[parstp[jj]]; else par2val[tempd1]=mo.fixratiovalue; ib=tempd1;}
	}

	}
      tempcm=cmfunc(params,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);
      if (tempcm<=ymin) {
	ysecondbest=ybest; ysecondmin=ymin;
	ybest=ii; ymin=tempcm;}
      if (tempcm>ymin && tempcm<=ysecondmin) {
	ysecondbest=ii; ysecondmin=tempcm;
      }
      /*PLOT RESULTS */

      if (ng==1) {
	if (parstp[ii]!=-1) par1val[ii]=params[parstp[0]]; else par1val[ii]=mo.fixratiovalue;
	par2val[ii]=tempcm;

	if (ii>0) {
/*  	dim[0]=ii+1; */
/*     IDL_ExecuteStr("wset,7"); */
/*     IDL_ImportNamedArray("xx",1,dim,IDL_TYP_FLOAT,(UCHAR*)par1val, */
/*  			      free_callback,(void*)0); */
/*     IDL_ImportNamedArray("yy",1,dim,IDL_TYP_FLOAT,(UCHAR*)par2val, */
/*  			      free_callback,(void*)0); */
   tempmax=0;
   for (mm=0;mm<ii+1;mm++) {
     if (par2val[mm]<1e6 && par2val[mm]>tempmax) tempmax=par2val[mm];
   }
   for (mm=0;mm<ii+1;mm++) {
     if (par2val[mm]>1e6) {
/*     sprintf(tempstring,"yy(%d)=%f",mm,tempmax); */
/*     IDL_ExecuteStr(tempstring); */
     }
   }


   if (logstp[0]==0) {
   if (mode.chimode==0) {
/*     IDL_ExecuteStr("plot,xx,yy,xtitle='Parameter Value',ytitle='CM Value',yrange=[min(yy),max(yy)],/ystyle,xr=[min(xx),max(xx)],/xstyle"); */
   } else {
/*     IDL_ExecuteStr("plot,xx,yy,xtitle='Parameter Value',ytitle='!4V!3!U2!N',yrange=[min(yy),max(yy)],/ystyle,xr=[min(xx),max(xx)],/xstyle"); */
   }
   } else {
   if (mode.chimode==0) {
/*     IDL_ExecuteStr("plot,xx,yy,xtitle='Parameter Value',ytitle='CM Value',yrange=[min(yy),max(yy)],/ystyle,xr=[min(xx),max(xx)],/xstyle,/xlog"); */
   } else {
/*     IDL_ExecuteStr("plot,xx,yy,xtitle='Parameter Value',ytitle='!4V!3!U2!N',yrange=[min(yy),max(yy)],/ystyle,xr=[min(xx),max(xx)],/xstyle,/xlog"); */
   }
	
   }


	}

      }

      if (ng==2) {
	cmmatrix[ia][ib]=tempcm;
	
	if (ib==numstp[1]-1 && ia>0) {

/*  	dim[0]=ia+1; */
/*     IDL_ExecuteStr("wset,7"); */
/*     IDL_ImportNamedArray("xx",1,dim,IDL_TYP_FLOAT,(UCHAR*)par1val, */
/*  			      free_callback,(void*)0); */
/*  	dim[0]=numstp[1]; */
/*     IDL_ImportNamedArray("yy",1,dim,IDL_TYP_FLOAT,(UCHAR*)par2val, */
/*  			      free_callback,(void*)0); */
/*     sprintf(tempstring,"zz=fltarr(%d,%d)",ia+1,numstp[1]); */
/*     IDL_ExecuteStr(tempstring); */
   tempmax=0;
   for (mm=0;mm<ia+1;mm++) {
     for (nn=0;nn<numstp[1];nn++) {
       if (cmmatrix[mm][nn]>tempmax  &&
	   cmmatrix[mm][nn]<1e6) tempmax=cmmatrix[mm][nn];
     }
   }
   for (mm=0;mm<ia+1;mm++) {
     for (nn=0;nn<numstp[1];nn++) {
       if (cmmatrix[mm][nn]>1e6) {
/*     sprintf(tempstring,"zz(%d,%d)=%f",mm,nn,tempmax); */
/*     IDL_ExecuteStr(tempstring); */
       } else {
/*     sprintf(tempstring,"zz(%d,%d)=%f",mm,nn,cmmatrix[mm][nn]); */
/*     IDL_ExecuteStr(tempstring); */
       }
     }
   }
       
 /*    IDL_ExecuteStr("zz=zz-min(zz)"); */
/*     IDL_ExecuteStr("NC=29"); */
/*     IDL_ExecuteStr("CIC=65793"); */
/*     IDL_ExecuteStr("ll=findgen(NC)*(max(zz))/NC"); */
   if (logstp[0]==0 && logstp[1]==0) {
 /*    IDL_ExecuteStr("contour,zz,xx,yy,levels=ll,fill=1,c_color=CIC*fix(findgen(NC)*250./NC),/ystyle,/xstyle,c_label=[indgen(NC)+1],xtitle='Parameter 1',ytitle='Parameter 2',xr=[min(xx),max(xx)],yr=[min(yy),max(yy)]"); */
   }
   if (logstp[0]==1 && logstp[1]==0) {
 /*    IDL_ExecuteStr("contour,zz,xx,yy,levels=ll,fill=1,c_color=CIC*fix(findgen(NC)*250./NC),/ystyle,/xstyle,c_label=[indgen(NC)+1],xtitle='Parameter 1',ytitle='Parameter 2',xr=[min(xx),max(xx)],yr=[min(yy),max(yy)],/xlog"); */
   }
   if (logstp[0]==0 && logstp[1]==1) {
/*     IDL_ExecuteStr("contour,zz,xx,yy,levels=ll,fill=1,c_color=CIC*fix(findgen(NC)*250./NC),/ystyle,/xstyle,c_label=[indgen(NC)+1],xtitle='Parameter 1',ytitle='Parameter 2',xr=[min(xx),max(xx)],yr=[min(yy),max(yy)],/ylog"); */
   }
   if (logstp[0]==1 && logstp[1]==1) {
/*     IDL_ExecuteStr("contour,zz,xx,yy,levels=ll,fill=1,c_color=CIC*fix(findgen(NC)*250./NC),/ystyle,/xstyle,c_label=[indgen(NC)+1],xtitle='Parameter 1',ytitle='Parameter 2',xr=[min(xx),max(xx)],yr=[min(yy),max(yy)],/xlog,/ylog"); */
   }

/*     IDL_ExecuteStr("NC=10"); */
   if (mode.chimode==0) {
/*     IDL_ExecuteStr("ll=findgen(10)*0.01"); */
   } else {
 /*    IDL_ExecuteStr("ll=findgen(10)*0.1"); */
   }


   if (logstp[0]==0 && logstp[1]==0) {
/*     IDL_ExecuteStr("contour,zz,xx,yy,levels=ll,fill=0,c_color=CIC*fix(findgen(NC)*250./NC),/ystyle,/xstyle,c_label=[indgen(NC)+1],/overplot,xr=[min(xx),max(xx)],yr=[min(yy),max(yy)]"); */
   }
   if (logstp[0]==1 && logstp[1]==0) {
/*     IDL_ExecuteStr("contour,zz,xx,yy,levels=ll,fill=0,c_color=CIC*fix(findgen(NC)*250./NC),/ystyle,/xstyle,c_label=[indgen(NC)+1],/overplot,xr=[min(xx),max(xx)],yr=[min(yy),max(yy)],/xlog"); */
   }
   if (logstp[0]==0 && logstp[1]==1) {
/*     IDL_ExecuteStr("contour,zz,xx,yy,levels=ll,fill=0,c_color=CIC*fix(findgen(NC)*250./NC),/ystyle,/xstyle,c_label=[indgen(NC)+1],/overplot,xr=[min(xx),max(xx)],yr=[min(yy),max(yy)],/ylog"); */
   }
   if (logstp[0]==1 && logstp[1]==1) {
/*     IDL_ExecuteStr("contour,zz,xx,yy,levels=ll,fill=0,c_color=CIC*fix(findgen(NC)*250./NC),/ystyle,/xstyle,c_label=[indgen(NC)+1],/overplot,xr=[min(xx),max(xx)],yr=[min(yy),max(yy)],/xlog,/ylog"); */
   }


   

	}

      }
      /* PRINT RESULTS */
      for (jj=0;jj<ng;jj++) {
	if (parstp[jj]!=-1) fprintf(stderr,"%f ",params[parstp[jj]]); else fprintf(stderr,"%f ",mo.fixratiovalue);
      }
	fprintf(stderr,"%f \n",tempcm);
      
      }
fprintf(stderr,"----------------------------------------------------------------------\n");
      ii=ybest; 
      fprintf(stderr,"Minimum: ");
	for (jj=0;jj<ng;jj++) {
	  tempd1=ii;
	  for (kk=0;kk<(ng-jj-1);kk++) {
	  tempd1=tempd1 / numstp[(ng-1)-kk];
	  }
  	  if (jj>0) tempd1=tempd1%numstp[jj];
	  if (logstp[jj]==0) {

	if (parstp[jj]!=-1) params[parstp[jj]]=minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)
	  /(numstp[jj]-1); else mo.fixratiovalue=minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)/(numstp[jj]-1);

	  } else {
	if (parstp[jj]!=-1) params[parstp[jj]]=pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1))); else mo.fixratiovalue=pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1)));
	  }
	if (parstp[jj]!=-1) fprintf(stderr,"%f ",params[parstp[jj]]); else  fprintf(stderr,"%f ",mo.fixratiovalue);
	}
	ii=ysecondbest;
	for (jj=0;jj<ng;jj++) {
	  tempd1=ii;
	  for (kk=0;kk<(ng-jj-1);kk++) {
	  tempd1=tempd1 / numstp[(ng-1)-kk];
	  }
  	  if (jj>0) tempd1=tempd1%numstp[jj];
	  if (logstp[jj]==0) {
	    if (parstp[jj]!=-1) 
	stepp[parstp[jj]]=fabs((minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)
	  /(numstp[jj]-1))-params[parstp[jj]]);
	  } else {
	if (parstp[jj]!=-1) 
stepp[parstp[jj]]=fabs((pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1))))-params[parstp[jj]]);
	  }
	if (parstp[jj]!=-1) fprintf(stderr,"+/- %f ",stepp[parstp[jj]]); 
	}
	fprintf(stderr,"%f\n",ymin);
    make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
      goto done;
    }

/*MORPH*/
    if (strstr("morph",tempptr1)!=NULL) {

      ng=0;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) break;
      c=atoi(tempptr1);
        if (c==0) { fprintf(stderr,"Currently can't grid this norm.\n"); 
        goto badcommand;} 

      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      minstp[ng]=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      maxstp[ng]=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (atoi(tempptr1)<0) logstp[ng]=1; else logstp[ng]=0;
      numstp[ng]=abs(atoi(tempptr1));
      
      if (c!=-1) {
	  g=0; h=0;
	  while (1) {
	    if (g==c-1) break;
	    if (mo.tied[g]==0) h++;
	    g++;
	  }
	  parstp[ng]=h;
      } else {
	  parstp[ng]=-1;
      }
      ng++;
    

      mode.output_mode=1*0+2*0+4*0+8*0+
       16*mode_event+32*mode_event+
       64*0+128*0+256*0;
      mode.iteration=0;
      mode.sim=0;
      mode.decon=0;
      
      if (parstp[0]!=-1) params[parstp[0]]=minstp[0]; else {
	mo.fixratiovalue=minstp[0];
	mo.fixratioto=1;
	mo.fixratiofrom=0;
      }
      tempcm=cmfunc(params,nparams,stepp,&model,&data,&mc,&mo,&mode,&back,frozen);

      modela.beta=(int*)realloc(modela.beta,(mode.overfactor*data.nphotons)*sizeof(int));
      modela.y=(int*)realloc(modela.y,(mode.overfactor*data.nphotons)*sizeof(int));
      modela.ph=(int*)realloc(modela.ph,(mode.overfactor*data.nphotons)*sizeof(int));
      modela.rgs=(int*)realloc(modela.rgs,(mode.overfactor*data.nphotons)*sizeof(int));
      modela.c=(unsigned long*)realloc(modela.c,(mode.overfactor*data.nphotons)*sizeof(unsigned long));
      modela.wave=(float*)realloc(modela.wave,(mode.overfactor*data.nphotons)*sizeof(float));
      modela.azim=(float*)realloc(modela.azim,(mode.overfactor*data.nphotons)*sizeof(float));
      modela.xdsp=(float*)realloc(modela.xdsp,(mode.overfactor*data.nphotons)*sizeof(float));
      modela.nphotons=0;
      
      if (parstp[0]!=-1) params[parstp[0]]=maxstp[0]; else {
	mo.fixratiovalue=maxstp[0];
	mo.fixratioto=1;
	mo.fixratiofrom=0;
      }
      tempcm=cmfunc(params,nparams,stepp,&modela,&data,&mc,&mo,&mode,&back,frozen);

modelb.beta=(int*)realloc(modelb.beta,(mode.overfactor*data.nphotons)*sizeof(int));
modelb.y=(int*)realloc(modelb.y,(mode.overfactor*data.nphotons)*sizeof(int));
modelb.ph=(int*)realloc(modelb.ph,(mode.overfactor*data.nphotons)*sizeof(int));
modelb.rgs=(int*)realloc(modelb.rgs,(mode.overfactor*data.nphotons)*sizeof(int));
modelb.c=(unsigned long*)realloc(modelb.c,(mode.overfactor*data.nphotons)*sizeof(unsigned long));
modelb.wave=(float*)realloc(modelb.wave,(mode.overfactor*data.nphotons)*sizeof(float));
modelb.azim=(float*)realloc(modelb.azim,(mode.overfactor*data.nphotons)*sizeof(float));
modelb.xdsp=(float*)realloc(modelb.xdsp,(mode.overfactor*data.nphotons)*sizeof(float));
modelb.nphotons=model.nphotons;

      totalsteps=numstp[0];
      ymin=LARGE; ybest=0; ysecondbest=0; ysecondmin=LARGE;
      if (ng>1) {
      for (ii=1;ii<ng;ii++) totalsteps*=numstp[ii];
      }
      for (ii=0;ii<totalsteps;ii++) {
	for (jj=0;jj<ng;jj++) {
	  tempd1=ii;
	  for (kk=0;kk<(ng-jj-1);kk++) {
	  tempd1=tempd1 / numstp[(ng-1)-kk];
	  }
  	  if (jj>0) tempd1=tempd1%numstp[jj];
	  if (logstp[jj]==0) {
	    if (parstp[jj]!=-1) {
	params[parstp[jj]]=minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)
	  /(numstp[jj]-1); 
	    } else {
	mo.fixratiovalue=minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)
	  /(numstp[jj]-1); 
	mo.fixratioto=1;
	mo.fixratiofrom=0;
	    }

	  } else {
	    if (parstp[jj]!=-1) {
	params[parstp[jj]]=pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1)));
	    } else {
	mo.fixratiovalue=pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1)));
	mo.fixratioto=1;
	mo.fixratiofrom=0;
	    }

	  }
	if (ng==2) {
	  if (jj==0) {
if (parstp[jj]!=-1) par1val[tempd1]=params[parstp[jj]]; else par1val[tempd1]=mo.fixratiovalue;
ia=tempd1;}
	  if (jj==1) {
if (parstp[jj]!=-1) par2val[tempd1]=params[parstp[jj]]; else par2val[tempd1]=mo.fixratiovalue; ib=tempd1;}
	}

	}
      

	/* VERY FAST SIMULATION */
	if (parstp[0]!=-1)
	  frac=(params[parstp[0]]-minstp[0])/(maxstp[0]-minstp[0]);
	else
	  frac=(mo.fixratiovalue/(1+mo.fixratiovalue)-minstp[0]/(1+minstp[0]))/(maxstp[0]/(1+maxstp[0])-minstp[0]/(1+minstp[0]));

      for (mmm=0;mmm<model.nphotons;mmm++) {
	pick=(unsigned long)(xmc_random()*(model.nphotons));
	if (xmc_random() > frac) {
	  *(modelb.rgs+mmm)=*(model.rgs+mmm);
	  *(modelb.beta+mmm)=*(model.beta+mmm);
	  *(modelb.y+mmm)=*(model.y+mmm);
	  *(modelb.ph+mmm)=*(model.ph+mmm);
	  *(modelb.wave+mmm)=*(model.wave+mmm);
	  *(modelb.azim+mmm)=*(model.azim+mmm);
	  *(modelb.xdsp+mmm)=*(model.xdsp+mmm);
	} else {
	  *(modelb.rgs+mmm)=*(modela.rgs+mmm);
	  *(modelb.beta+mmm)=*(modela.beta+mmm);
	  *(modelb.y+mmm)=*(modela.y+mmm);
	  *(modelb.ph+mmm)=*(modela.ph+mmm);
	  *(modelb.wave+mmm)=*(modela.wave+mmm);
	  *(modelb.azim+mmm)=*(modela.azim+mmm);
	  *(modelb.xdsp+mmm)=*(modela.xdsp+mmm);
	}

      }
 if (mode.chimode==0 || mode.chimode==2) {
 tempcm=0; nb=0;
 for (i=0;i<13;i++) {
   if (((mode.bit >> i) & 0x0001)==1) {
   nb++;
/* COMBINE BITS*/
  for (jjjj=0;jjjj<modelb.nphotons;jjjj++) 
  *(modelb.c+jjjj)=combine(*(modelb.beta+jjjj),*(modelb.y+jjjj),*(modelb.ph+jjjj),*(modelb.rgs+jjjj)-1,i);
  for (jjjj=0;jjjj<data.nphotons;jjjj++) 
  *(data.c+jjjj)=combine(*(data.beta+jjjj),*(data.y+jjjj),*(data.ph+jjjj),
*(data.rgs+jjjj)-1,i);
/* SORT */
  if (data.nphotons>1) sort(data.nphotons,data.c);
 if (modelb.nphotons>1) sort(modelb.nphotons,modelb.c);
/* KS/TEMPCM TEST*/
  kstest(modelb.nphotons,modelb.c,
	 data.nphotons,data.c,
	 &kstemp,&cmtemp,&kssig,&cmsig,NULL);
  tempcm+=cmtemp;
   }
 }
 tempcm/=(float)nb;
 }

  plot_model(&mo,&modelb,&mode,&mc);
     tempf1=0.5*(mc.phicutlow+mc.phicuthigh);
     tempf2=0.5*(mc.psicutlow+mc.psicuthigh);
     tempf3=0.1;
     tempd1=0;
     tempd2=1;
     tempd3=1;
/*      extract(&data,&modelb,&mc,&mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode.print,&tempd2,&tempd3,&modelb.nphotons); */
     histwx(&data,&modelb,&mode,&mc,&tempd2,&tempd3);
    if (mode.chimode==1 || mode.chimode==3) {
    tempcm=mode.chi;
    }
    if (mode.chimode==2) {
    tempcm=tempcm*mode.chi;
    }

  
  win=0;
  fprintf(stderr, "plotting data3 %lu \n", data.nphotons);
  write_anim(&data,&win,&(mode.print),&mc,&mode);
  win=1;
  fprintf(stderr, "plotting modelb %lu \n", modelb.nphotons);
  write_anim(&modelb,&win,&(mode.print),&mc,&mode);
  /* end fast sim */


      if (tempcm<=ymin) {
	ysecondbest=ybest; ysecondmin=ymin;
	ybest=ii; ymin=tempcm;}
      if (tempcm>ymin && tempcm<=ysecondmin) {
	ysecondbest=ii; ysecondmin=tempcm;
      }
 
      
   
      /* PRINT RESULTS */
      for (jj=0;jj<ng;jj++) {
	if (parstp[jj]!=-1) fprintf(stderr,"%f ",params[parstp[jj]]); else fprintf(stderr,"%f ",mo.fixratiovalue);
      }
	fprintf(stderr,"%f \n",tempcm);
      
    }
fprintf(stderr,"----------------------------------------------------------------------\n");
      ii=ybest; 
      fprintf(stderr,"Minimum: ");
	for (jj=0;jj<ng;jj++) {
	  tempd1=ii;
	  for (kk=0;kk<(ng-jj-1);kk++) {
	  tempd1=tempd1 / numstp[(ng-1)-kk];
	  }
  	  if (jj>0) tempd1=tempd1%numstp[jj];
	  if (logstp[jj]==0) {

	if (parstp[jj]!=-1) params[parstp[jj]]=minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)
	  /(numstp[jj]-1); else mo.fixratiovalue=minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)/(numstp[jj]-1);

	  } else {
	if (parstp[jj]!=-1) params[parstp[jj]]=pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1))); else mo.fixratiovalue=pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1)));
	  }
	if (parstp[jj]!=-1) fprintf(stderr,"%f ",params[parstp[jj]]); else  fprintf(stderr,"%f ",mo.fixratiovalue);
	}
	ii=ysecondbest;
	for (jj=0;jj<ng;jj++) {
	  tempd1=ii;
	  for (kk=0;kk<(ng-jj-1);kk++) {
	  tempd1=tempd1 / numstp[(ng-1)-kk];
	  }
  	  if (jj>0) tempd1=tempd1%numstp[jj];
	  if (logstp[jj]==0) {
	    if (parstp[jj]!=-1) 
	stepp[parstp[jj]]=fabs((minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)
	  /(numstp[jj]-1))-params[parstp[jj]]); else mo.fixratiovalue=fabs((minstp[jj]+(maxstp[jj]-minstp[jj])*((float)tempd1)
	  /(numstp[jj]-1))-params[parstp[jj]]);

	  } else {
	if (parstp[jj]!=-1) 
stepp[parstp[jj]]=fabs((pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1))))-params[parstp[jj]]); else mo.fixratiovalue=fabs((pow(10.,(log10(minstp[jj])+(log10(maxstp[jj])-log10(minstp[jj]))*((float)tempd1)
	  /(numstp[jj]-1))))-params[parstp[jj]]);
	  }
	if (parstp[jj]!=-1) fprintf(stderr,"+/- %f ",stepp[parstp[jj]]); else fprintf(stderr,"+/- %f ",mo.fixratiovalue);
	}
	fprintf(stderr,"%f\n",ymin);
        make_model(params,nparams,stepp,&mo,&mode,&data,&back,&mc);
        goto done;
    }
    
    /* MODEL NAMES */
    if (strstr("modelnames",tempptr1)!=NULL) {
      for (c=0;c<nxspec;c++) {
       fprintf(stderr,"<%s:%s>\n",mo.xs[c].name1,mo.xs[c].name2);
      }
      goto done;
    }

    /* PSI CUT*/
    if (strstr("psicut",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      mc.psicutlow=atof(tempptr1)*ARCSEC;
      mc.cuty=1;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      mc.psicuthigh=atof(tempptr1)*ARCSEC;
      mc.cuty=1;

      if (mode.instrument==0) {
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rphicutlow[0]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rpsicutlow[0]=-asin(-y_prime);
        
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rphicutlow[1]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rpsicutlow[1]=-asin(-y_prime);
        
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        
        mc.rphicuthigh[0]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rpsicuthigh[0]=-asin(-y_prime);
        
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rphicuthigh[1]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rpsicuthigh[1]=-asin(-y_prime);

      } else if (mode.instrument==1) { 
        mc.rphicutlow[0]=mc.phicutlow;
        mc.rpsicutlow[0]=mc.psicutlow;
        mc.rphicuthigh[0]=mc.phicuthigh;
        mc.rpsicuthigh[0]=mc.psicuthigh;
        
      } else if (mode.instrument==3) {
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rphicutlow[0]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rpsicutlow[0]=-asin(-y_prime);
        
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rphicutlow[1]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rpsicutlow[1]=-asin(-y_prime);
        
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rphicutlow[2]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rpsicutlow[2]=-asin(-y_prime);
        
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rphicuthigh[0]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rpsicuthigh[0]=-asin(-y_prime);
        
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rphicuthigh[1]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rpsicuthigh[1]=-asin(-y_prime);
        
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rphicuthigh[2]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rpsicuthigh[2]=-asin(-y_prime);
      }
      goto done;
    }

    /* PHI CUT*/
    if (strstr("phicut",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      mc.phicutlow=atof(tempptr1)*ARCSEC;
      mc.cutb=1;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      mc.phicuthigh=atof(tempptr1)*ARCSEC;
      mc.cutb=1;

      if (mode.instrument==0) {
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rphicutlow[0]=atan(-z_prime/(-x_prime));
     
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rpsicutlow[0]=-asin(-y_prime);
     
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rphicutlow[1]=atan(-z_prime/(-x_prime));
     
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rpsicutlow[1]=-asin(-y_prime);
     
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rphicuthigh[0]=atan(-z_prime/(-x_prime));
     
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rpsicuthigh[0]=-asin(-y_prime);
     
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rphicuthigh[1]=atan(-z_prime/(-x_prime));
     
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rpsicuthigh[1]=-asin(-y_prime);

      } else if (mode.instrument==1) {
        mc.rphicutlow[0]=mc.phicutlow;
        mc.rpsicutlow[0]=mc.psicutlow;
        mc.rphicuthigh[0]=mc.phicuthigh;
        mc.rpsicuthigh[0]=mc.psicuthigh;
  
      } else if (mode.instrument==3) {
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rphicutlow[0]=atan(-z_prime/(-x_prime));
  
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rpsicutlow[0]=-asin(-y_prime);
  
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rphicutlow[1]=atan(-z_prime/(-x_prime));
   
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rpsicutlow[1]=-asin(-y_prime);
  
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rphicutlow[2]=atan(-z_prime/(-x_prime));
   
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rpsicutlow[2]=-asin(-y_prime);
  
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rphicuthigh[0]=atan(-z_prime/(-x_prime));
  
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rpsicuthigh[0]=-asin(-y_prime);
  
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rphicuthigh[1]=atan(-z_prime/(-x_prime));
   
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rpsicuthigh[1]=-asin(-y_prime);
  
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rphicuthigh[2]=atan(-z_prime/(-x_prime));
   
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rpsicuthigh[2]=-asin(-y_prime);
      }
      goto done;
    }


    /* ANTI PSI CUT*/
    if (strstr("apsicut",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      mc.psicutlow=atof(tempptr1)*ARCSEC;
      mc.cuty=1;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      mc.psicuthigh=atof(tempptr1)*ARCSEC;
      mc.cuty=1;
      mc.acuty=1;

      if (mode.instrument==0) {
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rphicutlow[0]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rpsicutlow[0]=-asin(-y_prime);
        
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rphicutlow[1]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rpsicutlow[1]=-asin(-y_prime);
        
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        
        mc.rphicuthigh[0]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
        y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
        z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
        mc.rpsicuthigh[0]=-asin(-y_prime);
        
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rphicuthigh[1]=atan(-z_prime/(-x_prime));
        
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
        y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
        z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
        mc.rpsicuthigh[1]=-asin(-y_prime);
      } else if (mode.instrument==1) {
        mc.rphicutlow[0]=mc.phicutlow;
        mc.rpsicutlow[0]=mc.psicutlow;
        mc.rphicuthigh[0]=mc.phicuthigh;
        mc.rpsicuthigh[0]=mc.psicuthigh;

      } else if (mode.instrument==3) {
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rphicutlow[0]=atan(-z_prime/(-x_prime));
  
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rpsicutlow[0]=-asin(-y_prime);
  
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rphicutlow[1]=atan(-z_prime/(-x_prime));
   
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rpsicutlow[1]=-asin(-y_prime);
  
        x=-cos(-mc.phicutlow);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicutlow);
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rphicutlow[2]=atan(-z_prime/(-x_prime));
   
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicutlow);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rpsicutlow[2]=-asin(-y_prime);
  
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rphicuthigh[0]=atan(-z_prime/(-x_prime));
  
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
        y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
        z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
        mc.rpsicuthigh[0]=-asin(-y_prime);
  
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rphicuthigh[1]=atan(-z_prime/(-x_prime));
   
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
        y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
        z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
        mc.rpsicuthigh[1]=-asin(-y_prime);
  
        x=-cos(-mc.phicuthigh);
        y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
        z=-sin(-mc.phicuthigh);
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rphicuthigh[2]=atan(-z_prime/(-x_prime));
   
        x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
        y=-sin(mc.psicuthigh);
        z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
        x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
        y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
        z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
        mc.rpsicuthigh[2]=-asin(-y_prime);
      }
      goto done;
    }

    /* ANTI PHI CUT*/
    if (strstr("aphicut",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	mc.phicutlow=atof(tempptr1)*ARCSEC;
	mc.cutb=1;
      tempptr1=strtok(NULL," ");
       if (tempptr1==NULL) goto badcommand;
	mc.phicuthigh=atof(tempptr1)*ARCSEC;
	mc.cutb=1;
	mc.acutb=1;

	if (mode.instrument==0) {
      x=-cos(-mc.phicutlow);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicutlow);
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
      mc.arphicutlow[0]=atan(-z_prime/(-x_prime));

      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicutlow);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
      mc.arpsicutlow[0]=-asin(-y_prime);

      x=-cos(-mc.phicutlow);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicutlow);
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
      mc.arphicutlow[1]=atan(-z_prime/(-x_prime));
 
      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicutlow);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
      mc.arpsicutlow[1]=-asin(-y_prime);

      x=-cos(-mc.phicuthigh);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicuthigh);
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
      mc.arphicuthigh[0]=atan(-z_prime/(-x_prime));

      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicuthigh);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
      mc.arpsicuthigh[0]=-asin(-y_prime);

      x=-cos(-mc.phicuthigh);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicuthigh);
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
      mc.arphicuthigh[1]=atan(-z_prime/(-x_prime));
 
      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicuthigh);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
      mc.arpsicuthigh[1]=-asin(-y_prime);
     
       } else if (mode.instrument==1) {
        mc.rphicutlow[0]=mc.phicutlow;
        mc.rpsicutlow[0]=mc.psicutlow;
        mc.rphicuthigh[0]=mc.phicuthigh;
        mc.rpsicuthigh[0]=mc.psicuthigh;
   
	} else if (mode.instrument==3) {
     x=-cos(-mc.phicutlow);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicutlow);
      x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
      y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
      z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
      mc.arphicutlow[0]=atan(-z_prime/(-x_prime));

      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicutlow);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
      y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
      z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
      mc.arpsicutlow[0]=-asin(-y_prime);

      x=-cos(-mc.phicutlow);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicutlow);
      x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
      y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
      z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
      mc.arphicutlow[1]=atan(-z_prime/(-x_prime));
 
      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicutlow);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
      y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
      z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
      mc.arpsicutlow[1]=-asin(-y_prime);

      x=-cos(-mc.phicutlow);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicutlow);
      x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
      y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
      z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
      mc.arphicutlow[2]=atan(-z_prime/(-x_prime));
 
      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicutlow);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
      y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
      z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
      mc.arpsicutlow[2]=-asin(-y_prime);

      x=-cos(-mc.phicuthigh);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicuthigh);
      x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
      y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
      z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
      mc.arphicuthigh[0]=atan(-z_prime/(-x_prime));

      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicuthigh);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=MOS1_M11*x+MOS1_M21*y+MOS1_M31*z;
      y_prime=MOS1_M12*x+MOS1_M22*y+MOS1_M32*z;
      z_prime=MOS1_M13*x+MOS1_M23*y+MOS1_M33*z;
      mc.arpsicuthigh[0]=-asin(-y_prime);

      x=-cos(-mc.phicuthigh);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicuthigh);
      x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
      y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
      z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
      mc.arphicuthigh[1]=atan(-z_prime/(-x_prime));
 
      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicuthigh);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=MOS2_M11*x+MOS2_M21*y+MOS2_M31*z;
      y_prime=MOS2_M12*x+MOS2_M22*y+MOS2_M32*z;
      z_prime=MOS2_M13*x+MOS2_M23*y+MOS2_M33*z;
      mc.arpsicuthigh[1]=-asin(-y_prime);

      x=-cos(-mc.phicuthigh);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicuthigh);
      x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
      y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
      z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
      mc.arphicuthigh[2]=atan(-z_prime/(-x_prime));
 
      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicuthigh);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=PN_M11*x+PN_M21*y+PN_M31*z;
      y_prime=PN_M12*x+PN_M22*y+PN_M32*z;
      z_prime=PN_M13*x+PN_M23*y+PN_M33*z;
      mc.arpsicuthigh[2]=-asin(-y_prime);



	}

	goto done;



    }


    /* ECUT */
    if (strstr("ecut",tempptr1)!=NULL) {

      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	mc.energycutlow=atof(tempptr1);
	if (mode.instrument==0) mc.cutb=1;
	mc.cutp=1;

      tempptr1=strtok(NULL," ");
     if (tempptr1==NULL) goto badcommand;
	mc.energycuthigh=atof(tempptr1);
	if (mode.instrument==0) mc.cutb=1; 
	mc.cutp=1;


	/* pn */
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto nopn;
	mc.energycutlow_pn=atof(tempptr1);
	mc.cutp_pn=1;

      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	mc.energycuthigh_pn=atof(tempptr1);
	mc.cutp_pn=1;

    nopn:;
	goto done;
    }

    /* WAVECUT */
    if (strstr("wcut",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	mc.wavecutlow=atof(tempptr1);
	mc.cutb=1; mc.cutp=1;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	mc.wavecuthigh=atof(tempptr1);
	mc.cutb=1; mc.cutp=1;
	goto done;
    }

    /* CCD4 */
    if (strstr("ccd4",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      mo.noccd=atoi(tempptr1);
      goto done;
    }

    /* REMOVE EXPOSURE */
    if (strstr("removeexposure",tempptr1)!=NULL) {
      if (mode.instrument==1) {
        for (i=0;i<(unsigned long)mc.nbeta;i++) {
          for (k=0;k<(unsigned long)mc.nxdsp;k++) {
        *(mc.expo[0]+i+mc.nbeta*k)=1.0;
          }
        }
        mc.timergs[0]=0.;
        mc.maxtime=0;
        mo.time=0;
      } else {
        for (i=0;i<(unsigned long)mc.nbeta;i++) {
          for (k=0;k<(unsigned long)mc.nxdsp;k++) {
        *(mc.expo[0]+i+mc.nbeta*k)=1.0;
        *(mc.expo[1]+i+mc.nbeta*k)=1.0;
          }
        }
        mc.timergs[0]=0.;
        mc.timergs[1]=0.;
        mc.maxtime=0;
        mo.time=0;
      }
      goto done;
    }

    if (strstr("writedata",tempptr1)!=NULL) {
      write_photons("photons_data.dat",&data,&mc);
      goto done;
    }
    if (strstr("writemodel",tempptr1)!=NULL) {
      write_photons("photons_model.dat",&model,&mc);
      goto done;
    }

    /* REMOVE DATA */
    if (strstr("removedata",tempptr1)!=NULL) {
      data.nphotons=0; 
      goto done;
    }

    /* REMOVE BACKGROUND */
    if (strstr("removebackground",tempptr1)!=NULL) {
            back.nphotons=0; 
      goto done;
    }
    

/*SET MODE*/
    if (strstr("set",tempptr1)!=NULL) {
      
      fprintf(stderr,"Output event files(%d): ",(int)mode_event);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) mode_event=atol(tempptr2);

      fprintf(stderr,"Use boresight(%d): ",mc.boresight);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) mc.boresight=atol(tempptr2);
      
      fprintf(stderr,"Verbose mode(%d): ",(int)mode_verb);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) mode_verb=atol(tempptr2);
                  
      fprintf(stderr,"Error over-constrain factor(%d): ",errfac);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) errfac=atoi(tempptr2);
      
      fprintf(stderr,"dStat(%f): ",dW);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) dW=atof(tempptr2);

      fprintf(stderr,"dStat/Stat(%f): ",FF);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) FF=atof(tempptr2);

      fprintf(stderr,"Print mode(%d): ",mode.print);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) mode.print=atof(tempptr2);

      fprintf(stderr,"No Background Deconvolution(%d): ",nobackgrounddecon);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) nobackgrounddecon=atoi(tempptr2);
 
      fprintf(stderr,"Bit Orderings(%d): ",mode.bit);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) mode.bit=atoi(tempptr2);

      fprintf(stderr,"Both RGS=0/RGS1=1/RGS2=2(%d): ",rgsmode);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) rgsmode=atoi(tempptr2);
      if (rgsmode==0) {mo.rgsmul=2.0; mc.rgsfraction=0.5;}
      if (rgsmode==1) {mo.rgsmul=1.0; mc.rgsfraction=1.0;}
      if (rgsmode==2) {mo.rgsmul=1.0; mc.rgsfraction=0.0;}

      fprintf(stderr,"Lower wavelength cut(%f): ",mc.wavecutlow);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.wavecutlow=atof(tempptr2);
	mc.cutb=1; mc.cutp=1;
      }

      fprintf(stderr,"Upper wavelength cut(%f): ",mc.wavecuthigh);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.wavecuthigh=atof(tempptr2);
	mc.cutb=1; mc.cutp=1;
      }

      fprintf(stderr,"Lower energy cut(%f): ",mc.energycutlow);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.energycutlow=atof(tempptr2);
	mc.cutb=1; mc.cutp=1;
      }

      fprintf(stderr,"Upper energy cut(%f): ",mc.energycuthigh);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.energycuthigh=atof(tempptr2);
	mc.cutb=1; mc.cutp=1;
      }

      fprintf(stderr,"Lower phi cut(%f): ",mc.phicutlow/ARCSEC);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.phicutlow=atof(tempptr2)*ARCSEC;
	mc.cutb=1;
      }

      fprintf(stderr,"Upper phi cut(%f): ",mc.phicuthigh/ARCSEC);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.phicuthigh=atof(tempptr2)*ARCSEC;
	mc.cutb=1;
      }

      fprintf(stderr,"Lower psi cut(%f): ",mc.psicutlow/ARCSEC);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.psicutlow=atof(tempptr2)*ARCSEC;
	mc.cuty=1;
      }

      fprintf(stderr,"Upper psi cut(%f): ",mc.psicuthigh/ARCSEC);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.psicuthigh=atof(tempptr2)*ARCSEC;
	mc.cuty=1;
      }

      fprintf(stderr,"First order banana cut(%f): ",mc.bananawidth);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.bananawidth=atof(tempptr2);
	if (mc.bananawidth!=0) mc.cutban=1; else mc.cutban=0;
      }

      fprintf(stderr,"First order(%d): ",mc.firstorder);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.firstorder=atoi(tempptr2);
      }

      fprintf(stderr,"Second order(%d): ",mc.secondorder);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.secondorder=atoi(tempptr2);
      }

      fprintf(stderr,"No CCD 4 on RGS 2(%d): ",mo.noccd);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) mo.noccd=atoi(tempptr2);
 
      fprintf(stderr,"GTI Fraction(%f): ",mo.gtifrac);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mo.gtifrac=atof(tempptr2);
      }

      fprintf(stderr,"Over Simulate Factor(%f): ",mode.overfactor);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mode.overfactor=atof(tempptr2);
      }

      fprintf(stderr,"Over Simulate Factor Increase(%f): ",mode.overfactorincrease);
       tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mode.overfactorincrease=atof(tempptr2);
      }

      fprintf(stderr,"Anneal Initial Temperature(%f): ",mode.annealinitt);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mode.annealinitt=atof(tempptr2);
      }
      fprintf(stderr,"Anneal Final Temperature(%f): ",mode.annealmint);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mode.annealmint=atof(tempptr2);
      }
      fprintf(stderr,"Anneal Power(%f): ",mode.annealpower);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mode.annealpower=atof(tempptr2);
      }

      fprintf(stderr,"Old X-dispersion(%d): ",mc.oldxdsp);
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	mc.oldxdsp=atoi(tempptr2);
      }

      fprintf(stderr,"Scattering Type(0=both/1=SA/2=LA): ");
        tempptr2=readline(""); 
      if (XMC_LINE_HAS_TEXT(tempptr2)) {
	if (atoi(tempptr2)==0) {
	  mc.largefraction[0]=mc.laea[0]/(mc.laea[0]+mc.saea[0]);
	  mc.largefraction[1]=mc.laea[1]/(mc.laea[1]+mc.saea[1]);
	  mc.ea[0]=(mc.saea[0]+mc.laea[0])*mc.phea[0];
	  mc.ea[1]=(mc.saea[1]+mc.laea[1])*mc.phea[1];
	  if (mc.ea[0]>mc.ea[1]) {
	    mc.maxea=mc.ea[0];
	    mc.smallrgs=2;
	    mc.smallrgsfactor=mc.ea[1]/mc.ea[0];
	  } else {
	    mc.maxea=mc.ea[1];
	    mc.smallrgs=1;
	    mc.smallrgsfactor=mc.ea[0]/mc.ea[1];    
	  }
	}
	if (atoi(tempptr2)==1) {
	  mc.largefraction[0]=0.;
	  mc.largefraction[1]=0.;
	  mc.ea[0]=(mc.saea[0])*mc.phea[0];
	  mc.ea[1]=(mc.saea[1])*mc.phea[1];
	  if (mc.ea[0]>mc.ea[1]) {
	    mc.maxea=mc.ea[0];
	    mc.smallrgs=2;
	    mc.smallrgsfactor=mc.ea[1]/mc.ea[0];
	  } else {
	    mc.maxea=mc.ea[1];
	    mc.smallrgs=1;
	    mc.smallrgsfactor=mc.ea[0]/mc.ea[1];    
	  }
	}
	if (atoi(tempptr2)==2) {
	  mc.largefraction[0]=1.;
	  mc.largefraction[1]=1.;
	  mc.ea[0]=(mc.laea[0])*mc.phea[0];
	  mc.ea[1]=(mc.laea[1])*mc.phea[1];
	  if (mc.ea[0]>mc.ea[1]) {
	    mc.maxea=mc.ea[0];
	    mc.smallrgs=2;
	    mc.smallrgsfactor=mc.ea[1]/mc.ea[0];
	  } else {
	    mc.maxea=mc.ea[1];
	    mc.smallrgs=1;
	    mc.smallrgsfactor=mc.ea[0]/mc.ea[1];    
	  }
	}



model.beta=(int*)realloc(model.beta,((data.nphotons*mode.overfactor))*sizeof(int));
model.y=(int*)realloc(model.y,((data.nphotons*mode.overfactor))*sizeof(int));
model.ph=(int*)realloc(model.ph,((data.nphotons*mode.overfactor))*sizeof(int));
model.rgs=(int*)realloc(model.rgs,((data.nphotons*mode.overfactor))*sizeof(int));
model.c=(unsigned long*)realloc(model.c,((data.nphotons*mode.overfactor))*sizeof(unsigned long));
model.wave=(float*)realloc(model.wave,((data.nphotons*mode.overfactor))*sizeof(float));
model.azim=(float*)realloc(model.azim,((data.nphotons*mode.overfactor))*sizeof(float));
model.xdsp=(float*)realloc(model.xdsp,(data.nphotons*mode.overfactor)*sizeof(float));
model.recalculate=(int*)realloc(model.recalculate,(data.nphotons*mode.overfactor)*sizeof(int));
// fprintf(stderr, "recalculate 8 %i \n",data.nphotons*mode.overfactor );
model.binned_a=(int*)realloc(model.binned_a,((data.nphotons*mode.overfactor))*sizeof(int));	 
model.binned_b=(int*)realloc(model.binned_b,((data.nphotons*mode.overfactor))*sizeof(int));	 
model.binned_c=(long*)realloc(model.binned_c,((data.nphotons*mode.overfactor))*sizeof(long));	 
mo.pho.lambda=(float*)realloc(mo.pho.lambda,((data.nphotons*mode.overfactor))*sizeof(float)); 
mo.pho.phi=(float*)realloc(mo.pho.phi,((data.nphotons*mode.overfactor))*sizeof(float)); 
mo.pho.psi=(float*)realloc(mo.pho.psi,((data.nphotons*mode.overfactor))*sizeof(float)); 
mo.pho.sc=(int*)realloc(mo.pho.sc,((data.nphotons*mode.overfactor))*sizeof(int)); 
      }


      x=-cos(-mc.phicutlow);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicutlow);
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
      mc.rphicutlow[0]=atan(-z_prime/(-x_prime));

      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicutlow);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
      mc.rpsicutlow[0]=-asin(-y_prime);

      x=-cos(-mc.phicutlow);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicutlow);
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
      mc.rphicutlow[1]=atan(-z_prime/(-x_prime));
 
      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicutlow);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
      mc.rpsicutlow[1]=-asin(-y_prime);

      x=-cos(-mc.phicuthigh);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicuthigh);
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
      mc.rphicuthigh[0]=atan(-z_prime/(-x_prime));

      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicuthigh);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
      mc.rpsicuthigh[0]=-asin(-y_prime);

      x=-cos(-mc.phicuthigh);
      y=-sin(0.5*(mc.psicutlow+mc.psicuthigh));
      z=-sin(-mc.phicuthigh);
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
      mc.rphicuthigh[1]=atan(-z_prime/(-x_prime));
 
      x=-cos(-0.5*(mc.phicutlow+mc.phicuthigh));
      y=-sin(mc.psicuthigh);
      z=-sin(-0.5*(mc.phicutlow+mc.phicuthigh));
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
      mc.rpsicuthigh[1]=-asin(-y_prime);


      goto done;
    }


    /* RGSSET */
    if (strstr("rgsset",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) rgsmode=atoi(tempptr1);
      if (rgsmode==0) {mo.rgsmul=2.0; mc.rgsfraction=0.5;}
      if (rgsmode==1) {mo.rgsmul=1.0; mc.rgsfraction=1.0;}
      if (rgsmode==2) {mo.rgsmul=1.0; mc.rgsfraction=0.0;}
      goto done;
    }


    /* Background set */
    if (strstr("backgroundset",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) mode.backgroundset=atoi(tempptr1);
      goto done;
    }

    
    if (strstr("switchstat",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) mode.switchstat=atoi(tempptr1);
      goto done;
    }

    /* free the normalization */
    if (strstr("freenorm",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) mode.freenorm=atoi(tempptr1);
      goto done;
    }

    if (strstr("normvalue",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) mode.freenormvalue=atof(tempptr1);
      goto done;
    }

    if (strstr("normstep",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) mode.freenormstep=atof(tempptr1);
      goto done;
    }

    /* dphi */
    if (strstr("dphi",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) mode.dphi=atof(tempptr1);
      goto done;
    }

    /* dpsi */
    if (strstr("dpsi",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) mode.dpsi=atof(tempptr1);
      goto done;
    }

    /* drot */
    if (strstr("drot",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
        mode.drot=atof(tempptr1);
        mode.cosdrot=cos(mode.drot);
        mode.sindrot=sin(mode.drot);
      }
      goto done;
    }

    /* PLOT RANGE */
    if (strstr("plotrange",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      mode.prlow=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      mode.prhigh=atof(tempptr1);
      goto done;
    }

    /* GTI */
    if (strstr("gti",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mo.gtifrac=atof(tempptr1);
      }
      goto done;
    }

    /* WRITE FRACTION OF PHOTONS/BACKGROUND */
    if (strstr("writefraction",tempptr1)!=NULL) {
        unsigned long il,jl,kl; FILE *pbp;
	char tempstring[4096];
  xmc_output_path(tempstring,"fraction.dat");
  pbp=fopen(tempstring,"w");

  jl=0;
  kl=0;
  for (il=0;il<model.nphotons;il++) {
    if (*(mo.pho.lambda+il) < 0) kl++; else jl++;
  }
  fprintf(pbp,"%ld\n",jl);
  fprintf(pbp,"%ld\n",kl);
  fclose(pbp);


      goto done;
    }

    /* OVERSIMULATE */
    if (strstr("oversimulate",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mode.overfactor=atof(tempptr1);
model.beta=(int*)realloc(model.beta,((data.nphotons*mode.overfactor))*sizeof(int));
model.y=(int*)realloc(model.y,((data.nphotons*mode.overfactor))*sizeof(int));
model.ph=(int*)realloc(model.ph,((data.nphotons*mode.overfactor))*sizeof(int));
model.rgs=(int*)realloc(model.rgs,((data.nphotons*mode.overfactor))*sizeof(int));
model.c=(unsigned long*)realloc(model.c,((data.nphotons*mode.overfactor))*sizeof(unsigned long));
model.wave=(float*)realloc(model.wave,((data.nphotons*mode.overfactor))*sizeof(float));
model.azim=(float*)realloc(model.azim,((data.nphotons*mode.overfactor))*sizeof(float));
model.xdsp=(float*)realloc(model.xdsp,((data.nphotons*mode.overfactor))*sizeof(float));
model.recalculate=(int*)realloc(model.recalculate,((data.nphotons*mode.overfactor))*sizeof(int));
// fprintf(stderr,"recalculate 9 %i \n",(data.nphotons*mode.overfactor));
model.binned_a=(int*)realloc(model.binned_a,((data.nphotons*mode.overfactor))*sizeof(int));	 
model.binned_b=(int*)realloc(model.binned_b,((data.nphotons*mode.overfactor))*sizeof(int));	 
model.binned_c=(long*)realloc(model.binned_c,((data.nphotons*mode.overfactor))*sizeof(long));	 
model.nphotons=0;
mo.pho.lambda=(float*)realloc(mo.pho.lambda,((data.nphotons*mode.overfactor))*sizeof(float)); 
mo.pho.phi=(float*)realloc(mo.pho.phi,((data.nphotons*mode.overfactor))*sizeof(float)); 
mo.pho.psi=(float*)realloc(mo.pho.psi,((data.nphotons*mode.overfactor))*sizeof(float)); 
mo.pho.sc=(int*)realloc(mo.pho.sc,((data.nphotons*mode.overfactor))*sizeof(int)); 
      }
      goto done;
    }

    if (strstr("oversimulateincrease",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mode.overfactorincrease=atof(tempptr1);
      }
      goto done;
    }

    /* BIT ORDERINGS */
    if (strstr("bit",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mode.bit=atoi(tempptr1);
      }
      goto done;
    }

    /* BIT ORDERINGS */
    if (strstr("typecm",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mode.bit=atoi(tempptr1);
      }
      goto done;
    }

    /* CHISQUARED BIT ORDERINGS */
    if (strstr("typechi",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mode.chibit=atoi(tempptr1);
	if (mode.chibit < 1 || mode.chibit > 5) {mode.chibit=1; goto badcommand;}
      }
      goto done;
    }

    /* BCUT */
    if (strstr("bcut",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mc.bananawidth=atof(tempptr1);
	if (mc.bananawidth!=0) mc.cutban=1; else mc.cutban=0;
      }
      goto done;
    }

    /* FIX RATIO */
    if (strstr("fixratio",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mo.fixratiovalue=atof(tempptr1);
	if (mo.fixratiovalue!=0.) {
	mo.fixratioto=1;
	mo.fixratiofrom=0;
	} else {
	mo.fixratioto=-1;
	mo.fixratiofrom=-1;
	}
     }
      goto done;
    }

    
    /* FIRST ORDER */
    if (strstr("zeroorder",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mc.zeroorder=atoi(tempptr1);
      }
      goto done;
    }

    /* FIRST ORDER */
    if (strstr("firstorder",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mc.firstorder=atoi(tempptr1);
      }
      goto done;
    }

    /* FIRST ORDER */
    if (strstr("secondorder",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mc.secondorder=atoi(tempptr1);
      }
      goto done;
    }

    /* RANDOMIZATION */
    if (strstr("randomization",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mode.randomization=atof(tempptr1);
      }
      goto done;
    }

    /* SELECTED CHI SQUARED */
    if (strstr("selectedchi",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mode.selectedchi=atof(tempptr1);
      }
      tempptr1=strtok(NULL," ");
      mode.selectedweight=0.0;
      if (tempptr1==NULL) goto done;
      if (strcmp(tempptr1,"")!=0) {
	mode.selectedweight=atof(tempptr1);
      }     
      goto done;
    }

    /* REDSHIFT */
    if (strstr("redshift",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mode.redshift=atof(tempptr1);
      }
      goto done;
    }

   /* Velocity Broaden */
    if (strstr("vbroaden",tempptr1)!=NULL) {
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
      if (strcmp(tempptr1,"")!=0) {
	mo.vbroaden=atof(tempptr1);
      }
      goto done;
    }

    /* CFUNC */
    if (strstr("cfunc",tempptr1)!=NULL) {
      float abundance, emin,emax; int code;
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	abundance=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	emin=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	emax=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) goto badcommand;
	code=atoi(tempptr1);

      quickcfunc(&mo,&abundance,&emin,&emax,&code);
      goto done;
    }


    if (strstr("eventattspatial",tempptr1)!=NULL) {
      double raref,decref,decsrc,rasrc,roll,pa,dist,radif,cosdis;
      float fraref,fdecref,froll,phi_ST,psi_ST;
      fitsfile *fptr;

      char *filename;
      int status;
      float nullf;
      char *charptr, *charptr2;

      nullf=0.;
      charptr=(char*)malloc(4096*sizeof(char));
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) {  goto badcommand;}
      sprintf(tempstring,"%s+0",tempptr1);
      charptr2=(char*)malloc(4096*sizeof(char));
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) {  goto badcommand;}

      filename=tempstring;
      if (fits_open_file(&fptr,tempstring,READONLY,&status))
        {  goto badlocafile; }
      if (fits_read_key(fptr,TFLOAT,"AAHFRA",&fraref,charptr,&status))
        {  goto badlocafile; }
      if (fits_read_key(fptr,TFLOAT,"AAHFDEC",&fdecref,charptr,&status))
        {  goto badlocafile; }
      if (fits_read_key(fptr,TFLOAT,"AAHFPA",&froll,charptr,&status))
        {  goto badlocafile; }
      if (fits_close_file(fptr,&status))
        {  goto badlocafile; }
      raref=(double)fraref;
      decref=(double)fdecref;
      roll=(double)froll;

      raref=raref/15.;
      raref=raref*M_PI/12.0;
      decref=decref*M_PI/180.0;

      cut=0; mo.es.nphotons[mo.es.nmodels]=0;
      mo.es.phi=(float*)realloc(mo.es.phi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
      mo.es.psi=(float*)realloc(mo.es.psi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
      mo.es.lambda=(float*)realloc(mo.es.lambda,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
      sprintf(tempstring,"%s",tempptr1);
      indafile=fopen(tempstring,"r");
      if (indafile==NULL) {
        fprintf(stderr,"File does not exist.\n");
        goto badcommand;
      }
      while(fgets(line,4096,indafile)) {
        sscanf(line,"%f %f",&tempf1,&tempf2);     
        if ( mo.es.totalphotons >= mc.maxphotons) {
          fprintf(stderr,"Too many photons.\n");
          goto done;
        }
       /* reallocate */
       if (mo.es.totalphotons%ALLOCSIZE==0  && mo.es.totalphotons!=0) {
          mo.es.phi=(float*)realloc(mo.es.phi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
          mo.es.psi=(float*)realloc(mo.es.psi,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
          mo.es.lambda=(float*)realloc(mo.es.lambda,ALLOCSIZE*(mo.es.totalphotons/ALLOCSIZE+1)*sizeof(int));
	}
	rasrc=(double)tempf1;
	decsrc=(double)tempf2;
        rasrc=rasrc/15.;
        rasrc=rasrc*M_PI/12.0;
        decsrc=decsrc*M_PI/180.0;
        radif=fabs(rasrc-raref);
        if (radif > M_PI) radif=2*M_PI-radif;
        cosdis=sin(decref)*sin(decsrc)+cos(decref)*cos(decsrc)*cos(radif);
        dist=acos(MAX(MIN(cosdis,1.0),-1.0));
        dist=dist/(M_PI/648000.0);
        if ((raref==rasrc) && (decref==decsrc)) dist=0.;
        radif=rasrc-raref;
        pa=atan2(sin(radif),cos(decref)*tan(decsrc)-sin(decref)*cos(radif));
        pa=pa/(M_PI/180.0);
        phi_ST=(float)(-dist*cos((pa-roll)*M_PI/180.));
        psi_ST=(float)(dist*sin((pa-roll)*M_PI/180.));
	
        *(mo.es.phi+mo.es.totalphotons)=phi_ST;
        *(mo.es.psi+mo.es.totalphotons)=psi_ST;
        *(mo.es.lambda+mo.es.totalphotons)=15.0;
        mo.es.nphotons[mo.es.nmodels]++;
        mo.es.totalphotons++;
      }
      fprintf(stderr,"Used %lu photons / Removed %lu photons.\n",mo.es.nphotons[mo.es.nmodels],cut);
      if (mo.es.totalphotons%ALLOCSIZE==0  && mo.es.totalphotons!=0) {
        mo.es.phi=(float*)realloc(mo.es.phi,mo.es.totalphotons*sizeof(int));
        mo.es.psi=(float*)realloc(mo.es.psi,mo.es.totalphotons*sizeof(int));
        mo.es.lambda=(float*)realloc(mo.es.lambda,mo.es.totalphotons*sizeof(int));
      }
      fprintf(stderr,"Assigned photons to set %d.\n",mo.es.nmodels);
      mo.es.nmodels++;

/*  free(charptr); */
      goto done;
    badlocafile: ;
      fprintf(stderr,"Error reading file.\n");
      goto badcommand;
    }

    if (strstr("location",tempptr1)!=NULL) {
      double decsrc,rasrc,pa,dist,radif,cosdis,raref,decref,roll; 
      float phi_ST, psi_ST,fraref,fdecref,froll,frasrc,fdecsrc; 
      fitsfile *fptr;
      char *filename;
      int status;
      short int nulli;
      float nullf;
      int rcolnum,dcolnum;
      long i,j,k;
      int anynul; char *charptr;
      float aa,ab,ac,ad,ae,af;

      nullf=0.;
      charptr=(char*)malloc(4096*sizeof(char));
      tempptr1=strtok(NULL," ");
      if (tempptr1==NULL) {  goto badcommand;}
      sprintf(tempstring,"%s+0",tempptr1);
      filename=tempstring;
      if (fits_open_file(&fptr,tempstring,READONLY,&status))
        {  goto badlocfile; }
      if (fits_read_key(fptr,TFLOAT,"AAHFRA",&fraref,charptr,&status))
        {  goto badlocfile; }
      if (fits_read_key(fptr,TFLOAT,"AAHFDEC",&fdecref,charptr,&status))
        {  goto badlocfile; }
      if (fits_read_key(fptr,TFLOAT,"AAHFPA",&froll,charptr,&status))
        {  goto badlocfile; }
      if (fits_close_file(fptr,&status))
        {  goto badlocfile; }
      raref=(double)fraref;
      decref=(double)fdecref;
      roll=(double)froll;

	      tempptr4=readline(" source file or coordinates (s/c) : "); 
	      if (tempptr4==NULL) goto done;
	      add_history(tempptr4); 
      if (!XMC_LINE_HAS_TEXT(tempptr4)) goto done;
      tempptr2=strdup(tempptr4);
      tempptr1=strtok(tempptr4," ");
      if (tempptr1==NULL) goto badcommand;

      if (strstr("s",tempptr1)!=NULL) {
	        tempptr4=readline(" source file : "); 
	        if (tempptr4==NULL) goto done;
	        add_history(tempptr4); 
        if (!XMC_LINE_HAS_TEXT(tempptr4)) goto done;
        tempptr2=strdup(tempptr4);
        tempptr1=strtok(tempptr4," ");
        if (tempptr1==NULL) goto badcommand;
        sprintf(tempstring,"%s+1",tempptr1);
        filename=tempstring;
        if (fits_open_file(&fptr,tempstring,READONLY,&status))
        goto badcommand;
        sprintf(tempstring,"RA");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&rcolnum,&status);
        if (status!=0) goto abort;
        sprintf(tempstring,"DEC");
        charptr=tempstring;
        ffgcnn(fptr,CASEINSEN,charptr,temps2,&dcolnum,&status);
        if (status!=0) goto abort;
        j=1; k=1; nulli=-1; i=3;
        ffgcve(fptr,rcolnum,i,j,k,nullf,&frasrc,&anynul,&status);
        if (status!=0) goto abort;
        ffgcve(fptr,dcolnum,i,j,k,nullf,&fdecsrc,&anynul,&status);
        if (status!=0) goto abort;
        rasrc=(double)frasrc;
        decsrc=(double)fdecsrc;
        if (fits_close_file(fptr,&status))
           goto badcommand;
      } else {
	        tempptr4=readline(" coordinates (2000) : "); 
	        if (tempptr4==NULL) goto done;
	        add_history(tempptr4); 
        if (!XMC_LINE_HAS_TEXT(tempptr4)) goto done;
        tempptr2=strdup(tempptr4);
        tempptr1=strtok(tempptr4," ");
        if (tempptr1==NULL) goto badcommand;
        aa=atof(tempptr1);
        tempptr1=strtok(NULL," ");
        if (tempptr1==NULL) goto badcommand;
        ab=atof(tempptr1);
        tempptr1=strtok(NULL," ");
        if (tempptr1==NULL) goto badcommand;
        ac=atof(tempptr1);
        tempptr1=strtok(NULL," ");
        if (tempptr1==NULL) goto badcommand;
        ad=atof(tempptr1);
        tempptr1=strtok(NULL," ");
        if (tempptr1==NULL) goto badcommand;
        ae=atof(tempptr1);
        tempptr1=strtok(NULL," ");
        if (tempptr1==NULL) goto badcommand;
        af=atof(tempptr1);
          
	rasrc=15.0*(aa+ab/60.+ac/3600.);

	if (ad > 0) {
	  decsrc=(fabs(ad)+fabs(ae)/60.+fabs(af)/3600.);
	} else {
       	  decsrc=(-1.)*(fabs(ad)+fabs(ae)/60.+fabs(af)/3600.);
	}
      }

      raref=raref/15.;
      rasrc=rasrc/15.;
/*  sprintf(tempstring,"raref=float(%e)",raref); */
/*  IDL_ExecuteStr(tempstring); */
/*  sprintf(tempstring,"decref=float(%e)",decref); */
/*  IDL_ExecuteStr(tempstring); */
/*  sprintf(tempstring,"rasrc=float(%e)",rasrc); */
/*  IDL_ExecuteStr(tempstring); */
/*  sprintf(tempstring,"decsrc=float(%e)",decsrc); */
/*  IDL_ExecuteStr(tempstring); */
/*  IDL_ExecuteStr("gcirc,1,raref,decref,rasrc,decsrc,dist"); */
/*  IDL_ExecuteStr("posang,1,raref,decref,rasrc,decsrc,pa"); */

/*  ppp=IDL_FindNamedVariable("dist",FALSE); */
/*  dist=(float)ppp->value.d; */
/*  ppp=IDL_FindNamedVariable("pa",FALSE); */
/*  pa=(float)ppp->value.d; */

/* gcirc */ 

      raref=raref*M_PI/12.0;
      rasrc=rasrc*M_PI/12.0;
      decref=decref*M_PI/180.0;
      decsrc=decsrc*M_PI/180.0;
      radif=fabs(rasrc-raref);
      if (radif > M_PI) radif=2*M_PI-radif;
      cosdis=sin(decref)*sin(decsrc)+cos(decref)*cos(decsrc)*cos(radif);
      dist=acos(MAX(MIN(cosdis,1.0),-1.0));
      dist=dist/(M_PI/648000.0);
      if ((raref==rasrc) && (decref==decsrc)) dist=0.;
    
 /* posang */
      radif=rasrc-raref;
      pa=atan2(sin(radif),cos(decref)*tan(decsrc)-sin(decref)*cos(radif));
      pa=pa/(M_PI/180.0);
     
      phi_ST=(float)(-dist*cos((pa-roll)*M_PI/180.));
      psi_ST=(float)(dist*sin((pa-roll)*M_PI/180.));
 
 /*  free(charptr); */
      fprintf(stderr," phi = %f; psi = %f\n",phi_ST,psi_ST);
      fprintf(stderr,"\n"); 
      goto done;
    badlocfile: ;
      fprintf(stderr,"Error reading file.\n");
      goto badcommand;
    }

    /* RANDOMCT */
    if (strstr("plotlines",tempptr1)!=NULL) {
      plot_lines(&mode);
      goto done;
    }


 badcommand: ;
    fprintf(stderr,"Error in command.\n");
 done: ;
#ifdef MPI
    if (mode.mpirank==0) {
     if (batch==1) goto batchreturn;
    } else {
     if (batch==1) goto batchslavereturn;
    }
    if (lastbatch!=1) {
      if (mode.mpirank==0) free(tempptr4);
    } else lastbatch=0;
#endif
#ifndef MPI
    if (batch==1) goto batchreturn;
#endif
    if (lastbatch!=1) free(tempptr4); else lastbatch=0;
  }
  return(1);
}


int main(int argc, char *argv[]) {
  struct rlimit rlp;
  int seed=0;
  getrlimit(RLIMIT_STACK,&rlp);
  rlp.rlim_cur=rlp.rlim_max;
  setrlimit(RLIMIT_STACK,&rlp);

#ifdef MPI
  fprintf(stderr,"Initializing MPI.\n");
  MPI_Init(&argc, &argv);
#endif
#ifndef MPI
  fprintf(stderr,"Running without MPI.\n");
#endif
  if ( argc > 1 ) seed=atoi(argv[1]);
  realmain(seed);
#ifdef MPI
  MPI_Finalize();
#endif
  exit(1);
}
 
