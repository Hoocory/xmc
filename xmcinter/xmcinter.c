#include <stdio.h>
#include "fitsio.h"
#include <fitsio2.h>
#include <string.h>
#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <sys/types.h>
#include <sys/time.h>
#include <sys/resource.h>
#include <sys/dir.h>
#include <sys/stat.h>
#include "xmcinter.h"
#include "xmcistat.h"
#include "xmci3d.h"
#include <plplot.h>
#include <errno.h> 
#include <float.h>
#define sgn(x) ((x<0)?-1:((x>0)?1:0))
#define MIN(x,y) (x < y ? x : y)
#define MAX(x,y) (x > y ? x : y)
#include <gsl/gsl_sort.h>
#include <gsl/gsl_wavelet.h>
#include <gsl/gsl_wavelet2d.h>


// ================ PRINT HELP ==================
int printhelp()
{
  printf("Usage: xmcinter [options] command \n");
  printf("  ( Files from XMC must be located in current dir.\n");
  printf("  along with model.txt and optionally atthk.fits.\n");  
  printf("  If atthk.fits is missing xmcinter uses Phi and Psi \n");  
  printf("  coords. instead of RA, DEC ) \n");  
  printf("Commands:\n");
  printf("  -stat             Plot statistics, iter times, rejection rates \n");
  printf("  -dstat [<par>]    Plot parameter distributions etc.  \n");
  printf("  -dbstat [<par>]   Like -dstat with individual blob evolution \n");
  printf("  -dlstat [<par>]   Like -dbstat with diff luminosity for parameters \n");
  printf("  -lum              Make luminosity maps for single iterations \n");
  printf("  -slum             Like above with posterior median and clevs \n");
  printf("  -alum             Like -slum with only last iter output \n");
  printf("  -par <par>        Make parameter maps of parameter <par> \n");
  printf("  -seq <par>        Like above with posterior median and clevs \n");
  printf("  -ave <par>        Like -seq with only last iter output \n");
  printf("  -srange <par>     Use all blobs in posterior median and clev \n");
  printf("                    calculations. Measures parameter ranges. \n");
  printf("  -range <par>      Like above with only last iteration output \n");
  printf("  -spec             Plot spectra from spectrum_*.fits files \n");
  printf("  -three            Attempt to make 3D model of cluster. Set center \n");
  printf("                    with -phio3D -psio3D \n");
  printf("  -lum3D            Like -lum above in 3D. Requires z.* files.  \n");
  printf("  -slum3D           Like -slum. z.* files are generated with -three.\n");
  printf("  -alum3D           Like -alum. \n");

  printf("  -par3D <par>      Like -par above. Make sure you have the z.* \n");
  printf("  -seq3D <par>      Like -seq in 3D. \n");
  printf("  -ave3D <par>      Like -ave in 3D. \n");

  printf("  -help             Print this help \n");

  printf("\n");
  printf("Options:\n");
  printf("  -start <i>        Start at iteration <i> (default:0) \n");
  printf("  -stop <i>         Stop at iteration <i> (default:10000) \n");
  printf("  -step <i>         Use only every <i>th iteration (default:1) \n");
  printf("  -xwid <n>         Set width of plotting field in Phi (default:2000) \n");
  printf("  -ywid <n>         Set width of plotting field in Psi (default:2000) \n");
  printf("  -bin <n>          Set bin width for maps (default:10) \n");
							
  printf("  -select\%<p1>=<h1>_<l1>\%<p2>=<h2>_<l2>\%  \n");
  printf("                    Use only blobs with parameter p1 between l1 and h1 etc \n" );
  printf("  -clev <x>         Set confidence level to be used with -slum, \n");
  printf("                    -alum, -seq, -ave, -range, -srange (default:68) \n");
  printf("  -pbin <n>         Set number of parameter bins to be used with \n");
  printf("                    -dstat, -range, -srange (default:40) \n");
  printf("  -pmin <x>         Set min of parameter range for pstat \n");
  printf("  -pmax <x>         Set max of parameter range for pstat \n");

  printf("  -sbin <n>         Set number of spectral bins used in -spec (default:400)\n");
  printf("  -sigma            Use sigma.* instead of deconvolution.* for maps \n");
  printf("                    Usable with -par, -ave, -seq, -range, -srange \n");
  printf("  -phio <n>         Set center for plots etc.  \n");
  printf("  -psio <n>         (default: -60 : 80) \n");
  printf("  -rao <n>          Set center for plots etc.  \n");
  printf("  -deco <n>         in RA and DEC coords.  \n");
  printf("  -flux             Use flux/luminosity instead of normalization \n");

  printf("  -phio3D <n>       Set center of deprojection in -three.  \n");
  printf("  -psio3D <n>       (default: -60 : 80) \n");
  printf("  -rlim3D <n>       Set limiting radius of deprojection. (def:300) \n");
  printf("  -nrbins3D <n>     Set no. radial bins used in deproj (def:30) \n");
  printf("  -Nloops3D <n>     Set no. loops to deproject. (def:10) \n");
  printf("  -zwid <n>         Set width in Z for 3D plots (def:(xwid+ywid)/2)\n");

}

// ================ ARGUMENTS ===================
int handleargs(struct env_struct *env, int argc, char **argv)
{
  FILE *modelfile,*mmodelfile, *regsfile;
  int i,j,nmodpars,npars;
  char *modname, *regname;
  int *modpars, *parnums;
  int tempi;
  char *tempptr1;
  char line[4096],line2[4096],tempstring[4096],modeltxt[4096];
  char regstxt[4096];
  char **parnames;
  int newpar;
  float newfloat;
  int **mmodpars, **mparnums;
  char ***mparnames, **mmodname;
  int *mnpars, *mnmodpars;

  modpars=(int*)malloc(MAXPARAMS*sizeof(int));
  parnums=(int*)malloc(MAXPARAMS*sizeof(int));
  parnames=(char**)malloc(MAXPARAMS*sizeof(char*));
  modname=(char*)malloc(20*sizeof(char));
  regname=(char*)malloc(20*sizeof(char));
  //multiple models
  mmodpars=(int**)malloc(MAXMODS*sizeof(int*));
  mparnums=(int**)malloc(MAXMODS*sizeof(int*));
  mparnames=(char***)malloc(MAXMODS*sizeof(char**));
  mmodname=(char**)malloc(MAXMODS*sizeof(char*));
  mnpars=(int*)malloc(MAXMODS*sizeof(int));
  mnmodpars=(int*)malloc(MAXMODS*sizeof(int));

  (*env).newpars=(int*)malloc(MAXNEWPARS*sizeof(int));
  (*env).newparin=(int*)malloc(MAXNEWPARS*sizeof(int));
  (*env).newpari=(int*)malloc(MAXPARAMS*sizeof(int));
  (*env).newparf=(float*)calloc(MAXNEWPARS,sizeof(float));
  
  (*env).startno=0;(*env).stopno=10000;(*env).step=1;
  (*env).xwid=2000;(*env).ywid=2000;(*env).bin=10;
  (*env).xbin=0;(*env).ybin=0;
  (*env).clev=68;(*env).pbin=40;
  (*env).nspecbins=400;(*env).sigmaplot=0;
  (*env).fluxplot=0;
  (*env).readz=0; (*env).zwid=0;

  (*env).rao=0; (*env).deco=0;
  (*env).rapnt=0; (*env).decpnt=0; (*env).rollpnt=0;
  (*env).phio=-60; (*env).psio=80;
  (*env).phio3D=-60; (*env).psio3D=80;
  (*env).rlim3D=300; (*env).nrbins3D=30;
  (*env).Nloops3D=10;
  (*env).specmin=-FLT_MAX; (*env).specmax=FLT_MAX; 
  (*env).specxtime=0.;
  (*env).redshift=0.; (*env).angdist=0.;

  (*env).pmin=-1; (*env).pmax=-1;
  
  (*env).nmultmod=1;

  sprintf(modeltxt,"model.txt");

  for (i=0;i<argc;i++) {
    if (strstr("-model",*(argv+i))!=NULL) {
      sprintf(modeltxt,*(argv+i+1)); i++;
    }

    if (strstr("-regs",*(argv+i))!=NULL) {
      sprintf(regstxt,*(argv+i+1)); i++;
    }   

    if (strstr("-start",*(argv+i))!=NULL) {
      (*env).startno=atoi(*(argv+i+1)); i++;
    }
    if (strstr("-stop",*(argv+i))!=NULL) {
      (*env).stopno=atoi(*(argv+i+1)); i++;
    }
    if (strstr("-step",*(argv+i))!=NULL) {
      (*env).step=atoi(*(argv+i+1)); i++;
    }
    if (strstr("-xwid",*(argv+i))!=NULL) {
      (*env).xwid=atof(*(argv+i+1)); i++;
    }
    if (strstr("-ywid",*(argv+i))!=NULL) {
      (*env).ywid=atof(*(argv+i+1)); i++;
    }
    if (strstr("-zwid",*(argv+i))!=NULL) {
      (*env).zwid=atof(*(argv+i+1)); i++;
    }
    if (strcmp("-bin",*(argv+i))==0) {
      (*env).bin=atof(*(argv+i+1)); i++;
    }
    if (strcmp("-xbin",*(argv+i))==0) {
      (*env).xbin=atof(*(argv+i+1)); i++;
    }
    if (strcmp("-ybin",*(argv+i))==0) {
      (*env).ybin=atof(*(argv+i+1)); i++;
    }
    if (strstr("-clev",*(argv+i))!=NULL) {
      (*env).clev=atoi(*(argv+i+1)); i++;
    }
    if (strstr("-pbin",*(argv+i))!=NULL) {
      (*env).pbin=atof(*(argv+i+1)); i++;
    }
    if (strstr("-pmin",*(argv+i))!=NULL) {
      (*env).pmin=atof(*(argv+i+1)); i++;
    }
    if (strstr("-pmax",*(argv+i))!=NULL) {
      (*env).pmax=atof(*(argv+i+1)); i++;
    }

    if (strstr("-sbin",*(argv+i))!=NULL) {
      (*env).nspecbins=atof(*(argv+i+1)); i++;
    } 
    if (strstr("-smin",*(argv+i))!=NULL) {
      (*env).specmin=atof(*(argv+i+1)); i++;
    } 
    if (strstr("-smax",*(argv+i))!=NULL) {
      (*env).specmax=atof(*(argv+i+1)); i++;
    } 
    if (strcmp("-xtime",*(argv+i))==0) {
      (*env).specxtime=atof(*(argv+i+1)); i++;
    } 
    if (strcmp("-redshift",*(argv+i))==0) {
      (*env).redshift=atof(*(argv+i+1)); i++;
    } 
    if (strcmp("-angdist",*(argv+i))==0) {
      (*env).angdist=atof(*(argv+i+1)); i++;
    } 

    
    if (strstr("-sigma",*(argv+i))!=NULL) {
      (*env).sigmaplot=1;
    }
    if (strstr("-flux",*(argv+i))!=NULL) {
      (*env).fluxplot=1;
    }

    if (strcmp("-phio",*(argv+i))==0) {
      (*env).phio=atof(*(argv+i+1)); i++;
    } 
    if (strcmp("-psio",*(argv+i))==0) {
      printf("PSIO MATCH \n");
      (*env).psio=atof(*(argv+i+1)); i++;
    } 
    if (strcmp("-rao",*(argv+i))==0) {
      (*env).rao=atof(*(argv+i+1)); i++;
    }
    if (strcmp("-deco",*(argv+i))==0) {
      (*env).deco=atof(*(argv+i+1)); i++;
    }
    if (strcmp("-rapnt",*(argv+i))==0) {
      (*env).rapnt=atof(*(argv+i+1)); i++;
      printf("RANOM MATCH %f\n",(*env).rapnt);
    }
    if (strcmp("-decpnt",*(argv+i))==0) {
      (*env).decpnt=atof(*(argv+i+1)); i++;
    }
    if (strcmp("-rollpnt",*(argv+i))==0) {
      (*env).rollpnt=atof(*(argv+i+1)); i++;
    }




    if (strcmp("-phio3D",*(argv+i))==0) {
      (*env).phio3D=atof(*(argv+i+1)); i++;
    } 
    if (strcmp("-psio3D",*(argv+i))==0) {
      (*env).psio3D=atof(*(argv+i+1)); i++;
    } 
    
    printf("phio %f  phio3D %f \n",(*env).phio,(*env).phio3D);
    printf("psio %f  psio3D %f \n",(*env).psio,(*env).psio3D);

    if (strstr("-rlim3D",*(argv+i))!=NULL) {
      (*env).rlim3D=atof(*(argv+i+1)); i++;
    } 
    if (strstr("-nrbins3D",*(argv+i))!=NULL) {
      (*env).nrbins3D=atoi(*(argv+i+1)); i++;
    } 
    if (strstr("-Nloops3D",*(argv+i))!=NULL) {
      (*env).Nloops3D=atoi(*(argv+i+1)); i++;
    } 
  }
  if ((*env).zwid==0) {
    (*env).zwid=((*env).xwid+(*env).ywid)/2;
  }
  // ----- regs.txt -----
  regsfile=fopen(regstxt,"r");
  if (regsfile==NULL && strlen(regstxt)!=0) {
    printf("CANNOT FIND REGION FILE %s \n",regstxt);
    return 0;
  }
  if (regsfile!=NULL) {
    sprintf(regname,"%s",regstxt);
    (*env).regfile=regname;
  }
  

  // ------ model.txt ------
  modelfile=fopen(modeltxt,"r");
  if (modelfile==NULL) {printf("NEED to supply model.txt\n");
			printf("Example below:\n");
			printf("spatgau 3 4 5 6\n");
			printf("Wabs 0 Temp 1 Abun 2 Phi 3 Psi 4 Sigma 5 Norm 6\n");
			return 0;}

  mmodelfile=fopen("multmodel.txt","r");  
  // MULTIPLE SPATIAL MODELS
  if (mmodelfile!=NULL) {
    (*env).nmultmod=0;
    printf("MODELFILE OPEN \n");
    for (j=0;!feof(mmodelfile);j++) {
      printf("J: %i \n",j);
      *(mmodpars+j)=(int*)malloc(MAXPARAMS*sizeof(int));
      *(mparnums+j)=(int*)malloc(MAXPARAMS*sizeof(int));
      *(mparnames+j)=(char**)malloc(MAXPARAMS*sizeof(char*));
      *(mmodname+j)=(char*)malloc(20*sizeof(char));
      printf("MALLOCS ok\n");
      
      fgets(line,4096,mmodelfile);
      if (feof(mmodelfile)) {continue;}
      (*env).nmultmod+=1;
      printf("nmultmod %i \n",(*env).nmultmod);
      tempptr1=strtok(line," ");
      sprintf(*(mmodname+j),"%s",tempptr1);
      printf("mmodname %s \n",*(mmodname+j));
      tempptr1=strtok(NULL," ");

      for (i=0; tempptr1!=NULL; i++) {
	*(*(mmodpars+j)+i)=atoi(tempptr1);
	tempptr1=strtok(NULL," ");}
      *(mnmodpars+j)=i; 
      printf("mnmodpars %i \n",*(mnmodpars+j));

      fgets(line,4096,mmodelfile);
      tempptr1=strtok(line," ");
      for (i=0; tempptr1!=NULL; i++) {
	*(*(mparnames+j)+i)=(char*)malloc(10*sizeof(char));
	//printf(" %i \n",i);
	sprintf(*(*(mparnames+j)+i),"%s",tempptr1);
	printf("mparnames %s \n",*(*(mparnames+j)+i));
	tempptr1=strtok(NULL," ");
	if (tempptr1==NULL) {break;}
	*(*(mparnums+j)+i)=atoi(tempptr1);
	tempptr1=strtok(NULL," ");}
      *(mnpars+j)=i;
      printf("MULT: %s %i %i \n",*(mmodname+j),*(mnmodpars+j),*(mnpars+j));
      *(mmodpars+j)=(int*)realloc(*(mmodpars+j),*(mnpars+j)*sizeof(int));
      *(mparnums+j)=(int*)realloc(*(mparnums+j),*(mnpars+j)*sizeof(int));
      *(mparnames+j)=(char**)realloc(*(mparnames+j),*(mnpars+j)*sizeof(char*));
      
    }
    mmodpars=(int**)realloc(mmodpars,(*env).nmultmod*sizeof(int*));
    mparnums=(int**)realloc(mparnums,(*env).nmultmod*sizeof(int*));
    mparnames=(char***)realloc(mparnames,(*env).nmultmod*sizeof(char**));
    mmodname=(char**)realloc(mmodname,(*env).nmultmod*sizeof(char*));
    mnpars=(int*)realloc(mnpars,(*env).nmultmod*sizeof(int));
    mnmodpars=(int*)realloc(mnmodpars,(*env).nmultmod*sizeof(int));
    
    (*env).mparnames=mparnames;
    (*env).mparnums=mparnums;
    (*env).mmodpars=mmodpars;
    (*env).mmodname=mmodname;
    (*env).mnpars=mnpars;
    (*env).mnmodpars=mnmodpars;
  }

  // SPAT MODEL PARS
  fgets(line,4096,modelfile);
  tempptr1=strtok(line," ");
  sprintf(modname,"%s",tempptr1);
  tempptr1=strtok(NULL," ");
  for (i=0; tempptr1!=NULL; i++) {
    *(modpars+i)=atoi(tempptr1);
    tempptr1=strtok(NULL," ");}
  nmodpars=i;
  // GENERAL PARAMS
  fgets(line,4096,modelfile);
  tempptr1=strtok(line," ");
  for (i=0; tempptr1!=NULL; i++) {
    parnames[i]=(char*)malloc(10*sizeof(char));
    //printf(" %i \n",i);
    sprintf(parnames[i],"%s",tempptr1);
    tempptr1=strtok(NULL," ");
    if (tempptr1==NULL) {break;}
    *(parnums+i)=atoi(tempptr1);
    tempptr1=strtok(NULL," ");}
  npars=i;
  // NEW PARAMETERS
  fgets(line,4096,modelfile);
  (*env).nnewpars=0;
  for (j=0;!feof(modelfile);j++) {
    tempptr1=strtok(line,"=");
    if (tempptr1!=NULL && *tempptr1!='\n') {
      *((*env).newpars+j)=atoi(tempptr1);
      printf("New par %i \n",*((*env).newpars+j));
      (*env).nnewpars++;
      tempptr1=strtok(NULL," ");
      
      for (i=0; tempptr1!=NULL; i++) {
	//printf("%s \n",tempptr1);
	if (strchr(tempptr1,'+')!=NULL) {
	  if (strchr(tempptr1,'.')!=NULL) {
	    *((*env).newparf+j)+=atof(tempptr1+1);
	  } else {
	    *((*env).newparin+j)+=1; 
	    *((*env).newpari+j*10+*((*env).newparin+j)-1)=atoi(tempptr1+1);
	    printf("param+ %i \n",atoi(tempptr1+1));
	  } 
	} 
	if (strchr(tempptr1,'-')!=NULL) {
	  if (strchr(tempptr1,'.')!=NULL) {
	    *((*env).newparf+j)-=atof(tempptr1+1);
	  } else {
	    *((*env).newparin+j)+=1; 
	    *((*env).newpari+j*10+*((*env).newparin+j)-1)=-atoi(tempptr1+1);
	    printf("param- %i \n",atoi(tempptr1+1));
	  } 
	} 
	tempptr1=strtok(NULL," ");
      }
    }
    fgets(line,4096,modelfile);
  }
  
  fclose(modelfile);
  
  modpars=(int*)realloc(modpars,nmodpars*sizeof(int));
  parnums=(int*)realloc(parnums,npars*sizeof(int));
  parnames=(char**)realloc(parnames,npars*sizeof(char*));
  (*env).parnames=parnames;
  (*env).parnums=parnums;
  (*env).modpars=modpars;
  (*env).modname=modname;
  (*env).npars=npars;
  (*env).nmodpars=nmodpars;

  return 1;
}

// =========== CHECK DATA SIZE =============
int checkdatasize(struct env_struct *env)
{
  int iter, iblob, i,np;
  char tempstring[4096];
  char *tempptr1;
  char line[4096];
  FILE *indafile;
  char filestring[4096];
  int nstep=0,last=-1;
  
  for (iter=(*env).startno;iter<=(*env).stopno;iter+=(*env).step) {
    sprintf(tempstring,"deconvolution.%d",iter);
    indafile=fopen(tempstring,"r");
    if (indafile==NULL) {continue;}
    nstep++;
    sprintf(filestring,"%s",tempstring);
    fclose(indafile); last=iter;
  }
  indafile=fopen(filestring,"r");
  if (indafile==NULL) {printf("NO DATA \n");return 0;}
  for (iblob=0;;iblob++) {
    fgets(line,4096,indafile);
    tempptr1=strtok(line," ");
    if (feof(indafile)) {break;}
    for (i=0; tempptr1!=NULL; i++) {np=i; tempptr1=strtok(NULL," ");}
  }
  fclose(indafile);
  
  (*env).nparams=np+(*env).nnewpars;;
  (*env).nblobs=iblob;
  (*env).niter=nstep;
  printf("np %i, nb %i, ni %i \n",(*env).nparams,(*env).nblobs,(*env).niter);
  if ((*env).stopno>last) {(*env).stopno=last;}
  //printf("TESTTTTTTING %i \n",last);

  return 1;
}

// =================== READ IN DATA ========================
void read(struct env_struct *env, struct data_struct *data)
{
  int niter, nblobs, nparams, nnewpars, j, ip, ipn, isig;
  long iter, iblob;
  unsigned long i;
  char tempstring[4096];
  char *tempptr1, *filename;
  char line[4096];
  FILE *indafile, *indafilm, *indafils, *indafilc, *indafilst, *indafilf, *fileptr;
  int nstep;
  //float tempff[MAXPARAMS],tempfg[MAXPARAMS], tempfh[MAXPARAMS]; int tempfi[MAXPARAMS];
  fitsfile *fptr; 
  int status;
  char keyname[1000],comment[8];
  float value;

  printf("Before ATTHK \n");
  status=0;(*env).posang=0;(*env).posra=0;(*env).posdec=0;
  sprintf(tempstring,"atthk.fits+0");
  filename=tempstring;
  fits_open_file(&fptr,filename,READONLY,&status);
  printf("STATUS %i \n",status);
  if (status!=0) {
    printf("NO ATTHK FILE => phi psi coords.");
  } else {
    sprintf(keyname,"AAHFPA");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    printf("STATUS %i \n",status);
    printf("STATUS %f \n",value);
    fits_get_errstatus(status, tempstring);
    printf("Status %s \n",tempstring);
    
    (*env).posang=value/180.*PI;
    sprintf(keyname,"AAHFRA");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    printf("STATUS %i \n",status);
    printf("STATUS %f \n",value);
    fits_get_errstatus(status, tempstring);
    printf("Status %s \n",tempstring);
    (*env).posra=value;
    sprintf(keyname,"AAHFDEC");
    fits_read_key(fptr,TFLOAT,keyname,&value,comment,&status);
    printf("STATUS %i \n",status);
    printf("STATUS %f \n",value);
    fits_get_errstatus(status, tempstring);
    printf("Status %s \n",tempstring);
    (*env).posdec=value;
  }
  fits_close_file(fptr,&status);
  printf("ang %f ra %f dec %f \n",(*env).posang,(*env).posra,(*env).posdec);

  if ((*env).rao!=0 && (*env).deco!=0) {
    radec2phipsi(env,(*env).rao,(*env).deco,&((*env).phio),&((*env).psio));
    printf("converted %f %f to %f %f \n",(*env).rao,(*env).deco,(*env).phio,(*env).psio);
  }



  // Here starts normal READ
  nstep=-1;
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  nnewpars=(*env).nnewpars;

  (*env).numbers=(int*)malloc(niter*sizeof(int));
  //printf("BEFORE mallocs\n");
  (*data).decon=(float*)malloc(niter*nblobs*nparams*sizeof(float));
  (*data).mean=(float*)malloc(niter*nblobs*nparams*sizeof(float));
  (*data).sigma=(float*)malloc(niter*nblobs*nparams*sizeof(float));
  (*data).changed=(int*)malloc(niter*nblobs*nparams*sizeof(int));
  (*data).bad=(int*)calloc(niter*nblobs,sizeof(int));
  if ((*env).fluxplot) {
    (*data).flux=(float*)malloc(niter*nblobs*2*sizeof(float));
  }
  (*data).stat=(float*)malloc(niter*7*sizeof(float));
  //printf("AFTER mallocs\n");

  for (iter=(*env).startno;iter<=(*env).stopno;iter+=(*env).step) {
    sprintf(tempstring,"deconvolution.%d",iter);
    indafile=fopen(tempstring,"r");
    if (indafile==NULL) {continue;}
    printf("deconvolution.%d \n",iter);
    nstep++;
    *((*env).numbers+nstep)=iter;
    sprintf(tempstring,"sigma.%d",iter);
    indafils=fopen(tempstring,"r");
    sprintf(tempstring,"mean.%d",iter);
    indafilm=fopen(tempstring,"r");
    sprintf(tempstring,"changed.%d",iter); 
    indafilc=fopen(tempstring,"r"); 
    sprintf(tempstring,"statistic.%d",iter); 
    indafilst=fopen(tempstring,"r"); 
    if ((*env).fluxplot) {
      sprintf(tempstring,"flux.%d",iter);
      indafilf=fopen(tempstring,"r");
      printf("flux.%d \n",iter);
    }
    fgets(line,4096,indafilst);
    tempptr1=strtok(line," ");
    for (i=0; (tempptr1!=NULL)&&(i<6); i++) {
      *(data->stat+(nstep*6+i))=atof(tempptr1);
      tempptr1=strtok(NULL," ");}
    for (iblob=0;iblob<nblobs;iblob++) {
      fgets(line,4096,indafile);
      tempptr1=strtok(line," ");
      for (i=0; tempptr1!=NULL; i++) {
	*(data->decon+(nstep*nblobs*nparams+iblob*nparams+i))=atof(tempptr1);
	tempptr1=strtok(NULL," ");}
      fgets(line,4096,indafils);
      tempptr1=strtok(line," ");
      for (i=0; tempptr1!=NULL; i++) {
	*(data->sigma+(nstep*nblobs*nparams+iblob*nparams+i))=atof(tempptr1); 
	tempptr1=strtok(NULL," ");}
      fgets(line,4096,indafilm);
      tempptr1=strtok(line," ");
      for (i=0; tempptr1!=NULL; i++) {
	*(data->mean+(nstep*nblobs*nparams+iblob*nparams+i))=atof(tempptr1); 
	tempptr1=strtok(NULL," ");}
      fgets(line,4096,indafilc); 
      tempptr1=strtok(line," ");
      for (i=0; tempptr1!=NULL; i++) {
	*(data->changed+(nstep*nblobs*nparams+iblob*nparams+i))=atoi(tempptr1);
	tempptr1=strtok(NULL," ");}
      if ((*env).fluxplot) {
	fgets(line,4096,indafilf);
	tempptr1=strtok(line," ");
	for (i=0; tempptr1!=NULL; i++) {
	  *(data->flux+(nstep*nblobs*2+iblob*2+i))=atof(tempptr1);
	  tempptr1=strtok(NULL," ");}
      }
    }

    if ((*env).nnewpars!=0) {
      for (iblob=0;iblob<nblobs;iblob++) {
	for (i=0;i<nnewpars;i++) {
	  ip=nparams-nnewpars+i;
	  *(data->decon+(nstep*nblobs*nparams+iblob*nparams+ip))=*((*env).newparf+i);
	  for (j=0;j<*((*env).newparin+i);j++) {
	    ipn=*((*env).newpari+(i*10+j));
	    isig=sgn(ipn);ipn=abs(ipn);
	    if (isig==0) {isig=1;}
	    *(data->decon+(nstep*nblobs*nparams+iblob*nparams+ip))+=
	      *(data->decon+(nstep*nblobs*nparams+iblob*nparams+ipn))*isig;
	    //printf("nip %i ip %i  ipn %i  isig %i  fdat %f  data %f \n",*((*env).newparin+i),ip,ipn,isig,*((*env).newparf+i),*(data->decon+(nstep*nblobs*nparams+iblob*nparams+ipn))*isig);
	  }
	}
      }
    }
    fclose(indafile);
    fclose(indafils);
    fclose(indafilm);
    fclose(indafilc); 
    fclose(indafilst);
    if ((*env).fluxplot) {
      fclose(indafilf);
    }
  }

  //  readatthk(env, data);

  //}

  //void readatthk(struct env_struct *env, struct data_struct *data)
  //{
  //char tempstring[4096];
  //char *tempptr1, *filename;
  //fitsfile *fptr; 
  //int status;
  //char keyname[8],comment[8];
  //float value;

  //printf("Before ATTHK \n");

}

void readspec(struct env_struct *env, struct data_struct *data, int rgsflag)
{
  fitsfile *fptr;
  char *filename;
  int pcolnum;
  long nrows;
  char *charptr, *err_text;
  char temps2[4096], tempstring[4096];
  //char filename[4096];
  int i,j,k,n;
  int starti, stopi, status;
  int niter;
  short int energy;
  int anynul;
  float *array,*array2,nulval,minval,maxval,delt;
  float sbin;
  int starteffa;

  starteffa=900;
  sbin=(*env).nspecbins;
  charptr=(char*)malloc(4096*sizeof(char));
  err_text=(char*)malloc(4096*sizeof(char));

  niter=(*env).niter;
  starti=ceil((*env).numbers[0]/100.);
  stopi=floor((*env).numbers[niter-1]/100.);
  if (starti==0) {starti++;}

  (*data).spectrum_d=(float*)calloc(sbin,sizeof(float));
  if (starti<=stopi) {
    (*data).spectrum_m=(float*)calloc(sbin*(stopi+1-starti),sizeof(float));
  }

  // READ DATA
  status=0;
  sprintf(tempstring,"spectrum_0.fits+1");
  filename=tempstring;
  printf("Read: %s \n",filename);
  fits_open_file(&fptr,filename,READONLY,&status);
  if (status!=0) {ffgerr(status, err_text);printf("%s \n",err_text);}
  ffgnrw(fptr,&nrows,&status);

  sprintf(charptr,"wave"); //charptr=tempstring;
  ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
  if (status!=0) {ffgerr(status, err_text);printf("%s \n",err_text);}
  array=(float*)calloc(nrows,sizeof(float));
  ffgcv(fptr,TFLOAT,pcolnum,1,1,nrows,&nulval,array,&anynul,&status);

  if (rgsflag) {
    // RGS 2nd order
    sprintf(charptr,"ph");
    ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
    if (status!=0) {ffgerr(status, err_text);printf("%s \n",err_text);}
    array2=(float*)calloc(nrows,sizeof(float));
    ffgcv(fptr,TFLOAT,pcolnum,1,1,nrows,&nulval,array2,&anynul,&status);
    for (k=1;k<nrows;k++) {
      if (array[k]>1.5*508./array2[k]) {
	array[k]=array[k]/2.;
      }
    }
    free(array2);
  }

  fits_close_file(fptr,&status);

  //MAKE BINS
  minval=array[0];maxval=minval;
  for (k=1;k<=nrows;k++) {
    if (array[k]>maxval){maxval=array[k];}
    if (array[k]<minval){minval=array[k];}
  }    
  if ((*env).specmin!=-FLT_MAX) {minval=(*env).specmin;}
  if ((*env).specmax!=FLT_MAX) {maxval=(*env).specmax;}
  delt=(maxval-minval)/(float)sbin;
  //BIN DATA
  for (k=0;k<nrows;k++) {
    for (n=0;n<sbin;n++) {
      if ((array[k]>=minval+delt*n) && (array[k]<minval+delt*(n+1))) {
	*((*data).spectrum_d+n)+=1;
      }
    }
  }  
  free(array);

  // READ MODELS
  for (i=starti;i<stopi+1;i++) {
    status=0;
    j=i-starti;
    sprintf(tempstring,"spectrum_%i.fits+1",i);
    filename=tempstring;
    printf("Read: %s \n",filename);
    fits_open_file(&fptr,filename,READONLY,&status);
    if (status!=0) {ffgerr(status, err_text);printf("%s \n",err_text);}
    ffgnrw(fptr,&nrows,&status);
    sprintf(charptr,"wave"); //charptr=tempstring;
    ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
    if (status!=0) {ffgerr(status, err_text);printf("%s \n",err_text);}
    array=(float*)calloc(nrows,sizeof(float));
    ffgcv(fptr,TFLOAT,pcolnum,1,1,nrows,&nulval,array,&anynul,&status);

    if (rgsflag) {
      // RGS 2nd order
      sprintf(charptr,"ph");
      ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
      if (status!=0) {ffgerr(status, err_text);printf("%s \n",err_text);}
      array2=(float*)calloc(nrows,sizeof(float));
      ffgcv(fptr,TFLOAT,pcolnum,1,1,nrows,&nulval,array2,&anynul,&status);
      for (k=1;k<nrows;k++) {
	if (array[k]>1.5*508./array2[k]) {
	  array[k]=array[k]/2.;
	}
      }
      free(array2);
    }
    fits_close_file(fptr,&status);
    // BIN MODEL
    for (k=0;k<nrows;k++) {
      for (n=0;n<sbin;n++) {
	if ((array[k]>=minval+delt*n) && (array[k]<minval+delt*(n+1))) {
	  *((*data).spectrum_m+((int)sbin*j+n))+=1;
	}
      }
    }
    free(array);
  }

  // MALLOC EFFADATA
  for (i=starteffa;i<starteffa+100;i++) {
    status=0;
    fits_open_file(&fptr,filename,READONLY,&status);
    if (status!=0) {break;}
    fits_close_file(fptr,&status);
  }
  j=i-starteffa;
  if (j!=0) {
    (*data).spectrum_e=(float*)calloc(sbin*j,sizeof(float));
  }
  (*env).nspeceffa=j;

  // READ EFFADATA
  for (i=starteffa;i<starteffa+100;i++) {
    status=0;
    sprintf(tempstring,"spectrum_%i.fits+1",i);
    filename=tempstring;
    fits_open_file(&fptr,filename,READONLY,&status);
    if (status!=0) {break;}
    printf("Read: %s \n",filename);
    ffgnrw(fptr,&nrows,&status);
    sprintf(charptr,"wave"); //charptr=tempstring;
    ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
    array=(float*)calloc(nrows,sizeof(float));
    ffgcv(fptr,TFLOAT,pcolnum,1,1,nrows,&nulval,array,&anynul,&status);
    if (rgsflag) {
      // RGS 2nd order
      sprintf(charptr,"ph");
      ffgcnn(fptr,CASEINSEN,charptr,temps2,&pcolnum,&status);
      if (status!=0) {ffgerr(status, err_text);printf("%s \n",err_text);}
      array2=(float*)calloc(nrows,sizeof(float));
      ffgcv(fptr,TFLOAT,pcolnum,1,1,nrows,&nulval,array2,&anynul,&status);
      for (k=1;k<nrows;k++) {
	if (array[k]>1.5*508./array2[k]) {
	  array[k]=array[k]/2.;
	}
      }
      free(array2);
    }
    fits_close_file(fptr,&status);

    // BIN EFFAMODEL
    j=i-starteffa;
    for (k=0;k<nrows;k++) {
      for (n=0;n<sbin;n++) {
	if ((array[k]>=minval+delt*n) && (array[k]<minval+delt*(n+1))) {
	  *((*data).spectrum_e+((int)sbin*j+n))+=1;
	}
      }
    }
    free(array);
  }
  (*env).nspecs=stopi+1-starti;
  (*env).specmin=minval;
  (*env).specmax=maxval;
  

}


// ================= PLOT LUMINOSITY ======================
void plotlum(struct env_struct *env, struct data_struct *data, int seq)
{
  float xwid,ywid,bin,xbin,ybin;
  float phi_p,psi_p,phi_b,psi_b,phic,psic,phio,psio;
  int niter,nblobs,nparams,i,iter,iblob;
  int inorm, isigma, ibeta, irc, nmodpars;
  float norm, lnsigma, rc, beta, sigma;
  int xsize,ysize,x,y,xmi,xma,ymi,yma;
  int *mods;
  int **mmodpars;
  char filename[4096];
  float *grid, *pgrid, *sgrid, *agrid, *mgrid, *cgridl, *cgridh, *cgrids;
  float *phi, *psi;
  float avrg, sigsqr, *median, lim;
  int iphi, ipsi;
  int imod;
  FILE *testofile;
  
  struct region_struct *regions;
  int nregs, j, bad;
  float ra,dec;
  // GEOMETRY
  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  xbin=bin; ybin=bin;
  if ((*env).xbin!=0 && (*env).ybin!=0) {
    xbin=(*env).xbin; ybin=(*env).ybin;
  }
  phio=(*env).phio; psio=(*env).psio;
  phic=xwid/2.; psic=ywid/2.;
  // NO atthk.fits supplied / make -60 80 center
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    phic=phic-phio; psic=psic-psio;
  } 

  // EXCLUDE REGION STUFF
  regions=(struct region_struct*)malloc(100*sizeof(struct region_struct));
  makeregions((*env).regfile, regions, &nregs);
  if (nregs!=0) {
    printf("read %s , %i regions \n",(*env).regfile, nregs);
  }

  // MODEL STUFF
  mmodpars=(*env).mmodpars;
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  xsize=(int)rintf(xwid/xbin); ysize=(int)rintf(ywid/ybin);
  lim=(1-(float)((*env).clev)/100)/2.;
  //printf("LUM before mallocs \n");
  grid=(float*)malloc(xsize*ysize*sizeof(float));
  phi=(float*)malloc(nblobs*sizeof(float));
  psi=(float*)malloc(nblobs*sizeof(float));
  agrid=(float*)malloc(xsize*ysize*sizeof(float));
  mgrid=(float*)malloc(xsize*ysize*sizeof(float));
  cgridl=(float*)malloc(xsize*ysize*sizeof(float));
  cgridh=(float*)malloc(xsize*ysize*sizeof(float));
  cgrids=(float*)malloc(xsize*ysize*sizeof(float));
  sgrid=(float*)malloc(niter*xsize*ysize*sizeof(float));
  median=(float*)malloc(niter*sizeof(float));
  //float grid[xsize][ysize];
  //float phi[nblobs], psi[nblobs];
  printf("LUM after mallocs \n");

  if (strcmp((*env).modname,"spatpoi")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+2);
  } else if (strcmp((*env).modname,"beta")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    ibeta=*(mods+2); irc=*(mods+3);
    inorm=*(mods+4);
  } else {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+3);
    isigma=*(mods+2);
  }
  printf("LUM before iter \n");
  // START ITERATION LOOP
  for (iter=0;iter<niter;iter++) {
    for (x=0; x<xsize; x++) {
      for (y=0; y<ysize; y++) {*(grid+x*ysize+y)=0;}}
    //if we have multiple models in multmodel.txt
    //this will loop over those
    for (imod=0;imod<(*env).nmultmod;imod++) {
      if ((*env).nmultmod>1) {
	if (strcmp(*((*env).mmodname+imod),"spatpoi")==0) {
	  iphi=*(*(mmodpars+imod)+0);
	  ipsi=*(*(mmodpars+imod)+1);
	  inorm=*(*(mmodpars+imod)+2);
	} else if (strcmp(*((*env).mmodname+imod),"beta")==0) {
	  iphi=*(*(mmodpars+imod)+0);
	  ipsi=*(*(mmodpars+imod)+1);
	  ibeta=*(*(mmodpars+imod)+2);
	  irc=*(*(mmodpars+imod)+3);
	  inorm=*(*(mmodpars+imod)+4);
	} else {
	  iphi=*(*(mmodpars+imod)+0);
	  ipsi=*(*(mmodpars+imod)+1);
	  isigma=*(*(mmodpars+imod)+2);
	  inorm=*(*(mmodpars+imod)+3);
	}	
      }
      // --
      printf("after multmod \n");
      printf("%i %f %f %i %i \n",iter,phi,psi,iphi,ipsi); 
      rotatesky(env,data,iter,phi,psi,iphi,ipsi);
      printf("PLOTTING ITER: %i -- %i BLOBS  %i X %i \n", *((*env).numbers+iter), nblobs, xsize, ysize);
      for (iblob=0;iblob<nblobs;iblob++) {
	if (*(data->bad+(iter*nblobs+iblob))==1) {continue;}
	phi_b=*(phi+iblob); psi_b=*(psi+iblob);
	
	bad=0;
	for (j=0;j<nregs;j++) {
	  phipsi2radec(env,*(data->decon+(iter*nblobs*nparams+iblob*nparams+iphi)),*(data->decon+(iter*nblobs*nparams+iblob*nparams+ipsi)),&ra,&dec);
	  if (isinregion(ra,dec,*(regions+j))) {bad=1;}
	}	
	if (bad) {continue;}
	

	//printf("phib %f psib %f \n",phi_b,psi_b);
	/*phi_b=-151.25; psi_b=76.25;
	phipsi2radec(env,phi_b,psi_b,&ra,&dec);
	printf("1 ra %f dec %f \n",fabs((ra-338.66553)*3600.),fabs((dec+37.717636)*3600.));
	phi_b=-131.25; psi_b=187.5;
	phipsi2radec(env,phi_b,psi_b,&ra,&dec);
	printf("2 ra %f dec %f \n",fabs((ra-338.67718)*3600.),fabs((dec+37.746799)*3600.));
	phi_b=-646.875; psi_b=44.375;
	phipsi2radec(env,phi_b,psi_b,&ra,&dec);
	printf("2 ra %f dec %f \n",fabs((ra-338.80977)*3600.),fabs((dec+37.64286)*3600.));
	
	*/
	

	

	norm=*(data->decon+(iter*nblobs*nparams+iblob*nparams+inorm));
	if ((*env).fluxplot) {
	  norm=*(data->flux+(iter*nblobs*2+iblob*2+1));
	}
	// SPATPOI
	if (strcmp((*env).modname,"spatpoi")==0) {
	  x=(phi_b+phic)/xbin;
	  y=(psi_b+psic)/ybin;
	  if (x>=0 && x<xsize && y>=0 && y<ysize) {
	    *(grid+x*ysize+y)+=norm;
	  }
	// BETA
	} else if (strcmp((*env).modname,"beta")==0) {
	  printf("BETA MODEL: ");
	  beta=*(data->decon+(iter*nblobs*nparams+iblob*nparams+ibeta));
	  rc=*(data->decon+(iter*nblobs*nparams+iblob*nparams+irc));
	  //printf("params %f %f \n",beta,rc);
	  getsubgrid(phi_b,psi_b,2*log(rc),bin,phic,psic,xsize,ysize,&xmi,&xma,&ymi,&yma);
	  for (x=xmi;x<xma;x++) {
	    for (y=ymi;y<yma;y++) {
	      phi_p=x*xbin-phic;
	      psi_p=y*ybin-psic;
	      *(grid+x*ysize+y)+=norm*betamodel(phi_p,psi_p,phi_b,psi_b,beta,rc);
	    }
	  }  
	// SPATGAU 
	} else if (strcmp((*env).modname,"spatgau")==0) {
	  lnsigma=*(data->decon+(iter*nblobs*nparams+iblob*nparams+isigma));
	  getsubgrid(phi_b,psi_b,lnsigma,bin,phic,psic,xsize,ysize,&xmi,&xma,&ymi,&yma);
	  for (x=xmi;x<xma;x++) {
	    for (y=ymi;y<yma;y++) {
	      phi_p=x*xbin-phic;
	      psi_p=y*ybin-psic;
	      *(grid+x*ysize+y)+=norm*spatgau(phi_p,psi_p,phi_b,psi_b,lnsigma);
	    }
	  }  
	// SGAU   
	} else if (strcmp((*env).modname,"sgau")==0) {
	  lnsigma=*(data->decon+(iter*nblobs*nparams+iblob*nparams+isigma));
	  sigma=exp(lnsigma);
	  getsubgrid(phi_b,psi_b,lnsigma,bin,phic,psic,xsize,ysize,&xmi,&xma,&ymi,&yma);
	  for (x=xmi;x<xma;x++) {
	    for (y=ymi;y<yma;y++) {
	      phi_p=x*xbin-phic;
	      psi_p=y*ybin-psic;
	      if (sigma<bin) {
		*(grid+x*ysize+y)+=norm*grspatgau(&bin,&phi_p,&psi_p,&phi_b,&psi_b,&sigma);
	      } else {
		*(grid+x*ysize+y)+=norm*rspatgau(&phi_p,&psi_p,&phi_b,&psi_b,&sigma);
	      }
	    }
	  }
	} 
      }
    }
      
    if (seq) {
      printf("DO  SEQUENCE  %i - %i \n", *((*env).numbers), *((*env).numbers+iter));
      for (x=0;x<xsize;x++) {
	for (y=0;y<ysize;y++) {
	  *(sgrid+iter*xsize*ysize+x*ysize+y)=*(grid+x*ysize+y);
	}
      }
      if (iter!=0) {
	for (x=0;x<xsize;x++) {
	  for (y=0;y<ysize;y++) {
	    avrg=0;sigsqr=0;
	    for (i=0;i<iter;i++) {
	      avrg+=*(sgrid+i*xsize*ysize+x*ysize+y);
	      *(median+i)=*(sgrid+i*xsize*ysize+x*ysize+y);
	    }
	    for (i=0;i<iter;i++) {
	      sigsqr+=pow(*(sgrid+i*xsize*ysize+x*ysize+y)-avrg/((float)(iter+1)),2);
	    }
	    *(agrid+x*ysize+y)=avrg/((float)(iter+1));
	    mysort(median,iter+1);
	    *(mgrid+x*ysize+y)=*(median+(int)((float)(iter)/2));
	    *(cgridl+x*ysize+y)=*(median+((int)((float)(iter)*lim)));
	    *(cgridh+x*ysize+y)=*(median+((int)((float)(iter)*(1.-lim))));
	    *(cgrids+x*ysize+y)=*(cgridh+x*ysize+y)-*(cgridl+x*ysize+y);
	    if (x==xsize/2 && y==ysize/2 && iter==niter-1) {
	      
	      sprintf(filename,"distribution.%i",*((*env).numbers+iter));
	      testofile=fopen(filename,"w");
	      for (i=0;i<iter;i++) {
		fprintf(testofile,"%e \n",median[i]);
	      }
	      fprintf(testofile,"sigma %e \n",*(cgrids+x*ysize+y)/2.);
	      fprintf(testofile,"rsigma %e \n",sqrt(sigsqr/((float)(iter+1))));
	      fprintf(testofile,"avrg %e \n",avrg/((float)(iter+1)));
	      fprintf(testofile,"lim %e \n",lim);
	      fprintf(testofile,"lower %i,  upper %i \n",(int)((float)(iter)*lim), (int)((float)(iter)*(1.-lim)));
	      fprintf(testofile,"lower %e,  upper %e \n", *(cgridl+x*ysize+y),*(cgridh+x*ysize+y)); 
	      fclose(testofile);
	    }
	  }
	}
	if (seq==1 || seq==2 && iter==niter-1) { 
	  sprintf(filename,"Lum.%04i-%04i_ave.fits",*((*env).numbers),*((*env).numbers+iter));
	  plotfits(env, agrid, filename); 
	  sprintf(filename,"Lum.%04i-%04i_med.fits",*((*env).numbers),*((*env).numbers+iter));
	  plotfits(env, mgrid, filename); 
	  sprintf(filename,"Lum.%04i-%04i_clo.fits",*((*env).numbers),*((*env).numbers+iter));
	  plotfits(env, cgridl, filename);
	  sprintf(filename,"Lum.%04i-%04i_chi.fits",*((*env).numbers),*((*env).numbers+iter));
	  plotfits(env, cgridh, filename);
	  sprintf(filename,"Lum.%04i-%04i_csi.fits",*((*env).numbers),*((*env).numbers+iter));
	  plotfits(env, cgrids, filename);
	  
	}
      }
    }
    if (seq==0 || seq==1 || seq==2 && iter==niter-1) { 
      sprintf(filename,"Lum.%04i.fits",*((*env).numbers+iter));
      plotfits(env, grid, filename);
    }
  }

  free(grid);
  free(phi);free(psi);free(sgrid);
  free(agrid);free(mgrid);free(cgridl);free(cgridh);free(cgrids);
  free(median);
  
}

void pratiol(char *file1, char *file2, float R) {
  float xc0,yc0,Rap;
  char filename[4096], tempstring[100]; 
  long fpixel[2], nrows, naxes[2];
  int naxis, status, xsize, ysize, maxdim, i;
  fitsfile *fptr1, *fptr2;
  int nullis=0;
  float *grid, *gridt;
  double P[20];
  float xc, yc;
  FILE *outfile;

  outfile=fopen("pratol.txt","w");

  status=0; maxdim=2;
  *(fpixel)=1;*(fpixel+1)=1;
  
  fits_open_image(&fptr1, file1, 0, &status);
  //printf("status %i \n",status);
  fits_get_errstatus(status, tempstring);
  //printf("status %s \n",tempstring);
  if (status!=0) {
    printf("File does not exist! \n"); 
    return;
  }

  fits_open_image(&fptr2, file2, 0, &status);
  //printf("status %i \n",status);
  fits_get_errstatus(status, tempstring);
  //printf("status %s \n",tempstring);
  if (status!=0) {
    printf("File does not exist! \n"); 
    return;
  }
  
  fits_get_img_size(fptr1, maxdim, naxes, &status);
  //printf("naxes %i %i \n",naxes[0],naxes[1]);
  grid=(float*)calloc(naxes[0]*naxes[1],sizeof(float));
  gridt=(float*)calloc(naxes[0]*naxes[1],sizeof(float));
  

  fits_read_pix(fptr1, TFLOAT, fpixel, (naxes[0]*naxes[1]), &nullis, grid, &nullis, &status);
  //printf("status %i \n",status);
  fits_get_errstatus(status, tempstring);
  //printf("status %s \n",tempstring);

  //for (i=0;i<(naxes[0]*naxes[1]);i++) {
  //  printf("kkk %e \n",*(grid+i));
  //}
  xc=naxes[0]/2; yc=naxes[1]/2;
  pratio(naxes[0],naxes[1],grid,grid,P,&xc,&yc,R,0);

  fprintf(outfile,"%f %f \n",xc+1,yc+1);
  fprintf(outfile,"%.2e %.2e %.2e %.2e \n",P[1]/P[0],P[2]/P[0],P[3]/P[0],P[4]/P[0]);

  fits_get_img_size(fptr2, maxdim, naxes, &status);
  //printf("naxes %i %i \n",naxes[0],naxes[1]);
  //grid=(float*)calloc(naxes[0]*naxes[1],sizeof(float));
  
  fits_read_pix(fptr2, TFLOAT, fpixel, (naxes[0]*naxes[1]), &nullis, gridt, &nullis, &status);
  //printf("status %i \n",status);
  fits_get_errstatus(status, tempstring);
  //printf("status %s \n",tempstring);

  //for (i=0;i<(naxes[0]*naxes[1]);i++) {
  //  printf("kkk %e \n",*(grid+i));
  //}

  pratio(naxes[0],naxes[1],gridt,grid,P,&xc,&yc,R,1);
  fprintf(outfile,"%.2e %.2e %.2e %.2e \n",P[1]/P[0],P[2]/P[0],P[3]/P[0],P[4]/P[0]);


  fclose(outfile);

}

void pratio(int xsize, int ysize, float *grid, float *wgrid, double P[], float *xc, float *yc, double Rap, int flag) {
  
  double xc0,yc0;
  int no, i, x, y;
  double R, rx,ry,nr, v,vw;
  double a[5],b[5];
  double sina,cosa,sin2a,cos2a,sin3a,cos3a,sin4a,cos4a;
  float xwid,ywid,bin,xbin,ybin;
  char filename[4096];
  xc0=0;yc0=0;

  /*int n = 256*256;
  int t = 256;
  double *wdata = malloc(n*sizeof(double));
  int wx,wy;
  double *w2data = malloc(n*sizeof(double));
  double *w3data = malloc(n*sizeof(double));
  float *wfdata = malloc(n*sizeof(float));*/
  
  //size_t *p = malloc(n*sizeof(size_t));
  //gsl_wavelet *w;
  //gsl_wavelet_workspace *work;
  //w = gsl_wavelet_alloc(gsl_wavelet_daubechies, 4);
  //work = gsl_wavelet_workspace_alloc(n);


  /*for (x=0; x<xsize; x++) {
    for (y=0; y<ysize; y++) {
      *(grid+x*ysize+y)=0.;
    }
  }

  //genbeta(env, grid, 45.,45.,0.7, 5., 1., 45.);
  //genbeta(env, grid, 45.,55.,0.7, 5., 1., 45.);
  //genbeta(env, grid, 55.,45.,0.7, 5., 1., 45.);
  genbeta(env, grid, 55.,55.,0.7, 10000., 1., 45.);
  

  sprintf(filename,"Beta1.fits");
  plotfits(env, grid, filename);
  */

  //printf("RAP %f \n",Rap);
  //xc=((float)xsize)/2.-10; yc=((float)ysize)/2.-10;
  //printf("0 xc %f  yc %f \n",*xc,*yc);
  if (!flag) {
    while (*xc!=xc0 || *yc!=yc0) {
      rx=0;ry=0;nr=0;
      /*if (xc>(float)xsize-Rap) {xc=(float)xsize-Rap;}
	if (yc>(float)ysize-Rap) {yc=(float)ysize-Rap;}
	if (xc<Rap) {xc=Rap;}
	if (yc<Rap) {yc=Rap;}*/
      xc0=*xc; yc0=*yc;
      for (x=0; x<xsize; x++) {
	for (y=0; y<ysize; y++) {
	  
	  //v=log10(*(grid+x*ysize+y))+10.;
	  v=*(grid+x*ysize+y);

	  R=sqrt(pow((float)x-*xc,2)+pow((float)y-*yc,2));
	      
	  if (R>Rap) {continue;}
	  nr+=v;
	  rx+=(float)x*v; ry+=(float)y*v;
	}
      }
      //printf("nr %e \n",nr);
      *xc=rx/nr;
      *yc=ry/nr;
      //printf("1 xc %f  yc %f \n",*xc,*yc);
    }
  }

  for (i=0;i<5;i++) {a[i]=0; b[i]=0.;}
  vw=0;
  for (x=0; x<xsize; x++) {
    for (y=0; y<ysize; y++) {
      //printf("%i \n",i);
      //printf("%f %f \n",x,y);
      R=sqrt(pow((float)x-*xc,2)+pow((float)y-*yc,2));
      v=*(grid+x*ysize+y);
      if (flag) {
	v=(*(grid+x*ysize+y))*(*(wgrid+x*ysize+y));
      }

      /*if (x-(int)*xc+128>=0 && x-(int)*xc<128 && \
	  y-(int)*yc+128>=0 && y-(int)*yc<128) {
	//printf("xy %i %i \n",x,y);
	*(wdata+(x-(int)*xc+128)*t+(y-(int)*yc+128))=v;
      }*/
      //printf("wxwy %i %i \n",x-(int)*xc+128 ,y-(int)*yc+128 );

      if (R>Rap || R==0) {continue;}
      //v=log10(*(grid+x*ysize+y))+10.;
      if (flag) {
	vw+=(*(wgrid+x*ysize+y));
      }

      
      cosa=((float)x-*xc)/R; sina=((float)y-*yc)/R;
      cos2a=1-2*pow(sina,2);
      sin2a=2*sina*cosa;
      cos3a=4*pow(cosa,3)-3*cosa;
      sin3a=3*sina-4*pow(sina,3);
      cos4a=8*pow(cosa,4)-8*pow(cosa,2)+1;
      sin4a=4*sina*cosa-8*pow(sina,3)*cosa;

      a[0]+=v;
      a[1]+=v*pow(R,1)*cosa;
      b[1]+=v*pow(R,1)*sina;
      a[2]+=v*pow(R,2)*cos2a;
      b[2]+=v*pow(R,2)*sin2a;
      a[3]+=v*pow(R,3)*cos3a;
      b[3]+=v*pow(R,3)*sin3a;
      a[4]+=v*pow(R,4)*cos4a;
      b[4]+=v*pow(R,4)*sin4a;
    }
  }
  if (flag) {
    a[0]=a[0]/vw; a[1]=a[1]/vw; a[2]=a[2]/vw; a[3]=a[3]/vw; a[4]=a[4]/vw;
    b[1]=b[1]/vw; b[2]=b[2]/vw; b[3]=b[3]/vw; b[4]=b[4]/vw;
  }
    
  P[0]=pow(a[0]*log(Rap),2);
  for (i=1;i<5;i++) {
    P[i]=1/(2*pow((double)i,2)*pow(Rap,2*(double)i))*(pow(a[i],2)+pow(b[i],2));
  }
  //printf("Powers: P0 %.5e  P1 %.5e  P2 %.5e  P3 %.5e  P4 %.5e \n",P[0],P[1],P[2],P[3],P[4]);
  //printf("P-ratios: P1/P0 %.0e  P2/P0 %.0e  P3/P0 %.0e  P4/P0 %.0e \n",P[1]/P[0],P[2]/P[0],P[3]/P[0],P[4]/P[0]);

  
  /* struct env_struct *env;
  env=(struct env_struct*)malloc(20*sizeof(float)+17*sizeof(int)+8*sizeof(int*)+2*sizeof(int**)+1*sizeof(float*)+1*sizeof(char***)+2*sizeof(char**)+2*sizeof(char*));
  (*env).xwid=t*2; (*env).ywid=t*2; (*env).bin=2;
  (*env).xbin=0; (*env).ybin=0;
  (*env).posra=0; (*env).posdec=0;
  (*env).posang=0; 
  (*env).phio=-60; (*env).psio=80; */

  //sprintf(filename,"notrans%i.fits",flag);
  //for (i=0;i<n;i++) {wfdata[i]=(float)wdata[i];}
  //plotfits(env,wfdata,filename);

  //gsl_wavelet2d_transform(w, wdata, t,t,t, 1,work);

  //sprintf(filename,"trans%i.fits",flag);
  //for (i=0;i<n;i++) {wfdata[i]=(float)wdata[i];}
  //plotfits(env,wfdata,filename);

  //for (i=0; i<n; i++) {
  //  *(w2data+i)=fabs(*(wdata+i));
  //}
  //gsl_sort_index (p, w2data, 1, n);

  //for (i=n-1; i>n-6; i--) {
  //  for (x=0; x<t; x++) {
  //    for (y=0; y<t; y++) {
  //	if (p[i]==x*t+y) {
  //	  printf("W%i: %i,%i  %e \n",p[i],x,y,wdata[p[i]]);
  //	}
  //   }
  //  }
  //}

  
  //gsl_wavelet2d_transform(w, wdata, t,t,t,-1, work);
  //sprintf(filename,"invtrans%i.fits",flag);
  //for (i=0;i<n;i++) {wfdata[i]=(float)wdata[i];}
  //plotfits(env,wfdata,filename);


}



void genbeta(struct env_struct *env, float *grid, float xc, float yc, float beta, float rc, float elong, float angle) {

  float xwid,ywid,bin,xbin,ybin,xp,yp;
  int xsize,ysize,x,y;

  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  xbin=bin; ybin=bin;
  if ((*env).xbin!=0 && (*env).ybin!=0) {
    xbin=(*env).xbin; ybin=(*env).ybin;
  }
  xsize=(int)rintf(xwid/xbin); ysize=(int)rintf(ywid/ybin);

  //xc=((float)xsize)/2.; yc=((float)ysize)/2.;
 
  for (x=0; x<xsize; x++) {
    for (y=0; y<ysize; y++) {

      xp=xc+((x-xc)*cos(angle/180.*PI)-(y-yc)*sin(angle/180.*PI))/elong;
      yp=yc+(x-xc)*sin(angle/180.*PI)+(y-yc)*cos(angle/180.*PI);

      *(grid+x*ysize+y)+=betamodel(xp,yp,xc,yc,beta,rc);
    }
  }

}


//====================== PLOT ANY PARAMETER ========================
void plotpar(struct env_struct *env, struct data_struct *data, int par, int seq)
{
  float xwid,ywid,bin;
  float phi_p,psi_p,phi_b,psi_b,phic,psic;
  int niter,nblobs,nparams,i,iter,iblob;
  int inorm, isigma,nmodpars;
  float norm, lnsigma, parval;
  int xsize,ysize,x,y,xmi,xma,ymi,yma;
  int *mods;
  char filename[4096];
  char **parnames;
  float *grid, *pgrid, *sgrid, *agrid, *mgrid, *cgridl, *cgridh, *cgrids;
  float *phi, *psi;
  float avrg, *median, lim;
  int nnans, flipper=0;
  float psio, phio, rc, beta, sigma;
  int iphi, ipsi, irc, ibeta;
  int imod, t, ifound;
  struct region_struct *regions;
  int nregs, j, bad;
  float ra,dec;
  float spatnorm;
  
  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  phio=(*env).phio; psio=(*env).psio;
  phic=xwid/2.; psic=ywid/2.;
  
  // NO atthk.fits supplied / make -60 80 center
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    phic=phic-phio; psic=psic-psio;
  } 

  // EXCLUDE REGION STUFF
  regions=(struct region_struct*)malloc(100*sizeof(struct region_struct));
  makeregions((*env).regfile, regions, &nregs);
  if (nregs!=0) {
    printf("read %s , %i regions \n",(*env).regfile, nregs);
  }
  
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  if (par<0 || par>=(*env).npars) {return;}
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  xsize=(int)rintf(xwid/bin); ysize=(int)rintf(ywid/bin);

  parnames=(*env).parnames;
  lim=(1-(float)((*env).clev)/100)/2.;
  //printf("lim %f \n",lim);
  pgrid=(float*)malloc(xsize*ysize*sizeof(float));
  grid=(float*)malloc(xsize*ysize*sizeof(float));
  agrid=(float*)malloc(xsize*ysize*sizeof(float));
  mgrid=(float*)malloc(xsize*ysize*sizeof(float));
  cgridl=(float*)malloc(xsize*ysize*sizeof(float));
  cgridh=(float*)malloc(xsize*ysize*sizeof(float));
  cgrids=(float*)malloc(xsize*ysize*sizeof(float));
  sgrid=(float*)malloc(niter*xsize*ysize*sizeof(float));
  phi=(float*)malloc(nblobs*sizeof(float));
  psi=(float*)malloc(nblobs*sizeof(float));
  median=(float*)malloc(niter*sizeof(float));

  if (strcmp((*env).modname,"spatpoi")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+2);
  } else if (strcmp((*env).modname,"beta")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    ibeta=*(mods+2); irc=*(mods+3);
    inorm=*(mods+4);
  } else {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+3);
    isigma=*(mods+2);
  }

  //iphi=*(mods+0); ipsi=*(mods+1);
  //inorm=*(mods+(nmodpars-1));
  //isigma=*(mods+2);
  //printf("nmodpars %i \n",nmodpars);
  //printf("%i %i %i %i \n",inorm,iphi,ipsi,isigma);


  if (strcmp((*env).modname,"beta")==0) {
    ibeta=*(mods+2); irc=*(mods+3);
  }



  printf("PLOTTING FOR %s \n",*(parnames+par));

  for (iter=0;iter<niter;iter++) {
    for (x=0; x<xsize; x++) {
      for (y=0; y<ysize; y++) {*(grid+x*ysize+y)=0;*(pgrid+x*ysize+y)=0;}}
    //if we have multiple models in multmodel.txt
    //this will loop over those
    for (imod=0;imod<(*env).nmultmod;imod++) {
      if ((*env).nmultmod>1) {
	iphi=*(*((*env).mmodpars+imod)+0);
	ipsi=*(*((*env).mmodpars+imod)+1);
	isigma=*(*((*env).mmodpars+imod)+2);
	inorm=*(*((*env).mmodpars+imod)+3);
	if (strcmp(*((*env).mmodname+imod),"beta")==0) {
	  iphi=*(*((*env).mmodpars+imod)+0);
	  ipsi=*(*((*env).mmodpars+imod)+1);
	  ibeta=*(*((*env).mmodpars+imod)+2);
	  irc=*(*((*env).mmodpars+imod)+3);
	  inorm=*(*((*env).mmodpars+imod)+4);
	}

	ifound=0;
	//printf("trying to get parameter from parnames+par\n");
	//printf("nmpars+imod %i \n",*((*env).mnpars+imod));
	for (t=0;t<*((*env).mnpars+imod);t++) {
	  //printf("t %i \n",t);
	  //printf("t %i (mparnames+imod)+t %s \n",t,*(*((*env).mparnames+imod)+t));
	  if (strcmp(*(*((*env).mparnames+imod)+t),*(parnames+par))==0) {
	    par=*(*((*env).mparnums+imod)+t); ifound=1;
	    printf("%s  %i \n",*(*((*env).mparnames+imod)+t),par);
	  }
	}
	if (ifound==0) {continue;}
      }
      // -----------------------------------
      
      rotatesky(env,data,iter,phi,psi,iphi,ipsi);
      printf("PLOTTING ITER: %i -- %i BLOBS  %i X %i \n", *((*env).numbers+iter), nblobs, xsize, ysize);
      for (iblob=0;iblob<nblobs;iblob++) {
	//printf("BLOB %i \n",iblob);
	if (*(data->bad+(iter*nblobs+iblob))==1) {continue;}
	bad=0;
	for (j=0;j<nregs;j++) {
	  phipsi2radec(env,*(data->decon+(iter*nblobs*nparams+iblob*nparams+iphi)),*(data->decon+(iter*nblobs*nparams+iblob*nparams+ipsi)),&ra,&dec);
	  if (isinregion(ra,dec,*(regions+j))) {bad=1;}
	}	
	if (bad) {continue;}

	phi_b=phi[iblob]; psi_b=psi[iblob];
	//if (iblob==0) {printf("PHI PSI %f %f \n",phi_b,psi_b);}
	parval=*(data->decon+(iter*nblobs*nparams+iblob*nparams+par));
	//if (iblob==0) {printf("parval %f \n",parval);}
	// This is for making maps of the sigma of a param
	if ((*env).sigmaplot==1) {
	  parval=*(data->sigma+(iter*nblobs*nparams+iblob*nparams+par));
	}
	norm=*(data->decon+(iter*nblobs*nparams+iblob*nparams+inorm));
	//if (iblob==0) {printf("norm %e \n",norm);}
	if ((*env).fluxplot) {
          norm=*(data->flux+(iter*nblobs*2+iblob*2+1));
        }
	
	//if (iblob==0) {printf("norm %e \n",norm);}
	if (strcmp((*env).modname,"spatgau")==0) {
	  lnsigma=*(data->decon+(iter*nblobs*nparams+iblob*nparams+isigma));
	  sigma=exp(lnsigma);

	  getsubgrid(phi_b,psi_b,lnsigma,bin,phic,psic,xsize,ysize,&xmi,&xma,&ymi,&yma);
	  for (x=xmi;x<xma;x++) {
	    for (y=ymi;y<yma;y++) {
	      //printf("X %i Y %i BL %i \n",x,y,iblob);
	      phi_p=x*bin-phic;
	      psi_p=y*bin-psic;
	      *(grid+x*ysize+y)+=norm*spatgau(phi_p,psi_p,phi_b,psi_b,lnsigma);
	      *(pgrid+x*ysize+y)+=norm*parval*spatgau(phi_p,psi_p,phi_b,psi_b,lnsigma);
	    }
	  } 
	} else if (strcmp((*env).modname,"sgau")==0) {
	  lnsigma=*(data->decon+(iter*nblobs*nparams+iblob*nparams+isigma));
	  sigma=exp(lnsigma);
	  
	  getsubgrid(phi_b,psi_b,lnsigma,bin,phic,psic,xsize,ysize,&xmi,&xma,&ymi,&yma);	  
	  for (x=xmi;x<xma;x++) {
	    for (y=ymi;y<yma;y++) {
	      //printf("X %i Y %i BL %i \n",x,y,iblob);
	      phi_p=x*bin-phic;
	      psi_p=y*bin-psic;
	      if (sigma<bin) {
                spatnorm=grspatgau(&bin,&phi_p,&psi_p,&phi_b,&psi_b,&sigma);
              } else {
                spatnorm=rspatgau(&phi_p,&psi_p,&phi_b,&psi_b,&sigma);
              }

	      *(grid+x*ysize+y)+=norm*spatnorm;
	      *(pgrid+x*ysize+y)+=norm*parval*spatnorm;
	    }
	  }	  
	} else if (strcmp((*env).modname,"beta")==0) {
          printf("BETA MODEL: ");
          beta=*(data->decon+(iter*nblobs*nparams+iblob*nparams+ibeta));
          rc=*(data->decon+(iter*nblobs*nparams+iblob*nparams+irc));
          printf("params %f %f \n",beta,rc);
          getsubgrid(phi_b,psi_b,2*log(rc),bin,phic,psic,xsize,ysize,&xmi,&xma,&ymi,&yma);
          for (x=xmi;x<xma;x++) {
            for (y=ymi;y<yma;y++) {
              phi_p=x*bin-phic;
              psi_p=y*bin-psic;
              *(grid+x*ysize+y)+=norm*betamodel(phi_p,psi_p,phi_b,psi_b,beta,rc);
              *(pgrid+x*ysize+y)+=norm*parval*betamodel(phi_p,psi_p,phi_b,psi_b,beta,rc);
            }
          }
	}
      }
    }

    for (x=0;x<xsize;x++) {
      for (y=0;y<ysize;y++) {
	*(pgrid+x*ysize+y)=*(pgrid+x*ysize+y)/(*(grid+x*ysize+y));
      }
    }
    // IF SEQ is FLAGGED do AVERAGES and MEDIANS and CONF
    if (seq) {
      printf("DO SEQUENCE %i - %i \n", *((*env).numbers), *((*env).numbers+iter));
      for (x=0;x<xsize;x++) {
	for (y=0;y<ysize;y++) {
	  *(sgrid+iter*xsize*ysize+x*ysize+y)=*(pgrid+x*ysize+y);
	}
      }
      if (iter!=0) {
	for (x=0;x<xsize;x++) {
	  for (y=0;y<ysize;y++) {
	    avrg=0;
	    nnans=0;
	    for (i=0;i<iter+1;i++) {
	      // check and exclude NaN:s
	      if (isnan(*(sgrid+i*xsize*ysize+x*ysize+y))) {nnans+=1;} 
	      else {avrg+=*(sgrid+i*xsize*ysize+x*ysize+y);}
	      median[i]=*(sgrid+i*xsize*ysize+x*ysize+y);
	      if (isnan(median[i])) {
		if (flipper) {median[i]=FLT_MAX;flipper=0;}
		else {median[i]=-FLT_MAX;flipper=1;}
	      }
	    }
	    //printf("AVG %f \n",avrg);
	    
	    *(agrid+x*ysize+y)=avrg/((float)(iter+1-nnans));
	    mysort(median,iter+1);
	    *(mgrid+x*ysize+y)=*(median+(int)((float)(iter)/2));
	    *(cgridl+x*ysize+y)=*(median+((int)((float)(iter)*lim)));
	    *(cgridh+x*ysize+y)=*(median+((int)((float)(iter)*(1.-lim))));
	    *(cgrids+x*ysize+y)=*(cgridh+x*ysize+y)-*(cgridl+x*ysize+y);
	    //printf("LO %i \n",((int)((float)(iter)*lim)));
	    //printf("HI %i \n",((int)((float)(iter)*(1.-lim))));
	    //printf("IT %i \n",iter+1);
	  }
	}
	//for (i=0;i<iter+1;i++) {
	//  printf("MED%i %f \n",i,*(median+i));
	//}
	if (seq==1 || seq==2 && iter==niter-1) { 
	  sprintf(filename,"%s.%04i-%04i_ave.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  plotfits(env, agrid, filename);
	  sprintf(filename,"%s.%04i-%04i_med.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  plotfits(env, mgrid, filename);
	  sprintf(filename,"%s.%04i-%04i_clo.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  plotfits(env, cgridl, filename);
	  sprintf(filename,"%s.%04i-%04i_chi.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  plotfits(env, cgridh, filename);
	  sprintf(filename,"%s.%04i-%04i_csi.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	plotfits(env, cgrids, filename);
	}
      }
    }
    // JUST PLOT THE SINGLE ITER
    if (seq==0 || seq==1 || seq==2 && iter==niter-1) { 
      sprintf(filename,"%s.%04i.fits",*(parnames+par),*((*env).numbers+iter));
      plotfits(env, pgrid, filename);
    }
  }
  free(median);
  free(grid);free(pgrid);
  free(phi);free(psi);free(sgrid);
  free(agrid);free(mgrid);free(cgridl);free(cgridh);free(cgrids);
}


//====================== PLOT ANY PARAMETER ========================
void plotrad(struct env_struct *env, struct data_struct *data, int par, int seq){
  float xwid,ywid,bin;
  float phi_p,psi_p,phi_b,psi_b,phic,psic;
  int niter,nblobs,nparams,i,iter,iblob;
  int inorm, isigma,nmodpars;
  float norm, lnsigma, parval, sigma;
  int xsize,ysize,x,y,xmi,xma,ymi,yma;
  int *mods;
  char filename[4096],title[4096],xaxis[4096],yaxis[4096];
  char **parnames;
  float *rad, *prad, *srad, *arad, *mrad, *cradl, *cradh, *crads;
  float *phi, *psi;//, *radius;
  float avrg, *median, lim;
  int nnans, flipper=0;
  float psio, phio;
  float r,rmax;
  int rsize,rbin;
  int iphi, ipsi, irc, ibeta;
  float spatnorm;

  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  phio=(*env).phio; psio=(*env).psio;
  phic=xwid/2.; psic=ywid/2.;
  
  // NO atthk.fits supplied / make -60 80 center
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    phic=phic-phio; psic=psic-psio;
  } 
  
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  if (par<0 || par>=(*env).npars) {return;}
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  xsize=(int)rintf(xwid/bin); ysize=(int)rintf(ywid/bin);
  rsize=20;
  rmax=(xwid+ywid)/4;

  parnames=(*env).parnames;
  lim=(1-(float)((*env).clev)/100)/2.;
  //printf("lim %f \n",lim);

  prad=(float*)malloc(rsize*sizeof(float));
  rad=(float*)malloc(rsize*sizeof(float));
  arad=(float*)malloc(rsize*sizeof(float));
  mrad=(float*)malloc(rsize*sizeof(float));
  cradl=(float*)malloc(rsize*sizeof(float));
  cradh=(float*)malloc(rsize*sizeof(float));
  crads=(float*)malloc(rsize*sizeof(float));
  srad=(float*)malloc(niter*rsize*sizeof(float));
  //radius=(float*)malloc(rsize*sizeof(float));
  phi=(float*)malloc(nblobs*sizeof(float));
  psi=(float*)malloc(nblobs*sizeof(float));
  median=(float*)malloc(niter*sizeof(float));

  sprintf(xaxis,"Radius");
  sprintf(yaxis,*(parnames+par));

  //for (i=0;i<rsize;i++) {
  //  *(radius+i)=((float)(i)+0.5)*rmax/(float)rsize;
  //}
  rsize=11;
  float radius[]={15, 25, 35, 47.5, 60, 75, 95, 125, 165, 230, 350};


  if (strcmp((*env).modname,"spatpoi")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+2);
  } else if (strcmp((*env).modname,"beta")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    ibeta=*(mods+2); irc=*(mods+3);
    inorm=*(mods+4);
  } else {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+3);
    isigma=*(mods+2);
  }
  //iphi=*(mods+0); ipsi=*(mods+1);
  //inorm=*(mods+(nmodpars-1));
  //isigma=*(mods+2);
  printf("PLOTTING FOR %s \n",*(parnames+par));

  for (iter=0;iter<niter;iter++) {
    for (x=0; x<rsize; x++) {*(rad+x)=0;*(prad+x)=0;}
    rotatesky(env,data,iter,phi,psi,iphi,ipsi);
    printf("PLOTTING RADIAL: %i -- %i BLOBS  %i: %i X %i \n", *((*env).numbers+iter), nblobs, rsize, xsize, ysize);
    for (iblob=0;iblob<nblobs;iblob++) {
      if (*(data->bad+(iter*nblobs+iblob))==1) {continue;}
      phi_b=phi[iblob]; psi_b=psi[iblob];
      //printf("PHI PSI %f %f \n",phi_b,psi_b);
      lnsigma=*(data->decon+(iter*nblobs*nparams+iblob*nparams+isigma));
      sigma=exp(lnsigma);
      parval=*(data->decon+(iter*nblobs*nparams+iblob*nparams+par));
      // This is for making maps of the sigma of a param
      if ((*env).sigmaplot==1) {
	parval=*(data->sigma+(iter*nblobs*nparams+iblob*nparams+par));
      }
      norm=*(data->decon+(iter*nblobs*nparams+iblob*nparams+inorm));
      if ((*env).fluxplot) {
	norm=*(data->flux+(iter*nblobs*2+iblob*2+1));
      }

      getsubgrid(phi_b,psi_b,lnsigma,bin,phic,psic,xsize,ysize,&xmi,&xma,&ymi,&yma);

      if (strcmp((*env).modname,"spatgau")==0) {
	for (x=xmi;x<xma;x++) {
	  for (y=ymi;y<yma;y++) {
	    //printf("X %i Y %i BL %i \n",x,y,iblob);
	    phi_p=x*bin-phic;
	    psi_p=y*bin-psic;
	    r=sqrt(phi_p*phi_p+psi_p*psi_p);
	    rbin=(int)(r/rmax*(float)rsize);
	    for (i=0;i<rsize;i++) {if (r<*(radius+i)) {rbin=i;break;}}
	    if (rbin<rsize) {
	      *(rad+rbin)+=norm*spatgau(phi_p,psi_p,phi_b,psi_b,lnsigma);
	      *(prad+rbin)+=norm*parval*spatgau(phi_p,psi_p,phi_b,psi_b,lnsigma);
	    }
	  }
	}
      } else if (strcmp((*env).modname,"sgau")==0) {
	for (x=xmi;x<xma;x++) {
	  for (y=ymi;y<yma;y++) {
	    //printf("X %i Y %i BL %i \n",x,y,iblob);
	    phi_p=x*bin-phic;
	    psi_p=y*bin-psic;
	    r=sqrt(phi_p*phi_p+psi_p*psi_p);
	    rbin=(int)(r/rmax*(float)rsize);
	    for (i=0;i<rsize;i++) {if (r<*(radius+i)) {rbin=i;break;}}
	    if (rbin<rsize) {
	      if (sigma<bin) {
                spatnorm=grspatgau(&bin,&phi_p,&psi_p,&phi_b,&psi_b,&sigma);
              } else {
                spatnorm=rspatgau(&phi_p,&psi_p,&phi_b,&psi_b,&sigma);
              }

	      *(rad+rbin)+=norm*spatnorm;
	      *(prad+rbin)+=norm*parval*spatnorm;
	    }
	  }
	}
      }
  
    }
    for (x=0;x<rsize;x++) {
      
      *(prad+x)=*(prad+x)/(*(rad+x));
      printf("prad %e  rad %e \n",*(prad+x),*(rad+x));
    }
    // IF SEQ is FLAGGED do AVERAGES and MEDIANS and CONF
    if (seq) {
      printf("DO SEQUENCE %i - %i \n", *((*env).numbers), *((*env).numbers+iter));
      for (x=0;x<rsize;x++) {
	*(srad+iter*rsize+x)=*(prad+x);
      }
      if (iter!=0) {
	for (x=0;x<rsize;x++) {
	  avrg=0;
	  nnans=0;
	  for (i=0;i<iter+1;i++) {
	    // check and exclude NaN:s
	    if (isnan(*(srad+i*rsize+x))) {nnans+=1;} 
	    else {avrg+=*(srad+i*rsize+x);}
	    median[i]=*(srad+i*rsize+x);
	    if (isnan(median[i])) {
	      if (flipper) {median[i]=FLT_MAX;flipper=0;}
	      else {median[i]=-FLT_MAX;flipper=1;}
	    }
	  }
	  //printf("AVG %f \n",avrg);
	  
	  *(arad+x)=avrg/((float)(iter+1-nnans));
	  mysort(median,iter+1);
	  *(mrad+x)=*(median+(int)((float)(iter)/2));
	  *(cradl+x)=*(median+((int)((float)(iter)*lim)));
	  *(cradh+x)=*(median+((int)((float)(iter)*(1.-lim))));
	  *(crads+x)=*(cradh+x)-*(cradl+x);
	  //printf("LO %i \n",((int)((float)(iter)*lim)));
	  //printf("HI %i \n",((int)((float)(iter)*(1.-lim))));
	  //printf("IT %i \n",iter+1);
	}
	
	//for (i=0;i<iter+1;i++) {
	//  printf("MED%i %f \n",i,*(median+i));
	//}
	if (seq==1 || seq==2 && iter==niter-1) { 
	  sprintf(filename,"%s.%04i-%04i_arad.ps",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  radplot(rsize,radius,arad,cradl,cradh,xaxis,yaxis,filename,filename);
	  sprintf(filename,"%s.%04i-%04i_mrad.ps",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
	  radplot(rsize,radius,mrad,cradl,cradh,xaxis,yaxis,filename,filename);
	}
      }
    }
    // JUST PLOT THE SINGLE ITER
    if (seq==0 || seq==1 || seq==2 && iter==niter-1) { 
      sprintf(filename,"%s.%04i_rad.ps",*(parnames+par),*((*env).numbers+iter));
      radplot(rsize,radius,prad,prad,prad,xaxis,yaxis,filename,filename);
    }
  }
  free(rad);free(prad);
  free(phi);free(psi);free(srad);
  free(arad);free(mrad);free(cradl);free(cradh);free(crads);
  free(median);

}

int radplot(int n,float *x,float *y,float *errl, float *errh, char *xaxis, char *yaxis, char *title,char *filename){
  PLFLT *xf, *yf, *errlf, *errhf;
  PLFLT miny, maxy, minx, maxx;
  int i;

  xf=(PLFLT*)malloc(n*sizeof(PLFLT));
  yf=(PLFLT*)malloc(n*sizeof(PLFLT));
  errlf=(PLFLT*)malloc(n*sizeof(PLFLT));
  errhf=(PLFLT*)malloc(n*sizeof(PLFLT));
  miny=FLT_MAX; maxy=-FLT_MAX;
  minx=FLT_MAX; maxx=-FLT_MAX;

  for (i=0;i<n;i++) {
    *(xf+i)=(PLFLT)log10(*(x+i));
    *(yf+i)=(PLFLT)(*(y+i));
    *(errlf+i)=(PLFLT)(*(errl+i));
    *(errhf+i)=(PLFLT)(*(errh+i));
    if (*(xf+i)>maxx) {maxx=*(xf+i);}
    if (*(yf+i)>maxy) {maxy=*(yf+i);}
    if (*(xf+i)<minx) {minx=*(xf+i);}
    if (*(yf+i)<miny) {miny=*(yf+i);}
  }
  plsdev("psc");
  plscol0(0,255,255,255);
  plscol0(1,150,0,0);
  plscol0(2,0,150,0);
  plscol0(3,0,0,150);
  plscol0(4,0,0,0);
  plsfnam(filename);
    
  plinit();
  plbop();
  pladv(0);
  plvpor(0.1, 0.9, 0.1, 0.9);
  plwind(minx*0.9, maxx*1.1, miny*0.9, maxy*1.1);
  plcol0(4);
  plschr(4.,1.0);
  plbox("bcstnl", 0.0, 0, "bcstn", 0.0, 0);
  pllab(xaxis,yaxis,title);
  //for (i=0;i<n;i++) {
  plcol0(3);plwid(2);
  plsym(n,xf,yf,1);
  plerry(n,xf,errlf,errhf);
  plwid(1);
  pleop();
  plend();
  
  free(xf); free(yf);
  free(errlf); free(errhf);

}

//=================== PLOT FULL 3D PARAMETER SPACE ========================
void plotrange(struct env_struct *env, struct data_struct *data, int par, int seq)
{
  float xwid,ywid,bin;
  float phi_p,psi_p,phi_b,psi_b,phic,psic;
  int niter,nblobs,nparams,i,iter,iblob,j,k,kk,p;
  int inorm, isigma,nmodpars;
  float norm, lnsigma, parval, sigma;
  int xsize,ysize,x,y,xmi,xma,ymi,yma;
  int *mods;
  char filename[4096];
  char **parnames;
  float *karbins, *karbinst, *isgrid; 
  float *sgrid; 
  float *agrid, *mgrid, *cgridl, *cgridh, *cgrids;
  float *tmogrid, *imogrid, *imogrids;
  float *iwogrid, *iwogrids;
  float *phi, *psi;
  float avrg, *imedian, *median, sum, ksum, lim, vmin, vmax, delt;
  int nnans, flipper=0;
  int pbins;
  float phio, psio, *v2bins; 
  int iphi, ipsi, it, ibeta, irc;
  float mode, clow, chigh;
 
  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  xsize=(int)rintf(xwid/bin); ysize=(int)rintf(ywid/bin);
  pbins=(*env).pbin;
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  agrid=(float*)malloc(xsize*ysize*sizeof(float));
  sgrid=(float*)calloc(pbins*xsize*ysize,sizeof(float));
  phi=(float*)malloc(nblobs*sizeof(float));
  psi=(float*)malloc(nblobs*sizeof(float));
  median=(float*)malloc(pbins*sizeof(float));
  imedian=(float*)malloc(niter*sizeof(float));

  phio=(*env).phio; psio=(*env).psio;
  phic=xwid/2.; psic=ywid/2.;
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  parnames=(*env).parnames;
  lim=(1-(float)((*env).clev)/100)/2.;
  
  if (strcmp((*env).modname,"spatpoi")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+2);
  } else if (strcmp((*env).modname,"beta")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    ibeta=*(mods+2); irc=*(mods+3);
    inorm=*(mods+4);
  } else {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+3);
    isigma=*(mods+2);
  }

  //iphi=*(mods+0); ipsi=*(mods+1); inorm=*(mods+(nmodpars-1));
  //isigma=*(mods+2);

  mgrid=(float*)malloc(xsize*ysize*sizeof(float));
  cgridl=(float*)malloc(xsize*ysize*sizeof(float));
  cgridh=(float*)malloc(xsize*ysize*sizeof(float));
  cgrids=(float*)malloc(xsize*ysize*sizeof(float));
  isgrid=(float*)calloc(pbins*xsize*ysize,sizeof(float));
  //printf("size is %i \n",niter*pbins);
  karbins=(float*)calloc(pbins,sizeof(float));
  karbinst=(float*)calloc(pbins,sizeof(float));
  v2bins=(float*)malloc(pbins*sizeof(float));
  imogrid=(float*)malloc(xsize*ysize*sizeof(float));
  tmogrid=(float*)malloc(xsize*ysize*sizeof(float));
  imogrids=(float*)malloc(xsize*ysize*niter*sizeof(float));
  iwogrid=(float*)malloc(xsize*ysize*sizeof(float));
  iwogrids=(float*)malloc(xsize*ysize*niter*sizeof(float));
  
  // NO atthk.fits supplied / make -60 80 center
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    phic=phic-phio; psic=psic-psio;
  } 
  if (par<0 || par>=(*env).npars) {return;}
  
  printf("PLOTTING FOR %s \n",*(parnames+par));
  //Determine min and max for range
  vmin=1E10;vmax=-1E10;
  //vmin=1.; vmax=5.0;
  for (j=0;j<niter;j++) {
    k=-1;
    for (kk=0;kk<nblobs;kk++) {
      if (*(data->bad+(j*nblobs+kk))==1) {continue;}
      k++;
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))<vmin) {
  	vmin=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))>vmax) {
	vmax=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
    }
  }
  printf("vmin %f  vmax %f \n",vmin,vmax);
  delt=(vmax-vmin)/(float)pbins;
  for (i=0;i<pbins;i++) {
    v2bins[i]=i*delt+vmin+delt/2.;}


  for (iter=0;iter<niter;iter++) {
    rotatesky(env,data,iter,phi,psi,iphi,ipsi);
    printf("PLOT RANGE ITER: %i -- %i BLOBS  %i X %i \n", *((*env).numbers+iter), nblobs, xsize, ysize);
    for (iblob=0;iblob<nblobs;iblob++) {
      if (*(data->bad+(iter*nblobs+iblob))==1) {continue;}
      phi_b=phi[iblob]; psi_b=psi[iblob];
      //printf("PHI PSI %f %f \n",phi_b,psi_b);
      lnsigma=*(data->decon+(iter*nblobs*nparams+iblob*nparams+isigma));
      sigma=exp(lnsigma);
      parval=*(data->decon+(iter*nblobs*nparams+iblob*nparams+par));
      // This is for making maps of the sigma of a param
      if ((*env).sigmaplot==1) {
	parval=*(data->sigma+(iter*nblobs*nparams+iblob*nparams+par));
      }
      norm=*(data->decon+(iter*nblobs*nparams+iblob*nparams+inorm));
      if ((*env).fluxplot) {
	norm=*(data->flux+(iter*nblobs*2+iblob*2+1));
      }

      getsubgrid(phi_b,psi_b,lnsigma,bin,phic,psic,xsize,ysize,&xmi,&xma,&ymi,&yma);

      if (strcmp((*env).modname,"spatgau")==0) {
	for (x=xmi;x<xma;x++) {
	  for (y=ymi;y<yma;y++) {
	    //printf("X %i Y %i BL %i \n",x,y,iblob);
	    phi_p=x*bin-phic;
	    psi_p=y*bin-psic;
	    for (p=0;p<pbins;p++) {
	      if ((parval>vmin+(float)p*delt) && 
		  (parval<vmin+(float)(p+1)*delt)) {
		*(sgrid+p*xsize*ysize+x*ysize+y)+=norm*spatgau(phi_p,psi_p,phi_b,psi_b,lnsigma);
		*(isgrid+p*xsize*ysize+x*ysize+y)=norm*spatgau(phi_p,psi_p,phi_b,psi_b,lnsigma);
	      }
	    }
	  }
	}
      } else if (strcmp((*env).modname,"sgau")==0) {
	for (x=xmi;x<xma;x++) {
	  for (y=ymi;y<yma;y++) {
	    //printf("X %i Y %i BL %i \n",x,y,iblob);
	    phi_p=x*bin-phic;
	    psi_p=y*bin-psic;
	    for (p=0;p<pbins;p++) {
	      if ((parval>vmin+(float)p*delt) && 
		  (parval<vmin+(float)(p+1)*delt)) {
		if (sigma<bin) {
		  *(isgrid+p*xsize*ysize+x*ysize+y)=norm*grspatgau(&bin,&phi_p,&psi_p,&phi_b,&psi_b,&sigma);
		} else {
		  *(isgrid+p*xsize*ysize+x*ysize+y)=norm*rspatgau(&phi_p,&psi_p,&phi_b,&psi_b,&sigma);
		}

		*(sgrid+p*xsize*ysize+x*ysize+y)+=(*(isgrid+p*xsize*ysize+x*ysize+y));
	      }
	    }
	  }
	}
      }


    }

    for (x=0;x<xsize;x++) {
      for (y=0;y<ysize;y++) {
	sum=0;
	for (p=0;p<pbins;p++) {
	  karbins[p]=*(isgrid+p*xsize*ysize+x*ysize+y);
	  sum+=karbins[p];
	  //printf("get mode i \n");
	}
	getmode(karbins,v2bins,pbins,&mode);
	*(imogrids+iter*xsize*ysize+x*ysize+y)=mode;

	ksum=0;clow=vmin; chigh=vmax;
	for (p=0;p<pbins-1;p++) {
	  ksum+=karbins[p];
	  if (sum*lim>=ksum && sum*lim<(ksum+karbins[p+1])) {
	    //printf("cl found x %i y %i \n",x,y);
	    clow=(float)p*delt+(sum*lim-ksum)/(karbins[p+1])*delt;
	  }
	  if (sum*(1.-lim)>=ksum && sum*(1.-lim)<ksum+karbins[p+1]) {
	    //printf("ch found x %i y %i \n",x,y);
	    //printf("phigh %i \n",p);
	    chigh=(float)p*delt+(sum*(1.-lim)-ksum)/(karbins[p+1])*delt;
	  }
	}
	//printf("clow %f chigh %f \n",clow,chigh);
	*(iwogrids+iter*xsize*ysize+x*ysize+y)=chigh-clow;
      }
    }

    // IF SEQ is FLAGGED do AVERAGES and MEDIANS and CONF
    if (seq==1 || seq==2 && iter==niter-1) { 
      printf("OUTPUT CURRENT %i - %i \n", *((*env).numbers), *((*env).numbers+iter));
      
      for (x=0;x<xsize;x++) {
	for (y=0;y<ysize;y++) {
	  avrg=0;sum=0;
	  for (p=0;p<pbins;p++) {
	    karbinst[p]=*(sgrid+p*xsize*ysize+x*ysize+y);
	    //printf("make sum and median \n");
	    sum+=*(sgrid+p*xsize*ysize+x*ysize+y);
	    median[p]=sum;
	    avrg+=(vmin+((float)p+0.5)*delt)*(*(sgrid+p*xsize*ysize+x*ysize+y));
	  }
	  if (sum!=0) {avrg=avrg/sum;}
	  else {avrg=0;}
	  *(agrid+x*ysize+y)=avrg;

	  //printf("get mode t \n");
	  getmode(karbinst,v2bins,pbins,&mode);
	  *(tmogrid+x*ysize+y)=mode;

	  for (it=0;it<iter;it++) {
	    imedian[it]=*(imogrids+it*xsize*ysize+x*ysize+y);
	  }
	  mysort(imedian,iter);
	  *(imogrid+x*ysize+y)=imedian[iter/2];
	  
	  for (it=0;it<iter;it++) {
	    imedian[it]=*(iwogrids+it*xsize*ysize+x*ysize+y);
	  }
	  mysort(imedian,iter);
	  *(iwogrid+x*ysize+y)=imedian[iter/2];
	  
	  
	  clow=vmin; chigh=vmax;
	  for (p=0;p<pbins-1;p++) {
	    if (sum/2>=median[p] && sum/2<median[p+1]) {
	      *(mgrid+x*ysize+y)=vmin+(float)p*delt+
		(sum/2-median[p])/(median[p+1]-median[p])*delt;
	    }
	    if (sum*lim>=median[p] && sum*lim<median[p+1]) {
	      clow=vmin+(float)p*delt+
		(sum*lim-median[p])/(median[p+1]-median[p])*delt;
	    }
	    if (sum*(1.-lim)>=median[p] && sum*(1.-lim)<median[p+1]) {
	      chigh=vmin+(float)p*delt+
		(sum*(1.-lim)-median[p])/(median[p+1]-median[p])*delt;
	    }
	  }
	  *(cgridl+x*ysize+y)=clow; 
	  *(cgridh+x*ysize+y)=chigh;
	  *(cgrids+x*ysize+y)=chigh-clow;
	    
	}
      }

      sprintf(filename,"%s.%04i-%04i_rave.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));      
      plotfits(env, agrid, filename);

      sprintf(filename,"%s.%04i-%04i_rmed.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
      plotfits(env, mgrid, filename);
      sprintf(filename,"%s.%04i-%04i_rlo.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
      plotfits(env, cgridl, filename);
      sprintf(filename,"%s.%04i-%04i_rhi.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
      plotfits(env, cgridh, filename);
      sprintf(filename,"%s.%04i-%04i_rsi.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
      plotfits(env, cgrids, filename);

      sprintf(filename,"%s.%04i-%04i_tmo.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
      plotfits(env, tmogrid, filename);
      sprintf(filename,"%s.%04i-%04i_imo.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
      plotfits(env, imogrid, filename);
      sprintf(filename,"%s.%04i-%04i_iwo.fits",*(parnames+par),*((*env).numbers),*((*env).numbers+iter));
      plotfits(env, iwogrid, filename);
    }   
  }
  free(phi); free(psi); free(median); free(imedian);
  free(karbins);free(karbinst);
  free(v2bins);
  free(agrid);
  free(mgrid);
  free(cgridl);
  free(cgridh);
  free(cgrids);
  free(isgrid);
  free(sgrid);
  free(imogrid); free(tmogrid); free(imogrids);
  free(iwogrid); free(iwogrids);
}

//=============PLOT MATRIX TO FITS AND ROTATE================
void plotfits(struct env_struct *env, float *grid, char *filename) 
{
  float xwid,ywid,bin,xbin,ybin;
  fitsfile *fptr; 
  int status,xsize,ysize,i,j,atthk;
  char tempstring[4096],keyname[8],comment[8],svalue[8];
  long naxes[2];
  float value;
  float posra,posdec,posang;
  float phio, psio;
  float *invgrid;

  posang=(*env).posang-PI/2.;
  
  // NO atthk.fits supplied / make phi/psi coords
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    atthk=0;
  } else {atthk=1;}
  
  printf("atthk %i \n",atthk);
  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  xbin=bin;ybin=bin;
  if ((*env).xbin!=0 && (*env).ybin!=0) {
    xbin=(*env).xbin;ybin=(*env).ybin;
  }
  posra=(*env).posra; posdec=(*env).posdec;
  phio=(*env).phio; psio=(*env).psio;
  xsize=(int)(rintf(xwid/xbin)); ysize=(int)(rintf(ywid/ybin));

  invgrid=(float*)malloc(xsize*ysize*sizeof(float));

  //float invgrid[xsize][ysize];
  for (i=0;i<xsize;i++){
    for (j=0;j<ysize;j++){
      if (fabs(*(grid+i*ysize+j))==FLT_MAX) {*(grid+i*ysize+j)=NaN;}
      *(invgrid+j*xsize+i)=*(grid+i*ysize+j);}}
  status=0;
  sprintf(tempstring,"!output/%s",filename);
  fits_create_file(&fptr,tempstring,&status);
  naxes[0]=xsize; naxes[1]=ysize;
  fits_create_img(fptr,FLOAT_IMG,2,naxes,&status);
  fits_write_img(fptr,TFLOAT,1,xsize*ysize,invgrid,&status);

  sprintf(comment, " ");
  if ((*env).rapnt==0 && (*env).decpnt==0 && (*env).rollpnt==0) {
    //XMM
    sprintf(keyname, "CTYPE1"); sprintf(svalue, "RA---TAN");
    if (!atthk) {sprintf(svalue, "Phi");}
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    
    sprintf(keyname, "CRPIX1"); value=xwid/2./xbin+1;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
      
    sprintf(keyname, "CRVAL1"); value=posra+(1/cos(posdec/180*PI))*((-phio)*cos(posang)-(psio)*sin(posang))/3600.;
    if (!atthk) {value=phio;}
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    
    sprintf(keyname, "CUNIT1"); sprintf(svalue, "deg");
    if (!atthk) {sprintf(svalue, "Phi");}
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);  
    
    sprintf(keyname, "CDELT1"); value=-xbin/3600;
    if (!atthk) {value=xbin;}
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    
    sprintf(keyname, "CTYPE2"); sprintf(svalue, "DEC--TAN");
    if (!atthk) {sprintf(svalue, "Psi");}
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    
    sprintf(keyname, "CRPIX2"); value=ywid/2./ybin+1;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    
    sprintf(keyname, "CRVAL2"); value=posdec-((-phio)*sin(posang)+(psio)*cos(posang))/3600.;
    
    if (!atthk) {value=psio;}
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    
    sprintf(keyname, "CUNIT2"); sprintf(svalue, "deg");
    if (!atthk) {sprintf(svalue, "Psi");}
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);  
    
    sprintf(keyname, "CDELT2"); value=ybin/3600;
    if (!atthk) {value=ybin;}
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);

  } else {
    //CHANDRA
    sprintf(keyname, "CTYPE1");  sprintf(svalue, "RA---TAN");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    sprintf(keyname, "CTYPE1P"); sprintf(svalue, "Phi");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);

    sprintf(keyname, "CRPIX1"); value=(-phio+xwid/2.)/xbin+0.5;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "CRPIX1P"); value=xwid/2./xbin+0.5;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);

    sprintf(keyname, "CRVAL1");value=(*env).rapnt;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "CRVAL1P");value=phio;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);

    sprintf(keyname, "CUNIT1"); sprintf(svalue, "deg");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    sprintf(keyname, "CUNIT1P"); sprintf(svalue, "Phi");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);

    sprintf(keyname, "CDELT1"); value=-xbin/3600;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "CDELT1P"); value=xbin;    
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);

    sprintf(keyname, "CTYPE2"); sprintf(svalue, "DEC--TAN");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    sprintf(keyname, "CTYPE2P"); sprintf(svalue, "Psi");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);

    sprintf(keyname, "CRPIX2"); value=(-psio+ywid/2.)/ybin+0.5;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "CRPIX2P"); value=ywid/2./ybin+0.5;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);

    sprintf(keyname, "CRVAL2"); value=(*env).decpnt;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "CRVAL2P"); value=psio;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);

    sprintf(keyname, "CUNIT2"); sprintf(svalue, "deg");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    sprintf(keyname, "CUNIT2P"); sprintf(svalue, "Psi");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);

    sprintf(keyname, "CDELT2"); value=ybin/3600;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "CDELT2P"); value=ybin;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);

    sprintf(keyname, "LTV1"); value=-(phio-xwid/2.)/xbin+0.5;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "LTV2"); value=-(psio-ywid/2.)/ybin+0.5;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "LTM1_1"); value=1.0/xbin;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "LTM2_2"); value=1.0/ybin;
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "PC1_1"); value=cos((*env).rollpnt*PI/180.0);
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "PC1_2"); value=sin((*env).rollpnt*PI/180.0);
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "PC2_1"); value=-sin((*env).rollpnt*PI/180.0);
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);
    sprintf(keyname, "PC2_2"); value=cos((*env).rollpnt*PI/180.0);
    fits_write_key(fptr,TFLOAT,keyname,&value,comment, &status);

    sprintf(keyname, "MTYPE1"); sprintf(svalue, "SKY");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    sprintf(keyname, "MTYPE2"); sprintf(svalue, "EQPOS");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    sprintf(keyname, "MTFORM1"); sprintf(svalue, "PHI,PSI");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    sprintf(keyname, "MTFORM2"); sprintf(svalue, "RA,DEC");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    sprintf(keyname, "WCSTY1P"); sprintf(svalue, "PHYSICAL");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);
    sprintf(keyname, "WCSTY2P"); sprintf(svalue, "PHYSICAL");
    fits_write_key(fptr,TSTRING,keyname,svalue,comment, &status);

  }
  fits_close_file(fptr,&status);

  free(invgrid);
  return;
}

// ===GRAPH and STATISTICS plotting===
void plotdstat(struct env_struct *env, struct data_struct *data, int pari, int flag) 
{
  int niter,nblobs,nparams,i,j,k,kk,tk,n,iter,iblob,par;
  int inorm, isigma,nmodpars, pari_l, pari_h;
  float norm, lnsigma, parval;
  int *mods;
  char filename[4096];
  char tempstring[4096];
  char **parnames;
  float lim, normav, binmax, binmaxm, binmin, linemin, linemax;
  float vmin, vmax, delt, nbins;
  //float *medvals, *medvalsn, *parvals, *parsigma, *parmeans;
  //float *parchgs, *parbins, *paravbins, *parmedbins, *norms;
  PLFLT xl[2], yl[2];
  PLFLT *medvals, *parvals, *parmeans;
  PLFLT *parsigma, *paravbins, *parmedbins;
  PLFLT *vbins, *numbers, *t2empval, *t3empval;
  PLFLT *oldval2, *oldval3;
  float *parbins, *parbins2, *parbins_l, *parbins_m, *parbins_h, *meanbins;
  float *tempval, *tempvali, *norms, *v2bins, *nblobv;
  float imode, tmode;
  float *tnorms, *ttempval, ttmedi;
  int tnblobs;

  coltab();
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  if (pari<-1 || pari>=(*env).npars) {return;}
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  parnames=(*env).parnames;
  lim=(1-(float)((*env).clev)/100)/2.;
  nbins=(*env).pbin;

  // FILENAME; PLPLOT INIT
  plsdev("psc");
  if (pari==-1) {
    sprintf(filename,"dstats%i.%i-%i.ps",flag,*((*env).numbers),*((*env).numbers+niter-1));
  } else {
    sprintf(filename,"dstat%i%s.%i-%i.ps",flag,*(parnames+pari),*((*env).numbers),*((*env).numbers+niter-1));
  }
  
  plsfnam(filename);
  plinit();

  pari_l=pari; pari_h=pari+1;
  if (pari==-1) {pari_l=0; pari_h=(*env).npars;}
  for (par=pari_l;par<pari_h;par++) {
  // ALLOCATE MEMORY
  numbers=(PLFLT*)malloc(niter*sizeof(PLFLT));
  vbins=(PLFLT*)malloc(nbins*sizeof(PLFLT));
  v2bins=(float*)malloc(nbins*sizeof(float));
  tempval=(float*)malloc(nblobs*sizeof(float));
  tempvali=(float*)malloc(niter*sizeof(float));
  t2empval=(PLFLT*)malloc((niter+1)*sizeof(PLFLT));
  t3empval=(PLFLT*)malloc((niter+1)*sizeof(PLFLT));
  oldval2=(PLFLT*)calloc((niter+1),sizeof(PLFLT));
  oldval3=(PLFLT*)calloc((niter+1),sizeof(PLFLT));
  norms=(float*)malloc(nblobs*sizeof(float));
  medvals=(PLFLT*)malloc(niter*sizeof(PLFLT));
  //medvalsn=(PLFLT*)malloc(niter*sizeof(PLFLT));
  parvals=(PLFLT*)calloc(niter,sizeof(PLFLT));
  //parchgs=(PLFLT*)malloc(niter*sizeof(PLFLT));
  parmeans=(PLFLT*)calloc(niter,sizeof(PLFLT));
  parsigma=(PLFLT*)calloc(niter,sizeof(PLFLT));
  nblobv=(float*)calloc(niter,sizeof(float));
  parbins=(float*)calloc(niter*nbins,sizeof(float));
  parbins2=(float*)calloc(niter*nbins,sizeof(float));
  paravbins=(PLFLT*)calloc(nbins,sizeof(PLFLT));
  parmedbins=(PLFLT*)calloc(nbins,sizeof(PLFLT));
  parbins_l=(float*)calloc(nbins,sizeof(float));
  parbins_m=(float*)calloc(nbins,sizeof(float));
  parbins_h=(float*)calloc(nbins,sizeof(float));
  meanbins=(float*)calloc(nbins,sizeof(float));
  tnorms=(float*)malloc(nblobs*niter*sizeof(float));
  ttempval=(float*)malloc(nblobs*niter*sizeof(float));

  if (strcmp((*env).modname,"spatpoi")==0) {
    inorm=*(mods+2);
  } else if (strcmp((*env).modname,"beta")==0) {
    inorm=*(mods+4);
  } else {
    inorm=*(mods+3);
  }
  // PLOT-DATA
  //inorm=*(mods+(nmodpars-1));
  //vmin=*(data->decon+(0*nblobs*nparams+0*nparams+par));
  //vmax=vmin;
  vmin=1E10;vmax=-1E10;tk=-1;
  for (j=0;j<niter;j++) {
    numbers[j]=*((*env).numbers+j);
    normav=0;k=-1;
    for (kk=0;kk<nblobs;kk++) {
      if (*(data->bad+(j*nblobs+kk))==1) {continue;}
      k++;tk++;
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))<vmin) {
	vmin=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))>vmax) {
	vmax=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
      norms[k]=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm));
      normav+=norms[k];
      parvals[j]+=*(data->decon+(j*nblobs*nparams+kk*nparams+par))*(norms[k]);
      parmeans[j]+=*(data->mean+(j*nblobs*nparams+kk*nparams+par));
      parsigma[j]+=*(data->sigma+(j*nblobs*nparams+kk*nparams+par));
      tempval[k]=*(data->decon+(j*nblobs*nparams+kk*nparams+par));

      tnorms[tk]=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm));
      ttempval[tk]=*(data->decon+(j*nblobs*nparams+kk*nparams+par));
    }
    if (k==-1) {continue;}
    nblobv[j]=k+1;    
    medvals[j]=nmedian(tempval,nblobv[j],norms);
    tempvali[j]=medvals[j];
    parvals[j]=parvals[j]/normav;
    parmeans[j]=parmeans[j]/(float)nblobs;
    parsigma[j]=parsigma[j]/(float)nblobs;
  }
  tnblobs=tk+1;

  ttmedi=nmedian(ttempval,tnblobs,tnorms);

  // BIN-DATA
  delt=(vmax-vmin)/nbins;
  for (i=0;i<nbins;i++) {
    vbins[i]=i*delt+vmin+delt/2.; v2bins[i]=i*delt+vmin+delt/2.;}
  for (j=0;j<niter;j++) {
    normav=0.;k=-1;
    for (kk=0;kk<nblobs;kk++) {
      if (*(data->bad+(j*nblobs+kk))==1) {continue;}
      k++;
      norms[k]=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm));
      normav+=*(norms+k);
      parval=*(data->decon+(j*nblobs*nparams+kk*nparams+par));
      for (n=0;n<nbins;n++) {
	if ((parval>=vmin+delt*n) && (parval<vmin+delt*(n+1))) {
	  parbins[(niter*n+j)]+=norms[k];
	  parbins2[((int)nbins*j+n)]+=norms[k];
	}
      }
    }
    normav=normav/nblobv[j];
    for (n=0;n<nbins;n++) {
      if ((parvals[j]>=vmin+delt*n)&&(parvals[j]<vmin+delt*(n+1))) {
	paravbins[n]+=normav; }
      if ((medvals[j]>=vmin+delt*n)&&(medvals[j]<vmin+delt*(n+1))) {
	parmedbins[n]+=normav; }
    }
  }
  
  // MAKE CONF INT
  intervals(parbins,(*env).clev,(int)nbins,niter,parbins_l,parbins_m,parbins_h);
  meanbin(parbins, (int)nbins, niter, meanbins);
  getmodes(parbins2, v2bins, (int)nbins, niter, &imode, &tmode);
  
  mysort(tempvali,niter);

  // PLOTS-MIN,MAX
  binmax=0;
  for (i=0;i<nbins;i++) {
    //if (paravbins[i]>binmax) {binmax=paravbins[i];}
    //if (parmedbins[i]>binmax) {binmax=parmedbins[i];}
    if (parbins_h[i]>binmax) {binmax=parbins_h[i];}
    if (meanbins[i]>binmax) {binmax=meanbins[i];}
  }
  // RENORM
  binmaxm=0;
  for (i=0;i<nbins;i++) {
    if (paravbins[i]>binmaxm) {binmaxm=paravbins[i];}
    if (parmedbins[i]>binmaxm) {binmaxm=parmedbins[i];}
  }
  for (i=0;i<nbins;i++) {
    paravbins[i]=paravbins[i]/binmaxm*binmax;
    parmedbins[i]=parmedbins[i]/binmaxm*binmax;
  }


  linemin=vmin; linemax=vmax;
  for (i=0;i<niter;i++) {
    if (parsigma[i]<linemin) {linemin=parsigma[i];}
    if (parsigma[i]>linemax) {linemax=parsigma[i];}
  }
  // BINPLOT
  plbop();
  //pladv(0);
  plvpor(0.10, 0.90, 0.1, 0.40);
  //printf("min %f  max %f \n", vmin,vmax);
  plwind(vmin, vmax, 0, binmax);
  plcol0(1);
  plschr(2.0,1.0);
  sprintf(tempstring,"%s distribution  (%.0f - %.0f)",*(parnames+par),numbers[0],numbers[niter-1]);
  plmtex("t", 2.0, 0.15, 0.5,tempstring);
  sprintf(tempstring,"Modes: %.2e %.2e - Medians: %.2e %.2e",imode,tmode,tempvali[niter/2],ttmedi);
  plmtex("t", 2.0, 0.7, 0.5,tempstring);
  plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  plcol0(fmod(par,14)+2);
  myfhist(v2bins,parbins_l,parbins_h,delt,nbins);
  plwid(2); plcol0(1);
  myhist(v2bins,parbins_m,delt,nbins);
  plwid(3); plcol0(1);
  myhist(v2bins,meanbins,delt,nbins);
  plcol0(fmod(par,14)+2); plwid(1);
  pllsty(2);
  plline(nbins, vbins, paravbins);
  plcol0(1) ; pllsty(1) ;
  plline(nbins, vbins, parmedbins);
  pllsty(1);plcol0(fmod(i,14)+2);

  // LINEPLOT
  plvpor(0.10, 0.90, 0.60, 0.90);
  plwind(numbers[0], numbers[niter-1],linemin,linemax);
  plcol0(1);
  plschr(2.0,1.0);
  sprintf(tempstring,"Mean, median, sigma %s",*(parnames+par));
  plmtex("t", 2.0, 0.15, 0.5, tempstring);
  plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  plwid(2);
  plline(niter, numbers, medvals); plwid(1);
  plcol0(fmod(par,14)+2);
  plline(niter, numbers, parvals);
  pllsty(2);
  plline(niter, numbers, parmeans);
  pllsty(3);
  plline(niter, numbers, parsigma);
  pllsty(1);
  plcol0(2);
  xl[0]=numbers[0];xl[1]=numbers[niter-1];
  yl[0]=vmin; yl[1]=vmin; plline(2, xl, yl);
  yl[0]=vmax; yl[1]=vmax; plline(2, xl, yl);
  pleop();


  if (flag==1) {
  // ALL BLOBS iter
  plbop();
  plvpor(0.10, 0.90, 0.10, 0.90);
  plwind(numbers[0], numbers[niter-1],vmin,vmax);
  plschr(3.0,1.0);
  sprintf(tempstring,"All blobs %s",*(parnames+par));
  plcol0(1);
  plmtex("t", 2.0, 0.15, 0.5, tempstring);
  plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  for (k=0;(k<nblobs && k<50);k++) {
    for (j=0;j<niter;j++) {
      oldval2[j]=t2empval[j];
      t2empval[j]=*(data->decon+(j*nblobs*nparams+k*nparams+par));
      if (*(data->bad+(j*nblobs+k))==1) {t2empval[j]=0; continue;}
      
    }
    //plcol0(fmod(k,14)+2);
    coltab2();plwid(1);
    for (j=0;j<niter-1;j++) {
      if (oldval2[j]==t2empval[j] && oldval2[j+1]==t2empval[j+1]) {continue;}
      plcol0((int)(((float)j/(float)niter)*15.)+1);
      plline(2, numbers+j, t2empval+j);
      //plpoin(2, numbers+j, t2empval+j, 1);
    }
    coltab();plwid(1);
  }
  pleop();
  plbop();
  plvpor(0.10, 0.90, 0.10, 0.90);
  linemin=0;linemax=0;
  for (j=0;j<niter;j++) {
    for (k=0;k<nblobs;k++) {
      if (*(data->sigma+(j*nblobs*nparams+k*nparams+par))<linemin) {
	linemin=*(data->sigma+(j*nblobs*nparams+k*nparams+par));}
      if (*(data->sigma+(j*nblobs*nparams+k*nparams+par))>linemax) {
	linemax=*(data->sigma+(j*nblobs*nparams+k*nparams+par));}
    }}
  // ALL BLOBS sigma
  plwind(linemin, linemax, vmin,vmax);
  plschr(3.0,1.0);
  sprintf(tempstring,"All blobs sigma %s",*(parnames+par));
  plcol0(1);
  plmtex("t", 2.0, 0.15, 0.5, tempstring);
  plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  coltab2();plwid(1);
  for (i=0;i<niter-1;i++) {
    for (k=0;(k<nblobs && k<50);k++) {
      if (*(data->bad+(j*nblobs+k))==1) {t2empval[j]=0; t3empval[j]=0; continue;}
      for (j=i;j<i+2;j++) {
	oldval2[j]=t2empval[j]; oldval3[j]=t3empval[j];
	t3empval[j]=*(data->sigma+(j*nblobs*nparams+k*nparams+par));
	t2empval[j]=*(data->decon+(j*nblobs*nparams+k*nparams+par));
      }
      if (t2empval[i]==oldval2[i] && t3empval[i]==oldval3[i] &&
	    t2empval[i+1]==oldval2[i+1] && t3empval[i+1]==oldval3[i+1]) {continue;}
      if ((t2empval[i]==0 && t3empval[i]==0) || 
	    (t2empval[i+1]==0 && t3empval[i+1]==0)) {continue;}
      plcol0((int)(((float)i/(float)niter)*15.)+1);
      plline(2, t3empval+i, t2empval+i);
      //plpoin(2, t3empval+i, t2empval+i, 1);
    }
    
  }
  coltab();plwid(1);
  pleop();
  } //endif flag==1

  if (flag==2) {
  // ========== LOG LOG diff lum ===========
  delt=(log10(vmax)-log10(vmin))/nbins;
  for (i=0;i<nbins;i++) {
    v2bins[i]=i*delt+log10(vmin)+delt/2.;}

  for (j=0;j<niter;j++) {
    normav=0.;k=-1;
    for (kk=0;kk<nblobs;kk++) {
      if (*(data->bad+(j*nblobs+kk))==1) {continue;}
      k++;
      norms[k]=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm));
      normav+=*(norms+k);
      parval=*(data->decon+(j*nblobs*nparams+kk*nparams+par));
      for (n=0;n<nbins;n++) {
	if ((log10(parval)>=log10(vmin)+delt*n) && (log10(parval)<log10(vmin)+delt*(n+1))) {
	  parbins[(niter*n+j)]+=norms[k];
	}
      }
    }
  }  
  plbop();
  plvpor(0.10, 0.90, 0.10, 0.90);

  //99%
  intervals(parbins,99,(int)nbins,niter,parbins_l,parbins_m,parbins_h);
  for (n=0;n<nbins;n++) {
    parbins_h[n]=log10(parbins_h[n]/
		       (pow(10,v2bins[n]+delt/2.)-pow(10,v2bins[n]-delt/2.))); 
    parbins_l[n]=log10(parbins_l[n]/
		       (pow(10,v2bins[n]+delt/2.)-pow(10,v2bins[n]-delt/2.))); 
  }
  binmin=1; binmax=-20;
  for (n=0;n<nbins;n++) {
    if (parbins_h[n]>binmax) {binmax=parbins_h[n];}
    if (parbins_l[n]<binmin) {binmin=parbins_l[n];}
  }
  printf("%f %f \n",binmin,binmax);
  if (binmin<-10) {binmin=-10;}
  plwind(log10(vmin),log10(vmax),binmin,binmax);
  plschr(2.0,1.0);
  sprintf(tempstring,"Differential Luminosity %s (%.2f-%.2f)",*(parnames+par),vmin,vmax);
  plscol0(4,0,0,190);
  plcol0(4);
  plmtex("t", 2.0, 0.15, 0.5, tempstring);
  plbox("bcstnlf", 0.0001, 100, "bcstnlf", 0.0001, 100);
  myfhist(v2bins, parbins_l, parbins_h, delt, nbins);
  //90%
  intervals(parbins,90,(int)nbins,niter,parbins_l,parbins_m,parbins_h);
  plscol0(4,70,70,230);
  plcol0(4);
  for (n=0;n<nbins;n++) {
    parbins_h[n]=log10(parbins_h[n]/
		       (pow(10,v2bins[n]+delt/2.)-pow(10,v2bins[n]-delt/2.))); 
    parbins_l[n]=log10(parbins_l[n]/
		       (pow(10,v2bins[n]+delt/2.)-pow(10,v2bins[n]-delt/2.))); 
  }
  myfhist(v2bins, parbins_l, parbins_h, delt, nbins);
  //68%
  intervals(parbins,68,(int)nbins,niter,parbins_l,parbins_m,parbins_h);
  plscol0(4,150,150,250);
  plcol0(4);
  for (n=0;n<nbins;n++) {
    parbins_h[n]=log10(parbins_h[n]/
		       (pow(10,v2bins[n]+delt/2.)-pow(10,v2bins[n]-delt/2.))); 
    parbins_l[n]=log10(parbins_l[n]/
		       (pow(10,v2bins[n]+delt/2.)-pow(10,v2bins[n]-delt/2.))); 
  }
  myfhist(v2bins, parbins_l, parbins_h, delt, nbins);
  pleop();
  }//endif flag==2

  // FREE MEM

  free(numbers);free(vbins);free(v2bins);free(tempval);free(tempvali);
  free(norms);free(medvals);free(parvals);free(parmeans);
  free(parsigma);free(parbins);
  free(paravbins);free(parmedbins);free(parbins_l);
  free(parbins_m);free(parbins_h);free(meanbins);
  free(t2empval);free(t3empval);
  free(oldval2);free(oldval3);free(nblobv);

  }//end loop over par  
  plend();
  printf("Wrote to %s \n",filename);
}


void myhist(float *xbin, float *ybin, float delt, int nbins) 
{
  PLFLT xl[2], yl[2];
  int i;
  delt=delt/2;

  xl[0]=xbin[0]-delt;xl[1]=xbin[0]-delt;
  yl[0]=0;yl[1]=ybin[0];
  
  plline(2,xl,yl);
  for (i=0;i<nbins-1;i++) {
    xl[0]=xbin[i]-delt; xl[1]=xbin[i]+delt;
    yl[0]=ybin[i]; yl[1]=ybin[i];
    plline(2,xl,yl);
    
    xl[0]=xbin[i]+delt; xl[1]=xbin[i]+delt;
    yl[0]=ybin[i]; yl[1]=ybin[i+1];
    plline(2,xl,yl);
  }
  xl[0]=xbin[nbins-1]-delt; xl[1]=xbin[nbins-1]+delt;
  yl[0]=ybin[nbins-1]; yl[1]=ybin[nbins-1];
  plline(2,xl,yl);
  xl[0]=xbin[nbins-1]+delt; xl[1]=xbin[nbins-1]+delt;
  yl[0]=ybin[nbins-1]; yl[1]=0;
  plline(2,xl,yl);
}

void plotpaper(struct env_struct *env, struct data_struct *data, int pari, int flag) 
{
  int niter,nblobs,nparams,i,j,k,kk,n,iter,iblob,par;
  int inorm, isigma,nmodpars, pari_l, pari_h;
  float norm, lnsigma, parval;
  int *mods;
  char filename[4096];
  char tempstring[4096];
  char **parnames;
  float normav, binmax;
  float vmin, vmax, delt, nbins;
  PLFLT *parvals;
  PLFLT *vbins;
  float *parbins;
  float *norms, *v2bins, *nblobv;
  coltab();
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  if (pari<-1 || pari>=(*env).npars) {return;}
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  parnames=(*env).parnames;
  nbins=(*env).pbin;

  printf("flag %i \n",flag);
  // FILENAME; PLPLOT INIT
  if (flag!=2) {
    plsdev("psc");
    if (pari==-1) {
      sprintf(filename,"pstats%i.%i-%i.ps",flag,*((*env).numbers),*((*env).numbers+niter-1));
    } else {
      sprintf(filename,"pstat%i%s.%i-%i.ps",flag,*(parnames+pari),*((*env).numbers),*((*env).numbers+niter-1));
    }
  
    plsfnam(filename);
    plinit();
  }

  pari_l=pari; pari_h=pari+1;
  if (pari==-1) {pari_l=0; pari_h=(*env).npars;}
  for (par=pari_l;par<pari_h;par++) {
  // ALLOCATE MEMORY
  vbins=(PLFLT*)malloc(nbins*sizeof(PLFLT));
  v2bins=(float*)malloc(nbins*sizeof(float));
  norms=(float*)malloc(nblobs*sizeof(float));
  parvals=(PLFLT*)calloc(niter,sizeof(PLFLT));
  nblobv=(float*)calloc(niter,sizeof(float));
  parbins=(float*)calloc(nbins,sizeof(float));
  
  // PLOT-DATA
  if (strcmp((*env).modname,"spatpoi")==0) {
    inorm=*(mods+2);
  } else if (strcmp((*env).modname,"beta")==0) {
    inorm=*(mods+4);
  } else {
    inorm=*(mods+3);
  }
  //inorm=*(mods+(nmodpars-1));
  vmin=1E10;vmax=-1E10;
  for (j=0;j<niter;j++) {
    normav=0;k=-1;
    for (kk=0;kk<nblobs;kk++) {
      if (*(data->bad+(j*nblobs+kk))==1) {continue;}
      k++;
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))<vmin) {
	vmin=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))>vmax) {
	vmax=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
      norms[k]=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm));
      normav+=norms[k];
      parvals[j]+=*(data->decon+(j*nblobs*nparams+kk*nparams+par))*(norms[k]);
    }
    if (k==-1) {continue;}
    nblobv[j]=k+1;
    parvals[j]=parvals[j]/normav;
  }
  if ((*env).pmin!=(*env).pmax) {
    vmin=(*env).pmin; vmax=(*env).pmax;
  }

  // BIN-DATA
  delt=(vmax-vmin)/nbins;
  for (i=0;i<nbins;i++) {
    vbins[i]=i*delt+vmin+delt/2.; v2bins[i]=i*delt+vmin+delt/2.;}
  for (j=0;j<niter;j++) {
    k=-1;
    for (kk=0;kk<nblobs;kk++) {
      if (*(data->bad+(j*nblobs+kk))==1) {continue;}
      k++;
      norms[k]=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm));
      parval=*(data->decon+(j*nblobs*nparams+kk*nparams+par));
      for (n=0;n<nbins;n++) {
	if ((parval>=vmin+delt*n) && (parval<vmin+delt*(n+1))) {
	  parbins[n]+=norms[k];
	}
      }
    }
  }
  // PLOTS-MIN,MAX
  binmax=0;
  for (i=0;i<nbins;i++) {
    if (parbins[i]>binmax) {binmax=parbins[i];}
  }
  // BINPLOT
  if (flag!=2) {
    plbop(); //pladv(0);
    plwid(2);
    plvpor(0.10, 0.90, 0.10, 0.90);
    plwind(vmin, vmax, 0, binmax);
    plcol0(1);
    plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  }
  pllsty(1);
  if (flag==2) {pllsty(3);}
  for (i=0;i<nbins;i++) {
    printf("%f %f %f \n",*(v2bins+i)-delt/2, *(v2bins+i)+delt/2,
	   *(parbins+i));
  }
  myhist(v2bins,parbins,delt,nbins);
  if (strstr(*(parnames+par),"Wabs")!=NULL) { pllab("X-ray absorption [10#u22#d cm#u-2#d]",
		      "EM", ""); }
  if (strstr(*(parnames+par),"Temp")!=NULL) { pllab("Temperature [keV]",
		      "EM", ""); }
  

  if (flag!=1) {
    pleop(); }
  // FREE MEM

  free(vbins);free(v2bins);
  free(norms);free(parvals);
  free(parbins);
  free(nblobv);

  }  
  if (flag!=1) {
    plend(); }
  printf("Wrote to %s \n",filename);
}




void myfhist(float *xbin, float *ybin1, float *ybin2, float delt, int nbins) 
{
  PLFLT xl[4], yl[4];
  int i;
  delt=delt/2;
  
  for (i=0;i<nbins;i++) {
    xl[0]=xbin[i]-delt; xl[1]=xbin[i]+delt;
    xl[2]=xbin[i]+delt; xl[3]=xbin[i]-delt;
    yl[0]=ybin1[i]; yl[1]=ybin1[i];
    yl[2]=ybin2[i]; yl[3]=ybin2[i];
    plfill(4,xl,yl);
  }
}



// ===GRAPH and STATISTICS plotting===
void plotstat(struct env_struct *env, struct data_struct *data) 
{
  int niter,nblobs,nparams,i,j,k,kk,p;
  char filename[4096],filename2[4096];
  char tempstring[4096],tempstring2[4096];
  float L2min, L2Nmin;
  float L2max, L2Nmax, chisqmax, chisqmin, *tempval, *nblobv;
  float tempfl, statmin;
  int loc,glob,flag,status;
  struct stat statbuffer;
  time_t mtime;

  PLFLT xl[2], yl[2];
  PLFLT *plL2, *plL2N, *numbers, *chisq, *chisq2, *over, *nbins;
  PLFLT *rejection, *times;

  coltab();
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;

  // FILENAME; PLPLOT INIT
  plsdev("psc");
  sprintf(filename,"stats-1_%i-%i.ps",*((*env).numbers),*((*env).numbers+niter-1));
  plsfnam(filename);
  plinit();

   // ALLOCATE MEMORY
  numbers=(PLFLT*)malloc(niter*sizeof(PLFLT));
  tempval=(float*)malloc(niter*sizeof(float));
  plL2=(PLFLT*)malloc(niter*sizeof(PLFLT));
  plL2N=(PLFLT*)malloc(niter*sizeof(PLFLT));
  chisq=(PLFLT*)malloc(niter*sizeof(PLFLT));
  chisq2=(PLFLT*)malloc(niter*sizeof(PLFLT));
  nblobv=(float*)calloc(niter,sizeof(float));
  rejection=(PLFLT*)calloc(niter,sizeof(PLFLT));
  times=(PLFLT*)calloc(niter,sizeof(PLFLT));
  over=(PLFLT*)calloc(niter,sizeof(PLFLT));
  nbins=(PLFLT*)calloc(niter,sizeof(PLFLT));

  for (j=0;j<niter;j++) {
    numbers[j]=*((*env).numbers+j);
    plL2[j]=*(data->stat+(j*6+0));
    plL2N[j]=*(data->stat+(j*6+5));
    chisq[j]=*(data->stat+(j*6+0))/(*(data->stat+(j*6+1)));
    chisq2[j]=*(data->stat+(j*6+5))/(*(data->stat+(j*6+1)));
    over[j]=*(data->stat+(j*6+2));
    nbins[j]=*(data->stat+(j*6+1));
  }

  //MIN MAX
  L2max=-FLT_MAX; L2Nmax=-FLT_MAX; chisqmax=-FLT_MAX;
  L2min=FLT_MAX; L2Nmin=FLT_MAX; chisqmin=FLT_MAX;
  for (i=0;i<niter;i++) {
    chisq2[i]=log10(chisq2[i]-1);
    chisq[i]=log10(chisq[i]-1);
    //printf("%f \n",over[i]);
    //if (plL2[i]<0) {plL2[i]=plL2[i]-1/pow(over[i],0.25)*pow(nbins[i],2);}
    //if (plL2N[i]<0) {plL2N[i]=plL2N[i]-1/pow(over[i],0.25)*pow(nbins[i],2);}
    if (plL2[i]>L2max) {L2max=plL2[i];}
    if (plL2N[i]>L2Nmax) {L2Nmax=plL2N[i];}
    if (chisq[i]>chisqmax) {chisqmax=chisq[i];}
    if (chisq2[i]>chisqmax) {chisqmax=chisq2[i];}
    if (chisq[i]<chisqmin) {chisqmin=chisq[i];}
    if (chisq2[i]<chisqmin) {chisqmin=chisq2[i];}
    if (plL2[i]<L2min) {L2min=plL2[i];}
    if (plL2N[i]<L2Nmin) {L2Nmin=plL2N[i];}
  }
  //RENORM - LOG
  //statmin=log10(L2max+L2Nmax);
  for (i=0;i<niter;i++) {
    plL2N[i]=plL2N[i]-L2Nmin;
    plL2[i]=plL2[i]-L2min;
    //over[i]=pow((10-over[i])/10.,7/4)*MAX(L2Nmax-L2Nmin,L2max-L2min);
    //if (plL2N[i]<statmin) {statmin=plL2N[i];}
    //if (plL2[i]<statmin) {statmin=plL2[i];}
  }
  
  
  //PLOT STAT
  plbop();
  //pladv(0);
  plvpor(0.10, 0.45, 0.10, 0.45);
  //plvpor(0.10, 0.90, 0.10, 0.90);
  plwind(numbers[0], numbers[niter-1], statmin, MAX(L2Nmax-L2Nmin,L2max-L2min));
  plcol0(1);
  plschr(2.0,1.0);
  sprintf(tempstring,"Statistics (%.0f - %.0f)",numbers[0],numbers[niter-1]);
  plmtex("t", 3.0, 0.15, 0.5,tempstring);
  sprintf(tempstring,"L2:%.0f-%.0f | L2N:%.0f-%.0f ",L2min,L2max,L2Nmin,L2Nmax);
  plmtex("t", 1.0, 0.35, 0.5,tempstring);
  plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  plcol0(2);plwid(2);
  plline(niter,numbers, plL2);
  plcol0(3);plwid(1);
  plline(niter,numbers, plL2N);
  // plcol0(4);plline(niter,numbers, over); 
  pleop();
  plend();

  coltab();
  plsdev("psc");
  sprintf(filename,"stats-2_%i-%i.ps",*((*env).numbers),*((*env).numbers+niter-1));
  plsfnam(filename);
  plinit();
  plbop();
  //pladv(0);
  //PLOT REDCHI
  plvpor(0.55, 0.90, 0.10, 0.45);
  plwind(numbers[0], numbers[niter-1], chisqmin, chisqmax);
  plcol0(1);
  plschr(2.0,1.0);
  //sprintf(tempstring,"Reduced chisq");
  //plmtex("t", 1.0, 0.15, 0.5,tempstring);
  plbox("bcstn", 0.0, 0, "bcstnl", 0.0, 0);
  pllab("Iteration", "Poisson #gx#u2#d / d.o.f. - 1", "");
  plcol0(1);plwid(2);
  plline(niter,numbers, chisq);
  plcol0(1);plwid(2);
  plline(niter,numbers, chisq2);
  plwid(1);
  //NBLOBS
  for (j=0;j<niter;j++) {
    if (*(data->bad+(0*nblobs+i))==1) {continue;}
    k=-1;
    for (kk=0;kk<nblobs;kk++) {
      if (*(data->bad+(j*nblobs+kk))==1) {continue;}
      k++;
    }
    if (k==-1) {continue;}
    nblobv[j]=k+1;
  }
  pleop();
  plend();

  // REJECTION
  glob=-1;loc=-1;
  for (p=nparams-1;p>-1;p--) {
    flag=0;
    tempfl=*(data->decon+(0*nblobs*nparams+0*nparams+p));
    for (k=0;k<nblobs;k++) {
      if (tempfl!=*(data->decon+(0*nblobs*nparams+k*nparams+p))) {
	flag=1;}
    }
    if (flag==0) {glob=p;} else {loc=p;}
  }

  // plot
  coltab();
  plsdev("psc");
  sprintf(filename,"stats-3_%i-%i.ps",*((*env).numbers),*((*env).numbers+niter-1));
  plsfnam(filename);
  plinit();
  plbop();
  //pladv(0);
  plvpor(0.10, 0.45, 0.55, 0.90);
  //plvpor(0.10, 0.90, 0.10, 0.90);
  plwind(numbers[0], numbers[niter-1], 0, 1);
  plcol0(1);
  plschr(2.0,1.0);
  //sprintf(tempstring,"Rejection rate");
  //plmtex("t", 1.0, 0.15, 0.5,tempstring);
  plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  pllab("Iteration", "Rejection rate", "");
  plcol0(1);plwid(3);  
  // GLOBAL
  if (glob!=-1) {
    tempfl=*(data->decon+(0*nblobs*nparams+0*nparams+glob));
    for (j=1;j<niter;j++) {
      if (tempfl!=*(data->decon+(j*nblobs*nparams+0*nparams+glob))) {
	rejection[j]=rejection[j-1]+1;
	tempfl=*(data->decon+(j*nblobs*nparams+0*nparams+glob));
      } else { rejection[j]=rejection[j-1]; }
    }
    for (j=1;j<niter;j++) {
      rejection[j]=1-(rejection[j]/(float)j);}
    plline(niter, numbers, rejection);
  }
  // LOCAL
  plcol0(1);plwid(1);pllsty(2); 
  if (loc!=-1) {
    for (k=0;k<nblobs/70;k++) {
      tempfl=*(data->decon+(0*nblobs*nparams+k*nparams+loc));
      for (j=1;j<niter;j++) {
	if (tempfl!=*(data->decon+(j*nblobs*nparams+k*nparams+loc))) {
	  rejection[j]=rejection[j-1]+1;
	  tempfl=*(data->decon+(j*nblobs*nparams+k*nparams+loc));
	} else { rejection[j]=rejection[j-1]; }
      }
      for (j=1;j<niter;j++) {
	rejection[j]=1-(rejection[j]/(float)j);}
      plline(niter, numbers, rejection);
    }
  } 
  pleop();
  plend();

  coltab();
  plsdev("psc");
  sprintf(filename,"stats-4_%i-%i.ps",*((*env).numbers),*((*env).numbers+niter-1));
  plsfnam(filename);
  plinit();
  plbop();
  //pladv(0);

  // ITERATION TIME    
  for (i=0;i<niter;i++) {
    sprintf(filename2,"deconvolution.%i",(int)numbers[i]);
    status=stat(filename2, &statbuffer);
    mtime=statbuffer.st_mtime;
    tempval[i]=(float)mtime;
    if (i==0) {strftime(tempstring,4096,"%d %b %R",localtime(&mtime));} 
    else {times[i]=(tempval[i]-tempval[i-1])/60.;}
    
    if (i==niter-1) {strftime(tempstring2,4096,"%d %b %R %Z",localtime(&mtime));}
  }
  sprintf(tempstring,"%s - %s ",tempstring,tempstring2);
  for (i=1;i<niter;i++) {
    tempval[i]=times[i];
  }

  plvpor(0.55, 0.90, 0.55, 0.90);
  //plvpor(0.10, 0.90, 0.10, 0.90);
  plwind(numbers[0], numbers[niter-1], 0, nmedian(tempval,niter,NULL)*3.);
  plcol0(1);
  plschr(2.0,1.0);
  sprintf(tempstring2,"Iteration time (minutes)");
  plmtex("t", 3.0, 0.20, 0.5,tempstring2);
  plmtex("t", 1.0, 0.30, 0.5,tempstring);
  plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  plcol0(4);plwid(2);    
  plline(niter,numbers,times);
  pleop();
  plend();
  printf("Wrote to %s \n",filename);
}


void plinthist(struct env_struct *env, struct data_struct *data, int pari, char *rfile, int flag, char *tlabel) {
  
  float ra,dec;
  float phi,psi;
  float *xpixels,*ypixels;
  int npixels;
  int i,x,y,xsize,ysize;
  float xwid,ywid,bin,xbin,ybin;
  float phio,psio,psic,phic,phi_p,psi_p;
  struct region_struct region;
  //int flag;
  double normconst=0.;
  int normlog=0.;

  if (((*env).redshift)!=0. && (*env).angdist!=0.) {
    normconst=pow(10,-14)/(4*PI*pow((*env).angdist*3.0857*pow(10,24)*(1+(*env).redshift) ,2));
    normlog=floor(log10(normconst));
    normconst=normconst/(pow(10,normlog));
    printf("normconst %e \n", normconst);
    printf("normlog %i \n", normlog);
  }


  makeregion(rfile, &region);
  if (region.type==1) {
    printf("xc yc xw yw %f %f %f %f \n",region.xc,region.yc,region.xw,region.yw);
  } else {
    printf("xc yc r %f %f %f \n",region.xc,region.yc,region.r);
  }
  xwid=(*env).xwid; ywid=(*env).ywid; bin=(*env).bin;
  xbin=bin; ybin=bin;
  if ((*env).xbin!=0 && (*env).ybin!=0) {
    xbin=(*env).xbin; ybin=(*env).ybin;
  }
  phio=(*env).phio; psio=(*env).psio;
  phic=xwid/2.; psic=ywid/2.;
  
  if (region.coordtype==1) {
    phic=phic-phio; psic=psic-psio;
  } 
  
  xsize=(int)rintf(xwid/xbin); ysize=(int)rintf(ywid/ybin);
  
  npixels=0;
  for (x=0;x<xsize;x++) {
    for (y=0;y<ysize;y++) {
      phi_p=x*xbin-phic;
      psi_p=y*ybin-psic;
      if (region.coordtype==0) {
	phipsi2radec(env,phi_p,psi_p,&ra,&dec);
	if (isinregion(ra,dec,region)) {npixels++;}
      } else if (region.coordtype==1) {
	if (isinregion(phi_p,psi_p,region)) {npixels++;}
      }
    }
  } 

  xpixels=(float*)malloc(npixels*sizeof(float));
  ypixels=(float*)malloc(npixels*sizeof(float));
  npixels=0;
  for (x=0;x<xsize;x++) {
    for (y=0;y<ysize;y++) {
      phi_p=x*xbin-phic;
      psi_p=y*ybin-psic;
      if (region.coordtype==0) {
	phipsi2radec(env,phi_p,psi_p,&ra,&dec);
	if (isinregion(ra,dec,region)) {
	  *(xpixels+npixels)=phi_p; *(ypixels+npixels)=psi_p; npixels++;}
      } else if (region.coordtype==1) {
	if (isinregion(phi_p,psi_p,region)) {
	  *(xpixels+npixels)=phi_p; *(ypixels+npixels)=psi_p; npixels++;}
      }
    }
  } 

  //for (i=0;i<npixels;i++) {
    //printf("px %f py %f \n",*(xpixels+i),*(ypixels+i));
  //}

  printf("LOCATED %i PIXELS \n",npixels);

  // here starts plotpaper copy
  flag=0;

  int niter,nblobs,nparams,j,k,kk,n,iter,iblob,par;
  int inorm, isigma, iphi, ipsi, irc, ibeta, nmodpars, pari_l, pari_h;
  float norm, lnsigma, parval, sigma;
  int *mods;
  char filename[4096], filename2[4096];
  char tempstring[4096];
  char tempstring2[4096];
  FILE *outfile;
  char **parnames;
  float normav, binmax;
  PLFLT tempfl, tempfl1, tempfl2;
  float vmin, vmax, delt, nbins;
  PLFLT *parvals;
  PLFLT *vbins;
  float *parbins, *parbins2, *parbins3, *parbins11, *parbins22;
  float *parbins_l, *parbins_m, *parbins_h;
  float *tempval, *tempvali, *zerob, *medbins;
  float imode, tmode;
  float *tnorms, *ttempval, ttmedi;
  int tnblobs, tk;
  float *norms, *v2bins, *nblobv;
  float *imodes, *avmodes, *medmodes;
  float *avmodes1, *medmodes1, *avmodes2, *medmodes2;
  float phi_b, psi_b;
  float modlo, modhi;
  float tempf;
  float normtot1, normtot2;

  coltab();
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  if (pari<-1 || pari>=(*env).npars) {return;}
  mods=(*env).modpars; nmodpars=(*env).nmodpars;
  parnames=(*env).parnames;
  nbins=(*env).pbin;

  // FILENAME; PLPLOT INIT
  if (flag!=2) {
    plsdev("psc");
    if (pari==-1) {
      sprintf(filename,"%s%i.%i-%i.ps",rfile,flag,*((*env).numbers),*((*env).numbers+niter-1));
      sprintf(filename2,"%s%i.%i-%i.txt",rfile,flag,*((*env).numbers),*((*env).numbers+niter-1));
    } else {
      sprintf(filename,"%s%i%s.%i-%i.ps",rfile,flag,*(parnames+pari),*((*env).numbers),*((*env).numbers+niter-1));
      sprintf(filename2,"%s%i%s.%i-%i.txt",rfile,flag,*(parnames+pari),*((*env).numbers),*((*env).numbers+niter-1));
    }
    plsfnam(filename);
    plinit();
  }

  pari_l=pari; pari_h=pari+1;
  if (pari==-1) {pari_l=0; pari_h=(*env).npars;}
  for (par=pari_l;par<pari_h;par++) {
  // ALLOCATE MEMORY
  vbins=(PLFLT*)malloc(nbins*sizeof(PLFLT));
  v2bins=(float*)malloc(nbins*sizeof(float));
  norms=(float*)malloc(nblobs*sizeof(float));
  parvals=(PLFLT*)calloc(niter,sizeof(PLFLT));
  nblobv=(float*)calloc(niter,sizeof(float));
  parbins=(float*)calloc(nbins,sizeof(float));
  parbins2=(float*)calloc(niter*nbins,sizeof(float));
  parbins3=(float*)calloc(niter*nbins,sizeof(float));
  parbins11=(float*)calloc(nbins,sizeof(float));
  parbins_l=(float*)calloc(nbins,sizeof(float));
  parbins_m=(float*)calloc(nbins,sizeof(float));
  parbins_h=(float*)calloc(nbins,sizeof(float));
  parbins22=(float*)calloc(niter*nbins,sizeof(float));
  medbins=(float*)calloc(nbins,sizeof(float));
  imodes=(float*)calloc(nbins,sizeof(float));

  avmodes=(float*)calloc(nbins,sizeof(float));
  medmodes=(float*)calloc(nbins,sizeof(float));
  avmodes1=(float*)calloc(nbins,sizeof(float));
  medmodes1=(float*)calloc(nbins,sizeof(float));
  avmodes2=(float*)calloc(nbins,sizeof(float));
  medmodes2=(float*)calloc(nbins,sizeof(float));


  tnorms=(float*)malloc(nblobs*niter*sizeof(float));
  ttempval=(float*)malloc(nblobs*niter*sizeof(float));
  tempval=(float*)malloc(nblobs*sizeof(float));
  tempvali=(float*)malloc(niter*sizeof(float));
  zerob=(float*)calloc(nbins,sizeof(float));

  // PLOT-DATA
  if (strcmp((*env).modname,"spatpoi")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+2);
  } else if (strcmp((*env).modname,"beta")==0) {
    iphi=*(mods+0); ipsi=*(mods+1);
    ibeta=*(mods+2); irc=*(mods+3);
    inorm=*(mods+4);
  } else {
    iphi=*(mods+0); ipsi=*(mods+1);
    inorm=*(mods+3);
    isigma=*(mods+2);
  }
  //inorm=*(mods+(nmodpars-1));
  //iphi=*(mods+0);
  //ipsi=*(mods+1);
  //isigma=*(mods+2);
  printf("nmodpars %i \n",nmodpars);
  printf("%i %i %i %i \n",inorm,iphi,ipsi,isigma);

  
  vmin=1E10;vmax=-1E10;tk=-1;
  for (j=0;j<niter;j++) {
    for (kk=0;kk<nblobs;kk++) {
      if (*(data->bad+(j*nblobs+kk))==1) {continue;}
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))<vmin) {
	vmin=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))>vmax) {
	vmax=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
    }
  }
  delt=(vmax-vmin)/nbins;

  normtot1=0.;normtot2=0;
  for (j=0;j<niter;j++) {
    printf("1ST %i / %i \n",j,niter);
    normav=0;k=-1;

    for (kk=0;kk<nblobs;kk++) {
      if (*(data->bad+(j*nblobs+kk))==1) {continue;}
      k++;tk++;
      phi_b=*(data->decon+(j*nblobs*nparams+kk*nparams+iphi));
      psi_b=*(data->decon+(j*nblobs*nparams+kk*nparams+ipsi));

      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))<vmin) {
	vmin=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+par))>vmax) {
	vmax=*(data->decon+(j*nblobs*nparams+kk*nparams+par)); }
      // SPATGAU 
      if (*(data->decon+(j*nblobs*nparams+kk*nparams+inorm))>0.01) {
	//printf("I is high %i %f \n",inorm,*(data->decon+(j*nblobs*nparams+kk*nparams+inorm)));
	continue;}
      norms[k]=0;
      if (strcmp((*env).modname,"spatgau")==0) {
	lnsigma=*(data->decon+(j*nblobs*nparams+kk*nparams+isigma));
	for (i=0;i<npixels;i++) {
	  norms[k]+=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm))*
	    spatgau(*(xpixels+i),*(ypixels+i),phi_b,psi_b,lnsigma)*bin*bin;
	  
	}
	
	// SGAU   
      } else if (strcmp((*env).modname,"sgau")==0) {
	lnsigma=*(data->decon+(j*nblobs*nparams+kk*nparams+isigma));
	sigma=exp(lnsigma);
	for (i=0;i<npixels;i++) {
	  if (sigma<bin) {
	    norms[k]+=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm))*
	      grspatgau(&bin,xpixels+i,ypixels+i,&phi_b,&psi_b,&sigma)*bin*bin;
	  } else {
	    norms[k]+=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm))*
	      rspatgau(xpixels+i,ypixels+i,&phi_b,&psi_b,&sigma)*bin*bin;
	  }
	} 
      } 
      normtot1+=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm));
      normtot2+=norms[k];

      tempval[k]=*(data->decon+(j*nblobs*nparams+kk*nparams+par));
      tnorms[tk]=norms[k];
      ttempval[tk]=tempval[k];
      normav+=norms[k];
      parvals[j]+=*(data->decon+(j*nblobs*nparams+kk*nparams+par))*(norms[k]);

      for (n=0;n<nbins;n++) {
	if ((tempval[k]>=vmin+delt*n) && (tempval[k]<vmin+delt*(n+1))) {
	  parbins[n]+=norms[k];
	  parbins2[((int)nbins*j+n)]+=norms[k];
	  parbins3[(niter*n+j)]+=norms[k];
	}
      }
    }
    

    if (k==-1) {continue;}
    nblobv[j]=k+1;
    parvals[j]=parvals[j]/normav;
    tempvali[j]=nmedian(tempval,nblobv[j],norms);
  }
  printf("NORMSTOT1 %f \n",normtot1);
  printf("NORMSTOT2 %f \n",normtot2);

  tnblobs=tk+1;
  ttmedi=nmedian(ttempval,tnblobs,tnorms);

  if ((*env).pmin!=(*env).pmax) {
    vmin=(*env).pmin; vmax=(*env).pmax;
  }

  // BIN-DATA
  
  for (i=0;i<nbins;i++) {
    vbins[i]=i*delt+vmin+delt/2.; 
    v2bins[i]=i*delt+vmin+delt/2.;}

  for (j=0;j<niter;j++) {
    for (n=0;n<nbins;n++) {
      if ((tempvali[j]>=vmin+delt*n) && (tempvali[j]<vmin+delt*(n+1))) {
	medbins[n]+=1;
      }
    }
  }
  //for (j=0;j<niter;j++) {
  //  printf("2ND %i / %i \n",j,niter);
  //  k=-1;
  //  for (kk=0;kk<nblobs;kk++) {
  //    if (*(data->bad+(j*nblobs+kk))==1) {continue;}
  //    k++;
  //    phi_b=*(data->decon+(j*nblobs*nparams+kk*nparams+iphi));
  //    psi_b=*(data->decon+(j*nblobs*nparams+kk*nparams+ipsi));
  //    norms[k]=0;
  //    // SPATGAU 
  //    if (strcmp((*env).modname,"spatgau")==0) {
  //	lnsigma=*(data->decon+(j*nblobs*nparams+kk*nparams+isigma));
  //	for (i=0;i<npixels;i++) {
  //	  norms[k]+=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm))*
  //	    spatgau(*(xpixels+i),*(ypixels+i),phi_b,psi_b,lnsigma)*bin*bin;
  //	}
  //	// SGAU   
  //    } else if (strcmp((*env).modname,"sgau")==0) {
  //	lnsigma=*(data->decon+(j*nblobs*nparams+kk*nparams+isigma));
  //	for (i=0;i<npixels;i++) {
  //	  norms[k]+=*(data->decon+(j*nblobs*nparams+kk*nparams+inorm))*
  //	    rspatgau(*(xpixels+i),*(ypixels+i),phi_b,psi_b,lnsigma)*bin*bin;
  //	} 
  //   } 

  //    parval=*(data->decon+(j*nblobs*nparams+kk*nparams+par));
      
  //    for (n=0;n<nbins;n++) {
  //	if ((parval>=vmin+delt*n) && (parval<vmin+delt*(n+1))) {
  //	  parbins[n]+=norms[k];
  //	  parbins2[((int)nbins*j+n)]+=norms[k];
  //	}
  //    }
  //  }
  //}



  // MODES MEDIANS
  getmodes(parbins2, v2bins, (int)nbins, niter, &imode, &tmode);
  getimodes(parbins2, v2bins, (int)nbins, niter, imodes);
  intervals(parbins3,(*env).clev,(int)nbins,niter,parbins_l,parbins_m,parbins_h);

  // PLOTS-MIN,MAX
  binmax=0;
  for (i=0;i<nbins;i++) {
    parbins[i]=parbins[i]/niter;
    if (normconst!=0.) {parbins[i]=parbins[i]/delt;}
    if (parbins[i]>binmax) {binmax=parbins[i];}
  }
  printf("delt %f  niter %i \n",delt,niter);
  printf("binmax 1 %f = binmax/delt/niter \n", binmax);
  printf("normconst %f   normlog %i \n", normconst,normlog);
  if (normconst!=0.) {
    tempf=floor(log10(binmax/normconst));
    normconst=normconst*pow(10,tempf);
    normlog=normlog-tempf;
  }
  printf("normconst %f   normlog %i \n", normconst,normlog);
  binmax=0.;
  for (i=0;i<nbins;i++) {
    if (normconst!=0.) {parbins[i]=parbins[i]/normconst;}
    if (parbins[i]>binmax) {binmax=parbins[i];}
  }
  printf("binmax 1 %f = binmax/delt \n", binmax);
  //getavmodes(parbins2, v2bins, (int)nbins, niter, avmodes, medmodes, niter/5);
  //getavmodes(parbins2, v2bins, (int)nbins, niter, avmodes1, medmodes1, niter/10);
  //getavmodes(parbins2, v2bins, (int)nbins, niter, avmodes2, medmodes2, niter/50);

  mysort(tempvali,niter);
  for (i=0;i<nbins;i++) {
    imodes[i]=imodes[i]/niter*binmax;
    medbins[i]=medbins[i]/niter*binmax;
    
    //avmodes[i]=avmodes[i]/niter*binmax;
    //medmodes[i]=medmodes[i]/niter*binmax;
    //avmodes1[i]=avmodes1[i]/niter*binmax;
    //medmodes1[i]=medmodes1[i]/niter*binmax;
    //avmodes2[i]=avmodes2[i]/niter*binmax;
    //medmodes2[i]=medmodes2[i]/niter*binmax;
    if (normconst!=0) {
      parbins_l[i]=parbins_l[i]/normconst/delt;//*niter;
      parbins_m[i]=parbins_m[i]/normconst/delt;//*niter;
      parbins_h[i]=parbins_h[i]/normconst/delt;//*niter;
    }
  }
  // PLOTS-MIN,MAX
  //binmax=0;
  //for (i=0;i<nbins;i++) {
  //  if (parbins_h[i]>binmax) {binmax=parbins_h[i];}
  //}

  // BINPLOT
  if (flag!=2) {
    plbop(); //pladv(0);
    plwid(2);
    plvpor(0.15, 0.85, 0.15, 0.85);
    plwind(vmin, vmax, 0, binmax);
    plcol0(1);
    plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  }
  pllsty(1);
  if (flag==2) {pllsty(3);}
  
  outfile=fopen(filename2,"w");
  for (i=0;i<nbins;i++) {
    fprintf(outfile, "%f %f %e %e %e %e \n",*(v2bins+i)-delt/2, *(v2bins+i)+delt/2,*(parbins+i),parbins_l[i],parbins_m[i],parbins_h[i]);
  }
  fprintf(outfile, "imedian: %f \n", tempvali[niter/2]);
  fprintf(outfile, "imode: %f \n", imode);  
  fclose(outfile);
  plcol0(2);
  plpsty(3);
  myfhist(v2bins,parbins_l,parbins_h,delt,nbins);
  plpsty(0);
  plcol0(6);
  myhist(v2bins,parbins_m,delt,nbins);
  plcol0(1);
  myhist(v2bins,parbins,delt,nbins);
  //plcol0(2);
  //myhist(v2bins,imodes,delt,nbins);
  //plcol0(3);
  //myhist(v2bins,medbins,delt,nbins);
  //plcol0(4);
  
  //plcol0(3);
  //plpsty(3);
  //myfhist(v2bins,zerob,avmodes2,delt,nbins);
  //plcol0(7);
  //plpsty(7);
  //myfhist(v2bins,zerob,medmodes2,delt,nbins);
  //plcol0(4);
  //plpsty(4);
  //myfhist(v2bins,zerob,avmodes1,delt,nbins);
  //plcol0(5);
  //plpsty(5);
  //myfhist(v2bins,zerob,medmodes1,delt,nbins);
  //plcol0(2);
  //plpsty(2);
  //myfhist(v2bins,zerob,avmodes,delt,nbins);
  //plcol0(3);
  //plpsty(3);
  //myfhist(v2bins,zerob,medmodes,delt,nbins);



  plcol0(1);
  plschr(6.0,1.0);
  //sprintf(tempstring,"I-mode: %.2f  T-mode: %.2f",imode,tmode);
  //sprintf(tempstring,"Mode %.3f",imode);
  //plptex(vmin+delt*(nbins*0.1), binmax*0.9, 0,0, 0, tempstring);
  //sprintf(tempstring,"I-medi: %.2f  T-medi: %.2f",tempvali[niter/2],ttmedi);
  sprintf(tempstring,"Median %.1f",tempvali[niter/2]);
  plptex(vmin+delt*(nbins*0.1), binmax*0.85, 0,0, 0, tempstring);
  sprintf(tempstring,"%s",tlabel);
  plptex(vmin+delt*(nbins*0.8), binmax*0.85, 0,0, 0.5, tempstring);
  
  //plcol0(2);
  //gethilo(imodes, v2bins, nbins, (float)((*env).clev), &modlo, &modhi);
  //sprintf(tempstring,"68 conf mod: %.3f - %.3f",modlo,modhi);
  //plptex(vmin+delt*(nbins*0.1), binmax*0.80, 0,0, 0, tempstring);
  //tempfl=modlo; tempfl1=modhi; tempfl2=binmax*0.1;
  //plerrx(1, &tempfl, &tempfl1, &tempfl2);
  //tempfl=imode; tempfl1=binmax*0.09;
  //plpoin(1, &tempfl, &tempfl1, 2);

  //plcol0(3);
  gethilo(parbins_m, v2bins, nbins, (float)((*env).clev), &modlo, &modhi);
  sprintf(tempstring,"%i: %.3f - %.3f",(*env).clev,modlo,modhi);
  plptex(vmin+delt*(nbins*0.1), binmax*0.75, 0,0, 0, tempstring);
  tempfl=modlo; tempfl1=modhi; tempfl2=binmax*0.05;
  //plerrx(1, &tempfl, &tempfl1, &tempfl2);
  tempfl=tempvali[niter/2]; tempfl1=binmax*0.04;
  //plpoin(1, &tempfl, &tempfl1, 2);  

  //gethilo(avmodes2, v2bins, nbins, (float)((*env).clev), &modlo, &modhi);
  //sprintf(tempstring,"Av: %i %.2f - %.2f",niter/50,modlo,modhi);
  //plptex(vmin+delt*(nbins*0.1), binmax*0.76, 0,0, 0, tempstring);
  //gethilo(medmodes2, v2bins, nbins, (float)((*env).clev), &modlo, &modhi);
  //sprintf(tempstring,"Med: %i %.2f - %.2f",niter/50,modlo,modhi);
  //plptex(vmin+delt*(nbins*0.1), binmax*0.77, 0,0, 0, tempstring);
  //plcol0(4);
  //gethilo(avmodes1, v2bins, nbins, (float)((*env).clev), &modlo, &modhi);
  //sprintf(tempstring,"Av: %i %.2f - %.2f",niter/10,modlo,modhi);
  //plptex(vmin+delt*(nbins*0.1), binmax*0.72, 0,0, 0, tempstring);
  //gethilo(medmodes1, v2bins, nbins, (float)((*env).clev), &modlo, &modhi);
  //sprintf(tempstring,"Med: %i %.2f - %.2f",niter/10,modlo,modhi);
  //plptex(vmin+delt*(nbins*0.1), binmax*0.69, 0,0, 0, tempstring);




  

  //plmtex("t", 2.0, 0.5, 0.9,tempstring);
  
  //if (par==0) { pllab("X-ray absorption [10#u22#d cm#u-2#d]",
  //	      "EM", ""); }
  if (strcmp(*(parnames+pari),"Temp")==0) {
    sprintf(tempstring2, "ICM Temperature [keV]");
  } else if (strcmp(*(parnames+pari),"Abun")==0) {
    sprintf(tempstring2, "ICM Abundance");
  } else if (strcmp(*(parnames+pari),"Reds")==0) {
    sprintf(tempstring2, "ICM Redshift");
  } else if (strcmp(*(parnames+pari),"Wabs")==0) {
    sprintf(tempstring2, "X-ray absorption [10#u22#d cm#u-2#d]");    
  }
  
  if (normconst==0) {
    pllab(tempstring2,"Emission Measure", "");
  } else {
    sprintf(tempstring,"EM [10#u%i#d cm#u-3#d keV#u-1#d]",-normlog);
    pllab(tempstring2,tempstring, "");
  }

  if (flag!=1) {
    pleop(); }
  // FREE MEM

  free(vbins);free(v2bins);
  free(norms);free(parvals);
  free(parbins);
  free(nblobv);
  }    
      
  if (flag!=1) {
    plend(); }
  printf("Wrote to %s \n",filename);

 
  return;
}


void makeregions(char *rfiles, struct region_struct *region, int *nregs) {
  FILE *freg;
  char line[4096], *sname;
  char *tempptr1;
  int i,j;
  sname=(char*)malloc(100*sizeof(char));
  j=0;
  freg=fopen(rfiles,"r");  
  if (freg!=NULL) {
    fgets(line,4096,freg);
    for (j=0;!feof(freg);j++) {
      tempptr1=strtok(line," ");
      sprintf(sname,"%s",tempptr1);
      if (strstr("circle",sname)!=NULL) {(*(region+j)).type=0;}
      if (strstr("box",sname)!=NULL) {(*(region+j)).type=1;}
      fgets(line,4096,freg);
      tempptr1=strtok(line," ");
      sprintf(sname,"%s",tempptr1);
      if (strstr("radec",sname)!=NULL) {(*(region+j)).coordtype=0;}
      if (strstr("phipsi",sname)!=NULL) {(*(region+j)).coordtype=1;}
      fgets(line,4096,freg);
      tempptr1=strtok(line," ");
      (*(region+j)).xc=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      (*(region+j)).yc=atof(tempptr1);
      tempptr1=strtok(NULL," ");
      
      if ((*(region+j)).coordtype==0) {
	if ((*(region+j)).type==0) {
	  (*(region+j)).r=atof(tempptr1)/3600.;
	} else if ((*(region+j)).type==1) {
	  (*(region+j)).xw=atof(tempptr1)/3600.;
	  tempptr1=strtok(NULL," ");
	  (*(region+j)).yw=atof(tempptr1)/3600.;
	}
      } 
      if ((*(region+j)).coordtype==1) {
	if ((*(region+j)).type==0) {
	  (*(region+j)).r=atof(tempptr1);
	} else if ((*(region+j)).type==1) {
	  (*(region+j)).xw=atof(tempptr1);
	  tempptr1=strtok(NULL," ");
	  (*(region+j)).yw=atof(tempptr1);
	}
      }
      fgets(line,4096,freg);
    }
  }
  *nregs=j;
}



void makeregion(char *rfile, struct region_struct *region) {
  FILE *freg;
  char line[4096], *sname;
  char *tempptr1;
  int i;
  sname=(char*)malloc(100*sizeof(char));

  freg=fopen(rfile,"r");  
  if (freg!=NULL) {
    fgets(line,4096,freg);
    tempptr1=strtok(line," ");
    sprintf(sname,"%s",tempptr1);
    if (strstr("circle",sname)!=NULL) {(*region).type=0;}
    if (strstr("box",sname)!=NULL) {(*region).type=1;}
    fgets(line,4096,freg);
    tempptr1=strtok(line," ");
    sprintf(sname,"%s",tempptr1);
    if (strstr("radec",sname)!=NULL) {(*region).coordtype=0;}
    if (strstr("phipsi",sname)!=NULL) {(*region).coordtype=1;}
    fgets(line,4096,freg);
    tempptr1=strtok(line," ");
    (*region).xc=atof(tempptr1);
    tempptr1=strtok(NULL," ");
    (*region).yc=atof(tempptr1);
    tempptr1=strtok(NULL," ");

    if ((*region).coordtype==0) {
      if ((*region).type==0) {
	(*region).r=atof(tempptr1)/3600.;
      } else if ((*region).type==1) {
	(*region).xw=atof(tempptr1)/3600.;
	tempptr1=strtok(NULL," ");
	(*region).yw=atof(tempptr1)/3600.;
      }
    } 
    if ((*region).coordtype==1) {
      if ((*region).type==0) {
	(*region).r=atof(tempptr1);
      } else if ((*region).type==1) {
	(*region).xw=atof(tempptr1);
	tempptr1=strtok(NULL," ");
	(*region).yw=atof(tempptr1);
      }
    }  
  }
}

int isinregion(float x, float y, struct region_struct region) 
{
  float radist;
  if (region.coordtype==0)
    {radist=(x-region.xc)/(1/cos(y/180*PI));}
  if (region.coordtype==1)
    {radist=(x-region.xc);}
  //printf("region type %i %i   %f %f %f \n",region.type,region.coordtype,region.xc,region.yc,region.r);
  //printf("radist decdist %f %f \n",radist*3600.,(y-region.yc)*3600.);
  if (region.type==0 && sqrt(pow(radist,2)+pow((y-region.yc),2))<=region.r) 
    {return 1;} 
  else if (region.type==1 && fabs(radist)<=region.xw/2 && fabs(y-region.yc)<=region.yw/2)
    {return 1;} 
  else {return 0;}
}

void plotspecs(struct env_struct *env, struct data_struct *data, int rgsflag) 
{
  int nspecs,i,j,k,n,niter,*numbers;
  char filename[4096],filename2[4096];
  char tempstring[4096],tempstring2[4096];
  float *vbins, *tempval, *tempval2, *tempdata;
  float sbin, smin, smax, delt;
  float datcts, maxcts, modcts;
  float maxresid, minresid;
  PLFLT *errh, *errl, *vplbins;
  PLFLT tempplflt[4];

  coltab();
  
  sbin=(*env).nspecbins; smin=(*env).specmin; smax=(*env).specmax;
  nspecs=(*env).nspecs; niter=(*env).niter; numbers=(*env).numbers;
  

  // ALLOCATE MEMORY
  tempval=(float*)calloc(sbin,sizeof(float));
  tempval2=(float*)calloc(sbin,sizeof(float));
  tempdata=(float*)calloc(sbin,sizeof(float));
  vbins=(float*)malloc(sbin*sizeof(float));
  vplbins=(PLFLT*)malloc(sbin*sizeof(PLFLT));
  errl=(PLFLT*)malloc(sbin*sizeof(PLFLT));
  errh=(PLFLT*)malloc(sbin*sizeof(PLFLT));
  
  delt=(smax-smin)/sbin; datcts=0; maxcts=0;
  printf("%i bins from %f to %f, means %f bins \n",(int)sbin,smin,smax,delt);

  //EFFA
  for (i=0;i<(*env).nspeceffa;i++) {
    for (j=0;j<sbin;j++) {
      tempval[j]+=*((*data).spectrum_e+i*(int)sbin+j);
    }
  }
  // CTS DATA
  for (i=0;i<sbin;i++) {
    vbins[i]=i*delt+smin+delt/2.;
    vplbins[i]=i*delt+smin+delt/2.;
    datcts+=*((*data).spectrum_d+i);
    *(errh+i)=*((*data).spectrum_d+i)+sqrt(*((*data).spectrum_d+i));
    *(errl+i)=*((*data).spectrum_d+i)-sqrt(*((*data).spectrum_d+i));
  }
  // CTS MOD/RENORM
  for (i=0;i<nspecs;i++) {
    modcts=0;
    for (j=0;j<sbin;j++) {
      modcts+=*((*data).spectrum_m+i*(int)sbin+j);
    } 
    for (j=0;j<sbin;j++) {
      *((*data).spectrum_m+((int)sbin*i+j))=*((*data).spectrum_m+((int)sbin*i+j))*datcts/modcts;
    }
  }
  // EFFA RENORM
  if ((*env).nspeceffa!=0) {
    for (j=0;j<sbin;j++) {
      if (tempval[j]!=0) {
	*((*data).spectrum_d+j)=*((*data).spectrum_d+j)/tempval[j];
	*(errh+j)=*(errh+j)/tempval[j];
	*(errl+j)=*(errl+j)/tempval[j];
      }
    }
    for (i=0;i<nspecs;i++) {
      for (j=0;j<sbin;j++) {
	if (tempval[j]!=0) {
	  *((*data).spectrum_m+((int)sbin*i+j))=*((*data).spectrum_m+((int)sbin*i+j))/tempval[j];
	}
      }
    }
  }

  for (i=0;i<sbin;i++) {
    if (*((*data).spectrum_d+i)>maxcts) {maxcts=*((*data).spectrum_d+i);}
  }
  // FILENAME; PLPLOT INIT
  plsdev("psc");
  sprintf(filename,"specs%i-%i.ps",numbers[0],numbers[niter-1]);
  plsfnam(filename);
  plinit();
  
  for (i=0;i<nspecs;i++) {
    plbop();
    //pladv(0);
    plwid(2);
    coltab();
    plvpor(0.10, 0.90, 0.30, 0.90);
    plwind(smin, smax, 0, maxcts*1.15);
    plcol0(1);
    
    plschr(3.0,1.0);
    plcol0(4);
    sprintf(tempstring,"Data spectrum"); 
    plmtex("t", 3.0, 0.15, 0.5,tempstring);
    plcol0(1);
    plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
    plsmin(0.,0.);
    plcol0(4);
    myhist(vbins,(*data).spectrum_d,delt,sbin);
    plerry(sbin,vplbins,errl,errh);
    plcol0(2);
    coltab2();
    
    plcol0(15-(int)fmod(i,13));
    myhist(vbins,(*data).spectrum_m+((int)sbin*i),delt,sbin);
    
    sprintf(tempstring,"Model spectrum (I:%i)",numbers[i]);

    plmtex("t", 1.0, 0.15, 0.5,tempstring);

    maxresid=-FLT_MAX; minresid=FLT_MAX;

    for (j=0;j<sbin;j++) {
      tempval[j]=*((*data).spectrum_d+j)/ *((*data).spectrum_m+((int)sbin*i)+j);
      
      if (tempval[j]<minresid) {minresid=tempval[j];}
      if (tempval[j]>maxresid) {maxresid=tempval[j];}
    }
    coltab();
    plcol0(1);
    plvpor(0.10, 0.90, 0.10, 0.25);
    plwind(smin, smax, minresid, maxresid);
    sprintf(tempstring,"Ratio"); 
    plmtex("t", 1.0, 0.05, 0.3,tempstring);
    plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
    myhist(vbins,tempval,delt,sbin);
    tempplflt[0]=smin; tempplflt[1]=smax;
    tempplflt[2]=1; tempplflt[3]=1;
    plline(2,tempplflt,tempplflt+2);
    pleop();
  }

  for (j=0;j<sbin;j++) {
    tempval[j]=0; tempdata[j]=*((*data).spectrum_d+j)/delt;
    errl[j]=errl[j]/delt; errh[j]=errh[j]/delt;
    if ((*env).specxtime!=0.) {
      errl[j]=errl[j]/(*env).specxtime;
      errh[j]=errh[j]/(*env).specxtime;
      tempdata[j]=tempdata[j]/(*env).specxtime;
    }

  }
  for (i=0;i<nspecs;i++) {    
    for (j=0;j<sbin;j++) {
      tempval[j]+=*((*data).spectrum_m+((int)sbin*i)+j);
    }  
  }
  for (j=0;j<sbin;j++) {
    tempval[j]=tempval[j]/(float)nspecs/delt;
    if ((*env).specxtime!=0.) {
      tempval[j]=tempval[j]/(*env).specxtime;
    }
  }
  plbop();
  //pladv(0);
  coltab();
  plvpor(0.10, 0.90, 0.30, 0.90);
  if ((*env).specxtime!=0.) {
    plwind(smin, smax, 0, maxcts*1.15/delt/(*env).specxtime);
  } else { 
    plwind(smin, smax, 0, maxcts*1.15/delt);
  }
  plcol0(1);
    
  plschr(3.0,1.0);
  plcol0(4);
  //sprintf(tempstring,"Data spectrum"); 
  //plmtex("t", 3.0, 0.15, 0.5,tempstring);
  plcol0(1);
  plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  plsmin(0.,0.);
  plcol0(1);
  plwid(2);
  pllsty(2);
  myhist(vbins,tempdata,delt,sbin);
  pllsty(1); plcol0(10); plwid(2);
  plerry(sbin,vplbins,errl,errh);
  plcol0(2);
  coltab2();
   

  plcol0(1);
  plwid(2);
  pllsty(1);
  //plcol0(15-(int)fmod(i,13));
  myhist(vbins,tempval,delt,sbin);
  
  //sprintf(tempstring,"Model spectrum (%i-%i)",numbers[0],numbers[niter-1]);

  //plmtex("t", 1.0, 0.15, 0.5,tempstring);
  
  if ((*env).specxtime!=0.) {
    pllab("", "Counts s#u-1#dkeV#u-1", "");
  } else {
    pllab("", "Counts keV#u-1", "");
  }
  maxresid=-FLT_MAX; minresid=FLT_MAX;

  for (j=0;j<sbin;j++) {
    tempval2[j]=tempdata[j]/tempval[j];
    errl[j]=errl[j]/tempval[j];
    errh[j]=errh[j]/tempval[j];
    if (tempval2[j]<minresid) {minresid=tempval2[j];}
    if (tempval2[j]>maxresid) {maxresid=tempval2[j];}
  }
  coltab();
  plcol0(1);
  plvpor(0.10, 0.90, 0.10, 0.25);
  plwind(smin, smax, minresid, maxresid);
  //sprintf(tempstring,"Ratio"); 
  //plmtex("t", 1.0, 0.05, 0.3,tempstring);
  plbox("bcstn", 0.0, 0, "bcstn", 0.0, 0);
  myhist(vbins,tempval2,delt,sbin);
  pllsty(1); plcol0(10); plwid(2);
  plerry(sbin,vplbins,errl,errh);
  plcol0(1);
  tempplflt[0]=smin; tempplflt[1]=smax;
  tempplflt[2]=1; tempplflt[3]=1;
  plline(2,tempplflt,tempplflt+2);
  if (rgsflag) {
    pllab("Photon Energy (A)", "Ratio", "");
  } else {
    pllab("Photon Energy (keV)", "Ratio", "");
  }

  pleop();
  plend();
  printf("Wrote to %s \n",filename);

}





void coltab()
{
  plscol0(0,255,255,255);
  plscol0(1,0,0,0);
  plscol0(2,190,0,0);
  plscol0(3,0,190,0);
  plscol0(4,0,0,190);
  plscol0(5,190,190,0);
  plscol0(6,190,0,190);
  plscol0(7,0,190,190);
  plscol0(8,100,0,0);
  plscol0(9,0,100,0);
  plscol0(10,0,0,100);
  plscol0(11,100,100,0);
  plscol0(12,100,0,100);
  plscol0(13,0,100,100);
  plscol0(14,0,100,190);
  plscol0(15,250,100,0);
}
void coltab2()
{
  plscol0(0,255,255,255);
  plscol0(1,0,0,0);
  plscol0(2,15,0,0);
  plscol0(3,30,0,0);
  plscol0(4,45,0,0);
  plscol0(5,60,0,0);
  plscol0(6,75,0,0);
  plscol0(7,90,0,0);
  plscol0(8,105,0,0);
  plscol0(9,120,0,0);
  plscol0(10,135,0,0);
  plscol0(11,150,0,0);
  plscol0(12,165,0,0);
  plscol0(13,180,0,0);
  plscol0(14,205,0,0);
  plscol0(15,250,0,0);
}
void getsubgrid(float phi_b,float psi_b,float lnsigma,float bin,float phic,float psic,int xsize,int ysize,int *xmi,int *xma,int *ymi,int *yma)
{
  float dist,sigma,dpix;
  //,cval,val,rb,rrb;
  //dist=2500.;
  //cval=spatgau(phi_b,psi_b,phi_b,psi_b,lnsigma);
  sigma=exp(lnsigma);
  dist=10*sigma;
  //printf("PHIB %f PSIB %f \n", phi_b,psi_b);
  //printf("LNSIGMA %f \n", lnsigma);
  //for (rb=0;rb<200;rb++) {
  //  rrb=rb*12.5; // 30 arcmin max
  //  val=spatgau(phi_b+rrb,psi_b,phi_b,psi_b,lnsigma);
  //  if (val*5000000.<cval) {dist=rrb; break;}
  //}
  dpix=dist/bin;
  
  *xmi=(int)((phi_b+phic)/bin-dpix);  *xma=(int)((phi_b+phic)/bin+dpix);
  *ymi=(int)((psi_b+psic)/bin-dpix);  *yma=(int)((psi_b+psic)/bin+dpix);
  if (*xmi<0) {*xmi=0;}
  if (*xma>xsize) {*xma=xsize;}
  if (*ymi<0) {*ymi=0;}
  if (*yma>ysize) {*yma=ysize;}
  //printf("X %i %i Y %i %i PIX %f SIGMA %f \n",*xmi,*xma,*ymi,*yma,dpix,lnsigma);
}


void phipsi2radec(struct env_struct *env, float phi, float psi, float *ra, float *dec) {
  float raref,decref;
  float phio,psio;
  float phirot,psirot;
  float posra, posdec,posang;
  int atthk;
  
  phio=(*env).phio; psio=(*env).psio;
  posang=(*env).posang-PI/2.;
  posra=(*env).posra; posdec=(*env).posdec;

  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    atthk=0;
  } else { atthk=1; }
  
  if (!atthk) {printf("Operation not possible without atthk.fits \n"); return;}

  psi=-(psi-psio);
  phi=phi-phio;
  phirot=phi*cos(posang)-psi*sin(posang);
  psirot=phi*sin(posang)+psi*cos(posang);

  raref=posra+(1/cos(posdec/180*PI))*((-phio)*cos(posang)-(psio)*sin(posang))/3600.;
  decref=posdec-((-phio)*sin(posang)+(psio)*cos(posang))/3600.;
  
  *ra=raref-(1/cos(posdec/180*PI))*(phirot/3600.);
  *dec=decref+(psirot/3600.);

  //printf("ra %f dec %f \n",*ra,*dec);

}

// SHOULD CHECK THIS BEFORE USING// TESTED, seems to work ok
void radec2phipsi(struct env_struct *env, float ra, float dec, float *phi, float *psi) {
  float raref,decref;
  float phio,psio;
  float phirot,psirot;
  float posra, posdec,posang;
  int atthk;

  phio=(*env).phio; psio=(*env).psio;
  posang=(*env).posang-PI/2.;
  posra=(*env).posra; posdec=(*env).posdec;

  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    atthk=0;
  } else { atthk=1; }
  
  if (!atthk) {printf("Operation not possible without atthk.fits \n"); return;}

  raref=posra+(1/cos(posdec/180*PI))*((-phio)*cos(posang)-(psio)*sin(posang))/3600.;
  decref=posdec-((-phio)*sin(posang)+(psio)*cos(posang))/3600.;

  psirot=(dec-decref)*3600.;
  phirot=-(ra-raref)/(1/cos(posdec/180*PI))*3600.;

  *phi=phirot*cos(posang)+psirot*sin(posang);
  *psi=-phirot*sin(posang)+psirot*cos(posang);

  
  *phi=*phi+phio;
  *psi=psio-*psi;
}


void rotatesky(struct env_struct *env, struct data_struct *data, int iter, float *phi, float *psi, int iphi, int ipsi)
{
  int nblobs,nparams;
  //int *mods,nmodpars,niter;
  int k,atthk;
  float posang, phi1, psi1;
  float phio, psio;
  nblobs=(*env).nblobs; //niter=(*env).niter;
  nparams=(*env).nparams;
  //mods=(*env).modpars;
  //nmodpars=(*env).nmodpars;
  phio=(*env).phio; psio=(*env).psio;
  posang=(*env).posang-PI/2.;
  //iphi=*(mods+0); ipsi=*(mods+1);
  if ((*env).posang==0 && (*env).posra==0 && (*env).posdec==0) {
    atthk=0;
  } else { atthk=1; }

  for (k=0;k<nblobs;k++){
    phi1=*(data->decon+(iter*nblobs*nparams+k*nparams+iphi));
    psi1=*(data->decon+(iter*nblobs*nparams+k*nparams+ipsi));
    if (!atthk) {*(phi+k)=phi1; *(psi+k)=psi1; continue;}
    //printf("O PHI PSI %f %f \n",phi1,psi1);
    psi1=-(psi1-psio);
    phi1=phi1-phio;
    *(phi+k)=phi1*cos(posang)-psi1*sin(posang);
    *(psi+k)=phi1*sin(posang)+psi1*cos(posang);
    
  }
}

void getphipsi(struct env_struct *env, struct data_struct *data, int iter, float *phi, float *psi) {
  int nblobs,niter,nparams;
  int *mods;
  int iphi,ipsi,k;
  float phi1, psi1;
  nblobs=(*env).nblobs; niter=(*env).niter;
  nparams=(*env).nparams;
  mods=(*env).modpars;
  iphi=*(mods+0); ipsi=*(mods+1);
  for (k=0;k<nblobs;k++){
    *(phi+k)=*(data->decon+(iter*nblobs*nparams+k*nparams+iphi));
    *(psi+k)=*(data->decon+(iter*nblobs*nparams+k*nparams+ipsi));
  }
}

void clearbad(struct env_struct *env, struct data_struct *data)
{
  int param,i,b,nbad; float max,min;
  int niter,nblobs,nparams;
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
    
  printf("CLEAR BLOBS\n");
  for (i=0;i<niter;i++) {
    for (b=0;b<nblobs;b++) {
      *(data->bad+(i*nblobs+b))=0;
    }
  }
}

void filter(struct env_struct *env, struct data_struct *data, char *expression)
{
  char *tempptr, **parnames;
  int param,i,b,nbad; float max,min;
  int niter,nblobs,nparams;
  niter=(*env).niter; nblobs=(*env).nblobs; nparams=(*env).nparams;
  parnames=(*env).parnames;
  
  //printf("%s \n", expression);
  tempptr=strtok(expression,"=_%");
  while (tempptr!=NULL) {
    param=atoi(tempptr);
    //printf("%i \n", param);
    tempptr=strtok(NULL,"=_%");
    min=atof(tempptr);
    //printf("%f \n", min);
    tempptr=strtok(NULL,"=_%");
    max=atof(tempptr);
    //printf("%f \n", max);
    tempptr=strtok(NULL,"=_%");
    printf("Filter %s : %f .. %f\n",*(parnames+param),min,max);
    for (i=0;i<niter;i++) {
      printf("Iteration: %i -- ",*((*env).numbers+i));
      nbad=0;
      for (b=0;b<nblobs;b++) {
        if (*(data->decon+(i*nblobs*nparams+b*nparams+param))<min ||
	    *(data->decon+(i*nblobs*nparams+b*nparams+param))>max) {
	  *(data->bad+(i*nblobs+b))=1; nbad++;
	}
      }
      printf("%i bad  blobs. \n",nbad);
    }
 

  }
}
float grspatgau(float *bin, float *phi_p, float *psi_p, float *phi_b, float *psi_b, float *sigma)
{
  float nav=0,x,y;
  int i,j;
  for(i=0;i<10;i++) {
    for(j=0;j<10;j++) {
      x=*phi_p+(5-(float)i)/10*(*bin);
      y=*psi_p+(5-(float)j)/10*(*bin);
      nav+=rspatgau(&x,&y,phi_b,psi_b,sigma);
    }
  }
  return nav/100;
}

float rspatgau(float *phi_p, float *psi_p, float *phi_b, float *psi_b, float *sigma)
{
  //float r, sigma;
  //r=sqrt(pow(phi_p-phi_b,2)+pow(psi_p-psi_b,2));
  //sigma=exp(lnsigma);
  //return exp(-(pow(r,2))/(2*pow(sigma,2)))/(2*PI*pow(sigma,2));
  return exp( -( (*phi_p-*phi_b)*(*phi_p-*phi_b) + (*psi_p-*psi_b)*(*psi_p-*psi_b) ) / (2*(*sigma)*(*sigma))) / (2*PI*((*sigma)*(*sigma)));
}

float spatgau(float phi_p, float psi_p, float phi_b, float psi_b, float lnsigma)
{
  //float r, sigma;
  //r=sqrt(pow(phi_p-phi_b,2)+pow(psi_p-psi_b,2));
  //sigma=exp(lnsigma);
  //return exp(-(pow(r,2))/(2*pow(sigma,2)))/(2*PI*pow(sigma,2));
  return exp(-(pow(phi_p-phi_b,2)+pow(psi_p-psi_b,2))/(2*pow(exp(lnsigma),2)))/(2*PI*pow(exp(lnsigma),2)) * (exp(lnsigma)/(sqrt(pow(phi_p-phi_b,2)+pow(psi_p-psi_b,2))));
}


float betamodel(float phi_p, float psi_p, float phi_b, float psi_b, float beta, float rc) 
{
  float r,t1,t2,rmax,tot;
  rmax=10000;
  //printf("betaTT %f rc %f \n", beta,rc);
  r=sqrt( pow(phi_p-phi_b,2)+pow(psi_p-psi_b,2) );
  t1=(1+ pow(r,2) / pow(rc,2));
  //t2=pow(t1, -3*beta+1/2);
  t2=pow(t1, -3*beta);

  //if (beta==0.5) {
  if (beta==1/3) {
    tot=-1* pow(rc,2) * (log(pow(rc,2)) - log(pow(rc,2)+pow(rmax,2)))*PI;
  } else {
    //tot=-2*PI/(6*beta-3)*( -pow(rc,2)+ (pow(rc,2)+pow(rmax,2)) * pow((1+pow(rmax,2)/pow(rc,2)),-3*beta+1/2) );
    tot=2*PI/(6*beta-2)*( pow(rc,2) - (pow(rc,2)+pow(rmax,2)) * pow((1+pow(rmax,2)/pow(rc,2)),-3*beta) );
  }
  //printf("r %f t1 %f t2 %f tot %f t2/tot %f \n", r,t1,t2,tot,t2/tot);
  return t2/tot; 
}

int getarg(int argc, char **argv, int *parameter, int *i) 
{
  if (*i+1==argc || (**(argv+*i+1)=='-' && !isdigit(**(argv+*i+2)))) {
    *parameter=-1; return 1;
  } else if (isdigit(**(argv+*i+1)) || 
	     (**(argv+*i+1)=='-' && isdigit(**(argv+*i+2)))) {
    *parameter=atoi(*(argv+*i+1)); *i++; return 1;
  } else {printf("Argument of %s not numerical \n",*(argv+*i)); return 0;}
}

int main(int argc, char **argv)
{
  int i,j,k,parameter;
  char *tempptr;
  char *rfile;
  char *file1, *file2;
  char *tempstring;
  float r;
  extern int errno; 
  struct data_struct *data;
  struct env_struct *env;
  float testra,testdec,testphi,testpsi;
  float lnsigma, normtot;

  rfile=(char*)malloc(64*sizeof(char*));
  tempstring=(char*)malloc(64*sizeof(char*));

  data=(struct data_struct*)malloc(9*sizeof(float*)+2*sizeof(int*));
  env=(struct env_struct*)malloc(25*sizeof(float)+18*sizeof(int)+8*sizeof(int*)+2*sizeof(int**)+1*sizeof(float*)+1*sizeof(char***)+2*sizeof(char**)+2*sizeof(char*));
  for (i=0;i<argc;i++) {
    if (strstr("-help",*(argv+i))!=NULL) {
      printhelp();return 0;
    }

    if (strcmp("-pratiol",*(argv+i))==0) {
      file1=*(argv+i+1); i++;
      file2=*(argv+i+1); i++;
      r=atof(*(argv+i+1)); i++;
      pratiol(file1,file2,r);return 0;
      
    }
    if (strstr("-mass",*(argv+i))!=NULL) {
      if (!handleargs(env, argc, argv)) {return;}
      if (!checkdatasize(env)) {return;}
      (*env).stopno=0; read(env, data);
      plot3dmass(env, data); return 0;
    }
  }
  printf("Before handleargs \n");
  if (!handleargs(env, argc, argv)) {return;}
  printf("Before checkdatasize \n");
  if (!checkdatasize(env)) {return;}
  printf("Before read \n");
  read(env, data);
    
  printf("MODEL %i %i %s \n",(*env).npars,(*env).nmodpars,(*env).modname);
  //printf("ra dec roll %f %f %f \n",(*env).rapnt,(*env).decpnt,(*env).rollpnt);

  for (i=0;i<argc;i++) {
    if (strstr(*(argv+i),"-clearbad")!=NULL) {
      clearbad(env, data);
    }

    if (strstr(*(argv+i),"-select")!=NULL || strstr(*(argv+i),"-filter")!=NULL) {
      tempptr=*(argv+i)+7;
      if (*tempptr=='%') {
	filter(env, data, tempptr);
      } else {
	printf("MALFORMED SELECTION EXPRESSION \n");
	printf("%PAR=MIN_MAX%PAR=MIN_MAX%  \n");
      }
    }
    if (strcmp("-testspat",*(argv+i))==0) {
      normtot=0.;
      lnsigma=atof(*(argv+i+1)); i++;
      for (j=0;j<20;j++) {
	for (k=0;k<20;k++) {
	  printf("%i  %i    %f \n",j,k,spatgau((float)(j-10),(float)(k-10),0.01,0.01,lnsigma));
	  normtot=normtot+(spatgau((float)(j-10),(float)(k-10),0.01,0.01,lnsigma));
	  printf("%f \n",normtot);
	}
      }
      printf("your normtot %f \n",normtot);
    }



    if (strcmp("-test",*(argv+i))==0) {
      testra=atof(*(argv+i+1)); i++;
      testdec=atof(*(argv+i+1)); i++;

      radec2phipsi(env, testra, testdec, &testphi, &testpsi);
      printf("%f %f   ->   %f %f \n",testra,testdec,testphi,testpsi);

      phipsi2radec(env, testphi, testpsi, &testra, &testdec);
      radec2phipsi(env, testra, testdec, &testphi, &testpsi);
      phipsi2radec(env, testphi, testpsi, &testra, &testdec);
      printf("%f %f   ->   %f %f \n",testphi,testpsi,testra,testdec);


    }

    if (strstr("-lum",*(argv+i))!=NULL) {
      plotlum(env, data, 0); continue;
    }
    if (strstr("-slum",*(argv+i))!=NULL) {
      //printf("select SLUM \n");
      plotlum(env, data, 1); continue;
    }
    if (strstr("-alum",*(argv+i))!=NULL) {
      printf("select ALUM \n");
      plotlum(env, data, 2); continue;
    }
    if (strstr("-par",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotpar(env, data, parameter, 0);} else {break;}
      continue;
    }
    if (strstr("-seq",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotpar(env, data, parameter, 1);} else {break;}
      continue;
    }
    if (strstr("-ave",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotpar(env, data, parameter, 2);} else {break;}
      continue;
    }
    if (strstr("-prad",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotrad(env, data, parameter, 0);} else {break;}
      continue;
    }
    if (strstr("-srad",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotrad(env, data, parameter, 1);} else {break;}
      continue;
    }
    if (strstr("-arad",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotrad(env, data, parameter, 2);} else {break;}
      continue;
    }
    if (strstr("-dstat",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotdstat(env, data, parameter, 0);} else {break;}
    }

    if (strstr("-pstat",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotpaper(env, data, parameter, 0);} else {break;}
    }
    if (strstr("-pfstat",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotpaper(env, data, parameter, 1);} else {break;}
    }
    if (strstr("-plstat",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotpaper(env, data, parameter, 2);} else {break;}
    }

    if (strstr("-ppstat",*(argv+i))!=NULL) {
      parameter=atoi(*(argv+i+1)); i++;
      rfile=*(argv+i+1); i++;
      if (i+1<argc && **(argv+i+1)!='-') {
	tempstring=*(argv+i+1); i++;
      }
      plinthist(env, data, parameter, rfile, 0, tempstring);
    }

    if (strstr("-ppfstat",*(argv+i))!=NULL) {
      parameter=atoi(*(argv+i+1)); i++;
      rfile=*(argv+i+1); i++;
      plinthist(env, data, parameter, rfile, 1, tempstring);
    }
    if (strstr("-pplstat",*(argv+i))!=NULL) {
      parameter=atoi(*(argv+i+1)); i++;
      rfile=*(argv+i+1); i++;
      plinthist(env, data, parameter, rfile, 2, tempstring);
    }



    if (strstr("-dbstat",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotdstat(env, data, parameter, 1);} else {break;}
    }    
    if (strstr("-dlstat",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotdstat(env, data, parameter, 2);} else {break;}
    }  
    if (strstr("-stat",*(argv+i))!=NULL) {
      plotstat(env, data);
    }
    if (strstr("-spec",*(argv+i))!=NULL) {
      readspec(env, data, 0);
      plotspecs(env, data, 0);
    }
    if (strstr("-rspec",*(argv+i))!=NULL) {
      readspec(env, data, 1);
      plotspecs(env, data, 1);
    }
    if (strstr("-range",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotrange(env, data, parameter, 2);} else {break;}
    }
    if (strstr("-srange",*(argv+i))!=NULL) {
      if (getarg(argc, argv, &parameter, &i)) {
	plotrange(env, data, parameter, 1);} else {break;}
    }
    if (strstr("-three",*(argv+i))!=NULL) {
      readz(env, data);
      threedee(env, data);
    }
    if (strstr("-lum3D",*(argv+i))!=NULL) {
      readz(env, data);
      if ((*env).readz==1) {
	plot3dlum(env, data, 0);
      } continue;
    }
    if (strstr("-slum3D",*(argv+i))!=NULL) {
      readz(env, data);
      if ((*env).readz==1) {
	plot3dlum(env, data, 1);
      } continue;
    }
    if (strstr("-alum3D",*(argv+i))!=NULL) {
      readz(env, data);
      if ((*env).readz==1) {
	plot3dlum(env, data, 2);
      } continue;
    }
    if (strstr("-par3D",*(argv+i))!=NULL) {
      readz(env, data);
      if ((*env).readz==1) {
	if (getarg(argc, argv, &parameter, &i)) {
	  plot3dpar(env, data, parameter, 0);} else {break;}
      } continue;
    }
    if (strstr("-seq3D",*(argv+i))!=NULL) {
      readz(env, data);
      if ((*env).readz==1) {
	if (getarg(argc, argv, &parameter, &i)) {
	  plot3dpar(env, data, parameter, 1);} else {break;}
      } continue;
    }
    if (strstr("-ave3D",*(argv+i))!=NULL) {
      readz(env, data);
      if ((*env).readz==1) {
	if (getarg(argc, argv, &parameter, &i)) {
	  plot3dpar(env, data, parameter, 2);} else {break;}
      } continue;
    }    
    


  }
  free(env); free(data);
}
