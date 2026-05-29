#include "../rgs_mc/rgs_mc.h"
#include "../epic_mc/epic.h"
#include "../acis_mc/acis.h"
#include <stdio.h>
#include "usermodel.h"
#include "adaptivebin.h"


//#define USE_ACIS 1
#define NMODELPHIS 1000
#define NMODELPSIS 1000
#define MAXPARAMS 340
#define MAXEPARAMS 342
#define NCOMP 20
#define NMODELENERGIES 9999
#define PARAMSPERMODEL 340
#define MULMODELS      10
#define MAXMODELS      200
#define NRS            3600
#define MAXR           3600
#define NUMELEMENTS    50
#define NUMTS          41
#define NUMOSC         95
#define NCALIB         1000
#define ALLOCSIZE      10000
#define MAXRBETA       3600
#define LARGE 1000000000.0

/* PHYSICAL CONSTANTS */

#define K_BOLTZ        1.380658e-16    /*erg K^-1*/
#define MU             0.63
#define MP             1.6726231e-24   /*g*/
#define ME             9.1093897e-28   /*g*/
#define PARSEC         3.085678e18     /*cm*/
#define YEAR           3.15569e7       /*s*/
#define G              6.67259e-8      /*dyn cm^2 g^-2*/
#define K_COND         4.6e13          /*ergs s^-1 cm^-1 K-1*/
#define ERGKEV         1.602177e-9     /*ergs keV^-1*/
#define RY             13.59           /*eV*/
#define C_LIGHT        2.9979e10       /*cm s^-1*/
#define M_SUN          1.98910e33      /*g*/

typedef struct {
    int *beta;
    int *y;
    int *ph;
    int *rgs;
    unsigned long *c;
    unsigned long nphotons;
    float *wave;
    float *xdsp;
    float *azim;
    int *recalculate;
  int *binned_a;
  int *binned_b;
  long *binned_c;
} photon_struct;

typedef struct {
  float *lambda;
  float *phi;
  float *psi;
  int *sc;
} photon_model_struct;

typedef struct {
  float *phi;
  float *psi;
  float *lambda;
  unsigned long nphotons[MAXMODELS];
  unsigned long totalphotons;
  int nmodels;
} spatial_event_struct;


typedef struct {
  int aspec;
  int mspec[MULMODELS];
  int nmspec;
  int spat;
} comp_struct;

typedef struct {
  char name[10];
  char unit[10];
  float def;
  float ulimit;
  float llimit;
  float defstep;
} param_struct;

typedef struct {
  char name1[10];
  char name2[10];
    param_struct param[PARAMSPERMODEL]; 
/*      param_struct *param; */
  int nparam;
  int type;
} xspec_struct;

typedef struct {
  float theta;
  float sigmagrat;
  float sigmamirr;
  float *xdsparray;
  float *betaarray;
  float *calibarray;
  float *calibarrayx;
  float *pharray;
  float *ph2array;
  float *noisearray;
  float xdspc;
  float norm[7];
  float noisetheta;
  float particlenorm;
  float sigmab;
  float sigmax;
  float lhigh;
  float llow;
  float scatterfrac;
  float noisecalib;
} rgsback_struct;

typedef struct {
  float *particlearray;
  float *particlearray2;
  float *noisearray;
  float particleslope;
  float particleslope2;
  float particlefrac;
  float particlefrac2;
  float particlenorm[2];
  float cukwidth;
  float cukcircle;
  float cukcenter[2];
  float noisefrac;
  float noiseexp;
  float noisenorm[2];
  float linenorm[22];
  float clinenorm[22];   //enhsin
  float linearray[22];
  float cfrac[4];
} epicback_struct;

typedef struct {
  float D;
  float beta;
  float rc;
  float numrc;
  float K;
  float temp;
  float maxr;
  float redshift;
  float density[NRS+1];
  float temperature[NRS+1];
  float abundancescale[NRS+1];
  float velocity[NRS+1];
  double **dmdensity;
  double *dmgrid;
  double sdmdensity[NRS+1];
  double **hydro;
  float rcsize;
  double dmintegral[NRS+1];
  float *tempwave[NRS+1];
  float densemiss[NRS+1];
  float flux[NRS+1];
  float total[NRS+1];
  float dm0;
  float n0;
  float w0;
  int alpha;
  float nh;
  float thermalfactor;
  float coolingfactor;
  float tvrexp;
  float tvralpha;
  float thot;
  float tcool;
  float mu;
  float shearturb;
  float bulkturb;
  float prand;
  float elementalabundance[NUMELEMENTS+4];
  float mekalpar[20];
  float temppar[20];
  float wapar[10];
  float waphotoarr[NMODELENERGIES];
  int ct;
  float rsswitch;
  int tempswitch;
  int mondswitch;
  float mdot0;
  float nhcool;
  float rcool;
  float ambient[NMODELENERGIES];
  float r0;
  float machnumber;
  float atomicfix;
   FILE *fileptr; 
} resonant_struct;

typedef struct {
  float *fractionalabundance;
  float temperature[NUMTS];
} abund_struct;

typedef struct {
  int atomicnumber[NUMOSC];
  float atomicweight[NUMOSC];
  int ionnumber[NUMOSC];
  float wavelength[NUMOSC];
  float f[NUMOSC];
  float abundance[NUMOSC];
} osc_struct;


typedef struct {
  float *modellambdagrid[NCOMP];
  float lambdagrid[NMODELENERGIES]; 
  float energygrid[NMODELENERGIES+1+NMODELENERGIES]; 
  comp_struct comp[NCOMP];
  xspec_struct xs[MAXMODELS];
  int tied[MAXPARAMS];
  int ncomponents;
  int ptu[NCOMP];       /* 1 if point, 2 if uniform, 3 if sphere, 4 if shell */
  /* 5 if beta model  6 if resonant scattering beta model 7 if cluster model*/
  /* 8 is image mode  9 if in photon mode */
  float pta[NCOMP];
  float ptb[NCOMP];
  float ptr[NCOMP];
  float ptp[NCOMP];
  float ptc[NCOMP];
  int ptv[NCOMP];
  float ptrgrid[NCOMP][MAXRBETA];
  float relnorm[NCOMP]; /* relative normalization of model */
  float norm[NCOMP];    /* xspec type normalization */
  float normstep[NCOMP];/* xspec type step */
  float frac[NCOMP];    /* fraction of photons generated (pre-mc) */
  float cfrac[NCOMP];
  int normpos[NCOMP];
  int fixratiofrom;
  int fixratioto;
  float fixratiovalue;
  float params[MAXPARAMS];
  float stepp[MAXPARAMS];
  float paraml[MAXPARAMS];
  float paramu[MAXPARAMS];
  int nparams;
  float time;
  unsigned long ntot;
  photon_model_struct pho;
  float rgsmul;
  float gtifrac;
  int noccd;
  rgsback_struct rgsb[10];
  epicback_struct epicb[10];
  resonant_struct res;
  int scatter;
  float threshold[18];  
  abund_struct abund;
  osc_struct osc;
  int rgsback;
  int epicback;
  int acisback;
  int cluster;
  int trbetars;
  int photon;
  int multiphase;
  spatial_event_struct es;
  float ltabundance[12];
  float *ltphoto[36];
  float *ltiphoto;
  float vbroaden;
  int usmc;
  float *prparams;
  float *phopr;
  int prparflag;
  userspectralmc_struct userspectralmc;
} model_struct;

typedef struct {
  long output_mode; 
  int sim;
  int decon;
  int cdecon;
  float *tarray;
  float *rarray;
  float *ncarray;
  double prcm;
  int print;
  int bit;
  float prlow;
  float prhigh;
  int bootstrap;
  float overfactor;
  float overfactorincrease;
  float binsize[3];
  int binsizemode;
  double chi;
  double poisson_chi;
  float dof;
  int chibit;
  int chimode;
  float randomization;
  float annealinitt;
  float annealmint;
  float annealpower;
  float redshift;
  float selectedchi;
  float selectedweight;
  int markovchain;
  int iteration;
  float maxy;
  int flux;
  int instrument; /* 0=rgs, 1=chandra */
  int backgroundset;
  int backgroundcomp;
   /*[0]: MOS rev number */
   /*[1]: PN Observing Mode 0=Extended Frame, 1=Full Frame */
   /*[2]: MOS 0=Thin1, 1=Thin2, 2=Medium, 3=Thick */
  int instrumentmode[3];
  unsigned long minphoton;
  unsigned long maxphoton;
  int fastmode;
  int fastmode_data;
  int mpirank;
  int mpisize;
  int ctsperbin;
  long nadapbins;
  int seqbins;
  int adapflag;
  struct bin_struct *bintree;
  float adapratio[3];
/*   float *runninghist; */
/*   float *runningover; */
/*   float *runningdisc; */
/*   int runninginit; */
/*   float runningoverdisc; */
/*   int nrunningavg; */
 /* Chandra STUFF */
  char acisdetfile[4096];
  int acisnline;
  float dphi;
  float dpsi;
  float drot, cosdrot, sindrot;
  int freenorm;
  float freenormvalue;
  float freenormstep;
  int switchstat;
  unsigned long currnormvalue;
} mode_struct;

void xmc_output_path(char *path, const char *name);
