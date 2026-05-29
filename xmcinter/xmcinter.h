#define MAXPARAMS 200
#define PI 3.1415927
#define NaN pow(FLT_MAX,FLT_MAX);
#define MAXMODS 20
#define MAXNEWPARS 20

struct env_struct{
  int *numbers;
  int nparams;
  int niter;
  int nblobs;
  int clev;
  int startno,stopno,step;
  float xwid,ywid,zwid,bin,pbin;
  float xbin,ybin;
  float pmin,pmax;
  float posang,posra,posdec;
  char **parnames;
  char *modname;
  int *modpars, *parnums;
  int npars,nmodpars;
  //combo parameters
  int nnewpars;
  int *newpars;
  int *newparin;
  int *newpari;
  float *newparf;
  //
  int nspecs,nspeceffa;
  float specmax,specmin,nspecbins;
  float specxtime;
  float redshift;
  float angdist;
  int sigmaplot;
  int fluxplot;
  //3d stuff
  int readz;
  float phio3D, psio3D, rlim3D;
  int nrbins3D, Nloops3D;
  float phio, psio;
  float rao, deco;
  float rapnt, decpnt, rollpnt; // Chandra
  //multmodels
  int nmultmod;
  char ***mparnames;
  char **mmodname;
  int **mmodpars, **mparnums;
  int *mnpars,*mnmodpars;
  char *regfile;
};

struct data_struct{
  float *flux;
  float *decon;
  float *mean;
  float *sigma;
  int *changed;
  float *stat;
  float *z;
  int *bad;
  float *spectrum_d, *spectrum_m, *spectrum_e;
};

struct region_struct{
  int type;
  int coordtype;
  float xc,yc;
  float r;
  float xw,yw;
  
};

void pratio(int, int, float*, float*, double[], float*, float*, double, int);
void pratiol(char*, char*, float);

void genbeta(struct env_struct*, float*, float, float, float, float, float, float);

int handleargs(struct env_struct*, int, char**);

void read(struct env_struct*, struct data_struct*);
// void readatthk(struct env_struct*, struct data_struct*);
void readspec(struct env_struct*, struct data_struct*,int);

int checkdatasize(struct env_struct*);

void plotstat(struct env_struct*, struct data_struct*); 
void plotdstat(struct env_struct*, struct data_struct*, int , int); 
void plotlum(struct env_struct*, struct data_struct*, int);
void plotrange(struct env_struct*, struct data_struct*, int, int);
void plotpar(struct env_struct*, struct data_struct*, int, int);

void rotatesky(struct env_struct*, struct data_struct*, int, float*, float*, int,int);

void phipsi2radec(struct env_struct*, float, float, float*, float*);
void radec2phipsi(struct env_struct*, float, float, float*, float*);
int isinregion(float, float, struct region_struct);
void makeregion(char*, struct region_struct*);
void makeregions(char*, struct region_struct*, int*);

float spatgau(float,float,float,float,float);
float rspatgau(float*,float*,float*,float*,float*);
float grspatgau(float*,float*,float*,float*,float*,float*);
float betamodel(float,float,float,float,float,float);

void plotfits(struct env_struct*, float*, char* );

void plotspecs(struct env_struct*, struct data_struct*, int); 

void getsubgrid(float,float,float,float,float,float,int,int,int*,int*,int*,int*);

void filter(struct env_struct*, struct data_struct*, char*);

void coltab();
void coltab2();

void myhist(float*, float*, float, int);
void myfhist(float*, float*, float*, float, int);
