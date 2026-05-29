#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include "rgs.h"
//#include "../chandra_mc/marx.h"

#define HC       12.3984    /* keV A */

typedef struct {
  float *expo[3];
  float *betaresponse[2];
  float *yresponse[2];
  float *labetaresponse[2];
  float *layresponse[2];
  float **phresponse;
  float *ys;              /*   mapping of y channel to y in radians */
  float *betas;           /*   mapping of beta channel to beta in radians */
  float *phs;             /*   mapping of ph channel to wavelength */
  float *phigrid;         /*   coarse phi grid for beta tensor */
  float *psigrid;         /*   coarse psi grid for y tensor */
  float *lambdagrid_ph;   /*   fine wavelength grid for ph tensor */
  float *lambdagrid_ph_pn;   /*   fine wavelength grid for ph tensor */
  float *lambdagrid_beta; /*   coarse wavelength grid for beta tensor */
  float rgsfraction;
  float wavecutlow;
  float wavecuthigh;
  float energycutlow;
  float energycuthigh;
  float energycutlow_pn;
  float energycuthigh_pn;
  float phicutlow;
  float phicuthigh;
  float psicutlow;
  float psicuthigh;
  float rphicutlow[3];
  float rphicuthigh[3];
  float rpsicutlow[3];
  float rpsicuthigh[3];
  float arphicutlow[3];
  float arphicuthigh[3];
  float arpsicutlow[3];
  float arpsicuthigh[3];
  float bananawidth;
  int cutb;
  int cutp;
  int cutp_pn;
  int cuty;
  int acuty;
  int acutb;
  int cutban;
  int secondorder;
  int firstorder;
  int zeroorder;
  float maxtime;
  float timergs[3];
  float betashift[2];
  float yshift[2];
  /* grid values */
  float minwave;
  float maxwave;
  float mincutwave;
  float maxcutwave;
  float maxea;
  int smallrgs;
  float smallrgsfactor;
  float ea[3];
  float saea[2];
  float laea[2];
  float largefraction[2];
  float phea[2];
  float minpsi;
  float maxpsi;
  float minphi;
  float maxphi;
  float mincutpsi;
  float maxcutpsi;
  float mincutphi;
  float maxcutphi;
  /* grid definitions*/
  long nbeta;
  float betaref;
  float betawid;
  long nxdsp;
  float xdspref;
  float xdspwid;
  long nph;
  float phref;
  float phwid;
  long npsi;
  float psiref;
  float psiwid;
  long nphi;
  float phiref;
  float phiwid;
  long nbetawav;
  float betawavref;
  float betawavwid;
  float phwavref;
  float phwavwid;
  long nphwav;
  long nccd;
  float tbetan[2];
  float torign[2];
  int boresight;
  float phperev;
  int phrebin;
  int betarebin;
  int yrebin;
  unsigned long maxphotons;
  int oldxdsp;
  /* MARX STUFF */
//  Marx_Detector_Type The_Detector;
//  Marx_Chip_To_MNC_Type **Chip_To_Mncs;
  int Mirror_Module;
  int Grating_Module;
  int Detector_Module;
  double DetOffset_X;
  double DetOffset_Y;
  double DetOffset_Z;
  /* Chandra STUFF */
  int acisdetnum[10];
  float **acisqe;
  int *acisdetmap; 
  /* EPIC STUFF */
/*   float *expo[3]; */
/*   float *phresponse[3]; */
  float *psfresponse[3];
  float *vigresponse[3];
  float *rgavigresponse[2];
/*   float *lambdagrid_ph;    /\*   mapping of wavelengths to energy grid *\/ */
  float *lambdagrid_vig;   /*   mapping of wavelengths to energy grid */
  float *lambdagrid_rgavig;   /*   mapping of wavelengths to energy grid */
  float *lambdagrid_psf;   /*   mapping of wavelengths to energy grid */
  float *rgrid_vig;        /*   mapping of r grid to arcseconds */
  float *rgrid_rgavig;        /*   mapping of r grid to arcseconds */
  float *rgrid_psf;        /*   mapping of r grid to arcseconds */
  float *offrgrid_psf;
  float *xs;               /*   mapping of x to arcsecond grid */
/*   float *ys;               /\*   mapping of y to arcsecond grid *\/ */
/*   float *phs;              /\*   mapping of pi to energy grid *\/ */
/*   int nph; */
  int nys;
  int nxs;
  int nrs_vig;
  int nrs_rgavig;
  int nrs_psf;
  int noffr_psf;
/*   int nphwav; */
  int nrgavigwav;
  int nvigwav;
  int npsfwav;

  float lambdaphref;
  float lambdaphref_pn;
  float lambdargavigref;
  float lambdavigref;
  float lambdapsfref;

  float lambdaphwid;
  float lambdargavigwid;
  float lambdavigwid;
  float lambdapsfwid;
  float rvigref;
  float rvigwid;
   float rrgavigref;
  float rrgavigwid;
  float rpsfref;
  float rpsfwid;
  float offr_psfwid;
  float offr_psfref;

/*   float ea[3]; */
/*   unsigned long maxphotons; */
  int nareawav;
  float peakfrac[3];
  float lambdaarearef;
  float lambdaareawid;
  float *mirrorarea[3];
  float *lambdagrid_area;
  int idum;

} mc_struct;

typedef struct {
  int beta;
  int y;
  int ph;
  int rgs;
  float lambda;
  float phi;
  float psi;
} event_struct;
