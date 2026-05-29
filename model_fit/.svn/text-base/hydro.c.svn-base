#include "nr.h"
#include "nrutil.h"
#include <math.h>
#include "model_fit.h"


/* COOLING TERMS */


  float coolingfunction(float density, float temperature, float velocity, model_struct *mo) {
/*    float photoarr[NMODELENERGIES*2]; */
  float *photoarr;
  float *tenergyarr;
int ne;
float flux,total;
int i;int j;
FILE *fileptr; 
float tempp;
float cfunc[100]; 

    /* For now just put in bremmstrallung */
    /*  return(6.9e-28*((density)/MU/MP)*((density)/MU/MP)*sqrt(K_BOLTZ*temperature)); */


 if (mo->res.mondswitch==0) { 

tenergyarr=(float*)malloc((NMODELENERGIES*3+1)*sizeof(float));
photoarr=(float*)malloc((NMODELENERGIES*3)*sizeof(float));

 for (i=NMODELENERGIES;i<(3*NMODELENERGIES)+1;i++) {
   tenergyarr[i]=mo->energygrid[i-NMODELENERGIES];
 }
 for (i=0;i<(NMODELENERGIES);i++) {
   tenergyarr[i]=0.001+((float)i)/NMODELENERGIES*(tenergyarr[NMODELENERGIES]-0.001);
 }

density=MU*MP; 
 for (tempp=6;tempp<9;tempp=tempp+0.1) {
   temperature=pow(10,(tempp));


 if (density/MU/MP > 1e-6 &&
     density/MU/MP < 100. &&
     temperature >= 1e6 &&
     temperature < 1e9) {

/*      if (fabs(temperature-mo->res.temperature[mo->res.ct]) > 1e6 */
/*  	|| fabs((density-mo->res.density[mo->res.ct])) > 0.01*density */
/*  	|| temperature > 1e9 || temperature < 1e6 || */
/*  	density/MU/MP <0 || density/MU/MP > 1e3) { */

/*      ne=NMODELENERGIES+NMODELENERGIES; */
    ne=3*NMODELENERGIES;
    mo->res.mekalpar[0]=(float)(temperature*K_BOLTZ/ERGKEV);
/*      callmodel("vmekal",mo->energygrid,&ne,mo->res.mekalpar,photoarr); */
    callmodel("vmekal",tenergyarr,&ne,mo->res.mekalpar,photoarr);
    flux=0; total=0;

    for (i=0;i<NMODELENERGIES;i++) {
      if (photoarr[3*NMODELENERGIES-1-i]<0) photoarr[3*NMODELENERGIES-1-i]=0.;
       flux+=photoarr[3*NMODELENERGIES-1-i]*(tenergyarr[i+1]*(1+mo->res.redshift)*(1+mo->res.redshift)+tenergyarr[i]*(1+mo->res.redshift)*(1+mo->res.redshift))/2.;
    }

    for (i=NMODELENERGIES;i<NMODELENERGIES*2;i++) {

      if (photoarr[3*NMODELENERGIES-1-i]<0) photoarr[3*NMODELENERGIES-1-i]=0.;
       flux+=photoarr[3*NMODELENERGIES-1-i]*(tenergyarr[i+1]*(1+mo->res.redshift)*(1+mo->res.redshift)+tenergyarr[i]*(1+mo->res.redshift)*(1+mo->res.redshift))/2.;
     total+=photoarr[i]*mo->res.waphotoarr[i-NMODELENERGIES];
      *(mo->res.tempwave[NRS+1-mo->res.ct]+i-NMODELENERGIES)=photoarr[i]*mo->res.waphotoarr[i-NMODELENERGIES];
    }
 
    /* add cluster cooling points */

    for (i=NMODELENERGIES*2;i<(3*NMODELENERGIES);i++) {

      if (photoarr[3*NMODELENERGIES-1-(i)]<0) photoarr[3*NMODELENERGIES-1-(i)]=0.;

   flux+=photoarr[3*NMODELENERGIES-1-(i)]*(tenergyarr[i+1]*(1+mo->res.redshift)*(1+mo->res.redshift)+tenergyarr[i]*(1+mo->res.redshift)*(1+mo->res.redshift))/2.;

    }
    mo->res.total[NRS+1-mo->res.ct]=total;
   
    mo->res.densemiss[NRS+1-mo->res.ct]=((float)(NRS+1-mo->res.ct))/NRS*((float)(NRS+1-mo->res.ct))/NRS*((float)density/MP/MU)*mo->res.rcsize*mo->res.numrc*mo->res.numrc*
((float)density/MP/MU)*
mo->res.total[NRS+1-mo->res.ct]*1e-14*(1.0/NRS)*mo->res.rcsize*mo->res.numrc;

    mo->res.flux[NRS+1-mo->res.ct]=flux*ERGKEV*1e-14*((float)density/MU/MP)*((float)density/MU/MP);



/* ignore cooling if density is small or temperature is out of range*/ 
 } else {
    for (i=0;i<NMODELENERGIES;i++) {
      *(mo->res.tempwave[NRS+1-mo->res.ct]+i)=1.0;
    }
    mo->res.total[NRS+1-mo->res.ct]=0.0;
    mo->res.densemiss[NRS+1-mo->res.ct]=0.0;
    mo->res.flux[NRS+1-mo->res.ct]=0.0;
    /* cutoff cluster */
    mo->res.maxr=(NRS+1-mo->res.ct)/NRS*MAXR;
    density=1e-6*MU*MP;
    temperature=1e6;
 }

    /* MOND STUFF */
    /* NEEDS TO BE FIXED */
/*      if (mo->res.mondswitch==1) { */
/*        mo->res.sdmdensity[NRS+1-mo->res.ct]=density*MU*MP; */
/*        if (NRS+1-mo->res.ct>1) { */
/*        mo->res.dmintegral[NRS+1-mo->res.ct]=mo->res.dmintegral[NRS+1-mo->res.ct-1]+ */
/*  	mo->res.sdmdensity[i]*((mo->res.numrc*(NRS+1-mo->res.ct))/((float)NRS))* */
/*  	((mo->res.numrc*(NRS+1-mo->res.ct))/((float)NRS))*(mo->res.numrc)/((float)NRS); */
/*        } else { */
/*  	mo->res.dmintegral[1]=0.; */
/*        } */
/*      } */
 
printf("%e %e\n",temperature,mo->res.flux[NRS+1-mo->res.ct]);
 }
 exit(1);
     free(photoarr);
    free(tenergyarr);
 } else {
   /*fast cooling function without calculating the spectrum */
   /*assume half solar abundances */
cfunc[60]=8e-23;
cfunc[61]=7.728434e-23;
cfunc[62]=7.071350e-23;
cfunc[63]=5.118142e-23;
cfunc[64]=3.165372e-23;
cfunc[65]=2.336712e-23;
cfunc[66]=2.090816e-23;
cfunc[67]=2.080746e-23;
cfunc[68]=2.147653e-23;
cfunc[69]=2.171508e-23;
cfunc[70]=2.103220e-23;
cfunc[71]=1.924495e-23;
cfunc[72]=1.697081e-23;
cfunc[73]=1.586086e-23;
cfunc[74]=1.593614e-23;
cfunc[75]=1.671830e-23;
cfunc[76]=1.797338e-23;
cfunc[77]=1.956403e-23;
cfunc[78]=2.142707e-23;
cfunc[79]=2.358118e-23;
cfunc[80]=2.599808e-23;
cfunc[81]=2.872147e-23;
cfunc[82]=3.176055e-23;
cfunc[83]=3.518865e-23;
cfunc[84]=3.893941e-23;
cfunc[85]=4.292286e-23;
cfunc[86]=4.697306e-23;
cfunc[87]=5.075797e-23;
cfunc[88]=5.451907e-23;
cfunc[89]=5.767837e-23;
    for (i=0;i<NMODELENERGIES;i++) {
      *(mo->res.tempwave[NRS+1-mo->res.ct]+i)=1.0;
    }
    mo->res.densemiss[NRS+1-mo->res.ct]=1.0;


    mo->res.flux[NRS+1-mo->res.ct]=(density/MU/MP)*(density/MU/MP)*
      cfunc[(int)(log10(temperature)*10.)];



 }

    mo->res.density[NRS+1-mo->res.ct]=(float)density;
    mo->res.temperature[NRS+1-mo->res.ct]=(float)temperature;
    mo->res.velocity[NRS+1-mo->res.ct]=(float)velocity;
   return((float)mo->res.flux[NRS+1-mo->res.ct]);
  }


float getcfunc(  mo, tphotoarr, tparams, kT, dkT, flux, norm)
float *kT; float *dkT;
float tphotoarr[];
float tparams[];
float *flux;
float *norm;
model_struct *mo;
 {
 
  float *photoarr;
  float *tenergyarr;
  int i; int ne;
  float ttparams[100];

  if (tparams[7]<0.5) {
        ttparams[0]=*kT;
	ttparams[1]=1.0;
	ttparams[2]=1.0;
	ttparams[3]=tparams[9];
	ttparams[4]=tparams[9];
	ttparams[5]=tparams[9];
	ttparams[6]=tparams[9];
	ttparams[7]=tparams[9];
	ttparams[8]=tparams[10];
	ttparams[9]=tparams[9];
	ttparams[10]=tparams[9];
	ttparams[11]=tparams[9];
	ttparams[12]=tparams[9];
	ttparams[13]=tparams[9];
	ttparams[13]=tparams[9];
	ttparams[14]=tparams[11];
	ttparams[15]=tparams[9];
	ttparams[16]=tparams[8];
	ttparams[17]=0.0;
  }
  if (tparams[7]>0.5 && tparams[7]<1.5) {
        ttparams[0]=*kT;
	ttparams[1]=1.0;
	ttparams[2]=1.0;
	ttparams[3]=tparams[9];
	ttparams[4]=tparams[9];
	ttparams[5]=tparams[9];
	ttparams[6]=tparams[9];
	ttparams[7]=tparams[9];
	ttparams[8]=tparams[10];
	ttparams[9]=tparams[9];
	ttparams[10]=tparams[9];
	ttparams[11]=tparams[9];
	ttparams[12]=tparams[9];
	ttparams[13]=tparams[9];
	ttparams[13]=tparams[9];
	ttparams[14]=tparams[11];
	ttparams[15]=tparams[9];
	ttparams[16]=tparams[8];
	ttparams[17]=1.0;
  }
  if (tparams[7]>1.5) {
        ttparams[0]=*kT;
	ttparams[1]=1.0;
	ttparams[2]=tparams[9];
	ttparams[3]=tparams[9];
	ttparams[4]=tparams[9];
	ttparams[5]=tparams[9];
	ttparams[6]=tparams[10];
	ttparams[7]=tparams[9];
	ttparams[8]=tparams[9];
	ttparams[9]=tparams[9];
	ttparams[10]=tparams[9];
	ttparams[11]=tparams[9];
	ttparams[12]=tparams[11];
	ttparams[13]=tparams[9];
	ttparams[14]=tparams[8];
  }

tenergyarr=(float*)malloc((NMODELENERGIES*3+1)*sizeof(float));
photoarr=(float*)malloc((NMODELENERGIES*3)*sizeof(float));

 for (i=NMODELENERGIES;i<(3*NMODELENERGIES)+1;i++) {
   tenergyarr[i]=mo->energygrid[i-NMODELENERGIES];
 }
 for (i=0;i<(NMODELENERGIES);i++) {
   tenergyarr[i]=0.001+((float)i)/NMODELENERGIES*(tenergyarr[NMODELENERGIES]-0.001);
 }

    ne=3*NMODELENERGIES;
    if (tparams[7]<1.5) {
    callmodel("vmekal",tenergyarr,&ne,ttparams,photoarr);
    } else {
    callmodel("vapec",tenergyarr,&ne,ttparams,photoarr);
    }
    *flux=0;

    for (i=0;i<NMODELENERGIES;i++) {
      if (photoarr[3*NMODELENERGIES-1-i]<0) photoarr[3*NMODELENERGIES-1-i]=0.;
       *flux+=photoarr[3*NMODELENERGIES-1-i]*(tenergyarr[i+1]*(1+tparams[8])*(1+tparams[8])+tenergyarr[i]*(1+tparams[8])*(1+tparams[8]))/2.;
    }

    for (i=NMODELENERGIES;i<NMODELENERGIES*2;i++) {

      if (photoarr[3*NMODELENERGIES-1-i]<0) photoarr[3*NMODELENERGIES-1-i]=0.;
       *flux+=photoarr[3*NMODELENERGIES-1-i]*(tenergyarr[i+1]*(1+tparams[8])*(1+tparams[8])+tenergyarr[i]*(1+tparams[8])*(1+tparams[8]))/2.;
      *(tphotoarr+i-NMODELENERGIES)=photoarr[i];
    }
 
    /* add cluster cooling points */

    for (i=NMODELENERGIES*2;i<(3*NMODELENERGIES);i++) {

      if (photoarr[3*NMODELENERGIES-1-(i)]<0) photoarr[3*NMODELENERGIES-1-(i)]=0.;

   *flux+=photoarr[3*NMODELENERGIES-1-(i)]*(tenergyarr[i+1]*(1+tparams[8])*(1+tparams[8])+tenergyarr[i]*(1+tparams[8])*(1+tparams[8]))/2.;

    }
   

    *flux=*flux*ERGKEV*1e-14;
    

    *norm=1e-14/(*flux)/(PARSEC*1e9)/(PARSEC*1e9)/4/M_PI*M_SUN/YEAR/MU/MP*(*dkT)*ERGKEV*2.5;
    for (i=NMODELENERGIES;i<NMODELENERGIES*2;i++) {
      *(tphotoarr+i-NMODELENERGIES)=*(tphotoarr+i-NMODELENERGIES)*(*norm);
    }


     free(photoarr);
    free(tenergyarr);

 }

float getcfunca(  mo, tphotoarr, tparams, kT, dkT, flux, norm)
float *kT; float *dkT;
float tphotoarr[];
float tparams[];
float *flux;
float *norm;
model_struct *mo;
 {
 
  float *photoarr;
  float *tenergyarr;
  int i; int ne;
  float ttparams[100];

  if (tparams[7]<0.5) {
        ttparams[0]=*kT;
	ttparams[1]=1.0;
	ttparams[2]=1.0;
	ttparams[3]=tparams[9];
	ttparams[4]=tparams[10];
	ttparams[5]=tparams[11];
	ttparams[6]=tparams[12];
	ttparams[7]=tparams[15];
	ttparams[8]=tparams[13];
	ttparams[9]=tparams[15];
	ttparams[10]=tparams[14];
	ttparams[11]=tparams[15];
	ttparams[12]=tparams[15];
	ttparams[13]=tparams[15];
	ttparams[13]=tparams[15];
	ttparams[14]=tparams[15];
	ttparams[15]=tparams[15];
	ttparams[16]=tparams[8];
	ttparams[17]=0.0;
  }
  if (tparams[7]>0.5 && tparams[7]<1.5) {
        ttparams[0]=*kT;
	ttparams[1]=1.0;
	ttparams[2]=1.0;
	ttparams[3]=tparams[9];
	ttparams[4]=tparams[10];
	ttparams[5]=tparams[11];
	ttparams[6]=tparams[12];
	ttparams[7]=tparams[15];
	ttparams[8]=tparams[13];
	ttparams[9]=tparams[15];
	ttparams[10]=tparams[14];
	ttparams[11]=tparams[15];
	ttparams[12]=tparams[15];
	ttparams[13]=tparams[15];
	ttparams[13]=tparams[15];
	ttparams[14]=tparams[15];
	ttparams[15]=tparams[15];
	ttparams[16]=tparams[8];
	ttparams[17]=1.0;
  }
  if (tparams[7]>1.5) {
        ttparams[0]=*kT;
	ttparams[1]=1.0;
	ttparams[2]=tparams[9];
	ttparams[3]=tparams[10];
	ttparams[4]=tparams[11];
	ttparams[5]=tparams[12];
	ttparams[6]=tparams[13];
	ttparams[7]=tparams[15];
	ttparams[8]=tparams[14];
	ttparams[9]=tparams[15];
	ttparams[10]=tparams[15];
	ttparams[11]=tparams[15];
	ttparams[12]=tparams[15];
	ttparams[13]=tparams[15];
	ttparams[14]=tparams[8];
  }
tenergyarr=(float*)malloc((NMODELENERGIES*3+1)*sizeof(float));
photoarr=(float*)malloc((NMODELENERGIES*3)*sizeof(float));

 for (i=NMODELENERGIES;i<(3*NMODELENERGIES)+1;i++) {
   tenergyarr[i]=mo->energygrid[i-NMODELENERGIES];
 }
 for (i=0;i<(NMODELENERGIES);i++) {
   tenergyarr[i]=0.001+((float)i)/NMODELENERGIES*(tenergyarr[NMODELENERGIES]-0.001);
 }

    ne=3*NMODELENERGIES;
    if (tparams[7]<1.5) {
     callmodel("vmekal",tenergyarr,&ne,ttparams,photoarr);
    } else {
    callmodel("vapec",tenergyarr,&ne,ttparams,photoarr);
    }
    *flux=0;

    for (i=0;i<NMODELENERGIES;i++) {
      if (photoarr[3*NMODELENERGIES-1-i]<0) photoarr[3*NMODELENERGIES-1-i]=0.;
       *flux+=photoarr[3*NMODELENERGIES-1-i]*(tenergyarr[i+1]*(1+tparams[8])*(1+tparams[8])+tenergyarr[i]*(1+tparams[8])*(1+tparams[8]))/2.;
    }

    for (i=NMODELENERGIES;i<NMODELENERGIES*2;i++) {

      if (photoarr[3*NMODELENERGIES-1-i]<0) photoarr[3*NMODELENERGIES-1-i]=0.;
       *flux+=photoarr[3*NMODELENERGIES-1-i]*(tenergyarr[i+1]*(1+tparams[8])*(1+tparams[8])+tenergyarr[i]*(1+tparams[8])*(1+tparams[8]))/2.;
      *(tphotoarr+i-NMODELENERGIES)=photoarr[i];
    }
 
    /* add cluster cooling points */

    for (i=NMODELENERGIES*2;i<(3*NMODELENERGIES);i++) {

      if (photoarr[3*NMODELENERGIES-1-(i)]<0) photoarr[3*NMODELENERGIES-1-(i)]=0.;

   *flux+=photoarr[3*NMODELENERGIES-1-(i)]*(tenergyarr[i+1]*(1+tparams[8])*(1+tparams[8])+tenergyarr[i]*(1+tparams[8])*(1+tparams[8]))/2.;

    }
   

    *flux=*flux*ERGKEV*1e-14;
    

    *norm=1e-14/(*flux)/(PARSEC*1e9)/(PARSEC*1e9)/4/M_PI*M_SUN/YEAR/MU/MP*(*dkT)*ERGKEV*2.5;

    for (i=NMODELENERGIES;i<NMODELENERGIES*2;i++) {
      *(tphotoarr+i-NMODELENERGIES)=*(tphotoarr+i-NMODELENERGIES)*(*norm);
    }


     free(photoarr);
    free(tenergyarr);

 }


float quickcfunc(  mo, abundance,lowe,highe,code)
float *abundance;

float *lowe,*highe;
int *code;
model_struct *mo;
 {
 
  float *photoarr;
  float *tenergyarr;
  int i; int ne;
  float ttparams[100];
  float kT;
  float flux;


  for (kT=4.0;kT<8.1;kT=kT+0.1) {

    if (*code==0) {
        ttparams[0]=pow(10,kT)*K_BOLTZ/ERGKEV;
	ttparams[1]=1.0;
	ttparams[2]=1.0;
	ttparams[3]=*abundance;
	ttparams[4]=*abundance;
	ttparams[5]=*abundance;
	ttparams[6]=*abundance;
	ttparams[7]=*abundance;
	ttparams[8]=*abundance;
	ttparams[9]=*abundance;
	ttparams[10]=*abundance;
	ttparams[11]=*abundance;
	ttparams[12]=*abundance;
	ttparams[13]=*abundance;
	ttparams[13]=*abundance;
	ttparams[14]=*abundance;
	ttparams[15]=*abundance;
	ttparams[16]=0.0;
	ttparams[17]=0.0;
    } else {
        ttparams[0]=pow(10,kT)*K_BOLTZ/ERGKEV;
	ttparams[1]=1.0;
	ttparams[2]=*abundance;
	ttparams[3]=*abundance;
	ttparams[4]=*abundance;
	ttparams[5]=*abundance;
	ttparams[6]=*abundance;
	ttparams[7]=*abundance;
	ttparams[8]=*abundance;
	ttparams[9]=*abundance;
	ttparams[10]=*abundance;
	ttparams[11]=*abundance;
	ttparams[12]=*abundance;
	ttparams[13]=*abundance;
	ttparams[14]=0.0;
    }

tenergyarr=(float*)malloc((NMODELENERGIES*3+1)*sizeof(float));
photoarr=(float*)malloc((NMODELENERGIES*3)*sizeof(float));

 for (i=NMODELENERGIES;i<(3*NMODELENERGIES)+1;i++) {
   tenergyarr[i]=mo->energygrid[i-NMODELENERGIES];
 }
 for (i=0;i<(NMODELENERGIES);i++) {
   tenergyarr[i]=MIN(*lowe,0.001)+((float)i)/NMODELENERGIES*(tenergyarr[NMODELENERGIES]-0.001);
 }

    ne=3*NMODELENERGIES;
    if (*code==0) {
    callmodel("vmekal",tenergyarr,&ne,ttparams,photoarr);
    } else {
    callmodel("vapec",tenergyarr,&ne,ttparams,photoarr);
    }
    flux=0;

    for (i=0;i<NMODELENERGIES;i++) {
      if (photoarr[3*NMODELENERGIES-1-i]<0) photoarr[3*NMODELENERGIES-1-i]=0.;
      if (tenergyarr[i]>*lowe && tenergyarr[i]<*highe) {
       flux+=photoarr[3*NMODELENERGIES-1-i]*(tenergyarr[i+1]*(1+0.0)*(1+0.0)+tenergyarr[i]*(1+0.0)*(1+0.0))/2.;
      }
    }

    for (i=NMODELENERGIES;i<NMODELENERGIES*2;i++) {

      if (photoarr[3*NMODELENERGIES-1-i]<0) photoarr[3*NMODELENERGIES-1-i]=0.;
      if (tenergyarr[i]>*lowe && tenergyarr[i]<*highe) {
       flux+=photoarr[3*NMODELENERGIES-1-i]*(tenergyarr[i+1]*(1+0.0)*(1+0.0)+tenergyarr[i]*(1+0.0)*(1+0.0))/2.;
        }
    }
 
    /* add cluster cooling points */

    for (i=NMODELENERGIES*2;i<(3*NMODELENERGIES);i++) {

      if (photoarr[3*NMODELENERGIES-1-(i)]<0) photoarr[3*NMODELENERGIES-1-(i)]=0.;

      if (tenergyarr[i]>*lowe && tenergyarr[i]<*highe) {
   flux+=photoarr[3*NMODELENERGIES-1-(i)]*(tenergyarr[i+1]*(1+0.0)*(1+0.0)+tenergyarr[i]*(1+0.0)*(1+0.0))/2.;
      }
    }
   

    flux=flux*ERGKEV*1e-14;
    

    fprintf(stderr,"%e %e\n",pow(10,kT),flux);
     free(photoarr);
    free(tenergyarr);
  }
 }

