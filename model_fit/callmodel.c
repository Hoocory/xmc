#include "model_fit.h" 

int callmodel(char *name,  float energy[], int *ne, float params[], 
	      float photoarr[], model_struct *mo)

{
  int itemp = 0;
  int i; 
  float *tmodelarr;
  float *photoerr; 
  float *fparams;

  tmodelarr=(float*)malloc((NMODELENERGIES*3)*sizeof(float));
  photoerr=(float*)malloc(NMODELENERGIES*sizeof(float));

  /* XSPEC MODELS */
  if (strcmp(name,"apec")==0)
    xsaped_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"lapec")==0) {
    fparams=(float*)malloc(4*sizeof(float));
    for (i=0;i<4;i++) {
      fparams[i]=params[i];
    }
    fparams[0]=pow(10.,params[0]);
    xsaped_(energy,ne,fparams,&itemp,photoarr,photoerr);
    free(fparams);
  }
  else if (strcmp(name,"bbody")==0) 
    xsblbd_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"bbodyrad")==0) 
    xsbbrd_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"bexrav")==0) 
    xsbexrav_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"bexriv")==0) 
    xsbexriv_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"bknpower")==0) 
    xsbplw_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"bmc")==0) 
    xsbmc_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"bremss")==0) 
    xsbrms_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"c6mekl")==0) 
    c6mekl_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"c6pmekl")==0) 
    c6pmekl_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"c6pvmkl")==0) 
    c6pvmkl_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"c6vmekl")==0) 
    c6vmekl_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"cemekl")==0) 
    cemekl_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"cevmkl")==0) 
    cevmkl_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"cflow")==0) 
    xscflw_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"compbb")==0) 
    compbb_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"compLS")==0) 
    compls_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"compST")==0) 
    compst_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"compTT")==0) 
    xstitg_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"cutoffpl")==0) 
    xsplco_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"disk")==0) 
    disk_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"diskbb")==0) 
    xsdskb_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"diskline")==0) 
    xsdili_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"diskm")==0) 
    diskm_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"disko")==0) 
    disko_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"diskpn")==0) 
    xsdiskpn_(energy,ne,params,&itemp,photoarr,photoerr);  
  else if (strcmp(name,"equil")==0) 
    xeq_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"gaussian")==0) 
    xsgaul_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"gnei")==0) 
    xnneq_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"grad")==0) 
    grad_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"grbm")==0) 
    xsgrbm_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"laor")==0) 
    xslaor_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"lorentz")==0) 
    xslorz_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"meka")==0) 
    xsmeka_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"lmekal")==0) {
    fparams=(float*)malloc(5*sizeof(float));
    for (i=0;i<5;i++) {
      fparams[i]=params[i];
    }
    fparams[0]=pow(10.,params[0]);
    xsmekl_(energy,ne,fparams,&itemp,photoarr,photoerr);
    free(fparams);
  }
  else if (strcmp(name,"mekal")==0) 
    xsmekl_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"mkcflow")==0) 
    xsmkcf_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"nei")==0) 
    xneq_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"npshock")==0) 
    xshock_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"nteea")==0) 
    xsnteea_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"pegpwrlw")==0) 
    xspegp_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"pexrav")==0) 
    xspexrav_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"pexriv")==0) 
    xspexriv_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"plcabs")==0) 
    xsp1tr_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"powerlaw")==0) 
    xspwlw_(energy,ne,params,&itemp,photoarr,photoerr);  
  else if (strcmp(name,"posm")==0) 
    xsposm_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"pshock")==0) 
    xneqs_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"raymond")==0) 
    xsrays_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"redge")==0) 
    xredge_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"refsch")==0) 
    xsrefsch_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"sedov")==0) 
    xsedov_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"srcut")==0) 
    srcut_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"sresc")==0) 
    sresc_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"step")==0) 
    xsstep_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"vapec")==0) 
    xsvape_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"vbremss")==0) 
    xsbrmv_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"vequil")==0) 
    xseq_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"vgnei")==0) 
    xsnneq_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"vmeka")==0) 
    xsvmek_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"vmekal")==0) 
    xsvmkl_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"vmcflow")==0) 
    xsvmcf_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"vnei")==0) 
    xsneq_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"vnpshock")==0) 
    xsshock_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"lvpshock")==0) { // added lvpshock for log tau prior
    fparams=(float*)malloc(17*sizeof(float));
    for (i=0;i<17;i++) {
      fparams[i]=params[i];
    }
    fparams[15]=pow(10.,params[15]);
    xsneqs_(energy,ne,fparams,&itemp,photoarr,photoerr); 
    free(fparams);
  }
  else if (strcmp(name,"vpshock")==0) 
    xsneqs_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"vraymond")==0) 
    xsvrys_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"vsedov")==0) 
    xssedov_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"zbbody")==0) 
    xszbod_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zbremss")==0) 
    xszbrm_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zgauss")==0) 
    xszgau_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zpowerlw")==0) 
    xszplw_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"absori")==0) 
    xsabsori_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"constant")==0) 
    xscnst_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"cabs")==0) 
    xscabs_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"cyclabs")==0) 
    xscycl_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"dust")==0) 
    xsdust_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"edge")==0) 
    xsedge_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"expabs")==0) 
    xsabsc_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"expfac")==0) 
    xsexp_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"highecut")==0) 
    xshecu_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"hrefl")==0) 
    xshrfl_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"notch")==0) 
    xsntch_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"pcfabs")==0) 
    xsabsp_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"phabs")==0) 
    xsphab_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"plabs")==0) 
    xsplab_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"redden")==0) 
    xscred_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"smedge")==0) 
    xssmdg_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"spline")==0) 
    xsspln_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"uvred")==0) 
    xsred_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"varabs")==0) 
    xsabsv_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"vphabs")==0) 
    xsvphb_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"wabs")==0) 
    xsabsw_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"wndabs")==0) 
    xswnab_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zedge")==0) 
    xszedg_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zhighect")==0) 
    xszhcu_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zpcfabs")==0) 
    xszabp_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zphabs")==0) 
    xszphb_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zvarabs")==0) 
    xszvab_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zvfeabs")==0) 
    xszvfe_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zvphabs")==0) 
    xszvph_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zwabs")==0) 
    xszabs_(energy,ne,params,&itemp,photoarr,photoerr);
  else if (strcmp(name,"zwndabs")==0) 
    xszwnb_(energy,ne,params,&itemp,photoarr,photoerr);

/*Bad models */
/*    else if (strcmp(name,"ascac")==0) cluster_(energy,ne,params,&itemp,photoarr,photoerr);  */
/*  else if (strcmp(name,"gsmooth")==0) xsgsmt_(energy,ne,params,&itemp,photoarr,photoerr); */
/*    else if (strcmp(name,"Sig@6keV")==0) keV_(energy,ne,params,&itemp,photoarr,photoerr);  */
/*  else if (strcmp(name,"SSS_ice")==0) xssssi_(energy,ne,params,&itemp,photoarr,photoerr); */



/*Version 11.1 XSPEC MODELS */
  else if (strcmp(name,"TBabs")==0) 
    tbabs_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"TBgrain")==0) 
    tbgrain_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"TBvarabs")==0) 
    tbvabs_(energy,ne,params,&itemp,photoarr,photoerr);  
  else if (strcmp(name,"uvred")==0) 
    xsred_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"varabs")==0) 
    xsabsv_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"vphabs")==0) 
    xsvphb_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"xion")==0) 
    xsxirf_(energy,ne,params,&itemp,photoarr,photoerr); 
  else if (strcmp(name,"reflect")==0) 
    reflct_(energy,ne,params,&itemp,photoarr,photoerr); 


/* Ali's models */

/*int kk;*/

/*  if (strcmp(name,"photoion")==0) photoion_(energy,ne,params,&itemp,photoarr,photoerr);  */
/*  if (strcmp(name,"phsi")==0) phsi_(energy,ne,params,&itemp,photoarr,photoerr);  */
/*  if (strcmp(name,"phxi")==0) phxi_(energy,ne,params,&itemp,photoarr,photoerr);  */
/*  if (strcmp(name,"miabs")==0) miabs_(energy,ne,params,&itemp,photoarr,photoerr);  */
/*  if (strcmp(name,"siabs")==0) siabs_(energy,ne,params,&itemp,photoarr,photoerr); if (strcmp(name,"xiabs")==0) xiabs_(energy,ne,params,&itemp,photoarr,photoerr); if (strcmp(name,"neutral")==0) neutral_(energy,ne,params,&itemp,photoarr,photoerr);  */
/*  if (strcmp(name,"vneutral")==0) { */
/*    /\* SKIP ALI'S SLOW CODE *\/ */
/*    else if (mo->prparflag==1) { */
/*    for (kk=0;kk<20;kk++) { */
/*      if ((fabs(params[kk]-mo->prparams[kk])/params[kk])>0.001) goto recc; */
/*    } */
/*    } else { */
/*      goto recc; */
/*    } */
  
/*    for (i=0;i<*ne;i++) { */
/*      photoarr[i]=mo->phopr[i]; */
/*    } */
/*    goto recb; */

/*  recc:; */
/*    vneutral_(energy,ne,params,&itemp,photoarr,photoerr); */
/*    if (mo->prparflag==0){ */
/*      mo->phopr=(float*)malloc((NMODELENERGIES*3)*sizeof(float)); */
/*      mo->prparams=(float*)malloc(20*sizeof(float)); */
/*    } */
/*    for (i=0;i<*ne;i++) { */
/*      mo->phopr[i]=photoarr[i]; */
/*    } */
/*    for (kk=0;kk<20;kk++) {mo->prparams[kk]=params[kk];} */
/*    mo->prparflag=1; */
/*  recb:; */
/*  } */


  for (i=0;i<*ne;i++) {
    tmodelarr[i]=photoarr[*ne-1-i];
  }
  for (i=0;i<*ne;i++) {
    photoarr[i]=tmodelarr[i];
  }

  free(tmodelarr);
  free(photoerr);
}
