#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include "model_fit.h"
#include "xmc_random.h"
#include <sys/time.h>
//#include "../chandra_mc/chandra.h"
#include "mpiexists.h"
#ifdef MPI
#include <mpi.h>
#endif

int particlemontecarlo(event_struct*,model_struct*,mc_struct*,mode_struct*);
void plot_model(model_struct*,photon_struct*,mode_struct*,mc_struct*);
void extract(photon_struct*,photon_struct*,mc_struct*,mode_struct*,float*,float*,float*,int*,int*,int*,int*,unsigned long*);

double cmfunc (float params[], int nparams, float stepp[], photon_struct *model, photon_struct *data, mc_struct *mc, model_struct *mo, mode_struct *mode, photon_struct *back,int frozen[]) {

  /*OUTPUT MODE   BIT 0=ANIMATION MODEL FILES, */
  /*              BIT 1=ANIMATION DATA FILES,*/
  /*              BIT 2=PARAMS+CM TO SCREEN, */
  /*              BIT 3=CMS TO SCREEN, */
  /*              BIT 4=MODEL TO DISK, */
  /*              BIT 5=DATA TO DISK */
  /*              BIT 6=COMPARE FILES */
  /*              BIT 7=ITERATION ANIMATION FILES */
  /*              BIT 8=DATA=MODEL MODEL=DATA */
      
 event_struct event;
 int good;
 unsigned long i,j,ff;
 int k;
 char tempstring[4096];
 double cm,mpicm;
 float  cmtemp, cmsig, kstemp, kssig;
 FILE *fileptr; float total;
 unsigned long counter;
 int itemp;
 float prcm;
 double prbeta,pry,prph,prrgs,prphi,prpsi,prlambda;
 unsigned long temp; int nc; float tempa;
 int nb;
 //struct timeval tp;
 //struct timeval tpp;
 //struct timezone tzp; 
 int win; int sc;
 float tempf1,tempf2,tempf3;
 int tempd1,tempd2,tempd3; 
 float temperaturec;
 float rc,mm;
 float tmax;
 float tmin;
 float tempx, tempy;
 //Marx_Photon_Attr_Type *at; unsigned long nevents;
 //Marx_Chip_To_MNC_Type *chip2mnc;
 //int num; 
 //JDMVector_Type mnc;
 //double x, y;
#ifdef MPI
 int mpistep;
 MPI_Status mpistatus;
#endif


   /* 
   if (mode->instrument==1) {
     Mirror_Module=mc->Mirror_Module;
     Grating_Module=mc->Grating_Module;
     Detector_Module=mc->Detector_Module;
     DetOffset_X=mc->DetOffset_X;
     DetOffset_Y=mc->DetOffset_Y;
     DetOffset_Z=mc->DetOffset_Z;
    }
    */
    


 tmax=4e7;
 tmin=1e6;
 cm=(double)LARGE; pry=0.; prph=0.; prrgs=0.; prphi=0.; prpsi=0.; prlambda=0.; prcm=0; prbeta=0.; temperaturec=0.; rc=0.;
 if (mode->bootstrap==1) goto jump5;
 if (((mode->output_mode>>2)&0x00000001)==1) {
#ifdef MPI
   if (mode->mpirank==0) fprintf(stderr,"%d: ",mode->iteration);
   if (mode->mpirank==0) for (k=0;k<nparams;k++) {  fprintf(stderr,"%f ",params[k]);}
   if (mode->mpirank==0) fprintf(stderr,"\n");
#endif
#ifndef MPI
   fprintf(stderr,"%d: ",mode->iteration);
   for (k=0;k<nparams;k++) {  fprintf(stderr,"%f ",params[k]);}
   fprintf(stderr,"\n");
#endif
 }
 itemp=0;
 model->nphotons=0;
 if (mode->cdecon==1) model->nphotons=mode->minphoton;
 if (mode->sim==1) {
   total=0;
   for (k=0;k<mo->ncomponents;k++) {
     total+=mo->norm[k]*mc->maxea*(mo->rgsmul*mo->gtifrac)*mo->time*mo->relnorm[k];
   }
   mo->ntot=(unsigned long)total;
   if (mo->ntot > (unsigned long)atol(getenv("MAXPHOTONS"))) { cm=0.; fprintf(stderr,"Too many photons.\n"); goto jump1;}
   data->beta=(int*)realloc(data->beta,mo->ntot*sizeof(int));
   data->y=(int*)realloc(data->y,mo->ntot*sizeof(int));
   data->ph=(int*)realloc(data->ph,mo->ntot*sizeof(int));
   data->rgs=(int*)realloc(data->rgs,mo->ntot*sizeof(int));
   data->c=(unsigned long*)realloc(data->c,mo->ntot*sizeof(unsigned long));
   data->wave=(float*)realloc(data->wave,mo->ntot*sizeof(float));
   data->azim=(float*)realloc(data->azim,mo->ntot*sizeof(float));
   data->xdsp=(float*)realloc(data->xdsp,mo->ntot*sizeof(float));
   data->recalculate=(int*)realloc(data->recalculate,mo->ntot*sizeof(int));
   data->binned_a=(int*)realloc(data->binned_a,mo->ntot*sizeof(int));
   data->binned_b=(int*)realloc(data->binned_b,mo->ntot*sizeof(int));
   data->binned_c=(long*)realloc(data->binned_c,mo->ntot*sizeof(long));
   model->recalculate=(int*)realloc(model->recalculate,(mo->ntot*mode->overfactor)*sizeof(int));
   model->binned_a=(int*)realloc(model->binned_a,(mo->ntot*mode->overfactor)*sizeof(int));
   model->binned_b=(int*)realloc(model->binned_b,(mo->ntot*mode->overfactor)*sizeof(int));
   model->binned_c=(long*)realloc(model->binned_c,(mo->ntot*mode->overfactor)*sizeof(long));
   model->beta=(int*)realloc(model->beta,((mo->ntot*mode->overfactor))*sizeof(int));
   model->y=(int*)realloc(model->y,((mo->ntot*mode->overfactor))*sizeof(int));
   model->ph=(int*)realloc(model->ph,((mo->ntot*mode->overfactor))*sizeof(int));
   model->rgs=(int*)realloc(model->rgs,((mo->ntot*mode->overfactor))*sizeof(int));
   model->c=(unsigned long*)realloc(model->c,((mo->ntot*mode->overfactor))*sizeof(unsigned long));
   model->wave=(float*)realloc(model->wave,mo->ntot*sizeof(float));
   model->azim=(float*)realloc(model->azim,mo->ntot*sizeof(float));
   model->xdsp=(float*)realloc(model->xdsp,mo->ntot*sizeof(float));
   mo->pho.lambda=(float*)realloc(mo->pho.lambda,((mo->ntot*mode->overfactor))*sizeof(float)); 
   mo->pho.phi=(float*)realloc(mo->pho.phi,((mo->ntot*mode->overfactor))*sizeof(float)); 
   mo->pho.psi=(float*)realloc(mo->pho.psi,((mo->ntot*mode->overfactor))*sizeof(float)); 
   mo->pho.sc=(int*)realloc(mo->pho.sc,((mo->ntot*mode->overfactor))*sizeof(int)); 
   
   data->nphotons=0; 
   for (k=0;k<mo->ncomponents;k++) {
     mo->frac[k]=mc->maxea*(mo->rgsmul*mo->gtifrac)*mo->norm[k]*mo->relnorm[k]*mo->time/((float)mo->ntot);
    }
 }
 
 mm=make_model(params,nparams,stepp,mo,mode,data,back,mc);
 
 if (mm==0) {
  //fprintf(stderr, "minphoton %i, maxphoton %i \n", (mode->minphoton), (mode->maxphoton));
  counter=0;
  good=0;
  while (1) {
    if (mode->decon==2 && mode->iteration>1) {
      if (*(mo->pho.lambda+model->nphotons)<0) {
        model->nphotons++;
        goto noregenback;
      }
    }

   noredoback:;
  /* CHOOSE THE COMPONENT */
    findu(mo->cfrac,mo->ncomponents,xmc_random(),&nc); 

  /* ASTROPHYSICAL MODEL*/

  /* GET PHOTON */
    good=get_photon(params,nparams,&event,mo,nc,&sc,mc,&rc);
    //printf("event.lambda %f phi %f psi %f good %d\n",event.lambda,event.phi,event.psi,good);
    tempx=event.phi+mode->dphi;
    tempy=event.psi+mode->dpsi;
    event.phi=tempx*mode->cosdrot+tempy*mode->sindrot;
    event.psi=-tempx*mode->sindrot+tempy*mode->cosdrot;
    
    if (mc->boresight==0) {
      if ((event.phi>mc->maxphi || event.phi<mc->minphi) && event.lambda > 0.) good=1;
      if ((event.psi>mc->maxpsi || event.psi<mc->minpsi) && event.lambda > 0.) good=1;
    }

    //  --  MAIN MC IF  --
    if (good==0) {
      /* DO NOT DECONVOLVE BACKGROUND */
      if (mode->decon==2 && mode->iteration>1) {
        if (event.lambda<0) goto noredoback;
      }

/* INSTRUMENT MODEL*/
      if (event.lambda<0) {
        if (event.lambda!=-2.) {
          ff=(unsigned long)(xmc_random()*((float)(back->nphotons)));
          event.beta=*(back->beta+ff);
          event.rgs=*(back->rgs+ff);
          event.y=*(back->y+ff);
          event.ph=*(back->ph+ff);
          good=0;
        } else {

	  if (nc==mode->backgroundcomp) {
	    if (mode->instrument==0) {
	      good=particlemontecarlo(&event,mo,mc,mode);
	    } else if (mode->instrument==1) {
	      /*   good=particlemontecarlo_chandra(&event,mo,mc); */
	      //enhsin
	      good=acis_backgroundmontecarlo(&event,mo,mc,mode);
	    } else if (mode->instrument==2) {
	      
	    } else if (mode->instrument==3) {
	      good=epic_backgroundmontecarlo(&event,mo,mc,mode);
	      
	    }
	  } else {
	    good=1;
	  }
        }
      } else {

	if (event.phi > mc->mincutphi &&
	    event.phi < mc->maxcutphi &&
	    event.psi > mc->mincutpsi &&
	    event.psi < mc->maxcutpsi &&
	    event.lambda < mc->maxcutwave &&
	    event.lambda > mc->mincutwave) {

        if (mode->instrument==0) {
         good=montecarlo_sas(&event,mc);
        } else if (mode->instrument==1) {
           /* 
           good=0;
           //marx_create_photons(st,pt,2,&num_collected,exposure_time_ptr); 
           at=pt->attributes;
           at->p.x=-1.0;
           at->p.y=(double)(((event.phi)));
           at->p.z=(double)(((event.psi)));
           at->energy=(double)(HC/event.lambda);
           //marx_mirror_reflect(pt,0); 
           //marx_grating_diffract(pt,0); 
           //marx_detect(pt,0); 
           if (at->flags != 0) good=1;
           if (good==0) {
             chip2mnc = mc->Chip_To_Mncs[at->ccd_num - (mc->The_Detector.first_chip_id)]; 
             //x = (at->y_pixel - 1.0) + JDMrandom (); 
             //y = (at->z_pixel - 1.0) + JDMrandom (); 
             //    if (-1 == marx_chip_to_mnc (chip2mnc, x, y, &mnc)) 
             //     good=1;  
             //    if (-1 == marx_mnc_to_fpc (mc->The_Detector.fp_coord_info, &mnc, &x, &y))           good=1;  
           x = x + 0.5;
           y = y + 0.5;
           event.beta=(unsigned long)((x-750)/mc->betarebin);
           event.y=(unsigned long)((((y-3604+(mc->DetOffset_Z)/(0.024))))/mc->yrebin);
           event.ph=(unsigned long)(at->pi*1000.0/mc->phrebin);
           event.rgs=1;
           }
           */
          good=montecarlo_acis(&event,mc); //enhsin
        } else if (mode->instrument==2) {
          good=toymc(&event,mc);
        } else if (mode->instrument==3) {
          good=montecarlo_epic(&event,mc);
        }
	} else {
	  good=1;
	}
      }
      if (good==0 || mode->freenorm==1) {
	/* ADDITIONAL CUTS*/
	if (good==0) {
        if (mode->instrument==0) {
          good=mc_cut_sas(&event,mc);
        } else if (mode->instrument==1) {
      /*    good=mc_cut_chandra(&event,mc); */
          good=mc_cut_acis(&event,mc);
        } else if (mode->instrument==3) {
          good=mc_cut_epic(&event,mc);
        }
	}

   /* NO CCD 4 */
        if (mo->noccd==1)
          if (event.rgs==2 && event.beta>1213 && event.beta <=1561)
            good=1;

	if (good==0 || mode->freenorm==1) {
	  if (mode->freenorm==1 && good==1) event.rgs=-1.0;
          if (mode->decon>=1 && mode->iteration>1) {
            if (model->nphotons==0) { prcm=mode->prcm;}
            prlambda=*(mo->pho.lambda+model->nphotons);
            prphi=*(mo->pho.phi+model->nphotons);
            prpsi=*(mo->pho.psi+model->nphotons);
            prbeta=*(model->beta+model->nphotons);
            pry=*(model->y+model->nphotons);
            prph=*(model->ph+model->nphotons);
            prrgs=*(model->rgs+model->nphotons);
          }
      
          if (mode->sim==0) {
            *(model->beta+model->nphotons)=event.beta;
            *(model->y+model->nphotons)=event.y;
            *(model->ph+model->nphotons)=event.ph;
            *(model->rgs+model->nphotons)=event.rgs;
            *(mo->pho.lambda+model->nphotons)=event.lambda;
            *(mo->pho.sc+model->nphotons)=sc;
            *(mo->pho.phi+model->nphotons)=event.phi;
            *(mo->pho.psi+model->nphotons)=event.psi;
            (model->nphotons)=(model->nphotons)+1;
          } else {
            *(data->beta+data->nphotons)=event.beta;
            *(data->y+data->nphotons)=event.y;
            *(data->ph+data->nphotons)=event.ph;
            *(data->rgs+data->nphotons)=event.rgs;
            *(mo->pho.lambda+data->nphotons)=event.lambda;
            *(mo->pho.sc+data->nphotons)=sc;
            *(mo->pho.phi+data->nphotons)=event.phi;
            *(mo->pho.psi+data->nphotons)=event.psi;
            (data->nphotons)=(data->nphotons)+1;
          }
   
          if (mode->decon>=1 && mode->iteration>1) {
            if (mode->chimode==0 || mode->chimode==2) {
              cm=0; nb=0;
              for (i=0;i<13;i++) {
                if (((mode->bit >> i) & 0x0001)==1) {
                  nb++;
                 /* COMBINE BITS*/
                  for (j=0;j<(data->nphotons);j++) 
                  *(model->c+j)=combine(*(model->beta+j),*(model->y+j),*(model->ph+j),*(model->rgs+j)-1,i);
                  for (j=0;j<data->nphotons;j++) 
                  *(data->c+j)=combine(*(data->beta+j),*(data->y+j),*(data->ph+j),
                  *(data->rgs+j)-1,i);
                 /* SORT */
                  if (data->nphotons>1) sort(data->nphotons,data->c);
                  if (((unsigned long)(data->nphotons*mode->overfactor))>1) sort((data->nphotons),model->c);
                 /* KS/CM TEST*/
                  kstest((data->nphotons),model->c,
                      data->nphotons,data->c,
                      &kstemp,&cmtemp,&kssig,&cmsig,NULL);
                  cm+=cmtemp;
                }
              }
              cm/=(float)nb;
            } 
            /*        if (mode->chimode==1 || mode->chimode==2) {  */
            tempf1=0.5*(mc->phicutlow+mc->phicuthigh);
            tempf2=0.5*(mc->psicutlow+mc->psicuthigh);
            tempf3=0.1;
            tempd1=0;
            tempd2=1;
            tempd3=1;
            extract(data,model,mc,mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode->print,&tempd2,&tempd3,&data->nphotons);
            if (mode->chimode==1 || mode->chimode==3) {
              cm=mode->chi;
            } else
            if (mode->chimode==2) {
              cm=cm*mode->chi;
            }
           /*  } */
          
            if (cm>prcm) {
              /*worse value */
              *(model->beta+model->nphotons-1)=prbeta;
              *(model->y+model->nphotons-1)=pry;
              *(model->ph+model->nphotons-1)=prph;
              *(model->rgs+model->nphotons-1)=prrgs;
              *(mo->pho.lambda+model->nphotons-1)=prlambda;
              *(mo->pho.phi+model->nphotons-1)=prphi;
              *(mo->pho.psi+model->nphotons-1)=prpsi;
            } else {
              /* better value */
              prcm=cm;
            }
          
            if (((model->nphotons)%100)==0) {
               temp=model->nphotons;
               model->nphotons=data->nphotons;
               win=1;
               //fprintf(stderr, "plotting cm model %i \n", model->nphotons);
               write_anim(model,&win,mode->print,mc,mode);
               plot_model(mo,model,mode,mc);
               model->nphotons=temp;
               //fprintf(stderr,"%f %f\n",prcm,cm);
            }
          }
        }// END MAIN IF
       } 
    }// END MAIN IF
  
  noregenback:;
/*   gettimeofday(&tp,&tzp); */
/*   printf("emc %ld %ld\n",tp.tv_sec,tp.tv_usec); */

    /* Markov Chain Cheat */
    if (mode->sim==0) {
      if (mode->markovchain==1 && model->nphotons>=1) {
      *(model->beta+model->nphotons)=*(model->beta+model->nphotons-1);
      *(model->y+model->nphotons)=*(model->y+model->nphotons-1);
      *(model->ph+model->nphotons)=*(model->ph+model->nphotons-1);
      *(model->rgs+model->nphotons)=*(model->rgs+model->nphotons-1);
      *(mo->pho.lambda+model->nphotons)=*(mo->pho.lambda+model->nphotons-1);
      *(mo->pho.sc+model->nphotons)=*(mo->pho.sc+model->nphotons-1);
      *(mo->pho.phi+model->nphotons)=*(mo->pho.phi+model->nphotons-1);
      *(mo->pho.psi+model->nphotons)=*(mo->pho.psi+model->nphotons-1);
      (model->nphotons)=(model->nphotons)+1;
      }
    } else {
      if (mode->markovchain==1 && data->nphotons>=1) {
      *(data->beta+data->nphotons)=*(data->beta+data->nphotons-1);
      *(data->y+data->nphotons)=*(data->y+data->nphotons-1);
      *(data->ph+data->nphotons)=*(data->ph+data->nphotons-1);
      *(data->rgs+data->nphotons)=*(data->rgs+data->nphotons-1);
      *(mo->pho.lambda+data->nphotons)=*(mo->pho.lambda+data->nphotons-1);
      *(mo->pho.sc+data->nphotons)=*(mo->pho.sc+data->nphotons-1);
      *(mo->pho.phi+data->nphotons)=*(mo->pho.phi+data->nphotons-1);
      *(mo->pho.psi+data->nphotons)=*(mo->pho.psi+data->nphotons-1);
      (data->nphotons)=(data->nphotons)+1;
      }
    }

    counter++;
    if (mode->sim==0) {
      if (model->nphotons==mc->maxphotons-1) {
        fprintf(stderr,"Too many photons.\n");
        goto finished;
      }
      if (mode->cdecon==1 && model->nphotons>=mode->maxphoton) goto finished;
      if (mode->cdecon==0 && model->nphotons>=((unsigned long)(mode->overfactor*data->nphotons))) goto finished;
    } else {
      if (counter==mo->ntot) goto finished;
      if (data->nphotons==mc->maxphotons-1) {
        fprintf(stderr,"Too many photons.\n");
        goto finished;
      }
    }
    //fprintf(stderr, "model->nphotons %i  mode->maxphoton %i, markovch %i, %i\n", (model->nphotons), (mode->maxphoton), (mode->markovchain), counter);
  } 
  finished:;
  fprintf(stderr, "Generated %lu photons \n", counter);
  mo->ntot=counter;
  if (mode->sim==0) {
    for (k=0;k<mo->ncomponents;k++) {
        mo->norm[k]=((float)mo->ntot)/mc->maxea/(mo->rgsmul*mo->gtifrac)/mo->time/mo->relnorm[k]*mo->frac[k]/mode->overfactor;
	fprintf(stderr,"Set Norm %i %f \n",k,mo->norm[k]);
    }
  }
  jump5:;
  if (mode->cdecon==1) {
    if (mode->freenorm==0) model->nphotons=((unsigned long)(mode->overfactor*data->nphotons));
    else if (mode->freenorm==1) model->nphotons=mode->currnormvalue;
   }

  if (mode->cdecon==1) {
    if (mode->fastmode==0) {
      if (mode->fastmode_data==0) {
        for (j=0;j<model->nphotons;j++) *(model->recalculate+j)=0; 
        for (j=0;j<data->nphotons;j++) *(data->recalculate+j)=0; 
      } else {
        for (j=0;j<model->nphotons;j++) *(model->recalculate+j)=0; 
        for (j=0;j<data->nphotons;j++) *(data->recalculate+j)=0; 
        for (j=mode->minphoton;j<mode->maxphoton;j++) *(model->recalculate+j)=1;
      }
    } else if (mode->fastmode==1) {
      if (mode->fastmode_data==0) {
        for (j=0;j<model->nphotons;j++) *(model->recalculate+j)=1; 
        for (j=0;j<data->nphotons;j++) *(data->recalculate+j)=1; 
        mode->fastmode_data=1;
      } else {
        for (j=0;j<model->nphotons;j++) *(model->recalculate+j)=0; 
        for (j=0;j<data->nphotons;j++) *(data->recalculate+j)=0; 
        for (j=mode->minphoton;j<mode->maxphoton;j++) *(model->recalculate+j)=1;
      }
    } else if (mode->fastmode==2 || mode->fastmode==3) {
      for (j=0;j<model->nphotons;j++) *(model->recalculate+j)=0;
      for (j=0;j<data->nphotons;j++) *(data->recalculate+j)=0;
      for (j=mode->minphoton;j<mode->maxphoton;j++) *(model->recalculate+j)=1;
    }
  } else {
    for (j=0;j<model->nphotons;j++) *(model->recalculate+j)=1;
    for (j=0;j<data->nphotons;j++) *(data->recalculate+j)=1;
  }


  /*     gettimeofday(&tp,&tzp);  */
  /*     printf("compare %ld %ld\n",tp.tv_sec,tp.tv_usec);  */

  if (mode->chimode==0 || mode->chimode==2) {
    cm=0; nb=0;
    for (i=0;i<13;i++) {
      if (((mode->bit >> i) & 0x0001)==1) {
        nb++;
        /* COMBINE BITS*/
        for (j=0;j<model->nphotons;j++) 
        *(model->c+j)=combine(*(model->beta+j),*(model->y+j),*(model->ph+j),*(model->rgs+j)-1,i);
        for (j=0;j<data->nphotons;j++) 
        *(data->c+j)=combine(*(data->beta+j),*(data->y+j),*(data->ph+j),
        *(data->rgs+j)-1,i);
        /*   gettimeofday(&tp,&tzp); */
        /*   printf("cb %ld %ld\n",tp.tv_sec,tp.tv_usec); */
        /* SORT */
        if (data->nphotons>1) sort(data->nphotons,data->c);
        if (model->nphotons>1) sort(model->nphotons,model->c);
        /*   gettimeofday(&tp,&tzp); */
        /*   printf("st %ld %ld\n",tp.tv_sec,tp.tv_usec); */
        /* KS/CM TEST*/
        if (((mode->output_mode>>6)&0x00000001)==1) {
          sprintf(tempstring,"compare.%lu",i);
          xmc_output_path(tempstring,tempstring);
          fileptr=fopen(tempstring,"w");
          kstest(model->nphotons,model->c,
               data->nphotons,data->c,
               &kstemp,&cmtemp,&kssig,&cmsig,fileptr);
          fclose(fileptr);
        } else {
          kstest(model->nphotons,model->c,data->nphotons,data->c,
               &kstemp,&cmtemp,&kssig,&cmsig,NULL);
        }
        cm+=cmtemp;
        /*   gettimeofday(&tp,&tzp); */
        /*   printf("cm %ld %ld\n",tp.tv_sec,tp.tv_usec); */
        /*      if (mode->sim==0) fprintf(stderr,"%f\n",cmtemp); */
        if (((mode->output_mode>>3)&0x00000001)==1) fprintf(stderr,"%f ",cmtemp);
      }
    }
    cm/=(float)nb;
  }

  if (mode->cdecon==1 && (mode->fastmode==0 || mode->fastmode==2)) goto skipplot1;
 
  if (mode->bootstrap==0) {
    if (mode->sim==0) {
      plot_model(mo,model,mode,mc);
    } else {
      plot_model(mo,data,mode,mc);
    }
  }
 
 skipplot1:;
  if (mode->cdecon==1 && (mode->fastmode==0) && mode->fastmode_data==0) goto skipplot2; 
  tempf1=0.5*(mc->phicutlow+mc->phicuthigh);
  tempf2=0.5*(mc->psicutlow+mc->psicuthigh);
  tempf3=0.1;
  tempd1=0;
  tempd2=1;
  tempd3=1;

//      photon other           dphi   dpsi    dphv    filenum               oplot  nplot    
  extract(data,model,mc,mode,&tempf1,&tempf2,&tempf3,&tempd1,&mode->print,&tempd2,&tempd3,&model->nphotons);
 
 skipplot2:;
  if (mode->chimode==1 || mode->chimode==3) {
    cm=mode->chi;
  } else if (mode->chimode==2) {
    cm=cm*mode->chi;
  }

  if (mode->cdecon==1 && (mode->fastmode==0 || mode->fastmode==2)) goto skipplot3;
  if (((mode->output_mode>>3)&0x00000001)==1) fprintf(stderr,"\n");

  win=0;
  //fprintf(stderr, "plotting cm data %i \n", data->nphotons);
  //fprintf(stderr, "datapointer %i \n", data->beta);
  write_anim(data,&win,mode->print,mc,mode);
  win=1;
  //fprintf(stderr, "plotting cm model2 %i \n", model->nphotons);
  write_anim(model,&win,mode->print,mc,mode);

 skipplot3:;
  if (((mode->output_mode>>2)&0x00000001)==1) {
    if (mode->chimode==0) { 
      fprintf(stderr,"CM: %lf \n",cm);
    } else if (mode->chimode==1) { 
      fprintf(stderr,"CHI2:%lf DOF:%d CHI2/DOF:%f\n",mode->chi,(int)mode->dof,mode->chi/mode->dof);
    } else if (mode->chimode==2) { 
      fprintf(stderr,"CM: %lf \n",cm/mode->chi);
      fprintf(stderr,"CHI2:%lf DOF:%d CHI2/DOF:%f\n",mode->chi,(int)mode->dof,mode->chi/mode->dof);
      fprintf(stderr,"CHI2CM: %lf \n",cm);
    } else if (mode->chimode==3) { 
      fprintf(stderr,"PL:%lf PC:%lf DOF:%d PC/DOF:%lf\n",mode->chi,mode->poisson_chi,(int)mode->dof,mode->poisson_chi/((double)mode->dof));
    }
  }
  /*   gettimeofday(&tp,&tzp); */
  /*   printf("pl %ld %ld\n",tp.tv_sec,tp.tv_usec); */

  mode->iteration++;

 /* write out cluster model stuff */
  for (k=0;k<mo->ncomponents;k++) {
    if (mo->ptu[k]==6) {
      mo->res.K=1.00e34/1e6/4/M_PI*(mo->res.n0/0.001)*(mo->res.n0/0.001)*pow((mo->res.rcsize/(0.25*1e6*PARSEC)),2)/(0.25*1e6*PARSEC)*mo->res.rc*exp(tgamma(-1.5+3.0*mo->res.beta))/exp(tgamma(3.0*mo->res.beta));
      fprintf(stderr,"Dl*Dl/Da = %e Mpc\n",mo->res.K/mo->norm[k]);
      if (mo->res.rsswitch==1) {
      fprintf(stderr,"Number of Scatters = %d \n",mo->scatter);
      fclose(mo->res.fileptr);
      }
    } else
    if (mo->ptu[k]==10) {
      mo->res.K=1.00e34/1e6/4/M_PI*(mo->res.n0/0.001)*(mo->res.n0/0.001)*pow((mo->res.rcsize/(0.25*1e6*PARSEC)),2)/(0.25*1e6*PARSEC)*mo->res.rc*exp(tgamma(-1.5+3.0*mo->res.beta))/exp(tgamma(3.0*mo->res.beta));
      fprintf(stderr,"Dl*Dl/Da = %e Mpc\n",mo->res.K/mo->norm[k]);
      if (mo->res.rsswitch==1) {
      fprintf(stderr,"Number of Scatters = %d \n",mo->scatter);
      fclose(mo->res.fileptr);
      }
    }
  }
   
 jump1:;
#ifdef  MPI
  mpicm=0;
  MPI_Barrier(MPI_COMM_WORLD);
  if (mode->mpirank!=0) MPI_Reduce(&cm, &mpicm, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
     MPI_Barrier(MPI_COMM_WORLD);
  if (mode->mpirank==0) MPI_Reduce(&cm, &mpicm, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Barrier(MPI_COMM_WORLD);
  if (mode->mpirank==0) {
    //mpicm=mpicm/((double)mode->mpisize);
    for (mpistep=1;mpistep<mode->mpisize;mpistep++) MPI_Send(&mpicm,1,MPI_DOUBLE,mpistep,99,MPI_COMM_WORLD);
  } else {
    MPI_Recv(&mpicm,1,MPI_DOUBLE,0,99,MPI_COMM_WORLD,&mpistatus);
  }
  return(mpicm);
#endif
#ifndef MPI
  return(cm);
#endif
 } else {
  mode->iteration++;
#ifdef  MPI
  cm=(double)LARGE*(float)(xmc_random()/2.+0.5);
  MPI_Barrier(MPI_COMM_WORLD);
  if (mode->mpirank!=0) MPI_Reduce(&cm, &mpicm, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
     MPI_Barrier(MPI_COMM_WORLD);
  if (mode->mpirank==0) MPI_Reduce(&cm, &mpicm, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Barrier(MPI_COMM_WORLD);
  if (mode->mpirank==0) {
    //mpicm=mpicm/((double)mode->mpisize);
  for (mpistep=1;mpistep<mode->mpisize;mpistep++) MPI_Send(&mpicm,1,MPI_DOUBLE,mpistep,99,MPI_COMM_WORLD);
  } else {
    MPI_Recv(&mpicm,1,MPI_DOUBLE,0,99,MPI_COMM_WORLD,&mpistatus);
  }
  return(mpicm);
#endif
#ifndef MPI
  return((double)LARGE*(float)(xmc_random()/2.+0.5));
#endif
 }
}
