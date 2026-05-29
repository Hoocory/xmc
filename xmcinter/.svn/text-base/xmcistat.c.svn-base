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


void mysort(float *data, int N)
{
  int i, j;
  float v, t;
  if(N<=1) return;
  v = data[0]; i = 0; j = N;
  for(;;)
  { while(data[++i] < v && i < N) { }
    while(data[--j] > v) { }
    if(i >= j) break;
    t = data[i]; data[i] = data[j]; data[j] = t; }
  t = data[i-1]; data[i-1] = data[0]; data[0] = t;
  mysort(data, i-1);
  mysort(data+i, N-i);
}

void argsort(float *data, int *indx, int N)
{
  int i, j, it;
  float v, t;
  float *cdata;
  cdata=(float*)calloc(N,sizeof(float));
  for (i=0;i<N;i++) {*(cdata+i)=*(data+i);}
  if(N<=1) return;
  v = cdata[0]; i = 0; j = N;
  for(;;)
  { while(cdata[++i] < v && i < N) { }
    while(cdata[--j] > v) { }
    if(i >= j) break;
    t = cdata[i]; cdata[i] = cdata[j]; cdata[j] = t; 
    it = indx[i]; indx[i] = indx[j]; indx[j] = it;
  }
  it = indx[i-1]; indx[i-1] = indx[0]; indx[0] = it;
  t = cdata[i-1]; cdata[i-1] = cdata[0]; cdata[0] = t;
  argsort(cdata, indx, i-1);
  argsort(cdata+i, indx+i, N-i);

  free(cdata);
  return;
}

void argsort2(float *cdata, int *indx, int N)
{
  int i, j, it;
  float v, t;
  if(N<=1) return;
  v = cdata[0]; i = 0; j = N;
  for(;;)
  { while(cdata[++i] < v && i < N) { }
    while(cdata[--j] > v) { }
    if(i >= j) break;
    t = cdata[i]; cdata[i] = cdata[j]; cdata[j] = t; 
    it = indx[i]; indx[i] = indx[j]; indx[j] = it;
  }
  it = indx[i-1]; indx[i-1] = indx[0]; indx[0] = it;
  t = cdata[i-1]; cdata[i-1] = cdata[0]; cdata[0] = t;
  argsort2(cdata, indx, i-1);
  argsort2(cdata+i, indx+i, N-i);
}

float nmedian(float *array, int length, float *norms)
{
  int a,b,i;
  float normsum, normmid, *array2;
  int *indx;
  //printf("LENGTH %i \n",length);
    if (norms==NULL) {
      if (fmod(length,2)==0){
	a=(float)length/2;
	b=(float)length/2-1;
	mysort(array,length);
	//printf("ut %f \n",(*(array+a)+*(array+b))/2);
	//for (i=0;i<length;i++) {printf("%f  ",*(array+i));}
	return (*(array+a)+*(array+b))/2;
      } else {
	mysort(array,length);
	return *(array+((int)((float)(length-1)/2.)));
      }

    } else {
      normsum=0;
      indx=(int*)calloc(length,sizeof(int));
      array2=(float*)calloc(length,sizeof(float));
      for (i=0;i<length;i++) {
	normsum+=norms[i];
	*(indx+i)=i;
	array2[i]=array[i];
      }
      argsort2(array2,indx,length);
      normmid=0;
      for (i=0;i<length;i++) {
	normmid+=norms[indx[i]];
	if (normmid>=normsum/2.) { break;}
      }
      return array[indx[i]];
      free(indx);free(array2);
    }
}

void intervals(float *bins, float clev, int nbins, int ni, 
	       float *bins_l, float *bins_m, float *bins_h)
{
  int i,j;
  float *temparr, mean;
  for (i=0;i<nbins;i++){
    temparr=(float*)calloc(ni,sizeof(float));
    for (j=0;j<ni;j++) { temparr[j]=bins[ni*i+j];}
    mysort(temparr, ni);
    bins_l[i]=temparr[(int)((1.-clev/100.)/2.*ni)];
    bins_h[i]=temparr[(int)((1.-(1.-clev/100.)/2.)*ni)];
    bins_m[i]=temparr[ni/2];
    free(temparr);
  }
}

void meanbin(float *bins, int nbins, int ni, float *mbins)
{
  int i,j;
  float mean;
  for (i=0;i<nbins;i++) {
    mean=0;
    for ( j=0;j<ni;j++) {
      mean+=bins[ni*i+j];
    }
    mbins[i]=mean/(float)ni;
  }
}

int getmedians(float *bins, float *vbins, int nbins, int ni, float *imedi, float *tmedi) {
  int i,j;
  float mean;
  float normTI, normI;
  float *imedis;
  float *tbins;
  float *a;
  //printf("medians \n");
  //printf("nbins %i ni %i \n",nbins,ni);
  
  imedis=(float*)malloc(ni*sizeof(float));
  tbins=(float*)malloc(nbins*sizeof(float));
  for (j=0;j<ni;j++) {
    //printf("ni %i \n",j);
    normTI=0;
    for (i=0;i<nbins;i++) {
      //printf("nbins*j+i %i %f \n",nbins*j+i,bins[nbins*j+i]);
      normTI+=bins[nbins*j+i];
      tbins[i]=0;
    }
    normI=0;
    for (i=0;i<nbins;i++) {
      
      normI+=bins[nbins*j+i];
      //printf("vbins bins %f %f \n",vbins[i],bins[nbins*j+i]);
      if (normI>=normTI/2.) {
	imedis[j]=vbins[i];break;
      }
    }
  }
  //printf("now sort \n");
  mysort(imedis,ni);
  *imedi=imedis[ni/2];
  //printf("IMEDI %f \n",*imedi);
  //-------------------
  //printf("tmedi \n");
  for (j=0;j<ni;j++) {
    //printf("ni %i \n",j);
    for (i=0;i<nbins;i++) {
      tbins[i]+=bins[nbins*j+i];
    }
  }
  normTI=0;
  for (i=0;i<nbins;i++) {
    normTI+=tbins[i];
  }
  normI=0;
  for (i=0;i<nbins;i++) {
    //printf("nbi %i \n",i);
    normI+=tbins[i];
    if (normI>=normTI/2.) {
      *tmedi=vbins[i];break;
    }
  }
  //printf("TMEDI %f %i \n",*imedi,i);
  
  free(imedis); free(tbins);
  return 1;
}


int getmodes(float *bins, float *vbins, int nbins, int ni, float *imode, float *tmode) {
  int i,j;
  float mean;
  float normTI, normI;
  float *imodes;
  float *tbins, *ttbins;
  int *indxs;
  //printf("modes \n");
  indxs=(int*)calloc(nbins,sizeof(int));
  imodes=(float*)calloc(ni,sizeof(float));
  tbins=(float*)calloc(nbins,sizeof(float));
  ttbins=(float*)calloc(nbins,sizeof(float));

  for (j=0;j<ni;j++) {
    //printf("ni %i \n",j);
    for (i=0;i<nbins;i++) {
      ttbins[i]=0;
      tbins[i]=bins[nbins*j+i];
      indxs[i]=i;
    }
    //printf("now argsort \n");
    argsort(tbins,indxs,nbins);
    //printf("indxs nbins-1 %i \n",indxs[nbins-1]);
    imodes[j]=vbins[indxs[nbins-1]];
  }
  mysort(imodes,ni);
  *imode=imodes[ni/2];
  //printf("IMODE %f \n",*imode);
  //-------------------
  for (j=0;j<ni;j++) {
    for (i=0;i<nbins;i++) {
      indxs[i]=i;
      ttbins[i]+=bins[nbins*j+i];
    }
  }
  //printf("now argsort \n");
  argsort(ttbins,indxs,nbins);
  *tmode=vbins[indxs[nbins-1]];
  //printf("TMODE %f \n",*tmode);
  free(imodes); free(tbins); free(ttbins); free(indxs);
  return 1;
}

int getimodes(float *bins, float *vbins, int nbins, int ni, float *ibins) {
  int i,j,n;
  float mean;
  float normTI, normI;
  float *imodes;
  float *tbins;
  int *indxs;
  float delt,vmin,vmax;
  delt=vbins[1]-vbins[0];
  vmin=vbins[0]-delt/2;
  vmax=vbins[nbins-1]+delt/2;

  //printf("modes \n");
  indxs=(int*)calloc(nbins,sizeof(int));
  imodes=(float*)calloc(ni,sizeof(float));
  tbins=(float*)calloc(nbins,sizeof(float));
 
  for (j=0;j<ni;j++) {
    //printf("ni %i \n",j);
    for (i=0;i<nbins;i++) {
      tbins[i]=bins[nbins*j+i];
      indxs[i]=i;
    }
    //printf("now argsort \n");
    argsort(tbins,indxs,nbins);
    //printf("indxs nbins-1 %i \n",indxs[nbins-1]);
    imodes[j]=vbins[indxs[nbins-1]];
    for (n=0;n<nbins;n++) {
      if ((imodes[j]>=vmin+delt*n) && (imodes[j]<vmin+delt*(n+1))) {
	ibins[n]+=1;
      }
    }
  }
  
  
  
  //printf("TMODE %f \n",*tmode);
  free(imodes); free(tbins); free(indxs);
  return 1;
}


int getavmodes(float *bins, float *vbins, int nbins, int ni, float *avbins, float *medbins, int nmed) {
  int i,j,n;
  float mean;
  float normTI, normI;
  float *imodes;
  float *tbins;
  int *indxs;
  float delt,vmin,vmax,modeav,modemed;
  delt=vbins[1]-vbins[0];
  vmin=vbins[0]-delt/2;
  vmax=vbins[nbins-1]+delt/2;

  //printf("modes \n");
  indxs=(int*)calloc(nbins,sizeof(int));
  imodes=(float*)calloc(ni,sizeof(float));
  tbins=(float*)calloc(nbins,sizeof(float));
 
  for (j=0;j<ni;j++) {
    //printf("ni %i \n",j);
    for (i=0;i<nbins;i++) {
      tbins[i]=bins[nbins*j+i];
      indxs[i]=i;
    }
    //printf("now argsort \n");
    argsort(tbins,indxs,nbins);
    //printf("indxs nbins-1 %i \n",indxs[nbins-1]);
    imodes[j]=vbins[indxs[nbins-1]];
    
    if (fmod(j,nmed)==0 && j!=0) {
      for(i=j-nmed;i<j;i++) {
	modeav+=imodes[i];
      }
      modeav=modeav/((float)nmed);
      mysort(imodes+j-nmed,nmed);
      modemed=*(imodes+j-nmed/2);
      for (n=0;n<nbins;n++) {
	if ((modeav>=vmin+delt*n) && (modeav<vmin+delt*(n+1))) {
	  avbins[n]+=nmed;
	}
	if ((modemed>=vmin+delt*n) && (modemed<vmin+delt*(n+1))) {
	  medbins[n]+=nmed;
	}
	
      }
    }
  }
  //printf("TMODE %f \n",*tmode);
  free(imodes); free(tbins); free(indxs);
  return 1;
}


int gethilo(float *bins, float *vbins, int nbins, float clev, float *lo, float *hi) {
  float normsum, norm, delt;
  float llim, hlim;
  int i;
  llim=(1-clev/100)/2.;
  hlim=1-llim;
  delt=vbins[1]-vbins[0];
  
  normsum=0;
  for (i=0;i<nbins;i++) {
    normsum+=bins[i];
  }
  norm=0;
  for (i=0;i<nbins;i++) {
    norm+=bins[i];
    if (norm>normsum*llim) {
      *lo=vbins[i]-delt/2+delt*(1-(norm-normsum*llim)/bins[i]);
      break;
    }
  }
  
  norm=0;
  for (i=0;i<nbins;i++) {
    norm+=bins[i];
    if (norm>normsum*hlim) {
      *hi=vbins[i]-delt/2+delt*(1-(norm-normsum*hlim)/bins[i]);
      break;
    }
  }  
}

int getmode(float *bins, float *vbins, int nbins, float *mode) {
  int i;
  float *tbins;
  int *indxs;
  
  indxs=(int*)calloc(nbins,sizeof(int));
  tbins=(float*)calloc(nbins,sizeof(float));
  
  for (i=0;i<nbins;i++) {
    indxs[i]=i;
    tbins[i]=bins[i];
  }
  argsort2(tbins,indxs,nbins);
  
  *mode=vbins[indxs[nbins-1]];

  free(tbins); free(indxs);
}
 
