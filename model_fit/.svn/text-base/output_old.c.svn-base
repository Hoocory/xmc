#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include "model_fit.h"
#include "cpgplot.h"
#include "../chandra_mc/chandra.h"

#define NCOLF   99.0
#define NCOLL   99

void randomct() 
{
float c1,c2,c3,c4,c5,c6,c7;
 float a1,a2,a3,t1[NCOLL+1],t2[NCOLL+1],t3[NCOLL+1];
 float red[NCOLL+1],blue[NCOLL+1],green[NCOLL+1];
 int i;
 char temps1[4096], temps2[4096],temps3[4096],line[4096],tempstring[4096];
 FILE *indafile;
 int aa,bb,cc;
 float tempdista,tempdistb,dista,distb;

      /* INITITALIZE COLOR TABLE */

  c7=((float)random())/LONG_MAX;



for (i=0;i<NCOLL+1;i++) t1[i]=((float)i)/NCOLF;
for (i=0;i<NCOLL+1;i++) t2[i]=pow(((float)i)/NCOLF,2.0);
for (i=0;i<NCOLL+1;i++) t3[i]=pow(((float)i)/NCOLF,3.0);

redored:

c1=((float)random())/LONG_MAX;
c2=((float)random())/LONG_MAX;

 if ( ((float)random())/LONG_MAX > fabs(c1-c2)) goto redored;

a3=(27*c1-27*c2+9)/2.0;
a2=(27*c1-9+8*a3)/(-6.0);
a1=1-a2-a3;

if (c7 > 0.5) for (i=0;i<NCOLL+1;i++) red[i]=NCOLF-NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
if (c7 <= 0.5) for (i=0;i<NCOLL+1;i++) red[i]=NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
for (i=0;i<NCOLL+1;i++) if (red[i]>NCOLF || red[i]<0) goto redored;

redogreen:

c3=((float)random())/LONG_MAX;
c4=((float)random())/LONG_MAX;

 if ( ((float)random())/LONG_MAX > fabs(c3-c4)) goto redored;

a3=(27*c3-27*c4+9)/2.0;
a2=(27*c3-9+8*a3)/(-6.0);
a1=1-a2-a3;

if (c7 > 0.5) for (i=0;i<NCOLL+1;i++) green[i]=NCOLF-NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
if (c7 <= 0.5) for (i=0;i<NCOLL+1;i++) green[i]=NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
for (i=0;i<NCOLL+1;i++) if (green[i]>NCOLF || green[i]<0) goto redogreen;

redoblue:

c5=((float)random())/LONG_MAX;
c6=((float)random())/LONG_MAX;

 if ( ((float)random())/LONG_MAX > fabs(c5-c6)) goto redored;

a3=(27*c5-27*c6+9)/2.0;
a2=(27*c5-9+8*a3)/(-6.0);
a1=1-a2-a3;

if (c7 > 0.5) for (i=0;i<NCOLL+1;i++) blue[i]=NCOLF-NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
if (c7 <= 0.5) for (i=0;i<NCOLL+1;i++) blue[i]=NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
for (i=0;i<NCOLL+1;i++) if (blue[i]>NCOLF || blue[i]<0) goto redoblue;


for (i=0;i<NCOLL+1;i++) {
  cpgscr(i,MIN(MAX(red[i]/NCOLF,0),1),
	   MIN(MAX(green[i]/NCOLF,0),1),
	   MIN(MAX(blue[i]/NCOLF,0),1));
}


 cpgscir(0,NCOLL);
 dista=255.0*sqrt(3);
 distb=255.0*sqrt(3);

    sprintf(tempstring,"%s/model_fit/colors",getenv("XMCDIR"));
    indafile=fopen(tempstring,"r");
    while (fgets(line,4096,indafile)) {
    sscanf(line,"%d %d %d %s",&aa,&bb,&cc,&temps3); 
if (c7 <=0.5) {
    tempdista=sqrt((aa-c1*255.0)*(aa-c1*255.0)+(bb-c3*255.0)*(bb-c3*255.0)
		  +(cc-c5*255.0)*(cc-c5*255.0));
    tempdistb=sqrt((aa-c2*255.0)*(aa-c2*255.0)+(bb-c4*255.0)*(bb-c4*255.0)
		  +(cc-c6*255.0)*(cc-c6*255.0));
} else {
    tempdista=sqrt((aa-(1-c1)*255.0)*(aa-(1-c1)*255.0)+
		   (bb-(1-c3)*255.0)*(bb-(1-c3)*255.0)
		  +(cc-(1-c5)*255.0)*(cc-(1-c5)*255.0));
    tempdistb=sqrt((aa-(1-c2)*255.0)*(aa-(1-c2)*255.0)+
		   (bb-(1-c4)*255.0)*(bb-(1-c4)*255.0)
		  +(cc-(1-c6)*255.0)*(cc-(1-c6)*255.0));
}
    if (tempdista <= dista) {
      sprintf(temps1,"%s",temps3);
      dista=tempdista;
    }
    if (tempdistb <= distb) {
      sprintf(temps2,"%s",temps3);
      distb=tempdistb;
    }
    }
    fclose(indafile);

 if (c7<=0.5) fprintf(stderr,"Loaded color table (%s/%s).\n",temps1,temps2); 
 else fprintf(stderr,"Loaded color table (%s/%s reversed).\n",temps1,temps2);



}
void loadct(char* color1, char* color2, int *reversed) 
{
float c1,c2,c3,c4,c5,c6,c7;
 float a1,a2,a3,t1[NCOLL+1],t2[NCOLL+1],t3[NCOLL+1];
 float red[NCOLL+1],blue[NCOLL+1],green[NCOLL+1];
 int i;
 char temps1[4096], temps2[4096],temps3[4096],line[4096],tempstring[4096];
 FILE *indafile;
 int aa,bb,cc;
 float tempdista,tempdistb,dista,distb;

      /* INITITALIZE COLOR TABLE */

 sprintf(temps1,"%s",color1);
 sprintf(temps2,"%s",color2);

    sprintf(tempstring,"%s/model_fit/colors",getenv("XMCDIR"));
    indafile=fopen(tempstring,"r");
    while (fgets(line,4096,indafile)) {
    sscanf(line,"%d %d %d %s",&aa,&bb,&cc,&tempstring); 
    if (strcmp(tempstring,temps1)==0) {
      if (*reversed==0) {
	c1=aa/255.0; c3=bb/255.0; c5=cc/255.0;
      } else {
	c1=1.0-aa/255.0; c3=1.0-bb/255.0; c5=1.0-cc/255.0;
      }
    }
    if (strcmp(tempstring,temps2)==0) {
      if (*reversed==0) {
      c2=aa/255.0; c4=bb/255.0; c6=cc/255.0;
      } else {
      c2=1.0-aa/255.0; c4=1.0-bb/255.0; c6=1.0-cc/255.0;
      }
    }
    }
    fclose(indafile);
    c7=0.0;
    if (*reversed==1) c7=1.0;

 if (c7<=0.5) fprintf(stderr,"Loaded color table (%s/%s).\n",temps1,temps2); 
 else fprintf(stderr,"Loaded color table (%s/%s reversed).\n",temps1,temps2);

for (i=0;i<NCOLL+1;i++) t1[i]=((float)i)/NCOLF;
for (i=0;i<NCOLL+1;i++) t2[i]=pow(((float)i)/NCOLF,2.0);
for (i=0;i<NCOLL+1;i++) t3[i]=pow(((float)i)/NCOLF,3.0);

a3=(27*c1-27*c2+9)/2.0;
a2=(27*c1-9+8*a3)/(-6.0);
a1=1-a2-a3;

if (c7 > 0.5) for (i=0;i<NCOLL+1;i++) red[i]=NCOLF-NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
if (c7 <= 0.5) for (i=0;i<NCOLL+1;i++) red[i]=NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
for (i=0;i<NCOLL+1;i++) if (red[i]>NCOLF || red[i]<0) goto redoall;

a3=(27*c3-27*c4+9)/2.0;
a2=(27*c3-9+8*a3)/(-6.0);
a1=1-a2-a3;

if (c7 > 0.5) for (i=0;i<NCOLL+1;i++) green[i]=NCOLF-NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
if (c7 <= 0.5) for (i=0;i<NCOLL+1;i++) green[i]=NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
for (i=0;i<NCOLL+1;i++) if (green[i]>NCOLF || green[i]<0) goto redoall;

a3=(27*c5-27*c6+9)/2.0;
a2=(27*c5-9+8*a3)/(-6.0);
a1=1-a2-a3;

if (c7 > 0.5) for (i=0;i<NCOLL+1;i++) blue[i]=NCOLF-NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
if (c7 <= 0.5) for (i=0;i<NCOLL+1;i++) blue[i]=NCOLF*(t1[i]*a1+t2[i]*a2+t3[i]*(1-a1-a2));
for (i=0;i<NCOLL+1;i++) if (blue[i]>NCOLF || blue[i]<0) goto redoall;


for (i=0;i<NCOLL+1;i++) {
  cpgscr(i,MIN(MAX(red[i]/NCOLF,0),1),
	   MIN(MAX(green[i]/NCOLF,0),1),
	   MIN(MAX(blue[i]/NCOLF,0),1));
}


 cpgscir(0,NCOLL);
 return;

 redoall:
 fprintf(stderr,"Illegal colors\n");

}

void plot_lines( mode_struct *mode) {
  float *sel; int i; float x[2], y[2];

      sel=(float*)malloc(100*sizeof(float));

      sel[0]=33.74;
      sel[1]=24.78;
      sel[2]=18.97;
      sel[3]=12.13;
      sel[4]=8.42;
      sel[5]=6.18;
      sel[6]=40.27;
      sel[7]=28.78;
      sel[8]=21.60;
      sel[9]=13.45;
      sel[10]=9.17;
      sel[11]=6.65;
      sel[12]=41.47;
      sel[13]=29.53;
      sel[14]=22.10;
      sel[15]=13.70;
      sel[16]=9.31;
      sel[17]=6.74;
      sel[18]=15.01;
      sel[19]=16.78;
      sel[20]=17.05;
      sel[21]=17.10;
      sel[22]=15.26;
      sel[23]=16.07;
      sel[24]=16.00;
      sel[25]=14.21;
      sel[26]=16.11;
      sel[27]=15.08;
      sel[28]=13.52;
      sel[29]=12.82;
      sel[30]=12.84;
      sel[31]=12.86;
      sel[32]=13.51;
      sel[33]=12.28;
      sel[34]=12.21;
      sel[35]=11.93;
      sel[36]=11.77;
      sel[37]=12.16;
      sel[38]=11.74;
      sel[39]=10.98;
      sel[40]=11.43;
      sel[41]=11.18;
      sel[42]=11.03;
      sel[43]=10.62;
      sel[44]=10.66;

    cpgpanl(2,2);
    cpgsls(4);
    cpgslw(1);
    cpgvsiz(-2.8,2.9,0.2,4.4);
    cpgswin(mode->prlow/(1+mode->redshift),mode->prhigh/(1+mode->redshift),0,mode->maxy);
      for (i=0;i<45;i++) {
	x[0]=sel[i];
	x[1]=sel[i];
	y[0]=0.0;
	y[1]=mode->maxy;
	cpgsci(NCOLL);
	cpgline(2,x,y);
      }
      cpgsls(1);
      cpgslw(3);
      free(sel);
}


void write_anim (photon_struct *photon, int *window,int *print,mc_struct *mc, mode_struct *mode)
{
  int il, jl; unsigned long ll;
  float xv,yv,phv;
  int offset,rgsoffset;
  FILE *pbp;
  float max1,max2,max3;
    float tr[7];
  float *zf;
  float *z;
  float max7, max8;
  int size483;
  int size246;
  int size56;
  int size444;
  int size66;
  float ysize;
  float xsize;
  float psize;
   
  if (mode->instrument==0) {
  ysize=1;
  xsize=3;
  psize=1;
  if (mc->betarebin < 3) xsize=9;
  if (mc->yrebin < 3) ysize=3;
  if (mc->phrebin < 24) psize=3;
  
  size56=(int)(169/mc->yrebin/ysize);
  size246=(int)(169/mc->yrebin/ysize+4095/psize/mc->phrebin+10+10);
  size483=(int)(169/mc->yrebin/ysize+4095/psize/mc->phrebin+10+10+
		169/mc->yrebin/ysize+4095/psize/mc->phrebin+10+10-10)+1;
  size444=(int)(3399/xsize/mc->betarebin+169/mc->yrebin/ysize+10)+1;
  size66=(int)(169/mc->yrebin/ysize+10);
  zf=(float*)malloc(size483*size444*sizeof(float));
  z=(float*)malloc(size483*size444*sizeof(float));
  
  offset=10;
  max1=0.; max2=0.; max3=0.;
 for (il=0;il<size444;il++)
   for (jl=0;jl<size483;jl++) { *(z+size444*jl+il)=0; *(zf+jl*size444+il)=0.;}


 for (ll=0;ll<photon->nphotons;ll++) {
   if (*(photon->rgs+ll)==1) rgsoffset=size246; else rgsoffset=0;
 xv=(((float)(*(photon->beta+ll))))/xsize;
 yv=(((float)(*(photon->y+ll))))/ysize;
 phv=(((float)(*(photon->ph+ll))))/psize;

 if ((int)phv+size56+offset+rgsoffset<size483 && (int)xv+size56+offset<size444 &&
     ((int)yv)+rgsoffset<size483 && (int)yv < size444 &&
     (int)phv+size56+offset+rgsoffset>0 && (int)xv+size56+offset>0 &&
     ((int)yv)+rgsoffset>0 && (int)yv >0 ) {

*(zf+((int)phv+size56+offset+rgsoffset)*size444+(int)xv+size56+offset)=
*(zf+((int)phv+size56+offset+rgsoffset)*size444+(int)xv+size56+offset)+1;

*(zf+(((int)yv)+rgsoffset)*size444+((int)xv)+size56+offset)=
*(zf+(((int)yv)+rgsoffset)*size444+((int)xv)+size56+offset)+1;

 *(zf+((int)phv+size56+offset+rgsoffset)*size444+(int)yv)=
 *(zf+((int)phv+size56+offset+rgsoffset)*size444+(int)yv)+1;
 }

 }
 rgsoffset=size246;
 max1=0; max7=0; max8=0;
 for (il=0;il<size444;il++) {
   for (jl=0;jl<size56;jl++) {
     if (*(zf+jl*size444+il)>max1) max1=*(zf+jl*size444+il);
     if (*(zf+jl*size444+il)>max7) max7=*(zf+jl*size444+il);
   }
   for (jl=rgsoffset;jl<size56+rgsoffset;jl++) {
     if (*(zf+jl*size444+il)>max1) max1=*(zf+jl*size444+il);
     if (*(zf+jl*size444+il)>max8) max8=*(zf+jl*size444+il);
   }
 }
   if (max1>0) {
 for (il=0;il<size444;il++) {
   for (jl=0;jl<size56;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+size444*jl+il)=0.; else
     *(z+size444*jl+il)=MAX(0,log(1.0+*(zf+jl*size444+il)/max1)*NCOLF/log(2));
   }
   for (jl=rgsoffset;jl<size56+rgsoffset;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+size444*jl+il)=0.; else
     *(z+size444*jl+il)=MAX(0,log(1.0+*(zf+jl*size444+il)/max1)*NCOLF/log(2));
   }
   }
   }
 max2=0;
 for (il=size66;il<size444;il++) {
   for (jl=size66;jl<rgsoffset;jl++) {
     if (*(zf+jl*size444+il)>max2) max2=*(zf+jl*size444+il);
   }
   for (jl=size66+rgsoffset;jl<size483;jl++) {
     if (*(zf+jl*size444+il)>max2) max2=*(zf+jl*size444+il);
   }
 }
   if (max2>0) {
 for (il=size66;il<size444;il++) {
   for (jl=size66;jl<rgsoffset;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+jl*size444+il)=0.; else
     *(z+jl*size444+il)=MAX(0,log(1.0+*(zf+jl*size444+il)/max2)*NCOLF/log(2));
   }
   for (jl=size66+rgsoffset;jl<size483;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+jl*size444+il)=0.; else
     *(z+jl*size444+il)=MAX(0,log(1.0+*(zf+jl*size444+il)/max2)*NCOLF/log(2));
   }
 }
   }
 max3=0;
 for (il=0;il<size56;il++) {
   for (jl=size66;jl<rgsoffset;jl++) {
     if (*(zf+jl*size444+il)>max3) max3=*(zf+jl*size444+il);
   }
   for (jl=size66+rgsoffset;jl<size483;jl++) {
     if (*(zf+jl*size444+il)>max3) max3=*(zf+jl*size444+il);
   }
 }
   if (max3>0) {
 for (il=0;il<size56;il++) {
   for (jl=size66;jl<rgsoffset;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+jl*size444+il)=0.; else
     *(z+jl*size444+il)=MAX(0,log(1.0+*(zf+jl*size444+il)/max3)*NCOLF/log(2));
   }
   for (jl=size66+rgsoffset;jl<size483;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+jl*size444+il)=0.; else
     *(z+jl*size444+il)=MAX(0,log(1.0+*(zf+jl*size444+il)/max3)*NCOLF/log(2));
   }
   }
   }
  }
  if (mode->instrument==1) {
    ysize=9;
    xsize=9;
    psize=2;
  
  size56=(int)(169/mc->yrebin/ysize);
  size246=(int)(169/mc->yrebin/ysize+4095/psize/mc->phrebin+10+10);
  size483=(int)(169/mc->yrebin/ysize+4095/psize/mc->phrebin+10+10+
		169/mc->yrebin/ysize+4095/psize/mc->phrebin+10+10-10)+1;
  size444=(int)(3399/xsize/mc->betarebin+169/mc->yrebin/ysize+10)+1;
  size66=(int)(169/mc->yrebin/ysize+10);

  size56=56;
  size246=246;
  size483=483;
  size444=444;
  size66=66;

  zf=(float*)malloc(size483*size444*sizeof(float));
  z=(float*)malloc(size483*size444*sizeof(float));
  
  offset=10;
  max1=0.; max2=0.; max3=0.;
 for (il=0;il<size444;il++)
   for (jl=0;jl<size483;jl++) { *(z+size444*jl+il)=0; *(zf+jl*size444+il)=0.;}


 for (ll=0;ll<photon->nphotons;ll++) {
   rgsoffset=0;
 xv=(((float)(*(photon->beta+ll))))/xsize;
 yv=(((float)(*(photon->y+ll))))/ysize;
 phv=(((float)(*(photon->ph+ll))))/psize;

 if ((int)phv+size56+offset+rgsoffset<size483 && (int)xv+size56+offset<size444 &&
     ((int)yv)+rgsoffset<size483 && (int)yv < size444 &&
     (int)phv+size56+offset+rgsoffset>0 && (int)xv+size56+offset>0 &&
     ((int)yv)+rgsoffset>0 && (int)yv >0 ) {

*(zf+((int)phv+size56+offset+rgsoffset)*size444+(int)xv+size56+offset)=
*(zf+((int)phv+size56+offset+rgsoffset)*size444+(int)xv+size56+offset)+1;

*(zf+(((int)yv)+rgsoffset)*size444+((int)xv)+size56+offset)=
*(zf+(((int)yv)+rgsoffset)*size444+((int)xv)+size56+offset)+1;

 *(zf+((int)phv+size56+offset+rgsoffset)*size444+(int)yv)=
 *(zf+((int)phv+size56+offset+rgsoffset)*size444+(int)yv)+1;

 } 

 if ((((int)(yv*3))+rgsoffset+276) < size483 && 
     (((int)(xv*3))+size56+offset-450) < size444  &&
     (((int)(xv*3))+size56+offset-450) > 0 ) {
*(zf+(((int)(yv*3))+rgsoffset+276)*size444+((int)(xv*3))+size56+offset-450)=
*(zf+(((int)(yv*3))+rgsoffset+276)*size444+((int)(xv*3))+size56+offset-450)+1;
 }

 }
 rgsoffset=size246;
 max1=0; 
 for (il=0;il<size444;il++) {
   for (jl=0;jl<size56;jl++) {
     if (*(zf+jl*size444+il)>max1) max1=*(zf+jl*size444+il);
   }
 }
   if (max1>0) {
 for (il=0;il<size444;il++) {
   for (jl=0;jl<size56;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+size444*jl+il)=0.; else
     *(z+size444*jl+il)=MAX(0,(*(zf+jl*size444+il)*NCOLF/max1));
   }
   }
   }
 max2=0;
 for (il=size66;il<size444;il++) {
   for (jl=size66;jl<246;jl++) {
     if (*(zf+jl*size444+il)>max2) max2=*(zf+jl*size444+il);
   }
 }
   if (max2>0) {
 for (il=size66;il<size444;il++) {
   for (jl=size66;jl<246;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+jl*size444+il)=0.; else
     *(z+jl*size444+il)=MAX(0,log(1.0+*(zf+jl*size444+il)/max2)*NCOLF/log(2));
   }
 }
   }
 max3=0;
 for (il=0;il<size56;il++) {
   for (jl=size66;jl<246;jl++) {
     if (*(zf+jl*size444+il)>max3) max3=*(zf+jl*size444+il);
   }
 }
   if (max3>0) {
 for (il=0;il<size56;il++) {
   for (jl=size66;jl<246;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+jl*size444+il)=0.; else
     *(z+jl*size444+il)=MAX(0,log(1.0+*(zf+jl*size444+il)/max3)*NCOLF/log(2));
   }
   }
   }

 max7=0;
 for (il=0;il<size444;il++) {
   for (jl=246;jl<size483;jl++) {
     if (*(zf+jl*size444+il)>max7) max7=*(zf+jl*size444+il);
   }
 }
   if (max7>0) {
 for (il=0;il<size444;il++) {
   for (jl=246;jl<size483;jl++) {
     if (*(zf+jl*size444+il)==0) *(z+jl*size444+il)=0.; else
     *(z+jl*size444+il)=MAX(0,log(1.0+*(zf+jl*size444+il)/max7)*NCOLF/log(2));
   }
   }
   }
  }

   if (*window==0) cpgpanl(3,1);
   if (*window==1) cpgpanl(3,2);
   cpgeras();

     tr[0]=0.0;
     tr[1]=1.0;
     tr[2]=0.0;
     tr[3]=0.0;
     tr[4]=0.0;
     tr[5]=1.0;
     tr[6]=1.0;
     cpgvsiz(0.0,3,0.0,3.0);
     cpgswin(1.0,444.0,1.0,483.0);  

    cpgimag(z,size444,size483,1,size444,1,size483,0.,NCOLF,tr); 

   free(z);
   free(zf);




}

void write_photons (char output_event_file[4096], photon_struct *photon, mc_struct *mc)
{
  unsigned long il; FILE *pbp;
  char tempstring[4096];

 sprintf(tempstring,"%s/%s",getenv("PWD"),output_event_file);
 pbp=fopen(tempstring,"w");

  for (il=0;il<photon->nphotons;il++) {
     fprintf(pbp,"%d %d %d %d\n",*(photon->rgs+il),*(photon->beta+il)*mc->betarebin
	     ,*(photon->y+il)*mc->yrebin,*(photon->ph+il)*mc->phrebin);}
  fclose(pbp);
}

void plot_model(model_struct *mo, photon_struct *photon, mode_struct *mode,mc_struct *mc) {

  unsigned long il,jl;
  char tempstring[4096];
  float low,high,bin;
  float lowa, lowb, higha, highb, bina, binb, nbina,nbinb;
  int phv,psv;
  float *spathist;
  unsigned long zz;
  FILE *pbp;
  float tr[7];
  float *xx;
  float *hist;
  float maxy;

    if (photon->nphotons>0) { 
    low=mc->minwave/(1+mode->redshift); 
    high=mc->maxwave/(1+mode->redshift); 
    bin=mode->binsize; 
    xx=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));
    hist=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));

    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(hist+il)=0.0;
    }
    for (il=0;il<photon->nphotons;il++) {
      if (*(mo->pho.lambda+il)>=low && *(mo->pho.lambda+il)<high) 
	*(hist+(int)((*(mo->pho.lambda+il)-low)/bin))=
	*(hist+(int)((*(mo->pho.lambda+il)-low)/bin))+1.0;
    }
    maxy=0.;
    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(xx+il)=((float)il)*bin+low;
      if (*(hist+il)>maxy) maxy=*(hist+il);
    }


/*      cpgpanl(2,1); */
/*      cpgeras(); */
/*      cpgvsiz(0,3,0,3); */
/*      cpgswin(low,high,0,maxy*1.1); */
/*      cpgsci(NCOLL); */
/*      cpgbox("BCNTS",0.,0.,"BCNTS",0.,0.); */
/*      cpgbin((int)((high-low)/bin),xx,hist,0); */
    }

    free(xx);
    free(hist);

  spathist=(float*)malloc(240*80*sizeof(float));


   lowa=mc->minphi;
   lowb=mc->minpsi;
   higha=mc->maxphi;
   highb=mc->maxpsi;

   highb=mc->maxphi;
   lowb=mc->minphi;

   lowa=(-600-60)*ARCSEC;
   lowb=(-200+80)*ARCSEC;
   higha=(600-60)*ARCSEC;
   highb=(200+80)*ARCSEC;

   bina=5.0*ARCSEC;
   binb=5.0*ARCSEC;
   nbina=(higha-lowa)/bina;
   nbinb=(highb-lowb)/binb;
 for (il=0;il<240;il++)
   for (jl=0;jl<80;jl++) *(spathist+240*jl+il)=0;

   for (il=0;il<photon->nphotons;il++) {
     phv=(int)((*(mo->pho.phi+il)-lowa)/bina);
     psv=(int)((*(mo->pho.psi+il)-lowb)/binb);
     if (*(mo->pho.lambda+il)>0) {
     if ((phv<240) && (phv>=0) && (psv<80) && (psv>=0)) {
     *(spathist+240*psv+phv)=*(spathist+240*psv+phv)+1;
     }
     }
   }

   maxy=0.;
   for (il=0;il<240;il++) 
     for (jl=0;jl<80;jl++) if (*(spathist+240*jl+il)>maxy) maxy=*(spathist+240*jl+il);

     cpgpanl(1,1);
     cpgeras();
     cpgvsiz(0.,3,1.5,2.5);

     tr[0]=0.0;
     tr[1]=1.0;
     tr[2]=0.0;
     tr[3]=0.0;
     tr[4]=0.0;
     tr[5]=1.0;
     tr[6]=1.0;
     cpgswin(1.0,240.0,1.0,80.0);  
     cpgsci(NCOLL);
    cpgscf(2);
    cpgsch(2.5);
    cpgslw(1);
    cpgmtxt("T",1.0,0.5,0.5,"XMC");
    cpgscf(4);
    cpgslw(3);
    cpgsch(1.5);
     cpgimag(spathist,240,80,1,240,1,80,0.,maxy,tr); 

     free(spathist);

}


void extract (photon_struct *photon, photon_struct *otherphoton, mc_struct *mc, mode_struct *mode, float *dphi, float *dpsi, float *dphv, int *filenum, int *print, int *oplot, int *nplot, unsigned long *nmpht)
{
unsigned long ll,zz;
/* unsigned long ii,iia; */
float dalpha1,dalpha2; float order;
char tempstring[4096];
  FILE *pbp; float bb;
  float pulseheight;
  float x,y,z;
  float x_prime,y_prime,z_prime;
  float dxdsp1,dxdsp2,phi0,psi0,t1,t2;
  unsigned long il,jl;
  float angleheg,xhprime,xmprime,ymprime,yhprime,anglemeg,yprime,xprime;


  if (mode->instrument==0) {

 
   if (mc->boresight==1) {
      x=-cos(-(*dphi));
      y=-sin((*dpsi));
      z=-sin(-(*dphi));
      x_prime=RGS2_M11*x+RGS2_M21*y+RGS2_M31*z;
      y_prime=RGS2_M12*x+RGS2_M22*y+RGS2_M32*z;
      z_prime=RGS2_M13*x+RGS2_M23*y+RGS2_M33*z;
      dalpha2=7495.0/6700.0*atan(-z_prime/(-x_prime));
      dxdsp2=-asin(-y_prime);
  } else {
  dalpha2=7495.0/6700.0*(*dphi);
  dxdsp2=0.;
  }
   if (mc->boresight==1) {
      x=-cos(-(*dphi));
      y=-sin((*dpsi));
      z=-sin(-(*dphi));
      x_prime=RGS1_M11*x+RGS1_M21*y+RGS1_M31*z;
      y_prime=RGS1_M12*x+RGS1_M22*y+RGS1_M32*z;
      z_prime=RGS1_M13*x+RGS1_M23*y+RGS1_M33*z;
      dalpha1=7495.0/6700.0*atan(-z_prime/(-x_prime));
      dxdsp1=-asin(-y_prime);
  } else {
    dxdsp1=0.;
  dalpha1=7495.0/6700.0*(*dphi);
  }

    
   /* EXTRACT THE ENTIRE SPECTRUM */


 for (ll=0;ll<photon->nphotons;ll++) {
 
   if (*(photon->recalculate+ll)==1) {

   pulseheight=(((float)*(photon->ph+ll))+(float)(mode->randomization*((float)(ll%100)/100)))/mc->phperev/1000.;
   pulseheight=(pulseheight+.07)/1.043;
   bb=mc->betas[(int)((float)(*(photon->beta+ll))-mc->betashift[*(photon->rgs+ll)-1])]+(mc->betawid)*((float)(mode->randomization*((float)(ll%100)/100)));

   if (*(photon->rgs+ll)==2) {

   if ((pulseheight)<(HC*1.5/D_SPACING/(cos(ALPHA_RGS2+dalpha2)-cos(bb))))
     order=1; else order=2;
*(photon->wave+ll)=D_SPACING*(cos(ALPHA_RGS2+dalpha2)-cos(bb))/order/(1+mode->redshift);
*(photon->xdsp+ll)=((*(photon->y+ll)+(mode->randomization*((float)(ll%100)/100))-0.5)*mc->yrebin-84.5)*(3*0.027/7500.)-dxdsp2;
   }
   
   if (*(photon->rgs+ll)==1) {

     if ((pulseheight)<(HC*1.5/D_SPACING/(cos(ALPHA_RGS1+dalpha1)-cos(bb))))
       order=1; else order=2;

*(photon->wave+ll)=D_SPACING*(cos(ALPHA_RGS1+dalpha1)-cos(bb))/order/(1+mode->redshift);
*(photon->xdsp+ll)=((*(photon->y+ll)+(mode->randomization*((float)(ll%100)/100))-0.5)*mc->yrebin-84.5)*(3*0.027/7500.)-dxdsp1;
   }
   }
 }

 
 if (*oplot==0) { 
if (*filenum < 10)
  sprintf(tempstring,"spectrum.%1d",*filenum);
if (*filenum >= 10 && *filenum < 100) 
  sprintf(tempstring,"spectrum.%2d",*filenum);
if (*filenum >= 100 && *filenum < 1000) 
  sprintf(tempstring,"spectrum.%3d",*filenum);

 pbp=fopen(tempstring,"w");
 for (zz=0;zz<photon->nphotons;zz++) {
 fprintf(pbp,"%f %f\n",photon->wave[zz],photon->xdsp[zz]);
 }
 fclose(pbp);
 }



 /*overplot the model for all orders*/ 
 if (*oplot==1) {

 for (ll=0;ll<*nmpht;ll++) {
 
   if (*(otherphoton->recalculate+ll)==1) {
    
   pulseheight=(((float)*(otherphoton->ph+ll))+(float)(mode->randomization*((float)(ll%100)/100)))/mc->phperev/1000.;
   pulseheight=(pulseheight+.07)/1.043;
   bb=mc->betas[(int)((float)(*(otherphoton->beta+ll))-mc->betashift[*(otherphoton->rgs+ll)-1])]+(mc->betawid)*((float)(mode->randomization*((float)(ll%100)/100)));

   if (*(otherphoton->rgs+ll)==2) {

     if ((pulseheight)<(HC*1.5/D_SPACING/(cos(ALPHA_RGS2+dalpha2)-cos(bb))))
       order=1; else order=2;

*(otherphoton->wave+ll)=D_SPACING*(cos(ALPHA_RGS2+dalpha2)-cos(bb))/order/(1+mode->redshift);
*(otherphoton->xdsp+ll)=((*(otherphoton->y+ll)+(mode->randomization*((float)(ll%100)/100))-0.5)*mc->yrebin-84.5)*(3*0.027/7500.)-dxdsp2;
   }

   
   if (*(otherphoton->rgs+ll)==1) {


   if ((pulseheight)<(HC*1.5/D_SPACING/(cos(ALPHA_RGS1+dalpha1)-cos(bb))))
     order=1; else order=2;

*(otherphoton->wave+ll)=D_SPACING*(cos(ALPHA_RGS1+dalpha1)-cos(bb))/order/(1+mode->redshift);
*(otherphoton->xdsp+ll)=((*(otherphoton->y+ll)+(mode->randomization*((float)(ll%100)/100))-0.5)*mc->yrebin-84.5)*(3*0.027/7500.)-dxdsp1;
   }
 }
 }
 }
 if (*oplot==1) histwx(photon,otherphoton,mode,mc,oplot,nplot);
  } else {


    /* CHANDRA */
 
    
   /* EXTRACT THE ENTIRE SPECTRUM */

 for (ll=0;ll<photon->nphotons;ll++) {
 
  xprime=((((*(photon->beta+ll)+((float)(mode->randomization*((float)(ll%100)/100))))*mc->betarebin)+750)-4096.5)*0.495*ARCSEC;
  yprime=(-1.0)*((((*(photon->y+ll)+((float)(mode->randomization*((float)(ll%100)/100)))))*mc->yrebin+3604-(mc->DetOffset_Z)/(0.024))-4096.5)*0.495*ARCSEC;

  angleheg=-5.0*M_PI/180.;
  anglemeg=5.0*M_PI/180.;
  phi0=(mc->phicutlow+mc->phicuthigh)/2.0;
  psi0=(mc->psicutlow+mc->psicuthigh)/2.0;


  yhprime=(yprime-psi0)*cos(angleheg)-
    (xprime-phi0)*sin(angleheg);
  ymprime=(yprime-psi0)*cos(anglemeg)-
    (xprime-phi0)*sin(anglemeg);
  xhprime=(yprime-psi0)*sin(angleheg)+
    (xprime-phi0)*cos(angleheg);
  xmprime=(yprime-psi0)*sin(anglemeg)+
    (xprime-phi0)*cos(anglemeg);


   pulseheight=(((float)*(photon->ph+ll))+(float)(mode->randomization*((float)(ll%100)/100)))*mc->phrebin/1000.;



   if ((pulseheight)<(HC*0.5/D_MEG/fabs(sin(xmprime*10061.62/8632.48))))
   {
     *(photon->wave+ll)=HC/pulseheight/(1+mode->redshift);
     *(photon->xdsp+ll)=(yprime);
   } else if ((pulseheight)<(HC*1.5/D_MEG/fabs(sin(xmprime*10061.62/8632.48))))
   {
   *(photon->wave+ll)=D_MEG/1.0*fabs(sin(xmprime*10061.62/8632.48))/(1+mode->redshift);
   *(photon->xdsp+ll)=ymprime+psi0;
   } else if ((pulseheight)<(HC*2.5/D_MEG/fabs(sin(xhprime*10061.62/8632.48)))) {
   *(photon->wave+ll)=D_HEG/1.0*fabs(sin(xhprime*10061.62/8632.48))/(1+mode->redshift);
   *(photon->xdsp+ll)=yhprime+psi0;
   }  else if ((pulseheight)<(HC*3.5/D_MEG/fabs(sin(xmprime*10061.62/8632.48)))) {
   *(photon->wave+ll)=D_MEG/3.0*fabs(sin(xmprime*10061.62/8632.48))/(1+mode->redshift);
   *(photon->xdsp+ll)=ymprime+psi0;
   }  else {
   *(photon->wave+ll)=D_HEG/3.0*fabs(sin(xhprime*10061.62/8632.48))/(1+mode->redshift);
   *(photon->xdsp+ll)=yhprime+psi0;
   }

 }

 if (*oplot==0) { 
if (*filenum < 10)
  sprintf(tempstring,"spectrum.%1d",*filenum);
if (*filenum >= 10 && *filenum < 100) 
  sprintf(tempstring,"spectrum.%2d",*filenum);
if (*filenum >= 100 && *filenum < 1000) 
  sprintf(tempstring,"spectrum.%3d",*filenum);

 pbp=fopen(tempstring,"w");
 for (zz=0;zz<photon->nphotons;zz++) {
 fprintf(pbp,"%f %f\n",photon->wave[zz],photon->xdsp[zz]);
 }
 fclose(pbp);
 }



 /*overplot the model for all orders*/ 
 if (*oplot==1) {

 for (ll=0;ll<*nmpht;ll++) {

 
  xprime=((((*(otherphoton->beta+ll)+((float)(mode->randomization*((float)(ll%100)/100))))*mc->betarebin)+750)-4096.5)*0.495*ARCSEC;
  yprime=(-1.0)*((((*(otherphoton->y+ll)+((float)(mode->randomization*((float)(ll%100)/100)))))*mc->yrebin+3604-(mc->DetOffset_Z)/(0.024))-4096.5)*0.495*ARCSEC;

  angleheg=-5.0*M_PI/180.;
  anglemeg=5.0*M_PI/180.;
  phi0=(mc->phicutlow+mc->phicuthigh)/2.0;
  psi0=(mc->psicutlow+mc->psicuthigh)/2.0;


  yhprime=(yprime-psi0)*cos(angleheg)-
    (xprime-phi0)*sin(angleheg);
  ymprime=(yprime-psi0)*cos(anglemeg)-
    (xprime-phi0)*sin(anglemeg);
  xhprime=(yprime-psi0)*sin(angleheg)+
    (xprime-phi0)*cos(angleheg);
  xmprime=(yprime-psi0)*sin(anglemeg)+
    (xprime-phi0)*cos(anglemeg);


   pulseheight=(((float)*(otherphoton->ph+ll))+(float)(mode->randomization*((float)(ll%100)/100)))*mc->phrebin/1000.;



   if ((pulseheight)<(HC*0.5/D_MEG/fabs(sin(xmprime*10061.62/8632.48))))
   {
     *(otherphoton->wave+ll)=HC/pulseheight/(1+mode->redshift);
     *(otherphoton->xdsp+ll)=(yprime);
   } else if ((pulseheight)<(HC*1.5/D_MEG/fabs(sin(xmprime*10061.62/8632.48))))
   {
   *(otherphoton->wave+ll)=D_MEG/1.0*fabs(sin(xmprime*10061.62/8632.48))/(1+mode->redshift);
   *(otherphoton->xdsp+ll)=ymprime+psi0;
   } else if ((pulseheight)<(HC*2.5/D_MEG/fabs(sin(xhprime*10061.62/8632.48)))) {
   *(otherphoton->wave+ll)=D_HEG/1.0*fabs(sin(xhprime*10061.62/8632.48))/(1+mode->redshift);
   *(otherphoton->xdsp+ll)=yhprime+psi0;
   }  else if ((pulseheight)<(HC*3.5/D_MEG/fabs(sin(xmprime*10061.62/8632.48)))) {
   *(otherphoton->wave+ll)=D_MEG/3.0*fabs(sin(xmprime*10061.62/8632.48))/(1+mode->redshift);
   *(otherphoton->xdsp+ll)=ymprime+psi0;
   }  else {
   *(otherphoton->wave+ll)=D_HEG/3.0*fabs(sin(xhprime*10061.62/8632.48))/(1+mode->redshift);
   *(otherphoton->xdsp+ll)=yhprime+psi0;
   }


 }
 }
 

 if (*oplot==1) histwx(photon,otherphoton,mode,mc,oplot,nplot);
  }
}


int histwx (photon_struct *photon, photon_struct *otherphoton, mode_struct *mode, mc_struct *mc, int *oplot, int *nplot) {
  float *xx, *xxm;
  float *hist;
  float *hista;
  float maxy;
  float low,high,bin,low1,low2,high1,high2,bin1,bin2;
  float *sel;
  int *check;
  unsigned long il,jl,kl,nwbins;
  float xdspchi;
  float xdspdof;
  low=mc->minwave/(1+mode->redshift);
  high=mc->maxwave/(1+mode->redshift);
  bin=mode->binsize;

    low=-150; 
    high=150; 
    bin=6.68298; 

    xx=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));
    xxm=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));
    hist=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));

    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(hist+il)=0.0;
    }
    for (il=0;il<photon->nphotons;il++) {
      if (*(photon->xdsp+il)/ARCSEC>=low && *(photon->xdsp+il)/ARCSEC<high) 
	*(hist+(int)((*(photon->xdsp+il)/ARCSEC-low)/bin))=
	*(hist+(int)((*(photon->xdsp+il)/ARCSEC-low)/bin))+1.0;
    }
    maxy=0.;
    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(xx+il)=((float)il)*bin+low;
      *(xxm+il)=((float)il)*bin+low+bin/2.;
      if (*(hist+il)>maxy) maxy=*(hist+il);
    }

    cpgpanl(2,1);
    cpgeras(); 
    cpgvsiz(0.2,2.9,1.6,2.9);
    mode->maxy=maxy*1.1;
    cpgswin(low,high,0,maxy*1.1);
    cpgsci(NCOLL);
    cpgbox("BCNTS",0.,0.,"BCNTSV",0.,0.);
    cpgsci((int)(NCOLL*2./3.));
    cpgbin((int)((high-low)/bin),xx,hist,0);

 
 if (otherphoton->nphotons>0) {

    low=-150; 
    high=150; 
    bin=6.68298; 
    hista=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));

    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(hista+il)=0.0;
    }
    for (il=0;il<otherphoton->nphotons;il++) {
      if (*(otherphoton->xdsp+il)/ARCSEC>=low && *(otherphoton->xdsp+il)/ARCSEC<high) 
	*(hista+(int)((*(otherphoton->xdsp+il)/ARCSEC-low)/bin))=
	*(hista+(int)((*(otherphoton->xdsp+il)/ARCSEC-low)/bin))+1.0;
    }
    maxy=0.;
    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(hista+il)=*(hista+il)/(mode->overfactor);
    }

    cpgsci((int)(NCOLL/3.0));
    cpgline((int)((high-low)/bin),xxm,hista);


    /* Calculate xdsp chisquared */

    xdspchi=0.;
    xdspdof=0.;
    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(hista+il)=*(hista+il)*(mode->overfactor);
      if (hist[il]>0) {
    xdspchi=xdspchi+
      (hist[il]-hista[il]/mode->overfactor)*(hist[il]-hista[il]/mode->overfactor)/
      ((hist[il]+hista[il])/mode->overfactor);
     xdspdof=xdspdof+1.;
      }
    }


    free(hista);
 
 }

    free(hist);
    free(xx);
    free(xxm);
 

    low=mc->minwave/(1+mode->redshift); 
    high=mc->maxwave/(1+mode->redshift); 
    bin=mode->binsize; 
    xx=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));
    xxm=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));
    hist=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));

    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(hist+il)=0.0;
    }
    for (il=0;il<photon->nphotons;il++) {
      if (*(photon->wave+il)>=low && *(photon->wave+il)<high) 
	*(hist+(int)((*(photon->wave+il)-low)/bin))=
	*(hist+(int)((*(photon->wave+il)-low)/bin))+1.0;
    }
    maxy=0.;
    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(xx+il)=((float)il)*bin+low;
      *(xxm+il)=((float)il)*bin+low+bin/2.;
      if (*(hist+il)>maxy) maxy=*(hist+il);
    }

    cpgpanl(1,2);
    cpgeras();
    cpgpanl(2,2);
    cpgeras();
    cpgvsiz(-2.8,2.9,0.2,4.4);
    if (mode->flux==0) {
    cpgswin(mode->prlow/(1+mode->redshift),mode->prhigh/(1+mode->redshift),0,maxy*1.1);
    cpgsci(NCOLL);
    cpgbox("BCNTS",0.,0.,"BCNTS",0.,0.); 
    cpgsci((int)(NCOLL*2.0/3.0));
    cpgbin((int)((high-low)/bin),xx,hist,0);
    }

    if (otherphoton->nphotons>0) {
    low=mc->minwave/(1+mode->redshift); 
    high=mc->maxwave/(1+mode->redshift); 
    bin=mode->binsize; 
    hista=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float));

    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(hista+il)=0.0;
    }
    for (il=0;il<otherphoton->nphotons;il++) {
      if (*(otherphoton->wave+il)>=low && *(otherphoton->wave+il)<high) 
	*(hista+(int)((*(otherphoton->wave+il)-low)/bin))=
	*(hista+(int)((*(otherphoton->wave+il)-low)/bin))+1.0;
    }
    maxy=0.;
    for (il=0;il<(unsigned long)((high-low)/bin);il++) {
      *(hista+il)=*(hista+il)/(mode->overfactor);
    }

    if (mode->flux==0) cpgsci((int)(NCOLL/3.0));
    if (mode->flux==0) cpgline((int)((high-low)/bin),xxm,hista);
    if (mode->flux==1) {
      maxy=0;
      for (il=0;il<(unsigned long)((high-low)/bin);il++) {
	*(hista+il)=*(hist+il)/MAX(*(hista+il),1);
	if (*(hista+il)>maxy) maxy=*(hista+il);
      }
    cpgswin(mode->prlow/(1+mode->redshift),mode->prhigh/(1+mode->redshift),0,maxy*1.1);
    cpgsci(NCOLL);
    cpgbox("BCNTS",0.,0.,"BCNTS",0.,0.); 
    cpgsci((int)(NCOLL*2.0/3.0));
    cpgbin((int)((high-low)/bin),xx,hista,0);
    }
    }

    free(xx);
    free(xxm);

 /* Calculate chi^2 */

   if (photon->nphotons>0 && otherphoton->nphotons>0) {

      low=mc->minwave/(1+mode->redshift); 
      high=mc->maxwave/(1+mode->redshift);  
      bin=mode->binsize;  
      xx=(float*)malloc(((int)((high-low)/bin)+1)*sizeof(float)); 
      check=(int*)malloc(((int)((high-low)/bin)+1)*sizeof(int));
      sel=(float*)malloc(100*sizeof(float));
      for (il=0;il<(unsigned long)((high-low)/bin);il++) { 
        *(xx+il)=((float)il)*bin+low; 
        *(check+il)=0; 
       }

     if (mode->selectedchi<10.0) {

    
      sel[0]=33.74;
      sel[1]=24.78;
      sel[2]=18.97;
      sel[3]=12.13;
      sel[4]=8.42;
      sel[5]=6.18;
      sel[6]=40.27;
      sel[7]=28.78;
      sel[8]=21.60;
      sel[9]=13.45;
      sel[10]=9.17;
      sel[11]=6.65;
      sel[12]=41.47;
      sel[13]=29.53;
      sel[14]=22.10;
      sel[15]=13.70;
      sel[16]=9.31;
      sel[17]=6.74;
      sel[18]=15.01;
      sel[19]=16.78;
      sel[20]=17.05;
      sel[21]=17.10;
      sel[22]=15.26;
      sel[23]=16.07;
      sel[24]=16.00;
      sel[25]=14.21;
      sel[26]=16.11;
      sel[27]=15.08;
      sel[28]=13.52;
      sel[29]=12.82;
      sel[30]=12.84;
      sel[31]=12.86;
      sel[32]=13.51;
      sel[33]=12.28;
      sel[34]=12.21;
      sel[35]=11.93;
      sel[36]=11.77;
      sel[37]=12.16;
      sel[38]=11.74;
      sel[39]=10.98;
      sel[40]=11.43;
      sel[41]=11.18;
      sel[42]=11.03;
      sel[43]=10.62;
      sel[44]=10.66;


   for (il=0;il<(unsigned long)((high-low)/bin);il++)  
     for (jl=0;jl<45;jl++) if (fabs(sel[jl]-xx[il])<mode->selectedchi) 
       check[il]=1; 

} else {
   for (il=0;il<(unsigned long)((high-low)/bin);il++)  
     check[il]=1;
}



mode->dof=0.;
mode->chi=0.;
for (il=0;il<(unsigned long)((high-low)/bin);il++) {

      *(hista+il)=*(hista+il)*(mode->overfactor);


  if (check[il]==1) {

    if (hist[il]>0) {
    mode->chi=mode->chi+
      (hist[il]-hista[il]/mode->overfactor)*(hist[il]-hista[il]/mode->overfactor)/
      ((hist[il]+hista[il])/mode->overfactor);
    mode->dof=mode->dof+1.; }
  } else {
    if (hist[il]>0) {
    mode->chi=mode->chi+
      (hist[il]-hista[il]/mode->overfactor)*(hist[il]-hista[il]/mode->overfactor)/
      ((hist[il]+hista[il])/mode->overfactor)*mode->selectedweight;
     mode->dof=mode->dof+1.0*mode->selectedweight;
    }
  }

}

free(xx);
free(hist);
free(hista);
free(sel);
free(check);

   }


   /* only dispersion */
   if (mode->chibit==1) {


   }
   /* only xdsp */
   if (mode->chibit==2) {
     mode->chi=xdspchi;
     mode->dof=xdspdof;
   }
   /* both xdsp and dsp */
   if (mode->chibit==3) {
/*      mode->chi=(mode->chi)*(mode->dof+xdspdof)/(2.0*mode->dof)+ */
/*        (xdspchi)*(mode->dof+xdspdof)/(2.0*xdspdof); */
     if (((mode->output_mode>>3)&0x00000001)==1) fprintf(stderr,"%f %f %f %f\n",mode->chi,mode->dof,xdspchi,xdspdof);
     mode->chi=(mode->chi+xdspchi);
     mode->dof=(mode->dof+xdspdof);
   }
  

   /* monster chi squared */
   if (mode->chibit==4) {
  if (photon->nphotons>0 && otherphoton->nphotons>0) {

    low1=-150; 
    high1=150; 
    bin1=6.68298*3.0; 
    low2=mc->minwave/(1+mode->redshift); 
    high2=mc->maxwave/(1+mode->redshift); 
    bin2=mode->binsize; 
    nwbins=((unsigned long)((high2-low2)/bin2));

hist=(float*)malloc(((int)((high1-low1)/bin1)+1)*((int)((high2-low2)/bin2)+1)*sizeof(float));
hista=(float*)malloc(((int)((high1-low1)/bin1)+1)*((int)((high2-low2)/bin2)+1)*sizeof(float));


   for (il=0;il<(unsigned long)((high1-low1)/bin1);il++) {
   for (jl=0;jl<(unsigned long)((high2-low2)/bin2);jl++) {
      *(hist+il*nwbins+jl)=0.0;
      *(hista+il*nwbins+jl)=0.0;
   }
   }
    for (il=0;il<photon->nphotons;il++) {
      if (*(photon->xdsp+il)/ARCSEC>=low1 && *(photon->xdsp+il)/ARCSEC<high1) 
      if (*(photon->wave+il)>=low2 && *(photon->wave+il)<high2) 
	*(hist+(int)((*(photon->xdsp+il)/ARCSEC-low1)/bin1)*
	  nwbins+
	  (int)((*(photon->wave+il)-low2)/bin2))=
	*(hist+(int)((*(photon->xdsp+il)/ARCSEC-low1)/bin1)*
	  nwbins+
	  (int)((*(photon->wave+il)-low2)/bin2))+1.0;
    }
   for (il=0;il<otherphoton->nphotons;il++) {
      if (*(otherphoton->xdsp+il)/ARCSEC>=low1 && *(otherphoton->xdsp+il)/ARCSEC<high1) 
      if (*(otherphoton->wave+il)>=low2 && *(otherphoton->wave+il)<high2) 
	*(hista+(int)((*(otherphoton->xdsp+il)/ARCSEC-low1)/bin1)*
	  nwbins+
	  (int)((*(otherphoton->wave+il)-low2)/bin2))=
	*(hista+(int)((*(otherphoton->xdsp+il)/ARCSEC-low1)/bin1)*
	  nwbins+
	  (int)((*(otherphoton->wave+il)-low2)/bin2))+1.0;
    }



      low=mc->minwave/(1+mode->redshift); 
      high=mc->maxwave/(1+mode->redshift);  
      bin=mode->binsize;  
      xx=(float*)malloc(((int)((high2-low2)/bin2)+1)*sizeof(float)); 
      check=(int*)malloc(((int)((high2-low2)/bin2)+1)*((int)((high1-low1)/bin1)+1)*sizeof(int));
      sel=(float*)malloc(100*sizeof(float));
      for (il=0;il<(unsigned long)((high2-low2)/bin2);il++) { 
      for (jl=0;jl<(unsigned long)((high1-low1)/bin1);jl++) { 
        *(xx+il)=((float)il)*bin2+low2; 
        *(check+(jl*nwbins+il))=0; 
      }}

     if (mode->selectedchi<10.0) {

    
      sel[0]=33.74;
      sel[1]=24.78;
      sel[2]=18.97;
      sel[3]=12.13;
      sel[4]=8.42;
      sel[5]=6.18;
      sel[6]=40.27;
      sel[7]=28.78;
      sel[8]=21.60;
      sel[9]=13.45;
      sel[10]=9.17;
      sel[11]=6.65;
      sel[12]=41.47;
      sel[13]=29.53;
      sel[14]=22.10;
      sel[15]=13.70;
      sel[16]=9.31;
      sel[17]=6.74;
      sel[18]=15.01;
      sel[19]=16.78;
      sel[20]=17.05;
      sel[21]=17.10;
      sel[22]=15.26;
      sel[23]=16.07;
      sel[24]=16.00;
      sel[25]=14.21;
      sel[26]=16.11;
      sel[27]=15.08;
      sel[28]=13.52;
      sel[29]=12.82;
      sel[30]=12.84;
      sel[31]=12.86;
      sel[32]=13.51;
      sel[33]=12.28;
      sel[34]=12.21;
      sel[35]=11.93;
      sel[36]=11.77;
      sel[37]=12.16;
      sel[38]=11.74;
      sel[39]=10.98;
      sel[40]=11.43;
      sel[41]=11.18;
      sel[42]=11.03;
      sel[43]=10.62;
      sel[44]=10.66;


      for (il=0;il<(unsigned long)((high1-low1)/bin1);il++) {
	for (kl=0;kl<(unsigned long)((high2-low2)/bin2);kl++) {
     for (jl=0;jl<45;jl++) if (fabs(sel[jl]-xx[kl])<mode->selectedchi) 
       check[il*nwbins+kl]=1; 
     }
}
} else {
  for (il=0;il<(unsigned long)((high1-low1)/bin1);il++) {
    for (jl=0;jl<(unsigned long)((high2-low2)/bin2);jl++) {  
    check[il*nwbins+jl]=1;
    }}
}
      


mode->dof=0.;
mode->chi=0.;
for (il=0;il<(unsigned long)((high1-low1)/bin1);il++) {
for (jl=0;jl<(unsigned long)((high2-low2)/bin2);jl++) {


 
  if (check[il*nwbins+jl]==1) {
    if (hist[il*nwbins+jl]>0) {
      mode->chi=mode->chi+
      (hist[il*nwbins+jl]-hista[il*nwbins+jl]/mode->overfactor)*(hist[il*nwbins+jl]-hista[il*nwbins+jl]/mode->overfactor)/
      ((hist[il*nwbins+jl]+hista[il*nwbins+jl])/mode->overfactor);
     mode->dof=mode->dof+1.;
    }
  } else {
    if (hist[il*nwbins+jl]>0) {
      mode->chi=mode->chi+
      (hist[il*nwbins+jl]-hista[il*nwbins+jl]/mode->overfactor)*(hist[il*nwbins+jl]-hista[il*nwbins+jl]/mode->overfactor)/
      ((hist[il*nwbins+jl]+hista[il*nwbins+jl])/mode->overfactor)*mode->selectedweight;
     mode->dof=mode->dof+1.0*mode->selectedweight;
    }
  }

}
}
      
free(xx);
free(hist);
free(hista);
free(sel);
free(check);

      
  }
   }

     if (*nplot==0) { 
     fprintf(stderr,"CHI2:%f DOF:%d CHI2/DOF:%f\n",mode->chi,(int)mode->dof,mode->chi/mode->dof); 
     } 


}



