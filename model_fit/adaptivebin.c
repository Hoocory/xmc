#include <stdio.h>
#include <string.h>
#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include "adaptivebin.h"

void makebins(float *fx, float *fy, float *fE, unsigned long nphotons,
			    struct bin_struct *bintree, 
	      int currnum, int countmin, long *number, float *rx, float *ry, float *rE)
{
  long nphot;
  int nphx1, nphx2, nphy1, nphy2, nphE1, nphE2;
  int cutx, cuty, cutE, cutA;
  unsigned long i=0;
  float szx,szy,szE;
  float xc,yc,Ec,xw,yw,Ew;
  float *tx, *ty, *tE;
  struct bin_struct *currbin;
  int tempi;
  tx=(float*)calloc(nphotons,sizeof(float));
  ty=(float*)calloc(nphotons,sizeof(float));
  tE=(float*)calloc(nphotons,sizeof(float));  

  currbin=bintree+currnum;
  (*currbin).num=-1; //set later
  (*currbin).cut=0;
  nphot=0; nphx1=0; nphx2=0; nphy1=0; nphy2=0; nphE1=0; nphE2=0;
  cutx=0; cuty=0; cutE=0; cutA=0;
  
  for (i=0; i<nphotons; i++) {
    //printf("FX  %f  XC %f  XW %f \n",*(fx+i),(*currbin).xc,(*currbin).xw);
    //printf("FY  %f  YC %f  YW %f \n",*(fy+i),(*currbin).yc,(*currbin).yw);
    //printf("TESTING x y z  %f %f %f \n", *(fx+i), *(fy+i), *(fE+i));
    if (*(fx+i)<=(*currbin).xc+(*currbin).xw/2. && *(fx+i)>(*currbin).xc-(*currbin).xw/2. && 
	*(fy+i)<=(*currbin).yc+(*currbin).yw/2. && *(fy+i)>(*currbin).yc-(*currbin).yw/2. &&
	*(fE+i)<=(*currbin).Ec+(*currbin).Ew/2. && *(fE+i)>(*currbin).Ec-(*currbin).Ew/2.) {
      *(tx+nphot)=*(fx+i); 
      *(ty+nphot)=*(fy+i); 
      *(tE+nphot)=*(fE+i);
      nphot++;
      
      // BIN FOR X
      if (*(fx+i)<=(*currbin).xc+(*currbin).xw/2. && *(fx+i)>(*currbin).xc) {
	nphx1++;
      } else {
	nphx2++;
      }
      // BIN FOR Y
      if (*(fy+i)<=(*currbin).yc+(*currbin).yw/2. && *(fy+i)>(*currbin).yc) {
	nphy1++;
      } else {
	nphy2++;
      }
      // BIN FOR E
      if (*(fE+i)<=(*currbin).Ec+(*currbin).Ew/2. && *(fE+i)>(*currbin).Ec) {
	nphE1++;
      } else {
	nphE2++;
      }
    }
  }
  szx=(*currbin).xw/(*bintree).xw * (1+(float)rand()/RAND_MAX/50.) * (*rx);
  szy=(*currbin).yw/(*bintree).yw * (1+(float)rand()/RAND_MAX/50.) * (*ry);
  szE=(*currbin).Ew/(*bintree).Ew * (1+(float)rand()/RAND_MAX/50.) * (*rE);
  // ALL > countmin
  
  //if (nphx1>countmin && nphx2>countmin && nphy1>countmin && nphy2>countmin &&
  //    nphE1>countmin && nphE2>countmin) {
  if (nphot>countmin) {
    // CUT X/Y/E
    if (szx > szy && szx > szE) {
      cutx=1;
    } else if (szy > szx && szy > szE) {
      cuty=1;
    } else if (szE > szx && szE > szy) {
      cutE=1;
    }
    // CUT X/Y
    //} else if (nphx1>countmin && nphx2>countmin && nphy1>countmin && nphy2>countmin) {
    //if (szx > szy) {
    //  cutx=1;
    //} else if (szy > szx) {
    //  cuty=1;
    //}
    // CUT X/E
    //} else if (nphx1>countmin && nphx2>countmin && nphE1>countmin && nphE2>countmin) {
    //if (szx > szE) {
    //  cutx=1;
    //} else if (szE > szx) {
    //  cutE=1;
    //}
    // CUT Y/E
    //} else if (nphy1>countmin && nphy2>countmin && nphE1>countmin && nphE2>countmin) {
    //if (szy > szE) {
    //  cuty=1;
    //} else if (szE > szy) {
    //  cutE=1;
    //}
    //} else if (nphx1>countmin && nphx2>countmin) {
    // CUT X
    //cutx=1;
    //} else if (nphy1>countmin && nphy2>countmin) {
    // CUT X
    //cuty=1;
    //} else if (nphE1>countmin && nphE2>countmin) {
    // CUT X
    //cutE=1;
  }
  
  // MAKE CUT
  //printf(" %i %i %i %i %i %i %i \n",nphx1,nphx2,nphy1,nphy2,nphE1,nphE2,nphot);
  //printf("%i %i %i \n",(int)((*bintree).xw/(*currbin).xw),(int)((*bintree).yw/(*currbin).yw),(int)((*bintree).Ew/(*currbin).Ew));
  //printf("%i %i %i \n",cutx,cuty,cutE);
  //printf("xw %f  yw %f  Ew %f \n",(*currbin).xc,(*currbin).yc,(*currbin).Ec);
  //printf(" %i \n", nphot);
  if (cutx==1 || cuty==1 || cutE==1) {
    struct bin_struct newbin1, newbin2;
    if (cutx==1) {
      (*currbin).cut=1;
      xc=(*currbin).xc+(*currbin).xw/4.;
      newbin1.xc=xc;
      newbin1.yc=(*currbin).yc;
      newbin1.Ec=(*currbin).Ec;
      newbin1.xw=(*currbin).xw/2.;
      newbin1.yw=(*currbin).yw;
      newbin1.Ew=(*currbin).Ew;
      xc=(*currbin).xc-(*currbin).xw/4.;
      newbin2.xc=xc;
      newbin2.yc=(*currbin).yc;
      newbin2.Ec=(*currbin).Ec;
      newbin2.xw=(*currbin).xw/2.;
      newbin2.yw=(*currbin).yw;
      newbin2.Ew=(*currbin).Ew;
   } else if (cuty==1) {
      (*currbin).cut=2;
      xc=(*currbin).xc;
      newbin1.xc=xc;
      newbin1.yc=(*currbin).yc+(*currbin).yw/4;
      newbin1.Ec=(*currbin).Ec;
      newbin1.xw=(*currbin).xw;
      newbin1.yw=(*currbin).yw/2.;
      newbin1.Ew=(*currbin).Ew;
      xc=(*currbin).xc;
      newbin2.xc=xc;
      newbin2.yc=(*currbin).yc-(*currbin).yw/4;
      newbin2.Ec=(*currbin).Ec;
      newbin2.xw=(*currbin).xw;
      newbin2.yw=(*currbin).yw/2.;
      newbin2.Ew=(*currbin).Ew;
   } else if (cutE==1) {
      (*currbin).cut=3;
      xc=(*currbin).xc;
      newbin1.xc=xc;
      newbin1.yc=(*currbin).yc;
      newbin1.Ec=(*currbin).Ec+(*currbin).Ew/4;
      newbin1.xw=(*currbin).xw;
      newbin1.yw=(*currbin).yw;
      newbin1.Ew=(*currbin).Ew/2.;
      xc=(*currbin).xc;
      newbin2.xc=xc;
      newbin2.yc=(*currbin).yc;
      newbin2.Ec=(*currbin).Ec-(*currbin).Ew/4;
      newbin2.xw=(*currbin).xw;
      newbin2.yw=(*currbin).yw;
      newbin2.Ew=(*currbin).Ew/2.;
   }
    newbin1.nphot=0;newbin2.nphot=0;
    (*currbin).child1=bintree+*number+1;
    (*currbin).child2=bintree+*number+2;
    
    *(bintree+*number+1)=newbin1;
    *(bintree+*number+2)=newbin2;
    
    tempi=*number;
    *number+=2;
    makebins(tx,ty,tE,nphot,bintree,tempi+1,countmin,number,rx,ry,rE);
    makebins(tx,ty,tE,nphot,bintree,tempi+2,countmin,number,rx,ry,rE);
    free(tx);
    free(ty);
    free(tE);
  }
  //printf("END OF LINE %i \n",*number);
}


int findbin(float x, float y, float E, struct bin_struct *bintree){
  int binn=-1;
  struct bin_struct bin,bin1,bin2;
  bin=*bintree;
  //printf("CUT %i ",bin.cut); 
  if (bin.cut==0) {binn=bin.num;}
    //(*bintree).nphot++;}
  if (bin.cut==1) {
    if (x>bin.xc) {binn=findbin(x,y,E,bin.child1);}
    else {binn=findbin(x,y,E,bin.child2);}
  } else if (bin.cut==2) {
    if (y>bin.yc) {binn=findbin(x,y,E,bin.child1);}
    else {binn=findbin(x,y,E,bin.child2);}
  } else if (bin.cut==3) {
    if (E>bin.Ec) {binn=findbin(x,y,E,bin.child1);}
    else {binn=findbin(x,y,E,bin.child2);}
  }
  //printf("BIN %i ",binn);
  return binn;
}

int findbin2(float x, float y, float E, struct bin_struct *bintree){
  int binn=-1;
  float arcsec=3.141592/(60*60*180);
  //printf("X:%f  Y:%f  E:%f  \n", x, y, E);
  struct bin_struct bin,bin1,bin2;
  bin=*bintree;
  //printf("X1:%f Y1:%f E1:%f \n",bin.xc,bin.yc,bin.Ec);
  //printf("CUT %i \n",bin.cut); 
  if (bin.cut==0) {
    binn=bin.num;
    printf("BIN %i \n",binn);
    printf("XC:%f YC:%f EC:%f \n",bin.xc/arcsec,bin.yc/arcsec,bin.Ec);
    printf("XW:%f YW:%f EW:%f \n",bin.xw/arcsec,bin.yw/arcsec,bin.Ew);
  }
    //(*bintree).nphot++;}
  if (bin.cut==1) {
    if (x>bin.xc) {binn=findbin2(x,y,E,bin.child1);}
    else {binn=findbin2(x,y,E,bin.child2);}
  } else if (bin.cut==2) {
    if (y>bin.yc) {binn=findbin2(x,y,E,bin.child1);}
    else {binn=findbin2(x,y,E,bin.child2);}
  } else if (bin.cut==3) {
    if (E>bin.Ec) {binn=findbin2(x,y,E,bin.child1);}
    else {binn=findbin2(x,y,E,bin.child2);}
  }


  return binn;
}

int countbins(struct bin_struct *currbin, int *number){
  if ((*currbin).cut==0) {
    (*currbin).num=(*number);
    (*number)++;
  } else {
    struct bin_struct *temp1=(*currbin).child1;
    struct bin_struct *temp2=(*currbin).child2;
    countbins(temp1, number);
    countbins(temp2, number);
  }
}
