#include <math.h>
#include <stdio.h>

#define NKS 14
#define NCM 14

void kstest(n1,ra1,n2,ra2,ks,cm,sigks,sigcm,out)
unsigned long n1, n2;
unsigned long *ra1, *ra2;
float *ks,*cm;
float *sigks,*sigcm;
FILE *out; 
{
  unsigned long i,j,n;
  float temp;
  float counter,step;
  int cm_index,ks_index;

  const float ksval[NKS]={0.00,  
			 0.57, 
			 0.65, 
			 0.71,  
			 0.77,  
			 0.83,  
			 0.90,  
			 0.97,  
			 1.07,  
			 1.22,  
			 1.36,  
			 1.63,  
			 1.95,  
			 HUGE};
  const float kssig[NKS]={0.000000,
			 0.098656,
			 0.207987,
			 0.305471,
			 0.406372,
			 0.503808,
			 0.607270,
			 0.696444,
			 0.797636,
			 0.898104,
			 0.950512,
			 0.990154,
			 0.999004,
			 1.000000};
  const float cmval[NCM]={0.00000,
			 0.04601,
			 0.06222,
			 0.07860,
			 0.09696,
			 0.11888,
			 0.14663,
			 0.18433,
			 0.24124,
			 0.34730,
			 0.46136,
			 0.74346,
			 1.16786,
			 HUGE};
  const float cmsig[NCM]={ 0.000,
			  0.100,
			  0.200,
			  0.300,
			  0.400,
			  0.500,
			  0.600,
			  0.700,
			  0.800,
			  0.900,
			  0.950,
			  0.990,
			  0.999,
			  1.000};

  *ks=0;
  *cm=0;
  i=0;
  j=0;
  n=1;
  step=1/((float)999);
  counter=((float)0);
  if (out!=NULL) fprintf(out,"%lf %lf %lf\n",(float)0,(float)0,(float)0);
  while (j<n2 && i<n1) {
  if (*(ra1+i)<*(ra2+j)) {
    i++;
    temp=(((float)j)/((float)n2)-
	  ((float)i)/((float)n1));
    *cm+=temp*temp;
    if (fabs(temp)>*ks) *ks=fabs(temp);
    if (out!=NULL) {
    counter+=1/((float)n1+(float)n2);
    if (counter > step*((float)n)) {
              fprintf(out,"%lf %lf %lf\n",
				 ((float)i+(float)j)/((float)n1+(float)n2),
				 ((float)i)/((float)n1),
				 ((float)j)/((float)n2));
	      n++;
    }
    }
  }
  else if (*(ra1+i)>*(ra2+j)) {
    j++;
    temp=(((float)i)/((float)n1)-
	  ((float)j)/((float)n2));
    *cm+=temp*temp;
    if (fabs(temp)>*ks) *ks=fabs(temp);
   if (out!=NULL) {
    counter+=1/((float)n1+(float)n2);
    if (counter > step*((float)n)) {
              fprintf(out,"%lf %lf %lf\n",
				 ((float)i+(float)j)/((float)n1+(float)n2),
				 ((float)i)/((float)n1),
				 ((float)j)/((float)n2));
	      n++;
    }
   }
  }
  else {
    j++; i++;
    temp=(((float)i)/((float)n1)-
	  ((float)j)/((float)n2));
    *cm+=2*temp*temp;
    if (out!=NULL) {
    counter+=2/((float)n1+(float)n2);
    if (fabs(temp)>*ks) *ks=fabs(temp);
    if (counter > step*((float)n)) {
              fprintf(out,"%lf %lf %lf\n",
				 ((float)i+(float)j)/((float)n1+(float)n2),
				 ((float)i)/((float)n1),
				 ((float)j)/((float)n2));
	      n++;
    }
    }
  }
  }
  if (i<n1 && j>=n2) {
    while (i<n1) {
      i++;
      temp=(((float)j)/((float)n2)-
	    ((float)i)/((float)n1));
      *cm+=temp*temp;
      if (fabs(temp)>*ks) *ks=fabs(temp);
    if (out!=NULL) {
    counter+=1/((float)n1+(float)n2);
    if (fabs(temp)>*ks) *ks=fabs(temp);
    if (counter > step*((float)n)) {
              fprintf(out,"%lf %lf %lf\n",
				 ((float)i+(float)j)/((float)n1+(float)n2),
				 ((float)i)/((float)n1),
				 ((float)j)/((float)n2));
	      n++;
    }
    }
    }}
  if (i>=n1 && j<n2) {
    while (j<n2) {
      j++; 
      temp=(((float)i)/((float)n1)-
	    ((float)j)/((float)n2));
      *cm+=temp*temp;
      if (fabs(temp)>*ks) *ks=fabs(temp);
    if (out!=NULL) {
    counter+=1/((float)n1+(float)n2);
    if (fabs(temp)>*ks) *ks=fabs(temp);
    if (counter > step*((float)n)) {
              fprintf(out,"%lf %lf %lf\n",
				 ((float)i+(float)j)/((float)n1+(float)n2),
				 ((float)i)/((float)n1),
				 ((float)j)/((float)n2));
	      n++;
    }
    }
    }}

  if (out!=NULL) fprintf(out,"%lf %lf %lf\n",
		  ((float)i+(float)j)/((float)n1+(float)n2),
				 ((float)i)/((float)n1),
				 ((float)j)/((float)n2));

  *cm*=((float)n1*(float)n2)/((float)n1+(float)n2)/
    ((float)n1+(float)n2);
  *ks/=sqrt(((float)n1+(float)n2)/((float)n1*(float)n2));

  hunt(ksval-1,NKS,*ks,&ks_index);
  if (ks_index==NKS) ks_index--;
  if (ks_index) ks_index--;
  *sigks=(kssig[ks_index]*(ksval[ks_index+1]-*ks)+
         kssig[ks_index+1]*(*ks-ksval[ks_index]))/
         (ksval[ks_index+1]-ksval[ks_index]);
  hunt(cmval-1,NCM,*cm,&cm_index);
  if (cm_index==NCM) cm_index--;
  if (cm_index) cm_index--;
  *sigcm=(cmsig[cm_index]*(cmval[cm_index+1]-*cm)+
         cmsig[cm_index+1]*(*cm-cmval[cm_index]))/
         (cmval[cm_index+1]-cmval[cm_index]);

  if (out!=NULL) {
    fprintf(out,"%lf %lf %lf\n",*ks,*cm,*sigks);
    fprintf(out,"%lf %lf %lf\n",*sigcm,(float)n1,(float)n2);
  }
}


