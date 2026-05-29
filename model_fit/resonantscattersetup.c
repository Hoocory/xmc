#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include "model_fit.h"

void resonantscattersetup (model_struct *mo) {

 int tempa,tempi;
 float tempab[41];
 int cc; int d,i;
 char tempstring[4096];
 char line[4096];
 FILE *fileptr; 
 
 mo->abund.fractionalabundance=(float*)malloc(NUMELEMENTS*NUMELEMENTS*NUMTS*sizeof(float));


 
cc=0;
sprintf(tempstring,"%s/model_fit/mazzotta_etal.ioneq",getenv("XMCDIR"));
fileptr=fopen(tempstring,"r");
while(fgets(line,4096,fileptr)) {
  sscanf(line,"%d %d %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f",&tempa,&tempi,tempab,tempab+1,tempab+2,tempab+3,tempab+4,tempab+5,tempab+6,tempab+7,tempab+8,tempab+9,tempab+10,tempab+11,tempab+12,tempab+13,tempab+14,tempab+15,tempab+16,tempab+17,tempab+18,tempab+19,tempab+20,tempab+21,tempab+22,tempab+23,tempab+24,tempab+25,tempab+26,tempab+27,tempab+28,tempab+29,tempab+30,tempab+31,tempab+32,tempab+33,tempab+34,tempab+35,tempab+36,tempab+37,tempab+38,tempab+39,tempab+40);  
  for (i=0;i<41;i++) {
    *(mo->abund.fractionalabundance+tempa*NUMTS*NUMELEMENTS+NUMTS*tempi+i)=*(tempab+i);
  }
}
fclose(fileptr);
 for (i=0;i<41;i++) {
   mo->abund.temperature[i]=4+((float)i)/10.;
 }
 
sprintf(tempstring,"%s/model_fit/lines_rgsband.dat",getenv("XMCDIR"));
fileptr=fopen(tempstring,"r");
while(fgets(line,4096,fileptr)) {
  sscanf(line,"%f %f %d %d %f %f",mo->osc.wavelength+cc,mo->osc.f+cc,mo->osc.ionnumber+cc,mo->osc.atomicnumber+cc,mo->osc.abundance+cc,mo->osc.atomicweight+cc);  
cc++;
}
 fclose(fileptr);

}

