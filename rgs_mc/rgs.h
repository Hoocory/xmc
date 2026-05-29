#include <stddef.h>
#include <stdlib.h>
#include <math.h>

#define ALPHA_RGS1 (1.576191*(M_PI)/180.0)
#define ALPHA_RGS2 (1.580747*(M_PI)/180.0)

#define D_SPACING (1.0e7/645.536) 
#define DEGREE    ((M_PI)/180.0)
#define ARCMIN    ((M_PI)/(60*180.0))
#define ARCSEC    ((M_PI)/(60*60*180.0))

/* alpha to phi scale factor */
#define ALPHISCALE (6700.0/7495.0)
#define PHIALSCALE (7495.0/6700.0)

/* boresight matrices */
#define RGS1_M11    -1.00000
#define RGS1_M21    -0.000358907
#define RGS1_M31    -0.000296855
#define RGS1_M12    0.000358694
#define RGS1_M22    -1.00000
#define RGS1_M32    0.000720147
#define RGS1_M13    -0.000297113
#define RGS1_M23    0.000720040
#define RGS1_M33    1.00000
#define RGS2_M11    -1.00000
#define RGS2_M21    -0.000411836
#define RGS2_M31    -0.000346079
#define RGS2_M12    0.000412556
#define RGS2_M22    -0.999998
#define RGS2_M32    -0.00208201
#define RGS2_M13    -0.000345221
#define RGS2_M23    -0.00208215
#define RGS2_M33    0.999998

#define MAX(a,b) ((a>b)?a:b)
#define MIN(a,b) ((a<b)?a:b)

