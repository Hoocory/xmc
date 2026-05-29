#define AS2PX 1      //pixel/arcsec
#define CHIP_CORN_PIX 0.5
#define chip_scale_mm 0.023987   // mm/pixel
#define DETPX2AS 0.492000   //arcsec/pixel
#define DETPX2RAD 0.00000238528331105888   //rad/pixel
#define RAD2DETPX 419237.411  //pixel/rad
#define ACISNLINE 13

typedef struct
{
   double inv_dx, inv_dy;              /* Inverse length of sizes */
   double x,y;                         /* lower left corner */
#define EMAP_MAX_BILINEAR_DIMS  10
   unsigned int num_dims;
   double f0[EMAP_MAX_BILINEAR_DIMS];
   double f1[EMAP_MAX_BILINEAR_DIMS];
   double f2[EMAP_MAX_BILINEAR_DIMS];
   double f3[EMAP_MAX_BILINEAR_DIMS];
}
EMap_Bilinear_Interp_Type;

extern int emap_bilinear_init (EMap_Bilinear_Interp_Type *,
                              double, double,   /* lower left corner coords */
                              double, double,   /* length of sizes */
                              unsigned int,   /* num-dims */
                              double *, /* Values at LL corner */
                              double *, /* Values at LR corner */
                              double *, /* Values at UL corner */
                              double * /* Values at UR corner */);
extern int emap_bilinear_interp (EMap_Bilinear_Interp_Type *,
                                double, double,   /* coords of point */
                                double *);   /* result(s) */
