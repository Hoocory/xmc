
#include "config.h"
/* #include "marx-feat.h" */
/* #include "jdfits.h" */
/* #include "jdmath.h" */
/* #include "pfile.h" */
/* #include "marx.h" */



#define D_HEG 2000.81
#define D_MEG 4000.141

Marx_Photon_Type *pt;
double *exposure_time_ptr;
unsigned int num_collected;



/*{{{ Static Variables */

static char *Parameter_File;
static int Mirror_Module;
static int Grating_Module;
static int Detector_Module;


/* These are initialized from the marx.par file */
static double Exposure_Time = -0.0;
static char *Data_To_Write;
static char *Data_Directory;
/* See the note below where Output_Dir is initialized. */
static char *Output_Dir;
static char *Source_Name;
static double DetOffset_X;
static double DetOffset_Y;
static double DetOffset_Z;

static unsigned int Num_Rays; 
static unsigned int Num_Rays_Per_Iteration; 
static int Random_Seed = -1; 
static int Dump_To_Rayfile; 
static char *Rayfile_Name; 

/*}}}*/

/*{{{ Forward Function Declarations */

static Param_File_Type *setup_parms (int argc, char **argv);	       
static unsigned long compute_write_mask (void);
static int cp_par_file (char *, char *);
static void version (void);
static int module_init (Param_File_Type *);
static int write_fits_info (time_t, double);

static int Is_Output_Piped;
static int write_photons_to_pipe (FILE *, unsigned int, Marx_Photon_Type *, double, double);
static FILE *open_pipe (char *);
static int close_pipe (FILE *);
Marx_Source_Type *st;
Marx_Photon_Type *pt;

/*}}}*/


/* NOW I ADD THE MARX2FITS HEADERS */
static double Focal_Length = 10079.77;
