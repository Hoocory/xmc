#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <sys/time.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <errno.h>
#include <limits.h>
#include "fitsio.h"
#include "fitsio2.h"
#include "../rgs_mc/rgs_mc.h"
#include "chandra.h"

init_montecarlo_chandra(mc) 
     mc_struct *mc;
{
  struct timeval tp;
  struct timezone tzp;
  time_t clock;
  int seed;

  /*Seed Random Number */
  gettimeofday(&tp,&tzp);
  seed=-1*(long)tp.tv_usec;
  srandom(seed);
    srand(seed); 
  read_response_chandra(mc);
  return;
}



static void message_copyright (FILE *fp)
{
   if (Marx_Verbose == 0)
     return;
   
   fprintf (fp, "MARX version %s, Copyright (C) 2002 Massachusetts Institute of Technology\n\n",
	    MARX_VERSION_STRING);
}

     
static void usage (void) /*{{{*/
{
   message_copyright (stderr);

   pf_usage ("marx.par", 0);

   fprintf (stderr, "\
marx usage forms:\n\
   marx [parameters]\n\
   marx --dump file...\n\
   marx --raydump file\n\
   marx --version\n\
   marx --help\n\
");
   
   exit (1);
}

/*}}}*/

static int Needs_Cp_Par_File = 0;
static int open_output_dir (Param_File_Type *pf)
{
   (void) pf;
   
   Needs_Cp_Par_File = 1;
   return 0;
}

static int write_to_output_dir (Marx_Photon_Type *pt, unsigned int num_collected,
				int open_mode, unsigned long write_mask, double tstart, double duration)
{
   (void) num_collected;
   (void) duration;

   marx_message ("\nWriting output to directory '%s' ...",
		 Output_Dir);

   return marx_write_photons (pt,
			      write_mask,
			      Output_Dir,
			      open_mode,
			      tstart);
}

static int close_output_dir (double tstart, double total_time)
{
   return write_fits_info (tstart, total_time);
}


static int open_rayfile (Param_File_Type *p)
{
   return open_output_dir (p);
}

static int write_to_rayfile (Marx_Photon_Type *pt, unsigned int num_collected, int open_mode, unsigned long write_mask, double tstart, double duration)
{
   (void) num_collected;
   (void) write_mask;
   (void) duration;

   marx_message ("\nDumping to RayFile %s...", Rayfile_Name);

   if (-1 == marx_dump_to_rayfile (Rayfile_Name, open_mode, pt, tstart))
     {
	marx_error ("Error writing to rayfile.");
	return -1;
     }
   return 0;
}

static int close_rayfile (double tstart, double total_time)
{
   return close_output_dir (tstart, total_time);
}


static FILE *Pipe_Fp;
static int open_output_pipe (Param_File_Type *p)
{
   (void) p;
   if (NULL == (Pipe_Fp = open_pipe (Output_Dir)))
     return -1;
   
   return 0;
}

static int write_to_pipe (Marx_Photon_Type *pt, unsigned int num_collected, int open_mode, unsigned long write_mask, double tstart, double duration)
{
   (void) open_mode;
   (void) write_mask;

   marx_message ("\nWriting %u photons to pipe...", num_collected);
   if (-1 == write_photons_to_pipe (Pipe_Fp, num_collected, pt, tstart, duration))
     {
	marx_error ("Writing to pipe failed");
	return -1;
     }
   return 0;
}

static int close_output_pipe (double tstart, double total_time)
{
   int status = close_pipe (Pipe_Fp);
   (void) tstart;
   (void) total_time;
   Pipe_Fp = NULL;
   return status;
}

static int process_photons (Marx_Photon_Type *pt)
{
   if (-1 == marx_mirror_reflect (pt, 1))
     {
	marx_error ("Error during reflection from mirror");
	return -1;
     }
   
   if (-1 == marx_grating_diffract (pt, 1))
     {
	marx_error ("Unable to diffract photons.");
	return -1;
     }
   
   if (-1 == marx_detect (pt, 1))
     {
	marx_error ("Error during detection.");
	return -1;
     }
   return 0;
}

/*}}}*/

static int module_init (Param_File_Type *p) /*{{{*/
{
   Mirror_Module = marx_mirror_init (p);
   if (Mirror_Module == -1)
     return -1;
   
   Grating_Module = marx_grating_init (p);
   if (Grating_Module == -1)
     return -1;
   
   Detector_Module = marx_detector_init (p);
   if (Detector_Module == -1)
     return -1;
   
   return 0;
}

/*}}}*/

   
/*}}}*/

/*{{{ Version/Feature information */

static void print_feature (char *name, int has)
{
   fprintf (stderr, "%20s : %s\n", name, (has ? "yes" : "no"));
}

static void version (void) /*{{{*/
{     
   message_copyright (stderr);
#if 0
   fprintf (stderr, "MARX version: %s\n", MARX_VERSION_STRING);
#endif
   fprintf (stderr, "JDMATH library version: %d.%02d\n",
	    (JDMATH_VERSION / 100), (JDMATH_VERSION % 100));
   fprintf (stderr, "PFILE library version: %d.%02d\n",
	    (PFILE_VERSION / 100), (PFILE_VERSION % 100));
   fprintf (stderr, "JDFITS library version: %d.%02d\n",
	    (JDFITS_VERSION / 100), (JDFITS_VERSION % 100));

   fprintf (stderr, "\n");

   fprintf (stderr, "Supported Sources: %s\n", Marx_Supported_Sources);
   fprintf (stderr, "Supported Detectors: %s\n", Marx_Supported_Detectors);
   
   fprintf (stderr, "\nOther Features:\n");
   
   print_feature ("HRMA Pitch/Yaw", MARX_HAS_HRMA_PITCH_YAW);
   print_feature ("Wfold Scattering", MARX_HAS_WFOLD);
   print_feature ("Drake Flat", MARX_HAS_DRAKE_FLAT);
   print_feature ("Dynamic Linking", MARX_HAS_DYNAMIC_LINKING);
   print_feature ("ACIS Streak", MARX_HAS_ACIS_STREAK);
   print_feature ("ACIS FEF Support", MARX_HAS_ACIS_FEF);
   print_feature ("Dither Support", MARX_HAS_DITHER);
   exit (0);
}

/*}}}*/

/*}}}*/

static int cp_par_file (char *file, char *dir) /*{{{*/
{
   char *ofile = NULL;
   FILE *fpin = NULL, *fpout = NULL;
   char buf[1024];
   unsigned int readlen;
   char *name;
   struct stat in_stat, out_stat;

#if 1	
   /* use marx.par no matter what original file is */
   name = "marx.par";
#else
   name = file + strlen (file);
   while ((name >= file) && (*name != '/'))
     name--;
   name++;
#endif

   if (NULL == (ofile = marx_dircat (dir, name)))
     {
	return -1;
     }
   
   if ((0 == strcmp (file, ofile))
       || ((0 == stat (file, &in_stat))
	   && (0 == stat (ofile, &out_stat))
	   && (in_stat.st_dev == out_stat.st_dev)
	   && (in_stat.st_ino == out_stat.st_ino)))
     {
	marx_error ("Cannot copy a file onto itself");
	marx_error ("Don't shoot yourself in the foot, choose a different OutputDir name");
	goto return_error;
     }
   
   if (NULL == (fpin = fopen (file, "rb")))
     {
	pf_error ("Unable to open file %s for reading.", file);
	goto return_error;
     }

   if (NULL == (fpout = fopen (ofile, "wb")))
     {
	marx_error ("Unable to open %s for writing.", ofile);
	goto return_error;
     }
   
   if (EOF == fprintf (fpout, "#@#MARX VERSION: %s\n", marx_make_version_string ()))
     goto write_error;
       
   do
     {
	readlen = fread (buf, 1, sizeof(buf), fpin);
	if (readlen)
	  {
	     if (readlen != fwrite (buf, 1, readlen, fpout))
	       goto write_error;
	  }
     }
   while (readlen == sizeof (buf));
   
   if (EOF == fclose (fpout))
     {
	fpout = NULL;
	goto write_error;
     }
   marx_free (ofile);
   fclose (fpin);
   return 0;
   
   /* Get here only if error occurs. */
   write_error:
   
   marx_error ("Write to %s failed.", ofile);

   return_error:
   if (ofile != NULL) marx_free (ofile);
   if (fpout != NULL) fclose (fpout);
   if (fpin != NULL) fclose (fpin);
   return -1;
}

/*}}}*/

static Param_Table_Type Control_Parm_Table [] = /*{{{*/
{
     {"NumRays",	PF_INTEGER_TYPE, 	&Num_Rays},
     {"dNumRays",	PF_INTEGER_TYPE, 	&Num_Rays_Per_Iteration},
     {"OutputDir",	PF_FILE_TYPE,	 	&Output_Dir},
     {"OutputVectors",	PF_STRING_TYPE,	 	&Data_To_Write},
     {"RandomSeed",	PF_INTEGER_TYPE,	&Random_Seed},
     {"DataDirectory",	PF_STRING_TYPE,		&Data_Directory},
     {"DumpToRayFile",	PF_BOOLEAN_TYPE,	&Dump_To_Rayfile},
     {"RayFile",	PF_STRING_TYPE,		&Rayfile_Name},
     {"SourceType",	PF_STRING_TYPE,		&Source_Name},
     {"ExposureTime",	PF_REAL_TYPE,		&Exposure_Time},
     {"Verbose",	PF_BOOLEAN_TYPE,	&Marx_Verbose},
     {"FocalLength",	PF_REAL_TYPE,		&Marx_Focal_Length},
     {"DetOffsetX",	PF_DOUBLE_TYPE,		&DetOffset_X},
     {"DetOffsetY",	PF_DOUBLE_TYPE,		&DetOffset_Y},
     {"DetOffsetZ",	PF_DOUBLE_TYPE,		&DetOffset_Z},

   
     {NULL, 0, NULL}
};

/*}}}*/

static Param_File_Type *setup_parms (int argc, char **argv) /*{{{*/
{
   Param_File_Type *p;
   
   if (NULL == (p = pf_parse_cmd_line ("marx.par", NULL, argc, argv)))
     {
	fprintf (stderr, "marx: Error opening parameter file.\n");
	return NULL;
     }

   if (NULL == (Parameter_File = pf_get_output_filename (p)))
     {
	fprintf (stderr, "marx: Cannot get output parameter file name.\n");
	pf_close_parameter_file (p);
	return NULL;
     }
   
   if (-1 == pf_get_parameters (p, Control_Parm_Table))
     {
	pf_error ("marx: error getting parameters.");
	exit (1);
     }
   
   if (Exposure_Time <= 0.0)
     {
	if (Num_Rays_Per_Iteration > Num_Rays)
	  Num_Rays_Per_Iteration = Num_Rays;
     }
   
  if (Random_Seed == -1)
     JDMsrandom((unsigned long) time (NULL));
   else
     JDMsrandom ((unsigned long) Random_Seed);

   if (-1 == marx_set_data_directory (Data_Directory))
     exit (1);
   
   if ((Output_Dir != NULL)
       && (Output_Dir[0] == '$')
       && (Output_Dir[1] != 0))
       
     {
	char *od = getenv (Output_Dir + 1);
	if (od == NULL)
	  {
	     fprintf (stderr, "Environment variable %s does not exist.  Check your OutputDir parameter.\n",
		      Output_Dir + 1);
	     exit (1);
	  }
	marx_free (Output_Dir);
	
	/* Note: if Output_Dir if freed elsewhere, then we will need to
	 * malloc this.
	 */
	Output_Dir = od;
     }
   
   if ((Output_Dir == NULL)
       || (*Output_Dir == 0))
     {
	fprintf (stderr, "OutputDir not specified.\n");
	exit (1);
     }
   
 
   if (Output_Dir[0] == '|')
     {
	Output_Dir++;
	Is_Output_Piped = 1;
	return p;
     }

   if ((-1 == mkdir (Output_Dir, 0777))
       && (errno != EEXIST))
     {
	fprintf (stderr, "Error creating directory %s\n", Output_Dir);
	exit (1);
     }
   return p;
}

/*}}}*/

static unsigned long compute_write_mask (void) /*{{{*/
{
   char *v, ch;
   unsigned long mask;
   
   v = Data_To_Write;
   mask = 0;
   
   mask |= MARX_U_PIXEL_OK|MARX_V_PIXEL_OK;
   while ((ch = *v++) != 0)
     {
	switch (ch)
	  {
	   case 'E':
	     mask |= MARX_ENERGY_OK;
	     break;
	   case 'T':
	     mask |= MARX_TIME_OK;
	     break;
	   case 'X':
	     mask |= MARX_X1_VECTOR_OK;
	     break;
	   case 'Y':
	     mask |= MARX_X2_VECTOR_OK;
	     break;
	   case 'Z':
	     mask |= MARX_X3_VECTOR_OK;
	     break;
	   case '1':
	     mask |= MARX_P1_VECTOR_OK;
	     break;
	   case '2':
	     mask |= MARX_P2_VECTOR_OK;
	     break;
	   case '3':
	     mask |= MARX_P3_VECTOR_OK;
	     break;
	   case 'P':
	     mask |= MARX_PULSEHEIGHT_OK;
	     break;
	   case 'x':
	     mask |= MARX_Y_PIXEL_OK;
	     break;
	   case 'y':
	     mask |= MARX_Z_PIXEL_OK;
	     break;
	   case 'M':
	     mask |= MARX_MIRROR_SHELL_OK;
	     break;
	   case 'O':
	     mask |= MARX_ORDER_OK;
	     break;
	   case 'a':
	     mask |= MARX_SUPPORT_ORDER1_OK;
	     break;
	   case 'b':
	     mask |= MARX_SUPPORT_ORDER2_OK;
	     break;
	   case 'c':
	     mask |= MARX_SUPPORT_ORDER3_OK;
	     break;
	   case 'd':
	     mask |= MARX_SUPPORT_ORDER4_OK;
	     break;
	   case 'D':
	     mask |= MARX_CCD_NUM_OK;
	     break;
	   case 'S':
	     mask |= MARX_SKY_RA_OK|MARX_SKY_DEC_OK;
	     break;
	     
	   case 'r':
	     mask |= MARX_HRC_REGION_OK;
	     break;

	   case 'B':
	     mask |= MARX_PI_OK;
	     break;

	   default:
	     marx_error ("Output vector '%c' not understood.", ch);
	     exit (1);
	  }
     }
   
   return mask;
}

/*}}}*/

#if 0
static time_t marx_timegm (struct tm *tms)
{
#ifdef HAVE_TIMEGM
   return timegm (tms);
#else
   /* This is a hack.  It should be fixed. */
   return mktime (tms);
#endif
}
#endif

static double normalize_angle (double theta)
{
   theta = fmod (theta, 360.0);
   if (theta < 0.0)
     theta += 360.0;
   return theta;
}

static int write_obs_par (time_t tstart, double total_time)
{
   char *obs_file;
   char *file;
   char *obsdir_file;
   Param_File_Type *pf;
   double ra_nom, dec_nom, roll_nom;
   double ra_pnt, dec_pnt, roll_pnt;
   char *detector, *grating;
   char *observer;
   struct tm *tms;
   time_t tstop;
   char date_obs[32];
   char date_end[32];
   double mjdref = 50814.0;
   double sim_x, sim_y, sim_z;
   Marx_Detector_Type *d;
   char *datamode;
   int with_grating;

   observer = getenv ("USER");
   if (observer == NULL)
     observer = getenv ("LOGNAME");
   if (observer == NULL)
     observer = "DR AXAF";


   switch (Grating_Module)
     {
      case MARX_GRATING_LETG:
	grating = "LETG";
	with_grating = 1;
	break;

      case MARX_GRATING_HETG:
	grating = "HETG";
	with_grating = 1;
	break;

      default:
	grating = "NONE";
	with_grating = 0;
	break;
     }
   
   
   switch (Detector_Module)
     {
      case MARX_DETECTOR_HRC_I:
	obsdir_file = "obs/hrc_i_obs.par";
	detector = "HRC-I";
	datamode = "IMAGING";
	if (with_grating) datamode = "SPECTROSCOPIC";
	d = marx_get_detector_info (detector);
	break;
	
      case MARX_DETECTOR_HRC_S:
	obsdir_file = "obs/hrc_s_obs.par";
	detector = "HRC-S";
	datamode = "IMAGING";
	if (with_grating) datamode = "SPECTROSCOPIC";
	d = marx_get_detector_info (detector);
	break;

      case MARX_DETECTOR_ACIS_I:
	obsdir_file = "obs/acis_i_obs.par";
	detector = "ACIS-I";
	datamode = "FAINT";
	d = marx_get_detector_info (detector);
	break;

      case MARX_DETECTOR_ACIS_S:
	obsdir_file = "obs/acis_s_obs.par";
	detector = "ACIS-S";
	datamode = "FAINT";
	d = marx_get_detector_info (detector);
	break;
	
      default:
	obsdir_file = "obs/generic_obs.par";
	detector = "NONE";
	datamode = "IMAGING";
	d = NULL;
	break;
     }

   if (d != NULL)
     {
	sim_x = DetOffset_X + d->stf_stt_offset.x;
	sim_y = DetOffset_Y + d->stf_stt_offset.y;
	sim_z = DetOffset_Z + d->stf_stt_offset.z;
     }
   else
     {
	sim_x = DetOffset_X;
	sim_y = DetOffset_Y;
	sim_z = DetOffset_Z;
     }

   if (NULL == (obs_file = marx_dircat (Output_Dir, "obs.par")))
     return -1;
   
   if (NULL == (file = marx_make_data_file_name (obsdir_file)))
     {
	marx_free (obs_file);
	return -1;
     }
   
   if (NULL == (pf = pf_open_parameter_file (file, "r")))
     {
	marx_free (obs_file);
	marx_free (file);
	return -1;
     }
   marx_free (file);
   
   if (-1 == pf_set_output_filename (pf, obs_file))
     {
	marx_free (obs_file);
	pf_close_parameter_file (pf);
	return -1;
     }
   marx_free (obs_file);

   (void) marx_get_nominal_pointing (&ra_nom, &dec_nom, &roll_nom);
   /* Convert to evil degrees */
   ra_nom *= 180.0/PI;
   ra_nom = normalize_angle (ra_nom);
   dec_nom *= 180.0/PI;
   roll_nom *= 180.0/PI;
   roll_nom = normalize_angle (roll_nom);
   (void) marx_get_pointing (&ra_pnt, &dec_pnt, &roll_pnt);
   /* Convert to evil degrees */
   ra_pnt *= 180.0/PI;
   ra_pnt = normalize_angle (ra_pnt);
   dec_pnt *= 180.0/PI;
   roll_pnt *= 180.0/PI;
   roll_pnt = normalize_angle (roll_pnt);

   tms = gmtime (&tstart);
   sprintf (date_obs, "%4d-%02d-%02dT%02d:%02d:%02d",
	    1900 + tms->tm_year, tms->tm_mon + 1, tms->tm_mday,
	    tms->tm_hour, tms->tm_min, tms->tm_sec);
   tstop = tstart + (unsigned long) total_time;

   tms = gmtime (&tstop);
   sprintf (date_end, "%4d-%02d-%02dT%02d:%02d:%02d",
	    1900 + tms->tm_year, tms->tm_mon + 1, tms->tm_mday,
	    tms->tm_hour, tms->tm_min, tms->tm_sec);   
   
   if ((-1 == pf_learn_double (pf, "ra_nom", ra_nom))
       || (-1 == pf_learn_double (pf, "roll_nom", roll_nom))
       || (-1 == pf_learn_double (pf, "dec_nom", dec_nom))
       || (-1 == pf_learn_double (pf, "ra_pnt", ra_pnt))
       || (-1 == pf_learn_double (pf, "roll_pnt", roll_pnt))
       || (-1 == pf_learn_double (pf, "dec_pnt", dec_pnt))
       || (-1 == pf_learn_double (pf, "foc_len", Marx_Focal_Length))
       || (-1 == pf_learn_string (pf, "datamode", datamode))
       || (-1 == pf_learn_string (pf, "detnam", detector))
       || (-1 == pf_learn_string (pf, "grating", grating))
       || (-1 == pf_learn_string (pf, "object", Source_Name))
       || (-1 == pf_learn_string (pf, "title", Source_Name))
       || (-1 == pf_learn_string (pf, "observer", observer))
       || (-1 == pf_learn_string (pf, "date-obs", date_obs))
       || (-1 == pf_learn_string (pf, "date-end", date_end))
       || (-1 == pf_learn_double (pf, "mjdref", mjdref))
       || (-1 == pf_learn_double (pf, "tstart",(double)tstart - mjdref))
       || (-1 == pf_learn_double (pf, "tstop", (double)tstart + total_time - mjdref))
       
       || (-1 == pf_learn_double (pf, "sim_x", sim_x))
       || (-1 == pf_learn_double (pf, "sim_y", sim_y))
       || (-1 == pf_learn_double (pf, "sim_z", sim_z))
       || (-1 == pf_learn_double (pf, "defocus", DetOffset_X))

       /* Marx specific additions */
       || (-1 == pf_learn_double (pf, "MJD-OBS", jdfits_time_t_to_mjd (tstart)))
       || (-1 == pf_learn_double (pf, "LIVETIME", total_time))
       || (-1 == pf_learn_double (pf, "ONTIME", total_time))
       || (-1 == pf_learn_double (pf, "EXPOSURE", total_time))
       || (-1 == pf_learn_double (pf, "TELAPSE", total_time)))
       {
	  pf_close_parameter_file (pf);
	  return -1;
       }
   
   if (-1 == pf_close_parameter_file (pf))
     return -1;
   
   return 0;
}

static int write_fits_info (time_t tstart, double total_time)
{
   if (-1 == write_obs_par (tstart, total_time))
     return -1;

   return 0;
}

   
/* Pipe routines */


static FILE *open_pipe (char *cmd)
{
   FILE *fp;
   
   /* fp = popen (cmd, "wb"); */
   fp = popen (cmd, "w");
   if (fp == NULL)
     {
	marx_error ("Error opening pipe to %s", cmd);
	return NULL;
     }
   return fp;
}

static int close_pipe (FILE *fp)
{
   if (EOF == pclose (fp))
     {
	marx_error ("Error closing pipe");
	return -1;
     }
   return 0;
}

static int write_photons_to_pipe (FILE *fp, unsigned int num_input,
				  Marx_Photon_Type *pt,
				  double tstart, double duration)
{
   Marx_Photon_Attr_Type *at;
   unsigned int num_sorted;

   marx_prune_photons (pt);
   num_sorted = pt->num_sorted;
   /* 
    * Do not try this optimization since num_input and total_time may
    * be used even when num_sorted is 0
    * if (num_sorted == 0)
    *   return 0;
    */
   if (0 == fwrite ((char *) &num_sorted, sizeof (unsigned int), 1, fp))
     goto write_error;
   
   if (0 == fwrite ((char *) &num_input, sizeof (unsigned int), 1, fp))
     goto write_error;

   if (0 == fwrite ((char *) &tstart, sizeof (double), 1, fp))
     goto write_error;

   if (0 == fwrite ((char *) &duration, sizeof (double), 1, fp))
     goto write_error;

   at = pt->attributes;
   
   while (num_sorted)
     {
	if (0 == (at->flags & BAD_PHOTON_MASK))
	  {
	     if (1 != fwrite ((char *) at, sizeof (Marx_Photon_Attr_Type), 1, fp))
	       goto write_error;
	     num_sorted--;
	  }

	at++;
     }
   
   if (EOF == fflush (fp))
     goto write_error;

   return 0;
   
   write_error:
   marx_error ("Error writing to pipe");
   return -1;
}

read_response_chandra(mc)
     mc_struct *mc;
{
     time_t tstart;
  Param_File_Type *paa;
  Marx_Photon_Attr_Type *at;
  unsigned long write_mask;
 int i;
   unsigned long nevents;
Marx_Chip_To_MNC_Type *chip2mnc;
 int num;
   JDMVector_Type mnc;
   double x, y;
   int ii; int beta, yy;
   int good;
 int argc;
  char **argv;  

 if (getenv("RESPONSE_DIR")==NULL) {
   fprintf(stderr,"Need to set up the environment variable:  RESPONSE_DIR\n");
   exit(1);
 }

 if (getenv("CHANDRA_BETAREBIN")==NULL) {
   fprintf(stderr,"Need to set up the environment variable: CHANDRA_BETAREBIN\n");
   exit(1);
 }
 if (getenv("CHANDRA_PHREBIN")==NULL) {
   fprintf(stderr,"Need to set up the environment variable: CHANDRA_PHREBIN\n");
   exit(1);
 }
 if (getenv("CHANDRA_YREBIN")==NULL) {
   fprintf(stderr,"Need to set up the environment variable: CHANDRA_YREBIN\n");
   exit(1);
 }
 if (getenv("MAXPHOTONS")==NULL) {
   fprintf(stderr,"Need to set up the environment variable: MAXPHOTONS\n");
   exit(1);
 }

 mc->betarebin=atoi(getenv("CHANDRA_BETAREBIN"));
 mc->yrebin=atoi(getenv("CHANDRA_YREBIN"));
 mc->phrebin=atoi(getenv("CHANDRA_PHREBIN"));
 mc->maxphotons=(unsigned long)atol(getenv("MAXPHOTONS"));

tstart = time (NULL);
 argc=0;
paa=setup_parms(argc,argv);
write_mask=compute_write_mask();
module_init(paa);
st=marx_create_source(paa);
marx_open_source(st);
pt=marx_alloc_photon_type(2);
pf_close_parameter_file(paa);
cp_par_file(Parameter_File,Output_Dir);

/* WARNING TEMPORARY HACK */
 mc->maxea=1145.;
 mc->maxphi=M_PI;
 mc->minphi=-M_PI;
 mc->maxpsi=M_PI;
 mc->minpsi=-M_PI;
 mc->minwave=1.0;
 mc->maxwave=30.0;
 mc->nph=(float)HC/((float)mc->minwave)*1000./((float)mc->phrebin);
 mc->firstorder=1;
 mc->secondorder=1;
 mc->zeroorder=1;
 mc->phicutlow=-M_PI;
 mc->phicuthigh=M_PI;
 mc->psicutlow=-M_PI;
 mc->psicuthigh=M_PI;
  mc->bananawidth=0.;
  mc->cutb=0;
  mc->cutp=0;
  mc->cutban=0;
  mc->energycutlow=0.;
  mc->energycuthigh=1000.;
  mc->wavecutlow=0.;
  mc->wavecuthigh=1000.;
  mc->Mirror_Module=Mirror_Module;
  mc->Grating_Module=Grating_Module;
  mc->Detector_Module=Detector_Module;
  mc->DetOffset_X=DetOffset_X;
  mc->DetOffset_Y=DetOffset_Y;
  mc->DetOffset_Z=DetOffset_Z;


 mc->The_Detector=*(marx_get_detector_info("ACIS-S"));
mc->Chip_To_Mncs = (Marx_Chip_To_MNC_Type **) malloc (sizeof (Marx_Chip_To_MNC_Type *) * (mc->The_Detector.last_chip_id-mc->The_Detector.first_chip_id+1)); 
   memset ((char *) mc->Chip_To_Mncs, 0, (mc->The_Detector.last_chip_id-mc->The_Detector.first_chip_id+1) * sizeof(Marx_Chip_To_MNC_Type *));
   for (i = mc->The_Detector.first_chip_id; i <= mc->The_Detector.last_chip_id; i++)
     {
	Marx_Chip_To_MNC_Type *m;
	
	m = marx_allocate_chip_to_mnc ("ACIS-S", i);
	  
	
	marx_init_chip_to_mnc (m, Focal_Length, 
					 DetOffset_X, DetOffset_Y, DetOffset_Z,
   			       0.0   );
/* 	marx_init_chip_to_mnc (m, Focal_Length,  */
/* 					 0, 0, 0, */
/*    			       0.0   ); */
	
	mc->Chip_To_Mncs[i - mc->The_Detector.first_chip_id] = m;
     }


    printf("%e %e %e\n",mc->The_Detector.stf_stt_offset.x,mc->The_Detector.stf_stt_offset.y,mc->The_Detector.stf_stt_offset.z); 

}


