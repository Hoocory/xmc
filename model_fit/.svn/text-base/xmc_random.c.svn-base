#include <math.h>
#include <stdlib.h>

inline float xmc_random ()
{
  return ((float) random ()) / ((float) RAND_MAX);
}

inline double xmc_random_d ()
{
  return ((double) random () / ((double) RAND_MAX + 1));
}

inline float xmc_phi_random ()
{
  return 2 * M_PI * xmc_random ();
}

inline float xmc_theta_random ()
{
  return acos (xmc_random () * 2 - 1.);
}

float xmc_sintheta_random ()
{
  float a=xmc_random ();
  return sqrt (1-a*a);
}

