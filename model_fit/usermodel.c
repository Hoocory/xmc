#include "model_fit.h"
#include "xmc_random.h"
#include <limits.h>

int make_model_userspectralmc( float params[], model_struct *model) 
{


  model->userspectralmc.inputwavelength=params[0];

  return(0);
}



int get_photon_userspectralmc( event_struct *event, model_struct *model) 

{


  event->lambda=model->userspectralmc.inputwavelength+xmc_random();
  return(0);
}
