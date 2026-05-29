/*
  This file is part of the Chandra Expmap program suite.
  Copyright (c) 1999, 2002-2008 Massachusetts Institute of Technology

  This software was developed by the MIT Center for Space Research
  under contract SV1-61010 from the Smithsonian Institution.
  
  Permission to use, copy, modify, distribute, and sell this software
  and its documentation for any purpose is hereby granted without fee,
  provided that the above copyright notice appear in all copies and
  that both that copyright notice and this permission notice appear in
  the supporting documentation, and that the name of the Massachusetts
  Institute of Technology not be used in advertising or publicity
  pertaining to distribution of the software without specific, written
  prior permission.  The Massachusetts Institute of Technology makes
  no representations about the suitability of this software for any
  purpose.  It is provided "as is" without express or implied warranty.
  
  THE MASSACHUSETTS INSTITUTE OF TECHNOLOGY DISCLAIMS ALL WARRANTIES
  WITH REGARD TO THIS SOFTWARE, INCLUDING ALL IMPLIED WARRANTIES OF
  MERCHANTABILITY AND FITNESS.  IN NO EVENT SHALL THE MASSACHUSETTS
  INSTITUTE OF TECHNOLOGY BE LIABLE FOR ANY SPECIAL, INDIRECT OR
  CONSEQUENTIAL DAMAGES OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS
  OF USE, DATA OR PROFITS, WHETHER IN AN ACTION OF CONTRACT,
  NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF OR IN CONNECTION
  WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.
*/

#include <stdio.h>
#include "acis.h"

int emap_bilinear_init (EMap_Bilinear_Interp_Type *b,
                        double x, double y,
                        double dx, double dy,
                        unsigned int num_dims,
                        double *f_ll, double *f_lr, double *f_ul, double *f_ur)
{
   unsigned int i;

   if ((b == NULL)
       || (dx == 0.0)
       || (dy == 0.0)
       || (num_dims > EMAP_MAX_BILINEAR_DIMS))
        return -1;

   b->x = x;
   b->y = y;
   b->inv_dx = 1.0 / dx;
   b->inv_dy = 1.0 / dy;

   for (i = 0; i < num_dims; i++)
     {
        double lr, ll, ul, ur;

        lr = f_lr[i];
        ll = f_ll[i];
        ul = f_ul[i];
        ur = f_ur[i];

        lr -= ll;
        ur -= ll;
        ul -= ll;

        b->f0[i] = ll;
        b->f1[i] = lr;
        b->f2[i] = ul;
        b->f3[i] = (ur - lr - ul);
     }

   b->num_dims = num_dims;

   return 0;
}


int emap_bilinear_interp (EMap_Bilinear_Interp_Type *b, double x, double y,
                          double *result)
{
   unsigned int i, num_dims;

   if (b == NULL)
     return -1;

   x = b->inv_dx * (x - b->x);
   y = b->inv_dy * (y - b->y);

   num_dims = b->num_dims;

   for (i = 0; i < num_dims; i++)
     result[i] = b->f0[i] + x * (b->f1[i] + y * b->f3[i]) + y * b->f2[i];

   return 0;
}



