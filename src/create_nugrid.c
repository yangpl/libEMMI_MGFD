/* generate nonuniform grid using geometric progression 
 * determine the optimal ratio q by root finding using fixed point iteration 
 *-----------------------------------------------------------------------------
 * Copyright (c) 2026, Pengliang Yang, Laoshan Laboratory, China
 * Copyright (c) 2020, Pengliang Yang, Harbin Institute of Technology, China
 * E-mail: ypl.2100@gmail.com
 * Homepage: https://yangpl.wordpress.com
 *---------------------------------------------------------------------------*/
#include <math.h>

/*< create nonuniform grid using fixed point iteration >*/
float create_nugrid(int n, float len, float dx, float *x)
{
  int i, iter;
  double q, qq;
  const double eps = 1e-15;
  const int maxiter = 1000;

  if(n <= 0) return 1;
  if(n*dx>=len || n==1) {
    for(i=0; i<=n; i++)
      x[i] = (n==1 && i==1 && len>dx) ? len : i*dx;
    return 1;
  }

  q = 1.1;
  for(iter=0; iter<maxiter; iter++){
    double base = (double)len*(q-1.)/dx + 1.;
    if(!(base>0.)) break;
    qq = pow(base, 1./(double)n);
    if(!isfinite(qq)) break;
    if(fabs(qq-q)<eps){ q = qq; break; }
    q = qq;
  }

  /* Fallback to bisection if fixed-point iteration did not converge. */
  if(iter == maxiter){
    double target = (double)len/dx;
    double lo = 1., hi = 2.;
    for(iter=0; iter<200; iter++){
      double s = 0., term = 1.;
      for(i=0; i<n; i++){ s += term; term *= hi; if(s>=target) break; }
      if(s >= target) break;
      hi *= 2.;
    }
    for(iter=0; iter<200; iter++){
      double mid = 0.5*(lo+hi);
      double s = 0., term = 1.;
      for(i=0; i<n; i++){ s += term; term *= mid; }
      if(s < target) lo = mid; else hi = mid;
    }
    q = 0.5*(lo+hi);
  }

  for(x[0]=0, i=1; i<=n; i++)
    x[i] = (float)((pow(q,i) - 1.)*(double)dx/(q-1.));

  return (float)q;
}
