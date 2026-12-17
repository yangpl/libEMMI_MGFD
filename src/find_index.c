/* find the index k in x[] such that x[k]<= val <x[k+1] 
 *-----------------------------------------------------------------------------
 * Copyright (c) 2026, Pengliang Yang, Laoshan Laboratory, China
 * Copyright (c) 2020, Pengliang Yang, Harbin Institute of Technology, China
 * E-mail: ypl.2100@gmail.com
 * Homepage: https://yangpl.wordpress.com
 *---------------------------------------------------------------------------*/
int find_index(int n, float *x, float val)
{
  /*assume x[] has been sorted ascendingly */
  if(n <= 1) return 0;

  /* Clamp to a valid interval [k, k+1] with 0 <= k <= n-2. */
  if(val <= x[0]) return 0;
  if(val >= x[n-1]) return n-2;

  int low = 0;
  int high = n-1;
  while(high-low > 1){
    int i = low + (high-low)/2;
    if(x[i] <= val) low = i;
    else            high = i;
  }
  return low;
}
