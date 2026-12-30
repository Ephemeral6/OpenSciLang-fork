/* check libm exp/erfc/cos/sin/sqrt under FE_UPWARD against FE_TONEAREST (relative difference) */
#include <stdio.h>
#include <fenv.h>
#include <math.h>
#include <stdlib.h>
int main(void){
  double mx[4]={0,0,0,0}; srand(1);
  for(int i=0;i<2000000;i++){
    double x = (rand()/(double)RAND_MAX)*80-40, y=(rand()/(double)RAND_MAX)*12;
    volatile double xv=x, yv=y;
    fesetround(FE_TONEAREST); double e0=exp(xv), f0=erfc(yv), c0=cos(xv), s0=sin(xv);
    fesetround(FE_UPWARD);    double e1=exp(xv), f1=erfc(yv), c1=cos(xv), s1=sin(xv);
    fesetround(FE_TONEAREST);
    double d[4]={fabs(e1-e0)/e0, f0>0?fabs(f1-f0)/f0:0, fabs(c1-c0), fabs(s1-s0)};
    for(int k=0;k<4;k++) if(d[k]>mx[k]) mx[k]=d[k];
  }
  printf("max rel diff exp %.3e erfc %.3e ; abs diff cos %.3e sin %.3e\n",mx[0],mx[1],mx[2],mx[3]);
  return 0;
}
