/* Float library for the penalised pair-decoupled bound (numerics only). See pnum.c.
   Penalty P(f) = sum_k c_k (cos 2 pi n_k.f + 1/2), c_k >= 0, n_k integer with sum(n_k) != 0 mod 3. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define MAXP 60000
static double RC = 7.0;
static double B[3][3], vol, LH;
static double P[MAXP][3]; static int NP;
static double SEP = 0.735;
static int NN = 0; static double NV[64][3]; static double CV[64];

void set_rc(double r){ RC=r; }
void set_pen(int nn, const double *nv, const double *cv){ NN=nn; for(int k=0;k<nn;k++){ for(int i=0;i<3;i++) NV[k][i]=nv[3*k+i]; CV[k]=cv[k]; } }

int set_lat(const double *L){
  double a=L[0],b=L[1],m=L[2],s1=L[3],s2=L[4],H=L[5];
  if (a<=0 || b - m*m/a <= 0 || H <= 0) return 0;
  double ux=sqrt(a), vx=m/ux, vy=sqrt(b-m*m/a);
  double u[3]={ux,0,0}, v[3]={vx,vy,0}, w[3]={s1*ux+s2*vx, s2*vy, H};
  for(int i=0;i<3;i++){B[i][0]=u[i];B[i][1]=v[i];B[i][2]=w[i];}
  vol = ux*vy*H; LH=H;
  double rmax = RC + 0.5*(sqrt(a)+sqrt(b)+sqrt(w[0]*w[0]+w[1]*w[1]+H*H)) + 1.0;
  int n3 = (int)(rmax/H)+2;
  NP=0;
  for(int k=-n3;k<=n3;k++){
    double zx=k*w[0], zy=k*w[1], zz=k*H;
    int n2=(int)(rmax/vy)+2+ (int)fabs(zy/vy);
    for(int j=-n2;j<=n2;j++){
      double yx=zx+j*vx, yy=zy+j*vy;
      if (fabs(yy) > rmax+1e-9) continue;
      int n1=(int)(rmax/ux)+2+(int)fabs(yx/ux);
      for(int i=-n1;i<=n1;i++){
        double x=yx+i*ux; double q=x*x+yy*yy+zz*zz;
        if(q<rmax*rmax){ if(NP>=MAXP) return -1; P[NP][0]=x;P[NP][1]=yy;P[NP][2]=zz;NP++; }
      }
    }
  }
  return 1;
}

static double tailc(int cnt){ double R = cbrt(cnt*vol/(4.0/3.0*M_PI)); return 2*4*M_PI/(3*R*R*R*vol); }

double xval(const double *f, double *minq){
  double t[3], g[3]; for(int i=0;i<3;i++) g[i]=f[i]-floor(f[i]+0.5);
  for(int i=0;i<3;i++) t[i]=B[i][0]*g[0]+B[i][1]*g[1]+B[i][2]*g[2];
  double s=0, mq=1e300; int cnt=0;
  for(int p=0;p<NP;p++){
    double dx=t[0]+P[p][0], dy=t[1]+P[p][1], dz=t[2]+P[p][2]; double q=dx*dx+dy*dy+dz*dz;
    if(q<RC*RC){ cnt++; if(q<mq) mq=q; if(q<1e-14) continue; double s3=1.0/(q*q*q); s+=2*s3-s3*s3; }
  }
  if(minq) *minq=mq;
  return s + tailc(cnt);
}

double sval(void){
  double s=0; int cnt=0;
  for(int p=0;p<NP;p++){ double q=P[p][0]*P[p][0]+P[p][1]*P[p][1]+P[p][2]*P[p][2];
    if(q<RC*RC){cnt++; if(q<1e-14) continue; double s3=1.0/(q*q*q); s+=2*s3-s3*s3;} }
  return s + tailc(cnt);
}

static int indom(const double *f, double hm){ double z=f[2]-floor(f[2]); double r=hm/LH; if(r>=0.5) return 1; return (z<=r)||(z>=1-r); }

double pen(const double *f){ double s=0; for(int k=0;k<NN;k++) s+=CV[k]*(cos(2*M_PI*(NV[k][0]*f[0]+NV[k][1]*f[1]+NV[k][2]*f[2]))+0.5); return s; }

static double EXR=0; void set_excl(double r){EXR=r;}
static int inexcl(const double *f){ if(EXR<=0) return 0; for(int sg=-1;sg<=1;sg+=2){ double c=(sg>0)?1.0/3:2.0/3; for(int i=-1;i<=1;i++)for(int j=-1;j<=1;j++)for(int k=-1;k<=1;k++){ double d0=f[0]-c-floor(f[0]-c+0.5)+i, d1=f[1]-c-floor(f[1]-c+0.5)+j, d2=f[2]-c-floor(f[2]-c+0.5)+k; double x=B[0][0]*d0+B[0][1]*d1+B[0][2]*d2, y=B[1][1]*d1+B[1][2]*d2, z=B[2][2]*d2; if(x*x+y*y+z*z<EXR*EXR) return 1; } } return 0; }
double fval(const double *f, double hm){
  if(!indom(f,hm)) return -1e30; if(inexcl(f)) return -1e30; double mq; double x=xval(f,&mq); if(mq<SEP) return -1e30; return x+pen(f);
}

static double nm(double *x0, double hm, double step, int maxit){
  double S[4][3], V[4];
  for(int i=0;i<4;i++){ for(int k=0;k<3;k++) S[i][k]=x0[k]; if(i) S[i][i-1]+=step; V[i]=fval(S[i],hm);}
  for(int it=0;it<maxit;it++){
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++) if(V[j]>V[i]){double t=V[i];V[i]=V[j];V[j]=t; for(int k=0;k<3;k++){t=S[i][k];S[i][k]=S[j][k];S[j][k]=t;}}
    if (V[0]-V[3] < 1e-13 && it>20) break;
    double cen[3]={0,0,0}; for(int i=0;i<3;i++)for(int k=0;k<3;k++)cen[k]+=S[i][k]/3;
    double xr[3],xe[3],xc[3];
    for(int k=0;k<3;k++) xr[k]=cen[k]+(cen[k]-S[3][k]);
    double vr=fval(xr,hm);
    if(vr>V[0]){ for(int k=0;k<3;k++) xe[k]=cen[k]+2*(cen[k]-S[3][k]); double ve=fval(xe,hm);
      if(ve>vr){memcpy(S[3],xe,sizeof xe);V[3]=ve;} else {memcpy(S[3],xr,sizeof xr);V[3]=vr;} }
    else if(vr>V[2]){ memcpy(S[3],xr,sizeof xr);V[3]=vr; }
    else { for(int k=0;k<3;k++) xc[k]=cen[k]+0.5*(S[3][k]-cen[k]); double vc=fval(xc,hm);
      if(vc>V[3]){memcpy(S[3],xc,sizeof xc);V[3]=vc;}
      else { for(int i=1;i<4;i++){ for(int k=0;k<3;k++) S[i][k]=S[0][k]+0.5*(S[i][k]-S[0][k]); V[i]=fval(S[i],hm);} } }
  }
  int bi=0; for(int i=1;i<4;i++) if(V[i]>V[bi]) bi=i;
  memcpy(x0,S[bi],3*sizeof(double)); return V[bi];
}

/* grid: fill X values, minq, for G^3 points */
void grid(int G, double *gx, double *gq){
  for(int i=0;i<G;i++)for(int j=0;j<G;j++)for(int k=0;k<G;k++){
    double f[3]={(i+0.5)/G,(j+0.5)/G,(k+0.5)/G}; int id=(i*G+j)*G+k; gx[id]=xval(f,&gq[id]); }
}

/* local maximisation from given starts; returns best value, writes refined points */
double refine(int ns, double *starts, double hm, double step, double *vals){
  double best=-1e300;
  for(int s=0;s<ns;s++){ double v=nm(starts+3*s,hm,step,600); vals[s]=v; if(v>best) best=v; }
  return best;
}
