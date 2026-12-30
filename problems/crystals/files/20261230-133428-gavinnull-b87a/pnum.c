/* Numerical (float) penalised pair-decoupled bound for 3-atom cells in Bai coordinates.
   L = (a,b,m,s1,s2,H): u=(sqrt a,0,0), v=(m/sqrt a, sqrt(b-m^2/a),0), w=s1 u+s2 v+(0,0,H).
   X(f) = sum_lam w(|Bf+lam|^2), w(s)=2s^-3-s^-6;  S = sum' w(|lam|^2);
   F_c(f) = X(f) + c (cos 2 pi f3 + 1/2).
   Bound: -2E <= S + (2/3)(Fsg + 2 Fmax), Fmax over step vectors with gap in (0,1.35], Fsg gap <= 0.54,
   separation |x+lam|^2 >= 0.735.
   usage: pnum eval a b m s1 s2 H     |  pnum scan seed nstart
*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define RC 7.0
#define MAXP 40000
static double B[3][3], vol;
static double P[MAXP][3]; static int NP;
static double LA, LB, LM, LS1, LS2, LH;
static double HMAX = 1.35, HSG = 0.54, SEP = 0.735;

static int setlat(const double *L) {
  double a=L[0],b=L[1],m=L[2],s1=L[3],s2=L[4],H=L[5];
  if (a<=0 || b - m*m/a <= 0 || H <= 0) return 0;
  double ux=sqrt(a), vx=m/ux, vy=sqrt(b-m*m/a);
  double u[3]={ux,0,0}, v[3]={vx,vy,0}, w[3]={s1*ux+s2*vx, s2*vy, H};
  for(int i=0;i<3;i++){B[i][0]=u[i];B[i][1]=v[i];B[i][2]=w[i];}
  vol = ux*vy*H;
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
        double x=yx+i*ux;
        double q=x*x+yy*yy+zz*zz;
        if(q<rmax*rmax){ if(NP>=MAXP){fprintf(stderr,"MAXP\n");exit(1);} P[NP][0]=x;P[NP][1]=yy;P[NP][2]=zz;NP++; }
      }
    }
  }
  return 1;
}

static double tailc(int cnt){ /* continuum tail of sum 2 r^-6 beyond equal-count radius */
  double R = cbrt(cnt*vol/(4.0/3.0*M_PI));
  return 2*4*M_PI/(3*R*R*R*vol);
}

static double Xval(const double *f, double *minq) {
  double t[3];
  double g[3]; for(int i=0;i<3;i++){ g[i]=f[i]-floor(f[i]+0.5);} /* in [-1/2,1/2) */
  for(int i=0;i<3;i++) t[i]=B[i][0]*g[0]+B[i][1]*g[1]+B[i][2]*g[2];
  double s=0, mq=1e300; int cnt=0;
  for(int p=0;p<NP;p++){
    double dx=t[0]+P[p][0], dy=t[1]+P[p][1], dz=t[2]+P[p][2];
    double q=dx*dx+dy*dy+dz*dz;
    if(q<RC*RC){ cnt++; if(q<mq) mq=q; if(q<1e-14) continue; double s3=1.0/(q*q*q); s+=2*s3-s3*s3; }
  }
  if(minq) *minq=mq;
  return s + tailc(cnt);
}

static double Sval(void){
  double s=0; int cnt=0;
  for(int p=0;p<NP;p++){ double q=P[p][0]*P[p][0]+P[p][1]*P[p][1]+P[p][2]*P[p][2];
    if(q<RC*RC){cnt++; if(q<1e-14) continue; double s3=1.0/(q*q*q); s+=2*s3-s3*s3;} }
  return s + tailc(cnt);
}

/* domain test on height of step vector: f3 mod 1 in [0,hm/H] U [1-hm/H,1) */
static int indom(const double *f, double hm){
  double z = f[2]-floor(f[2]); double r = hm/LH; if (r>=0.5) return 1;
  return (z<=r) || (z>=1-r);
}

static double Fc(const double *f, double c, double hm){
  if(!indom(f,hm)) return -1e30;
  double mq; double x = Xval(f,&mq);
  if (mq < SEP) return -1e30;
  return x + c*(cos(2*M_PI*f[2])+0.5);
}

/* Nelder-Mead maximise Fc from start */
static double nm(double *x0, double c, double hm, double step, int maxit){
  double S[4][3], V[4];
  for(int i=0;i<4;i++){ for(int k=0;k<3;k++) S[i][k]=x0[k]; if(i) S[i][i-1]+=step; V[i]=Fc(S[i],c,hm);}
  for(int it=0;it<maxit;it++){
    /* sort descending */
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++) if(V[j]>V[i]){double t=V[i];V[i]=V[j];V[j]=t; for(int k=0;k<3;k++){t=S[i][k];S[i][k]=S[j][k];S[j][k]=t;}}
    if (V[0]-V[3] < 1e-12 && it>20) break;
    double cen[3]={0,0,0}; for(int i=0;i<3;i++)for(int k=0;k<3;k++)cen[k]+=S[i][k]/3;
    double xr[3],xe[3],xc[3];
    for(int k=0;k<3;k++) xr[k]=cen[k]+(cen[k]-S[3][k]);
    double vr=Fc(xr,c,hm);
    if(vr>V[0]){ for(int k=0;k<3;k++) xe[k]=cen[k]+2*(cen[k]-S[3][k]); double ve=Fc(xe,c,hm);
      if(ve>vr){memcpy(S[3],xe,sizeof xe);V[3]=ve;} else {memcpy(S[3],xr,sizeof xr);V[3]=vr;} }
    else if(vr>V[2]){ memcpy(S[3],xr,sizeof xr);V[3]=vr; }
    else { for(int k=0;k<3;k++) xc[k]=cen[k]+0.5*(S[3][k]-cen[k]); double vc=Fc(xc,c,hm);
      if(vc>V[3]){memcpy(S[3],xc,sizeof xc);V[3]=vc;}
      else { for(int i=1;i<4;i++){ for(int k=0;k<3;k++) S[i][k]=S[0][k]+0.5*(S[i][k]-S[0][k]); V[i]=Fc(S[i],c,hm);} } }
  }
  int bi=0; for(int i=1;i<4;i++) if(V[i]>V[bi]) bi=i;
  memcpy(x0,S[bi],3*sizeof(double));
  return V[bi];
}

/* grid values of X and p(f)=cos+1/2 cached for fixed lattice */
#define G 28
static double GX[G*G*G], GP[G*G*G]; static int GOK1[G*G*G], GOK2[G*G*G];
static void grid(void){
  for(int i=0;i<G;i++)for(int j=0;j<G;j++)for(int k=0;k<G;k++){
    double f[3]={(i+0.5)/G,(j+0.5)/G,(k+0.5)/G}; int id=(i*G+j)*G+k; double mq;
    GX[id]=Xval(f,&mq); GP[id]=cos(2*M_PI*f[2])+0.5;
    GOK1[id]= (mq>=SEP) && indom(f,HMAX); GOK2[id]=(mq>=SEP) && indom(f,HSG);
  }
}

static double Fmax(double c, double hm, int *ok, double *arg){
  /* top 6 grid points then NM */
  int top[6]; double tv[6]; for(int i=0;i<6;i++){top[i]=-1;tv[i]=-1e300;}
  for(int id=0;id<G*G*G;id++){ if(!ok[id]) continue; double v=GX[id]+c*GP[id];
    if(v>tv[5]){ int p=5; while(p>0 && v>tv[p-1]){tv[p]=tv[p-1];top[p]=top[p-1];p--;} tv[p]=v;top[p]=id; } }
  double best=-1e300;
  for(int r=0;r<6;r++){ if(top[r]<0) continue; int id=top[r];
    double f[3]={((id/(G*G))+0.5)/G, (((id/G)%G)+0.5)/G, ((id%G)+0.5)/G};
    double v=nm(f,c,hm,0.5/G,400); if(v>best){best=v; if(arg) memcpy(arg,f,3*sizeof(double));} }
  return best;
}

static double bound_c(double c, double S, double *fm, double *fs){
  double a1[3],a2[3];
  *fm = Fmax(c,HMAX,GOK1,a1); *fs = Fmax(c,HSG,GOK2,a2);
  return S + (2.0/3.0)*(*fs + 2*(*fm));
}

static int valid(const double *L){
  double a=L[0],b=L[1],m=L[2],H=L[5];
  if(a<0.735||b>2||a>b||m<0||m>a/2||H<0.3||H>4.05) return 0;
  return 1;
}

/* same-coset vectors >= b: min over lam in P of |w+lam|^2 and |2w+lam|^2 */
static double samecoset(void){
  double mn=1e300;
  for(int p=0;p<NP;p++){ double z=P[p][2]; if(fabs(z)<1e-9) continue;
    double q=P[p][0]*P[p][0]+P[p][1]*P[p][1]+z*z; if(q<mn) mn=q; }
  return mn;
}

static double Bopt(const double *L, double *copt, int verbose){
  if(!valid(L)) return -1e9;
  LA=L[0];LB=L[1];LM=L[2];LS1=L[3];LS2=L[4];LH=L[5];
  if(!setlat(L)) return -1e9;
  if (samecoset() < L[1]-1e-12) return -1e9;
  grid();
  double S=Sval();
  double lo=0, hi=4, fm, fs;
  for(int it=0; it<40; it++){
    double c1=lo+(hi-lo)*0.382, c2=lo+(hi-lo)*0.618;
    double b1=bound_c(c1,S,&fm,&fs), b2=bound_c(c2,S,&fm,&fs);
    if(b1<b2) hi=c2; else lo=c1;
  }
  double c=0.5*(lo+hi); double bb=bound_c(c,S,&fm,&fs);
  double b0=bound_c(0,S,&fm,&fs);
  if(copt)*copt=c;
  if(verbose){ bound_c(c,S,&fm,&fs); printf("S=%.6f c=%.5f Fmax=%.6f Fsg=%.6f B=%.6f (c=0: %.6f)\n",S,c,fm,fs,bb,b0); }
  return bb;
}

static double urand(void){ return rand()/(RAND_MAX+1.0); }

int main(int argc, char **argv){
  if(argc>1 && !strcmp(argv[1],"eval")){
    double L[6]; for(int i=0;i<6;i++) L[i]=atof(argv[2+i]);
    double c; double b=Bopt(L,&c,1); printf("B=%.6f\n",b); return 0;
  }
  if(argc>1 && !strcmp(argv[1],"scan")){
    int seed=atoi(argv[2]), ns=atoi(argv[3]); srand(seed);
    for(int s=0;s<ns;s++){
      double L[6];
      do{ L[0]=0.735+urand()*1.265; L[1]=L[0]+urand()*(2-L[0]); L[2]=urand()*L[0]/2; L[3]=urand(); L[4]=urand(); L[5]=0.3+urand()*3.75; } while(!valid(L));
      double c, b=Bopt(L,&c,0);
      printf("%.5f %.5f %.5f %.5f %.5f %.5f  c=%.4f B=%.5f\n",L[0],L[1],L[2],L[3],L[4],L[5],c,b); fflush(stdout);
    }
    return 0;
  }
  if(argc>1 && !strcmp(argv[1],"climb")){
    /* random start then NM on L maximising B */
    int seed=atoi(argv[2]); int ns=atoi(argv[3]); srand(seed);
    for(int s=0;s<ns;s++){
      double Ls[7][6], V[7];
      double L0[6];
      do{ L0[0]=0.735+urand()*1.265; L0[1]=L0[0]+urand()*(2-L0[0]); L0[2]=urand()*L0[0]/2; L0[3]=urand(); L0[4]=urand(); L0[5]=0.3+urand()*3.75; } while(!valid(L0) || Bopt(L0,NULL,0)<-1e8);
      double stp[6]={0.05,0.05,0.03,0.05,0.05,0.1};
      for(int i=0;i<7;i++){ memcpy(Ls[i],L0,sizeof L0); if(i) Ls[i][i-1]+=stp[i-1]; V[i]=Bopt(Ls[i],NULL,0); }
      for(int it=0; it<300; it++){
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(V[j]>V[i]){double t=V[i];V[i]=V[j];V[j]=t; for(int k=0;k<6;k++){t=Ls[i][k];Ls[i][k]=Ls[j][k];Ls[j][k]=t;}}
        double cen[6]={0}; for(int i=0;i<6;i++)for(int k=0;k<6;k++)cen[k]+=Ls[i][k]/6;
        double xr[6],xe[6],xc[6];
        for(int k=0;k<6;k++) xr[k]=cen[k]+(cen[k]-Ls[6][k]);
        double vr=Bopt(xr,NULL,0);
        if(vr>V[0]){ for(int k=0;k<6;k++) xe[k]=cen[k]+2*(cen[k]-Ls[6][k]); double ve=Bopt(xe,NULL,0);
          if(ve>vr){memcpy(Ls[6],xe,sizeof xe);V[6]=ve;} else {memcpy(Ls[6],xr,sizeof xr);V[6]=vr;} }
        else if(vr>V[5]){ memcpy(Ls[6],xr,sizeof xr);V[6]=vr; }
        else { for(int k=0;k<6;k++) xc[k]=cen[k]+0.5*(Ls[6][k]-cen[k]); double vc=Bopt(xc,NULL,0);
          if(vc>V[6]){memcpy(Ls[6],xc,sizeof xc);V[6]=vc;}
          else { for(int i=1;i<7;i++){ for(int k=0;k<6;k++) Ls[i][k]=Ls[0][k]+0.5*(Ls[i][k]-Ls[0][k]); V[i]=Bopt(Ls[i],NULL,0);} } }
      }
      int bi=0; for(int i=1;i<7;i++) if(V[i]>V[bi]) bi=i;
      printf("start %.4f %.4f %.4f %.4f %.4f %.4f -> %.6f %.6f %.6f %.6f %.6f %.6f  B=%.6f\n",L0[0],L0[1],L0[2],L0[3],L0[4],L0[5],
        Ls[bi][0],Ls[bi][1],Ls[bi][2],Ls[bi][3],Ls[bi][4],Ls[bi][5],V[bi]); fflush(stdout);
    }
    return 0;
  }
  return 1;
}
