/* Fixed-step RK4 solver for an NLTL with M diodes in series per section.
   Every section has its own L, damping R and package inductance, and every
   series position its own capacitance, so part tolerances can be applied.  */
#include <math.h>
#include <string.h>
#define NM 64
#define MM 12
typedef struct { int N, M; double VJ, MJ, RL, Z0, RLOAD, V, TR, TD;
  const double *L, *R, *LP, *CJ, *CP; double a[NM+1], b[NM+1], c[NM+1], d[NM+1]; } S;
static double src(const S*s, double t){ double x=(t-s->TD)/s->TR; return 2*s->V*(x<0?0:x>1?1:x); }
static void deriv(const S*s, double t, const double*y, double*f, double*vout){
  int N=s->N, M=s->M; const double *i=y, *v=y+N; double iN=y[N+N*M];
  double e[NM], id[NM], r[NM+1];
  for(int k=0;k<N;k++){ id[k]= k<N-1 ? i[k]-i[k+1] : iN; e[k]=s->R[k]*id[k];
    for(int m=0;m<M;m++) e[k]+=v[k*M+m]; }
  double vN=s->RLOAD*(i[N-1]-iN); if(vout)*vout=vN;
  r[0]=src(s,t)-s->Z0*i[0]-e[0]-s->RL*i[0];
  for(int k=1;k<N-1;k++) r[k]=e[k-1]-e[k]-s->RL*i[k];
  r[N-1]=e[N-2]-vN-s->RL*i[N-1]; r[N]=vN-e[N-1];
  /* row N is independent; rows 0..N-1 tridiagonal, pre-factored */
  f[N+N*M]=r[N]/s->LP[N-1];
  for(int k=1;k<N;k++) r[k]-=s->a[k]*r[k-1];
  f[N-1]=r[N-1]/s->d[N-1];
  for(int k=N-2;k>=0;k--) f[k]=(r[k]-s->c[k]*f[k+1])/s->d[k];
  for(int k=0;k<N;k++) for(int m=0;m<M;m++){ int q=k*M+m; double x=1+v[q]/s->VJ, C;
    if(x>.5) C=s->CJ[q]*exp(-s->MJ*log(x)); else C=s->CJ[q]*exp(-s->MJ*log(.5))*(1+s->MJ*(1-2*x));
    double g=id[k]/(C+s->CP[q]); if(v[q]<-.9&&g<0) g=0; f[N+q]=g; }
}
/* out: sampled output voltage; vmax,dmax: per diode peak voltage and |dV/dt| (V/ns) */
int run(int N,int M,const double*L,const double*R,const double*LP,const double*CJ,const double*CP,
        const double*par,double dt,int nt,double*out,double*vmax,double*dmax){
  S s={N,M,par[0],par[1],par[2],par[3],par[4],par[5],par[6],par[7],L,R,LP,CJ,CP};
  for(int k=0;k<N;k++){ double D=L[k]+(k<N-1?LP[k]:0)+(k?LP[k-1]:0);
    s.c[k]= k<N-1?-LP[k]:0; if(k){ s.a[k]=-LP[k-1]/s.d[k-1]; D-=s.a[k]*s.c[k-1]; } s.d[k]=D; }
  int n=N+N*M+1; static __thread double y[NM*(MM+1)+1],f1[NM*(MM+1)+1],f2[NM*(MM+1)+1],f3[NM*(MM+1)+1],f4[NM*(MM+1)+1],z[NM*(MM+1)+1];
  memset(y,0,sizeof y); for(int q=0;q<N*M;q++) vmax[q]=dmax[q]=0;
  for(int j=0;j<nt;j++){ double t=j*dt, vo;
    deriv(&s,t,y,f1,&vo); out[j]=vo;
    for(int q=0;q<N*M;q++){ if(y[N+q]>vmax[q])vmax[q]=y[N+q]; double g=fabs(f1[N+q])*1e-9; if(g>dmax[q])dmax[q]=g; }
    for(int q=0;q<n;q++) z[q]=y[q]+.5*dt*f1[q]; deriv(&s,t+.5*dt,z,f2,0);
    for(int q=0;q<n;q++) z[q]=y[q]+.5*dt*f2[q]; deriv(&s,t+.5*dt,z,f3,0);
    for(int q=0;q<n;q++) z[q]=y[q]+dt*f3[q]; deriv(&s,t+dt,z,f4,0);
    for(int q=0;q<n;q++) y[q]+=dt/6*(f1[q]+2*f2[q]+2*f3[q]+f4[q]);
    if(!isfinite(y[0])) return 1; }
  return 0; }
