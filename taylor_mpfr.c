/* High-precision Taylor integrator for planar 3-body, masses (1,1,mu), G=1.
   State y=(r1,r2,r3,v1,v2,v3) in R^12 plus ncols variational columns.
   MPFR via direct declarations (no headers on this machine); link
   /lib/x86_64-linux-gnu/libmpfr.so.6 /lib/x86_64-linux-gnu/libgmp.so.10
   Input (stdin, whitespace separated):
     prec_bits order theta mu T
     y0[12]  ncols  col0[12] col1[12] ...
   Output:
     steps hmin hmax dmin_endpoints
     yT[12] (one per line, 90 sig digits)
     each col[12]
   Step: h = theta * min_k |c_k|^{-1/k}, k in {N-3..N}, over all series
   coefficients (state + variational). Truncation ~ theta^N relative.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef long mpfr_prec_t; typedef int mpfr_sign_t; typedef long mpfr_exp_t;
typedef unsigned long mp_limb_t;
typedef struct { mpfr_prec_t _mpfr_prec; mpfr_sign_t _mpfr_sign;
                 mpfr_exp_t _mpfr_exp; mp_limb_t *_mpfr_d; } __mpfr_struct;
typedef __mpfr_struct mpfr_t[1]; typedef __mpfr_struct *mpfr_ptr;
void mpfr_init2(mpfr_ptr, mpfr_prec_t);
int mpfr_set_str(mpfr_ptr, const char*, int, int);
int mpfr_set(mpfr_ptr, mpfr_ptr, int);
int mpfr_set_si(mpfr_ptr, long, int);
int mpfr_add(mpfr_ptr, mpfr_ptr, mpfr_ptr, int);
int mpfr_sub(mpfr_ptr, mpfr_ptr, mpfr_ptr, int);
int mpfr_mul(mpfr_ptr, mpfr_ptr, mpfr_ptr, int);
int mpfr_div(mpfr_ptr, mpfr_ptr, mpfr_ptr, int);
int mpfr_div_si(mpfr_ptr, mpfr_ptr, long, int);
int mpfr_mul_si(mpfr_ptr, mpfr_ptr, long, int);
int mpfr_sqrt(mpfr_ptr, mpfr_ptr, int);
int mpfr_neg(mpfr_ptr, mpfr_ptr, int);
int mpfr_fma(mpfr_ptr, mpfr_ptr, mpfr_ptr, mpfr_ptr, int);
double mpfr_get_d(mpfr_ptr, int);
double mpfr_get_d_2exp(long*, mpfr_ptr, int);
int __gmpfr_out_str(FILE*, int, size_t, mpfr_ptr, int);
#define RND 0

static int P; /* prec bits */
static mpfr_ptr arr_new(int n){
  mpfr_ptr a = malloc(sizeof(__mpfr_struct)*n);
  for(int i=0;i<n;i++) mpfr_init2(a+i, P);
  return a;
}
static double log10abs(mpfr_ptr x){
  long e; double m = mpfr_get_d_2exp(&e, x, RND);
  if(m==0) return -1e100;
  return log10(fabs(m)) + e*0.3010299956639812;
}
static void out(mpfr_ptr x){ __gmpfr_out_str(stdout,10,90,x,RND); printf("\n"); }

int main(int argc,char**argv){
  int N; double theta;
  char buf[512];
  if(scanf("%d %d %lf",&P,&N,&theta)!=3){fprintf(stderr,"bad header\n");return 1;}
  mpfr_t mu,T; mpfr_init2(mu,P); mpfr_init2(T,P);
  if(scanf("%511s",buf)!=1) return 1; mpfr_set_str(mu,buf,10,RND);
  if(scanf("%511s",buf)!=1) return 1; mpfr_set_str(T,buf,10,RND);
  mpfr_ptr y0=arr_new(12);
  for(int i=0;i<12;i++){ if(scanf("%511s",buf)!=1) return 1; mpfr_set_str(y0+i,buf,10,RND); }
  int ncols,nforced=0; if(scanf("%d %d",&ncols,&nforced)!=2) return 1;
  mpfr_ptr cols0=arr_new(12*(ncols>0?ncols:1));
  for(int i=0;i<12*ncols;i++){ if(scanf("%511s",buf)!=1) return 1; mpfr_set_str(cols0+i,buf,10,RND); }

  int Np=N+1;
  mpfr_ptr R=arr_new(Np*6), V=arr_new(Np*6);
  mpfr_ptr DR=arr_new((ncols>0?ncols:1)*Np*6), DV=arr_new((ncols>0?ncols:1)*Np*6);
  mpfr_ptr H=arr_new(Np*36);
  mpfr_ptr D=arr_new(3*Np*2), S=arr_new(3*Np), U=arr_new(3*Np), Q=arr_new(3*Np),
           W=arr_new(3*Np), WU=arr_new(3*Np), DD=arr_new(3*Np*3), K=arr_new(3*Np*4);
  mpfr_ptr mass=arr_new(3);
  mpfr_set_si(mass+0,1,RND); mpfr_set_si(mass+1,1,RND); mpfr_set(mass+2,mu,RND);
  mpfr_t t1,t2,t3,t4,hh,tt,rem;
  mpfr_init2(t1,P);mpfr_init2(t2,P);mpfr_init2(t3,P);mpfr_init2(t4,P);
  mpfr_init2(hh,P);mpfr_init2(tt,P);mpfr_init2(rem,P);
  mpfr_set_si(tt,0,RND);
  const int pi_[3]={0,0,1}, pj_[3]={1,2,2};
  long steps=0; double hmin=1e100,hmax=0,dmin=1e100;
  mpfr_ptr cur_y=arr_new(12), cur_c=arr_new(12*(ncols>0?ncols:1));
  for(int i=0;i<12;i++) mpfr_set(cur_y+i,y0+i,RND);
  for(int i=0;i<12*ncols;i++) mpfr_set(cur_c+i,cols0+i,RND);

  while(1){
    mpfr_sub(rem,T,tt,RND);
    if(mpfr_get_d(rem,RND)<=0) break;
    /* load series k=0 */
    for(int i=0;i<6;i++){ mpfr_set(R+i,cur_y+i,RND); mpfr_set(V+i,cur_y+6+i,RND); }
    for(int c=0;c<ncols;c++) for(int i=0;i<6;i++){
      mpfr_set(DR+(c*Np)*6+i, cur_c+c*12+i, RND);
      mpfr_set(DV+(c*Np)*6+i, cur_c+c*12+6+i, RND);
    }
    /* coefficients k=0..N-1 */
    for(int k=0;k<N;k++){
      /* pair series at k */
      for(int p=0;p<3;p++){
        int i=pi_[p], j=pj_[p];
        mpfr_sub(D+(p*Np+k)*2+0, R+k*6+2*j,   R+k*6+2*i,   RND);
        mpfr_sub(D+(p*Np+k)*2+1, R+k*6+2*j+1, R+k*6+2*i+1, RND);
        /* S[k]=sum D[t].D[k-t] */
        mpfr_set_si(S+p*Np+k,0,RND);
        for(int a=0;a<=k;a++){
          mpfr_mul(t1,D+(p*Np+a)*2,  D+(p*Np+k-a)*2,  RND);
          mpfr_mul(t2,D+(p*Np+a)*2+1,D+(p*Np+k-a)*2+1,RND);
          mpfr_add(t1,t1,t2,RND); mpfr_add(S+p*Np+k,S+p*Np+k,t1,RND);
        }
        /* DD[k] = (dxdx, dxdy, dydy) convolutions */
        for(int comp=0;comp<3;comp++){
          int c1=(comp==2)?1:0, c2=(comp==0)?0:1;
          mpfr_set_si(DD+(p*Np+k)*3+comp,0,RND);
          for(int a=0;a<=k;a++){
            mpfr_mul(t1,D+(p*Np+a)*2+c1,D+(p*Np+k-a)*2+c2,RND);
            mpfr_add(DD+(p*Np+k)*3+comp,DD+(p*Np+k)*3+comp,t1,RND);
          }
        }
        /* U=1/S */
        if(k==0){ mpfr_set_si(t1,1,RND); mpfr_div(U+p*Np,t1,S+p*Np,RND); }
        else{
          mpfr_set_si(t1,0,RND);
          for(int a=1;a<=k;a++){ mpfr_mul(t2,S+p*Np+a,U+p*Np+k-a,RND); mpfr_add(t1,t1,t2,RND); }
          mpfr_neg(t1,t1,RND); mpfr_div(U+p*Np+k,t1,S+p*Np,RND);
        }
        /* Q=sqrt(U) */
        if(k==0){ mpfr_sqrt(Q+p*Np,U+p*Np,RND); }
        else{
          mpfr_set(t1,U+p*Np+k,RND);
          for(int a=1;a<k;a++){ mpfr_mul(t2,Q+p*Np+a,Q+p*Np+k-a,RND); mpfr_sub(t1,t1,t2,RND); }
          mpfr_mul_si(t2,Q+p*Np,2,RND); mpfr_div(Q+p*Np+k,t1,t2,RND);
        }
        /* W=U*Q, WU=W*U */
        mpfr_set_si(W+p*Np+k,0,RND); mpfr_set_si(WU+p*Np+k,0,RND);
        for(int a=0;a<=k;a++){
          mpfr_mul(t1,U+p*Np+a,Q+p*Np+k-a,RND); mpfr_add(W+p*Np+k,W+p*Np+k,t1,RND);
        }
        for(int a=0;a<=k;a++){
          mpfr_mul(t1,W+p*Np+a,U+p*Np+k-a,RND); mpfr_add(WU+p*Np+k,WU+p*Np+k,t1,RND);
        }
        /* K[k] = W[k] I - 3 * (WU * DD)[k] ; comps xx,xy,yy -> K xx,xy,yx,yy */
        for(int comp=0;comp<3;comp++){
          mpfr_set_si(t1,0,RND);
          for(int a=0;a<=k;a++){
            mpfr_mul(t2,WU+p*Np+a,DD+(p*Np+k-a)*3+comp,RND); mpfr_add(t1,t1,t2,RND);
          }
          mpfr_mul_si(t1,t1,3,RND);
          int kc = (comp==0)?0:(comp==1)?1:3;
          if(comp==1){ mpfr_neg(K+(p*Np+k)*4+1,t1,RND); mpfr_neg(K+(p*Np+k)*4+2,t1,RND); }
          else mpfr_sub(K+(p*Np+k)*4+kc, W+p*Np+k, t1, RND);
        }
      }
      /* A[k] and H[k] */
      static mpfr_ptr Abuf=NULL; if(!Abuf) Abuf=arr_new(6);
      for(int i=0;i<6;i++) mpfr_set_si(Abuf+i,0,RND);
      for(int idx=0;idx<36;idx++) mpfr_set_si(H+k*36+idx,0,RND);
      for(int p=0;p<3;p++){
        int i=pi_[p], j=pj_[p];
        /* DW = (D*W)[k] */
        for(int comp=0;comp<2;comp++){
          mpfr_set_si(t1,0,RND);
          for(int a=0;a<=k;a++){
            mpfr_mul(t2,D+(p*Np+a)*2+comp,W+p*Np+k-a,RND); mpfr_add(t1,t1,t2,RND);
          }
          mpfr_mul(t3,mass+j,t1,RND); mpfr_add(Abuf+2*i+comp,Abuf+2*i+comp,t3,RND);
          mpfr_mul(t3,mass+i,t1,RND); mpfr_sub(Abuf+2*j+comp,Abuf+2*j+comp,t3,RND);
        }
        /* H blocks: H_ij += m_j K ; H_ji += m_i K ; H_ii -= m_j K ; H_jj -= m_i K */
        for(int a2=0;a2<2;a2++) for(int b2=0;b2<2;b2++){
          mpfr_ptr kval=K+(p*Np+k)*4+a2*2+b2;
          mpfr_mul(t1,mass+j,kval,RND);
          mpfr_add(H+k*36+(2*i+a2)*6+(2*j+b2),H+k*36+(2*i+a2)*6+(2*j+b2),t1,RND);
          mpfr_sub(H+k*36+(2*i+a2)*6+(2*i+b2),H+k*36+(2*i+a2)*6+(2*i+b2),t1,RND);
          mpfr_mul(t1,mass+i,kval,RND);
          mpfr_add(H+k*36+(2*j+a2)*6+(2*i+b2),H+k*36+(2*j+a2)*6+(2*i+b2),t1,RND);
          mpfr_sub(H+k*36+(2*j+a2)*6+(2*j+b2),H+k*36+(2*j+a2)*6+(2*j+b2),t1,RND);
        }
      }
      /* next coefficients */
      for(int i=0;i<6;i++){
        mpfr_div_si(V+(k+1)*6+i,Abuf+i,k+1,RND);
        mpfr_div_si(R+(k+1)*6+i,V+k*6+i,k+1,RND);
      }
      for(int c=0;c<ncols;c++){
        for(int i=0;i<6;i++){
          mpfr_set_si(t1,0,RND);
          for(int a=0;a<=k;a++) for(int j2=0;j2<6;j2++){
            mpfr_fma(t1,H+a*36+i*6+j2, DR+(c*Np+(k-a))*6+j2, t1, RND);
          }
          if(nforced && c==ncols-1 && i<4){
            /* da_i/dmu series: i=0,1 -> pair(0,2) D*W ; i=2,3 -> pair(1,2) D*W */
            int p=(i<2)?1:2, comp=i%2;
            for(int a=0;a<=k;a++)
              mpfr_fma(t1,D+(p*Np+a)*2+comp,W+p*Np+k-a,t1,RND);
          }
          mpfr_div_si(DV+(c*Np+k+1)*6+i,t1,k+1,RND);
          mpfr_div_si(DR+(c*Np+k+1)*6+i,DV+(c*Np+k)*6+i,k+1,RND);
        }
      }
    }
    /* step size from tail coefficients */
    double best=1e100;
    for(int k=N-3;k<=N;k++){
      double mx=-1e100;
      for(int i=0;i<6;i++){
        double a=log10abs(R+k*6+i), b=log10abs(V+k*6+i);
        if(a>mx)mx=a; if(b>mx)mx=b;
      }
      for(int c=0;c<ncols;c++) for(int i=0;i<6;i++){
        double a=log10abs(DR+(c*Np+k)*6+i), b=log10abs(DV+(c*Np+k)*6+i);
        if(a>mx)mx=a; if(b>mx)mx=b;
      }
      double rho=-mx/k;
      if(rho<best)best=rho;
    }
    double h=theta*pow(10.0,best);
    if(h>0.25)h=0.25;
    double remd=mpfr_get_d(rem,RND);
    int last=0;
    if(h>=remd){ h=remd; last=1; }
    if(!(h>0)){ fprintf(stderr,"h<=0 best=%g\n",best); return 2; }
    /* set hh: exact rem if last else decimal h */
    if(last) mpfr_set(hh,rem,RND);
    else { char hb[64]; snprintf(hb,sizeof hb,"%.17e",h); mpfr_set_str(hh,hb,10,RND); }
    /* Horner sums */
    for(int i=0;i<6;i++){
      mpfr_set(t1,R+N*6+i,RND); mpfr_set(t2,V+N*6+i,RND);
      for(int k=N-1;k>=0;k--){
        mpfr_mul(t1,t1,hh,RND); mpfr_add(t1,t1,R+k*6+i,RND);
        mpfr_mul(t2,t2,hh,RND); mpfr_add(t2,t2,V+k*6+i,RND);
      }
      mpfr_set(cur_y+i,t1,RND); mpfr_set(cur_y+6+i,t2,RND);
    }
    for(int c=0;c<ncols;c++) for(int i=0;i<6;i++){
      mpfr_set(t1,DR+(c*Np+N)*6+i,RND); mpfr_set(t2,DV+(c*Np+N)*6+i,RND);
      for(int k=N-1;k>=0;k--){
        mpfr_mul(t1,t1,hh,RND); mpfr_add(t1,t1,DR+(c*Np+k)*6+i,RND);
        mpfr_mul(t2,t2,hh,RND); mpfr_add(t2,t2,DV+(c*Np+k)*6+i,RND);
      }
      mpfr_set(cur_c+c*12+i,t1,RND); mpfr_set(cur_c+c*12+6+i,t2,RND);
    }
    mpfr_add(tt,tt,hh,RND);
    steps++; if(h<hmin)hmin=h; if(h>hmax)hmax=h;
    double x1=mpfr_get_d(cur_y+0,RND),y1=mpfr_get_d(cur_y+1,RND),
           x2=mpfr_get_d(cur_y+2,RND),y2=mpfr_get_d(cur_y+3,RND),
           x3=mpfr_get_d(cur_y+4,RND),y3=mpfr_get_d(cur_y+5,RND);
    double d12=hypot(x2-x1,y2-y1),d13=hypot(x3-x1,y3-y1),d23=hypot(x3-x2,y3-y2);
    double dm=fmin(d12,fmin(d13,d23)); if(dm<dmin)dmin=dm;
    if(steps>5000000){fprintf(stderr,"too many steps\n");return 3;}
  }
  printf("%ld %.6e %.6e %.6e\n",steps,hmin,hmax,dmin);
  for(int i=0;i<12;i++) out(cur_y+i);
  for(int i=0;i<12*ncols;i++) out(cur_c+i);
  return 0;
}
