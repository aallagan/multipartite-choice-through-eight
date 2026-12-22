/* For each connected NR-row clutter (genbg graph6: columns 0..s-1, rows s..s+7),
   enumerate vertices x of Q = {x>=0 : x(R)>=1} with full support,
   solve P(x) = max fractional packing of minimal transversals under capacities x,
   use exact integer vertex solves and strict packing certificates;
   send all uncertified vertices to the exact rational fallback. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <limits.h>
typedef long long ll;
#ifndef NR
#define NR 8
#endif
#define MAXS 8
#define MAXT 80
static const double TARGET = (double)NR/(2.0*(NR-1));
static double tab[MAXS+1][MAXT+MAXS+1];
static int bas[MAXS];

static ll gcdll(ll a, ll b){ if(a<0)a=-a; if(b<0)b=-b; while(b){ll t=a%b;a=b;b=t;} return a; }

/* maximize sum y s.t. A y <= cap, y>=0 ; A columns given as bitmasks over m rows */
static int simplex(int m, int n, const int *T, const double *cap, double *y){
  int W = n+m, R = W; /* rhs column index */
  for(int i=0;i<m;i++){ for(int j=0;j<=W;j++) tab[i][j]=0.0;
    for(int k=0;k<n;k++) tab[i][k] = (T[k]>>i)&1;
    tab[i][n+i]=1.0; tab[i][R]=cap[i]; bas[i]=n+i; }
  for(int j=0;j<=W;j++) tab[m][j]=0.0; for(int k=0;k<n;k++) tab[m][k]=-1.0;
  for(int it=0; it<1000; it++){
    int e=-1; double best=-1e-11;
    for(int j=0;j<W;j++) if(tab[m][j]<best){best=tab[m][j]; e=j;}
    if(e<0){ for(int k=0;k<n;k++) y[k]=0; for(int i=0;i<m;i++) if(bas[i]<n) y[bas[i]] = tab[i][R]>0?tab[i][R]:0; return 0; }
    int l=-1; double rmin=1e300;
    for(int i=0;i<m;i++) if(tab[i][e]>1e-11){ double r=tab[i][R]/tab[i][e];
      if(r<rmin-1e-14 || (fabs(r-rmin)<=1e-14 && l>=0 && bas[i]<bas[l])){rmin=r;l=i;} }
    if(l<0) return 2; /* unbounded: impossible */
    double pv=tab[l][e]; for(int j=0;j<=W;j++) tab[l][j]/=pv;
    for(int i=0;i<=m;i++) if(i!=l && tab[i][e]!=0.0){ double f=tab[i][e]; for(int j=0;j<=W;j++) tab[i][j]-=f*tab[l][j]; }
    bas[l]=e;
  }
  return 1; /* iteration cap */
}

/* Bareiss elimination on the augmented integer matrix, followed by exact
   back substitution. Every nonzero pivot is decided in integer arithmetic.
   D is the absolute determinant and X/D the solution. */
static void die(const char *msg){ fprintf(stderr,"%s\n",msg); exit(3); }
static ll checked(__int128 n){ if(n<LLONG_MIN || n>LLONG_MAX) die("INTEGER_OVERFLOW"); return (ll)n; }
static ll divexact(__int128 n,ll d){ if(!d || n%d) die("NONEXACT_DIVISION"); return checked(n/d); }
static ll solve(int s, const int *rows, ll *X){
  ll a[MAXS][MAXS+1], prev=1;
  for(int i=0;i<s;i++){ for(int j=0;j<s;j++) a[i][j]=(rows[i]>>j)&1; a[i][s]=1; }
  for(int k=0;k<s-1;k++){
    int p=k; while(p<s && a[p][k]==0) p++;
    if(p==s) return 0;
    if(p!=k) for(int j=k;j<=s;j++){ll z=a[k][j];a[k][j]=a[p][j];a[p][j]=z;}
    ll pivot=a[k][k];
    for(int i=k+1;i<s;i++){
      for(int j=k+1;j<=s;j++) a[i][j]=divexact((__int128)pivot*a[i][j]-(__int128)a[i][k]*a[k][j],prev);
      a[i][k]=0;
    }
    prev=pivot;
  }
  ll D=a[s-1][s-1]; if(!D) return 0;
  for(int i=s-1;i>=0;i--){
    __int128 z=(__int128)D*a[i][s];
    for(int j=i+1;j<s;j++) z-=(__int128)a[i][j]*X[j];
    X[i]=divexact(z,a[i][i]);
  }
  if(D<0){D=checked(-(__int128)D); for(int i=0;i<s;i++) X[i]=checked(-(__int128)X[i]);}
  for(int i=0;i<s;i++){__int128 sum=0; for(int j=0;j<s;j++) if((rows[i]>>j)&1) sum+=X[j]; if(sum!=D) die("SOLVE_FAIL");}
  return D;
}

/* q is only a proposed nonnegative integer vector.  No accuracy assumption
   on the floating-point simplex or its conversion to q is needed.
   With L_j=sum_{T contains j}q_T, Q=sum_T q_T, capacities X_j/D,
   Q*min_{L_j>0} X_j/(D*L_j) is a feasible packing weight.
   Strict inequalities certify > NR/(2*(NR-1)); otherwise use exact fallback.
   For this bounded domain all products below fit signed 128-bit integers:
   q_T <= 10^12, at most 80 terms, 8-by-8 0/1 minors < 100.
*/
static int strict_cert(int s,int nt,const int *T,const double *y,const ll *key){
  ll Q=0,L[MAXS]={0};
  for(int k=0;k<nt;k++){
    if(!isfinite(y[k]) || y[k]<0 || y[k]>1000) return 0;
    ll q=llround(1e9*y[k]); if(q<0 || q>1000000000000LL) return 0;
    Q+=q; for(int j=0;j<s;j++) if((T[k]>>j)&1) L[j]+=q;
  }
  if(!Q) return 0;
  for(int j=0;j<s;j++) if(L[j]>0 && (__int128)2*(NR-1)*key[j+1]*Q <= (__int128)NR*key[0]*L[j]) return 0;
  return 1;
}

int main(int argc, char **argv){
  FILE *flag = fopen(argc>1?argv[1]:"flagged.txt","w");
  if(!flag) die("FLAG_OPEN_FAIL");
  char line[256];
  ll ngraph=0, nvert=0, ncert=0, ntie=0, nbelow=0, nfail=0;
  double vmin=1e9; char vmin_g6[256]=""; 
  while(fgets(line,sizeof line,stdin)){
    int len=strlen(line); while(len&&(line[len-1]=='\n'||line[len-1]=='\r')) line[--len]=0;
    int n=line[0]-63, s=n-NR;
    if(s<3 || s>NR || s>MAXS || len!=1+(n*(n-1)/2+5)/6) die("BAD_GRAPH6_LENGTH");
    for(int i=0;i<len;i++) if((unsigned char)line[i]<63 || (unsigned char)line[i]>126) die("BAD_GRAPH6_CHAR");
    ngraph++;
    int rows[NR]; memset(rows,0,sizeof rows);
    int bit=0; 
    for(int j=1;j<n;j++) for(int i=0;i<j;i++){ int byte=1+bit/6, off=5-bit%6; bit++;
      if(((line[byte]-63)>>off)&1){ if(i<s && j>=s) rows[j-s]|=1<<i; else die("NONBIPARTITE_INPUT"); } }
    /* minimal transversals */
    int full=1<<s; static unsigned char tr[1<<MAXS]; int T[MAXT]; int nt=0;
    for(int msk=0;msk<full;msk++){ int ok=1; for(int r=0;r<NR;r++) if(!(msk&rows[r])){ok=0;break;} tr[msk]=ok; }
    for(int msk=1;msk<full;msk++) if(tr[msk]){ int mn=1; for(int j=0;j<s;j++) if(((msk>>j)&1) && tr[msk^(1<<j)]){mn=0;break;} if(mn){ if(nt>=MAXT){fprintf(stderr,"MAXT\n");exit(4);} T[nt++]=msk; } }
    /* vertices: choose s rows */
    ll seenX[70][MAXS+1]; int nseen=0;
    for(int sub=0; sub<(1<<NR); sub++){ if(__builtin_popcount(sub)!=s) continue;
      int br[MAXS], k=0; for(int r=0;r<NR;r++) if((sub>>r)&1) br[k++]=rows[r];
      ll X[MAXS]; ll D=solve(s,br,X); if(D==0) continue;
      int pos=1; for(int j=0;j<s;j++) if(X[j]<=0){pos=0;break;} if(!pos) continue;
      int feas=1; for(int r=0;r<NR;r++){ ll t=0; for(int j=0;j<s;j++) if((rows[r]>>j)&1) t+=X[j]; if(t<D){feas=0;break;} } if(!feas) continue;
      ll g=D; for(int j=0;j<s;j++) g=gcdll(g,X[j]); ll key[MAXS+1]; key[0]=D/g; for(int j=0;j<s;j++) key[j+1]=X[j]/g;
      int dup=0; for(int q=0;q<nseen;q++){ if(!memcmp(seenX[q],key,sizeof(ll)*(s+1))){dup=1;break;} } if(dup) continue;
      memcpy(seenX[nseen++],key,sizeof(ll)*(s+1)); nvert++;
      double cap[MAXS]; for(int j=0;j<s;j++) cap[j]=(double)key[j+1]/(double)key[0];
      double y[MAXT]; int st=simplex(s,nt,T,cap,y);
      double v=-1;
      if(st==0){ double tot=0, rmax=0; double load[MAXS]={0};
        for(int q=0;q<nt;q++){ tot+=y[q]; for(int j=0;j<s;j++) if((T[q]>>j)&1) load[j]+=y[q]; }
        for(int j=0;j<s;j++){ double r=load[j]/cap[j]; if(r>rmax) rmax=r; }
        v = rmax>0 ? tot/rmax : 0; }
      if(st!=0) nfail++;
      if(v>=0 && v<vmin){ vmin=v; strcpy(vmin_g6,line); }
      if(st==0 && strict_cert(s,nt,T,y,key)) ncert++;
      else { if(st==0 && v>TARGET-1e-9) ntie++; else nbelow++;
        fprintf(flag,"%s %d %.15f D=%lld X=",line,st,v,key[0]); for(int j=0;j<s;j++) fprintf(flag,"%lld%c",key[j+1],j+1<s?',':'\n'); }
    }
  }
  if(ferror(stdin)) die("INPUT_READ_FAIL");
  if(ferror(flag)) die("FLAG_WRITE_FAIL");
  if(fclose(flag)) die("FLAG_CLOSE_FAIL");
  printf("graphs=%lld vertices=%lld strict_certified=%lld near_ties=%lld other_flagged=%lld lpfail=%lld diagnostic_vmin=%.15f at %s\n",ngraph,nvert,ncert,ntie,nbelow,nfail,vmin,vmin_g6);
  return 0;
}
