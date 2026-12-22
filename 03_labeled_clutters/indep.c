/* Independent verifier: labelled clutters with n members on s points.
   Coverage: some minimum-size member is relabelled to {0,..,k-1}.
   Conditions: member size >= 2, antichain, each point in between 1 and n-1 members, connected.
   For every full-support vertex x of Q(R) it certifies P_R(x) > phi_n = n/(2(n-1))
   by an exact integer test on a rounded LP packing; other vertices are written to a file.
   Usage: indep n s part nparts outfile                                                  */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll; typedef __int128 i128;
static int n,s,part,nparts; static FILE *out;
static int cand[300],nc; static int mem[16];
static ll nclut=0,nvert=0,ncert=0,nflag=0;
static ll gcdll(ll a,ll b){if(a<0)a=-a;if(b<0)b=-b;while(b){ll t=a%b;a=b;b=t;}return a;}
static int popc(int x){return __builtin_popcount(x);}

/* exact solve of Z X = D*1 by fraction-free elimination; rows are bitmasks over s points */
static int solve(int *rows,ll *X,ll *Dout){
  ll a[8][9]; int i,j,k;
  for(i=0;i<s;i++){for(j=0;j<s;j++)a[i][j]=(rows[i]>>j)&1; a[i][s]=1;}
  ll prev=1;
  for(k=0;k<s;k++){
    int p=-1; for(i=k;i<s;i++) if(a[i][k]){p=i;break;}
    if(p<0) return 0;
    if(p!=k) for(j=0;j<=s;j++){ll t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;}
    for(i=k+1;i<s;i++){ for(j=k+1;j<=s;j++){ i128 v=(i128)a[k][k]*a[i][j]-(i128)a[i][k]*a[k][j]; a[i][j]=(ll)(v/prev);} a[i][k]=0; }
    prev=a[k][k];
  }
  ll D=a[s-1][s-1]; if(D==0) return 0;
  for(i=s-1;i>=0;i--){ i128 z=(i128)D*a[i][s]; for(j=i+1;j<s;j++) z-=(i128)a[i][j]*X[j];
    if(z%a[i][i]!=0){fprintf(stderr,"inexact\n");exit(2);} X[i]=(ll)(z/a[i][i]); }
  if(D<0){D=-D;for(i=0;i<s;i++)X[i]=-X[i];}
  /* substitution check */
  for(i=0;i<s;i++){ ll t=0; for(j=0;j<s;j++) if((rows[i]>>j)&1) t+=X[j]; if(t!=D){fprintf(stderr,"subst fail\n");exit(3);} }
  ll g=D; for(i=0;i<s;i++) g=gcdll(g,X[i]); for(i=0;i<s;i++) X[i]/=g; D/=g;
  *Dout=D; return 1;
}

/* dense primal simplex, Bland's rule: max sum y_T s.t. sum_{T ni j} y_T <= b_j, y>=0 */
static int nT; static int Tm[300];
static double lp(const double *b,double *y){
  int m=s, N=nT; static double t[9][320]; int basis[9]; int i,j;
  for(i=0;i<m;i++){ for(j=0;j<N;j++) t[i][j]=(Tm[j]>>i)&1; for(j=0;j<m;j++) t[i][N+j]=(i==j); t[i][N+m]=b[i]; basis[i]=N+i; }
  for(j=0;j<N;j++) t[m][j]=-1.0; for(j=N;j<=N+m;j++) t[m][j]=0;
  for(int it=0;it<5000;it++){
    int e=-1; for(j=0;j<N+m;j++) if(t[m][j]<-1e-12){e=j;break;}
    if(e<0) break;
    int l=-1; double best=1e300;
    for(i=0;i<m;i++) if(t[i][e]>1e-12){ double r=t[i][N+m]/t[i][e]; if(r<best-1e-15||(fabs(r-best)<=1e-15&&l>=0&&basis[i]<basis[l])){best=r;l=i;} }
    if(l<0) return 1e300;
    double pv=t[l][e]; for(j=0;j<=N+m;j++) t[l][j]/=pv;
    for(i=0;i<=m;i++) if(i!=l&&t[i][e]!=0){ double f=t[i][e]; for(j=0;j<=N+m;j++) t[i][j]-=f*t[l][j]; }
    basis[l]=e;
  }
  for(j=0;j<N;j++) y[j]=0; for(i=0;i<m;i++) if(basis[i]<N) y[basis[i]]=t[i][N+m];
  return t[m][N+m];
}

static void process(void){
  int i,j; nclut++;
  /* minimal transversals */
  nT=0;
  for(int t=1;t<(1<<s);t++){ int ok=1; for(i=0;i<n;i++) if(!(t&mem[i])){ok=0;break;} if(!ok) continue;
    int mn=1; for(j=0;j<s&&mn;j++) if((t>>j)&1){ int u=t&~(1<<j); int tr=1; for(i=0;i<n;i++) if(!(u&mem[i])){tr=0;break;} if(tr) mn=0; }
    if(mn) Tm[nT++]=t; }
  ll seenX[80][8], seenD[80]; int nseen=0;
  int idx[8]; for(i=0;i<s;i++) idx[i]=i;
  while(1){
    int rows[8]; for(i=0;i<s;i++) rows[i]=mem[idx[i]];
    ll X[8],D;
    if(solve(rows,X,&D)){
      int pos=1; for(i=0;i<s;i++) if(X[i]<=0) pos=0;
      if(pos){ for(i=0;i<n&&pos;i++){ ll t=0; for(j=0;j<s;j++) if((mem[i]>>j)&1) t+=X[j]; if(t<D) pos=0; } }
      if(pos){ int dup=0; for(int q=0;q<nseen&&!dup;q++){ if(seenD[q]!=D) continue; int e=1; for(j=0;j<s;j++) if(seenX[q][j]!=X[j]) e=0; if(e) dup=1; }
        if(!dup){ for(j=0;j<s;j++) seenX[nseen][j]=X[j]; seenD[nseen++]=D; nvert++;
          double b[8],y[300]; for(j=0;j<s;j++) b[j]=(double)X[j]/(double)D;
          double val=lp(b,y);
          /* exact certificate */
          ll q[300]; i128 Q=0; i128 L[8]; for(j=0;j<s;j++) L[j]=0;
          for(int u=0;u<nT;u++){ double v=y[u]; if(!(v>0)||v>10) v=0; q[u]=(ll)floor(v*1099511627776.0); Q+=q[u]; for(j=0;j<s;j++) if((Tm[u]>>j)&1) L[j]+=q[u]; }
          int ok=(Q>0);
          for(j=0;j<s&&ok;j++) if(L[j]>0){ if(!((i128)2*(n-1)*X[j]*Q > (i128)n*D*L[j])) ok=0; }
          if(ok) ncert++;
          else { nflag++; fprintf(out,"%.12f D=%lld X=",val,D); for(j=0;j<s;j++) fprintf(out,"%lld,",X[j]); fprintf(out," M="); for(i=0;i<n;i++) fprintf(out,"%d,",mem[i]); fprintf(out,"\n"); }
        } }
    }
    int k=s-1; while(k>=0&&idx[k]==n-s+k) k--; if(k<0) break; idx[k]++; for(j=k+1;j<s;j++) idx[j]=idx[j-1]+1;
  }
}

static int connected(void){ int seen=1, ch=1; while(ch){ch=0; for(int i=0;i<n;i++) if((mem[i]&seen)&&(mem[i]&~seen)){seen|=mem[i];ch=1;}} return seen==(1<<s)-1; }

static ll leafcount=0;
static void rec(int depth,int start){
  if(depth==n){
    int deg[8]={0}; for(int i=0;i<n;i++) for(int j=0;j<s;j++) if((mem[i]>>j)&1) deg[j]++;
    for(int j=0;j<s;j++) if(deg[j]<1||deg[j]>n-1) return;
    if(!connected()) return;
    process(); return; }
  for(int c=start;c<=nc-(n-depth);c++){
    int m=cand[c], ok=1;
    for(int i=0;i<depth;i++){ int a=mem[i]; if((a&m)==a||(a&m)==m){ok=0;break;} }
    if(!ok) continue;
    if(depth==1){ if((leafcount++)%nparts!=part) continue; }
    mem[depth]=m; rec(depth+1,c+1);
  }
}

int main(int argc,char**argv){
  n=atoi(argv[1]); s=atoi(argv[2]); part=atoi(argv[3]); nparts=atoi(argv[4]); out=fopen(argv[5],"w");
  for(int k=2;k<=s;k++){
    int M0=(1<<k)-1; nc=0;
    for(int sz=k;sz<=s;sz++) for(int m=1;m<(1<<s);m++) if(popc(m)==sz&&m!=M0&&(m&M0)!=M0&&(m&M0)!=m) cand[nc++]=m;
    mem[0]=M0; rec(1,0);
  }
  printf("n=%d s=%d part=%d/%d clutters=%lld vertices=%lld certified=%lld flagged=%lld\n",n,s,part,nparts,nclut,nvert,ncert,nflag);
  fclose(out); return 0;
}
