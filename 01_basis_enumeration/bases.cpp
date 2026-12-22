// Exact search over tight square bases. Compile with g++ -O3 -std=c++17 -fopenmp.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using ll=long long;
int s,all,maximumN=8;
int pc(int x){return __builtin_popcount(x);}
int bit(int x){return __builtin_ctz(x);}
struct Bits{
 unsigned long long w[4]{};
 void add(int r){w[r>>6]|=1ULL<<(r&63);}

 Bits operator&(const Bits& b)const{Bits c; for(int i=0;i<4;i++) c.w[i]=w[i]&b.w[i]; return c;}
};
#define EACH(r,B) for(int wi##r=0;wi##r<4;wi##r++) for(auto ww##r=(B).w[wi##r];ww##r;ww##r&=ww##r-1) if(int r=64*wi##r+__builtin_ctzll(ww##r))
int key(int r){return pc(r)*256+r;}
Bits canon[256],afterRow[256][256];
int smallest(int cuts,int r){
 int m=0;
 for(int i=0;i<s;){
  int j=i+1; while(j<s && !(cuts>>(j-1)&1)) j++;
  m|=((1<<pc(r&((1<<j)-(1<<i))))-1)<<i;
  i=j;
 }
 return m;
}
int split(int r){return (r^(r>>1))&(all>>1);}
void init(){
 all=(1<<s)-1;
 for(int c=0;c<1<<(s-1);c++){
  canon[c]={};
  for(int r=1;r<all;r++){
   afterRow[c][r]={};
   if(pc(r)<2||smallest(c,r)!=r)continue;
   canon[c].add(r);
   for(int t=1;t<all;t++)
    if((r&t)!=r && (r&t)!=t && key(smallest(c,t))>=key(r))afterRow[c][r].add(t);
  }
 }
}
// Affine parametrization using the nonpivot variables, scaled by d.
// At a leaf the last column contains the Cramer numerators.
struct Space{
 int a[8][9]{},d,freeMask;
 void start(){
  memset(a,0,sizeof a);freeMask=all;d=1;
  for(int i=0;i<s;i++)a[i][i]=1;
 }
 bool impose(int r,Space& b)const{
  int h[9]={};h[s]=-d;
  for(int t=r;t;t&=t-1)for(int j=0;j<=s;j++)h[j]+=a[bit(t)][j];
  int p=freeMask;while(p&&!h[bit(p)])p&=p-1;
  if(!p)return false;
  int k=bit(p),u=h[k];b.freeMask=freeMask^(1<<k);b.d=abs(u);
  int den=u<0?-d:d;
  for(int i=0;i<s;i++){
   int coeff=a[i][k];
   int v=(a[i][s]*u-coeff*h[s])/den;
   b.a[i][s]=v;
   if(!b.freeMask){if(v<=0||v>=b.d)return false;continue;}
   int lo=v,hi=v;
   for(int j=0;j<s;j++){
    int z=(a[i][j]*u-coeff*h[j])/den;
    b.a[i][j]=z;
    if(z>0)hi+=z;else lo+=z;
   }
   if(hi<=0||lo>=b.d)return false;
  }
  return true;
 }
};
// Stable sorting within blocks minimizes a mask while fixing earlier rows.
unsigned char permuteMask[128][256][256],mn[128][256];
void prepare(){
 for(int c=0;c<1<<(s-1);c++)for(int r=1;r<all;r++){
  mn[c][r]=smallest(c,r);
  if(mn[c][r]==r)continue;
  int p[8],k=0;
  for(int i=0;i<s;){
   int j=i+1;while(j<s && !(c>>(j-1)&1))j++;
   for(int b:{1,0})for(int l=i;l<j;l++)if((r>>l&1)==b)p[l]=1<<k++;
   i=j;
  }
  auto tr=permuteMask[c][r];tr[0]=0;
  for(int t=1;t<=all;t++)tr[t]=tr[t&(t-1)]|p[bit(t)];
 }
}
// Does a reordering give a lexicographically earlier tuple?
bool earlier(const int *target,const int *a,int n,int c=0){
 if(!n)return false;
 int r=target[0],tie=0;
 for(int i=0;i<n;i++){
  if(pc(a[i])>pc(r))continue;
  int z=mn[c][a[i]];
  if(key(z)<key(r))return true;
  if(z==r)tie|=1<<i;
 }
 if(!tie||n==1)return false;
 for(;tie;tie&=tie-1){
  int i=bit(tie),b[9],k=0;
  auto tr=permuteMask[c][a[i]];
  for(int j=0;j<n;j++)if(j!=i)b[k++]=(a[i]==r?a[j]:tr[a[j]]);
  if(earlier(target+1,b,n-1,c|split(r)))return true;
 }
 return false;
}
struct Value{
 int p=2,q=1;
 bool operator<(Value v)const{return ll(p)*v.q<ll(v.p)*q;}
 bool operator==(Value v)const{return ll(p)*v.q==ll(v.p)*q;}
};
struct Stats{
 ll count=0,equal=0,second=0;
 Value next;
 string example;
 set<string> flags;
 void merge(const Stats& b){
  count+=b.count;equal+=b.equal;
  flags.insert(b.flags.begin(),b.flags.end());
  if(b.next<next){next=b.next;second=0;example=b.example;}
  if(next==b.next)second+=b.second;
 }
};

// Minimal transversals form an antichain of size at most 70.
// Use subset enumeration with the row indices as coverage masks.
Value pack(const int *rows,int n,const int *X,int D){
 int col[8]={},hit[256]={},T[80],m=0;
 for(int j=0;j<n;j++)for(int r=rows[j];r;r&=r-1)col[bit(r)]|=1<<j;
 int want=(1<<n)-1;
 for(int i=1;i<=all;i++){
  hit[i]=hit[i&(i-1)]|col[bit(i)];
  if(hit[i]!=want)continue;
  int r=i;
  for(;r;r&=r-1)if(hit[i^(r&-r)]==want)break;
  if(!r){if(m>=70)abort();T[m++]=i;}
 }
 // Dictionary x_B = (b - A x_N)/d, objective (b_s - A_s x_N)/d.
 // Slack columns start basic. Bland's rule on both ties.
 int A[9][80],b[9],B[8],N[80],d=1;
 for(int i=0;i<s;i++){b[i]=X[i];B[i]=m+i;}
 b[s]=0;
 for(int j=0;j<m;j++){
  N[j]=j;
  for(int i=0;i<s;i++)A[i][j]=T[j]>>i&1;
  A[s][j]=-1;
 }
 for(;;){
  int k=-1;
  for(int j=0;j<m;j++)if(A[s][j]<0&&(k<0||N[j]<N[k]))k=j;
  if(k<0)break;
  int l=-1;
  for(int i=0;i<s;i++)if(A[i][k]>0){
   if(l<0){l=i;continue;}
   ll diff=ll(b[i])*A[l][k]-ll(b[l])*A[i][k];
   if(diff<0||(diff==0&&B[i]<B[l]))l=i;
  }
  if(l<0)abort();
  int u=A[l][k];
  for(int i=0;i<=s;i++)if(i!=l){
   int v=A[i][k];
   b[i]=(ll(u)*b[i]-ll(v)*b[l])/d;
   for(int j=0;j<m;j++)if(j!=k)A[i][j]=(u*A[i][j]-v*A[l][j])/d;
   A[i][k]=-v;
  }
  A[l][k]=d;d=u;swap(N[k],B[l]);
 }
 // Check both witnesses directly in the original problem, without pivots.
 int loads[8]={},cost[8]={},primal=0,dual=0;
 if(d<=0)abort();
 for(int i=0;i<s;i++){
  if(b[i]<0)abort();
  if(B[i]<m){
   primal+=b[i];
   for(int u=T[B[i]];u;u&=u-1)loads[bit(u)]+=b[i];
  }
 }
 for(int j=0;j<m;j++)if(N[j]>=m)cost[N[j]-m]=A[s][j];
 for(int i=0;i<s;i++){
  if(loads[i]>X[i]*d||cost[i]<0)abort();
  dual+=X[i]*cost[i];
 }
 for(int j=0;j<m;j++){
  int z=0;for(int u=T[j];u;u&=u-1)z+=cost[bit(u)];
  if(z<d)abort();
 }
 if(primal!=dual||dual!=b[s])abort();
 int g=gcd(b[s],d*D);
 return {b[s]/g,d*D/g};
}
struct Search{
 int rows[9]{},X[8]{},D;
 
 Stats data[10];
 string desc(int n){
  ostringstream a;a<<"R";
  for(int i=0;i<n;i++)a<<" "<<rows[i];
  a<<" X";for(int i=0;i<s;i++)a<<" "<<X[i];
  a<<" / "<<D;return a.str();
 }
 void extend(int n,int low){
  auto &o=data[n];o.count++;
  Value v=pack(rows,n,X,D),target=n==9?Value{5,9}:Value{n,2*(n-1)};
  if(v<target){cerr<<"FAIL "<<v.p<<"/"<<v.q<<" "<<desc(n)<<endl;abort();}
  if(v==target){o.equal++;o.flags.insert(desc(n));}
  else{
   if(n<=8 && v<Value{n-1,2*(n-2)})abort();
   if(v<o.next){o.next=v;o.second=0;o.example=desc(n);}
   if(v==o.next)o.second++;
  }
  if(n==maximumN)return;
  for(int r=low;r<all;r++){
   int i=0;for(;i<n;i++)if((r&rows[i])==rows[i]||(r&rows[i])==r)break;
   if(i<n)continue;
   int z=0;for(int u=r;u;u&=u-1)z+=X[bit(u)];
   if(z<D)continue;
   rows[n]=r;extend(n+1,r+1);
  }
 }
 void accept(const Space& b){

  for(int i=0;i<s;i++) X[i]=b.a[i][s];
  D=b.d;
  if(!earlier(rows,rows,s)){
   for(int i=0;i<s;i++){
    int z=0;for(int u=rows[i];u;u&=u-1)z+=X[bit(u)];
    if(z!=D)abort();
   }
   extend(s,1);
  }
 }
 void go(int l,int cuts,Bits avail,const Space& a){

  Bits choices=avail&canon[cuts];
  EACH(r,choices){
   Space b;
   if(!a.impose(r,b))continue;
   rows[l]=r;
   if(l+1==s)accept(b);
   else go(l+1,cuts|split(r),avail&afterRow[cuts][r],b);
  }
 }
};
int main(int argc,char**argv){
 if(argc==2)maximumN=stoi(argv[1]);
 if(maximumN<3||maximumN>9)return 1;
 for(s=3;s<=min(maximumN,8);s++){
  double t=omp_get_wtime();init();prepare();Space start;start.start();
  struct Job{Search w;Space a;Bits b;int cuts;};
  vector<Job> jobs;
  EACH(r,canon[0]){
   Space a;if(!start.impose(r,a))continue;
   int c=split(r);auto b=afterRow[0][r];auto choices=canon[c]&b;
   EACH(q,choices){
    Job j{};if(!a.impose(q,j.a))continue;
    j.cuts=c|split(q);j.b=b&afterRow[c][q];j.w.rows[0]=r;j.w.rows[1]=q;
    jobs.push_back(j);
   }
  }
  // Split once more for parallel balance when s >= 4.
  if(s>=4){
   vector<Job> next;
   for(auto &j:jobs){
    auto choices=j.b&canon[j.cuts];
    EACH(r,choices){
     Job h=j;if(!j.a.impose(r,h.a))continue;
     h.b=j.b&afterRow[j.cuts][r];h.cuts|=split(r);h.w.rows[2]=r;next.push_back(h);
    }
   }
   jobs.swap(next);
  }
  #pragma omp parallel for schedule(dynamic,1)
  for(int i=0;i<int(jobs.size());i++){
   auto &j=jobs[i];j.w.go(min(3,s-1),j.cuts,j.b,j.a);
  }
  for(int n=s;n<=maximumN;n++){
   Stats a;
   for(auto &j:jobs)a.merge(j.w.data[n]);

   if(!a.count)continue;
   cout<<"s="<<s<<" n="<<n<<" visits="<<a.count<<" equal="<<a.equal<<" next="<<a.next.p<<"/"<<a.next.q<<" multiplicity="<<a.second<<" "<<a.example<<endl;
   for(auto& v:a.flags)cout<<"  "<<v<<endl;
  }
  cerr<<"s="<<s<<" seconds="<<omp_get_wtime()-t<<endl;
 }
}
