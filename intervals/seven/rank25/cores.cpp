// Enumerate invertible positive cores without complete components.
// Ratio q + 7/10, 1 <= q <= 4, order at most q + 6.
// Compile with g++ -std=c++17 -O3 -Wall -Wextra cores.cpp -o cores
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
using namespace std;
using Z = long long;
constexpr int M=10, S=1<<M, P=65537;
int inv[P], q, m, h, d, n, uval[2*M], pval[2*M], b[2*M], sums[S], legal[S], k, rows[M];
Z partitions, primitive, covered, spanning, sets, feasible, ties, best, denom, second, denom2;
bool witnessed=false;
int bound[] = {0,1,1,2,3,6,14,32,76,195,521};

// Eliminate modulo P. All binary minors up to order 10 have magnitude <522,
// so full rank and signed determinant are recovered exactly.
// When solving B^t a = 1, Cramer's numerators are also binary determinants.
using Row=array<int,M+1>;
int reduce(Row *A, int height, bool solve, int *a){
 int det=1;
 for(int j=0;j<m;j++){
  int p=j;
  while(p<height && !A[p][j])++p;
  if(p==height)return 0;
  if(p!=j){ swap(A[p],A[j]); det=P-det; }
  det=Z(det)*A[j][j]%P;
  int s=inv[A[j][j]];
  for(int l=j;l<m+int(solve);l++)A[j][l]=Z(A[j][l])*s%P;
  for(int i=solve?0:j+1;i<height;i++)if(i!=j && A[i][j]){
   int w=A[i][j];
   for(int l=j;l<m+int(solve);l++)A[i][l]=(A[i][l]+Z(P-w)*A[j][l])%P;
  }
 }
 if(!solve)return 1;
 det=min(det,P-det);
 assert(det<=bound[m] && det%d==0);
 for(int i=0;i<m;i++){
  int t=Z(det)*A[i][m]%P;
  a[i]=t>P/2?t-P:t;
  assert(abs(a[i])<=bound[m]);
 }
 return det;
}

void evaluate(){
 sets++;
 int seen=0, twice=0;
 for(int i=0;i<m;i++){ twice|=seen&rows[i]; seen|=rows[i]; }
 if(twice!=(1<<m)-1)return;
 Row A[M]{};
 int a[M];
 for(int j=0;j<m;j++){
  for(int i=0;i<m;i++)A[j][i]=rows[i]>>j&1;
  A[j][m]=1;
 }
 int t=reduce(A,m,true,a);
 if(!t)return;
 for(int i=0;i<m;i++)if(a[i]<=0)return;
 for(int i=0;i<m;i++){
  assert(sums[rows[i]]==d);
  int s=0;
  for(int j=0;j<m;j++)if(rows[j]>>i&1)s+=a[j];
  assert(s==t);
 }
 assert(accumulate(a,a+m,0)*d==n*t);
 feasible++;
 Z score=0, scale=Z(d)*d*t*t;
 for(int i=0;i<m;i++)for(int j=0;j<m;j++){
  Z z=sums[rows[i]&rows[j]];
  score+=z*z*a[i]*a[j];
 }
 assert(score*10000<=(10000*q+2566)*scale);
 if(score*10000==(10000*q+2566)*scale){
  ties++;
  // Sorted columns, then rows ordered by increasing mask.
  const int expected_b[]={1,1,1,1,3,3,7};
  const int expected_r[]={63,71,75,77,78,80,96};
  const int expected_a[]={7,1,1,1,1,3,3};
  assert(q==1&&m==7&&d==10);
  for(int i=0;i<m;i++){
   assert(b[i]==expected_b[i]&&rows[i]==expected_r[i]);
   assert(10*a[i]==t*expected_a[i]);
  }
 }
 if(score*10000!=(10000*q+2566)*scale){
  assert(score*10000<=(10000*q+2546)*scale);
  if(__int128(score)*denom2>__int128(second)*scale){
   Z g=gcd(score,scale);second=score/g;denom2=scale/g;
  }
  if(q==1&&m==7&&d==10&&t==10){
   const int other_b[]={1,1,1,2,2,3,7};
   const int other_r[]={63,71,73,74,81,84,96};
   const int other_a[]={7,1,1,2,1,2,3};
   if(equal(b,b+m,other_b)&&equal(rows,rows+m,other_r)&&equal(a,a+m,other_a)){
    assert(score==12546);witnessed=true;
   }
  }
 }
 if(__int128(score)*denom>__int128(best)*scale){
  Z g=gcd(score,scale);best=score/g;denom=scale/g;
 }
}

void choose(int depth,int low){
 if(depth==m){evaluate();return;}
 for(int pos=low;pos<=k-m+depth;pos++){
  rows[depth]=legal[pos];choose(depth+1,pos+1);
 }
}

void test(int u,int p){
 int ix=0;
 for(int i=0;i<u;i++)b[ix++]=uval[i];
 for(int i=0;i<p;i++){ b[ix++]=pval[i]; b[ix++]=d-pval[i]; }
 while(ix<m)b[ix++]=d/2;
 partitions++;
 int g=d;for(int i=0;i<m;i++)g=gcd(g,b[i]);
 if(g>1)return;
 primitive++;
 sort(b,b+m);
 k=0;int seen=0,twice=0;
 for(int x=1;x<(1<<m);x++){
  sums[x]=sums[x&(x-1)]+b[__builtin_ctz(x)];
  if(sums[x]==d){legal[k++]=x;twice|=seen&x;seen|=x;}
 }
 if(twice!=(1<<m)-1||k<m)return;
 covered++;
 Row A[S]{};
 for(int i=0;i<k;i++)for(int j=0;j<m;j++)A[i][j]=legal[i]>>j&1;
 if(!reduce(A,k,false,nullptr))return;
 spanning++;
 choose(0,0);
}

void pairs(int u,int p,int i,int low){
 assert(0<=i&&i<=p&&2*p+u<=M);
 if(i==p){test(u,p);return;}
 for(int x=low;2*x<d;x++){pval[i]=x;pairs(u,p,i+1,x);}
}

void singles(int u,int p,int i,int low,int sum){
 assert(0<=i&&i<=u&&u<=M);
 if(i==u){if(!sum)pairs(u,p,0,1);return;}
 for(int x=max(low,sum-(u-i-1)*(d-1));x*(u-i)<=sum&&x<d;x++){
  if(x*2==d)continue;
  bool ok=true;
  for(int j=0;j<i;j++)if(uval[j]+x==d)ok=false;
  if(ok){uval[i]=x;singles(u,p,i+1,x,sum-x);}
 }
}

int main(){
 // P is prime, and the following recurrence computes all nonzero inverses.
 inv[1]=1;
 for(int i=2;i<P;i++){inv[i]=P-Z(P/i)*inv[P%i]%P;assert(Z(i)*inv[i]%P==1);}
 cout<<"q m h generated primitive covered spanning sets feasible ties maxPhi maxNonEuclidean"<<endl;
 for(q=1;q<=4;q++)for(m=2*q+2;m<=q+6;m++){
  for(h=1;h*max(10,10*q-3)<=bound[m];h++){
   d=10*h;n=(10*q+7)*h;
   partitions=primitive=covered=spanning=sets=feasible=ties=best=second=0;denom=denom2=1;
   int lim=min(m,3*(m*d-2*n)/d);
   for(int u=1;u<=lim;u++)for(int p=0;2*p+u<=m;p++)
    singles(u,p,0,1,n-(m-u)*d/2);
   cout<<q<<" "<<m<<" "<<h<<" "<<partitions<<" "<<primitive<<" "<<covered<<" "
       <<spanning<<" "<<sets<<" "<<feasible<<" "<<ties<<" "<<best<<"/"<<denom<<" "<<second<<"/"<<denom2<<endl;
  }
 }
 assert(witnessed);
}
