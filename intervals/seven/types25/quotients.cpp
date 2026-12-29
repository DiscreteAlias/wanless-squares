/* N=q+7/10. Enumerate all possible reduced invertible matrices up to 8 rows.
   No external input. Compile with g++ -std=c++17 -O3 quotients.cpp -o quotients. */
#include <algorithm>
#include <cassert>
#include <iostream>
#include <iomanip>
#include <numeric>
using namespace std;
using Z=long long;
int m,h,d,n,k,q;
int b[8],a[8],subset[256],val[256],rows[8];
Z count0,count1,count2,solved,valid,best,bestAll,ties,positive;
int bestRows[8],bestB[8],bestA[8];

// Fraction-free elimination. A has m columns and optionally an extra column.
Z eliminate(Z A[][9],int N,int cols){
 Z div=1;
 for(int i=0;i<m;i++){
  int p=i;
  while(p<N&&!A[p][i]) p++;
  if(p==N)return 0;
  if(p!=i) for(int j=0;j<cols;j++) swap(A[p][j],A[i][j]);
  for(int r=i+1;r<N;r++){
   for(int c=i+1;c<cols;c++){
    Z v=A[r][c]*A[i][i]-A[r][i]*A[i][c];
    assert(v%div==0);
    A[r][c]=v/div;
   }
   A[r][i]=0;
  }
  div=A[i][i];
 }
 return abs(div);
}
// Complete blocks are single row and column types. Complementation preserves types.
bool euclid(int rm,int cm,int N,int D,bool flip){
 if(D==0){
  for(int i=0;i<m;i++)if((rm>>i)&1)if((rows[i]^(flip?cm:0))&cm)return false;
  return true;
 }
 if(N<2*D)return euclid(rm,cm,N,N-D,!flip);
 for(int i=0;i<m;i++)if((rm>>i)&1)if(a[i]==D){
  int mask=(rows[i]^(flip?cm:0))&cm;
  for(int j=0;j<m;j++)if(mask==(1<<j)&&b[j]==D){
   for(int l=0;l<m;l++)if((rm>>l)&1)if(l!=i&&(((rows[l]>>j)&1)!=flip))return false;
   return euclid(rm^(1<<i),cm^mask,N-D,D,flip);
  }
 }
 return false;
}
void solve(){
 solved++;
 Z A[8][9];
 for(int i=0;i<m;i++){
  for(int j=0;j<m;j++)A[i][j]=(rows[j]>>i)&1;
  A[i][m]=d;
 }
 if(eliminate(A,m,m+1)!=d)return;
 for(int i=m-1;i>=0;i--){
  Z v=A[i][m];
  for(int j=i+1;j<m;j++)v-=A[i][j]*a[j];
  assert(v%A[i][i]==0);
  v/=A[i][i];
  if(v<=0)return;
  a[i]=v;
 }
 assert(accumulate(a,a+m,0)==n);
 for(int j=0;j<m;j++){
  int col=0;
  for(int i=0;i<m;i++)col+=a[i]*((rows[i]>>j)&1);
  assert(col==d);
 }
 Z phi=0;
 for(int i=0;i<m;i++)for(int j=0;j<m;j++){
  Z c=val[rows[i]&rows[j]];
  phi+=a[i]*a[j]*c*c;
 }
 positive++;
 assert(phi<=(q*10000LL+2566)*h*h*h*h);
 if(phi==(q*10000LL+2566)*h*h*h*h){
  ties++;
  assert(euclid((1<<m)-1,(1<<m)-1,n,d,false));
 }
 bestAll=max(bestAll,phi);
 int reach=rows[0];
 for(int t=0;t<m;t++)for(int i=0;i<m;i++)if(rows[i]&reach)reach|=rows[i];
 if(reach!=(1<<m)-1)return;
 valid++;
 assert(phi<(q*10000LL+2566)*h*h*h*h);
 if(phi>best){
  best=phi;
  copy(rows,rows+m,bestRows);copy(a,a+m,bestA);copy(b,b+m,bestB);
 }
}
void choose(int i,int low){
 if(i==m){solve();return;}
 for(int p=low;p<=k-m+i;p++){rows[i]=subset[p];choose(i+1,p+1);}
}
void test(){
 count0++;
 k=0;
 for(int s=1;s<1<<m;++s){
  val[s]=val[s&(s-1)]+b[__builtin_ctz(s)];
  if(val[s]==d)subset[k++]=s;
 }
 if(k<m)return;
 count1++;
 Z A[256][9];
 for(int i=0;i<k;i++)for(int j=0;j<m;j++)A[i][j]=(subset[i]>>j)&1;
 if(!eliminate(A,k,m))return;
 count2++;
 choose(0,0);
}
void gen(int i,int low,int sum){
 if(i==m){if(!sum)test();return;}
 for(int x=max(low,sum-(m-i-1)*d);x*(m-i)<=sum&&x<=d;x++){
  b[i]=x; gen(i+1,x,sum-x);
 }
}
int main(){
 cout<<"q m h partitions enough full_rank row_sets valid ties connected best_connected_phi best_any_phi ceiling"<<endl;
 for(q=2;q<=7;q++)for(m=7;m<=8;m++)for(h=1;h*(10*q-3)<=(m==7?32:76);h++){
  d=10*h;n=(10*q+7)*h; count0=count1=count2=solved=positive=ties=valid=best=bestAll=0;
  gen(0,1,n);
  cout<<q<<" "<<m<<" "<<h<<" "<<count0<<" "<<count1<<" "<<count2<<" "<<solved<<" "<<positive<<" "<<ties<<" "<<valid<<" "<<best<<" "<<bestAll<<" "<<(q*10000LL+2566)*h*h*h*h<<endl;
  if(best){
   cout<<"row masks";for(int i=0;i<m;i++)cout<<" "<<bestRows[i];cout<<endl;
   cout<<"row weights";for(int i=0;i<m;i++)cout<<" "<<bestA[i];cout<<endl;
   cout<<"column weights";for(int i=0;i<m;i++)cout<<" "<<bestB[i];cout<<endl;
  }
 }
}
