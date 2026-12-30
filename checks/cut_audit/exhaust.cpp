#include <algorithm>
#include <array>
#include <cassert>
#include <vector>
#include <cstdio>
using namespace std;
using L=long long;
using M=array<int,8>;
int n,d,full;
int pc(int mask){return __builtin_popcount(mask);}
int tr(M a,int row,int col){
    int z=0;
    for(int i=row;i;i&=i-1)
    for(int j=row;j;j&=j-1) {
      int h=pc(a[__builtin_ctz(i)] & a[__builtin_ctz(j)] & col);
      z+=h*h;
    }
    return z;
}
int repair(const M& a,int r,int s,int m,int& switches){
    M b{},deg{};
    for(int i=0;i<n;i++)if(r>>i&1){
      b[i]=s&~a[i];
      for(int j=0;j<n;j++)deg[j]+=b[i]>>j&1;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if((b[i]>>j&1)&&pc(b[i])>m&&deg[j]>m) {
      b[i]^=1<<j;deg[j]--;
    }
    for(int i=0;i<n;i++)while(pc(b[i])>m){
      int j=0,k=0;
      while(j<n&&deg[j]<=m)j++;
      assert(j<n);
      while(k<n&&!(b[k]>>j&1))k++;
      assert(k<n&&pc(b[k])==m);
      int h=b[i]&~b[k];
      assert(h);
      h &= -h;
      assert(deg[__builtin_ctz(h)]==m);
      b[i]^=h;b[k]^=h|(1<<j);deg[j]--;switches++;
    }
    for(int i=0;i<n;i++){
      if(r>>i&1){assert(pc(b[i])==m);b[i]=s^b[i];}
      if(s>>i&1)assert(deg[i]==m);
    }
    return tr(b,r,s);
}
L cuts,eq,swcases,repeq,mats,grp,strict;
void test(const M& a,const M& at,int r,int s,int m,int total){
   ++cuts;
   int u=full^r,v=full^s;
   int cp=0,U=0,W=0,E=0,Lam=0,R=0;
   auto side=[&](const M& b,const M& bt,int rows,int cols) {
     for(int i=0;i<n;i++)if(rows>>i&1){
       int x=pc(b[i]&~cols);cp+=x;U+=x*x;E+=x*max(x-m,0);
       for(int z=0;z<n;z++)if((b[i]&~cols)>>z&1){
         int g=pc(bt[z]&rows);
         R+=x*g;W+=g;
       }
       for(int j=0;j<n;j++)if(rows>>j&1){
          Lam+=pc(b[i]&b[j]&~cols)*(d-pc(b[i]&b[j]&cols));
       }
     }
   };
   side(a,at,r,s);side(at,a,s,r);
   int c=cp/2;
   assert(cp==2*c&&Lam>=R);
   int D=tr(a,u,v);
   int diff=total-tr(a,r,s)-D;
   int bound=4*c*c+2*d*(U+W)-2*m*E-2*Lam-R;
   assert(diff<=bound);
   if(c&&diff==bound)++eq;
   int switches=0;
   int optimum_candidate=repair(a,u,v,m,switches);
   if(switches)++swcases;
   int repairdiff=D-optimum_candidate;
   int repairbound=-4*(d*d-d*m-m*m)*c+2*(d-m)*W+6*c*c;
   assert(repairdiff<=repairbound);
   if(c&&repairdiff==repairbound)++repeq;
   if(c==0)return;
   auto sep=[&](const M& b,int rows,int outside,int lab){
     int z=0;
     for(int i=lab;i;i&=i-1)for(int j=rows^lab;j;j&=j-1)
       z+=2*pc(b[__builtin_ctz(i)]&b[__builtin_ctz(j)]&outside);
     return z;
   };
   // Modulo simultaneous label complement. Include empty and full labels.
   int Sc[256]={};
   for(int t=s;t;t=(t-1)&s)Sc[t]=sep(at,s,u,t);
   for(int q=r;q;q=(q-1)&r){
     if(!(q&(r&-r)))continue;
     int sr=sep(a,r,v,q);
     for(int t=s;;t=(t-1)&s){
       int cross=0;
       for(int h=r;h;h&=h-1)cross+=pc(a[__builtin_ctz(h)]&((q&(h&-h))?(s^t):t));
       int charge=d*(sr+Sc[t])-4*c*cross;
       assert(charge<=Lam);grp++;strict+=(charge>0);
       if(!t)break;
     }
   }
}
M mat{},cnt{};
vector<int> opts;
void rec(int j,int start){
   if(j==n){
     ++mats;
     M at{};
     for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(mat[i]>>j&1)at[j]|=1<<i;
     for(int i=0;i<n;i++)assert(pc(at[i])==d);
     int total=tr(mat,full,full);
     for(int r=1;r<full;r++){
       int k=pc(r),m=n-d-k;
       if(m<0||m>d)continue;
       test(mat,at,r,(1<<k)-1,m,total);
     }
     return;
   }
   int need=0,avoid=0;
   for(int i=0;i<n;i++) {
     if(cnt[i]==d)avoid|=1<<i;
     if(cnt[i]==d-(n-j))need|=1<<i;
   }
   for(int z=start;z<(int)opts.size();z++){
     int h=opts[z];
     if((h&avoid)||(h&need)!=need)continue;
     mat[j]=h;
     for(int i=0;i<n;i++)cnt[i]+=h>>i&1;
     rec(j+1,z);
     for(int i=0;i<n;i++)cnt[i]-=h>>i&1;
   }
}
int main(){
  // Sort rows, fix the cut columns, and enumerate all nonempty proper cuts.
  for(n=3;n<=7;n++)for(d=1;d<n;d++){
    full=(1<<n)-1;
    opts.clear();for(int i=0;i<=full;i++)if(pc(i)==d)opts.push_back(i);
    rec(0,0);
    printf("n=%d d=%d cumulative mat=%lld cuts=%lld supplier_positive_equalities=%lld switch_cases=%lld repair_positive_equalities=%lld groupings=%lld positive_charges=%lld\n",n,d,mats,cuts,eq,swcases,repeq,grp,strict);fflush(stdout);
  }
  assert(mats==35914 && cuts==2819343 && eq==192 && swcases==1051808);
  assert(grp==132709818 && strict==6047828);
}
