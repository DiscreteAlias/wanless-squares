// Independent controls, no dependencies on the main calculations. g++ -std=c++17 -O3 paired.cpp -o paired
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Int=long long;
int pc(int i){return __builtin_popcount((unsigned)i);}
int full(int n){return (1<<n)-1;}
Int sq(Int x){return x*x;}
struct Mat{
 int nr,nc; int row[16]={};
 int count() const { int c=0;for(int i=0;i<nr;i++)c+=pc(row[i]);return c;}
 Mat sub(int rows,int cols) const {
   Mat out{pc(rows),pc(cols)};int k=0;
   while(rows) { int line=row[__builtin_ctz(rows)], place=1;
     for(int bit=cols;bit;bit&=bit-1,place*=2) if(line&(bit&-bit))out.row[k]+=place;
     ++k;rows&=rows-1;
   }return out;
 }
 Mat tr()const{
   Mat out{nc,nr};
   for(int i=0;i<nr;i++)for(int v=row[i];v;v&=v-1)out.row[__builtin_ctz(v)]+=1<<i;
   return out;
 }
 Int trace()const{
   Int t=0; for(int i=0;i<nr;i++)for(int j=0;j<nr;j++)t+=sq(pc(row[i]&row[j]));
   return t;
 }
 vector<pair<int,int>> choices(int d)const{
   vector<pair<int,int>> out; int best=-1;
   for(int col=0;col<=full(nc);++col) if(pc(col)==d){
      int deg[16],freq[16]={};
      for(int i=0;i<nr;++i)++freq[deg[i]=pc(row[i]&col)];
      int need=d,weight=0,cut=d;
      while(freq[cut]<need){weight+=freq[cut]*cut;need-=freq[cut--];}
      weight+=need*cut;
      if(weight<best)continue;
      if(weight>best){best=weight;out.clear();}
      int fixed=0,ties=0;
      for(int i=0;i<nr;i++)if(deg[i]>cut)fixed|=1<<i; else if(deg[i]==cut)ties|=1<<i;
      for(int subset=ties;subset;subset=(subset-1)&ties) if(pc(subset)==need)
       out.emplace_back(fixed|subset,col);
   }
   assert(!out.empty());return out;
 }
};
struct Stats {
 Int matrices=0,initial=0,pairs=0,binding=0,caps=0,negative=0,unequal=0,fractional=0,active=0,empty=0;
 Int bestdiff=1LL<<60,firstdiff=1LL<<60;
 void show(int d,int m){
  cout<<"d="<<d<<" m="<<m<<" matrices="<<matrices<<" first="<<initial<<" pairs="<<pairs
      <<" K<d-1="<<caps<<" and tight="<<binding<<" h<0="<<negative<<" x!=y="<<unequal
      <<" fractional z="<<fractional<<" x*y>0="<<active<<" x+y=0="<<empty
      <<" least terminal slack="<<bestdiff<<" least first slack="<<firstdiff<<endl;
 }
} st;
struct Split {
 int d,m,e,x,y,h,f;
 Mat B,X,Y,C;
 Int score;
 Split(const Mat &M,int rows,int cols){
    d=pc(rows);m=M.nr-d;assert(pc(cols)==d);
    int outrows=full(M.nr)^rows,outcols=full(M.nc)^cols;
    B=M.sub(rows,cols);X=M.sub(rows,outcols);Y=M.sub(outrows,cols);C=M.sub(outrows,outcols);
    e=d*d-B.count();f=m*m-C.count();x=X.count();y=Y.count();h=x+y-e;
    score=M.trace()-C.trace()-sq(sq(d));
    assert(e>0);
 }
 int maxholes(const Mat &M)const{
   int ans=0; for(int i=0;i<M.nr;++i)ans=max(ans,d-pc(M.row[i]));return ans;
 }
 Int orientation(Mat b,Mat cross,Mat ext)const{
    // Direct row dot products. Verify the columnwise correction and its exact slack.
    Int bbxx=0,xxcc=0;
    for(int i=0;i<d;i++){
      for(int j=0;j<d;j++)bbxx+=pc(b.row[i]&b.row[j])*pc(cross.row[i]&cross.row[j]);
      for(int u=0;u<m;u++)xxcc+=sq(pc(cross.row[i]&ext.row[u]));
    }
    Mat bt=b.tr(),xt=cross.tr();
    Int fromcols=0,adjusted=0,slack=0;
    for(int z=0;z<m;z++){
      int g=pc(xt.row[z]);
      for(int j=0;j<d;j++){
         int t=pc(xt.row[z]&~bt.row[j]),bcol=d-pc(bt.row[j]);
         fromcols+=sq(g-t);
         adjusted+=g*(g-t)-t*max(0,g-bcol);
         slack+=t*(min(g,bcol)-t);
      }
    }
    assert(fromcols==bbxx && adjusted==bbxx+slack && slack>=0);
    return 2*(bbxx+xxcc)+cross.trace();
 }
 void direct()const{
    Int cross=0;
    for(int i=0;i<d;i++)for(int j=0;j<m;j++)
       cross+=pc(B.row[i]&Y.row[j])*pc(X.row[i]&C.row[j]);
    assert(score==B.trace()-sq(sq(d))+orientation(B,X,C)+orientation(B.tr(),Y.tr(),C.tr())+4*cross);
    Mat holes=B,bt=B.tr(),yt=Y.tr();
    for(int i=0;i<d;i++)holes.row[i]^=full(d);
    Int base=-4*sq(d)*e+2*sq(e)+holes.trace(),ub=x*y;
    for(int i=0;i<d;i++)for(int j=0;j<d;j++) if((holes.row[i]>>j)&1){
       int a=pc(holes.row[i]),b=d-pc(bt.row[j]);
       base+=2*d*(a+b)-4*a*b;
       ub-=pc(X.row[i])*pc(yt.row[j]);
    }
    assert(base==B.trace()-sq(sq(d))&&cross<=ub);
 }
 Int pack(int count,int cap) const{
    assert(!count||cap>0);
    Int r=0;
    while(count){int v=min(count,cap);r+=sq(v);count-=v;}
    return r;
 }
 Int moment(Mat cross,int cap,int s) const{
    Mat xt=cross.tr();Int sum=0;
    for(int z=0;z<m;z++){
       int g=pc(xt.row[z]); assert(g<=cap);sum+=sq(g);
    }
    Int ub=pack(cross.count(),cap);
    if(s>0)ub=min(ub,Int(s)*cross.count()+Int(cap)*f);
    assert(sum<=ub);return ub;
 }
 void terminal(int c)const{
    direct();
    int s=d-m;
    int A=maxholes(B),D=maxholes(B.tr());
    assert(x+y==e+h&&s*m+f==c+h);
    assert(max({x,y})<=min(e,s*m+f)&&min(x,y)>=max(0,e-c));
    assert(min(A,D)*d>=e && A+D<=e+1 && (d-A)*m>=y && (d-D)*m>=x && A+x<=m+e && D+y<=m+e);
    int G=min({x,d-D,s+f}),L=min({y,d-A,s+f});
    Int mon=moment(X,G,s)+moment(Y.tr(),L,s);
    int unit=1; for(int i=1;i<=d;i++)unit=lcm(unit,i);
    Int w=sq(unit),z=0; Mat bt=B.tr(),yt=Y.tr();
    for(int i=0;i<d;i++)for(int j=0;j<d;j++)if(!(B.row[i]>>j&1)){
      int a=d-pc(B.row[i]),b=d-pc(bt.row[j]),p=pc(X.row[i]),q=pc(yt.row[j]);
      z+=(unit/a*p)*(unit/b*q);
    }
    int lo=max(0,h),hi=min(x,y);
    assert(w*lo<=z&&z<=w*hi);
    ++st.pairs;st.negative+=h<0;st.unequal+=x!=y;st.fractional+=z%w!=0;st.active+=x*y>0;st.empty+=x+y==0;
    for(int price:{0,d/2,d,2*d,3*d}){
      auto line=[&](int a,int b,int mass,int cap){
         if(!mass)return 0;
         int value=-100000,p=min({a,m,mass});
         for(int g=1;g<=min(cap,e+1-a);g++)
           value=max(value,2*(d-a)*g+p*(g+2*min(m,d-g))-2*a*max(0,g-b)-price*g);
         assert(value>-100000);return value;
      };
      int corner[4]={-100000,-100000,-100000,-100000};
      for(int a=1;a<=A;a++)for(int b=1;b<=D;b++){
        int v=2*d*(a+b)-4*a*b+min(e,a*b),l=line(a,b,x,G),r=line(b,a,y,L);
        for(int u=0;u<=1;u++)for(int t=0;t<=1;t++)
           corner[u+2*t]=max(corner[u+2*t],v+u*l+t*r-4*u*t*a*b);
      }
      auto evaluate=[&](Int tau){
        return w*(-4*sq(d)*e+2*sq(e)+4*x*y+price*mon)+(tau-w*h)*corner[0]+(w*x-tau)*corner[1]+(w*y-tau)*corner[2]+tau*corner[3];
      };
      Int best=max(evaluate(lo*w),evaluate(hi*w));
      assert(score*w<=evaluate(z)&&evaluate(z)<=best);
      st.bestdiff=min(st.bestdiff,best/w-score);
    }
 }
 void first(const Split &tail)const{
    int cap=min(d-1,tail.m+tail.e-tail.h),actual=max(maxholes(B),maxholes(B.tr()));
    st.caps+=cap<d-1;st.binding+=cap<d-1&&actual==cap;
    assert(actual<=cap && h==e && x==e && y==e);
    int G=d-(e+d-1)/d;
    assert(G>=1);
    Int mon=moment(X,G,0)+moment(Y.tr(),G,0);
    Mat xt=X.tr(),ct=C.tr();
    for(int j=0;j<m;j++){
      assert(pc(xt.row[j])+pc(ct.row[j])==d);
      assert(pc(Y.row[j])+pc(C.row[j])==d);
    }
    for(int price:{0,d/2,d,2*d,3*d}){
      int best=-100000;
      auto line=[&](int a,int b){
          int v=-100000;
          for(int g=1;g<=min({G,d-b,e+1-a});g++)
             v=max(v,2*(d-a)*g+a*(2*(d-g)+g)-price*g-2*a*max(0,g-b));
          return v;
      };
      for(int a=1;a<=cap;a++)for(int b=1;b<=cap;b++)if(a+b<=e+1)
          best=max(best,2*d*(a+b)-7*a*b+line(a,b)+line(b,a));
      Int ub=e*(-4*sq(d)+6*e+best)+price*mon;
      assert(score<=ub);
      st.firstdiff=min(st.firstdiff,ub-score);
    }
 }
};
void inspect(Mat M,int d){
 ++st.matrices;
 for(auto [r,c]: M.choices(d)){
   if(M.sub(r,c).count()==d*d)continue;
   ++st.initial;
   Split first(M,r,c);first.direct();
   for(auto [a,b]: first.C.choices(d)){
     Split second(first.C,a,b);
     assert(first.e<=second.e);
     second.terminal(first.e);
     first.first(second);
   }
 }
}
int main(){
for(int n:{5,7,8,9}) {
 int d=n==5?2:n==9?4:3;
 st=Stats{};
 int k=0, a[1000], cols[10]={};
 for(int i=0;i<(1<<n);++i) if(pc(i)==d)a[k++]=i;
 Mat M{n,n}; int ties[20]={};
 // A lexicographically least tuple of row masks always passes these necessary
 // conditions. They need not select a unique representative.
 auto normalize=[&](int mask,int tied) {
   int out=0;
   for(int t=0;t<n;){
     int r=t+1;
     while((tied>>r)&1) ++r;
     int group=((1<<(r-t))-1)<<t;
     out+=((1<<pc(mask&group))-1)<<t;
     t=r;
   }
   return out;
 };
 auto gen=[&](auto&& self,int i,int j,int tied)->void{
   if(i==n){inspect(M,d);return;}
   int gone=0,must=0;
   for(int t=0;t<n;t++) { if(cols[t]==d) gone|=1<<t; if(cols[t]+n-i==d) must|=1<<t; }
   for(;j<(i?k:1);j++){
     if((a[j]&~(a[j]<<1)&tied)||(gone&a[j])||(a[j]&must)!=must)continue;
     bool ok=true;
     for(int z=1;z<i;++z) if(normalize(a[j],ties[z])<M.row[z]) {ok=false;break;}
     if(!ok)continue;
     ties[i]=tied;
     M.row[i]=a[j];
     for(int t=0;t<n;t++)cols[t]+=a[j]>>t&1;
     self(self,i+1,j,tied&~(a[j]^(a[j]<<1)));
     for(int t=0;t<n;t++)cols[t]-=a[j]>>t&1;
   }
 };
 gen(gen,0,0,(1<<n)-2);st.show(d,n-2*d);
}
}
