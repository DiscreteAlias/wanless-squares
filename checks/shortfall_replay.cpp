// Second calculation of the full score table for shortfall two.
// Independent loops over initial degrees, terminal pairs and exterior degrees.
// Compare stdout with shortfall-two --scores.
#include <stdexcept>
#include <string>
#include <algorithm>
#include <iostream>
#include <vector>
#include <array>
#include <map>
#include <climits>
#include <cstdlib>
using namespace std;
using Z=long long;

void ensure(bool test) {
    if (!test) throw logic_error("shortfall replay failed");
}

const Z none=-1000000000000;
int d,m; Z d2,m2,R,D;
Z terms=0;
vector<Z> initial;
Z sq(Z n){return n*n;}
// First deletion, in counts. Build the upper envelope in e by fixing
// the two line degrees before ranging over hole totals.
void compute_first(){
  int E=D/(d*(3*d-2));
  initial.assign(E+1,none);
  for(bool low:{false,true}){
    int bound=low?d/2:d-1;
    for(int i=1;i<=bound;i++)for(int j=1;j<=bound;j++){
      Z base=2*d*(i+j)-4*d2-3*i*j;
      for(int e=max(2,i+j-1);e<=E;e++){
        int gmax=d-1-(e-1)/d;
        auto at=[&](int a,int b,bool transpose)->Z{
            if(!low && d-a<=2 && e>=d)return 2*(d2-e)-a;
            int cap=min({e-a+1,d-b,gmax});
            if(!low&&transpose)cap=min(cap,(d-1)/2);
            int coef=2*d-(low?5:3)*a;
            int g=coef>0?cap:1;
            return 2*(d*a+e)+coef*g-(low?0:2*a*b);
        };
        Z score=e*(base+2*e+at(i,j,false)+at(j,i,true));
        initial[e]=max(initial[e],score);
      }
    }
  }
}
Z signed_cap(int holes,int delta){
    ensure(4*holes<=d2);
    Z x=2*(d2-holes)*delta;
    Z y=2*holes*(d2+2*holes)*delta;
    if(x*d2<=y) return x;
    ensure(y>=0);
    return y/d2;
}
// At fixed total active mass, the mass assigned to the double corner
// ranges over an interval. Test both endpoints instead of taking a hull.
struct Scores{
 Z left=none,mid=none,right=none;
 void add(Z a,Z b,Z c){left=max(left,a);mid=max(mid,b);right=max(right,c);}
 Z get(int e,int h) const {
   Z at_low=h<0 ? -h*left+(e+h)*mid : h*right+(e-h)*mid;
   Z twice_high=(e-h)*left+(e+h)*right;
   return max(at_low,twice_high/2);
 }
};
using Table=array<array<vector<Scores>,3>,2>;
map<int,Table> memo;
// Scan all positive integer pairs i,j, precomputing square-prefix maxima for d>10.
Table prepare(int f){
   Table tab;
   for(int t=0;t<=(d<=10);++t)for(int A=m;A<=d;A++){
      auto &v=tab[t][A-m]; int maxE=(d<=10)?d2/4:d;
      v.resize(maxE+1);
      auto z=[&](int i,int j,bool trans)->Z{
         int cap=2+f;
         if(d<=10)cap=min(cap,max(1,d-j));
         if(trans&&A==d-1)cap=1;
         Z best=none;
         int p=min(i,m);
         for(int g=1;g<=cap;g++){
            Z val=2*(d-i)*g+2*p*(d-max(g,2))+p*g+2*t*i*(j-g);
            best=max(best,val);
         }
         return best;
      };
      for(int i=1;i<=A;i++)for(int j=1;j<=A;j++){
        int lo=d<=10?i+j-1:max(i,j);
        int hi=d<=10?maxE:lo;
        Z x=z(i,j,false),y=z(j,i,true);
        for(int e=lo;e<=hi;e++){
           Z b=2*d*(i+j)-4*i*j+(d<=10?min(i*j,e):i*j);
           v[e].add(b,b+x,b+x+y-4*i*j);
        }
      }
      if(d>10)for(int i=2;i<=maxE;i++)v[i].add(v[i-1].left,v[i-1].mid,v[i-1].right);
   }
   return tab;
}
Z final_cap(int e,int c,int f){
   ++terms;
   int h=2*m+f-c, total=e+h;
   if(!memo.count(f))memo.emplace(f,prepare(f));
   const auto &table=memo.at(f);
   Z result=none;
   int minimum=max({0,h,e-c});
   for(int i=0;i<=2;i++){
      int cap=i?m*(2-i):INT_MAX/3;
      if(cap<minimum) continue;
      Z prod4=sq(total)-sq(max(total-2*cap,0));
      int ix=d<=10?e:min(d,e);
      Z s=table[0][i][ix].get(e,h);
      if(d<=10)s=min(s,table[1][i][ix].get(e,h));
      result=max(result,prod4+s);
   }
   return result-4*d2*e+2*sq(e);
}
Z test(int q){
   int upper=D/(d*((q+1)*d-2));
   map<int,Z> scores;
   for(int e=2;e<=upper;e++){
      Z x=min(initial[e],signed_cap(e,e));
      scores[e]=x;
   }
   Z result=none;

   // Iterate by remaining side. The required trace gives a lower bound
   // on the number of ones in a heaviest block by ceiling division.
   for(int n=q*d-2;n>=2*d-2;n-=d){
      map<int,Z> next;
      for(auto [c,x]:scores){
         ensure(n*d>c);
         Z target=Z(n)*d*d2-D-x;
         ensure(target>0);
         int U=d2-(target+(n*d-c)-1)/(n*d-c);
         if(U<2)continue;
         ensure(4*U<=d2);
         if(n>2*d-2){
            // Tally by the new missing degree.
            for(int r=max(0,c-U);r<=c+U;r++){
               int h=r-c;
               if(h+2*c<max(2,abs(h)))continue;
               Z score=x+signed_cap(U,h);
               if(!next.count(r)||next.at(r)<score)next[r]=score;
            }
         }else{
            for(int f=0;f<=min<int>(m2,c+U-2*m);f++){
               int h=2*m+f-c;
               if(abs(h)>U)continue;
               Z a=m2*m2-sq(m2-f);
               Z b=(4*m2+3)*f-2*(m*f*(f+1)+f*f);
               Z need=R+max(a,b)-x;
               if(signed_cap(U,h)<need)continue;
               for(int e=min(U,h+2*c);e>=max(2,abs(h));e--){
                 Z limit=signed_cap(e,h);
                 if(limit<need)break;
                 result=max(result,min(limit,final_cap(e,c,f))-need);
               }
            }
         }
      }
      scores.swap(next);
   }
   return result;
}
int main(){
  for(d=4;d<=199;d++){
     m=d-2; m2=sq(m);d2=sq(d);
     R=8*m-6*(d%2); D=m*d*d2-m2*m2-R;
     compute_first();memo.clear();
     for(int q=2;q<=5;q++){
        Z answer=test(q);
        ensure(answer<0);
        cout<<d<<' '<<q<<' '<<(answer==none ? "early" : to_string(answer))<<'\n';
     }
  }
  ensure(terms==18448685);
  cerr<<"Independent replay passed "<<terms<<" terminal comparisons\n";
}
