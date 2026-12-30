#include <algorithm>
#include <array>
#include <iostream>
#include <cmath>
#include <cassert>
#include <map>
#include <vector>
#include <set>
#include <iomanip>
using namespace std;
using Z=long long;
Z sq(Z x){return x*x;}
Z L(Z d,Z e,Z h){
    assert(e>=2&&4*e<=sq(d));
    return h<0 ? 2*(sq(d)-e)*h : 2*h*e*(sq(d)+2*e)/sq(d);
}
Z attainable(Z n,Z k){
    if(!k) return 0;
    if(n>=2*k) return sq(sq(k))+attainable(n-k,k);
    return sq(sq(k))-sq(sq(n-k))+attainable(n,n-k);
}
Z needholes(Z n,Z d,Z c,Z need){
    Z nedge=n*d-c;
    assert(need>0&&nedge>0);
    Z k=sq(d)-(need+nedge-1)/nedge;
    assert(4*k<=sq(d));
    return k;
}
Z firststep(Z d,Z e){
    Z result=L(d,e,e);
    for(Z t=d-2;t<d;t++){
        Z high=-1000000000;
        auto score=[&](Z a,Z b,bool small,bool flipped){
            if(!small&&e>=d&&a>=t) return 2*(sq(d)-e)-a;
            Z g=min({e-a+1,d-b,d-(e+d-1)/d});
            if(flipped&&!small) g=min(g,(d-1)/2);
            if(2*d<((small?5:3)*a)) g=1;
            assert(g>=1);
            return 2*a*d+2*e+(2*d-3*a)*g-2*a*(small?g:b);
        };
        for(Z a=1;a<d;a++) for(Z b=1;b<d&&a+b<=e+1;b++)
            for(bool small:{false,true}){
                if(small&&2*max(a,b)>d) continue;
                Z z=2*e+2*d*(a+b)-3*a*b-4*sq(d)+score(a,b,small,false)+score(b,a,small,true);
                high=max(high,e*z);
            }
        result=min(result,high);
    }
    return result;
}
using Table=map<Z,Z>;
void keep(Table& m,Z k,Z val){
    if(!m.count(k)||m[k]>val) m[k]=val;
}
Z totalgroups, totalq, states, laststates, halfstates, candid, unguarded, maxU, feasible, small, intermed;
#include "moved.hpp"
void audit(Z d,Z m, Z from,Z to){
    Z n=d+m, T=attainable(n,d), R=T-sq(sq(d))-sq(sq(m));
    assert((R==256*(d/4-1)+array<Z,4>{0,4,32,84}[d%4]));
    Z H=m*(d-m);
    Table final;
    vector<Z> first;
    totalgroups++; linecost.clear();
    for(Z q=from;q<=to;q++){
        totalq++;
        Table prior{{0,attainable(q*d+m,d)}};
        for(Z k=q;k>1;k--){
            Table after;
            for(auto [c,trace]:prior){
                states++;
                Z cap=needholes(k*d+m,d,c,trace);
                if(k==q){
                    for(Z e=2;e<=cap;e++){
                        if(e>=Z(first.size())) first.resize(e+1),first[e]=firststep(d,e);
                        keep(after,e,trace-sq(sq(d))-first.at(e));
                    }
                }else{
                    if(cap<2)continue;
                    for(Z r=0;r<=c+cap;r++){
                        // There must be a signed increment at deficiency r.
                        if(max(2LL,abs(r-c))>min(cap,r+c)) continue;
                        keep(after,r,trace-sq(sq(d))-L(d,cap,r-c));
                        intermed++;
                    }
                }
            }
            prior.swap(after);
        }
        for(auto [c,trace]:prior)keep(final,c,trace);
    }
    Z pre=candid,noguard=unguarded, groups=0;
    for(auto [c,trace]:final){
        laststates++;
        Z cap=needholes(n,d,c,trace);
        maxU=max(maxU,cap);
        map<Z,vector<pair<Z,Z>>> byf;
        for(Z e=2;e<=cap;e++){
            if(c>e*(to-1)) continue;
            Z req=max(trace,T-L(d,e,c));
            if((n*d-c)*(sq(d)-e)<req)continue;
            halfstates++;
            for(Z f=0;f<=m*m&&H+f<=c+e;f++){
                Z h=H+f-c;
                if(abs(h)>e||h+2*c<e)continue;
                feasible++;
                Z loss=max(sq(sq(m))-sq(sq(m)-f),4*m*m*f-(2*m-3)*(f*f+f)-2*f*f-3*f);
                if(sq(sq(d))+L(d,e,h)+sq(sq(m))-loss<req)continue;
                candid++;
                Z cut=min(2*(H+f),e+h);
                if(2*(d/2)*(d-d/2)<=cut+2*c||m<=d/2)unguarded++;
                byf[f].push_back({e,req});
            }
        }
        for(auto& [f,candidates]:byf){
            groups++;
            testedgroups++;
            if(!moved(d,m,c,f,candidates.front().first,candidates.back().first,candidates.back().second))continue;
            for(auto [e,need]:candidates){
                singlechecks++;
                if(!moved(d,m,c,f,e,e,need))continue;
                singlehits++;
                cout<<d<<" "<<m<<" "<<from<<" "<<c<<" "<<T-need<<" "<<e<<" "<<f+H-c<<" "<<f<<"\n";
            }
        }
    }
    assert(candid-pre>=unguarded-noguard && groups>=0);
}
int main(){
    for(Z d=7;d<88;d++){
        audit(d,d-4,2,2); audit(d,d-4,3,14);
    }
    for(Z d=8;d<=11;d++)audit(d,4,2,2);
    assert(totalgroups==166 && totalq==1057 && intermed==212458218);
    assert(testedgroups==256701 && singlechecks==2424764 && singlehits==157507);
    cerr<<"Moved batches "<<testedgroups<<" individual checks "<<singlechecks<<" surviving individual "<<singlehits<<"\n";
    cerr<<"Groups "<<totalgroups<<" cases "<<totalq<<" prior states "<<states<<" transitions "<<intermed<<" final states "<<laststates<<" chosen e "<<halfstates<<" triples "<<feasible<<" candidates "<<candid<<" without guard "<<unguarded<<" maxU "<<maxU<<"\n";
}
