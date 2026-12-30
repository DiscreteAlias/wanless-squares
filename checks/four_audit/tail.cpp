#include <map>
#include <array>
#include <algorithm>
#include <cassert>
#include <optional>
#include <iostream>
using namespace std;
using Z=long long;
Z square(Z x){return x*x;}
template<typename T> void mx(optional<T>& old,T val){if(!old||val>*old)old=val;}
template<typename T> void mn(optional<T>& old,T val){if(!old||val<*old)old=val;}
using Four=array<optional<Z>,4>;
Z d,m,s,c,e,h,f;
Z positive(Z z){return max(z,0LL);}
Z goal(Z n,Z k){return k ? n/k*square(square(k))+goal(k,n%k):0;}
optional<Z> vertex(Z a,Z b,Z count,Z limit,Z price){
    if(!count)return 0;
    optional<Z> best;
    for(Z degree=1;degree<=limit&&degree+a<=e+1;degree++){
        Z term=2*((d-a)*degree-a*positive(degree-b))-price*degree;
        term+=min({a,count,m})*(degree+2*min(d-degree,m));
        mx(best,term);
    }
    return best;
}
void update(Four& v,Z a,Z b, optional<Z> X, optional<Z> Y){
    Z base=2*d*(a+b)+min(0LL,e-a*b)-3*a*b;
    mx(v[0],base);
    if(X)mx(v[1],base+*X);
    if(Y)mx(v[2],base+*Y);
    if(X&&Y)mx(v[3],base+*X+*Y-4*a*b);
}
map<array<Z,4>,Four> allcoarse;
Z basic(){
    auto key=array<Z,4>{d,m,e,f};
    if(!allcoarse.count(key)){
        Four v{};
        for(Z a=1;a<=d;a++)for(Z b=1;b<=d;b++){
            if(a+b>e+1)continue;
            Z cap=min(s+f,d-(e+d-1)/d);
            update(v,a,b,vertex(a,b,m,min(cap,d-b),0),vertex(b,a,m,min(cap,d-a),0));
        }
        allcoarse[key]=v;
    }
    auto v=allcoarse.at(key);
    assert(v[0]&&v[1]&&v[2]&&v[3]&&v[1]==v[2]);
    // Evaluate the endpoints representing zero or maximal double use.
    Z allsingle=(e-abs(h))*v[1].value()+abs(h)*(h<0?v[0].value():v[3].value());
    Z alldouble=((e-h)*v[0].value()+(e+h)*v[3].value())/2;
    return -4*e*square(d)+2*square(e)+square(e+h)+max(allsingle,alldouble);
}
map<pair<Z,Z>,Z> packing;
Z pack(Z count,Z cap){
    if(!count)return 0;
    assert(cap>=1);
    auto key=make_pair(count,cap);
    if(packing.count(key))return packing[key];
    Z best=0;
    for(Z x=1;x<=cap&&x<=count;x++)best=max(best,square(x)+pack(count-x,cap));
    return packing[key]=best;
}
Z plans;
optional<Z> exact(){
    optional<Z> global;
    for(Z x=0;x<=e;x++){
        Z y=e+h-x;
        if(y<0||y>e||max(x,y)>s*m+f||min(x,y)+c<e)continue;
        // Keep both shore orders.
        for(Z i=0;i<d;i++)for(Z j=0;j<d;j++){
            Z A=d-i,B=d-j;
            if(d*min(A,B)<e||A+B>e+1||A+x>e+m||B+y>e+m||x>j*m||y>i*m)continue;
            plans++;
            Z G=min({x,j,s+f}),H=min({y,i,s+f});
            Z moment=min(pack(x,G),s*x+G*f)+min(pack(y,H),s*y+H*f);
            optional<Z> local;
            for(Z price:{0LL,d/2,d,d*2}){
                Four v{};
                for(Z a=1;a<=A;a++)for(Z b=1;b<=B;b++){
                    auto X=vertex(a,b,x,G,price),Y=vertex(b,a,y,H,price);
                    assert(X&&Y);
                    update(v,a,b,X,Y);
                }
                optional<Z> peak;
                for(Z both=0;both<=e;both++){
                    array<Z,4> parts{e-x-y+both,x-both,y-both,both};
                    if(*min_element(parts.begin(),parts.end())<0)continue;
                    Z tot=4*x*y-4*e*d*d+2*e*e+price*moment;
                    for(int k=0;k<4;k++) tot+=parts[k]*v[k].value();
                    mx(peak,tot);
                }
                mn(local,peak.value());
            }
            mx(global,local.value());
        }
    }
    return global;
}
Z support(Z cap){
    // First step. No tail cap on d-g. Charge both moment directions once per block.
    Z G=d-(c+d-1)/d;
    optional<Z> answer;
    for(Z lambda:{0LL,d/2,d,d*2}){
        auto side=[&](Z a,Z b){
            optional<Z> v;
            for(Z g=1;g<d;g++){
                if(g>G||g+b>d||g+a>c+1)continue;
                mx(v, 2*(d-a)*g+a*(2*(d-g)+g)-2*a*positive(g-b)-lambda*g);
            }
            return v.value();
        };
        optional<Z> opt;
        for(Z a=1;a<d&&a<=cap;a++)for(Z b=1;b<d&&b<=cap;b++){
            if(a+b>c+1)continue;
            mx(opt,2*d*(a+b)-3*a*b+side(a,b)+side(b,a)-4*a*b);
        }
        mn(answer, c*(opt.value()+6*c-4*d*d)+2*lambda*pack(c,G));
    }
    return answer.value();
}
int main(){
    Z from,score,coarsepassed=0,valid=0,scanned=0,pre=0;
    while(cin>>d>>m>>from>>c>>score>>e>>h>>f){
        scanned++;
        s=d-m;
        assert(f==c+h-s*m);
        Z target=goal(d,m)-square(square(m));
        Z loss=max(f*(2*m*m-f),f*(4*m*m-2*m*(f+1)+f));
        Z upper=basic();
        if(score+upper<target+loss)continue;
        coarsepassed++;
        auto tight=exact();
        if(!tight)continue;
        valid++;
        Z raw=score+tight.value()-loss-target;
        Z revised=score;
        if(raw>=0){
            pre++;
            assert(from==2&&support(d-1)+tight.value()>=loss+target);
            revised=min(score,support(m+e-h));
        }
        Z finalgap=revised+tight.value()-loss-target;
        assert(finalgap<0);
        cout<<d<<" "<<s<<" "<<from<<" "<<c<<" "<<score<<" "<<e<<" "<<h<<" "<<f<<" "<<upper<<" "<<tight.value()<<" "<<raw<<" "<<revised<<" "<<finalgap<<"\n";
    }
    assert(cin.eof() && scanned==157507 && plans==734468 && valid==1105 && pre==20);
    cerr<<"Profiles "<<scanned<<" coarse passed "<<coarsepassed<<" plans "<<plans<<" detailed "<<valid<<" supported "<<pre<<"\n";
}
