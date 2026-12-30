#pragma once
// Alternate arithmetic shared by five_replay.cpp and six_enumeration.cpp.
#include "shortfall_replay_common.hpp"
#include <cassert>
#include <fstream>

namespace audit {
using namespace std;
using Z=long long;
#include "four_audit/moved.hpp"
}

namespace {
using Table=std::map<I,I>;
using Four=std::array<I,4>;
std::map<Four,Four> memo;
I rows=0,terminal=0,confirmed=0;

// Each corner maximizes independently. At a terminal deletion G and H
// bound the crossing degrees. At earlier steps use the step's swap cap.
Four corners_for(I t,I K,I width,I G,I H,I x,I y,I A,I B,I price,I nu) {
    Four vals{-inf,-inf,-inf,-inf};
    auto side=[&](I a,I b,I cap,I count) {
        if (!count) return 0LL;
        I line=-inf;
        for (I z=1;z<=cap && z<=d-b && z+a<=t+1;++z) {
            I step=2*((d-a)*z+a*(min(z,b)-z));
            step+=min({a,count,K})*(z+2*min(width,d-z));
            line=max(line,step-price*z);
        }
        return line;
    };
    for (I i=1;i<=A;++i) for (I j=1;j<=B;++j) {
        if (i+j>t+1) continue;
        I hole=2*d*(i+j)-3*i*j-positive(i*j-t)-nu/i-nu/j;
        I X=side(i,j,G,x),Y=side(j,i,H,y);
        vals[0]=max(vals[0],hole);
        vals[1]=max(vals[1],hole+X);
        vals[2]=max(vals[2],hole+Y);
        vals[3]=max(vals[3],hole+X+Y-4*i*j);
    }
    return vals;
}

// With x+y known, the cases of minimum and maximum overlap.
I pooled(I t,I j,I K,bool last,I f) {
    I g=d-1-(t-1)/d;
    if (last) g=min(g,d-m+f);
    Four key{t,K,g,last};
    if (!memo.count(key)) memo[key]=corners_for(t,K,last?m:d,g,g,d,d,d,d,0,0);
    auto v=memo.at(key);
    check(v[1]==v[2] && *std::min_element(v.begin(),v.end())>=0);
    I lo=(t-std::abs(j))*v[1]+std::abs(j)*v[j>0?3:0];
    I hi=((t+j)*v[3]+(t-j)*v[0])/2;
    return max(lo,hi)+sq(t+j)-4*d*d*t+2*t*t;
}

void keep(Table& tab,I c,I value) {
    if (!tab.count(c) || tab.at(c)<value) tab[c]=value;
}

// At fixed output r the possible hole counts form an interval.
// Kernel and corner prices are precomputed for each hole count.
Table advance(const Table& before,I k,I K,bool fine) {
    Table after;
    std::map<std::pair<I,I>,I> block;
    std::map<Four,I> scores;
    for (auto [c,S] : before) {
        I high=kernel(k*d+m,c,S);
        for (I r=positive(c-high);r<=c+high && high>=2;++r) {
            if (r+c<2) continue;
            if (!fine) {
                keep(after,r,S+removal(high,r-c));
                continue;
            }
            I j=r-c;
            for (I t=max(2LL,std::abs(j));t<=min(high,r+c);++t) {
                const I limit=(j>0 || c<t) ? d-1 : d;
                Four key{limit,t,j,K};
                auto found=scores.find(key);
                if (found==scores.end()) {
                    auto params=std::make_pair(t,limit);
                    if (!block.count(params)) {
                        I top=-inf;
                        for (I a=1;a<=limit;++a) for (I b=1;b<=limit;++b)
                            if (a+b<=t+1) top=max(top,2*d*(a+b)-4*a*b+min(a*b,t));
                        block[params]=t*(top+2*t-4*d*d);
                    }
                    I w=block[params]+(t+j)*(2*d*d-2*t-1);
                    I val=min({pooled(t,j,K,false,0),removal(t,j),w});
                    found=scores.emplace(key,val).first;
                }
                keep(after,r,S+found->second);
            }
        }
    }
    return after;
}

I pack(I x,I G) {
    check(!x || G>0);
    I v=0;
    while (x) {I a=min(x,G); v+=sq(a); x-=a;}
    return v;
}

I first_link(I c,I e,I h,I f) {
    I limit=min(d-1,m+e-h);
    I support=0;
    for (I i=0;i<d;++i) {
        if ((d-i)*d<c) continue;
        if (i<=d-m+f || (i<=e-h && (d-i)*m>=h)) support=i;
    }
    if (!support) return -inf;
    I answer=inf;
    for (I lam : {2*d,d,d/2,0LL}) {
        std::vector<std::vector<I>> line(d,std::vector<I>(d,-inf));
        for (I a=1;a<=limit;++a) for (I b=1;b<=limit;++b)
            for (I z=1;z<=support && b+z<=d && z+a<=c+1;++z) {
                I v=(2*d-3*a-lam)*z-2*a*positive(z-b);
                v+=2*d*a-2*positive(a*(d-z)-d*d+e);
                line[a][b]=max(line[a][b],v);
            }
        for (I u : {6*d,4*d,2*d,3*d/2,d,0LL}) {
            I v=-inf;
            for (I a=1;a<=limit;++a) for (I b=1;b<=limit;++b)
                if (a+b<=c+1)
                    v=max(v,2*d*(a+b)-7*a*b-positive(a*b-c)-u/a-u/b+line[a][b]+line[b][a]);
            answer=min(answer,c*(6*c-4*d*d+v)+2*(d*u+lam*pack(c,support)));
        }
    }
    return answer;
}
}
