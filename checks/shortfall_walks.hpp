#pragma once
// Shared coarse and prefix estimates for shortfalls four and five.
#include "shortfall_common.hpp"
#include <array>
#include <fstream>

namespace {
I ceildiv(I n,I d) { return (n+d-1)/d; }

I packed(I n,I G) {
    if (!n) return 0;
    check(G>0);
    const I r=n%G;
    return n*G-r*(G-r);
}

struct Walks : Comparison {
    using Comparison::Comparison;
    using States = std::map<I,I>;
    using Triple = std::array<I,3>;
    std::map<std::pair<I,I>,Triple> cache;
    I visits=0, tested=0, coupled=0, worst=none;

    // Average the reachable-hole correction on a row. The breakpoints
    // are b and s. Set count=0 only on a side with no active ratio.
    I line(I a,I b,I count,I G,I price) const {
        if (!count) return 0;
        check(G>=1);
        I p=min({a,m,count}), best=none;
        for (I g : {1LL,G,min(s,G),min(b,G)}) {
            I v=2*(d-a)*g+p*(2*min(m,d-g)+g)-2*a*pos(g-b)-price*g;
            best=max(best,v);
        }
        return best;
    }

    // Relax to a common maximum for the two single-active corners.
    I basic(I e,I h,I f) {
        // Outside quarter removal the census can have no possible crossing.
        if (ceildiv(e,d)==d) check(h==-e);
        auto key=std::make_pair(e,min(m,f));
        auto it=cache.find(key);
        if (it==cache.end()) {
            I v0=none,v1=none,v2=none;
            auto side=[&](I a,I b) {
                I G=min({d-max(ceildiv(e,d),b),s+f,e+1-a});
                if (!G) return none/16; // This side cannot be active.
                return line(a,b,e,G,0);
            };
            for (I a=1;a<=min(d,e);++a) for (I b=1;b<=min(a,e+1-a);++b) {
                const I v=2*d*(a+b)-4*a*b+min(a*b,e);
                const I X=side(a,b),Y=side(b,a);
                v0=max(v0,v);
                v1=max(v1,v+max(X,Y));
                v2=max(v2,v+X+Y-4*a*b);
            }
            if (ceildiv(e,d)==d) v1=v2=0; // Only the 00 corner has weight.
            check(min({v0,v1,v2})>=0);
            it=cache.emplace(key,Triple{v0,v1,v2}).first;
        }
        const auto [v0,v1,v2]=it->second;
        auto twice=[&](I z) {return (z-2*h)*v0+2*(e+h-z)*v1+z*v2;};
        return -4*d*d*e+2*e*e+sq(e+h)+max(twice(2*pos(h)),twice(e+h))/2;
    }

    // Pool histories only at the same number of remaining deletions.
    States prior(I start,I end) const {
        States states;
        for (I k=end;k>=2;--k) {
            States next;
            auto keep=[&](I c,I S) {
                auto [it,added]=next.emplace(c,S);
                if (!added) it->second=max(it->second,S);
            };
            const I area=(k*d+m)*d;
            if (k>=start) {
                const I u=D/area;
                check(4*u<=d*d);
                for (I e=2;e<=u;++e) keep(e,min(first.at(e),removal(e,e)));
            }
            for (auto [c,S] : states) {
                check(area>c);
                const I u=(D+S-d*d*c)/(area-c);
                if (u<2) continue;
                check(4*u<=d*d);
                for (I h=max({-u,2-2*c,-c});h<=u;++h)
                    keep(c+h,S+removal(u,h));
            }
            states.swap(next);
        }
        return states;
    }

};
}
