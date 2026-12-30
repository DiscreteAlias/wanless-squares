// Integer comparison for docs/shortfall-four.md.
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

struct Four : Comparison {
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
            check(min({v0,v1,v2})>=0);
            it=cache.emplace(key,Triple{v0,v1,v2}).first;
        }
        const auto [v0,v1,v2]=it->second;
        auto twice=[&](I z) {return (z-2*h)*v0+2*(e+h-z)*v1+z*v2;};
        return -4*d*d*e+2*e*e+sq(e+h)+max(twice(2*pos(h)),twice(e+h))/2;
    }

    I terminal(I c,I e,I h,I f) const {
        I best=none;
        const I lo=ceildiv(e,d);
        for (I x=ceildiv(e+h,2);x<=min(e,H+f);++x) {
            const I y=e+h-x;
            if (y<max(0LL,e-c)) continue;
            for (I A=lo;A<=min({d-ceildiv(y,m),m+e-x,e});++A)
                for (I B=lo;B<=min({d-ceildiv(x,m),m+e-y,e+1-A});++B) {
                    const I G=min({d-B,x,s+f}), L=min({d-A,y,s+f});
                    const I moments=min(packed(x,G),s*x+G*f)+min(packed(y,L),s*y+L*f);
                    I bound=-none;
                    for (I price : {0LL,d/2,d,2*d}) {
                        I v0=none,vx=none,vy=none,v2=none;
                        for (I a=1;a<=A;++a) for (I b=1;b<=B;++b) {
                            const I v=2*d*(a+b)-4*a*b+min(a*b,e);
                            const I X=line(a,b,x,min(G,e+1-a),price);
                            const I Y=line(b,a,y,min(L,e+1-b),price);
                            v0=max(v0,v);
                            vx=max(vx,v+X);
                            vy=max(vy,v+Y);
                            v2=max(v2,v+X+Y-4*a*b);
                        }
                        const I z=v0+v2>vx+vy ? y : pos(h);
                        bound=min(bound,(z-h)*v0+(x-z)*vx+(y-z)*vy+z*v2+price*moments);
                    }
                    best=max(best,bound+4*x*y);
                }
        }
        return best==none ? none : best+2*e*e-4*d*d*e;
    }

    // Reprice the regular first step only for an actual two-step history.
    I conditioned(I c,I limit) const {
        const I cap=min({c,d-1,limit}), G=d-ceildiv(c,d);
        check(G>=1);
        I bound=-none;
        for (I price : {0LL,d/2,d,2*d}) {
            auto row=[&](I a,I b) {
                const I hi=min({G,d-b,c+1-a});
                I v=none;
                for (I g : {1LL,hi,min(hi,b)})
                    v=max(v,(2*d-3*a-price)*g-2*a*pos(g-b));
                return v;
            };
            I best=none;
            for (I a=1;a<=cap;++a) for (I b=1;b<=min(cap,c+1-a);++b)
                best=max(best,-4*d*d+6*c+4*d*(a+b)-7*a*b+row(a,b)+row(b,a));
            check(best!=none);
            bound=min(bound,c*best+2*price*packed(c,G));
        }
        return bound;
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

    void run(I start,I end,std::ostream& out) {
        visits=tested=coupled=0;
        worst=none;
        for (auto [c,S] : prior(start,end)) {
            const I edges=(d+m)*d-c;
            check(edges>0);
            const I U=(D+S-d*d*c)/edges;
            if (U<2) continue;
            check(4*U<=d*d);
            for (I h=max(-U,H-c);h<=U;++h) {
                const I f=c+h-H;
                if (f>m*m) continue;
                const I lo=max({2LL,std::abs(h),ceildiv(c,end-1)}), hi=min(U,h+2*c);
                if (lo>hi) continue;
                auto score=[&](I e) {return min(S,removal(e,c));};
                auto visit=[&](auto&& self,I l,I u)->void {
                    if (l*edges>D+score(u)-d*d*c || score(u)+removal(u,h)-loss(f)<R)
                        return;
                    ++visits;
                    if (score(u)+rectangles(c,l,u,f)<R) return;
                    if (l<u) {
                        const I mid=(l+u)/2;
                        self(self,l,mid);
                        self(self,mid+1,u);
                        return;
                    }
                    const I e=l, prior_score=score(e);
                    const I coarse=basic(e,h,f);
                    if (prior_score+coarse-loss(f)<R) return;
                    const I v=terminal(c,e,h,f);
                    if (v==none) return;
                    ++tested;
                    const I raw=prior_score+v-loss(f)-R;
                    I improved=prior_score;
                    if (raw>=0) {
                        check(start==2 && end==2 && c>=2);
                        ++coupled;
                        improved=min(improved,conditioned(c,m+e-h));
                    }
                    const I final_gap=raw+improved-prior_score;
                    out<<d<<" "<<s<<" "<<start<<" "<<c<<" "<<prior_score<<" "
                       <<e<<" "<<h<<" "<<f<<" "<<coarse<<" "<<v<<" "<<raw<<" "
                       <<improved<<" "<<final_gap<<"\n";
                    worst=max(worst,final_gap);
                    check(final_gap<0);
                };
                visit(visit,lo,hi);
            }
        }
        std::cout<<d<<" "<<s<<" "<<start<<" "<<visits<<" "<<tested<<" "<<coupled<<" ";
        if (worst==none) std::cout<<"excluded\n";
        else std::cout<<worst<<"\n";
    }
};
}

int main(int argc,char** argv) {
    check(argc==2);
    std::ofstream out(argv[1]);
    check(bool(out));
    for (I d=7;d<=87;++d) {
        Four cmp(d,4);
        cmp.run(2,2,out);
        cmp.run(3,14,out);
    }
    for (I d=8;d<=11;++d) Four(d,d-4).run(2,2,out);
    out.close();
    check(bool(out));
}
