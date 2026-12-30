#pragma once
#include <utility>
// Linked estimates shared by the five-, six- and seven-below proofs.
#include "shortfall_walks.hpp"

namespace {
struct MultiDeletion : Walks {
    using Walks::Walks;
    std::map<Triple,Triple> intermediate;
    States strengthened;
    I repriced=0, transferred=0, large=0;
    std::map<I,States> histories;
    I windows=0, improved=0, repaired=0, detailed=0, boxes=0, leaves=0, peak=none;

    std::vector<std::array<I,7>> unresolved;

    // One intermediate deletion, with a bound K on each forward degree.
    I step(I t,I j,I c,I K,I next) {
        auto key=Triple{t,K,next};
        auto it=intermediate.find(key);
        if (it==intermediate.end()) {
            I v0=none,v1=none,v2=none;
            auto side=[&](I a,I b) {
                I hi=min(d-max(ceildiv(t,d),b),t+1-a);
                if (!hi) return none/16;
                I best=none;
                const I p=min(K,a);
                if (next) {
                    for (I g=1;g<=hi;++g)
                        best=max(best,2*(d-a)*g+g*p+2*min(p*(d-g),d*d-next)-2*a*pos(g-b));
                } else {
                    for (I g : {1LL,min(hi,b),hi})
                        best=max(best,2*(d-a)*g+(2*d-g)*p-2*a*pos(g-b));
                }
                return best;
            };
            for (I a=1;a<=min(t,d);++a) for (I b=1;b<=min(a,t+1-a);++b) {
                const I v=2*d*(a+b)-4*a*b+min(t,a*b);
                const I X=side(a,b), Y=side(b,a);
                v0=max(v0,v);
                v1=max(v1,v+max(X,Y));
                v2=max(v2,v+X+Y-4*a*b);
            }
            check(min({v0,v1,v2})>=0);
            it=intermediate.emplace(key,Triple{v0,v1,v2}).first;
        }
        const auto [v0,v1,v2]=it->second;
        const I w=t+j, base=-4*d*d*t+2*t*t;
        auto twice=[&](I z) {return (z-2*j)*v0+2*(w-z)*v1+z*v2;};
        const I walk=base+w*w+max(twice(2*pos(j)),twice(w))/2;
        const I A=min(t,d-(j>0 || t>c));
        const I kernel=base+t*(2*d*(A+1)-3*A)+(2*(d*d-t)-1)*w;
        return min({removal(t,j),walk,kernel});
    }

    // First entries are injected at every possible starting quotient.
    States advance(const States& states,I k,I K,bool start,I following=0) {
        States next;
        auto keep=[&](I c,I S) {
            auto [it,added]=next.emplace(c,S);
            if (!added) it->second=max(it->second,S);
        };
        const I area=(k*d+m)*d;
        if (start) {
            const I u=D/area;
            check(4*u<=d*d);
            for (I t=2;t<=u;++t) keep(t,min(first.at(t),removal(t,t)));
        }
        for (auto [c,S] : states) {
            check(area>c);
            const I u=(D+S-d*d*c)/(area-c);
            if (u<2) continue;
            check(4*u<=d*d);
            for (I t=2;t<=u;++t) for (I j=max(-t,t-2*c);j<=t;++j)
                keep(c+j,S+step(t,j,c,K,following));
        }
        return next;
    }

    // Regular first step when the next deletion is the last.
    I linked(I c,I e,I h,I f,I support) const {
        const I K=min({d-1,c,m+e-support});
        const I G=min(d-ceildiv(c,d),max(min(e-h,d-ceildiv(pos(h),m)),s+f));
        if (G<1) return none;
        I best=-none;
        for (I price : {0LL,d/2,d,2*d}) {
            auto row=[&](I a,I b) {
                I v=none;
                for (I g=1;g<=min({G,d-b,c+1-a});++g)
                    v=max(v,(2*(d-a)+a-price)*g+2*min(a*(d-g),d*d-e)-2*a*pos(g-b));
                return v;
            };
            // The two row maxima do not depend on the reciprocal charge.
            const std::array<I,6> charges{0,d,3*d/2,2*d,4*d,6*d};
            std::array<I,6> v;
            v.fill(none);
            for (I a=1;a<=K;++a) for (I b=1;b<=min(a,c+1-a);++b) {
                I w=2*d*(a+b)-8*a*b+min(a*b,c)+row(a,b)+row(b,a);
                for (std::size_t i=0;i<v.size();++i)
                    v[i]=max(v[i],w-charges[i]/a-charges[i]/b);
            }
            for (std::size_t i=0;i<v.size();++i)
                best=min(best,c*(-4*d*d+6*c+v[i])+2*price*packed(c,G)+2*charges[i]*d);
        }
        return best;
    }

    // Bound the whole range of maxima [a0,A] x [b0,B]. Split only
    // if no combination of prices certifies the strict comparison.
    void terminal_boxes(I e,I h,I f,I x,I a0,I A,I b0,I B,I need,bool extra=false) {
        if (a0>A || b0>B || a0+b0>e+1) return;
        ++boxes;
        I y=e+h-x;
        I G=min({d-b0,x,s+f}), L=min({d-a0,y,s+f});
        if ((x && !G) || (y && !L)) return;
        const I moments=min(packed(x,G),s*x+G*f)+min(packed(y,L),s*y+L*f);
        const I fixed=-4*d*d*e+2*e*e+4*x*y;
        const bool last=a0==A && b0==B;
        if (last) ++leaves;
        I upper=-none;
        for (I nu : {0LL,d,2*d,3*d,4*d,6*d,8*d,12*d}) {
            if (nu && !last) break;
            const std::array<I,4> standard{0,d/2,d,2*d};
            for (I index=0;index<(extra ? 2 : 4);++index) {
                const I price=extra ? (index ? 3*d/4 : d/4) : standard[index];
                I v0=none,vx=none,vy=none,v2=none;
                for (I a=1;a<=A;++a) for (I b=1;b<=min(B,e+1-a);++b) {
                    I v=2*d*(a+b)-4*a*b+min(a*b,e)-nu/a-nu/b;
                    I X=line(a,b,x,min({G,e+1-a,d-b}),price);
                    I Y=line(b,a,y,min({L,e+1-b,d-a}),price);
                    v0=max(v0,v);
                    vx=max(vx,v+X);
                    vy=max(vy,v+Y);
                    v2=max(v2,v+X+Y-4*a*b);
                }
                const I z=v0+v2>vx+vy ? y : pos(h);
                const I total=(z-h)*v0+(x-z)*vx+(y-z)*vy+z*v2;
                upper=min(upper,fixed+total+price*moments+2*nu*d);
                if (upper<need) {
                    peak=max(peak,upper-need);
                    return;
                }
            }
        }
        if (last) {
            unresolved.push_back({e,h,f,x,A,B,upper-need});
            return;
        }
        if (A-a0>=B-b0) {
            I j=(A+a0)/2;
            terminal_boxes(e,h,f,x,a0,j,b0,B,need);
            terminal_boxes(e,h,f,x,j+1,A,b0,B,need);
        } else {
            I j=(B+b0)/2;
            terminal_boxes(e,h,f,x,a0,A,b0,j,need);
            terminal_boxes(e,h,f,x,a0,A,j+1,B,need);
        }
    }

    // For small final squares bound all codegrees by the shorter
    // row. In nondecreasing order the multiplicities are 2*k-1,...,1.
    I small_trace(I k,I low,I ones) const {
        if (!k) return ones ? none : 0;
        I best=none;
        for (I r=low;r<=m && k*r<=ones;++r) {
            if (ones-r>(k-1)*m) continue;
            best=max(best,(2*k-1)*r*r+small_trace(k-1,r,ones-r));
        }
        return best;
    }

    // Only singleton boxes unresolved by the original prices get here.
    void retry(const States& before,I start,I c,I prior_score,I need,std::ostream& out) {
        auto old=std::move(unresolved);
        unresolved.clear();
        for (auto [e,h,f,x,A,B,gap] : old) {
            I revised;
            if (start==2) {
                const I y=e+h-x;
                revised=min(prior_score,linked(c,e,h,f,y));
                I gain=0;
                if (m<=6) {
                    const I T=small_trace(m,0,m*m-f);
                    check(T>=0);
                    gain=pos(sq(m*m)-T-loss(f));
                }
                if (revised+gap>=prior_score+gain)
                    terminal_boxes(e,h,f,x,A,A,B,B,need+gain-revised,true);
                ++repriced;
            } else {
                // All required inputs admit the same lower bound for the
                // last hole count. Dropping the forward cap is conservative.
                const I threshold=d*d/6;
                check(e>=threshold && !before.empty());
                if (strengthened.empty()) strengthened=advance(before,2,d,false,threshold);
                revised=min(prior_score,strengthened.at(c));
                check(revised+gap<prior_score);
                ++transferred;
            }
            out<<d<<" "<<s<<" "<<start<<" "<<c<<" "<<e<<" "<<h<<" "<<f<<" "
               <<x<<" "<<A<<" "<<B<<" "<<prior_score<<" "<<gap<<" "<<revised<<"\n";
            check(unresolved.empty());
        }
    }

    // Emit the pre-comparison data for the separate seven-below check.
    // Recompute the two-deletion support or the next-square bound first.
    void retain(const States& before,I start,I c,I prior_score,I need,std::ostream& out) {
        for (auto [e,h,f,x,A,B,gap] : unresolved) {
            I revised=prior_score;
            if (start==2) {
                revised=min(revised,linked(c,e,h,f,e+h-x));
                ++repriced;
            } else if (d>=26) {
                I threshold=d*d/6;
                check(e>=threshold && !before.empty());
                if (strengthened.empty()) strengthened=advance(before,2,d,false,threshold);
                revised=min(revised,strengthened.at(c));
                ++transferred;
            }
            out<<d<<" "<<s<<" "<<start<<" "<<c<<" "<<e<<" "<<h<<" "<<f<<" "
               <<x<<" "<<A<<" "<<B<<" "<<prior_score<<" "<<gap<<" "<<need<<" "
               <<revised<<" "<<gap+revised-prior_score<<"\n";
        }
        unresolved.clear();
    }

    void run(I start,I end,std::ostream& out,bool control=false,bool six=false,bool collect=false) {
        check(!collect || (six && !control));
        States before;
        const bool multi=start>2 && d<(collect ? 45 : six ? 37 : 30);
        if (multi) for (I k=end;k>=3;--k) before=advance(before,k,d,true);
        States states=multi ? advance(before,2,d,false) : prior(start,end);
        if (multi) histories[d]=states;
        for (auto [c,S] : states) {
            const I edges=(d+m)*d-c;
            check(edges>0);
            const I U=(D+S-d*d*c)/edges;
            if (U<2) continue;
            if (4*U>d*d) {
                check(six);
                ++large;
            }
            for (I h=max(-U,H-c);h<=U;++h) {
                const I f=c+h-H;
                if (f>m*m) continue;
                const I lo=max({2LL,std::abs(h),ceildiv(c,end-1)}), hi=min(U,h+2*c);
                if (lo>hi) continue;
                auto score=[&](I e) {return 4*e>d*d ? S : min(S,removal(e,c));};
                auto visit=[&](auto&& self,I l,I u)->void {
                    if (l*edges>D+score(u)-d*d*c ||
                        (4*u<=d*d && score(u)+removal(u,h)-loss(f)<R))
                        return;
                    ++windows;
                    if (score(u)+rectangles(c,l,u,f)<R) return;
                    if (l<u) {
                        I mid=(l+u)/2;
                        self(self,l,mid);
                        self(self,mid+1,u);
                        return;
                    }
                    const I e=l, need=R+loss(f), coarse=basic(e,h,f);
                    I upper=score(e);
                    if (upper+coarse<need) return;
                    ++improved;
                    if (multi) {
                        const I K=control ? d : min(d,m+e-h);
                        if (!histories.count(K)) histories[K]=advance(before,2,K,false);
                        check(histories.at(K).count(c));
                        upper=min(upper,histories.at(K).at(c));
                    } else if (start==2) {
                        upper=min(upper,linked(c,e,h,f,h));
                    }
                    if (!control && !six) out<<d<<" "<<m<<" "<<start<<" "<<c<<" "<<f<<" "
                                     <<e<<" "<<score(e)<<" "<<coarse<<" "<<upper<<"\n";
                    if (upper+coarse<need || e*edges>D+upper-d*d*c) return;
                    if (c<=d && upper<c*(4*(d-c)+1-4*pos(sq(d-1)-e+2*(c-1)))) {
                        ++repaired;
                        return;
                    }
                    ++detailed;
                    I v=ceildiv(e,d);
                    for (I x=ceildiv(e+h,2);x<=min(e,H+f);++x) {
                        I y=e+h-x;
                        if (y<max(0LL,e-c)) continue;
                        I A=min({d-ceildiv(y,m),m+e-x,e});
                        I B=min({d-ceildiv(x,m),m+e-y,e});
                        terminal_boxes(e,h,f,x,v,A,v,B,need-upper);
                        if (six && !unresolved.empty()) {
                            if (collect) retain(before,start,c,upper,need,out);
                            else retry(before,start,c,upper,need,out);
                        }
                    }
                };
                visit(visit,lo,hi);
            }
        }
        if (control) {
            const std::vector<std::array<I,7>> expected{
                {39,39,18,39,3,3,33},{39,39,19,39,3,3,76}
            };
            check(unresolved==expected);
            return;
        }
        check(unresolved.empty());
        std::cout<<d<<" "<<s<<" "<<start<<" "<<windows<<" "<<improved<<" "
                 <<repaired<<" "<<detailed<<" "<<boxes<<" "<<leaves<<" ";
        if (peak==none) std::cout<<"-";
        else std::cout<<peak;
        if (six) std::cout<<" "<<end<<" "<<large<<" "<<repriced<<" "<<transferred;
        std::cout<<std::endl;
    }
};
}
