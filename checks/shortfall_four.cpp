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

// Direct controls. A bit in position j denotes a neighbor in column j.
using Matrix = std::vector<unsigned>;
I weight(unsigned x) {
    I result=0;
    for (;x;x&=x-1) ++result;
    return result;
}
I trace(const Matrix& a) {
    I sum=0;
    for (unsigned x : a) for (unsigned y : a) sum+=sq(weight(x&y));
    return sum;
}

// For every set of d columns, choose the d heaviest rows against it.
// Use complements of the neighborhoods only implicitly in the bit masks.
I fewest_holes(const Matrix& a,I d) {
    const I n=a.size();
    check(0<d && d<n && n<=23);
    I best=0;
    std::vector<I> counts(n);
    auto select=[&](auto&& self,I i,I left,unsigned columns)->void {
        if (left) {
            for (;i<=n-left;++i) self(self,i+1,left-1,columns|(1u<<i));
            return;
        }
        for (I j=0;j<n;++j) counts[j]=weight(a[j]&columns);
        std::sort(counts.rbegin(),counts.rend());
        I total=0;
        for (I j=0;j<d;++j) total+=counts[j];
        best=max(best,total);
    };
    select(select,0,d,0);
    return d*d-best;
}

void witness() {
    const Matrix graph{
        786940,4719097,3146227,4456935,4194799,262623,524735,1048959,2097407,
        1046528,3404288,5498368,6540800,1023488,998912,3309056,5307904,2227712,
        7365161,6595666,5031046,2038020,3872792
    };
    for (unsigned x : graph) check(weight(x)==9 && !(x>>23));
    for (I j=0;j<23;++j) {
        I count=0;
        for (unsigned x : graph) count+=(x>>j)&1u;
        check(count==9);
    }
    Matrix middle,tail;
    for (I i=9;i<23;++i) middle.push_back(graph[i]>>9);
    for (I i=9;i<14;++i) tail.push_back(middle[i]>>9);
    auto holes=[](const Matrix& a) {
        I e=81;
        for (I i=0;i<9;++i) e-=weight(a[i]&511);
        return e;
    };
    check(holes(graph)==13 && fewest_holes(graph,9)==13);
    check(holes(middle)==17 && fewest_holes(middle,9)==17);
    I c=126,f=25;
    for (unsigned x : middle) c-=weight(x);
    for (unsigned x : tail) f-=weight(x);
    check(c==13 && f==10 && 20+f-c==17);
    check(trace(graph)-trace(middle)-6561==-1491);
    check(trace(middle)-trace(tail)-6561==-1483);
    check(625-trace(tail)==530 && trace(graph)-2*6561-885==-3764);
    Four test(9,4);
    check(test.conditioned(c,8)==403 && test.conditioned(c,5)==65);
    check(test.terminal(c,17,17,f)==294);
    std::cerr<<"Regular (13,17) profile, trace gap -3764\n";
}

void census() {
    Four test(3,1);
    I total=0,greedy=0,saturated=0;
    std::map<std::array<I,3>,I> bounds;
    Matrix v(5);
    auto visit=[&](auto&& self,I i)->void {
        if (i<5) {
            for (unsigned row=0;row<32;++row) if (weight(row)<=3) {
                v[i]=row;
                self(self,i+1);
            }
            return;
        }
        for (I j=0;j<5;++j) {
            I count=0;
            for (unsigned x : v) count+=(x>>j)&1u;
            if (count>3) return;
        }
        ++total;
        const I top=weight(v[0]&7)+weight(v[1]&7)+weight(v[2]&7);
        if (top==9) return;
        for (unsigned cols=1;cols<32;++cols) if (weight(cols)==3) {
            I a=0,b=0,c=0;
            for (unsigned row : v) {
                I x=weight(cols&row);
                if (x>a) std::swap(a,x);
                if (x>b) std::swap(b,x);
                c=max(c,x);
            }
            if (a+b+c>top) return;
        }
        ++greedy;
        const Matrix tail{v[3]>>3,v[4]>>3};
        I c=15;
        for (unsigned row : v) c-=weight(row);
        const I e=9-top,f=4-weight(tail[0])-weight(tail[1]),h=f+2-c;
        if (h==e) ++saturated;
        std::array<I,3> key{e,c,h};
        if (!bounds.count(key))
            bounds[key]=min(test.basic(e,h,f),test.terminal(c,e,h,f));
        check(trace(v)-trace(tail)-81<=bounds.at(key));
    };
    visit(visit,0);
    check(total==6474726 && greedy==245821 && saturated==4896 && bounds.size()==111);
    std::cerr<<"Terminal matrices "<<greedy<<", saturated "<<saturated
             <<", profiles "<<bounds.size()<<"\n";
}
}

int main(int argc,char** argv) {
    check(argc==2);
    if (std::string(argv[1])=="--controls") {
        witness();
        census();
        return 0;
    }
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
