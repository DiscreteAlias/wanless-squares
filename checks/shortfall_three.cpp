// Integer comparison in docs/shortfall-three.md. All counts are unscaled.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using I = long long;
using std::max;
using std::min;
constexpr I none = -(1LL << 60);
void check(bool ok) {
    if (!ok) throw std::logic_error("finite comparison failed");
}
I sq(I x) { return x*x; }
I pos(I x) { return max(0LL,x); }
I target(I n, I d) {
    return d ? (n/d)*sq(sq(d))+target(d,n%d) : 0;
}

struct Comparison {
    const I d,s,m,H,R,D;
    std::vector<I> first;
    std::map<std::tuple<I,I,I>,I> coefficients;
    I groups=0, splits=0, fixed=0;

    Comparison(I degree,I shortfall) :
        d(degree), s(shortfall), m(d-s), H(s*m), R(target(d,s)-sq(sq(s))),
        D(m*d*d*d-sq(sq(m))-R), first(D/((2*d+m)*d)+1) {
        for (I e=2;e<I(first.size());++e)
            first[e]=min(initial(e,d-1),initial(e,d-2));
    }

    // Use one threshold for an entire evaluation.
    I initial(I e,I threshold) const {
        I best=none;
        const I cap=d-(e+d-1)/d;
        for (I t : {0LL,2LL}) {
            const I A=t ? d/2 : d-1;
            auto line=[&](I a,I b,I g) {
                if (!t && e>=d && a>=threshold) return 2*d*d-2*e-a;
                const I w=2*d-(3+t)*a;
                return 2*d*a+max(w,w*min(g,e+1-a))+(t-2)*a*b+2*e;
            };
            for (I a=1;a<=min(A,e);++a) for (I b=1;b<=min(A,e+1-a);++b) {
                const I x=line(a,b,min(d-b,cap));
                const I y=line(b,a,min({d-a,cap,t ? d : (d-1)/2}));
                best=max(best,-4*d*d+2*e+2*d*(a+b)-3*a*b+x+y);
            }
        }
        check(best!=none);
        return e*best;
    }

    I removal(I e,I h) const {
        check(4*e<=d*d);
        if (h<0) return 2*(d*d-e)*h;
        return (2*d*d+4*e)*e*h/(d*d);
    }

    I loss(I f) const {
        return max((2*m*m-f)*f,4*m*m*f-(2*m-3)*(f*f+f)-2*f*f-3*f);
    }

    // Last deletion with the original two squares kept fixed.
    I original(I c,I e,I h,I f) const {
        I best=none;
        const I lo=(e+d-1)/d;
        for (I x=(e+h+1)/2;x<=min(e,H+f);++x) {
            const I y=e+h-x;
            if (y<max(0LL,e-c)) continue;
            for (I A=lo;A<=min({d-(y+m-1)/m,m+e-x,e});++A)
                for (I B=lo;B<=min({d-(x+m-1)/m,m+e-y,e+1-A});++B) {
                    I upper=-none;
                    for (I t : {0LL,2LL}) {
                        auto line=[&](I a,I b,I cap,I count) {
                            if (!count) return 0LL;
                            const I p=min({a,m,count}), G=min({cap,count,e+1-a,s+f});
                            check(G>=1);
                            I ans=none;
                            for (I g : {1LL,min(G,s),G}) {
                                ans=max(ans,2*(d-a)*g+2*p*min(m,d-g)+p*g-t*a*g);
                            }
                            return ans+t*a*b;
                        };
                        I v00=none,v10=none,v01=none,v11=none;
                        for (I a=1;a<=A;++a) for (I b=1;b<=B;++b) {
                            const I v=2*d*(a+b)-4*a*b+min(e,a*b);
                            const I X=line(a,b,d-B,x), Y=line(b,a,d-A,y);
                            v00=max(v00,v);
                            v10=max(v10,v+X);
                            v01=max(v01,v+Y);
                            v11=max(v11,v+X+Y-4*a*b);
                        }
                        const I z=v00+v11>v10+v01 ? y : pos(h);
                        upper=min(upper,(z-h)*v00+(x-z)*v10+(y-z)*v01+z*v11);
                    }
                    best=max(best,upper+4*x*y);
                }
        }
        return best==none ? none : best-4*d*d*e+2*e*e;
    }

    // The per-hole upper bound depends only on sizes and price.
    I coefficient(I r,I t,I price) {
        auto key=std::make_tuple(r,t,price);
        auto it=coefficients.find(key);
        if (it!=coefficients.end()) return it->second;
        const I A=d-r, B=d-t, P=m+r, Q=m+t;
        const I i0=max(1LL,-t), j0=max(1LL,-r);
        I best=none;
        for (I i : {i0,B-d/2,B-(d+1)/2,B})
            for (I j : {j0,A-d/2,A-(d+1)/2,A}) {
                if (i<i0 || j<j0) continue;
                const I p=min(t+i,B-i), q=min(r+j,A-j);
                const I X=(2*P-max(1LL,s-r))*p, Y=(2*Q-max(1LL,s-t))*q;
                check(p>=0 && q>=0 && X>=0 && Y>=0);
                const I base=-4*A*B+2*A*i+2*B*j-4*i*j;
                // Round each subtracted nonnegative fraction down.
                best=max(best,base+max({X,Y,X+Y-2*p*q})
                         -price*(t+i-p)/i-price*(r+j-q)/j);
            }
        check(best!=none);
        return coefficients[key]=best;
    }

    // Returns an upper bound on T(M)-d^4-m^4. The two sentinels
    // distinguish an impossible profile from an unavailable size bound.
    I rectangles(I c,I lo,I hi,I f) {
        ++groups;
        const I cut=min(2*(H+f),H+f+hi-c), L=d/2+1;
        if (m<L || 2*(d/2)*(d-d/2)<=cut+2*c) return -none;
        auto need=[&](I n,I out) {
            const I a=n-(d-1)/2, k=min(2*a,out);
            return a*k-k*k/4;
        };
        auto lower=[&](I r,I t) {
            const I A=d-r, B=d-t;
            return max({A*pos(-t),B*pos(-r),lo-d*d+min(d,A)*min(d,B)});
        };
        I best=none;
        for (I r=L-m;r<=d-L;++r) for (I t=r;t<=d-L;++t) {
            if (need(m,pos(-r)+pos(-t))>f || need(d,pos(r)+pos(t))>hi) continue;
            const I A=d-r, B=d-t, P=m+r, Q=m+t;
            if (max(A*pos(t)+P*pos(s-t),B*pos(r)+Q*pos(s-r))>cut+c) continue;
            const I K=(d+m)*d-c-A*B-P*Q;
            const I cap=cut-std::abs(r)-std::abs(t)-K;
            const I u0=lower(r,t), v0=lower(s-r,s-t), center=m*(s-r-t);
            const I left=max(2*u0-cap,center-c), right=min(cap-2*v0,center+c);
            if (left>right) continue;
            const I a=2*B*(s-r)+2*P*t+pos(t)*pos(s-r);
            const I b=2*A*(s-t)+2*Q*r+pos(r)*pos(s-t);
            const I base=sq(A*B)+sq(P*Q)-sq(d*d)-sq(m*m);
            I upper=-none;
            for (I price : {0LL,4*d}) {
                const I F=coefficient(r,t,price), G=coefficient(s-r,s-t,price);
                I peak=none;
                for (I W : {left,right,u0-v0}) {
                    if (W<left || W>right) continue;
                    for (I Z : {max(2*u0-W,2*v0+W),cap}) {
                        const I sum=K+Z, twice_u=Z+W, twice_v=Z-W;
                        const I value=16*(base+sq(sum)+2*price*c)+sq(a-b)
                            +8*(F*twice_u+G*twice_v+(a+b)*sum)
                            +12*(sq(twice_u)+sq(twice_v));
                        peak=max(peak,value/16-(value%16<0));
                    }
                }
                check(peak!=none);
                upper=min(upper,peak);
            }
            best=max(best,upper);
        }
        return best;
    }

    I compare(I q) {
        std::map<I,I> scores{{0,0}};
        I worst=none;
        for (I k=q;k>=1;--k) {
            std::map<I,I> next;
            const I n=k*d+m;
            for (auto [c,S] : scores) {
                check(c>=0 && n*d>c);
                const I numerator=D+S-d*d*c;
                if (numerator<2*(n*d-c)) continue;
                const I U=numerator/(n*d-c);
                check(4*U<=d*d);
                if (k>1) {
                    for (I h=max({-U,2-2*c,-c});h<=U;++h) {
                        I score=S+removal(U,h);
                        if (k==q) {
                            check(h>=2 && h<I(first.size()));
                            score=min(first[h],removal(h,h));
                        }
                        auto [it,added]=next.emplace(c+h,score);
                        if (!added) it->second=max(it->second,score);
                    }
                    continue;
                }
                for (I h=max({-U,H-c,2-2*c});h<=U;++h) {
                    const I f=c+h-H;
                    if (f>m*m || S+removal(U,h)-loss(f)<R) continue;
                    const I lo=max({2LL,std::abs(h),(c+q-2)/(q-1)});
                    const I hi=min(U,h+2*c);
                    if (lo>hi || S+rectangles(c,lo,hi,f)<R) continue;
                    for (I e=lo;e<=hi;++e) {
                        if (S+removal(e,h)-loss(f)<R) continue;
                        ++splits;
                        if (S+rectangles(c,e,e,f)<R) continue;
                        ++fixed;
                        const I v=original(c,e,h,f);
                        if (v!=none) worst=max(worst,S+v-loss(f)-R);
                    }
                }
            }
            scores.swap(next);
        }
        return worst;
    }
};

int main(int argc, char **argv) {
    if (argc==2 && std::string(argv[1])=="--boundary") {
        // A nonnegative answer is expected for this test of the relaxation.
        Comparison next(9,4);
        const I result=next.compare(2);
        check(result==93);
        std::cout<<"Shortfall 4 control at (9,2) left excess "<<result<<'\n';
        return 0;
    }
    check(argc==1);
    for (I d=5;d<=65;++d) {
        Comparison cmp(d,3);
        for (I q=2;q<=10;++q) {
            cmp.groups=cmp.splits=cmp.fixed=0;
            const I v=cmp.compare(q);
            check(v<0);
            std::cout<<d<<" "<<q<<" "<<cmp.groups<<" "<<cmp.splits<<" "<<cmp.fixed<<" ";
            if (v==none) std::cout<<"excluded\n";
            else std::cout<<v<<'\n';
        }
    }
    for (I d : {7,8}) {
        Comparison cmp(d,d-3);
        const I v=cmp.compare(2);
        check(v<0 && v!=none);
        std::cout<<"inner "<<d<<" "<<v<<'\n';
    }
}
