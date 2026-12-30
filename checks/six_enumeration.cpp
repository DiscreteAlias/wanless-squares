// Define ENUMERATE_SEVEN for the shortfall-seven schedule with the same
// separate arithmetic and search order as the six-below replay.
// Regenerate the input to six_detail.cpp without reading either reference
// table. The Python comparison matches the two outputs afterwards.
#include "multi_replay.hpp"

namespace {
I goal(I a,I b) {return b ? (a/b)*sq(sq(b))+goal(b,a%b) : 0;}

// Only the final deletion may exceed the quarter limit.
I bound(I c,I w) {
    I ones=n*d-c, wanted=goal(n,d)-w;
    check(ones>0 && wanted>0);
    return d*d-(wanted+ones-1)/ones;
}

// As in the four-below audit, for large degrees use the endpoint in
// the direction of the affine slope rather than scanning every degree.
I endpoint(I e) {
    I result=removal(e,e);
    for (I t : {d-2,d-1}) {
        I high=-inf;
        auto line=[&](I a,I b,bool small,bool flipped) {
            if (!small && e>=d && a>=t) return 2*(sq(d)-e)-a;
            I g=min({e-a+1,d-b,d-(e+d-1)/d});
            if (flipped && !small) g=min(g,(d-1)/2);
            if (2*d<(small ? 5 : 3)*a) g=1;
            check(g>=1);
            return 2*a*d+2*e+(2*d-3*a)*g-2*a*(small ? g : b);
        };
        for (I a=1;a<d;++a) for (I b=1;b<d && a+b<=e+1;++b)
            for (bool small : {false,true}) {
                if (small && 2*max(a,b)>d) continue;
                I z=2*e+2*d*(a+b)-3*a*b-4*sq(d)+line(a,b,small,false)+line(b,a,small,true);
                high=max(high,e*z);
            }
        result=min(result,high);
    }
    return result;
}

// Scan y first and split both axes of the maximum-degree box at once.
void finish(I c,I e,I h,I f,I required,I group,I prior) {
    for (I y=0;2*y<=e+h;++y) {
        I x=e+h-y;
        if (x>e || y+c<e || x>(d-m)*m+f) continue;
        I low=d;
        I rows_max=0,cols_max=0;
        for (I a=1;a<=d;++a) {
            if (a*d<e) continue;
            low=min(low,a);
            if (a<=e && m*(d-a)>=y && m+e>=a+x) rows_max=a;
            if (a<=e && m*(d-a)>=x && m+e>=a+y) cols_max=a;
        }
        if (min(rows_max,cols_max)<low || 2*low>e+1) continue;
        I excess=inf;
        auto pass=[&](I A,I B,I capx,I capy,bool single) {
            excess=inf;
            I g=min({x,capx,d-m+f}),l=min({y,capy,d-m+f});
            I value=min(pack(x,g),(d-m)*x+g*f)+min(pack(y,l),(d-m)*y+l*f);
            for (I nu : {0LL,d,2*d,3*d,4*d,6*d,8*d,12*d}) {
                if (!single && nu) break;
                for (I lam : {0LL,d/2,d,2*d}) {
                    auto v=corners_for(e,m,m,g,l,x,y,A,B,lam,nu);
                    I high=-inf;
                    for (I z=0;z<=y;++z) {
                        if (e-x-y+z<0) continue;
                        high=max(high,(e-x-y+z)*v[0]+(x-z)*v[1]+(y-z)*v[2]+z*v[3]);
                    }
                    I trace=high+4*x*y+2*e*e-4*d*d*e+lam*value+2*d*nu;
                    excess=min(excess,trace-required);
                    if (trace<required) return true;
                }
            }
            return false;
        };
        auto split=[&](auto&& self,I loA,I hiA,I loB,I hiB)->void {
            if (loA+loB>e+1) return;
            const bool single=loA==hiA && loB==hiB;
            if (pass(hiA,hiB,d-loB,d-loA,single)) return;
            if (single) {
                check(excess>=0 && excess<inf);
                std::cout<<d<<" "<<d-m<<" "<<group<<" "<<c<<" "<<e<<" "<<h<<" "<<f
                         <<" "<<x<<" "<<loA<<" "<<loB<<" "<<prior<<" "<<excess<<"\n";
                return;
            }
            const I a=(loA+hiA)/2,b=(loB+hiB)/2;
            self(self,loA,a,loB,b);
            if (a<hiA) self(self,a+1,hiA,loB,b);
            if (b<hiB) self(self,loA,a,b+1,hiB);
            if (a<hiA && b<hiB) self(self,a+1,hiA,b+1,hiB);
        };
        split(split,low,rows_max,low,cols_max);
    }
}

void verify(I exterior,I from,I to,std::ostream& counts) {
    rows=terminal=confirmed=0;
    const I target=goal(d,exterior)-sq(sq(exterior));
    if (d<=38) {
        prepare(exterior,target);
    } else {
        m=exterior;
        n=d+m;
        bonus=target;
        deficit=m*d*d*d-sq(m*m)-bonus;
        first.assign(kernel(2*d+m,0,0)+1,-inf);
        for (I t=2;t<I(first.size());++t) first[t]=endpoint(t);
    }
    memo.clear();
    audit::linecost.clear();
#ifdef ENUMERATE_SEVEN
    const bool fine=d<=44 && from==3;
#else
    const bool fine=d<=36 && from==3;
#endif
    Table before,final;
    for (I k=to;k>=2;--k) {
        if (k==2) before=final;
        final=advance(final,k,d,fine);
        if (k>=from) for (I i=kernel(k*d+m,0,0);i>=2;--i) keep(final,i,first.at(i));
    }
    std::map<I,Table> limited;
    const I mass=sq(d*d)+sq(m*m)+bonus;
    for (auto [c,S] : final) {
        I high=bound(c,S);
        if (high<2) continue;
        for (I f=0;f<=m*m && (d-m)*m+f<=c+high;++f) {
            I h=(d-m)*m+f-c;
            I loss=max(sq(m*m)-sq(m*m-f),f*(4*m*m-2*m*(f+1)+f));
            I need=bonus+loss;
            I low=max({2LL,std::abs(h),(c+to-2)/(to-1)});
            I top=min(high,h+2*c);
            if (top<low) continue;
            auto score=[&](I e) {return 4*e>d*d ? S : min(S,removal(e,c));};
            auto possible=[&](I l,I u) {
                const I w=score(u);
                if (l>bound(c,w) || (4*u<=d*d && w+removal(u,h)<need)) return false;
                return audit::moved(d,m,c,f,l,u,mass-w);
            };
            if (!possible(low,top)) continue;
            for (I e=low;e<=top;++e) {
                // Skip a packet only if the entire range fails.
                bool skip=false;
                for (I size : {64LL,16LL,4LL}) {
                    if (e+size-1>top || (e-low)%size) continue;
                    if (!possible(e,e+size-1)) {
                        e+=size-1;
                        skip=true;
                        break;
                    }
                }
                if (skip || !possible(e,e)) continue;
                const I initial=score(e);
                I coarse=pooled(e,h,m,true,f);
                if (initial+coarse<need) continue;
                I prior=initial;
                if (fine) {
                    I K=min(d,m+e-h);
                    if (!limited.count(K)) limited[K]=advance(before,2,K,true);
                    prior=min(prior,limited.at(K).at(c));
                } else if (from==2) prior=min(prior,first_link(c,e,h,f));
                ++rows;
                if (prior+coarse<need || (n*d-c)*(d*d-e)<mass-prior) continue;
                I repair=c*(1+4*(d-c)-4*positive(sq(d-1)-e+2*(c-1)));
                if (c<=d && repair>prior) {++confirmed;continue;}
                ++terminal;
                finish(c,e,h,f,need-prior,from,prior);
            }
        }
    }

    counts<<d<<" "<<d-m<<" "<<from<<" "<<rows<<" "<<confirmed<<" "<<terminal<<"\n";
}
}

int main(int argc,char** argv) {
#ifdef ENUMERATE_SEVEN
    check(argc==4 && std::stoll(argv[3])>0);
    std::ofstream counts(argv[1]);
    for (d=11;d<=153;++d) {
        if (d%std::stoll(argv[3])!=std::stoll(argv[2])) continue;
        if (d>=14 && d<=20) verify(7,2,2,counts);
        verify(d-7,3,26,counts);
        verify(d-7,2,2,counts);
        counts.flush(); std::cout.flush();
    }
#else
    check(argc==2);
    std::ofstream counts(argv[1]);
    for (d=10;d<=131;++d) {
        for (I r=d/3+1;r<=d-6;++r) {
            if (d<=16 || r==d-6) {
                verify(r,2,2,counts);
                verify(r,3,r==d-6 ? 22 : d-1,counts);
            } else if (d==17 && r==6) {
                verify(r,2,2,counts);
            }
        }
    }
#endif
    counts.close();
    check(bool(counts) && bool(std::cout));
}
