// Second calculation for shortfall five. Use the alternative first
// estimate and the half-plane test, with no calls to shortfall_walks.hpp.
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

// First bound the whole range. If it fails, check each integral pair of
// maximum degrees. The coarse range is allowed to be empty.
void finish(I c,I e,I h,I f,I required) {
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
        auto pass=[&](I A,I B,I capx,I capy,bool single) {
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
                    if (trace<required) return true;
                }
            }
            return false;
        };
        if (pass(rows_max,cols_max,d-low,d-low,false)) continue;
        for (I A=low;A<=rows_max;++A) for (I B=low;B<=cols_max;++B)
            if (A+B<=e+1) check(pass(A,B,d-B,d-A,true));
    }
}

void verify(I exterior,I from,I to,std::ostream& out) {
    // The two possible remainders are 5 and d-5. Use complement symmetry.
    I t=d%5;
    I target=625*(d/5-1)+(t ? (5/t)*sq(t*t) : 0);
    for (I a=t,b=t?5%t:0;b;) {
        target+=(a/b)*sq(b*b);
        I r=a%b; a=b; b=r;
    }
    prepare(exterior,target);
    check(exterior==5 || d-exterior==5);
    memo.clear();
    audit::linecost.clear();
    const bool fine=d<=29 && from==3;
    Table before,final;
    for (I k=to;k>=2;--k) {
        if (k==2) before=final;
        final=advance(final,k,d,fine);
        if (k>=from) for (I i=kernel(k*d+m,0,0);i>=2;--i) keep(final,i,first.at(i));
    }
    std::map<I,Table> limited;
    const I mass=sq(d*d)+sq(m*m)+bonus;
    for (auto [c,S] : final) {
        I high=kernel(n,c,S);
        if (high<2) continue;
        for (I f=0;f<=m*m && (d-m)*m+f<=c+high;++f) {
            I h=(d-m)*m+f-c;
            I loss=max(sq(m*m)-sq(m*m-f),f*(4*m*m-2*m*(f+1)+f));
            I need=bonus+loss;
            I low=max({2LL,std::abs(h),(c+to-2)/(to-1)});
            I top=min(high,h+2*c);
            if (top<low) continue;
            I base=min(S,removal(top,c));
            if (base+removal(top,h)<need || low>kernel(n,c,base)) continue;
            if (!audit::moved(d,m,c,f,low,top,mass-base)) continue;
            for (I e=low;e<=top;++e) {
                I initial=min(S,removal(e,c));
                if (e>kernel(n,c,initial) || removal(e,h)+initial<need) continue;
                I coarse=pooled(e,h,m,true,f);
                if (initial+coarse<need || !audit::moved(d,m,c,f,e,e,mass-initial)) continue;
                I bound=initial;
                if (fine) {
                    I K=min(d,m+e-h);
                    if (!limited.count(K)) limited[K]=advance(before,2,K,true);
                    bound=min(bound,limited.at(K).at(c));
                } else if (from==2) bound=min(bound,first_link(c,e,h,f));
                ++rows;
                out<<d<<" "<<m<<" "<<from<<" "<<c<<" "<<f<<" "<<e<<" "<<initial<<" "<<coarse<<" "<<bound<<"\n";
                if (bound+coarse<need || (n*d-c)*(d*d-e)<mass-bound) continue;
                I repair=c*(1+4*(d-c)-4*positive(sq(d-1)-e+2*(c-1)));
                if (c<=d && repair>bound) {++confirmed;continue;}
                ++terminal;
                finish(c,e,h,f,need-bound);
            }
        }
    }
}
}

int main(int argc,char** argv) {
    check(argc==2);
    std::ofstream out(argv[1]);
    for (d=10;d<=14;++d) verify(5,2,2,out);
    for (d=8;d<=109;++d) {
        verify(d-5,2,2,out);
        verify(d-5,3,18,out);
    }
    check(rows==12331 && terminal==4958 && confirmed==2026);
    out.close();
    check(bool(out));
}
