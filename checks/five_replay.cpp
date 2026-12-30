#include "multi_replay.hpp"

namespace {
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
