// Check the difficult fixed terminal comparisons of shortfall-six.md.
// This program takes no prior scores or corner values on trust. It checks
// the final rows, not the completeness of the outer enumeration.
#include "shortfall_replay_common.hpp"
#include <tuple>

namespace {
using Box=std::array<I,4>;
using Table=std::map<I,I>;

I F(I N,I k) {return k ? (N/k)*sq(k*k)+F(k,N%k) : 0;}
I pack(I x,I G) {
    if (!x) return 0;
    check(G>0);
    I result=0;
    while (x>0) { I z=min(x,G); x-=z; result+=z*z; }
    return result;
}

// At an incidence sum the two exterior terms directly and retain the
// common-hole term as a minimum. Enumerate every allowed exterior degree.
I side(I a,I b,I t,I width,I cap,I count,I next,I price) {
    if (!count) return 0;
    I best=-inf,p=min({a,width,count});
    for (I g=1;g<=cap && g+a<=t+1 && g+b<=d;++g) {
        I outside=min(p*min(width,d-g),d*d-next);
        I val=(2*d-4*a+p-price)*g+2*a*min(g,b)+2*outside;
        best=max(best,val);
    }
    return best;
}

Box box_scores(I t,I width,I x,I y,I G,I L,I A,I B,I next,I price,I nu) {
    Box v{-inf,-inf,-inf,-inf};
    for (I a=1;a<=A;++a) for (I b=1;b<=B;++b) {
        if (a+b>t+1) continue;
        I V=2*d*(a+b)-3*a*b-positive(a*b-t)-nu/a-nu/b;
        I X=side(a,b,t,width,G,x,next,price);
        I Y=side(b,a,t,width,L,y,next,price);
        for (I i : {0,1}) for (I j : {0,1})
            v[i+2*j]=max(v[i+2*j],V+i*X+j*Y-4*i*j*a*b);
    }
    return v;
}

// Enumerate the true maximum of the internal per-hole relaxation at each
// permitted cap. Price the four corners using each integer twice-overlap.
std::map<std::pair<I,I>,Box> cached;
std::map<Box,I> bounds;
I intermediate(I c,I t,I r,I next) {
    I j=r-c, A=d-(r>c || c<t);
    Box key{t,j,A,next};
    if (bounds.count(key)) return bounds.at(key);
    auto pair=std::make_pair(t,next);
    if (!cached.count(pair)) {
        I G=d-1-(t-1)/d;
        cached[pair]=box_scores(t,d,d,d,G,G,d,d,next,0,0);
    }
    Box v=cached.at(pair);
    I base=-4*d*d*t+2*t*t;
    check(v[1]==v[2] && v[0]>=0 && v[1]>=0 && v[3]>=0);
    I peak=-inf;
    for (I z=0;z<=t+j;++z) {
        if (z<2*j) continue;
        peak=max(peak,(z-2*j)*v[0]+2*(t+j-z)*v[1]+z*v[3]);
    }
    I best=-inf;
    for (I a=1;a<=A;++a) for (I b=1;b<=A && a+b<=t+1;++b)
        best=max(best,2*d*(a+b)-4*a*b+min(t,a*b));
    return bounds[key]=min({removal(t,j),base+sq(t+j)+peak/2,
                    base+t*best+(2*d*d-2*t-1)*(t+j)});
}

void keep(Table& a,I index,I v) {
    if (!a.count(index) || a.at(index)>v) a[index]=v;
}

// Minimize the trace still required on the remaining matrix. The penultimate
// cap on forward degree is d for every multi-step row read by this program.
Table prior(I next) {
    Table state;
    for (I k=22;k>=2;--k) {
        Table after;
        I target=F(k*d+m,d);
        for (auto [c,need] : state) {
            I total=(k*d+m)*d-c;
            check(total>0 && need>0);
            I high=d*d-1-(need-1)/total;
            check(4*high<=d*d);
            for (I r=0;r<=c+high;++r)
                for (I t=max(2LL,std::abs(r-c));t<=min(c+r,high);++t)
                    keep(after,r,need-sq(d*d)-intermediate(c,t,r,k==2?next:0));
        }
        if (k>2) for (I t=2;t<=kernel(k*d+m,0,0);++t)
            keep(after,t,target-sq(d*d)-first.at(t));
        state.swap(after);
    }
    for (auto& entry : state) entry.second=F(n,d)-entry.second;
    return state;
}

I regular(I c,I e,I h,I f,I support) {
    I cap=min(d-1,m+e-support);
    I G=0;
    for (I i=1;i<=d;++i)
        if (d*(d-i)>=c && (i<=d-m+f || (i<=e-h && m*(d-i)>=h))) G=i;
    check(G>0);
    I best=inf;
    for (I lam : {2*d,d,d/2,0LL}) for (I nu : {6*d,4*d,2*d,3*d/2,d,0LL}) {
        Box v=box_scores(c,d,c,c,G,G,cap,cap,e,lam,nu);
        I val=c*(v[3]+6*c-4*d*d)+2*nu*d+2*lam*pack(c,G);
        best=min(best,val);
    }
    return min(best,first.at(c));
}

I terminal(I e,I h,I f,I x,I A,I B,bool extra) {
    I y=e+h-x, G=min({x,d-B,d-m+f}), L=min({y,d-A,d-m+f});
    I moment=min(pack(x,G),(d-m)*x+G*f)+min(pack(y,L),(d-m)*y+L*f);
    I best=inf;
    std::vector<I> prices{0,d/2,d,2*d};
    if (extra) prices={d/4,3*d/4};
    for (I lam : prices) for (I nu : {0LL,d,2*d,3*d,4*d,6*d,8*d,12*d}) {
        Box v=box_scores(e,m,x,y,G,L,A,B,0,lam,nu);
        I high=-inf;
        for (I z=0;z<=e;++z) {
            if (z>min(x,y) || e-x-y+z<0) continue;
            high=max(high,(e-x-y+z)*v[0]+(x-z)*v[1]+(y-z)*v[2]+z*v[3]);
        }
        best=min(best,high+lam*moment+2*d*nu);
    }
    return best+4*x*y-4*e*d*d+2*e*e;
}
}

int main() {
    I s,group,c,e,h,f,x,A,B,old,raw,improved;
    I two=0,many=0,worst=-inf,small=0;
    Table initial,corrected;
    std::pair<I,I> last{};
    while (std::cin>>d>>s>>group>>c>>e>>h>>f>>x>>A>>B>>old>>raw>>improved) {
        if (last!=std::make_pair(d,s)) {
            prepare(d-s,F(d,d-s)-sq(sq(d-s)));
            check(bonus==F(d,s)-sq(sq(s)));
            cached.clear(); bounds.clear();
            initial.clear(); corrected.clear();
            last={d,s};
        }
        I y=e+h-x;
        check(y<=x && x<=e && y>=e-c && f==c+h-s*m && raw>=0);
        I loss=max(sq(m*m)-sq(m*m-f),f*(4*m*m-2*m*(f+1)+f));
        I v=terminal(e,h,f,x,A,B,false);
        I sum=old+v-bonus-loss;
        check(sum==raw && 4*e<=d*d);
        I common=removal(e,c);
        if (group==2) {
            check(old==min(common,regular(c,e,h,f,h)));
            check(improved==min(old,regular(c,e,h,f,y)));
            v=min(v,terminal(e,h,f,x,A,B,true));
            if (m<=6) {
                // Independent finite maximization using column degrees
                // in decreasing order, one column at a time.
                check(m==6 && d==16 && (f==7 || f==8));
                std::map<std::pair<I,I>,I> dp{{{0,m},0}};
                for (I j=1;j<=m;++j) {
                    std::map<std::pair<I,I>,I> next;
                    for (auto [key,value] : dp)
                        for (I a=0;a<=key.second;++a) {
                            I& entry=next[{key.first+a,a}];
                            entry=max(entry,value+(2*j-1)*a*a);
                        }
                    dp.swap(next);
                }
                I top=-inf;
                for (auto [key,value] : dp) if (key.first==m*m-f) top=max(top,value);
                check(top>=0);
                if (f==8) check(top==724 && v+improved-bonus-loss==28);
                loss=max(loss,sq(m*m)-top);
                ++small;
            }
            ++two;
        } else {
            check(group==3 && s==6 && d>=26 && d<=29 && m+e-h>=d && e>=d*d/6);
            if (initial.empty()) { initial=prior(0); corrected=prior(d*d/6); }
            check(old==min(common,initial.at(c)) && improved==min(old,corrected.at(c)));
            ++many;
        }
        worst=max(worst,v+improved-bonus-loss);
    }
    check(std::cin.eof() && two==13 && small==2 && many==200 && worst<0);
    std::cout<<"checked "<<two<<" regular and "<<many<<" multi-step boxes, maximum excess "<<worst<<"\n";
}
