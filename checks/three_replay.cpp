// Independent shortfall-three arithmetic. Scan all integer hole differences W,
// all incident hole degrees i,j and all crossing degrees in the end steps.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using I = long long;
using std::max;
using std::min;
constexpr I inf = 1LL << 50;
I sq(I x) { return x*x; }
I positive(I x) { return max(0LL,x); }
void check(bool ok) {
    if (!ok) throw std::logic_error("shortfall-three replay failed");
}

I d,m,n,bonus,deficit;
I rectangles = 0, singles = 0, corners = 0, differences = 0;
std::vector<I> first;

I first_score(I e,I threshold) {
    I result=-inf, cap=d-1-(e-1)/d;
    for (bool low : {true,false}) {
        I A=low ? d/2 : d-1, t=low ? 2 : 0;
        auto line = [&](I a,I b,bool column) {
            if (!low && e>=d && a>=threshold) return 2*(d*d-e)-a;
            I hi=min({cap,d-b,e+1-a});
            if (!low && column) hi=min(hi,(d-1)/2);
            I v=-inf;
            for (I g=1; g<=hi; ++g)
                v=max(v,2*(d-a)*g+2*a*(d-g)+a*g+t*a*(b-g)+2*(e-a*b));
            check(v!=-inf);
            return v;
        };
        for (I a=1; a<=A; ++a) for (I b=1; b<=A; ++b) {
            if (a+b>e+1) continue;
            I term=2*d*(a+b)-3*a*b-4*d*d+2*e+line(a,b,false)+line(b,a,true);
            result=max(result,e*term);
        }
    }
    check(result!=-inf);
    return result;
}

I removal(I e,I h) {
    check(2<=e && 4*e<=d*d);
    return min(2*(d*d-e)*h,2*e*(d*d+2*e)*h/(d*d));
}

// Last deletion in the original partition. Enumerate the smaller crossing
// count, maximum hole degrees on the two shores, and all exterior degrees.
I direct(I c,I e,I f) {
    ++corners;
    I h=(d-m)*m+f-c, total=e+h;
    I answer=-inf;
    for (I y=0; 2*y<=total; ++y) {
        I x=total-y;
        if (x>e || x>(d-m)*m+f || y<e-c) continue;
        for (I B=1; B<=d; ++B) for (I A=1; A<=d; ++A) {
            if (min(A,B)*d<e || A+B>e+1 || x>m*(d-B) || y>m*(d-A)) continue;
            if (A+x>m+e || B+y>m+e) continue;
            I best=inf;
            for (I t : {0,2}) {
                auto line = [&](I a,I b,I opposite,I count) {
                    if (!count) return 0LL;
                    I hi=min({count,e+1-a,d-m+f,d-opposite});
                    I p=min({a,count,m}), z=-inf;
                    for (I g=1; g<=hi; ++g) {
                        I raw=2*((d-a)*g+min(m,d-g)*p)+p*g;
                        z=max(z,raw+t*a*(b-g));
                    }
                    check(z!=-inf);
                    return z;
                };
                std::array<I,4> val{-inf,-inf,-inf,-inf};
                for (I a=1; a<=A; ++a) for (I b=1; b<=B; ++b) {
                    I base=2*d*(a+b)-4*a*b+min(e,a*b);
                    I l=line(a,b,B,x), r=line(b,a,A,y);
                    for (I i : {0,1}) for (I j : {0,1})
                        val[i+2*j]=max(val[i+2*j],base+i*l+j*r-4*i*j*a*b);
                }
                // The mass objective is affine and both endpoints integral.
                I upper=-inf;
                for (I z=positive(h); z<=y; ++z)
                    upper=max(upper,val[3]*z+val[2]*(y-z)+val[1]*(x-z)+val[0]*(z-h));
                check(upper!=-inf);
                best=min(best,upper);
            }
            answer=max(answer,best+4*x*y-4*d*d*e+2*e*e);
        }
    }
    return answer;
}

// Line bounds depend only on the two dimensions and the price. Cache after
// looping over every legal i and j, with no breakpoint reduction.
std::map<std::array<I,3>,I> cache;
I line_bound(I rows,I cols,I price) {
    std::array<I,3> key{rows,cols,price};
    auto it=cache.find(key);
    if (it!=cache.end()) return it->second;
    I best=-inf;
    for (I i=1; i<=cols; ++i) for (I j=1; j<=rows; ++j) {
        I a=cols-i, b=rows-j;
        if (max(a,b)>d) continue;
        I p=min(a,d-a), q=min(b,d-b);
        I row=2*(n-rows)-max(1LL,d-(n-rows));
        I col=2*(n-cols)-max(1LL,d-(n-cols));
        I charge=0;
        for (I x : {0LL,p}) for (I y : {0LL,q})
            charge=max(charge,row*x+col*y-2*x*y);
        I term=2*rows*i+2*cols*j-4*i*j-4*rows*cols+charge;
        term-=price*(d-a-p)/i+price*(d-b-q)/j;
        best=max(best,term);
    }
    check(best!=-inf);
    return cache[key]=best;
}

bool can_leave(I size,I count,I holes) {
    I loss=size-(d-1)/2;
    for (I j=1; j<=count; ++j)
        if (j*loss-(j/2)*(j-j/2)>holes) return false;
    return true;
}

I lower_holes(I R,I C,I minimum) {
    I padding=d*d-min(R,d)*min(C,d);
    return max({0LL,R*(C-d),C*(R-d),minimum-padding});
}

// The bound here is for T(M)-d^4-m^4. It also applies with a range
// [minimum,maximum] for the holes in the initial heaviest block.
I repartition(I c,I f,I minimum,I maximum) {
    ++rectangles;
    I cut=min(2*((d-m)*m+f),maximum+(d-m)*m+f-c);
    I t=d/2;
    if (m<=t || cut+2*c>=2*t*(d-t)) return inf;
    I best=-inf;
    for (I C=t+1; C<n-t; ++C) for (I R=C; R<n-t; ++R) {
        I Q=n-C, P=n-R;
        if (!can_leave(d,positive(d-C)+positive(d-R),maximum)) continue;
        if (!can_leave(m,positive(C-d)+positive(R-d),f)) continue;
        if (R*positive(d-C)+P*positive(d-Q)>cut+c ||
            C*positive(d-R)+Q*positive(d-P)>cut+c) continue;
        I base=n*d-c-R*C-P*Q;
        I limit=cut-std::abs(d-C)-std::abs(d-R)-base;
        I u0=lower_holes(R,C,minimum), v0=lower_holes(P,Q,minimum);
        if (limit<u0+v0) continue;
        I xcoef=2*(C*(d-P)+P*(d-C))+positive(d-C)*positive(d-P);
        I ycoef=2*(R*(d-Q)+Q*(d-R))+positive(d-R)*positive(d-Q);
        I local=inf;
        for (I price : {0LL,4*d}) {
            I F=line_bound(R,C,price), G=line_bound(P,Q,price);
            I high=-inf;
            // W=u-v. Retain the original two cut inequalities, without
            // constructing vertices of the feasible polygon in (Z,W).
            for (I W=2*u0-limit; W<=limit-2*v0; ++W) {
                if (base>R*(d-C)+C*(d-R)+W || base>P*(d-Q)+Q*(d-P)-W) continue;
                ++differences;
                // At fixed W the expression is convex in Z. The upper
                // endpoint may be half-integral in u,v, which is safe.
                for (I Z : {max(2*u0-W,2*v0+W),limit}) {
                    I twice_u=Z+W, twice_v=Z-W, w=base+Z;
                    I raw=16*(sq(R*C)+sq(P*Q)-sq(d*d)-sq(m*m)+2*price*c);
                    raw+=8*(twice_u*F+twice_v*G)+12*(sq(twice_u)+sq(twice_v));
                    raw+=16*sq(w)+8*w*(xcoef+ycoef)+sq(xcoef-ycoef);
                    high=max(high,raw);
                }
            }
            local=min(local,high);
        }
        best=max(best,local);
    }
    if (best==-inf) return -inf;
    return (best-(best<0 ? 15 : 0))/16;
}

I kernel(I side,I missing,I score) {
    I ones=side*d-missing;
    I required=side*d*d*d-deficit-score;
    check(ones>0 && required>0);
    I holes=d*d-1-(required-1)/ones;
    check(holes<2 || 4*holes<=d*d);
    return holes;
}

I compare(I q) {
    rectangles=singles=corners=0;
    std::map<I,I> data;
    for (I e=kernel(q*d+m,0,0); e>=2; --e) data[e]=first.at(e);
    for (I side=(q-1)*d+m; side>n; side-=d) {
        std::map<I,I> next;
        for (auto [c,score] : data) {
            I high=kernel(side,c,score);
            if (high<2) continue;
            for (I out=positive(c-high); out<=c+high; ++out) {
                if (out+c<2) continue;
                I value=score+removal(high,out-c);
                if (!next.count(out) || next.at(out)<value) next[out]=value;
            }
        }
        data.swap(next);
    }
    I result=-inf;
    for (auto [c,score] : data) {
        I high=kernel(n,c,score);
        if (high<2) continue;
        for (I f=0; f<=m*m && f+(d-m)*m<=c+high; ++f) {
            I h=(d-m)*m+f-c;
            if (h < -high) continue;
            I loss=max(sq(m*m)-sq(m*m-f),f*(4*m*m-2*m*(f+1)+f));
            I need=bonus-score;
            if (removal(high,h)<need+loss) continue;
            I low=max({2LL,std::abs(h),1+(c-1)/(q-1)});
            I last=min(high,h+2*c);
            if (low>last || repartition(c,f,low,last)<need) continue;
            for (I e=last; e>=low; --e) {
                if (removal(e,h)<need+loss) break;
                ++singles;
                if (repartition(c,f,e,e)<need) continue;
                check(d<=16);
                I fixed=direct(c,e,f);
                if (fixed!=-inf) result=max(result,fixed-loss-need);
            }
        }
    }
    return result;
}
void prepare(I exterior,I target) {
    m=exterior;
    n=d+m;
    bonus=target;
    deficit=m*d*d*d-sq(m*m)-bonus;
    first.assign(kernel(2*d+m,0,0)+1,-inf);
    for (I e=2; e<static_cast<I>(first.size()); ++e)
        first[e]=min({first_score(e,d-1),first_score(e,d-2),removal(e,e)});
    cache.clear();
}
} // namespace

int main() {
    for (d=5; d<=65; ++d) {
        prepare(d-3,27*(d-3)-(d%3==0 ? 0 : d%3==1 ? 24 : 36));
        for (I q=2; q<=10; ++q) {
            I result=compare(q);
            std::cout<<d<<' '<<q<<' '<<rectangles<<' '<<singles<<' '<<corners<<' '
                     <<(result==-inf ? "excluded" : std::to_string(result))<<'\n';
            check(result<0);
        }
        std::cout.flush();
    }
    for (d=7; d<=8; ++d) {
        // The bonuses are 3^4+3 and 3^4+2^4+2.
        prepare(3,d==7 ? 84 : 99);
        I result=compare(2);
        std::cout<<"inner "<<d<<' '<<result<<'\n';
        check(result<0);
    }
    std::cerr<<"Independent replay passed, "<<differences<<" integer differences checked\n";
}
