// Independent arithmetic for the shortfall-four comparison.
#include "shortfall_replay_common.hpp"
#include <fstream>

namespace {
using Scores = std::map<I,I>;
using Corners = std::array<I,4>;
std::map<std::pair<I,I>,Corners> values;
I uncoupled=0, exceptions=0, profiles=0, visits=0;

void retain(Scores& v,I c,I S) {
    if (!v.count(c) || v.at(c)<S) v[c]=S;
}

// Run separately from each initial quotient and combine only on the last side.
Scores histories(I from,I to) {
    Scores all;
    for (I q=from; q<=to; ++q) {
        Scores table;
        for (I e=kernel(q*d+m,0,0); e>=2; --e) table[e]=first.at(e);
        for (I k=q-1; k>=2; --k) {
            Scores reduced;
            for (auto [c,S] : table) {
                const I cap=kernel(k*d+m,c,S);
                if (cap<2) continue;
                for (I next=positive(c-cap); next<=c+cap; ++next)
                    if (next+c>=2) retain(reduced,next,S+removal(cap,next-c));
            }
            table.swap(reduced);
        }
        for (auto [c,S] : table) retain(all,c,S);
    }
    return all;
}

// Check every integer W in the small-degree comparison. Above degree 23
// compute the endpoints directly from the two cut constraints.
I moving(I c,I f,I l,I u) {
    if (d<=23) return repartition(c,f,l,u);
    const I half=d/2, cross=min(2*(4*m+f),4*m+f+u-c);
    if (m<=half || cross+2*c>=2*half*(d-half)) return inf;
    I best=-inf;
    for (I cols=half+1;cols<n-half;++cols) {
        if (!can_leave(d,positive(d-cols),u) || !can_leave(m,positive(cols-d),f)) continue;
        for (I rows=cols;rows<n-half;++rows) {
            if (!can_leave(d,positive(d-cols)+positive(d-rows),u)) continue;
            if (!can_leave(m,positive(cols-d)+positive(rows-d),f)) continue;
            const I p=n-rows, q=n-cols;
            if (rows*positive(d-cols)+p*positive(d-q)>cross+c ||
                cols*positive(d-rows)+q*positive(d-p)>cross+c) continue;
            const I offset=n*d-c-rows*cols-p*q;
            const I zmax=cross-std::abs(d-cols)-std::abs(d-rows)-offset;
            const I a=lower_holes(rows,cols,l), b=lower_holes(p,q,l);
            const I low=max(2*a-zmax,offset-rows*(d-cols)-cols*(d-rows));
            const I high=min(zmax-2*b,p*(d-q)+q*(d-p)-offset);
            if (low>high) continue;
            const I x=2*(cols*(d-p)+p*(d-cols))+positive(d-cols)*positive(d-p);
            const I y=2*(rows*(d-q)+q*(d-rows))+positive(d-rows)*positive(d-q);
            I upper=inf;
            for (I price : {0LL,4*d}) {
                I F=line_bound(rows,cols,price), G=line_bound(p,q,price), peak=-inf;
                for (I w : {low,max(low,min(high,a-b)),high})
                    for (I z : {zmax,max(2*a-w,2*b+w)}) {
                        const I cut=offset+z;
                        I val=16*(sq(rows*cols)+sq(p*q)-sq(d*d)-sq(m*m)+2*c*price);
                        val+=8*(z*(F+G)+w*(F-G))+24*(sq(z)+sq(w));
                        val+=16*sq(cut)+8*(x+y)*cut+sq(x-y);
                        peak=max(peak,val);
                    }
                upper=min(upper,peak);
            }
            best=max(best,upper);
        }
    }
    return best==-inf ? -inf : (best-(best<0 ? 15 : 0))/16;
}

I packed_sum(I total,I cap) {
    I result=0;
    check(!total || cap>0);
    while (total) {
        const I x=min(total,cap);
        result+=x*x;
        total-=x;
    }
    return result;
}

// Enumerate all crossing degrees, using the common-hole upper bound
// min(b,g) in the expanded walk count.
I edge(I a,I b,I p,I width,I cap,I price) {
    if (!p) return 0;
    I best=-inf;
    for (I g=1; g<=cap; ++g) {
        I val=2*((d-a)*g+p*min(width,d-g))+p*g;
        val+=2*a*(min(b,g)-g)-price*g;
        best=max(best,val);
    }
    return best;
}

I coarse(I e,I h,I f) {
    auto key=std::make_pair(e,f);
    if (!values.count(key)) {
        Corners v{-inf,-inf,-inf,-inf};
        auto side=[&](I a,I b) {
            I max_g=min({e-a+1,d-b,d-1-(e-1)/d,d-m+f});
            return edge(a,b,min(a,m),m,max_g,0);
        };
        for (I a=1;a<=d;++a) for (I b=1;b<=d;++b) {
            if (a+b>e+1) continue;
            I base=2*d*(a+b)-4*a*b+min(a*b,e);
            for (I i : {0,1}) for (I j : {0,1}) {
                I val=base+i*side(a,b)+j*side(b,a)-4*i*j*a*b;
                v[i+2*j]=max(v[i+2*j],val);
            }
        }
        check(v[1]==v[2]);
        values[key]=v;
    }
    auto v=values.at(key);
    I best=-inf;
    for (I w=2*positive(h); w<=e+h; ++w)
        best=max(best,(w-2*h)*v[0]+2*(e+h-w)*v[1]+w*v[3]);
    return 2*e*e-4*d*d*e+sq(e+h)+best/2;
}

I priced(I c,I e,I h,I f) {
    I answer=-inf;
    for (I y=0;2*y<=e+h;++y) {
        I x=e+h-y;
        if (x>e || y<e-c || x>(d-m)*m+f) continue;
        for (I B=1;B<=d;++B) for (I A=1;A<=d;++A) {
            if (min(A,B)*d<e || A+B>e+1) continue;
            if (x>(d-B)*m || y>(d-A)*m || x>m+e-A || y>m+e-B) continue;
            I gx=min({x,d-B,d-m+f}), gy=min({y,d-A,d-m+f});
            auto moment=[&](I count,I limit) {
                return min(packed_sum(count,limit),(d-m)*count+f*limit);
            };
            I best=inf;
            for (I price : {2*d,d,d/2,0LL}) {
                Corners v{-inf,-inf,-inf,-inf};
                for (I a=1;a<=A;++a) for (I b=1;b<=B;++b) {
                    const I row=edge(a,b,min({x,m,a}),m,min(gx,e-a+1),price);
                    const I col=edge(b,a,min({y,m,b}),m,min(gy,e-b+1),price);
                    const I base=2*d*(a+b)-4*a*b+min(e,a*b);
                    for (I i : {0,1}) for (I j : {0,1})
                        v[i+2*j]=max(v[i+2*j],base+i*row+j*col-4*i*j*a*b);
                }
                I peak=-inf;
                for (I z=positive(h);z<=y;++z)
                    peak=max(peak,(z-h)*v[0]+(x-z)*v[1]+(y-z)*v[2]+z*v[3]);
                best=min(best,peak+price*(moment(x,gx)+moment(y,gy)));
            }
            answer=max(answer,best+4*x*y+2*e*e-4*d*d*e);
        }
    }
    return answer;
}

I regular(I c,I cap) {
    I G=d-1-(c-1)/d, best=inf;
    for (I price : {2*d,d,d/2,0LL}) {
        I peak=-inf;
        for (I a=1;a<=min(cap,d-1);++a) for (I b=1;b<=min(cap,d-1);++b) {
            if (a+b>c+1) continue;
            I v=2*d*(a+b)-7*a*b;
            v+=edge(a,b,a,n,min({G,d-b,c-a+1}),price);
            v+=edge(b,a,b,n,min({G,d-a,c-b+1}),price);
            peak=max(peak,v);
        }
        best=min(best,c*(peak-4*d*d+6*c)+2*price*packed_sum(c,G));
    }
    return best;
}

void compare_four(I k,I from,I to,std::ostream& out) {
    const std::array<I,4> tails{0,4,32,84};
    prepare(k,256*(d/4-1)+tails[d%4]);
    values.clear();
    I calls=0, rows=0, changes=0, worst=-inf;
    for (auto [c,S] : histories(from,to)) {
        const I hi=kernel(n,c,S);
        if (hi<2) continue;
        for (I f=0; f<=m*m && f+(d-m)*m<=c+hi; ++f) {
            const I h=f+(d-m)*m-c;
            const I a=max({2LL,std::abs(h),(c+to-2)/(to-1)}), b=min(hi,h+2*c);
            if (a>b) continue;
            const I loss=max(sq(m*m)-sq(m*m-f),f*(4*m*m-2*m*(f+1)+f));
            std::vector<std::pair<I,I>> pending{{a,b}};
            while (!pending.empty()) {
                auto [l,u]=pending.back();
                pending.pop_back();
                I prior=min(S,2*u*(d*d+2*u)*c/(d*d));
                if (kernel(n,c,prior)<l || removal(u,h)<bonus+loss-prior) continue;
                ++calls;
                if (moving(c,f,l,u)<bonus-prior) continue;
                if (u>l) {
                    const I mid=(l+u)/2;
                    pending.emplace_back(mid+1,u);
                    pending.emplace_back(l,mid);
                    continue;
                }
                I basic=coarse(l,h,f);
                if (basic<bonus+loss-prior) continue;
                I last=priced(c,l,h,f);
                if (last==-inf) continue;
                ++rows;
                I raw=prior+last-loss-bonus;
                I revised=prior;
                if (raw>=0) {
                    check(to==2);
                    ++changes;
                    revised=min(prior,regular(c,m+l-h));
                    if (regular(c,d-1)+last>=bonus+loss) ++uncoupled;
                }
                I excess=revised+last-loss-bonus;
                check(excess<0);
                worst=max(worst,excess);
                out<<d<<" "<<d-m<<" "<<from<<" "<<c<<" "<<prior<<" "<<l<<" "
                   <<h<<" "<<f<<" "<<basic<<" "<<last<<" "<<raw<<" "<<revised<<" "
                   <<excess<<"\n";
            }
        }
    }
    profiles+=rows;
    visits+=calls;
    exceptions+=changes;
    std::cout<<d<<" "<<d-m<<" "<<from<<" "<<calls<<" "<<rows<<" "<<changes
             <<" "<<(worst==-inf ? "excluded" : std::to_string(worst))<<"\n";
}
}

int main(int argc,char** argv) {
    check(argc==2);
    std::ofstream out(argv[1]);
    for (d=7;d<=87;++d) {
        compare_four(d-4,2,2,out);
        compare_four(d-4,3,14,out);
    }
    for (d=8;d<=11;++d) compare_four(4,2,2,out);
    out.close();
    check(bool(out));
    std::cerr<<"Moving comparisons "<<visits<<", priced "<<profiles
             <<", first step "<<exceptions<<", surviving without support "<<uncoupled<<"\n";
    check(visits==646955 && profiles==1105 && exceptions==20 && uncoupled==20);
}
