// Finite part of docs/shortfall-two.md. Counts and fourth traces are unscaled.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using I = long long;
using std::max;
using std::min;
constexpr I empty = -(1LL << 60);

void require(bool ok) {
    if (!ok) throw std::logic_error("invalid bound in the finite comparison");
}

struct Degree {
    I d, m, H, R, D;
    std::vector<I> first;

    explicit Degree(I d) : d(d), m(d-2), H(2*m), R(8*d-16-6*(d%2)),
                           D(6*d*m*m+6*(d%2)), first(D/((3*d-2)*d)+1) {
        for (I e=2; e<I(first.size()); ++e) first[e] = initial(e);
    }

    // Transpose so that the largest hole degree occurs on a row.
    I initial(I e) const {
        I best = empty;
        const I cap = d-(e+d-1)/d;
        for (I t : {0LL, 2LL}) {
            const I A = t ? d/2 : d-1;
            auto line = [&](I a, I b, I g) {
                // The choice of the kernel cap must be constant along this line.
                if (!t && e>=d && a>=d-2) return 2*d*d-2*e-a;
                const I w = 2*d-(3+t)*a;
                return 2*d*a+max(w,w*min(g,e+1-a))+t*a*b+2*e-2*a*b;
            };
            for (I a=1; a<=min(A,e); ++a) {
                for (I b=1; b<=min(A,e+1-a); ++b) {
                    const I x = line(a,b,min(d-b,cap));
                    const I y = line(b,a,min({d-a,cap,t ? d : (d-1)/2}));
                    best = max(best,-4*d*d+2*e+2*d*(a+b)-3*a*b+x+y);
                }
            }
        }
        require(best!=empty);
        return e*best;
    }

    I removal(I u, I h) const {
        require(4*u<=d*d);
        if (h<0) return 2*(d*d-u)*h;
        return (2*d*d+4*u)*u*h/(d*d);
    }

    I loss(I f) const {
        return max(2*m*m*f-f*f,4*m*m*f-2*m*(f*f+f)-2*f*f+3*f);
    }

    I terminal(I c, I e, I h, I f) const {
        const bool small = d<=10;
        I best = empty;
        // A=m represents all maxima <=m. A=d-1 and A=d are exact.
        for (I A=m; A<=d; ++A) {
            if (A>m && max({0LL,h,e-c})>m*(d-A)) continue;
            const I imbalance = A>m ? max(0LL,e+h-2*m*(d-A)) : 0;
            std::vector<I> lines;
            if (small) {
                for (I i=1; i<=min(e,A); ++i) lines.push_back(i);
            } else {
                lines = {1,min(e,m),min(e,A)};
            }
            I upper = -empty;
            for (I t=0; t<=(small ? 2 : 0); t+=2) {
                auto line = [&](I a, I b, bool limited) {
                    const I p = min(a,m), w = 2*d-2*a-p-t*a;
                    const I g = limited ? 1 : (small ? min(2+f,d-b) : 2+f);
                    I v = w-2*p;
                    if (g>=2) v = max({v,2*w,g*w});
                    return t*a*b+2*d*p+v;
                };
                I v0=empty, v1=empty, v2=empty;
                for (I a : lines) for (I b : lines) {
                    if (small && a+b>e+1) continue;
                    const I B = 2*d*(a+b)-4*a*b+(small ? min(a*b,e) : a*b);
                    const I x = line(a,b,false);
                    const I y = line(b,a,A==d-1);
                    v0 = max(v0,B);
                    v1 = max(v1,B+x); // relaxed symmetric bound on either orientation
                    v2 = max(v2,B+x+y-4*a*b);
                }
                require(v0!=empty && v1!=empty && v2!=empty);
                const I middle = max(2*v1,v0+v2);
                const I sum = middle*(e-std::abs(h))/2+(h>=0 ? v2 : v0)*std::abs(h);
                upper = min(upper,-4*d*d*e+2*e*e+(e+h)*(e+h)-imbalance*imbalance+sum);
            }
            best = max(best,upper);
        }
        require(best!=empty);
        return best;
    }

    I compare(I q, I& tests) const {
        std::map<I,I> scores{{0,0}};
        I worst = empty;
        for (I k=q; k>=1; --k) {
            const I n=(k+1)*d-2;
            std::map<I,I> next;
            for (auto [c,s] : scores) {
                require(c>=0 && n*d>c);
                const I numerator = D+s-d*d*c;
                if (numerator<2*(n*d-c)) continue;
                const I u = numerator/(n*d-c);
                require(4*u<=d*d);
                if (k>1) {
                    for (I h=max({-u,2-2*c,-c}); h<=u; ++h) {
                        I score = s+removal(u,h);
                        if (k==q) {
                            require(c==0 && s==0 && h>=2 && h<I(first.size()));
                            score = min(first[h],removal(h,h));
                        }
                        auto [it,added] = next.emplace(c+h,score);
                        if (!added) it->second = max(it->second,score);
                    }
                    continue;
                }
                for (I h=max({-u,H-c,2-2*c}); h<=u; ++h) {
                    const I f=c+h-H;
                    if (f>m*m || s+removal(u,h)-loss(f)<R) continue;
                    for (I e=max(2LL,std::abs(h)); e<=min(u,h+2*c); ++e) {
                        if (s+removal(e,h)-loss(f)<R) continue;
                        ++tests;
                        worst = max(worst,s+terminal(c,e,h,f)-loss(f)-R);
                    }
                }
            }
            scores.swap(next);
        }
        return worst;
    }
};

int main(int argc, char** argv) {
    const bool rows = argc==2 && std::string(argv[1])=="--scores";
    require(argc==1 || rows);
    I total=0, early=0, worst=empty, wd=0, wq=0, tests=0;
    for (I d=4; d<=199; ++d) {
        const Degree check(d);
        if (d==5) require(check.first.at(2)==-48 && check.first.at(3)==-21);
        for (I q=2; q<=5; ++q) {
            const I excess=check.compare(q,tests);
            if (rows) std::cout << d << ' ' << q << ' '
                                << (excess==empty ? "early" : std::to_string(excess)) << '\n';
            ++total;
            if (excess==empty) ++early;
            if (excess>worst) { worst=excess; wd=d; wq=q; }
            if (excess>=0) {
                std::cerr << "Unresolved degree " << d << " quotient " << q << '\n';
                return 1;
            }
        }
    }
    std::cerr << "Degree and quotient pairs " << total << ", eliminated early " << early
              << "\nTerminal comparisons " << tests << "\nLargest retained excess " << worst
              << " at d=" << wd << " q=" << wq << '\n';
    require(total==784 && early==9 && worst==-24 && wd==5 && wq==2 && tests==18448685);
}
