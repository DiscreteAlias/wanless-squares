// Direct trace checks for docs/indirect-repair.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#ifdef NDEBUG
#error Assertions are required
#endif

namespace {
using I=long long;
using M=std::array<int,5>;
int size(int bits) {
    int n=0;
    while (bits) { bits&=bits-1; ++n; }
    return n;
}
int trace(const M& a) {
    int t=0;
    for (int x:a) for (int y:a) {
        int w=size(x&y);
        t+=w*w;
    }
    return t;
}
struct Test {
    int d,n,m,s,phi;
    I mats=0,add=0,swaps=0,tight=0;
    explicit Test(int degree,int side):
        d(degree),n(side),m(n-d),s(d-m),phi(2*m<=d?d*s-m*m:m*(2*d-3*m)) {}

    void test(const M& a,const M& b) {
        int rows=0,cols=0,c=n*d;
        for (int i=0;i<n;++i) {
            if (size(a[i])<d) rows|=1<<i;
            if (size(b[i])<d) cols|=1<<i;
            c-=size(a[i]);
        }
        if (!c) return;
        ++mats;
        const int T=trace(a);
        auto entry=[&](int i,int j) {
            int K=0;
            for (int k=0;k<n;++k) if ((b[j]>>k)&1) K+=size(a[k]&a[i]);
            return K;
        };
        bool direct=false;
        for (int i=0;i<n;++i) if ((rows>>i)&1)
            direct|=bool(cols&~a[i]);
        for (int i=0;i<n;++i) if ((rows>>i)&1)
        for (int j=0;j<n;++j) if ((cols>>j)&1) {
            int u=d-size(a[i]),v=d-size(b[j]);
            int lower=4*phi+4*d+8*m+1-(4*d-2)*(u+v)-8*c;
            auto compare=[&](int change,int exact) {
                assert(change==exact && change>=lower);
                tight+=change==lower;
            };
            if (direct) {
                if ((a[i]>>j)&1) continue;
                M trial=a;
                trial[i]|=1<<j;
                int H=entry(i,j);
                assert(H>=d*s-d*(u+v)-c+u+v);
                compare(trace(trial)-T,4*H+4*d-2*(u+v)+1);
                ++add;
                continue;
            }
            bool exists=false;
            for (int k=0;k<n;++k) if (!(a[k]&(1<<j)))
            for (int l=0;l<n;++l) if (((a[k]&~a[i])>>l)&1) {
                exists=true;
                assert(size(a[k])==d && size(b[l])==d);
                M trial=a;
                trial[k]^=(1<<l)|(1<<j);
                trial[i]|=1<<l;
                int x=size(a[i]&~a[k]),y=size(b[j]&~b[l]);
                assert(x>=1 && x<=m && y>=1 && y<=m);
                int H=entry(i,l)+entry(k,j)-entry(k,l);
                assert(H>=d*s-x*y-d*(u+v)-c);
                assert(H>=s*(x+y)-x*y-u*y-v*x-u*v-2*c);
                compare(trace(trial)-T,4*H+4*d+4*(x+y)+2*(u+v)-3);
                ++swaps;
            }
            assert(exists);
        }
    }

    void run(std::array<I,4> expected) {
        assert(n<=5);
        M rows{},columns{};
        auto go=[&](auto&& self,int i)->void {
            if (i==n) { test(rows,columns);return; }
            for (int bits=0;bits<(1<<n);++bits) {
                if (size(bits)>d) continue;
                rows.at(i)=bits;
                bool valid=true;
                for (int j=0;j<n;++j) if ((bits>>j)&1) {
                    columns[j]|=1<<i;
                    valid&=size(columns[j])<=d;
                }
                if (valid) self(self,i+1);
                for (int j=0;j<n;++j) columns[j]&=~(1<<i);
            }
        };
        go(go,0);
        assert((std::array<I,4>{mats,add,swaps,tight}==expected));
        std::cout<<d<<" "<<m<<" "<<mats<<" "<<add<<" "<<swaps<<" "<<tight<<std::endl;
    }
};
}

int main() {
    // The discrete minimum in the indirect step, including both parities.
    for (int d=2;d<=256;++d) for (int m=1;m<d;++m) {
        int s=d-m,phi=2*m<=d ? d*s-m*m : m*(2*d-3*m);
        assert(d*s-phi+1>=2*m);
        for (int t=2;t<=2*m;++t)
            assert(std::max(d*s,s*t)-t*t/4+t>=phi+2*m);
    }
    Test(2,3).run({259,936,36,36});
    Test(3,4).run({41479,295328,720,576});
    Test(3,5).run({6472686,63054375,90000,3600});
    Test(4,5).run({24997801,294615200,18400,7200});
}
