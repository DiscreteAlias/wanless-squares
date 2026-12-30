// Check the new mixed-pair deductions and the cost of removing one
// row and one column directly on binary matrices of side five and a tight side-seven example.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>

namespace {
using std::min;
using std::max;
using Mat=std::array<int,7>; // Zero padding on side five.
int ones(int n) {
    int k=0;
    for (;n;n&=n-1) ++k;
    return k;
}
int trace(const Mat& m) {
    int t=0;
    for (int a : m) for (int b : m) {
        int v=ones(a&b);
        t+=v*v;
    }
    return t;
}
int bit(const Mat& M,int i,int j) { return (M[i]>>j)&1; }
int pos(int x) { return max(0,x); }
int restore(int x) { return (1+x)*(1+x)/4; }

int count=0,tight=0,needed=0;
// The examples have m=d-1, hence shortfall one.
void test(const Mat& M,int d=3,bool witness=false) {
    int m=d-1,n=d+m,mask=(1<<d)-1;
    Mat T{};
    for (int j=0;j<n;++j) {
        for (int i=0;i<n;++i) T[j]+=bit(M,i,j)<<i;
        if (ones(T[j])>d) { assert(!witness); return; }
    }
    int e=d*d;
    for (int i=0;i<d;++i) e-=ones(M[i]&mask);
    if (!e) { assert(!witness); return; }
    if (witness) {
        for (int r=1;r<(1<<n);++r) if (ones(r)==d)
            for (int c=1;c<(1<<n);++c) if (ones(c)==d) {
                int v=0;
                for (int i=0;i<n;++i) if ((r>>i)&1) v+=ones(M[i]&c);
                assert(v<=d*d-e);
            }
        for (int i=0;i<n;++i) assert(ones(M[i])<=d);
    } else {
        // Each row triple's three heaviest columns, by thresholds.
        for (int k=0;k<5;++k) for (int j=0;j<k;++j) for (int i=0;i<j;++i) {
            int all=ones(M[i]&M[j]&M[k]);
            int twice=ones((M[i]&M[j])|(M[j]&M[k])|(M[i]&M[k]));
            int once=ones(M[i]|M[j]|M[k]);
            if (min(3,all)+min(3,twice)+min(3,once)>9-e) return;
        }
        ++count;
    }
    int A=0,B=0,x=0,y=0,f=0,loss=0,penalty=0,X=0,Y=0,moment=0;
    for (int i=0;i<d;++i) {
        A=max(A,d-ones(M[i]&mask));
        B=max(B,d-ones(T[i]&mask));
    }
    for (int z=d;z<n;++z) {
        int g=ones(T[z]&mask),l=ones(M[z]&mask);
        x+=g;
        y+=l;
        moment+=g*g+l*l;
        for (int i=0;i<d;++i) {
            int a=d-ones(M[i]&mask),b=d-ones(T[i]&mask);
            if (bit(M,i,z)) X+=pos(2-a)*pos(g-1);
            if (bit(M,z,i)) Y+=pos(2-b)*pos(l-1);
        }
        for (int u=d;u<n;++u) if (!bit(M,u,z)) {
            ++f;
            int h=ones(M[u]&mask);
            penalty+=pos(g*h-min({e,A*g,B*h}));
            for (int i=0;i<d;++i) for (int j=0;j<d;++j)
                loss+=bit(M,i,z)*bit(M,u,j)*bit(M,i,j);
        }
    }
    int G=min({d-B,x,1+f}),L=min({d-A,y,1+f});
    assert(loss>=penalty);
    if (!witness) {
        tight+=(loss==penalty && loss>0);
        needed+=loss<max(X,Y);
    } else if (d==3) assert(loss==0 && X==2);
    X-=G*restore(m+f-y);
    Y-=L*restore(m+f-x);
    assert(loss>=max(X,Y));
    if (witness && d==4) assert(loss==2 && penalty==2 && X==2 && Y==2);
    assert(m*moment>=x*x+(x%m)*(m-x%m)+y*y+(y%m)*(m-y%m));
    for (int price : {d/2,d}) {
        int peak=0;
        for (int g=0;g<=G;++g) for (int l=0;l<=L;++l)
            peak=max(peak,price*(g+l)-4*pos(g*l-min({e,g*A,l*B})));
        int cost=price*(x+y)+f*peak;
        assert(price*moment-4*loss<=cost);
    }
    int i=0,j=0;
    for (int k=1;k<n;++k) {
        if (ones(M[k])<ones(M[i])) i=k;
        if (ones(T[k])<ones(T[j])) j=k;
    }
    Mat N=M;
    N[i]=0;
    for (int& r : N) r&=~(1<<j);
    int a=ones(M[i]),b=ones(T[j]);
    assert(trace(M)-trace(N)<=(2*d-1)*(a*a+b*b));
}
}

int main() {
#ifdef NDEBUG
#error Assertions required
#endif
    test({14,13,7,16,24},3,true);
    test({30,29,43,71,99,116,120},4,true);
    Mat M{};
    auto visit=[&](auto&& self,int i)->void {
        if (i==5) { test(M); return; }
        for (int x=0;x<32;++x) if (ones(x)<=3) {
            M[i]=x;
            self(self,i+1);
        }
    };
    visit(visit,0);
    assert(count==245821 && needed==13104 && tight==19440);
    std::cout<<"Mixed matrices "<<count<<", restoration needed "<<needed
             <<", positive tight hole bounds "<<tight<<"\n";
}
