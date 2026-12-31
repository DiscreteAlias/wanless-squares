// Exact finite tests for docs/repair-thirds.md. Use ordinary vertex counts.
// m here is the target complement degree. The normalized side is n/d.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>

using namespace std;
using ll = long long;
using Vec = array<int, 5>;
int n, m, d;
ll matrices, direct, indirect, both, edits;

struct Matrix {
    array<Vec, 5> a{};
    int& operator()(int i, int j) { return a[i][j]; }
    int operator()(int i, int j) const { return a[i][j]; }
    Matrix transpose() const {
        Matrix z;
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) z(j,i)=a[i][j];
        return z;
    }
    Matrix operator-(const Matrix& b) const {
        Matrix z;
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) z(i,j)=a[i][j]-b(i,j);
        return z;
    }
    Matrix operator*(const Matrix& b) const {
        Matrix z;
        for (int i=0; i<n; ++i) for (int k=0; k<n; ++k) if (a[i][k])
            for (int j=0; j<n; ++j) z(i,j)+=a[i][k]*b(k,j);
        return z;
    }
    ll dot(const Matrix& b) const {
        ll r=0;
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) r+=a[i][j]*b(i,j);
        return r;
    }
    ll norm() const { return dot(*this); }
    Matrix gram() const { return *this*transpose(); }
    ll trace() const { return gram().norm(); }
};

void check(const Matrix& q, Vec f, Vec g) {
    Vec f0=f, g0=g;
    ll c=0, w=0, fg=0;
    for (int i=0; i<n; ++i) {
        c+=f[i];
        w+=f[i]*f[i]+g[i]*g[i];
        for (int j=0; j<n; ++j) fg+=f[i]*q(i,j)*g[j];
    }

    Matrix u=q;
    ll b=c, endpoints=0, products=0;
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) if (f[i] && g[j] && u(i,j)) {
        products+=f0[i]*g0[j];
        endpoints+=2*(f0[i]+g0[j]);
        u(i,j)--;
        f[i]--; g[j]--; b--;
    }
    ll wp=0, h=c-b;
    for (int i=0; i<n; ++i) {
        wp+=f[i]*f[i]+g[i]*g[i];
        for (int j=0; j<n; ++j) assert(!f[i] || !g[j] || !u(i,j));
    }
    ll tq=q.trace(), tu=u.trace();
    if (h) {
        auto kernel=q.gram()*q;
        assert(w-wp<=endpoints && products<=fg);
        assert((kernel.dot(q-u)-(2*m*m+c)*h-products)*2*n<=-m*m*endpoints);
        assert((tq-tu-4*(2*m*m+c)*h-4*products)*n<=-2*m*m*(w-wp));
    }

    Matrix a=u;
    if (b) {
        auto kernel=u.gram()*u;
        Vec initial_rows=f, initial_cols=g;
        for (int i=0; i<n; ++i) while (f[i]) {
            int j=0, k=0, l=0;
            while (j<n && !g[j]) ++j;
            assert(j<n && !a(i,j));
            while (k<n && !a(k,j)) ++k;
            assert(k<n && !initial_rows[k]);
            while (l<n && (!a(i,l) || a(k,l))) ++l;
            assert(l<n && !initial_cols[l]);
            assert(kernel(k,j)<=m*m+b && kernel(i,l)<=m*m+b);
            a(k,j)--; a(i,l)--; a(k,l)++;
            f[i]--; g[j]--;
            ++edits;
        }
        Matrix v=a-u, r=a.gram()-u.gram(), z=u.transpose()*v;
        ll gram=r.norm()+2*z.norm();
        assert(gram==a.trace()-tu-4*kernel.dot(v));
        assert(gram*n*n>=2*m*m*n*wp-2*m*m*b*b);
        assert((tu-a.trace()-8*(m*m+b)*b)*n*n<=-2*m*m*n*wp+2*m*m*b*b);
    }
    for (int i=0; i<n; ++i) {
        int row=0, col=0;
        for (int j=0; j<n; ++j) { row+=a(i,j); col+=a(j,i); }
        assert(row==m && col==m);
    }
    const ll loss=tq-a.trace();
    assert((loss-8*(m*m+c)*c-4*fg)*n*n<=-2*m*m*n*w+2*m*m*c*c);
    // Capacity estimate before complementation. Compare the radical exactly.
    const ll extra=loss-4*((2*m*m-(d-m)*(2*m-d))*c+c*c+fg)-(2*m-d)*w;
    assert(extra<=0 || extra*extra<=m*(2*m-d)*w*w);
    ++matrices;
    direct+=h>0;
    indirect+=b>0;
    both+=(h>0 && b>0);
}

void enumerate(Matrix& q, int i, Vec& f, Vec& g) {
    if (i==n) {
        if (*min_element(g.begin(), g.begin()+n)>=0) check(q,f,g);
        return;
    }
    for (int mask=0; mask<(1<<n); ++mask) if (__builtin_popcount(mask)>=m) {
        f[i]=__builtin_popcount(mask)-m;
        for (int j=0; j<n; ++j) { q(i,j)=mask>>j&1; g[j]+=q(i,j); }
        enumerate(q,i+1,f,g);
        for (int j=0; j<n; ++j) g[j]-=q(i,j);
    }
}

// At n=5, m=2, put i=j=0 and k=l=1 by separate permutations.
// Test every local switch even if direct deletions are still possible.
void interpolation() {
    int total=0, clean=0;
    array<int,4> minima;
    minima.fill(10000000);
    for (int bits=0; bits<(1<<21); ++bits) {
        int u[5][5]={};
        u[0][1]=u[1][0]=3;
        int f[5]={1,1}, g[5]={1,1}, excess=-8;
        int q=bits;
        for (int i=0; i<5; ++i) for (int j=(i<2?2:0); j<5; ++j) {
            int t=q&1;
            q>>=1;
            f[i]+=t; g[j]+=t; excess+=t;
            u[i][j]=3*t;
        }
        if (f[0]<=2 || g[0]<=2 || f[1]!=2 || g[1]!=2 ||
            *min_element(f,f+5)<2 || *min_element(g,g+5)<2) continue;
        bool has_direct=false;
        for (int i=0; i<5; ++i) for (int j=0; j<5; ++j)
            if (f[i]>2 && g[j]>2 && u[i][j]) has_direct=true;
        ++total;
        clean+=!has_direct;
        auto kernel=[&](int i,int j) {
            int val=0;
            for (int p=0; p<5; ++p) for (int b=0; b<5; ++b)
                val+=u[i][b]*u[p][b]*u[p][j];
            return val;
        };
        // Sample 135 times the slack in (3) at t/3 with 3*C0 weakened
        // to 6/5, then convert to cubic Bernstein coefficients times 2430.
        int r[4];
        for (int t=0; t<=3; ++t) {
            u[0][1]=u[1][0]=3-t;
            u[1][1]=t;
            int price=kernel(0,1)+kernel(1,0)-kernel(1,1);
            r[t]=135*(7+2*excess)-90*t+54*(3*(f[0]+g[0]-4)-2*t)-5*price;
        }
        int a=27*r[1]-8*r[0]-r[3], b=27*r[2]-r[0]-8*r[3];
        int coef[4]={18*r[0],2*a-b,2*b-a,18*r[3]};
        for (int t=0; t<=3; ++t) minima[t]=min(minima[t],coef[t]);
    }
    cout<<total<<" local switches, "<<clean<<" after direct exhaustion, minima x 2430";
    for (int value:minima) cout<<" "<<value;
    cout<<endl;
    assert(total==29439 && clean==225);
    assert((minima==array<int,4>{3402,12798,12474,19440}));
}

int main() {
    for (n=2; n<=5; ++n) for (m=1; 2*m<=n; ++m) if (3*m>=n) {
        d=n-m;
        Matrix q;
        Vec f{}, g{};
        g.fill(-m);
        enumerate(q,0,f,g);
    }
    cout<<matrices<<" matrices, "<<direct<<" direct, "<<indirect<<" indirect, "
        <<both<<" both, "<<edits<<" switches"<<endl;
    assert(matrices==6482341 && indirect==2797880 && edits==2888672);
    interpolation();
}
