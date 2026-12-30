// Direct matrix tests of the penultimate estimates in multi-deletion.md
// and shortfall-six.md. No search states or stored scores are inputs.
#include "multi_deletion.hpp"
#include <bitset>

namespace {
using Row=std::bitset<90>;
using Matrix=std::vector<Row>;

I trace(const Matrix& rows) {
    I v=0;
    for (const Row& r : rows) for (const Row& s : rows) {
        const I common=(r&s).count();
        v+=common*common;
    }
    return v;
}

// Check both degree bounds. Return the number of missing incidences
// on one shore, or -1 when this matrix is ineligible.
I shortage(const Matrix& rows,I d) {
    I c=0;
    for (const Row& r : rows) {
        const I count=r.count();
        if (count>d) return -1;
        c+=d-count;
    }
    for (std::size_t z=0;z<rows.size();++z) {
        I count=0;
        for (const Row& r : rows) count+=r[z];
        if (count>d) return -1;
    }
    return c;
}

// A 3-square has at least eight ones iff three rows have at least
// two common columns and at least three columns meeting a majority.
bool heaviest(const Matrix& M) {
    for (I i=0;i<7;++i) for (I j=0;j<i;++j) for (I k=0;k<j;++k) {
        const Row a=M[i],b=M[j],c=M[k];
        if ((a&b&c).count()>=2 && ((a&b)|(a&c)|(b&c)).count()>=3) return false;
    }
    return true;
}

// Choose a heaviest 3-square in each possible residual 4-square.
// Keep the actual two maximum hole counts to test all terminal prices.
struct Last {
    I e=10,x=0,y=0,f=0,A=0,B=0,value=0,c=-1;
    void inspect(MultiDeletion& test,const Matrix& N) {
        c=shortage(N,3);
        if (c<0) return;
        value=trace(N);
        for (I r=0;r<4;++r) for (I z=0;z<4;++z) {
            I holes=9,a=0,b=0;
            for (I i=0;i<4;++i) {
                I row=3,col=3;
                for (I l=0;l<4;++l) {
                    if (l!=z) row-=N[i][l];
                    if (l!=r) col-=N[l][i];
                }
                if (i!=r) { holes-=3-row; a=max(a,row); }
                if (i!=z) b=max(b,col);
            }
            if (holes>=e) continue;
            e=holes;
            A=a;
            B=b;
            x=y=0;
            for (I i=0;i<4;++i) {
                if (i!=r) x+=N[i][z];
                if (i!=z) y+=N[r][i];
            }
            f=1-N[r][z];
        }
        if (e<2) return;
        const I h=x+y-e, score=value-(1-f)-81;
        check(c+h==2+f && score<=test.basic(e,h,f));
        if (x<y) std::swap(A,B);
        for (bool extra : {false,true}) {
            test.terminal_boxes(e,h,f,max(x,y),A,A,B,B,score,extra);
            // A strict exclusion at the observed score would be false.
            check(test.unresolved.size()==1);
            test.unresolved.clear();
        }
    }
};

// Side seven, d=3, two holes in the leading heaviest square. Up to
// permutations and transposition the holes share a row or lie on a
// diagonal. Two single-edge lines can use the same or distinct exterior
// lines. Representatives can repeat. Enumerate all remaining 4-squares.
void census() {
    MultiDeletion test(3,2);
    using Pair=std::array<unsigned,2>;
    const std::vector<Pair> together{{0,0},{1,0},{3,0}};
    const std::vector<Pair> separate{{0,0},{1,0},{0,1},{1,1},{1,2}};
    I total=0,regular=0,partial=0,restricted=0;
    std::array<I,3> signs{};
    Matrix M(7),N(4);
    std::vector<Last> last(65536);
    I residual=0;
    for (unsigned mask=0;mask<last.size();++mask) {
        for (I r=0;r<4;++r) N[r]=(mask>>(4*r))&15;
        last[mask].inspect(test,N);
        if (last[mask].c>=0 && last[mask].e>=2) ++residual;
    }
    for (bool same : {true,false})
    for (auto [a,b] : same ? together : separate)
    for (auto [u,v] : separate) {
        M[0]=(same ? 4 : 6)|(a<<3);
        M[1]=(same ? 7 : 5)|(b<<3);
        M[2]=7;
        I j=I(Row(a).count()+Row(b).count()+Row(u).count()+Row(v).count())-2;
        for (unsigned mask=0;mask<last.size();++mask) {
            const Last& profile=last[mask];
            if (profile.c<0 || profile.e<2) continue;
            for (I r=0;r<4;++r) {
                N[r]=(mask>>(4*r))&15;
                M[3+r]=(N[r]<<3)|Row(((u>>r)&1)+2*((v>>r)&1));
            }
            const I c=shortage(M,3);
            if (c<0 || !heaviest(M)) continue;
            ++total;
            ++signs[(j>0)-(j<0)+1];
            if (same && a==1) ++partial;
            check(profile.c==c+j);
            const I e=profile.e,x=profile.x,y=profile.y,f=profile.f;
            const I h=x+y-e, K=min(3LL,1+e-h);
            check(e>=2 && c+j+h==2+f);
            check(I(Row(a).count())<=1+e-y && I(Row(b).count())<=1+e-y);
            check(I(Row(u).count())<=1+e-x && I(Row(v).count())<=1+e-x);
            restricted+=K<3;
            const I E=trace(M)-profile.value-81;
            const I bound=test.step(2,j,c,K,e);
            check(E<=bound && bound<=test.step(2,j,c,K,0));
            if (!c) {
                ++regular;
                check(j==2 && E<=test.linked(2,e,h,f,min(x,y)));
            }
        }
    }
    check(residual==40319);
    check(total==828715 && regular==92 && partial==101352 && restricted==4320);
    check(signs[0]==300151 && signs[1]==277166 && signs[2]==251398);
    std::cout<<"Residual matrices "<<residual<<"\n";
    std::cout<<"Census "<<total<<", regular "<<regular<<", partial "<<partial
             <<", restricted "<<restricted<<", signs "
             <<signs[0]<<" "<<signs[1]<<" "<<signs[2]<<"\n";
}

// At the degrees of the 200 multi-step rows, force the exterior minimum
// to be strict and attained. These subregular matrices need not arise
// from a maximizer or from the profiles in the numerical comparison.
void exterior() {
    I tested=0;
    for (I d=26;d<=29;++d) {
        MultiDeletion test(d,6);
        const I n=3*d-6, L=d*d/6, area=d*d-L;
        for (I j : {-1LL,0LL,1LL}) {
            const I p=d-2+j;
            Matrix M(n),N(n-d);
            for (I i=0;i<d-1;++i) for (I z=0;z<d;++z) M[i].set(z);
            M[d-1].set(0);
            for (I z=0;z<p;++z) M[d-1].set(d+z);
            M[n-1].set(1);
            for (I i=0;i<area;++i) {
                const I r=i%(d-1),z=i/(d-1);
                N[r].set(z);
                M[d+r].set(d+z);
            }
            const I c=shortage(M,d), t=d-1;
            check(c>0 && shortage(N,d)==c+j);
            // With no full row, bound by all remaining entries. With k
            // full rows and l internal columns, each other row uses at
            // most one internal column and at most d-l exterior columns.
            check(area+p+2<=d*d-t);
            for (I k=1;k<d;++k) for (I l=0;l<=d;++l)
                check(k*l+(d-k)*(d-l+min(1LL,l))<=d*d-t);
            // The first exterior column has g=1 in X. Count (X N^T N)
            // at its single X edge directly. N fits inside a d-square.
            I walks=0;
            for (I i=d;i<n;++i) if (M[i][d])
                for (I z=d;z<n;++z) walks+=M[i][z] && M[d-1][z];
            check(walks==area && area<p*(d-1));
            const I E=trace(M)-trace(N)-d*d*d*d;
            const I bound=test.step(t,j,c,d,L);
            check(E<=test.step(t,j,c,p,L) && test.step(t,j,c,p,L)<=bound);
            check(bound<test.step(t,j,c,d,0));
            ++tested;
        }
    }
    std::cout<<"Tight exterior caps with strict improvement "<<tested<<"\n";
}
}

int main() {
    census();
    exterior();
}
