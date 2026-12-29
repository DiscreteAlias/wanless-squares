// Exhaustive finite repair check, using unit masses and 2M integral.
// Compile with c++ -O2 -std=c++17 repair.cpp, run ./a.out
#include <algorithm>
#include <cassert>
#include <iostream>
#include <cstdlib>
#include <vector>
using namespace std;
using line=vector<int>;
using matrix=vector<line>;
int n,k;
int trace(const matrix& A) {
    int t=0;
    for(auto& a:A) for(auto& b:A){
        int c=0;
        for(int j=0;j<n;++j) c+=a[j]*b[j];
        t+=c*c;
    }
    return t;
}
int sum(const line& a){int s=0;for(int b:a)s+=b;return s;}
line excess(line a){for(int& b:a)b=max(0,b-k);return a;}
int main(){
    long count=0, three[2]={0,0}, tight=0;
    for(n=1;n<=4;++n)for(k=0;k<=n;++k)for(int mask=0;mask<1<<(n*n);++mask){
        ++count;
        matrix A(n,line(n)),seen=A;
        line r(n),c(n);
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){
            A[i][j]=mask>>(n*i+j)&1;
            r[i]+=A[i][j]; c[j]+=A[i][j];
        }
        const matrix original=A;
        const line x=excess(r), y=excess(c);
        int b=sum(r)-k*n, D=sum(x)+sum(y)+max(-b,0);
        int M2=max({2*sum(x),2*sum(y),D});
        int ndel=0, minsum=0;
        // Degrees are refreshed only after a whole edit.
        auto flip=[&](int i,int j){
            if(A[i][j]){
                ++ndel;
                if(r[i]>k && c[j]>k){
                    assert(original[i][j] && !seen[i][j]);
                    seen[i][j]=1;
                    minsum+=min(r[i]-k,c[j]-k);
                }
            }
            A[i][j]^=1;
        };
        auto refresh=[&](){
            line nr(n),nc(n);
            for(int i=0;i<n;++i)for(int j=0;j<n;++j){
                nr[i]+=A[i][j]; nc[j]+=A[i][j];
            }
            for(int i=0;i<n;++i){
                assert(min(k,r[i])<=nr[i] && nr[i]<=max(k,r[i]));
                assert(min(k,c[i])<=nc[i] && nc[i]<=max(k,c[i]));
            }
            r=nr;c=nc;
        };
        for(int tr=0;tr<2;++tr){
            line& a=tr?c:r;
            while(1){
                int hi=max_element(a.begin(),a.end())-a.begin();
                int lo=min_element(a.begin(),a.end())-a.begin();
                if(a[hi]<=k || a[lo]>=k)break;
                int s=0;
                if(tr){
                    while(s<n && (!A[s][hi] || A[s][lo]))++s;
                    assert(s<n);flip(s,hi);flip(s,lo);
                }else{
                    while(s<n && (!A[hi][s] || A[lo][s]))++s;
                    assert(s<n);flip(hi,s);flip(lo,s);
                }
                refresh();
            }
        }
        int del=b>0;
        while(1){
            int i0=-1,j0=-1;
            bool direct=false;
            for(int i=0;i<n && !direct;++i)if(r[i]!=k)
                for(int j=0;j<n && !direct;++j)if(c[j]!=k){
                    i0=i;j0=j;
                    direct=A[i][j]==del;
                }
            if(i0<0)break;
            if(direct)flip(i0,j0);
            else{
                ++three[del];
                int i=0,j=0;
                while(i<n && A[i][j0]!=del)++i;
                assert(i<n && r[i]==k);
                while(j<n && (A[i][j]==del || A[i0][j]!=del))++j;
                assert(j<n && c[j]==k);
                flip(i,j0);flip(i0,j);flip(i,j);
            }
            refresh();
        }
        for(int i=0;i<n;++i)assert(r[i]==k && c[i]==k);
        assert(ndel<=D && minsum*minsum<=ndel*sum(x)*sum(y));
        if(ndel==D && D>0)++tight;
        int rem=trace(original)-trace(A)-4*k*k*D-2*M2*M2;
        assert(rem<=0 || rem*rem<=4*k*k*M2*M2*M2);
    }
    cout<<"cases "<<count<<" deficiency triples "<<three[0]<<" surplus triples "<<three[1]<<" tight positive deletion counts "<<tight<<"\n";
}
