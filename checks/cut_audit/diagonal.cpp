#include <algorithm>
#include <array>
#include <cassert>
#include <vector>
#include <cstdio>
#include <numeric>
#include <random>
using namespace std;
using L=long long;
mt19937 gen(921081);
int rng(int m){return gen()%m;}
L sq(L x){return x*x;}
L trace(const vector<vector<unsigned long long>>& a){
    L t=0;
    for(int i=0;i<int(a.size());i++)for(int j=0;j<=i;j++){
        int o=0;
        for(int z=0;z<int(a[i].size());z++)o+=__builtin_popcountll(a[i][z]&a[j][z]);
        t+=(i==j?1:2)*sq(o);
    }
    return t;
}
int main(){
    int ntest=0,ext=0,inter=0,imb=0,pos=0;
    long minSlack=1LL<<60;
    for(int iter=0;iter<450;iter++){
        int d=66+rng(54),k=2+rng(3),r=rng(1+d/50),n=k*d+r;
        vector<int> a(k,d),b(k,d);
        for(int i=0;i<r;i++){a[rng(k)]++;b[rng(k)]++;}
        for(int q=rng(4);q;q--)(q%2?a:b)[rng(k)]++,(q%2?a:b)[rng(k)]--;
        vector<int> ra,cb; vector<vector<unsigned long long>> mat(n,vector<unsigned long long>((n+63)/64,0));
        vector<int> rd(n,0),cd(n,0);
        auto has=[&](int i,int j){return mat[i][j/64]>>(j%64)&1;};
        auto flip=[&](int i,int j){
             int z=has(i,j)?-1:1;rd[i]+=z;cd[j]+=z;
             mat[i][j/64]^=1ULL<<(j%64);
        };
        for(int h=0;h<k;h++){
           int s=ra.size(),t=cb.size(),m=min(a[h],b[h]),l=max(a[h],b[h]),g=min(d,l);
           for(int i=0;i<m;i++)for(int j=0;j<g;j++){
             int ii=i,jj=(i*g+j)%l;if(a[h]>b[h])swap(ii,jj);flip(s+ii,t+jj);
           }
           ra.insert(ra.end(),a[h],h);cb.insert(cb.end(),b[h],h);
        }
        int S=n*d-accumulate(rd.begin(),rd.end(),0);
        if(S*1000>33*d*d)continue;
        int remove=rng(1+33*d*d/1000-S);
        int center=rng(n);
        for(int z=0;z<remove;){
           int i=(rng(2)?rng(n):center),j=rng(n);
           if(has(i,j)){flip(i,j);z++;S++;}
        }
        if(!S)continue;
        L Tdiag=trace(mat);
        // Interleave arbitrary missing edges and concentrated incidence.
        vector<pair<int,int>> insert;
        for(int i=0;i<n;i++)if(rd[i]<d)for(int j=0;j<n;j++)if(cd[j]<d&&ra[i]!=cb[j])insert.emplace_back(i,j);
        shuffle(insert.begin(),insert.end(),gen);
        int target=rng(S+1),I=0;
        for(auto [i,j]:insert){
             if(I==target)break;
             if(rd[i]<d&&cd[j]<d)flip(i,j),I++;
        }
        L D0=0,D1=0;
        for(int i=0;i<n;i++){
            vector<int> x(k),y(k);
            for(int j=0;j<n;j++){
                x[cb[j]]+=has(i,j);
                y[ra[j]]+=has(j,i);
            }
            D0+=sq(d-x[ra[i]])+sq(d-y[cb[i]]);
            for(int g=0;g<k;g++){
                if(g!=ra[i])D1+=sq(x[g]);
                if(g!=cb[i])D1+=sq(y[g]);
            }
        }
        L T=trace(mat);
        assert(T-Tdiag<=2*I*I+2*d*D1);
        L slack=5*(k*sq(sq(d))+r*r*r*d-4LL*S*d*d+2*d*D0-Tdiag)+22LL*(r*d+S)*S;
        assert(slack>=0);
        minSlack=min(minSlack,(long)slack);
        ++ntest;ext+=(r>0);inter+=(I>0);imb+=(a!=b);pos+=any_of(a.begin(),a.end(),[&](int x){return x<d;})||any_of(b.begin(),b.end(),[&](int x){return x<d;});
    }
    // Exact profiles may depend on the standard library shuffle implementation.
    assert(ntest>100 && ext>0 && inter>0 && imb>0 && pos>0);
    printf("valid=%d extended=%d internal_edges=%d unequal=%d short_shore=%d min_diag_slack_scaled5=%ld\n",ntest,ext,inter,imb,pos,minSlack);
}
