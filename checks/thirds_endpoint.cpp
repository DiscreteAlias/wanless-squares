// Count 8 by 8 binary matrices with all margins three, independently of the
// cut or repair arguments. Distinguish the first row, sort the seven others.
#include <array>
#include <cassert>
#include <iostream>
#include <map>

namespace {
using Counts = std::array<int, 4>;
using Long = long long;
constexpr int choose[9][4] = {
    {1,0,0,0}, {1,1,0,0}, {1,2,1,0}, {1,3,3,1}, {1,4,6,4},
    {1,5,10,10}, {1,6,15,20}, {1,7,21,35}, {1,8,28,56}
};

// Second count with labeled rows and no symmetry restriction. h[j] is the
// number of columns still requiring j ones. Pick three distinct columns.
Long count_all(Counts h) {
    static std::map<Counts, Long> memo;
    if (h[0]==8) return 1;
    if (memo.count(h)) return memo.at(h);
    Long ways=0;
    for (int a=0; a<=3; ++a) for (int b=0; b<=3-a; ++b) {
        int c=3-a-b;
        if (a>h[1] || b>h[2] || c>h[3]) continue;
        int choices=choose[h[1]][a]*choose[h[2]][b]*choose[h[3]][c];
        ways+=choices*count_all({h[0]+a,h[1]-a+b,h[2]-b+c,h[3]-c});
    }
    return memo[h]=ways;
}

int bits(int mask) { return __builtin_popcount(static_cast<unsigned>(mask)); }

struct Search {
    std::array<int,8> row{}, degree{};
    std::array<int,56> masks{};
    // Each of the 28 row pairs contributes at most three four-cycles.
    std::array<std::array<Long,85>,2> hist{};
    std::array<int,2> representatives{};

    void visit(int at, int start, int divisor, int score, int repeat) {
        if (at==8) {
            for (int d:degree) assert(d==3);
            int reach=row[0], before;
            do {
                before=reach;
                for (int x:row) if (x&reach) reach|=x;
            } while (before!=reach);
            const int connected=(reach==255);
            ++representatives[connected];
            // 56 images for the distinguished first row. The divisor
            // multiplies factorials of multiplicities among the last seven.
            assert(5040%divisor==0);
            hist[connected][score]+=(5040/divisor)*56LL;
            return;
        }
        int must=0, full=0;
        for (int j=0; j<8; ++j) {
            if (degree[j]+(8-at)==3) must|=1<<j;
            if (degree[j]==3) full|=1<<j;
        }
        if (bits(must)>3) return;
        for (int i=start; i<56; ++i) {
            int x=masks[i];
            if ((must&x)!=must || (x&full)) continue;
            int run=(at>1 && x==row[at-1]) ? repeat+1 : 1;
            int total=score;
            for (int j=0; j<at; ++j) {
                int t=bits(row[j]&x);
                total+=t*(t-1)/2;
            }
            row[at]=x;
            for (int j=0; j<8; ++j) degree[j]+=(x>>j)&1;
            visit(at+1,i,divisor*run,total,run);
            for (int j=0; j<8; ++j) degree[j]-=(x>>j)&1;
        }
    }

    void run() {
        int cnt=0;
        for (int i=0; i<256; ++i) if (bits(i)==3) masks[cnt++]=i;
        assert(cnt==56);
        row[0]=7;
        degree[0]=degree[1]=degree[2]=1;
        visit(1,0,1,0,0);
        Long total=0;
        int best[2]={-1,-1};
        for (int b=0; b<2; ++b) {
            for (int i=0; i<=84; ++i) if (hist[b][i]) {
                best[b]=i;
                total+=hist[b][i];
            }
            assert(best[b]>=0);
            std::cout<<(b ? "Connected" : "Disconnected")<<" representatives "
                     <<representatives[b]<<" maximum "<<best[b]<<" labeled at maximum "
                     <<hist[b][best[b]]<<'\n';
        }
        assert(best[0]==15 && best[1]==11);
        assert(representatives[0]==127 && representatives[1]==96240);
        const Long construction=56LL*56*10*10*6;
        assert(hist[0][15]==construction && hist[1][11]==101606400);
        assert(total==24046189440LL && count_all({0,0,0,8})==total);
        std::cout<<"Both labeled counts "<<total<<'\n';
    }
};
} // namespace

int main() {
    Search{}.run();
}
