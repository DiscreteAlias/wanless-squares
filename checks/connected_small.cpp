// Bounded independent search for the connected maximum at degrees three and four.
// Each call fixes a pair attaining the maximum overlap of distinct row indices.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>

#ifdef NDEBUG
#error "Run with assertions enabled"
#endif

namespace {
int bits(int x) { return __builtin_popcount(static_cast<unsigned>(x)); }
int pairs(int x) { return x*(x-1)/2; }

struct Search {
    int n, d, cap = 0, best = 0;
    int rows[11]{}, need[11]{};
    std::vector<int> masks;

    Search(int side, int degree) : n(side), d(degree) {
        assert(n<=11 && n>=2*d && d>=3 && d<=4);
        for (int i=0; i<(1<<n); ++i)
            if (bits(i)==d) masks.push_back(i);
    }

    bool connected() const {
        int reached = rows[0], old = 0;
        while (reached!=old) {
            old = reached;
            for (int i=1; i<n; ++i)
                if (rows[i]&reached) reached |= rows[i];
        }
        return bits(reached)==n;
    }

    void visit(int depth, int first, int tied, int score, int waste) {
        // For a completion, four times its score is n*d*(d-1)*(cap-1)
        // minus twice the total of t*(cap-t) over unordered row pairs.
        if (4*best >= n*d*(d-1)*(cap-1)-2*waste) return;
        if (depth==n) {
            for (int j=0; j<n; ++j) assert(!need[j]);
            if (connected()) best = std::max(best,score);
            return;
        }
        int left = n-depth, must = 0, full = 0, high = 0, sum = 0;
        int least = masks[first], top = 0;
        while ((1<<(top+1))<=least) ++top;
        for (int j=0; j<n; ++j) {
            if (need[j]==0) full |= 1<<j;
            if (need[j]==left) must |= 1<<j;
            if (j>=top) high += need[j];
            sum += need[j]<<j;
        }
        // Each later mask is at least least, so it uses a bit at top or above.
        if (high<left || sum<left*least || bits(must)>d) return;
        for (int p=first; p<static_cast<int>(masks.size()); ++p) {
            int x = masks[p];
            if ((x&full) || (x&must)!=must || ((x>>1)&~x&tied)) continue;
            int gain = 0, extra = 0, twins = 0;
            for (int j=0; j<depth; ++j) {
                int t = bits(x&rows[j]);
                if (t>cap) { gain = -1; break; }
                if (t==d) ++twins;
                gain += pairs(t);
                extra += t*(cap-t);
            }
            if (gain<0 || twins>=d-1) continue;
            rows[depth] = x;
            for (int i=x; i; i&=i-1) --need[__builtin_ctz(static_cast<unsigned>(i))];
            visit(depth+1,p,tied&~(x^(x>>1)),score+gain,waste+extra);
            for (int i=x; i; i&=i-1) ++need[__builtin_ctz(static_cast<unsigned>(i))];
        }
    }

    int maximum() {
        for (cap=d; cap>=1; --cap) {
            rows[0] = (1<<d)-1;
            rows[1] = (1<<cap)-1 + (((1<<(d-cap))-1)<<d);
            int tied = (1<<(n-1))-1;
            for (int i=0; i<2; ++i) tied &= ~(rows[i]^(rows[i]>>1));
            for (int j=0; j<n; ++j)
                need[j] = d-((rows[0]>>j)&1)-((rows[1]>>j)&1);
            auto it = std::lower_bound(masks.begin(),masks.end(),rows[1]);
            assert(it!=masks.end() && *it==rows[1]);
            visit(2,static_cast<int>(it-masks.begin()),tied,pairs(cap),0);
        }
        return best;
    }
};

int trace(int n, int d) {
    return d ? (n/d)*d*d*d*d + trace(d,n%d) : 0;
}
} // namespace

int main() {
    const int expected[] = {10,10,11,15,15,16,54,52,54,63};
    int i = 0;
    for (int d : {3,4}) {
        for (int n=2*d; n<=11; ++n) {
            int best = Search(n,d).maximum();
            int euclidean = (trace(n,d)-n*d*(2*d-1))/4;
            assert(best==expected[i]);
            ++i;
            assert(euclidean-best>=(n/d-1)*(d-1)*(d-1));
            std::cout << "PASS n " << n << " d " << d << " connected " << best
                      << " candidate loss " << euclidean-best << '\n';
        }
    }
    assert(i==10);
}
