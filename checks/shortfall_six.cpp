// All schedules for docs/shortfall-six.md.
#include "multi_deletion.hpp"

int main(int argc,char** argv) {
    check(argc==2);
    std::ofstream out(argv[1]);
    auto compare=[&](I d,I m,I start,I end) {
        MultiDeletion(d,d-m).run(start,end,out,false,true);
    };
    // The other inner problems are already covered by the two loops below.
    compare(17,6,2,2);
    // Complete the small-degree table beyond the first six shortfalls.
    for (I d=1;d<=16;++d) for (I m=d/3+1;m<=d-7;++m) {
        compare(d,m,2,2);
        compare(d,m,3,d-1);
    }
    // Outer shortfall six.
    for (I d=10;d<=131;++d) {
        compare(d,d-6,2,2);
        compare(d,d-6,3,22);
    }
    out.close();
    check(bool(out));
}
