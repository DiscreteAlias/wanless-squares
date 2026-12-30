// Generate the input for the last comparison in docs/shortfall-seven.md.
// This stage alone is not a certificate. The retained rows must be checked.
#include "multi_deletion.hpp"

int main(int argc,char** argv) {
    check(argc==4);
    I part=std::stoll(argv[1]),parts=std::stoll(argv[2]);
    check(0<=part && part<parts);
    std::ofstream out(argv[3]);
    auto compare=[&](I d,I m,I start,I end) {
        MultiDeletion(d,d-m).run(start,end,out,false,true,true);
    };
    for (I d=11;d<=153;++d) {
        if (d%parts!=part) continue;
        if (14<=d && d<=20) compare(d,7,2,2);
        compare(d,d-7,2,2);
        compare(d,d-7,3,26);
    }
    out.close();
    check(bool(out));
}
