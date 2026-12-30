#include "shortfall_common.hpp"

int main(int argc, char **argv) {
    if (argc==2 && std::string(argv[1])=="--boundary") {
        // A nonnegative answer is expected for this test of the relaxation.
        Comparison next(9,4);
        const I result=next.compare(2);
        check(result==93);
        std::cout<<"Shortfall 4 control at (9,2) left excess "<<result<<'\n';
        return 0;
    }
    check(argc==1);
    for (I d=5;d<=65;++d) {
        Comparison cmp(d,3);
        for (I q=2;q<=10;++q) {
            cmp.groups=cmp.splits=cmp.fixed=0;
            const I v=cmp.compare(q);
            check(v<0);
            std::cout<<d<<" "<<q<<" "<<cmp.groups<<" "<<cmp.splits<<" "<<cmp.fixed<<" ";
            if (v==none) std::cout<<"excluded\n";
            else std::cout<<v<<'\n';
        }
    }
    for (I d : {7,8}) {
        Comparison cmp(d,d-3);
        const I v=cmp.compare(2);
        check(v<0 && v!=none);
        std::cout<<"inner "<<d<<" "<<v<<'\n';
    }
}
