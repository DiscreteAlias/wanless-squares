#include "multi_deletion.hpp"

int main(int argc,char** argv) {
    check(argc==2);
    std::ofstream out(argv[1]);
    MultiDeletion(13,5).run(3,18,out,true);
    for (I d=10;d<=14;++d) MultiDeletion(d,d-5).run(2,2,out);
    for (I d=8;d<=109;++d) {
        MultiDeletion(d,5).run(2,2,out);
        MultiDeletion(d,5).run(3,18,out);
    }
    out.close();
    check(bool(out));
}
