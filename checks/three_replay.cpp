#include "shortfall_replay_common.hpp"

int main() {
    for (d=5; d<=65; ++d) {
        prepare(d-3,27*(d-3)-(d%3==0 ? 0 : d%3==1 ? 24 : 36));
        for (I q=2; q<=10; ++q) {
            I result=compare(q);
            std::cout<<d<<' '<<q<<' '<<rectangles<<' '<<singles<<' '<<corners<<' '
                     <<(result==-inf ? "excluded" : std::to_string(result))<<'\n';
            check(result<0);
        }
        std::cout.flush();
    }
    for (d=7; d<=8; ++d) {
        // The bonuses are 3^4+3 and 3^4+2^4+2.
        prepare(3,d==7 ? 84 : 99);
        I result=compare(2);
        std::cout<<"inner "<<d<<' '<<result<<'\n';
        check(result<0);
    }
    std::cerr<<"Independent replay passed, "<<differences<<" integer differences checked\n";
}
