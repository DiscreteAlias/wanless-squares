using Pair=array<Z,2>;
Z positive(Z k){return max(0LL,k);}
Z maxdep(Z d,Z side,Z holes){
    // Two groups initially each side. First departure of ANY line:
    // among first h such departures, at most floor(h^2/4) pairs cross.
    for(Z i=1;i<=2*side;i++) if(i*(side-(d-1)/2)-i/2*((i+1)/2)>holes) return i-1;
    return 2*side;
}
map<Pair,Pair> linecost;
Pair line(Z d,Z n,Z rows,Z cols){
    Pair key{rows,cols};
    auto it=linecost.find(key);
    if(it!=linecost.end())return it->second;
    Pair best{-1000000000,-1000000000};
    // Let u,v be actual internal degrees. Each is in [0,d], and each line contains a hole.
    for(Z u=0;u<=d&&u<cols;u++){
        Z p=min(u,d-u);
        for(Z v=0;v<=d&&v<rows;v++){
            Z q=min(v,d-v);
            Z g=-4*rows*cols+2*rows*(cols-u)+2*cols*(rows-v)-4*(cols-u)*(rows-v);
            // Enumerate all four choices whether or not to use the two line capacities.
            Z h1=(2*(n-rows)-max(1LL,d-n+rows))*p;
            Z h2=(2*(n-cols)-max(1LL,d-n+cols))*q;
            Z full=g+max(max(0LL,h1),h2+max(0LL,h1-2*p*q));
            best[0]=max(best[0],full);
            best[1]=max(best[1],full-4*d*(d-u-p)/(cols-u)-4*d*(d-v-q)/(rows-v));
        }
    }
    return linecost[key]=best;
}
struct Plane{Z a,b,c;};
Z testedgroups, singlechecks, singlehits, underguards;
bool moved(Z d,Z m,Z c,Z f,Z minholes,Z maxholes,Z need){
    const Z n=d+m, J=d/2, H=(d-m)*m;
    const Z crossing=min(2*H+2*f,H+f+maxholes-c);
    if(m<=J||crossing>=2*(J*(d-J)-c))return true;
    const Z depart1=maxdep(d,d,maxholes),depart2=maxdep(d,m,f);
    const Z target=n*d-c;
    auto lower=[&](Z r,Z t){
        Z g0=max(0LL,r*t-d*min(r,t));
        Z g1=minholes+min(r,d)*min(t,d)-sq(d);
        return max(g0,g1);
    };
    // Iterate both orientations, doing no transpose reduction.
    const Z lo=max(J+1,d-depart1),hi=min(n-J-1,d+depart2);
    for(Z p=lo;p<=hi;p++) for(Z q=lo;q<=hi;q++){
        if(positive(d-p)+positive(d-q)>depart1 || positive(p-d)+positive(q-d)>depart2)continue;
        const Z r=n-p, t=n-q;
        if(min(p*min(q,d)+r*min(t,d),q*min(p,d)+t*min(r,d))+crossing<target)continue;
        const Z alpha=lower(p,q),beta=lower(r,t),offset=target-p*q-r*t;
        const Z total=crossing-abs(p-d)-abs(q-d)-offset;
        if(alpha+beta>total)continue;
        const Z diff1=p*(d-q)-t*(d-r);
        const Z diff2=q*(d-p)-r*(d-t);
        assert(diff1==diff2);
        // Directly impose -U<=-alpha, -V<=-beta, U+V<=total,
        //  U - V + p(d-q)-t(d-r) <= c and the reverse.
        array<Plane,5> planes{{{-1,0,-alpha},{0,-1,-beta},{1,1,total},{1,-1,c-diff1},{-1,1,c+diff1}}};
        Pair F=line(d,n,p,q),G=line(d,n,r,t);
        Z a=2*q*(d-r)+2*r*(d-q)+positive(d-q)*positive(d-r);
        Z b=2*p*(d-t)+2*t*(d-p)+positive(d-p)*positive(d-t);
        bool pass[2]={false,false};
        for(int i=0;i<5;++i)for(int j=i+1;j<5;++j){
            auto [a1,b1,c1]=planes[i];
            auto [a2,b2,c2]=planes[j];
            Z delta=a1*b2-b1*a2;
            if(!delta)continue;
            Z U2=2*(c1*b2-c2*b1)/delta,V2=2*(a1*c2-a2*c1)/delta;
            bool in=true;
            for(auto [x,y,z]:planes)if(x*U2+y*V2>2*z){in=false;break;}
            if(!in)continue;
            // Evaluate directly at the real maximizer x=(w/2)+(a-b)/8,
            // y=(w/2)-(a-b)/8. 8x and 8y are integral.
            Z sum4=4*offset+2*(U2+V2),x8=sum4+(a-b),y8=sum4-(a-b);
            Z trace16=16*(sq(p*q)+sq(r*t))+12*(sq(U2)+sq(V2))+2*(a*x8+b*y8)+x8*y8;
            for(int lam=0;lam<2;++lam){
                Z charged16=trace16+8*(U2*F[lam]+V2*G[lam])+128*lam*d*c;
                if(charged16>=need*16)pass[lam]=true;
            }
            if(pass[0]&&pass[1])return true;
        }
    }
    return false;
}
