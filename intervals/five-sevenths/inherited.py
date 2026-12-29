"""Adversarial cross-checks of the Uniform numerical comparisons.

Pass the path to the sibling uniform directory. This is a targeted extra
audit. It does not replace the full Bernstein control checks.
"""
from fractions import Fraction as F
from json import loads
from math import comb, lcm
from pathlib import Path
from sys import argv
from rowlaw import inventory, project, require

EPS = F(1,10**9)
Y = F(3,7), F(197,400)
X = F(9,13), F(7,10)
R = Y[0], F(".4472")
FIFTH = F(2,5)
DOMAINS = {Y:("high","low","fine","coarse"),
           R:("reg","dense","crop","narrow"),
           X:("high","low","res","sub","tiny")}


def g(y):
    return 2*y**4+3*(1-2*y)**4


def b(x):
    return x**4*(1+g(1/x-1))


def scalar_checks():
    require(8*Y[1]**3<1, "y-g increasing")
    require(4*X[0]**3-8*(1-X[0])**3>1, "x-b decreasing")
    require(8*Y[0]**3-24*(1-2*Y[0])**3>2*(Y[1]-F(".33")),
            "spectral difference increasing in y")
    require(1/X[1]-1==Y[0] and 1/X[0]-1==F(4,9), "child map")
    require(1/F(".691")-1<=R[1], "stability interval")
    require(4*F(".101")*F(".00055")<F(".0011")*F(".691")**4,
            "dense shortfall")
    require(2*F(".022")*F("1.022")<F(".05"), "crop slope")
    require(2*5**4+34-5**4==659, "parent benchmark")
    child = 2*2**4+(2**4-1+3)
    require(child==50 and child-2**4==34, "fifth benchmark")
    for start,stop,base,side_cap,C,z in (
            (Y[0],F(4,9),g(Y[0]),Y[0],F(".366"),F(".08")),
            (F(4,9),Y[1],g(Y[0]),Y[0],F(".375"),F(".08")),
            (*X,b(X[0]),X[1],F(".445"),F(".08")),
            (FIFTH,FIFTH,F(34,625),FIFTH,F(".346"),F(".013"))):
        maxloss = start-base if start in (FIFTH,X[0]) else stop-g(stop)
        require(maxloss+EPS<C<start, "benchmark shortfall")
        require(C/(3+start)<F(1,8), "prefix cap")
        N = 2+start
        require(N>F("3.25")*C, "Z decreases in deficit")
        require((C-F(".33"))/(N-F("3.25")*F(".33"))<z, "spectral Z")
        for e in (F(".33"),C):
            require(base-EPS-2*z*(1+z)*e>(side_cap-e)**2, "spectral exclusion")
    require(F("1.75")-F(9,32)>F("1.45"), "negative steps")
    require(F(9,32)*F(".046")<F("1.45")*F(".05"), "long decreases")
    require(4*F(".096")+8*F(".096")**2<F("1.75"), "short decreases")
    for h,k in ((".02",".042"),(".046",".1"),(".005",".011"),(".0007",".00145")):
        require(2*F(h)+F(8,3)*F(h)**2<F(k), "prefix slope")
    print("PASS scalar transfer for small, extended, large and 2/5 tests",flush=True)


def bounds(name,x):
    if name in ("dense","reg"):
        return (F(0),), (F(".022"),), F(0), F(".0011") if name=="dense" else F(0)
    if name=="high":
        return (F(".02"),F(".33")), (F(0),F(".125")), None, F(0)
    table = {"low": ("0",".02",".042","0"),
             "coarse": (".005",".046",".1","0"),
             "fine": (".00155" if x==FIFTH else ".001",".005",".011","0"),
             "crop": (".0045",".022",".05",".0011"),
             "narrow": (".0025",".022",".05",".00042"),
             "res": (".0007",".046",".1","0"),
             "sub": (".00055",".0007",".00145","0"),
             "tiny": ("0",".00055","0","0")}
    a,b,k,loss = map(F,table[name])
    return (a,b), ((F(".024"),) if name=="low" else ()), k,loss


def groups(w,es,zs):
    require(type(w) is list and all(type(v) is int for v in w), "weight type")
    pos = 0
    def take(n,count=1):
        nonlocal pos
        block=[w[pos+i*n:pos+(i+1)*n] for i in range(count)]
        pos += count*n
        return block
    m,n = len(es),max(len(zs),1)
    deg = take(2701,m*n)
    cap = take(536,m if n>1 else 1) if zs else [[0]*536]
    if n>1:
        edge,rect = take(88,n),take(13)
    else:
        rect,edge = take(13),take(88)
    require(pos==len(w),"weight length")
    require(all(min(d[:2576])>=0 for d in deg),"degree sign")
    require(min(map(min,cap))>=0 and min(rect[0])>=0, "cap or rectangle sign")
    return [(deg[j*m+i],cap[i%len(cap)],edge[j],rect[0])
            for j in range(n) for i in range(m)]


def blend(nodes):
    return F(sum(x*y for x,y in nodes),sum(y for _,y in nodes))


def interior(item,data):
    name,D,W = item["name"],item["D"],item["w"]
    a,h = F(item["lo"]),F(item["hi"])
    require(len(W)==(1 if a==h==FIFTH else 7), "degree")
    require(type(D) is int and D>0,"divisor")
    # Use non-midpoints in all axes to expose reversal errors.
    x = (3*a+2*h)/5
    es,zs,k,loss = bounds(name,x)
    e_terms = list(zip(es,(4,3)))
    z_terms = list(zip(zs or (F(0),),(1,2)))
    e,z = blend(e_terms),blend(z_terms)
    q = 2 if name in ("high","low","reg","dense") else 1
    N = q+x
    p = 1/N
    extra = F(34,625) if x==FIFTH else b(x) if x>F(1,2) else g(x)
    B = q+extra-loss-e*(k if k is not None else F("2.25")*z)
    if name=="tiny":
        B = F("1.258")

    grouped = [groups(w,es,zs) for w in W]
    d = len(W)-1
    rows = []
    coeff = []
    for j,block in enumerate(grouped):
        basis = comb(d,j)*2**j*3**(d-j)
        for i,(_,v) in enumerate(z_terms):
            for t,(_,u) in enumerate(e_terms):
                coeff.append(basis*u*v)
                rows.append(block[i*len(es)+t])
    den = D*sum(coeff)
    rho = sum(c*max(r[3]) for c,r in zip(coeff,rows,strict=True))
    weights = tuple([sum(c*w for c,w in zip(coeff,terms,strict=True))
                     for terms in zip(*group,strict=True)] for group in zip(*rows,strict=True))

    # Work directly with unscaled B - F - R in p coordinates, subtracting
    # epsilon times the maximum possible rectangle divisor before testing.
    factors = [den*(B-EPS)-EPS*rho*p**4, -den*N**4,
               -p*p, -p, -1, -(1-z)*p*p, 1, e*p*p-p, 1, B*p**4, -1]
    scale = lcm(*(f.denominator for f in factors))
    integers = [int(f*scale) for f in factors]
    for orbit in data:
        counts = (*orbit[:2],*project(weights,orbit))
        value = sum(i*j for i,j in zip(counts,integers,strict=True))
        require(value>0, ("interior failure",name,x,e,z))


def coverage(cases):
    slices = {(domain,name):[] for domain,names in DOMAINS.items() for name in names}
    for item in cases:
        a,h = F(item["lo"]),F(item["hi"])
        options = [k for k in slices if k[1]==item["name"] and k[0][0]<=a<h<=k[0][1]]
        require(len(options)==1, "piece outside domain")
        slices[options[0]].append((a,h))
    for ((start,stop),name),pieces in slices.items():
        cursor = start
        for a,h in sorted(pieces):
            require(a==cursor,("gap or overlap",name,cursor,a))
            cursor = h
        require(cursor==stop,"missing endpoint")
    require(len(cases)==27,"piece count")
    print("PASS exact coverage of 27 pieces on 13 test domains",flush=True)


def main(root):
    scalar_checks()
    old = loads((root/"cases.json").read_text())
    coverage(old)
    data = inventory()
    for w in old:
        interior(w,data)
    print("PASS all old sign and width checks,",len(data)*len(old),"interior orbit tests")
    for name in ("high","low","coarse","fine"):
        raw = loads((root/"fifth26"/"witnesses"/(name+".json")).read_text())
        interior(dict(name=name,D=10**12,lo="2/5",hi="2/5",w=[raw]),data)
    print("PASS all 2/5 sign and width checks,",len(data)*4,"interior orbit tests")


if __name__=="__main__":
    main(Path(argv[1]))
