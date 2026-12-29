"""Independent exact verification of the 5/7 comparison witnesses.

Run python3 -B recheck.py cases.json. The normal mode checks the full
domain. --pieces checks individual JSON objects for development only.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from json import loads
from math import comb, lcm
from pathlib import Path
from rowlaw import inventory, project, require
from specs import TESTS, powers

EPS = F("1e-9")


def decode(w,name,i,j):
    es,zs = TESTS[name].corners()
    blocks = len(es)*max(len(zs),1)
    prefix = 2701*blocks
    start = 2701*(i+j*len(es))
    if len(zs)==2:
        require(len(w)==12065, "high width")
        cap = w[prefix+i*536:prefix+(i+1)*536]
        edge = w[prefix+1072+j*88:prefix+1072+(j+1)*88]
        rect = w[-13:]
    else:
        require(len(w)==prefix+(536 if zs else 0)+101, "width")
        cap = w[prefix:-101] if zs else [0]*536
        rect,edge = w[-101:-88],w[-88:]
    deg = w[start:start+2701]
    require(min(deg[:2576])>=0 and min(cap)>=0 and min(rect)>=0, "negative multiplier")
    return deg,cap,edge,rect


# Polynomials are their actual Bernstein controls, with degree len(p)-1.
# B_i^m B_j^n = C(m,i) C(n,j) B_(i+j)^(m+n) / C(m+n,i+j).
def mul(a,b):
    m,n = len(a)-1,len(b)-1
    result = [F(0)]*(m+n+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:
                    result[i+j] += x*y*F(comb(m,i)*comb(n,j),comb(m+n,i+j))
    return result


def elevate(a,d):
    require(len(a)<=d+1, "polynomial too long")
    return mul(a,[1]*(d+2-len(a)))


def scale(k,a):
    return [k*t for t in a]


def add(*args):
    d = max(map(len,args))-1
    return [sum(row) for row in zip(*(elevate(a,d) for a in args),strict=True)]


def fourth(a):
    square = mul(a,a)
    return mul(square,square)


def problem(test,lo,hi):
    require(test.domain[0]<=lo<=hi<=test.domain[1], "domain")
    terms = [scale(k,fourth(v)) for k,v in powers(test.benchmark,lo,hi)]
    return [test.q+lo,test.q+hi],add([test.q],*terms)


def controls(N,B,e,z,degree,D,R):
    """Each row maps orbit counts to a numerator at one Bernstein control."""
    p2 = mul(N,N)
    p3 = mul(p2,N)
    p4 = mul(p2,p2)
    # R interpolates the maximum rectangle weight at each weight control.
    base = add(scale(D,mul(p4,add(B,[-EPS]))), scale(-EPS,R))
    columns = [base,scale(-D,mul(p4,p4))]
    # N^4 times the *negative* event contributions, in rowlaw.project order.
    factors = (scale(-1,p2), scale(-1,p3), scale(-1,p4),
               scale(z-1,p2), p4, mul(add([e],scale(-1,N)),p2), p4,
               B, scale(-1,p4))
    for k in range(degree+1):
        basis = [int(j==k) for j in range(degree+1)]
        columns.extend(mul(basis,p) for p in factors)
    n = degree+8
    for row in zip(*(elevate(a,n) for a in columns),strict=True):
        den = lcm(*(a.denominator for a in row))
        yield [(i,a.numerator*(den//a.denominator)) for i,a in enumerate(row) if a],den*D


def validate(item):
    require(type(item) is dict and set(item)=={"lo","hi","name","D","w"}, "case fields")
    name,D,W = item["name"],item["D"],item["w"]
    require(all(type(item[s]) is str for s in ("lo","hi","name")), "labels")
    require(type(D) is int and D>0, "divisor")
    require(type(W) is list and W, "controls")
    for vector in W:
        require(type(vector) is list and all(type(x) is int for x in vector), "integers")
    lo,hi = F(item["lo"]),F(item["hi"])
    require(name in TESTS, "unknown comparison")
    test = TESTS[name]
    es,zs = test.corners()
    penalty = test.penalty
    N,T = problem(test,lo,hi)
    return name,lo,hi,es,zs,penalty,N,T,W,D


def check(data,item):
    name,lo,hi,es,zs,penalty,N,T,W,D = validate(item)
    count,minimum = 0,None
    for (j,z),(i,e) in product(enumerate(zs or (F(0),)),enumerate(es)):
        chosen = [decode(w,name,i,j) for w in W]
        R = [max(group[-1]) for group in chosen]
        B = add(T,[-penalty(e,z)])
        reduction = TESTS[name].reduction(e,z)
        table = list(controls(N,B,e,reduction,len(W)-1,D,R))
        for orbit_id,orbit in enumerate(data):
            counts = list(orbit[:2])
            for group in chosen:
                counts.extend(project(group,orbit))
            for k,(factors,den) in enumerate(table):
                value = sum(c*counts[idx] for idx,c in factors)
                if value<=0:
                    raise ValueError(("nonpositive",name,lo,hi,e,z,orbit_id,k,value))
                gap = value*10**12//(counts[0]*den)
                if minimum is None or gap<minimum:
                    minimum = gap
                count += 1
    require(count==1053*(len(W)+8)*len(es)*max(1,len(zs)), "count")
    print(name,lo,hi,count,minimum,flush=True)
    return count


def coverage(items):
    intervals = {name:[] for name in TESTS}
    for item in items:
        name,lo,hi,*_ = validate(item)
        intervals[name].append((lo,hi))
    for name,pieces in intervals.items():
        start,stop = TESTS[name].domain
        require(pieces and (start<stop or len(pieces)==1), ("missing test",name))
        x = start
        for lo,hi in sorted(pieces):
            require(lo==x and (lo<hi or start==stop), ("coverage",name,x,lo,hi))
            x = hi
        require(x==stop, ("endpoint",name,x,stop))


def unique_keys(pairs):
    require(len(dict(pairs))==len(pairs), "duplicate JSON field")
    return dict(pairs)


def main():
    args = ArgumentParser()
    args.add_argument("files", nargs="+", type=Path)
    args.add_argument("--pieces", action="store_true",
                      help="individual case objects without coverage assertion")
    opt = args.parse_args()
    cases = []
    for path in opt.files:
        raw = loads(path.read_text(),object_pairs_hook=unique_keys)
        if opt.pieces:
            cases.append(raw)
        else:
            require(type(raw) is list and raw, "empty list")
            cases.extend(raw)
    if not opt.pieces:
        coverage(cases)
    data = inventory()
    print("PASS 1048576 arrays, 1053 orbits, 3338 event totals")
    print("name lo hi count floor(10^12 times minimum corrected scaled control)")
    total = sum(check(data,item) for item in cases)
    print("PASS",len(cases),"pieces,",total,"controls,",
          "coverage omitted" if opt.pieces else "complete coverage")


if __name__=="__main__":
    main()
