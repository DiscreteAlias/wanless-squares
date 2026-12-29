"""Check the affine comparisons on every orbit using column-word sums."""
from fractions import Fraction as Q
import json
from math import lcm
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "five-sevenths"))
import law

# N, e endpoints, Z endpoints (empty if no cap), intercept, slope.
# A pair of Z endpoints uses slope 9Z/4 instead.
PARENT = Q(2093, 1024)
RESIDUAL = Q(1069, 1024)
SPEC = {
    "first": (Q(19, 8), ".03 .085", "0 .1", PARENT, None),
    "second": (Q(19, 8), ".085 .332", "0 .1", PARENT, None),
    "low": (Q(19, 8), "0 .03", ".03", PARENT, ".063"),
    "near": (Q(11, 8), ".00585 .007", "", RESIDUAL, ".015"),
    "middle": (Q(11, 8), ".007 .012", "", RESIDUAL, ".025"),
    "far": (Q(11, 8), ".012 .06", "", RESIDUAL, ".13"),
}


def require(value, label):
    if not value:
        raise ValueError(label)


def read(name):
    data = json.loads((ROOT / (name + ".json")).read_text())
    require(type(data) is list and all(type(t) is int for t in data), name)
    return 10**8, data


def corners(name):
    n, lengths, caps, intercept, rate = SPEC[name]
    es = list(map(Q, lengths.split()))
    zs = list(map(Q, caps.split()))
    wide = len(zs) == 2
    D, numbers = read(name)
    it = iter(numbers)

    def take(k):
        return [next(it) for _ in range(k)]

    fixed = [take(2701) for z in zs or [0] for e in es]
    if wide:
        cap = [take(536) for _ in es]
        edge = [take(88) for _ in zs]
        rect = take(13)
    else:
        cap = [take(536) if zs else [0] * 536] * 2
        rect, fresh = take(13), take(88)
        edge = [fresh]
    extra = take(2) if name == "near" else [0, 0]
    require(not list(it), "trailing entries")
    for j, z in enumerate(zs or [0]):
        for i, e in enumerate(es):
            b = intercept - e * (9*z/4 if wide else Q(rate))
            block = fixed[2*j+i]
            require(min(block[:2576]+cap[i]+rect+extra) >= 0, "sign")
            yield n, e, z, b, D, block, cap[i], edge[j], rect, extra[i]


def extra_event():
    ids = {key:i for i,key in enumerate(law.patterns(5))}
    ans = [0]*len(ids)
    for x,s in ((13,1), (6,-1)):
        for y,t in ((13,1), (6,-1)):
            ans[ids[law.canon((7,11,15,x,y))]] += s*t
    require(sorted(v for v in ans if v) == [-2,1,1], "conditional square")
    return ans


def check(data, name):
    extra = extra_event()
    for n,e,z,b,D,block,cap,edge,rect,h in corners(name):
        p = 1/n
        cost = Q(1,10**9)*(D + max(rect)*p**4)
        # Each row below is a labeled sum on an orbit, not a conditional mean.
        arrays = law.assemble(data, block, cap, edge, rect) + [extra]
        co = [b*D-cost, -D*n**4, -1, -p, -p*p, -(1-z)*p*p, 1,
              1, -(p-e*p*p), -1, b*p**4, -h]
        denom = lcm(*(f.denominator for f in co))
        integers = [int(denom*f) for f in co]
        values = [sum(a*t for a,t in zip(integers,v,strict=True))
                  for v in zip(*arrays,strict=True)]
        require(len(values) == 1053 and min(values) > 0, (name, e, z))
        margin = min(Q(v,denom*D*m) for v,m in zip(values,arrays[0],strict=True))
        print(name, e, z, "minimum x 10^12", margin*10**12//1)


if __name__ == "__main__":
    inventory = law.build()
    for test in SPEC:
        check(inventory, test)
