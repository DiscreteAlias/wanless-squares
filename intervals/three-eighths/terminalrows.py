"""Row-oriented check of the fixed 8/3 certificates and the sharp nullity."""
import json
from math import isqrt
from pathlib import Path
from fractions import Fraction as Q
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "five-sevenths"))
from rowlaw import inventory, project, require

P = Q(3,8)
TARGET = Q(20,9)


def rank(rows):
    # Work with the transpose of the first checker's matrix. Coordinates
    # are indexed by tests, one vector per zero-slack orbit.
    p = 1000033
    require(all(p % k for k in range(2, isqrt(p)+1)), "prime")
    pivots = {}
    for row in rows:
        r = {}
        for coeff,terms in zip((9,24,64,0,0,3,-8,-45,1024),row[2:],strict=True):
            shift = 0 if abs(coeff) in (9,24,64) else 2701 if abs(coeff) in (3,8) else 2789
            if coeff:
                for k,v in terms:
                    i = k + shift
                    r[i] = (r.get(i,0) + coeff*v) % p
        while r:
            i = max(r)
            if r[i] == 0:
                del r[i]
            elif i in pivots:
                a = r[i]
                for j,v in pivots[i].items():
                    r[j] = (r.get(j,0)-a*v) % p
            else:
                inv = pow(r[i],p-2,p)
                pivots[i] = {j:v*inv % p for j,v in r.items() if v}
                break
    require(len(pivots)==360, "independent rank")
    print("PASS row rank",len(pivots),"modulo",p)


def run(name, low, high, variable=False):
    item = json.loads((HERE / (name + ".json")).read_text())
    if name == "sharp":
        d = item['D']
        sparse = dict(item['nz'])
        require(len(sparse)==len(item['nz']) and all(type(k) is int and
                0<=k<5503 for k in sparse), "sparse keys")
        w = [sparse.get(k,0) for k in range(5503)]
    else:
        d = 100000000
        w = item
    require(len(w)==(12065 if variable else 5503) and type(d) is int and d>0
            and all(type(x) is int for x in w), "input")
    for j,z in enumerate([Q(0),Q(61,500)] if variable else [Q(0)]):
        for i,e in enumerate([low,high]):
            offset = 2701*(2*j+i)
            f = w[offset:offset+2701]
            if variable:
                c = w[10804+536*i:11340+536*i]
                h = w[11876+88*j:11964+88*j]
                r = w[-13:]
                b = TARGET - Q(9,4)*e*z
            else:
                c,h,r = [0]*536,w[-88:],w[-101:-88]
                b = TARGET - Q(295,1000)*e
            require(min(f[:2576]+c+r)>=0, "negative weight")
            errors = []
            zeros = []
            for row in inventory():
                a,g,l,k,u,v,y,o,t = project((f,c,h,r),row)
                R = a*P**2+g*P+l+(1-z)*P**2*k-u+v*(P-e*P**2)-y+t-b*P**4*o
                value = b - (d*row[1]/P**4 + R)/(d*row[0])
                if name != "sharp":
                    value -= (1+max(r)*P**4/d)/10**9
                require(value >= 0, "negative margin")
                if value:
                    errors.append(value)
                else:
                    zeros.append(row)
            require(len(zeros)==(361 if e==0 else 0), "wrong zero set")
            if zeros:
                rank(zeros)
            print(name, e, z, "minimum positive x 10^12", min(errors)*10**12//1)


if __name__ == '__main__':
    run("sharp",Q(0),Q(5,1000))
    run("tail",Q(5,1000),Q(18,100))
    run("thirds1",Q(95,1000),Q(24,100),True)
    run("thirds2",Q(24,100),Q(445,1000),True)
