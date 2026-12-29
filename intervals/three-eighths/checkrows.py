"""Alternate row enumeration and direct rational tests. No import of bounds.py."""
from collections import Counter
from fractions import Fraction as Q
from json import loads
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'five-sevenths'))
from rowlaw import inventory, project, require, row_families


def events():
    # In the first three columns the four rows have words 7,7,5,6.
    signed = Counter()
    for x, a in ((13,1), (6,-1)):
        for y, b in ((13,1), (6,-1)):
            rows = [r + 8*((x >> i) & 1) + 16*((y >> i) & 1)
                    for i,r in enumerate((7,7,5,6))]
            signed[tuple(sorted(rows))] += a*b
    values = [sum(v for k,v in signed.items() if k in images)
              for images,_ in row_families()]
    require(sorted(v for v in values if v) == [-2,1,1], "column test")
    return values


def check(name, n, approx, deficits, extra):
    w = loads((HERE / (name + '.json')).read_text())
    require(type(w) is list and all(type(v) is int for v in w), "input")
    wide = name in ('first', 'second')
    near = name == 'near'
    size = 12065 if wide else 6039 if name == 'low' else 5503 + 2*near
    require(len(w) == size, "size")
    count = 0
    for j,z in enumerate([Q(0),Q(1,10)] if wide else [Q(3,100) if name == 'low' else Q(0)]):
        for i,e in enumerate(deficits):
            start = 2701*(2*j+i)
            fixed = w[start:start+2701]
            if wide:
                cap = w[10804+536*i:11340+536*i]
                edge, rect = w[11876+88*j:11964+88*j], w[-13:]
                b = approx - Q(9,4)*z*e
            else:
                cap = w[5402:5938] if name == 'low' else [0]*536
                pos = 5938 if name == 'low' else 5402
                rect, edge = w[pos:pos+13], w[pos+13:pos+101]
                slope = dict(low=63,near=15,middle=25,far=130)[name]
                b = approx - e*Q(slope,1000)
            h = w[5503+i] if near else 0
            require(min(fixed[:2576]+cap+rect+[h]) >= 0, "sign")
            D = 100000000
            margins = []
            for row,mult in zip(inventory(),extra,strict=True):
                a,c,d,ko,kh,eo,eh,ro,rh = project((fixed,cap,edge,rect),row)
                r = (a + (1-z)*ko)/n**2 + c/n + d - kh
                r += (n-e)*eo/n**2 - eh + rh - b*ro/n**4 + h*mult
                slack = b - (D*n**4*row[1]+r)/(D*row[0])
                slack -= (1 + max(rect)/(D*n**4))/10**9
                require(slack > 0, (name,i,j))
                margins.append(slack)
            require(len(margins) == 1053, "row count")
            print(name, e, z, "minimum x 10^12", min(margins)*10**12//1)
            count += len(margins)
    return count


if __name__ == "__main__":
    extra = events()
    total = 0
    for name, l, r in [('first',3000,8500), ('second',8500,33200), ('low',0,3000),
                       ('near',585,700), ('middle',700,1200), ('far',1200,6000)]:
        n = Q(19,8) if name in ('first','second','low') else Q(11,8)
        total += check(name,n,n-Q(339,1024),[Q(l,100000),Q(r,100000)],extra)
    require(total == 16848, "coverage")
