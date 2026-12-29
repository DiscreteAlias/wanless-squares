"""Second verification of point.json by five-bit row families."""
from collections import Counter
from fractions import Fraction as Q
from json import loads
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'five-sevenths'))
from rowlaw import inventory, project, require, row_families


def verify():
    data = loads(Path(__file__).with_name('point.json').read_text())
    w, D = data['weights'], data['divisor']
    require(type(D) is int and D > 0 and len(w) == 2803, 'format')
    require(all(type(t) is int for t in w), 'integer weights')
    f, r, e, g = w[:2701], w[2701:2714], w[2714:2802], w[2802]
    require(min(f[:2576]) >= 0 and min(r) >= 0 and g > 0, 'sign')

    # In the first three columns the row words are 111, 111, 101,
    # 110 (low bit first). In the last two columns expand the entire
    # product of differences. The representations need no orbit indices.
    events = Counter()
    for x, sx in ((13,1), (6,-1)):
        for y, sy in ((13,1), (6,-1)):
            row = tuple(sorted(v + ((x>>i)&1)*8 + ((y>>i)&1)*16
                               for i,v in enumerate((7,7,5,6))))
            events[row] += sx*sy
    require(sum(abs(v) for v in events.values()) == 4, 'four labels')

    N = Q(11,8)
    B = Q(1043876333629, 10**12)
    threshold = B - Q(1,10**9)
    slack = []
    extra = []
    for (images,size),record in zip(row_families(),inventory(),strict=True):
        require(size == record[0], 'mass mismatch')
        mult = sum(v for key,v in events.items() if key in images)
        if mult:
            extra.append((size,mult))
        a,b,c,ko,kh,eo,eh,ro,rh = project((f,[0]*536,e,r),record)
        score = D*N**4*record[1]
        cost = a/N**2 + b/N + c + Q(54766,75625)*eo - eh + rh - B*ro/N**4 + g*mult
        margin = D*threshold - max(r)/(10**9*N**4) - (score+cost)/size
        require(margin > 0, 'nonpositive margin')
        slack.append(margin/D)
    require(len(slack) == 1053 and sorted(v for _,v in extra) == [-2,1,1], 'inventory')
    print('PASS row projection of 1053 orbits, column event sizes and counts', sorted(extra))
    print('PASS exact corrected minimum', min(slack), 'floor times 10^12', int(10**12*min(slack)))


if __name__ == '__main__':
    verify()
