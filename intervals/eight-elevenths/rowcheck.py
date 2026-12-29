"""Row-word replay. Recover degree-eight coefficients from nine values."""
from fractions import Fraction as Q
from json import loads
from math import comb
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'five-sevenths'))
from rowlaw import inventory, project, require

D = 1_000_000_000
H = Q(33558,14641)


def vector(name, size):
    w = loads((HERE / (name + '.json')).read_text())
    require(type(w) is list and all(type(v) is int for v in w), "input")
    require(len(w) == size, "size")
    return w


def slack(n, e, z, b, max_weight, row, weights):
    a,c,d,ko,kh,eo,eh,ro,rh = weights
    cost = (a + (1-z)*ko)/n**2 + c/n + d - kh
    cost += (n-e)*eo/n**2 - eh + rh - b*ro/n**4
    gap = b - (D*n**4*row[1]+cost)/(D*row[0])
    return gap - (1 + max_weight/(D*n**4))/10**9


def corners(name, left, right, rate):
    wide = rate is None
    dense = name == 'dense'
    w = vector(name, 12065 if wide else 6039 if dense else 5503)
    parent = wide or dense
    n = Q(30 if parent else 19,11)
    count = 0
    for j,z in enumerate([Q(0),Q(3,25)] if wide else [Q(3,125) if dense else Q(0)]):
        for i,e in enumerate([Q(left),Q(right)]):
            start = 2701*(2*j+i)
            f = w[start:start+2701]
            if wide:
                k = w[10804+536*i:11340+536*i]
                edge, rect = w[11876+88*j:11964+88*j], w[-13:]
                b = H - Q(9,4)*z*e
            else:
                k = w[5402:5938] if dense else [0]*536
                rect, edge = w[-101:-88], w[-88:]
                b = H - int(not dense) - e*Q(rate)
            require(min(f[:2576]+k+rect) >= 0, "sign")
            margins = [slack(n,e,z,b,max(rect),row,project((f,k,edge,rect),row))
                       for row in inventory()]
            require(len(margins) == 1053 and min(margins)>0, (name,i,j))
            print(name, e, z, "minimum x 10^12", min(margins)*10**12//1)
            count += len(margins)
    return count


def interpolate():
    matrix = []
    for i in range(9):
        x = Q(i,8)
        matrix.append([comb(8,j)*x**j*(1-x)**(8-j) for j in range(9)]
                      + [int(i==j) for j in range(9)])
    for i in range(9):
        pivot = matrix[i][i]
        matrix[i] = [a/pivot for a in matrix[i]]
        for j,line in enumerate(matrix):
            if i != j:
                matrix[j] = [a-line[i]*b for a,b in zip(line,matrix[i],strict=True)]
    return [line[9:] for line in matrix]


def deep():
    w = vector('deep',3338)
    f, k, rect, edge = w[:2701], w[2701:-101], w[-101:-88], w[-88:]
    require(min(f[:2576]+k+rect)>=0,"sign")
    inverse = interpolate()
    margins = []
    for row in inventory():
        weights = project((f,k,edge,rect),row)
        values = []
        for i in range(9):
            y = Q(3,8)+Q(i,1600)
            n = 2+y
            b = Q(2093,1024)-Q(11,2500)+Q(3,2)*(y-Q(3,8))
            values.append(n**4 * slack(n,0,Q(37,1000),b,max(rect),row,weights))
        margins.extend(sum(u*v for u,v in zip(line,values,strict=True)) for line in inverse)
    require(len(margins) == 9477 and min(margins)>0, 'deep positivity')
    print('deep minimum x 10^12',min(margins)*10**12//1)


if __name__ == "__main__":
    total = sum(corners(*args) for args in [
        ('large','.02','.11',None), ('larger','.11','.26',None),
        ('dense','0','.02','.042'), ('bottom','.0015','.002','.0041'),
        ('medium','.002','.006','.0122'), ('upper','.006','.046','.1')])
    require(total == 16848, "coverage")
    deep()
