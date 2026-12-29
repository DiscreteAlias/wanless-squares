"""Independent row-word replay. Interpolate each functional at rational nodes."""
from fractions import Fraction as F
from functools import cache
import gzip
import json
from math import comb,lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'three-eighths'))
from checkrows import events, inventory, project, require

# (side increment, e endpoints, kernel deficit endpoints).
# "u" is the diagonal where the kernel deficit equals the edge deficit.
TESTS = {
    'aY': (1,'117/20000 7/1000',''),
    'bY': (1,'7/1000 3/250',''),
    'cY': (1,'3/250 3/50',''),
    'lowY': (2,'0 3/100','3/100'),
    'high1Y': (2,'3/100 17/200','0 1/10'),
    'high2Y': (2,'17/200 33/100','0 1/10'),
    'aX': (1,'3/2000 1/500',''),
    'bX': (1,'1/500 3/500',''),
    'cX': (1,'3/500 23/500',''),
    'lowX': (2,'0 1/50','3/125'),
    'high1X': (2,'1/50 11/100','0 3/25'),
    'high2X': (2,'11/100 13/50','0 3/25'),
    'deep': (2,'0','37/1000'),
    'bridge': (2,'9/500 1/8','u'),
}


def domain(name):
    if name=='bridge':
        return F(1,2),F(2,3)
    if name=='deep':
        return F(3,8),F(203,500)
    if name[-1]=='X':
        return F(5,7),F(8,11)
    return F(3,8),F(2,5)


def lower(y):
    b = 1-2*y
    c = y-b
    return 2*y**4+b**4+c**4+(b-c)**4


def target(name,a,e,z):
    if name=='bridge':
        h = a**4+(1-a)**4+(a-(1-a))**4
        return 2+h-2*e*e*(1+e)
    if name=='deep':
        return 2+lower(a)-F(3,2500)*(1+a)**4
    value = a**4*(1+lower(1/a-1)) if name.endswith('X') else lower(a)
    if name.startswith('high'):
        return 2+value-F(9,4)*e*z
    if name.startswith('low'):
        return 2+value-e*F(42 if name=='lowX' else 63,1000)
    return 1+value-2*e*e-F(8,3)*e**3


def unpack(w,name,i,j,ne,nz):
    require(type(w) is list and all(type(a) is int for a in w),'weight type')
    extra = 0
    if name=='aY':
        extra = w[-2+i]
        w = w[:-2]
    start = (ne*j+i)*2701
    deg = w[start:start+2701]
    m = ne*max(1,nz)*2701
    if nz==2:
        require(len(w)==12065,'cap corners')
        cap = w[m+536*i:m+536*(i+1)]
        edges = w[m+1072+88*j:m+1160+88*j]
        rect = w[-13:]
    else:
        require(len(w)==m+536*nz+101,'simple corners')
        cap = w[m:-101] if nz else [0]*536
        edges,rect = w[-88:],w[-101:-88]
    require(min(deg[:2576]+cap+rect+[extra])>=0,'inadmissible weight')
    return (deg,cap,edges,rect),extra


@cache
def inverse(n):
    A = []
    for i in range(n+1):
        x = F(i,n)
        A.append([comb(n,k)*x**k*(1-x)**(n-k) for k in range(n+1)]
                 +[int(k==i) for k in range(n+1)])
    for k in range(n+1):
        pivot = A[k][k]
        A[k] = [x/pivot for x in A[k]]
        for i,row in enumerate(A):
            if i!=k:
                A[i] = [a-row[k]*b for a,b in zip(row,A[k],strict=True)]
    return [row[n+1:] for row in A]


def coefficients(name,a,b,e,z,D,groups):
    # The samples specify the cleared mean, before dividing by D and orbit size.
    degree = len(groups)-1
    n = 8+degree
    pts = []
    for i in range(n+1):
        t = F(i,n)
        x = a+(b-a)*t
        N = TESTS[name][0]+x
        B = target(name,x,e,z)
        C = [1/N**2,1/N,1,(1-z)/N**2,-1,(N-e)/N**2,-1,-B/N**4,1,1]
        base = [D*N**4*(B-F(1,10**9)),-D*N**8]
        for j,(group,_) in enumerate(groups):
            w = comb(degree,j)*t**j*(1-t)**(degree-j)
            base[0] -= w*max(group[3])/10**9
            base.extend(-w*N**4*value for value in C)
        pts.append(base)
    for row in inverse(n):
        terms = [sum(u*v for u,v in zip(row,col,strict=True)) for col in zip(*pts,strict=True)]
        den = lcm(*(v.denominator for v in terms))
        yield [(i,int(den*v)) for i,v in enumerate(terms) if v],den*D


def evaluate(name,item,extra):
    W,D = item['w'],item['D']
    require(item['name']==name and type(D) is int and D>0,'identity')
    require(type(W) is list and 1<=len(W)<=10,'controls')
    a,b = F(item['lo']),F(item['hi'])
    require(domain(name)[0]<=a<b<=domain(name)[1],'range')
    _,e_values,z_values = TESTS[name]
    es = list(map(F,e_values.split()))
    zs = list(map(F,z_values.split())) if z_values!='u' else [None]
    count,minimum = 0,None
    for i,e in enumerate(es):
        for j,red in enumerate(zs or [0]):
            z = e if red is None else red
            groups = [unpack(w,name,i,j,len(es),len(zs)) for w in W]
            funcs = list(coefficients(name,a,b,e,z,D,groups))
            for orbit,(line,h) in enumerate(zip(inventory(),extra,strict=True)):
                values = list(line[:2])
                for group,multiplier in groups:
                    values.extend(project(group,line))
                    values.append(multiplier*h)
                for k,(co,den) in enumerate(funcs):
                    v = sum(c*values[idx] for idx,c in co)
                    require(v>0,(name,a,b,e,z,k,orbit,v))
                    floor = v*10**12//(line[0]*den)
                    minimum = floor if minimum is None else min(minimum,floor)
                    count += 1
    require(count==1053*(8+len(W))*len(es)*max(1,len(zs)),'count')
    print(name,a,b,count,minimum,flush=True)
    return a,b,count


def main():
    extra = events()
    names = sorted(set(sys.argv[1:])) if sys.argv[1:] else sorted(TESTS)
    nfiles = total = 0
    for name in names:
        expected,end = domain(name)
        for f in sorted((HERE/'weights').glob(name+'-*.json.gz')):
            with gzip.open(f,'rt') as handle:
                item = json.load(handle)
            a,b,count = evaluate(name,item,extra)
            require(a==expected,('interval boundary',name,a,expected))
            expected = b
            total += count
            nfiles += 1
        require(expected==end,('terminal endpoint',name,expected))
    print('PASS',len(names),'comparisons',nfiles,'pieces',total,'coefficients')


if __name__=='__main__':
    main()
