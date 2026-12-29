"""Exact 4-by-5 certificates for the (17t,7t) reduction.
Python 3.10 or later, standard library. Run python3 check.py.
"""
import json
from pathlib import Path
from fractions import Fraction as F
from math import comb, lcm
import law
D=10**12
def require(test,msg):
    if not test:raise ValueError(msg)
def decode(key,length):
    v=json.loads(Path(__file__).with_name(key+'.json').read_text())
    require(type(v)==list and len(v)==length and all(type(z)==int for z in v),key)
    return v
def split(v,i):
    n=len(v)
    e=2701 if n==3338 else 5402
    u=v[i*2701:(i+1)*2701]
    c=v[e:-101] or [0]*536
    f=v[-88:]
    r=v[-101:-88]
    require(min(u[:2576]+c+r)>=0,'sign')
    return u,c,f,r
def pv(a,b,m): # (a U + b V)^m (U+V)^(8-m)
    return [sum(comb(m,j)*a**(m-j)*b**j*comb(8-m,i-j) for j in range(min(m,i)+1))
            for i in range(9)]
def calc(data,side,e,b,cap,co):
    a,z=side
    terms=[(D*b,pv(a,z,4)),(-D,pv(a,z,8))]
    vectors=[]
    for j,v in enumerate(co):
        y=law.assemble(data,*v)
        if not j:vectors.extend(y[:2])
        vectors.extend(y[2:])
        def tt(s,k):
            t=[0]*9
            m=len(co)-1
            for i in range(k+1):
                for h in range(8-m-k+1):
                    t[j+i+h]+=comb(m,j)*comb(k,i)*a**(k-i)*z**i*comb(8-m-k,h)
            return s,t
        terms.extend(tt(s,k) for s,k in [(-1,4),(-1,3),(-1,2),(-cap,2),(1,4),(1,4)])
        n2=tt(1,2)[1]
        n3=tt(1,3)[1]
        terms.append((1,[e*b1-b2 for b1,b2 in zip(n2,n3,strict=True)]))
        terms.extend([tt(-1,4),tt(b,0)])
    n=9 if a!=z else 1
    den=lcm(*(F(s*p).denominator for s,t in terms for p in t))*D
    mat=[[int(s*t[k]*(den//D)) for s,t in terms] for k in range(n)]
    ans=min(F(sum(v*q for v,q in zip(row,cols,strict=True)),den*comb(8,k)*cols[0])
            for k,row in enumerate(mat) for cols in zip(*vectors,strict=True))
    require(ans>0,('nonpositive',ans))
    return ans,n*1053
def verify(op,data):
    x=F(3,7);h=F(165,2401);n=0
    for key,length,N,epochs in [
        ('crop',3338, (2+x,)*2,[(0,2+h,F('.987'))]),
        ('coarse',5503,(1+x,)*2,[(s,1+h-s/10,0) for s in map(F,('.005','.046'))]),
        ('fine',5503,(1+x,)*2,[(s,1+h-s*F('.011'),0) for s in map(F,('.001','.005'))]),
        ('bridge',6039, (F(7,3),F('2.34')), [(s,F(55,27)-s*F('.22'),1-s)
                                                   for s in map(F,('.018','.1'))])]:
        keys=['left','middle','right'] if key=='bridge' else [key]
        for i,(e,b,c) in enumerate(epochs):
            controls=[split(decode(k,length),i) for k in keys]
            v,count=op(data,N,e,b,c,controls)
            print(key,i,count,'scaled margin x 10^12 floored',int(v*D),flush=True)
            n+=count
    print('PASS',n,'strict inequalities')
if __name__=='__main__':verify(calc,law.build())
