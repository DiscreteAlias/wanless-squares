"""Enumerate labeled arrays directly and check the normalized equality system."""
from pathlib import Path
import numpy as np
from math import lcm
from itertools import permutations,combinations_with_replacement as ms,product
from collections import Counter
from fractions import Fraction as F
import json
if not __debug__:
    raise RuntimeError('Run with assertions enabled')
p=Path(__file__).resolve().parents[1]
t=p/'three-eighths'
def read(f):return json.loads(f.read_text())
def bits(word):return [(word>>i)&1 for i in range(4)]
def normal(chars,p):
    return tuple(sorted(sum(1<<p[j] for j,d in enumerate(bits(c)) if d) for c in chars))
def patterns(k):
    x = np.array(list(ms(range(16),k)))
    maps = np.array([[normal((i,),p)[0] for i in range(16)] for p in permutations(range(4))])
    rank = 16**np.arange(k-1,-1,-1)
    vals = x@rank
    best = np.minimum.reduce([np.sort(m[x],axis=1)@rank for m in maps])
    index=np.zeros(16**k,dtype=np.int32)
    reps, idx = np.unique(best,return_inverse=True)
    index[vals]=idx
    return list(map(tuple,x[vals==best].tolist())),index
ps={}; ids={}
for k in (3,4,5):ps[k],ids[k]=patterns(k)
alllabs = np.arange(2**20,dtype=np.int32)
order = 16**np.arange(4,-1,-1,dtype=np.int32)
words=(alllabs[:,None]//order)%16
ix=ids[5][np.sort(words,axis=1)@order]
mass=np.bincount(ix).tolist()
squares=np.bincount(ix[(words[:,0]&words[:,1]&3)==3],minlength=1053).tolist()
assert sum(squares)==2**16 and len(mass)==1053 and sum(mass)==2**20
def arr(code,rows=4):
    return tuple(tuple(bits(c)[i] for c in code) for i in range(rows))
def code(a):
    return tuple(sum(b<<j for j,b in enumerate(x)) for x in zip(*a))
def canon(s):
    k=len(s)
    return ps[k][ids[k][sum(m<<4*(k-i-1) for i,m in enumerate(sorted(s)))]]
# Signature of a test entry is dot product of tests in powers 1,p,p^2 with p=1/N.
def event(old,adjoin=()):
    h,k=len(old),len(old[0]) if old else 0
    fixed = {(i,j):v for i,r in enumerate(old) for j,v in enumerate(r)}
    for ij in adjoin:
        assert ij not in fixed
        fixed[ij]=1
    origin=sum(v<<(4*(4-j)+i) for (i,j),v in fixed.items())
    free=[1<<(4*(4-j)+i) for i in range(4) for j in range(5) if (i,j) not in fixed]
    if len(free)>14:
        mask=sum(1<<(4*(4-j)+i) for i,j in fixed)
        return Counter(dict(enumerate(np.bincount(ix[(alllabs&mask)==origin],minlength=1053).tolist())))
    candidates=[origin]
    for f in free:candidates += [x+f for x in candidates]
    return Counter(ix[candidates].tolist())
def neg(*args):
    u=Counter()
    for c in args:u.subtract(c)
    return u
D=[]; W=[]; J=[(Counter(dict(enumerate(mass))),event([],[(3,4)]))]; H=[]
def one(old,i):
    D.append((neg(event(old,[i])),event(old),{}))
def two(old,i,j):
    D.append((event(old,[i,j]),neg(event(old,[i]),event(old,[j])),event(old)))
for k in (4,3):
    for s in ps[k]:
        m=arr(s)
        aut=[p for p in permutations(range(4)) if normal(s,p)==s]
        for mark in ms(range(4),5-k):
            if min(tuple(sorted(p[j] for j in mark)) for p in aut)==mark:
                (two if k==3 else one)(m,*[(j,k+i) for i,j in enumerate(mark)])
for s in ps[5]:
    if s[-1]<8:
        for x in sorted(set(s)):one(arr(s,3),(3,s.index(x)))
for x in range(8):
    for y in ms(range(8),3):
        act = lambda c:(c&1)+2*((c>>2)&1)+4*((c>>1)&1)
        old=(x,)+y
        if (act(x),*sorted(map(act,y)))<old:continue
        m=arr(old,3)
        two(m,(3,0),(0,4))
        W.append((event(m),event(m,[(3,0),(0,4),(3,4)])))
assert len(D)==2576
for s in ps[4]:
    tr=canon(code(tuple(zip(*arr(s)))))
    if s<tr:
        r=event(arr(s))
        r.subtract(event(arr(tr)))
        D.append((r,{},{}))
    if s[-1]<8:
        m=arr(s,3)
        J.append((event(m),event(m,[(3,4)])))
for s in ps[3]:
    if s[-1]<4:
        m=arr(s,2)
        H.append((event(m),event(m,list(product(range(2,4),range(3,5))))))
assert (len(D),len(W),len(J),len(H))==(2701,536,88,13)
ext=Counter()
for i,j in product([6,13],repeat=2):
    ext.update({k:(1 if i==j else -1)*x for k,x in event(arr((7,11,15,i,j))).items()})
assert ext==Counter({1045:1,929:1,1022:-2})
print('Rebuilt',len(mass),'orbits with distinct images and tests',flush=True)
# Enumerate the eight-vertex model by conditioning on the row multiset.
def model():
    m=np.array([[int(i//3==j//3==0 or (i>=3 and j>=3 and (i<5)!=(j<5)) or i==j>=5) for j in range(8)] for i in range(8)])
    assert (m.sum(axis=1)==3).all() and np.trace(np.linalg.matrix_power(m,4))==180
    out=np.zeros(1053,dtype=np.int64)
    for rows in ms(range(8),4):
        words=(2**np.arange(4))@m[list(rows)]
        cs=list(Counter(words.tolist()).items())
        mult=len(set(permutations(rows)))
        for vs in product(cs,repeat=5):
            v,mul=zip(*vs)
            out[ix[sum(z*int(h) for z,h in zip(v,order))]]+=mult*np.prod(mul)
    assert out.sum()==8**9 and np.count_nonzero(out)==361
    z=out//np.array(mass)
    assert np.array_equal(z*np.array(mass),out)
    assert sum(u*v for u,v in zip(z,squares))*1024==45*8**9
    return z
def extra_rank(z):
    I=np.flatnonzero(z)
    pos={int(j):i for i,j in enumerate(I)}
    nz=np.zeros((len(D)+len(J)+len(H),len(I)),dtype=np.int64)
    for j,(a,b,c) in enumerate(D+[(k,h,{}) for h,k in J]+[(k,h,{}) for h,k in H]):
        co=(64,24,9) if j<len(D) else ((8,-3,0) if j<len(D)+len(J) else (1024,-45,0))
        for d,x in zip(co,[a,b,c]):
            for col,v in x.items():
                if col in pos:nz[j,pos[col]]+=v*d
    assert np.abs(nz).max()*int(sum(z))<2**63
    assert (nz@z[I]==0).all()
    # Full rank after appending normalization, reducing 361 by eliminating 360 columns
    p=65537
    assert all(p%j for j in range(2,257))
    M=np.concatenate((nz,[np.array(mass)[I]]))%p
    rank=0
    for c in range(len(I)):
        nzr=np.flatnonzero(M[rank:,c])
        assert len(nzr)
        j=rank+nzr[0]
        M[[rank,j]]=M[[j,rank]]
        h=M[rank,c:]*pow(int(M[rank,c]),-1,p)%p
        Jd=rank+nzr[1:]
        M[Jd,c:]=(M[Jd,c:]-M[Jd,c,None]*h)%p
        rank+=1
    assert rank==361
    print('PASS model satisfies all identities and normalized system has rank 361 mod 65537',flush=True)
def vec(w,rows):
    ans=[0]*1053
    for wi,r in zip(w,rows,strict=True):
        if wi:
            for i,v in r.items():ans[i]+=int(wi)*int(v)
    return ans
def extra():
    return [ext[i] for i in range(1053)]
def combs(f,c,j,h,k):
    out=[]
    for v,fam in [(f,D),(c,W),(j,J),(h,H)]:out.extend([vec(v,rows) for rows in zip(*fam)])
    out.append([k*t for t in extra()])
    return out
def check_sharp(z):
    item=read(t/'sharp.json')
    d=item['D']
    w=[0]*5503
    assert type(d) is int and d>0
    previous=-1
    for j,v in item['nz']:
        assert type(v) is int and type(j) is int and previous<j<5503 and v
        w[j]=v
        previous=j
    h,j=w[-101:-88],w[-88:]
    for k in range(2):
        e=F(k,200)
        bound=F(20,9)-F(59,200)*e
        f=w[2701*k:2701*(k+1)]
        assert min(f[:2576]+h)>=0
        tests=combs(f,[0]*536,j,h,0)
        p=F(3,8)
        co=[d*bound,-d/p**4,-1,-p,-p**2,-p*p,1,-p+e*p*p,1,bound*p**4,-1,-1]
        C=lcm(*(x.denominator for x in co))
        coeff=[int(x*C) for x in co]
        dif=[sum(x*y for x,y in zip(coeff,vals,strict=True)) for vals in zip(mass,squares,*tests,strict=True)]
        assert min(dif)>=0 and [i for i,r in enumerate(dif) if r==0]==([] if k else list(np.flatnonzero(z)))
        print('PASS support',k,'minimum positive',min(F(x,m*C*d) for x,m in zip(dif,mass) if x)*10**12//1,flush=True)
if __name__=='__main__':
    z=model()
    extra_rank(z)
    check_sharp(z)
