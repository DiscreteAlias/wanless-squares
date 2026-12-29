"""Orbit sums for the V19 4 by 5 law. No import from its certificate package."""
from itertools import combinations_with_replacement, permutations
from functools import lru_cache
from array import array
from collections import Counter

marks=(1,2,4,8)
def action(order):
    return [sum((1<<i) for i,m in enumerate(order) if c&m) for c in range(16)]
maps=[action(order) for order in permutations(marks)]
def canon(t):
    return min(tuple(sorted(a[j] for j in t)) for a in maps)
@lru_cache(None)
def patterns(n):
    return [t for t in combinations_with_replacement(range(16),n) if t==canon(t)]
def flat(t):
    return sum(x<<(4*j) for j,x in enumerate(t))
def labels():
    ix={t:i for i,t in enumerate(patterns(5))}
    out=array('H',[0])*(1<<20)
    for t in combinations_with_replacement(range(16),5):
        i=ix[canon(t)]
        for a,b,c,d,e in permutations(t):
            out[a|(b<<4)|(c<<8)|(d<<12)|(e<<16)]=i
    return out
def build():
    ids=labels()
    def event(bits,mask,need=0):
        """Sum over labels with given old bits, and extra bits required to be one."""
        assert bits & ~mask == 0 and need & mask == 0
        free=((1<<20)-1)^(mask|need)
        fixed=bits|need
        c=Counter()
        s=free
        while True:
            c[ids[fixed|s]]+=1
            if not s:break
            s=(s-1)&free
        return c
    def degree(b,m,r,t=0):
        if t:
            joint=event(b,m,r|t)
            minus=Counter()
            minus.subtract(event(b,m,r));minus.subtract(event(b,m,t))
            return joint,minus,event(b,m)
        minus=Counter();minus.subtract(event(b,m,r))
        return minus,event(b,m),{}
    one=event(0,0)
    sq=event(0,0,0x33)
    A=[];P=[];W=[];K=[];B=[];J=[];R=[];C=[]
    for pat in patterns(4):
        tr=tuple(sum((1<<j) for j,col in enumerate(pat) if col&row) for row in marks)
        mate=canon(tr)
        if pat<mate:
            r=event(flat(pat),0xffff)
            r.subtract(event(flat(mate),0xffff))
            P.append((r,{},{}))
    for k in (4,3):
        for pat in patterns(k):
            aut=[g for g in maps if sorted(g[x] for x in pat)==list(pat)]
            for marking in combinations_with_replacement(marks,5-k):
                if any(tuple(sorted(g[x] for x in marking))<marking for g in aut):
                    continue
                A.append(degree(flat(pat),(1<<(4*k))-1,
                                *(a<<(4*(k+i)) for i,a in enumerate(marking))))
    for pat in patterns(5):
        if pat[-1]>=8:continue
        for i,v in enumerate(pat):
            if i and v==pat[i-1]:continue
            A.append(degree(flat(pat),0x77777,8<<(4*i)))
    swap=action((1,4,2,8))
    for fst in range(8):
        for rest in combinations_with_replacement(range(8),3):
            pat=(fst,)+rest
            if (swap[fst],*sorted(swap[x] for x in rest))<pat:continue
            b=flat(pat)
            A.append(degree(b,0x7777,8,1<<16))
            W.append(event(b,0x7777))
            K.append(event(b,0x7777,0x90008))
    J.append(one);B.append(event(0,0,1))
    for pat in patterns(4):
        if pat[-1]>=8:continue
        J.append(event(flat(pat),0x7777))
        B.append(event(flat(pat),0x7777,0x80000))
    for pat in patterns(3):
        if pat[-1]>=4:continue
        C.append(event(flat(pat),0x333))
        R.append(event(flat(pat),0x333,0xcc000))
    assert len(one)==1053 and sum(one.values())==2**20
    assert sum(sq.values())==2**16
    assert tuple(map(len,(A,P,W,K,B,J,R,C)))==(2576,125,536,536,88,88,13,13)
    return one,sq,A+P,W,K,B,J,R,C

def dot(w,rows):
    assert len(w)==len(rows)
    ans=[0]*1053
    for weight,row in zip(w,rows):
        for i,val in row.items():
            ans[i]+=weight*val
    return ans
def assemble(data,fixed,cap,fresh,rect):
    one,sq,U,W,K,B,J,R,C=data
    un=[one[i] for i in range(1053)]
    qu=[sq[i] for i in range(1053)]
    deg=[dot(fixed,r) for r in zip(*U)]
    return [un,qu]+deg+[dot(cap,W),dot(cap,K),dot(fresh,B),dot(fresh,J),dot(rect,R),dot(rect,C)]
if __name__=='__main__':
    one,sq,AP,W,K,B,J,R,C=build()
    print(len(one),sum(one.values()),len(AP),len(W),len(B),len(R))
