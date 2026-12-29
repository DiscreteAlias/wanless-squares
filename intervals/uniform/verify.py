"""Exact homogeneous expansion of the orbit inequalities, Python 3.11+."""
from pathlib import Path
from math import comb,lcm
from fractions import Fraction as Q
import json
import law
if not __debug__:raise RuntimeError("Remove -O")
ERR=Q(1,10**9)
Z=Q(3,7),Q(197,400)
X=Q(9,13),Q(7,10)
R=Q(3,7),Q('.4472')
domains={**{(s,key):X if s else Z for s in (False,True) for key in ('high','low')},
         **{(False,k):Z for k in ('coarse','fine')},
         **{(True,k):X for k in ('res','sub','tiny')},
         **{(False,k):R for k in ('reg','dense','crop','narrow')}}
def times(poly,*factors):
    for l,r in factors:
        poly=[l*x+r*y for x,y in zip(poly+[0],[0]+poly)]
    return poly
def expand(*factors):
    return times([Q(1)],*factors,*([(1,1)]*(8-len(factors))))
def factor(c,r):return [c*t for t in r]
def sub(a,b):return [i-j for i,j in zip(a,b,strict=True)]
def spec(key):
    table={
        'high':(2,'.02 .33','0 .125',0,'2.25',0),
        'low':(2,'0 .02','.024','.042',0,0),
        'reg':(2,'0','.022',0,0,0),
        'coarse':(1,'.005 .046','', '.1',0,0),
        'fine':(1,'.001 .005','', '.011',0,0),
        'res':(1,'.0007 .046','', '.1',0,0),
        'sub':(1,'.00055 .0007','', '.00145',0,0),
        'tiny':(1,'0 .00055','',0,0,0),
        'dense':(2,'0','.022',0,0,'.0011'),
        'crop':(1,'.0045 .022','', '.05',0,'.0011'),
        'narrow':(1,'.0025 .022','', '.05',0,'.00042')}
    q,es,zs,k,h,c=table[key]
    return q,list(map(Q,es.split())),list(map(Q,zs.split())),Q(k),Q(h),Q(c)
def read(x,key):
    assert type(x)==list and all(type(i)==int for i in x)
    it=iter(x)
    def block(n):return [next(it) for _ in range(n)]
    q,es,zs,*_=spec(key)
    u=[block(2701) for z in zs or [0] for e in es]
    if key=='high':
        a=[block(536) for e in es]
        f=[block(88) for z in zs]
        r=block(13)
    else:
        a=[block(536) if zs else [0]*536]*len(es)
        r=block(13)
        f=[block(88)]
    assert not list(it)
    assert min(min(row[:2576]) for row in u)>=0 and min(map(min,a))>=0 and min(r)>=0
    return u,a,f,r
def test(data,item):
    key=item['name']
    controls=item['w']
    d=len(controls)-1
    D=item['D']
    assert type(D)==int and D>0 and d>=0
    x=Q(item['lo']),Q(item['hi'])
    big=x[0]>Q(1,2)
    l,h=domains[big,key]
    assert l<=x[0]<x[1]<=h
    q,es,zs,slope,mix,dec=spec(key)
    rows=[read(u,key) for u in controls]
    n=tuple(q+i for i in x)
    def p(k):return expand(*([n]*k))
    total=0
    worst=None
    for j,z in enumerate(zs or [0]):
        for i,e in enumerate(es):
            def bform(*args):
                if key=='tiny':return factor(Q('1.258'),expand(*args))
                val=factor(q-slope*e-mix*z*e-dec,expand(*args))
                terms=[(1,x),(2,tuple(1-a for a in x)),(3,tuple(3*a-2 for a in x))] if big else [
                   (2,x),(3,tuple(1-2*a for a in x))]
                for k,v in terms:
                    val=sub(val,factor(-k,expand(*args,v,v,v,v)))
                return val
            # Assemble N^4 (b - T - R) after multiplication by D and orbit size.
            initial=[factor(D,sub(bform(n,n,n,n),factor(ERR,p(4)))),factor(-D,p(8))]
            varying=[factor(-1,p(4)),factor(-1,p(3)),factor(-1,p(2)),factor(z-1,p(2)),p(4),
                     p(4),sub(factor(e,p(2)),p(3)),factor(-1,p(4)),bform(),factor(-ERR,p(0))]
            expand0=[times(t,*([(1,1)]*d)) for t in initial]
            raw=[]
            for k,(degs,caps,fresh,rect) in enumerate(rows):
                b=law.assemble(data,degs[j*len(es)+i],caps[i],fresh[j],rect)
                if k==0:raw.extend(b[:2])
                raw.extend(b[2:])
                raw.append(factor(max(rect),b[0]))
                expand0.extend([[0]*k+factor(comb(d,k),t)+[0]*(d-k) for t in varying])
            common=lcm(*(t.denominator for col in expand0 for t in col))
            traces=list(zip(*raw,strict=True))
            assert len(traces)==1053
            for k,v in enumerate(zip(*expand0,strict=True)):
                m=comb(8+d,k)*common*D
                co=[(t,int(common*c)) for t,c in enumerate(v) if c]
                for row in traces:
                    a=sum(row[t]*c for t,c in co)
                    assert a>0 and row[0]>0,(key,x,e,z,k)
                    value=a*10**12//(row[0]*m)
                    if worst is None or value<worst:worst=value
                    total+=1
    assert total==(9+d)*len(es)*max(1,len(zs))*1053
    print(key,*x,total,worst,flush=True)
    return (big,key),x,total
def verify():
    data=law.build()
    pieces=json.loads(Path(__file__).with_name('cases.json').read_text())
    covered={k:[] for k in domains}
    n=0
    for item in pieces:
        k,r,c=test(data,item)
        covered[k].append(r)
        n+=c
    for k,(start,end) in domains.items():
        x=start
        for a,b in sorted(covered[k]):
            assert a==x,(k,a,x)
            x=b
        assert x==end,(k,x,end)
    print('PASS',len(pieces),'pieces,',n,'controls')
if __name__=='__main__':verify()
