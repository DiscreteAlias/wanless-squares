"""Replay the five terminal tests at x=7/10 with exact rational arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
import json
import law

if not __debug__:
    raise SystemExit("Remove -O to enable the integrity checks.")

D = 10**12
src = Path(__file__).resolve().parent / 'witnesses'
# name, N, e_min, e_max, z_min, z_max, intercept, e slope, ze slope
table = [
    ('high','2.7','.02','.33','0','.125','2.2566','0','2.25'),
    ('low', '2.7','0','.02','.024','.024','2.2566','.042','0'),
    ('res', '1.7','.0007','.046','0','0','1.2566','.1','0'),
    ('sub', '1.7','.00055','.0007','0','0','1.2566','.00145','0'),
    ('tiny','1.7','0','.00055','0','0','1.258','0','0'),
]

def split(name):
    raw = json.loads((src / (name + '.json')).read_text())
    assert type(raw) == list and all(type(v) == int for v in raw)
    stream = iter(raw)
    def group(size, n=1):
        return [[next(stream) for k in range(size)] for j in range(n)]
    if name == 'high':
        rows = group(2701,4)
        caps = group(536,2)
        edge = group(88,2)
        rect, = group(13)
    else:
        rows = group(2701,2)
        caps = (group(536) if name=='low' else [[0]*536]) * 2
        rect, = group(13)
        edge = group(88)
    assert not list(stream)
    assert min(x for row in rows for x in row[:2576]) >= 0
    assert min(map(min,caps)) >= 0 and min(rect) >= 0
    return rows,caps,edge,rect

def verify(data,name,*args):
    n,a,b,c,d,t,k,h = map(Q,args)
    p=1/n
    rows,caps,edge,rect = split(name)
    zs = (c,d) if c!=d else (c,)
    gap = None
    count = 0
    for j,z in enumerate(zs):
        for i,e in enumerate((a,b)):
            target = t-k*e-h*z*e
            block = law.assemble(data,rows[2*j+i],caps[i],edge[j],rect)
            for m,s,u,v,w,co,ch,eh,eo,rh,ro in zip(*block, strict=True):
                assert m>0
                degree=u+p*v+p*p*w
                cap=(1-z)*p*p*co-ch
                fresh=(p-e*p*p)*eo-eh
                rectangle=rh-target*p**4*ro
                slack=target-(n**4*s+(degree+cap+fresh+rectangle)/D)/m
                assert slack > 0
                gap=slack if gap is None else min(gap,slack)
                count+=1
    assert count==1053*2*len(zs)
    # The 13 rectangle events use disjoint exact 2 x 3 patterns.
    margin=gap/(1+max(rect)*p**4/D)
    assert margin > Q(1,10**9)
    print(name, count, 'strict orbit tests, floor(10^12 * score gap)', int(margin*D))

if __name__=='__main__':
    data=law.build()
    for case in table:
        verify(data,*case)
