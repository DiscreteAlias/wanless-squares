"""Reconstruct the separating law from row-oriented event counts and integer orbit weights."""
from fractions import Fraction as Q
from json import loads
from pathlib import Path
from rowlaw import row_families,rep_table,inventory,require,rows
from collections import Counter

def main():
    w=loads(Path(__file__).with_name('relaxation.json').read_text())
    require(len(w)==1053 and all(type(x) is int and x>0 for x in w),'weights')
    orbit=rep_table(5)
    index={k:i for i,k in enumerate(sorted(set(orbit.values())))}
    stats=[Counter() for _ in range(9)]
    n=t=0
    used=set()
    for (images,size),record in zip(row_families(),inventory(),strict=True):
        require(size==record[0],'orbit size')
        keys={index[orbit[tuple(sorted(rows(r,5)))]] for r in images}
        require(len(keys)==1 and not keys&used,'matching')
        used.update(keys)
        z=w[keys.pop()]
        n+=z*size
        t+=z*record[1]
        for box,events in zip(stats,record[2:],strict=True):
            for i,freq in events:
                box[i]+=z*freq
    require(used==set(range(1053)),'full set')
    a,b,c,ko,kh,eo,eh,ro,rh=stats
    # N = 11/8, mean edge density = (N - 117/20000)/N^2 = 54766/75625.
    for i in range(2701):
        x=64*a[i]+88*b[i]+121*c[i]
        require((x>0 if i<2576 else x==0),('degree or transpose',i))
    for i in range(88):
        require(54766*eo[i]==75625*eh[i],('edge',i))
    for i in range(536):
        require(64*ko[i]>=121*kh[i],('cap',i))
    B=Q(1069,1024)
    score=Q(11,8)**4*Q(t,n)
    cand=[Q(11,8)**4*Q(rh[i],ro[i]) for i in range(13)]
    require(min(cand)>B+Q(1,100000) and score>B+Q(3,100000),'strict separation')
    require(cand[0]!=score,'nonrealizability')
    print('PASS row enumeration of all separating-law events')
    print('floors of global, minimum, empty-old-event times 10^12',*(int(v*10**12) for v in (score,min(cand),cand[0])))
if __name__=='__main__':main()
