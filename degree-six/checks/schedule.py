"""Cross-check the Lean schedule with a capacity enumeration.
This is supplementary. No Python data is imported by the proof."""
from pathlib import Path
from contextlib import redirect_stdout
from functools import lru_cache
from itertools import combinations
import ast, io, re, runpy

if not __debug__:
    raise SystemExit("Enable assertions.")
root=Path(__file__).resolve().parents[1]

def profiles(slots, choices):
    """Every multiset of choices of weight a*t, with specified sum."""
    if slots == 0:
        yield ()
    for i, (t,a) in enumerate(choices):
        if a*t <= slots:
            for rest in profiles(slots-a*t, choices[i:]):
                yield ((t,a),) + rest

def consume(r, t, a):
    """Place t rows with identical overlap on any a of the six columns."""
    for ix in combinations([j for j in range(6) if r[j]>=t], a):
        yield tuple(sorted(x-t*(j in ix) for j,x in enumerate(r)))

@lru_cache(None)
def possible(r, profile):
    if not profile:
        return not any(r)
    t,a = profile[0]
    return any(possible(s,profile[1:]) for s in set(consume(r,t,a)))

@lru_cache(None)
def remaining_cost(r):
    """Relax each other small class into single rows, forbidding new twins of the focal row."""
    if not any(r):
        return 0
    return min(q(a)+remaining_cost(s)
               for a in range(1,6) for s in set(consume(r,1,a)))

def selections(space, candidates):
    """Large contacts use disjoint subsets. Repetitions are permitted."""
    yield ()
    for i,q in enumerate(candidates):
        if q[1] <= space:
            for rest in selections(space-q[1],candidates[i:]):
                yield (q,)+rest

def rate(t,s,a):
    if t>2:
        return 0
    if s==3 and a==5:
        return 12
    if s==4 and a==5:
        return 20 if t==2 else 27
    if s==4 and a==4:
        return 8
    if s==5:
        return {2:8,3:28,4:56}.get(a,0)
    return 0

def q(a):
    return a*(6-a)

def recipients():
    # Each unlabelled external class uses t copies of every one of a columns.
    # Enumerate multisets and keep those that can saturate the six columns.
    for s in (3,4,5):
        options=[(t,a) for t in range(1,7-s) for a in range(1,5 if s==5 else 6)]
        vals=[]
        for p in profiles(6*(6-s),options):
            if possible((6-s,)*6,p):
                net=sum(t*(6*q(a)+rate(t,s,a)) for t,a in p)
                assert net>=160, (p,s,net)
                vals.append(net)
        print(f"Recipient size {s}, local profiles {len(vals)}, minimum per row {min(vals)}")
        assert len(vals)=={3:1675,4:160,5:9}[s]

def donors():
    # Include even selections that have no extension to a whole matrix.
    # Every large class is distinct and its contact occupies a disjoint set.
    for t in (1,2):
        options=[(s,a) for s in range(3,7-t) for a in range(1,5 if s==5 else 6) if s<=5]
        vals=[]
        for sel in selections(6,options):
            r=[6-s-t for s,a in sel for _ in range(a)]
            r.extend([6-t]*(6-len(r)))
            before=sum(s*q(a) for s,a in sel)+remaining_cost(tuple(sorted(r)))
            net=6*before-sum(s*rate(t,s,a) for s,a in sel)
            assert net>=160, (sel,t,net)
            vals.append(net)
        print(f"Donor size {t}, selections {len(vals)}, minimum retained {min(vals)}")
        assert min(vals)==160

def masks(rows):
    return [sum(1<<k for k in row) for row in rows]

def examples():
    # Regenerate the exact bit patterns used in Witnesses.lean.
    with redirect_stdout(io.StringIO()):
        g=runpy.run_path(str(root/'checks'/'global.py'))
    rem=g['join'](g['residual'](7,True),g['augment'](g['residual'](6,False)))
    before=g['augment'](rem)
    after=next(B for u,v,B in g['repaired'](rem) if (u,v)==(8,8))
    assert g['count'](before)-g['count'](after)==224
    text=(root/'Witnesses.lean').read_text(encoding="utf8")
    tests={'before':before,'after':after,'four':g['sharp'](2,4),'five':g['sharp'](2,5)}
    for name,rows in tests.items():
        raw=re.search(r'def '+name+r' := masks (\[[0-9,\s]+\])',text).group(1)
        assert ast.literal_eval(raw)==masks(rows)
        print(f"{name}, order {len(rows)}, squares {g['count'](rows)}, cost {g['cost'](rows)}")
    for copies in (4,5):
        for h in range(2,9):
            rows=[frozenset(row) for row in g['sharp'](h,copies)]
            for row in rows:
                t=rows.count(row)
                net=0
                for other in rows:
                    s=rows.count(other)
                    a=len(row&other)
                    net+=6*q(a)+rate(s,t,a)-rate(t,s,a)
                assert net==160
    print("All rows balanced exactly on 14 sharp cycle examples.")
if __name__=="__main__":
    recipients()
    donors()
    examples()
