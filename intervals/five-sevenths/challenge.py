"""Negative tests for recheck.py. Supply a complete array or a highB JSON object."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from json import loads
from pathlib import Path
from sys import argv
from recheck import check, decode, unique_keys, validate, coverage
from rowlaw import inventory, require
from specs import TESTS


def orientation():
    # With three vertices of mass 1/2 per shore this matrix is subregular.
    # Its two chosen exact 4 by 4 events disagree in a single orientation.
    A = ((1,1,0),(0,0,0),(0,0,0))
    hit = []
    for matrix in (A,tuple(zip(*A))):
        count = Counter()
        for rows in product(range(3),repeat=4):
            for cols in product(range(3),repeat=4):
                first = tuple(tuple(matrix[i][j] for j in cols) for i in rows)
                count[first] += 1
        one,zero = (1,)*4,(0,)*4
        hit.append((count[(one,zero,zero,zero)], count[((1,0,0,0),)*4]))
    require(hit==[(128,2),(2,128)],"orientation counts")
    print("PASS transpose events 128 vs 2 before mixing and 130 vs 130 after mixing")


def reject(reason,fn):
    try:
        fn()
    except ValueError as err:
        require(reason in str(err), ("wrong cause",reason,err))
        return
    raise RuntimeError(("accepted invalid data",reason))


def challenge(item):
    name = item["name"]
    require(name=="highB", "expected highB")
    validate(item)
    w = item["w"][0]
    for i in (0,10804,-13):
        a = w.copy()
        a[i] = -1
        reject("negative multiplier",lambda:decode(a,name,0,0))
    reject("width",lambda:decode(w[:-1],name,0,0))
    reject("divisor",lambda:validate(dict(item,D=0)))
    reject("duplicate JSON",lambda:unique_keys([("name","highB"),("name","highB")]))
    bad = w.copy()
    bad[1] = True
    reject("integers",lambda:validate(dict(item,w=[bad])))
    print("PASS rejected 3 sign errors, truncation, zero divisor, duplicate key and Boolean")

    # The coverage function checks only the domain declarations. Exercise
    # it on synthetic records of the correct names with a missing interior.
    synthetic = [dict(name=n, D=1, w=[[0]], lo=str(t.domain[0]), hi=str(t.domain[1]))
                 for n,t in TESTS.items()]
    coverage(synthetic)
    row = next(t for t in synthetic if t["name"]=="deep")
    synthetic.remove(row)
    synthetic.extend([dict(row,hi=".41"),dict(row,lo=".410000001")])
    reject("coverage",lambda:coverage(synthetic))
    print("PASS rejected 1/1000000000 interior gap")

    # Force failures in the actual orbit inequalities on legal-width files.
    data = inventory()
    reject("nonpositive",lambda:check(data,dict(item,D=2*item["D"])))
    swap = [v[2701:5402]+v[:2701]+v[5402:] for v in item["w"]]
    reject("nonpositive",lambda:check(data,dict(item,w=swap)))
    print("PASS rejected doubled divisor and swapped deficit blocks on highB")


if __name__=="__main__":
    orientation()
    raw = loads(Path(argv[1]).read_text(),object_pairs_hook=unique_keys)
    if isinstance(raw,list):
        raw = next(v for v in raw if v["name"]=="highB")
    challenge(raw)
