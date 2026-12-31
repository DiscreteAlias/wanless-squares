"""Damaged copies must fail in all three implementations. Standard library only."""
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import interpolate
import expand
import newton


def damage(key, defect, folder):
    changed = 0
    for file in sorted(ROOT.glob(key+"-*.json")):
        kept = []
        for x, pairs in json.loads(file.read_bytes()):
            if ((defect == "first" and Q(x) == Q(2, 3)) or
                    (defect == "endpoint" and Q(x) == Q(689, 1000))):
                changed += 1
                continue
            if defect == "sign" and not changed:
                next(v for v in pairs if v[0] < 426)[1] *= -1
                changed += 1
            if defect in ("omit", "double"):
                term = next((v for v in pairs if v[0] == 1088), None)
                if term is None:
                    kept.append([x, pairs])
                    continue
                if defect == "omit":
                    pairs.remove(term)
                else:
                    term[1] *= 2
                changed += 1
            if defect == "zero" and not changed:
                pairs.clear()
                changed += 1
            if defect == "duplicate" and not changed:
                pairs.append(pairs[0])
                changed += 1
            if defect == "repeated knot" and not changed:
                kept.append([x, pairs])
                changed += 1
            kept.append([x, pairs])
        (folder/file.name).write_text(json.dumps(kept), encoding="ascii")
    if not changed:
        raise AssertionError("Ineffective mutation")


def main():
    tables = expand.columns()
    ids = expand.classify()
    bits = [Counter(ids[m] for m in range(65536) if m & mask == mask) for mask in (1, 17)]
    groups, inverse = interpolate.frequencies(), interpolate.interpolation()
    audit = (*newton.observations(), newton.inverse())
    tests = [("top", "first"), ("center", "endpoint"), ("middle", "zero"),
             ("broad", "sign"), ("move", "omit"), ("move", "double"),
             ("tail", "duplicate"), ("above", "repeated knot")]
    for key, defect in tests:
        with TemporaryDirectory() as work:
            folder = Path(work)
            damage(key, defect, folder)
            expand.ROOT = interpolate.HERE = folder
            try:
                expand.check_box(key, *tables, bits)
            except ValueError as error:
                reason = error.args[0]
                if defect in ("first", "endpoint"):
                    if reason != "domain":
                        raise
                elif defect in ("sign", "duplicate", "repeated knot"):
                    if reason != {"sign": "multiplier", "duplicate": "index",
                                  "repeated knot": "order"}[defect]:
                        raise
                elif not isinstance(reason, tuple) or reason[0] != key:
                    raise
            else:
                raise AssertionError(("expansion accepted", key, defect))
            try:
                args = interpolate.CASES[key]
                interpolate.replay(key, args, groups, inverse)
            except ArithmeticError as error:
                if str(error) != "invalid certificate":
                    raise
            else:
                raise AssertionError(("interpolation accepted", key, defect))
            try:
                newton.verify(key, *audit, folder=folder)
            except AssertionError:
                pass
            else:
                raise AssertionError(("finite differences accepted", key, defect))
            print("All three rejected", key, defect, flush=True)
    print(3*len(tests), "negative controls passed")


if __name__ == "__main__":
    main()
