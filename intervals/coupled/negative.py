"""Negative controls for the two numerical arguments that use line moments."""
import json
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import interpolate
import prove


def damage(case, moment, defect, dest):
    for j, src in enumerate(sorted(ROOT.glob(case+"-*.json"))):
        grid = json.loads(src.read_bytes())
        if defect == "endpoint" and j == 0:
            grid = grid[1:]
        if defect == "negative" and j == 0:
            weight = next(pair for pair in grid[0][1] if pair[0] < 852)
            weight[1] *= -1
        if defect in ("omit", "double"):
            for _, pairs in grid:
                weight = next(pair for pair in pairs if pair[0] == moment)
                if defect == "omit":
                    pairs.remove(weight)
                else:
                    weight[1] *= 2
        (dest/src.name).write_text(json.dumps(grid), encoding="ascii")


def main():
    tables = prove.columns()
    ids = prove.classify()
    bits = [Counter(ids[m] for m in range(65536) if m & mask == mask) for mask in (1, 17)]
    groups = interpolate.frequencies()
    matrix = interpolate.interpolation()
    rejected = 0
    for case, index in (("move", 1088), ("lower", 986)):
        args = (interpolate.CASES | interpolate.CHILD)[case]
        for defect in ("endpoint", "negative", "omit", "double"):
            with TemporaryDirectory() as folder:
                damage(case, index, defect, Path(folder))
                # Only redirect the witnesses. The event definitions are unchanged.
                prove.ROOT = interpolate.HERE = Path(folder)
                try:
                    prove.check_box(case, *tables, bits)
                except ValueError as exc:
                    reason = exc.args[0]
                    if defect == "endpoint" and reason not in ("range", "child interval"):
                        raise
                    if defect == "negative" and reason != "multiplier":
                        raise
                    if defect in ("omit", "double") and not isinstance(reason, tuple):
                        raise
                    rejected += 1
                else:
                    raise AssertionError(("expansion accepted", case, defect))
                try:
                    interpolate.replay(case, args, groups, matrix)
                except ArithmeticError as exc:
                    if str(exc) != "invalid certificate":
                        raise
                    rejected += 1
                else:
                    raise AssertionError(("interpolation accepted", case, defect))
                print(case, defect, "rejected by both checks", flush=True)
    if rejected != 16:
        raise AssertionError(rejected)
    print("All 16 negative controls passed.")


if __name__ == "__main__":
    main()
