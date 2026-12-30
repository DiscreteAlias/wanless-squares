"""Regenerate the shortfall-seven groups and the inputs to the last refinements."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
PARTS = 4
EXPECTED = "64c4e29e2afba92d14ee6e9dea3eb7126ad5df02a8136afe6c8c51b7313121b3"


def generate(i):
    with (BUILD / f"seven-replay-rows-{i}").open("wb") as rows:
        subprocess.run([str(BUILD / "seven-enumeration"),
                        str(BUILD / f"seven-replay-groups-{i}"),
                        str(i), str(PARTS)], check=True, stdout=rows)


def read(path, width):
    for line in path.read_text(encoding="ascii").splitlines():
        fields = line.split()
        if len(fields) != width:
            raise ValueError(f"Unexpected width in {path}")
        yield fields


def merge(kind, width):
    for i in range(PARTS):
        for row in read(BUILD / f"seven-replay-{kind}-{i}", width):
            if int(row[0]) % PARTS != i:
                raise ValueError("Degree in the wrong part")
            yield row


def compare():
    groups = sorted(row[:3]+row[4:7] for row in read(ROOT / "checks/seven-below.txt", 14))
    if len(groups) != 293 or sorted(merge("groups", 6)) != groups:
        raise ValueError("Shortfall-seven group counts differ")
    # Sort the full ASCII lines. A repeat or omission must change the result.
    rows = sorted(" ".join(row) for row in merge("rows", 12))
    digest = sha256("".join(line+"\n" for line in rows).encode("ascii")).hexdigest()
    if len(rows) != 7538 or len(set(rows)) != 7538 or digest != EXPECTED:
        raise ValueError("Shortfall-seven candidates differ")
    print("Regenerated 293 groups and 7538 retained comparisons.", digest)
    primary = BUILD / "seven-below-detail.txt"
    if primary.exists():
        if sorted(" ".join(row[:12]) for row in read(primary, 15)) != rows:
            raise ValueError("First twelve fields disagree with the primary generator")
        print("Compared all twelve fields directly with the primary output.")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        with ThreadPoolExecutor(max_workers=PARTS) as pool:
            list(pool.map(generate, range(PARTS)))
    elif sys.argv[1:] != ["--assemble"]:
        raise SystemExit("Expected no argument or --assemble")
    compare()
