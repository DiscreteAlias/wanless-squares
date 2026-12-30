"""Compare the regenerated six-below counts and unresolved boxes."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def read(path, width):
    data = [line.split() for line in path.read_text().splitlines()]
    if any(len(row) != width for row in data):
        raise ValueError(f"wrong column count in {path}")
    return data


def compare(group_path, detail_path):
    # Sort lists rather than taking sets. Repeated and missing rows must fail.
    counts = read(ROOT / "six-below.txt", 14)
    groups = sorted(row[:3] + row[4:7] for row in counts)
    if len(groups) != 273 or sorted(read(group_path, 6)) != groups:
        raise ValueError("six-below group counts differ")
    # The last column in the main table belongs to the subsequent correction.
    detail = sorted(row[:12] for row in read(ROOT / "six-below-detail.txt", 13))
    if len(detail) != 213 or sorted(read(detail_path, 12)) != detail:
        raise ValueError("six-below retained comparisons differ")
    print(f"Regenerated {len(groups)} group counts and {len(detail)} retained comparisons.")


if __name__ == "__main__":
    compare(*(Path(arg) for arg in sys.argv[1:]))
