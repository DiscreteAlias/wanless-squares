"""Parallel generation, deterministic assembly, and shortfall-seven schedule checks."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / 'build'
PARTS = 4


def generate(i):
    with (BUILD / f"seven-groups-{i}").open("wb") as summary:
        subprocess.run([str(BUILD / "below-seven"), str(i), str(PARTS),
                        str(BUILD / f"seven-rows-{i}")], check=True, stdout=summary)


def schedule():
    # Form the triples directly from the two outer endpoints and the
    # complementary problems of degree j on side 2j+7.
    expected = Counter()
    for d in range(8, 7*22):
        if 3*(d-7) > d:
            for q in range(2, 4*7-1):
                expected[d, d-7, q] += 1
    for j in range(14, 21):
        expected[j, 7, 2] += 1
    assert sum(expected.values()) == 3582 and len(expected) == 3581
    assert [k for k in expected if expected[k] > 1] == [(14, 7, 2)]
    return expected


def assemble():
    summaries, rows, actual, counts = [], [], Counter(), Counter()
    for i in range(PARTS):
        for line in (BUILD / f"seven-groups-{i}").read_text().splitlines():
            fields = line.split()
            assert len(fields) == 14
            d, s, q = key = tuple(map(int, fields[:3]))
            end, large, regular, linked = map(int, fields[10:])
            assert d % PARTS == i and (q, end) in ((2, 2), (3, 26))
            for j in range(q, end+1):
                actual[d, d-s, j] += 1
            summaries.append((key, line))
            counts[key] += regular+linked
        for line in (BUILD / f"seven-rows-{i}").read_text().splitlines():
            row = tuple(map(int, line.split()))
            assert len(row) == 15 and row[0] % PARTS == i
            rows.append(row)
    assert actual == schedule()
    assert len(summaries) == 293
    summary = "".join(line+"\n" for _, line in sorted(summaries))
    assert summary == (ROOT / "checks/seven-below.txt").read_text()
    assert len(set(rows)) == len(rows) == 7538
    for key in counts:
        if key[0] == 17 and key[2] == 3:
            # At degree 17 the five rows keep the original larger-quotient prior.
            counts[key] += 5
    assert Counter(r[:3] for r in rows) == +counts
    data = "".join(" ".join(map(str, row))+"\n" for row in sorted(rows)).encode("ascii")
    digest = sha256(data).hexdigest()
    assert digest == "af5e5e37c5edd9d92afa76c6f195d532806465935fda522ab644a35fae0f6640"
    (BUILD / "seven-below.txt").write_text(summary)
    (BUILD / "seven-below-detail.txt").write_bytes(data)
    print("293 groups, 3582 inputs, 3581 distinct, 7538 rows", digest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv) == 1:
        with ThreadPoolExecutor(max_workers=PARTS) as pool:
            list(pool.map(generate, range(PARTS)))
    elif sys.argv[1:] != ["--assemble"]:
        raise SystemExit("Expected no argument or --assemble")
    assemble()
