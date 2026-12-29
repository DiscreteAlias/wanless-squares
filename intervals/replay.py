"""Reproduce the recorded interval computations using Python 3.11+ and g++."""
import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent

# The names below are relative to the checkpoint. The transcripts have suffix .txt.
SEVEN = """
scalars review/finalprice25/check review/last25/check
terminal/verify terminal/audit regular/lower regular/second
smaller/check smaller/audit smaller/arithmetic thirds/verify thirds/audit
thirds/parameters nearby/direct nearby/audit nearby/parameters
review/contract25/recheck types25/check_types kernel25/check_sharp
stability25/check types25/lowtypes types25/quotients rank25/cores
""".split()
UNIFORM = """
verify audit faults transfer join26/check small26/check small26/audit price26/verify
off26/check repaircheck26/output closure26/scalars finite26/finite finite26/blocks
events26/model events26/challenge fifth26/verify fifth26/audit fifth26/check
secondcut26/repair
""".split()
LAW = ["obstruction", "crossdual"]
FIVE = """
transfer steps small27/check small27/lower large27/output large27/marked
break27/checks stability27/stability connected27/check verify recheck challenge
inherited small27/old
""".split() + LAW
PROGRAM = {
    "uniform/repaircheck26/output": "check",
    "five-sevenths/large27/output": "check",
    "five-sevenths/break27/checks": "audit",
}
ARGS = {
    "uniform/audit": ["--full", "cases.json"],
    "uniform/events26/challenge": [str(ROOT / "seven")],
    "five-sevenths/recheck": ["cases.json"],
    "five-sevenths/challenge": ["cases.json"],
    "five-sevenths/inherited": [str(ROOT / "uniform")],
    "five-sevenths/small27/old": [str(ROOT / "uniform")],
}
CPP = {
    "seven/types25/lowtypes": "-O3",
    "seven/types25/quotients": "-O3",
    "seven/rank25/cores": "-O3",
    "uniform/secondcut26/repair": "-O2",
}


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def check_one(name, tmp):
    expected = ROOT / (name + ".txt")
    stem = PROGRAM.get(name, expected.stem)
    if name in CPP:
        binary = tmp / stem
        subprocess.run(["g++", "-std=c++17", CPP[name], stem + ".cpp", "-o", str(binary)],
                       cwd=expected.parent, check=True)
        cmd = [str(binary)]
    else:
        # Local imports resolve in the script directory. Ignore PYTHONOPTIMIZE
        # and site packages, so all assertions run and no package is required.
        cmd = [sys.executable, "-E", "-s", "-S", "-B", stem + ".py", *ARGS.get(name, [])]
    actual = subprocess.check_output(cmd, cwd=expected.parent)
    require(actual == expected.read_bytes(), "Transcript mismatch in " + name)
    print("PASS", name, flush=True)
    return actual.decode("utf-8").splitlines()


def compare_tables(output):
    for folder, other, total in [("five-sevenths", "recheck", 1058265),
                                 ("uniform", "audit", 979290)]:
        def rows(source):
            return [line.split() for line in output[folder + "/" + source]
                    if len(line.split()) == 5 and line.split()[-1].isdigit()]
        left = rows("verify")
        require(len(left) == 27 and left == rows(other), folder + " control tables disagree")
        require(sum(int(row[3]) for row in left) == total, folder + " control count")
        require(all(int(row[4]) > 0 for row in left), folder + " scaled minimum")
        print(f"PASS {folder} with {total} controls per implementation over 27 pieces")
    fifth = output["uniform/fifth26/verify"]
    require(fifth == output["uniform/fifth26/audit"][1:], "Two-fifths tables disagree")
    require(sum(int(row.split()[1]) for row in fifth) == 10530, "Two-fifths count")
    print("PASS two fifths with 10530 tests per implementation")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--law", action="store_true", help="only the two checks at 3/8")
    opt = parser.parse_args()
    require(sys.version_info >= (3, 11), "Use Python 3.11 or later")
    names = [folder + "/" + stem for folder, tests in
             [("seven", SEVEN), ("uniform", UNIFORM), ("five-sevenths", FIVE)]
             for stem in tests]
    require(len(set(names)) == len(names) == 58, "Unexpected replay list")
    expected = {ROOT / (name + ".txt") for name in names}
    require(expected == set(ROOT.rglob("*.txt")), "Interval transcript coverage mismatch")
    if opt.law:
        names = ["five-sevenths/" + stem for stem in LAW]
    with TemporaryDirectory() as temp:
        output = {name: check_one(name, Path(temp).resolve()) for name in names}
    if not opt.law:
        compare_tables(output)
    print(f"PASS {len(names)} interval transcripts")


if __name__ == "__main__":
    main()
