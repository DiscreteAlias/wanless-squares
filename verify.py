"""Check the public file set and replay the recorded computations."""
import argparse
import difflib
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
MANIFEST = "SHA256SUMS"


def file_set():
    if (ROOT / ".git").exists():
        raw = subprocess.check_output(["git", "ls-files", "--cached", "-z"], cwd=ROOT)
        return {os.fsdecode(x) for x in raw.split(b"\0") if x}
    # A downloaded source archive lacks an index. Do not descend into
    # build outputs or a virtual environment created by the reader.
    names = set()
    for directory, subs, files in os.walk(ROOT):
        if Path(directory) == ROOT:
            subs[:] = [x for x in subs if x not in {".venv", "build", ".git"}]
        if Path(directory) == ROOT / "degree-six":
            subs[:] = [x for x in subs if x != ".lake"]
        subs[:] = [x for x in subs if x != "__pycache__"]
        for name in files:
            if name != ".DS_Store":
                names.add((Path(directory) / name).relative_to(ROOT).as_posix())
    return names


def check_files():
    sums = {}
    for line in (ROOT / MANIFEST).read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        if not re.fullmatch("[0-9a-f]{64}", digest) or name in sums or name == MANIFEST:
            raise SystemExit(f"Invalid manifest entry for {name}")
        sums[name] = digest
    names = file_set()
    expected = set(sums) | {MANIFEST}
    if names != expected:
        raise SystemExit(f"File set mismatch {sorted(names ^ expected)}")
    for name, digest in sums.items():
        path = ROOT / name
        if path.is_symlink() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"File changed {name}")
    print(f"Manifest passed for {len(sums)} files.", flush=True)


def replay(program):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               PYTHONHASHSEED="0", PYTHONIOENCODING="utf-8")
    env.pop("PYTHONOPTIMIZE", None)
    actual = subprocess.run(
        [sys.executable, "-B", str(ROOT / "checks" / (program + ".py"))],
        cwd=ROOT, env=env, check=True, stdout=subprocess.PIPE,
        encoding="utf-8").stdout
    expected = (ROOT / "logs" / (program + ".txt")).read_text(encoding="utf-8")
    if actual != expected:
        sys.stderr.writelines(difflib.unified_diff(
            expected.splitlines(True), actual.splitlines(True),
            fromfile="stored", tofile="replay"))
        raise SystemExit(f"Transcript mismatch for {program}")
    print(f"{program} passed and reproduced the transcript.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--full", action="store_true", help="include symbolic and matrix checks")
    mode.add_argument("--coverage", action="store_true", help="check only file coverage and hashes")
    args = parser.parse_args()
    check_files()
    if not args.coverage:
        replay("exact")
        replay("seven")
        if args.full:
            replay("algebra")
            replay("direct")
        check_files()


if __name__ == "__main__":
    main()
