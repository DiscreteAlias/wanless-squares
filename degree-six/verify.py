"""Rebuild the degree-six proof from source and verify proof and test contracts."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
THEOREMS = set("""
Wanless.cost_identity Wanless.candidate_score Wanless.equality_if_equivalent
Wanless.table Wanless.View.local_bound Wanless.View.corner_bound Wanless.no_block_14
Wanless.no_block_15 Wanless.no_block_16 Wanless.force_small Wanless.through_nineteen
Wanless.residues_zero_one Wanless.obstruction Wanless.finite_reduction
Wanless.conditional_degreeSix Wanless.damage_bound Wanless.repair_gain
Wanless.repair_large Wanless.repair_proved Wanless.receiver Wanless.sender
Wanless.conserve Wanless.transfer_uniform Wanless.transfer_proved Wanless.degreeSix
Wanless.degreeSix_direct Wanless.degreeSix_exact Wanless.maximizes_iff
Wanless.conjectureOneSix Wanless.structureSix FiniteSix.rectangles_mem
FiniteSix.rectangles_nodup FiniteSix.count_ok FiniteSix.C_eq FiniteSix.good_iff
FiniteSix.orbit_iff FiniteSix.semantic_equivalence FiniteSix.candidate_good
FiniteSix.checked FiniteSix.checked_direct FiniteSix.best_iff FiniteSix.component
FiniteSix.cycleSet_iff FiniteSix.support_unique FiniteSix.iso_count
FiniteSix.best_iff_graphIso
""".split())
CONTRACTS = set("""
Independent.numeric Independent.singleBlock Independent.singletonCorner
Independent.secondProfile Independent.residual46 Independent.survivor46
Independent.exclusion17 Independent.through19 Independent.reduction Independent.repair
Independent.transfer Independent.original Independent.direct Independent.unfolded
Independent.twinBudget Independent.fiveBudget Independent.singleBudget
Independent.patchWitness Independent.transferWitness Independent.finiteBound
""".split())
STANDALONE = {
    "Wanless.degreeSix", "Wanless.degreeSix_direct", "Wanless.degreeSix_exact",
    "FiniteSix.semantic_equivalence", "FiniteSix.checked",
    "FiniteSix.component", "FiniteSix.best_iff_graphIso",
}
BANNED = re.compile(
    r"\b(?:sorry|sorryAx|admit|axiom|native_decide|unsafe|extern|partial|ofReduceBool|implemented_by)\b"
)
PY = [sys.executable, "-I", "-B", "-X", "utf8"]
LEAN = ["lake", "env", "lean", "-j", "2", "-DwarningAsError=true"]


def need(ok, message):
    if not ok:
        raise SystemExit(message)


def run(work, *args, reject=False):
    env = dict(os.environ)
    for key in ["LEAN_PATH", "LEAN_SRC_PATH", "LEAN_SYSROOT"]:
        env.pop(key, None)
    print("$", *args, flush=True)
    proc = subprocess.run(args, cwd=work, env=env, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, encoding="utf8")
    out = proc.stdout
    if reject:
        pattern = r"Negative\.lean:(\d+):\d+: error: tactic 'decide' proved that the proposition"
        errors = re.findall(pattern, out)
        if (proc.returncode != 1 or errors != list(map(str, range(3, 11)))
                or out.count("is false") != 8 or out.count("error:") != 8):
            print(out)
            raise SystemExit("Expected eight specific refutations, not a syntax or tool failure.")
        print(f"Lean explicitly refuted all {len(errors)} false statements.")
    else:
        print(out, end="", flush=True)
        need(not proc.returncode and "warning:" not in out and "error:" not in out,
             "Failure or warning in a positive check")
    return out


def audit(out, required):
    seen = set()
    pattern = r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)"
    for line in out.splitlines():
        match = re.fullmatch(pattern, line)
        if not match:
            continue
        name, deps = match.groups()
        need(name not in seen, f"Duplicate report for {name}")
        seen.add(name)
        used = set(deps.split(", ")) if deps else set()
        need(used <= ALLOWED, f"Unexpected assumptions in {line}")
    need(seen == required, f"Wrong audit targets {seen ^ required}")
    return len(seen)


def calculations():
    for name in ("global", "schedule", "independent"):
        source = ROOT / "checks" / (name + ".py")
        expected = source.with_suffix(".txt").read_text(encoding="utf8")
        out = subprocess.check_output(PY + [str(source)], cwd=ROOT, encoding="utf8")
        need(out == expected, f"Different transcript for {name}")
        print(f"Reproduced {name}.", flush=True)


def verify(work):
    for name in ["lakefile.toml", "lake-manifest.json", "lean-toolchain", "Wanless.lean",
                 "Controls.lean", "Witnesses.lean", "Audit.lean", "Contract.lean",
                 "Replay.lean", "KernelAudit.lean"]:
        shutil.copyfile(ROOT / name, work / name)
    (work / "Wanless").mkdir()
    for src in (ROOT / "Wanless").glob("*.lean"):
        shutil.copyfile(src, work / "Wanless" / src.name)
    for src in work.rglob("*.lean"):
        # The audit program inspects unsafe and partial compiler artifacts.
        if src.name == "KernelAudit.lean":
            continue
        hit = BANNED.search(src.read_text(encoding="utf8"))
        if hit:
            raise SystemExit(f"Unexpected token {hit.group()} in {src.name}")
    need(run(work, "lean", "--version").startswith("Lean (version 4.19.0,"), "Use Lean 4.19.0")
    need(run(work, "lean", "-g").strip() == "6caaee842e9495688c1567e78c0e68dbb96942aa",
         "Unexpected Lean build revision")
    run(work, "lake", "build")
    counts = audit(run(work, *LEAN, "-t", "0", "Audit.lean"), THEOREMS)
    for name in ("Controls", "Witnesses"):
        run(work, *LEAN, "-o", f".lake/build/lib/lean/{name}.olean", name + ".lean")
    contracts = audit(run(work, *LEAN, "Contract.lean"), CONTRACTS)
    print(f"Verified {counts} declarations and {contracts} independently typed tests.", flush=True)
    shutil.copyfile(ROOT / "Negative.lean.in", work / "Negative.lean")
    run(work, *LEAN, "Negative.lean", reject=True)
    replay = run(work, *LEAN, "--run", "Replay.lean")
    need("Replay passed." in replay and "Dependency checks passed" in replay,
         "Missing replay evidence")
    direct = run(work, *LEAN, "--run", "KernelAudit.lean", "Wanless")
    need("Union of all project declarations" in direct and "rejected True.intro" in direct,
         "Missing direct insertion or proof rejection evidence")
    with (work / "WanlessSix.lean").open("wb") as single:
        subprocess.run(PY + [str(ROOT / "standalone.py")], stdout=single, check=True, cwd=ROOT)
    out = run(work, "lean", "-j", "2", "-t", "0", "-DwarningAsError=true", "WanlessSix.lean")
    single = audit(out, STANDALONE)
    print(f"PASS. Modular proof, {contracts} contracts, both kernel checks and "
          f"standalone proof with {single} axiom reports.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--python-only", action="store_true", help="skip Lean entirely")
    args = parser.parse_args()
    calculations()
    if args.python_only:
        print("Supplementary calculations only. Lean was skipped.")
        return
    with TemporaryDirectory(prefix="degree-six-") as scratch:
        verify(Path(scratch))


if __name__ == "__main__":
    main()
