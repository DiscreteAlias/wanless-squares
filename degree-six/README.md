# Degree six at every order

[Repository](../README.md) · [Mathematical guide](../docs/degree-six.md) · [Relation to Wanless](../docs/related-work.md) · [Manifest](../SHA256SUMS)

The theorem fixes the maximum number of four-cycles and characterizes **every** equality case for every integer $n\ge6$ at degree six. Here $n$ counts vertices on one side. Independent row and column permutations of the recursive matrix give all optimizers. Every optimal graph has a $K_{6,6}$ component for $n\ge12$.

## Start with the statement

1. [Finite.lean](Wanless/Finite.lean) imports only `Init`. Read `Grid`, `good`, `rectangles`, `C`, `orbit` and `Claim`. The data are functions `Fin n → Fin n → Fin 2`. The proofs of `rectangles_mem` and `rectangles_nodup` certify which rectangles the list contains and that it has no duplicates.
2. [Statement.lean](Wanless/Statement.lean) defines the equivalent formulation on a finite prefix of a Boolean array. [Translation.lean](Wanless/Translation.lean) imports only those two modules. It proves `FiniteSix.semantic_equivalence` in both directions, including extension, restriction, the count, both line sums, the recursive construction and independent bijections. It does not import an extremal bound.
3. [Complete.lean](Wanless/Complete.lean) and [Direct.lean](Wanless/Direct.lean) prove `Wanless.DegreeSix` by two inductions. They share lemmas. The first uses a residual list of fourteen orders. The second uses the uniform transfer and explicit estimates at 14, 15 and 16. [Consequences.lean](Wanless/Consequences.lean) transports both results and proves that a finite maximizer has an isolated complete component.
4. [Paper.lean](Wanless/Paper.lean) gives the six explicit tails and the maximizer characterization. [Cycles.lean](Wanless/Cycles.lean) proves the correspondence with undirected four-cycles and the graph-isomorphism criterion. The isomorphism may exchange sides.

The row count is positional. Two identical rows are still distinct indices. No requirement of connectivity, distinct row supports, fixed diagonal or consecutive indices is imposed.

## Run the checks

Use Lean and Lake from `leanprover/lean4:v4.19.0` (revision `6caaee842e94`), Python 3.11+ and Make. No mathlib, external solver or third-party Python package is needed for degree six. With elan, install that toolchain once using `elan toolchain install leanprover/lean4:v4.19.0`. Lake uses [lean-toolchain](lean-toolchain). Run from the repository root.

| Command | Scope |
|---|---|
| `make six` | Full clean modular build, contracts, witnesses, kernel checks, Python replays and single-file proof |
| `make standalone` | Generate `build/WanlessSix.lean` and check it with Lean at trust level zero |
| `make six-python` | Three supporting computations only |
| `make check` and `make replay` | Earlier uniform manuscript checks, documented [separately](../docs/verification.md) |

To inspect just the finite specification and its equivalence before building the main argument, run

```sh
cd degree-six
lake build Wanless.Translation
```

To check the complete modular proof without the Python verifier, run `lake build` in that same directory. With the generated single file and a standalone 4.19.0 executable, `lean -j 2 -t 0 -DwarningAsError=true WanlessSix.lean` suffices. The public [workflow](../.github/workflows/verify.yml) runs on pull requests into `main` and on manual dispatch.

## What a passing run means

- [verify.py](verify.py) uses a fresh temporary directory. It copies source files, excludes previously built objects and clears Lean search-path overrides. [Audit.lean](Audit.lean) requests dependency reports for the proof and its consequences.
- [Contract.lean](Contract.lean) restates the numerical theorem with a separately specified list of six constants. It also checks the finite numerical conclusion and requires [named controls](Controls.lean) and the [sharpness witnesses](Witnesses.lean) at their stated types. The reported counts come from the actual declarations. The [negative tests](Negative.lean.in) must fail explicitly as false propositions. Syntax errors or timeouts do not count.
- [Replay.lean](Replay.lean) replays the proof declarations over `Init` and checks which lemmas each induction uses. [KernelAudit.lean](KernelAudit.lean) separately constructs declarations, inserts them with `addDeclCore`, compares the results and follows dependencies through `Init`. The two branches can generate the identical equation theorem `Wanless.E.eq_1`. The direct audit checks its type, parameters and proof before accepting that duplicate. Execution-only declarations stay outside the replay environment. A deliberately wrong proof term must be rejected at the real theorem type.
- [standalone.py](standalone.py) emits the dependency-ordered proof. The verifier checks it from source. Both replays and this build use Lean's own kernel. The three permitted logical assumptions are `propext`, `Classical.choice` and `Quot.sound`. The test utilities are outside the proof dependency graph.

## Supplementary computations

| Script | Reproduced checks |
|---|---|
| [global.py](checks/global.py) · [output](checks/global.txt) | Candidate scores, residue thresholds, 619 repairs, a loss of 224 and the role of excluding a complete block |
| [schedule.py](checks/schedule.py) · [output](checks/schedule.txt) | 1,844 receiving profiles, 545 donor selections, four explicit matrices matched to Lean row masks, and 14 tight cycles |
| [independent.py](checks/independent.py) · [output](checks/independent.txt) | A separate capacity recurrence, a pivot calculation for seven small cases, the residual lists, all 25,921 allowed repairs after normalizing the chain at orders 12 and 13, and a gain of one at order 18 |

A particular edit losing 224 squares establishes what can happen under the allowed choices. It leaves open whether another choice could always do better. The mathematical result depends on the formal proofs. Reproducing these tests supplies additional evidence and checks for regressions. The manifest detects changes relative to the supplied files. It is unsigned.

The work has undergone internal adversarial checks. It still depends on the interpretation of the statement, the trusted Lean implementation and its foundations. External review and any priority assessment remain separate.
