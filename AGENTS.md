# Preserving research progress

Use GitHub to preserve each substantive step of the square problem project.
Start from the current `main` and work on a topic branch. Keep each commit
small enough to identify the mathematical or computational change.

1. Record the claim, its hypotheses and the evidence in the relevant paper,
   proof or research note. For a failed approach, describe the obstruction
   and what it rules out. Identify open dependencies and the next question.
2. Include the source, exact inputs, checks and expected output needed to
   reproduce the step. Distinguish numerical replay, mathematical arguments
   under review and formal results. Update the relevant guide when the
   scope changes.
3. Refresh `SHA256SUMS` for all tracked files except the manifest itself.
   Run `make coverage`, the affected checks and `git diff --cached --check`.
   Push the checkpoint to the topic branch and confirm its commit on GitHub.
   Keep incomplete work on that branch with its limitations documented.
4. Open or update a pull request to `main`. Verify the checks on the current
   revision before merging. Check the merge commit and its verification run
   on `main` before reporting the checkpoint complete.

Keep private decision logs, conversations, credentials, scratch directories
and personal files outside the public repository. If a push fails, preserve
the local commit and report exactly what still needs to reach GitHub.

See the [verification guide](docs/verification.md) for commands and the
[interval guide](docs/intervals.md) for the status of the evidence.
