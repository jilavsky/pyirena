# Brief: pyIrena year-end bug review (read-only)

Repo: the pyirena repository root (Python port of Igor Pro "Irena" small-angle scattering package).
Read AGENTS.md first: it is the map (layer stack, tool map, invariants). docs/developer/module-map.md lists every module.

## Hard rules
- REVIEW ONLY. Do not modify, create or delete anything inside the repo. No git operations that change state.
- Scratch scripts and temp data go under the /tmp/pyirena_review/<your-area>/ directory only.
- Python for probes: /opt/miniconda3/envs/pyirena/bin/python (run from /tmp, with the repo importable as installed package `pyirena`).
- If a probe constructs any GUI panel or StateManager, export PYIRENA_STATE_DIR=<a temp dir> and QT_QPA_PLATFORM=offscreen first, otherwise it overwrites the user's ~/.pyirena/state.json.
- Do NOT run the pytest suite (it passes). Small standalone probes are encouraged.
- Never write into testData/ or validationData/; copy a file to /tmp first if you need to mutate it.

## What is already known (do not repeat)
planning/2026-year-end-code-review.md holds 13 findings from a previous reviewer. Read it. Report only NEW issues.
Extending a known finding to a new location is fine if you mark it "extends #N".

## What I want
Real defects in the existing code, in this priority order:
1. silently wrong numbers (physics, units, statistics, uncertainty, off-by-one in Q ranges, wrong normalisation)
2. data loss or corruption of saved files, backwards-compat breaks when reading older files
3. crashes / unhandled exceptions on plausible inputs (empty, NaN, negative I, single point, missing Idev, zero-width, etc.)
4. state bugs: settings not round-tripping, GUI/batch/API giving different answers for the same input, stale caches, thread-safety
5. smaller correctness issues

Results are validated against Igor Irena. A deliberate Igor convention is not a bug; if you think a convention is questionable, label it "Scientific question" rather than a bug.
Conventions: Q in 1/Angstrom, I in 1/cm. Names like I, l, Q are intentional.

Verify every candidate: read the surrounding code and the callers, check whether a guard exists elsewhere, and reproduce with a minimal script whenever that is cheap. Drop anything speculative. A short list of solid findings beats a long list of maybes. Aim for at most ~15 bug findings, ranked by severity.

## Output format (your final message; it is all I will see)
For each bug:
- Title
- Severity: Critical / High / Medium / Low
- Evidence: "Reproduced" (include the minimal script and the observed vs expected numbers) or "Inspection" (say what you traced)
- Location: path:line ranges, relative to repo root
- Failing scenario: concrete input/state and the wrong outcome
- Suggested correction and a test that would catch it

Then two short extra lists for your area:
- Structure / cleanliness: duplicated logic, dead code, layering violations, inconsistent conventions between sibling modules (with paths)
- Cheap, high-value user features: things that look like under a day of work given what already exists (say what exists that makes it cheap)

State plainly anything in your area you did not get to.
