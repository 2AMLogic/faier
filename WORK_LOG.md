# Work Log

Chronological record of completed work in this repository, maintained by the Guide role.

Entries are grouped by date, newest first. Each entry references the merged PR or closed issue.

<!-- Maintained automatically by the Guide triage agent. Manual edits are fine but may be overwritten. -->

## Archives

## Entries

### 2026-12-30

- **Issue #77** (closed): Remove four unused private row and column conversions in faer-ffi

### 2026-12-29

- **PR #82**: Stop BiCGSTAB and LSMR on non-finite residual norms
- **Issue #80** (closed): BiCGSTAB and LSMR never stop on NaN or infinite input with the default parameters

### 2026-12-28

- **PR #78**: Bump Repo Skills 0.29.29 -> 0.31.11

### 2026-12-27

- **PR #76**: test(sparse/lu): check the LU path with is_simplicial instead of Debug output
- **Issue #74** (closed): Use SymbolicLu::is_simplicial instead of parsing Debug output in the LU ordering test

### 2026-12-25

- **PR #71**: fix(evd): report non-finite input to the self-adjoint eigensolver at once
- **Issue #69** (closed): Self-adjoint eigensolver: report NaN or infinite input at once, as the SVD and QZ already do

### 2026-12-21

- **PR #64**: docs: write the roadmap
- **PR #62**: Bump Repo Skills 0.29.20 -> 0.29.29
- **Issue #63** (closed): Drop unused itertools and serde_test development dependencies

### 2026-12-16

- **PR #58**: feat(sparse/lu): allocation-free refactor reusing row pivots
- **Issue #53** (closed): Sparse LU: allocation-free numeric refactor when changed values alter the pivot sequence
- **PR #56**: feat(sparse): add per-call Par methods to Lu, Llt and Qr solves
- **PR #55**: docs(readme): link upstream's canonical repository on Codeberg
- **PR #52**: fix: backport row-major stride and zero-initial-guess solver fixes
- **PR #54**: chore: resync Loom to v0.20.136 (fleet floor) and Repo Skills v0.29.20 for fleet admission
- **Issue #45** (closed): Sparse Lu/Llt/Qr solves: accept a per-call Par instead of only the process-global setting
- **Issue #51** (closed): README still describes upstream faer: say this is the faier fork, fix the Codeberg notice and the badges
- **Issue #50** (closed): Upstream currency check: on the latest release (0.24.4); review 11 unreleased upstream commits and Codeberg
