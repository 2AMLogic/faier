# Roadmap

`faier` is a maintained fork of faer, the pure-Rust dense and sparse linear algebra library, published to crates.io as `faier` and `faier-traits` and used as a drop-in (`use faer::...`) by geode-fem and related projects ([`README.md`](README.md)). It exists to carry the fixes its consumers need that upstream cannot take, each with a regression test and a row in [`FORK.md`](FORK.md), while staying on upstream's latest release and matching upstream's behaviour and API everywhere else. The fork is on course when three things hold: the upstream base in `FORK.md` is the newest `faer-v*` release tag, every carried change has its row and its test, and every row marked `unreleased` reaches crates.io through the release workflow.

Status as of 2026-12-21, `main` @ `3a42ff0`. This file orders the work. It is not the record: the per-fix record is the table in [`FORK.md`](FORK.md), the per-release record is [`faer/CHANGELOG.md`](faer/CHANGELOG.md) and [`faer-traits/CHANGELOG.md`](faer-traits/CHANGELOG.md), and the sync and release procedures are in `FORK.md`. `WORK_PLAN.md` is a generated snapshot of the tracker, not direction.

## Where it stands

Done and on `main`:

- **Upstream base is current.** The base is `faer-v0.24.4` (`0539947`), which is still upstream's newest release; Codeberg and the GitHub mirror were cross-checked on 2026-12-16 (#50). Of the 11 unreleased upstream commits found then, the bug fixes were backported (#52) and one documentation-only commit was deferred to the next release sync.
- **Published releases.** `faier` 0.25.0, 0.25.1 and 0.25.2 and `faier-traits` 0.24.0, 0.24.1 and 0.24.2 are tagged; the newest `faier` release is 0.25.2, dated 2026-10-08 ([`faer/CHANGELOG.md`](faer/CHANGELOG.md)). Releases go through release-plz and crates.io Trusted Publishing ([`FORK.md` §Releases](FORK.md#releases)).
- **Carried fixes, released in 0.25.0.** Generalized eigenvalue (`gevd`, QZ) correctness and convergence fixes, safe-scaled Givens rotations, the tridiagonal divide-and-conquer scaling fix, the cherry-picked upstream `fix.gevd-313`, and a user-supplied sparse LU column ordering (`LuColOrdering`), which is the one breaking API change ([`README.md` §What's different from faer](README.md#whats-different-from-faer)).
- **Sync machinery.** The merge-not-rebase sync procedure, the version rule and a weekly upstream tag watcher (`.github/workflows/upstream-tag-watch.yml`) are documented in [`FORK.md` §Syncing upstream](FORK.md#syncing-upstream) (#5, #16, #18).
- **CI.** Tests, a gating clippy and a gating pinned-nightly `fmt` check run on the fork, with least-privilege permissions and SHA-pinned actions (#2, #9, #14).

Not done:

- **Five changes are on `main` but not on crates.io.** The `FORK.md` table marks five rows `unreleased`: the row-major stride fix, the BiCGSTAB and conjugate-gradient zero-initial-guess fixes (#52), per-call `Par` on the sparse `Lu`/`Llt`/`Qr` solves (#45, #56) and the allocation-free sparse LU refactor `refactorize_numeric_lu` (#53, #58). Consumers reach them only through the git dependency form in the README.
- **The release workflow does not run.** Both jobs in `.github/workflows/release-plz.yml` still require `github.repository == 'rjwalters/faier'`, so since the repository moved to its current owner every push to `main` skips the release PR and the release job (#48). No release has been made since the move.

## Now

- **Repair the release path after the repository transfer** (#48, draft PR #49). The source change is prepared: the two owner guards in the workflow and the current Trusted Publishing instructions in `FORK.md`. It is held on an external prerequisite; see [Blocked and waiting](#blocked-and-waiting).

## Next

- **Release the five `unreleased` rows.** Once #48 lands, the next push to `main` opens a release PR; review it by the steps in [`FORK.md` §How a release happens](FORK.md#how-a-release-happens), including the manual public-API check (cargo-semver-checks is off for `faier`). By the versioning rule the release is a 0.25 patch: all five changes are additive or fixes. #48 asks that this first eligible release run be recorded as the live receipt for the repaired workflow.
- **Move each released row off `unreleased`** in the `FORK.md` table, per [`FORK.md` §Adding a fork change](FORK.md#adding-a-fork-change).

## Later

- **Sync the next upstream release when it is tagged.** The watcher opens a `Sync upstream faer-vX.Y.Z` issue; follow the procedure in `FORK.md`. That sync also takes the deferred documentation commit `1b2d9a9` (#50), drops every row upstream has fixed on its own (the row's test must pass against upstream's code first), and re-checks the cherry-picked rows with `git cherry`.
- **Return to upstream's version numbering at faer 0.26.** The 0.25 line is a one-time exception, a minor ahead of faer 0.24 because of the LU API change; from `faer-v0.26.0` on, `faier` takes upstream's minor again ([`FORK.md` §Versioning](FORK.md#versioning)).
- **Fixes from consumers as they are reported.** Fork changes so far have come from concrete downstream reports (the `Resolves` column of the `FORK.md` table). New ones follow the same rule: a regression test and a `FORK.md` row.

## Blocked and waiting

- **#48 / PR #49: release workflow owner guards.** Blocked on the crate maintainers recording a verification that the crates.io Trusted Publishing entries for both `faier` and `faier-traits` name the repository's current owner, the repository `faier`, the workflow `release-plz.yml` and no environment. Until that is recorded, PR #49 stays a draft. Everything under [Next](#next) waits on it.

## Not planned

- **Contributing to upstream.** Upstream does not accept AI-assisted contributions; both upstream remotes are read-only, and no issues or pull requests are opened against them ([`README.md`](README.md), [`FORK.md` §Syncing upstream](FORK.md#syncing-upstream)).
- **Merging upstream's unreleased `main`.** Syncs come from release tags only; an unreleased upstream fix is taken only by explicit cherry-pick with its own `FORK.md` row. Changing this is an operator decision (#50).
- **Rebasing onto upstream, or squash-merging a sync.** `main` is published history and the upstream tag must stay an ancestor of it.
- **Manifest changes that only diverge from upstream.** The proposal to drop the unused `itertools` and `serde_test` development dependencies was declined to keep the manifests aligned with upstream (#63, operator ruling 2026-12-21).
- **Publishing the other workspace crates.** `faer-macros`, `faer-ffi`, `faer-no-std-test` and `eigen-bench-setup` are `publish = false` ([`FORK.md` §Releases](FORK.md#releases)).
- **Long-lived publishing credentials.** No stored crates.io token, PAT or GitHub App is used for releases; semver build metadata (`+fork.1`) is not used either.
- **Renaming the library.** The package is `faier`; the library stays `faer` so consumer code is unchanged.

## Open direction questions

1. The README, the `repository` field of `faer/Cargo.toml` and `faer-traits/Cargo.toml`, the git-dependency examples and the "Contributing" link still point at the repository's former owner, while #48 covers only the workflow guards and the Trusted Publishing instructions. Should every public pointer move to the current owner in the same release, or stay as it is and rely on the redirect?
2. Is the fork strictly demand-driven (a change lands only when a consumer reports a defect or a need), or may work be proposed proactively, for example performance work or new API that no consumer has asked for yet? The repository states the first by example but never as a rule.
3. Once #48 lands, should a patch release be cut immediately for the five `unreleased` rows, or held until some further change is ready? `FORK.md` describes how a release happens but not when one is wanted.
4. For unreleased upstream bug fixes, #50 backported every fix it found. Is that the standing practice (backport each upstream fix as it appears), or should a backport wait for a consumer to hit the bug?
