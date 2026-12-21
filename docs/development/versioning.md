# Versioning

MOSE-Q1D follows [Semantic Versioning 2.0.0](https://semver.org/), as MOSE, ORION, OSLO and FLINT do: a release is a tag
`vX.Y.Z` on `main`, and its changes are listed in `CHANGELOG.md`. A change that requires editing an input or a build
raises `X`, a new feature `Y`, a fix `Z`.

## How MOSE-Q1D requires its libraries

`CMakeLists.txt` names the releases MOSE-Q1D is tested with:

| Library | Requirement | How |
|---|---|---|
| ORION | `MOSE_Q1D_ORION_VERSION 2.1`: 2.1.0 and later, up to 3.0.0 excluded | `semver_dependency` of `cmake/SemVerDeps.cmake` |
| OSLO | `MOSE_Q1D_OSLO_VERSION 1.1`: 1.1.0 and later, up to 2.0.0 excluded | `semver_dependency` |
| FLINT | `MOSE_Q1D_FLINT_VERSION 2.1`: 2.1.0 and later, up to 3.0.0 excluded | `semver_dependency` |
| FiNeR | `MOSE_Q1D_FINER_TAG v2.3.0` | the submodule `lib/FiNeR` |

`cmake/SemVerDeps.cmake` is FLINT's file, copied unmodified. The release a build gets of ORION, OSLO and FLINT is, in
order: the clone given with `-DFETCHCONTENT_SOURCE_DIR_<NAME>` (`install.sh --include-...`), the release recorded in
`deps.lock`, the newest accepted release. They are checked out in `lib/<NAME>`; `lib/` checkouts and `deps.lock` are
not committed. `install.sh build --update-deps` selects the newest ones again.

## Making a release

1. Choose the number from the `[Unreleased]` entries of `CHANGELOG.md`.
2. Rename `[Unreleased]` to `[X.Y.Z] - YYYY-MM-DD`, open a new `[Unreleased]` above it, and update `CITATION.cff`.
3. Merge into `main` through a pull request.
4. Tag the merge commit and push the tag:

   ```bash
   git tag vX.Y.Z origin/main
   git push origin vX.Y.Z
   ```

A pushed tag is never moved or deleted.
