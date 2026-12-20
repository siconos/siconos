# Versioning, tags and releases

This note explains how Siconos is numbered, how releases and release candidates are tagged,
and what to change at each step. The rules are implemented in `cmake/SiconosVersion.cmake`.

## 1. Two different numbers

| | Where | Meaning | Changed |
|---|---|---|---|
| **release version** | `VERSION` file | which release (API, documentation, packages) | at each tag, and just after |
| **SOVERSION** (SONAME) | `cmake/SiconosVersion.cmake` (`SO_current`, `SO_revision`, `SO_age`) | binary compatibility of the shared libraries (`libsiconos_kernel.so.8`) | at each release that changes the ABI |

They are independent: the release version follows the calendar, the SOVERSION follows the
libtool rules written in `cmake/SiconosVersion.cmake` (any interface removed or changed:
increment `SO_current`, set the others to 0). It has been 8.0.0 since 2026-11 (7 before).
The 2027 release removes classes and solvers (LsodarOSI, Hem5OSI, LCP_QP, LCP_NSQP): set
`SO_current` to 9 at the first candidate.

## 2. The release version

### Calendar versioning

Since 2026-11 (after 4.5.0, March 2024) the version is the date of the release:
`YEAR.MONTH[.PATCH]`, e.g. `2026.12`, then `2026.12.1` for a bug-fix release of 2026.12.

- **Dots, not dashes**, in the `VERSION` file: CMake needs numbers separated by dots, and for
  Python (PEP 440) `2026-11` would mean the post-release `2026.post11`.
- The month has no leading zero in the version (`2027.2`), but has one in the tag
  (`2027-02`), so that tags sort alphabetically.

### Pre-releases: release candidates and development versions

The month of a release is only known when it is published, while candidates are made
before. A candidate therefore uses **month 0**, with the PEP 440 suffix `rcN`:
`2027.0rc1`, `2027.0rc2`… Between two tags, `main` carries the next version with the suffix
**`.devN`**: `2027.0rc1.dev0` means "development toward 2027.0rc1".

The suffixes make every state of the code distinguishable (two different commits never carry
the same version) and keep the right order for pip and conda, whatever the final month:

```
2026.12.1 < 2027.0rc1.dev0 < 2027.0rc1 < 2027.0rc2.dev0 < 2027.0rc2 < 2027.2 < 2027.2.1.dev0 < 2027.2.1
```

pip and conda install a pre-release only when asked (`pip install --pre`, a conda label):
users of the releases are not moved to a candidate by accident.

Accepted forms of the `VERSION` file (checked at configure time):
`YEAR.MONTH[.PATCH][rcN][.devN]`.

### What each tool sees

| Consumer | Value for `VERSION` = `2027.0rc1.dev0` |
|---|---|
| `SICONOS_VERSION` (CMake variable): python package (`siconos.version`, `pip show`), `siconos --version`, scripts, doxygen, sphinx, CMake banner | `2027.0rc1.dev0` |
| CMake package directory | `lib/cmake/siconos-2027.0rc1.dev0` |
| conda package (`SICONOS_VERSION=$(cat VERSION)` in the CI) | `2027.0rc1.dev0` |
| `MAJOR_VERSION.MINOR_VERSION.PATCH_VERSION`: `siconos-config-version.cmake`, `find_package` | `2027.0.0` |
| `codemeta.json` (Software Heritage), static | to be written by hand; CMake warns when it differs |

`siconos-config-version.cmake` uses the CMake compatibility `ExactVersion`: a project finds
Siconos with `find_package(siconos CONFIG)` or with the full number
(`find_package(siconos 2027.0.0 CONFIG)`), not with `find_package(siconos 2027)`.

## 3. Tags

| Kind | Tag | `VERSION` in the tagged commit |
|---|---|---|
| release candidate N | `YEAR.rcN` (`2027.rc1`) | `YEAR.0rcN` |
| release | `YEAR-MM` (`2027-02`) | `YEAR.MONTH` |
| bug-fix release | `YEAR-MM-PATCH` (`2026-12-1`) | `YEAR.MONTH.PATCH` |

- siconos-tutorials gets **the same tag** on the commit that works with the release
  (`2026-11`; `2026-12`, on the last commit before the CvodeOSI changes, also for
  `2026-12-1`).
- A tag starts the full GitLab pipeline: all jobs, the docker images, the conda package, and
  `release_job`, which creates the GitLab release named after the tag.
- No pipeline runs for a push to `main` in `nonsmooth/devel` (rule `workflow` of
  `ci_gitlab/gitlab-ci-siconos-templates.yml`): the CI of `main` runs on the branches before
  they are merged, and on the tags.

## 4. Step by step

### Release candidate N

1. On `main`, the version is `YEAR.0rcN.dev0`.
2. One commit, `[docs] release candidate YEAR.rcN`:
   - `VERSION`: `YEAR.0rcN`;
   - `codemeta.json`: `version`, `dateModified`;
   - release notes `docs/devel/releases/RELEASE_YEAR.rcN.md` (changes since the previous
     candidate or release, breaking changes, migration);
   - `Changelog`: section `v YEAR.rcN` (the `devel` entries moved under it);
   - SOVERSION if the ABI changed (first candidate of a release: usually `SO_current` + 1).
3. Tag this commit `YEAR.rcN` (`git tag -a YEAR.rcN -m "Siconos YEAR.rcN"`), tag
   siconos-tutorials with the same name, push the tags.
4. Next commit on `main`: `VERSION` `YEAR.0rc(N+1).dev0` (and `codemeta.json`).

### Release

1. Same commit as a candidate, with `VERSION` `YEAR.MONTH`, the notes in `RELEASE_NOTES.md`
   at the root (the notes of the previous release move to
   `docs/devel/releases/RELEASE_<tag>.md`), `README` if it quotes the version.
2. Tag `YEAR-MM` in both repositories, push the tags.
3. Next commit: `YEAR.MONTH.1.dev0`, or `NEXTYEAR.0rc1.dev0` when the next work is a new
   release.
4. conda-forge: update the feedstock (version, sha256 of the tag archive). Candidates go to a
   label (`channel_targets: conda-forge siconos_rc` on an `rc` branch of the feedstock), not to
   the main channel.

### Bug-fix release

`VERSION` `YEAR.MONTH.PATCH`, tag `YEAR-MM-PATCH`, notes in `RELEASE_NOTES.md`; the SOVERSION
gets `SO_revision` + 1 when only the implementation changed.

## 5. Pitfalls

- A version not matching `YEAR.MONTH[.PATCH][rcN][.devN]` stops the configuration.
- An isolated install (`-DISOLATED_INSTALL=ON`, `pip install --prefix`) reused after a version
  change keeps the old `siconos-<old>.dist-info` and `lib/cmake/siconos-<old>`: remove them, or
  install in a new prefix.
- Do not reuse a tag: a published tag is copied by the mirrors and Software Heritage; make
  a new candidate instead.

## 6. History

| Version | Tag | Date | Remark |
|---|---|---|---|
| 4.5.0 | `4.5.0` | March 2024 | last semantic version |
| 4.5.0 (internally) | `2026.rc1`, `2026.rc2`, `2026.rc3` | March to November 2026 | candidates without their own number |
| 2026.11 | `2026-11` | November 2026 | first calendar release (`VERSION` file), SOVERSION 8.0.0 |
| 2026.12 | `2026-12` | December 2026 | |
| 2026.12.1 | `2026-12-1` | December 2026 | bug-fix, for the conda-forge package |
| 2027.0rc1.dev0 | none | since 2026-12-20 on `main` | CvodeOSI instead of LSODAR/HEM5, no Fortran; toward `2027.rc1` (switch to GPLv3 planned) |
