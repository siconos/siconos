# Version numbers and tags

The version is written in one place, the `VERSION` file at the root of the sources, read by
`cmake/SiconosVersion.cmake`. `codemeta.json` (version, dateModified) is updated by hand: CMake
warns when it differs.

Calendar versioning, with the pre-release suffixes of PEP 440 (Python, conda):

| Stage | `VERSION` | Git tag | CMake (`siconos-config-version.cmake`) |
|---|---|---|---|
| development toward candidate N | `YEAR.0rcN.dev0` | none | `YEAR.0.0` |
| release candidate N | `YEAR.0rcN` | `YEAR.rcN` | `YEAR.0.0` |
| release | `YEAR.MONTH` | `YEAR-MM` | `YEAR.MONTH.0` |
| development after a release | `YEAR.MONTH.1.dev0` (or the next candidate) | none | `YEAR.MONTH.1` |
| bug-fix release | `YEAR.MONTH.PATCH` | `YEAR-MM-PATCH` | `YEAR.MONTH.PATCH` |

- The month of a release is only known when it is published: a candidate uses month `0`, so
  that it sorts before the release whatever its month:
  `2026.12.1 < 2027.0rc1.dev0 < 2027.0rc1 < 2027.0rc2.dev0 < 2027.0rc2 < 2027.2`.
- `.devN` marks the commits between two tags: two different states of the code never carry
  the same version. The tagged commit sets the version without `.devN`, the next commit sets
  the next `.dev0`.
- pip and conda install a pre-release (`rc`, `.dev`) only when asked (`pip install --pre`;
  conda-forge publishes candidates under the `rc` label).
- CMake only knows numbers: `MAJOR_VERSION.MINOR_VERSION.PATCH_VERSION` is the numeric part
  of the version, while `SICONOS_VERSION` is the full version (python package, scripts,
  documentation, CMake package directory `lib/cmake/siconos-<version>`).

## History

- 4.5.0 (March 2024), then candidates `2026.rc1`, `2026.rc2`, `2026.rc3` (still numbered 4.5.0
  internally) and the first calendar release `2026-11` (`2026.11`).
- `2026-12` (`2026.12`), bug-fix `2026-12-1` (`2026.12.1`).
- Next: `2027.0rc1.dev0` on `main` (CvodeOSI instead of LSODAR/HEM5, no Fortran), toward the
  candidate `2027.rc1`.
