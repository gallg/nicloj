# Changelog

All notable changes to nicloj are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and releases are
numbered as in [semantic versioning](https://semver.org/spec/v2.0.0.html). The
version itself lives in `build.clj`; the reasoning behind the code is in
[`progress/`](progress/README.md).

## [0.1.5] - 2026-12-01

First release. NIfTI-1 and NIfTI-2 reading and writing in Clojure and Java,
validated against nibabel in both directions: nicloj must match nibabel field
by field and voxel by voxel on a nibabel-generated corpus, and nibabel must
read back everything nicloj writes with exactly equal voxels.

### Added

- NIfTI-1 (348-byte) and NIfTI-2 (540-byte) headers in either byte order, as
  one `.nii[.gz]` file or a `.hdr`/`.img[.gz]` pair, with header extensions
  carried through and `vox_offset` recomputed to match.
- Voxels for `uint8`, `int8`, `int16`, `uint16`, `int32`, `uint32`, `int64`,
  `uint64`, `float32` and `float64`, held at their on-disk width and read on
  first use; `int64`/`uint64` past 2^53 survive a same-type round trip bit for
  bit.
- qform, sform and the centred Analyze fallback; voxel-to-world and
  world-to-voxel mapping; the orientation toolkit including
  `as-closest-canonical`.
- Whole-image operations: `squeeze-image`, `concat-images`, `four-to-three`,
  `slice-image` (cropping and subsampling, or an integer past the third axis to
  drop it) and `load-slab` for reading a range of the last axis off disk.
- Resampling an image onto another voxel grid, nearest-neighbour or linear
  (`resample-from-to`, `resample-to-output`).
- `save` with `:dtype`, `:version` and `:scaling` (`:auto`, `:keep` to rewrite
  a loaded file's stored voxels and scalers untouched, or an explicit
  `[slope inter]` pair).
- Voxel arrays and their views print like numpy arrays, abbreviating long axes
  instead of spilling the volume into the REPL.

### Fixed

- `apply-orientation` raised `NullPointerException` on an orientation holding a
  dropped (`nil`) axis; it now reaches `axisPermutation`'s `NiftiError`, as
  `inv-ornt-aff` already did.
- `load-slab` accepted an empty range, returning a zero-length axis that would
  have been written as `dim = 0`.

Everything else found while building the library — silent truncation in
`from-bytes`, a `uint64` clamp that wrapped to zero, `:keep` writing the wrong
voxels, one-sided gzip resolution for a pair — was fixed before this release,
and each one is recorded in [`progress/07-log.md`](progress/07-log.md).
