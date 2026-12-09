# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.1.0] - 2026-12-09
### Added
- `extract_hotspot_mutations --hotspots HOTSPOTS_TSV`: extract MAF variants matching a
  list of known hotspot variants instead of applying the recurrence (`-m`) filter.
  Required columns: `Chromosome`, `Start_Position`, `Reference_Allele`,
  `Tumor_Seq_Allele2`; optional: `End_Position`. Listed variants absent from the MAF
  are reported in a warning.
- Tests for the header-only variant file in `mpileup_variant_filter` and
  `update_maf_variants`.

### Changed
- `mpileup_variant_filter` always writes the variant file: header-only when no
  variant needs adding or removing, instead of writing no file. `update_maf_variants`
  treats a header-only file as nothing to update and returns the MAF unchanged.

### Fixed
- `check_mpileup_samples_from_maf`: MNP (DNP/TNP/ONP) counts now come from the
  limiting position (fewest ALT reads) instead of the mean across positions. The mean
  halved the count for samples carrying only one base of the MNP and let a single
  noise read at another position turn an SNV carrier into an apparent MNP.
- `check_mpileup_samples_from_maf`: a sample with no MAF call for a variant but a MAF
  call for an overlapping variant (e.g. the DNP covering an SNV) is reported with
  `Var_in_MAF` and `Status` `OVERLAPS_MAF_CALL` instead of `ABSENT_FROM_MAF` /
  `FALSE_NEGATIVE`.
- `mpileup_variant_filter`: false negatives are resolved per tumour before being
  written, keeping at most one call per locus. A candidate overlapping an existing MAF
  call is not added, and of overlapping candidates the longest (then best-supported)
  is kept, so a DNP and its constituent SNV are no longer both added.
- Docker builds: moved base image from `python:3.11-slim-bullseye` to
  `python:3.11-slim-bookworm`. Debian bullseye is end-of-life and its security
  packages now return 404, failing `apt-get install` (exit code 100).
- Docker build: pinned `pipx` to 1.7.1 in `Dockerfile`. pipx 1.19.3 fails to
  install poetry into the pre-created, `admin`-owned `/opt/pipx`.

## [1.0.3] - 2026-03-04
### Fixed
- Corrected VAF rounding by recalculating `Alt_Perc` from mpileup counts.

### Added
- Added tests covering the VAF rounding behavior.

## [1.0.2] - 2025-07-21
### Added
- Added support for `samtools` (v1.14)

## [1.0.1] - 2025-03-31
### Changed
- Reorganised CLI to use a single entrypoint under `fur_hotspot_mutations`
  - e.g. `fur_hotspot_mutations --version`
- Previous scripts now have a CLI sub command:
  - `fur_hotspot_mutations extract_hotspot_mutations --help`
  - `fur_hotspot_mutations mpileup_variant_filter --help`
  - `fur_hotspot_mutations update_maf_variants --help`
  - `fur_hotspot_mutations check_mpileup_samples_from_maf --help`
- Small changes to make tests more portable
- Logging level can now be controlled from the CLI

### Added
- More portable public Docker image as `Dockerfile.public` with supporting CICD changes

## [1.0.0] - 2025-03-12
### Added
- Initial publication prep for Hotspot insepction tool used in Felis Catus FUR project.

## [0.1.0] - 2024-11-13
### Added
- Initial project setup using the template from [example-python-cicd](https://gitlab.internal.sanger.ac.uk/team113sanger/common/example-python-cicd).
