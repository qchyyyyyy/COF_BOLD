# Verification of the v2.1 manuscript-alignment amendment

Prepared and checked on 10 December 2026. These are software and document
checks, not a rerun of the manuscript cohorts or a new biological experiment.
The original v2 archive and current source manuscript remain unchanged.

## Checks performed

- **Python:** 27 tests pass, with zero failures or skips (20 inherited tests
  and seven amendment tests). The additions check participant pairing,
  contrast reversal, Holm correction, missing-condition rejection,
  sample-SD group maps, signed method/motif ordering, the complete ED9 command
  on synthetic MAT files, fresh-output protection, and every figure-map path.
- **MATLAB R2025b:** the namespaced ED4a solver and derivative functions
  produce bitwise-identical arrays to the archived adopted functions on
  synthetic inputs. Temporal surrogates preserve the Fourier amplitude
  spectrum for both odd and even time-series lengths. A synthetic file-based
  run of the descriptive ED4a entry point passes count and probability checks.
- **MATLAB static analysis:** no syntax errors in the amendment MATLAB files.
  The recovered ED10 reference retains historical performance/unused-variable
  warnings. Static parsing does not validate its historical data handling.
- **Source packaging:** SHA-256 inventory, Python parsing, public file-layout
  checks, forbidden binary/data-extension checks and private-path/credential
  pattern checks; archive entries are read back against their source bytes.
- **Manuscript alignment:** all six main figures and 12 extended-data figures
  have entries, grouped into 20 rows in `FIGURE_MAP.json`. Source and draft
  document hashes distinguish the manuscript inspected from later changes.

The amendment Python environment is recorded in
`TEST_ENVIRONMENT_AMENDMENT.json`. `TEST_ENVIRONMENT.json` and most of
`VERIFICATION.md` record the earlier v2 preparation; they are not claims that
all of those checks were repeated in December. Run the public Python checks
from the repository root with `python -m pytest tests/python -q`.

## What remains outside these checks

No real participant imaging, hospital data, cohort statistics, model training
or cluster job was run for this amendment. The ED7f participant workflow was
checked against its adopted source and parsed, but not executed on a full
participant dataset in this task. Its aggregate input hashes/cohort ordering
must be supplied by an authorised user.

ED7c's historical `time_r` producer and the source of its displayed statistical
annotations remain unresolved. ED10's located temporal source is supplied as
a reference; its final caches, demographic alignment and very small displayed
P values/stars remain unverified. Exact raw-MEG producer provenance, the
frozen local behaviour-cache producer, original RNN seeds and other external
inputs retain the boundaries in `MANUSCRIPT_MAP.md`.

Source availability plus synthetic parity is not a claim of complete
raw-data-to-figure reproduction. Hospital access arrangements are not asserted
in this archive.
