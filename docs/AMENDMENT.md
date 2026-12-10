# Manuscript alignment amendment, v2.1

Prepared 10 December 2026 from the immutable v2 commit
`cbda96703a84c19d74606dcc069dcd1ff2801e9f`. These amendments are included in the current default branch. The frozen v2 commit remains available in Git history. Version 2.1.1 updates the public landing page and manuscript metadata to the author-revised submission; scientific source files are unchanged from the verified v2.1 archive.

## Adopted panel entry points

### ED4a: temporal-phase descriptive example

```matlab
setup('extended_data');
ed4a_temporal_example('/path/to/private/ed4a.json');
```

Copy `configs/extended_data/ed4a.example.json`. The signal MAT contains
`data.BrainImg_lh`; the coordinate MAT contains `cii_mask_left`. The paper's
example was selected as the first sorted member of the frozen surrogate
cohort before inspecting the result. Its identifier is not distributed.
Reproduction of that particular image needs that authorised example input;
another participant is a new illustration. The entire time series is
temporally randomized before selecting signal frames 201:301. Velocity
frames 11:90 are retained. There is no spatial FFT. The solver/helper copies
use `ed4a_` names to preserve the adopted historical argument order and avoid
shadowing the shared estimator. The output has probability-per-bin arrays
and descriptive variances. No pooled F-test is used for this panel.

`surrogate_historical_summary` remains a historical comparison, not the
producer of current ED4a. Historical example identity/seed gaps apply to
that old example, not to the recorded 2026 replacement seed.

### ED4e: paired participant surrogate comparison

```matlab
setup('rest');
c=jsondecode(fileread('/path/to/private/ed4e.json'));
rest_surrogate_metrics(c);
```

Use `configs/extended_data/ed4e.example.json`. This existing v2 function
performs 10,000 within-participant sign flips, plus-one Monte Carlo P values,
and BH across 16 comparisons (four motifs by four metrics), seed 20260709.
Keep the frozen 1,074-participant cohort. Check that all 16 output `n`
values equal 1,074 before matching the paper; missing subjects must not be
silently accepted. Cached subject-metric MAT files and their corresponding
imaging inputs remain external. No new inference is introduced here.

### ED7f: continuous current-definition method maps

```matlab
setup('extended_data');
ed7f_participant('/path/to/private/ed7f_participant.json',1);
```

The participant configuration specifies the same ordered 1,083 participants,
current preprocessed signal, events and templates as the COF/BOLD task maps.
`data_root/templates` must contain the files required by
`load_cortical_atlas('HCPex_22',...)`. Run each index once with a fresh output
destination. Outputs contain participant identifiers and must stay private.
The adopted OF/PG pipeline uses no temporal trimming, z-normalized smoothed
divergence and curl of unit velocity, positive/negative half-wave rectification,
and GLS AR1 with `[intercept, 2-back, 0-back]` and contrast `[0,1,-1]`.

```sh
python -m analysis.extended_data.method_maps --config /path/to/private/ed7f.json
```

`participant_files_csv` contains `Subject,path`, in the original index order;
each MAT has `index,subject,cope` with `cope` shaped 45,990 x 4 x 2. The
geometry NPZ is produced by `analysis spatial-geometry`. The Fig. 2 maps MAT
contains `mask` and `maps`; BOLD uses `maps[:,:,3,2]` in Python indexing.
The external COF MAT contains `cohens_d` (45,990 x 3 x 4), selecting contrast
index 2. OF/PG group maps use mean COPE divided by sample SD plus machine
epsilon, then the existing surface-area-weighted MMP360 operator is applied.
Correlations are signed Pearson r over 360 parcels, not 1,083 independent
correlation samples. Cohort identity for the aggregate COF/BOLD arrays must
be established from their external source manifests; numeric shapes alone
cannot verify the cohort. Pin supplied files through `input_sha256`.

Only the descriptive 3 x 4 matrix shown in ED7f is produced. The main-text
spatial tests and their distinct Holm12 family remain in `analysis.spatial`.
The old `time_r` input required by ED7c is not used for ED7f.

### ED9b/d/f: adopted paired inference

```sh
python -m analysis.extended_data.reward --config /path/to/private/ed9.json
```

The config preserves 629 input participants, the common-block-order selection
of 626, 269 frames and ten-frame trimming at each end. Required files are
`tfMRI_GUESSING_AP_EVs.mat` (`Events,Stim_Type_subs`),
`tfMRI_GUESSING_AP_SubList.mat`, and
`task-tfMRI_GUESSING_AP_{numPattern,sizePattern,orderParam}_global_LR_COF.mat`.
PQ/PS fields are `Num`/`Size` followed by `Source,Sink,CCVortex,CVortex`;
OP is `order_param_global`. Source arrays inherit the SubList ordering.
The sign-flip/whole-participant-bootstrap numerical kernel is retained
verbatim from the adopted analysis: seed 20261153, 99,999 flips, 9,999 bootstrap
draws and Holm across 27 comparisons. The unadopted alternative cohorts and
independent-Welch sensitivity are excluded. HCP-D family identifiers were
unavailable; these are participant-paired, not family-adjusted, tests.

## Verification and limits

See `VERIFICATION_AMENDMENT.md` for checks performed on this prepared archive.
No manuscript cohort or new biological experiment is rerun by packaging.
The source mapping records original hashes and changed interfaces. Historical
v2 documentation is superseded where it attributed current ED4a, ED7f or ED9
to old analyses. Raw MEG producer provenance, the frozen local-behaviour
cache producer, historical ED7c `time_r`, and other explicitly identified
external inputs remain unresolved; this amendment does not certify complete
raw-data-to-figure reproduction.

## ED10 temporal source reference

`matlab/workflows/extended_data/ed10_temporal_reference.m` preserves the located original temporal partial-correlation section, including its historical paths, pooled block-accuracy Box–Cox call and covariate row handling. It is a reference, not a verified portable workflow. Its zero-accuracy exclusion, event-index expression and demographic ordering must be reconciled to the exact figure inputs before claiming end-to-end reproduction. The displayed ED10c/d tiny P values and stars have not been traced or validated by this packaging. The current caption reports temporal PQ correlations and PS/OP; no BOLD/FC panel is implied by its historical title.
