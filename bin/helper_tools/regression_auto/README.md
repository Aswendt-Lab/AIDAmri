# Allen mouse nuisance regression and specificity

**In progress** — Mouse-specific nuisance regression and physiology comparisons are under evaluation.

## Integrated activity stage

[3.3_fMRIActivity](../../3.3_fMRIActivity/README.md) now automatically uses
nuisance regression without a matching recording. Force it with
`--func-regression nuisance`. Its default matches the 100 s high-pass across
BOLD, motion and tissue signals (`joint1-hp-75`). The standalone options
below retain the original mouse optimization settings. For a fresh standalone
baseline use `--func-regression none --func-temporal-filter highpass`.
The helper checks the activity-stage processing marker when present to avoid
fitting twice. Check the provenance of older unmarked data manually.

## Try the bundled example

From the repository root, run `python bin/helper_tools/regression_auto/examples/verify.py`
with NumPy, SciPy, nibabel and Matplotlib installed. This checks the default
regression and report on [one processed 105-frame acquisition](examples/README.md).
Scaled 16-bit storage keeps the input at 16.07 MiB. On this scan, all four
correlations agreed with the original within 0.000016. Ten near-zero voxels
outside the scored regions became constant.

For the full-precision cohort, open [the offline HTML report](validation/report.html)
locally with its figures directory or download the [aggregate CSV](validation/summary.csv).
The report covers 64 acquisitions from 59 mice. The paired plots below show the
default by acquired frame count.

![Default preset paired S1, ACA and contrast results by duration](validation/figures/joint1-bp-75.png)

## Fixed mouse presets

Run from the repository root with Python, NumPy, SciPy and nibabel. Set
`baseline` to the processed **without-physio** root and `out` to a separate
directory. Use a fresh output directory per model. The runner refuses to
overwrite existing scan outputs.

```sh
helpers=bin/helper_tools/regression_auto
python "$helpers/Run_Mouse_Regression.py" "$baseline" "$out/joint1-bp-75"
python "$helpers/Run_Mouse_Regression.py" "$baseline" "$out/joint1-hp-75" --preset joint1-hp-75
python "$helpers/Run_Specificity_Report_Regression.py" -i "$baseline" \
  --nuisance-root "$out/joint1-bp-75" -o "$out/report-75"
```

**`joint1-bp-75` is the standalone default.** Each preset in the tables below
applies a fixed model to every scan, regardless of duration. The number after
`joint` counts principal components pooled across standardized WM and ventricular
CSF signals from pre-smoothing RGRthres with a 100 s high-pass. The middle code
controls only slice-wise motion (Rz, Tx, Ty). `bp` detrends and band-passes at
0.01–0.20 Hz, while `hp` uses the BOLD-matched 100 s high-pass. The final number
is the percentage of the **combined** motion and tissue OLS fit subtracted.
By default, the runner preserves voxel means and leaves voxels outside the eligible mask
unchanged. It uses no recorded physiological waveform.

Select any named configuration with `--preset`. The previous default is
`joint2-bp-50` (N0). Both historical comparison drivers explicitly retain N0.
The earlier N1 analysis selected different settings across mice. The five
fixed candidates below remove that selection step.

`--components` and `--subtraction-fraction` override individual values.
`--ridge` and `--tissue-source sfrgr` change the fitted model. The separate
`--separate-tissues` mode uses one PC per tissue, high-passed motion and 50%
subtraction by default and cannot be combined with `--preset`. Check each
`regression_qc.json` for the effective preset (`custom` if no preset matches),
filter and fitted settings. See [processed inputs](#existing-processed-mouse-data)
for required files.

## Optional 0.20 Hz BOLD low-pass

**Off by default.** To reproduce the final filtering step with the default
`joint1-bp-75` fit, use fresh output directories.

```sh
helpers=bin/helper_tools/regression_auto
python "$helpers/Run_Mouse_Regression.py" "$baseline" "$out/joint1-bp-75-lp200" \
  --bold-lowpass-hz 0.20
python "$helpers/Run_Specificity_Report_Regression.py" -i "$baseline" \
  --nuisance-root "$out/joint1-bp-75-lp200" -o "$out/report-75-lp200"
```

The runner uses the upstream SFRGR high-pass and applies no further high-pass.
After nuisance subtraction, a fourth-order Butterworth low-pass runs forward
and backward with 15 frames of odd padding at each end. It preserves voxel
means and covers the whole volume, including voxels outside the regression
mask used in full atlas averages. Use finite, uniformly sampled images with
accurate TR metadata and TR below 2.5 s. Only 0.20 Hz is supported.

The output ends in `_nuisance-regressed_lp200mHz_bold.nii.gz`. The fitted
regressors and regression-only variance estimate stay unchanged. QC reports
the filter and computes denoised correlations on the final image. The HTML
report compares the upstream baseline with the final image, so changes include
both steps. To include both corrected outputs in the same report, run

```sh
python "$helpers/Run_Specificity_Report_Regression.py" -i "$baseline" \
  --nuisance-root "$out/joint1-bp-75" --alternative-root "$out/joint1-bp-75-lp200" \
  --alternative-name "Final 0.20 Hz low-pass" -o "$out/report-bandwidth"
```

Compare the two corrected values within each scan to isolate the filter effect.

Across 64 acquisitions from 59 mice, adding the low-pass raised mean S1–S1
from 0.3484 to 0.3898 and S1–ACA from 0.1219 to 0.1668. Specificity changed
by −0.0035 (paired 95% bootstrap interval −0.0364 to +0.0285). The higher
bilateral correlation came with greater temporal autocorrelation and no clear
specificity gain. The result varied by duration and edge trimming. See the
[mouse nuisance optimization report](Mouse_Nuisance_Optimization.md) for
matched baselines, candidate selection, sensitivity analyses and limitations.

## Matched SUSAN results and limitations

All five fixed candidates used the same Linux 2D SUSAN baseline for 64 acquisitions
from 59 mice (TR 1.42 s). Pearson correlations use all retained frames after
discarding five volumes. We averaged scans within mouse and then across mice.
Changes are relative to the baseline group means. Contrast is S1–S1 minus
left S1–right ACA.

| Model | S1–S1 r | S1–ACA r | Contrast | Change S1–S1 / S1–ACA | Both targets / 45 | Negative ACA / 59 |
|---|---:|---:|---:|---:|---:|---:|
| Baseline | 0.3840 | 0.1957 | 0.1883 | — | — | 9 |
| `joint1-bp-75` | 0.3484 | 0.1219 | 0.2265 | -9.3% / -37.7% | 9 | 8 |
| `joint1-bp-100` | 0.3346 | 0.0992 | 0.2355 | -12.8% / -49.3% | 7 | 12 |
| `joint1-hp-75` | 0.3509 | 0.1297 | 0.2213 | -8.6% / -33.7% | 8 | 10 |
| `joint2-hp-50` | 0.3583 | 0.1467 | 0.2116 | -6.7% / -25.0% | 7 | 12 |
| `joint3-bp-50` | 0.3409 | 0.1340 | 0.2070 | -11.2% / -31.5% | 6 | 13 |
| `joint2-bp-50` (N0) | 0.3536 | 0.1431 | 0.2105 | -7.9% / -26.9% | 8 | 12 |

The exploratory targets allow ≤20% bilateral S1 loss and require ≥40% ACA
reduction with nonnegative final ACA. Only 45 mice had positive baseline
correlations for both measures. Among the five candidates, the default had
the most individual successes and fewest negative ACA values. Its pooled
37.7% ACA reduction fell short of 40%. Only `joint1-bp-100` met both targets
on pooled means. It also removed more bilateral S1 signal.

**Change by acquired frame count** (S1–S1 / S1–ACA), with scans and mice in
each group. Some mice contributed to multiple groups.

| Preset | 105 (47 scans, 45 mice) | 355 (14 scans, 14 mice) | 500 (3 scans, 3 mice) |
|---|---:|---:|---:|
| `joint1-bp-75` | -2.5% / -23.2% | -20.9% / -60.6% | -50.2% / -66.1% |
| `joint1-bp-100` | -3.4% / -28.3% | -30.7% / -83.1% | -57.7% / -81.3% |
| `joint1-hp-75` | -1.9% / -16.1% | -19.4% / -62.2% | -51.8% / -66.1% |
| `joint2-hp-50` | -2.9% / -17.8% | -11.0% / -35.7% | -33.2% / -39.9% |
| `joint3-bp-50` | -6.0% / -24.2% | -20.2% / -42.3% | -32.3% / -42.8% |

**No fixed candidate met both targets across all durations.** At 105 frames
ACA reduction was insufficient. At 355 frames only `joint1-hp-75` passed.
At 500 frames all candidates lost over 30% of bilateral S1. With only three
mice in that group, duration and cohort effects are hard to separate.

The same cohort informed candidate selection, so these estimates need
independent validation. Specificity is a proxy. Lower ACA correlation alone
cannot establish neural signal preservation or physiological noise removal.
Check registration, tissue masks and negative correlations on new data.
Keep smoothing identical across arms. A median-filter fallback changes the
baseline and makes cross-platform comparisons unreliable. The masked QC
correlations omit 30 s at each edge and differ from the all-frame report.

## Matched stock batch and exploratory mouse comparison

Use this path when testing the exact open-dev batch implementation. The older
Bruker pilot below calls individual modules directly and serves a different purpose.
Use Python 3.11 or later with the open-dev processing dependencies, scipy, nibabel,
Pillow and matplotlib. Ensure FSL and NiftyReg are on PATH and that python
resolves to the same environment as the driver. Run from the repository root.

```sh
helpers=bin/helper_tools/regression_auto
# prior contains the prepared acquisition inventory and converted inputs.
# out must be a new directory outside the raw data.
python "$helpers/Run_Matched_Batch.py" "$prior" "$out/batch" --cores 5
python "$helpers/Mouse_Comparison.py" "$out"
python "$helpers/Matched_Report.py" "$out"
```

The matched driver uses the previous T1 Baseline preparation layout. It reads
inventory.csv and recordings.csv, selecting complete three-condition entries
with verified timing and expected trigger counts. It requires the original
unsmoothed *EPI and *T2w NIfTI/JSON pairs in without_physio/sub-*/ses-*/func
and anat, and corresponding I32 files in with_physio/sub-*/ses-*/func/rawMonData.
These inputs were already converted and oriented. Check the prescribed volume
counts against the Bruker method before using a new inventory. This test assumes
20 sequential slices without reversed order. Never use trimmed acquisitions.
The experiment needs at least 12 distinct animals at each of 355 and 105 frames,
with disjoint sets. For arbitrary datasets use the standalone methods below.

Each group has two independent processing roots. Stock batchProc.py processes
anat once and the resulting anatomy is duplicated into the recorded arm.
Both run batchProc.py -t func with stock options. Only with_physio/Physio
contains named copies of the input recordings. See each matched.csv for original
names, lookup aliases and SHA-256 digests. Both anatomy and functional logs stay
with their group. Stop if a command, file match or verification fails.
Use a fresh output directory when changing input data, settings or code.
Completed secondary scores are cached by path. For a copied workflow outside
the repository, pass --bin /path/to/AIDAmri/bin to both processing scripts.

Mouse_Comparison.py writes derivatives separately from batch results.
The aligned arm replaces only motion rows in copies of the stock tables,
then calls AIDAmri regress.startRegression with its existing settings.
The original nuisance arm uses `joint2-bp-50`. The separate-tissues option
uses one standardized PC per tissue and motion high-passed like BOLD.
Subject hashing gives 12 tuning and 12 distinct evaluation animals. Each set
contains six scans at each tested duration. The grid minimizes mean absolute
S1–ACA while limiting mean S1 decrease to 10% of the absolute baseline mean.
The fallback is 25% subtraction. Tuning stores full-fit images for linear
interpolation. Evaluation stores whole volumes at the selected fraction.
The single-run equivalent is Run_Mouse_Regression.py with --separate-tissues
and --subtraction-fraction set to the selected value. These are exploratory
variants. The main open-dev workflow is unchanged.

Open report.html together with its adjacent folders. scores.csv contains
per-run scores and relative paths. Rebuild plots with Matched_Report.py on
the output root. A local interpretation.html fragment, when present, supplies
study-specific interpretation. Remove that fragment before analyzing changed
data. The detailed matched plots use old for original nuisance and new for
stock physiology in their comparison CSV files.


This experimental workflow compares three versions of each resting-state scan on the native EPI grid. It does not tune parameters. The same slice-wise MCFLIRT output is used for both AIDAmri processing runs. One omits physiological regression. The other requires a matching recorded I32 file. Only the first run supplies the input to the nuisance model.

## Bruker pilot

Run from the repository root in an AIDAmri environment with FSL (including fsl_regfilt), NiftyReg, Nipype, NumPy, SciPy, nibabel, Matplotlib, OpenCV, progressbar33 and tqdm. Use the BrkRaw loader with get_niftiobj (brkraw/bruker revision e27c5039c9c3a84ce7cd19c9627360e5a31b4ebc). Set FSLDIR and put the executables on PATH. Use a new output directory outside the raw tree.

```sh
helpers=bin/helper_tools/regression_auto
python "$helpers/Run_Mouse_Pilot.py" "$HOME/Downloads/GV-Baseline" "$HOME/GV-Allen-pilot" --workers 2
```

The converter expects one Bruker RARE and one EPI series per study, reconstruction 1, sequential slices, and a 1 kHz recording at `physio/<study>/<study>.PHYSWAV.<EPI scan>.I32`. LIP is preserved. LSA images are flipped to LIP with an affine update and reverse mapping of the acquired slice triggers. Check the study identifiers in inputs/studies.csv. Each study is treated as an independent animal in this pilot. For longitudinal data, use a manifest with the correct animal and session identifiers.

The pilot runs MICO and BET on T2, median projection and BET on EPI, affine and nonlinear registration of NP_template_sc0 to T2 (3 mm control points, Jacobian weight 0.3), then rigid T2 to EPI. Both label maps use nearest-neighbor interpolation at each step. Inspect qc/01_registration.png, qc/02_recordings.png and qc/coverage.csv before interpreting the report. Coverage is the fraction of seed voxels with variable signal or eligible for nuisance regression. Peak counts use the existing detector. The strongest 0.6–4 Hz respiratory frequency from a Welch spectrum (16 s segments) provides an independent waveform check. For visual review the report flags parcel medians at or below three times the whole-volume median. This is a heuristic for these magnitude images, not a calibrated SNR or an exclusion criterion. For 3–30 animals the three-arm report recalculates both effects with each animal left out in turn. The before-regression panel and qc/preprocessing.csv compare the same retained frames and native parcels at conversion, after slice motion correction, after masking and smoothing, and after normalization and temporal filtering. Shared slow drift can inflate unfiltered correlations. The overlays show selected slices, not a validation of every voxel.

Outputs include motion, registration, baseline, physio and nuisance directories, pairs.csv and **report/report.html**. Keep the report folder together for links to images and tables. Add `--resume` only for an interrupted run with identical code, inputs and settings. Completed stages are reused by path. Use a new output root if anything changed.

## Existing processed mouse data

Use unregressed AIDAmri output in `sub-*/ses-*/func` with native paired *_SFRGR and *_RGRthres images under regr, the EPI BET mask, both split annotations, TR metadata and the original per-slice MCFLIRT .par files. Check that the input was processed without physiological regression. File names alone cannot establish this.

```sh
python "$helpers/Run_Mouse_Regression.py" "$baseline" "$nuisance"
python "$helpers/Run_Specificity_Report_Regression.py" -i "$baseline" --nuisance-root "$nuisance" -o "$report"
```

For arbitrary locations, use a CSV with subject, session, before_file, after_file and atlas_file, optionally alternative_file for every scan. Paths can be relative to the CSV. To regenerate all pilot plots without preprocessing, set root to the pilot output directory and run

```sh
python "$helpers/Run_Specificity_Report_Regression.py" --manifest "$root/pairs.csv" \
  --alternative-name "Recorded physio" --qc-dir "$root/qc" -o "$root/report"
```

The report uses all retained frames. Mean slope is the paired change in Pearson r averaged within animal then across animals. Contrast is bilateral S1 minus left S1 to right ACA. The exploratory targets are at most 20% S1 loss and at least 40% ACA reduction with nonnegative final ACA r. Percentage changes require positive baselines. These inherited thresholds have not been validated in mice. Use --labels, --max-s1-loss and --min-aca-reduction to change report parameters. The label option only affects scoring.

## Model and interpretation

* The reduced Allen map `lib/annoVolume+2000_rsfMRI.nii.gz` becomes *Bet_AnnoSplit_parental. Barrel-field S1 labels are 329 and 2329. Right ACA is 2031. White matter includes corpus callosum (776, 2776) and corticospinal tract (784, 2784).
* The reduced map lacks ventricular labels. The detailed `lib/ARA_annotationR+2000.nii.gz` becomes *Bet_AnnoSplit. Ventricular labels 81, 129, 145 and their +2000 counterparts are accepted for CSF only where the reduced map is zero. Ventricular voxels are excluded from WM. Inspect wm_used and csf_used for partial volume and misregistration.
* Both branches drop five frames, omit slice timing correction, and use stock SUSAN smoothing and a 100 s high-pass. The historical pilot uses `joint2-bp-50`. Use report.html for all-frame atlas comparisons.
* Recorded physiology uses the existing getSingleRegTable and regress model. FSL removes columns 1, 2, 7, 9, 11, 12 and 13 (respiration, its derivative, Rz, Ty and polynomial drift). Cardiac regressors enter the design but are not selected for removal. The legacy motion table starts at row zero while BOLD and triggers skip five volumes. This is a comparison with that implementation, not a ground truth. Inspect waveform quality, seed coverage and registration. Loss of both correlations can indicate signal loss.
