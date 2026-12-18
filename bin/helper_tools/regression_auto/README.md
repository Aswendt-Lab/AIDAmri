# Allen mouse nuisance regression and specificity

**In progress** — Mouse-specific nuisance regression and physiology comparisons are under evaluation.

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
The original nuisance arm retains all defaults. The separate-tissues option
uses one standardized PC per tissue and motion high-passed like BOLD.
Subject hashing gives 12 tuning and 12 distinct evaluation animals. Each set
contains six scans at each tested duration. The grid minimizes mean absolute
S1–ACA while limiting mean S1 decrease to 10% of the absolute baseline mean.
The fallback is 25% subtraction. Tuning stores full-fit images for linear
interpolation. Evaluation stores whole volumes at the selected fraction.
The single-run equivalent is Run_Mouse_Regression.py with --separate-tissues
and --subtraction-fraction set to the selected value. These are exploratory
variants. The main open-dev workflow and nuisance defaults are unchanged.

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
* Both branches drop five frames, omit slice timing correction, and use stock SUSAN smoothing and a 100 s high-pass. The nuisance model uses two combined WM/CSF principal components from pre-smoothing RGRthres with matching high-pass, plus slice-wise Rz, Tx and Ty (0.01–0.20 Hz). It subtracts half the ordinary least squares fit and preserves the voxel mean. Voxels outside the eligible brain mask are unchanged. The diagnostic correlations in regression_qc.json omit 30 s at each edge and use the mask. Use report.html for all-frame atlas comparisons.
* Recorded physiology uses the existing getSingleRegTable and regress model. FSL removes columns 1, 2, 7, 9, 11, 12 and 13 (respiration, its derivative, Rz, Ty and polynomial drift). Cardiac regressors enter the design but are not selected for removal. The legacy motion table starts at row zero while BOLD and triggers skip five volumes. This is a comparison with that implementation, not a ground truth. Inspect waveform quality, seed coverage and registration. Loss of both correlations can indicate signal loss.
