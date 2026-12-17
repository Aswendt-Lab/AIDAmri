# AIDAmri Helper Tools

Utility scripts for AIDAmri data preparation, file cleanup, quality control,
atlas-volume summaries, and small batch support tasks.

Most scripts are intended to be run from this directory or from the pipeline
environment so that relative paths to `lib/` resources resolve as expected.

## Overview

| Script | Purpose |
| --- | --- |
| `DistributeStrokeMasks.py` | Propagate existing stroke masks across subject timepoints with NiftyReg `reg_resample`. |
| `MRI_files_summarizer.py` | Create a CSV inventory of NIfTI files found below `**/brkraw/*.nii.gz`. |
| `ReorientBatch.py` | Reorient NIfTI files to a target orientation while mirroring the input folder tree. |
| `adjustbvecRep.py` | Repeat DWI `.bval` and `.bvec` sidecars to match the number of image volumes. |
| `batch_qc_reports.py` | Python helper module for project-level BET, registration, and corpus callosum HTML QC reports. |
| `batch_multiverse_qc_reports.py` | Registration and corpus callosum QC reports for corrected Multiverse SIGMA-space outputs. |
| `crop_T2.py` | Crop T2-weighted images in x/y using FSL through Nipype and write quick-look PNGs. |
| `fieldmap_json_edit.py` | Populate BIDS fieldmap JSON `IntendedFor` entries for DWI and functional files. |
| `getAtlasRegionSize_BIDS.py` | Compute per-annotation atlas region volumes in BIDS-style folder trees. |
| `getAtlasRegionSize_noBIDS.py` | Compute aggregate atlas region volumes for non-BIDS T2w folders. |
| `plot_sourcedata_niftis.py` | Generate per-session NIfTI mosaic PNGs and an HTML QC report. |
| `remove_carets_spaces.sh` | Remove spaces and caret (`^`) characters from a plain-text file. |
| `Reset_proc_folder.py` | Safely reset processing stages using runtime-generated output manifests. |
| `reset_naming.py` | Clean Bruker `subject` files before PV-to-NIfTI conversion. |

## Dependencies

The scripts use a mix of Python packages and external neuroimaging tools:

- Python packages used across the tools: `nibabel`, `numpy`, `pandas`,
  `matplotlib`, `scipy`, and `nipype`.
- FSL is required by `crop_T2.py` (`fslroi` via Nipype and optional `slicer`
  PNG generation).
- NiftyReg is required by `DistributeStrokeMasks.py` (`reg_resample` on
  `PATH`).
- The atlas region scripts expect lookup resources under the repository-level
  `lib/` folder, resolved relative to the current working directory:
  `lib/ABALabelsIDchanged.mat`, `lib/annoVolume+2000_rsfMRI.nii.txt`, and,
  when present, `lib/ARA_annotationR+2000.nii.txt`.

## Atlas Region Size

### `getAtlasRegionSize_BIDS.py`

Computes region-wise voxel counts and volumes for each matching annotation file
found recursively under a BIDS-style input folder. Results are written to:

```text
<inputFolder>/output_region_size/
```

Supported annotation patterns:

- `**/*_Anno_parental.nii.gz`
- `**/*_AnnoSplit_parental.nii.gz`
- `**/*_AnnorsfMRI.nii.gz`
- `**/*_Anno.nii.gz`
- `**/*_AnnoSplit.nii.gz`

Mask files are inferred by replacing the annotation suffix with
`_mask.nii.gz`. If a mask is missing, the script falls back to annotation
foreground voxels for brain volume.

Usage:

```bash
python getAtlasRegionSize_BIDS.py -i /path/to/input_folder
```

Outputs:

- One `.txt` and one `.mat` file per annotation.
- Parental outputs receive an additional `_par` suffix before the extension.
- Volumes use the forced voxel size `0.068359 x 0.068359 x 0.5 mm`.

### `getAtlasRegionSize_noBIDS.py`

Computes aggregate region-wise voxel counts and volumes for a non-BIDS T2w
folder.

Usage:

```bash
python getAtlasRegionSize_noBIDS.py -i /path/to/T2w_folder
```

Inputs and outputs:

- Parental input pattern: `**/*_AnnorsfMRI.nii.gz`
- Regular input pattern: `**/*_Anno.nii.gz`
- Paired masks are expected as `_mask.nii.gz`.
- Writes `region_size_mm_par.txt/.mat` and/or `region_size_mm.txt/.mat`
  directly into the input folder.
- Volumes use the forced voxel size `0.068359 x 0.068359 x 0.5 mm`.

## Bruker Subject File Cleanup

### `reset_naming.py`

Prepares Bruker raw data before PV-to-NIfTI conversion. The script recursively
finds files named `subject` below the input folder and edits them in place.

Main operations:

- Removes the first underscore in values following `##$SUBJECT_id=` and
  `##$SUBJECT_study_name=`.
- Replaces study-name values matching `baseline...` with `PT0`
  case-insensitively.

Usage:

```bash
python reset_naming.py -i /path/to/raw_data
```

### `remove_carets_spaces.sh`

Removes spaces and caret (`^`) characters from each line of a plain-text input
file, typically a Bruker `subject` file.

Usage:

```bash
bash remove_carets_spaces.sh /path/to/subject
```

Outputs are written in the current working directory:

- `subject_clean.txt`: cleaned lines with spaces and caret characters removed.
- `subject_orig.txt`: copy of the original input file.

Note: despite the historical script comments, the current implementation does
not remove underscores and does not overwrite the original `subject` file.

## Manifest-based Processing Reset

### `Reset_proc_folder.py`

The anat, dwi, func, and t2map stage scripts take a recursive snapshot of their
modality folder before processing and update a dataset-specific manifest when
the process exits. For example, `sub-01/ses-02/anat` uses
`.sub-01_ses-02_anat_aidamri_manifest.json`. Tracking also works when a stage script is
launched directly instead of through `batchProc.py`.

The reset helper deletes only files registered as newly created by stages after
the requested target phase. The available phases are `base`, `preprocessing`,
`registration`, `processing`, and `multiverse_output`, in that order. Resetting
to `processing` therefore removes outputs created by
`Create_multiverse_output.py` while preserving the regular processing results.
Standard BIDS sidecars matching `*_T2w.json`, `*_EPI.json`, `*_dwi.json`,
`*.bvec`, or `*.bval` and `*Stroke_mask.nii.gz` are not deleted.
Existing files that were modified are reported but
not deleted. Files without any manifest assignment are explicitly reported as
not managed and are preserved. Tracked directories are removed only when
empty. Before planning a reset, every existing folder of the selected mode must
contain its readable, correctly named manifest. For example,
`--mode anat` validates only `anat` folders and does not inspect manifests in
`dwi`, `func`, or `t2map`. A missing or invalid manifest in the selected mode
aborts the complete reset before anything is deleted.

Do not run a reset concurrently with preprocessing,
registration, processing, `Create_multiverse_output.py`, or `batchProc.py`.

At the end of every dry-run or applied reset, warnings and unmanaged files are
shown again in a consolidated summary grouped by subject, session, and mode.
Modified files and unmanaged files are listed with their full paths so the user
can inspect and handle them manually. Standard BIDS sidecars matching
`*_T2w.json`, `*_EPI.json`, `*_dwi.json`, `*.bvec`, or `*.bval` remain visible
in the detailed reset plan but are not repeated in the final summary.
In normal mode, individual `*Stroke_mask.nii.gz` paths remain visible in their
folder details but are omitted from the final summary. A single message near
the start reports how many selected modality folders contain preserved stroke
masks.

Use `--delete-unmanaged` only after reviewing a dry-run. It permanently deletes
files that are not referenced anywhere in the manifest. Files matching
`MUTED_SUMMARY_SUFFIXES` and `*Stroke_mask.nii.gz` are always protected from
this deletion. Other manually supplied masks, notes, and user data can still be
deleted. Unmanaged directories are never removed recursively: their files are
deleted individually and the directories are removed only when empty. A
directory containing a protected file is preserved.

```bash
python Reset_proc_folder.py --input /path/to/project \
  --mode anat \
  --phase preprocessing \
  --delete-unmanaged \
  --dry-run
```

Always inspect a dry-run first:

```bash
python Reset_proc_folder.py --input /path/to/project \
  --mode anat \
  --phase preprocessing \
  --dry-run
```

Apply the displayed plan interactively:

```bash
python Reset_proc_folder.py --input /path/to/project \
  --mode anat \
  --phase preprocessing
```

Use `--yes` only for an already reviewed automated invocation. Projects that
were processed before manifest tracking was introduced cannot be reconstructed
retrospectively. By default, their untracked files remain untouched.

## Reorientation

### `ReorientBatch.py`

Batch-reorients `.nii` and `.nii.gz` files under an input root while mirroring
the folder structure to an output root.

Key behavior:

- Uses the active NIfTI transform, preferring `sform` over `qform`, and falls
  back to `img.affine`.
- Reorients NIfTI data to a target orientation.
- Default interactive target is AIDAmri's `LIP`
  (`Left-Inferior-Posterior`) orientation.
- Copies non-NIfTI files unchanged.
- Skips `.bval` and `.bvec` files during tree traversal because they are
  handled together with the matching NIfTI file.
- Copies `.bval` sidecars and reorients FSL-style `.bvec` sidecars when the
  image orientation changes.
- Writes a log file into the output root.
- If every NIfTI already matches the target orientation, the script logs this
  and aborts before copying the whole tree.
- Processes files in parallel. By default, it uses `50%` of available CPU cores.

Usage:

```bash
python ReorientBatch.py -i /path/to/input_root -o /path/to/output_root
```

Non-interactive usage:

```bash
python ReorientBatch.py \
  -i /path/to/input_root \
  -o /path/to/output_root \
  -t LIP \
  -n
```

Options:

- `-t ORI`: target orientation, for example `LIP`, `RAS`, or `LAS`.
- `-n`: non-interactive mode. Requires `-t`.
- `-l LOGFILE`: log filename written into the output root. Default:
  `reorient_log.txt`.
- `-p`, `--cpu-percent`: CPU percentage for parallel processing, for example
  `50` or `50%`. Default: `50`.

## Quality Control and Data Summaries

Generated report timestamps use German local time in the format
`DD Month YYYY HH:MM:SS CET/CEST`, for example `15 July 2026 15:14:12 CEST`.

### `adjustbvecRep.py`

Adjusts DWI sidecars in a session folder. The script changes into
`<session>/dwi`, loads files matching `*dwi.nii.gz`, and repeats `.bval` and
`.bvec` contents when the image volume count is an integer multiple of the
sidecar length.

Usage:

```bash
python adjustbvecRep.py /path/to/sub-001/ses-001
```

Special cases:

- Single-volume DWIs are moved with sidecars into `.single_volume/`.
- DWIs with fewer than 12 volumes are moved into `.low_volume_count/`.
- DWIs with exactly 23 volumes are moved into `.volumes_23_count/`.
- JSON sidecars are moved together with skipped DWI files when present.

This helper is called automatically by `conv2Nifti_auto.py` during conversion
when DWI data are present.

### `MRI_files_summarizer.py`

Creates a CSV overview of NIfTI files below `**/brkraw/*.nii.gz`. Filename
tokens are used to extract subject, session/timepoint, run, and modality
information.

Usage:

```bash
python MRI_files_summarizer.py -i /path/to/project -o /path/to/output_folder
```

Output:

```text
<output_folder>/MRI_files_overview.csv
```

CSV columns:

- `FileAddress`
- `Modality`
- `TimePoint`
- `SubjectID`
- `RunNumber`

### `plot_sourcedata_niftis.py`

Creates mosaic PNG files and an HTML report for NIfTI files in one
`sub-*/ses-*` folder.

Usage:

```bash
python plot_sourcedata_niftis.py /path/to/sub-001/ses-001 /path/to/qc_output
```

Optional argument:

- `--n_slices`: number of slices per orientation. Default: `10`.

Behavior:

- Scans `dwi`, `anat`, and `func` directories.
- Also scans subfolders inside `dwi`.
- Uses the first volume for 4D images.
- Adds orientation labels from the NIfTI affine.
- Writes `*_report.png` images and
  `sub-<subject>_ses-<session>_report.html` into the output directory.

### `batch_qc_reports.py`

Python helper module for project-level QC reports. 
Direct command-line use:

```bash
python bin/helper_tools/batch_qc_reports.py -i /path/to/proc_data
python bin/helper_tools/batch_qc_reports.py -i /path/to/proc_data --report bet --n-slices 7
python bin/helper_tools/batch_qc_reports.py -i /path/to/proc_data --report registration
python bin/helper_tools/batch_qc_reports.py -i /path/to/proc_data --report cc
python bin/helper_tools/batch_qc_reports.py -i /path/to/proc_data --custom-parameter t2-frac=0.1 --custom-parameter t2-bias-method=mico
```

`--report` accepts `all` (the default), `bet`, `registration`, or `cc`.
`--n-slices` sets the number of slices per orientation and defaults to `10`. Repeat
`--custom-parameter NAME=VALUE` to record processing parameters in the custom
parameters section of the generated HTML reports. Parameter names without a
leading `--` are normalized automatically.

Import use:

Available functions:

```python
from batch_qc_reports import (
    build_bet_qc_report,
    build_cc_qc_report,
    build_registration_qc_report,
)

build_bet_qc_report(
    "/path/to/proc_data",
    n_slices=10,
    custom_parameters=[("--t2-frac", 0.1)],
)
build_registration_qc_report(
    "/path/to/proc_data",
    n_slices=10,
    custom_parameters=[("--t2-frac", 0.1)],
)
build_cc_qc_report(
    "/path/to/proc_data",
    n_slices=10,
    custom_parameters=[("--t2-frac", 0.1)],
)
```

When reports are created by `batchProc.py`, options explicitly supplied on the
command line are listed in a **Custom parameters** section at the top of each
HTML report. The required `--input` option is omitted. Direct callers can pass
the optional `custom_parameters` sequence shown above.

BET report behavior:

- Searches `sub-*/ses-*/*/*Bet.nii.gz`.
- Skips files ending in `_mask.nii.gz`.
- Overlays a matching `*_mask.nii.gz` contour when present and shape-compatible.
- Writes PNGs and `bet_report.html` under `<project_dir>/Report/BET/`.

Registration report behavior:

- Searches `sub-*/ses-*/*/*_AnnoSplit_parental.nii.gz`.
- Expects the matching BET file to have the same filename without the
  `_AnnoSplit_parental` suffix.
- Overlays annotation labels on the BET image.
- Writes PNGs and `registration_report.html` under
  `<project_dir>/Report/Registration/`.

Corpus callosum report behavior:

- Uses the same BET/`*_AnnoSplit_parental.nii.gz` pairs as the registration report.
- Filters the annotation overlay to atlas labels `891` and `892` only.
- Writes PNGs and `cc_report.html` under `<project_dir>/Report/CC/`.

### `batch_multiverse_qc_reports.py`

Creates registration and corpus-callosum QC reports for the corrected
Multiverse outputs:

```bash
python bin/helper_tools/batch_multiverse_qc_reports.py -i /path/to/proc_data
python bin/helper_tools/batch_multiverse_qc_reports.py -i /path/to/proc_data --report registration
python bin/helper_tools/batch_multiverse_qc_reports.py -i /path/to/proc_data --report cc --n-slices 7
python bin/helper_tools/batch_multiverse_qc_reports.py -i /path/to/proc_data --atlas /path/to/SIGMA_InVivo_Anatomical_Brain_Atlas.nii.gz
```

Behavior:

- Searches for
  `sub-*/ses-*/func/regr/Multiverse_Output/*_registered_on_SIGMA_template_temporal_mean_corrected.nii.gz`.
- Accepts exports from both nuisance-regressed and SFRGR inputs. Uses the
  corrected 0.15 mm temporal means before downsampling so their geometry
  matches the SIGMA atlas; the 0.3 mm exports are not used for these overlays.
- Uses `lib/sigma/SIGMA_InVivo_Anatomical_Brain_Atlas.nii.gz` by default;
  `--atlas` can override it.
- The registration report overlays the complete SIGMA atlas.
- The CC report overlays only corpus-callosum labels `891` and `892`.
- Rejects overlays with mismatched dimensions or spatial affines.
- Writes reports below `<project_dir>/Report/Multiverse/Registration/` and
  `<project_dir>/Report/Multiverse/CC/`.

### `Run_Specificity_Report_Regression.py`

By default, compares native SFRGR scans before and after nuisance regression.

```bash
python bin/helper_tools/regression_auto/Run_Specificity_Report_Regression.py -i /path/to/proc_data
python bin/helper_tools/regression_auto/Run_Specificity_Report_Regression.py -i /path/to/proc_data --mode sigma --atlas /path/to/SIGMA_InVivo_Anatomical_Brain_Atlas.nii.gz
```

#### Native comparison (default)

- Each `sub-*/ses-*/func` must contain one `*Bet_Anno.nii.gz` and one matching
  pair in `regr/` ending in `_SFRGR.nii.gz` and `_SFRGR_nuisance-regressed_bold.nii.gz`.
  The helper ignores AppleDouble files and the separate regression in `rs-fMRI_niiData/`.
- Requires matching frame counts, TR, orientation and spatial shape. Maximum
  corner displacement is 0.1 times the smallest reference voxel size. Uses
  all frames, the same native labels (521, 522, 502) and the classification
  below for both scans. No extra filtering, registration or QC selection.
- Changes are after minus before. Primary outcomes are bilateral S1, left
  S1–right ACA and their difference. Right S1–right ACA and the corresponding
  contrast are secondary. Within each family, Holm correction applies to
  paired t tests (Fisher z for r, raw contrasts). Repeat sessions are averaged
  within animal. Mean raw changes use 12,000 paired animal bootstrap draws
  for percentile 95% intervals. Undefined tests are left blank.
- Joint targets require positive baselines, at most 20% bilateral S1 loss,
  at least 40% left S1–right ACA reduction and nonnegative final ACA r.
- Open `Report/Multiverse/Specificity_native/report.html`. The previous
  `multiverse_specificity_report.html` filename remains available. The HTML
  embeds the summary plots. Keep the output directory together when moving
  the report so that the interactive overlays and data links still work.
- The report includes all valid pairs, paired slopes, target scatterplots,
  left and right classifications, changes, target counts, confidence
  intervals, a session table and a native seed montage for each input pair.
  It writes `comparison.csv`, `paired_slopes.csv`, `target_results.csv`,
  `multiverse_specificity.tsv` (including failed sessions), `paired_statistics.tsv`,
  `class_transitions.tsv`, `plots/`, `figures/` and `overlays/`.
  The summary uses all valid scans. For target eligibility, nonpositive
  baselines are excluded from the corresponding percentage calculation.
  Figure intervals use paired t intervals across subjects. The statistics
  table uses paired bootstrap intervals. The script reads all native frames.
  It does not run regression, registration or filtering.
- Run with Python 3.10+ and NumPy, SciPy, NiBabel, Matplotlib and Pillow.
  Choose a separate output directory per analysis. Rerunning into an existing
  folder replaces generated files. Use `--workers 1` for large 4D volumes.

#### Other datasets and optional panels

Use the default folder discovery with a custom output and dataset title.

```bash
python bin/helper_tools/regression_auto/Run_Specificity_Report_Regression.py \
    -i /data/experiment -o /reports/experiment --title "Study A"
```

For any directory layout, pass `--manifest pairs.csv` instead of `-i`.
Use CSV or tab-delimited TSV. Paths can be absolute or relative to the
manifest. Each subject/session combination must be unique. Session is optional
for single-session studies. All images must share a native grid. BOLD images
need a valid temporal unit and matching TR. Specify the three positive atlas
IDs in left S1, right S1, right ACA order. The analysis retains these anatomical
roles. Defaults are 521, 522 and 502.

```csv
subject,session,before_file,after_file,atlas_file
animal01,day1,animal01/raw.nii.gz,animal01/clean.nii.gz,animal01/labels.nii.gz
animal02,day1,animal02/raw.nii.gz,animal02/clean.nii.gz,animal02/labels.nii.gz
```

```bash
python bin/helper_tools/regression_auto/Run_Specificity_Report_Regression.py \
    --manifest pairs.csv -o /reports/study_b --title "Study B" \
    --labels 10 20 30 --max-s1-loss 20 --min-aca-reduction 40
```

For a third condition, add an `alternative_file` column to every manifest
row. With standard folder discovery, pass `--alternative-root /data/corrected`
for a parallel `sub-*/ses-*/func/` tree containing each corrected filename
directly under `func`. Supply `--alternative-name "SIGMA maps"` to label it.
This adds a three-condition plot, counts and `alternative_statistics.csv`.

To redraw from saved native measurements, pass `--table multiverse_specificity.tsv`
and a fresh output directory. This uses the saved correlations. Pass the original
`--labels` when describing a custom atlas. Use image inputs to measure new ROIs.
An optional `--comparison-csv` supplies alternative scores using the columns
`subject,session,baseline_s,baseline_a,old_s,old_a,new_s,new_a`. Here s is
bilateral S1 and a is left S1–right ACA. The baseline and standard values must
match within 0.0001. Omit this option if the TSV already has alternative scores.

```bash
python bin/helper_tools/regression_auto/Run_Specificity_Report_Regression.py \
    --table /data/native_pairs.tsv -o /reports/mask_comparison \
    --comparison-csv /data/SIGMA_tissue/comparison.csv \
    --alternative-name "SIGMA maps" --qc-dir /data/SIGMA_tissue --pilot-size 64
```

`--pilot-size N` adds a plot and data for the first N valid scans in input
order (sorted paths for discovery). `--qc-dir` imports the supplied study's
alignment and example images (`01_*.png`, `02_*.png`). If it contains a
`slices/` subdirectory, the interactive viewer expects five PNGs per subject
named `<subject>_<layer>.png`, with layers epi, tissue, old, new and seeds.
These subject-only images require one session per subject. Tissue panels
must come from that dataset's mask preparation. Native seed overlays are
generated directly during NIfTI analysis, independent of external panels.

#### Original SIGMA grid (`--mode sigma`)

- Searches `sub-*/ses-*/func/regr/Multiverse_Output/*_registered_on_SIGMA_template_corrected.nii.gz`;
  downsampled 0.3 mm files and temporal means are not used.
- Requires matching spatial dimensions and affines (absolute tolerance `1e-4`);
  neither the data nor the atlas is resampled.
- Uses SIGMA labels `521` (left barrel-field S1), `522` (right barrel-field S1),
  and `502` (right primary cingular cortex, ACA).
- Calculates Pearson correlations of ROI mean time courses for bilateral S1,
  left S1–right ACA and right S1–right ACA. All available frames are used,
  without additional filtering, regression or trimming.
- Applies [Grandjean's classification](https://github.com/grandjeanlab/multiverse/blob/main/specificity.md)
  separately for each S1–ACA pair, using bilateral S1 as the reference:
  `no` if both absolute r values are below 0.1; `specific` if S1 > 0.1 and
  ACA < 0.1; `non-specific` if S1 < 0.1 and ACA > 0.1; otherwise `spurious`.
  Comparisons are strict and evaluated in that order, including for negative r.
  These atlas parcels are not established as identical to the consortium seed masks.
- Writes `multiverse_specificity_report.html`, `multiverse_specificity.tsv`,
  `specificity_S1_L.png` and `specificity_S1_R.png` below
  `<project_dir>/Report/Multiverse/Specificity/`. The HTML includes two scatterplots,
  category counts and all scan results; the TSV retains full numeric precision.
- Keeps sessions and source files separate. No automatic QC selection is applied.
  Invalid scans remain in the table with an error reason and are excluded from
  valid counts. Empty ROIs, constant/non-finite time courses and geometry errors
  are rejected. No time points are silently removed.
- Exit code is `0` when all discovered scans succeed, `1` for scan errors or an
  empty batch, and `2` for invalid command arguments or project/atlas inputs.

## T2 Cropping

### `crop_T2.py`

Crops a T2-weighted image with FSL `fslroi` through Nipype and writes quick-look
PNG images with FSL `slicer` when available.

Usage:

```bash
python crop_T2.py \
  -i /path/to/input_T2w.nii.gz \
  -x_max 120 \
  -y_max 120 \
  -z_max 40 \
  -o /path/to/cropped_T2w.nii.gz
```

Options:

- `-x_min`, default `0`
- `-x_max`, required
- `-y_min`, default `0`
- `-y_max`, required
- `-z_min`, default `0`
- `-z_max`, required by the CLI

Important current behavior:

- The script currently sets `crop_z = False`, so z cropping is disabled in the
  implementation. `z_min` is reset to `0` and `z_size` uses the full input
  z-dimension, even though `-z_max` is still required by the parser.
- The output image contains one timepoint (`t_min=0`, `t_size=1`).
- PNG quick-look files are written next to the input and output NIfTI files.

## Fieldmap JSON Editing

### `fieldmap_json_edit.py`

Updates BIDS fieldmap JSON files with `IntendedFor` entries for matching DWI and
functional files in a participant/session folder.

Usage:

```bash
python fieldmap_json_edit.py \
  --bids_root /path/to/proc_data \
  --participant 001 \
  --session PT0
```

Optional argument:

- `--overwrite`: replace existing non-empty `IntendedFor` fields.

Behavior:

- Looks for fieldmap JSON files in
  `<bids_root>/sub-<participant>/ses-<session>/fmap/*.json`.
- Adds relative paths from the BIDS root.
- DWI targets are matched in the session `dwi/` folder.
- Functional targets are matched as `*epi.nii*` in the session `func/` folder.

## Stroke Mask Distribution

### `DistributeStrokeMasks.py`

Finds existing stroke masks and propagates them to other timepoints of the same
subject by resampling with NiftyReg.

Search pattern:

```text
**/anat/*Stroke_mask.nii.gz
```

Workflow:

1. Resample each stroke mask into incidence space using
   `*IncidenceData.nii.gz` and `*MatrixInv.txt` from the source `anat` folder.
2. For each other timepoint of the same subject, resample from incidence space
   to that timepoint using `*MatrixBspline.nii` and a `*BiasBet.nii.gz`
   reference.
3. Skip target timepoints that already contain a `*Stroke_mask.nii.gz`.
4. Append missing incidence or affine-matrix information to
   `missing_files_log.txt` in the input root.

Usage:

```bash
python DistributeStrokeMasks.py -i /path/to/dataset_root
```

Outputs:

- Intermediate `*_StrokeM_IncidenceSpace.nii.gz` files in source `anat`
  folders.
- New `*Stroke_mask.nii.gz` files in target timepoint `anat` folders that do
  not already have a stroke mask.
- `missing_files_log.txt` in the input root when required files are missing.

Requirement:

- `reg_resample` must be available on `PATH`.
