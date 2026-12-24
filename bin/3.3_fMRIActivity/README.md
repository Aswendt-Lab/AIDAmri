# Mouse rs-fMRI regression and temporal filtering

**Automatic selection is the default.** Each scan uses Resp5 when a unique
matching I32 recording is available. Otherwise the activity stage fits
Allen-based nuisance regression directly. Both pathways use a matched
100 s high-pass by default. A resting-state low-pass is opt-in.

## Running the pipeline

Run from the repository root with FSL and the AIDAmri Python dependencies.
Use separate working copies for comparisons because processing regenerates
derivatives. Set `PROJECT` to a prepared project and `EPI` to a registered
scan's original functional NIfTI.

```sh
# Automatic selection per scan
python bin/batchProc.py -i "$PROJECT" -t func

# Use the same nuisance model across the cohort, even with recordings
python bin/batchProc.py -i "$PROJECT" -t func --func-regression nuisance

# Use only recorded physiology, with a matched upper cutoff of 0.20 Hz
python bin/batchProc.py -i "$PROJECT" -t func --func-regression physio \
  --func-temporal-filter bp200

# Single scan, optional matched 0.10 Hz upper cutoff
python bin/3.3_fMRIActivity/process_fMRI.py -i "$EPI" \
  --regression nuisance --temporal-filter bp100

# Reproduce the original motion offset and post-fit high-pass
python bin/batchProc.py -i "$PROJECT" -t func --func-regression physio \
  --func-physio-model legacy --func-temporal-filter historical
```

| `--regression` / `--func-regression` | Behavior |
|---|---|
| `auto` | Use recorded physiology if matched, otherwise nuisance |
| `physio` | Require an I32 match and fail if missing |
| `nuisance` | Skip I32 lookup and fit Allen tissue and motion signals |
| `none` | Skip both fits and keep the selected temporal filter |

The recording lookup uses subject, session and JSON `ScanID` under the
project's `Physio` directory. Missing metadata can trigger the automatic
fallback. Ambiguous matches, invalid matched waveforms and unusable tissue
masks stop processing. Inspect `regr/processing.json` for every scan before
pooling an automatic cohort. Choose an explicit mode for a uniform analysis.

## Filtering order

The matched paths apply the same temporal operation to BOLD and every
design column before fitting. Subtracting a differently filtered regressor
can add power back into the suppressed band
([Hallquist, Hwang and Luna, 2013](https://pubmed.ncbi.nlm.nih.gov/23747457/)).

| `--temporal-filter` / `--func-temporal-filter` | Operation |
|---|---|
| `highpass` | FSL-style Gaussian local linear detrending, nominal 100 s cutoff, no low-pass |
| `bp100` | Same high-pass followed by 0.10 Hz low-pass |
| `bp200` | Same high-pass followed by 0.20 Hz low-pass |
| `historical` | Original FSL high-pass after physiology and smoothing, also available with `none` |

The high-pass uses sigma = cutoff seconds / (2 × TR) in volumes. For the
optional low-pass, a fourth-order Butterworth filter runs forward and backward
with 15 frames of odd padding. The nominal frequencies describe a gradual
response. The high-pass and low-pass together implement the tested bandpass.
There is no second regression or filtering pass after the matched fit.

- **Recorded physiology.** Discard five frames, align the slice designs,
  filter each slice and all its design columns, then run FSL `fsl_regfilt`
  before masking, SUSAN smoothing and intensity normalization. Local linear
  detrending removes the linear drift basis. The matched fit omits this null
  column and remaps removal indices in `regr/matched_design/columns.json`.
  The original tables stay in `txtRegrPython`. For the earlier Resp5 results,
  choose `--regression physio --physio-model respiration --temporal-filter historical`.
- **Allen nuisance.** Use the registered split parental and detailed Allen
  annotations, BET mask and pre-smoothing RGRthres tissue time series. Filter
  WM and ventricular CSF before standardization and pooled PCA. Filter the
  slice-wise Rz, Tx and Ty traces after discarding the five corresponding
  motion rows. Fit one tissue component and those three motion columns to
  the filtered, normalized SUSAN image and subtract 75% of the joint fit.
  This is `joint1-hp-75` with the default high-pass. The standalone
  `joint1-bp-75` applies a separate motion bandpass and remains available
  for earlier experiments. Its final low-pass option is a separate analysis.
  Use `--regression none` with the default high-pass for a standalone input.

The final `*_SFRGR.nii.gz` feeds both standard and split connectivity matrices.
The nuisance path saves the masks, `nuisance_regressors.tsv` and
`regression_qc.json` in `regr`. Do not apply a second nuisance fit to this output.

## Timing, boundaries and interpretation

Use a verified TR in seconds (`--tr` or `--func-tr`). Without an override the
pipeline reads JSON RepetitionTime and can fall back to 1.42 s. Check the log.
The upper cutoff must be strictly below Nyquist, requiring TR below 2.5 s
for `bp200` and below 5 s for `bp100`. The filtered NIfTI retains all frames
after the initial five. Bandpass time series and matrices omit approximately
30 s at each end (21 frames per end at TR 1.42 s). High-pass-only matrices
retain all frames. For bandwidth comparisons use the same trimming on both
arms. Short scans lose substantial data and padding cannot guarantee that
all edge artifacts disappear. Avoid resting-state bandpasses for block or
event-related task analyses unless the design and frequencies justify them.

### Matched nuisance replay

The table uses identical 21-frame trimming across all rows for comparability.
It covers 64 acquisitions from 59 mice, averaged within mouse first. The
fixed one-component model used 75% subtraction for all scans.

| Matched filter | Bilateral S1 | Left S1–right ACA | Difference |
|---|---:|---:|---:|
| High-pass | 0.3646 | 0.1263 | 0.2383 |
| High-pass + 0.10 Hz | 0.4079 | 0.1996 | 0.2083 |
| High-pass + 0.20 Hz | 0.3894 | 0.1453 | 0.2441 |

With all frames the corresponding differences were 0.2213, 0.1997 and
0.2215. The small apparent advantage at 0.20 Hz depends on trimming.
These exploratory results use cached Linux SUSAN images. They do not
validate the new recorded-physiology fit. See the
[mouse optimization report](../helper_tools/regression_auto/Mouse_Nuisance_Optimization.md)
for additional models and limitations.

## Recorded physiology models

Select the design with `--physio-model` or `--func-physio-model`. A matched
recording needs usable slice triggers and one six-parameter MCFLIRT file per
slice with a row for every acquired volume. The table below describes the
original design indices before any matched filtering.

For an acquisition of N volumes, AIDAmri discards the first five BOLD volumes
and the corresponding trigger groups. Historically, the motion table was
shortened to N−5 rows by dropping the **last** five rows. That paired volume 6
with motion from volume 1. At TR 1.42 s the discrepancy is 7.10 s. The three
corrected models start motion at volume 6 and retain it through volume N.

| CLI choice | First motion volume | Columns fitted | FSL columns removed (one-based) |
|---|---:|---:|---|
| `respiration` (Resp5) | 6 | 8 | 1–8 |
| `legacy` | 1 | 13 | 1, 2, 7, 9, 11, 12, 13 |
| `aligned` | 6 | 13 | 1, 2, 7, 9, 11, 12, 13 |
| `full` | 6 | 13 | 1, 2, 3, 4, 7, 8, 9, 11, 12, 13 |

**Resp5** fits and removes the respiratory waveform and its derivative,
Rz, Tx, Ty and three polynomial drift terms (linear through cubic). The I32
reader still processes both recorded channels. Cardiac samples do not enter
the eight-column fit.

**The 13-column design** contains respiration and derivative, cardiac waveform
and derivative, Rx, Ry, Rz, Tx, Ty, Tz and the same three drifts. FSL fits the
entire design and subtracts only the listed columns. Legacy and aligned leave
the cardiac pair and Tx in the fit without explicitly subtracting them.
Full also subtracts those three columns. All models use a joint fit per slice.

Resp5 and full use `ObjOrderList` to map physiological samples to image
slices, accepting zero-based or one-based permutations. If absent, the
assumption is sequential acquisition. `ReverseSliceOrder` reverses the image
mapping when set. Motion stays in image order. Legacy and aligned keep the
historical trigger order. Verify acquisition metadata for interleaved or
reoriented data.

[process_fMRI.py](process_fMRI.py) calls [getSingleRegTable.py](getSingleRegTable.py)
to write slice tables and `txtRegrPython/physio_model.json`. This file records
the model, zero-based motion start row, retained volume count, trigger mapping,
column names and removal indices. [regress.py](regress.py) reads this selection
when running FSL. Unmarked historical 13-column tables use the legacy removal
list. To switch models, regenerate the tables through the processing stage.
Do not relabel an existing design.

## Recorded results with matched smoothing and historical filtering

These estimates used regression before temporal filtering. The matched
pre-fit physiology workflow requires separate cohort validation.

The comparison used 64 acquisitions from 59 mice, TR 1.42 s, Linux FSL
6.0.7.24, matched 2D SUSAN smoothing, a 100 s high-pass and no slice timing
correction. The study used 47, 14 and 3 acquisitions of 105, 355 and 500
frames respectively. We averaged scans within a mouse before averaging mice.
The example figures contain aggregate results only.

![Comparison of residual motion coupling and two seed correlations in the four models and baseline](figures/physio_models.png)

| Model | Motion–DVARS ↓ | Bilateral S1 | Left S1–right ACA | S1 minus ACA |
|---|---:|---:|---:|---:|
| No recorded regression | 0.4322 | 0.3840 | 0.1957 | 0.1883 |
| Legacy | 0.3401 | 0.3639 | 0.1852 | 0.1787 |
| Aligned | 0.2602 | 0.3516 | 0.1749 | 0.1767 |
| **Resp5** | **0.1863** | **0.3879** | **0.1902** | **0.1977** |
| Full | 0.1833 | 0.3873 | 0.1861 | 0.2012 |

Motion–DVARS measures how closely frame-to-frame changes in in-plane
translation track the root mean square change in voxel signal. We averaged
absolute within-slice correlations weighted by brain voxel count. All models
were scored against correctly timed motion. Connectivity values are Pearson
correlations across all retained frames in the full atlas parcels.

**Why change the timing?** Before regression, correctly timed motion tracked
signal changes more closely in all 64 acquisitions. Holding the historical
design fixed, alignment reduced mean residual motion coupling by 23.5%
(paired difference −0.0798, 95% interval −0.0992 to −0.0593). The corresponding
specificity change was −0.0020 (−0.0265 to +0.0234). Timing alone showed no
clear specificity benefit.

![Timing-only effects on motion coupling by duration for the historical and Resp5 designs](figures/motion_timing.png)

For the Resp5 design, the timing comparison used an experimental control
with the same eight columns and historical motion rows. Correct alignment
reduced motion coupling by 45.1% (−0.1531, interval −0.1761 to −0.1299).
This control differs from the 13-column legacy model. The plot shows paired
95% percentile intervals from 12,000 mouse resamples.

**Why Resp5?** It retained a mean bilateral S1 correlation close to baseline
while substantially reducing motion coupling. Full achieved slightly lower
motion coupling and slightly higher mean contrast. Resp5 uses fewer fitted
terms and does not rely on cardiac signal quality for the fit. Mean S1–ACA
remained close to baseline. These measurements do not establish preservation
of neural signal or superiority across protocols.

Three acquisitions lost temporal variation in one outer slice in at least
one model. We omitted that slice from quality metrics across all conditions
of the affected acquisition. None contained seed voxels. Excluding those
acquisitions entirely gave similar timing effects. Only three mice contributed
500-frame scans. The 355-frame timing interval for the historical design
includes zero. No scan required slice reordering in this cohort. The intervals
are exploratory and unadjusted for multiple comparisons.

## References

- Kalthoff D. *Functional Connectivity of the Rat Brain in Magnetic Resonance
  Imaging*. RWTH Aachen University, doctoral thesis, 2011. See pp. 58, 61,
  75–78 (Table IV-1), 86, 89 and 106 for dummy volumes, slice-wise motion,
  physiological timing, and the later simplified analysis.
- Kalthoff D et al. [Functional connectivity in the rat at 11.7T: Impact of physiological noise in resting state fMRI](https://doi.org/10.1016/j.neuroimage.2010.10.053).
  NeuroImage, 2011. The original rat experiments evaluated sequential regression
  and physiological delays. The mouse results above come from a separate
  internal comparison using the AIDAmri workflow.
- Pallast N et al. [Processing Pipeline for Atlas-Based Imaging Data Analysis of Structural and Functional Mouse Brain MRI (AIDAmri)](https://doi.org/10.3389/fninf.2019.00042).
  Frontiers in Neuroinformatics, 2019. Describes the mouse pipeline, triggered
  respiratory recordings, slice-wise motion correction and in-plane smoothing.
