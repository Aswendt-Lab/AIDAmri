# Recorded physiological regression for mouse rs-fMRI

**Resp5 (`respiration`) is the default when AIDAmri finds a matching I32 recording.**
It pairs each retained BOLD frame with motion estimates from the same volume.
It removes respiratory and in-plane motion effects without fitting cardiac terms.

For a historical replication, select `legacy` explicitly. For a comparison that
changes only motion timing, use `aligned`. Use `full` to include cardiac subtraction.
Use one model consistently throughout a study and retain the processing log.

## Running the pipeline

Run from the repository root in an AIDAmri environment with FSL. Set
`PROJECT` to the prepared project root and `EPI` to an individual EPI image
with registration outputs in its functional directory. Each command below
is an alternative. Processing regenerates derivatives, so use separate
working copies when comparing models.

```sh
# Default batch processing
python bin/batchProc.py -i "$PROJECT" -t func

# Reproduce the historical batch model
python bin/batchProc.py -i "$PROJECT" -t func --func-physio-model legacy

# Run the functional processing stage on one registered scan
python bin/3.3_fMRIActivity/process_fMRI.py -i "$EPI" --physio-model aligned
```

Both flags accept the same four names. The recording lookup uses the
subject, session and JSON `ScanID` under the project's `Physio` directory.
With no match, the workflow continues without recorded regression and ignores
leftover designs from earlier runs. Ambiguous matches stop processing. A
matched recording needs usable slice triggers and one six-parameter MCFLIRT
file per slice with a row for every acquired volume.

## What changed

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

## Example results with matched smoothing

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
