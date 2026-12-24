# Mouse nuisance regression and BOLD bandwidth

**Scope.** This report describes the standalone optimization. The
[integrated activity stage](../../3.3_fMRIActivity/README.md) uses the matched
one-component model below to align motion and BOLD filtering.

**Standalone recommendation.** Keep `joint1-bp-75` with the upstream high-pass alone.
A final 0.20 Hz low-pass is available for analyses that require a common
upper frequency cutoff. Both measured correlations increased with this
filter, leaving little change in their difference.

[Run the mouse helper](README.md#optional-020-hz-bold-low-pass) ·
[Fixed-preset results](validation/summary.csv) ·
[Fixed-preset plots](validation/report.html)

## Cohort and outcome

We used 64 acquisitions from 59 mice without recorded-physiology regression,
matched weighted 2D SUSAN smoothing and TR 1.42 s. Five initial volumes were
discarded, leaving 100, 350 or 495 frames. We computed Pearson correlations
between Allen parcel means for left S1 (329), right S1 (2329) and right ACA
(2031). Specificity is bilateral S1 minus left S1–right ACA. We averaged scans
within each mouse before averaging mice. The primary analysis used all retained
frames and complete atlas parcels.

The exploratory targets allowed up to 20% bilateral loss and required at least
40% ACA reduction with nonnegative final ACA. Percentage comparisons require
positive baseline correlations. Both the denominator and the reference values
can change with filtering.

## Choosing a fixed model

All models used slice-wise Rz, Tx and Ty aligned to retained volumes and pooled
white matter and ventricular CSF components from pre-smoothing RGRthres.
The component count follows `joint`. Motion was detrended and band-passed
at 0.01–0.20 Hz (`bp`) or high-passed at 100 s (`hp`). The suffix gives
the percentage of the combined least-squares fit subtracted from BOLD.

| Model | S1–S1 | S1–ACA | Specificity | Both targets / 45 | Negative ACA / 59 |
|---|---:|---:|---:|---:|---:|
| Upstream baseline | 0.3840 | 0.1957 | 0.1883 | — | 9 |
| **joint1-bp-75** | **0.3484** | **0.1219** | **0.2265** | **9** | **8** |
| joint1-bp-100 | 0.3346 | 0.0992 | 0.2355 | 7 | 12 |
| joint1-hp-75 | 0.3509 | 0.1297 | 0.2213 | 8 | 10 |
| joint2-hp-50 | 0.3583 | 0.1467 | 0.2116 | 7 | 12 |
| joint3-bp-50 | 0.3409 | 0.1340 | 0.2070 | 6 | 13 |
| Historical joint2-bp-50 | 0.3536 | 0.1431 | 0.2105 | 8 | 12 |

Full subtraction gave the largest mean contrast but cost 12.8% of bilateral
connectivity. The 75% default lost 9.3%, reduced ACA by 37.7%, and had the
most individual successes. Only 9 of 45 eligible mice met both targets.

![Paired default results by acquired frame count](validation/figures/joint1-bp-75.png)

## Adding a low-pass after the fixed fit

The same fourth-order Butterworth filter was applied forward and backward
to the baseline and corrected series separately for each bandwidth comparison.
All arms retained the upstream 100 s high-pass. The nominal low-pass frequency
is the single-pass design cutoff. The two passes square its amplitude response.

| Final low-pass | Baseline S1–S1 | Baseline S1–ACA | Corrected S1–S1 | Corrected S1–ACA | Corrected specificity | Both targets |
|---|---:|---:|---:|---:|---:|---:|
| None | 0.3840 | 0.1957 | 0.3484 | 0.1219 | 0.2265 | 9/45 |
| 0.10 Hz, experimental | 0.4535 | 0.2759 | 0.4260 | 0.2087 | 0.2173 | 7/42 |
| **0.20 Hz, optional** | 0.4178 | 0.2367 | 0.3898 | 0.1668 | 0.2230 | 6/45 |

Relative to the 0.20 Hz baseline, regression reduced bilateral S1 by 6.7%
and ACA by 29.5%. Comparing the two corrected outputs directly, adding 0.20 Hz
changed specificity by −0.0035 (paired mouse bootstrap 95% interval −0.0364
to +0.0285). Negative ACA values increased from 8 to 13 mice. The estimated
effective sample size fell from 116.8 to 63.6 frames on average.

| Acquired frames | Scans | Mice | Default specificity | With 0.20 Hz |
|---|---:|---:|---:|---:|
| 105 | 47 | 45 | 0.2208 | 0.2239 |
| 355 | 14 | 14 | 0.2391 | 0.2124 |
| 500 | 3 | 3 | 0.0857 | 0.1243 |

Some mice contributed to multiple durations. Removing 21 frames at each end
changed the ordering slightly (0.2413 default versus 0.2484 with 0.20 Hz).
The shortest scans then had just 58 frames. The longest group contained
only three mice. These data do not support duration-specific defaults.

## Refitting with matched filtering

A separate experiment filtered BOLD and nuisance signals before fitting.
For each bandwidth we compared 32 combinations of one, two or three pooled
components or one per tissue, motion with or without first differences,
and 25%, 50%, 75% or 100% subtraction. Within each of five mouse-level folds,
we selected the smallest mean absolute ACA correlation subject to retaining
at least 90% of the training baseline mean bilateral S1. We evaluated each
selection on held-out mice. The helper's optional filter leaves the fit fixed.

| Matched fit | S1–S1 | S1–ACA | Specificity | Bilateral loss vs same-band baseline |
|---|---:|---:|---:|---:|
| High-pass alone | 0.3339 | 0.1233 | 0.2106 | 13.0% |
| With 0.10 Hz | 0.3963 | 0.2205 | 0.1758 | 12.6% |
| With 0.20 Hz | 0.3531 | 0.1427 | 0.2104 | 15.5% |

The 0.20 Hz refit improved contrast over 0.10 Hz by 0.0346, with a 95%
mouse bootstrap interval of −0.0203 to +0.0751 including model reselection.
None sustained the training preservation goal on held-out mice.

## Integrated fixed-model replay

The activity stage fixes one pooled tissue PC, Rz, Tx and Ty, and 75%
subtraction across all scans. This corresponds to the fixed `joint1-M-75`
candidate in the matched experiment. It does not repeat model selection.

| Matched filter | All-frame S1–S1 | All-frame S1–ACA | Contrast | Contrast after trimming 21 frames per end |
|---|---:|---:|---:|---:|
| High-pass | 0.3509 | 0.1297 | 0.2213 | 0.2383 |
| Plus 0.10 Hz | 0.4035 | 0.2038 | 0.1997 | 0.2083 |
| Plus 0.20 Hz | 0.3754 | 0.1539 | 0.2215 | 0.2441 |

Starting from the cached Linux high-passed SUSAN images, pre-smoothing tissue
images and motion files, the integrated voxel fit reproduced the reference
parcel correlations and contrast to within 0.0000006 across all 64 scans
and three filters, both with and without trimming. This checks the nuisance
fit only. The new matched recorded-physiology path needs a separate replay.

## Verification and limits

The default bundled example was byte-identical before and after the change.
Reapplying the new filter to all 64 cached parcel series reproduced the
0.20 Hz reference correlations and contrast within 1e-12. Full voxel processing
on one acquisition per duration reproduced those measures within 2e-7.
The linear filter commutes with parcel averaging when applied to every voxel.

The cohort also informed model development. Independent validation remains
necessary. Lower S1–ACA may reflect lost neural covariance, and larger S1–S1
may reflect shared noise. Neither establishes physiological noise removal.
Check registration, tissue coverage, smoothing and timing before comparing
datasets. The helper's masked, edge-trimmed QC and the all-frame atlas report
answer different questions.
