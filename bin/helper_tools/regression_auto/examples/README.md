# One 105-frame mouse example

From `bin/helper_tools/regression_auto`, use Python 3.11 or later with NumPy,
SciPy, nibabel and Matplotlib. The example starts from processed data with no
recorded physiological regression. It requires no FSL installation or atlas download.

```sh
python examples/verify.py
```

This runs the default regression and report in a temporary directory, checks
the preset and frame count, and compares the four all-frame correlations with
[expected_results.csv](expected_results.csv). Absolute tolerances are 0.00001
against the bundled input and 0.0001 against the full-precision reference.
To keep the corrected image and HTML report, run these commands with a fresh
output location outside the repository.

```sh
work=$(mktemp -d)
python Run_Mouse_Regression.py examples/input "$work/corrected"
python Run_Specificity_Report_Regression.py -i examples/input --nuisance-root "$work/corrected" -o "$work/report"
echo "$work/report/report.html"
```

## Input and selection

This is one processed mouse acquisition with generic file names, numeric motion
tables, a TR-only sidecar and cleaned NIfTI text fields. Of 47 short scans, we
chose the one nearest the two median changes in S1–S1 and S1–ACA under
`joint1-bp-75` by Euclidean distance. Selection used the outcomes. This
example demonstrates the workflow and cannot estimate performance independently.

The native 128 × 128 × 20 grid, affine and temporal sampling are unchanged.
The two 4D images retain 100 volumes after the first five were discarded
(TR 1.42 s). The 20 slice motion files retain all 105 rows for alignment.
The brain mask and Allen annotations retain their original values.

## Quantization check

We scaled each 4D image independently into signed 16-bit integers using
its intensity range divided by 65,533 as the step. We rounded to the nearest
integer with an integer offset for zero and stored the inverse conversion
in the NIfTI slope and intercept. Readers must apply this scaling. No spatial
or temporal downsampling was used. The complete input fell from 28.78 to
16.07 MiB.

| All-frame Pearson r | Float32 source | Scaled int16 |
|---|---:|---:|
| S1–S1 before | 0.172222 | 0.172237 |
| S1–S1 after | 0.173821 | 0.173806 |
| Left S1–right ACA before | 0.145158 | 0.145143 |
| Left S1–right ACA after | 0.126767 | 0.126753 |

The largest absolute change in r was 0.000016. The absolute correlation
between the first CompCor components was 0.99999996 (PC sign is arbitrary).
The selected WM and CSF masks were identical. Across the 39,303 eligible
source voxels, corrected-image RMS error was 0.358 intensity units, or
0.0984% of the square root of the mean temporal variance of the corrected
source. Ten very low-intensity voxels became constant and dropped out of
the regression mask. All ten lay outside the scored parcels.

This level of agreement supports the demonstration on this scan. Keep the
original precision for research analyses. The cohort report uses the original
inputs. The edge-trimmed, masked correlations in regression_qc.json have a
different definition from these all-frame checks.
