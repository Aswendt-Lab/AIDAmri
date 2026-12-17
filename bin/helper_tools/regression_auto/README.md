# Automatic nuisance regression for rat rs-fMRI

This standalone helper processes native-space AIDAmri Multiverse scans, one subject session at a time.

> **Integration status.** This helper is not yet fully integrated into AIDAmri. Start it manually after step 3.3 (`process_fMRI.py`) has completed. For downstream analysis, use the nuisance-corrected BOLD image in place of the step 3.3 `_SFRGR` image and regenerate ROI time series and correlation matrices from the corrected image with the original step 3.3 masks. These corrected derivatives supersede the corresponding step 3.3 outputs. The standalone command writes the corrected NIfTI, nuisance regressors, and QC to a separate destination. Recomputing the ROI products is a separate step, and the original files remain available as the baseline.

## Method

1. Prefer the native 4D `func/regr/*_SFRGR.nii.gz` produced by legacy AIDAmri processing. That file is already temporally filtered. If it is missing, use the native motion-corrected EPI after the first five volumes have been removed. Prefer the slice-time-corrected input and reuse its cached BET-masked copy when available. Check that the BET mask and warped SIGMA atlas match the selected EPI grid.
2. Load the three in-plane MCFLIRT estimates for each native slice (rotation around the slice normal and two in-plane translations). Drop the same first five rows and align the traces to the processed EPI by volume index. Kalthoff et al. showed that these motion estimates can capture some respiration-related apparent motion in rat EPI. Their original correction also used recorded physiology. [Kalthoff et al., 2011][kalthoff] · [MCFLIRT][mcflirt]
3. Form a nuisance mask from the warped SIGMA corpus callosum, other selected white-matter parcels, and ventricular parcels, intersected with the EPI brain mask. With `_SFRGR` input, center the already-filtered BOLD and take tissue traces from the matching native `*_RGRthres.nii.gz` image before spatial smoothing. Apply the same FSL temporal filter used by legacy `regress.py` to those traces. The default SFRGR workflow requires that tissue input. Use `--tissue-source sfrgr` to reproduce the earlier approach, which centers tissue traces from the filtered SFRGR image. Detrend the separately loaded motion traces and apply a **0.01–0.20 Hz** zero-phase Butterworth band-pass, using the nominal passband from legacy `regress.py`. With fallback EPI input, also detrend and apply this band-pass to the BOLD and tissue traces. Standardize the tissue voxels and take two principal components by default from the pooled tissue time series. [CompCor][compcor] · [SIGMA][sigma] · [Matched temporal filtering][filtering]
4. For each slice, fit the standardized motion traces and the scan-wide tissue components to the filtered voxel series using ordinary least squares. Subtract 50% of their joint fitted contribution by default and add back each voxel's input temporal mean. Use `--subtraction-fraction` to change the fraction. `--ridge 300` reproduces the exploratory penalty on standardized coefficients and is available for comparison in a separate output directory.

This is a combination of published motion and tissue nuisance modeling with AIDAmri-specific inputs. The tissue components and motion traces are proxies for nuisance variation. The helper requires neither synchronized physiological traces nor a trained model. It writes native-space images without additional spatial smoothing. Standardized SIGMA-space resampling and scoring with the consortium's seed definitions remain subsequent steps. [AIDAmri processing][aida] · [Multiverse benchmark][benchmark]

## Run on the processed cohort

From the repository root, with Python 3.10 or newer and NumPy, SciPy, and NiBabel installed:

```sh
multiverse_root=/Volumes/Projects/Data_Cooperations/Multiverse
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 \
  bin/helper_tools/regression_auto/Run_multiverse_regression.py \
  "$multiverse_root/proc_data_good" "$multiverse_root/proc_data_good_regression/SFRGR_RGRthres" --require-sfrgr
```

Add `--subject sub-300100` to run a single subject or `--require-sfrgr` to restrict the run to native SFRGR inputs. Each completed `sub-*/ses-*/func` output contains the corrected NIfTI, `nuisance_regressors.tsv`, and `regression_qc.json`. The TSV contains the fitted model's tissue components and the filtered motion traces for all slices before regression-time standardization. The input directory is read-only during processing. A rerun skips complete outputs with matching model settings and reports failed sessions.

## SFRGR pilot

In the ten-scan all-frame step 3.3 pilot, pre-smoothing tissue traces reduced median bilateral S1 loss from 9.7% to 3.0%. Median left S1–right ACA reduction was 16.3%, compared with 51.5% using SFRGR tissue traces. The two settings met both targets in 4/10 and 7/10 scans, respectively. Neither produced a negative ACA correlation in that sample. The matched filter reproduced archived filtered values exactly at 64 tissue voxels per scan.

In the 193-scan all-frame comparison, pre-smoothing tissue traces reduced median bilateral S1 loss from 12.5% to 6.8%. Median left S1–right ACA reduction fell from 41.6% to 30.4%, and the number of scans crossing into negative ACA correlation fell from 11 to 3. Both targets were met in 46 of 193 scans with the pre-smoothing inputs and 66 of 193 scans with the earlier SFRGR tissue inputs.

The pilot targets were at most 20% bilateral S1 loss and at least 40% left S1–right ACA reduction with a nonnegative post-regression Pearson r. The helper's internal QC excludes 30 seconds at each end. Step 3.3 matrices use the original parental or split parental ROI masks and all frames from the native SFRGR grid.

## Historical before-and-after results

The figures and expected QC bundled below were generated with three components and full subtraction using the 0.01–0.20 Hz helper applied to trimmed native EPI, which is the fallback input in the current helper.

The 193 paired measurements below use native-space atlas parcels 521 and 522 for left and right barrel-field S1 and 502 for right cingulate (ACA). Values are Pearson correlations of parcel-mean time courses. Before and after use the same band-pass and omit 30 seconds at each edge for scoring.

![Paired before and after scatter plots for right S1–ACA and bilateral S1](images/cohort_before_after.png)

Across the cohort, median absolute right S1–ACA was **0.405 → 0.163** and declined in **177 of 193** scans. Median bilateral S1 was **0.594 → 0.491**. The decrease in bilateral S1 is part of the trade-off to check before pipeline integration.

![Right S1 seed correlation maps before and after regression for sub-301100, shown at S1 and ACA](images/sub-301100_seed_before_after.png)

The map uses the same fixed correlation scale in all panels. Yellow outlines mark the right S1 seed in the top row and right ACA in the bottom row. Both stages are shown on the same mean native EPI.

| Example session | Bilateral S1 before | Bilateral S1 after | Right S1–ACA before | Right S1–ACA after |
| --- | ---: | ---: | ---: | ---: |
| [sub-300100](examples/sub-300100.zip) | 0.787 | 0.780 | 0.459 | 0.334 |
| [sub-301100](examples/sub-301100.zip) | 0.751 | 0.651 | 0.440 | 0.058 |
| [sub-301808](examples/sub-301808.zip) | 0.270 | 0.318 | 0.308 | 0.328 |

The examples show a modest decrease, a larger decrease, and a small increase in S1–ACA. These are descriptive QC measurements using the branch atlas. They do not establish that the removed covariance is physiological noise.

## Re-test the three examples

Each ZIP contains one complete 995-volume session with the processed EPI, BET mask, warped atlas, sidecar, original slice motion tables, and `expected_qc.json`. The example EPI is the cached, already-masked native input stored under the script's standard input filename. The scans are AIDAmri derivatives of the public StandardRat dataset. [StandardRat publication][standardrat] · [Source dataset, CC0][dataset]

From the repository root:

```sh
work_dir=$(mktemp -d "${TMPDIR:-/tmp}/aida-regression.XXXXXX")
mkdir "$work_dir/input"
for archive in bin/helper_tools/regression_auto/examples/*.zip; do
  unzip -q "$archive" -d "$work_dir/input"
done
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 \
  bin/helper_tools/regression_auto/Run_multiverse_regression.py \
  "$work_dir/input" "$work_dir/output" --components 3 --subtraction-fraction 1
```

The ZIPs contain trimmed native EPI, so the helper uses its 0.01–0.20 Hz fallback. Verify that each output `regression_qc.json` records `"bold_temporal_filter": "helper_bandpass"` and the fallback passband, then compare the reported correlations with the corresponding bundled `expected_qc.json`.

## References

1. Kalthoff D. *Functional Connectivity of the Rat Brain in Magnetic Resonance Imaging*. RWTH Aachen University dissertation, 2011. Chapter IV.1, “Physiological Noise in Functional MRI Data.”
2. Kalthoff D, Seehafer JU, Po C, Wiedermann D, Hoehn M. Functional connectivity in the rat at 11.7 T: impact of physiological noise in resting state fMRI. *NeuroImage* 54, 2828–2839 (2011). [doi:10.1016/j.neuroimage.2010.10.053][kalthoff]
3. Behzadi Y, Restom K, Liau J, Liu TT. A component based noise correction method (CompCor) for BOLD and perfusion based fMRI. *NeuroImage* 37, 90–101 (2007). [doi:10.1016/j.neuroimage.2007.04.042][compcor]
4. Hallquist MN, Hwang K, Luna B. The nuisance of nuisance regression: spectral misspecification in a common approach to resting-state fMRI preprocessing reintroduces noise and obscures functional connectivity. *NeuroImage* 82, 208–225 (2013). [doi:10.1016/j.neuroimage.2013.05.116][filtering]
5. Jenkinson M, Bannister P, Brady M, Smith S. Improved optimization for the robust and accurate linear registration and motion correction of brain images. *NeuroImage* 17, 825–841 (2002). [doi:10.1016/S1053-8119(02)91132-8][jenkinson]
6. Barrière DA et al. The SIGMA rat brain templates and atlases for multimodal MRI data analysis and visualization. *Nature Communications* 10, 5699 (2019). [doi:10.1038/s41467-019-13575-7][sigma]
7. Pallast N et al. Processing pipeline for atlas-based imaging data analysis of structural and functional mouse brain MRI (AIDAmri). *Frontiers in Neuroinformatics* 13, 42 (2019). [doi:10.3389/fninf.2019.00042][aida]
8. Grandjean J et al. A consensus protocol for functional connectivity analysis in the rat brain. *Nature Neuroscience* 26, 673–681 (2023). [doi:10.1038/s41593-023-01286-8][standardrat] · [StandardRat ds004116][dataset] · [Multiverse pipeline descriptions][benchmark]

[kalthoff]: https://doi.org/10.1016/j.neuroimage.2010.10.053
[compcor]: https://doi.org/10.1016/j.neuroimage.2007.04.042
[filtering]: https://doi.org/10.1016/j.neuroimage.2013.05.116
[jenkinson]: https://doi.org/10.1016/S1053-8119(02)91132-8
[mcflirt]: https://fsl.fmrib.ox.ac.uk/fsl/docs/registration/mcflirt.html
[sigma]: https://doi.org/10.1038/s41467-019-13575-7
[aida]: https://doi.org/10.3389/fninf.2019.00042
[standardrat]: https://doi.org/10.1038/s41593-023-01286-8
[dataset]: https://openneuro.org/datasets/ds004116/versions/1.0.0
[benchmark]: https://github.com/grandjeanlab/multiverse/blob/main/pipeline.md

## Optional SIGMA v2 tissue probability maps

The original atlas label selection remains the default. To test the
[SIGMA Wistar v2](https://zenodo.org/records/10635831) in vivo anatomical
probabilities, use a fresh output directory for each run. Set `ANATOMY` to
the original in vivo template's `anatomy` directory and `INPUT` to the
processed project with **unregressed** SFRGR images. Run from this folder.

```bash
python align_sigma_tissues.py "$ANATOMY" "$OUT/aligned"
python prepare_sigma_tissues.py "$OUT/aligned" "$INPUT" "$OUT/native_maps"
python Run_multiverse_regression.py "$INPUT" "$OUT/corrected" \
    --require-sfrgr --tissue-source rgrthres --tissue-maps "$OUT/native_maps"
```

The first command uses `../ReorientBatch.py` to reorient RAS to LIP. It also accepts
the LIP directory produced by running that script separately with `-t LIP -n`.
The saved voxel transform always refers to the original RAS input.
The alignment step fits the source intensity
template to the library template by maximizing within-brain correlation.
It saves a pull transform from library voxel indices to original voxel
indices, plus linearly resampled images. The second command samples the
aligned probabilities at absolute NiftyReg composite coordinates and checks
nearest-neighbor label agreement against nonzero native annotations.
Inspect alignment visually as well. This numerical check validates the
deformation convention, not the anatomical accuracy of the input registration.

The optional regression mode pools WM and CSF voxels with tissue probability
at least 0.80 and GM probability at most 0.10 within the variable EPI brain
mask. GM is an exclusion criterion. No GM time series is regressed. The actual
binary selections are stored as `wm_used.nii.gz` and `csf_used.nii.gz`.
The native atlas still supplies the QC seeds. Check for any spatial overlap
between these seeds and the selected nuisance voxels. Reuse of the same
map directory after changing its contents requires a **new output directory**.

## Specificity report

Run from this directory on paired native images before and after regression.

```bash
python Run_Specificity_Report_Regression.py -i /path/to/processed_data -o /path/to/report
```

Open `report.html` in the output directory. See the [report options and input formats](../Readme.md#run_specificity_report_regressionpy) for custom datasets.
