# Rat regression validation

RAT_01 compares atlas-derived tissue masks with aligned SIGMA tissue probabilities. The pilot is contained in the full cohort. Use the private selection for exact replay. The template alternative uses the same motion and component settings. The original nuisance reference comes from the split matrices. Its agreement with native time series was checked to 0.0001.

Set `REGRESSOR` to the rat nuisance regression script used in the parent README. Run from the helper directory with local environment variables pointing to the processed cohort, original in-vivo template anatomy and a new output directory. The report manifest must point to the selected images, including the template correction as the alternative.

```sh
python "$REGRESSOR" "$INPUT" "$ORIGINAL" --require-sfrgr --tissue-source rgrthres
python align_sigma_tissues.py "$ANATOMY" "$ALIGNED"
python prepare_sigma_tissues.py "$ALIGNED" "$INPUT" "$MAPS"
python "$REGRESSOR" "$INPUT" "$CORRECTED" --require-sfrgr --tissue-source rgrthres --tissue-maps "$MAPS"
python Run_Specificity_Report_Regression.py --manifest "$MANIFEST" --alternative-name "Template tissues" -o "$REPORT"
```

Check reorientation and registration overlays before interpreting tissue differences. Confirm the atlas, masks, motion files, pre-smoothing tissue image and filtered BOLD correspond to the same acquisition.

## Comparing results

Use the repository revision in `regression_parameters.json` as the implementation reference. The environment file records the versions used to verify the tables. Full preprocessing also needs the branch-specific imaging dependencies. The original processing environments were not frozen. Expect some variation across software builds.

Make a private copy of the blank CSV header and supply one row per acquisition. Use a stable subject key and a distinct session key for each repeat. Resolve file references relative to the manifest or remap them privately. Use native, grid-matched images and the same atlas in all arms. The input before regression is the filtered baseline. The after image is the original motion and tissue model. Keep the alternative image consistent across rows.

Calculate Pearson correlations over all retained frames without edge trimming. Specificity is bilateral S1 minus left S1 to right ACA. Average repeated acquisitions within animal first, then average the animal means with equal weights. The paired slope is the corrected mean minus the baseline mean on the same subset. Compare the three unrounded means against `expected_results.csv` within 0.0001 absolute error for the same saved inputs. This is a numerical regression check, not a threshold for biological success.

Store manifests, subject mappings, file digests, QC images and run-level results outside version control. The local results directory is excluded only on the originating checkout. Do not stage generated output in a fresh clone.
