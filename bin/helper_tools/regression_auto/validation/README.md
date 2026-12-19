# Mouse regression validation

MOUSE_01 is a feasibility pilot run through the direct module helper. MOUSE_02 uses stock batch processing on complete paired runs. These are separate datasets. For the matched cohort, process anatomy once and use the identical anatomy for two independent functional runs. Only the recorded arm receives matching recordings. Apply the original nuisance model to the control arm. The report alternative is recorded physiology.

Run from the helper directory. Use a different fresh output for each command that processes inputs. The matched driver requires the prepared input inventory, trigger checks and converted images described in the parent README. The report command at the end can also replay either cohort directly from its private manifest.

```sh
python Run_Mouse_Pilot.py "$PILOT_INPUT" "$PILOT_OUTPUT"
python Run_Matched_Batch.py "$PREPARED" "$OUT/batch"
python Mouse_Comparison.py "$OUT"
python Matched_Report.py "$OUT"
python Run_Specificity_Report_Regression.py --manifest "$MANIFEST" --alternative-name "Recorded physiology" -o "$REPORT"
```

The alignment subset contains both experimental sets. Each has six short and six intermediate acquisitions from distinct mice. The longest acquisitions contribute only to the full comparison. Use the private assignment for exact replay. Renaming subjects before the deterministic selection changes its hash order. The held-out group was excluded from dose tuning. It is an internal evaluation.

Aligned physiology shifts only the motion rows to match the first retained volume. The separate-tissue variant uses one principal component each for white matter and ventricular signal and matches the motion high-pass to BOLD. The subtraction grid and selection rule are recorded separately. No parameters were optimized on the evaluation set.

## Comparing results

Use the repository revision in `regression_parameters.json` as the implementation reference. The environment file records the versions used to verify the tables. Full preprocessing also needs the branch-specific imaging dependencies. The original processing environments were not frozen. Expect some variation across software builds.

Make a private copy of the blank CSV header and supply one row per acquisition. Use a stable subject key and a distinct session key for each repeat. Resolve file references relative to the manifest or remap them privately. Use native, grid-matched images and the same atlas in all arms. The input before regression is the filtered baseline. The after image is the original motion and tissue model. Keep the alternative image consistent across rows.

Calculate Pearson correlations over all retained frames without edge trimming. Specificity is bilateral S1 minus left S1 to right ACA. Average repeated acquisitions within animal first, then average the animal means with equal weights. The paired slope is the corrected mean minus the baseline mean on the same subset. Compare the three unrounded means against `expected_results.csv` within 0.0001 absolute error for the same saved inputs. This is a numerical regression check, not a threshold for biological success.

Store manifests, subject mappings, file digests, QC images and run-level results outside version control. The local results directory is excluded only on the originating checkout. Do not stage generated output in a fresh clone.
