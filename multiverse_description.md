# AIDAmri processing of the Multiverse dataset

The Atlas-based Imaging Data Analysis Pipeline for structural and functional
MRI of the rodent brain (AIDAmri) is an automated tool for standardized data
handling and preprocessing [1]. For the Multiverse rat dataset, AIDAmri uses
the SIGMA in-vivo rat brain template and anatomical atlas.

## Details of the processing steps

### 1. Data inspection and reorientation

Images and NIfTI headers were reoriented to LIP (Left-Inferior-Posterior) orientation.

### 2. T2 preprocessing and registration

T2-weighted images were corrected for intensity inhomogeneity with ANTs
N4BiasFieldCorrection. Brain extraction was performed with modified FSL
BET for rodents.

The SIGMA MRI template was first registered to the brain-extracted T2 image
with NiftyReg `reg_aladin`. The alignment was then refined using the non-linear
B-spline registration of `reg_f3d`. The resulting transformation was applied to
the SIGMA anatomical atlas, using nearest-neighbour interpolation for atlas
labels.

### 3. fMRI processing

#### 3.1 Preprocessing and registration

As for T2, bias-field correction was performed with ANTs
N4BiasFieldCorrection and brain extraction with FSL BET.

The fMRI reference and anatomical T2 image were rigidly coregistered using one
of two approaches. For most samples, FSL FLIRT was used with six degrees of
freedom and the correlation-ratio cost function. For selected samples,
NiftyReg `reg_aladin` was used instead. The FLIRT transformation was inverted
to obtain the required T2-to-fMRI direction and converted to NiftyReg format;
`reg_aladin` generated this transformation directly. The resulting affine was
combined with the non-linear SIGMA-to-T2 transformation. This produced the
`*Matrixcomp_rsfMRI.nii.gz` transformation used to map the SIGMA atlas directly
into fMRI space.

#### 3.2 Motion correction, regression and filtering

The four-dimensional EPI underwent slice-wise motion correction with FSL
MCFLIRT, optionally followed by FSL SliceTimer using BIDS slice timings. The
first five volumes were removed before regression and filtering.

SFRGR processing comprised slice-wise physiological, motion and drift regression
when physiological regressor tables were available, brain masking, 2D SUSAN
smoothing, intensity scaling and temporal filtering with a nominal passband of
0.01–0.2 Hz. The temporal mean was added back after filtering.

Additional nuisance regression jointly fitted slice-specific motion traces
(Rz, Tx, Ty) and, by default, two CompCor components from combined white-matter
and ventricular time series extracted from the pre-smoothing `*_RGRthres.nii.gz`
image and filtered to match the SFRGR temporal filter. Components can alternatively
be derived from SFRGR. By default, 50% of the fitted nuisance contribution
was subtracted while preserving each voxel's temporal mean; both the component
count and subtraction fraction are configurable. SFRGR input was not band-pass
filtered again in this step.

### 4. Multiverse-specific output

To transform the EPI data into SIGMA space, the complete
`*Matrixcomp_rsfMRI.nii.gz` transformation was inverted with NiftyReg
`reg_transform -invNrr`. Registration was estimated from `*_EPI_mcf_st_f.nii.gz`,
falling back to `*_EPI_mcf_f.nii.gz` without slice-timing correction when needed.
This pre-SFRGR time series was masked with the existing fMRI BET mask,
provisionally resampled into SIGMA space and temporally averaged. Its mean was
rigidly aligned to the SIGMA template with `reg_aladin -rigOnly`, and the
correction was composed with the original inverse transformation.

The combined transformation was applied directly to the already masked
nuisance-regressed time series using cubic
interpolation. This separates alignment estimation from denoising and uses one spatial
interpolation in the final registration path. A final temporal mean was computed
from the corrected exported time series.

The corrected 4D EPI and its temporal-mean image in SIGMA space were then
downsampled from 0.15 mm isotropic to 0.3 mm isotropic voxel resolution by
averaging non-overlapping 2 × 2 × 2 voxel blocks.

The main outputs are:

1. denoised 4D EPI in SIGMA space at 0.3 mm isotropic resolution;
2. slice-wise MCFLIRT motion parameters;
3. temporal-mean EPI in SIGMA space at 0.3 mm isotropic resolution; and
4. regional time series and functional-connectivity matrices.

## Graphical summary

```mermaid
flowchart TD
    DATA["Multiverse MRI data"] --> ORIENT["Reorientation to LIP"]

    ORIENT --> T2["T2: ANTs N4 + FSL BET"]
    T2 --> T2REG["SIGMA-to-T2 registration: reg_aladin + reg_f3d"]

    ORIENT --> FMRI["fMRI: ANTs N4 + FSL BET"]
    T2 --> FMREG["Rigid T2-to-fMRI coregistration"]
    FMRI --> FMREG
    T2REG --> COMP["Combined SIGMA-to-fMRI transformation"]
    FMREG --> COMP

    ORIENT --> EPI["EPI: motion correction; optional slice timing; remove first 5 volumes"]
    EPI --> MASK["Apply fMRI BET mask"]
    MASK --> PROVISIONAL["Provisional SIGMA resampling + temporal mean"]
    COMP --> INV["Invert combined transformation"]
    INV --> PROVISIONAL
    PROVISIONAL --> RIGID["Residual rigid correction"]
    RIGID --> CORRECTED["Compose corrected transformation"]
    INV --> CORRECTED
    EPI --> SFRGR["SFRGR: regression, masking, SUSAN, scaling, temporal filtering"]
    SFRGR --> NUISANCE["Additional motion + CompCor regression"]
    NUISANCE --> APPLY["Apply corrected transformation to denoised data"]
    CORRECTED --> APPLY
    APPLY --> OUTPUT["Corrected denoised 4D EPI + final temporal mean in SIGMA space"]
    OUTPUT --> DOWNSAMPLE["Downsample 0.15 to 0.3 mm isotropic: 2 × 2 × 2 block averaging"]
```

## Tools used by AIDAmri

| Tool | Version | Description |
|---|---:|---|
| FSL | 5.0.11 | BET, FLIRT, MCFLIRT, and temporal filtering |
| NiftyReg | 1.5.55 | Registration and transformation handling |
| ANTs | 2.6.2 | N4 bias-field correction |
| Python | 3.10 | Pipeline execution |
| Docker/Ubuntu | Ubuntu 22.04 image | Reproducible environment |

The exact AIDAmri revision is recorded in `AIDAmri_git_information.txt`.

## Contributors and conflicts of interest

Julian Cramer, Aref Kalantari, Daniel Mertens and Markus Aswendt. University of Frankfurt and
University Hospital Frankfurt am Main, Department of Neurology,
Frankfurt am Main, Germany.

No conflict of interest was declared.

## Reference

[1] Pallast N, Diedenhofen M, Blaschke S, Wieters F, Wiedermann D, Hoehn M,
Fink GR, Aswendt M. Processing pipeline for Atlas-based Imaging Data Analysis
(AIDA) of structural and functional mouse brain MRI. *Frontiers in
Neuroinformatics*. 2019;13:42. https://doi.org/10.3389/fninf.2019.00042
