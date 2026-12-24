#!/usr/bin/env python3
"""Run per-slice motion and atlas-based CompCor regression on processed Allen mouse EPI."""

import argparse
import json
import re
import tempfile
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple

import nibabel as nib
import numpy as np
from scipy import sparse
from scipy.linalg import svd
from scipy.signal import butter, detrend, sosfiltfilt

WHITE_MATTER_LABELS = (776, 2776, 784, 2784)
VENTRICULAR_LABELS = (81, 129, 145, 2081, 2129, 2145)
SEED_LABELS = {"S1_L": 329, "S1_R": 2329, "ACA_R": 2031}
MOTION_COLUMNS = (2, 3, 4)  # MCFLIRT Rz, Tx, Ty
PASSBAND_HZ = (0.01, 0.20)  # Motion regressors only.
BOLD_LOWPASS_HZ = 0.20
LOWPASS_PADLEN = 15
DISCARDED_VOLUMES = 5
DEFAULT_PRESET = "joint1-bp-75"
DEFAULT_TISSUE_SOURCE_MODE = "rgrthres"


class Settings(NamedTuple):
    components: int
    motion_filter: str
    fraction: float


PRESETS = {
    "joint1-bp-75": Settings(1, "bp", 0.75),
    "joint1-bp-100": Settings(1, "bp", 1.0),
    "joint1-hp-75": Settings(1, "hp", 0.75),
    "joint2-hp-50": Settings(2, "hp", 0.50),
    "joint3-bp-50": Settings(3, "bp", 0.50),
    "joint2-bp-50": Settings(2, "bp", 0.50),  # Historical N0 comparator
}


def resolve_settings(preset, separate_tissues, n_components, subtraction_fraction):
    if separate_tissues:
        if preset is not None:
            raise ValueError("Joint presets cannot be combined with separate tissues")
        base = Settings(2, "hp", 0.50)
    else:
        name = DEFAULT_PRESET if preset is None else preset
        if name not in PRESETS:
            raise ValueError(f"Unknown nuisance preset: {name}")
        base = PRESETS[name]
    count = base.components if n_components is None else n_components
    fraction = base.fraction if subtraction_fraction is None else subtraction_fraction
    if separate_tissues and count != 2:
        raise ValueError("Separate tissue model requires one WM and one CSF component")
    if count < 1 or not 0 <= fraction <= 1:
        raise ValueError(
            "Use a positive component count and a fraction between 0 and 1"
        )
    return Settings(count, base.motion_filter, fraction)


def data_files(directory, pattern):
    return sorted(
        path
        for path in directory.glob(pattern)
        if not path.name.startswith("._") and path.is_file()
    )


def one_file(directory, pattern):
    matches = data_files(directory, pattern)
    if len(matches) != 1:
        raise ValueError(f"Expected one {pattern} in {directory}, found {len(matches)}")
    return matches[0]


def validate_spatial_grid(image, reference, path):
    if image.shape[:3] != reference.shape[:3]:
        raise ValueError(f"Spatial shape mismatch: {path}")
    corners = (
        np.array(np.meshgrid(*[(0, n - 1) for n in image.shape[:3]])).reshape(3, -1).T
    )
    displacement = np.linalg.norm(
        nib.affines.apply_affine(image.affine, corners)
        - nib.affines.apply_affine(reference.affine, corners),
        axis=1,
    )
    if not np.isfinite(displacement).all() or displacement.max() > 0.1 * min(
        reference.header.get_zooms()[:3]
    ):
        raise ValueError(f"Spatial affine mismatch: {path}")


def spatial_data(path, reference):
    image = nib.load(path)
    if len(image.shape) != 3:
        raise ValueError(f"Expected a 3D spatial image: {path}")
    validate_spatial_grid(image, reference, path)
    return np.asanyarray(image.dataobj)


def get_inputs(func):
    path = one_file(func / "regr", "*_SFRGR.nii.gz")
    stem = path.name.removesuffix(".nii.gz")
    raw_stem = stem.split("_mcf", 1)[0]
    return (
        path,
        one_file(func, f"{raw_stem}*Bet_mask.nii.gz"),
        one_file(func, f"{raw_stem}*Bet_AnnoSplit_parental.nii.gz"),
        func / "rs-fMRI_mcf" / f"{raw_stem}_mcf.mat",
        func / f"{raw_stem}.json",
    )


def repetition_time(image, sidecar):
    header_tr = float(image.header.get_zooms()[3])
    unit = image.header.get_xyzt_units()[1]
    if unit == "sec":
        return header_tr
    if unit == "msec":
        return header_tr / 1000

    # Some intermediate FSL outputs lose temporal units. Use the BIDS sidecar
    # as the authoritative source instead of assuming the header is in seconds.
    metadata = json.loads(sidecar.read_text())
    if "RepetitionTime" in metadata:
        return float(metadata["RepetitionTime"])
    timing = np.asarray(metadata.get("VolumeTiming", []), dtype=float)
    if timing.shape != (image.shape[3] + DISCARDED_VOLUMES,):
        raise ValueError(f"No usable repetition time in {sidecar}")
    intervals = np.diff(timing)
    if not np.allclose(intervals, intervals[0], atol=1e-4, rtol=1e-4):
        raise ValueError(f"Nonuniform volume timing in {sidecar}")
    return float(intervals[0])


def tissue_input(source, mode):
    if mode == "rgrthres":
        stem = source.name.removesuffix("_SFRGR.nii.gz")
        tissue = source.with_name(f"{stem}_RGRthres.nii.gz")
        if not tissue.is_file():
            raise FileNotFoundError(f"Missing pre-smoothing tissue input: {tissue}")
        return tissue
    return source


@lru_cache(maxsize=8)
def local_fit(frames, highpass_sigma):
    """Construct the weighted local fit used by FSL -bptf."""
    high_radius = int(3 * highpass_sigma)
    high_rows, high_cols, high_coefficients = [], [], []
    for frame in range(frames):
        high_neighbors = np.arange(
            max(0, frame - high_radius), min(frames, frame + high_radius + 1)
        )
        offset = (high_neighbors - frame).astype(np.float64)
        weight = np.exp(-0.5 * (offset / highpass_sigma) ** 2)
        linear = weight @ offset
        quadratic = weight @ (offset**2)
        # Evaluate the Gaussian-weighted linear fit at the center frame.
        intercept = (
            weight
            * (quadratic - linear * offset)
            / (quadratic * weight.sum() - linear**2)
        )
        high_rows.extend([frame] * len(high_neighbors))
        high_cols.extend(high_neighbors)
        high_coefficients.extend(intercept)

    return sparse.csr_matrix(
        (high_coefficients, (high_rows, high_cols)), shape=(frames, frames)
    )


def fsl_highpass(series, sigma):
    highpass = local_fit(len(series), sigma)
    series = np.asarray(series, dtype=np.float64)
    return series - highpass @ series


def read_motion(directory, n_slices, n_volumes):
    by_slice = {}
    for path in data_files(directory, "*.par"):
        match = re.search(r"(\d{4})\.nii(?:\.gz)?\.par$", path.name)
        if match is None or int(match[1]) in by_slice:
            raise ValueError(f"Unexpected or duplicate slice motion filename: {path}")
        by_slice[int(match[1])] = path
    if set(by_slice) != set(range(n_slices)):
        raise ValueError(
            f"Motion files do not cover all {n_slices} native slices: {directory}"
        )
    traces = []
    for index in range(n_slices):
        table = np.loadtxt(by_slice[index], ndmin=2)
        if (
            table.shape != (n_volumes + DISCARDED_VOLUMES, 6)
            or not np.isfinite(table).all()
        ):
            raise ValueError(
                f"Unexpected motion table shape or values: {by_slice[index]}"
            )
        traces.append(table[DISCARDED_VOLUMES:, MOTION_COLUMNS])
    return traces


def components(series, count):
    sd = series.std(axis=0)
    columns = sd > np.finfo(np.float32).eps
    if columns.sum() < count:
        raise ValueError("Too few variable WM/CSF time courses")
    standardized = series[:, columns] / sd[columns]
    left, singular, _ = svd(standardized, full_matrices=False)
    if (
        singular[count - 1]
        <= singular[0] * max(standardized.shape) * np.finfo(singular.dtype).eps
    ):
        raise ValueError("WM/CSF time courses have insufficient rank")
    return left[:, :count]


def subtract_nuisance(data, regressors, ridge):
    centered = regressors - regressors.mean(axis=0)
    sd = centered.std(axis=0)
    valid = sd > 1e-10
    design = centered[:, valid] / sd[valid]
    if ridge:
        penalty = ridge * np.eye(design.shape[1])
        weights = np.linalg.solve(design.T @ design + penalty, design.T @ data)
    else:
        weights = np.linalg.lstsq(design, data, rcond=1e-8)[0]
    return data - design @ weights


def pair_correlations(series):
    results = {}
    for a, b in (("S1_L", "S1_R"), ("S1_L", "ACA_R"), ("S1_R", "ACA_R")):
        if a in series and b in series and min(series[a].std(), series[b].std()) > 0:
            results[f"{a}__{b}"] = float(np.corrcoef(series[a], series[b])[0, 1])
    return results


def select_tissues(mask, labels, detail):
    ventricles = np.isin(detail, VENTRICULAR_LABELS)
    wm = mask & np.isin(labels, WHITE_MATTER_LABELS) & ~ventricles
    csf = mask & ventricles & (labels == 0)
    if np.any(wm & csf) or np.any(
        (wm | csf) & np.isin(labels, list(SEED_LABELS.values()))
    ):
        raise ValueError("Overlapping Allen tissue or seed labels")
    return wm, csf


def lowpass_bold(values, sos):
    """Filter along the last axis and restore each voxel's temporal mean."""
    if not np.isfinite(values).all():
        raise ValueError("Whole-volume BOLD low-pass requires finite time series")
    mean = values.mean(axis=-1, keepdims=True, dtype=np.float64)
    result = sosfiltfilt(sos, values - mean, axis=-1, padtype="odd", padlen=LOWPASS_PADLEN)
    return result - result.mean(axis=-1, keepdims=True) + mean


def run_scan(
    func,
    output,
    n_components=None,
    ridge=0.0,
    subtraction_fraction=None,
    tissue_source_mode=DEFAULT_TISSUE_SOURCE_MODE,
    separate_tissues=False,
    *,
    preset=None,
    bold_lowpass_hz=None,
):
    settings = resolve_settings(
        preset, separate_tissues, n_components, subtraction_fraction
    )
    n_components, motion_filter, subtraction_fraction = settings
    effective_preset = "custom"
    if (
        not separate_tissues
        and ridge == 0
        and tissue_source_mode == DEFAULT_TISSUE_SOURCE_MODE
    ):
        effective_preset = next(
            (key for key, value in PRESETS.items() if value == settings), "custom"
        )
    marker = func / "regr" / "processing.json"
    if marker.is_file():
        previous = json.loads(marker.read_text())
        if previous.get("regression") != "none" or previous.get("temporal_filter") not in (
            "historical", "highpass"
        ) or not np.isclose(previous.get("highpass_seconds", 100), 100):
            raise ValueError(
                "Standalone regression needs an unregressed 100 s high-pass baseline. "
                "Run process_fMRI.py --regression none --temporal-filter highpass."
            )
    source, mask_file, atlas_file, motion_dir, sidecar = get_inputs(func)
    tissue_file = tissue_input(source, tissue_source_mode)
    detail_file = one_file(func, "*Bet_AnnoSplit.nii.gz")
    image = nib.load(source)
    if len(image.shape) != 4:
        raise ValueError(f"Expected a 4D native EPI: {source}")
    tr = repetition_time(image, sidecar)
    if (
        not np.isfinite(tr)
        or tr <= 0
        or (motion_filter == "bp" and PASSBAND_HZ[1] >= 0.5 / tr)
    ):
        raise ValueError(
            f"Invalid TR or passband exceeds Nyquist at TR={tr:g} s: {source}"
        )
    if bold_lowpass_hz is not None:
        if bold_lowpass_hz != BOLD_LOWPASS_HZ:
            raise ValueError("Only a 0.20 Hz BOLD low-pass is supported")
        if bold_lowpass_hz >= 0.5 / tr:
            raise ValueError("BOLD low-pass cutoff must be below Nyquist")
    edge = round(30 / tr)
    if image.shape[3] <= 2 * edge + 5:
        raise ValueError(f"Too few frames after trimming filter edges: {source}")
    if motion_filter == "bp":
        filter_sos = butter(2, PASSBAND_HZ, btype="bandpass", fs=1 / tr, output="sos")

    def bandpass(values):
        result = sosfiltfilt(filter_sos, detrend(values, axis=0), axis=0)
        return result - result.mean(axis=0)

    def prepare_bold(values):
        return values - values.mean(axis=0)

    mask = spatial_data(mask_file, image) > 0
    labels = spatial_data(atlas_file, image)
    data = image.get_fdata(dtype=np.float32, caching="unchanged")
    if not np.isfinite(data[mask]).all():
        raise ValueError(f"Non-finite values in the brain mask: {source}")
    mask &= (data.max(axis=-1) - data.min(axis=-1)) > 0
    wm, csf = select_tissues(mask, labels, spatial_data(detail_file, image))
    if not np.any(wm) or not np.any(csf):
        raise ValueError(
            f"Tissue selection and EPI coverage leave an empty WM or CSF mask: {source}"
        )
    tissue_mask = wm | csf
    tissue_filter = "upstream_sfrgr"
    tissue_filter_sigmas = None
    if tissue_file == source:
        tissue_series = prepare_bold(data[tissue_mask].T)
    else:
        tissue_image = nib.load(tissue_file)
        validate_spatial_grid(tissue_image, image, tissue_file)
        if tissue_image.shape != image.shape or not np.isclose(
            repetition_time(tissue_image, sidecar), tr
        ):
            raise ValueError(
                f"Tissue and BOLD frame count or TR mismatch: {tissue_file}"
            )
        tissue_series = tissue_image.get_fdata(dtype=np.float32, caching="unchanged")[
            tissue_mask
        ].T
        if not np.isfinite(tissue_series).all():
            raise ValueError(f"Non-finite values in the tissue mask: {tissue_file}")
        # Legacy regress.py passes the sigmas to fslmaths with six decimal places.
        tissue_filter_sigmas = [round(100 / (2 * tr), 6)]
        tissue_series = fsl_highpass(tissue_series, *tissue_filter_sigmas)
        tissue_series -= tissue_series.mean(axis=0)
        tissue_filter = "matched_fsl_highpass"
    if separate_tissues:
        compcor = np.column_stack(
            [
                components(tissue_series[:, selected[tissue_mask]], 1)
                for selected in (wm, csf)
            ]
        )
    else:
        compcor = components(tissue_series, n_components)
    motion = [
        (
            fsl_highpass(trace, round(100 / (2 * tr), 6))
            if motion_filter == "hp"
            else bandpass(trace)
        )
        for trace in read_motion(motion_dir, image.shape[2], image.shape[3])
    ]

    corrected = data.copy()  # Preserve baseline voxels outside the regression mask.
    before_seeds, after_seeds = {}, {}
    before_sum = np.zeros((len(SEED_LABELS), image.shape[3]))
    after_sum = np.zeros_like(before_sum)
    seed_counts = np.zeros(len(SEED_LABELS), dtype=int)
    removed_variance = []
    for index, trace in enumerate(motion):
        active = mask[:, :, index]
        if not np.any(active):
            continue
        original = data[:, :, index][active].T
        filtered = prepare_bold(original)
        full_residual = subtract_nuisance(
            filtered, np.column_stack([trace, compcor]), ridge
        )
        residual = filtered - subtraction_fraction * (filtered - full_residual)
        corrected[:, :, index][active] = (residual + original.mean(axis=0)).T

        power = np.square(filtered).sum(axis=0)
        variable = power > 0
        removed_variance.extend(
            1 - np.square(residual[:, variable]).sum(axis=0) / power[variable]
        )
        slice_labels = labels[:, :, index][active]
        for seed_index, label in enumerate(SEED_LABELS.values()):
            selected = slice_labels == label
            seed_counts[seed_index] += selected.sum()
            before_sum[seed_index] += filtered[:, selected].sum(axis=1)
            after_sum[seed_index] += residual[:, selected].sum(axis=1)

    if bold_lowpass_hz is not None:
        # Atlas means include voxels outside the regression mask. Filter the
        # whole output, one slice at a time to bound temporary memory.
        sos = butter(4, bold_lowpass_hz, btype="lowpass", fs=1 / tr, output="sos")
        for index in range(corrected.shape[2]):
            slab = corrected[:, :, index, :]
            slab[:] = lowpass_bold(slab, sos)
        for index, label in enumerate(SEED_LABELS.values()):
            after_sum[index] = corrected[mask & (labels == label)].sum(
                axis=0, dtype=np.float64
            )

    # Omit filter edges from the descriptive connectivity metrics.
    for index, name in enumerate(SEED_LABELS):
        if seed_counts[index]:
            before_seeds[name] = before_sum[index, edge:-edge] / seed_counts[index]
            after_seeds[name] = after_sum[index, edge:-edge] / seed_counts[index]

    qc = {
        "source": str(source),
        "brain_mask": str(mask_file),
        "tissue_atlas": str(atlas_file),
        "tissue_source": str(tissue_file),
        "tissue_temporal_filter": tissue_filter,
        "tissue_filter_sigmas_volumes": tissue_filter_sigmas,
        "motion_directory": str(motion_dir),
        "tr_seconds": tr,
        "volumes": image.shape[3],
        "csf_atlas": str(detail_file),
        "bold_temporal_filter": "upstream_sfrgr",
        "preset": effective_preset,
        "motion_filter": motion_filter,
        "motion_passband_hz": PASSBAND_HZ if motion_filter == "bp" else None,
        "motion_highpass_seconds": 100 if motion_filter == "hp" else None,
        "separate_tissues": separate_tissues,
        "aCompCor_components": n_components,
        "ridge_penalty": ridge,
        "subtraction_fraction": subtraction_fraction,
        "brain_voxels": int(mask.sum()),
        "white_matter_voxels": int(wm.sum()),
        "csf_voxels": int(csf.sum()),
        "seed_voxels": {name: int(n) for name, n in zip(SEED_LABELS, seed_counts)},
        "median_in_sample_voxel_variance_removed": float(np.median(removed_variance)),
        "baseline_correlations": pair_correlations(before_seeds),
        "denoised_correlations": pair_correlations(after_seeds),
    }

    tag = ""
    if bold_lowpass_hz is not None:
        tag = "_lp200mHz"
        qc.update(
            bold_temporal_filter="upstream_sfrgr_then_post_regression_lowpass",
            bold_lowpass_hz=bold_lowpass_hz,
            bold_lowpass_method="whole-volume Butterworth order 4, forward-backward, mean restored",
            bold_lowpass_padding={"type": "odd", "frames": LOWPASS_PADLEN},
            variance_removed_stage="before_lowpass",
        )

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=".regression-", dir=output.parent
    ) as staging:
        stage = Path(staging)
        for name, selected in (("wm", wm), ("csf", csf)):
            nib.save(
                nib.Nifti1Image(selected.astype(np.uint8), image.affine),
                stage / f"{name}_used.nii.gz",
            )
        denoised = nib.Nifti1Image(corrected, image.affine, header=image.header.copy())
        denoised.set_data_dtype(np.float32)
        denoised.header.set_zooms((*image.header.get_zooms()[:3], tr))
        denoised.header.set_xyzt_units(image.header.get_xyzt_units()[0], "sec")
        denoised.set_sform(*image.get_sform(coded=True))
        denoised.set_qform(*image.get_qform(coded=True))
        stem = source.name.removesuffix(".nii.gz").removesuffix("_BET")
        nib.save(denoised, stage / f"{stem}_nuisance-regressed{tag}_bold.nii.gz")
        columns = [f"aCompCor_{i + 1}" for i in range(n_components)]
        if separate_tissues:
            columns = ["WM_PC1", "CSF_PC1"]
        columns += [
            f"slice_{i:02d}_{p}" for i in range(len(motion)) for p in ("Rz", "Tx", "Ty")
        ]
        np.savetxt(
            stage / "nuisance_regressors.tsv",
            np.column_stack([compcor, *motion]),
            delimiter="\t",
            fmt="%.9g",
            header="\t".join(columns),
            comments="",
        )
        (stage / "regression_qc.json").write_text(
            json.dumps(qc, indent=2, allow_nan=False) + "\n"
        )
        # Publish a complete subject/session result atomically.
        stage.rename(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input_root", type=Path, help="Processed dataset containing sub-*/ses-*/func"
    )
    parser.add_argument(
        "output_root", type=Path, help="Separate directory for corrected results"
    )
    parser.add_argument(
        "--subject",
        action="append",
        help="Process a subject ID, e.g. sub-demo1; repeatable",
    )
    parser.add_argument(
        "--bold-lowpass-hz",
        type=float,
        choices=(BOLD_LOWPASS_HZ,),
        help="Apply a final 0.20 Hz zero-phase BOLD low-pass after regression (default off)",
    )
    model = parser.add_mutually_exclusive_group()
    model.add_argument(
        "--preset",
        choices=PRESETS,
        help=f"Joint WM/CSF model (default: {DEFAULT_PRESET})",
    )
    parser.add_argument(
        "--components", type=int, help="Override the preset WM/CSF PC count"
    )
    parser.add_argument(
        "--subtraction-fraction",
        type=float,
        help="Override the fraction of the full nuisance fit to subtract (0 to 1)",
    )
    parser.add_argument(
        "--tissue-source",
        choices=("rgrthres", "sfrgr"),
        default=DEFAULT_TISSUE_SOURCE_MODE,
        help="Tissue input when _SFRGR is available (default: %(default)s)",
    )
    parser.add_argument(
        "--ridge",
        type=float,
        default=0.0,
        help="Penalty on standardized nuisance coefficients (default: 0, ordinary least squares)",
    )
    model.add_argument(
        "--separate-tissues",
        action="store_true",
        help="Experimental WM PC1 and ventricular PC1 with BOLD-matched motion high-pass",
    )
    args = parser.parse_args()
    source, destination = args.input_root.resolve(), args.output_root.resolve()
    if source == destination or source in destination.parents:
        parser.error("Output must be outside the input dataset")
    if not np.isfinite(args.ridge) or args.ridge < 0:
        parser.error("Ridge must be finite and nonnegative")
    try:
        resolve_settings(
            args.preset,
            args.separate_tissues,
            args.components,
            args.subtraction_fraction,
        )
    except ValueError as error:
        parser.error(str(error))
    selected = set(args.subject or [])
    scans = [
        p
        for p in sorted(source.glob("sub-*/ses-*/func"))
        if not selected or p.parent.parent.name in selected
    ]
    missing = selected - {p.parent.parent.name for p in scans}
    if not scans or missing:
        parser.error(
            f"No matching inputs in {source}; unmatched subject IDs: {sorted(missing)}"
        )

    completed = failed = 0
    for func in scans:
        relative = func.relative_to(source)
        output = destination / relative
        if output.exists():
            print(f"Refusing to overwrite {output}", flush=True)
            failed += 1
            continue
        try:
            run_scan(
                func,
                output,
                args.components,
                args.ridge,
                args.subtraction_fraction,
                args.tissue_source,
                args.separate_tissues,
                preset=args.preset,
                bold_lowpass_hz=args.bold_lowpass_hz,
            )
        except (
            OSError,
            ValueError,
            np.linalg.LinAlgError,
            nib.filebasedimages.ImageFileError,
        ) as error:
            failed += 1
            print(f"FAILED {relative}: {error}", flush=True)
        else:
            completed += 1
            print(f"OK {relative}", flush=True)
    print(f"Completed {completed}; failed {failed}", flush=True)
    return int(failed > 0)


if __name__ == "__main__":
    raise SystemExit(main())
