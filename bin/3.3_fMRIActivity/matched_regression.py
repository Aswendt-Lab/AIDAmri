"""One temporal operator for BOLD and every design column in the activity stage."""

import json
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.signal import butter, sosfiltfilt

from common.fmri_physio import matrix_edge_frames
from helper_tools.regression_auto import Run_Mouse_Regression as mouse


class TemporalFilter:
    """Input is time by series, after discarding the initial volumes."""

    def __init__(self, mode, tr, frames, cutoff_seconds=100.0):
        self.tr = tr
        self.frames = frames
        self.mode = mode
        self.sos = None
        if not np.isfinite(tr) or tr <= 0 or frames < 6:
            raise ValueError("Check TR and number of retained frames")
        self.edge = matrix_edge_frames(mode, tr)
        self.cutoff_seconds = cutoff_seconds
        self.sigma = round(cutoff_seconds / (2 * tr), 6)
        if not np.isfinite(self.sigma) or self.sigma <= 1:
            raise ValueError("High-pass frequency must be below Nyquist")
        if mode != "highpass":
            high = {"bp100": 0.10, "bp200": 0.20}[mode]
            if cutoff_seconds != 100 or high >= 0.5 / tr:
                raise ValueError(
                    "Bandpass requires 100 s high-pass and upper cutoff below Nyquist"
                )
            if frames <= max(15, 2 * self.edge + 5):
                raise ValueError(
                    "Too few frames for bandpass padding and edge trimming"
                )
            self.sos = butter(4, high, btype="lowpass", fs=1 / tr, output="sos")

    def __call__(self, x):
        x = np.asarray(x, dtype=np.float64)
        if len(x) != self.frames or not np.isfinite(x).all():
            raise ValueError("Invalid frame count or nonfinite temporal input")
        return self.after_highpass(mouse.fsl_highpass(x, self.sigma))

    def after_highpass(self, x):
        """SUSAN BOLD already passed through FSL -bptf in the nuisance arm."""
        x = np.asarray(x, dtype=np.float64)
        if not np.isfinite(x).all():
            raise ValueError("Nonfinite high-passed signal")
        y = x - x.mean(axis=0)
        if self.sos is not None:
            y = sosfiltfilt(self.sos, y, axis=0, padtype="odd", padlen=15)
            y -= y.mean(axis=0)
        return y

    def metadata(self):
        return dict(
            temporal_filter=self.mode,
            tr_seconds=self.tr,
            retained_frames=self.frames,
            highpass_seconds=self.cutoff_seconds,
            highpass_sigma_volumes=self.sigma,
            butterworth_sos=self.sos.tolist() if self.sos is not None else None,
            odd_padding_frames=15 if self.sos is not None else 0,
            matrix_trim_each=self.edge,
        )


def save_image(image, values, dest, tr):
    out = nib.Nifti1Image(values, image.affine, header=image.header.copy())
    out.set_data_dtype(np.float32)
    out.header.set_zooms((*image.header.get_zooms()[:3], tr))
    out.header.set_xyzt_units(image.header.get_xyzt_units()[0], "sec")
    out.set_sform(*image.get_sform(coded=True))
    out.set_qform(*image.get_qform(coded=True))
    nib.save(out, dest)


def prepare_recorded_slice(slc, table, folder, temporal):
    """Keep the original tables intact and pass the matched design to FSL."""
    folder = Path(folder)
    image = nib.load(slc)
    values = image.get_fdata(dtype=np.float32)
    if image.ndim != 4 or image.shape[-1] != temporal.frames:
        raise ValueError("Recorded slice does not match the retained frame count")
    series = values.reshape(-1, temporal.frames).T
    filtered = temporal(series) + series.mean(axis=0, dtype=np.float64)
    dest = folder / Path(slc).name
    save_image(image, filtered.T.reshape(values.shape), dest, temporal.tr)
    design = np.loadtxt(table, ndmin=2)
    # The writer rounds to six decimals. Restore the exact polynomial basis
    # so the high-pass cannot turn linear drift into a rounding-noise column.
    t = np.linspace(-1, 1, temporal.frames)
    drift = np.column_stack((t, t**2, t**3))
    if not np.allclose(design[:, -3:], drift, atol=1e-6):
        raise ValueError("Unexpected drift columns in the recorded design")
    design[:, -3:] = drift
    matched = temporal(design)
    # Local linear detrending annihilates linear drift. Drop the null column
    # and remap the subsequent one-based FSL indices.
    matched = np.delete(matched, -3, axis=1)
    design_file = folder / Path(table).name
    np.savetxt(design_file, matched, fmt="%.16g", delimiter="\t")
    return str(dest), str(design_file)


def finish_bold(source, output, temporal, *, tissue=None, func=None, stem=None):
    """Finish filtering the FSL high-passed SUSAN image and optionally fit Allen nuisance."""
    image = nib.load(source)
    values = image.get_fdata(dtype=np.float32, caching="unchanged")
    if image.ndim != 4 or image.shape[-1] != temporal.frames:
        raise ValueError("Unexpected prefilter BOLD shape")
    folder = Path(output).parent
    if tissue is not None:
        func = Path(func)
        mask = (
            mouse.spatial_data(mouse.one_file(func, stem + "*Bet_mask.nii.gz"), image)
            > 0
        )
        parental = mouse.spatial_data(
            mouse.one_file(func, stem + "*Bet_AnnoSplit_parental.nii.gz"), image
        )
        detail = mouse.spatial_data(
            mouse.one_file(func, stem + "*Bet_AnnoSplit.nii.gz"), image
        )
        mask &= np.ptp(values, axis=-1) > 0
        wm, csf = mouse.select_tissues(mask, parental, detail)
        if not wm.any() or not csf.any():
            raise ValueError(
                "Allen nuisance requires both WM and ventricular CSF coverage"
            )
        raw = nib.load(tissue)
        mouse.validate_spatial_grid(raw, image, tissue)
        if raw.shape != image.shape:
            raise ValueError("Pre-smoothing tissue and BOLD dimensions differ")
        series = raw.get_fdata(dtype=np.float32, caching="unchanged")[wm | csf].T
        pc = mouse.components(temporal(series), 1)
        traces = mouse.read_motion(
            func / "rs-fMRI_mcf" / (stem + "_mcf.mat"), image.shape[2], temporal.frames
        )
        motion = [temporal(trace) for trace in traces]
        names = ["aCompCor_1"] + [
            f"slice_{z:02d}_{name}"
            for z in range(len(motion))
            for name in ("Rz", "Tx", "Ty")
        ]
        np.savetxt(
            folder / "nuisance_regressors.tsv",
            np.column_stack([pc, *motion]),
            delimiter="\t",
            header="\t".join(names),
            comments="",
            fmt="%.16g",
        )
        for name, selected in (("wm", wm), ("csf", csf)):
            nib.save(
                nib.Nifti1Image(selected.astype(np.uint8), image.affine),
                folder / f"{name}_used.nii.gz",
            )
        info = dict(
            temporal.metadata(),
            preset=f"joint1-{'hp' if temporal.sos is None else temporal.mode}-75",
            subtraction_fraction=0.75,
            white_matter_voxels=int(wm.sum()),
            csf_voxels=int(csf.sum()),
            tissue_source=Path(tissue).name,
        )
        (folder / "regression_qc.json").write_text(json.dumps(info, indent=2) + "\n")

    for z in range(image.shape[2]):
        slab = values[:, :, z, :]
        series = slab.reshape(-1, temporal.frames).T
        filtered = temporal.after_highpass(series)
        if tissue is not None:
            selected = mask[:, :, z].ravel()
            y = filtered[:, selected]
            residual = mouse.subtract_nuisance(y, np.column_stack([motion[z], pc]), 0)
            filtered[:, selected] = y + 0.75 * (residual - y)
        slab[:] = (filtered + series.mean(axis=0, dtype=np.float64)).T.reshape(
            slab.shape
        )
    save_image(image, values, output, temporal.tr)
