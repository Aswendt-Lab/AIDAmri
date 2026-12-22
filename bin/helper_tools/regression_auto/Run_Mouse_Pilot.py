"""Run a paired Allen mouse comparison from converted Bruker studies."""

import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager

import nibabel as nib
import numpy as np

BIN = Path(__file__).resolve().parents[2]
LIB = BIN.parent / "lib"
for name in ("", "2.1_T2PreProcessing", "2.3_fMRIPreProcessing", "3.3_fMRIActivity"):
    sys.path.insert(0, str(BIN / name))
os.environ.setdefault("FSLOUTPUTTYPE", "NIFTI_GZ")
os.environ.setdefault("NIPYPE_NO_ET", "1")


@contextmanager
def stage(dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    old = Path.cwd()
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        try:
            os.chdir(tmp)
            yield Path(tmp)
        finally:
            os.chdir(old)
        Path(tmp).rename(dest)


def one(folder, pattern):
    files = list(folder.glob(pattern))
    if len(files) != 1:
        raise ValueError(f"Expected one {pattern} in {folder}, got {len(files)}")
    return files[0]


def motion(epi, work):
    import process_fMRI

    folder = work / "rs-fMRI_niiData"
    folder.mkdir()
    par = work / "rs-fMRI_mcf" / (epi.name.split(".")[0] + "_mcf.mat")
    par.mkdir(parents=True)
    shutil.copy2(epi, folder)
    process_fMRI.fsl_SeparateSliceMoCo(str(folder / epi.name), str(par))
    if len(list(par.glob("*.par"))) != nib.load(epi).shape[2]:
        raise ValueError("Missing motion estimates")


def register(t2, epi, work):
    import applyMICO
    from common.bet import applyBET
    from preProcessing_fMRI import smoothIMG

    shutil.copy2(t2, work)
    shutil.copy2(epi, work)
    corrected = applyMICO.run_MICO(str(work / t2.name), str(work))
    ref = applyBET(corrected, 0.15, 45)
    target = applyBET(smoothIMG(str(work / epi.name), str(work)), 0.15, 45)
    template = LIB / "NP_template_sc0.nii.gz"

    def run(*cmd):
        subprocess.run(cmd, check=True, cwd=work)

    run(
        "reg_aladin",
        "-ref",
        ref,
        "-flo",
        template,
        "-res",
        "affine.nii.gz",
        "-aff",
        "aff.txt",
    )
    run(
        "reg_f3d",
        "-ref",
        ref,
        "-flo",
        template,
        "-sx",
        "3",
        "-sy",
        "3",
        "-sz",
        "3",
        "-jl",
        "0.3",
        "-res",
        "warped.nii.gz",
        "-cpp",
        "warp.nii",
        "-aff",
        "aff.txt",
    )
    run(
        "reg_aladin",
        "-ref",
        target,
        "-flo",
        ref,
        "-rigOnly",
        "-res",
        "rigid.nii.gz",
        "-aff",
        "rigid.txt",
    )
    for atlas, suffix in [
        ("annoVolume+2000_rsfMRI", "AnnoSplit_parental"),
        ("ARA_annotationR+2000", "AnnoSplit"),
    ]:
        inter = work / (suffix + ".nii.gz")
        out = target.split(".nii")[0] + "_" + suffix + ".nii.gz"
        run(
            "reg_resample",
            "-ref",
            ref,
            "-flo",
            LIB / (atlas + ".nii.gz"),
            "-trans",
            "warp.nii",
            "-inter",
            "0",
            "-res",
            inter,
        )
        run(
            "reg_resample",
            "-ref",
            target,
            "-flo",
            inter,
            "-trans",
            "rigid.txt",
            "-inter",
            "0",
            "-res",
            out,
        )


def design(func, meta, shape):
    import getSingleRegTable
    import i32Reader

    par = one(func / "rs-fMRI_mcf", "*.mat")
    slices, frames = shape[2], shape[3] - 5
    recording = meta["PhysioFile"]
    trigger, wave = i32Reader.getI32(recording, slices, frames)
    if len(trigger) != slices * frames or not np.allclose(
        np.diff(trigger.reshape(frames, slices), axis=0),
        meta["RepetitionTime"] * 1000,
        atol=1,
    ):
        raise ValueError("I32 trigger count or interval differs from BOLD")
    (func / "rawMonData").mkdir()
    files = sorted(par.glob("*.par"))
    for path in files:
        np.savetxt(path, np.loadtxt(path), delimiter="  ", fmt="%.12g")
    getSingleRegTable.getRegrTable(str(func), recording, str(par), physio_model="legacy")
    tables = sorted((func / "txtRegrPython").glob("*.txt"))
    if len(tables) != slices:
        raise ValueError("Incomplete design")
    for index, path in enumerate(tables):
        values = np.loadtxt(path)
        # Reorientation changes the acquisition index, but motion is already in image order.
        acquisition = slices - 1 - index if meta["ReverseSliceOrder"] else index
        phys = wave[trigger[acquisition::slices]]
        if meta["ReverseSliceOrder"]:
            values[:, :4] = phys
            np.savetxt(
                path,
                values,
                fmt="%.6f",
                delimiter="\t",
                header=path.read_text().splitlines()[0][1:],
                comments="#",
            )
        if (
            values.shape != (frames, 13)
            or not np.isfinite(values).all()
            or not np.allclose(values[:, :4], phys, atol=1e-6)
            or not np.allclose(
                values[:, 4:10], np.loadtxt(files[index])[:frames], atol=1e-6
            )
        ):
            raise ValueError(f"Unexpected design {path}")
    np.save(func / "wave.npy", wave[trigger[0] : trigger[-1] + 1])


def process(func, moco, registration, epi, physio):
    import regress

    sidecar = epi.with_name(epi.name.split(".")[0] + ".json")
    meta = json.loads(sidecar.read_text())
    shutil.copy2(sidecar, func)
    for p in registration.glob("*EPI*Bet_*.nii.gz"):
        shutil.copy2(p, func)
    shutil.copytree(moco / "rs-fMRI_mcf", func / "rs-fMRI_mcf")
    folder = func / "rs-fMRI_niiData"
    (folder / "temp").mkdir(parents=True)
    mcf = Path(shutil.copy2(one(moco / "rs-fMRI_niiData", "*_mcf.nii.gz"), folder))
    shape = nib.load(mcf).shape
    if physio:
        design(func, meta, shape)
    tr = meta["RepetitionTime"]
    regress.startRegression(str(mcf), TR=tr, stc=False)
    for suffix in ("SFRGR", "RGRthres"):
        path = one(func / "regr", "*_" + suffix + ".nii.gz")
        im = nib.load(path)
        if im.shape != (*shape[:3], shape[3] - 5):
            raise ValueError("Unexpected trimming")
        derived = nib.Nifti1Image(
            im.get_fdata(dtype=np.float32), im.affine, im.header.copy()
        )
        derived.header.set_zooms((*im.header.get_zooms()[:3], tr))
        derived.header.set_xyzt_units("mm", "sec")
        nib.save(derived, path)


def run_scan(root, subject):
    from Run_Mouse_Regression import run_scan as nuisance

    rel = Path(subject) / "ses-1" / "func"
    inp = root / "inputs" / rel
    epi = one(inp, "*.nii.gz")
    moco = root / "motion" / subject
    registration = root / "registration" / subject
    if not moco.exists():
        with stage(moco) as work:
            motion(epi, work)
    if not registration.exists():
        with stage(registration) as work:
            register(one(inp.parent / "anat", "*.nii.gz"), epi, work)
    baseline = root / "baseline" / rel
    recorded = root / "physio" / rel
    corrected = root / "nuisance" / rel
    for func in (baseline, recorded):
        if not func.exists():
            with stage(func) as work:
                process(work, moco, registration, epi, func == recorded)
    if not corrected.exists():
        nuisance(baseline, corrected, preset="joint2-bp-50")
    return dict(
        subject=subject,
        session="ses-1",
        before_file=one(baseline / "regr", "*_SFRGR.nii.gz"),
        after_file=one(corrected, "*_nuisance-regressed_bold.nii.gz"),
        alternative_file=one(recorded / "regr", "*_SFRGR.nii.gz"),
        atlas_file=one(baseline, "*Bet_AnnoSplit_parental.nii.gz"),
    )


def qc_panels(rows, root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from peakdet import peakdet
    from scipy.signal import welch

    qc = root / "qc"
    qc.mkdir(exist_ok=True)
    fig, axes = plt.subplots(
        len(rows), 5, figsize=(14, 2.7 * len(rows)), squeeze=False, layout="constrained"
    )
    traces, plots = plt.subplots(
        len(rows), 2, figsize=(12, 2.1 * len(rows)), squeeze=False, layout="constrained"
    )
    fig.suptitle(
        "Allen mouse registration   •   gold outline = template or T2   •   cyan = WM   •   magenta = CSF   •   orange = S1   •   green = right ACA"
    )
    traces.suptitle(
        "Recorded traces from retained triggers   •   10 seconds at mid-scan   •   peak counts use the full retained interval"
    )

    def vol(path):
        return nib.load(path).get_fdata(dtype=np.float32)

    overview, panels = plt.subplots(
        len(rows),
        1,
        figsize=(17, 1.35 * len(rows)),
        squeeze=False,
        layout="constrained",
    )
    overview.suptitle(
        "Median EPI • all slices in LIP order • one intensity scale per study • red outlines mark S1 and ACA"
    )
    history, history_axes = plt.subplots(
        len(rows), 4, figsize=(15, 1.9 * len(rows)), squeeze=False, layout="constrained"
    )
    history.suptitle(
        "Bilateral S1 before regression • left blue, right orange • percent from stage mean by retained volume"
    )
    stage_scores = []
    checks = []
    for i, r in enumerate(rows):
        reg = root / "registration" / r["subject"]
        out = r["after_file"].parent
        baseline = vol(r["before_file"])
        phys = vol(r["alternative_file"])
        if np.array_equal(baseline, phys):
            raise ValueError("Recorded arm identical to baseline")
        atlas = vol(r["atlas_file"])
        wm, csf = [vol(out / (name + "_used.nii.gz")) > 0 for name in ("wm", "csf")]
        s1 = np.isin(atlas, [329, 2329])
        aca = atlas == 2031
        epi = vol(one(reg, "*MP.nii.gz"))
        t2 = vol(one(reg, "*MicoBias.nii.gz"))
        label = r["subject"][-6:]
        eligible = (vol(one(reg, "*EPI*Bet_mask.nii.gz")) > 0) & (
            np.ptp(baseline, axis=-1) > 0
        )
        panel = panels[i, 0]

        # Match the last N frames to distinguish motion and temporal effects from regression.
        func = r["before_file"].parents[1]
        scores = {"subject": r["subject"]}
        for axis, (name, path) in zip(
            history_axes[i],
            [
                (
                    "Converted",
                    one(
                        root / "inputs" / r["subject"] / r["session"] / "func",
                        "*.nii.gz",
                    ),
                ),
                ("MCFLIRT", one(func / "rs-fMRI_niiData", "*_mcf.nii.gz")),
                ("Smoothed", one(func / "regr", "*_SRGR_smooth.nii.gz")),
                ("Baseline", None),
            ],
        ):
            stage_data = vol(path)[..., -baseline.shape[-1] :] if path else baseline
            signals = np.array(
                [
                    stage_data[atlas == label_id].mean(axis=0, dtype=np.float64)
                    for label_id in [329, 2329, 2031]
                ]
            )
            del stage_data
            correlation = np.corrcoef(signals)
            scores[name + "_s1"] = float(correlation[0, 1])
            scores[name + "_aca"] = float(correlation[0, 2])
            bilateral = signals[:2]
            axis.plot(
                100 * (bilateral / bilateral.mean(axis=1, keepdims=True) - 1).T, lw=0.9
            )
            axis.set_title(f"{label}  {name}   r={correlation[0,1]:.3f}", fontsize=10)
            axis.spines[["top", "right"]].set_visible(False)
        stage_scores.append(scores)

        def strip(volume):
            return np.hstack([sl.T for sl in np.moveaxis(volume, 2, 0)])

        panel.imshow(
            strip(epi), cmap="gray", vmin=np.median(epi), vmax=np.percentile(epi, 99.8)
        )
        panel.contour(strip(s1 | aca), levels=[0.5], colors=["#ff5533"], linewidths=0.5)
        panel.set_xticks(
            np.arange(epi.shape[2]) * epi.shape[0] + epi.shape[0] / 2,
            range(epi.shape[2]),
            fontsize=8,
        )
        panel.set_yticks([])
        panel.set_ylabel(label, rotation=0, labelpad=32, fontsize=9)
        checks.append(
            dict(
                subject=r["subject"],
                wm=wm.sum(),
                csf=csf.sum(),
                volume_median_epi=round(float(np.median(epi)), 3),
            )
        )
        for name, mask in [
            ("left", atlas == 329),
            ("right", atlas == 2329),
            ("aca", aca),
        ]:
            if not mask.any():
                raise ValueError("Missing seed " + name)
            checks[-1][name + "_voxels"] = mask.sum()
            checks[-1][name + "_median_epi"] = round(float(np.median(epi[mask])), 3)
            for arm, data in [("baseline", baseline), ("recorded", phys)]:
                checks[-1][name + "_" + arm + "_coverage"] = float(
                    (np.ptp(data[mask], axis=-1) > 0).mean()
                )
            checks[-1][name + "_nuisance_coverage"] = float(
                (mask & eligible).sum() / mask.sum()
            )
        for j, (ax, source, overlay, title) in enumerate(
            zip(
                axes[i],
                [t2, epi, epi, epi, epi],
                [vol(reg / "warped.nii.gz"), vol(reg / "rigid.nii.gz"), aca, s1, csf],
                ["Template on T2", "T2 on EPI", "ACA", "S1", "Tissue masks"],
            )
        ):
            z = (
                source.shape[2] // 2
                if j < 2
                else int(overlay.sum(axis=(0, 1)).argmax())
            )
            ax.imshow(
                source[:, :, z].T, cmap="gray", vmin=0, vmax=np.percentile(source, 99.8)
            )
            if j < 2:
                ax.contour(
                    overlay[:, :, z].T,
                    levels=[0.1 * np.nanmax(overlay)],
                    colors=["gold"],
                    linewidths=0.65,
                )
            else:
                for m, color in [
                    (wm, "cyan"),
                    (csf, "magenta"),
                    (s1, "orange"),
                    (aca, "lime"),
                ]:
                    layer = np.zeros((*m.shape[:2], 4))
                    layer[m[:, :, z]] = matplotlib.colors.to_rgba(color, 0.7)
                    ax.imshow(layer.transpose(1, 0, 2))
            ax.set_title(f"{label}   {title}   z={z}", fontsize=9)
            ax.axis("off")
        wave = np.load(r["alternative_file"].parents[1] / "wave.npy")
        mid = len(wave) // 2
        for ax, k, name in zip(plots[i], [0, 2], ["Respiration", "Cardiac"]):
            signal = wave[:, k]
            count = len(peakdet(signal * 20, delta=1)[0])
            rate = count * 60000 / len(signal)
            checks[-1][name + "_peaks_per_min"] = rate
            peak_label = ""
            if k == 0:
                hz, power = welch(signal, fs=1000, nperseg=16000)
                band = (hz >= 0.6) & (hz <= 4)
                peak_hz = float(hz[band][power[band].argmax()])
                checks[-1]["respiratory_band_peak_hz"] = peak_hz
                peak_label = f"   band peak {peak_hz:.2f} Hz"
            ax.plot(
                np.arange(10000) / 1000,
                signal[mid - 5000 : mid + 5000],
                lw=0.85,
                color="#007d85",
            )
            ax.set_title(
                f"{label}   {name}   {rate:.1f} detected peaks/min{peak_label}",
                fontsize=9,
            )
            ax.spines[["top", "right"]].set_visible(False)
    for f, name in [
        (fig, "01_registration"),
        (overview, "01_slice_coverage"),
        (history, "02_before_regression"),
        (traces, "02_recordings"),
    ]:
        f.savefig(qc / (name + ".png"), dpi=140)
        plt.close(f)
    save(qc / "coverage.csv", checks)
    save(qc / "preprocessing.csv", stage_scores)
    warnings = []
    for row in checks:
        for key in ["left", "right", "aca"]:
            median = row[key + "_median_epi"]
            reference = row["volume_median_epi"]
            if median <= 3 * reference:
                region = {"left": "left S1", "right": "right S1", "aca": "right ACA"}[
                    key
                ]
                warnings.append(
                    f"{row['subject']} {region} median EPI {median:g} vs whole-volume median {reference:g}."
                )
    warning = " ".join(warnings)
    if warning:
        warning = (
            "Review low signal (exploratory flag at ≤3 times the whole-volume median). "
            + warning
            + " These scans are retained. See the slice overview and leave-one-out comparison. "
        )
    (qc / "methods.txt").write_text(
        warning
        + "Exploratory paired pilot. Each row is a Bruker study. Identical slice motion correction, five discarded volumes, no slice timing correction, SUSAN smoothing and 100 s high-pass. Nuisance subtracts 50% of fitted motion and two tissue components from baseline. Recorded physiology uses the existing AIDAmri model with respiration, its derivative, selected motion and drift. Cardiac terms enter the design but are not selected for removal. Its legacy motion columns start five volumes earlier than retained BOLD. Inspect waveform and coverage QC before interpreting differences. Peak counts are threshold-dependent. The strongest 0.6–4 Hz respiratory spectral peak is shown as a cross-check, not a measured breathing rate. Targets were carried over from the rat study and have not been validated in mice."
    )
    return qc


def save(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Reuse complete stages for unchanged data and settings",
    )
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    root = args.output.resolve()
    raw = args.raw.resolve()
    if raw == root or raw in root.parents or args.workers < 1:
        parser.error("Choose an output outside raw data and positive worker count")
    root.mkdir(exist_ok=args.resume, parents=True)
    if not (root / "inputs").exists():
        from convert_mouse_pilot import convert

        with stage(root / "inputs") as work:
            convert(raw, work)
    with (root / "inputs" / "studies.csv").open() as f:
        studies = list(csv.DictReader(f))
    if not studies or any(Path(r["recording"]).parents[2] != raw for r in studies):
        parser.error("Study manifest does not match raw directory")
    from concurrent.futures import ProcessPoolExecutor
    from functools import partial

    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(partial(run_scan, root), [r["subject"] for r in studies]))
    save(root / "pairs.csv", rows)
    qc = qc_panels(rows, root)
    import Run_Specificity_Report_Regression as report

    return report.main(
        [
            "--manifest",
            str(root / "pairs.csv"),
            "--title",
            raw.name + " · Allen mouse",
            "-o",
            str(root / "report"),
            "--alternative-name",
            "Recorded physio",
            "--qc-dir",
            str(qc),
        ]
    )


if __name__ == "__main__":
    raise SystemExit(main())
