"""Secondary analyses of verified, unchanged AIDAmri batch outputs."""

import argparse, csv, hashlib, json, os, shutil, sys, tempfile
from pathlib import Path
from contextlib import chdir
import nibabel as nib
import numpy as np
from scipy.io import loadmat
from Run_Matched_Batch import one, digest
import Run_Mouse_Regression as nuisance
import Run_Specificity_Report_Regression as report


def split(rows):
    # Stable subject-level sampling, one acquisition per mouse. No scores used.
    used = set()
    roles = {}
    for length in (355, 105):
        eligible = sorted(
            [r for r in rows if int(r["frames"]) == length],
            key=lambda r: hashlib.sha256(
                ("mouse-v1/" + r["animal"] + "/" + r["session"]).encode()
            ).digest(),
        )
        n = 0
        for r in eligible:
            if r["animal"] in used:
                continue
            roles[r["subject"], r["session"]] = ["tuning", "evaluation"][n % 2]
            used.add(r["animal"])
            n += 1
            if n == 12:
                break
        if n != 12:
            raise ValueError("Require 12 distinct mice at each acquisition length")
    return roles


def read_batch(root):
    rows = []
    for group in sorted((root / "batch").glob("group*")):
        if not (group / "batch_verified").is_file():
            raise ValueError(group)
        with (group / "matched.csv").open() as f:
            rows.extend(dict(r, group=group.name) for r in csv.DictReader(f))
    return rows


def aligned_physio(func, out, tr):
    """Retain the original I32 columns, drift terms and stock regfilt selection."""
    import regress

    design = out / "txtRegrPython"
    design.mkdir(parents=True)
    data = out / "rs-fMRI_niiData"
    (data / "temp").mkdir(parents=True)
    image = Path(shutil.copy2(one(func / "rs-fMRI_niiData", "*_mcf.nii.gz"), data))
    slices, frames = nib.load(image).shape[2:]
    motion = one(func / "rs-fMRI_mcf", "*.mat")
    for s in range(slices):
        table = one(func / "txtRegrPython", f"*slice_{s:04}.txt")
        values = np.loadtxt(table)
        par = np.loadtxt(one(motion, f"*{s:04}.nii*.par"))
        if (
            values.shape != (frames - 5, 13)
            or par.shape != (frames, 6)
            or not np.allclose(values[:, 4:10], par[:-5], atol=6e-7)
        ):
            raise ValueError(f"Unexpected legacy motion offsets in {table}")
        values[:, 4:10] = par[5:]
        np.savetxt(
            design / table.name,
            values,
            fmt="%.6f",
            delimiter="\t",
            header=table.open().readline().strip(),
            comments="",
        )
    with chdir(out):
        regress.startRegression(str(image), TR=tr, stc=False)
    return one(out / "regr", "*_SFRGR.nii.gz")


def matrices(atlas, path, lib):
    import create_seed_rois, fsl_mean_ts

    labels = lib / "annotation_50CHANGEDanno_label_IDs+2000.txt"
    with tempfile.TemporaryDirectory(dir=path.parent) as temp:
        local = shutil.copy2(atlas, temp)
        roi = create_seed_rois.startSeedPoint(str(labels), local)
        fsl_mean_ts.start_fsl_mean_ts(
            str(path),
            roi,
            str(lib / "annoVolume+2000_rsfMRI.nii.txt"),
            "MasksTCsSplit.",
        )


def scores(path, atlas, lib, frames):
    im = nib.load(path)
    ref = nib.load(atlas)
    report.check_grid(im, ref)
    if im.shape[3] != frames - 5:
        raise ValueError(path)
    labels = np.asarray(ref.dataobj)
    data = im.get_fdata(dtype=np.float32)
    signals = []
    cover = []
    ids = [
        int(l.split()[1])
        for l in (lib / "annotation_50CHANGEDanno_label_IDs+2000.txt")
        .read_text()
        .splitlines()[1:]
        if l.strip()
    ]
    idx = []
    for label in report.Settings().labels:
        idx.append(ids.index(label))
        vox = data[labels == label]
        signals.append(vox.mean(axis=0, dtype=float))
        cover.append(float((np.ptp(vox, axis=1) > 0).mean()))
    x = np.corrcoef(signals)
    mat = loadmat(one(path.parent, "Matrix_PcorrR_Split.*.mat"))["matrix"][
        np.ix_(idx, idx)
    ]
    if not np.allclose(np.triu(x, 1), np.triu(mat, 1), atol=0.001):
        raise ValueError("Split matrix mismatch " + str(path))
    return dict(
        s=x[0, 1],
        a=x[0, 2],
        right=x[1, 2],
        contrast=x[0, 1] - x[0, 2],
        coverage=min(cover),
    ), np.array(signals)


def process(root, lib, r, role, amount=None):
    rel = Path(r["subject"]) / r["session"] / "func"
    batch = root / "batch" / r["group"]
    base = batch / "without_physio" / rel
    phys = batch / "with_physio" / rel
    dest = root / "derivatives" / rel
    tr = float(r["tr"])
    frames = int(r["frames"])
    atlas = one(base, "*Bet_AnnoSplit_parental.nii.gz")
    if not np.array_equal(
        nib.load(atlas).get_fdata(),
        nib.load(one(phys, "*Bet_AnnoSplit_parental.nii.gz")).get_fdata(),
    ):
        raise ValueError("Inconsistent native parcellations " + str(rel))
    if digest(one(phys / "rawMonData", "*.I32")) != r["sha256"]:
        raise ValueError(rel)
    files = {
        "baseline": one(base / "regr", "*_SFRGR.nii.gz"),
        "physio": one(phys / "regr", "*_SFRGR.nii.gz"),
    }
    if amount is None:
        out = dest / "nuisance"
        if not out.exists():
            nuisance.run_scan(base, out, preset="joint2-bp-50")
        files["nuisance"] = one(out, "*bold.nii.gz")
        if role in ("tuning", "evaluation"):
            out = dest / "aligned"
            if not (out / "done").exists():
                aligned_physio(phys, out, tr)
                (out / "done").touch()
            files["aligned"] = one(out / "regr", "*_SFRGR.nii.gz")
    else:
        files = {}
        out = dest / ("mouse" if role == "evaluation" else "mouse_full_fit")
        if not out.exists():
            nuisance.run_scan(base, out, 2, 0.0, amount, separate_tissues=True)
        files["mouse"] = one(out, "*bold.nii.gz")
    records = []
    for k, path in files.items():
        if k not in ("baseline", "physio") and not list(
            path.parent.glob("Matrix_PcorrR_Split.*.mat")
        ):
            matrices(atlas, path, lib)
        stats, ts = scores(path, atlas, lib, frames)
        dest.mkdir(exist_ok=True, parents=True)
        np.save(dest / (k + ".npy"), ts)
        records.append(
            dict(
                animal=r["animal"],
                study=r["subject"],
                session=r["session"],
                frames=frames,
                role=role,
                method=k,
                tr=tr,
                file=str(path.relative_to(root)),
                atlas=str(atlas.relative_to(root)),
                **stats,
            )
        )
    return records


def tune(root, rows):
    # Linear regression subtraction commutes with averaging fixed ROI voxels.
    grid = []
    for r in rows:
        d = root / "derivatives" / r["subject"] / r["session"] / "func"
        raw = np.load(d / "baseline.npy")
        full = np.load(d / "mouse.npy")
        for fraction in (0.0, 0.25, 0.5, 0.75):
            x = np.corrcoef(raw + fraction * (full - raw))
            grid.append(
                dict(
                    animal=r["animal"],
                    fraction=fraction,
                    s=x[0, 1],
                    a=x[0, 2],
                    contrast=x[0, 1] - x[0, 2],
                )
            )
    report.save_csv(root / "tuning.csv", grid)
    baseline = np.mean([v["s"] for v in grid if v["fraction"] == 0])
    feasible = []
    for fraction in (0.25, 0.5, 0.75):
        group = [v for v in grid if v["fraction"] == fraction]
        if np.mean([v["s"] for v in group]) >= baseline - 0.1 * abs(baseline):
            feasible.append((np.mean([abs(v["a"]) for v in group]), fraction))
    return min(feasible)[1] if feasible else 0.25


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--bin", type=Path, default=Path(__file__).resolve().parents[2])
    args = parser.parse_args()
    root = args.root.resolve()
    bin_dir = args.bin.resolve()
    sys.path[:0] = [str(bin_dir), str(bin_dir / "3.3_fMRIActivity")]
    lib = bin_dir.parent / "lib"
    rows = read_batch(root)
    roles = split(rows)

    def role(r):
        return roles.get((r["subject"], r["session"]), "main")

    def run(r, amount=None):
        d = root / "derivatives" / r["subject"] / r["session"] / "func"
        cache = d / ("stock_scores.json" if amount is None else f"mouse_{amount}.json")
        print(r["subject"], r["session"], role(r), amount, flush=True)
        if not cache.exists():
            values = process(root, lib, r, role(r), amount)
            cache.write_text(json.dumps(values, allow_nan=False))
        return json.loads(cache.read_text())

    records = []
    training = [r for r in rows if role(r) == "tuning"]
    for r in rows:
        records += run(r)
    for r in training:
        run(r, 1.0)
    amount = tune(root, training)
    (root / "selection.json").write_text(json.dumps(dict(subtraction_fraction=amount)))
    for r in rows:
        if role(r) == "evaluation":
            records += run(r, amount)
    report.save_csv(root / "scores.csv", records)


if __name__ == "__main__":
    main()
