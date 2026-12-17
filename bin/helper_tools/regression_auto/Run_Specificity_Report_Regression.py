"""Compare native SFRGR pairs or report corrected SIGMA-space connectivity."""

import argparse
import base64
import json
import shutil
from typing import NamedTuple
import csv
import html
import os
import zlib
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from collections import Counter
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_ATLAS = REPO_ROOT / "lib/sigma/SIGMA_InVivo_Anatomical_Brain_Atlas.nii.gz"
INPUT_PATTERN = (
    "sub-*/ses-*/func/regr/Multiverse_Output/"
    "*_registered_on_SIGMA_template_corrected.nii.gz"
)
SEEDS = {"S1_L": 521, "S1_R": 522, "ACA_R": 502}
COLORS = {"no": "#888888", "specific": "#24843c",
          "non-specific": "#3268b2", "spurious": "#ce7024"}
FIELDS = ["subject", "session", "source_file", "n_frames",
          "S1_L_voxels", "S1_R_voxels", "ACA_R_voxels",
          "r_S1_L_S1_R", "r_S1_L_ACA_R", "r_S1_R_ACA_R",
          "specificity_S1_L", "specificity_S1_R", "status", "error"]
REFERENCE = "https://github.com/grandjeanlab/multiverse/blob/main/specificity.md"


def classify_specificity(s, a):
    """Preserve Grandjean's order, strict comparisons and negative-r behavior."""
    if not np.isfinite([s, a]).all():
        raise ValueError("Specificity requires finite correlations")
    if abs(s) < 0.1 and abs(a) < 0.1:
        return "no"
    if s > 0.1 and a < 0.1:
        return "specific"
    if s < 0.1 and a > 0.1:
        return "non-specific"
    return "spurious"


def measure_scan(path, atlas, row):
    image = nib.load(str(path))
    if image.ndim != 4 or image.shape[3] < 2:
        raise ValueError(f"Expected 4D data with at least two frames, got {image.shape}")
    row["n_frames"] = image.shape[3]
    if image.shape[:3] != atlas.shape:
        raise ValueError(f"Spatial shape mismatch: data {image.shape[:3]}, atlas {atlas.shape}")
    if not np.allclose(image.affine, atlas.affine, rtol=0, atol=1e-4):
        raise ValueError("Spatial affine mismatch with SIGMA atlas (atol=1e-4)")
    labels = np.asanyarray(atlas.dataobj)
    masks = {name: labels == label for name, label in SEEDS.items()}
    for name, mask in masks.items():
        row[f"{name}_voxels"] = int(mask.sum())
    for name in SEEDS:
        if row[f"{name}_voxels"] == 0:
            raise ValueError(f"Empty ROI: {name} (label {SEEDS[name]})")

    # Read one volume at a time: avoid materializing a full high-resolution 4D scan.
    series = {name: np.empty(image.shape[3], dtype=np.float64) for name in SEEDS}
    for frame in range(image.shape[3]):
        volume = np.asarray(image.dataobj[..., frame], dtype=np.float64)
        for name, mask in masks.items():
            values = volume[mask]
            if not np.isfinite(values).all():
                raise ValueError(f"Non-finite ROI values: {name}, frame {frame}")
            series[name][frame] = values.mean()
    score_series(series, row)


def score_series(series, row):
    for name, values in series.items():
        if not np.isfinite(values).all() or np.ptp(values) == 0:
            raise ValueError(f"Constant or non-finite ROI time series: {name}")
    correlations = np.corrcoef([series[name] for name in SEEDS])
    if not np.isfinite(correlations).all():
        raise ValueError("Non-finite Pearson correlations")
    row.update(r_S1_L_S1_R=float(correlations[0, 1]),
               r_S1_L_ACA_R=float(correlations[0, 2]),
               r_S1_R_ACA_R=float(correlations[1, 2]))
    for side in ("L", "R"):
        row[f"specificity_S1_{side}"] = classify_specificity(
            row["r_S1_L_S1_R"], row[f"r_S1_{side}_ACA_R"])


def plot_specificity(rows, side, output):
    fig, ax = plt.subplots(figsize=(6, 6), layout="constrained")
    valid = [row for row in rows if row["status"] == "ok"]
    for category, color in COLORS.items():
        group = [r for r in valid if r[f"specificity_S1_{side}"] == category]
        ax.scatter([r["r_S1_L_S1_R"] for r in group],
                   [r[f"r_S1_{side}_ACA_R"] for r in group],
                   color=color, alpha=0.7, label=f"{category} (n={len(group)})")
    ax.axvline(0.1, color="black", linestyle="--", linewidth=0.7)
    ax.axhline(0.1, color="black", linestyle="--", linewidth=0.7)
    ax.plot([-0.1, 0.1], [-0.1, -0.1], "k--", linewidth=0.7)
    ax.plot([-0.1, -0.1], [-0.1, 0.1], "k--", linewidth=0.7)
    ax.set(xlim=(-1, 1), ylim=(-1, 1), xlabel="S1 left – S1 right [Pearson r]",
           ylabel=f"S1 {'left' if side == 'L' else 'right'} – ACA right [Pearson r]",
           title=f"S1 {side} specificity: {len(valid)} valid scans")
    ax.legend(fontsize="small")
    fig.savefig(output, dpi=150)
    plt.close(fig)


def write_html(rows, atlas, output_dir):
    valid = [row for row in rows if row["status"] == "ok"]
    def esc(value):
        return html.escape(str(value))

    sections = []
    for side in ("L", "R"):
        counts = Counter(row[f"specificity_S1_{side}"] for row in valid)
        summary = ", ".join(f"{category}: {counts[category]}" for category in COLORS)
        sections.append(
            f'<h2>S1 {side}–ACA right</h2><p>Valid n={len(valid)}; {summary}</p>'
            f'<img src="specificity_S1_{side}.png" alt="S1 {side} specificity scatterplot">')
    header = "".join(f"<th>{esc(field)}</th>" for field in FIELDS)
    body = "".join("<tr>" + "".join(
        f"<td>{esc(format(row[field], '.6g') if isinstance(row[field], float) else row[field])}</td>"
        for field in FIELDS) + "</tr>" for row in rows)
    timestamp = datetime.now(ZoneInfo("Europe/Berlin")).isoformat(timespec="seconds")
    document = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>Multiverse S1 specificity</title>
<style>body{{font-family:system-ui;margin:2rem}}img{{max-width:100%;width:600px}}
table{{border-collapse:collapse;font-size:small}}td,th{{border:1px solid #ccc;padding:.4rem}}
th{{background:#eee}}.table{{overflow-x:auto}}</style></head><body>
<h1>Multiverse S1 connectivity and specificity</h1>
<p>Generated: {esc(timestamp)}. Scans: {len(rows)}; valid: {len(valid)};
errors: {len(rows) - len(valid)}. All discovered scans are included; no automatic QC selection.</p>
<p>Atlas: {esc(atlas)}. Labels: 521 = left barrel-field S1; 522 = right barrel-field S1;
502 = right primary cingular cortex (ACA). Original corrected SIGMA grid; no resampling.
All available frames; no additional filtering, regression or temporal trimming.</p>
<p>Pearson correlations of ROI mean time courses. The classification follows
<a href="{REFERENCE}">Joanes Grandjean's specificity analysis</a>.
Atlas parcels are not established as identical to the consortium's original seed masks.
Values therefore describe this atlas-based evaluation.</p>
<p>For bilateral S1 correlation s and the respective S1–ACA correlation a, in order:
no if |s| &lt; 0.1 and |a| &lt; 0.1; specific if s &gt; 0.1 and a &lt; 0.1;
non-specific if s &lt; 0.1 and a &gt; 0.1; otherwise spurious.
Strict comparisons also apply at the thresholds; negative values retain the reference behavior.</p>
<p><a href="multiverse_specificity.tsv">Download TSV (full precision)</a>.</p>
{''.join(sections)}<h2>All scans</h2><div class="table"><table>
<thead><tr>{header}</tr></thead><tbody>{body}</tbody></table></div></body></html>"""
    path = output_dir / "multiverse_specificity_report.html"
    path.write_text(document, encoding="utf-8")
    return path


def build_specificity_report(project_dir, atlas_path=DEFAULT_ATLAS):
    project_dir, atlas_path = Path(project_dir), Path(atlas_path)
    if not project_dir.is_dir():
        raise ValueError(f"Project directory does not exist: {project_dir}")
    atlas = nib.load(str(atlas_path))
    if atlas.ndim != 3 or not np.isfinite(atlas.affine).all():
        raise ValueError("Expected a 3D atlas with finite spatial affine")
    rows = []
    for path in sorted(project_dir.glob(INPUT_PATTERN)):
        if path.name.startswith("._") or not path.is_file():
            continue
        relative = path.relative_to(project_dir)
        row = dict.fromkeys(FIELDS, "")
        row.update(subject=relative.parts[0], session=relative.parts[1],
                   source_file=str(path.resolve()), status="ok")
        try:
            measure_scan(path, atlas, row)
        except (ValueError, OSError, nib.filebasedimages.ImageFileError) as error:
            row.update(status="error", error=str(error))
        rows.append(row)
    output_dir = project_dir / "Report/Multiverse/Specificity"
    output_dir.mkdir(parents=True, exist_ok=True)
    with (output_dir / "multiverse_specificity.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    for side in ("L", "R"):
        plot_specificity(rows, side, output_dir / f"specificity_S1_{side}.png")
    return write_html(rows, atlas_path.resolve(), output_dir), rows


SIDES = ("L", "R")
METRICS = {
    "r_S1_L_S1_R": "Bilateral S1",
    "r_S1_L_ACA_R": "Left S1 – right ACA",
    "contrast_L": "S1 minus left S1–ACA",
    "r_S1_R_ACA_R": "Right S1 – right ACA",
    "contrast_R": "S1 minus right S1–ACA",
}


def check_grid(image, reference):
    if image.shape[:3] != reference.shape[:3]:
        raise ValueError("Spatial shape mismatch")
    if not all(
        np.isfinite(img.affine).all() and np.linalg.matrix_rank(img.affine) == 4
        for img in (image, reference)
    ):
        raise ValueError("Invalid spatial affine")
    if nib.aff2axcodes(image.affine) != nib.aff2axcodes(reference.affine):
        raise ValueError("Orientation mismatch")
    corners = list(product(*[(0, n - 1) for n in reference.shape[:3]]))
    shifts = nib.affines.apply_affine(image.affine - reference.affine, corners)
    distance = np.linalg.norm(shifts, axis=1).max()
    if distance > 0.1 * min(reference.header.get_zooms()[:3]):
        raise ValueError(f"Spatial affine mismatch ({distance:.5g} at corners)")


def tr_seconds(image):
    unit = image.header.get_xyzt_units()[1]
    tr = float(image.header.get_zooms()[3]) * {"sec": 1, "msec": 0.001, "usec": 1e-6}.get(
        unit, np.nan
    )
    if not np.isfinite(tr) or tr <= 0:
        raise ValueError(f"Invalid TR or time unit ({unit})")
    return tr


def native_scores(image, masks, mosaic=None):
    # Read each compressed native scan once. Retain only the three ROI means.
    data = np.asanyarray(image.dataobj)
    if mosaic is not None:
        seed_mosaic(data, masks, mosaic)
    series = {key: data[mask].mean(axis=0, dtype=np.float64) for key, mask in masks.items()}
    scores = {}
    score_series(series, scores)
    for side in SIDES:
        scores[f"contrast_{side}"] = scores["r_S1_L_S1_R"] - scores[f"r_S1_{side}_ACA_R"]
    return scores


class Settings(NamedTuple):
    labels: tuple = (521, 522, 502)
    max_loss: float = 20
    min_reduction: float = 40
    title: str = "Native S1 specificity"
    alternative_name: str = "Alternative"
    pilot_size: int = 0


def targets(row, settings, stage="after"):
    s, a = row["before_r_S1_L_S1_R"], row["before_r_S1_L_ACA_R"]
    kept = s > 0 and row[stage + "_r_S1_L_S1_R"] >= (1 - settings.max_loss / 100) * s
    reduced = a > 0 and 0 <= row[stage + "_r_S1_L_ACA_R"] <= (1 - settings.min_reduction / 100) * a
    return bool(kept), bool(reduced)


def finish_pair(row, settings):
    for stage in ("before", "after", "alternative"):
        prefix = stage + "_"
        if stage == "alternative" and prefix + "r_S1_L_S1_R" not in row:
            continue
        s = row[prefix + "r_S1_L_S1_R"]
        for side in SIDES:
            if stage == "alternative" and side == "R":
                continue
            a = row[prefix + f"r_S1_{side}_ACA_R"]
            if not (-1 <= s <= 1 and -1 <= a <= 1):
                raise ValueError("Invalid Pearson correlation")
            row[prefix + "contrast_" + side] = s - a
            row[prefix + "specificity_S1_" + side] = classify_specificity(s, a)
    for key in METRICS:
        row["delta_" + key] = row["after_" + key] - row["before_" + key]
    for key, name in (("r_S1_L_S1_R", "S1_loss"), ("r_S1_L_ACA_R", "ACA_reduction")):
        baseline = row["before_" + key]
        if baseline > 0:
            row[name + "_pct"] = -100 * row["delta_" + key] / baseline
    if "S1_loss_pct" in row and "ACA_reduction_pct" in row:
        row["joint_target"] = all(targets(row, settings))


def discover_pair(func, row):
    paths = {}
    for key, folder, pattern in (
        ("before", func / "regr", "*_SFRGR.nii.gz"),
        ("after", func / "regr", "*_SFRGR_nuisance-regressed_bold.nii.gz"),
        ("atlas", func, "*Bet_Anno.nii.gz"),
    ):
        matches = sorted(
            p for p in folder.glob(pattern) if not p.name.startswith("._") and p.is_file()
        )
        row[key + "_file"] = " | ".join(map(str, matches))
        if len(matches) != 1:
            raise ValueError(f"Expected one {pattern}, found {len(matches)}")
        paths[key] = matches[0]
    stem = paths["before"].name.removesuffix(".nii.gz")
    if paths["after"].name != stem + "_nuisance-regressed_bold.nii.gz":
        raise ValueError("Mismatched SFRGR filenames")
    if not stem.startswith(row["subject"] + "_") or not paths["atlas"].name.startswith(
        stem.split("_mcf")[0]
    ):
        raise ValueError("Subject or atlas stem mismatch")
    return paths


def native_pair(func, settings=Settings(), *, record=None, alternative_root=None, mosaic=None):
    if record is None:
        row = dict(subject=func.parent.parent.name, session=func.parent.name)
    else:
        row = dict(record)
    row.update(status="ok", error="")
    try:
        if record is None:
            paths = discover_pair(func, row)
            if alternative_root:
                folder = alternative_root / row["subject"] / row["session"] / "func"
                paths["alternative"] = folder / paths["after"].name
                row["alternative_file"] = str(paths["alternative"])
        else:
            paths = {
                k: Path(row[k + "_file"])
                for k in ("before", "after", "atlas", "alternative")
                if row.get(k + "_file")
            }
        if len(set(p.resolve() for p in paths.values())) != len(paths):
            raise ValueError("Input paths must be distinct")
        before, after, atlas = (nib.load(paths[k]) for k in ("before", "after", "atlas"))
        if atlas.ndim != 3 or before.ndim != 4 or after.ndim != 4 or before.shape[3] < 2:
            raise ValueError("Expected 3D atlas and two 4D scans with at least two frames")
        if before.shape[3] != after.shape[3]:
            raise ValueError("Frame count mismatch")
        row.update(n_frames=before.shape[3], tr_seconds=tr_seconds(before))
        if not np.isclose(row["tr_seconds"], tr_seconds(after), atol=1e-6, rtol=1e-5):
            raise ValueError("TR mismatch")
        check_grid(after, before)
        check_grid(atlas, before)
        check_grid(atlas, after)
        labels = np.asanyarray(atlas.dataobj)
        masks = {key: labels == label for key, label in zip(SEEDS, settings.labels)}
        for name, mask in masks.items():
            row[name + "_voxels"] = int(mask.sum())
            if not mask.any():
                raise ValueError(f"Empty ROI: {name}")
        images = {"before": before, "after": after}
        if "alternative" in paths:
            third = nib.load(paths["alternative"])
            check_grid(third, before)
            if third.shape != before.shape or not np.isclose(
                tr_seconds(third), row["tr_seconds"], atol=1e-6, rtol=1e-5
            ):
                raise ValueError("Alternative scan frame count or TR mismatch")
            images["alternative"] = third
        for stage, image in images.items():
            scores = native_scores(image, masks, mosaic if stage == "before" else None)
            row.update({stage + "_" + key: value for key, value in scores.items()})
        finish_pair(row, settings)
        if mosaic is not None:
            row["mosaic"] = "overlays/" + mosaic.name
    except (
        OSError,
        EOFError,
        ValueError,
        zlib.error,
        nib.filebasedimages.ImageFileError,
        nib.spatialimages.HeaderDataError,
    ) as error:
        row.update(status="error", error=str(error))
    return row


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(
            csv.DictReader(stream, delimiter="\t" if path.suffix.lower() == ".tsv" else ",")
        )


def key_for(row):
    return row["subject"], row.get("session") or ""


def indexed(rows):
    by_id = {}
    for row in rows:
        if not row.get("subject"):
            raise ValueError("Missing subject identifier")
        key = key_for(row)
        if key in by_id:
            raise ValueError(f"Duplicate subject/session: {key}")
        by_id[key] = row
    if not by_id:
        raise ValueError("Empty input table")
    return by_id


def manifest_rows(path):
    for entry in indexed(records(path)).values():
        row = dict(zip(("subject", "session"), key_for(entry)))
        for key in ("before_file", "after_file", "atlas_file", "alternative_file"):
            value = entry.get(key)
            if value:
                row[key] = str((path.parent / Path(value).expanduser()).resolve())
            elif key != "alternative_file":
                raise ValueError(f"Missing {key} for {key_for(entry)}")
        yield row


def saved_rows(path, settings):
    for entry in indexed(records(path)).values():
        row = {
            k: entry.get(k, "")
            for k in PAIR_FIELDS[:9] + ["before_file", "after_file", "atlas_file"]
        }
        if row["status"] == "ok":
            for stage in ("before", "after"):
                for key in METRICS:
                    if key.startswith("r_"):
                        field = stage + "_" + key
                        if not entry.get(field):
                            raise ValueError(f"Missing {field} for {key_for(entry)}")
                        row[field] = float(entry[field])
            if entry.get("alternative_r_S1_L_S1_R"):
                row["alternative_file"] = entry.get("alternative_file", "")
                for key in PRIMARY[:2]:
                    row["alternative_" + key] = float(entry.get("alternative_" + key) or "nan")
            finish_pair(row, settings)
        yield row


def native_rows(
    root, settings=Settings(), manifest=None, alternative_root=None, workers=3, output=None
):
    jobs = list(manifest_rows(manifest)) if manifest else sorted(root.glob("sub-*/ses-*/func"))
    if output:
        (output / "overlays").mkdir(exist_ok=True, parents=True)

    def run(job):
        i, item = job
        return native_pair(
            None if manifest else item,
            settings,
            record=item if manifest else None,
            alternative_root=alternative_root,
            mosaic=output / "overlays" / f"native_{i}.png" if output else None,
        )

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for index, row in enumerate(pool.map(run, enumerate(jobs)), 1):
            print(
                f"{index}/{len(jobs)} {row['subject']} {row['session']} {row['status']} {row['error']}",
                flush=True,
            )
            yield row


def paired_statistics(rows, keys=METRICS):
    """Average repeated sessions within animals and bootstrap paired animal changes."""
    from scipy.stats import ttest_1samp

    if not rows:
        return []
    animals = {}
    for i, row in enumerate(rows):
        animals.setdefault(row["subject"], []).append(i)
    rng = np.random.default_rng(20261211)
    n = len(animals)
    draws = rng.integers(n, size=(12000, n)) if n > 1 else None
    results = []
    for key in keys:
        label = METRICS[key]
        pairs = np.array([[r["before_" + key], r["after_" + key]] for r in rows])
        means = np.array([pairs[idx].mean(axis=0) for idx in animals.values()])
        delta = means[:, 1] - means[:, 0]
        result = dict(
            metric=label,
            animals=n,
            before_mean=means[:, 0].mean(),
            after_mean=means[:, 1].mean(),
            before_median=np.median(means[:, 0]),
            after_median=np.median(means[:, 1]),
            mean_delta=delta.mean(),
            median_delta=np.median(delta),
            ci_low=None,
            ci_high=None,
            p=None,
            holm_p=None,
        )
        results.append(result)
        if n < 2:
            continue
        result["ci_low"], result["ci_high"] = np.percentile(delta[draws].mean(axis=1), [2.5, 97.5])
        if key.startswith("r_"):
            if np.any(np.abs(pairs) >= 1):
                continue  # Fisher z is undefined at perfect correlation.
            changes = np.diff(np.arctanh(pairs), axis=1)
            delta = np.array([changes[idx].mean() for idx in animals.values()])
        if np.ptp(delta) > 0:
            result["p"] = ttest_1samp(delta, 0).pvalue
    # Keep the primary three comparisons independent of secondary analyses.
    for family in (results[:3], results[3:]):
        previous = 0
        for rank, item in enumerate(
            sorted(family, key=lambda x: x["p"] if x["p"] is not None else 2)
        ):
            if item["p"] is not None:
                previous = min(1, max(previous, (len(family) - rank) * item["p"]))
                item["holm_p"] = previous
    return results


def native_plots(rows, side, folder):
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.5), layout="constrained")
    aca = f"r_S1_{side}_ACA_R"
    for ax, stage in zip(axes, ("before", "after")):
        for category, color in COLORS.items():
            group = [r for r in rows if r[f"{stage}_specificity_S1_{side}"] == category]
            ax.scatter(
                [r[stage + "_r_S1_L_S1_R"] for r in group],
                [r[stage + "_" + aca] for r in group],
                s=18,
                alpha=0.7,
                color=color,
                label=f"{category} ({len(group)})",
            )
        ax.axhline(0.1, ls="--", color="0.4", lw=0.8)
        ax.axvline(0.1, ls="--", color="0.4", lw=0.8)
        ax.plot([-0.1, -0.1, 0.1], [0.1, -0.1, -0.1], "--", color="0.4", lw=0.8)
        ax.set(
            xlim=(-1, 1),
            ylim=(-1, 1),
            aspect="equal",
            title=stage.title(),
            xlabel="Bilateral S1 (r)",
            ylabel=METRICS[aca] + " (r)",
        )
        ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2)
    fig.savefig(folder / f"specificity_{side}.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(11, 4), layout="constrained")
    for ax, key in zip(axes, ("r_S1_L_S1_R", aca, "contrast_" + side)):
        if rows:
            values = np.array([[r["before_" + key], r["after_" + key]] for r in rows])
            ax.plot([0, 1], values.T, color="#3268b2", alpha=0.2, lw=0.8)
            ax.plot([0, 1], values.mean(axis=0), "o-", color="#b34219", label="Scan mean")
            ax.legend()
        ax.set(title=METRICS[key], xticks=[0, 1], xticklabels=["Before", "After"], xlim=(-0.1, 1.1))
        ax.axhline(0, color="0.5", lw=0.7)
    fig.savefig(folder / f"changes_{side}.png", dpi=150)
    plt.close(fig)


PAIR_FIELDS = [
    "subject",
    "session",
    "status",
    "error",
    "n_frames",
    "tr_seconds",
    *(name + "_voxels" for name in SEEDS),
    *(stage + "_" + key for key in METRICS for stage in ("before", "after", "delta")),
    *(stage + "_specificity_S1_" + side for side in SIDES for stage in ("before", "after")),
    "S1_loss_pct",
    "ACA_reduction_pct",
    "joint_target",
    "before_file",
    "after_file",
    "atlas_file",
    "alternative_file",
    "alternative_r_S1_L_S1_R",
    "alternative_r_S1_L_ACA_R",
    "alternative_contrast_L",
]
STAT_FIELDS = [
    "metric",
    "animals",
    "before_mean",
    "after_mean",
    "before_median",
    "after_median",
    "mean_delta",
    "median_delta",
    "ci_low",
    "ci_high",
    "p",
    "holm_p",
]


def report_table(fields, rows):
    def display(value):
        if value is None:
            return "—"
        if isinstance(value, float):
            return f"{value:.4g}"
        return html.escape(str(value))

    heading = "".join(f"<th>{html.escape(key.replace('_', ' '))}</th>" for key in fields)
    body = "".join(
        "<tr>" + "".join(f"<td>{display(row.get(k))}</td>" for k in fields) + "</tr>"
        for row in rows
    )
    return f"<div><table><thead><tr>{heading}</tr></thead><tbody>{body}</tbody></table></div>"


PRIMARY = ("r_S1_L_S1_R", "r_S1_L_ACA_R", "contrast_L")
NAVY = "#18364b"
TEAL = "#007d85"
RUST = "#c0522d"


def paired_figure(rows, stages, names, title, path, keys=PRIMARY):
    fig, axes = plt.subplots(1, len(keys), figsize=(5 * len(keys), 5), layout="constrained")
    fig.suptitle(f"{title}  ·  {len(rows)} paired scans", color=NAVY, weight="bold")
    for ax, key in zip(axes, keys):
        values = np.array([[r[stage + "_" + key] for stage in stages] for r in rows])
        x = np.arange(len(stages))
        ax.plot(x, values.T, color="#52839e", alpha=0.19, lw=0.8)
        ax.axhline(0, color="#a8b7c3", lw=0.8)
        means = values.mean(axis=0)
        ax.plot(x, means, "o-", color=RUST, lw=2.6)
        for i, mean in enumerate(means):
            ax.annotate(
                f"{mean:.4f}",
                (i, mean),
                xytext=(0, 10),
                textcoords="offset points",
                ha="center",
                color=NAVY,
                bbox=dict(fc="white", ec="none", alpha=0.92),
            )
        ax.set_xticks(x, names)
        ax.margins(x=0.18, y=0.22)
        ax.set_title(METRICS[key], color=NAVY)
        # Confidence intervals account for repeated sessions within each subject.
        changes = {}
        for r, value in zip(rows, values[:, -1] - values[:, -2]):
            changes.setdefault(r["subject"], []).append(value)
        delta = np.array([np.mean(group) for group in changes.values()])
        label = "Mean slope" if len(stages) == 2 else "Alternative minus standard"
        caption = f"{label}  {delta.mean():+.4f}"
        if len(delta) > 1:
            from scipy.stats import t

            half = t.ppf(0.975, len(delta) - 1) * delta.std(ddof=1) / np.sqrt(len(delta))
            caption += f"\n95% CI  [{delta.mean()-half:+.4f}, {delta.mean()+half:+.4f}]"
        ax.set_xlabel(caption)
        ax.spines[["top", "right"]].set_visible(False)
    if len(keys) == 2:
        low = min(ax.get_ylim()[0] for ax in axes)
        high = max(ax.get_ylim()[1] for ax in axes)
        for ax in axes:
            ax.set_ylim(low, high)
    axes[0].set_ylabel("Pearson r")
    fig.savefig(path, dpi=160)
    fig.savefig(path.with_suffix(".svg"))
    plt.close(fig)


def target_figure(rows, settings, path):
    fig, axes = plt.subplots(2, 2, figsize=(11, 9), layout="constrained")
    for i, key in enumerate(PRIMARY[:2]):
        top, bottom = axes[:, i]
        values = np.array([[r["before_" + key], r["after_" + key]] for r in rows])
        passed = np.array([targets(r, settings)[i] for r in rows])
        for yes, color in [(False, RUST), (True, TEAL)]:
            group = values[passed == yes]
            top.plot([0, 1], group.T, color=color, alpha=0.28, lw=0.9)
            bottom.scatter(
                *group.T, color=color, alpha=0.78, s=18, label="Met" if yes else "Missed"
            )
        top.plot([0, 1], values.mean(axis=0), "D-", color=NAVY, lw=2)
        top.set(
            xticks=[0, 1],
            xticklabels=["Without", "With regression"],
            xlim=(-0.05, 1.05),
            title=f"{METRICS[key]}   ·   {passed.sum()}/{len(rows)} met target",
            ylabel="Pearson r",
        )
        low = min(0, values.min()) - 0.05
        limit = 1 - (settings.max_loss if i == 0 else settings.min_reduction) / 100
        bottom.plot([low, 1], [low, 1], "--", color="0.55", lw=1, label="No change")
        bottom.plot([0, 1], [0, limit], color=NAVY, lw=1.5, label="Target boundary")
        bottom.set(
            xlim=(low, 1.05),
            ylim=(low, 1.05),
            xlabel="Without regression (r)",
            ylabel="With regression (r)",
        )
        bottom.legend(fontsize=8, loc="best")
        for ax in (top, bottom):
            ax.axhline(0, color="0.65", lw=0.6)
            ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=160)
    fig.savefig(path.with_suffix(".svg"))
    plt.close(fig)


def save_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def attach_comparison(rows, path):
    """Only join external results when both reference conditions agree."""
    other = indexed(records(path))
    for row in rows:
        key = key_for(row)
        if "alternative_r_S1_L_S1_R" in row:
            raise ValueError("Choose alternative images or a comparison table, not both")
        if key not in other:
            raise ValueError(f"No comparison result for {key}")
        source = other[key]
        for metric, suffix in zip(PRIMARY[:2], ("s", "a")):
            for stage, name in (("before", "baseline"), ("after", "old")):
                field = name + "_" + suffix
                if not np.isclose(
                    row[stage + "_" + metric], float(source.get(field, "nan")), atol=1e-4, rtol=0
                ):
                    raise ValueError(f"Comparison mismatch for {key}, {field}")
            value = float(source.get("new_" + suffix, "nan"))
            if not -1 <= value <= 1:
                raise ValueError(f"Invalid alternative correlation for {key}")
            row["alternative_" + metric] = value
        row["alternative_contrast_L"] = (
            row["alternative_r_S1_L_S1_R"] - row["alternative_r_S1_L_ACA_R"]
        )


def figure_html(path, title):
    encoded = base64.b64encode(path.read_bytes()).decode("ascii")
    return f'<img alt="{html.escape(title)}" src="data:image/png;base64,{encoded}">'


def extended_report(rows, settings, output):
    if not rows:
        return "<p>No valid pairs. Review the errors in the session table.</p>"
    plots = output / "plots"
    plots.mkdir(exist_ok=True)
    third = [r for r in rows if "alternative_contrast_L" in r]
    if third and len(third) != len(rows):
        raise ValueError("Supply an alternative for every valid pair or omit the alternative")
    stages = ["before", "after"]
    names = ["Without", "With regression"]
    if third:
        stages.append("alternative")
        names.append(settings.alternative_name)
    comparison = []
    slopes = []
    decisions = []
    for r in rows:
        ids = {k: r[k] for k in ("subject", "session")}
        scores = ids.copy()
        changes = ids.copy()
        flags = ids.copy()
        for stage, prefix in zip(stages, ("baseline", "old", "new")):
            for key, suffix in zip(PRIMARY, ("s", "a", "contrast")):
                scores[prefix + "_" + suffix] = r[stage + "_" + key]
            if stage != "before":
                keep, reduce = targets(r, settings, stage)
                flags.update(
                    {
                        prefix + "_s1_met": keep,
                        prefix + "_aca_met": reduce,
                        prefix + "_both": keep and reduce,
                    }
                )
        for key, label in zip(PRIMARY, ("S1_S1", "S1_ACA", "contrast")):
            for stage, suffix in (("before", "without"), ("after", "with"), ("delta", "slope")):
                changes[label + "_" + suffix] = r[stage + "_" + key]
        comparison.append(scores)
        slopes.append(changes)
        decisions.append(
            {
                **flags,
                "S1_loss_pct": r.get("S1_loss_pct"),
                "ACA_reduction_pct": r.get("ACA_reduction_pct"),
            }
        )
    for filename, values in (
        ("comparison", comparison),
        ("paired_slopes", slopes),
        ("target_results", decisions),
    ):
        save_csv(output / (filename + ".csv"), values)

    def paired(filename, group, title, keys=PRIMARY):
        path = plots / (filename + ".png")
        count = 2 if filename == "paired_slopes" else len(stages)
        paired_figure(group, stages[:count], names[:count], title, path, keys)
        return figure_html(path, title)

    summary = []
    for stage, name, tag in zip(stages, names, ("baseline", "old", "new")):
        entry = {"Condition": name}
        for key, label in zip(PRIMARY, ("S1–S1", "S1–ACA", "Contrast")):
            entry[label] = f"{np.mean([r[stage+'_'+key] for r in rows]):.4f}"
        for suffix, heading in (("s1_met", "S1 met"), ("aca_met", "ACA met"), ("both", "Both")):
            entry[heading] = (
                "—"
                if stage == "before"
                else f"{sum(r[tag+'_'+suffix] for r in decisions)}/{len(rows)}"
            )
        summary.append(entry)
    improved = sum(r["delta_contrast_L"] > 0 for r in rows)
    change = np.mean([r["delta_contrast_L"] for r in rows])
    target_figure(rows, settings, plots / "target_results.png")
    result = f"""
    <h2 id="summary">Connectivity and specificity</h2>
    <p>Mean contrast changed by <strong>{change:+.4f}</strong> with regression.
    Contrast increased in {improved} of {len(rows)} scans. Contrast is bilateral S1 minus left S1–right ACA.</p>
    {report_table(list(summary[0]),summary)}
    <p>Scan means and counts include all valid pairs. Nonpositive baselines count as misses for the affected target.
    Orange lines show scan means. Figure slopes and paired t intervals use subject means across sessions.</p>
    <p><a href="comparison.csv">Condition scores</a> · <a href="paired_slopes.csv">Individual slopes</a>
    · <a href="target_results.csv">Individual targets</a></p>
    {paired("paired_slopes",rows,"Without versus with regression",PRIMARY[:2])}
    <h2 id="targets">Target attainment</h2>
    <p>Teal marks a met target and rust a missed target. Bilateral S1 loss ≤{settings.max_loss:g}%. Left S1–right ACA reduction ≥{settings.min_reduction:g}%
    with nonnegative final r. Diamonds show scan means.</p>
    {figure_html(plots/"target_results.png","Paired targets and scatterplots")}"""
    if third:
        result += "<h2>Alternative regression</h2>" + paired(
            "comparison", rows, "Matched conditions"
        )
        diffs = [
            dict(
                subject=r["subject"],
                **{
                    stage + "_" + k: r[src + "_" + k]
                    for stage, src in (("before", "after"), ("after", "alternative"))
                    for k in PRIMARY
                },
            )
            for r in rows
        ]
        stats = paired_statistics(diffs, keys=PRIMARY)
        save_csv(output / "alternative_statistics.csv", stats)
        result += '<p>Alternative minus standard regression, averaged by subject. <a href="alternative_statistics.csv">Statistics</a></p>'
        result += report_table(["metric", "animals", "mean_delta", "ci_low", "ci_high"], stats)
    if settings.pilot_size:
        if settings.pilot_size > len(rows):
            raise ValueError("Pilot size exceeds valid scan count")
        pilot = rows[: settings.pilot_size]
        result += "<details><summary>Pilot subset · first valid pairs in input order</summary>"
        result += paired("pilot", pilot, "Pilot subset") + "</details>"
        save_csv(output / "pilot.csv", comparison[: len(pilot)])
    return result


def seed_mosaic(data, masks, destination):
    """Show every acquired slice in voxel order with the three ROI masks."""
    from PIL import Image

    mean = data.mean(axis=3, dtype=np.float64)
    values = mean[np.isfinite(mean) & (mean != 0)]
    lo, hi = np.percentile(values, [1, 99]) if len(values) else (0, 1)
    gray = np.nan_to_num((mean - lo) / max(hi - lo, 1e-10)).clip(0, 1)
    rgb = np.repeat(gray[..., None], 3, axis=-1)
    for mask, color in zip(masks.values(), ((0, 0.9, 1), (1, 0.6, 0), (1, 0.2, 0.7))):
        rgb[mask] = 0.2 * rgb[mask] + 0.8 * np.array(color)
    width, height, slices = mean.shape
    cols = min(6, slices)
    canvas = Image.new("RGB", (width * cols, height * ((slices + cols - 1) // cols)))
    for i in range(slices):
        frame = Image.fromarray((rgb[:, :, i].transpose(1, 0, 2) * 255).astype("uint8"))
        canvas.paste(frame, (width * (i % cols), height * (i // cols)))
    canvas.save(destination)


def overlay_section(rows, output, qc_dir):
    """Copy only explicitly provided QC panels for the current subject set."""
    if not rows:
        return ""
    content = []
    layers = {
        "epi": "EPI",
        "tissue": "Probabilities",
        "old": "Atlas regions",
        "new": "Masks used",
        "seeds": "Seed overlap",
    }
    if qc_dir:
        if not qc_dir.is_dir():
            raise ValueError(f"QC folder not found: {qc_dir}")
        for path in sorted(qc_dir.glob("0[12]_*.png")):
            content.append(figure_html(path, path.stem))
        if (qc_dir / "slices").is_dir():
            if len({r["subject"] for r in rows}) != len(rows):
                raise ValueError(
                    "External subject-only slice panels cannot distinguish repeated sessions"
                )
            for index, r in enumerate(rows):
                subject = r["subject"]
                if Path(subject).name != subject:
                    raise ValueError("Unsafe subject name for QC panel")
                for layer in layers:
                    src = qc_dir / "slices" / f"{subject}_{layer}.png"
                    if not src.is_file():
                        raise ValueError(f"Missing QC panel: {src}")
                    (output / "overlays").mkdir(exist_ok=True)
                    shutil.copyfile(src, output / "overlays" / f"{index}_{layer}.png")
        else:
            layers = {}
    else:
        layers = {}
    options = []
    if any("mosaic" in r for r in rows):
        options.append(("native", "Native seeds"))
        content.append(
            "<p>Mean baseline image in voxel order. Cyan marks left S1, orange right S1 and pink right ACA.</p>"
        )
    if layers:
        options.extend(layers.items())
        content.append(
            "<p>External tissue panels use cyan for WM, orange for CSF and pink for GM. Red marks overlap in the seed layer.</p>"
        )
    if options:
        scans = "".join(
            f'<option value="{i}">{html.escape(r["subject"]+" "+r["session"])}</option>'
            for i, r in enumerate(rows)
        )
        modes = "".join(f'<option value="{k}">{title}</option>' for k, title in options)
        files = [
            {k: r["mosaic"] if k == "native" else f"overlays/{i}_{k}.png" for k, _ in options}
            for i, r in enumerate(rows)
        ]
        content.append(
            f"""<label>Scan <select id="scan">{scans}</select></label>
        <label>Layer <select id="layer">{modes}</select></label>
        <img id="qc" style="image-rendering:pixelated" alt="Slice montage" src="{files[0][options[0][0]]}">
        <script>
        const panels={json.dumps(files)};
        const scan=document.getElementById("scan"),layer=document.getElementById("layer");
        scan.onchange=layer.onchange=()=>document.getElementById("qc").src=panels[scan.value][layer.value];
        </script>"""
        )
    return '<h2 id="overlays">Alignment and mask review</h2>' + "".join(content) if content else ""


def write_native_report(rows, output, settings=Settings(), comparison=None, qc_dir=None):
    figures = output / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    valid = [r for r in rows if r["status"] == "ok"]
    if comparison:
        attach_comparison(valid, comparison)
    featured = extended_report(valid, settings, output)
    overlays = overlay_section(valid, output, qc_dir)
    statistics = paired_statistics(valid)
    eligible = [r for r in valid if "joint_target" in r]
    hits = sum(r["joint_target"] for r in eligible)
    transitions = []
    overview = []
    sections = []
    for side, title in zip(SIDES, ("Primary · Left S1", "Secondary · Right S1")):
        native_plots(valid, side, figures)
        counts = Counter(
            (r["before_specificity_S1_" + side], r["after_specificity_S1_" + side]) for r in valid
        )
        for stage in ("before", "after"):
            totals = Counter(r[f"{stage}_specificity_S1_{side}"] for r in valid)
            overview.append(
                {
                    "S1": side,
                    "stage": stage,
                    **{c: totals[c] for c in COLORS},
                    "specific %": 100 * totals["specific"] / len(valid) if valid else None,
                }
            )
        matrix = []
        for source in COLORS:
            matrix.append(
                {"Before → After": source, **{dest: counts[source, dest] for dest in COLORS}}
            )
            for dest in COLORS:
                transitions.append(
                    dict(side=side, before=source, after=dest, count=counts[source, dest])
                )
        sections.append(
            f"""
<h2>{title} – right ACA</h2>
<img src="figures/specificity_{side}.png" alt="Specificity before and after">
<img src="figures/changes_{side}.png" alt="Individual paired changes and scan means">
<h3>Class transitions (scans)</h3>{report_table(["Before → After", *COLORS], matrix)}"""
        )
    links = []
    for name, fields, records in (
        ("multiverse_specificity", PAIR_FIELDS, rows),
        ("paired_statistics", STAT_FIELDS, statistics),
        ("class_transitions", ["side", "before", "after", "count"], transitions),
    ):
        with (output / f"{name}.tsv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=fields, delimiter="\t", extrasaction="ignore"
            )
            writer.writeheader()
            writer.writerows(records)
        links.append(f'<a href="{name}.tsv">{name}.tsv</a>')
    path = output / "report.html"
    nav = [("summary", "Connectivity"), ("targets", "Targets")] if valid else []
    nav.append(("statistics", "Statistics"))
    if overlays:
        nav.append(("overlays", "Overlays"))
    nav.append(("sessions", "Sessions"))
    navigation = " · ".join(f'<a href="#{dest}">{label}</a>' for dest, label in nav)
    document = f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>{html.escape(settings.title)} | S1 specificity</title>
<style>body{{font:16px/1.5 system-ui;color:#192f45;margin:3vw auto;width:94%;max-width:1250px}}
div{{overflow:auto;max-height:70vh}}table{{border-collapse:collapse;font-size:14px}}
td,th{{padding:7px 10px;text-align:right;border-bottom:1px solid #dae3ec;white-space:nowrap}}
th{{position:sticky;top:0;background:#e6eff6}}td:first-child,th:first-child{{text-align:left}}
img{{display:block;width:100%;max-width:1100px;margin:18px auto}}select,summary{{font:inherit;padding:8px;cursor:pointer}}h1{{border-top:5px solid #007d85;padding-top:18px}}a{{color:#165988}}h2{{margin-top:2em}}</style>
<h1>{html.escape(settings.title)} · Nuisance regression and S1 specificity</h1>
<p>{datetime.now(ZoneInfo("Europe/Berlin")).isoformat(timespec="seconds")} ·
<strong>{len(valid)} valid pairs of {len(rows)}</strong> · {len(rows)-len(valid)} excluded</p>
<nav>{navigation}</nav>
<p>{" · ".join(links)}</p>
{featured}
<h2>Analysis details</h2><p>Paired native images before and after nuisance regression.
Pearson r uses all frames and the same subject atlas ({settings.labels[0]} left S1, {settings.labels[1]} right S1, {settings.labels[2]} right ACA).
No additional filtering, resampling or external QC selection. Atlas parcels may differ from consortium seeds.
<a href="{REFERENCE}">Multiverse classification</a> uses the original ordered 0.1 rules.</p>
<h2>Specificity by scan</h2>
{report_table(["S1", "stage", *COLORS, "specific %"], overview)}
<h2 id="statistics">Paired changes</h2>
<p>Both targets met by <strong>{hits} of {len(eligible)}</strong> evaluable scans.
Bilateral S1 loss ≤{settings.max_loss:g}%, left S1–right ACA reduction ≥{settings.min_reduction:g}%, final ACA correlation ≥0.
Both baseline correlations must be positive. {len(valid)-len(eligible)} valid pairs lack a positive baseline for one or both measures.</p>
{report_table(STAT_FIELDS, statistics)}
<p>Δ = after − before. Contrast = bilateral S1 minus the indicated S1–ACA correlation.
Repeated sessions are averaged within animal. Mean raw changes have paired 95% percentile bootstrap
intervals (12,000 draws, seed 20261211). Two-sided paired t tests use Fisher z for correlations
and raw contrasts. Holm correction covers the first three primary and last two secondary outcomes
separately. Dashes indicate unavailable estimates or tests.</p>
{''.join(sections)}
{overlays}
<h2 id="sessions">All sessions</h2>{report_table(PAIR_FIELDS, rows)}</html>"""
    for image in figures.glob("*.png"):
        if image.name in {
            f"{kind}_{side}.png" for side in SIDES for kind in ("specificity", "changes")
        }:
            document = document.replace(
                f'src="figures/{image.name}"',
                f'src="data:image/png;base64,{base64.b64encode(image.read_bytes()).decode()}"',
            )
    path.write_text(document, encoding="utf-8")
    (output / "multiverse_specificity_report.html").write_text(document, encoding="utf-8")
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("-i", "--input", type=Path, help="Processed project directory")
    source.add_argument(
        "--manifest",
        type=Path,
        help="CSV/TSV with subject, session, before_file, after_file and atlas_file",
    )
    source.add_argument("--table", type=Path, help="Replot saved native TSV measurements")
    parser.add_argument("--mode", choices=("native", "sigma"), default="native")
    parser.add_argument("--atlas", type=Path, help="3D label atlas for --mode sigma")
    parser.add_argument("-o", "--output", type=Path, help="Paired report directory")
    parser.add_argument("--title", help="Dataset name in the paired report")
    parser.add_argument(
        "--labels",
        type=int,
        nargs=3,
        metavar=("S1_L", "S1_R", "ACA_R"),
        default=list(SEEDS.values()),
    )
    parser.add_argument("--max-s1-loss", type=float, default=20, help="Maximum S1 loss in percent")
    parser.add_argument(
        "--min-aca-reduction", type=float, default=40, help="Minimum ACA reduction in percent"
    )
    parser.add_argument("--pilot-size", type=int, default=0, help="Also plot first N valid scans")
    parser.add_argument("--workers", type=int, default=3)
    extra = parser.add_mutually_exclusive_group()
    extra.add_argument(
        "--comparison-csv",
        type=Path,
        help="Additional condition scores matched by subject and session",
    )
    extra.add_argument(
        "--alternative-root", type=Path, help="Additional corrected sub-*/ses-*/func tree"
    )
    parser.add_argument("--alternative-name", default="Alternative")
    parser.add_argument(
        "--qc-dir", type=Path, help="Optional alignment plots and tissue slice panels"
    )
    args = parser.parse_args(argv)
    if args.mode == "sigma" and (
        not args.input
        or args.comparison_csv
        or args.alternative_root
        or args.qc_dir
        or args.pilot_size
        or args.title
        or args.output
        or args.labels != list(SEEDS.values())
        or args.max_s1_loss != 20
        or args.min_aca_reduction != 40
    ):
        parser.error("The single-image sigma mode only supports --input and --atlas")
    if args.mode == "native" and args.atlas:
        parser.error("Use atlas_file in a manifest for paired analyses")
    if args.alternative_root and not args.input:
        parser.error("--alternative-root requires --input")
    if (
        args.workers < 1
        or args.pilot_size < 0
        or len(set(args.labels)) != 3
        or min(args.labels) < 1
    ):
        parser.error(
            "Use positive workers, nonnegative pilot size and three distinct positive labels"
        )
    if not all(0 <= v <= 100 for v in (args.max_s1_loss, args.min_aca_reduction)):
        parser.error("Percentage limits must be between 0 and 100")
    root = (args.input or (args.table or args.manifest).parent).expanduser().resolve()
    if not root.is_dir():
        parser.error(f"Missing input directory: {root}")
    try:
        if args.mode == "sigma":
            report, rows = build_specificity_report(
                root, (args.atlas or DEFAULT_ATLAS).expanduser()
            )
        else:
            settings = Settings(
                tuple(args.labels),
                args.max_s1_loss,
                args.min_aca_reduction,
                args.title or root.name,
                args.alternative_name,
                args.pilot_size,
            )
            output = (
                (args.output or root / "Report/Multiverse/Specificity_native")
                .expanduser()
                .resolve()
            )
            if args.table and args.table.resolve() == output / "multiverse_specificity.tsv":
                parser.error("Choose another output folder to preserve the input TSV")
            if args.comparison_csv and args.comparison_csv.resolve() == output / "comparison.csv":
                parser.error("Choose another output folder to preserve the comparison CSV")
            if args.table:
                rows = list(saved_rows(args.table, settings))
            else:
                rows = list(
                    native_rows(
                        root, settings, args.manifest, args.alternative_root, args.workers, output
                    )
                )
            report = write_native_report(rows, output, settings, args.comparison_csv, args.qc_dir)
    except (ValueError, OSError, nib.filebasedimages.ImageFileError) as error:
        parser.error(str(error))
    valid = sum(row["status"] == "ok" for row in rows)
    print(f"Report: {report} ({valid}/{len(rows)} valid scans)")
    return 0 if rows and valid == len(rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
