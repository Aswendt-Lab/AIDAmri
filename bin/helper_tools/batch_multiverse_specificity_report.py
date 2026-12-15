"""Compare native SFRGR pairs or report corrected SIGMA-space connectivity."""

import argparse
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

REPO_ROOT = Path(__file__).resolve().parents[2]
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
    esc = lambda value: html.escape(str(value))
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


def native_scores(image, masks):
    # Read each compressed native scan once. Retain only the three ROI means.
    data = np.asanyarray(image.dataobj)
    series = {key: data[mask].mean(axis=0, dtype=np.float64) for key, mask in masks.items()}
    scores = {}
    score_series(series, scores)
    for side in SIDES:
        scores[f"contrast_{side}"] = scores["r_S1_L_S1_R"] - scores[f"r_S1_{side}_ACA_R"]
    return scores


def native_pair(func):
    row = dict(subject=func.parent.parent.name, session=func.parent.name, status="ok", error="")
    try:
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
        masks = {key: labels == label for key, label in SEEDS.items()}
        for name, mask in masks.items():
            row[name + "_voxels"] = int(mask.sum())
            if not mask.any():
                raise ValueError(f"Empty ROI: {name}")
        for stage, image in (("before", before), ("after", after)):
            scores = native_scores(image, masks)
            row.update({stage + "_" + key: value for key, value in scores.items()})
        for key in METRICS:
            row["delta_" + key] = row["after_" + key] - row["before_" + key]
        for key, name in (("r_S1_L_S1_R", "S1_loss"), ("r_S1_L_ACA_R", "ACA_reduction")):
            baseline = row["before_" + key]
            if baseline > 0:
                row[name + "_pct"] = -100 * row["delta_" + key] / baseline
        if "S1_loss_pct" in row and "ACA_reduction_pct" in row:
            row["joint_target"] = (
                row["after_r_S1_L_S1_R"] >= 0.8 * row["before_r_S1_L_S1_R"]
                and 0 <= row["after_r_S1_L_ACA_R"] <= 0.6 * row["before_r_S1_L_ACA_R"]
            )
    except (OSError, EOFError, ValueError, zlib.error, nib.filebasedimages.ImageFileError,
            nib.spatialimages.HeaderDataError) as error:
        row.update(status="error", error=str(error))
    return row


def native_rows(root):
    folders = sorted(root.glob("sub-*/ses-*/func"))
    with ThreadPoolExecutor(max_workers=3) as pool:
        for index, row in enumerate(pool.map(native_pair, folders), 1):
            print(
                f"{index}/{len(folders)} {row['subject']} {row['session']} {row['status']} {row['error']}",
                flush=True,
            )
            yield row


def paired_statistics(rows):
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
    for key, label in METRICS.items():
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


def write_native_report(rows, output):
    figures = output / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    valid = [r for r in rows if r["status"] == "ok"]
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
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(records)
        links.append(f'<a href="{name}.tsv">{name}.tsv</a>')
    path = output / "multiverse_specificity_report.html"
    document = f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><title>Native S1 specificity</title>
<style>body{{font:16px/1.5 system-ui;color:#192f45;margin:3vw auto;width:94%;max-width:1250px}}
div{{overflow:auto;max-height:70vh}}table{{border-collapse:collapse;font-size:14px}}
td,th{{padding:7px 10px;text-align:right;border-bottom:1px solid #dae3ec;white-space:nowrap}}
th{{position:sticky;top:0;background:#e6eff6}}td:first-child,th:first-child{{text-align:left}}
img{{width:100%;max-width:1100px}}a{{color:#165988}}h2{{margin-top:2em}}</style>
<h1>Native S1 specificity · before and after nuisance regression</h1>
<p>{datetime.now(ZoneInfo("Europe/Berlin")).isoformat(timespec="seconds")} ·
<strong>{len(valid)} valid pairs of {len(rows)}</strong> · {len(rows)-len(valid)} excluded</p>
<p>{" · ".join(links)}</p>
<p>Native SFRGR and its nuisance-regressed counterpart in func/regr, paired by session and filename.
Pearson r uses all frames and the same subject atlas (521 left S1, 522 right S1, 502 right ACA).
No additional filtering, resampling or external QC selection. Atlas parcels may differ from consortium seeds.
<a href="{REFERENCE}">Multiverse classification</a> uses the original ordered 0.1 rules.</p>
<h2>Specificity by scan</h2>
{report_table(["S1", "stage", *COLORS, "specific %"], overview)}
<h2>Paired changes</h2>
<p>Both targets met by <strong>{hits} of {len(eligible)}</strong> evaluable scans.
Bilateral S1 loss ≤20%, left S1–right ACA reduction ≥40%, final ACA correlation ≥0.
Both baseline correlations must be positive. {len(valid)-len(eligible)} valid pairs lack a positive baseline for one or both measures.</p>
{report_table(STAT_FIELDS, statistics)}
<p>Δ = after − before. Contrast = bilateral S1 minus the indicated S1–ACA correlation.
Repeated sessions are averaged within animal. Mean raw changes have paired 95% percentile bootstrap
intervals (12,000 draws, seed 20261211). Two-sided paired t tests use Fisher z for correlations
and raw contrasts. Holm correction covers the first three primary and last two secondary outcomes
separately. Dashes indicate unavailable estimates or tests.</p>
{''.join(sections)}
<h2>All sessions</h2>{report_table(PAIR_FIELDS, rows)}</html>"""
    path.write_text(document, encoding="utf-8")
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "-i", "--input", type=Path, required=True, help="Processed project directory"
    )
    parser.add_argument("--mode", choices=("native", "sigma"), default="native")
    parser.add_argument("--atlas", type=Path, help="3D label atlas for --mode sigma")
    args = parser.parse_args(argv)
    root = args.input.expanduser().resolve()
    if not root.is_dir():
        parser.error(f"Project directory does not exist: {root}")
    if args.mode == "native" and args.atlas:
        parser.error("--atlas requires --mode sigma")
    try:
        if args.mode == "sigma":
            report, rows = build_specificity_report(
                root, (args.atlas or DEFAULT_ATLAS).expanduser()
            )
        else:
            rows = list(native_rows(root))
            report = write_native_report(rows, root / "Report/Multiverse/Specificity_native")
    except (ValueError, OSError, nib.filebasedimages.ImageFileError) as error:
        parser.error(str(error))
    valid = sum(row["status"] == "ok" for row in rows)
    print(f"Report: {report} ({valid}/{len(rows)} valid scans)")
    return 0 if rows and valid == len(rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
