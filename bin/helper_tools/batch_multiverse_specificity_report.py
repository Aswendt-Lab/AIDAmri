"""Report bilateral S1 and S1–ACA correlations on the original SIGMA grid."""

import argparse
import csv
import html
import os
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--input", type=Path, required=True, help="Processed project directory")
    parser.add_argument("--atlas", type=Path, default=DEFAULT_ATLAS, help="3D SIGMA label atlas")
    args = parser.parse_args(argv)
    try:
        report, rows = build_specificity_report(args.input.expanduser(), args.atlas.expanduser())
    except (ValueError, OSError, nib.filebasedimages.ImageFileError) as error:
        parser.error(str(error))
    valid = sum(row["status"] == "ok" for row in rows)
    print(f"Report: {report} ({valid}/{len(rows)} valid scans)")
    return 0 if rows and valid == len(rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
