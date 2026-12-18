"""Generate the matched Allen summary and linked full native reports."""

import csv, json, sys, html
from pathlib import Path
import numpy as np
import Run_Specificity_Report_Regression as report
import matplotlib.pyplot as plt
import nibabel as nib

NAMES = {
    "baseline": "No physiology",
    "physio": "Stock physiology",
    "nuisance": "Original nuisance",
    "aligned": "Aligned physiology",
    "mouse": "Mouse nuisance",
}
KEYS = ["s", "a", "contrast"]
LABELS = ["Bilateral S1", "Left S1 – right ACA", "Specificity"]
COLORS = ["#455c72", "#c4542a", "#007771", "#955998", "#2866ba"]


def values(rows, method):
    groups = {}
    for r in rows:
        if r["method"] == method:
            groups.setdefault(r["animal"], []).append([float(r[k]) for k in KEYS])
    return np.array([np.mean(groups[a], axis=0) for a in sorted(groups)])


def section(root, key, title, rows, methods):
    data = {m: values(rows, m) for m in methods}
    animals = {
        m: sorted(
            (r["animal"], r["study"], r["session"]) for r in rows if r["method"] == m
        )
        for m in methods
    }
    if any(v != animals["baseline"] for v in animals.values()):
        raise ValueError(key)
    n = len(data["baseline"])
    rng = np.random.default_rng(20261218)
    draws = rng.integers(n, size=(12000, n))
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
    table = ""
    stats = []
    for i, ax in enumerate(axes):
        y = np.stack([data[m][:, i] for m in methods])
        ax.plot(y, color="#4f708c", alpha=0.23, lw=0.8)
        ax.plot(y.mean(1), color="#15324b", lw=2, zorder=4)
        ax.scatter(
            range(len(methods)), y.mean(1), color=COLORS[: len(methods)], s=46, zorder=5
        )
        ax.set_xticks(
            range(len(methods)),
            [NAMES[m] for m in methods],
            rotation=28,
            ha="right",
            fontsize=9,
        )
        ax.axhline(0, color="#9ea8b0", ls=":", lw=0.8)
        ax.spines[["right", "top"]].set_visible(False)
        ax.set_title(LABELS[i])
    axes[0].set_ylabel("Pearson r")
    fig.tight_layout()
    fig.savefig(root / (key + ".png"), dpi=155)
    plt.close(fig)
    for m in methods:
        v = data[m].mean(0)
        table += (
            "<tr><th>"
            + NAMES[m]
            + "</th>"
            + "".join(f"<td>{x:.3f}</td>" for x in v)
            + "".join(f"<td>{x:+.3f}</td>" for x in v - data["baseline"].mean(0))
            + "</tr>"
        )
    pairs = [(m, "baseline") for m in methods[1:]] + [("nuisance", "physio")]
    if "aligned" in methods:
        pairs.append(("aligned", "physio"))
    if "mouse" in methods:
        pairs.extend([("mouse", "nuisance"), ("mouse", "aligned")])
    intervals = ""
    for m, b in pairs:
        d = data[m] - data[b]
        low, high = np.percentile(d[draws].mean(1), [2.5, 97.5], axis=0)
        intervals += f"<tr><th>{NAMES[m]} − {NAMES[b]}</th>"
        for i, k in enumerate(KEYS):
            stats.append(
                dict(
                    method=m,
                    reference=b,
                    metric=k,
                    animals=n,
                    change=d[:, i].mean(),
                    low=low[i],
                    high=high[i],
                )
            )
            intervals += (
                f"<td>{d[:,i].mean():+.4f} [{low[i]:+.4f}, {high[i]:+.4f}]</td>"
            )
        intervals += "</tr>"
    report.save_csv(root / (key + ".csv"), stats)
    return f"""<h2>{title}</h2><p>{len(animals['baseline'])} acquisitions · {n} mice. Thin lines connect each animal’s means across methods. The thick line shows the mean across animals.</p>
    <img src="{key}.png" alt="{title}">
    <div><table><tr><th>Method</th><th>S1–S1</th><th>S1–ACA</th><th>Contrast</th><th>Δ S1–S1</th><th>Δ S1–ACA</th><th>Δ contrast</th></tr>{table}</table></div>
    <details open><summary>Paired changes and 95% bootstrap intervals</summary><div><table><tr><th>Comparison</th><th>S1–S1</th><th>S1–ACA</th><th>Contrast</th></tr>{intervals}</table></div><a href="{key}.csv">Download estimates</a></details>"""


def native(root, rows, key):
    by = {}
    for r in rows:
        if r["method"] not in ["baseline", "physio", "nuisance"]:
            continue
        point = (r["animal"], r["study"] + "-" + r["session"])
        row = by.setdefault(
            point,
            dict(
                subject=point[0],
                session=point[1],
                status="ok",
                error="",
                n_frames=int(r["frames"]) - 5,
                tr_seconds=float(r["tr"]),
                atlas_file=r["atlas"],
            ),
        )
        stage = {"baseline": "before", "nuisance": "after", "physio": "alternative"}[
            r["method"]
        ]
        row.update(
            {
                stage + "_" + k: r[v] if v == "file" else float(r[v])
                for k, v in zip(
                    ["file", "r_S1_L_S1_R", "r_S1_L_ACA_R", "r_S1_R_ACA_R"],
                    ["file", "s", "a", "right"],
                )
            }
        )
    cfg = report.Settings(
        title="Matched mouse scans · " + key, alternative_name="Stock physiology"
    )
    for row in by.values():
        report.finish_pair(row, cfg)
    report.write_native_report(list(by.values()), root / "reports" / key, cfg)
    if key == "all":
        report.save_csv(
            root / "pairs.csv",
            [
                {
                    k: r[k]
                    for k in [
                        "subject",
                        "session",
                        "before_file",
                        "after_file",
                        "alternative_file",
                        "atlas_file",
                    ]
                }
                for r in by.values()
            ],
        )


def qc(root, rows):
    folder = root / "qc"
    folder.mkdir(exist_ok=True)
    table = ""
    for r in rows:
        if r["method"] != "baseline":
            continue
        study = r["study"]
        ses = r["session"]
        dest = folder / (study + "_" + ses + ".png")
        if not dest.exists():
            atlas = nib.load(root / r["atlas"]).get_fdata()
            masks = {k: atlas == v for k, v in report.SEEDS.items()}
            d = root / "derivatives" / study / ses / "func/nuisance"
            for k in ("wm", "csf"):
                masks[k] = nib.load(d / (k + "_used.nii.gz")).get_fdata() > 0
            report.seed_mosaic(
                nib.load(root / r["file"]).get_fdata(dtype=np.float32), masks, dest
            )
        subset = [x for x in rows if (x["study"], x["session"]) == (study, ses)]
        cover = min(float(x["coverage"]) for x in subset)
        table += f'<tr><td><a href="qc/{dest.name}">{html.escape(r["animal"])} · {study} · {ses}</a></td><td>{r["frames"]}</td><td>{r["role"]}</td><td>{cover:.0%}</td></tr>'
    return (
        "<h2>Native EPI overlays</h2><p>Click a scan to inspect all slices. Cyan shows left S1, orange right S1, pink right ACA, green WM and violet ventricular CSF. Coverage is the smallest fraction of voxels with variable signal across the three seeds and displayed methods.</p><div><table><tr><th>Mouse and scan</th><th>Volumes</th><th>Subset</th><th>Coverage</th></tr>"
        + table
        + "</table></div>"
    )


def main(root):
    with (root / "scores.csv").open() as f:
        rows = list(csv.DictReader(f))
    methods = list(NAMES)
    main = section(root, "main", "Matched cohort", rows, methods[:3])
    evaluation = section(
        root,
        "evaluation",
        "Held-out subset",
        [r for r in rows if r["role"] == "evaluation"],
        methods,
    )
    pilot = section(
        root,
        "alignment",
        "Motion timing experiment",
        [r for r in rows if r["role"] != "main"],
        methods[:4],
    )
    links = []
    for group in ["all"] + sorted({r["frames"] for r in rows}, key=int):
        native(root, [r for r in rows if group == "all" or r["frames"] == group], group)
        links.append(
            f'<a href="reports/{group}/report.html">{group if group=="all" else group+" volumes"}</a>'
        )
    fraction = json.loads((root / "selection.json").read_text())["subtraction_fraction"]
    with (root / "tuning.csv").open() as f:
        grid = list(csv.DictReader(f))
    doses = [0, 0.25, 0.5, 0.75]
    fig, ax = plt.subplots(figsize=(7, 3))
    for k, label in [("s", "Mean bilateral S1"), ("a", "Mean |S1–ACA|")]:
        v = [
            np.mean(
                [
                    abs(float(r[k])) if k == "a" else float(r[k])
                    for r in grid
                    if float(r["fraction"]) == dose
                ]
            )
            for dose in doses
        ]
        ax.plot(doses, v, "o-", label=label)
        if k == "s":
            ax.axhline(v[0] - 0.1 * abs(v[0]), ls=":", color="gray", label="S1 floor")
    ax.axvline(fraction, color="teal", ls="--", label="Selected")
    ax.set_xticks(doses, ["0%", "25%", "50%", "75%"])
    ax.set_ylabel("Pearson r")
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(root / "tuning.png", dpi=150)
    plt.close(fig)
    text = (
        (root / "interpretation.html").read_text()
        if (root / "interpretation.html").exists()
        else ""
    )
    page = f"""<!doctype html><html lang="en"><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Matched mouse rs-fMRI</title>
    <style>body{{font:16px/1.55 system-ui;color:#15324b;width:94%;max-width:1180px;margin:3vw auto}}h1,h2{{border-top:4px solid #007771;padding-top:.55em}}a{{color:#006e76}}div{{overflow:auto}}img{{display:block;max-width:100%;margin:auto}}td,th{{white-space:nowrap;padding:.45em .7em;border-bottom:1px solid #dfe7ed;text-align:right}}table{{border-collapse:collapse;font-size:14px}}th:first-child,td:first-child{{text-align:left}}summary{{cursor:pointer;margin:1em 0;color:#006e76}}</style>
    <h1>Matched mouse rs-fMRI · T1 Baseline</h1>
    <p>AIDAmri open-dev · 0afcb27 · Allen mouse atlas · Bruker scans with all prescribed frames and matching I32 triggers.</p>
    <p><a href="scores.csv">All scores</a> · <a href="pairs.csv">Matched files</a> · <a href="workflow/README.md">Workflow</a> · Full plots by acquisition length — {' · '.join(links)}</p>
    {text}
    <p>Specificity is bilateral barrel S1 (329, 2329) minus left S1 to right ACA (329, 2031). A lower S1–ACA value alone cannot establish artifact removal. Repeats are averaged within mouse before estimating raw changes and resampling mice 12,000 times. Intervals are exploratory and unadjusted for multiple comparisons.</p>
    {main}
    <h2>Stock processing</h2><p>Each matched pair shares the same batch-processed T2. Both functional branches ran batchProc.py independently, with identical converted EPI inputs. Only the recorded branch had access to Physio. Its I32 copies were renamed for lookup and checked by SHA-256. Stock FSL regression selects respiration, its derivative, Rz, Ty and polynomial drift (1, 2, 7, 9, 11–13). Cardiac regressors are present in the design but excluded from the removal list. The original nuisance model subtracts 50% of a joint two-PC tissue and per-slice motion fit on the no-physiology output.</p>
    {pilot}<p>Aligned physiology reuses the AIDAmri regression function, original recording regressors, FSL column selection and filtering. Only motion rows move forward by five frames to match the retained BOLD volumes. Both experimental and original matrices were checked against native seed time courses.</p>
    <h2>Mouse tuning · 12 animals</h2><p>One component per compartment keeps a small ventricular mask represented separately from white matter. Motion uses the same 100 s high-pass as BOLD. We selected {fraction:.0%} subtraction by minimizing mean absolute S1–ACA at 25%, 50% and 75% while retaining at least 90% of the positive group mean bilateral S1. If no dose qualifies, 25% is the predefined fallback. Tuning uses the linear interpolation of seed time courses between the baseline and full fit. Evaluation uses the selected fraction on whole volumes.</p>
    <img src="tuning.png" alt="Mouse dose selection"><p><a href="tuning.csv">Tuning scores</a>. Each subset contains six 105-volume and six 355-volume scans with no shared animals. The three 500-volume scans are included in the main analysis only. The evaluation mice are held out of dose selection, but these data were previously studied and are not an independent replication.</p>
    {evaluation}
    <h2>How other pipelines might differ</h2><p><a href="https://rabies.readthedocs.io/en/latest/">RABIES</a> supports multiple tissue and motion models, frame censoring and ICA-AROMA. Censoring might reduce motion-driven correlations further on scans with brief spikes. With just 100 retained frames in short scans it could also increase uncertainty. Its <a href="https://rabies.readthedocs.io/en/stable/explanation/data_quality.html">network and confound checks</a> would test more than two connections.</p>
    <p><a href="https://fsl.fmrib.ox.ac.uk/fsl/docs/resting_state/fix.html">FSL FIX</a> classifies independent components and removes those identified as noise. A locally trained classifier could help separate spatially localized artifacts from bilateral networks, but limited frames and a lack of mouse-specific training labels make the direction uncertain. Neither strategy was run. Algorithm descriptions cannot predict a defensible numerical change in r.</p>
    {qc(root,rows)}</html>"""
    (root / "report.html").write_text(page)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
