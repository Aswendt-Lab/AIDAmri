import csv
import importlib.util
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "bin/helper_tools/regression_auto/Run_Specificity_Report_Regression.py"
spec = importlib.util.spec_from_file_location("specificity_report", SCRIPT)
report = importlib.util.module_from_spec(spec)
spec.loader.exec_module(report)


@pytest.mark.parametrize("s,a,expected", [
    (0.05, -0.05, "no"), (0.6, 0.02, "specific"),
    (0.02, 0.6, "non-specific"), (0.6, 0.6, "spurious"),
    (0.1, 0, "spurious"), (0, 0.1, "spurious"),
    (-0.1, 0, "spurious"), (0, -0.1, "spurious"),
    (0.6, -0.6, "specific"), (-0.6, 0.6, "non-specific"),
    (-0.6, -0.6, "spurious"), (0.6, 0.1, "spurious"),
])
def test_reference_classification(s, a, expected):
    assert report.classify_specificity(s, a) == expected


@pytest.fixture
def scan_data(tmp_path):
    atlas_data = np.array([521, 521, 522, 502], dtype=np.int16).reshape(4, 1, 1)
    atlas = nib.Nifti1Image(atlas_data, np.eye(4))
    atlas_path = tmp_path / "atlas.nii.gz"
    nib.save(atlas, atlas_path)
    # Orthogonal, mean-zero sequences: bilateral r=.6, left–ACA=0, right–ACA=.8.
    x = np.array([-1, -1, 1, 1], dtype=float)
    z = np.array([-1, 1, -1, 1], dtype=float)
    data = np.array([x + 2, x - 2, 0.6 * x + 0.8 * z, z]).reshape(4, 1, 1, 4)
    return tmp_path, atlas, atlas_path, data


def save_scan(root, data, session="ses-1", affine=None, suffix="corrected"):
    directory = root / "sub-001" / session / "func/regr/Multiverse_Output"
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"scan_registered_on_SIGMA_template_{suffix}.nii.gz"
    nib.save(nib.Nifti1Image(data, np.eye(4) if affine is None else affine), path)
    return path


def test_roi_means_and_known_correlations(scan_data):
    root, atlas, _, data = scan_data
    row = {}
    report.measure_scan(save_scan(root, data), atlas, row)
    assert row["r_S1_L_S1_R"] == pytest.approx(0.6)
    assert row["r_S1_L_ACA_R"] == pytest.approx(0)
    assert row["r_S1_R_ACA_R"] == pytest.approx(0.8)
    assert row["S1_L_voxels"] == 2
    assert row["specificity_S1_L"] == "specific"
    assert row["specificity_S1_R"] == "spurious"
    data[3] *= -1
    report.measure_scan(save_scan(root, data), atlas, row)
    assert row["r_S1_R_ACA_R"] == pytest.approx(-0.8)


@pytest.mark.parametrize("problem,match", [
    ("shape", "shape mismatch"), ("affine", "affine mismatch"),
    ("empty", "Empty ROI"), ("constant", "Constant"),
    ("nan", "Non-finite"), ("inf", "Non-finite"), ("3d", "Expected 4D"),
])
def test_invalid_scan(scan_data, problem, match):
    root, atlas, _, data = scan_data
    affine = np.eye(4)
    if problem == "shape":
        data = data[:3]
    elif problem == "affine":
        affine[0, 3] = 0.5
    elif problem == "empty":
        labels = atlas.get_fdata().astype(np.int16)
        labels[labels == 502] = 0
        atlas = nib.Nifti1Image(labels, np.eye(4))
    elif problem == "constant":
        data[3] = 1
    elif problem in ("nan", "inf"):
        data[3, 0, 0, 0] = float(problem)
    elif problem == "3d":
        data = data[..., 0]
    with pytest.raises(ValueError, match=match):
        report.measure_scan(save_scan(root, data, affine=affine), atlas, {})


def test_batch_outputs_and_invalid_scan_visibility(scan_data):
    root, _, atlas_path, data = scan_data
    save_scan(root, data)
    save_scan(root, data, "ses-2")
    bad = data.copy()
    bad[3] = 1
    save_scan(root, bad, "ses-bad")
    save_scan(root, data, suffix="corrected_resampled_0p3mm")
    html_path, rows = report.build_specificity_report(root, atlas_path)
    assert len(rows) == 3
    with (html_path.parent / "multiverse_specificity.tsv").open() as handle:
        table = list(csv.DictReader(handle, delimiter="\t"))
    assert [r["status"] for r in table] == ["ok", "ok", "error"]
    assert float(table[0]["r_S1_L_S1_R"]) == pytest.approx(0.6)
    assert table[-1]["error"]
    document = html_path.read_text()
    assert "Scans: 3; valid: 2;" in document
    assert "specific: 2" in document
    assert "ses-bad" in document
    for side in ("L", "R"):
        assert (html_path.parent / f"specificity_S1_{side}.png").stat().st_size > 1000


def test_empty_batch_is_reported(scan_data):
    root, _, atlas_path, _ = scan_data
    html_path, rows = report.build_specificity_report(root, atlas_path)
    assert rows == []
    assert "Scans: 0; valid: 0;" in html_path.read_text()
    assert report.main(["-i", str(root), "--mode", "sigma", "--atlas", str(atlas_path)]) == 1


@pytest.fixture
def native(scan_data):
    root, atlas, _, data = scan_data
    func = root / "sub-001/ses-1/func"
    regr = func / "regr"
    regr.mkdir(parents=True)
    stem = "sub-001_EPI_mcf_f_SFRGR"
    before = regr / (stem + ".nii.gz")
    after = regr / (stem + "_nuisance-regressed_bold.nii.gz")
    atlas_path = func / "sub-001_EPISmoothBet_Anno.nii.gz"
    affine = np.eye(4)
    affine[0, 3] = 0.003
    nib.save(nib.Nifti1Image(atlas.get_fdata(), affine), atlas_path)
    for path, values in ((before, data[[0, 1, 3, 2]]), (after, data)):
        image = nib.Nifti1Image(values, np.eye(4))
        image.header.set_xyzt_units("mm", "sec")
        nib.save(image, path)
    (regr / ("._" + before.name)).touch()
    return root, func, before, after, atlas_path


def test_native_default_report(native):
    root, func, _, _, _ = native
    (func / "rs-fMRI_niiData").mkdir()
    (func / "rs-fMRI_niiData/sub-001_EPI_mcf_f_nuisance-regressed_bold.nii.gz").touch()
    assert report.main(["-i", str(root)]) == 0
    output = root / "Report/Multiverse/Specificity_native"
    with (output / "multiverse_specificity.tsv").open() as handle:
        row, = csv.DictReader(handle, delimiter="\t")
    assert float(row["delta_contrast_L"]) == pytest.approx(1.2)
    assert row["joint_target"] == ""
    assert row["before_specificity_S1_L"] == "non-specific"
    assert row["after_specificity_S1_L"] == "specific"
    assert "L\tnon-specific\tspecific\t1" in (output / "class_transitions.tsv").read_text()
    assert "1 valid pairs of 1" in (output / "multiverse_specificity_report.html").read_text()
    assert (output / "paired_statistics.tsv").is_file()
    assert len(list((output / "figures").glob("*.png"))) == 4


@pytest.mark.parametrize("problem", ["missing", "ambiguous", "atlas", "TR", "frames", "affine"])
def test_native_invalid_pair(native, problem):
    _, func, before, after, atlas = native
    if problem == "missing":
        after.unlink()
    elif problem == "ambiguous":
        (before.parent / "other_SFRGR.nii.gz").touch()
    elif problem == "atlas":
        nib.save(nib.Nifti1Image(np.zeros((4, 1, 1)), np.eye(4)), atlas)
    else:
        image = nib.load(after)
        values = image.get_fdata()
        affine = np.eye(4)
        if problem == "frames":
            values = values[..., :3]
        if problem == "affine":
            affine[0, 3] = 0.2
        image = nib.Nifti1Image(values, affine)
        image.header.set_xyzt_units("mm", "sec")
        if problem == "TR":
            image.header.set_zooms((1, 1, 1, 2))
        nib.save(image, after)
    row = report.native_pair(func)
    assert row["status"] == "error" and row["error"]


@pytest.mark.parametrize("final_aca,hit", [(0.2, True), (-0.2, False), (0.5, False)])
def test_joint_target_requires_nonnegative_reduced_aca(native, final_aca, hit):
    _, func, before, after, _ = native
    x = np.array([-1, -1, 1, 1])
    z = np.array([-1, 1, -1, 1])
    for path, aca in ((before, .6), (after, final_aca)):
        image = nib.load(path)
        values = image.get_fdata()
        values[2, 0, 0] = .8 * x + .6 * z
        values[3, 0, 0] = aca * x + np.sqrt(1 - aca**2) * z
        nib.save(nib.Nifti1Image(values, image.affine, image.header), path)
    row = report.native_pair(func)
    assert row["S1_loss_pct"] == pytest.approx(0)
    assert row["joint_target"] is hit


def test_animal_level_statistics():
    rows = []
    for subject, change in [("A", .1), ("A", .3), ("B", .4), ("C", .6)]:
        row = {"subject": subject}
        for key in report.METRICS:
            row["before_" + key] = 0.
            row["after_" + key] = change
        rows.append(row)
    stats = report.paired_statistics(rows)
    assert stats[0]["animals"] == 3
    assert stats[0]["mean_delta"] == pytest.approx(.4)
    assert stats[0]["ci_low"] < .4 < stats[0]["ci_high"]
    assert stats[0]["p"] <= stats[0]["holm_p"] <= 1
    assert stats[2]["p"] == pytest.approx(0.0741799)


def test_custom_manifest_and_replot(native):
    root, _, before, after, atlas = native
    first = root / "raw.nii.gz"
    second = root / "clean.nii.gz"
    before.rename(first)
    after.rename(second)
    labels = np.array([10, 10, 20, 30], dtype=np.int16).reshape(4, 1, 1)
    nib.save(nib.Nifti1Image(labels, np.eye(4)), root / "regions.nii.gz")
    nib.save(nib.load(second), root / "third.nii.gz")
    manifest = root / "pairs.csv"
    manifest.write_text(
        "subject,before_file,after_file,atlas_file,alternative_file\n"
        "mouse-A,raw.nii.gz,clean.nii.gz,regions.nii.gz,third.nii.gz\n"
    )
    out = root / "custom"
    args = ["--labels", "10", "20", "30", "--title", "Lab <A>", "--max-s1-loss", "15"]
    assert report.main(["--manifest", str(manifest), "-o", str(out), "--pilot-size", "1", *args]) == 0
    page = (out / "report.html").read_text()
    assert "Lab &lt;A&gt;" in page and "10 left S1" in page and "≤15%" in page
    assert page.count("data:image/png;base64,") == 8
    assert (out / "overlays/native_0.png").is_file()
    assert (out / "plots/target_results.svg").is_file()
    with (out / "paired_slopes.csv").open() as stream:
        row, = csv.DictReader(stream)
    assert row["subject"] == "mouse-A"
    assert float(row["contrast_slope"]) == pytest.approx(1.2)
    first.unlink()
    rerun = root / "rerun"
    assert report.main(["--table", str(out / "multiverse_specificity.tsv"), "-o", str(rerun), *args]) == 0
    assert (out / "comparison.csv").read_bytes() == (rerun / "comparison.csv").read_bytes()
    assert "Pilot subset" not in (rerun / "report.html").read_text()


def test_reject_mismatched_comparison(native):
    root, func, *_ = native
    row = report.native_pair(func)
    table = root / "wrong.csv"
    table.write_text("subject,session,baseline_s,baseline_a,old_s,old_a,new_s,new_a\n"
                     "sub-001,ses-1,0.75,0.2,0.5,0.2,0.5,0.1\n")
    with pytest.raises(ValueError, match="Comparison mismatch"):
        report.attach_comparison([row], table)


def test_configurable_targets_and_duplicate_ids():
    row = dict(before_r_S1_L_S1_R=.5, after_r_S1_L_S1_R=.4,
               before_r_S1_L_ACA_R=.5, after_r_S1_L_ACA_R=.3)
    assert report.targets(row, report.Settings()) == (True, True)
    assert report.targets(row, report.Settings(max_loss=15, min_reduction=50)) == (False, False)
    with pytest.raises(ValueError, match="Duplicate"):
        report.indexed([dict(subject="One"), dict(subject="One")])


def test_empty_native_report(tmp_path):
    assert report.main(["-i", str(tmp_path), "-o", str(tmp_path / "out")]) == 1
    assert "No valid pairs" in (tmp_path / "out/report.html").read_text()
