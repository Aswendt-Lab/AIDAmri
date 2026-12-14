import csv
import importlib.util
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "bin/helper_tools/batch_multiverse_specificity_report.py"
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
    assert report.main(["-i", str(root), "--atlas", str(atlas_path)]) == 1
