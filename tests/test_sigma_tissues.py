from pathlib import Path

import nibabel as nib
import numpy as np
import pytest


@pytest.fixture
def pipeline(monkeypatch):
    folder = Path(__file__).resolve().parents[1] / "bin/helper_tools/regression_auto"
    monkeypatch.syspath_prepend(str(folder))
    import prepare_sigma_tissues
    return prepare_sigma_tissues


def test_native_projection_and_wrong_direction(tmp_path, pipeline):
    # A translated, oblique-free library with leftward first axis.
    affine = np.diag([-0.15, 0.15, 0.15, 1.0])
    affine[:3, 3] = [8, 11, 13]
    labels = np.arange(1, 65, dtype=np.int16).reshape(4, 4, 4)
    atlas = nib.Nifti1Image(labels, affine)
    native = nib.Nifti1Image(labels[1:3], np.eye(4))
    nib.save(native, tmp_path / "testBet_Anno.nii.gz")
    points = np.indices(native.shape, dtype=float).transpose(1, 2, 3, 0)
    points[..., 0] += 1.25
    world = nib.affines.apply_affine(affine, points)
    field = tmp_path / "testBetMatrixcomp_rsfMRI.nii.gz"
    nib.save(nib.Nifti1Image(world[..., None, :], np.eye(4)), field)
    probabilities = {"wm": labels / 64}
    dest = tmp_path / "projected"
    assert pipeline.project(tmp_path, dest, atlas, probabilities) == 1
    wm = nib.load(dest / "wm.nii.gz")
    assert np.allclose(wm.get_fdata(), (labels[1:3] + 4) / 64)
    assert np.allclose(wm.affine, native.affine)
    nib.save(nib.Nifti1Image(world[::-1, ..., None, :], np.eye(4)), field)
    with pytest.raises(ValueError, match="native label check"):
        pipeline.project(tmp_path, dest, atlas, probabilities)


def test_native_tissue_thresholds_and_misalignment(tmp_path, pipeline):
    import Run_multiverse_regression as reg
    ref = nib.Nifti1Image(np.zeros((2, 2, 1), dtype=np.float32), np.eye(4))
    for name, array in {"wm": [0.8, 0.9, 0.1, 0.95], "csf": [0.1, 0, 0.9, 0],
                        "gm": [0.1, 0.11, 0, 0]}.items():
        data = np.array(array, dtype=np.float32).reshape(ref.shape)
        nib.save(nib.Nifti1Image(data, ref.affine), tmp_path / f"{name}.nii.gz")
    mask = np.array([True, True, True, False]).reshape(ref.shape)
    wm, csf = reg.select_tissues(mask, None, tmp_path, ref)
    assert wm.ravel().tolist() == [True, False, False, False]
    assert csf.ravel().tolist() == [False, False, True, False]
    shifted = np.eye(4)
    shifted[0, 3] = 1
    nib.save(nib.Nifti1Image(data, shifted), tmp_path / "gm.nii.gz")
    with pytest.raises(ValueError, match="affine mismatch"):
        reg.select_tissues(mask, None, tmp_path, ref)
