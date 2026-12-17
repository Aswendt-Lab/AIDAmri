"""Resample SIGMA v2 tissue probabilities using the saved NiftyReg composite."""

import argparse
import json
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.ndimage import map_coordinates

from Run_multiverse_regression import one_file, spatial_data, validate_spatial_grid


def project(func, destination, atlas, probabilities):
    field = one_file(func, "*BetMatrixcomp_rsfMRI.nii.gz")
    deformation = nib.load(field)
    native = nib.load(one_file(func, "*Bet_Anno.nii.gz"))
    validate_spatial_grid(deformation, native, field)
    if (
        deformation.shape != native.shape + (1, 3)
        or deformation.header["intent_p1"] != 0
    ):
        raise ValueError(f"Expected an absolute NiftyReg deformation in mm: {field}")
    xyz = deformation.get_fdata()[..., 0, :]
    if not np.isfinite(xyz).all():
        raise ValueError(f"Invalid coordinates in {field}")
    coords = nib.affines.apply_affine(np.linalg.inv(atlas.affine), xyz).transpose(
        3, 0, 1, 2
    )
    projected = map_coordinates(np.asanyarray(atlas.dataobj), coords, order=0)
    labels = np.asanyarray(native.dataobj)
    valid = labels > 0
    agreement = float(np.mean(projected[valid] == labels[valid]))
    if not agreement >= 0.999:
        raise ValueError(f"Failed native label check for {func}: {agreement}")
    destination.mkdir(parents=True, exist_ok=True)
    for name, values in probabilities.items():
        sampled = map_coordinates(values, coords, order=1)
        nib.save(
            nib.Nifti1Image(sampled.clip(0, 1).astype(np.float32), native.affine),
            destination / f"{name}.nii.gz",
        )
    (destination / "alignment.json").write_text(
        json.dumps(dict(field=str(field), nonzero_label_agreement=agreement), indent=2)
    )
    return agreement


def load_maps(folder):
    atlas = nib.load(
        Path(__file__).resolve().parents[3]
        / "lib/sigma/SIGMA_InVivo_Anatomical_Brain_Atlas.nii.gz"
    )
    maps = {
        key: spatial_data(folder / f"lib_{key}.nii.gz", atlas)
        for key in ("wm", "csf", "gm")
    }
    return atlas, maps


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "aligned", type=Path, help="Aligned lib_*.nii.gz probability maps"
    )
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    reference, maps = load_maps(args.aligned)
    for func in sorted(args.source.glob("sub-*/ses-*/func")):
        project(func, args.destination / func.relative_to(args.source), reference, maps)
