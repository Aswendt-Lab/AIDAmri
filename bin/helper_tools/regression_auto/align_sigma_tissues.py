"""Fit the SIGMA Wistar v2 in vivo template to the AIDAmri library grid.

Use a shared, near-identity affine after axis reorientation. The template's
header origin is not the library origin. Initialize the translation from
the coarse image-correlation peak for this specific pair of templates.
No functional scans or connectivity values enter the fit.
"""

import argparse
import sys
from pathlib import Path
import numpy as np
import nibabel as nib
from scipy import ndimage as nd, optimize


def align(D, out):
    # Allow direct script execution from outside the repository.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    try:
        from ReorientBatch import get_current_orientation, reorient_image
    finally:
        sys.path.pop(0)

    out.mkdir(parents=True, exist_ok=True)
    repo = Path(__file__).resolve().parents[3]

    def original(k):
        return nib.load(D / f"SIGMA_InVivo_Anatomical_Brain_{k}.nii.gz")

    lib = nib.load(repo / "lib/sigma/SIGMA_InVivo_Brain_Template_Masked.nii.gz")
    atlas = nib.load(repo / "lib/sigma/SIGMA_InVivo_Anatomical_Brain_Atlas.nii.gz")
    if not np.allclose(atlas.affine, lib.affine):
        raise ValueError("Library template and atlas differ")
    im = original("template")
    current, _, _ = get_current_orientation(im)
    expected = {"RAS": (128, 218, 128), "LIP": (128, 128, 218)}
    if (
        im.shape != expected.get(current)
        or lib.shape != expected["LIP"]
        or get_current_orientation(lib)[0] != "LIP"
    ):
        raise ValueError(
            "Expected SIGMA v2 RAS or ReorientBatch LIP input and an LIP library"
        )
    # Keep the saved pull matrix relative to the original RAS source,
    # even when ReorientBatch was run separately on the command line.
    orient = nib.orientations.ornt_transform(
        nib.orientations.axcodes2ornt(tuple("RAS")),
        nib.orientations.axcodes2ornt(tuple("LIP")),
    )

    def reorient(k):
        i = original(k)
        if i.shape != im.shape or not np.allclose(i.affine, im.affine):
            raise ValueError(f"Different source grid for {k}")
        ori, _, affine = get_current_orientation(i)
        lip, _, _ = reorient_image(i, "LIP", ori, affine)
        return lip.get_fdata(dtype=np.float32)

    t = lib.get_fdata()
    a = atlas.get_fdata()

    def save(x, f, ref=lib):
        nib.save(nib.Nifti1Image(x.astype("float32"), ref.affine), f)

    x = reorient("template") / 25
    m = reorient("mask") > 0.5
    core = nd.binary_erosion((a > 0) & m, iterations=3)
    xyz = np.array(np.where(core))[:, ::7].astype(float)
    center = np.array([64, 70, 125])[:, None]
    r = xyz - center

    def make(p):
        return np.eye(3) + p[:9].reshape(3, 3) / 60

    def norm(x):
        return (x - x.mean()) / x.std()

    def fit(x, t, p):
        y = norm(t[tuple(xyz.astype(int))])
        gradients = np.gradient(x)

        def cost(p):
            c = make(p) @ r + center + p[9:, None]
            v = nd.map_coordinates(x, c, order=1)
            z = norm(v)
            corr = (y @ z) / len(y)
            g = np.array([nd.map_coordinates(j, c, order=1) for j in gradients]) * (
                (z * corr - y) / len(y) / v.std()
            )
            return -corr, np.r_[(g @ r.T / 60).ravel(), g.sum(axis=1)]

        print("initial", cost(p)[0], flush=True)
        res = optimize.minimize(
            cost,
            p,
            jac=True,
            method="L-BFGS-B",
            bounds=[(-3, 3)] * 9 + [(-5, 5)] * 3,
            options={"maxiter": 45},
        )
        print(res.fun, res.x, flush=True)
        if not np.isfinite(res.fun) or res.fun > -0.8:
            raise ValueError("Poor template correspondence")
        return res.x

    p = np.r_[np.zeros(9), [0, -1, -2]]
    for sigma in [1.2, 0.45]:
        p = fit(nd.gaussian_filter(x, sigma), nd.gaussian_filter(t, sigma), p)
    A = make(p)
    b = (center - A @ center).ravel() + p[9:]
    M = np.eye(4)
    M[:3, :3] = A
    M[:3, 3] = b
    np.savetxt(
        out / "lib_to_original_voxel.txt",
        nib.orientations.inv_ornt_aff(orient, expected["RAS"]) @ M,
    )
    for k in ("wm", "csf", "gm", "mask", "template"):
        u = nd.affine_transform(reorient(k), A, b, order=1)
        save(u, out / f"lib_{k}.nii.gz")
        if k == "mask":
            print(
                "dice",
                2 * np.sum((u > 0.5) & (a > 0)) / ((u > 0.5).sum() + (a > 0).sum()),
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("anatomy", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    align(args.anatomy, args.output)
