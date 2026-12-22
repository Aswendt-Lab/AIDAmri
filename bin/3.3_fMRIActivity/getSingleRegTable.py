"""Generate one slice-specific FSL design per EPI slice.

Original implementation by Niklas Pallast, University Hospital Cologne.
"""

import argparse
import json
from pathlib import Path
import re
import sys

import numpy as np

import i32Reader

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.fmri_physio import DEFAULT_MODEL, DISCARD, MODEL_HELP, MODELS, REMOVE


def acquisition_indices(metadata, slices):
    """Map image slices to trigger positions, accepting both converter conventions."""
    order = np.asarray(metadata.get("ObjOrderList", range(slices)))
    if order.shape != (slices,) or order.dtype.kind not in "iu":
        raise ValueError("Expected one integer per slice in ObjOrderList")
    if np.array_equal(np.sort(order), np.arange(1, slices + 1)):
        order = order - 1
    if not np.array_equal(np.sort(order), np.arange(slices)):
        raise ValueError("ObjOrderList must be a permutation of the slices")
    indices = np.argsort(order)
    return indices[::-1] if metadata.get("ReverseSliceOrder", False) else indices


def getRegrTable(
    file_name,
    physio_Folder,
    parPath_folder,
    physio_model=DEFAULT_MODEL,
    metadata=None,
    expected_shape=None,
):
    """Pair retained triggers with the MCFLIRT row of the same volume."""
    if physio_model not in MODELS:
        raise ValueError(f"Unknown physiology model {physio_model}")
    motion = {}
    for path in Path(parPath_folder).glob("*.par"):
        if path.name.startswith("._"):
            continue
        match = re.search(r"(\d{4})\.nii(?:\.gz)?\.par$", path.name)
        if not match or int(match[1]) in motion:
            raise ValueError(f"Unexpected or duplicate motion file {path}")
        motion[int(match[1])] = np.loadtxt(path, ndmin=2)

    slices = len(motion)
    if not slices or set(motion) != set(range(slices)):
        raise ValueError("Expected consecutive MCFLIRT slices starting at zero")
    frames = len(motion[0])
    if expected_shape is not None and tuple(expected_shape) != (slices, frames):
        raise ValueError("Motion files do not match EPI slice and volume counts")
    if frames <= DISCARD or any(
        p.shape != (frames, 6) or not np.isfinite(p).all() for p in motion.values()
    ):
        raise ValueError("Expected six finite MCFLIRT parameters per acquired volume")

    n = frames - DISCARD
    start = 0 if physio_model == "legacy" else DISCARD
    indices = np.arange(slices)
    if physio_model in ("respiration", "full"):
        indices = acquisition_indices(metadata or {}, slices)
    trigger, waves = i32Reader.getI32(str(physio_Folder), slices, n)
    if len(trigger) != n * slices or waves.shape[1] != 4:
        raise ValueError("I32 trigger or channel count does not match retained EPI")
    sampled = waves[trigger].reshape(n, slices, 4)
    t = np.linspace(-1, 1, n)
    drift = np.column_stack((t, t**2, t**3))
    names = [
        "Resp. BLC",
        "Resp. Deriv.",
        "Card. BLC",
        "Card. Deriv.",
        "RotX",
        "RotY",
        "RotZ",
        "dX",
        "dY",
        "dZ",
        "1st Order Drift",
        "2nd Order Drift",
        "3rd Order Drift",
    ]
    if physio_model == "respiration":
        names = names[:2] + names[6:9] + names[10:]
    header = "\t".join(f"{name}({i})" for i, name in enumerate(names, 1))
    designs = []
    for z, acquisition in enumerate(indices):
        phys = sampled[:, acquisition]
        par = motion[z][start : start + n]
        if physio_model == "respiration":
            phys, par = phys[:, :2], par[:, 2:5]
        table = np.column_stack((phys, par, drift))
        if not np.isfinite(table).all():
            raise ValueError(f"Nonfinite physiology design for slice {z}")
        designs.append(table)

    target = Path(file_name) / "txtRegrPython"
    target.mkdir(exist_ok=True)
    for old in target.glob("*_mcf_slice_*.txt"):
        old.unlink()
    stem = Path(physio_Folder).name.split(".")[0]
    for z, table in enumerate(designs):
        np.savetxt(
            target / f"{stem}_mcf_slice_{z:04}.txt",
            table,
            fmt="%.6f",
            delimiter="\t",
            header=header,
            comments="#",
        )
    info = dict(
        model=physio_model,
        motion_start_row=start,
        retained_volumes=n,
        acquisition_indices=indices.tolist(),
        columns=names,
        remove_columns=REMOVE[physio_model],
    )
    (target / "physio_model.json").write_text(json.dumps(info, indent=2) + "\n")
    print(
        f"Physiology model {physio_model}, motion rows [{start}:{start + n}], {slices} slices"
    )
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "-i", "--input", type=Path, required=True, help="Functional directory"
    )
    parser.add_argument("-p", "--physio_Folder", required=True, help="Matched I32 file")
    parser.add_argument("--motion-dir", type=Path, help="MCFLIRT .mat directory")
    parser.add_argument(
        "--metadata", type=Path, help="EPI JSON sidecar for slice order"
    )
    parser.add_argument(
        "--physio-model", choices=MODELS, default=DEFAULT_MODEL, help=MODEL_HELP
    )
    args = parser.parse_args()
    folder = args.motion_dir
    if folder is None:
        matches = list((args.input / "rs-fMRI_mcf").glob("*.mat"))
        if len(matches) != 1:
            parser.error("Specify --motion-dir for this acquisition")
        folder = matches[0]
    meta = json.loads(args.metadata.read_text()) if args.metadata else {}
    getRegrTable(args.input, args.physio_Folder, folder, args.physio_model, meta)
