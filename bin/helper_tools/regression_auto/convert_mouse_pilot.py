"""Convert one RARE and one EPI series per Bruker study and check matching I32 triggers."""

import argparse
import csv
import json
import re
from pathlib import Path

import brkraw
import nibabel as nib
import numpy as np


def convert(raw, out):
    # A study ID, not a substring of a mouse ID, identifies each recording.
    studies = sorted(
        d for d in raw.iterdir() if d.is_dir() and (d / "subject").is_file()
    )
    if not studies:
        raise ValueError(f"No Bruker study directories in {raw}")
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Conversion directory must be empty")
    rows = []
    for study in studies:
        scans = {}
        for path in study.glob("*/method"):
            method = re.search(
                r"^##\$Method=<Bruker:(RARE|EPI)>",
                path.read_text(errors="replace"),
                re.M,
            )
            if method:
                key = method[1]
                if key in scans:
                    raise ValueError(f"Ambiguous {key} series in {study}")
                scans[key] = int(path.parent.name)
        if set(scans) != {"RARE", "EPI"}:
            raise ValueError(f"Expected RARE and EPI in {study}")
        recording = (
            raw / "physio" / study.name / f'{study.name}.PHYSWAV.{scans["EPI"]}.I32'
        )
        if not recording.is_file():
            raise FileNotFoundError(recording)
        subject = "sub-" + re.sub("[^a-zA-Z0-9]", "", study.name)
        base = out / subject / "ses-1"
        loader = brkraw.load(str(study))
        for key, folder, suffix in [
            ("RARE", "anat", "T2w"),
            ("EPI", "func", "task-rest_bold_EPI"),
        ]:
            im = loader.get_niftiobj(scans[key], 1, slope=True, offset=True)
            axes = "".join(nib.aff2axcodes(im.affine))
            if axes not in ("LIP", "LSA") or im.ndim != (4 if key == "EPI" else 3):
                raise ValueError(f"Expected a single LIP or LSA {key} series in {study}")
            if axes == "LSA":
                im = im.as_reoriented(np.array([[0, 1], [1, -1], [2, -1]]))
            dest = base / folder
            dest.mkdir(parents=True)
            name = subject + "_" + suffix
            image = nib.Nifti1Image(im.get_fdata(dtype=np.float32), im.affine)
            image.set_qform(im.affine, 1)
            image.set_sform(im.affine, 1)
            image.header.set_xyzt_units("mm", "sec")
            meta = dict(
                ReverseSliceOrder=axes == "LSA",
                ScanID=scans[key],
                BrukerStudy=study.name,
            )
            if key == "EPI":
                method = (study / str(scans[key]) / "method").read_text(
                    errors="replace"
                )
                tr = (
                    float(
                        re.search(r"^##\$PVM_RepetitionTime=([\d.]+)", method, re.M)[1]
                    )
                    / 1000
                )
                order = re.search(
                    r"^##\$PVM_ObjOrderList=\s*\(.*?\)\s*([\d\s]+)", method, re.M
                )
                if not order or list(map(int, order[1].split())) != list(
                    range(im.shape[2])
                ):
                    raise ValueError(
                        "This pilot requires sequential acquisition in native slice order"
                    )
                if not np.isclose(tr, im.header.get_zooms()[3]):
                    raise ValueError(f"TR mismatch in {study}")
                image.header.set_zooms((*image.header.get_zooms()[:3], tr))
                meta.update(RepetitionTime=tr, PhysioFile=str(recording.resolve()))
            nib.save(image, dest / (name + ".nii.gz"))
            (dest / (name + ".json")).write_text(json.dumps(meta, indent=2))
        rows.append(
            dict(
                subject=subject,
                session="ses-1",
                study=study.name,
                t2=scans["RARE"],
                epi=scans["EPI"],
                tr=tr,
                slices=im.shape[2],
                frames=im.shape[3],
                recording=str(recording.resolve()),
            )
        )
        print(rows[-1], flush=True)
    with (out / "studies.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    convert(args.raw, args.output)
