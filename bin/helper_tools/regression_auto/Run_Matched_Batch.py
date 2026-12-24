"""Stage complete reconstructions from the inventory and run stock batchProc."""

import csv, json, shutil, sys, subprocess, time, argparse, hashlib
from pathlib import Path
import nibabel as nib


def one(folder, pattern):
    (path,) = folder.glob(pattern)
    return path


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def select(src):
    with (src / "recordings.csv").open() as f:
        verified = {
            (r["study"], r["scan"])
            for r in csv.DictReader(f)
            if r["timing_valid"] == "True" and r["expected"] == r["triggers"]
        }
    with (src / "inventory.csv").open() as f:
        rows = [
            r
            for r in csv.DictReader(f)
            if (r["name"], r["epi"]) in verified
            and r["state"] == "Three conditions"
            and r["physio"] == "Verified"
        ]
    return sorted(rows, key=lambda r: (int(r["frames"]), r["subject"], r["session"]))


def stage(src, root, r):
    rel = Path(r["subject"]) / r["session"]
    old = src / "without_physio" / rel
    i32 = one(src / "with_physio" / rel / "func/rawMonData", "*.I32")
    epi = one(old / "func", "*EPI.nii.gz")
    meta = json.loads(one(old / "func", "*EPI.json").read_text())
    if (
        i32.name != r["recording"]
        or not i32.name.endswith("." + r["epi"] + ".I32")
        or meta["BrukerStudy"] != r["name"]
        or str(meta["ScanID"]) != r["epi"]
        or meta["ReverseSliceOrder"]
        or nib.load(epi).shape[3] != int(r["frames"])
        or meta["Frames"] != int(r["frames"])
    ):
        raise ValueError(rel)
    for arm in ["without_physio", "with_physio"]:
        func = root / arm / rel / "func"
        func.mkdir(parents=True)
        for p in (epi, one(old / "func", "*EPI.json")):
            shutil.copy2(p, func)
    anat = root / "without_physio" / rel / "anat"
    anat.mkdir()
    for pat in ["*T2w.nii.gz", "*T2w.json"]:
        shutil.copy2(one(old / "anat", pat), anat)
    folder = root / "with_physio/Physio"
    folder.mkdir(exist_ok=True)
    alias = folder / (
        r["subject"] + "_" + r["session"] + ".PHYSWAV." + r["epi"] + ".I32"
    )
    shutil.copy2(i32, alias)
    if digest(alias) != digest(i32):
        raise IOError(alias)
    return dict(**r, alias=alias.name, sha256=digest(i32))


def batch(bin_dir, root, arm, kind, cores):
    cmd = [
        sys.executable,
        "batchProc.py",
        "-i",
        str(root / arm),
        "-t",
        kind,
        "-c",
        str(cores),
    ]
    if kind == "func":
        cmd.extend(["--func-physio-model", "legacy", "--func-temporal-filter", "historical",
                    "--func-regression", "physio" if arm == "with_physio" else "none"])
    print(time.ctime(), root, arm, kind, flush=True)
    with (root / (arm + "_" + kind + ".log")).open("w") as f:
        print(cmd, file=f, flush=True)
        subprocess.run(cmd, cwd=bin_dir, stdout=f, stderr=subprocess.STDOUT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--bin", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--cores", type=int, default=4)
    parser.add_argument("--size", type=int, default=8)
    args = parser.parse_args()
    src = args.source.resolve()
    out = args.output.resolve()
    rows = select(src)
    if not rows:
        raise ValueError("No verified complete acquisitions")
    out.mkdir(parents=True)
    for i in range(0, len(rows), args.size):
        root = out / f"group{i//args.size+1:02}"
        group = [stage(src, root, r) for r in rows[i : i + args.size]]
        with (root / "matched.csv").open("w") as f:
            writer = csv.DictWriter(f, fieldnames=group[0])
            writer.writeheader()
            writer.writerows(group)
        batch(args.bin, root, "without_physio", "anat", args.cores)
        for r in group:
            rel = Path(r["subject"]) / r["session"] / "anat"
            one(root / "without_physio" / rel, "*Bet_AnnoSplit_parental.nii.gz")
            shutil.copytree(root / "without_physio" / rel, root / "with_physio" / rel)
        for arm in ["with_physio", "without_physio"]:
            batch(args.bin, root, arm, "func", args.cores)
            for r in group:
                f = root / arm / r["subject"] / r["session"] / "func"
                one(f / "regr", "Matrix_PcorrR_Split.*.mat")
                if arm == "with_physio":
                    if (
                        digest(one(f / "rawMonData", "*.I32")) != r["sha256"]
                        or len(list((f / "txtRegrPython").glob("*.txt"))) != 20
                    ):
                        raise ValueError(f)
                elif (f / "txtRegrPython").exists() or list(
                    (f / "rawMonData").glob("*.I32")
                ):
                    raise ValueError(f)
        (root / "batch_verified").touch()


if __name__ == "__main__":
    main()
