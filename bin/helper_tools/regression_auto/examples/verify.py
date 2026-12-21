"""Run the bundled example and verify all-frame atlas correlations."""

import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent


def main():
    with (HERE / "expected_results.csv").open() as stream:
        reference = {row["storage"]: row for row in csv.DictReader(stream)}
    with tempfile.TemporaryDirectory() as work:
        output = Path(work) / "corrected"
        report = Path(work) / "report"
        for script, args in (
            ("Run_Mouse_Regression.py", [HERE / "input", output]),
            (
                "Run_Specificity_Report_Regression.py",
                ["-i", HERE / "input", "--nuisance-root", output, "-o", report],
            ),
        ):
            subprocess.run([sys.executable, HERE.parent / script, *args], check=True)

        (qc_file,) = output.rglob("regression_qc.json")
        qc = json.loads(qc_file.read_text())
        if qc["preset"] != "joint1-bp-75" or qc["volumes"] != 100:
            raise SystemExit("Unexpected default preset or retained volume count")
        with (report / "comparison.csv").open() as stream:
            (row,) = csv.DictReader(stream)
        for field, column in (
            ("before_S1_S1", "baseline_s"),
            ("before_S1_ACA", "baseline_a"),
            ("after_S1_S1", "old_s"),
            ("after_S1_ACA", "old_a"),
        ):
            observed = float(row[column])
            for storage, tolerance in (("int16", 1e-5), ("float32", 1e-4)):
                expected = float(reference[storage][field])
                if not math.isclose(observed, expected, abs_tol=tolerance, rel_tol=0):
                    raise SystemExit(
                        f"{field} differs from {storage} reference ({observed} vs {expected})"
                    )
            print(f"{field} = {observed:.8f}")


if __name__ == "__main__":
    main()
