"""Recorded physiology row selection and FSL wiring without FSL binaries."""

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

import numpy as np

BIN = Path(__file__).resolve().parents[1] / "bin"
ACTIVITY = BIN / "3.3_fMRIActivity"

with (
    patch.object(sys, "path", [str(ACTIVITY), str(BIN), *sys.path]),
    patch.dict(
        sys.modules,
        {
            name: MagicMock()
            for name in (
                "nipype",
                "nipype.interfaces",
                "nipype.interfaces.fsl",
                "common.bet",
                "nibabel",
            )
        },
    ),
):
    import getSingleRegTable as writer
    import regress


class PhysiologyTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.par = self.root / "motion"
        self.par.mkdir()
        self.output = self.root / "txtRegrPython"
        self.motion = np.arange(10 * 3 * 6).reshape(10, 3, 6)
        for z in range(3):
            np.savetxt(self.par / f"epi{z:04d}.nii.gz.par", self.motion[:, z])
        self.triggers = np.arange(15, 30)
        self.waves = np.arange(120).reshape(30, 4)
        mock = patch.object(
            writer.i32Reader, "getI32", return_value=(self.triggers, self.waves)
        )
        self.reader = mock.start()
        self.addCleanup(mock.stop)

    def design(self, **kwargs):
        writer.getRegrTable(
            self.root, "example.I32", self.par, expected_shape=(3, 10), **kwargs
        )
        files = sorted(self.output.glob("*.txt"))
        self.reader.assert_called_with("example.I32", 3, 5)
        return (
            np.stack([np.loadtxt(f) for f in files], axis=1),
            regress.removal_columns(self.output, files, (3, 5)),
        )

    def test_resp5_default_and_full(self):
        data, removed = self.design()
        self.assertEqual(removed, list(range(1, 9)))
        self.assertEqual(data.shape, (5, 3, 8))
        np.testing.assert_array_equal(
            data[:, :, :2], self.waves[15:, :2].reshape(5, 3, 2)
        )
        np.testing.assert_array_equal(data[:, :, 2:5], self.motion[5:, :, 2:5])
        t = np.linspace(-1, 1, 5)
        np.testing.assert_allclose(data[:, 0, 5:], np.column_stack([t, t**2, t**3]))
        full, columns = self.design(physio_model="full")
        self.assertEqual(columns, [1, 2, 3, 4, 7, 8, 9, 11, 12, 13])
        np.testing.assert_array_equal(full[:, :, 4:10], self.motion[5:])
        np.testing.assert_array_equal(full[:, :, :4], self.waves[15:].reshape(5, 3, 4))
        np.testing.assert_array_equal(full[:, :, [0, 1, 6, 7, 8, 10, 11, 12]], data)

    def test_only_motion_rows_change_in_aligned(self):
        meta = {"ObjOrderList": [2, 0, 1]}
        old, cols = self.design(physio_model="legacy", metadata=meta)
        fixed, new = self.design(physio_model="aligned", metadata=meta)
        self.assertEqual(cols, [1, 2, 7, 9, 11, 12, 13])
        self.assertEqual(cols, new)
        np.testing.assert_array_equal(old[:, :, 4:10], self.motion[:-5])
        np.testing.assert_array_equal(fixed[:, :, 4:10], self.motion[5:])
        np.testing.assert_array_equal(old[:, :, :4], self.waves[15:].reshape(5, 3, 4))
        np.testing.assert_array_equal(old[:, :, 10:], fixed[:, :, 10:])
        np.testing.assert_array_equal(old[:, :, :4], fixed[:, :, :4])
        (self.output / "physio_model.json").unlink()
        self.assertEqual(
            regress.removal_columns(
                self.output, sorted(self.output.glob("*.txt")), (3, 5)
            ),
            cols,
        )

    def test_slice_order_only_reorders_waveforms(self):
        for order in ([2, 0, 1], [3, 1, 2]):
            data, _ = self.design(
                metadata={"ObjOrderList": order, "ReverseSliceOrder": True}
            )
            np.testing.assert_array_equal(
                data[:, :, :2], self.waves[15:, :2].reshape(5, 3, 2)[:, [0, 2, 1]]
            )
            np.testing.assert_array_equal(data[:, :, 2:5], self.motion[5:, :, 2:5])

    def test_reject_bad_inputs_and_stale_designs(self):
        with self.assertRaises(ValueError):
            self.design(metadata={"ObjOrderList": [1, 1, 2]})
        self.design()
        marker = self.output / "physio_model.json"
        self.assertEqual(json.loads(marker.read_text())["model"], "respiration")
        marker.unlink()
        with self.assertRaises(ValueError):
            regress.removal_columns(
                self.output, sorted(self.output.glob("*.txt")), (3, 5)
            )
        self.reader.return_value = (self.triggers[:-1], self.waves)
        with self.assertRaises(ValueError):
            self.design()
        (self.par / "epi0000.nii.gz.par").unlink()
        with self.assertRaises(ValueError):
            self.design()

    def test_columns_passed_to_fsl_for_each_slice(self):
        src = self.root / "epi.nii.gz"
        (self.root / "temp").mkdir()
        out = self.root / "regr"
        out.mkdir()
        self.addCleanup(os.chdir, Path.cwd())
        for model in ("respiration", "legacy", "aligned", "full"):
            with (
                self.subTest(model=model),
                patch.object(regress, "fsl") as fsl,
                patch.object(regress, "nii") as nii,
                patch.object(regress, "scaleBy10", side_effect=lambda path, inv: path),
            ):
                _, columns = self.design(physio_model=model)
                nii.load.return_value.shape = (4, 4, 3, 5)
                src.touch()
                for z in range(3):
                    (self.root / "temp" / f"epi{z:04d}.nii.gz").touch()
                regress.fsl_RegrSliceWise(str(src), str(self.output), str(out))
                calls = fsl.FilterRegressor.call_args_list
                self.assertEqual(len(calls), 3)
                for z, call in enumerate(calls):
                    self.assertEqual(call.kwargs["filter_columns"], columns)
                    self.assertTrue(
                        call.kwargs["design_file"].endswith(f"slice_{z:04d}.txt")
                    )

    def test_matched_fsl_indices_after_linear_drift_removal(self):
        self.addCleanup(os.chdir, Path.cwd())
        temp = self.root / "temp"
        temp.mkdir()
        src = self.root / "epi.nii.gz"
        for model, expected in (
            ("respiration", [1, 2, 3, 4, 5, 6, 7]),
            ("legacy", [1, 2, 7, 9, 11, 12]),
            ("full", [1, 2, 3, 4, 7, 8, 9, 11, 12]),
        ):
            self.design(physio_model=model)
            out = self.root / model
            out.mkdir()
            src.touch()
            for z in range(3):
                (temp / f"epi{z:04d}.nii.gz").touch()
            with (
                patch.object(regress, "fsl") as fsl,
                patch.object(regress, "nii") as nii,
                patch.object(regress, "scaleBy10", side_effect=lambda path, inv: path),
                patch.object(regress.matched, "prepare_recorded_slice",
                             side_effect=lambda slc, table, folder, filt: (slc, table)),
            ):
                nii.load.return_value.shape = (4, 4, 3, 5)
                regress.fsl_RegrSliceWise(str(src), str(self.output), str(out), temporal=object())
                self.assertEqual(len(fsl.FilterRegressor.call_args_list), 3)
                for call in fsl.FilterRegressor.call_args_list:
                    self.assertEqual(call.kwargs["filter_columns"], expected)

    def test_no_recording_ignores_old_tables(self):
        self.design(physio_model="legacy")
        src = self.root / "test.nii.gz"
        src.write_bytes(b"untouched")
        out = regress.fsl_RegrSliceWise(
            str(src), str(self.output), str(self.root), use_physio=False
        )
        self.assertEqual(Path(out).read_bytes(), src.read_bytes())
