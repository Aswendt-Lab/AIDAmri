"""Small synthetic Allen scan for testing the standalone preset interface."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import nibabel as nib
import numpy as np

import Run_Mouse_Regression as regression


class MousePresets(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.relative = Path("sub-test/ses-test/func")
        func = self.root / "input" / self.relative
        motion = func / "rs-fMRI_mcf/epi_mcf.mat"
        motion.mkdir(parents=True)
        (func / "regr").mkdir()
        rng = np.random.default_rng(42)
        np.savetxt(motion / "slice0000.nii.gz.par", rng.normal(size=(105, 6)))
        labels = np.array([329, 2329, 2031, 776, 784, 0, 0, 0], dtype=np.int16)
        for suffix, values in [
            ("mask", np.ones_like(labels)),
            ("AnnoSplit_parental", labels),
            ("AnnoSplit", np.where(labels == 0, 81, 0).astype(np.int16)),
        ]:
            image = nib.Nifti1Image(values.reshape(4, 2, 1), np.eye(4))
            nib.save(image, func / f"epiBet_{suffix}.nii.gz")
        self.base = rng.normal(size=(4, 2, 1, 100)).astype(np.float32)
        for suffix in ("SFRGR", "RGRthres"):
            image = nib.Nifti1Image(self.base, np.eye(4))
            image.header.set_xyzt_units("mm", "sec")
            image.header.set_zooms((1, 1, 1, 1.42))
            nib.save(image, func / f"regr/epi_mcf_{suffix}.nii.gz")

    def process(self, name, *options):
        dest = self.root / name
        argv = ["runner", str(self.root / "input"), str(dest), *options]
        with patch("sys.argv", argv):
            self.assertEqual(regression.main(), 0)
        output = dest / self.relative
        qc = json.loads((output / "regression_qc.json").read_text())
        data = nib.load(next(output.glob("*bold.nii.gz"))).get_fdata()
        return qc, data

    def test_fixed_models(self):
        qc, default = self.process("default")
        self.assertEqual(qc["preset"], "joint1-bp-75")
        results = {}
        for name in regression.PRESETS:
            qc, results[name] = self.process(name, "--preset", name)
            joint, motion, percent = name.split("-")
            self.assertEqual(qc["preset"], name)
            self.assertEqual(qc["aCompCor_components"], int(joint[-1]))
            self.assertEqual(qc["motion_filter"], motion)
            self.assertEqual(qc["subtraction_fraction"], int(percent) / 100)
            self.assertFalse(qc["separate_tissues"])
        np.testing.assert_array_equal(default, results["joint1-bp-75"])
        full = results["joint1-bp-100"]
        np.testing.assert_allclose(
            default, self.base + 0.75 * (full - self.base), atol=1e-6
        )
        self.assertFalse(np.allclose(default, results["joint1-hp-75"]))

    def test_overrides_and_legacy_mode(self):
        qc, data = self.process("zero", "--subtraction-fraction", "0")
        self.assertEqual(qc["preset"], "custom")
        np.testing.assert_allclose(data, self.base, atol=1e-6)
        qc, _ = self.process("split", "--separate-tissues")
        self.assertTrue(qc["separate_tissues"])
        self.assertEqual(qc["motion_filter"], "hp")
        self.assertEqual(qc["aCompCor_components"], 2)
        self.assertEqual(qc["subtraction_fraction"], 0.5)
