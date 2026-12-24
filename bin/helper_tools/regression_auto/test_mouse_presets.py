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

    def test_final_bold_lowpass(self):
        from scipy.signal import butter, filtfilt

        # Include a varying voxel outside the BET mask in the atlas-wide output.
        path = self.root / "input" / self.relative / "epiBet_mask.nii.gz"
        mask = np.ones(self.base.shape[:3], dtype=np.int16)
        mask[-1, -1] = 0
        nib.save(nib.Nifti1Image(mask, np.eye(4)), path)
        original, default = self.process("default")
        qc, filtered = self.process("filtered", "--bold-lowpass-hz", "0.20")
        self.assertNotIn("bold_lowpass_hz", original)
        self.assertEqual(qc["bold_lowpass_hz"], 0.2)
        self.assertEqual(qc["preset"], "joint1-bp-75")
        for key in ("baseline_correlations", "median_in_sample_voxel_variance_removed"):
            self.assertEqual(qc[key], original[key])
        design = self.relative / "nuisance_regressors.tsv"
        self.assertEqual(
            (self.root / "default" / design).read_bytes(),
            (self.root / "filtered" / design).read_bytes(),
        )
        b, a = butter(4, 0.20, fs=1 / float(np.float32(1.42)))
        expected = filtfilt(b, a, default, axis=-1, padlen=15)
        expected += (default - expected).mean(axis=-1, keepdims=True)
        np.testing.assert_allclose(filtered, expected, atol=1e-6)
        np.testing.assert_allclose(filtered.mean(-1), default.mean(-1), atol=1e-7)
        seeds = filtered.reshape(-1, 100)[:3, 21:-21]
        self.assertAlmostEqual(
            qc["denoised_correlations"]["S1_L__S1_R"], np.corrcoef(seeds)[0, 1]
        )

    def test_lowpass_rejects_nyquist_even_with_hp_motion(self):
        func = self.root / "input" / self.relative
        image = nib.Nifti1Image(self.base, np.eye(4))
        image.header.set_xyzt_units("mm", "sec")
        image.header.set_zooms((1, 1, 1, 2.5))
        nib.save(image, func / "regr/epi_mcf_SFRGR.nii.gz")
        with self.assertRaisesRegex(ValueError, "Nyquist"):
            regression.run_scan(
                func, self.root / "bad", preset="joint1-hp-75", bold_lowpass_hz=0.2
            )

    def test_refuse_second_regression_or_filtered_baseline(self):
        func = self.root / "input" / self.relative
        marker = func / "regr" / "processing.json"
        for model, mode in (("nuisance", "highpass"), ("physio", "highpass"), ("none", "bp200")):
            marker.write_text(json.dumps({"regression": model, "temporal_filter": mode}))
            with self.assertRaisesRegex(ValueError, "unregressed"):
                regression.run_scan(func, self.root / "bad")
        marker.write_text(json.dumps({"regression": "none", "temporal_filter": "highpass"}))
        self.process("allowed")
