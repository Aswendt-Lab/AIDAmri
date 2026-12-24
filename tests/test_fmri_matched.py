"""Numerical tests for both activity-stage regression paths, without FSL."""

import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import nibabel as nib
import numpy as np
from scipy.signal import butter, sosfiltfilt

BIN = Path(__file__).resolve().parents[1] / "bin"
with patch.object(sys, "path", [str(BIN), str(BIN / "3.3_fMRIActivity"), *sys.path]):
    import matched_regression as mr
    import fsl_mean_ts


class MatchedTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.rng = np.random.default_rng(42)
        self.x = self.rng.normal(size=(100, 8))
        self.img = self.root / "epi.nii.gz"
        self.save(self.img, self.x.T.reshape(4, 2, 1, 100))

    def save(self, path, values):
        nib.save(nib.Nifti1Image(values.astype(np.float32), np.eye(4)), path)

    def test_nyquist_and_edges(self):
        for mode, tr, n in (
            ("bp200", 2.5, 100),
            ("bp100", 5, 100),
            ("bp100", 1.42, 40),
        ):
            with self.assertRaises(ValueError):
                mr.TemporalFilter(mode, tr, n)

    def test_recorded_waveforms_and_image_share_operator(self):
        t = np.linspace(-1, 1, 100)
        table = self.root / "design.txt"
        output = self.root / "matched"
        output.mkdir()
        for mode in ("highpass", "bp100", "bp200"):
            temporal = mr.TemporalFilter(mode, 1.42, 100)
            for width in (8, 13):
                x = np.column_stack(
                    (
                        self.x[:, :5],
                        self.rng.normal(size=(100, width - 8)),
                        t,
                        t**2,
                        t**3,
                    )
                )
                np.savetxt(table, x, fmt="%.6f")
                dest, design = mr.prepare_recorded_slice(
                    self.img, table, output, temporal
                )
                actual = nib.load(dest).get_fdata().reshape(-1, 100).T
                np.testing.assert_allclose(actual.mean(0), self.x.mean(0), atol=1e-6)
                np.testing.assert_allclose(
                    (actual - actual.mean(0))[:, :5],
                    np.loadtxt(design)[:, :5],
                    atol=2e-6,
                )
                np.testing.assert_allclose(
                    np.loadtxt(design)[:, -2:], temporal(x[:, -2:]), atol=1e-10
                )
                self.assertEqual(np.loadtxt(design).shape, (100, width - 1))

    def test_allen_fraction_and_filter_order(self):
        motion = self.root / "rs-fMRI_mcf/epi_mcf.mat"
        motion.mkdir(parents=True)
        par = self.rng.normal(size=(105, 6))
        np.savetxt(motion / "slice0000.nii.gz.par", par)
        labels = np.array([329, 2329, 2031, 776, 784, 0, 0, 0])
        for name, mask in (
            ("mask", np.ones(8)),
            ("AnnoSplit_parental", labels),
            ("AnnoSplit", np.where(labels == 0, 81, 0)),
        ):
            self.save(self.root / f"epiBet_{name}.nii.gz", mask.reshape(4, 2, 1))
        temporal = mr.TemporalFilter("bp200", 1.42, 100)
        out = self.root / "out.nii.gz"
        mr.finish_bold(
            self.img, out, temporal, tissue=self.img, func=self.root, stem="epi"
        )
        design = np.loadtxt(self.root / "nuisance_regressors.tsv", skiprows=1)
        np.testing.assert_allclose(design[:, 1:], temporal(par[5:, 2:5]), atol=1e-12)
        tissue = temporal(self.x[:, 3:])
        pc = np.linalg.svd(tissue / tissue.std(0), full_matrices=False)[0][:, 0]
        self.assertAlmostEqual(abs(pc @ design[:, 0]), 1.0, places=6)
        y = sosfiltfilt(
            butter(4, 0.2, fs=1 / 1.42, output="sos"), self.x, axis=0, padlen=15
        )
        y -= y.mean(0)
        expected = (
            y
            - 0.75 * design @ np.linalg.lstsq(design, y, rcond=None)[0]
            + self.x.mean(0)
        )
        np.testing.assert_allclose(
            nib.load(out).get_fdata().reshape(-1, 100).T, expected, atol=1e-6
        )

    def test_connectivity_excludes_edges(self):
        mask = self.root / "roi.nii.gz"
        self.save(mask, np.eye(8).reshape(4, 2, 1, 8))
        labels = self.root / "annoVolume.nii.txt"
        labels.write_text("test\n" * 8)
        with patch.object(
            fsl_mean_ts.correlate_matrix, "calculate_p_corr_matrix"
        ) as score:
            fsl_mean_ts.start_fsl_mean_ts(
                str(self.img), str(mask), str(labels), "tc.", trim_each=21
            )
        np.testing.assert_allclose(score.call_args.args[0], self.x[21:-21], atol=1e-6)
