"""Automatic deconvolution of unresolved groups after peak detection; no window."""
import importlib.util
import os
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("hplc", os.path.join(HERE, "..", "HPLCManager.pyw"))
hplc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hplc)
H = hplc.HPLCManager

T = np.arange(0, 60, 0.00667)       # the step of the real traces (2.5 Hz is 0.0067 min)


def gauss(t0, h, s):
    return h * np.exp(-0.5 * ((T - t0) / s) ** 2)


def noisy(y, seed=3, sigma=0.05):
    return y + np.random.default_rng(seed).normal(0, sigma, len(y))


class TestAutoDeconvolution(unittest.TestCase):
    def test_doublet_is_deconvolved_and_isolated_peak_is_not(self):
        y = noisy(gauss(20.0, 100, 0.05) + gauss(20.16, 60, 0.05) + gauss(40.0, 80, 0.05))
        peaks = H.integrate_peaks(T, y, 5)
        self.assertEqual(len(peaks), 3)
        groups = H.unresolved_groups(T, y, peaks)
        self.assertEqual([len(g) for g in groups], [2])
        out, notes = H.deconvolve_groups(T, y, peaks)
        self.assertEqual(len(notes), 1)
        self.assertTrue(notes[0]['accepted'])
        self.assertEqual(len(out), 3)
        fits = [p for p in out if 'fit' in p]
        self.assertEqual(len(fits), 2)
        # areas (mAU*s) of the two components of the group: height x sigma x sqrt(2 pi) x 60
        areas = sorted(p['area'] for p in fits)
        for got, h in zip(areas, (60, 100)):
            self.assertAlmostEqual(got / (h * 0.05 * np.sqrt(2 * np.pi) * 60), 1.0, delta=0.08)
        self.assertNotIn('fit', [p for p in out if abs(p['rt'] - 40.0) < 0.3][0])

    def test_hidden_shoulder_is_found(self):
        """Two maxima are detected but there are three peaks: the one without a maximum is added."""
        y = noisy(gauss(19.90, 35, 0.05) + gauss(20.04, 100, 0.05) + gauss(20.24, 60, 0.05) + gauss(40.0, 80, 0.05))
        peaks = H.integrate_peaks(T, y, 5)
        self.assertEqual(len(peaks), 3)                 # the shoulder has no maximum of its own
        out, notes = H.deconvolve_groups(T, y, peaks)
        self.assertTrue(notes[0]['accepted'])
        self.assertEqual((notes[0]['peaks'], notes[0]['n']), (2, 3))
        fits = sorted((p for p in out if 'fit' in p), key=lambda p: p['rt'])
        for p, (rt, h) in zip(fits, ((19.90, 35), (20.04, 100), (20.24, 60))):
            self.assertAlmostEqual(p['rt'], rt, delta=0.01)
            self.assertAlmostEqual(p['area'] / (h * 0.05 * np.sqrt(2 * np.pi) * 60), 1.0, delta=0.05)
        self.assertIn('hidden peak', H.auto_deconv_report(notes)[1])

    def test_no_peak_is_invented_when_the_fit_does_not_need_it(self):
        y = noisy(gauss(20.0, 100, 0.05) + gauss(20.16, 60, 0.05))
        out, notes = H.deconvolve_groups(T, y, H.integrate_peaks(T, y, 5))
        self.assertEqual((notes[0]['peaks'], notes[0]['n']), (2, 2))

    def test_resolved_peaks_are_left_alone(self):
        y = noisy(gauss(20.0, 100, 0.05) + gauss(21.5, 60, 0.05))
        peaks = H.integrate_peaks(T, y, 5)
        self.assertEqual(H.unresolved_groups(T, y, peaks), [])
        out, notes = H.deconvolve_groups(T, y, peaks)
        self.assertEqual(notes, [])
        self.assertEqual(len(out), 2)

    def test_poor_fit_keeps_the_integration(self):
        y = noisy(gauss(20.0, 100, 0.05) + gauss(20.16, 60, 0.05))
        peaks = H.integrate_peaks(T, y, 5)
        out, notes = H.deconvolve_groups(T, y, peaks, min_r2=1.1)      # nothing can reach this
        self.assertFalse(notes[0]['accepted'])
        self.assertEqual(len(out), len(peaks))
        self.assertTrue(all('fit' not in p for p in out))
        self.assertIn('not deconvolved', H.auto_deconv_report(notes)[0])

    def test_report_without_groups(self):
        self.assertEqual(H.auto_deconv_report([]), ["Overlapping peaks: none found."])


if __name__ == '__main__':
    unittest.main()
