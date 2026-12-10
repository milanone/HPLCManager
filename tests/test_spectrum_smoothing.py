"""Smoothing of the picked spectra (no window, synthetic spectra).

    py -m unittest tests.test_spectrum_smoothing -v
"""
import importlib.util
import os
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "hplc", os.path.join(HERE, "..", "HPLCManager.pyw"))
hplc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hplc)
H = hplc.HPLCManager


class TestSmoothing(unittest.TestCase):
    def setUp(self):
        wl = np.arange(190.0, 802.0, 2.0)                         # 306 points, as the LTS sample
        self.clean = 100 * np.exp(-(wl - 450) ** 2 / (2 * 30 ** 2))
        self.noisy = self.clean + np.random.default_rng(1).normal(0, 2, len(wl))

    def test_window_from_the_slider(self):
        self.assertEqual(H.smoothing_window(306, 0.0), 1)          # none
        self.assertEqual(H.smoothing_window(306, 1.0, 'movavg'), 31)   # about 10% of the points, odd
        self.assertEqual(H.smoothing_window(306, 0.5, 'movavg'), 5)
        self.assertEqual(H.smoothing_window(306, 0.3, 'savgol', 4), 7)  # at least poly + 2, odd

    def test_noise_goes_down_and_the_band_stays(self):
        for method in ('savgol', 'movavg'):
            for amount in (0.7, 0.85, 1.0):
                y, tag = H.smooth_spectrum(self.noisy, amount, method)
                self.assertEqual(len(y), len(self.noisy))
                self.assertTrue(tag)
                rough = lambda v: np.std(np.diff(v, 2))               # point-to-point noise
                self.assertLess(rough(y), rough(self.noisy) / 4, (method, amount))
                if method == 'savgol':                                  # Savitzky-Golay keeps the band height
                    self.assertAlmostEqual(y.max(), self.clean.max(), delta=2)
        # strong moving average widens and lowers a band (as expected): Savitzky-Golay much less
        peak = {m: H.smooth_spectrum(self.noisy, 1.0, m)[0].max() for m in ('savgol', 'movavg')}
        self.assertLess(peak['movavg'], peak['savgol'])

    def test_savgol_keeps_a_polynomial(self):
        x = np.linspace(-1, 1, 101)
        for poly in (2, 3, 4):
            y = 1 + x - 2 * x ** 2 + (x ** 3 if poly >= 3 else 0) + (x ** 4 if poly >= 4 else 0)
            np.testing.assert_allclose(H.savgol(y, 11, poly)[5:-5], y[5:-5], atol=1e-9)
        if hplc.HAS_SCIPY:                                         # same filter as scipy's away from the edges
            y = self.noisy
            np.testing.assert_allclose(H.savgol(y, 11, 3)[5:-5], hplc.savgol_filter(y, 11, 3)[5:-5], atol=1e-9)

    def test_off_short_and_raw_untouched(self):
        y, tag = H.smooth_spectrum(self.noisy, 0.0)
        np.testing.assert_array_equal(y, self.noisy)
        self.assertEqual(tag, '')
        y, _ = H.smooth_spectrum(np.array([1.0, 5.0]), 1.0)
        np.testing.assert_array_equal(y, [1.0, 5.0])
        raw = self.noisy.copy()
        H.smooth_spectrum(raw, 0.8)
        np.testing.assert_array_equal(raw, self.noisy)

    def test_csv_header_says_the_smoothing(self):
        app = H.__new__(H)
        wl = np.array([300.0, 302.0, 304.0])
        app._chosen_spectra = [{'dataset': 'D', 't': 17.2, 'wl': wl, 'y': wl, 'smooth': 'SG11/2'},
                               {'dataset': 'D', 't': 3.8, 'wl': wl, 'y': wl, 'smooth': ''}]
        self.assertEqual(list(app.spectra_table().columns), ['D t=17.200 min SG11/2', 'D t=3.800 min'])


if __name__ == '__main__':
    unittest.main()
