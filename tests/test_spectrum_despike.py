"""Spike removal on the picked spectra (no window, synthetic spectra).

    py -m unittest tests.test_spectrum_despike -v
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


class TestDespike(unittest.TestCase):
    def setUp(self):
        self.wl = np.arange(190.0, 802.0, 2.0)
        self.clean = 100 * np.exp(-(self.wl - 450) ** 2 / (2 * 30 ** 2))
        self.noisy = self.clean + np.random.default_rng(2).normal(0, 0.3, len(self.wl))
        self.spiky = self.noisy.copy()
        self.where = [int(np.argmin(abs(self.wl - w))) for w in (486, 656)]   # deuterium lines
        self.spiky[self.where[0]] += 8
        self.spiky[self.where[1]] += 5
        self.spiky[self.where[1] + 1] += 3                                    # a spike two points wide

    def test_spikes_found_and_replaced(self):
        y, flagged = H.despike(self.wl, self.spiky, 11, 8)
        self.assertTrue(flagged[self.where[0]] and flagged[self.where[1]])
        self.assertLessEqual(flagged.sum(), 5)
        self.assertLess(np.max(np.abs(y - self.clean)), 3.5)       # the second point of the wide spike may stay

    def test_spike_on_a_steep_flank(self):
        # 486 nm lies on the flank of the band at 450 nm: there LabSpectrumManager's filter missed it
        self.assertTrue(H.despike(self.wl, self.spiky, 11, 8)[1][self.where[0]])

    def test_band_and_noise_untouched(self):
        y, flagged = H.despike(self.wl, self.noisy, 11, 8)
        self.assertEqual(flagged.sum(), 0)
        np.testing.assert_array_equal(y, self.noisy)

    def test_lower_threshold_flags_more(self):
        n = [H.despike(self.wl, self.spiky, 11, t)[1].sum() for t in (12, 8, 5, 3)]
        self.assertEqual(n, sorted(n))

    def test_range_and_whole_interval(self):
        _, flagged = H.despike(self.wl, self.spiky, 11, 8, lo=600, hi=700)
        self.assertFalse(flagged[self.where[0]])
        self.assertTrue(flagged[self.where[1]])
        y, flagged = H.despike(self.wl, self.spiky, lo=650, hi=662, whole_range=True)
        self.assertEqual(list(self.wl[flagged]), [650.0, 652.0, 654.0, 656.0, 658.0, 660.0, 662.0])
        self.assertLess(np.max(np.abs(y - self.clean)[flagged]), 1.5)      # a straight line across

    def test_chain_and_csv_tag(self):
        app = H.__new__(H)
        k = {'wl': self.wl, 'y_raw': self.spiky}
        app._sp_process(k, dict(window=11, threshold=8.0, lo=None, hi=None, whole_range=False), (0.7, 'savgol', 2))
        self.assertEqual(k['smooth'], 'DS11/8 SG11/2')
        self.assertTrue(k['spikes'][self.where[0]])
        np.testing.assert_array_equal(k['y_raw'], self.spiky)              # raw data kept
        app._sp_process(k, dict(window=11, threshold=8.0, lo=480, hi=490, whole_range=True), (0.0, 'savgol', 2))
        self.assertEqual(k['smooth'], 'DS480-490nm')
        app._sp_process(k, None, (0.0, 'savgol', 2))
        self.assertEqual(k['smooth'], '')
        self.assertIsNone(k['spikes'])
        np.testing.assert_array_equal(k['y'], self.spiky)


class TestDeuteriumLines(unittest.TestCase):
    """The LTS baseline: +2 mAU at 482-486 nm, +8 mAU at 652-658 nm, a -1.4 mAU dip at 660-668 nm."""
    wl = np.arange(190.0, 802.0, 2.0)

    def setUp(self):
        self.base = 0.002 * (self.wl - 190)
        art = np.zeros_like(self.wl)
        for w, v in ((482, 0.9), (484, 2.1), (486, 1.2), (652, 3.7), (654, 8.5), (656, 4.9), (658, 4.2)):
            art[self.wl == w] = v
        art[(self.wl >= 660) & (self.wl <= 668)] = -1.4
        self.y = self.base + art

    def test_zones_replaced_dip_kept(self):
        y, flagged = H.correct_deuterium(self.wl, self.y)
        self.assertEqual(list(self.wl[flagged]), [480.0, 482.0, 484.0, 486.0, 488.0, 490.0,
                                                  650.0, 652.0, 654.0, 656.0, 658.0, 660.0])
        self.assertLess(np.max(np.abs(y - self.base)[self.wl < 650]), 1e-9)
        # 650-660: a straight line from 648 nm to 662 nm, already in the dip, so it ends a little low
        self.assertLess(np.max(np.abs(y - self.base)[(self.wl >= 650) & (self.wl <= 660)]), 1.4)
        np.testing.assert_array_equal(y[self.wl > 660], self.y[self.wl > 660])     # the rest of the dip is left

    def test_zone_at_the_end_of_the_range_is_left(self):
        wl = np.arange(200.0, 602.0, 2.0)        # A.10 range: 656 line outside, 486 inside
        _, flagged = H.correct_deuterium(wl, np.zeros_like(wl))
        self.assertEqual((flagged.sum(), wl[flagged].min(), wl[flagged].max()), (6, 480.0, 490.0))
        wl = np.arange(200.0, 656.0, 2.0)        # range ending inside the 650-660 zone: no extrapolation
        _, flagged = H.correct_deuterium(wl, np.zeros_like(wl))
        self.assertFalse(flagged[wl >= 650].any())

    def test_chain_tag_and_off(self):
        app = H.__new__(H)
        k = {'wl': self.wl, 'y_raw': self.y}
        app._sp_process(k, None, (0.0, 'savgol', 2), True)
        self.assertEqual(k['smooth'], 'D2')
        self.assertEqual(int(k['spikes'].sum()), 12)
        app._sp_process(k, dict(window=11, threshold=8.0, lo=600, hi=700, whole_range=False), (0.0, 'savgol', 2), True)
        self.assertTrue(k['smooth'].startswith('D2 DS11/8'))
        app._sp_process(k, None, (0.0, 'savgol', 2), False)
        self.assertIsNone(k['spikes'])
        np.testing.assert_array_equal(k['y'], self.y)


if __name__ == '__main__':
    unittest.main()
