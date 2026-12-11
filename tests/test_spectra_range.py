"""Wavelength range of the picked spectra (no window, synthetic spectra).

    py -m unittest tests.test_spectra_range -v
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


class Var:
    def __init__(self, value=''):
        self.value = value

    def get(self):
        return self.value


class TestRange(unittest.TestCase):
    def setUp(self):
        self.app = hplc.HPLCManager.__new__(hplc.HPLCManager)
        self.d = {'wl': np.arange(190.0, 802.0, 2.0)}

    def slice(self, lo, hi):
        self.app.var_sp_w0, self.app.var_sp_w1 = Var(lo), Var(hi)
        return self.d['wl'][self.app._sp_wl_slice(self.d)]

    def test_empty_means_everything(self):
        np.testing.assert_array_equal(self.slice('', ''), self.d['wl'])

    def test_both_limits_are_included(self):
        wl = self.slice('300', '500')
        self.assertEqual((wl[0], wl[-1], len(wl)), (300.0, 500.0, 101))

    def test_one_side_only(self):
        self.assertEqual(self.slice('', '250')[-1], 250.0)
        self.assertEqual(self.slice('700', '')[0], 700.0)

    def test_comma_decimal_and_swapped_limits(self):
        wl = self.slice('500,5', '300')
        self.assertEqual((wl[0], wl[-1]), (300.0, 500.0))

    def test_not_a_number(self):
        with self.assertRaisesRegex(ValueError, "numeric"):
            self.slice('abc', '500')

    def test_range_outside_the_data(self):
        with self.assertRaisesRegex(ValueError, "fewer than two"):
            self.slice('900', '1000')
        with self.assertRaises(ValueError):
            self.slice('301', '301.5')


class TestRecut(unittest.TestCase):
    """A new range cuts the spectra already picked again, from their full DAD spectrum."""

    def setUp(self):
        wl = np.arange(190.0, 802.0, 2.0)
        S = np.vstack([wl * 0 + 1.0, wl / 100.0])           # two instants
        self.app = hplc.HPLCManager.__new__(hplc.HPLCManager)
        self.app.spectra = {'run': {'wl': wl, 'S': S}}
        self.app._spec_win = None
        self.app._chosen_spectra = [{'dataset': 'run', 'i': 1, 'wl': wl[:10], 'y_raw': S[1][:10]}]
        self.called = []
        self.app._sp_apply_smoothing = lambda: self.called.append(True)

    def test_recut_from_the_full_spectrum(self):
        self.app.var_sp_w0, self.app.var_sp_w1 = Var('400'), Var('500')
        self.app._sp_apply_range()
        k = self.app._chosen_spectra[0]
        self.assertEqual((k['wl'][0], k['wl'][-1], len(k['wl'])), (400.0, 500.0, 51))
        np.testing.assert_allclose(k['y_raw'], k['wl'] / 100.0)
        self.assertEqual(self.called, [True])

    def test_invalid_text_leaves_the_spectra(self):
        self.app.var_sp_w0, self.app.var_sp_w1 = Var('4'), Var('5')        # half typed: no points
        self.app._sp_apply_range()
        self.assertEqual(len(self.app._chosen_spectra[0]['wl']), 10)
        self.assertEqual(self.called, [])


if __name__ == '__main__':
    unittest.main()
