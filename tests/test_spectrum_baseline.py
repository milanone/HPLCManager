"""Local baseline of the picked spectra and matching over the visible range (no window, synthetic data).

    py -m unittest tests.test_spectrum_baseline -v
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


class Var:
    def __init__(self, value=''):
        self.value = value

    def get(self):
        return self.value


T = np.linspace(0, 10, 1501)
PEAK = 50 * np.exp(-0.5 * ((T - 5) / 0.1) ** 2)


class TestBases(unittest.TestCase):
    def setUp(self):
        self.y = PEAK + 2 + 0.3 * T

    def test_minima_around_the_peak_from_its_flank(self):
        for at in (4.85, 5.0, 5.15):
            t0, t1 = H.local_bases(T, self.y, at)
            self.assertTrue(4.3 < t0 < 4.8 and 5.3 < t1 < 6.0, (at, t0, t1))

    def test_table_peak_wins(self):
        peaks = [{'start': 4.6, 'end': 5.5}]
        self.assertEqual(H.local_bases(T, self.y, 5.0, peaks), (4.6, 5.5))


class TestSubtraction(unittest.TestCase):
    """A band on a background that drifts in time: the correction leaves the band alone."""

    def setUp(self):
        self.wl = np.arange(300.0, 602.0, 2.0)
        self.band = np.exp(-0.5 * ((self.wl - 450) / 20) ** 2)
        background = np.outer(1 + 0.3 * T, self.wl / 100)
        self.d = {'t': T, 'wl': self.wl, 'S': np.outer(PEAK, self.band) + background}
        self.app = H.__new__(H)
        self.app.spectra = {'run': self.d}
        self.app.var_sp_bl_on = Var(True)
        self.app.var_sp_bl_0, self.app.var_sp_bl_1 = Var(''), Var('')
        i = int(np.argmin(np.abs(T - 5)))
        self.k = {'dataset': 'run', 't': 5.0, 'wl': self.wl[10:], 'y_raw': self.d['S'][i][10:],
                  'auto_bases': (4.0, 6.0)}
        self.app._chosen_spectra = [self.k]

    def process(self):
        problem, _ = self.app._sp_set_baselines()
        self.app._sp_process(self.k, None, (0.0, 'savgol', 2))
        return problem

    def test_automatic_times(self):
        self.assertIsNone(self.process())
        np.testing.assert_allclose(self.k['y'], 50 * self.band[10:], atol=0.05)
        self.assertEqual(self.k['smooth'], 'BL4.00-6.00min')

    def test_one_typed_time_is_that_spectrum(self):
        self.app.var_sp_bl_0 = Var('2,0')
        self.process()
        self.assertEqual(self.k['base_times'], (2.0, 2.0))

    def test_off_and_invalid(self):
        self.app.var_sp_bl_0 = Var('x')
        self.assertIn('numbers', self.process())
        np.testing.assert_allclose(self.k['y'], self.k['y_raw'])
        self.app.var_sp_bl_on = Var(False)
        self.process()
        self.assertIsNone(self.k['base'])


class TestView(unittest.TestCase):
    def test_restricted_to_the_view(self):
        wl = np.arange(200.0, 701.0, 2.0)
        w, y = H.in_view(wl, wl * 2, (349.0, 601.0))
        self.assertEqual((w[0], w[-1], y[0]), (350.0, 600.0, 700.0))
        self.assertIs(H.in_view(wl, wl, None)[0], wl)


if __name__ == '__main__':
    unittest.main()
