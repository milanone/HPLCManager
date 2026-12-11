"""Deconvolution of overlapping chromatographic peaks (no window, synthetic traces).

    py -m unittest tests.test_deconvolution -v
"""
import importlib.util
import os
import unittest

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "hplc", os.path.join(HERE, "..", "HPLCManager.pyw"))
hplc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hplc)
H = hplc.HPLCManager


def trace(components, shape='emg', tau=0.06, noise=0.03, slope=0.5, seed=3):
    """Time axis as the DAD (0.4 s), components (area mAU*min, centre, sigma) on a sloping baseline."""
    t = np.arange(15.0, 18.0, 0.4 / 60)
    y = 1.0 + slope * (t - 15.0) + np.random.default_rng(seed).normal(0, noise, len(t))
    for a, mu, s in components:
        y += H.peak_component(t, {'shape': shape, 'area': a, 'mu': mu, 'sigma': s, 'tau': tau})
    return t, y


CLUSTER = [(2.0, 16.26, 0.035), (1.9, 16.47, 0.075), (0.6, 16.67, 0.033)]     # like the 475 nm group


@unittest.skipUnless(hplc.HAS_SCIPY, "scipy not installed")
class TestDeconvolve(unittest.TestCase):
    def test_areas_of_an_emg_group(self):
        t, y = trace(CLUSTER)
        r = H.deconvolve(t, y, 16.0, 17.4)
        self.assertEqual(r['maxima'], 3)
        self.assertEqual(len(r['peaks']), 3)
        for p, (a, mu, s) in zip(r['peaks'], CLUSTER):
            self.assertAlmostEqual(p['area'] / (a * 60), 1.0, delta=0.03)
        self.assertAlmostEqual(r['tau'], 0.06, delta=0.006)
        self.assertGreater(r['r2'], 0.999)

    def test_the_group_area_is_all_above_the_baseline(self):
        t, y = trace(CLUSTER)
        r = H.deconvolve(t, y, 16.0, 17.4)
        total = sum(a for a, _, _ in CLUSTER) * 60
        self.assertAlmostEqual(sum(p['area'] for p in r['peaks']) / total, 1.0, delta=0.01)

    def test_a_shoulder_is_found_when_asked(self):
        comps = CLUSTER + [(0.3, 16.80, 0.035)]          # shoulder on the tail of the third peak
        t, y = trace(comps)
        r = H.deconvolve(t, y, 16.0, 17.4, n_peaks=4)
        self.assertEqual(len(r['peaks']), 4)
        # the apex of an EMG lies after its centre mu: compare with the apex of the true component
        fine = np.linspace(16.5, 17.2, 7001)
        apex = fine[np.argmax(H.peak_component(fine, {'shape': 'emg', 'area': 0.3, 'mu': 16.80,
                                                      'sigma': 0.035, 'tau': 0.06}))]
        self.assertAlmostEqual(r['peaks'][3]['rt'], apex, delta=0.01)
        self.assertAlmostEqual(r['peaks'][3]['area'] / (0.3 * 60), 1.0, delta=0.15)

    def test_gaussian_shape(self):
        comps = [(1.0, 16.3, 0.04), (0.8, 16.45, 0.04)]
        t, y = trace(comps, shape='gauss')
        r = H.deconvolve(t, y, 16.0, 16.8, shape='gauss')
        self.assertIsNone(r['tau'])
        for p, (a, mu, s) in zip(r['peaks'], comps):
            self.assertAlmostEqual(p['area'] / (a * 60), 1.0, delta=0.03)
            self.assertAlmostEqual(p['rt'], mu, delta=0.005)

    def test_errors_in_words(self):
        t, y = trace(CLUSTER)
        with self.assertRaises(ValueError):
            H.deconvolve(t, y, 16.0, 16.05)                 # too few points
        with self.assertRaises(ValueError):
            H.deconvolve(t, y, 15.0, 15.5)                  # baseline only, no peak
        with self.assertRaises(ValueError):
            H.deconvolve(t, y, 16.0, 17.4, n_peaks=13)


class Var:
    def __init__(self, value=''):
        self.value = value

    def get(self):
        return self.value

    def set(self, value):
        self.value = value


def peak(rt, area):
    """A peak as Detect & integrate stores it."""
    return {'rt': rt, 'area': area, 'height': 1.0, 'start': rt - 0.1, 'end': rt + 0.1, 'y_start': 0.0,
            'y_end': 0.0, 'y_apex': 1.0, 'n': 0, 'pct': 0.0}


@unittest.skipUnless(hplc.HAS_SCIPY, "scipy not installed")
class TestPanel(unittest.TestCase):
    def test_components_replace_the_peaks_of_the_interval_only(self):
        t, y = trace(CLUSTER)
        app = H.__new__(H)
        app.chromatograms = {'B': {'df': pd.DataFrame({'mAU': y}, index=pd.Index(t)), 'info': {},
                                   'peaks': [peak(15.5, 10.0), peak(16.26, 50.0)], 'cs_peaks': []}}
        app._single_selection = lambda title: 'B'
        app._pk_fill = lambda n: None
        app._redraw = lambda: None
        app.lbl_deconv = type('L', (), {'config': lambda self, **k: None})()
        app.var_dc_t0, app.var_dc_t1, app.var_dc_n = Var('16.0'), Var('17.4'), Var('')
        app.var_dc_shape = Var(H.DECONV_SHAPES[0][0])
        app._pk_deconvolve()
        peaks = app.chromatograms['B']['peaks']
        self.assertEqual([p['n'] for p in peaks], [1, 2, 3, 4])
        self.assertEqual(peaks[0]['rt'], 15.5)                     # outside: kept
        self.assertTrue(all('fit' in p for p in peaks[1:]))
        self.assertAlmostEqual(sum(p['pct'] for p in peaks), 100.0)
        self.assertEqual(app.peaks_table()['Type'].tolist()[1:], ['Deconvolved EMG'] * 3)


if __name__ == '__main__':
    unittest.main()
