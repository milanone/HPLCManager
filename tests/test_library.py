"""Spectral library: reading standard files and matching a spectrum (no window, synthetic files).

    py -m unittest tests.test_library -v
"""
import importlib.util
import os
import shutil
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "hplc", os.path.join(HERE, "..", "HPLCManager.pyw"))
hplc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hplc)
H = hplc.HPLCManager


def band(wl, centre, width=25.0, vib=0.0):
    """A carotenoid-like band: one Gaussian, with an optional second (vibronic) one 28 nm above."""
    y = np.exp(-0.5 * ((wl - centre) / width) ** 2)
    return y + vib * np.exp(-0.5 * ((wl - centre - 28) / (0.7 * width)) ** 2)


class TestReadStandards(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.dir)

    def write(self, name, text):
        path = os.path.join(self.dir, name)
        with open(path, 'w', encoding='utf-8') as f:
            f.write(text)
        return path

    def test_photochemcad_text(self):
        wl = np.arange(300.0, 700.5, 0.5)
        rows = '\n'.join('%.2f\t%.5f' % (w, v) for w, v in zip(wl, band(wl, 470)))
        path = self.write('CAR003_x.txt', 'Wavelength (nm)\tAstaxanthin (MeOH)\n' + rows + '\n')
        (name, w, y), = H.read_standard_file(path)
        self.assertEqual(name, 'Astaxanthin (MeOH)')
        self.assertEqual((w[0], w[-1], len(w)), (300.0, 700.0, 801))
        self.assertAlmostEqual(float(w[np.argmax(y)]), 470.0)

    def test_exported_csv_with_two_spectra_and_descending_rows(self):
        wl = np.arange(600.0, 349.0, -2.0)
        rows = '\n'.join('%g;%g;%g' % (w, a, b) for w, a, b in zip(wl, band(wl, 450), band(wl, 480)))
        path = self.write('std.csv', 'Wavelength (nm);run t=16.260 min;run t=16.470 min\n' + rows)
        out = H.read_standard_file(path)
        self.assertEqual([n for n, _, _ in out], ['run t=16.260 min', 'run t=16.470 min'])
        self.assertTrue(np.all(np.diff(out[0][1]) > 0))
        self.assertAlmostEqual(float(out[1][1][np.argmax(out[1][2])]), 480.0)

    def test_no_header_takes_the_file_name(self):
        path = self.write('lutein.txt', '400 0.1\n402 0.2\n404 0.3\n')
        (name, w, y), = H.read_standard_file(path)
        self.assertEqual(name, 'lutein')

    def test_folder_skips_what_is_not_a_table(self):
        self.write('a.txt', 'Wavelength (nm)\tA\n400\t1\n402\t2\n')
        self.write('notes.txt', 'just some words\nand more\n')
        self.write('image.png', 'x')
        standards, skipped = H.load_library(self.dir)
        self.assertEqual([s['name'] for s in standards], ['A'])
        self.assertEqual(skipped, ['notes.txt'])

    def test_subfolders_give_the_class_and_77K_is_left_out(self):
        for sub in ('carotenoids', os.path.join('carotenoids', '77 K'), 'tocopherols', 'phenolic acids'):
            os.makedirs(os.path.join(self.dir, sub))
        self.write(os.path.join('carotenoids', 'lut.txt'), 'Wavelength (nm)\tLutein\n400\t1\n402\t2\n')
        self.write(os.path.join('carotenoids', '77 K', 'lut77.txt'), 'Wavelength (nm)\tLutein 77K\n400\t1\n402\t2\n')
        self.write(os.path.join('tocopherols', 'toc.txt'), 'Wavelength (nm)\talpha-Tocopherol\n290\t1\n292\t2\n')
        self.write('own.txt', 'Wavelength (nm)\tOwn\n400\t1\n402\t2\n')
        standards, skipped = H.load_library(self.dir)
        self.assertEqual([(s['name'], s['class']) for s in standards],
                         [('alpha-Tocopherol', 'tocopherols'), ('Lutein', 'carotenoids'), ('Own', '')])
        self.assertEqual(standards[1]['file'], os.path.join('carotenoids', 'lut.txt'))
        self.assertEqual(skipped, [])
        self.assertEqual(H.library_classes(standards), {'': 1, 'carotenoids': 1, 'tocopherols': 1})
        wl = np.arange(400.0, 450.0)
        std = dict(standards[1], wl=wl, y=band(wl, 425))
        m = H.match_spectrum(wl, band(wl, 425), [std], max_shift=0)
        self.assertEqual(m[0]['class'], 'carotenoids')


class TestMatch(unittest.TestCase):
    wl = np.arange(350.0, 602.0, 2.0)

    def setUp(self):
        fine = np.arange(300.0, 700.5, 0.5)
        self.library = [{'name': n, 'wl': fine, 'y': band(fine, c, vib=v)}
                        for n, c, v in (('Lutein', 445, 0.6), ('Canthaxanthin', 476, 0.0), ('Astaxanthin', 472, 0.15))]

    def test_same_shape_scores_1000_whatever_the_scale_and_offset(self):
        y = 12.0 * band(self.wl, 476) + 3.0
        best = H.match_spectrum(self.wl, y, self.library, max_shift=0)[0]
        self.assertEqual(best['name'], 'Canthaxanthin')
        self.assertGreater(best['match'], 99.99)
        self.assertAlmostEqual(best['scale'], 12.0, places=3)
        self.assertAlmostEqual(best['offset'], 3.0, places=3)

    def test_solvent_shift_is_found(self):
        y = band(self.wl, 449, vib=0.6)              # lutein moved by +4 nm
        res = H.match_spectrum(self.wl, y, self.library, max_shift=5)
        self.assertEqual((res[0]['name'], res[0]['shift']), ('Lutein', 4.0))
        self.assertLess(H.match_spectrum(self.wl, y, self.library, max_shift=0)[0]['match'], res[0]['match'])

    def test_noise_and_ranking(self):
        rng = np.random.default_rng(1)
        y = 8.0 * band(self.wl, 472, vib=0.15) + rng.normal(0, 0.05, len(self.wl))
        res = H.match_spectrum(self.wl, y, self.library, max_shift=2)
        self.assertEqual(res[0]['name'], 'Astaxanthin')
        self.assertEqual(len(res), 3)
        self.assertTrue(all(a['match'] >= b['match'] for a, b in zip(res, res[1:])))

    def test_flat_stretches_outside_the_band_do_not_inflate_the_match(self):
        wl = np.arange(200.0, 901.0, 1.0)
        std = [{'name': 'B', 'wl': wl, 'y': band(wl, 470)}]
        y = band(wl, 450)                                # a band 20 nm away, both flat elsewhere
        keep = H.LIB_BAND_FRACTION
        try:
            H.LIB_BAND_FRACTION = 0.0                    # every point counts: the old behaviour
            old = H.match_spectrum(wl, y, std, max_shift=0)[0]['match']
        finally:
            H.LIB_BAND_FRACTION = keep
        new = H.match_spectrum(wl, y, std, max_shift=0)[0]['match']
        self.assertGreater(old, 60)                      # 69 over the whole range
        self.assertLess(new, 45)                         # 38 over the bands only

    def test_too_little_overlap_is_left_out(self):
        short = [{'name': 'UV only', 'wl': np.arange(250.0, 380.0), 'y': np.linspace(0, 1, 130)}]
        self.assertEqual(H.match_spectrum(self.wl, band(self.wl, 470), short), [])


class Var:
    def __init__(self, value=''):
        self.value = value

    def get(self):
        return self.value


class TestPeaks(unittest.TestCase):
    """Identification of the peaks of a trace from the DAD cube: apex spectrum minus the background."""

    def setUp(self):
        import pandas as pd
        wl = np.arange(200.0, 602.0, 2.0)
        t = np.arange(0.0, 10.0, 0.4 / 60)
        prof = lambda c: np.exp(-0.5 * ((t - c) / 0.05) ** 2)
        bkg = 0.5 + 0.02 * (wl - 200) / 400             # a sloping solvent background, constant in time
        S = (np.outer(np.ones_like(t), bkg) + 20 * np.outer(prof(4.0), band(wl, 476))
             + 10 * np.outer(prof(6.0), band(wl, 445, vib=0.6)) + 0.3 * np.outer(prof(8.0), band(wl, 450)))
        fine = np.arange(300.0, 700.5, 0.5)
        self.app = H.__new__(H)
        self.app.spectra = {'run': {'t': t, 'wl': wl, 'S': S}}
        self.app._library = [{'name': n, 'wl': fine, 'y': band(fine, c, vib=v)}
                             for n, c, v in (('Lutein', 445, 0.6), ('Canthaxanthin', 476, 0.0))]
        self.app.var_lib_shift = Var('5')
        self.app.var_sp_w0, self.app.var_sp_w1 = Var('350'), Var('600')
        self.app._sp_d2_on = lambda: True
        peaks = [{'rt': c, 'start': c - 0.3, 'end': c + 0.3, 'n': i, 'height': 1.0, 'area': 1.0, 'pct': 33.3}
                 for i, c in enumerate((4.0, 6.0, 8.0), 1)]
        self.app.chromatograms = {'run DAD1B': {
            'df': pd.DataFrame({'mAU': np.zeros_like(t)}, index=pd.Index(t)), 'peaks': peaks, 'cs_peaks': [],
            'info': {'Source': os.path.join('data', 'run.D', 'DAD1B.ch')}}}

    def test_each_peak_gets_its_standard(self):
        ds, (lo, hi) = self.app.identify_peaks('run DAD1B')
        self.assertEqual((ds, lo, hi), ('run', 350.0, 600.0))
        p = self.app.chromatograms['run DAD1B']['peaks']
        self.assertEqual(p[0]['library'][0]['name'], 'Canthaxanthin')
        self.assertEqual(p[1]['library'][0]['name'], 'Lutein')
        self.assertGreater(p[1]['library'][0]['match'], 99.0)
        self.assertIsNone(p[2]['library'])                       # 0.3 mAU: too weak
        self.assertEqual(H._ident_cell(p[2]), '-')

    def test_background_is_removed(self):
        d = self.app.spectra['run']
        wl, y = H.peak_spectrum(d, 4.0, 3.7, 4.3)
        # the apex is the mean of three spectra (0.4 s apart), a little below the top of the peak
        np.testing.assert_allclose(y, 20 * band(wl, 476), rtol=0.01, atol=1e-6)

    def test_csv_columns(self):
        self.app.identify_peaks('run DAD1B')
        df = self.app.peaks_table()
        self.assertEqual(df['Library'].tolist(), ['Canthaxanthin', 'Lutein', 'too weak'])
        self.assertEqual(df['Library choice'].tolist()[:2], ['best', 'best'])

    def test_choice_by_hand_is_kept_when_identified_again(self):
        self.app.identify_peaks('run DAD1B')
        p = self.app.chromatograms['run DAD1B']['peaks'][0]
        self.assertEqual([m['name'] for m in p['library']], ['Canthaxanthin', 'Lutein'])   # both, ranked
        p['library_choice'] = 'Lutein'
        self.assertEqual(H.lib_assigned(p)['name'], 'Lutein')
        self.assertEqual(H._ident_cell(p), 'Lutein')
        self.app.identify_peaks('run DAD1B')
        self.assertEqual(H.lib_assigned(p)['name'], 'Lutein')
        row = self.app.peaks_table().iloc[0]
        self.assertEqual((row['Library'], row['Library choice']), ('Lutein', 'manual'))
        self.assertTrue(row['Library candidates'].startswith('Canthaxanthin 100.0; Lutein'))
        p['library_choice'] = 'Not a candidate any more'          # e.g. another library: back to the best
        self.assertEqual(H.lib_assigned(p)['name'], 'Canthaxanthin')

    def test_top_n_candidates(self):
        fine = np.arange(300.0, 700.5, 0.5)
        self.app._library = [{'name': 'S%02d' % c, 'wl': fine, 'y': band(fine, 430 + 3 * c)} for c in range(15)]
        self.app.identify_peaks('run DAD1B')
        lib = self.app.chromatograms['run DAD1B']['peaks'][0]['library']
        self.assertEqual(len(lib), H.LIB_TOP_N)
        self.assertTrue(all(a['match'] >= b['match'] for a, b in zip(lib, lib[1:])))
        self.assertTrue(all(0 <= m['match'] <= 100 for m in lib))

    def test_no_spectra_in_words(self):
        self.app.chromatograms['run DAD1B']['info']['Source'] = 'trace.csv'
        with self.assertRaisesRegex(ValueError, "no DAD spectra"):
            self.app.identify_peaks('run DAD1B')


if __name__ == '__main__':
    unittest.main()


class _FakeLabel:
    def __init__(self):
        self.text = None

    def winfo_exists(self):
        return True

    def config(self, text):
        self.text = text


class TestLibraryInfoLabels(unittest.TestCase):
    def test_both_labels_show_the_same_library(self):
        app = H.__new__(H)
        app._library_folder = os.path.join('x', 'spectral library')
        app._library = [{'class': 'carotenoids'}] * 3 + [{'class': 'phenolic acids'}]
        app._lib_info, app._pk_lib_info = _FakeLabel(), _FakeLabel()
        app._lib_show_info()
        self.assertIn('4 standards in spectral library', app._lib_info.text)
        self.assertIn('carotenoids: 3', app._lib_info.text)
        self.assertEqual(app._pk_lib_info.text, 'Current library: spectral library (4 standards)')

    def test_no_library(self):
        app = H.__new__(H)
        app._library_folder = None
        app._pk_lib_info = _FakeLabel()
        app._lib_show_info()
        self.assertEqual(app._pk_lib_info.text, 'Current library: none')
