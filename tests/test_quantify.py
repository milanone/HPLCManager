"""Concentration from the peak area (Beer-Lambert). No window, no real data.

    py -m unittest tests.test_quantify -v
"""
import importlib.util
import os
import struct
import tempfile
import unittest

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "hplc", os.path.join(HERE, "..", "HPLCManager.pyw"))
hplc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hplc)


class TestQuantify(unittest.TestCase):
    def setUp(self):
        self.app = hplc.HPLCManager.__new__(hplc.HPLCManager)

    def test_known_values(self):
        r = self.app.quantify(1000.0, 1.0, 140000.0, 10.0, 10.0, 568.9)
        self.assertAlmostEqual(r['moles'] / 1.190476e-10, 1.0, places=5)
        self.assertAlmostEqual(r['conc_uM'], 11.90476, places=4)
        self.assertAlmostEqual(r['mass_ng'], 67.7262, places=3)

    def test_cell_path_and_no_molar_mass(self):
        long_cell = self.app.quantify(1000.0, 1.0, 140000.0, 60.0, 10.0)
        short_cell = self.app.quantify(1000.0, 1.0, 140000.0, 10.0, 10.0)
        self.assertAlmostEqual(short_cell['moles'] / long_cell['moles'], 6.0)
        self.assertIsNone(long_cell['mass_ng'])

    def test_simulated_peak_gives_back_the_injected_amount(self):
        # concentration profile in the cell of a known amount -> absorbance -> area -> amount
        amount, flow, eps, sigma = 2e-10, 0.8, 50000.0, 0.1            # mol, mL/min, L/mol/cm, min
        t = np.linspace(4, 6, 4001)
        conc = amount / (flow / 1000.0) * np.exp(-(t - 5) ** 2 / 2 / sigma ** 2) / (sigma * np.sqrt(2 * np.pi))
        area = float(np.trapezoid(conc * eps * 1000.0, t)) * 60.0
        self.assertAlmostEqual(self.app.quantify(area, flow, eps, 10.0, 20.0)['moles'] / amount, 1.0, places=5)

    def test_invalid(self):
        for args in ((1, 0, 1000, 10, 10), (1, 1, -5, 10, 10), (1, 1, 1000, 10, 10, 0)):
            with self.assertRaises(ValueError):
                self.app.quantify(*args)

    def test_leading_number(self):
        info = {'Start Flow': '1 ml/min', 'Inj Volume': '10.00 µL'}
        self.assertEqual(self.app._leading_number(info, 'Flow', 'Start Flow'), '1')
        self.assertEqual(self.app._leading_number(info, 'Inj Volume'), '10')
        self.assertEqual(self.app._leading_number(info, 'Cell path length'), '')

    def test_cell_path(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertIsNone(self.app.read_cell_path(d))
            with open(os.path.join(d, 'LCDIAG.REG'), 'wb') as f:
                f.write(bytes(20) + 'CellPathlength'.encode('utf-16-le') + b'\xff\xff' + bytes(4)
                        + struct.pack('<d', 10.0))
            self.assertEqual(self.app.read_cell_path(d), 10.0)

    def test_peaks_table(self):
        df = pd.DataFrame({'mAU': [0.0, 1.0]}, index=[0.0, 1.0])
        peak = {'n': 1, 'rt': 0.5, 'height': 1.0, 'area': 1000.0, 'pct': 100.0, 'start': 0.0, 'end': 1.0}
        self.app.chromatograms = {'A': {'df': df, 'info': {}, 'peaks': [peak], 'cs_peaks': [], 'hidden': False}}
        self.assertNotIn('Amount (mol)', self.app.peaks_table().columns)
        peak['quant'] = dict(self.app.quantify(1000.0, 1.0, 140000.0, 10.0, 10.0), epsilon=140000.0,
                             path_mm=10.0, flow=1.0, injection=10.0, molar_mass=None)
        t = self.app.peaks_table()
        self.assertAlmostEqual(t.loc[0, 'Concentration (uM)'], 11.90476, places=4)
        self.assertEqual(t.loc[0, 'Cell path (mm)'], 10.0)


class TestSignalDescription(unittest.TestCase):
    """The wavelength line of the Peaks panel."""

    def test_chemstation_signals(self):
        d = hplc.HPLCManager.signal_description
        self.assertEqual(d({'Signal': 'DAD1B, Sig=475,16  Ref=700,100'}),
                         '475 nm (bandwidth 16 nm), reference 700 nm (bandwidth 100 nm)')
        self.assertEqual(d({'Signal': 'DAD E, Sig=520,4 Ref=off'}), '520 nm (bandwidth 4 nm), no reference')

    def test_extracted_and_unknown(self):
        d = hplc.HPLCManager.signal_description
        self.assertEqual(d({}, {'ds': 'x', 'l': 474, 'b': 4, 'ref': None, 'rb': 100}),
                         '474 nm (bandwidth 4 nm), no reference')
        self.assertEqual(d({'Signal': 'Extracted Sig=474,4 ref 600,50'}),
                         '474 nm (bandwidth 4 nm), reference 600 nm (bandwidth 50 nm)')
        self.assertEqual(d({'Signal': 'Extracted Sig=474,4 no ref'}), '474 nm (bandwidth 4 nm), no reference')
        self.assertEqual(d({'Source': 'trace.csv'}), '-')


if __name__ == '__main__':
    unittest.main()
