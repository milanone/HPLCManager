"""Detector signal panel: wavelength, bandwidth and reference taken from the selected trace (no window).

    py -m unittest tests.test_panel_from_trace -v
"""
import importlib.util
import os
import unittest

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

    def set(self, value):
        self.value = value


class TestSelectedTrace(unittest.TestCase):
    def test_signal_parameters(self):
        p = H.signal_parameters({'Signal': 'DAD1A, Sig=290,16  Ref=700,100'})
        self.assertEqual(p, {'l': 290.0, 'b': 16.0, 'ref': 700.0, 'rb': 100.0})
        p = H.signal_parameters({'Signal': 'DAD E, Sig=520,4 Ref=off'})
        self.assertEqual((p['l'], p['ref']), (520.0, None))
        p = H.signal_parameters({'Signal': 'Extracted Sig=280,4 ref 360,100'})
        self.assertEqual((p['l'], p['ref'], p['rb']), (280.0, 360.0, 100.0))
        self.assertIsNone(H.signal_parameters({'Signal': ''}))

    def app_with(self, info, estr=None):
        app = H.__new__(H)
        app.spectra = {'run': {}}
        app.chromatograms = {'tr': {'info': info, 'estr': estr}}
        app._selected = lambda: ['tr']
        app.var_sp_set = Var('run')
        app.var_sp_l, app.var_sp_b = Var('254'), Var('4')
        app.var_sp_rl, app.var_sp_rb = Var('592'), Var('20')
        app.var_sp_use_ref = Var(False)
        return app

    def test_recorded_channel_fills_the_fields(self):
        app = self.app_with({'Signal': 'DAD1B, Sig=475,16  Ref=700,100'})
        app._sp_load_selected()
        self.assertEqual((app.var_sp_l.get(), app.var_sp_b.get(), app.var_sp_use_ref.get(),
                          app.var_sp_rl.get(), app.var_sp_rb.get()), ('475', '16', True, '700', '100'))

    def test_channel_without_reference_unticks_it(self):
        app = self.app_with({'Signal': 'DAD E, Sig=520,4 Ref=off'})
        app.var_sp_use_ref.set(True)
        app._sp_load_selected()
        self.assertEqual((app.var_sp_l.get(), app.var_sp_use_ref.get(), app.var_sp_rl.get()),
                         ('520', False, '592'))

    def test_extracted_trace_uses_its_parameters(self):
        app = self.app_with({'Signal': 'Extracted Sig=300,8 no ref'},
                            {'ds': 'run', 'l': 300.0, 'b': 8.0, 'ref': 600.0, 'rb': 20.0})
        app._sp_load_selected()
        self.assertEqual((app.var_sp_l.get(), app.var_sp_use_ref.get(), app.var_sp_rl.get()),
                         ('300', True, '600'))


if __name__ == '__main__':
    unittest.main()
