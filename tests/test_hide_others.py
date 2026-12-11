"""'Hide others' and 'Show all' in the trace list (no window).

    py -m unittest tests.test_hide_others -v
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


class TestHideOthers(unittest.TestCase):
    def setUp(self):
        self.app = H.__new__(H)
        self.app.chromatograms = {n: {'hidden': n == 'B'} for n in 'ABCD'}
        self.app.refresh_view = lambda: None
        self.selection = []
        self.app._selected = lambda: list(self.selection)

    def hidden(self):
        return [n for n, c in self.app.chromatograms.items() if c['hidden']]

    def test_only_the_selected_stay(self):
        self.selection = ['C']
        self.app.hide_others()
        self.assertEqual(self.hidden(), ['A', 'B', 'D'])

    def test_a_hidden_selected_trace_is_shown(self):
        self.selection = ['B', 'D']
        self.app.hide_others()
        self.assertEqual(self.hidden(), ['A', 'C'])

    def test_nothing_selected_changes_nothing(self):
        self.app.hide_others()
        self.assertEqual(self.hidden(), ['B'])

    def test_show_all(self):
        self.selection = ['C']
        self.app.hide_others()
        self.app.show_all()
        self.assertEqual(self.hidden(), [])


if __name__ == '__main__':
    unittest.main()
