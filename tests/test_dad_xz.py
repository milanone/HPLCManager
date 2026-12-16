"""Reading of the compact DAD matrix format (.dad.xz); no window."""
import importlib.util
import io
import lzma
import os
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("hplc", os.path.join(HERE, "..", "HPLCManager.pyw"))
hplc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hplc)
H = hplc.HPLCManager


def write_dad_xz(path, t, wl, S):
    q = np.round(S * 1000).astype(np.int32)
    buf = io.BytesIO()
    np.savez(buf, time_min=t, wavelength_nm=wl, delta_time_uAU=np.diff(q, axis=0, prepend=0).astype(np.int32))
    with lzma.open(path, 'wb') as f:
        f.write(buf.getvalue())


class TestDadXz(unittest.TestCase):
    def test_round_trip_within_a_micro_unit(self):
        rng = np.random.default_rng(1)
        t, wl = np.linspace(0, 10, 50), np.arange(200.0, 400.0, 2.0)
        S = np.cumsum(rng.normal(0, 3, (50, 100)), axis=0)
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'run.dad.xz')
            write_dad_xz(path, t, wl, S)
            t2, wl2, S2, info = H.read_dad_xz(path)
        np.testing.assert_array_equal(t2, t)
        np.testing.assert_array_equal(wl2, wl)
        self.assertLess(np.abs(S2 - S).max(), 0.0006)
        self.assertEqual(S2.shape, S.shape)
        self.assertIn('Type', info)


if __name__ == '__main__':
    unittest.main()
