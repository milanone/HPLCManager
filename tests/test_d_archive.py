"""Compressing a ChemStation .D folder into one archive and restoring it exactly; synthetic folders, no window."""
import importlib.util
import os
import struct
import tempfile
import time
import unittest
import zipfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("hplc", os.path.join(HERE, "..", "HPLCManager.pyw"))
hplc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hplc)
H = hplc.HPLCManager


def make_uv(n_times=60, n_wl=201, jump_at=None, version=b'\x0231', start=0x200, tail=b'TAILTAILTAIL'):
    """A .uv file written the way the instrument does (independent of the program's encoder): header, then one
    record per spectrum: type 0x43, length, time in ms, start/end/step wavelength in 1/20 nm, 8 bytes, int16
    differences (0x8000 + int32 where a difference does not fit)."""
    rng = np.random.default_rng(7)
    out = bytearray(version + bytes(range(7)) * 60)
    out += bytes(start - len(out))
    base = (np.sin(np.linspace(0, 6, n_wl)) * 4000).astype(int)
    for i in range(n_times):
        v = base + np.cumsum(rng.integers(-6, 7, n_wl)) + i * 3
        if jump_at is not None and i == 5:
            v[jump_at:] += 50000           # a difference larger than int16: written as an absolute value
        data, prev = bytearray(), 0
        for x in v.tolist():
            if -32767 <= x - prev <= 32767:
                data += struct.pack('<h', x - prev)
            else:
                data += b'\x00\x80' + struct.pack('<i', x)
            prev = x
        out += struct.pack('<HHIHHH', 0x43, 22 + len(data), 240 + 400 * i, 4000, 12000, 40) + b'\x50\x04\x90\x01\x00\x00\x00\x00'[:8] + bytes(data)
    return bytes(out) + tail


def make_folder(parent, name='run1.D', uv=None):
    root = os.path.join(parent, name)
    os.makedirs(os.path.join(root, 'DA.M'))
    os.makedirs(os.path.join(root, 'EMPTY'))
    rng = np.random.default_rng(3)
    files = {'dad1.uv': uv if uv is not None else make_uv(),
             'LCDIAG.REG': rng.integers(0, 4, 20000, dtype=np.uint8).tobytes(),
             'lcdiag2.reg': np.tile(rng.integers(0, 250, 60000, dtype=np.uint8), 5).tobytes(),    # repeats beyond deflate's 32 KB window
             'dad1A.ch': bytes(range(256)) * 20,
             'Report00.CSV': 'sample,"x"\r\n'.encode('latin-1'),
             os.path.join('DA.M', 'DAMETHOD.REG'): b'method' * 100}
    for rel, data in files.items():
        with open(os.path.join(root, rel), 'wb') as f:
            f.write(data)
    return root, files


class TestUvStream(unittest.TestCase):
    def test_exact_round_trip_and_smaller(self):
        b = make_uv()
        z = H.uv_to_stream(b)
        self.assertIsNotNone(z)
        self.assertEqual(H.stream_to_uv(z), b)
        self.assertLess(len(z), len(b))

    def test_absolute_values_and_version_131(self):
        for kw in ({'jump_at': 40}, {'version': b'\x03131', 'start': 0x1000}):
            b = make_uv(**kw)
            z = H.uv_to_stream(b)
            self.assertIsNotNone(z, kw)
            self.assertEqual(H.stream_to_uv(z), b, kw)

    def test_unknown_files_are_not_converted(self):
        self.assertIsNone(H.uv_to_stream(b'not a uv file' * 50))
        self.assertIsNone(H.uv_to_stream(b'\x0231' + bytes(0x300)))        # right version, no records

    def test_record_that_cannot_be_reproduced_is_refused(self):
        b = bytearray(make_uv())
        i = 0x200 + 22 + 10                       # a value byte pair inside the first record: -32768 is the escape
        b[i:i + 2] = b'\x00\x80'
        b[i + 2:i + 6] = struct.pack('<i', 5)    # an absolute value that the encoder would not have used here
        self.assertIsNone(H.uv_to_stream(bytes(b)))


class TestArchive(unittest.TestCase):
    def test_compress_then_restore_is_identical(self):
        with tempfile.TemporaryDirectory() as d:
            root, files = make_folder(d)
            old = time.mktime((2024, 7, 23, 10, 30, 0, 0, 0, -1))
            os.utime(os.path.join(root, 'dad1A.ch'), (old, old))
            zip_path = os.path.join(d, 'run1.D.zip')
            report = H.compress_d_folder(root, zip_path)
            self.assertTrue(report['verified'], report['differences'])
            self.assertEqual(report['uv_compact'], ['run1.D/dad1.uv'])
            self.assertEqual(report['xz'], ['run1.D/lcdiag2.reg'])
            with zipfile.ZipFile(zip_path) as z:     # only methods every zip reader opens
                self.assertTrue({i.compress_type for i in z.infolist()} <= {zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED})
            self.assertLess(report['packed'], report['raw'] / 2)
            out = os.path.join(d, 'elsewhere')
            os.makedirs(out)
            target = H.restore_d_folder(zip_path, out)
            self.assertEqual(os.path.basename(target), 'run1.D')
            self.assertEqual(H.compare_folders(root, target), [])
            self.assertTrue(os.path.isdir(os.path.join(target, 'EMPTY')))
            for rel, data in files.items():
                with open(os.path.join(target, rel), 'rb') as f:
                    self.assertEqual(f.read(), data)
            self.assertAlmostEqual(os.path.getmtime(os.path.join(target, 'dad1A.ch')), old, delta=3)

    def test_unreproducible_spectra_file_is_stored_plainly(self):
        with tempfile.TemporaryDirectory() as d:
            root, _ = make_folder(d, uv=b'\x0231' + os.urandom(3000))
            report = H.compress_d_folder(root, os.path.join(d, 'a.zip'))
            self.assertTrue(report['verified'])
            self.assertEqual(report['uv_plain'], ['run1.D/dad1.uv'])

    def test_file_named_like_an_archive_entry_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            root, _ = make_folder(d)
            with open(os.path.join(root, 'x.hplcxz'), 'wb') as f:
                f.write(b'1')
            with self.assertRaises(ValueError):
                H.compress_d_folder(root, os.path.join(d, 'a.zip'))

    def test_restore_does_not_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            root, _ = make_folder(d)
            zip_path = os.path.join(d, 'a.zip')
            H.compress_d_folder(root, zip_path)
            with self.assertRaises(FileExistsError):
                H.restore_d_folder(zip_path, d)

    def test_archive_with_unsafe_path_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            zip_path = os.path.join(d, 'bad.zip')
            with zipfile.ZipFile(zip_path, 'w') as z:
                z.writestr('x.D/../evil.txt', b'no')
            dest = os.path.join(d, 'dest')
            os.makedirs(dest)
            with self.assertRaises(ValueError):
                H.restore_d_folder(zip_path, dest)
            self.assertFalse(os.path.exists(os.path.join(d, 'evil.txt')))
            self.assertEqual(os.listdir(dest), [])

    def test_difference_is_reported(self):
        with tempfile.TemporaryDirectory() as d:
            a, _ = make_folder(os.path.join(d), 'a.D')
            b, _ = make_folder(os.path.join(d), 'b.D')
            with open(os.path.join(b, 'dad1A.ch'), 'ab') as f:
                f.write(b'x')
            os.remove(os.path.join(b, 'Report00.CSV'))
            self.assertEqual(H.compare_folders(a, b), ['Report00.CSV', 'dad1A.ch'])


if __name__ == '__main__':
    unittest.main()
