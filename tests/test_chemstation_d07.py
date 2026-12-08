"""Tests for the files of the newer ChemStation (Rev. LTS 01.11): .ch version 130, .uv version 131,
the object-based LCDIAG.REG / ACQRES.REG registers and acq.txt.

Synthetic files (no real data, no Tk) and, if present, a real folder in 'example data'
(gitignored): the traces extracted from the spectra are compared with the recorded .ch signals.

    py -m unittest tests.test_chemstation_d07 -v
"""
import glob
import importlib.util
import os
import re
import struct
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "hplc", os.path.join(HERE, "..", "HPLCManager.pyw"))
hplc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hplc)

SAMPLES = [p for p in glob.glob(os.path.join(HERE, "..", "example data", "*.D"))
           if os.path.isfile(os.path.join(p, "acq.txt"))]
SCALE = 1000.0 / 2 ** 21


def put(b, o, text):
    b[o:o + 1 + 2 * len(text)] = bytes([len(text)]) + text.encode("utf-16-le")


def header(size, version, scale_offset):
    b = bytearray(size)
    b[0:4] = bytes([3]) + version
    put(b, 0x35A, "Test sample")
    put(b, 0xA0E, "TEST.M")
    b[scale_offset:scale_offset + 8] = struct.pack(">d", SCALE)
    return b


def deltas(values, order):
    out, prev = [], 0
    for v in values:
        d = v - prev
        if -0x7FFF <= d <= 0x7FFF:
            out.append(struct.pack(order + "h", d))
        else:
            out.append(struct.pack(order + "H", 0x8000) + struct.pack(order + "i", v))
        prev = v
    return out


def reg_array(unit, values):
    return (b"\xff" * 7 + struct.pack("<H", len(unit)) + unit.encode("utf-16-le")
            + b"\x07\x00\xff\xff" + struct.pack("<I", len(values)) + b"\x00"
            + np.asarray(values, "<f8").tobytes())


def reg_strings(*texts):
    return b"".join(struct.pack("<H", len(t) + 1) + t.encode("utf-16-le") for t in texts)


REG_HEAD = b"\x0232\x00\rREGISTER FILE\x00" + bytes(30) + b"CHPUserObject"


class TestSynthetic(unittest.TestCase):
    def setUp(self):
        self.app = hplc.HPLCManager.__new__(hplc.HPLCManager)
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def write(self, name, data):
        p = os.path.join(self.tmp.name, name)
        with open(p, "wb") as f:
            f.write(data)
        return p

    def test_ch_130(self):
        values = [0, 5, 100000, 100010, -3] * 8
        b = header(0x1800, b"130", 0x127C)
        put(b, 0x1075, "DAD1A, Sig=290,16  Ref=700,100")
        b[0x11A:0x122] = struct.pack(">ii", 275, 275 + 400 * (len(values) - 1))
        e = deltas(values, ">")
        for i in range(0, len(e), 25):
            b += bytes([0x10, len(e[i:i + 25])]) + b"".join(e[i:i + 25])
        t, y, info = self.app.read_ch(self.write("x.ch", b))
        np.testing.assert_allclose(y, np.array(values) * SCALE)
        self.assertAlmostEqual(t[0], 275 / 60000.0)
        self.assertEqual(info["Sample"], "Test sample")
        self.assertIn("Sig=290,16", info["Signal"])

    def test_uv_131(self):
        rows = [[1, 2, 3], [50000, 50001, -4]]
        b = header(0x1000, b"131", 0xC0D)
        for i, row in enumerate(rows):
            data = b"".join(deltas(row, "<"))
            b += struct.pack("<HHIHHH", 0x43, 22 + len(data), 275 + 400 * i, 3800, 3880, 40) + bytes(8) + data
        t, wl, S, info = self.app.read_uv(self.write("x.uv", b))
        np.testing.assert_allclose(S, np.array(rows) * SCALE)
        np.testing.assert_allclose(wl, [190, 192, 194])
        self.assertEqual(info["Method"], "TEST.M")
        self.assertEqual(self.app._uv_offset({"info": info}), 0.0)

    def test_lcdiag_objects(self):
        times = np.arange(200) * 0.001
        b = REG_HEAD + "PMP1, PMP1A, Pressure".encode("utf-16-le") + b"\x00\x00"
        b += reg_array("bar", times + 90) + bytes(40) + reg_array("min", times)
        b += "PMP1, PMP1B, Flow".encode("utf-16-le") + b"\x00\x00"
        b += reg_array("mL/min", times * 0 + 1) + bytes(40) + reg_array("min", times)
        s = self.app.read_diagnostics(self.write("lcdiag.reg", b))
        d = s["PMP1, PMP1A, Pressure"]
        self.assertEqual(d["unit"], "bar")
        np.testing.assert_allclose(d["y"], times + 90)
        np.testing.assert_allclose(d["t"], times)
        self.assertEqual(s["PMP1, PMP1B, Flow"]["unit"], "ml/min")      # same unit as the old files

    def test_acqres_objects(self):
        description = "Example C18 Column, 4.6 x 150mm, 5um"
        b = REG_HEAD + reg_strings("ColDescription", description, "ColLength",
                                   "serialNumber", "XX00000001", "FWrevision", "D.00.01", "buildNumber",
                                   "name", "DAD", "partNumber", "G0000A", "deviceType")
        r = self.app.read_acqres(self.write("ACQRES.REG", b))
        self.assertEqual(r["column"]["description"], description)
        self.assertEqual(r["modules"][0]["part"], "G0000A")

    def test_software_version(self):
        self.assertIsNone(self.app.read_software_version(self.tmp.name))
        self.write("ACQRES.REG", REG_HEAD + reg_strings("D.07.39 [0003]", "Rev. LTS 09.99 [1] Copyright"))
        self.assertEqual(self.app.read_software_version(self.tmp.name), "Rev. LTS 09.99 [1]")
        b = bytearray(0x400)
        b[0x160:0x174] = b"A.05.09 Rev. A.10.02"
        b[0x174:0x17b] = b" [1757]"
        self.write("dad1A.ch", b)                            # the signal file comes first
        self.assertEqual(self.app.read_software_version(self.tmp.name), "Rev. A.10.02 [1757]")

    def test_release_year(self):
        self.assertEqual(self.app._with_year("Rev. LTS 01.11 [265]"), "Rev. LTS 01.11 [265] (2022)")
        self.assertEqual(self.app._with_year("Rev. A.10.02 [1757]"), "Rev. A.10.02 [1757] (2003)")
        self.assertEqual(self.app._with_year("Rev. B.04.03 [16]"), "Rev. B.04.03 [16]")

    def test_acq_txt(self):
        text = ("Flow:                 1.000 mL/min\n"
                "      Channel               Name 1   Used\n\n----------\n"
                "         A                 Methanol    Yes\n         D                           No\n\n"
                "   Percent\n\nTimetable\n         Time    A   B    C   D   Flow\n          min    %   %\n"
                "----------\n Start. Cond. 95.0 5.0  0.0 0.0  1.000\n       12.00 80.0 5.0 15.0 0.0  1.000\n\n\n"
                "Injection Volume:                  10.00 µL\n"
                "Left Temperature Control      \nTemperature:        25.0 °C\n")
        info = self.app.read_acq_txt(self.write("acq.txt", text.replace("\n", "\r\n").encode("utf-16")))
        self.assertEqual(info["Flow"], "1.000 mL/min")
        self.assertEqual(info["Solvent A"], "Methanol")
        self.assertNotIn("Solvent D", info)
        self.assertEqual(info["Gradient 2"], "12.00 min: A 80.0, B 5.0, C 15.0, D 0.0 %")
        self.assertEqual(info["Inj Volume"], "10.00 µL")
        self.assertEqual(info["Column temperature set"], "25.0 °C")


@unittest.skipUnless(SAMPLES, "no real ChemStation LTS folder in 'example data'")
class TestRealFolder(unittest.TestCase):
    def test_extraction_matches_recorded_signals(self):
        app = hplc.HPLCManager.__new__(hplc.HPLCManager)
        folder = SAMPLES[0]
        files = {f.lower(): os.path.join(folder, f) for f in os.listdir(folder)}
        t, wl, S, info = app.read_uv(files["dad1.uv"])
        for name, path in files.items():
            if not name.endswith(".ch"):
                continue
            tc, y, ic = app.read_ch(path)
            lam, bw, ref, rb = map(float, re.search(r"Sig=([\d.]+),([\d.]+)\s+Ref=([\d.]+),([\d.]+)",
                                                    ic["Signal"]).groups())
            np.testing.assert_allclose(tc, t, atol=1e-6)
            e = app.extract_wavelength(wl, S, lam, bw, ref, rb, app._uv_offset({"info": info}))
            self.assertLess(np.sqrt(np.mean((e - y) ** 2)), 0.6, name)
        self.assertIn("PMP1, PMP1A, Pressure", app.read_diagnostics(files["lcdiag.reg"]))
        self.assertTrue(app.read_acqres(files["acqres.reg"])["column"]["description"])


if __name__ == "__main__":
    unittest.main()
