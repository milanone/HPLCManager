"""HPLCManager: viewer and analysis tool for HPLC chromatograms (Agilent ChemStation)."""
import csv
import gzip
import io
import lzma
import os
import pickle
import re
import shutil
import struct
import sys
import tempfile
import time
import tkinter as tk
import traceback
import zipfile
import zlib
from tkinter import ttk, filedialog, messagebox

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('TkAgg')
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

try:
    from scipy.signal import find_peaks, savgol_filter
    HAS_SCIPY = True
except Exception:
    HAS_SCIPY = False

try:
    from tkinterdnd2 import DND_FILES, TkinterDnD
    HAS_DND = True
except Exception:
    HAS_DND = False


# ---- PlotStyleKit bootstrap: the same text in every program (PlotStyleKit/README.md, 'Using it from a program') ----
import json
import os

PSK_MIN_API = 2
PSK_CONFIG = os.path.join(os.path.expanduser('~'), '.plotstylekit.json')


def _psk_config():
    try:
        with open(PSK_CONFIG, encoding='utf-8') as f:
            return json.load(f)
    except Exception:
        return {}


def _psk_save(**changes):
    cfg = _psk_config()
    cfg.update(changes)
    try:
        with open(PSK_CONFIG, 'w', encoding='utf-8') as f:
            json.dump(cfg, f)
    except OSError:
        pass


def _psk_try(folder, min_api):
    """(module, problem): problem is None when plotstylekit.py in `folder` loads and is recent enough."""
    import importlib.util as ilu
    path = os.path.join(folder, 'plotstylekit.py')
    if not os.path.isfile(path):
        return None, f"plotstylekit.py is not in {folder}"
    try:
        spec = ilu.spec_from_file_location('plotstylekit', path)
        mod = ilu.module_from_spec(spec)
        spec.loader.exec_module(mod)
    except Exception as e:
        return None, f"plotstylekit.py in {folder} cannot be loaded: {e}"
    if getattr(mod, 'API', 0) < min_api:
        return None, (f"PlotStyleKit in {folder} is too old for this program (API {getattr(mod, 'API', '?')}, "
                      f"it needs {min_api}): update it")
    return mod, None


def _load_plotstylekit(min_api=PSK_MIN_API):
    """(module, problem): the first usable PlotStyleKit, or None and a sentence saying what was wrong."""
    here = os.path.dirname(os.path.abspath(__file__))
    folders = [here, os.environ.get('PLOTSTYLEKIT'), _psk_config().get('path'), os.path.join(here, '..', 'PlotStyleKit'),
               os.path.expanduser(os.path.join('~', 'progetti', 'PlotStyleKit'))]
    problem = "PlotStyleKit was not found (next to the program, PLOTSTYLEKIT, a folder you chose, ../PlotStyleKit)"
    for folder in filter(None, folders):
        if os.path.isfile(os.path.join(folder, 'plotstylekit.py')):
            mod, why = _psk_try(folder, min_api)
            if mod is not None:
                return mod, None
            problem = why
    return None, problem


def _ask_plotstylekit_folder(parent, problem, min_api=PSK_MIN_API):
    """The warning that asks for the folder of PlotStyleKit. Returns the module, or None if the user cancels
    (remembered: the program is not asked again) or closes the folder dialog (asked again next time)."""
    from tkinter import filedialog, messagebox
    while True:
        if not messagebox.askokcancel(
                "PlotStyleKit", problem + ".\n\nOK: choose the folder that contains plotstylekit.py.\n"
                "Cancel: use the program without it (plain matplotlib look, no Edit Figure). You will not be asked "
                "again; File > PlotStyleKit... lets you change your mind.", parent=parent):
            _psk_save(declined=True)
            return None
        folder = filedialog.askdirectory(parent=parent, title="Folder of PlotStyleKit (contains plotstylekit.py)")
        if not folder:
            return None
        mod, why = _psk_try(folder, min_api)
        if mod is not None:
            _psk_save(path=folder, declined=False)
            return mod
        problem = why


psk, PSK_PROBLEM = _load_plotstylekit()
if psk is not None:
    try:
        psk.setup()
    except Exception as e:
        psk, PSK_PROBLEM = None, f"PlotStyleKit failed to start: {e}"
# ---- end of the PlotStyleKit bootstrap ----


class HPLCManager:
    """Manager for HPLC chromatograms.

    Data model: self.chromatograms = {name: {'df': DataFrame indexed by time (min) with
    a single 'mAU' column, 'info': {...}, 'peaks': [...], 'cs_peaks': [...], 'hidden': bool}},
    modeled on LabSpectrumManager. 'peaks' are the peaks computed here, 'cs_peaks'
    those written by ChemStation in the REPORTnn.CSV of the same .D folder (if present).
    """

    # Scale factor of the ChemStation .ch files: decoded value / 2000 = mAU
    # (inferred by comparison with Report.TXT, not read from the header).
    CH_SCALE = 2000.0
    # Like the .ch files, the .uv values are in 1/2000 mAU (verified by extracting 280/295/320/350 nm
    # from the .uv and comparing with dad1A..D.ch). Band extraction uses the wavelength axis
    # shifted by UV_OFFSET_NM: an empirical value (the deviation from the .ch files is minimal
    # between 0 and 1 nm, ~0.45), not read from the header.
    UV_SCALE = 2000.0
    UV_OFFSET_NM = 0.45
    # Emission lines of the DAD deuterium lamp (D-beta, D-alpha). The detector does not cancel them
    # exactly, so DAD spectra show small artefacts there (seen at 482-486 and 652-658 nm in the LTS
    # sample): they are marked in the spectra window.
    DEUTERIUM_LINES_NM = (486.0, 656.1)
    # Intervals replaced by "Correct deuterium lines" (on by default) in the picked spectra. In the LTS
    # sample's baseline the 486 line is ~2 mAU at 482-486 nm and the 656 line ~8 mAU at 652-658 nm,
    # followed by a -1.4 mAU dip at 660-668 nm that is left alone (Francesco chose 650-660, 2026-12-10):
    # a wider interval would flatten real bands there, such as the chlorophyll maximum near 660-665 nm.
    # The A.10 sample (G1315B) shows nothing at 486 nm.
    DEUTERIUM_ZONES_NM = ((480.0, 490.0), (650.0, 660.0))
    # Version 131 files: no shift. The best value found by comparing with the .ch signals of one run
    # changes from signal to signal (-0.55 to +0.6 nm) around zero, so there is no ground for one.

    def __init__(self, root):
        self.root = root
        self.root.title("HPLC Manager")
        self.root.geometry("1500x800")
        if psk is None and not _psk_config().get('declined'):
            self.root.after(400, lambda: self._offer_plotstylekit(PSK_PROBLEM))
        self.chromatograms = {}
        self._dirty = False
        self._temp_dirs = []         # folders unpacked from compressed .D archives, deleted at exit
        self._cursor_artists = []
        self._tool_frame = None
        self.var_cs_peaks = tk.BooleanVar(value=True)
        self.spectra = {}          # {.D folder name: {'t', 'wl', 'S', 'info'}} from the .uv files
        self._spec_win = None
        self.instrument = {}        # {.D folder name: {'signals': {title: {t, y, unit}}, 'modules': [...], 'column': {...}}}
        self._instr_win = None
        self.var_click_spec = tk.BooleanVar(value=True)
        self._marker_artists = []   # matplotlib artists of the markers on the chromatogram (to remove them without redrawing)
        self._sp_color_n = 0          # counter that assigns a stable color to each picked spectrum
        self._sp_multi_last = []     # values of the last 'Several wavelengths' dialog (reopened unchanged)
        self._chosen_spectra = []      # spectra picked with click/Show: {'dataset','t','wl','y','color','visible','line'}
        self.current_dir = os.getcwd()
        self._reset_view = True       # next redraw: automatic axes (new data) instead of keeping the zoom
        self.var_include_ch = tk.BooleanVar(value=True)    # also load the recorded channels (.ch)
        self._sp_live = {}         # {dataset name: name of the 'live' extracted trace}

        self._build_menu()

        self.paned = tk.PanedWindow(root, orient=tk.HORIZONTAL, sashrelief=tk.RAISED, sashwidth=7,
                                    sashcursor='sb_h_double_arrow')
        self.paned.pack(fill=tk.BOTH, expand=True)

        # --- left panel: data table ---
        self.f_left = tk.Frame(self.paned, width=400)
        tk.Label(self.f_left, text="Data Table", font=('Segoe UI', 10, 'bold')).pack(anchor='w', padx=4)
        self.table = ttk.Treeview(self.f_left, show='headings', selectmode='extended')
        sy = ttk.Scrollbar(self.f_left, orient='vertical', command=self.table.yview)
        sx = ttk.Scrollbar(self.f_left, orient='horizontal', command=self.table.xview)
        self.table.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
        sy.pack(side=tk.RIGHT, fill=tk.Y)
        sx.pack(side=tk.BOTTOM, fill=tk.X)
        self.table.pack(fill=tk.BOTH, expand=True)
        self.table.bind('<Control-c>', self._copy_data_table)
        self.table.bind('<Control-a>', self._select_all_table)
        self.paned.add(self.f_left, width=400, minsize=200, stretch='never')

        # --- central panel: plot ---
        self.f_plot = tk.Frame(self.paned, width=700)
        self.fig = Figure()
        self.ax = self.fig.add_subplot(111)
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.f_plot)
        self.toolbar = NavigationToolbar2Tk(self.canvas, self.f_plot)
        self.toolbar.update()
        self.toolbar.pack(side=tk.TOP, fill=tk.X)
        self.plot_widget = self.canvas.get_tk_widget()
        self.plot_widget.pack(fill=tk.BOTH, expand=True)
        self.canvas.mpl_connect('motion_notify_event', self.on_mouse_move)
        self.canvas.mpl_connect('axes_leave_event', self.on_mouse_leave)
        self.canvas.mpl_connect('resize_event', self._trim_margins)
        self.canvas.mpl_connect('button_press_event', self._press_spectrum)
        self.canvas.mpl_connect('button_release_event', self._click_spectrum)
        self.paned.add(self.f_plot, width=700, minsize=300, stretch='always')

        # --- right panel: scrollable, everything inside self.f_right_inner ---
        self.f_right = tk.Frame(self.paned, width=540)
        self.right_canvas = tk.Canvas(self.f_right, highlightthickness=0)
        rs = ttk.Scrollbar(self.f_right, orient='vertical', command=self.right_canvas.yview)
        self.right_canvas.configure(yscrollcommand=rs.set)
        rs.pack(side=tk.RIGHT, fill=tk.Y)
        self.right_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.f_right_inner = tk.Frame(self.right_canvas)
        self._right_win = self.right_canvas.create_window((0, 0), window=self.f_right_inner, anchor='nw')
        self.f_right_inner.bind('<Configure>', lambda e: self.right_canvas.configure(
            scrollregion=self.right_canvas.bbox('all')))
        self.right_canvas.bind('<Configure>', lambda e: self.right_canvas.itemconfigure(
            self._right_win, width=e.width))
        self.right_canvas.bind('<Enter>', lambda e: self.right_canvas.bind_all(
            '<MouseWheel>', lambda ev: self.right_canvas.yview_scroll(int(-ev.delta / 120), 'units')))
        self.right_canvas.bind('<Leave>', lambda e: self.right_canvas.unbind_all('<MouseWheel>'))
        self.paned.add(self.f_right, width=540, minsize=300, stretch='never')
        self._build_right_panel()

        self.root.protocol("WM_DELETE_WINDOW", self.on_exit)
        if HAS_DND:
            try:
                self.root.drop_target_register(DND_FILES)
                self.root.dnd_bind('<<Drop>>', self.handle_drop)
            except Exception:
                pass
        self.refresh_view()

    # ------------------------------------------------------------------ menus and panels
    def _build_menu(self):
        self.menu_bar = tk.Menu(self.root)
        m = tk.Menu(self.menu_bar, tearoff=0)
        m.add_command(label="Open ChemStation folder (.D)...", command=self.load_folder_dialog)
        m.add_command(label="Open compressed .D folder (.zip)...", command=self.load_archive_dialog)
        m.add_command(label="Open signal file (.ch)...", command=self.load_file_dialog)
        m.add_checkbutton(label="Also load recorded channels (.ch) from .D folders",
                          variable=self.var_include_ch)
        m.add_separator()
        m.add_command(label="Compress .D folder...", command=self.compress_folder_dialog)
        m.add_command(label="Restore .D folder from archive...", command=self.restore_folder_dialog)
        m.add_separator()
        m.add_command(label="Open Session...", command=self.open_session)
        m.add_command(label="Save Session...", command=self.save_session)
        m.add_separator()
        m.add_command(label="Export Traces (CSV)...", command=self.export_csv)
        m.add_command(label="Export Peaks (CSV)...", command=self.export_peaks)
        m.add_command(label="Export Spectra (CSV)...", command=self.export_spectra)
        m.add_command(label="Export Full DAD Data (CSV)...", command=self.export_full_dad)
        m.add_command(label="Export Instrument Curves (CSV)...", command=self.export_instrument_curves)
        m.add_separator()
        m.add_command(label="Save Figure Image (PNG, PDF, SVG)...", command=self.save_figure_image)
        m.add_command(label="Save Figure (pickle)...", command=self.save_figure_pickle)
        m.add_command(label="Edit Figure...", command=self.open_figure_editor)
        m.add_command(label="PlotStyleKit...", command=self.plotstylekit_dialog)
        m.add_separator()
        m.add_command(label="Exit", command=self.on_exit)
        self.menu_bar.add_cascade(label="File", menu=m)

        m = tk.Menu(self.menu_bar, tearoff=0)
        m.add_command(label="Remove Selected", command=self.remove_selected)
        m.add_command(label="Clear All", command=self.clear_all)
        self.menu_bar.add_cascade(label="Edit", menu=m)

        m = tk.Menu(self.menu_bar, tearoff=0)
        m.add_command(label="Hide Selected", command=self.hide_selected)
        m.add_command(label="Show Selected", command=self.show_selected)
        m.add_command(label="Hide Others", command=self.hide_others)
        m.add_command(label="Show All", command=self.show_all)
        m.add_separator()
        m.add_checkbutton(label="Show ChemStation peaks", variable=self.var_cs_peaks,
                          command=self.refresh_view)
        self.menu_bar.add_cascade(label="View", menu=m)

        m = tk.Menu(self.menu_bar, tearoff=0)
        m.add_command(label="Peaks...", command=self.open_peaks)
        m.add_command(label="Smoothing...", command=self.open_smoothing)
        m.add_command(label="Trim...", command=self.open_trim)
        m.add_command(label="Normalize", command=self.normalize)
        m.add_separator()
        m.add_command(label="Spectra (DAD)...", command=self.open_spectra)
        m.add_command(label="Several wavelengths...", command=self.open_multi_extraction)
        m.add_command(label="Instrument curves (pressure, gradient...)", command=self.open_instrument_curves)
        self.menu_bar.add_cascade(label="Tools", menu=m)
        self.root.config(menu=self.menu_bar)

    def _build_right_panel(self):
        p = self.f_right_inner
        tk.Label(p, text="Chromatograms", font=('Segoe UI', 10, 'bold')).pack(anchor='w', padx=4, pady=(4, 0))
        fl = tk.Frame(p)
        fl.pack(fill=tk.X, padx=4)
        self.listbox = tk.Listbox(fl, selectmode=tk.EXTENDED, height=6, exportselection=False)
        self.listbox.pack(side=tk.LEFT, fill=tk.X, expand=True)
        self.listbox.bind('<<ListboxSelect>>', self._on_selection)
        self.listbox.bind('<Button-3>', self._list_menu)
        fb = tk.Frame(p)
        fb.pack(fill=tk.X, padx=4, pady=2)
        for txt, cmd in (("Remove", self.remove_selected), ("Clear", self.clear_all),
                         ("Hide", self.hide_selected), ("Show", self.show_selected),
                         ("Hide others", self.hide_others)):
            tk.Button(fb, text=txt, command=cmd).pack(side=tk.LEFT, padx=1)
        tk.Button(p, text="Open ChemStation folder (.D)...",
                  command=self.load_folder_dialog).pack(fill=tk.X, padx=4, pady=2)

        tk.Label(p, text="Metadata", font=('Segoe UI', 10, 'bold')).pack(anchor='w', padx=4, pady=(6, 0))
        self.meta = tk.Text(p, height=12, wrap='none', state='disabled', font=('Consolas', 9))
        self.meta.pack(fill=tk.X, padx=4)
        sm = ttk.Scrollbar(p, orient='horizontal', command=self.meta.xview)
        self.meta.configure(xscrollcommand=sm.set)
        sm.pack(fill=tk.X, padx=4)
        self.meta.bind('<MouseWheel>', lambda e: (self.meta.yview_scroll(int(-e.delta / 120), 'units'), 'break')[1])

        tk.Label(p, text="Tools", font=('Segoe UI', 10, 'bold')).pack(anchor='w', padx=4, pady=(6, 0))
        fb = tk.Frame(p)
        fb.pack(fill=tk.X, padx=4)
        for txt, cmd in (("Peaks", self.open_peaks), ("Smoothing", self.open_smoothing),
                         ("Trim", self.open_trim), ("Normalize", self.normalize),
                         ("Spectra", self.open_spectra)):
            tk.Button(fb, text=txt, command=cmd).pack(side=tk.LEFT, padx=1)
        tk.Button(p, text="Instrument curves (pressure, gradient...)",
                  command=self.open_instrument_curves).pack(fill=tk.X, padx=4, pady=(3, 0))
        self.f_tool_host = tk.Frame(p)
        self.f_tool_host.pack(fill=tk.X, padx=4, pady=4)

    def _list_menu(self, event):
        i = self.listbox.nearest(event.y)
        if i >= 0 and i not in self.listbox.curselection():
            self.listbox.selection_clear(0, tk.END)
            self.listbox.selection_set(i)
        menu = tk.Menu(self.root, tearoff=0)
        menu.add_command(label="Hide", command=self.hide_selected)
        menu.add_command(label="Show", command=self.show_selected)
        menu.add_command(label="Hide others", command=self.hide_others)
        menu.add_command(label="Show all", command=self.show_all)
        menu.add_command(label="Remove", command=self.remove_selected)
        menu.tk_popup(event.x_root, event.y_root)

    def _open_tool_panel(self, title):
        """Clear the tool area in the right panel and return the frame in which to build a new one."""
        for w in self.f_tool_host.winfo_children():
            w.destroy()
        f = tk.LabelFrame(self.f_tool_host, text=title)
        f.pack(fill=tk.X)
        self._tool_frame = f
        return f

    # ------------------------------------------------------------------ file reading
    @staticmethod
    def _utf16_header(b, kind):
        """Header strings of the newer files (.ch version 130, .uv version 131): Pascal strings
        (length in characters + UTF-16LE) at fixed offsets. `kind` is 'ch' or 'uv': the scale
        factor (big-endian double, stored value * factor = mAU) sits at a different offset."""
        def text(o):
            return b[o + 1:o + 1 + 2 * b[o]].decode('utf-16-le', 'replace')

        info = {'Version': b[1:1 + b[0]].decode('latin-1'), 'Type': text(0x15B), 'Sample': text(0x35A),
                'Date': text(0x957), 'Module': text(0x9BC), 'Method': text(0xA0E)}
        if text(0xFD7):
            info['Location'] = text(0xFD7)
        o = 0x127C if kind == 'ch' else 0xC0D
        scale = struct.unpack('>d', b[o:o + 8])[0]
        if not 0 < scale < 1:
            raise ValueError("Scale factor not found in the file header")
        if kind == 'ch' and 'Sig=' in text(0x1075):
            info['Signal'] = text(0x1075)
        return info, scale

    def read_ch(self, path):
        """Read a ChemStation .ch signal, version 30 or 130 (big-endian).

        Returns (time_min, signal_mAU, info). The data start at 0x400 (version 30) or 0x1800
        (version 130), in segments '0x10 n' followed by n entries: int16 = delta from the
        previous value, or 0x8000 + int32 = absolute value (which resets the accumulation).
        """
        with open(path, 'rb') as f:
            b = f.read()
        if b[0:4] == b'\x03130':
            info, scale = self._utf16_header(b, 'ch')
            start = 0x1800
        elif b[0:3] == b'\x0230':
            def pascal(o):
                return b[o + 1:o + 1 + b[o]].decode('latin-1')

            # Pascal strings at fixed offsets (version, file type, sample name, date, module, method)
            info = {'Version': pascal(0), 'Type': pascal(4), 'Sample': pascal(0x18),
                    'Date': pascal(0xB2), 'Module': pascal(0xD0), 'Method': pascal(0xE4)}
            # signal description ("DAD A, Sig=280,4 Ref=360,100"): Pascal string before 0x400
            i = b.find(b'Sig=', 0, 0x400)
            if i > 0:
                s = i
                while s > 1 and b[s - 1] >= 32:
                    s -= 1
                info['Signal'] = b[s:s + b[s - 1]].decode('latin-1')
            scale, start = 1.0 / self.CH_SCALE, 0x400
        else:
            raise ValueError(".ch file not supported (version other than 30 or 130): "
                             + os.path.basename(path))

        t0, t1 = struct.unpack('>ii', b[0x11A:0x122])
        data = []
        v = 0
        pos = start
        while pos + 2 <= len(b) and b[pos] == 0x10:
            n = b[pos + 1]
            pos += 2
            for _ in range(n):
                if pos + 2 > len(b):
                    break
                if b[pos:pos + 2] == b'\x80\x00':
                    v = struct.unpack('>i', b[pos + 2:pos + 6])[0]
                    pos += 6
                else:
                    v += struct.unpack('>h', b[pos:pos + 2])[0]
                    pos += 2
                data.append(v)
        y = np.array(data, dtype=float) * scale
        dt = (t1 - t0) / (len(y) - 1) if len(y) > 1 else 0.0
        t = (t0 + np.arange(len(y)) * dt) / 60000.0
        return t, y, info

    def read_report_csv(self, path):
        """Read a ChemStation REPORTnn.CSV (one peak table per signal, no header).

        Returns a list of dicts: n, rt, kind, width, area, height, area_pct.
        """
        peaks = []
        with open(path, newline='', encoding='latin-1') as f:
            for r in csv.reader(f):
                if len(r) < 7:
                    continue
                peaks.append({'n': int(r[0]), 'rt': float(r[1]), 'kind': r[2].strip(),
                               'width': float(r[3]), 'area': float(r[4]),
                               'height': float(r[5]), 'area_pct': float(r[6])})
        return peaks

    def read_uv(self, path):
        """Read a ChemStation DAD spectra file (.uv), version 31 or 131.

        Returns (time_min, wavelengths_nm, S, info) with S of shape (n_times, n_wavelengths) in mAU.
        After the header (records starting at 0x200 in version 31, 0x1000 in 131) each spectrum is a little-endian record:
        uint16 type (0x43), uint16 record length, uint32 time (ms); then uint16 start
        wavelength, end wavelength and step (in 1/20 nm), 8 undecoded bytes; then n values encoded as
        in the .ch files but little-endian: int16 = delta from the previous one, 0x8000 + int32 = absolute value.
        After the last record there is a tail (index?) that is not read.
        """
        with open(path, 'rb') as f:
            b = f.read()
        if b[0:4] == b'\x03131':
            info, scale = self._utf16_header(b, 'uv')
            start = 0x1000
        elif b[0:3] == b'\x0231':
            def pascal(o):
                return b[o + 1:o + 1 + b[o]].decode('latin-1')

            # same Pascal strings at fixed offsets as the .ch files (sample name, date, module, method)
            info = {'Version': pascal(0), 'Type': pascal(4), 'Sample': pascal(0x18),
                    'Date': pascal(0xB2), 'Module': pascal(0xD0), 'Method': pascal(0xE4)}
            scale, start = 1.0 / self.UV_SCALE, 0x200
        else:
            raise ValueError(".uv file not supported (version other than 31 or 131): "
                             + os.path.basename(path))
        times, rows = [], []
        s, wl = start, None
        while s + 22 <= len(b):
            kind, length, ms = struct.unpack('<HHI', b[s:s + 8])
            if kind != 0x43 or length < 22 or s + length > len(b):
                break
            w0, w1, st = struct.unpack('<HHH', b[s + 8:s + 14])
            if st == 0:
                break
            n = (w1 - w0) // st + 1
            if wl is None:
                wl = (w0 + st * np.arange(n)) / 20.0
            elif n != len(wl):
                break
            data = b[s + 22:s + length]
            if len(data) == 2 * n:                       # no absolute value in the record
                v = np.cumsum(np.frombuffer(data, dtype='<i2').astype(np.int64))
            else:
                v, val, o = np.empty(n, dtype=np.int64), 0, 0
                for k in range(n):
                    if data[o:o + 2] == b'\x00\x80':
                        val = struct.unpack('<i', data[o + 2:o + 6])[0]
                        o += 6
                    else:
                        val += struct.unpack('<h', data[o:o + 2])[0]
                        o += 2
                    v[k] = val
            times.append(ms)
            rows.append(v)
            s += length
        if not rows:
            raise ValueError("No readable spectrum in " + os.path.basename(path))
        S = np.array(rows, dtype=float) * scale
        info['Spectra'] = '%d spectra, %.0f-%.0f nm, step %.1f nm' % (len(rows), wl[0], wl[-1], wl[1] - wl[0])
        return np.array(times, dtype=float) / 60000.0, wl, S, info

    def extract_wavelength(self, wl, S, center, bandwidth, ref=None, ref_bandwidth=None, offset=None):
        """Chromatogram extracted at `center` (nm) with width `bandwidth`, minus the reference band.

        Like the ChemStation signal 'Sig=280,4 Ref=360,100': weighted mean of the band
        [center - bandwidth/2, center + bandwidth/2], with weight proportional to the overlap between
        the band and the spectral interval of each point (step wl[1]-wl[0]); the same for the
        reference. Returns the signal in mAU, one value per spectrum.
        """
        step = float(wl[1] - wl[0])
        x = wl + (self.UV_OFFSET_NM if offset is None else offset)

        def weights(c, bw):
            lo, hi = c - bw / 2.0, c + bw / 2.0
            w = np.clip(np.minimum(x + step / 2, hi) - np.maximum(x - step / 2, lo), 0, None)
            if w.sum() == 0:
                raise ValueError("Band %.1f +/- %.1f nm outside the acquired spectrum (%.0f-%.0f nm)"
                                 % (c, bw / 2.0, wl[0], wl[-1]))
            return w / w.sum()

        y = S @ weights(center, bandwidth)
        if ref is not None and ref_bandwidth:
            y = y - S @ weights(ref, ref_bandwidth)
        return y

    @staticmethod
    def _uv_offset(dataset):
        """Wavelength axis shift for a spectra dataset (None = UV_OFFSET_NM, version 31 files)."""
        return 0.0 if dataset.get('info', {}).get('Version') == '131' else None

    # Units and scale factors of the LCDIAG.REG signals: the stored value (uint32) is the
    # physical value multiplied by this factor (verified on pressure, flow, solvents, temperature).
    DIAG_UNITS = {'bar': 100.0, 'ml/min': 1000.0, '%': 10.0, '\xb0C': 100.0}

    def read_diagnostics(self, path):
        """Read LCDIAG.REG of ChemStation: the profiles recorded by the instrument during the run
        (pressure, flow, solvent composition, column temperature).

        Returns {title: {'t': minutes (array), 'y': values (array), 'unit': 'bar'|'ml/min'|'%'|'\xb0C'}}
        in order of appearance. Structure (little-endian): for each signal an array of uint32
        preceded by the strings 'min\\0<unit>\\0'; the number of points is 168 bytes before 'min'
        (uint32), the sampling interval in minutes 116 bytes before (double). The title
        ('PMP1, Pressure') is in the header that FOLLOWS the array. Time starts at 0 (start of run):
        this is an assumption, consistent with the pressure at 4 s and the final pressure in the report.
        """
        with open(path, 'rb') as f:
            b = f.read()
        if b[3:4] != b'\x00' or b'REGISTER FILE' not in b[:24]:
            raise ValueError(".REG file not recognized: " + os.path.basename(path))
        if b'CHPUserObject' in b[:200]:
            return self._read_diagnostics_objects(b, path)
        signals = {}
        for k, m in enumerate(re.finditer(rb'min\x00(bar|ml/min|%|\xb0C)\x00', b)):
            u, e, unit = m.start(), m.end(), m.group(1).decode('latin-1')
            if u < 168:
                continue
            n = struct.unpack('<I', b[u - 168:u - 164])[0]
            dt = struct.unpack('<d', b[u - 116:u - 108])[0]
            if not (0 < n <= 10000000) or e + 4 * n > len(b) or not (0 < dt < 10):
                continue
            y = np.frombuffer(b[e:e + 4 * n], dtype='<u4').astype(float) / self.DIAG_UNITS[unit]
            header_block = b[e + 4 * n:e + 4 * n + 1500]
            t = re.search(rb'((?:[A-Z]{3}\d), [^\x00]+)\x00arial', header_block)
            title = t.group(1).decode('latin-1') if t else '%s signal %d' % (unit, k + 1)
            if title in signals:
                title = '%s (%d)' % (title, k + 1)
            signals[title] = {'t': np.arange(n) * dt, 'y': y, 'unit': unit}
        if not signals:
            raise ValueError("No signal recognized in " + os.path.basename(path))
        return signals

    def _read_diagnostics_objects(self, b, path):
        """LCDIAG.REG of the newer ChemStation (serialized objects, UTF-16 strings).

        Every array is: 7 bytes 0xFF, unit (uint16 length in characters + UTF-16LE), uint16 7,
        2 bytes of class reference, uint32 number of points, 1 byte, n float64. The arrays come
        in pairs: values (title among the strings before them), then times in minutes.
        """
        signals, pending = {}, None
        for m in re.finditer(rb'\xff{7}', b):
            o = m.end()
            length = int.from_bytes(b[o:o + 2], 'little')
            k = o + 2 + 2 * length
            if length > 10 or b[k:k + 2] != b'\x07\x00':
                continue
            n = int.from_bytes(b[k + 4:k + 8], 'little')
            if not 0 < n <= 10000000 or k + 9 + 8 * n > len(b):
                continue
            unit = b[o + 2:k].decode('utf-16-le', 'replace').replace('mL/min', 'ml/min')
            values = np.frombuffer(b, '<f8', n, k + 9).copy()
            if unit == 'min':
                if pending and len(pending[2]) == n:
                    title, y_unit, y = pending
                    signals[title] = {'t': values, 'y': y, 'unit': y_unit}
                pending = None
                continue
            names = [x.group().decode('utf-16-le').strip('"')
                     for x in re.finditer(rb'(?:[ -~]\x00){5,}', b[max(0, o - 600):o])]
            names = [x for x in names if re.match(r'[A-Z]{3}\d, ', x)]
            title = names[-1] if names else '%s signal %d' % (unit, len(signals) + 1)
            if title in signals:
                title = '%s (%d)' % (title, len(signals) + 1)
            pending = (title, unit, values)
        if not signals:
            raise ValueError("No signal recognized in " + os.path.basename(path))
        return signals

    def _read_acqres_objects(self, b):
        """ACQRES.REG of the newer ChemStation: modules and column description (UTF-16 strings).
        The column size is part of the description."""
        text = [x.group().decode('utf-16-le')
                for x in re.finditer(rb'(?:[ -~\xb0\xb5]\x00){2,}', b)]

        def between(first, last):
            if first not in text or last not in text[text.index(first):]:
                return []
            i = text.index(first)
            return text[i + 1:text.index(last, i)]

        serial = between('serialNumber', 'FWrevision')
        firmware = between('FWrevision', 'buildNumber')
        names = between('name', 'partNumber')
        parts = between('partNumber', 'deviceType')
        modules = []
        if serial and len(serial) == len(firmware) == len(names) == len(parts):
            modules = [{'serial': s, 'firmware': f, 'build': '', 'name': n, 'part': p}
                       for s, f, n, p in zip(serial, firmware, names, parts)]
        column = {}
        key = 'ColDescription'.encode('utf-16-le')
        i = b.find(key)
        if i >= 0:
            i += len(key)
            n = int.from_bytes(b[i:i + 2], 'little') - 1       # the stored length is characters + 1
            if 0 < n <= 200:
                t = b[i + 2:i + 2 + 2 * n].decode('utf-16-le', 'replace').strip('\x00 ')
                if t:
                    column['description'] = t
        return {'modules': modules, 'column': column}

    def read_acqres(self, path):
        """Read ChemStation ACQRES.REG: instrument modules and column data.

        Returns {'modules': [{'name', 'part', 'serial', 'firmware', 'build'}], 'column': {...}}.
        Register with column-based tables: strings are uint16 (length including NUL) + text + NUL.
        Modules: 5 columns of consecutive strings (serialNumber, FWrevision, buildNumber, Name,
        PartNumber), one row per module. Column: description = the string that is not a software
        version, instrument name or path; length, diameter and particle size are the first three 'round'
        doubles of the 'Acquisition Results' table (ColLength, ColDiameter, ParticleSize: assignment
        inferred from the field order and typical values, 100 x 2.1 mm, 5 um, not verified on other files).
        """
        with open(path, 'rb') as f:
            b = f.read()
        if b[3:4] != b'\x00' or b'REGISTER FILE' not in b[:24]:
            raise ValueError(".REG file not recognized: " + os.path.basename(path))
        if b'CHPUserObject' in b[:200]:
            return self._read_acqres_objects(b)
        text_ok = re.compile(r'^[\x20-\x7e\xa0-\xff]+$')

        def string(o):
            if o < 0 or o + 2 > len(b):
                return None
            n = struct.unpack('<H', b[o:o + 2])[0]
            if n < 2 or n > 200 or o + 2 + n > len(b) or b[o + 1 + n] != 0:
                return None
            t = b[o + 2:o + 1 + n].decode('latin-1')
            return t if text_ok.match(t) and any(c.isalnum() for c in t) else None

        def chain(o):
            out = []
            while True:
                t = string(o)
                if t is None:
                    return out
                out.append((o, t))
                o += 2 + len(t) + 1
        best = []
        o = 0
        while o < len(b) - 2:
            c = chain(o)
            if len(c) > len(best):
                best = c
            o += max(1, sum(2 + len(t) + 1 for _, t in c) if c else 1)
        modules = []
        columns = [b'serialNumber', b'FWrevision', b'buildNumber', b'Name', b'PartNumber']
        positions = [b.find(c) for c in columns]
        if len(best) >= 5 and len(best) % 5 == 0 and all(x >= 0 for x in positions) \
                and positions == sorted(positions):
            r = len(best) // 5
            val = [t for _, t in best]
            for i in range(r):
                modules.append({'serial': val[i], 'firmware': val[r + i], 'build': val[2 * r + i],
                               'name': val[3 * r + i], 'part': val[4 * r + i]})
        chain_end = (best[-1][0] + 3 + len(best[-1][1])) if best else 0
        chain_start = best[0][0] if best else 0
        others = []
        o = 0
        while o < len(b) - 2:
            t = string(o)
            if t is not None and len(t) >= 3 and not (chain_start <= o < chain_end):
                others.append(t)
                o += 2 + len(t) + 1
            else:
                o += 1
        column = {}
        for t in others:
            if t.startswith('Rev.') or '\\' in t or t.startswith('Instrument') or t.endswith('Results'):
                continue
            if re.fullmatch(r'[A-Za-z][A-Za-z0-9 ./-]{3,}', t) and not re.fullmatch(r'[A-Za-z]+[A-Z][a-z]+[A-Za-z]*', t):
                column['description'] = t
                break
        ini_pos = b.find(b'WriteInfo')
        end = chain_start if chain_start else len(b)
        values = []
        o = ini_pos + 9 if ini_pos >= 0 else 0
        while o + 8 <= end:
            v = struct.unpack('<d', b[o:o + 8])[0]
            if v == v and 0.4 <= abs(v) <= 1000 and abs(v * 10 - round(v * 10)) < 1e-9:
                values.append(v)
                o += 8
            else:
                o += 1
        if len(values) >= 2:
            column['length_mm'], column['diameter_mm'] = values[0], values[1]
        if len(values) >= 3 and values[2] <= 20:
            column['particle_um'] = values[2]
        return {'modules': modules, 'column': column}

    @staticmethod
    def _read_text(path):
        """Text file of a .D folder: UTF-16 with BOM in the newer ChemStation, latin-1 before."""
        with open(path, 'rb') as f:
            b = f.read()
        return b.decode('utf-16' if b[:2] in (b'\xff\xfe', b'\xfe\xff') else 'latin-1', 'replace')

    def read_acq_txt(self, path):
        """Method settings from acq.txt (newer ChemStation, which writes no Report00.CSV):
        injection volume, flow, column temperature set point, solvents, gradient.
        {} if the file is missing."""
        if not os.path.isfile(path):
            return {}
        s = self._read_text(path).replace('\r\n', '\n')
        info = {}
        for label, pattern in (
                ('Inj Volume', r'^Injection Volume:\s+([\d.]+ \S+)'),
                ('Flow', r'^Flow:\s+([\d.]+ \S+)'),
                ('Column temperature set', r'^Left Temperature Control[^\n]*\nTemperature:\s+([\d.]+ \S+)')):
            m = re.search(pattern, s, re.M)
            if m:
                info[label] = m.group(1)
        block = re.search(r'Channel\s+Name 1\s+Used\n.*?-{10,}\n(.*?)\n\s*Percent', s, re.S)
        if block:
            for m in re.finditer(r'^\s+([A-D]) +(.*?)\s+Yes\s*$', block.group(1), re.M):
                info['Solvent ' + m.group(1)] = m.group(2).strip()
        table = re.search(r'Timetable\s*\n\s+Time\s+A\s+B\s+C\s+D.*?-{10,}\n(.*?)\n\s*\n', s, re.S)
        if table:
            for i, line in enumerate(table.group(1).splitlines(), 1):
                f = line.replace('Start. Cond.', '0.00').split()
                if len(f) >= 5:
                    info['Gradient %d' % i] = '%s min: A %s, B %s, C %s, D %s %%' % tuple(f[:5])
        return info

    def read_cell_path(self, folder):
        """DAD flow cell path length in mm, from the 'CellPathlength' field of the newer LCDIAG.REG
        (name in UTF-16, 6 bytes, float64). None if the folder does not record it."""
        path = os.path.join(folder, 'LCDIAG.REG')
        if not os.path.isfile(path):
            return None
        with open(path, 'rb') as f:
            b = f.read()
        key = 'CellPathlength'.encode('utf-16-le')
        i = b.find(key)
        o = i + len(key) + 6
        if i < 0 or o + 8 > len(b):
            return None
        v = struct.unpack('<d', b[o:o + 8])[0]
        return v if 0.5 <= v <= 100 else None

    # Release year shown beside the ChemStation revision; other revisions are shown without one.
    CHEMSTATION_YEARS = {'Rev. A.10.02': 2003, 'Rev. LTS 01.11': 2022}

    def _with_year(self, version):
        year = self.CHEMSTATION_YEARS.get(version.split(' [')[0])
        return '%s (%d)' % (version, year) if year else version

    def read_software_version(self, folder):
        """ChemStation revision that acquired the folder ('Rev. A.10.02 [1757]'), from the header
        of a .ch file or, failing that, from ACQRES.REG; None if not recorded. The other version
        numbers in the same files (e.g. 'D.07.39') are the firmware of the modules."""
        names = os.listdir(folder)
        files = sorted(f for f in names if f.lower().endswith('.ch'))[:1]
        files += [f for f in names if f.lower() == 'acqres.reg']
        for name in files:
            with open(os.path.join(folder, name), 'rb') as f:
                b = f.read(0x20000)
            for encoded in (b, b.replace(b'\x00', b'')):           # latin-1, then UTF-16 strings
                m = re.search(rb'Rev\. [A-Za-z0-9. ]{1,20}\[\d+\]', encoded)
                if m:
                    return m.group().decode('latin-1')
        return None

    def read_folder_metadata(self, folder):
        """Analysis metadata from the .D folder: Report00.CSV (sample, injection, sequence,
        pressure, flow, solvents, signals) or acq.txt, RUN.LOG (column temperature) and
        ACQRES.REG (column, modules).

        Returns a dict {label: value} in order of appearance; empty if the files are missing.
        """
        info = {}
        rep00 = os.path.join(folder, 'Report00.CSV')
        if os.path.isfile(rep00):
            skip = ('Report Title', 'Sorted By', 'Multiplier', 'Dilution', 'Number of Columns',
                    'Method Info', 'Results Created by')
            with open(rep00, newline='', encoding='latin-1') as f:
                for r in csv.reader(f):
                    if len(r) < 2 or not r[0].strip() or r[0].startswith('Column ') or r[0] in skip:
                        continue
                    value = ''.join(x for x in r[1:]).strip()
                    if r[0] in ('Data File', 'Analysis Method', 'Sequence File'):
                        value = ''.join(r[1:3])               # path + file name
                    elif len(r) > 2 and r[2].strip() and r[0].startswith(('Inj Vol', 'Actual', 'Start', 'Stop')):
                        value = '%s %s' % (r[1].strip(), r[2].strip())
                    elif r[0].startswith('Solvent'):
                        # lines without solvent (empty third field) are not shown
                        value = ', '.join(x.strip() for x in r[1:] if x.strip()) if len(r) > 2 and r[2].strip() else ''
                    elif r[0].startswith('Signal '):
                        value = ', '.join(x.strip() for x in r[1:] if x.strip())
                    if value:
                        info[r[0]] = value
            # in this export 'Acq. Operator' holds the injection date, not the operator
            if info.get('Acq. Operator') == info.get('Injection Date'):
                del info['Acq. Operator']
        version = self.read_software_version(folder)
        if version:
            info['ChemStation'] = self._with_year(version)
        info.update(self.read_acq_txt(os.path.join(folder, 'acq.txt')))
        cell = self.read_cell_path(folder)
        if cell:
            info['Cell path length'] = '%g mm' % cell
        log = os.path.join(folder, 'RUN.LOG')
        if os.path.isfile(log):
            temp = [float(x) for x in re.findall(r'Column temperature\s*=\s*([\d.]+)', self._read_text(log))]
            if temp:
                info['Column temperature'] = ('%.1f' % temp[0] if min(temp) == max(temp)
                                              else '%.1f-%.1f' % (min(temp), max(temp))) + ' \u00b0C'
        acq = os.path.join(folder, 'ACQRES.REG')
        if os.path.isfile(acq):
            try:
                r = self.read_acqres(acq)
            except Exception:
                r = None
            if r:
                c = r['column']
                # the column registered in ChemStation (tag reader or column table): not necessarily the
                # one mounted, if the registration was not updated
                if c.get('description'):
                    info['Column (ChemStation)'] = c['description']
                if 'length_mm' in c:
                    info['Col. size (ChemStation)'] = '%g x %g mm%s' % (c['length_mm'], c['diameter_mm'], (
                        ', %g um' % c['particle_um']) if 'particle_um' in c else '')
                for m in r['modules']:
                    info[m['name']] = '%s, S/N %s, FW %s' % (m['part'], m['serial'], m['firmware'])
        return info

    def _merge_metadata(self, info, folder):
        """Add to `info` the metadata of the .D folder, without repeating those already read
        from the binary header (same value under a different label)."""
        extra = self.read_folder_metadata(folder)
        for alt_label, old in (('Sample Name', 'Sample'), ('Injection Date', 'Date'),
                               ('Acq. Method', 'Method')):
            if extra.get(alt_label) == info.get(old):
                del extra[alt_label]
        info.update(extra)

    def _load_instrument(self, folder, base):
        """Load the instrument profiles (LCDIAG.REG) and the module and column data (ACQRES.REG)."""
        data = {'signals': {}, 'modules': [], 'column': {}}
        diag = os.path.join(folder, 'LCDIAG.REG')
        if os.path.isfile(diag):
            try:
                data['signals'] = self.read_diagnostics(diag)
            except Exception as e:
                traceback.print_exc()
                messagebox.showwarning("Instrument", "Cannot read LCDIAG.REG:\n%s" % e)
        acq = os.path.join(folder, 'ACQRES.REG')
        if os.path.isfile(acq):
            try:
                r = self.read_acqres(acq)
                data['modules'], data['column'] = r['modules'], r['column']
            except Exception:
                traceback.print_exc()
        if data['signals'] or data['modules']:
            self.instrument[base] = data

    def _load_uv(self, folder, base):
        """Load the DAD spectra (.uv) of a .D folder, if present."""
        uv = [f for f in os.listdir(folder) if f.lower().endswith('.uv')]
        if not uv:
            return
        try:
            t, wl, S, info = self.read_uv(os.path.join(folder, sorted(uv)[0]))
        except Exception as e:
            messagebox.showwarning("Spectra", "Cannot read the DAD spectra:\n%s" % e)
            return
        self._merge_metadata(info, folder)
        self.spectra[base] = {'t': t, 'wl': wl, 'S': S, 'info': info}

    # ------------------------------------------------------------------ compressed .D folders
    UVZ_SUFFIX = '.uvz'            # a .uv file inside an archive, in its compact reversible form
    XZ_SUFFIX = '.hplcxz'          # a large file inside an archive that lzma packs much better than deflate does
    XZ_MIN_SIZE, XZ_GAIN = 100000, 0.7

    @staticmethod
    def _uv_start(b):
        """Offset of the first spectrum record of a .uv file (0x200 in version 31, 0x1000 in 131), None otherwise."""
        if b[0:4] == b'\x03131':
            return 0x1000
        if b[0:3] == b'\x0231':
            return 0x200
        return None

    @staticmethod
    def _uv_record_values(v):
        """Value bytes of one spectrum record as the instrument writes them: int16 differences from the previous value
        (the first from 0), or 0x8000 + int32 absolute value where a difference does not fit."""
        d = np.diff(v, prepend=0)
        if not ((d > 32767) | (d < -32767)).any():
            return d.astype('<i2').tobytes()
        out, prev = bytearray(), 0
        for x in v.tolist():
            if -32767 <= x - prev <= 32767:
                out += struct.pack('<h', x - prev)
            else:
                out += b'\x00\x80' + struct.pack('<i', x)
            prev = x
        return bytes(out)

    @classmethod
    def uv_to_stream(cls, b):
        """Compact form of a .uv file that gives back exactly the same bytes, or None if that cannot be guaranteed.
        The spectra are kept as their change from one spectrum to the next (smaller than the change along the
        wavelengths, and it compresses far better); the headers of the file and of every record and the tail are kept
        as they are. Every record is encoded again and compared with the original, and the whole stream is decoded
        again at the end: a file that does not come back identical is not converted."""
        start = cls._uv_start(b)
        if start is None:
            return None
        s, hdrs, rows, n_wl = start, [], [], None
        while s + 22 <= len(b):
            kind, length, _ms = struct.unpack('<HHI', b[s:s + 8])
            if kind != 0x43 or length < 22 or s + length > len(b):
                break
            w0, w1, st = struct.unpack('<HHH', b[s + 8:s + 14])
            if st == 0:
                break
            n = (w1 - w0) // st + 1
            if n_wl is None:
                n_wl = n
            elif n != n_wl:
                break
            data = b[s + 22:s + length]
            if len(data) == 2 * n:
                v = np.cumsum(np.frombuffer(data, dtype='<i2').astype(np.int64))
            else:
                v, val, o = np.empty(n, dtype=np.int64), 0, 0
                try:
                    for k in range(n):
                        if data[o:o + 2] == b'\x00\x80':
                            val = struct.unpack('<i', data[o + 2:o + 6])[0]
                            o += 6
                        else:
                            val += struct.unpack('<h', data[o:o + 2])[0]
                            o += 2
                        v[k] = val
                except struct.error:
                    return None
            if cls._uv_record_values(v) != data:
                return None
            hdrs.append(np.frombuffer(b[s:s + 22], dtype=np.uint8))
            rows.append(v)
            s += length
        if not rows:
            return None
        V = np.array(rows, dtype=np.int64)
        dv = np.diff(V, axis=0, prepend=np.zeros((1, V.shape[1]), dtype=np.int64))
        if np.abs(dv).max() > 2 ** 31 - 1:
            return None
        buf = io.BytesIO()
        np.savez(buf, head=np.frombuffer(b[:start], dtype=np.uint8), hdr=np.array(hdrs), dv=dv.astype('<i4'),
                 tail=np.frombuffer(b[s:], dtype=np.uint8))
        packed = lzma.compress(buf.getvalue(), preset=9)
        return packed if cls.stream_to_uv(packed) == b else None

    @classmethod
    def stream_to_uv(cls, packed):
        """The .uv file bytes from the compact form made by `uv_to_stream`."""
        z = np.load(io.BytesIO(lzma.decompress(packed)))
        V = np.cumsum(z['dv'].astype(np.int64), axis=0)
        hdr = z['hdr']
        out = bytearray(z['head'].tobytes())
        for i in range(len(V)):
            out += hdr[i].tobytes() + cls._uv_record_values(V[i])
        out += z['tail'].tobytes()
        return bytes(out)

    @staticmethod
    def _zip_date(path):
        return (max(time.localtime(os.path.getmtime(path))[0], 1980),) + time.localtime(os.path.getmtime(path))[1:6]

    @staticmethod
    def compare_folders(a, b):
        """Relative paths that differ between folders `a` and `b`: missing on either side or with other content."""
        def listing(root):
            found = {}
            for r, _dirs, files in os.walk(root):
                for f in files:
                    p = os.path.join(r, f)
                    found[os.path.relpath(p, root)] = p
            return found
        fa, fb = listing(a), listing(b)
        different = sorted(set(fa) ^ set(fb))
        for rel in sorted(set(fa) & set(fb)):
            if os.path.getsize(fa[rel]) != os.path.getsize(fb[rel]):
                different.append(rel)
                continue
            with open(fa[rel], 'rb') as x, open(fb[rel], 'rb') as y:
                if x.read() != y.read():
                    different.append(rel)
        return different

    @classmethod
    def compress_d_folder(cls, folder, zip_path, progress=None):
        """Packs a ChemStation .D folder into one ordinary zip (deflate, which Windows Explorer opens too) that `restore_d_folder` turns back into the same folder,
        file for file and byte for byte, so ChemStation can open it again. A .uv file goes in its compact form
        (`uv_to_stream`) when that is reproducible, else as an ordinary file. The archive is then unpacked into a
        temporary folder and compared with the original: the report says whether every file came back identical.
        `progress(text, done, total)` is called as it goes. Returns the report (dict)."""
        folder = os.path.abspath(folder)
        parent, name = os.path.dirname(folder), os.path.basename(folder)
        entries = []
        for r, dirs, files in os.walk(folder):
            rel = os.path.relpath(r, parent).replace(os.sep, '/')
            if not files and not dirs:
                entries.append((r, rel + '/'))
            entries += [(os.path.join(r, f), rel + '/' + f) for f in sorted(files)]
        report = {'name': name, 'files': 0, 'raw': 0, 'packed': 0, 'uv_compact': [], 'uv_plain': [], 'xz': [],
                  'verified': False, 'differences': []}
        with zipfile.ZipFile(zip_path, 'w') as z:
            for k, (path, arc) in enumerate(entries):
                if progress:
                    progress("Compressing " + arc, k, len(entries))
                zi = zipfile.ZipInfo(arc, date_time=cls._zip_date(path))
                if arc.endswith('/'):
                    z.writestr(zi, b'')
                    continue
                with open(path, 'rb') as f:
                    data = f.read()
                report['files'] += 1
                report['raw'] += len(data)
                if arc.lower().endswith((cls.UVZ_SUFFIX, cls.XZ_SUFFIX)):
                    raise ValueError("Cannot compress a file named like an archive entry: " + arc)
                if arc.lower().endswith('.uv'):
                    packed = cls.uv_to_stream(data)
                    if packed is not None:
                        zi.filename = arc + cls.UVZ_SUFFIX
                        zi.compress_type = zipfile.ZIP_STORED          # already lzma-compressed
                        z.writestr(zi, packed)
                        report['uv_compact'].append(arc)
                        continue
                    report['uv_plain'].append(arc)
                # the entries are deflate, the method every zip reader (Windows Explorer included) opens; a large file
                # that lzma packs much better (the instrument's long, repetitive diagnostics register) goes in as an
                # lzma blob, stored, which only `restore_d_folder` (or 7-Zip, then lzma) turns back into the file
                deflated = zlib.compress(data, 9) if len(data) >= cls.XZ_MIN_SIZE else None
                if deflated is not None:
                    xz = lzma.compress(data, preset=9)
                    if len(xz) < cls.XZ_GAIN * len(deflated):
                        zi.filename = arc + cls.XZ_SUFFIX
                        zi.compress_type = zipfile.ZIP_STORED
                        z.writestr(zi, xz)
                        report['xz'].append(arc)
                        continue
                zi.compress_type = zipfile.ZIP_DEFLATED
                z.writestr(zi, data, compresslevel=9)
        report['packed'] = os.path.getsize(zip_path)
        if progress:
            progress("Checking that the archive restores the folder exactly", len(entries), len(entries))
        tmp = tempfile.mkdtemp(prefix='hplc_check_')
        try:
            restored = cls.restore_d_folder(zip_path, tmp)
            report['differences'] = cls.compare_folders(folder, restored)
            report['verified'] = not report['differences']
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        return report

    @classmethod
    def restore_d_folder(cls, zip_path, dest_parent, progress=None):
        """Unpacks an archive made by `compress_d_folder` into `dest_parent`; returns the folder created. An existing
        folder of the same name is never overwritten (FileExistsError)."""
        with zipfile.ZipFile(zip_path) as z:
            infos = z.infolist()
            tops = {i.filename.split('/')[0] for i in infos}
            if len(tops) != 1:
                raise ValueError("Not a compressed .D folder: the archive does not hold a single folder.")
            target = os.path.normpath(os.path.join(dest_parent, tops.pop()))
            if os.path.exists(target):
                raise FileExistsError(target)
            bad = z.testzip()
            if bad:
                raise ValueError("Damaged archive: %s" % bad)
            try:
                for k, info in enumerate(infos):
                    out = os.path.normpath(os.path.join(dest_parent, *info.filename.split('/')))
                    if out != target and not out.startswith(target + os.sep):
                        raise ValueError("Unsafe path in the archive: %s" % info.filename)
                    if progress:
                        progress("Restoring " + info.filename, k, len(infos))
                    if info.filename.endswith('/'):
                        os.makedirs(out, exist_ok=True)
                        continue
                    data = z.read(info)
                    if out.lower().endswith(cls.UVZ_SUFFIX):
                        data, out = cls.stream_to_uv(data), out[:-len(cls.UVZ_SUFFIX)]
                    elif out.lower().endswith(cls.XZ_SUFFIX):
                        data, out = lzma.decompress(data), out[:-len(cls.XZ_SUFFIX)]
                    os.makedirs(os.path.dirname(out), exist_ok=True)
                    with open(out, 'wb') as f:
                        f.write(data)
                    stamp = time.mktime(info.date_time + (0, 0, -1))
                    os.utime(out, (stamp, stamp))
            except Exception:
                shutil.rmtree(target, ignore_errors=True)       # nothing half-restored is left behind
                raise
        return target

    @staticmethod
    def read_dad_xz(path):
        """DAD matrix stored as <run>.dad.xz (the compact archive format of the polyphenol calibration runs):
        an lzma-compressed .npz with time_min, wavelength_nm and delta_time_uAU, the spectra in 0.001 mAU as
        differences between consecutive spectra. Returns (time_min, wavelengths_nm, S in mAU, info)."""
        with lzma.open(path, 'rb') as f:
            z = np.load(io.BytesIO(f.read()))
        S = np.cumsum(z['delta_time_uAU'], axis=0, dtype=np.int64) / 1000.0
        t, wl = np.asarray(z['time_min'], dtype=float), np.asarray(z['wavelength_nm'], dtype=float)
        return t, wl, S, {'Source': path, 'Type': 'DAD matrix (.dad.xz)',
                          'Spectra': '%d spectra, %.0f-%.0f nm, step %.1f nm' % (len(t), wl[0], wl[-1], wl[1] - wl[0])}

    def _load_dad_xz(self, path):
        """Open a .dad.xz matrix like the .uv of a .D folder: the matrix goes to the spectra and one trace
        is extracted at 280 nm (4 nm band, no reference) to start from."""
        self._reset_view = True
        try:
            t, wl, S, info = self.read_dad_xz(path)
        except Exception as e:
            messagebox.showerror("Error", "Cannot read %s:\n%s" % (os.path.basename(path), e))
            return
        base = os.path.basename(path)[:-len('.dad.xz')]
        k, name = 2, base
        while name in self.spectra:
            name, k = '%s (%d)' % (base, k), k + 1
        base = name
        self.spectra[base] = {'t': t, 'wl': wl, 'S': S, 'info': info}
        self.var_sp_set = tk.StringVar(value=base)
        self._sp_initial_values(280.0)
        self.open_spectra()
        self._sp_extract()

    def _chemstation_peaks(self, folder, channel):
        """ChemStation peaks for the channel (e.g. 'dad1A.ch') in the .D folder, or []."""
        letter = os.path.splitext(channel)[0][-1].upper()
        number = None
        rep = os.path.join(folder, 'Report.TXT')
        if os.path.isfile(rep):
            with open(rep, encoding='latin-1') as f:
                for m in re.finditer(r'Signal\s+(\d+)\s*:\s*\w+?\d*\s+([A-Z])\b', f.read()):
                    if m.group(2) == letter:
                        number = int(m.group(1))
                        break
        if number is None and 'A' <= letter <= 'Z':
            number = ord(letter) - ord('A') + 1
        path = os.path.join(folder, 'REPORT%02d.CSV' % (number or 0))
        if number and os.path.isfile(path):
            try:
                return self.read_report_csv(path)
            except Exception:
                return []
        return []

    def _free_name(self, name):
        if name not in self.chromatograms:
            return name
        k = 2
        while '%s (%d)' % (name, k) in self.chromatograms:
            k += 1
        return '%s (%d)' % (name, k)

    def _add_trace(self, name, t, y, info, cs_peaks=None, estr=None):
        """Add a trace. `estr` (only for traces extracted from the DAD spectra) holds the parameters
        it was computed with: {'ds', 'l', 'b', 'ref', 'rb'}; selecting it in the list brings them back
        into the panel, and 'Update trace' modifies it."""
        name = self._free_name(name)
        df = pd.DataFrame({'mAU': y}, index=pd.Index(t, name='Time (min)'))
        self.chromatograms[name] = {'df': df, 'info': info, 'peaks': [],
                                    'cs_peaks': cs_peaks or [], 'hidden': False}
        if estr is not None:
            self.chromatograms[name]['estr'] = estr
        return name

    def process_file(self, path):
        """Load a single .ch, a .D folder (all its signals) or a CSV (time;signal)."""
        self._reset_view = True       # new data: the next redraw shows the whole range
        if os.path.isdir(path):
            channels = sorted(f for f in os.listdir(path) if f.lower().endswith('.ch'))
            base = os.path.splitext(os.path.basename(os.path.normpath(path)))[0]
            self._load_uv(path, base)
            self._load_instrument(path, base)
            if base in self.spectra:
                # besides the trace extracted from the DAD spectra, the signals recorded at
                # acquisition (.ch) are loaded, unless unticked in the File menu
                if self.var_include_ch.get():
                    for c in channels:
                        self._load_ch(os.path.join(path, c), '%s %s' % (base, os.path.splitext(c)[0]), path, c)
                self._initial_extraction(base, path, channels)
            elif not channels:
                messagebox.showwarning("Open", "No .ch or .uv file in the folder.")
                return
            else:
                for c in channels:
                    self._load_ch(os.path.join(path, c), '%s %s' % (base, os.path.splitext(c)[0]), path, c)
        elif path.lower().endswith('.zip'):
            self._open_archive(path)
        elif path.lower().endswith('.dad.xz'):
            self._load_dad_xz(path)
        elif path.lower().endswith('.ch'):
            d = os.path.dirname(path)
            base = os.path.splitext(os.path.basename(d))[0] if d.lower().endswith('.d') else ''
            name = os.path.splitext(os.path.basename(path))[0]
            self._load_ch(path, (base + ' ' + name).strip(), d, os.path.basename(path))
        elif path.lower().endswith(('.csv', '.txt')):
            self._load_csv(path)
        else:
            messagebox.showwarning("Open", "Unsupported format: " + os.path.basename(path))

    def _open_archive(self, path):
        """A compressed .D folder (zip made by File > Compress .D folder, or by hand): unpacked into a temporary folder,
        deleted when the program closes, and opened like the .D folder itself."""
        tmp = tempfile.mkdtemp(prefix='hplc_open_')
        try:
            folder = self.restore_d_folder(path, tmp)
        except Exception as e:
            shutil.rmtree(tmp, ignore_errors=True)
            messagebox.showerror("Open", "Cannot open %s:\n%s" % (os.path.basename(path), e))
            return
        self._temp_dirs.append(tmp)
        self.process_file(folder)

    def _load_ch(self, path, name, folder, channel):
        try:
            t, y, info = self.read_ch(path)
        except Exception as e:
            messagebox.showerror("Error", "Cannot read %s:\n%s" % (os.path.basename(path), e))
            return
        info['Source'] = path
        if folder.lower().endswith('.d'):
            self._merge_metadata(info, folder)
        cs_peaks = self._chemstation_peaks(folder, channel) if folder.lower().endswith('.d') else []
        self._add_trace(name, t, y, info, cs_peaks)

    def _load_csv(self, path):
        try:
            df = pd.read_csv(path, sep=None, engine='python', encoding='latin-1', header=None,
                             usecols=[0, 1]).apply(pd.to_numeric, errors='coerce').dropna()
        except Exception as e:
            messagebox.showerror("Error", "Cannot read %s:\n%s" % (os.path.basename(path), e))
            return
        self._add_trace(os.path.splitext(os.path.basename(path))[0], df.iloc[:, 0].to_numpy(),
                       df.iloc[:, 1].to_numpy(), {'Source': path, 'Type': 'CSV (time, signal)'})

    def load_folder_dialog(self):
        d = filedialog.askdirectory(title="Select the ChemStation .D folder")
        if d:
            self.process_file(d)
            self.refresh_view()

    @staticmethod
    def _mb(n):
        return "%.1f MB" % (n / 1e6)

    def _busy_window(self, title):
        """Small window with one line of text while a long job runs; returns (window, progress callback)."""
        w = tk.Toplevel(self.root)
        w.title(title)
        w.transient(self.root)
        w.resizable(False, False)
        label = tk.Label(w, text="", width=64, anchor='w', padx=14, pady=14)
        label.pack()

        def progress(text, done=0, total=1):
            label.config(text="%s  (%d/%d)" % (text[-52:], min(done + 1, total), total))
            w.update_idletasks()
        progress("Starting")
        return w, progress

    def compress_folder_dialog(self):
        """File > Compress .D folder...: one archive that restores the folder exactly (see `compress_d_folder`)."""
        folder = filedialog.askdirectory(title="Select the ChemStation .D folder to compress",
                                         initialdir=getattr(self, 'current_dir', None) or None)
        if not folder:
            return
        folder = os.path.normpath(folder)
        if not os.path.basename(folder).lower().endswith('.d'):
            messagebox.showwarning("Compress", "The folder name does not end in .D: not a ChemStation data folder.")
            return
        zip_path = filedialog.asksaveasfilename(
            title="Save the compressed folder as", defaultextension=".zip", filetypes=[("Zip archive", "*.zip")],
            initialdir=os.path.dirname(folder), initialfile=os.path.basename(folder) + ".zip")
        if not zip_path:
            return
        win, progress = self._busy_window("Compressing " + os.path.basename(folder))
        try:
            report = self.compress_d_folder(folder, zip_path, progress)
        except Exception as e:
            win.destroy()
            messagebox.showerror("Compress", "The folder could not be compressed:\n%s" % e)
            return
        win.destroy()
        text = ("Archive: %s\n%d files, %s -> %s (%.0f%% of the original).\n" % (
            zip_path, report['files'], self._mb(report['raw']), self._mb(report['packed']),
            100.0 * report['packed'] / max(report['raw'], 1)))
        if report['uv_plain']:
            text += "Spectra file(s) stored without the compact form: %s.\n" % ", ".join(
                os.path.basename(p) for p in report['uv_plain'])
        if not report['verified']:
            try:
                os.remove(zip_path)
            except OSError:
                pass
            messagebox.showerror("Compress", text + "\nThe restored folder was NOT identical to the original "
                                 "(%s). The archive was removed and the original folder was not touched." %
                                 ", ".join(report['differences'][:5]))
            return
        text += ("\nChecked: the folder restored from the archive is identical to the original, file by file and "
                 "byte by byte.\n\nDelete the original folder now?\n%s\n(%s; it cannot be undone, the folder can "
                 "be restored from the archive with File > Restore .D folder...)" % (
                     folder, self._mb(report['raw'])))
        if messagebox.askyesno("Compress", text, default='no'):
            try:
                shutil.rmtree(folder)
            except OSError as e:
                messagebox.showerror("Compress", "The original folder could not be deleted:\n%s" % e)

    def restore_folder_dialog(self):
        """File > Restore .D folder...: unpacks an archive made by Compress .D folder, ready for ChemStation."""
        zip_path = filedialog.askopenfilename(title="Select the compressed .D folder",
                                              filetypes=[("Zip archive", "*.zip"), ("All Files", "*.*")])
        if not zip_path:
            return
        dest = filedialog.askdirectory(title="Restore into the folder", initialdir=os.path.dirname(zip_path))
        if not dest:
            return
        win, progress = self._busy_window("Restoring " + os.path.basename(zip_path))
        try:
            target = self.restore_d_folder(zip_path, os.path.normpath(dest), progress)
        except FileExistsError as e:
            win.destroy()
            messagebox.showwarning("Restore", "The folder already exists and is not overwritten:\n%s" % e)
            return
        except Exception as e:
            win.destroy()
            messagebox.showerror("Restore", "The folder could not be restored:\n%s" % e)
            return
        win.destroy()
        messagebox.showinfo("Restore", "Restored:\n%s" % target)

    def load_archive_dialog(self):
        p = filedialog.askopenfilename(title="Open a compressed .D folder",
                                       filetypes=[("Zip archive", "*.zip"), ("All Files", "*.*")])
        if p:
            self.process_file(p)
            self.refresh_view()

    def load_file_dialog(self):
        for p in filedialog.askopenfilenames(title="Open signal",
                                             filetypes=[("Signals", "*.ch *.csv *.txt *.dad.xz *.zip"), ("All Files", "*.*")]):
            self.process_file(p)
        self.refresh_view()

    def handle_drop(self, event):
        for p in self.root.tk.splitlist(event.data):
            self.process_file(p)
        self.refresh_view()

    # ------------------------------------------------------------------ view
    def _selected(self):
        names = list(self.chromatograms)
        return [names[i] for i in self.listbox.curselection() if i < len(names)]

    def refresh_view(self):
        """Update list, table and plot after every change to the data."""
        sel = set(self._selected())
        self.listbox.delete(0, tk.END)
        for i, (n, c) in enumerate(self.chromatograms.items()):
            self.listbox.insert(tk.END, n)
            if c['hidden']:
                self.listbox.itemconfig(i, fg='grey')
            if n in sel:
                self.listbox.selection_set(i)
        if len(self.chromatograms) == 1:
            self.listbox.selection_set(0)
        self._populate_data_table()
        self._redraw()
        self._update_metadata()

    def _redraw(self):
        self._cursor_artists = []
        self._pk_hl = []            # the axes are cleared below, so the highlighted peaks are drawn again at the end
        # ax.clear() puts the axes back in automatic mode and loses the user's zoom at every
        # Hide/Show, Update trace, peaks, etc. If the axis is not automatic (zoom, pan or set_xlim)
        # its limits are kept; with new data (self._reset_view) we start again from the whole range.
        xl, yl = self.ax.get_xlim(), self.ax.get_ylim()
        keep_x = not self.ax.get_autoscalex_on() and not self._reset_view
        keep_y = not self.ax.get_autoscaley_on() and not self._reset_view
        self._reset_view = False
        self.ax.clear()
        for n, c in self.chromatograms.items():
            if c['hidden']:
                continue
            df = c['df']
            self.ax.plot(df.index, df['mAU'], lw=1, label=n)
            col = self.ax.lines[-1].get_color()
            for p in c['peaks']:
                m = (df.index >= p['start']) & (df.index <= p['end'])
                x = df.index[m]
                base = np.interp(x, [p['start'], p['end']], [p['y_start'], p['y_end']])
                if 'fit' in p:      # deconvolution component: its own curve above the group's baseline
                    top = base + self.peak_component(x, p['fit'])
                    self.ax.fill_between(x, base, top, color=col, alpha=0.25, lw=0)
                    self.ax.plot(x, top, color=col, lw=0.7, ls='--')
                else:
                    self.ax.fill_between(x, base, df['mAU'][m], color=col, alpha=0.3, lw=0)
                self.ax.annotate('%.2f' % p['rt'], (p['rt'], p['y_apex']), xytext=(0, 4),
                                 textcoords='offset points', ha='center', fontsize=8, color=col)
            # the sum of the components of each deconvolved group, over the group's baseline: how well they
            # reproduce the trace is read from the gap between this line and the trace
            groups = {}
            for p in c['peaks']:
                if 'fit' in p:
                    groups.setdefault((p['start'], p['end'], p['y_start'], p['y_end']), []).append(p)
            for k, ((t0, t1, y0, y1), comps) in enumerate(groups.items()):
                m = (df.index >= t0) & (df.index <= t1)
                x = df.index[m]
                total = np.interp(x, [t0, t1], [y0, y1]) + sum(self.peak_component(x, q['fit']) for q in comps)
                self.ax.plot(x, total, color='tab:red', lw=1.1, label='Sum of components' if k == 0 else '_nolegend_')
            if self.var_cs_peaks.get():
                for p in c['cs_peaks']:
                    y = np.interp(p['rt'], df.index, df['mAU'])
                    self.ax.plot([p['rt']], [y], marker='v', ms=4, color='red', ls='none')
        self._marker_artists = []
        for t, col in self._visible_markers():
            self._draw_marker(t, col)
        self.ax.set_xlabel("Time (min)")
        self.ax.set_ylabel("Signal (mAU)")
        if any(not l.get_label().startswith('_') for l in self.ax.lines):   # at least one labeled trace
            # fixed position: with 'best' matplotlib recomputes it at every redraw, taking the
            # cursor line into account too, and the legend would jump when the cursor passes over it
            self.ax.legend(loc='upper right')
        if psk is not None:
            psk.style(self.ax, self.fig, set_size=False)
            self.ax.xaxis.label.set_fontsize(14)
            self.ax.yaxis.label.set_fontsize(14)
            self.ax.tick_params(axis='both', labelsize=12)
            leg = self.ax.get_legend()
            if leg is not None:
                for t in leg.get_texts():
                    t.set_fontsize(11)
            self._trim_margins()
        else:
            self.ax.grid(True, linestyle=':', alpha=0.6)
        if keep_x:
            self.ax.set_xlim(xl)
        if keep_y:
            self.ax.set_ylim(yl)
        self._pk_highlight(draw=False)
        self.canvas.draw()

    def _pk_highlight(self, event=None, draw=True):
        """Fills in a strong colour the area of the peaks selected in the peak table (what was integrated: the
        peak down to its baseline, or the deconvolution component above the group's baseline), without touching
        the zoom. The fills carry gid 'pkhl' and stay out of saved figures (`_clean_copy`)."""
        for a in getattr(self, '_pk_hl', []):
            try:
                a.remove()
            except Exception:
                pass
        self._pk_hl = []
        c = self.chromatograms.get(getattr(self, '_pk_trace', None))
        if c is not None and not c['hidden']:
            df = c['df']
            peaks = c['peaks']
            for i in self.tab_peaks.selection():
                if not i.isdigit() or int(i) > len(peaks):
                    continue
                p = peaks[int(i) - 1]
                m = (df.index >= p['start']) & (df.index <= p['end'])
                x = df.index[m]
                base = np.interp(x, [p['start'], p['end']], [p['y_start'], p['y_end']])
                top = base + self.peak_component(x, p['fit']) if 'fit' in p else df['mAU'][m].values
                self._pk_hl.append(self.ax.fill_between(x, base, top, facecolor='gold', edgecolor='darkorange',
                                                        alpha=0.85, lw=1.0, zorder=3, gid='pkhl'))
        if draw:
            self.canvas.draw_idle()

    def _trim_margins(self, event=None):
        """Reset the margins + tight_layout: with enlarged fonts the Y axis title
        would end up outside the canvas, and the margins are fractions (they change on resize)."""
        if not self.chromatograms or psk is None:
            return
        try:
            self.fig.subplots_adjust(left=0.125, right=0.9, bottom=0.11, top=0.88,
                                     wspace=0.2, hspace=0.2)
            self.fig.tight_layout()
        except Exception:
            pass

    def _populate_data_table(self):
        self.table.delete(*self.table.get_children())
        if not self.chromatograms:
            self.table['columns'] = ()
            return
        tab = pd.concat([c['df']['mAU'].rename(n) for n, c in self.chromatograms.items()], axis=1)
        tab.index = tab.index.round(4)
        tab = tab.sort_index().round(4)
        cols = ['Time (min)'] + list(tab.columns)
        self.table['columns'] = cols
        for c in cols:
            self.table.heading(c, text=c)
            self.table.column(c, width=90 if c == 'Time (min)' else 110, stretch=False)
        for t, row in zip(tab.index, tab.itertuples(index=False)):
            self.table.insert('', tk.END, values=[t] + ['' if pd.isna(v) else v for v in row])

    def _copy_data_table(self, event=None):
        sel = self.table.selection()
        if not sel:
            return 'break'
        rows = ['\t'.join(self.table['columns'])]
        rows += ['\t'.join(str(v) for v in self.table.item(i, 'values')) for i in sel]
        self.root.clipboard_clear()
        self.root.clipboard_append('\n'.join(rows))
        return 'break'

    def _select_all_table(self, event=None):
        self.table.selection_set(self.table.get_children())
        return 'break'

    def _update_metadata(self):
        self.meta.config(state='normal')
        self.meta.delete('1.0', tk.END)
        for n in self._selected():
            c = self.chromatograms[n]
            self.meta.insert(tk.END, '== %s\n' % n)
            # the most used information first (sample, method, column, injection), then the rest
            first_keys = ('Sample', 'Date', 'Method', 'ChemStation', 'Column (ChemStation)', 'Col. size (ChemStation)',
                          'Column', 'Column size', 'Inj Volume', 'Location', 'Signal')   # the last two: older sessions
            order = [k for k in first_keys if k in c['info']] + [k for k in c['info'] if k not in first_keys]
            for k in order:
                self.meta.insert(tk.END, '%-23s %s\n' % (k, c['info'][k]))
            df = c['df']
            self.meta.insert(tk.END, '%-23s %d (%.2f - %.2f min)\n' % (
                'Points', len(df), df.index[0], df.index[-1]))
            if c['cs_peaks']:
                self.meta.insert(tk.END, '%-23s %d\n' % ('ChemStation peaks', len(c['cs_peaks'])))
        self.meta.config(state='disabled')
        # the selected sample name (or names) also appears in the window title
        samples = []
        for n in self._selected():
            c = self.chromatograms[n]['info'].get('Sample')
            if c and c not in samples:
                samples.append(c)
        self.root.title("HPLC Manager" + (" - " + ", ".join(samples) if samples else ""))

    # ------------------------------------------------------------------ cursor
    def on_mouse_move(self, event):
        self._clear_cursor()
        if event.inaxes is not self.ax or event.xdata is None:
            return
        vis = [(n, c['df']) for n, c in self.chromatograms.items() if not c['hidden']]
        if not vis:
            return
        x = event.xdata
        rows = ['t = %.3f min' % x]
        for n, df in vis:
            rows.append('%s: %.2f mAU' % (n, np.interp(x, df.index, df['mAU'])))
        # the values box sits at the top right under the legend, anchored to its right
        # edge: its position does not depend on the cursor, only the content changes
        y_top = 0.98
        leg = self.ax.get_legend()
        if leg is not None:
            bb = leg.get_window_extent(self.canvas.get_renderer())
            y_top = self.ax.transAxes.inverted().transform((bb.x0, bb.y0))[1] - 0.015
        self._cursor_artists.append(self.ax.axvline(x, color='grey', lw=0.8, ls=':', zorder=1))
        self._cursor_artists.append(self.ax.text(
            0.98, y_top, '\n'.join(rows), transform=self.ax.transAxes, va='top', ha='right',
            fontsize=9, zorder=6, bbox=dict(boxstyle='round', fc='white', ec='grey', alpha=0.85)))
        self.canvas.draw_idle()

    def on_mouse_leave(self, event):
        self._clear_cursor()
        self.canvas.draw_idle()

    def _clear_cursor(self):
        for a in self._cursor_artists:
            try:
                a.remove()
            except Exception:
                pass
        self._cursor_artists = []

    # ------------------------------------------------------------------ list handling
    def remove_selected(self):
        for n in self._selected():
            del self.chromatograms[n]
        self.refresh_view()

    def clear_all(self):
        self._reset_view = True
        self.chromatograms.clear()
        self.spectra.clear()
        self.instrument.clear()
        self._instr_close()
        self._sp_close_window()
        self._sp_live.clear()
        self._dirty = False
        for w in self.f_tool_host.winfo_children():
            w.destroy()
        self.refresh_view()

    def hide_selected(self):
        for n in self._selected():
            self.chromatograms[n]['hidden'] = True
        self.refresh_view()

    def show_selected(self):
        for n in self._selected():
            self.chromatograms[n]['hidden'] = False
        self.refresh_view()

    def hide_others(self):
        """Only the selected traces stay on the plot (shown if they were hidden); all the others are hidden.
        With nothing selected nothing changes, so that one click cannot empty the plot."""
        sel = set(self._selected())
        if not sel:
            return
        for n, c in self.chromatograms.items():
            c['hidden'] = n not in sel
        self.refresh_view()

    def show_all(self):
        for c in self.chromatograms.values():
            c['hidden'] = False
        self.refresh_view()

    def export_csv(self):
        if not self.chromatograms:
            return
        p = filedialog.asksaveasfilename(defaultextension='.csv', filetypes=[("CSV", "*.csv")])
        if not p:
            return
        tab = pd.concat([c['df']['mAU'].rename(n) for n, c in self.chromatograms.items()], axis=1)
        tab.sort_index().to_csv(p, sep=';', na_rep='', encoding='latin-1')
        self._dirty = False

    # ------------------------------------------------------------------ tool: peaks
    def _single_selection(self, title):
        sel = self._selected()
        if len(sel) != 1:
            messagebox.showinfo(title, "Select a single chromatogram in the list.")
            return None
        return sel[0]

    @staticmethod
    def quantify(area, flow, epsilon, path_mm, injection, molar_mass=None):
        """Amount of analyte under a peak (Beer-Lambert integrated over the peak):
        n = flow * area / (epsilon * path), c = n / injected volume.

        area in mAU*s, flow in mL/min, epsilon in L/(mol*cm), path_mm in mm, injection in uL,
        molar_mass in g/mol (optional). Returns {'moles', 'conc_uM', 'mass_ng' (None without
        the molar mass)}; conc_uM is the concentration in the injected solution."""
        values = (flow, epsilon, path_mm, injection) + (() if molar_mass is None else (molar_mass,))
        if not all(v > 0 and np.isfinite(v) for v in values):
            raise ValueError("Epsilon, cell path, flow, injected volume and molar mass must be positive.")
        moles = (flow / 60000.0) * (area / 1000.0) / (epsilon * path_mm / 10.0)
        return {'moles': moles, 'conc_uM': moles / (injection * 1e-6) * 1e6,
                'mass_ng': None if molar_mass is None else moles * molar_mass * 1e9}

    @staticmethod
    def _leading_number(info, *keys):
        """The number at the start of the first of `keys` found in the metadata, as text ('' if none)."""
        for k in keys:
            m = re.match(r'\s*([\d.]+)', str(info.get(k, '')))
            if m:
                return '%g' % float(m.group(1))
        return ''

    def open_peaks(self):
        f = self._open_tool_panel("Peaks")
        if not HAS_SCIPY:
            tk.Label(f, text="scipy not installed: peak detection not available.").pack()
            return
        # which trace the table belongs to, and at which wavelength it was recorded or extracted
        self._pk_trace_label = tk.Label(f, text="Select one trace in the list.", justify='left', anchor='w',
                                        font=('Segoe UI', 9, 'bold'), wraplength=360)
        self._pk_trace_label.grid(row=0, column=0, columnspan=3, sticky='w', pady=(0, 4))
        self.var_prom = tk.StringVar(value='5')
        self.var_tmin = tk.StringVar(value='')
        self.var_tmax = tk.StringVar(value='')
        for r, (txt, var) in enumerate((("Min prominence (mAU):", self.var_prom),
                                        ("From (min):", self.var_tmin), ("To (min):", self.var_tmax))):
            tk.Label(f, text=txt).grid(row=r + 1, column=0, sticky='w')
            tk.Entry(f, textvariable=var, width=8).grid(row=r + 1, column=1, padx=4)
        if not hasattr(self, 'var_pk_autodc'):
            self.var_pk_autodc = tk.BooleanVar(value=False)        # kept when the panel is reopened
        tk.Checkbutton(f, text="Deconvolve overlapping peaks", variable=self.var_pk_autodc, justify='left',
                       wraplength=130).grid(row=1, column=2, rowspan=3, sticky='w', padx=(8, 0))
        tk.Button(f, text="Detect & integrate", command=self._pk_apply).grid(row=4, column=0, columnspan=2, pady=3)
        tk.Button(f, text="Clear peaks", command=self._pk_clear).grid(row=4, column=2)
        cols = ('n', 'rt', 'h', 'area', 'pct', 'conc', 'match', 'ident')
        self.tab_peaks = ttk.Treeview(f, columns=cols, show='headings', height=12)
        # the numeric columns are as wide as their header or values need; the Library column takes what is left of
        # the panel, so widening the right panel (drag the divider next to the plot) shows the whole name of the
        # best match; the label under the buttons gives the three best in full for the selected peak
        for c, t, w in (('n', '#', 26), ('rt', 'RT', 46), ('h', 'Height', 50),
                        ('area', 'Area (mAU*s)', 80), ('pct', 'Area %', 46), ('conc', 'c (\u00b5M)', 42),
                        ('match', 'Match %', 54), ('ident', 'Library', 120)):
            self.tab_peaks.heading(c, text=t)
            self.tab_peaks.column(c, width=w, minwidth=w if c != 'ident' else 60, stretch=(c == 'ident'),
                                  anchor='w' if c == 'ident' else 'e')
        f.columnconfigure(2, weight=1)      # the table follows the width of the panel
        self.tab_peaks.grid(row=6, column=0, columnspan=3, sticky='ew', pady=3)
        fb = tk.Frame(f)
        fb.grid(row=7, column=0, columnspan=3, sticky='w')
        tk.Button(fb, text="Copy table", command=self._pk_copy).pack(side=tk.LEFT)
        tk.Button(fb, text="Export CSV", command=self.export_peaks).pack(side=tk.LEFT, padx=4)
        tk.Button(fb, text="Identify peaks", command=self._pk_identify).pack(side=tk.LEFT)
        # the library is the one of the spectra window (same state, `_lib_init`): choosing it here or there
        # changes both, and the label under the button always shows the folder in use
        self._lib_init()
        fl = tk.Frame(f)
        fl.grid(row=5, column=0, columnspan=3, sticky='w', pady=(2, 0))
        self._pk_lib_info = tk.Label(fl, text="", justify='left', anchor='w', wraplength=300)
        self._pk_lib_info.pack(side=tk.LEFT)
        tk.Button(fl, text="Select...", command=self._choose_library).pack(side=tk.LEFT, padx=6)
        self._lib_show_info()
        tk.Label(f, text="Baseline: straight line between the peak bases.\n* = component of a deconvolution."
                         "\nRed triangles: ChemStation peaks.\nDouble click: library candidates of the peak.",
                 justify='left', fg='grey30').grid(row=10, column=0, columnspan=3, sticky='w')
        self.tab_peaks.bind('<<TreeviewSelect>>', self._pk_show_quant)
        self.tab_peaks.bind('<<TreeviewSelect>>', self._pk_highlight, add='+')
        self.tab_peaks.bind('<Double-1>', self._pk_open_matches)
        self._build_deconvolution_panel(f)
        self._build_quant_panel(f)
        self._pk_trace = None
        sel = self._selected()
        if len(sel) == 1:
            self._pk_fill(sel[0])

    def _build_deconvolution_panel(self, f):
        """Fields of the deconvolution of a group of overlapping peaks, below the peak table."""
        d = tk.LabelFrame(f, text="Deconvolution (overlapping peaks)")
        d.grid(row=8, column=0, columnspan=3, sticky='ew', pady=(6, 2))
        if not hasattr(self, 'var_dc_t0'):
            self.var_dc_t0, self.var_dc_t1 = tk.StringVar(), tk.StringVar()     # kept when the panel is reopened
            self.var_dc_n = tk.StringVar()
            self.var_dc_shape = tk.StringVar(value=self.DECONV_SHAPES[0][0])
        tk.Label(d, text="Group from / to (min):").grid(row=0, column=0, sticky='w')
        tk.Entry(d, textvariable=self.var_dc_t0, width=8).grid(row=0, column=1, padx=2)
        tk.Entry(d, textvariable=self.var_dc_t1, width=8).grid(row=0, column=2, padx=2)
        tk.Label(d, text="Peaks (empty = maxima):").grid(row=1, column=0, sticky='w')
        tk.Spinbox(d, textvariable=self.var_dc_n, from_=1, to=12, width=6).grid(row=1, column=1, padx=2, sticky='w')
        tk.Label(d, text="Shape:").grid(row=2, column=0, sticky='w')
        ttk.Combobox(d, textvariable=self.var_dc_shape, values=[s[0] for s in self.DECONV_SHAPES],
                     state='readonly', width=14).grid(row=2, column=1, columnspan=2, padx=2, sticky='w')
        tk.Button(d, text="Deconvolve", command=self._pk_deconvolve).grid(row=3, column=0, columnspan=3, pady=3)
        self.lbl_deconv = tk.Label(d, text="From and To just outside the group, where the trace is back on\n"
                                           "its baseline: the baseline is the straight line between them.",
                                   justify='left', fg='grey30', wraplength=360)
        self.lbl_deconv.grid(row=4, column=0, columnspan=3, sticky='w')

    # shapes of the deconvolution: label in the panel, key stored with the peak
    DECONV_SHAPES = (("EMG (tailing)", 'emg'), ("Gaussian", 'gauss'))

    @staticmethod
    def peak_component(t, fit):
        """Curve (mAU, above the baseline) of one deconvolution component at times `t` (min).
        'emg' = exponentially modified Gaussian (a Gaussian convolved with an exponential tail, the usual
        shape of a chromatographic peak); 'gauss' = Gaussian. `fit['area']` is in mAU*min."""
        from scipy.stats import exponnorm, norm
        t = np.asarray(t, dtype=float)
        if fit['shape'] == 'emg':
            return fit['area'] * exponnorm.pdf(t, fit['tau'] / fit['sigma'], loc=fit['mu'], scale=fit['sigma'])
        return fit['area'] * norm.pdf(t, loc=fit['mu'], scale=fit['sigma'])

    @classmethod
    def deconvolve(cls, t, y, t0, t1, n_peaks=None, shape='emg'):
        """Split a group of overlapping peaks between t0 and t1 (min) into `n_peaks` components.

        Baseline: the straight line between the mean of the first three and of the last three points of
        the interval (so t0 and t1 must fall where the trace is back on its baseline). Components: EMG
        with one tail time tau shared by all (the tail comes from the column and the cell, the same for
        neighbouring peaks; a free tau per peak makes the fit ambiguous) or Gaussians; each has its own
        area, centre and width. Starting centres: the maxima of the smoothed group (also the count when
        n_peaks is None); each further component starts where the residual of the previous fit is
        largest, which is how a shoulder is picked up. Least squares (scipy).
        Returns {'peaks': [peak dicts like _pk_apply's, plus 'fit'], 'maxima', 'rms', 'r2', 'tau'};
        ValueError, in words, if the interval or the count cannot be used."""
        from scipy.optimize import least_squares
        t, y = np.asarray(t, dtype=float), np.asarray(y, dtype=float)
        if t1 < t0:
            t0, t1 = t1, t0
        m = (t >= t0) & (t <= t1)
        tt, yy = t[m], y[m]
        if len(tt) < 15:
            raise ValueError("The interval %g-%g min holds %d points: at least 15 are needed." % (t0, t1, len(tt)))
        dt = float(np.median(np.diff(tt)))
        span = float(tt[-1] - tt[0])
        y0, y1 = float(yy[:3].mean()), float(yy[-3:].mean())
        base = y0 + (y1 - y0) * (tt - tt[0]) / span
        yb = yy - base
        ys = savgol_filter(yb, 9, 2)
        noise = 1.4826 * float(np.median(np.abs(np.diff(yb, 2)))) / np.sqrt(6.0)
        idx, _ = find_peaks(ys, prominence=max(5 * noise, 0.01 * float(ys.max())))
        if len(idx) == 0:
            raise ValueError("No peak above the baseline between %g and %g min." % (t0, t1))
        n = int(n_peaks) if n_peaks else len(idx)
        if n < 1 or n > 12:
            raise ValueError("The number of peaks must be between 1 and 12.")
        if len(tt) < 4 * n + 2:
            raise ValueError("Too few points for %d peaks in this interval." % n)

        def model(p, k, x=tt):
            out = np.zeros_like(x)
            for i in range(k):
                fit = {'shape': shape, 'area': p[3 * i], 'mu': p[3 * i + 1], 'sigma': p[3 * i + 2],
                       'tau': p[-1] if shape == 'emg' else None}
                out += cls.peak_component(x, fit)
            return out

        def fit(centers):
            k = len(centers)
            s0 = min(span / (4 * k), 0.05)
            p0, lo, hi = [], [], []
            for c in centers:
                h = max(float(np.interp(c, tt, ys)), 1e-6)
                p0 += [h * s0 * np.sqrt(2 * np.pi), c, s0]
                lo += [0.0, tt[0], dt]
                hi += [np.inf, tt[-1], span / 2]
            if shape == 'emg':
                p0 += [s0]
                lo += [dt * 0.05]
                hi += [span]
            r = least_squares(lambda p: model(p, k) - yb, p0, bounds=(lo, hi), x_scale='jac')
            return r.x

        order = idx[np.argsort(ys[idx])[::-1]]
        centers = sorted(float(c) for c in tt[order[:n]])
        p = fit(centers)
        while len(centers) < n:
            res = savgol_filter(yb - model(p, len(centers)), 9, 2)
            centers = sorted([float(p[3 * i + 1]) for i in range(len(centers))] + [float(tt[int(np.argmax(res))])])
            p = fit(centers)
        resid = yb - model(p, n)
        fine = np.linspace(tt[0], tt[-1], 20 * len(tt))
        peaks = []
        for i in range(n):
            f = {'shape': shape, 'area': float(p[3 * i]), 'mu': float(p[3 * i + 1]), 'sigma': float(p[3 * i + 2]),
                 'tau': float(p[-1]) if shape == 'emg' else None, 't0': float(tt[0]), 't1': float(tt[-1]),
                 'y0': y0, 'y1': y1}
            comp = cls.peak_component(fine, f)
            k = int(np.argmax(comp))
            rt = float(fine[k])
            b_rt = y0 + (y1 - y0) * (rt - tt[0]) / span
            peaks.append({'rt': rt, 'height': float(comp[k]), 'area': f['area'] * 60.0,   # mAU*min -> mAU*s
                          'start': float(tt[0]), 'end': float(tt[-1]), 'y_start': y0, 'y_end': y1,
                          'y_apex': b_rt + float(comp[k]), 'fit': f})
        peaks.sort(key=lambda q: q['rt'])
        ss = float(np.sum((yb - yb.mean()) ** 2)) or 1.0
        return {'peaks': peaks, 'maxima': len(idx), 'rms': float(np.sqrt(np.mean(resid ** 2))),
                'r2': 1.0 - float(np.sum(resid ** 2)) / ss, 'tau': float(p[-1]) if shape == 'emg' else None}

    def _pk_deconvolve(self):
        """Deconvolve the group typed in the panel on the selected trace: its components replace the
        peaks of the table that fall in the interval; the other peaks stay."""
        n = self._single_selection("Deconvolution")
        if n is None:
            return
        try:
            t0 = float(self.var_dc_t0.get().replace(',', '.'))
            t1 = float(self.var_dc_t1.get().replace(',', '.'))
            count = self.var_dc_n.get().strip()
            count = int(float(count)) if count else None
        except ValueError:
            messagebox.showerror("Deconvolution", "Enter the interval (from / to, in min) and, if wanted, "
                                 "the number of peaks.")
            return
        shape = dict(self.DECONV_SHAPES).get(self.var_dc_shape.get(), 'emg')
        c = self.chromatograms[n]
        df = c['df']
        try:
            r = self.deconvolve(df.index.to_numpy(), df['mAU'].to_numpy(), t0, t1, count, shape)
        except ValueError as e:
            messagebox.showerror("Deconvolution", str(e))
            return
        lo, hi = min(t0, t1), max(t0, t1)
        peaks = [p for p in c['peaks'] if not lo <= p['rt'] <= hi] + r['peaks']
        peaks.sort(key=lambda p: p['rt'])
        tot = sum(p['area'] for p in peaks) or 1.0
        for k, p in enumerate(peaks, 1):
            p['n'] = k
            p['pct'] = 100.0 * p['area'] / tot
        c['peaks'] = peaks
        self._pk_fill(n)
        self._redraw()
        text = "%d components (%d maxima in the group), %s; residual rms %.3g mAU, R² %.5f." % (
            len(r['peaks']), r['maxima'], self.var_dc_shape.get(), r['rms'], r['r2'])
        if r['tau'] is not None:
            text += "\nTail time (shared): %.3g min." % r['tau']
        text += "\nGroup area %.4g mAU*s." % sum(p['area'] for p in r['peaks'])
        self.lbl_deconv.config(text=text, fg='black')

    def _build_quant_panel(self, f):
        """Fields of the concentration calculation, below the peak table."""
        q = tk.LabelFrame(f, text="Concentration (Beer-Lambert)")
        q.grid(row=9, column=0, columnspan=3, sticky='ew', pady=(6, 2))
        if not hasattr(self, 'var_q_eps'):
            self.var_q_eps = tk.StringVar()       # kept when the panel is reopened
            self.var_q_mw = tk.StringVar()
        self.var_q_path, self.var_q_flow, self.var_q_inj = tk.StringVar(), tk.StringVar(), tk.StringVar()
        for r, (txt, var) in enumerate((("Epsilon (L/mol/cm):", self.var_q_eps),
                                        ("Molar mass (g/mol, optional):", self.var_q_mw),
                                        ("Cell path (mm):", self.var_q_path),
                                        ("Flow (mL/min):", self.var_q_flow),
                                        ("Injected volume (\u00b5L):", self.var_q_inj))):
            tk.Label(q, text=txt).grid(row=r, column=0, sticky='w')
            e = tk.Entry(q, textvariable=var, width=10)
            e.grid(row=r, column=1, padx=4)
            e.bind('<Return>', lambda ev: self._pk_quantify())
        tk.Button(q, text="Calculate for selected peaks", command=self._pk_quantify).grid(
            row=5, column=0, columnspan=2, pady=3)
        self.lbl_quant = tk.Label(q, text="Select one or more peaks in the table. Epsilon must refer to the\n"
                                          "wavelength of the trace and to the mobile phase.",
                                  justify='left', fg='grey30', wraplength=360)
        self.lbl_quant.grid(row=6, column=0, columnspan=2, sticky='w')

    def _pk_quantify(self):
        n = self._single_selection("Concentration")
        if n is None:
            return
        if n != self._pk_trace:
            self._pk_fill(n)
        rows = [int(i) for i in self.tab_peaks.selection()]
        if not rows:
            messagebox.showinfo("Concentration", "Select one or more peaks in the table.")
            return
        c = self.chromatograms[n]
        if '_norm' in n or 'Normalized' in str(c['info'].get('Processing', '')):
            messagebox.showerror("Concentration", "A normalized trace is no longer in mAU: "
                                 "select the original trace.")
            return

        def number(var):
            return float(var.get().strip().replace(',', '.'))

        try:
            eps, path, flow, inj = (number(v) for v in (self.var_q_eps, self.var_q_path,
                                                        self.var_q_flow, self.var_q_inj))
            mw = number(self.var_q_mw) if self.var_q_mw.get().strip() else None
        except ValueError:
            messagebox.showerror("Concentration", "Enter numeric values for epsilon, cell path, flow and "
                                 "injected volume (molar mass is optional).")
            return
        try:
            results = {k: self.quantify(c['peaks'][k - 1]['area'], flow, eps, path, inj, mw) for k in rows}
        except ValueError as e:
            messagebox.showerror("Concentration", str(e))
            return
        for k, r in results.items():
            c['peaks'][k - 1]['quant'] = dict(r, epsilon=eps, path_mm=path, flow=flow, injection=inj,
                                              molar_mass=mw)
        self._dirty = True
        self._pk_fill(n)
        self.tab_peaks.selection_set([str(k) for k in rows])
        self._pk_show_quant()

    def _pk_show_quant(self, event=None):
        """Result of the selected peaks, under the fields; the epsilon used for a single peak
        goes back into the fields."""
        if self._pk_trace not in self.chromatograms:
            return
        peaks = self.chromatograms[self._pk_trace]['peaks']
        chosen = [peaks[int(i) - 1] for i in self.tab_peaks.selection() if int(i) <= len(peaks)]
        done = [p for p in chosen if 'quant' in p]
        if not done:
            return
        if len(chosen) == 1:
            q = done[0]['quant']
            self.var_q_eps.set('%g' % q['epsilon'])
            self.var_q_mw.set('' if q['molar_mass'] is None else '%g' % q['molar_mass'])
        lines = []
        for p in done:
            q = p['quant']
            text = 'Peak %d (%.3f min): %.4g mol, %.4g \u00b5M' % (p['n'], p['rt'], q['moles'], q['conc_uM'])
            if q['mass_ng'] is not None:
                text += ', %.4g ng injected' % q['mass_ng']
            if p.get('y_apex', 0) > 1000:
                text += '\n   apex above 1000 mAU: linearity to be checked'
            lines.append(text)
        self.lbl_quant.configure(text='\n'.join(lines), fg='black')

    def _pk_apply(self):
        n = self._single_selection("Peaks")
        if n is None:
            return
        try:
            prom = float(self.var_prom.get().replace(',', '.'))
            tmin = float(self.var_tmin.get().replace(',', '.')) if self.var_tmin.get().strip() else None
            tmax = float(self.var_tmax.get().replace(',', '.')) if self.var_tmax.get().strip() else None
        except ValueError:
            messagebox.showerror("Peaks", "Invalid numeric values.")
            return
        df = self.chromatograms[n]['df']
        t, y = df.index.to_numpy(), df['mAU'].to_numpy()
        peaks = self.integrate_peaks(t, y, prom, tmin, tmax)
        notes = []
        if getattr(self, 'var_pk_autodc', None) is not None and self.var_pk_autodc.get():
            peaks, notes = self.deconvolve_groups(t, y, peaks)
        tot = sum(p['area'] for p in peaks) or 1.0
        for k, p in enumerate(peaks, 1):
            p['n'] = k
            p['pct'] = 100.0 * p['area'] / tot
        self.chromatograms[n]['peaks'] = peaks
        self._pk_fill(n)
        self._redraw()
        if getattr(self, 'var_pk_autodc', None) is not None and self.var_pk_autodc.get():
            self.lbl_deconv.config(text="\n".join(self.auto_deconv_report(notes)), fg='black')

    DECONV_AUTO_VALLEY = 0.10      # valley above the baseline, as a fraction of the smaller peak: one group
    DECONV_AUTO_MIN_R2 = 0.99      # a group whose fit is worse keeps the valley-to-valley integration
    DECONV_AUTO_GAIN = 0.5         # one component more than peaks detected (a hidden shoulder) is taken if the residual
    DECONV_AUTO_MIN_SHARE = 0.05   # rms falls to this fraction or less, and every component has this share of the area

    @staticmethod
    def integrate_peaks(t, y, prom, tmin=None, tmax=None):
        """Peaks of a trace as `_pk_apply` lists them (no 'n' / 'pct' yet), integrated valley to valley."""
        idx, _ = find_peaks(y, prominence=prom)
        # peak bases = local minima nearest to the apex (on a slightly smoothed
        # copy, so as not to stop on noise). scipy's 'left_bases' can reach
        # back to the start of the chromatogram for a tall peak and are not suitable for integration.
        ys = savgol_filter(y, 7, 2) if len(y) > 7 else y
        peaks = []
        for i in idx:
            if (tmin is not None and t[i] < tmin) or (tmax is not None and t[i] > tmax):
                continue
            j = max(i - 3, 0) + int(np.argmax(ys[max(i - 3, 0):i + 4]))   # apex of the smoothed curve
            l = j
            while l > 0 and ys[l - 1] <= ys[l]:
                l -= 1
            r = j
            while r < len(y) - 1 and ys[r + 1] <= ys[r]:
                r += 1
            tt, yy = t[l:r + 1], y[l:r + 1]
            base = np.linspace(yy[0], yy[-1], len(yy))
            area = float(np.trapezoid(yy - base, tt)) * 60.0   # mAU*min -> mAU*s
            # RT at the vertex of the parabola through the 3 points around the apex
            rt = t[i]
            if 0 < i < len(t) - 1:
                a, b_, c = y[i - 1], y[i], y[i + 1]
                den = a - 2 * b_ + c
                if den != 0:
                    rt = t[i] + 0.5 * (a - c) / den * (t[i + 1] - t[i])
            peaks.append({'rt': float(rt), 'height': float(y[i] - base[i - l]), 'area': area,
                           'start': float(tt[0]), 'end': float(tt[-1]), 'y_start': float(yy[0]),
                           'y_end': float(yy[-1]), 'y_apex': float(y[i])})
        return peaks

    @staticmethod
    def unresolved_groups(t, y, peaks, valley_fraction=0.10):
        """Groups of neighbouring peaks (lists of the peak dicts, by retention time) that are not resolved:
        the lowest point between two apexes stays above the baseline line (start of the first peak to end of
        the second) by at least `valley_fraction` of the smaller peak's height above that line. Peaks that
        already carry a deconvolution fit are left alone."""
        t, y = np.asarray(t, dtype=float), np.asarray(y, dtype=float)
        order = sorted(peaks, key=lambda p: p['rt'])
        dt = float(np.median(np.diff(t)))
        groups, cur = [], []
        for pa, pb in zip(order, order[1:]):
            link = False
            if 'fit' not in pa and 'fit' not in pb and pb['start'] - pa['end'] <= 3 * dt \
                    and pb['end'] > pa['start']:
                m = (t >= pa['rt']) & (t <= pb['rt'])
                if m.sum() >= 3:
                    k = int(np.argmin(y[m]))
                    tv, yv = float(t[m][k]), float(y[m][k])
                    x0, x1, y0, y1 = pa['start'], pb['end'], pa['y_start'], pb['y_end']

                    def base(x):
                        return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
                    small = min(pa['y_apex'] - base(pa['rt']), pb['y_apex'] - base(pb['rt']))
                    link = small > 0 and yv - base(tv) >= valley_fraction * small
            if link:
                if not cur:
                    cur = [pa]
                cur.append(pb)
            elif cur:
                groups.append(cur)
                cur = []
        if cur:
            groups.append(cur)
        return groups

    @classmethod
    def deconvolve_groups(cls, t, y, peaks, shape='emg', valley_fraction=None, min_r2=None):
        """Deconvolve every unresolved group of `peaks` (`unresolved_groups`) on its own: the interval is the
        group's extent plus half of it on each side (not into the neighbouring peaks), then `deconvolve` with one
        component per peak detected (more would invent peaks in noise or in a gradient hump).
        A group whose fit has R² below `min_r2` (or cannot be fitted) keeps its valley-to-valley peaks.
        Returns (peaks, notes): the list with the accepted groups replaced by their components, and one
        {'t0', 't1', 'peaks': n detected, 'n': n components, 'r2', 'accepted', 'reason'} per group."""
        valley_fraction = cls.DECONV_AUTO_VALLEY if valley_fraction is None else valley_fraction
        min_r2 = cls.DECONV_AUTO_MIN_R2 if min_r2 is None else min_r2
        t = np.asarray(t, dtype=float)
        order = sorted(peaks, key=lambda p: p['rt'])
        notes, replaced = [], {}
        for g in cls.unresolved_groups(t, y, order, valley_fraction):
            first, last = g[0], g[-1]
            margin = 0.5 * (last['end'] - first['start'])
            t0, t1 = first['start'] - margin, last['end'] + margin
            before = [p['end'] for p in order if p['rt'] < first['rt'] and p not in g]
            after = [p['start'] for p in order if p['rt'] > last['rt'] and p not in g]
            t0 = max([t0, float(t[0])] + before[-1:])
            t1 = min([t1, float(t[-1])] + after[:1])
            note = {'t0': t0, 't1': t1, 'peaks': len(g), 'n': 0, 'r2': None, 'accepted': False, 'reason': ''}
            try:
                r = cls.deconvolve(t, y, t0, t1, min(len(g), 12), shape)    # one component per peak detected
            except ValueError as e:
                note['reason'] = str(e)
            else:
                # a hidden peak (shoulder) has no maximum of its own, so the detection misses it: one more
                # component is accepted if it clearly improves the fit and none of them is negligible
                if len(g) < 12:
                    try:
                        r1 = cls.deconvolve(t, y, t0, t1, len(g) + 1, shape)
                    except ValueError:
                        r1 = None
                    if r1 is not None and r1['rms'] <= cls.DECONV_AUTO_GAIN * r['rms']:
                        total = sum(q['area'] for q in r1['peaks']) or 1.0
                        if min(q['area'] for q in r1['peaks']) >= cls.DECONV_AUTO_MIN_SHARE * total:
                            note['rms_before'] = r['rms']
                            r = r1
                note.update(n=len(r['peaks']), r2=r['r2'], rms=r['rms'])
                if r['r2'] >= min_r2:
                    note['accepted'] = True
                    for p in g:
                        replaced[id(p)] = r['peaks'] if p is first else []
                else:
                    note['reason'] = "R² %.4f below %.2f" % (r['r2'], min_r2)
            notes.append(note)
        out = []
        for p in order:
            out.extend(replaced.get(id(p), [p]))
        return out, notes

    @staticmethod
    def auto_deconv_report(notes):
        """Text under the deconvolution fields for the result of `deconvolve_groups`."""
        if not notes:
            return ["Overlapping peaks: none found."]
        lines = []
        for k, n in enumerate(notes, 1):
            if n['accepted']:
                lines.append("Group %d (%.2f-%.2f min): %d peaks deconvolved into %d components, R² %.4f." % (
                    k, n['t0'], n['t1'], n['peaks'], n['n'], n['r2']))
                if n['n'] > n['peaks']:
                    lines.append("  A hidden peak was added: the residual fell from %.3g to %.3g mAU (rms)." % (
                        n['rms_before'], n['rms']))
            else:
                lines.append("Group %d (%.2f-%.2f min): %d peaks, not deconvolved (%s); valley-to-valley "
                             "integration kept." % (k, n['t0'], n['t1'], n['peaks'], n['reason']))
        return lines

    def _pk_fill(self, n):
        info = self.chromatograms[n]['info']
        if n != self._pk_trace:       # another trace: its own flow, volume and cell
            self.var_q_flow.set(self._leading_number(info, 'Flow', 'Start Flow'))
            self.var_q_inj.set(self._leading_number(info, 'Actual Inj Volume', 'Inj Volume'))
            cell = self._leading_number(info, 'Cell path length')
            if cell:
                self.var_q_path.set(cell)
        self._pk_trace = n
        self._pk_trace_label.config(text="Trace: %s\nWavelength: %s" % (
            n, self.signal_description(info, self.chromatograms[n].get('estr'))))
        self.tab_peaks.delete(*self.tab_peaks.get_children())
        for p in self.chromatograms[n]['peaks']:
            self.tab_peaks.insert('', tk.END, iid=str(p['n']), values=(
                '%d*' % p['n'] if 'fit' in p else p['n'], '%.3f' % p['rt'], '%.2f' % p['height'], '%.2f' % p['area'], '%.2f' % p['pct'],
                '%.4g' % p['quant']['conc_uM'] if 'quant' in p else '', self._match_cell(p), self._ident_cell(p)))

    @classmethod
    def _match_cell(cls, p):
        """Match % column of the peak table: match of the assigned standard, empty if none."""
        m = cls.lib_assigned(p) if 'library' in p else None
        return '' if m is None else '%.1f' % m['match']

    @classmethod
    def _ident_cell(cls, p):
        """Library column of the peak table: assigned standard (best or chosen by hand), '-' if none."""
        if 'library' not in p:
            return ''
        m = cls.lib_assigned(p)
        return '-' if m is None else m['name']

    def _pk_clear(self):
        n = self._single_selection("Peaks")
        if n is not None:
            self.chromatograms[n]['peaks'] = []
            self._pk_fill(n)
            self._redraw()

    def _pk_copy(self):
        rows = ['#\tRT (min)\tHeight\tArea (mAU*s)\tArea %\tc (\u00b5M)\tMatch %\tLibrary']
        rows += ['\t'.join(str(v) for v in self.tab_peaks.item(i, 'values'))
                  for i in self.tab_peaks.get_children()]
        self.root.clipboard_clear()
        self.root.clipboard_append('\n'.join(rows))

    # ------------------------------------------------------------------ tool: smoothing, trim, normalize
    def open_smoothing(self):
        f = self._open_tool_panel("Smoothing (Savitzky-Golay)")
        self.var_sg_w = tk.StringVar(value='11')
        self.var_sg_p = tk.StringVar(value='3')
        tk.Label(f, text="Window (points, odd):").grid(row=0, column=0, sticky='w')
        tk.Entry(f, textvariable=self.var_sg_w, width=6).grid(row=0, column=1)
        tk.Label(f, text="Polynomial order:").grid(row=1, column=0, sticky='w')
        tk.Entry(f, textvariable=self.var_sg_p, width=6).grid(row=1, column=1)
        tk.Button(f, text="Apply (new trace)", command=self._sg_apply).grid(row=2, column=0, columnspan=2, pady=3)

    def _sg_apply(self):
        n = self._single_selection("Smoothing")
        if n is None:
            return
        try:
            w, p = int(self.var_sg_w.get()), int(self.var_sg_p.get())
        except ValueError:
            messagebox.showerror("Smoothing", "Invalid values.")
            return
        if w % 2 == 0 or w <= p:
            messagebox.showerror("Smoothing", "The window must be odd and larger than the order.")
            return
        df = self.chromatograms[n]['df']
        if HAS_SCIPY:
            y = savgol_filter(df['mAU'].to_numpy(), w, p)
        else:
            y = np.convolve(df['mAU'].to_numpy(), np.ones(w) / w, mode='same')
        info = dict(self.chromatograms[n]['info'], Processing='Smoothing w=%d p=%d' % (w, p))
        self._add_trace('%s_sg' % n, df.index.to_numpy(), y, info)
        self._dirty = True
        self.refresh_view()

    def open_trim(self):
        f = self._open_tool_panel("Trim")
        self.var_tr_a = tk.StringVar()
        self.var_tr_b = tk.StringVar()
        sel = self._selected()
        if len(sel) == 1:
            ix = self.chromatograms[sel[0]]['df'].index
            self.var_tr_a.set('%.2f' % ix[0])
            self.var_tr_b.set('%.2f' % ix[-1])
        tk.Label(f, text="From (min):").grid(row=0, column=0, sticky='w')
        tk.Entry(f, textvariable=self.var_tr_a, width=8).grid(row=0, column=1)
        tk.Label(f, text="To (min):").grid(row=1, column=0, sticky='w')
        tk.Entry(f, textvariable=self.var_tr_b, width=8).grid(row=1, column=1)
        tk.Button(f, text="Apply (new trace)", command=self._tr_apply).grid(row=2, column=0, columnspan=2, pady=3)

    def _tr_apply(self):
        n = self._single_selection("Trim")
        if n is None:
            return
        try:
            a, b = float(self.var_tr_a.get().replace(',', '.')), float(self.var_tr_b.get().replace(',', '.'))
        except ValueError:
            messagebox.showerror("Trim", "Invalid values.")
            return
        df = self.chromatograms[n]['df']
        sub = df[(df.index >= min(a, b)) & (df.index <= max(a, b))]
        if len(sub) < 2:
            messagebox.showerror("Trim", "Empty range.")
            return
        info = dict(self.chromatograms[n]['info'], Processing='Trim %.2f-%.2f min' % (a, b))
        self._add_trace('%s_trim' % n, sub.index.to_numpy(), sub['mAU'].to_numpy(), info)
        self._dirty = True
        self.refresh_view()

    def normalize(self):
        sel = self._selected()
        if not sel:
            messagebox.showinfo("Normalize", "Select at least one chromatogram.")
            return
        for n in sel:
            df = self.chromatograms[n]['df']
            m = float(np.abs(df['mAU']).max()) or 1.0
            info = dict(self.chromatograms[n]['info'], Processing='Normalized to max = 100')
            self._add_trace('%s_norm' % n, df.index.to_numpy(), df['mAU'].to_numpy() * 100.0 / m, info)
        self._dirty = True
        self.refresh_view()

    # ------------------------------------------------------------------ tool: DAD spectra
    def _initial_extraction(self, base, folder, channels):
        """After opening a .D with spectra: extract one trace (wavelength and reference of the first
        recorded signal, 4 nm band) and open the control panel. The reference is the one ChemStation
        used for that signal, as a starting point to adjust by hand (Francesco looks for the flattest
        result; no automatic search, 2026-12-10); a signal with Ref=off gives none."""
        lam, ref, rb = 254.0, None, None
        for c in channels[:1]:
            try:
                p = self.signal_parameters(self.read_ch(os.path.join(folder, c))[2])
                if p is not None:
                    lam, ref, rb = p['l'], p['ref'], p['rb']
            except Exception:
                pass
        self.var_sp_set = tk.StringVar(value=base)
        self._sp_initial_values(lam, ref, rb)
        self.open_spectra()
        self._sp_extract()

    def _sp_initial_values(self, lam, ref=None, rb=None):
        """Panel fields for a newly opened run: reference ticked if one is given (else unticked, with
        360 / 100 nm in the fields)."""
        self.var_sp_l = tk.StringVar(value='%g' % lam)
        self.var_sp_b = tk.StringVar(value='4')
        self.var_sp_rl = tk.StringVar(value='%g' % (360.0 if ref is None else ref))
        self.var_sp_rb = tk.StringVar(value='%g' % (100.0 if rb is None else rb))
        self.var_sp_use_ref = tk.BooleanVar(value=ref is not None)
        self.var_sp_t = tk.StringVar(value='4.35')
        self.var_sp_w0 = tk.StringVar(value='')     # range of the picked spectra (nm): empty = all
        self.var_sp_w1 = tk.StringVar(value='')

    def open_spectra(self):
        f = self._open_tool_panel("Detector signal (DAD)")
        if not self.spectra:
            tk.Label(f, text="No spectra loaded: open a .D folder\nwith the .uv file.",
                     justify='left').pack(anchor='w')
            return
        names = list(self.spectra)
        if not hasattr(self, 'var_sp_l'):
            self.var_sp_set = tk.StringVar(value=names[0])
            self._sp_initial_values(254.0)
            self._sp_load_selected()
        if self.var_sp_set.get() not in self.spectra:
            self.var_sp_set.set(names[0])
        cb = ttk.Combobox(f, textvariable=self.var_sp_set, values=names, state='readonly', width=18)
        cb.grid(row=0, column=0, columnspan=3, sticky='w')
        d = self.spectra[self.var_sp_set.get()]
        tk.Label(f, text="%s" % d['info']['Spectra'], fg='grey30').grid(row=1, column=0, columnspan=3, sticky='w')
        tk.Label(f, text="Wavelength (nm)").grid(row=2, column=0, sticky='w')
        e_l = tk.Entry(f, textvariable=self.var_sp_l, width=7)
        e_l.grid(row=2, column=1)
        tk.Label(f, text="Bandwidth (nm)").grid(row=3, column=0, sticky='w')
        e_b = tk.Entry(f, textvariable=self.var_sp_b, width=7)
        e_b.grid(row=3, column=1)
        self.chk_ref = tk.Checkbutton(f, text="Reference (nm / bw)", variable=self.var_sp_use_ref,
                                      command=self._sp_ref_state)
        self.chk_ref.grid(row=4, column=0, sticky='w')
        self.e_rl = tk.Entry(f, textvariable=self.var_sp_rl, width=7)
        self.e_rl.grid(row=4, column=1)
        self.e_rb = tk.Entry(f, textvariable=self.var_sp_rb, width=7)
        self.e_rb.grid(row=4, column=2)
        self._sp_ref_state()
        tk.Button(f, text="Update trace", command=lambda: self._sp_extract(False)).grid(
            row=5, column=0, columnspan=2, pady=3, sticky='ew')
        tk.Button(f, text="Add as new", command=lambda: self._sp_extract(True)).grid(
            row=5, column=2, pady=3)
        for e in (e_l, e_b, self.e_rl, self.e_rb):
            e.bind('<Return>', lambda ev: self._sp_extract(False))
        tk.Button(f, text="Several wavelengths...", command=self.open_multi_extraction).grid(
            row=6, column=0, columnspan=3, pady=1, sticky='ew')
        tk.Label(f, text="Spectrum at (min)").grid(row=7, column=0, sticky='w')
        tk.Entry(f, textvariable=self.var_sp_t, width=7).grid(row=7, column=1)
        tk.Button(f, text="Show", command=self._sp_show).grid(row=7, column=2)
        tk.Label(f, text="Spectrum range (nm)").grid(row=8, column=0, sticky='w')
        tk.Entry(f, textvariable=self.var_sp_w0, width=7).grid(row=8, column=1)
        tk.Entry(f, textvariable=self.var_sp_w1, width=7).grid(row=8, column=2)
        tk.Label(f, text="From / to; empty = whole acquired range (%g-%g nm).\nApplies to the picked spectra (also in their "
                         "window)\nand to the map."
                         % (d['wl'][0], d['wl'][-1]), justify='left', fg='grey30').grid(
            row=9, column=0, columnspan=3, sticky='w')
        tk.Checkbutton(f, text="Click on plot shows the spectrum\n(Shift+click works even if unticked)", justify="left",
                       variable=self.var_click_spec).grid(row=10, column=0, columnspan=3, sticky='w')
        tk.Button(f, text="Time-wavelength map", command=self._sp_map).grid(
            row=11, column=0, columnspan=3, pady=3)
        tk.Button(f, text="Export picked spectra (CSV)", command=self.export_spectra).grid(
            row=12, column=0, columnspan=3, pady=1)

    def _sp_ref_state(self):
        state = 'normal' if self.var_sp_use_ref.get() else 'disabled'
        self.e_rl.config(state=state)
        self.e_rb.config(state=state)

    def _sp_wl_slice(self, d):
        """Indices of the wavelengths of dataset `d` inside the range typed in the panel (empty field =
        no limit on that side). ValueError, in words, if the text is not a number or no point is left."""
        def limit(var, default):
            text = var.get().strip().replace(',', '.')
            if not text:
                return default
            try:
                return float(text)
            except ValueError:
                raise ValueError("The wavelength range must be numeric (from / to, in nm).")

        lo, hi = limit(self.var_sp_w0, -np.inf), limit(self.var_sp_w1, np.inf)
        if lo > hi:
            lo, hi = hi, lo
        idx = np.where((d['wl'] >= lo) & (d['wl'] <= hi))[0]
        if len(idx) < 2:
            raise ValueError("The range %g-%g nm contains fewer than two points of the acquired spectra "
                             "(%g-%g nm)." % (lo, hi, d['wl'][0], d['wl'][-1]))
        return idx

    def _sp_dataset(self):
        return self.spectra.get(self.var_sp_set.get()) if hasattr(self, 'var_sp_set') else None

    def _sp_extract(self, new=False):
        """Extract the chromatogram at the wavelength/bandwidth/reference of the panel.

        By default it modifies the extracted trace selected in the list (replacing it in the same
        position); if there is none, the last one extracted; with new=True it adds a separate one, which
        becomes the selected one and therefore the one the next Update modifies."""
        d = self._sp_dataset()
        if d is None:
            return
        try:
            l, b = float(self.var_sp_l.get().replace(',', '.')), float(self.var_sp_b.get().replace(',', '.'))
            if b <= 0:
                raise ValueError
            ref = rb = None
            if self.var_sp_use_ref.get():
                ref, rb = float(self.var_sp_rl.get().replace(',', '.')), float(self.var_sp_rb.get().replace(',', '.'))
                if rb <= 0:
                    raise ValueError
        except ValueError:
            messagebox.showerror("Spectra", "Invalid numeric values.")
            return
        try:
            y = self.extract_wavelength(d['wl'], d['S'], l, b, ref, rb, self._uv_offset(d))
        except ValueError as e:
            messagebox.showerror("Spectra", str(e))
            return
        ds = self.var_sp_set.get()
        label = self._extraction_label(l, b, ref, rb)
        info = self._extraction_info(d, ds, label)
        estr = {'ds': ds, 'l': l, 'b': b, 'ref': ref, 'rb': rb}
        old = None if new else self._sp_target(ds)
        if old is None:
            name = self._add_trace('%s %s' % (ds, label), d['t'], y, info, estr=estr)
        else:
            # replace the selected trace, keeping its position in the list
            name = '%s %s' % (ds, label)
            if name != old:
                name = self._free_name(name)
            df = pd.DataFrame({'mAU': y}, index=pd.Index(d['t'], name='Time (min)'))
            alt_label = dict(self.chromatograms[old], df=df, info=info, peaks=[], cs_peaks=[],
                         hidden=False, estr=estr)
            self.chromatograms = {(name if k == old else k): (alt_label if k == old else v)
                                  for k, v in self.chromatograms.items()}
        self._sp_live[ds] = name          # the last one touched: used if there is no useful selection
        if new:
            self._dirty = True            # a 'live' trace is always recomputed: no need to export it
        self.refresh_view()
        self._select_name(name)        # the trace just extracted/modified becomes the active one

    def _sp_target(self, ds):
        """Trace that 'Update trace' must modify: the one selected in the list if it is a trace
        extracted from dataset `ds`; otherwise the last extracted/modified one; None if there is none."""
        sel = self._selected()
        if len(sel) == 1:
            e = self.chromatograms[sel[0]].get('estr')
            if e and e['ds'] == ds:
                return sel[0]
        last = self._sp_live.get(ds)
        return last if last in self.chromatograms else None

    def _select_name(self, name):
        """Select trace `name` in the list (and update the metadata)."""
        names = list(self.chromatograms)
        if name not in names:
            return
        i = names.index(name)
        self.listbox.selection_clear(0, tk.END)
        self.listbox.selection_set(i)
        self.listbox.see(i)
        self._update_metadata()

    def _on_selection(self, event=None):
        """Selection change in the list: metadata, and for an extracted trace its parameters
        (wavelength, bandwidth, reference) go back into the panel fields, ready to be modified."""
        self._update_metadata()
        sel = self._selected()
        if len(sel) == 1 and getattr(self, 'tab_peaks', None) is not None and self.tab_peaks.winfo_exists() \
                and sel[0] != self._pk_trace:
            self._pk_fill(sel[0])
        self._sp_load_selected()

    def _sp_load_selected(self):
        """Put the wavelength, bandwidth and reference of the trace selected in the list into the
        Detector signal fields, as the starting point to adjust by hand: from `estr` for a trace extracted
        here (its dataset too), else from the 'Sig=.. Ref=..' of its 'Signal' (recorded .ch channels and
        the traces derived from them). A trace without a reference unticks it and leaves the reference
        fields as they are."""
        sel = self._selected()
        if len(sel) != 1 or not hasattr(self, 'var_sp_l'):
            return
        c = self.chromatograms[sel[0]]
        e = c.get('estr')
        if e and e['ds'] in self.spectra:
            self.var_sp_set.set(e['ds'])
        else:
            e = self.signal_parameters(c['info'])
            if e is None:
                return
        self.var_sp_l.set('%g' % e['l'])
        self.var_sp_b.set('%g' % e['b'])
        self.var_sp_use_ref.set(e['ref'] is not None)
        if e['ref'] is not None:
            self.var_sp_rl.set('%g' % e['ref'])
            self.var_sp_rb.set('%g' % e['rb'])
        try:
            self._sp_ref_state()
        except (tk.TclError, AttributeError):    # panel not (or no longer) built
            pass

    @staticmethod
    def signal_parameters(info):
        """Wavelength, bandwidth and reference written in a trace's 'Signal' (ChemStation
        'Sig=290,16  Ref=700,100', 'Ref=off', or 'Extracted Sig=280,4 ref 360,100' / 'no ref'), as
        {'l', 'b', 'ref', 'rb'} with ref = rb = None when there is no reference; None if there is no Sig."""
        signal = str(info.get('Signal', ''))
        m = re.search(r'Sig=\s*([\d.]+)\s*,\s*([\d.]+)', signal, re.I)
        if not m:
            return None
        r = re.search(r'ref[= ]\s*([\d.]+)\s*,\s*([\d.]+)', signal, re.I)
        return {'l': float(m.group(1)), 'b': float(m.group(2)),
                'ref': float(r.group(1)) if r else None, 'rb': float(r.group(2)) if r else None}

    def _draw_marker(self, t, col):
        """Dashed line + time label on the chromatogram (without redrawing the rest,
        so that the user's zoom is not lost)."""
        self._marker_artists.append(self.ax.axvline(t, color=col, lw=0.9, ls='--', zorder=1, gid='marker'))
        self._marker_artists.append(self.ax.annotate(
            '%.2f' % t, (t, 1.0), xycoords=('data', 'axes fraction'), xytext=(2, -3),
            textcoords='offset points', rotation=90, va='top', ha='left', fontsize=8, color=col, gid='marker'))

    @staticmethod
    def signal_description(info, estr=None):
        """Wavelength of a trace in words: from the extraction parameters `estr` if the trace was extracted
        here, else from its 'Signal' (ChemStation 'Sig=290,16  Ref=700,100' or 'Ref=off'; derived traces
        keep the 'Signal' of their source). '-' if neither says it (e.g. a trace from a CSV)."""
        def band(l, b):
            return '%g nm (bandwidth %g nm)' % (l, b)
        if estr:
            ref = ('reference %s' % band(estr['ref'], estr['rb'])) if estr.get('ref') is not None else 'no reference'
            return '%s, %s' % (band(estr['l'], estr['b']), ref)
        signal = str(info.get('Signal', ''))
        m = re.search(r'Sig=\s*([\d.]+)\s*,\s*([\d.]+)', signal, re.I)
        if not m:
            return '-'
        text = band(float(m.group(1)), float(m.group(2)))
        r = re.search(r'ref[= ]\s*([\d.]+)\s*,\s*([\d.]+)', signal, re.I)
        if r:
            return text + ', reference ' + band(float(r.group(1)), float(r.group(2)))
        if re.search(r'ref=\s*off|no ref', signal, re.I):
            return text + ', no reference'
        return text

    @staticmethod
    def _extraction_label(l, b, ref, rb):
        return '%g,%g' % (l, b) + (' ref %g,%g' % (ref, rb) if ref is not None else ' no ref')

    @staticmethod
    def _extraction_info(d, ds, label):
        info = {k: v for k, v in d['info'].items() if k not in ('Version', 'Type', 'Spectra')}
        info.update({'Source': ds + ' (dad .uv)', 'Signal': 'Extracted Sig=' + label})
        return info

    def extract_series(self, ds, specs):
        """Extract several traces from dataset `ds` in one go and add them to the list.

        `specs`: list of (wavelength, bandwidth, reference or None, reference bandwidth).
        All or nothing: if a row is not valid (non-positive bandwidth, outside the acquired spectrum)
        it raises ValueError with the row number and adds nothing. Returns the trace names."""
        d = self.spectra[ds]
        computed = []
        for i, (l, b, ref, rb) in enumerate(specs, 1):
            if b <= 0 or (ref is not None and rb <= 0):
                raise ValueError("Row %d: the bandwidth must be positive." % i)
            try:
                y = self.extract_wavelength(d['wl'], d['S'], l, b, ref, rb, self._uv_offset(d))
            except ValueError as e:
                raise ValueError("Row %d: %s" % (i, e))
            computed.append((self._extraction_label(l, b, ref, rb), y,
                              {'ds': ds, 'l': l, 'b': b, 'ref': ref, 'rb': rb}))
        names = []
        for label, y, estr in computed:
            names.append(self._add_trace('%s %s' % (ds, label), d['t'], y,
                                       self._extraction_info(d, ds, label), estr=estr))
        return names

    def open_multi_extraction(self):
        """Dialog: how many traces you want, and for each one wavelength, bandwidth and optional
        reference (each with its own, or none). The created traces stay in the list as
        'Add as new'; the panel's 'live' trace does not change."""
        if not self.spectra:
            messagebox.showinfo("Several wavelengths", "No spectra loaded: open a .D folder with the .uv.")
            return
        ds = self.var_sp_set.get() if hasattr(self, 'var_sp_set') and self.var_sp_set.get() in self.spectra \
            else next(iter(self.spectra))
        top = tk.Toplevel(self.root)
        top.title("Extract several wavelengths")
        top.transient(self.root)
        tk.Label(top, text="Dataset: %s" % ds, fg='grey30').grid(row=0, column=0, columnspan=6, sticky='w', padx=8, pady=(8, 0))
        tk.Label(top, text="Number of traces:").grid(row=1, column=0, columnspan=2, sticky='w', padx=8, pady=6)
        var_n = tk.IntVar(value=len(self._sp_multi_last) or 3)
        for c, t in enumerate(("#", "Wavelength (nm)", "Bandwidth (nm)", "Reference", "Ref. wavelength", "Ref. bandwidth")):
            tk.Label(top, text=t, font=('Segoe UI', 9, 'bold')).grid(row=2, column=c, padx=4)
        rows = []
        base_b = self.var_sp_b.get() if hasattr(self, 'var_sp_b') else '4'
        base_rl = self.var_sp_rl.get() if hasattr(self, 'var_sp_rl') else '360'
        base_rb = self.var_sp_rb.get() if hasattr(self, 'var_sp_rb') else '100'
        base_use = self.var_sp_use_ref.get() if hasattr(self, 'var_sp_use_ref') else False

        def update_state(r):
            st = 'normal' if r['use'].get() else 'disabled'
            r['e_rl'].config(state=st)
            r['e_rb'].config(state=st)

        def add_row():
            i = len(rows)
            previous = self._sp_multi_last[i] if i < len(self._sp_multi_last) else None
            r = {'l': tk.StringVar(value=previous['l'] if previous else ''),
                 'b': tk.StringVar(value=previous['b'] if previous else base_b),
                 'use': tk.BooleanVar(value=previous['use'] if previous else base_use),
                 'rl': tk.StringVar(value=previous['rl'] if previous else base_rl),
                 'rb': tk.StringVar(value=previous['rb'] if previous else base_rb)}
            r['w'] = [tk.Label(top, text=str(i + 1)),
                      tk.Entry(top, textvariable=r['l'], width=10),
                      tk.Entry(top, textvariable=r['b'], width=10),
                      tk.Checkbutton(top, variable=r['use'], command=lambda r=r: update_state(r))]
            r['e_rl'] = tk.Entry(top, textvariable=r['rl'], width=10)
            r['e_rb'] = tk.Entry(top, textvariable=r['rb'], width=10)
            r['w'] += [r['e_rl'], r['e_rb']]
            for c, w in enumerate(r['w']):
                w.grid(row=3 + i, column=c, padx=4, pady=1)
            update_state(r)
            rows.append(r)

        def set_n(*_):
            try:
                n = max(1, min(30, int(var_n.get())))
            except (tk.TclError, ValueError):
                return
            while len(rows) < n:
                add_row()
            while len(rows) > n:
                for w in rows.pop()['w']:
                    w.destroy()
            top.update_idletasks()

        spin = tk.Spinbox(top, from_=1, to=30, width=4, textvariable=var_n, command=set_n)
        spin.grid(row=1, column=2, sticky='w')
        spin.bind('<Return>', set_n)
        spin.bind('<FocusOut>', set_n)
        frame_btn = tk.Frame(top)
        frame_btn.grid(row=100, column=0, columnspan=6, pady=8)

        def read_it():
            set_n()
            specs, saved = [], []
            for i, r in enumerate(rows, 1):
                try:
                    l, b = float(r['l'].get().replace(',', '.')), float(r['b'].get().replace(',', '.'))
                    ref = rb = None
                    if r['use'].get():
                        ref, rb = float(r['rl'].get().replace(',', '.')), float(r['rb'].get().replace(',', '.'))
                except ValueError:
                    raise ValueError("Row %d: invalid numeric values." % i)
                specs.append((l, b, ref, rb))
                saved.append({k: (r[k].get()) for k in ('l', 'b', 'use', 'rl', 'rb')})
            return specs, saved

        def extract():
            try:
                specs, saved = read_it()
                self.extract_series(ds, specs)
            except ValueError as e:
                messagebox.showerror("Several wavelengths", str(e), parent=top)
                return
            self._sp_multi_last = saved
            self._dirty = True
            top.destroy()
            self.refresh_view()

        tk.Button(frame_btn, text="Extract", width=12, command=extract).pack(side=tk.LEFT, padx=6)
        tk.Button(frame_btn, text="Cancel", width=12, command=top.destroy).pack(side=tk.LEFT, padx=6)
        top.bind('<Escape>', lambda e: top.destroy())
        set_n()
        top._extract = extract          # for the tests
        top._rows = rows
        top._var_n = var_n
        top._set_n = set_n
        return top

    def _visible_markers(self):
        return [(k['t'], k['color']) for k in self._chosen_spectra if k.get('visible', True)]

    def _update_markers(self):
        """Redraw the dashed lines of the selected spectra only, without touching the zoom."""
        for a in self._marker_artists:
            try:
                a.remove()
            except Exception:
                pass
        self._marker_artists = []
        for t, col in self._visible_markers():
            self._draw_marker(t, col)
        self.canvas.draw_idle()

    def _sp_close_window(self):
        """Close the spectra window (if open) and clear the picked spectra."""
        w = self._spec_win
        if w is not None:
            try:
                w.destroy()
            except Exception:
                pass
        self._chosen_spectra = []
        self._spec_win = None

    def _sp_window(self):
        """Window (Toplevel) with the spectra plot and, on the right, the list of the picked ones
        (ticked = visible); created on first use."""
        if self._spec_win is not None and self._spec_win.winfo_exists():
            return self._spec_win
        w = tk.Toplevel(self.root)
        w.title("DAD spectra")
        # tall enough for the boxes of the right column, as far as the screen allows
        w.geometry("1000x%d" % min(880, w.winfo_screenheight() - 80))
        # list on the right (fixed width, scrollable), plot on the left
        w.f_picked = tk.Frame(w, width=200)
        w.f_picked.pack(side=tk.RIGHT, fill=tk.Y)
        w.f_picked.pack_propagate(False)
        tk.Label(w.f_picked, text="Picked spectra", font=('Segoe UI', 10, 'bold')).pack(anchor='w', padx=6, pady=(6, 0))
        tk.Label(w.f_picked, text="untick = hide, \u2715 = remove", fg='grey30').pack(anchor='w', padx=6)
        tk.Button(w.f_picked, text="Clear all", command=self._sp_clear).pack(side=tk.BOTTOM, pady=6)
        self._sp_build_smoothing(w.f_picked)
        self._sp_build_despike(w.f_picked)
        self._sp_build_baseline(w.f_picked)
        self._sp_build_range(w.f_picked)
        self._sp_build_library(w.f_picked)
        cv = tk.Canvas(w.f_picked, highlightthickness=0)
        sb = ttk.Scrollbar(w.f_picked, orient='vertical', command=cv.yview)
        cv.configure(yscrollcommand=sb.set)
        sb.pack(side=tk.RIGHT, fill=tk.Y)
        cv.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=(4, 0))
        w.f_rows = tk.Frame(cv)
        cv.create_window((0, 0), window=w.f_rows, anchor='nw')
        w.f_rows.bind('<Configure>', lambda e: cv.configure(scrollregion=cv.bbox('all')))
        w.f_spec_plot = tk.Frame(w)
        w.f_spec_plot.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        w.fig = Figure()
        w.ax = w.fig.add_subplot(111)
        w.canvas = FigureCanvasTkAgg(w.fig, master=w.f_spec_plot)
        NavigationToolbar2Tk(w.canvas, w.f_spec_plot).update()
        w.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        w.ax.set_xlabel("Wavelength (nm)")
        w.ax.set_ylabel("Absorbance (mAU)")
        w.ax.callbacks.connect('xlim_changed', lambda ax: self._sp_view_changed(w))
        w.bind('<Destroy>', lambda e: self._sp_window_closed(e, w))
        self._spec_win = w
        return w

    @staticmethod
    def smooth_boxcar(y, window, passes=3):
        """Moving average of `window` points repeated `passes` times (close to a Gaussian), with
        mirrored edges; the same filter as LabSpectrumManager's Smoothing."""
        y = np.asarray(y, dtype=float)
        window = int(max(1, min(window, len(y))))
        if window <= 1:
            return y.copy()
        if window % 2 == 0:
            window += 1
        half = window // 2
        out = y
        for _ in range(passes):
            padded = np.pad(out, half, mode='reflect')
            csum = np.cumsum(np.insert(padded, 0, 0.0))
            out = (csum[window:] - csum[:-window]) / window
        return out

    @staticmethod
    def savgol(y, window, polyorder=2):
        """Savitzky-Golay filter in plain numpy (local polynomial fit, convolution with the central row
        of the pseudo-inverse); the edges are extended by odd reflection, which continues the local
        trend without kinks. Same filter as LabSpectrumManager's Smoothing."""
        y = np.asarray(y, dtype=float)
        n = len(y)
        window = int(window)
        if window % 2 == 0:
            window += 1
        if window > n:
            window = n if n % 2 == 1 else n - 1
        if window < 3 or window <= polyorder + 1:
            return y.copy()
        half = window // 2
        j = np.arange(-half, half + 1)
        kernel = np.linalg.pinv(np.vander(j, polyorder + 1, increasing=True))[0]
        padded = np.pad(y, half, mode='reflect', reflect_type='odd')
        return np.convolve(padded, kernel[::-1], mode='valid')

    @staticmethod
    def smoothing_window(n_points, amount, method='savgol', poly=2):
        """Window (points) for the slider position `amount` (0 = none, 1 = about 10% of the points,
        on a logarithmic scale as in LabSpectrumManager). Always odd (the filters centre the window on
        each point, so an even width would be widened anyway: the number shown is the one used); for
        Savitzky-Golay larger than the polynomial order + 1. 1 means no smoothing."""
        w = int(max(1, round(max(5, n_points // 10) ** float(amount))))
        if w > 1:
            if method == 'savgol':
                w = max(w, poly + 2)
            if w % 2 == 0:
                w += 1
        return w

    @classmethod
    def smooth_spectrum(cls, y, amount, method='savgol', poly=2):
        """(smoothed y, short description for the CSV header, '' if unsmoothed)."""
        w = cls.smoothing_window(len(y), amount, method, poly)
        if w <= 1:
            return np.asarray(y, dtype=float).copy(), ''
        if method == 'savgol':
            return cls.savgol(y, w, poly), 'SG%d/%d' % (w, poly)
        return cls.smooth_boxcar(y, w), 'MA%d' % w

    def _sp_build_smoothing(self, parent):
        """Smoothing controls of the spectra window (as in LabSpectrumManager): Amount slider, method
        and polynomial order; every change is applied at once to all the picked spectra."""
        if not hasattr(self, 'var_sp_sm_amount'):           # kept when the window is closed and reopened
            self.var_sp_sm_amount = tk.DoubleVar(value=0.0)
            self.var_sp_sm_method = tk.StringVar(value='savgol')
            self.var_sp_sm_poly = tk.IntVar(value=2)
        fs = tk.LabelFrame(parent, text="Smoothing")
        fs.pack(side=tk.BOTTOM, fill=tk.X, padx=6)
        tk.Scale(fs, variable=self.var_sp_sm_amount, from_=0.0, to=1.0, resolution=0.01, orient=tk.HORIZONTAL,
                 length=175, label="Amount (none → strong)", command=lambda v: self._sp_apply_smoothing()).pack(
            anchor='w', padx=2)
        row = tk.Frame(fs)
        row.pack(anchor='w')
        for text, value in (("Moving avg", 'movavg'), ("Sav-Golay", 'savgol')):
            tk.Radiobutton(row, text=text, variable=self.var_sp_sm_method, value=value,
                           command=self._sp_apply_smoothing).pack(side=tk.LEFT)
        row = tk.Frame(fs)
        row.pack(anchor='w')
        tk.Label(row, text="Poly").pack(side=tk.LEFT, padx=(4, 0))
        self._sp_poly_buttons = []
        for p in (2, 3, 4):
            b = tk.Radiobutton(row, text=str(p), variable=self.var_sp_sm_poly, value=p,
                               command=self._sp_apply_smoothing)
            b.pack(side=tk.LEFT)
            self._sp_poly_buttons.append(b)
        self._sp_sm_info = tk.Label(fs, text="", fg='grey30', justify='left')
        self._sp_sm_info.pack(anchor='w', padx=4, pady=(0, 2))
        self._sp_apply_smoothing()

    @staticmethod
    def despike(x, y, window=11, threshold=8.0, lo=None, hi=None, whole_range=False):
        """Spikes removed between lo and hi (nm; None = no limit), on the model of LabSpectrumManager's
        Despike. A point is flagged when it is farther from the running median of `window` points than
        `threshold` times the noise. The noise is the median absolute residual from that running median
        over a window four times wider (never below the noise of the whole spectrum from its second
        differences). LabSpectrumManager takes the median absolute deviation of the data themselves: on
        the steep flank of a DAD band that deviation is the slope, and the spikes there were missed.
        With whole_range every point between lo and hi is flagged (to cut out a known artefact, such as
        the deuterium lines at 486 and 656 nm). Flagged points are replaced by linear interpolation
        between the good ones. Returns (y_new, flagged mask)."""
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        none = np.zeros(len(y), dtype=bool)
        inside = np.ones(len(x), dtype=bool)
        if lo is not None:
            inside &= x >= lo
        if hi is not None:
            inside &= x <= hi
        if whole_range:
            flagged = inside
        else:
            window = max(3, int(window) | 1)
            window = min(window, len(y) if len(y) % 2 else len(y) - 1)
            if window < 3:
                return y.copy(), none
            view = np.lib.stride_tricks.sliding_window_view
            half = window // 2
            median = np.median(view(np.pad(y, half, mode='reflect', reflect_type='odd'), window), axis=1)
            residual = y - median
            wide = min(4 * window | 1, len(y) if len(y) % 2 else len(y) - 1)
            local = 1.4826 * np.median(view(np.pad(np.abs(residual), wide // 2, mode='reflect'), wide), axis=1)
            floor = 1.4826 * float(np.median(np.abs(np.diff(y, 2)))) / np.sqrt(6.0)
            flagged = inside & (np.abs(residual) > float(threshold) * np.maximum(local, floor))
        good = ~flagged
        if good.sum() < 2 or not flagged.any():
            return y.copy(), none
        y_new = y.copy()
        y_new[flagged] = np.interp(x[flagged], x[good], y[good])
        return y_new, flagged

    @classmethod
    def correct_deuterium(cls, x, y):
        """Deuterium lamp artefacts removed: every point of each DEUTERIUM_ZONES_NM interval replaced by
        the straight line between the nearest points outside it. An interval is corrected only if the
        spectrum has points on both sides of it (no extrapolation at the ends of the range).
        Returns (y_new, flagged mask)."""
        x = np.asarray(x, dtype=float)
        y_new = np.asarray(y, dtype=float).copy()
        flagged = np.zeros(len(y_new), dtype=bool)
        for lo, hi in cls.DEUTERIUM_ZONES_NM:
            if len(x) and x.min() < lo and x.max() > hi:
                y_new, f = cls.despike(x, y_new, lo=lo, hi=hi, whole_range=True)
                flagged |= f
        return y_new, flagged

    def _sp_d2_on(self):
        return self.var_sp_d2_on.get() if hasattr(self, 'var_sp_d2_on') else True

    def _sp_build_despike(self, parent):
        """Spike removal controls of the spectra window: on/off, Window (points) and Threshold. Applied
        before the smoothing, to all the picked spectra; the replaced points are marked in red."""
        if not hasattr(self, 'var_sp_ds_on'):                # kept when the window is closed and reopened
            self.var_sp_ds_on = tk.BooleanVar(value=False)
            self.var_sp_ds_window = tk.StringVar(value='11')
            self.var_sp_ds_threshold = tk.StringVar(value='8')
            self.var_sp_ds_from = tk.StringVar(value='')
            self.var_sp_ds_to = tk.StringVar(value='')
            self.var_sp_ds_whole = tk.BooleanVar(value=False)
        if not hasattr(self, 'var_sp_d2_on'):
            self.var_sp_d2_on = tk.BooleanVar(value=True)
        for var, name in getattr(self, '_sp_traces', []):
            var.trace_remove('write', name)
        self._sp_traces = []
        fd = tk.LabelFrame(parent, text="Spikes")
        fd.pack(side=tk.BOTTOM, fill=tk.X, padx=6, pady=(0, 4))
        tk.Checkbutton(fd, text="Correct deuterium lines", variable=self.var_sp_d2_on,
                       command=self._sp_apply_smoothing).pack(anchor='w')
        tk.Checkbutton(fd, text="Remove spikes", variable=self.var_sp_ds_on,
                       command=self._sp_apply_smoothing).pack(anchor='w')
        row = tk.Frame(fd)
        row.pack(anchor='w', fill=tk.X)
        tk.Label(row, text="From / to (nm)", width=14, anchor='w').pack(side=tk.LEFT, padx=(4, 0))
        tk.Entry(row, textvariable=self.var_sp_ds_from, width=5).pack(side=tk.LEFT)
        tk.Entry(row, textvariable=self.var_sp_ds_to, width=5).pack(side=tk.LEFT, padx=(2, 0))
        tk.Checkbutton(fd, text="Whole interval", variable=self.var_sp_ds_whole,
                       command=self._sp_apply_smoothing).pack(anchor='w')
        for label, var, lo, hi, step in (("Window (points)", self.var_sp_ds_window, 3, 51, 2),
                                         ("Threshold", self.var_sp_ds_threshold, 2, 30, 0.5)):
            row = tk.Frame(fd)
            row.pack(anchor='w', fill=tk.X)
            tk.Label(row, text=label, width=14, anchor='w').pack(side=tk.LEFT, padx=(4, 0))
            tk.Spinbox(row, textvariable=var, from_=lo, to=hi, increment=step, width=5).pack(side=tk.LEFT)
        # every edit of a field (typed, arrows, pasted) applies at once: no Enter needed
        for var in (self.var_sp_ds_from, self.var_sp_ds_to, self.var_sp_ds_window, self.var_sp_ds_threshold):
            self._sp_traces.append((var, var.trace_add('write', lambda *a: self._sp_apply_smoothing())))
        self._sp_ds_info = tk.Label(fd, text="", fg='grey30', justify='left', wraplength=180)
        self._sp_ds_info.pack(anchor='w', padx=4, pady=(0, 2))

    def _sp_build_range(self, parent):
        """Spectrum range box of the spectra window: the same variables as the Detector signal panel's
        'Spectrum range', so a value typed in either place shows in the other; every edit cuts all the
        picked spectra again (`_sp_apply_range`)."""
        if not hasattr(self, 'var_sp_w0'):
            self.var_sp_w0, self.var_sp_w1 = tk.StringVar(value=''), tk.StringVar(value='')
        fr = tk.LabelFrame(parent, text="Spectrum range (nm)")
        fr.pack(side=tk.BOTTOM, fill=tk.X, padx=6, pady=(0, 4))
        row = tk.Frame(fr)
        row.pack(anchor='w', fill=tk.X)
        tk.Label(row, text="From / to", width=14, anchor='w').pack(side=tk.LEFT, padx=(4, 0))
        tk.Entry(row, textvariable=self.var_sp_w0, width=5).pack(side=tk.LEFT)
        tk.Entry(row, textvariable=self.var_sp_w1, width=5).pack(side=tk.LEFT, padx=(2, 0))
        self._sp_range_info = tk.Label(fr, text="Empty = whole acquired range", fg='grey30', justify='left',
                                       wraplength=180)
        self._sp_range_info.pack(anchor='w', padx=4, pady=(0, 2))
        # registered in _sp_traces, so they are removed with the others when the window is rebuilt
        for var in (self.var_sp_w0, self.var_sp_w1):
            self._sp_traces.append((var, var.trace_add('write', lambda *a: self._sp_apply_range())))

    # ------------------------------------------------------------------ spectral library
    APP_CONFIG = os.path.join(os.path.expanduser('~'), '.hplcmanager.json')   # remembers the library folder
    LIB_MIN_POINTS = 20         # fewer common wavelengths than this: the standard is not compared
    LIB_BAND_FRACTION = 0.05    # only points above this fraction of the range count in the match (see _signal_band)

    @classmethod
    def _app_config(cls):
        try:
            with open(cls.APP_CONFIG, encoding='utf-8') as f:
                return json.load(f)
        except Exception:
            return {}

    @classmethod
    def _app_config_save(cls, **changes):
        cfg = cls._app_config()
        cfg.update(changes)
        try:
            with open(cls.APP_CONFIG, 'w', encoding='utf-8') as f:
                json.dump(cfg, f)
        except OSError:
            pass

    @staticmethod
    def read_standard_file(path):
        """Standards in a text table: a header line (or none), then wavelength (nm) and one column per
        spectrum, separated by tab, ';', ',' or spaces (PhotochemCAD .txt, or the CSV of 'Export picked
        spectra'). Names from the header cells after the first, else from the file name. Returns
        [(name, wl, y)], wavelengths ascending; [] if the file holds no table of numbers."""
        with open(path, 'rb') as f:
            raw = f.read()
        try:
            text = raw.decode('utf-8-sig')
        except UnicodeDecodeError:
            text = raw.decode('latin-1')
        lines = [l for l in text.splitlines() if l.strip()]

        def split(line):
            for sep in ('\t', ';', ','):
                if sep in line:
                    return [c.strip() for c in line.split(sep)]
            return line.split()

        def numbers(cells):
            try:
                return [float(c) for c in cells]
            except ValueError:
                return None
        header, rows = None, []
        for line in lines:
            cells = split(line)
            vals = numbers(cells)
            if vals is None:
                if not rows:
                    header = cells          # the last text line before the numbers
                continue
            if len(vals) >= 2:
                rows.append(vals)
        if not rows:
            return []
        width = min(len(r) for r in rows)
        a = np.array([r[:width] for r in rows], dtype=float)
        a = a[np.argsort(a[:, 0])]
        stem = os.path.splitext(os.path.basename(path))[0]
        out = []
        for j in range(1, width):
            name = header[j] if header is not None and j < len(header) and header[j] else stem
            if width > 2 and name == stem:
                name = '%s (%d)' % (stem, j)
            out.append((name, a[:, 0].copy(), a[:, j].copy()))
        return out

    # Subfolders never read: PhotochemCAD's 77 K spectra have sharper bands than anything measured at
    # room temperature in an HPLC eluent, so they would only add wrong candidates.
    LIB_SKIP_FOLDERS = ('77 K',)

    @classmethod
    def load_library(cls, folder):
        """All the standards of the .txt / .csv files in `folder` and its subfolders (except
        LIB_SKIP_FOLDERS), sorted by name; files that are not tables are skipped. The class of a standard
        is the first subfolder under `folder` ('' for the files directly in it), so the library is
        organised by compound class just by its folders. Returns (standards, skipped relative paths)."""
        standards, skipped = [], []
        for root, dirs, files in os.walk(folder):
            dirs[:] = sorted(d for d in dirs if d not in cls.LIB_SKIP_FOLDERS)
            rel_dir = os.path.relpath(root, folder)
            klass = '' if rel_dir == '.' else rel_dir.split(os.sep)[0]
            for fn in sorted(files):
                if os.path.splitext(fn)[1].lower() not in ('.txt', '.csv'):
                    continue
                rel = fn if rel_dir == '.' else os.path.join(rel_dir, fn)
                try:
                    found = cls.read_standard_file(os.path.join(root, fn))
                except OSError:
                    found = []
                if found:
                    standards += [{'name': n, 'wl': w, 'y': y, 'file': rel, 'class': klass}
                                  for n, w, y in found]
                else:
                    skipped.append(rel)
        standards.sort(key=lambda s: s['name'].lower())
        return standards, skipped

    @staticmethod
    def library_classes(standards):
        """{class: number of standards}, in alphabetical order ('' = files directly in the folder)."""
        counts = {}
        for s in standards:
            counts[s.get('class', '')] = counts.get(s.get('class', ''), 0) + 1
        return dict(sorted(counts.items()))

    @classmethod
    def _signal_band(cls, a, b):
        """Boolean mask of the points where `a` or `b` is above LIB_BAND_FRACTION of its own range (each
        measured from its own minimum). Falls back to every point if fewer than LIB_MIN_POINTS remain."""
        def rel(v):
            return (v - v.min()) / (v.max() - v.min())
        mask = (rel(a) >= cls.LIB_BAND_FRACTION) | (rel(b) >= cls.LIB_BAND_FRACTION)
        return mask if mask.sum() >= cls.LIB_MIN_POINTS else np.ones(len(a), bool)

    @classmethod
    def match_spectrum(cls, wl, y, standards, max_shift=5.0, step=1.0):
        """Compare a spectrum with every standard over the wavelengths they share.

        Score ('match', %) = 100 x r^2, with r the correlation coefficient between the spectrum and the
        standard interpolated on its wavelengths: 100 = same shape; insensitive to a constant offset and to
        the scale (concentration), not to a sloping baseline. The standard may be moved by up to
        +/- max_shift nm in `step` nm steps (the band position depends on the solvent: an HPLC eluent is
        not the standard's solvent); the best shift is reported. Returns dicts {name, match, shift, n,
        scale, offset} from the best, without the standards that share fewer than LIB_MIN_POINTS points.

        r is computed only where the spectrum or the standard rises above LIB_BAND_FRACTION of its own
        range (`_signal_band`): over a wide common range the flat, near-zero stretches outside the bands
        agree for any two spectra and push r^2 towards 100 (all carotenoids looked alike over 200-900 nm)."""
        wl, y = np.asarray(wl, dtype=float), np.asarray(y, dtype=float)
        shifts = np.arange(-abs(max_shift), abs(max_shift) + step / 2, step) if max_shift else np.array([0.0])
        out = []
        for s in standards:
            best = None
            for sh in shifts:
                ys = np.interp(wl, s['wl'] + sh, s['y'], left=np.nan, right=np.nan)
                ok = np.isfinite(ys)
                if ok.sum() < cls.LIB_MIN_POINTS or np.std(ys[ok]) == 0 or np.std(y[ok]) == 0:
                    continue
                use = cls._signal_band(y[ok], ys[ok])
                yu, su = y[ok][use], ys[ok][use]
                if np.std(su) == 0 or np.std(yu) == 0:
                    continue
                r = float(np.corrcoef(yu, su)[0, 1])
                if best is None or r > best[0] or (r == best[0] and abs(sh) < abs(best[1])):
                    best = (r, float(sh), ok, ys, int(use.sum()))
            if best is None:
                continue
            r, sh, ok, ys, n_used = best
            scale, offset = np.polyfit(ys[ok], y[ok], 1)       # standard drawn over the spectrum
            out.append({'name': s['name'], 'class': s.get('class', ''),
                        'match': 100.0 * max(r, 0.0) ** 2, 'shift': sh, 'n': n_used,
                        'scale': float(scale), 'offset': float(offset), 'r': r})
        out.sort(key=lambda m: -m['match'])
        return out

    def _sp_build_library(self, parent):
        """Library box of the spectra window: folder, max shift, on/off. When on, every change of the
        picked spectra compares them again (`_sp_identify`, called by `_sp_update_legend`)."""
        self._lib_init()
        fl = tk.LabelFrame(parent, text="Library (identification)")
        fl.pack(side=tk.BOTTOM, fill=tk.X, padx=6, pady=(0, 4))
        tk.Checkbutton(fl, text="Compare with the library", variable=self.var_lib_on,
                       command=self._sp_library_toggled).pack(anchor='w')
        row = tk.Frame(fl)
        row.pack(anchor='w', fill=tk.X)
        tk.Label(row, text="Max shift (nm)", width=14, anchor='w').pack(side=tk.LEFT, padx=(4, 0))
        tk.Spinbox(row, textvariable=self.var_lib_shift, from_=0, to=30, increment=1, width=5).pack(side=tk.LEFT)
        self._sp_traces.append((self.var_lib_shift, self.var_lib_shift.trace_add(
            'write', lambda *a: self._sp_update_legend())))
        fb = tk.Frame(fl)
        fb.pack(anchor='w', padx=4, pady=2)
        tk.Button(fb, text="Matches...", command=self._sp_open_matches).pack(side=tk.LEFT)
        tk.Button(fb, text="Library folder...", command=self._choose_library).pack(side=tk.LEFT, padx=(4, 0))
        self._lib_info = tk.Label(fl, text="", fg='grey30', justify='left', wraplength=180)
        self._lib_info.pack(anchor='w', padx=4, pady=(0, 2))
        self._lib_show_info()

    LIB_DEFAULT_FOLDER = 'spectral library'

    def _lib_init(self):
        """Library state, once per session (spectra window and Peaks panel share it): the folder
        remembered in APP_CONFIG is loaded if it still exists."""
        if hasattr(self, 'var_lib_on'):
            return
        self.var_lib_on = tk.BooleanVar(value=False)
        self.var_lib_shift = tk.StringVar(value='5')
        self._library = []
        self._library_folder = None
        folder = self._app_config().get('library')
        if not (folder and os.path.isdir(folder)):
            # default: the folder beside the program (gitignored: the PhotochemCAD spectra are not ours to publish)
            folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), self.LIB_DEFAULT_FOLDER)
        if os.path.isdir(folder):
            self._set_library(folder, quiet=True)

    def _lib_show_info(self, extra=''):
        """Library description in the spectra window's box (`_lib_info`, one line per class) and under the
        Peaks panel's button (`_pk_lib_info`, one line); either may not exist."""
        if getattr(self, '_library_folder', None) is None:
            long_text = "No library: choose the folder of the standards."
            short_text = "Current library: none"
        else:
            name = os.path.basename(self._library_folder)
            long_text = "%d standards in %s" % (len(self._library), name)
            classes = self.library_classes(self._library)
            short_text = "Current library: %s (%d standards)" % (name, len(self._library))
            if any(classes):
                long_text += "".join("\n  %s: %d" % (c or "(main folder)", n) for c, n in classes.items())
        for attr, text in (('_lib_info', long_text), ('_pk_lib_info', short_text)):
            label = getattr(self, attr, None)
            if label is not None and label.winfo_exists():
                label.config(text=text + (extra if attr == '_lib_info' else ''))

    def _set_library(self, folder, quiet=False):
        try:
            standards, skipped = self.load_library(folder)
        except OSError as e:
            if not quiet:
                messagebox.showerror("Library", "Cannot read the folder:\n%s" % e)
            return False
        self._library, self._library_folder = standards, folder
        self._lib_show_info(("\nNot tables: %s" % ", ".join(skipped)) if skipped else '')
        return True

    def _choose_library(self):
        folder = filedialog.askdirectory(title="Folder of the standard spectra",
                                         initialdir=self._library_folder or self.current_dir)
        if not folder:
            return
        if self._set_library(folder):
            self._app_config_save(library=folder)
            if not self._library:
                messagebox.showwarning("Library", "No table of spectra (.txt, .csv) in that folder.")
            self.var_lib_on.set(bool(self._library))
            self._sp_update_legend()
            return True
        return False

    LIB_TOP_N = 10           # candidates kept per spectrum and listed in the matches window

    def _lib_max_shift(self):
        try:
            return float(self.var_lib_shift.get().replace(',', '.'))
        except ValueError:
            raise ValueError("Max shift (Library box of the spectra window) must be a number.")

    def _lib_candidates(self, wl, y, max_shift):
        """The LIB_TOP_N best standards for a spectrum, as stored in item['library']."""
        return [{'name': m['name'], 'class': m['class'], 'match': m['match'], 'shift': m['shift'], 'scale': m['scale'],
                 'offset': m['offset'], 'max_shift': max_shift}
                for m in self.match_spectrum(wl, y, self._library, max_shift)[:self.LIB_TOP_N]]

    @staticmethod
    def lib_assigned(item):
        """The standard assigned to a peak or picked spectrum: the one chosen by hand
        (item['library_choice'], kept while it stays among the candidates), else the best; None if none."""
        lib = item.get('library')
        if not lib:
            return None
        return next((m for m in lib if m['name'] == item.get('library_choice')), lib[0])

    def _lib_curve(self, wl, m):
        """Standard `m` (a candidate) on wavelengths `wl`, shifted and scaled as found."""
        s = next((s for s in self._library if s['name'] == m['name']), None)
        if s is None:
            return None
        ys = np.interp(wl, s['wl'] + m['shift'], s['y'], left=np.nan, right=np.nan)
        return m['scale'] * ys + m['offset']

    def _sp_identify(self, w):
        """Compare the visible picked spectra with the library; the assigned standard is drawn dashed over
        each one (gid 'libmatch', in the spectrum's colour, scaled and shifted as found). The candidates are
        in the matches window (`open_library_matches`), which is refreshed."""
        for a in [a for a in w.ax.lines if a.get_gid() == 'libmatch']:
            a.remove()
        on = getattr(self, 'var_lib_on', None) is not None and self.var_lib_on.get()
        shown = [k for k in self._chosen_spectra if k.get('visible', True)]
        if not on or not self._library or not shown:
            return
        try:
            max_shift = self._lib_max_shift()
        except ValueError as e:
            self._lib_show_info("\n" + str(e))
            return
        view = self._sp_view_range(w.ax)
        self._lib_view = view
        for k in shown:
            wl, y = self.in_view(k['wl'], k['y'], view)      # compared over what is on screen
            k['lib_range'] = (float(wl[0]), float(wl[-1])) if len(wl) else None
            k['library'] = self._lib_candidates(wl, y, max_shift)
            m = self.lib_assigned(k)
            if m is not None:
                w.ax.plot(wl, self._lib_curve(wl, m), ls='--', lw=1.0, color=k['color'], alpha=0.8,
                          gid='libmatch', label='_libmatch')
        if getattr(self, '_lib_source', None) == 'spectra':
            self._lib_refresh()

    @staticmethod
    def _sp_view_range(ax):
        """Wavelength limits of a zoomed or panned spectra plot; None while the axis is automatic (then
        everything picked is on screen)."""
        return None if ax.get_autoscalex_on() else tuple(sorted(ax.get_xlim()))

    @staticmethod
    def in_view(wl, y, view):
        """(wl, y) restricted to the limits `view` = (lo, hi); unchanged if view is None."""
        if view is None:
            return wl, y
        keep = (wl >= view[0]) & (wl <= view[1])
        return wl[keep], y[keep]

    def _sp_view_changed(self, w):
        """After a zoom, pan or Home of the spectra plot: compare again over the new range. Deferred to
        idle time, so a drag or the redraw's own autoscaling does not compare at every step."""
        def later():
            w.pending = False
            if (w.winfo_exists() and self._spec_win is w and getattr(self, 'var_lib_on', None) is not None
                    and self.var_lib_on.get() and self._sp_view_range(w.ax) != getattr(self, '_lib_view', None)):
                self._sp_update_legend()
        if not getattr(w, 'pending', False):
            w.pending = True
            w.after(150, later)

    def _sp_open_matches(self):
        if not self.var_lib_on.get():
            self.var_lib_on.set(True)
        self._sp_library_toggled()

    def _sp_library_toggled(self):
        self._sp_update_legend()
        if self.var_lib_on.get() and self._library:
            self.open_library_matches('spectra')

    # ---------------------------------------------------------------- matches window

    def _lib_items(self):
        """(label, item, wl, y) for the rows of the matches window: the identified peaks of the trace,
        or the visible picked spectra."""
        if getattr(self, '_lib_source', None) == 'peaks':
            c = self.chromatograms.get(self._lib_trace)
            return [] if c is None else [("Peak %d  %.3f min" % (p['n'], p['rt']), p) + tuple(p['lib_spectrum'])
                                         for p in c['peaks'] if 'library' in p and 'lib_spectrum' in p]
        return [("%.3f min" % k['t'], k, k['wl'], k['y']) for k in self._chosen_spectra
                if k.get('visible', True) and 'library' in k]

    def open_library_matches(self, source, trace=None, focus=None):
        """Window of the library candidates: compared spectra (top), the LIB_TOP_N candidates of the selected
        one with match % and shift (selecting one assigns it), the spectrum with the selected candidate
        drawn over it, and a short report of the settings. source 'peaks' (with the trace) or 'spectra'."""
        self._lib_source, self._lib_trace = source, trace
        w = getattr(self, '_lib_win', None)
        if w is None or not w.winfo_exists():
            w = self._lib_win = tk.Toplevel(self.root)
            w.geometry("1100x600")
            w.protocol("WM_DELETE_WINDOW", self._lib_close)
            left = tk.Frame(w)
            left.pack(side=tk.LEFT, fill=tk.Y, padx=6, pady=6)
            bold = ('Segoe UI', 9, 'bold')
            tk.Label(left, text="Compared spectra", font=bold).pack(anchor='w')
            w.items = ttk.Treeview(left, columns=('item', 'assigned', 'match'), show='headings', height=8,
                                   selectmode='browse')
            for c, t, wd, an in (('item', 'Spectrum', 130, 'w'), ('assigned', 'Assigned', 250, 'w'),
                                 ('match', 'Match %', 62, 'e')):
                w.items.heading(c, text=t)
                w.items.column(c, width=wd, anchor=an, stretch=False)
            w.items.pack(anchor='w')
            tk.Label(left, text="Candidates (select one to assign it)", font=bold).pack(anchor='w', pady=(8, 0))
            w.cands = ttk.Treeview(left, columns=('rank', 'name', 'class', 'match', 'shift'), show='headings',
                                   height=self.LIB_TOP_N, selectmode='browse')
            for c, t, wd, an in (('rank', '#', 30, 'e'), ('name', 'Standard', 250, 'w'), ('class', 'Class', 110, 'w'),
                                 ('match', 'Match %', 62, 'e'), ('shift', 'Shift (nm)', 70, 'e')):
                w.cands.heading(c, text=t)
                w.cands.column(c, width=wd, anchor=an, stretch=False)
            w.cands.pack(anchor='w')
            w.report = tk.Label(left, text="", justify='left', anchor='w', font=('Consolas', 9), fg='grey20')
            w.report.pack(anchor='w', pady=(8, 0))
            right = tk.Frame(w)
            right.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
            w.fig = Figure()
            w.ax = w.fig.add_subplot(111)
            w.canvas = FigureCanvasTkAgg(w.fig, master=right)
            NavigationToolbar2Tk(w.canvas, right).update()
            w.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
            w.items.bind('<<TreeviewSelect>>', lambda e: self._lib_show_candidates())
            w.cands.bind('<<TreeviewSelect>>', lambda e: self._lib_assign())
        w.title("Library matches - " + (trace if source == 'peaks' else "picked spectra"))
        self._lib_refresh(focus)
        w.deiconify()
        w.lift()

    def _lib_close(self):
        self._lib_win.destroy()
        self._lib_win = self._lib_source = None

    def _lib_refresh(self, focus=None):
        w = getattr(self, '_lib_win', None)
        if w is None or not w.winfo_exists():
            return
        sel = w.items.selection()
        old = self._lib_rows[int(sel[0])][1] if sel and int(sel[0]) < len(getattr(self, '_lib_rows', [])) else None
        self._lib_rows = self._lib_items()
        w.items.delete(*w.items.get_children())
        pick = 0
        for i, (label, it, _, _) in enumerate(self._lib_rows):
            w.items.insert('', 'end', iid=str(i), values=(label,) + self._lib_assigned_text(it))
            if it is (focus if focus is not None else old):
                pick = i
        if self._lib_rows:
            w.items.selection_set(str(pick))
            w.items.see(str(pick))
            self._lib_show_candidates(pick)
        else:
            w.cands.delete(*w.cands.get_children())
            w.ax.clear()
            w.canvas.draw_idle()
        self._lib_report()

    def _lib_assigned_text(self, it):
        m = self.lib_assigned(it)
        if m is None:
            return ("too weak" if it.get('library', []) is None else "no standard covers the range", '')
        manual = it.get('library_choice') == m['name']
        return (m['name'] + ("  (manual)" if manual else ''), '%.1f' % m['match'])

    def _lib_report(self):
        w = self._lib_win
        rows = self._lib_rows
        if self._lib_source == 'peaks':
            what = "apex (3 spectra) - background at the peak ends"
        else:
            what = "picked spectra as shown (zoom, baseline, despike, smoothing)"
        lines = ["Spectrum   " + what]
        if rows:
            used = rows[0][1].get('lib_range') if self._lib_source == 'spectra' else None
            lines.append("Range      %g-%g nm" % (used or (rows[0][2][0], rows[0][2][-1])))
            lines.append("Max shift  %g nm  (! = at the limit)" % rows[0][1]['library'][0]['max_shift']
                         if rows[0][1].get('library') else "Max shift  %s nm" % self.var_lib_shift.get())
        lines += ["Library    %d standards, %s" % (len(self._library), os.path.basename(self._library_folder or '')),
                  "Match      100 x r^2 over the common wavelengths",
                  "D2 lines   %s" % ("corrected" if self._sp_d2_on() else "as measured")]
        w.report.config(text="\n".join(lines))

    def _lib_current(self):
        sel = self._lib_win.items.selection()
        return self._lib_rows[int(sel[0])] if sel and int(sel[0]) < len(self._lib_rows) else None

    def _lib_show_candidates(self, index=None):
        w = self._lib_win
        row = self._lib_rows[index] if index is not None else self._lib_current()
        if row is None:
            return
        it = row[1]
        w.cands.delete(*w.cands.get_children())
        lib = it.get('library') or []
        for r, m in enumerate(lib):
            at_limit = m['max_shift'] and abs(m['shift']) >= abs(m['max_shift'])
            w.cands.insert('', 'end', iid=str(r), values=(r + 1, m['name'], m.get('class', ''), '%.1f' % m['match'],
                                                          ('%+g' % m['shift']) + ('!' if at_limit else '')))
        a = self.lib_assigned(it)
        if a is not None:
            r = lib.index(a)
            w.cands.selection_set(str(r))
            w.cands.see(str(r))
        self._lib_plot(row, a)

    def _lib_plot(self, row, m):
        w = self._lib_win
        label, it, wl, y = row
        if self._lib_source == 'spectra' and it.get('lib_range'):
            wl, y = self.in_view(wl, y, it['lib_range'])      # the range that was compared
        w.ax.clear()
        w.ax.plot(wl, y, color='black', lw=1.2, label=label)
        if m is not None:
            w.ax.plot(wl, self._lib_curve(wl, m), color='red', ls='--', lw=1.2,
                      label="%s  %.1f%%%s" % (m['name'], m['match'], ('  %+g nm' % m['shift']) if m['shift'] else ''))
        w.ax.set_xlabel("Wavelength (nm)")
        w.ax.set_ylabel("Absorbance (mAU)")
        w.ax.legend(loc='upper right', fontsize=8)
        if psk is not None:
            psk.style(w.ax, w.fig, set_size=False)
        w.fig.tight_layout()
        w.canvas.draw_idle()

    def _lib_assign(self):
        """Selecting a candidate assigns it to the selected spectrum (rank 1 = back to automatic)."""
        w = self._lib_win
        row, sel = self._lib_current(), w.cands.selection()
        if row is None or not sel:
            return
        it = row[1]
        m = it['library'][int(sel[0])]
        if m is self.lib_assigned(it):
            self._lib_plot(row, m)
            return
        it['library_choice'] = None if m is it['library'][0] else m['name']
        self._dirty = True
        w.items.item(w.items.selection()[0], values=(row[0],) + self._lib_assigned_text(it))
        self._lib_plot(row, m)
        if self._lib_source == 'peaks':
            if self._pk_trace == self._lib_trace and getattr(self, 'tab_peaks', None) is not None:
                self._pk_fill(self._lib_trace)
        else:
            self._sp_update_legend()          # redraws the dashed standards, the choice is kept by name

    LIB_MIN_SIGNAL = 1.0     # mAU: a peak spectrum lower than this (max - min over the range) is not compared

    @staticmethod
    def peak_spectrum(d, rt, start, end, half=1):
        """Spectrum of a peak from DAD dataset `d`: the mean of the 2*half+1 spectra around the apex `rt`,
        minus the background, a straight line in time between the spectra at the peak's start and end
        (mean of three each). For a peak integrated valley to valley the background is the valley's,
        which still holds part of the neighbours; for a deconvolution component it is the group's
        ends. Returns (wl, y) over the whole acquired range."""
        t, S = d['t'], d['S']

        def mean_at(time):
            i = int(np.argmin(np.abs(t - time)))
            return S[max(i - half, 0):i + half + 1].mean(axis=0)
        apex = mean_at(rt)
        b0, b1 = mean_at(start), mean_at(end)
        f = 0.0 if end <= start else min(max((rt - start) / (end - start), 0.0), 1.0)
        return d['wl'].copy(), apex - (b0 + f * (b1 - b0))

    def _trace_dataset(self, name):
        """Name of the DAD dataset a trace comes from: the one it was extracted from, or the .D folder of
        its .ch file (derived traces keep the 'Source' of theirs); None if there is none loaded."""
        c = self.chromatograms[name]
        e = c.get('estr')
        if e and e.get('ds') in self.spectra:
            return e['ds']
        src = str(c['info'].get('Source', ''))
        if src.endswith(' (dad .uv)') and src[:-10] in self.spectra:
            return src[:-10]
        folder = os.path.basename(os.path.dirname(src))
        base = os.path.splitext(folder)[0] if folder.lower().endswith('.d') else None
        return base if base in self.spectra else None

    def identify_peaks(self, name):
        """Compare the spectrum of every peak of trace `name` (`peak_spectrum`, cut to the Spectrum range,
        deuterium lines corrected if that box is ticked) with the library; stores the best three in
        peak['library'] (None for a spectrum weaker than LIB_MIN_SIGNAL). Returns (dataset, wavelength range
        used); ValueError, in words, when there is nothing to compare."""
        ds = self._trace_dataset(name)
        if ds is None:
            raise ValueError("The trace has no DAD spectra loaded (.uv of its .D folder).")
        if not self._library:
            raise ValueError("No library: choose the folder of the standards (Library folder...).")
        peaks = self.chromatograms[name]['peaks']
        if not peaks:
            raise ValueError("No peaks in the table: detect them first.")
        d = self.spectra[ds]
        idx = self._sp_wl_slice(d) if hasattr(self, 'var_sp_w0') else np.arange(len(d['wl']))
        try:
            max_shift = float(self.var_lib_shift.get().replace(',', '.'))
        except ValueError:
            raise ValueError("Max shift (spectra window, Library box) must be a number.")
        for p in peaks:
            wl, y = self.peak_spectrum(d, p['rt'], p['start'], p['end'])
            wl, y = wl[idx], y[idx]
            if self._sp_d2_on():
                y, _ = self.correct_deuterium(wl, y)
            p['lib_spectrum'] = (wl, y)
            if np.ptp(y) < self.LIB_MIN_SIGNAL:
                p['library'] = None
                continue
            p['library'] = self._lib_candidates(wl, y, max_shift)
        return ds, (float(d['wl'][idx[0]]), float(d['wl'][idx[-1]]))

    def _pk_identify(self):
        n = self._single_selection("Identify")
        if n is None:
            return
        self._lib_init()
        if not self._library:
            if not self._choose_library():
                return
        try:
            self.identify_peaks(n)
        except ValueError as e:
            messagebox.showerror("Identify", str(e))
            return
        self._dirty = True
        self._pk_fill(n)
        self.open_library_matches('peaks', n, focus=self._pk_selected_peak())

    def _pk_selected_peak(self):
        if self._pk_trace not in self.chromatograms:
            return None
        peaks = self.chromatograms[self._pk_trace]['peaks']
        sel = self.tab_peaks.selection()
        return peaks[int(sel[0]) - 1] if sel and int(sel[0]) <= len(peaks) else None

    def _pk_open_matches(self, event=None):
        """Double click on a row of the peak table: its candidates in the matches window."""
        p = self._pk_selected_peak()
        if p is not None and 'library' in p and 'lib_spectrum' in p:
            self.open_library_matches('peaks', self._pk_trace, focus=p)

    def _sp_apply_range(self):
        """Cut every picked spectrum to the range of the fields, from the full DAD spectrum it came from,
        then redo despike and smoothing. While the text is not a valid range (half typed, no points left)
        the spectra stay as they are and the reason is shown under the fields."""
        problem = None
        for k in self._chosen_spectra:
            d = self.spectra.get(k['dataset'])
            if d is None or 'i' not in k:
                continue
            try:
                idx = self._sp_wl_slice(d)
            except ValueError as e:
                problem = str(e)
                break
            k['wl'] = d['wl'][idx].copy()
            k['y_raw'] = d['S'][k['i']][idx].copy()
        info = getattr(self, '_sp_range_info', None)
        if info is not None and info.winfo_exists():
            info.config(text=problem or "Empty = whole acquired range", fg='red3' if problem else 'grey30')
        if problem is None and self._chosen_spectra:
            self._sp_apply_smoothing()
            w = self._spec_win
            if w is not None:
                w.ax.relim(visible_only=True)
                w.ax.autoscale(enable=True)       # a new range: show all of it
                w.canvas.draw_idle()

    # ------------------------------------------------------------------ local baseline of picked spectra

    @staticmethod
    def local_bases(t, y, at, peaks=()):
        """Times (t0, t1) of the local baseline around time `at` of a trace: the ends of the table peak that
        contains it, else the feet of the maximum reached by going uphill from `at`."""
        for p in peaks:
            if p['start'] <= at <= p['end']:
                return float(p['start']), float(p['end'])
        ys = savgol_filter(y, 15, 2) if len(y) > 15 else np.asarray(y)
        j = int(np.argmin(np.abs(t - at)))
        last = len(ys) - 1
        while True:                                   # climb to the top
            step = max((i for i in (j - 1, j + 1) if 0 <= i <= last), key=lambda i: ys[i])
            if ys[step] <= ys[j]:
                break
            j = step

        def foot(i, d, reach=5):
            # down to the valley, or to where the descent has flattened out: on a drifting baseline the
            # signal keeps falling on one side of the peak and there is no valley to stop at
            steepest = 0.0
            while 0 <= i + d * reach <= last:
                drop = ys[i] - ys[i + d * reach]
                steepest = max(steepest, drop)
                if drop <= 0.03 * steepest:
                    break
                i += d
            return i
        return float(t[foot(j, -1)]), float(t[foot(j, 1)])

    @staticmethod
    def baseline_spectrum(d, at, t0, t1, half=1):
        """Background spectrum at time `at`: straight line in time between the spectra at t0 and t1 (mean of
        2*half+1 each), held constant outside them."""
        def mean_at(time):
            i = int(np.argmin(np.abs(d['t'] - time)))
            return d['S'][max(i - half, 0):i + half + 1].mean(axis=0)
        b0, b1 = mean_at(t0), mean_at(t1)
        f = 0.0 if t1 <= t0 else min(max((at - t0) / (t1 - t0), 0.0), 1.0)
        return b0 + f * (b1 - b0)

    def _sp_auto_bases(self, d, ds, at):
        """Automatic baseline times of a spectrum picked at `at`, from the trace selected in the list if it
        belongs to the dataset, else another trace of it, else the mean signal of the DAD."""
        names = [n for n in self.chromatograms if self._trace_dataset(n) == ds]
        selected = [n for n in self._selected() if n in names]
        name = (selected or names or [None])[0]
        if name is None:
            return self.local_bases(d['t'], d['S'].mean(axis=1), at)
        c = self.chromatograms[name]
        return self.local_bases(c['df'].index.to_numpy(), c['df']['mAU'].to_numpy(), at, c.get('peaks', ()))

    def _sp_baseline_times(self, k):
        """(t0, t1) used for the picked spectrum `k`, None if the correction is off. A typed time replaces
        the automatic pair: one field = that spectrum, two = the line between them. ValueError in words."""
        if not hasattr(self, 'var_sp_bl_on') or not self.var_sp_bl_on.get():
            return None
        try:
            typed = [float(v.get().strip().replace(',', '.'))
                     for v in (self.var_sp_bl_0, self.var_sp_bl_1) if v.get().strip()]
        except ValueError:
            raise ValueError("Baseline times must be numbers (min).")
        if typed:
            return min(typed), max(typed)
        return k.get('auto_bases')

    def _sp_set_baselines(self):
        """k['base'] (None = no correction) for every picked spectrum; returns the text of the info line."""
        used, problem = [], None
        for k in self._chosen_spectra:
            k['base'] = k['base_times'] = None
            d = self.spectra.get(k['dataset']) if hasattr(self, 'spectra') else None
            try:
                times = self._sp_baseline_times(k)
            except ValueError as e:
                times, problem = None, str(e)
            if d is None or times is None:
                continue
            full = self.baseline_spectrum(d, k['t'], *times)
            k['base'] = full[np.isin(d['wl'], k['wl'])]
            k['base_times'] = times
            used.append("%.2f: %.2f-%.2f" % ((k['t'],) + times))
        return problem, "\n".join(used)

    def _sp_build_baseline(self, parent):
        """Local baseline box of the spectra window."""
        if not hasattr(self, 'var_sp_bl_on'):
            self.var_sp_bl_on = tk.BooleanVar(value=False)
            self.var_sp_bl_0, self.var_sp_bl_1 = tk.StringVar(value=''), tk.StringVar(value='')
        fr = tk.LabelFrame(parent, text="Local baseline")
        fr.pack(side=tk.BOTTOM, fill=tk.X, padx=6, pady=(0, 4))
        tk.Checkbutton(fr, text="Subtract", variable=self.var_sp_bl_on,
                       command=self._sp_apply_smoothing).pack(anchor='w')
        row = tk.Frame(fr)
        row.pack(anchor='w', fill=tk.X)
        tk.Label(row, text="At (min)", width=10, anchor='w').pack(side=tk.LEFT, padx=(4, 0))
        tk.Entry(row, textvariable=self.var_sp_bl_0, width=6).pack(side=tk.LEFT)
        tk.Entry(row, textvariable=self.var_sp_bl_1, width=6).pack(side=tk.LEFT, padx=(2, 0))
        self._sp_bl_info = tk.Label(fr, text="Empty = peak ends", fg='grey30', justify='left', wraplength=180)
        self._sp_bl_info.pack(anchor='w', padx=4, pady=(0, 2))
        for var in (self.var_sp_bl_0, self.var_sp_bl_1):
            self._sp_traces.append((var, var.trace_add('write', lambda *a: self._sp_apply_smoothing())))

    def _sp_despike_settings(self):
        """Keyword arguments of despike() if spike removal is on and the fields are valid, None if it is
        off; ValueError, in words, for invalid fields (empty From/To = no limit)."""
        if not hasattr(self, 'var_sp_ds_on') or not self.var_sp_ds_on.get():
            return None

        def number(var, kind=float):
            text = var.get().strip().replace(',', '.')
            return kind(float(text)) if text else None
        try:
            window = number(self.var_sp_ds_window, int)
            threshold = number(self.var_sp_ds_threshold)
            lo, hi = number(self.var_sp_ds_from), number(self.var_sp_ds_to)
        except ValueError:
            raise ValueError("Range, window and threshold must be numeric.")
        whole = self.var_sp_ds_whole.get()
        if whole and (lo is None or hi is None):
            raise ValueError("Whole interval needs both From and To.")
        if not whole and (window is None or window < 3 or threshold is None or threshold <= 0):
            raise ValueError("Window at least 3 points, threshold above 0.")
        if lo is not None and hi is not None and lo > hi:
            lo, hi = hi, lo
        return dict(window=window | 1 if window else 11, threshold=threshold or 8.0, lo=lo, hi=hi,
                    whole_range=whole)

    def _sp_process(self, k, despike, smoothing, deuterium=False):
        """y of a picked spectrum from its raw data: deuterium lines corrected (if asked), spikes removed
        (if asked), then smoothed. Stores the replaced points in k['spikes'] and the description for the
        CSV header in k['smooth']."""
        y, tags = k['y_raw'], []
        if k.get('base') is not None:
            y = y - k['base']
            tags.append('BL%.2f-%.2fmin' % k['base_times'])
        k['spikes'] = None
        if deuterium:
            y, flagged = self.correct_deuterium(k['wl'], y)
            if flagged.any():
                k['spikes'] = flagged
                tags.append('D2')
        if despike is not None:
            y, flagged = self.despike(k['wl'], y, **despike)
            k['spikes'] = flagged if k['spikes'] is None else (k['spikes'] | flagged)
            where = ('%g-%g' % (despike['lo'], despike['hi']) if despike['lo'] is not None and despike['hi'] is not None
                     else '%s-%s' % (despike['lo'] if despike['lo'] is not None else '', despike['hi'] if despike['hi'] is not None else '')
                     if despike['lo'] is not None or despike['hi'] is not None else '')
            if despike['whole_range']:
                tags.append('DS%snm' % where)
            else:
                tags.append('DS%d/%g' % (despike['window'], despike['threshold']) + ('@%snm' % where if where else ''))
        y, tag = self.smooth_spectrum(y, *smoothing)
        k['y'] = y
        k['smooth'] = ' '.join(tags + ([tag] if tag else []))

    def _sp_smoothing_settings(self):
        if not hasattr(self, 'var_sp_sm_amount'):
            return 0.0, 'savgol', 2
        return self.var_sp_sm_amount.get(), self.var_sp_sm_method.get(), self.var_sp_sm_poly.get()

    def _sp_apply_smoothing(self):
        """Apply the window's spike removal and smoothing to every picked spectrum (always from its raw
        data)."""
        amount, method, poly = self._sp_smoothing_settings()
        try:
            despike = self._sp_despike_settings()
            ds_problem = None
        except ValueError as e:
            despike, ds_problem = None, str(e)
        d2 = self._sp_d2_on()
        bl_problem, bl_used = self._sp_set_baselines()
        info = getattr(self, '_sp_bl_info', None)
        if info is not None and info.winfo_exists():
            info.config(text=bl_problem or bl_used or "Empty = peak ends", fg='red3' if bl_problem else 'grey30')
        for k in self._chosen_spectra:
            self._sp_process(k, despike, (amount, method, poly), d2)
            k['line'].set_data(k['wl'], k['y'])      # x too: the range may have changed
        if getattr(self, '_sp_ds_info', None) is not None and self._sp_ds_info.winfo_exists():
            if ds_problem:
                text = ds_problem
            elif despike is None and not d2:
                text = "Off"
            elif not self._chosen_spectra:
                text = "Applies to the spectra picked"
            else:
                text = "Points replaced: " + ", ".join(
                    str(int(k['spikes'].sum()) if k['spikes'] is not None else 0) for k in self._chosen_spectra)
            self._sp_ds_info.config(text=text, fg='red3' if ds_problem else 'grey30')
        if getattr(self, '_sp_sm_info', None) is not None and self._sp_sm_info.winfo_exists():
            for b in self._sp_poly_buttons:
                b.config(state='normal' if method == 'savgol' else 'disabled')
            tags = sorted({t for k in self._chosen_spectra for t in k['smooth'].split() if t[:2] in ('SG', 'MA')})
            if amount == 0 or (self._chosen_spectra and not tags):
                text = "No smoothing"
            elif tags:
                text = "Window: " + ", ".join(t.split('/')[0][2:] for t in tags) + " points"
            else:
                text = "Applied to the spectra picked"
            self._sp_sm_info.config(text=text)
        if self._chosen_spectra:
            self._sp_update_legend()

    def _sp_window_closed(self, event, w):
        """When the spectra window closes, the lines on the chromatogram disappear too."""
        if event.widget is not w:
            return
        self._chosen_spectra = []
        self._spec_win = None
        try:
            self._update_markers()
        except Exception:
            pass

    def _sp_update_legend(self):
        w = self._spec_win
        if w is None:
            return
        visible_ones = [k['line'] for k in self._chosen_spectra if k.get('visible', True)]
        for a in [a for a in w.ax.lines if a.get_gid() == 'spikes']:
            a.remove()
        xs, ys = [], []
        for k in self._chosen_spectra:
            if k.get('visible', True) and k.get('spikes') is not None and k['spikes'].any():
                xs.extend(k['wl'][k['spikes']])
                base = k.get('base')
                ys.extend((k['y_raw'] if base is None else k['y_raw'] - base)[k['spikes']])
        if xs:
            w.ax.plot(xs, ys, ls='none', marker='x', ms=6, color='red', gid='spikes')
            w.ax.legend(handles=visible_ones, loc='upper right')
        elif w.ax.get_legend() is not None:
            w.ax.get_legend().remove()
        self._sp_mark_deuterium(w.ax)
        self._sp_identify(w)
        w.ax.relim(visible_only=True)
        w.ax.autoscale_view()       # respects the zoom: acts only on the axes that are still automatic
        w.canvas.draw_idle()

    def _sp_mark_deuterium(self, ax):
        """Shade the deuterium lamp lines that fall inside the visible spectra and label them as
        artefacts (gid 'd2'); redrawn with the legend, so they follow the picked range."""
        for a in [a for a in ax.patches + ax.texts if a.get_gid() == 'd2']:
            a.remove()
        shown = [k for k in self._chosen_spectra if k.get('visible', True) and len(k['wl'])]
        if not shown:
            return
        lo = min(float(np.min(k['wl'])) for k in shown)
        hi = max(float(np.max(k['wl'])) for k in shown)
        note = ', corrected' if self._sp_d2_on() else ''
        for line, (z0, z1) in zip(self.DEUTERIUM_LINES_NM, self.DEUTERIUM_ZONES_NM):
            if lo <= line <= hi:
                ax.axvspan(z0, z1, color='orange', alpha=0.18, lw=0, gid='d2')
                # label left of the shaded zone, so that it does not cover the artefact itself
                ax.annotate('D2 lamp line %g nm\n(artefact%s)' % (line, note), (z0, 1.0),
                            xycoords=('data', 'axes fraction'), xytext=(-2, -3), textcoords='offset points',
                            rotation=90, va='top', ha='right', fontsize=7, color='darkorange', gid='d2')

    def _sp_list_row(self, w, k):
        """Add to the window's list the row for spectrum `k` (tick + remove)."""
        row = tk.Frame(w.f_rows)
        row.pack(fill=tk.X, anchor='w')
        var = tk.BooleanVar(value=k.get('visible', True))
        tk.Checkbutton(row, text='%.3f min' % k['t'], variable=var, fg=k['color'], anchor='w',
                       font=('Segoe UI', 9, 'bold'), command=lambda: self._sp_toggle(k, var.get())
                       ).pack(side=tk.LEFT)
        tk.Button(row, text='\u2715', width=2, relief=tk.FLAT,
                  command=lambda: self._sp_remove(k)).pack(side=tk.RIGHT, padx=2)
        k['row'] = row
        k['var'] = var

    def _sp_toggle(self, k, visible):
        k['visible'] = bool(visible)
        k['line'].set_visible(bool(visible))
        self._sp_update_legend()
        self._update_markers()

    def _sp_remove(self, k):
        if k not in self._chosen_spectra:
            return
        self._chosen_spectra.remove(k)
        try:
            k['line'].remove()
            k['row'].destroy()
        except Exception:
            pass
        self._sp_update_legend()
        self._update_markers()

    def _sp_clear(self):
        for k in list(self._chosen_spectra):
            self._sp_remove(k)

    def _sp_spectrum_at(self, t_min):
        """Add to the spectra window the spectrum nearest to t_min."""
        d = self._sp_dataset()
        if d is None:
            return
        k = int(np.argmin(np.abs(d['t'] - t_min)))
        try:
            idx = self._sp_wl_slice(d)
        except ValueError as e:
            messagebox.showerror("Spectra", str(e))
            return
        w = self._sp_window()
        colors = matplotlib.rcParams['axes.prop_cycle'].by_key()['color']
        color = colors[self._sp_color_n % len(colors)]
        self._sp_color_n += 1
        t = float(d['t'][k])
        raw = d['S'][k][idx].copy()
        chosen = {'dataset': self.var_sp_set.get(), 't': t, 'i': k, 'wl': d['wl'][idx].copy(), 'y_raw': raw,
                  'color': color, 'visible': True}     # 'i': row of the DAD cube, to cut it again
        chosen['auto_bases'] = self._sp_auto_bases(d, chosen['dataset'], t)
        try:
            despike = self._sp_despike_settings()
        except ValueError:
            despike = None
        self._sp_process(chosen, despike, self._sp_smoothing_settings(), self._sp_d2_on())
        chosen['line'], = w.ax.plot(chosen['wl'], chosen['y'], lw=1, color=color, label='%.3f min' % t)
        self._chosen_spectra.append(chosen)
        self._sp_list_row(w, chosen)
        self._sp_apply_smoothing()      # also fills the 'Points replaced' and window lines, and the legend
        self._update_markers()       # dashed line on the chromatogram, same color
        w.lift()

    def _sp_show(self):
        try:
            self._sp_spectrum_at(float(self.var_sp_t.get().replace(',', '.')))
        except ValueError:
            messagebox.showerror("Spectra", "Invalid time.")

    def _press_spectrum(self, event):
        # remember where the button was pressed: needed to tell a click from a drag
        self._press_pos = (event.x, event.y) if event.button == 1 else None

    def _click_spectrum(self, event):
        """Click on the chromatogram = spectrum at that time.

        The decision is taken on button release: it is a click if the mouse moved less than 5 pixels. This
        way it also works with the zoom (magnifier) or pan tool active: those tools work only
        by dragging, and a drag (zoom on a rectangle, panning) is not a click.
        Shift+click counts even with the checkbox off."""
        press, self._press_pos = getattr(self, '_press_pos', None), None
        if (press is None or event.inaxes is not self.ax or event.button != 1
                or event.xdata is None or not self.spectra):
            return
        if np.hypot(event.x - press[0], event.y - press[1]) >= 5:
            return
        shift = event.key is not None and 'shift' in str(event.key)
        if not shift and not self.var_click_spec.get():
            return
        self.var_sp_t.set('%.3f' % event.xdata)
        self._sp_spectrum_at(event.xdata)

    def _sp_map(self):
        d = self._sp_dataset()
        if d is None:
            return
        try:
            idx = self._sp_wl_slice(d)
        except ValueError as e:
            messagebox.showerror("Time-wavelength map", str(e))
            return
        w = tk.Toplevel(self.root)
        w.title("Time-wavelength map")
        w.geometry("800x520")
        fig = Figure()
        ax = fig.add_subplot(111)
        S, wl = d['S'][:, idx], d['wl'][idx]
        lim = float(np.percentile(np.abs(S), 99))
        im = ax.imshow(S.T, aspect='auto', origin='lower', cmap='viridis', vmin=0, vmax=lim,
                       extent=[d['t'][0], d['t'][-1], wl[0], wl[-1]])
        ax.set_xlabel("Time (min)")
        ax.set_ylabel("Wavelength (nm)")
        fig.colorbar(im, ax=ax, label="mAU")
        fig.tight_layout()
        cv = FigureCanvasTkAgg(fig, master=w)
        NavigationToolbar2Tk(cv, w).update()
        cv.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        cv.draw()

    # ------------------------------------------------------------------ export and session
    def peaks_table(self):
        """DataFrame with the peaks of all traces: those computed here (Source = HPLCManager) and
        those written by ChemStation in the REPORTnn.CSV (Source = ChemStation), one per row."""
        rows = []
        for n, c in self.chromatograms.items():
            for p in c['peaks']:
                q = p.get('quant')
                extra = {} if q is None else {
                    'Epsilon (L/mol/cm)': q['epsilon'], 'Cell path (mm)': q['path_mm'],
                    'Flow (mL/min)': q['flow'], 'Injected volume (uL)': q['injection'],
                    'Molar mass (g/mol)': q['molar_mass'], 'Amount (mol)': q['moles'],
                    'Concentration (uM)': q['conc_uM'], 'Mass injected (ng)': q['mass_ng']}
                rows.append({**extra, 'Trace': n, 'Source': 'HPLCManager', 'Peak': p['n'], 'RT (min)': p['rt'],
                              'Height (mAU)': p['height'], 'Area (mAU*s)': p['area'],
                              'Area %': p['pct'], 'Start (min)': p['start'], 'End (min)': p['end'],
                              'Width (min)': np.nan,
                              'Type': ('Deconvolved %s' % ('EMG' if p['fit']['shape'] == 'emg' else 'Gaussian'))
                              if 'fit' in p else '', **self._ident_columns(p)})
            for p in c['cs_peaks']:
                rows.append({'Trace': n, 'Source': 'ChemStation', 'Peak': p['n'], 'RT (min)': p['rt'],
                              'Height (mAU)': p['height'], 'Area (mAU*s)': p['area'],
                              'Area %': p['area_pct'], 'Start (min)': np.nan, 'End (min)': np.nan,
                              'Width (min)': p['width'], 'Type': p['kind']})
        columns = ['Trace', 'Source', 'Peak', 'RT (min)', 'Height (mAU)', 'Area (mAU*s)', 'Area %',
                   'Start (min)', 'End (min)', 'Width (min)', 'Type']
        if any('Amount (mol)' in r for r in rows):
            columns += ['Epsilon (L/mol/cm)', 'Cell path (mm)', 'Flow (mL/min)', 'Injected volume (uL)',
                        'Molar mass (g/mol)', 'Amount (mol)', 'Concentration (uM)', 'Mass injected (ng)']
        if any('Library' in r for r in rows):
            columns += self.LIB_CSV_COLUMNS
        return pd.DataFrame(rows, columns=columns)

    LIB_CSV_COLUMNS = ['Library', 'Library match %', 'Library shift (nm)', 'Library choice', 'Library candidates']

    @classmethod
    def _ident_columns(cls, p):
        """Peaks CSV columns of the library comparison: the assigned standard, whether it is the best or
        chosen by hand, and all the candidates with their match %."""
        if 'library' not in p:
            return {}
        m = cls.lib_assigned(p)
        if m is None:
            return {'Library': 'too weak' if p['library'] is None else 'none', 'Library match %': np.nan,
                    'Library shift (nm)': np.nan, 'Library choice': '', 'Library candidates': ''}
        return {'Library': m['name'], 'Library match %': round(m['match'], 2), 'Library shift (nm)': m['shift'],
                'Library choice': 'manual' if p.get('library_choice') == m['name'] else 'best',
                'Library candidates': '; '.join('%s %.1f' % (c['name'], c['match']) for c in p['library'])}

    def spectra_table(self):
        """DataFrame of the picked and selected (ticked) spectra in the spectra window:
        wavelength + one column per spectrum, headed with dataset, time and smoothing (if any)."""
        chosen = [k for k in self._chosen_spectra if k.get('visible', True)]
        if not chosen:
            return pd.DataFrame()
        columns = []
        for k in chosen:
            name = '%s t=%.3f min' % (k['dataset'], k['t'])
            if k.get('smooth'):
                name += ' ' + k['smooth']
            columns.append(pd.Series(k['y'], index=pd.Index(k['wl'], name='Wavelength (nm)'), name=name))
        return pd.concat(columns, axis=1).sort_index()

    def _choose_save_file(self, title, extension, types):
        return filedialog.asksaveasfilename(title=title, initialdir=self.current_dir,
                                            defaultextension=extension, filetypes=types)

    def _write_csv(self, df, path, title, index_pos=True):
        try:
            df.to_csv(path, sep=';', na_rep='', encoding='latin-1', index=index_pos)
        except Exception as e:
            traceback.print_exc()
            messagebox.showerror(title, "Save failed:\n%s" % e)
            return False
        self.current_dir = os.path.dirname(path)
        return True

    def export_peaks(self):
        df = self.peaks_table()
        if df.empty:
            messagebox.showinfo("Export Peaks", "No peaks: use Tools > Peaks (Detect & integrate) "
                                "or open a .D folder with the recorded channels (ChemStation peaks).")
            return
        path = self._choose_save_file("Export Peaks", '.csv', [("CSV", "*.csv")])
        if path and self._write_csv(df, path, "Export Peaks", index_pos=False):
            messagebox.showinfo("Export Peaks", "%d peaks saved:\n%s" % (len(df), path))

    def export_spectra(self):
        df = self.spectra_table()
        if df.empty:
            messagebox.showinfo("Export Spectra", "No spectrum picked: click on the chromatogram "
                                "(Tools > Spectra) or use 'Spectrum at (min)' and Show.")
            return
        path = self._choose_save_file("Export Spectra", '.csv', [("CSV", "*.csv")])
        if path and self._write_csv(df, path, "Export Spectra"):
            messagebox.showinfo("Export Spectra", "%d spectra saved:\n%s" % (df.shape[1], path))

    def export_full_dad(self):
        """The whole DAD cube of the selected dataset: one row per time, one column per wavelength
        (with 13493 spectra x 201 wavelengths the file is about 25 MB)."""
        d = self._sp_dataset()
        if d is None:
            messagebox.showinfo("Export Full DAD Data", "No DAD data loaded (open a .D folder with the .uv).")
            return
        path = self._choose_save_file("Export Full DAD Data", '.csv', [("CSV", "*.csv")])
        if not path:
            return
        df = pd.DataFrame(d['S'], index=pd.Index(d['t'], name='Time (min)'),
                          columns=['%g' % w for w in d['wl']])
        self.root.config(cursor='watch')
        self.root.update_idletasks()
        try:
            ok = self._write_csv(df, path, "Export Full DAD Data")
        finally:
            self.root.config(cursor='')
        if ok:
            messagebox.showinfo("Export Full DAD Data", "%d spectra x %d wavelengths saved:\n%s"
                                % (df.shape[0], df.shape[1], path))

    def _session_data(self):
        return {'version': 1, 'chromatograms': self.chromatograms, 'spectra': self.spectra,
                'sp_live': dict(self._sp_live), 'include_ch': bool(self.var_include_ch.get()),
                'instrument': self.instrument}

    def _apply_session(self, data):
        self.chromatograms = data['chromatograms']
        self.spectra = data.get('spectra', {})
        self.instrument = data.get('instrument', {})
        self._instr_close()
        self._sp_live = dict(data.get('sp_live', {}))
        self._sp_close_window()
        self._reset_view = True
        for w in self.f_tool_host.winfo_children():
            w.destroy()
        for attr in ('var_sp_set', 'var_sp_l'):          # the Spectra panel is rebuilt from scratch
            if hasattr(self, attr):
                delattr(self, attr)
        self.refresh_view()
        if self.spectra:
            self.open_spectra()

    def save_session(self):
        """Save traces (including derived ones), peaks and DAD spectra in a single file, to
        resume the work later without redoing the steps."""
        if not self.chromatograms:
            messagebox.showwarning("Save Session", "No chromatogram loaded.")
            return
        path = self._choose_save_file("Save Session", '.hplcsession',
                                             [("HPLC Manager Session", "*.hplcsession"), ("All Files", "*.*")])
        if not path:
            return
        try:
            with gzip.open(path, 'wb') as f:
                pickle.dump(self._session_data(), f)
        except Exception as e:
            traceback.print_exc()
            messagebox.showerror("Save Session", "Save failed:\n%s" % e)
            return
        self.current_dir = os.path.dirname(path)
        self._dirty = False
        messagebox.showinfo("Save Session", "Session saved:\n%s" % path)

    def open_session(self):
        """Load a saved session, replacing everything currently loaded."""
        if self._dirty and not messagebox.askyesno(
                "Open Session", "There are derived traces that were neither exported nor saved. Discard them and open the session?"):
            return
        path = filedialog.askopenfilename(initialdir=self.current_dir, title="Open Session",
                                          filetypes=[("HPLC Manager Session", "*.hplcsession"), ("All Files", "*.*")])
        if not path:
            return
        try:
            with gzip.open(path, 'rb') as f:
                data = pickle.load(f)
            if not isinstance(data, dict) or 'chromatograms' not in data:
                raise ValueError("not an HPLC Manager session")
        except Exception as e:
            traceback.print_exc()
            messagebox.showerror("Open Session", "Opening the session failed:\n%s" % e)
            return
        self.current_dir = os.path.dirname(path)
        self._apply_session(data)
        self._dirty = False

    def _clean_copy(self, fig):
        """What belongs only to the live view and must not reach a file or the editor: the markers of the picked
        spectra (PlotStyleKit calls this on its own copy of the figure)."""
        for ax in fig.axes:
            for a in list(ax.lines) + list(ax.texts) + list(ax.collections):
                if a.get_gid() in ('marker', 'pkhl'):
                    a.remove()

    def _plain_copy(self):
        """Copy of the figure as it is, for when PlotStyleKit is not in use."""
        self._clear_cursor()
        fig = pickle.loads(pickle.dumps(self.fig))
        self._clean_copy(fig)
        return fig

    def save_figure_image(self):
        if not self.chromatograms:
            messagebox.showwarning("Save Figure Image", "No chromatogram loaded.")
            return
        self._clear_cursor()
        if psk is not None:       # Origin 'single' (4:3) copy, the legend where it was put
            path = psk.save_image_dialog(self.fig, self.root, initialdir=self.current_dir, clean=self._clean_copy,
                                         unpin=False)
            if path:
                self.current_dir = os.path.dirname(path)
            return
        path = self._choose_save_file("Save Figure Image", '.png', [
            ("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg"), ("All Files", "*.*")])
        if not path:
            return
        try:
            self._plain_copy().savefig(path, dpi=300)
        except Exception as e:
            traceback.print_exc()
            messagebox.showerror("Save Figure Image", "Save failed:\n%s" % e)
            return
        self.current_dir = os.path.dirname(path)
        messagebox.showinfo("Save Figure Image", "Figure saved (plain look: PlotStyleKit is not in use):\n%s" % path)

    def save_figure_pickle(self):
        """Save the current figure as a matplotlib pickle: reopenable with plot_editor.pyw as a
        live Figure/Axes object (not a raster)."""
        if not self.chromatograms:
            messagebox.showwarning("Save Figure", "No chromatogram loaded.")
            return
        self._clear_cursor()
        if psk is not None:
            path = psk.save_pickle_dialog(self.fig, self.root, initialdir=self.current_dir, clean=self._clean_copy,
                                          unpin=False)
            if path:
                self.current_dir = os.path.dirname(path)
            return
        path = self._choose_save_file("Save Figure", '.fig.pickle', [
            ("Matplotlib Figure (pickle)", "*.pickle *.pkl"), ("All Files", "*.*")])
        if not path:
            return
        try:
            with open(path, 'wb') as f:
                pickle.dump(self._plain_copy(), f)
        except Exception as e:
            traceback.print_exc()
            messagebox.showerror("Save Figure", "Save failed:\n%s" % e)
            return
        self.current_dir = os.path.dirname(path)
        messagebox.showinfo("Save Figure", "Figure saved (not restyled: PlotStyleKit is not in use):\n%s" % path)

    def open_figure_editor(self):
        """Open the PlotStyleKit Plot Editor on the current figure (an independent copy)."""
        if not self.chromatograms:
            messagebox.showwarning("Edit Figure", "No chromatogram loaded.")
            return
        if not self._need_plotstylekit("Edit Figure"):
            return
        self._clear_cursor()
        psk.edit_dialog(self.fig, self.root, title="current figure", clean=self._clean_copy, unpin=False)

    # ---- PlotStyleKit: the Origin look and the figure editor (a fallback without it for each) ----
    def _adopt_plotstylekit(self, mod):
        """Start a PlotStyleKit that was just located (at start-up or from File > PlotStyleKit...)."""
        global psk, PSK_PROBLEM
        try:
            mod.setup()
        except Exception as e:
            messagebox.showwarning("PlotStyleKit", f"PlotStyleKit failed to start:\n{e}", parent=self.root)
            return False
        psk, PSK_PROBLEM = mod, None
        self.refresh_view()
        messagebox.showinfo("PlotStyleKit", f"PlotStyleKit {mod.VERSION} is in use:\n{os.path.dirname(mod.__file__)}",
                            parent=self.root)
        return True

    def _offer_plotstylekit(self, problem):
        """The warning that asks for the folder of PlotStyleKit, with a Cancel for going without it."""
        mod = _ask_plotstylekit_folder(self.root, problem)
        if mod is not None:
            self._adopt_plotstylekit(mod)

    def plotstylekit_dialog(self):
        """File > PlotStyleKit...: locate it (when it is not in use) or pick another copy (when it is)."""
        if psk is None:
            _psk_save(declined=False)
            self._offer_plotstylekit(PSK_PROBLEM or "PlotStyleKit is not in use")
            return
        folder = filedialog.askdirectory(parent=self.root, title="Folder of PlotStyleKit (now in use: "
                                         f"{os.path.dirname(psk.__file__)})")
        if not folder:
            return
        mod, why = _psk_try(folder, PSK_MIN_API)
        if mod is None:
            messagebox.showwarning("PlotStyleKit", why + ".", parent=self.root)
            return
        _psk_save(path=folder, declined=False)
        self._adopt_plotstylekit(mod)

    def _need_plotstylekit(self, what):
        """For what only PlotStyleKit does (the figure editor): offer to find it. True if it is in use afterwards."""
        if psk is None and messagebox.askyesno(
                what, f"{what} belongs to PlotStyleKit, which is not in use.\n\nLocate PlotStyleKit now?",
                parent=self.root):
            self.plotstylekit_dialog()
        return psk is not None

    # ------------------------------------------------------------------ instrument curves
    INSTRUMENT_GROUPS = (('bar', 'Pressure (bar)'), ('%', 'Solvent composition (%)'),
                    ('ml/min', 'Flow (ml/min)'), ('\xb0C', 'Temperature (\xb0C)'))

    def _instr_close(self):
        w = self._instr_win
        self._instr_win = None
        if w is not None:
            try:
                w.destroy()
            except Exception:
                pass

    def _instr_dataset(self):
        """Dataset (.D folder) whose curves to show: the one chosen in the window, or the first."""
        v = getattr(self, 'var_instr_set', None)
        if v is not None and v.get() in self.instrument and self.instrument[v.get()]['signals']:
            return v.get()
        for k, d in self.instrument.items():
            if d['signals']:
                return k
        return None

    def instrument_table(self, ds):
        """DataFrame of the curves of dataset `ds` on the time scale of the fastest signal
        (pressure, flow and solvents at 0.3 s); the slower signals (temperature, 1 s) are
        linearly interpolated onto that scale."""
        seg = self.instrument[ds]['signals']
        base = min(seg.values(), key=lambda d: d['t'][1] - d['t'][0] if len(d['t']) > 1 else 1e9)
        out = pd.DataFrame(index=pd.Index(np.round(base['t'], 6), name='Time (min)'))
        for title, d in seg.items():
            out['%s [%s]' % (title, d['unit'])] = np.interp(base['t'], d['t'], d['y'])
        return out

    def open_instrument_curves(self):
        ds = self._instr_dataset()
        if ds is None:
            messagebox.showinfo("Instrument curves", "No instrument curves: open a .D folder "
                                "that contains LCDIAG.REG.")
            return
        self._instr_close()
        w = tk.Toplevel(self.root)
        w.title("Instrument curves - %s" % ds)
        w.geometry("900x720")
        top = tk.Frame(w)
        top.pack(fill=tk.X, padx=6, pady=4)
        self.var_instr_set = tk.StringVar(value=ds)
        names = [k for k, d in self.instrument.items() if d['signals']]
        if len(names) > 1:
            cb = ttk.Combobox(top, textvariable=self.var_instr_set, values=names, state='readonly', width=24)
            cb.pack(side=tk.LEFT)
            cb.bind('<<ComboboxSelected>>', lambda e: self._instr_draw())
        tk.Button(top, text="Export CSV", command=self.export_instrument_curves).pack(side=tk.RIGHT)
        w.fig = Figure()
        w.canvas = FigureCanvasTkAgg(w.fig, master=w)
        NavigationToolbar2Tk(w.canvas, w).update()
        w.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self._instr_win = w
        w.bind('<Destroy>', lambda e: setattr(self, '_instr_win', None) if e.widget is w else None)
        self._instr_draw()
        return w

    def _instr_draw(self):
        w = self._instr_win
        ds = self._instr_dataset()
        if w is None or ds is None:
            return
        w.title("Instrument curves - %s" % ds)
        seg = self.instrument[ds]['signals']
        groups = []
        for unit, title in self.INSTRUMENT_GROUPS:
            members = [(t, d) for t, d in seg.items() if d['unit'] == unit]
            if unit == '%':      # only the solvents that do not stay at zero
                members = [(t, d) for t, d in members if np.any(d['y'] > 0)]
            if members:
                groups.append((title, members))
        w.fig.clear()
        axes_list = w.fig.subplots(len(groups), 1, sharex=True) if groups else []
        axes_list = np.atleast_1d(axes_list)
        for ax, (title, members) in zip(axes_list, groups):
            for t, d in members:
                label = t.split(', ', 1)[-1]
                ax.plot(d['t'], d['y'], lw=1, label=label)
            ax.set_ylabel(title, fontsize=9)
            ax.tick_params(labelsize=8)
            if len(members) > 1:
                ax.legend(fontsize=8, loc='upper right')
        if len(axes_list):
            axes_list[-1].set_xlabel("Time (min)")
        w.fig.tight_layout()
        w.canvas.draw()

    def export_instrument_curves(self):
        ds = self._instr_dataset()
        if ds is None:
            messagebox.showinfo("Export Instrument Curves", "No instrument curves loaded.")
            return
        path = self._choose_save_file("Export Instrument Curves", '.csv', [("CSV", "*.csv")])
        if not path:
            return
        df = self.instrument_table(ds)
        if self._write_csv(df, path, "Export Instrument Curves"):
            messagebox.showinfo("Export Instrument Curves", "%d points, %d curves saved:\n%s"
                                % (len(df), df.shape[1], path))

    def on_exit(self):
        if self._dirty and not messagebox.askyesno(
                "Exit", "There are derived traces that were not exported. Quit?"):
            return
        for d in self._temp_dirs:
            shutil.rmtree(d, ignore_errors=True)
        self.root.destroy()


def main():
    root = TkinterDnD.Tk() if HAS_DND else tk.Tk()
    app = HPLCManager(root)
    for a in sys.argv[1:]:
        app.process_file(a)
    if len(sys.argv) > 1:
        app.refresh_view()
    root.mainloop()


if __name__ == '__main__':
    main()
