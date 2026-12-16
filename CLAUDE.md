# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.
General rules for all of Francesco's projects (stack, code conventions, repository rules, git/GitHub, the
Drive mirror, how he works) are in `..\CLAUDE.md`; this file has the project-specific details.

## Purpose and priorities

Viewer for Agilent ChemStation HPLC-DAD data (Rev. A.10.02, 1100 series, DAD G1315B; Rev. LTS 01.11, module firmware D.07.39, DAD G7115A). The central use case:
**open a raw `.D` folder, choose wavelength, bandwidth and reference (on/off), see the extracted trace, click
the chromatogram to see the spectrum at that time**. ChemStation only exports the signals chosen before the
acquisition even though the DAD spectra are all in the folder; OpenChrom (tried before) failed Francesco on
exactly this. So: the basic operations must work first time, a trace is extracted as soon as the folder is
opened (the recorded `.ch` channels are loaded beside it), and every action edits what is selected in the list.

## Running / tests

```bash
pythonw HPLCManager.pyw [file_or_.D_folder]
py -m unittest discover -s tests -v     # real-sample tests are skipped if the sample folder is missing
```

Sample data: `example data/009-0201.D` (gitignored: real data, never commit). Tk tests need a screen.
Screenshots for the README are taken from the real program (`ImageGrab` on the window, window topmost) and
checked before publishing.

## Architecture

Single file `HPLCManager.pyw`, one class `HPLCManager` (Tkinter + matplotlib), 3-pane `tk.PanedWindow` like
LabSpectrumManager (each pane given an explicit `width` and `stretch`: left table 400 px fixed, centre plot
elastic, right panel 540 px, resizable by its divider: the Library column of the peak table takes the rest of the width): data table (left), plot with toolbar and cursor readout (centre), scrollable
right panel (`self.f_right_inner`: chromatogram list, metadata, tool buttons, tool panel in `self.f_tool_host`).

**Data model.** `self.chromatograms = {name: {'df': DataFrame (index = time in min, column 'mAU'), 'info': {...},
'peaks': [...], 'cs_peaks': [...], 'hidden': bool, 'estr': {...}}}`. `peaks` = peaks computed here,
`cs_peaks` = peaks from the ChemStation `REPORTnn.CSV` of the same folder, `estr` (only for traces extracted from
the spectra) = `{ds, l, b, ref, rb}`, the parameters it was computed with. `self.spectra` = `{folder name: {'t',
'wl', 'S', 'info'}}` (DAD cube), `self.instrument` = `{folder name: {'signals', 'modules', 'column'}}`.

**Loading** (`process_file`): a `.D` folder loads `.uv` (`_load_uv`), the instrument registers
(`_load_instrument`), and runs `_initial_extraction()` (first recorded signal's wavelength and reference, 4 nm);
its `.ch` files load too (File -> "Also load recorded channels", on at every start; always if there is no `.uv`;
the Tk tests that want the extracted trace alone switch it off). A single `.ch`
or a two-column CSV also loads. `_reset_view` makes the next redraw autoscale (new data); otherwise
`_redraw()` keeps the user's zoom (it restores the axis limits if the axes are not on autoscale).

**Extraction** (the heart): `extract_wavelength(wl, S, center, bandwidth, ref, ref_bandwidth)` = overlap-weighted
mean of the band minus the same for the reference, with the empirical `UV_OFFSET_NM`. Detector signal panel
(`open_spectra`): `_sp_extract(False)` (*Update trace*, also Enter in a field) replaces **the selected extracted
trace** in place (`_sp_target()`: the selected trace if it has `estr` and belongs to the dataset; else the last
touched one, `_sp_live[ds]`); `_sp_extract(True)` (*Add as new*) adds one and selects it. Selecting a trace in the
list (`_on_selection()` -> `_sp_load_selected()`) loads its wavelength/bandwidth/reference into the panel: from
`estr`, or for a recorded channel and its derived traces from `signal_parameters(info)` (`Sig=.. Ref=..` of
`info['Signal']`; no reference = unticked). `_initial_extraction()` starts from the first channel's `Sig`/`Ref`
(`_sp_initial_values(lam, ref, rb)`). **No automatic reference search** (Francesco, 2026-12-10): he adjusts it by hand
for the flattest trace. A heuristic was tried and dropped the same day (longest band of the run's maximum spectrum +
150 nm): on two real LTS runs outside the repository the 470 nm band (7-16 mAU) did not stand out of the tail of the
UV bands, so it proposed 428 nm, inside the analyte band; the red region also has transient artefacts of 35-77 mAU at
660 nm (14 and 29.6 min) and ~6 mAU at 640-670 nm near the injection front. The spectra
window shades the deuterium zones as artefacts (`_sp_mark_deuterium()`, gid 'd2', label left of the zone) and
`correct_deuterium()` (checkbox *Correct deuterium lines*, `var_sp_d2_on`, on by default; `_sp_process(...,
deuterium)` runs it first, tag `D2`, flags merged into `k['spikes']`) interpolates over `DEUTERIUM_ZONES_NM`
(480-490, 650-660, inclusive; only zones with points on both sides). Measured on the LTS baseline (median spectrum
of the run): +2 mAU at 482-486, +8 mAU at 652-658, then -1.4 mAU at 660-668 nm (left alone, Francesco chose
650-660 to spare real bands such as chlorophyll near 660-665 nm); the A.10 run has nothing at 486 nm. Tests:
`tests/test_panel_from_trace.py`, `tests/test_spectrum_despike.py` (no window). `open_multi_extraction()` is the
"Several wavelengths" dialog (N rows, each with wavelength, bandwidth and an optional reference) over
`extract_series()` (all or nothing).

**Spectra.** Click on the chromatogram = spectrum at that time: decided on button *release* (moved < 5 px =
click, so it also works with the toolbar's zoom/pan active; Shift+click works even with the checkbox off). Picked
spectra live in `self._chosen_spectra` (`dataset, t, wl, y, color, visible, line`, plus the Tk `row`/`var`);
the spectra window (`_sp_window`) lists them with a checkbox (`_sp_toggle`) and a remove cross
(`_sp_remove`). The dashed pick lines on the chromatogram (`gid='marker'`) come from
`_visible_markers()` / `_update_markers()`, without a full redraw (zoom kept) and are removed from saved
figures (`_copy_figure`). Time-wavelength map: `_sp_map`.
The wavelength range (panel fields `var_sp_w0` / `var_sp_w1`, empty = no limit; `_sp_wl_slice()`) is applied when a
spectrum is picked, so `_chosen_spectra` and the CSV hold only that range, and to the map; not to *Export Full DAD
Data*. The spectra window has the same two variables in its *Spectrum range* box (`_sp_build_range`, Francesco
2026-12-10): typing in either place shows in the other, and `trace_add` (in `_sp_traces`) runs `_sp_apply_range()`,
which cuts every picked spectrum again from the cube row `k['i']` (stored at pick time) and redoes despike/smoothing;
a text that is not a valid range leaves the spectra and shows the reason in red under the fields.
Spectral library (Francesco, 2026-12-10): folder `spectral library/` in the project, **gitignored** (third-party
data, not to be published; the Drive mirror copies it), the default when `APP_CONFIG` has no `library`
(`LIB_DEFAULT_FOLDER`, `_lib_init`). **Organised by class** (Francesco, 2026-12-11): `load_library` walks the
subfolders, the first subfolder under the library folder is the standard's `class` ('' = file directly in it), carried
into the candidates (`match_spectrum`, `_lib_candidates`) and shown as the *Class* column of the matches window and as
counts per class in the Library box (`library_classes`); folders named in `LIB_SKIP_FOLDERS` (`77 K`) are skipped at
any depth. Subfolders now: `carotenoids/`, `tocopherols/`, `phenolic acids/` (5 standards) and `flavonoids/` (rutin, Francesco 2026-12-15). The `LTS_*` phenolic files are peak spectra from the polyphenol calibration runs on the lab's own DAD (raw data deleted 2026-12-15, archived outside the repo in Francesco's OneDrive `Ricerca Lecce/Polifenoli HPLC/Rette calibrazione 2024`, 2024-07-23/25, 0.1 mg/mL runs, unsaturated): apex minus the line at the peak ends, D2 corrected, 220-450 nm, normalised to 1 at the maximum over 230-400 nm. Tannic acid was left out (a hump of many species, not one peak); the 1 mg/mL runs saturate and the retention times of the 07-23 sequence differ from the later ones. `carotenoids/` holds all 121
PhotochemCAD carotenoid absorption spectra (downloaded
2026-12-10 from `photochemcad.com/downloads/databases/carotenoids/<ID>/<ID>.absorption.txt`, one request every 4 s,
names `<ID>_<slug>.txt`): 94 at room temperature, 27 at 77 K in `carotenoids/77 K`, not read (sharper bands);
normalised to 1, 0.5 nm step, ending at 700 nm.
`tocopherols/F16_dl-alpha-tocopherol-ethanol.txt`: PhotochemCAD F16 (Common Compounds, Biomolecules; ethanol, Agilent
8453, 200-350 nm step 1 nm, downloaded 2026-12-11), normalised to 1 at its 292 nm band (epsilon 2990 there). Checked
2026-12-11: PhotochemCAD has no other tocopherol or tocotrienol and no phenolic acid (lists of Biomolecules,
Flavonoids, Aromatic hydrocarbons, Heterocycles read), and the NIST WebBook has no UV spectrum of ferulic, caffeic,
gallic acid or alpha/gamma-tocopherol: the other spectra have to come from standards run on the LTS DAD or another
source Francesco chooses. Plus two
spectra measured on the LTS DAD, in `carotenoids/` (2026-12-10, from a 2024 lutein standard run on the C30, same gradient as the egg
runs): `LTS_lutein-std_C30.txt` (main peak 15.49 min, maxima 444/472, = PhotochemCAD Lutein (HPLC) 100.0) and
`LTS_lutein-std-minor-peak_C30.txt` (17.62 min, ~5% of the main peak, 450/476, zeaxanthin (MeOH-MTBE) 99.9): apex
minus the line between the spectra 0.15 min before and after, D2 corrected, 220-700 nm, normalised to 1 at the
maximum over 350-600 nm.
`read_standard_file()` (header line optional, tab/;/,/space, several columns, rows sorted), `load_library(folder)`,
`match_spectrum(wl, y, standards, max_shift, step=1)` (match % = 100 x r^2 over the common points where the spectrum or the
standard is above `LIB_BAND_FRACTION` (5%) of its own range, `_signal_band`, >= `LIB_MIN_POINTS` (Francesco 2026-12-16: over a
wide common range the flat stretches outside the bands agree for any pair and inflated r^2; on the 94 PhotochemCAD carotenoids,
300-800 nm, pairs >= 99% went from 163 to 120 and >= 90% from 961 to 790; some pairs stay ~100% because the chromophores are
the same, e.g. beta-carotene and zeaxanthin 99.98%, so compare the band maxima as well); shift scanned; `np.polyfit` scale/offset for the overlay). Each compared item (picked spectrum `k` or
peak `p`) keeps `item['library']` = the `LIB_TOP_N` (10) candidates from `_lib_candidates()` ({name, match, shift,
scale, offset, max_shift}; None = too weak, [] = no overlap) and `item['library_choice']` = the name chosen by hand
(None = automatic); `lib_assigned(item)` gives the choice if still among the candidates, else rank 1. UI
`_sp_build_library()` and, in the Peaks panel above the table (Francesco 2026-12-15: the choice must be possible from
the main window and shared both ways), a *Library folder...* button with `_pk_lib_info`; both call `_choose_library`, and
`_lib_show_info` updates both labels (folder in `APP_CONFIG` `~/.hplcmanager.json`, key `library`; `var_lib_on`, `var_lib_shift`
traced in `_sp_traces`; *Matches...*), `_sp_identify(w)` called by `_sp_update_legend` (dashed `gid='libmatch'` line of
the assigned standard via `_lib_curve`). **Matches window** (Francesco 2026-12-10: candidates in a popup, choosable by
hand, a dry report instead of text under the plot): `open_library_matches(source, trace, focus)` ('peaks' or
'spectra'), one Toplevel `_lib_win`: items Treeview (`_lib_items`, `_lib_rows` = (label, item, wl, y)), candidates
Treeview (`_lib_show_candidates`; selecting = `_lib_assign`, which ignores the programmatic selection of the
already-assigned row, then refreshes the peak table or `_sp_update_legend`), plot (`_lib_plot`, psk style), report
label in Consolas (`_lib_report`). Opened by ticking the box (`_sp_library_toggled`), *Matches...*, *Identify peaks*,
double click on the peak table (`_pk_open_matches`); `_sp_identify` refreshes it when its source is 'spectra'.
Peaks: *Identify peaks* (`_pk_identify` -> `identify_peaks(name)`): dataset from `_trace_dataset()` (estr ds,
'X (dad .uv)' Source, or the .D folder of the .ch Source), `peak_spectrum(d, rt, start, end)` (mean of 3 spectra at
the apex minus the straight line in time between the spectra at start and end, 3 each), Spectrum range +
`correct_deuterium` if ticked, stored in `p['lib_spectrum']`, `LIB_MIN_SIGNAL` 1 mAU; table column 'Library'
(`_ident_cell`, assigned name), CSV `LIB_CSV_COLUMNS` (`_ident_columns`: assigned, match %, shift, best/manual, all
candidates); `_lib_init()` shares the state with the spectra window. On the ETAC DAD1B table (5-25 min, prominence 1,
group deconvolved, 94 standards): 16.258 canthaxanthin (MeOH) 100.0, astaxanthin (2M-THF) 99.9; 16.667 beta-carotene
(HPLC) 99.9; 16.473 bixin 98.7 (a mixture); the 14.2 min disturbance 65 (not a carotenoid). Tested once in the real
window (Identify, choice by hand reaching the peak table, Matches... from the spectra window). Not yet: export of the
match spectra. Tests: `tests/test_library.py` (no window). Tests: `tests/test_spectra_range.py` (no window).
***`.dad.xz` DAD matrices** (Francesco, 2026-12-15): `read_dad_xz` / `_load_dad_xz`, opened from *Open Signal* or by
drop, no .D folder: `np.savez` of `time_min`, `wavelength_nm`, `delta_time_uAU` (int32, 0.001 mAU, differences between
consecutive spectra), lzma-compressed. Used to keep the polyphenol calibration runs (archive in his OneDrive, with
`leggi_dad.py`). Trace at 280 nm, no ChemStation metadata. Test: `tests/test_dad_xz.py`.

**Compressed `.D` folders** (Francesco, 2026-12-15: compress the original `.D`, then delete it, with the option to restore it
for the Agilent software): File > *Compress .D folder...* (`compress_folder_dialog` -> `compress_d_folder`) and *Restore .D
folder from archive...* (`restore_folder_dialog` -> `restore_d_folder`), core without Tk. One zip with the folder inside,
entries `ZIP_DEFLATED` (Francesco: the zip must open in Explorer, so no `ZIP_LZMA`) or `ZIP_STORED`, modification times kept (zip
resolution 2 s); a `.uv` file goes in as `<name>.uv.uvz` (`uv_to_stream`, stored) and a file over 100 kB that lzma packs to
less than 70% of deflate (the LCDIAG register: 6.95 MB -> 0.26 MB vs 1.71 MB) as `<name>.hplcxz` (lzma blob, stored); a file
already named like either suffix is refused; the spectra as int32 differences along time, record headers (including the 8 undecoded bytes) and the
tail kept as they are, `np.savez` + lzma. **Lossless by construction**: every record is encoded again (`_uv_record_values`:
int16 differences, 0x8000 + int32 where a difference does not fit, the instrument's own rule, so the encoder is tested against
the files) and compared with the original, the whole stream is decoded again and compared; anything not identical is stored
as an ordinary file. The dialog then restores the archive into a temporary folder and compares all files (`compare_folders`);
the archive is removed if anything differs, and only after a clean check it asks (default No) whether to delete the original
folder. `restore_d_folder` never overwrites an existing folder, refuses paths leaving the target and removes what it
wrote if it fails. Real runs: LTS 01.11 folder 13.87 -> 2.98 MB (21%), A.10 folder 6.61 -> 2.77 MB (42%); a plain deflate zip made by hand 7.02 and 4.54 MB, which `restore_d_folder` also restores, both verified byte for
byte; compress takes ~15 s (lzma), restore ~1 s. Not verified: opening a restored folder in ChemStation itself (only the
byte-for-byte identity with the original, and that HPLCManager reads the same), other revisions' `.uv` files (other versions are
stored plainly), folders over a few hundred MB (each file is read into memory). Tests: `tests/test_d_archive.py` (synthetic
`.uv` written by an independent encoder, absolute values, version 131, refusals; no window). Tried once with the real window
and the dialogs answered by script (compress, delete the copy, restore). Opening: `process_file` sends a `.zip` to `_open_archive`
(`restore_d_folder` into `tempfile.mkdtemp`, kept in `self._temp_dirs`, removed by `on_exit`, then `process_file(folder)`); File >
*Open compressed .D folder (.zip)...* (`load_archive_dialog`), the *Open signal* filter, drop and argv all reach it. Tried in the real
window on the program's archive and on a plain zip made by hand: 6 traces and the spectra identical to opening the folder, temp
folders gone after exit. Metadata `Source` shows the temporary path.

**Matching range and local baseline** (Francesco, 2026-12-14): picked spectra are compared over what the spectra
plot shows (`_sp_view_range`: the x limits once zoomed or panned, else everything picked; `in_view`; `xlim_changed`
-> `_sp_view_changed`, deferred 150 ms; the range used is `k['lib_range']`, shown in the matches report). He rejected
a fixed matching range. *Local baseline* box (`_sp_build_baseline`, off by default): `_sp_set_baselines` puts in
`k['base']` the line in time between the spectra at two times (`baseline_spectrum`), subtracted first by
`_sp_process` (tag `BL..min` in the CSV header). Times: the two fields (one = that spectrum), else `k['auto_bases']`
from `local_bases` at pick time (ends of the table peak containing the time, else uphill to the top and down to the
valley or to where the descent flattens, on the trace selected in the list). Peaks keep their own subtraction
(`peak_spectrum`) and use the Spectrum range, not the zoom of the matches window. Tests:
`tests/test_spectrum_baseline.py`; tried once in the real window (lutein peak of a real LTS run: peridinin 64%
without subtraction, lutein 99.9% with it and zoomed to 350-600 nm).

Spectrum smoothing, ported from LabSpectrumManager's Smoothing panel (same filters and slider law, plain numpy):
`_sp_build_smoothing()` puts Amount slider / method / poly in the spectra window (`var_sp_sm_amount`,
`var_sp_sm_method`, `var_sp_sm_poly`, kept when the window is reopened); `smoothing_window()` (window always odd, so
the number shown is the one used), `smooth_boxcar()`, `savgol()`, `smooth_spectrum()` -> (y, tag). Each picked
spectrum keeps `y_raw` and the tag in `smooth`; `y` (plot and CSV) is recomputed from `y_raw` by
`_sp_apply_smoothing()` on every change. A strong moving average lowers and widens bands (window 31 on a band of
sigma 15 points: -32%); Savitzky-Golay keeps the height within 2%. Tests: `tests/test_spectrum_smoothing.py`.
Spike removal (`despike()`, box built by `_sp_build_despike()`, settings `_sp_despike_settings()`, applied before the
smoothing by `_sp_process()`; flags in `k['spikes']`, red crosses with `gid='spikes'` redrawn by `_sp_update_legend()`;
the fields apply on every edit through `trace_add`, removed when the window is rebuilt). Modelled on
LabSpectrumManager's Despike (Hampel filter, From/To, Whole interval, linear interpolation) with one change: the
noise is the median |residual from the running median| over a window 4x wider, not the MAD of the data, because on
the steep flank of a DAD band the MAD is the slope and spikes there were missed (synthetic test; on the LTS sample
LabSpectrumManager's filter flagged only 484 nm). Checked on the LTS sample (6 spectra, 11 points, threshold 8): it
flags the deuterium-line artefacts at 482-486 and 652-658 nm and nothing else over 350-700 nm; over the whole range
it also flags points at 200-210 nm (steep absorption edge, noisy) and, in the 4 min spectrum, real band structure at
244-282 nm. No detector tried (3 variants) told those apart from spikes, hence the From/To interval. Tests:
`tests/test_spectrum_despike.py`.

**Trace list.** `hide_selected` / `show_selected`, `hide_others` (button "Hide others", View menu, right-click: only the
selection stays visible; nothing selected = no change) and `show_all` (View menu, right-click) set `'hidden'`.
Tests: `tests/test_hide_others.py` (no window).

**Plot.** The trace legend is fixed at `upper right` (with `best` matplotlib recomputes it on every redraw and it
jumps when the cursor line passes over it); the cursor readout sits right under it, anchored to the same edge.

**Peaks** (`open_peaks`, `_pk_apply`): scipy `find_peaks`, peak bases = nearest local minima on a
Savitzky-Golay copy (scipy's `left_bases` can reach the start of the chromatogram), linear baseline, area in
mAU*s. Close to ChemStation for isolated peaks (main peak 101%), 50-90% for overlapping/small ones: its
integrator is not replicated. Also Smoothing, Trim, Normalize (each derived trace is a new entry and sets
`self._dirty`). The first line of the panel (`_pk_trace_label`, set by `_pk_fill`) names the trace and its wavelength
from `signal_description()`: `estr` for traces extracted here, else the `Sig=.. Ref=..` of `info['Signal']` (derived
traces keep it), '-' for a CSV trace. Tests in `tests/test_quantify.py`.

**Automatic deconvolution** (Francesco 2026-12-15, checkbox `var_pk_autodc` *Deconvolve overlapping peaks*, off at every
start, in the Peaks panel next to the prominence fields): `_pk_apply` now calls the static `integrate_peaks` (the old
valley-to-valley loop, moved out unchanged) and, if ticked, `deconvolve_groups`: `unresolved_groups` links neighbouring
peaks (`pb.start - pa.end <= 3 dt`) when the lowest point between the apexes is above the line from `pa.start` to
`pb.end` by `DECONV_AUTO_VALLEY` (10%) of the smaller height above that line; each group goes to `deconvolve` with
`n_peaks = number of peaks detected` (a free count fitted 5 components to 2 peaks in the gradient wash), then with one more,
which is taken if its rms is <= `DECONV_AUTO_GAIN` (0.5) x the first and every component holds >= `DECONV_AUTO_MIN_SHARE`
(5%) of the area (hidden shoulder; Francesco saw the 30 min group of the mixture was a triplet: 2 components R² 0.9963 rms
10, 3 components R² 0.9998 rms 2.1; the gradient-wash group goes 0.568 -> 0.485 and stays at 2), on its extent + half
of it each side, clipped to the neighbouring peaks; accepted only if R² >= `DECONV_AUTO_MIN_R2` (0.99), else the
integration stays; `_redraw` also draws the sum of the components of every deconvolved group (red, 'Sum of components'); `auto_deconv_report` fills `lbl_deconv`. Thresholds are first guesses from one real doublet
(30.6/31.2 min of a calibration mixture, 280 nm, 2 components, R² 0.9963; valley-to-valley gave -1923 and 2784 mAU*s,
the fit 13 319 and 11 808; both components matched caffeic acid 100%, so probably one overloaded peak) and the tannic
acid run (many groups, most rejected at 0.89-0.98). Tests: `tests/test_auto_deconvolution.py` (synthetic, no window).
Known, not touched: `integrate_peaks` raises IndexError (`base[i - l]`) on traces sampled so coarsely that a peak has
1-2 points; real traces (0.0067 min) are fine.

**Deconvolution** (`_build_deconvolution_panel`, `_pk_deconvolve`, classmethod `deconvolve(t, y, t0, t1,
n_peaks=None, shape='emg')`, static `peak_component(t, fit)`; `DECONV_SHAPES`): asked by Francesco because the
valley-to-valley baselines of `_pk_apply` lose most of an unresolved group (a real LTS run outside the repository,
DAD1B 475 nm, 16.1-17.35 min: 58 mAU*s with prominence 5, 98 with prominence 1, against 307 above the group baseline).
Baseline = line between the mean of the first and last 3 points; components EMG (scipy `exponnorm`, one tau shared:
a free tau per peak is ambiguous) or Gaussian, area/centre/sigma each; start from the maxima of the smoothed group,
extra components where the smoothed residual is largest; `least_squares` with bounds. Components carry `'fit'`
(shape, area in mAU*min, mu, sigma, tau, t0/t1, y0/y1) and replace the table peaks whose RT is in the interval;
`_redraw` fills each component dashed above the group baseline, the table marks them `*`, `peaks_table` writes Type
`Deconvolved EMG/Gaussian`. On that group 5 EMG: areas 129.7 / 110.6 / 36.4 / 23.4 / 7.3, rms 0.053 mAU, R² 0.9998,
tau 0.066 min; Gaussians fit worse (rms 0.10) and split the first peak. Never compared with standards of known
amount. Tests: `tests/test_deconvolution.py` (synthetic EMG groups, no window). Tried once in the real window.

Selecting rows of the peak table fills their area in gold on the chromatogram (`_pk_highlight`, gid `pkhl`, drawn again at the end of `_redraw`, kept out of saved figures by `_clean_copy`; zoom untouched). Tried once in the real window (a deconvolution component and two isolated peaks).

**Concentration** (`quantify`, static: Beer-Lambert integrated over the peak, flow x area / (eps x path)): fields
under the peak table (`_build_quant_panel`), applied to the peaks selected in that table (`_pk_quantify`); the
result and its parameters are stored in `peak['quant']` (so in sessions and in the peaks CSV) and are lost when the
peaks are detected again. The table follows the trace selected in the list (`_pk_trace`). Flow and volume are
prefilled from the metadata; the cell path only from the newer `LCDIAG.REG` (`read_cell_path`, `CellPathlength`,
10 mm in the sample): not found in the A.10 sample's metadata, so that field stays to be typed. Tests:
`tests/test_quantify.py` (no window). Never compared with a standard of known concentration.

**ChemStation revision** (`read_software_version`): `Rev. ... [n]` from the first `.ch` header or `ACQRES.REG`;
`D.07.39` / `A.05.09` in the same files are module firmware.
The year beside it (`CHEMSTATION_YEARS`: A.10.02 2003, LTS 01.11 2022) was chosen by Francesco; no official document read
gives either date (the LTS 01.11 release notes only carry the date of their latest edition).

**Column in the metadata** is labelled `Column (ChemStation)` / `Col. size (ChemStation)`: it is what ChemStation
registered (RFID column tag or column table), which can be stale. In the LTS sample it says C18 while Francesco had
mounted a C30 (03/12/2026); he chose to keep only the clearer label, no override field. Francesco (2026-12-10): all
his LTS carotenoid runs, including the 2024 lutein standards, were made on the C30; "Eclipse XDB-C18" is a labelling
error of the instrument.

**Instrument data.** `read_diagnostics()` (LCDIAG.REG) and `read_acqres()` (ACQRES.REG) read the `.REG`
registers; `read_folder_metadata()` adds Report00.CSV, RUN.LOG and the column/modules to the metadata (shown
first: Sample, Date, Method, Column...). `open_instrument_curves()` is the stacked-curves window (grouped by unit);
`instrument_table()` interpolates the slower signals onto the pump time base for the CSV export.

**Export / session** (File menu): `peaks_table()` / `spectra_table()` (only the ticked spectra) build the
CSVs; `export_full_dad`; `export_instrument_curves`; `save_session` / `open_session` pickle
`_session_data()` into a gzip `.hplcsession`; `save_figure_image`, `save_figure_pickle` and `open_figure_editor` go
through PlotStyleKit's integration module (`psk.*_dialog`, which makes the Origin 'single' copy; `_clean_copy` removes the spectra
markers from it and `unpin=False` keeps the legend at `upper right`). CSVs use `;` and latin-1.

**PlotStyleKit** is found by the common bootstrap block near the top of the file (the same text as in PlotStyleKit's README: change
it there, not here): `psk` is the module or None, `PSK_PROBLEM` says why. If it is not found and the user has not declined,
`_offer_plotstylekit()` asks for the folder 400 ms after the window opens; File > PlotStyleKit... (`plotstylekit_dialog()`)
changes it later. Fallbacks without it: the live plot gets a plain grid (no Origin look), `_plain_copy()` is what
`save_figure_image` / `save_figure_pickle` write, and 'Edit Figure' offers to locate it (`_need_plotstylekit`).
`tests/test_plotstylekit.py` drives all of this with answers in place of the dialogs.

## ChemStation LTS 01.11 folders (`.ch` 130, `.uv` 131; verified on one run, 03/12/2026)

Sample in `example data/` (gitignored; any folder there with `acq.txt` is used by
`tests/test_chemstation_d07.py`). Rev. LTS 01.11, module firmware D.07.39, DAD G7115A, 190-800 nm step 2 nm, 9300 spectra, 400 ms, 62 min.
- **Header** (`.ch` and `.uv`): version as ASCII Pascal string at 0 (`130`/`131`), then Pascal strings with the
  length in characters + **UTF-16LE** at 0x15B (type), 0x35A (sample), 0x957 (date), 0x9BC (module), 0xA0E (method),
  0xFD7 (vial); `.ch` signal description at 0x1075. **Scale factor** = big-endian double (1000/2^21, value x factor
  = mAU) at 0x127C (`.ch`) and 0xC0D (`.uv`).
- **Data**: `.ch` from 0x1800, same segments as version 30; `.uv` records from 0x1000, same as version 31.
  `.ch` and `.uv` have identical time points.
- **Extraction**: no wavelength shift (`_uv_offset`). RMS against `DAD1A..E.ch`: 0.15 / 0.07 / 0.02 / 0.44 / 0.05 mAU
  (max 13 mAU on the 720 mAU signal D). The best shift per signal ranges from -0.55 to +0.6 nm.
- **`LCDIAG.REG`**: serialized objects (`CHPUserObject`), arrays of float64, see `_read_diagnostics_objects`.
  Pressure, flow, solvents A-D and piston direction (unit empty: only in the CSV export); no thermostat curve.
  The composition matches the method timetable.
- **`ACQRES.REG`**: UTF-16 strings (stored length = characters + 1); modules and `ColDescription`.
- **Method settings**: `acq.txt` (UTF-16) replaces `Report00.CSV`. `RUN.LOG` is UTF-16.
- **Not read**: `IRReport.TXT/PDF` (reports and peak tables), `*.macaml`, `sequence.acam_`, `SAMPLE.XML`, `DA.M`.
  The sample run's report is an ESTD short report: peak tables were not examined.

## ChemStation A.10 file formats (all verified on one run, `009-0201.D`)

Software: **Agilent ChemStation Rev. A.10.02 [1757]** (`.ch` version 30, `.uv` version 31), "Instrument 1" with a
**DAD (G1315B)**, 1100 series modules, solvents H2O+H3PO4 / ACN. Sample: 30/09/2026, method `POLIFENB.M`, 20 uL,
90 min, 5 DAD signals A-E. One `.D` folder = one injection (on the acquisition PC
`C:\HPCHEM\1\DATA\<day>\<name>.D`). Instrument serial numbers must not be written in the public repo.

### Contents of the `.D` folder
| File | Contents |
|---|---|
| `dad1A.ch` ... `dad1E.ch` | binary chromatographic signals, one per DAD channel (A = 280,4 ref 360,100; B = 295,4 ref 360,100; ...) |
| `dad1.uv` | full DAD spectra (time x wavelength), ~6 MB, version 31 |
| `Report.TXT` | readable integration report (Area Percent), **latin-1**, CRLF |
| `Report00.CSV` | metadata: sample, method, pressure, flow, solvents; format `"field","value","unit"` |
| `REPORT01..05.CSV` | peak tables, **one per signal**, no header |
| `RUN.LOG` | instrument log, latin-1 |
| `ACQRES.REG`, `LCDIAG.REG` | binary registers (modules and column; instrument curves) |
| `SAMPLE.MAC` | macro |

`REPORTnn.CSV` columns: `#, RT [min], Type, Width [min], Area [mAU*s], Height [mAU], Area %`
(e.g. `1,2.7838,"VV  ",0.0854,100.785,16.941,0.1824`). The type is the ChemStation code (BB, BV, VV, VB, PB, BP,
VP, PV...). Values are at full float precision: they are the **reference truth** for validating the integrator.
`REPORT04.CSV` is empty (signal without peaks); `REPORT05` has a single peak (signal at 520 nm).

### `.ch` format, version 30
Everything **big-endian**.
- `0x000`: Pascal strings (length + text) at fixed offsets: version (`"30"`), file type (`LC DATA FILE`, 0x04),
  sample name (0x18), date (0xB2, `30-Sep-26, 11:08:12`), module (0xD0, `G1315B`), method (0xE4, `POLIFENB.M`);
  the signal description (`DAD A, Sig=280,4 Ref=360,100`) is before 0x400.
- `0x11A` int32 = start time (ms, here `-2560`); `0x11E` int32 = end time (ms, here `5397440`). Step 400 ms
  (2.5 Hz): `13501` points = `(end - start) / 400 + 1`. Time of point i: `(start + i * 400) / 60000` min.
- Data from `0x400` to end of file, in **segments**: `0x10 n` (marker + number of entries, always 25 here)
  followed by `n` entries, each either a signed `int16` = **delta** from the previous value, or `0x8000` + `int32`
  = **absolute** value (resets the accumulation; 6 bytes in all). The accumulation starts at 0 and continues
  across segments; the last segment may be shorter.
- Decoded value / **2000** = mAU (maximum at 4.357 min: 4201053 -> 2100.5 mAU; the report says height
  2003.05 mAU, i.e. net of the integration baseline, about -97 mAU there).
- Comparison with the REPORTs (`tests/test_chemstation_reader.py`): for peaks >= 50 mAU within 30 min the apex falls
  less than 0.01 min from the report RT and `signal / height` is between 1.00 and 1.15. For small peaks the
  ChemStation baseline lies **below** the local minimum of the signal, and beyond 80 min it is negative (-10/-40
  mAU): comparing heights and areas would require replicating the integrator. Many peaks are shoulders (apex not
  coinciding with the RT).
- Open: the 1/2000 factor is inferred, not read from a header field. Other `.ch` versions (179/181) are not
  supported.

### `dad1.uv` format, version 31
The full DAD cube: one spectrum per instant, here **13493 spectra x 201 wavelengths (200-600 nm, step 2 nm)**,
every 400 ms. The `dad1A..E.ch` are just profiles extracted during the acquisition (`Sig=280,4 Ref=360,100` = mean
278-282 nm minus mean 310-410 nm). **Little-endian** (unlike the `.ch`).
- `0x000`: Pascal string with the version (`"31"`) and the same fixed-offset strings as the `.ch`; the records start
  at `0x200`.
- Record (one per spectrum, variable length 424-452 bytes): `uint16` type (`0x43`), `uint16` **total** record
  length, `uint32` time (ms; 240, 640, 1040...), `uint16` start wavelength, end wavelength and step in 1/20 nm
  (4000, 12000, 40), 8 undecoded bytes (they contain `0x50/0x51`, `0x04`, `0x190`=400 ms), then the values.
- Values: as in the `.ch`, little-endian: `int16` = delta from the previous value (starts at 0 in every record),
  `0x8000` + `int32` = absolute value. All 13493 records give exactly 201 values and consume exactly the declared
  bytes. Divided by **2000** = mAU. `read_uv()` takes ~1 s (numpy fast path for records without absolute values).
- After the last record there is a ~135 kB tail (maybe an index, ~10 bytes per spectrum): not read.
- **Time**: `.uv` and `.ch` use the same axis in ms; the `.ch` starts at -2560 ms, the `.uv` at 240 ms, so
  `ch_index = uv_index + 7`.
- **Band extraction**: weighted mean, weight = overlap between the band `center +/- bandwidth/2` and the 2 nm
  interval of each spectral point, minus the same for the reference. RMS deviation from `dad1A..D.ch`: 0.17 /
  0.03 / 0.01 / 0.02 mAU (A = 280 nm, main peak at 2100 mAU; maximum deviation ~7 mAU = 0.3%).
- The wavelength axis must be shifted by **+0.45 nm** (`UV_OFFSET_NM`): an **empirical** value (minimum of the
  deviation between 0 and 1 nm), not read from the header. Without it the RMS deviation grows about 6 times (A 1.1;
  B 1.8 mAU). Origin unclear (pixel centre? lamp calibration?): to be rechecked with other samples.

### Metadata: what and where
- binary header of `.ch`/`.uv` (see above);
- `Report00.CSV`: sample, data file, instrument, method and changes, injection date, sequence line, vial, injected
  volume, sequence file, pressure and flow (start/end), solvents A-D, signal list. The `Acq. Operator` line holds the
  injection date, not the operator (it is discarded);
- `RUN.LOG`: column temperature (min-max over the thermostat messages).
- **Not read**: the rest of `RUN.LOG` (pressures over time, events), `Report.TXT` (repeats the REPORTnn.CSV), the 8
  undecoded bytes of each `.uv` record, the `.uv` tail, the `.M` method file (it is not in the `.D` folder).

### `.REG` registers
Same container for `ACQRES.REG` and `LCDIAG.REG`: Pascal string `"32"`, `REGISTER FILE`, version `A.00.01`, then
tables with headers (`ObjClass`, `Title`, `DataType`...) and data. Little-endian.

**`LCDIAG.REG`** = the profiles the instrument recorded during the run (7 signals in the sample):
- each signal is an **array of `uint32`** preceded by the strings `min\0<unit>\0` (`bar`, `ml/min`, `%`, `°C`); the
  physical value is `uint32 / factor` with factor **100** (bar), **1000** (ml/min), **10** (%), **100** (°C);
- number of points = `uint32` **168 bytes before** `min`; sampling interval = `double` (in **minutes**) **116 bytes
  before** (0.005 min = 0.3 s for the pump, 1/60 min = 1 s for the thermostat);
- the **title** (`PMP1, Pressure`...) is in the header that **follows** the array, before `arial`;
- signals in the sample: pressure (18000 points), flow, solvents A-D (composition %), left column temperature
  (5400 points). Time starts at 0 (assumption: consistent with the pressure at 4 s, 96.05 bar, against 96.45 bar in
  `Report00.CSV`, and with the final pressure, 104.5 bar against 104.72). A+B+C+D = 100 ±0.5%.
- Other signals from different modules (autosampler, DAD: lamp temperatures, burn hours...) are in the initial part
  (tables `Start/Stop Conditions`, `VisBurnTime`, `UVOnTime`...): **not read**.

**`ACQRES.REG`** = modules and column: strings as `uint16` length (with NUL) + text + NUL.
- **Modules** (4 in the sample): five columns of consecutive strings, in this order: serialNumber, FWrevision,
  buildNumber, Name, PartNumber, one row per module (G1311A quaternary pump FW A.05.06; G1313A autosampler
  FW A.05.06; G1315B DAD FW A.05.09; G1316A thermostat FW A.05.09).
- **Column**: description `ODS Hypersil` (the string that is not a software version, instrument or path); length
  100 mm, diameter 2.1 mm, particle size 5 um are the first three "round" doubles of the numeric data. The
  assignment to the fields (ColLength, ColDiameter, ParticleSize) is **inferred** (field order and typical values
  of a Hypersil ODS 100 x 2.1 mm, 5 um), not verified on other files; a fourth double (68) is not identified and is
  not shown.

## Open points / ideas

- Verify everything on more `.D` folders (other methods, columns, spectral ranges, ChemStation versions): so far
  one run only.
- Compare area/height computed here with `REPORTnn.CSV` (tolerance to decide); replicate ChemStation's integrator or
  keep our own? Calibration with external standards, system suitability, peak purity (spectra on the peak),
  spectral library, gradient (% B) overlay on the chromatogram on a secondary axis, batch extraction over a series of
  `.D` folders: all asked about or considered, none done. Ask Francesco what his analyses are (here: polyphenols,
  90 min gradient) before building them.

## Editing conventions (project)
- Follow `..\CLAUDE.md`: everything in English (identifiers, comments, docstrings, UI and `messagebox` text, tests,
  commits, README and this file), surgical edits. The code was translated from Italian to English in one pass
  (identifiers, comments, messages, tests, the `example data/` folder).
- PlotStyleKit is used only through `psk` (its integration module `plotstylekit.py`, English names): the Italian
  names of `origin_style.py` / `plot_editor.pyw` are not called from here any more.
- Sessions saved before the translation (`.hplcsession` with Italian keys such as `cromatogrammi`) cannot be opened.
- Test GUI features with real events (list selection via `<<ListboxSelect>>`, mouse events on the canvas), and look
  at the result in a screenshot; the Tk tests must clean up their windows.
