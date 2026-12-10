# HPLCManager

Viewer for Agilent ChemStation HPLC-DAD data. Open a raw `.D` folder and **extract chromatograms at any
wavelength after the acquisition** - the full DAD spectra are in the folder, so you are not limited to
the signals chosen before the run. Click on the chromatogram to see the spectrum at that retention
time, look at the pressure and gradient the instrument recorded, integrate peaks and export everything.

![HPLCManager screenshot](screenshot.png)

![DAD spectra picked on the chromatogram](screenshot_spectra.png)

## What it does

**Open a ChemStation `.D` folder** (File menu, button, or drag-and-drop with `tkinterdnd2`, not tested). Its DAD spectra
(`.uv`) are loaded and one extracted trace is shown, together with the signals recorded by the instrument
(`.ch`); untick File -> "Also load recorded channels" to load the extracted trace only.

**Detector signal panel.** Set wavelength, bandwidth and an optional reference band (checkbox off = no
reference). Enter or *Update trace* recomputes the extracted trace selected in the list; *Add as new* creates another
one, which becomes the selected one. Click a trace in the list and its wavelength, bandwidth and reference
come back into the panel, ready to edit.
*Several wavelengths...* opens a dialog: choose how many traces you want and, for each, wavelength,
bandwidth and an optional reference (every row has its own); all are extracted in one go.

**Spectra.** Click on the chromatogram (also while the toolbar's zoom/pan is active; dragging still
zooms/pans; Shift+click works even with the checkbox off) to see the spectrum at that time. A dashed line
marks each picked time. The wavelength range of the spectra is chosen beforehand in the panel (*Spectrum
range*, from / to; empty = the whole acquired range): it applies to the spectra picked afterwards, to their CSV
export and to the time-wavelength map. The *Smoothing* box in the spectra window works as in
LabSpectrumManager: the *Amount* slider goes from no smoothing to a window of about 10% of the points (logarithmic
scale), with a repeated moving average or a Savitzky-Golay filter of order 2, 3 or 4 (which keeps band heights
better); the window in use is shown below. It applies at once to all the picked spectra and to those picked
afterwards; the raw data are kept, so moving the slider back to 0 brings them back, and the CSV column headers say
what was used (e.g. `SG11/2`, `MA5`). Above it, the *Spikes* box removes spikes before the smoothing (*Remove
spikes*): a point is replaced by a straight line between its good neighbours when it is farther from the running
median of *Window* points than *Threshold* times the local noise; *From / to* limits the search to an interval, and
*Whole interval* replaces every point of it (the way to cut out a known artefact, such as the deuterium lines of the
lamp at 486 and 656 nm). The replaced points are marked with red crosses at their original value. A lower threshold
replaces more points, and a narrow true band can be taken for a spike: the search is best limited to where the
spikes are. In the spectra window a list on the right lets you untick a spectrum to hide it
(its dashed line and the CSV export follow) or remove it with the cross. A time-wavelength map is also
available.

**Peaks.** Detection and integration with a table (RT, height, area, area %); red triangles mark the peaks
ChemStation reported, for comparison. The top of the panel names the trace the table belongs to and its
wavelength, bandwidth and reference. Also Smoothing (Savitzky-Golay), Trim, Normalize.

**Concentration from the molar absorption coefficient.** Select one or more peaks in the table, enter
epsilon (L/mol/cm) and, optionally, the molar mass: the amount is *n = flow x area / (epsilon x cell
path)*, the concentration refers to the injected solution, and with the molar mass the injected nanograms
are given too. Flow and injected volume come from the folder; the cell path too for LTS 01.11 folders (to be
typed otherwise). Epsilon must refer to the wavelength and bandwidth of the trace and to the mobile phase:
the result is an estimate, not a substitute for a calibration with a standard.

**Instrument data.** The metadata panel shows the sample, method, ChemStation revision, column (as registered in ChemStation by its
column tag or column table: it is not necessarily the column mounted, if the registration was not updated) (description, size, particle
size) and the instrument modules, read from `ACQRES.REG`. *Instrument curves* plots what the instrument
recorded during the run, from `LCDIAG.REG`: pressure, solvent composition (gradient), flow and column
temperature, on a common time axis.

**Saving and exporting** (File menu): *Save/Open Session* (`.hplcsession`: all traces, derived ones
included, peaks, DAD spectra and instrument curves); *Export Traces* (merged CSV); *Export Peaks*
(HPLCManager and ChemStation peaks, one per row, with a Source column); *Export Spectra* (the spectra
picked on the plot); *Export Full DAD Data* (time x wavelength matrix); *Export Instrument Curves*
(slower signals interpolated onto the pump time base); *Save Figure Image* (PNG/PDF/SVG, 300 dpi);
*Save Figure (pickle)* and *Edit Figure...* with the shared PlotStyleKit editor. Figures and images
leave out the cursor and the dashed lines of the picked spectra.

## Supported data and limits

ChemStation `.ch` versions 30 and 130, DAD `.uv` versions 31 and 131, and both layouts of the `LCDIAG.REG` /
`ACQRES.REG` registers, all decoded natively (no external tools; format notes in `CLAUDE.md`), plus
two-column CSV.

These formats were worked out from **one run each** of ChemStation Rev. A.10.02 (1100 series, DAD G1315B,
200-600 nm at 2 nm) and ChemStation Rev. LTS 01.11 (DAD G7115A, 190-800 nm at 2 nm). Other ChemStation versions,
detectors or methods may not load; if a folder does not, open an issue with the file names and sizes. Known
limits:

- For LTS 01.11 folders the ChemStation peak tables (`IRReport`) are not read, so no ChemStation peaks are marked;
  method settings come from `acq.txt`.
- On the LTS 01.11 run the extracted traces match the recorded signals within 0.5 mAU (RMS); the largest single
  deviation is 13 mAU on a 720 mAU signal.

- On the A.10.02 run the extracted traces match the recorded signals within about 0.2 mAU (RMS), with an
  empirical +0.45 nm shift of the wavelength axis that is not read from the files (no shift for LTS 01.11 files).
- Peak areas are close to ChemStation's for isolated peaks (the main peak is within 1%) and lower for
  overlapping or small ones: ChemStation's integrator is not replicated.
- The column size and the time origin of the instrument curves are inferred, not read from a labelled field.
- No calibration with standards: quantification only through a known molar absorption coefficient.

## Running

```
pythonw HPLCManager.pyw [chromatogram_file_or_.D_folder]
```

Tests: `py -m unittest discover -s tests -v` (the tests that need real data are
skipped when the sample folder is missing).

## Dependencies

`numpy`, `pandas`, `matplotlib`, `tkinter` (standard library); `scipy` (peak detection, smoothing) and
`tkinterdnd2` (drag-and-drop) optional.
[PlotStyleKit](https://github.com/milanone/PlotStyleKit) is optional: it provides the Origin-like plot style and the
figure editor. The program looks for it next to itself (`../PlotStyleKit`), in `~/progetti/PlotStyleKit`, in the
folder named by the environment variable `PLOTSTYLEKIT` and in the folder you chose the last time; if it finds none
it says so at start and asks for the folder, with *Cancel* for going without it (it will not ask again;
*File > PlotStyleKit...* changes that). Without it the plot keeps a plain look, *Save Figure* writes the figure as
drawn and *Edit Figure* offers to locate PlotStyleKit.

## License

MIT
