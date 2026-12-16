# HPLCManager

Viewer for Agilent ChemStation HPLC-DAD data. Open a raw `.D` folder and **extract chromatograms at any
wavelength after the acquisition**: the full DAD spectra are in the folder, so the analysis is not limited to
the signals chosen before the run. Click on the chromatogram to see the spectrum at that retention time,
identify peaks against a library of standard spectra, integrate and deconvolve peaks, look at the pressure and
gradient the instrument recorded, and export everything.

![HPLCManager screenshot](screenshot.png)

![DAD spectra picked on the chromatogram](screenshot_spectra.png)

## Contents

1. [Opening data](#1-opening-data)
2. [Chromatograms and traces](#2-chromatograms-and-traces)
3. [Spectra](#3-spectra)
4. [Library of standard spectra](#4-library-of-standard-spectra)
5. [Peaks](#5-peaks)
6. [Instrument data](#6-instrument-data)
7. [Saving, exporting and compressing](#7-saving-exporting-and-compressing)
8. [Supported data and limits](#8-supported-data-and-limits)
9. [Running, tests, dependencies](#9-running-tests-dependencies)

## 1. Opening data

**ChemStation `.D` folder** (File menu, button, command line, or drag and drop with `tkinterdnd2`, which is not
tested). Its DAD spectra (`.uv`) are loaded and one extracted trace is shown, together with the signals recorded by
the instrument (`.ch`); untick File > *Also load recorded channels* to load the extracted trace only.

Other inputs: a single `.ch` file, a two-column CSV, a compressed `.D` folder (`.zip`, see section 7) and a compact
DAD matrix (`.dad.xz`). The matrix is an lzma-compressed file (0.001 mAU resolution, spectra stored as differences
in time: about 1.3 MB instead of 5.9 MB for a 90 min run). It opens from *Open Signal...* or by drag and drop like a
`.uv`: the spectra are loaded and a trace at 280 nm is extracted to start from. The format is written by an external
script, not by the program.

## 2. Chromatograms and traces

**Trace list.** *Hide* / *Show* act on the selected traces; *Hide others* leaves only the selected ones on the plot
(showing them if they were hidden), and View > *Show All* (also in the list's right-click menu) brings all back.
Hidden traces stay in the list, greyed. Every action acts on the trace selected in the list.

**Detector signal panel.** Set wavelength, bandwidth and an optional reference band (checkbox off = no reference).
Enter or *Update trace* recomputes the extracted trace selected in the list; *Add as new* creates another one, which
becomes the selected one. Clicking a trace in the list brings its wavelength, bandwidth and reference back into the
panel, ready to edit; for a recorded channel they are read from its signal description (`Sig=475,16  Ref=700,100`;
with `Ref=off` the reference is unticked). When a `.D` folder is opened, the first extracted trace takes the
wavelength and the reference of the first recorded signal, with a 4 nm band. The program does not search for a
reference by itself: the one of the trace is a starting point, to be adjusted by hand until the trace is as flat as
possible where nothing elutes. *Several wavelengths...* opens a dialog to extract many traces in one go, each with its
own wavelength, bandwidth and optional reference.

**Plot.** The cursor shows time and signal. The toolbar zooms and pans; the legend stays at the upper right.

## 3. Spectra

**Picking.** Click on the chromatogram (also while the toolbar's zoom or pan is active; dragging still zooms or pans;
Shift+click works even with the checkbox off) to see the spectrum at that time. A dashed line marks each picked time.
In the spectra window a list on the right lets a spectrum be hidden (its dashed line and the CSV export follow) or
removed with the cross. A time-wavelength map is also available.

**Spectrum range.** The wavelength range (*Spectrum range*, from / to; empty = the whole acquired range) is set in the
panel or in the box of the same name in the spectra window: the two show the same values, and every change cuts again
all the picked spectra from their full DAD spectrum, those picked afterwards, their CSV export and the map.

**Deuterium lines.** The lamp lines (486 and 656.1 nm) are shaded in the spectra plot and labelled as artefacts: the
detector does not cancel them exactly, and in low spectra they look like small bands (on the G7115A about 2 mAU at
482-486 nm and 8 mAU at 652-658 nm; nothing was seen at 486 nm on the G1315B). *Correct deuterium lines* (in the
*Spikes* box, on by default) replaces 480-490 and 650-660 nm with a straight line between the points beside them,
before spike removal and smoothing; the replaced points get red crosses and the CSV header says `D2`. The small dip
after the 656 nm line (about -1.4 mAU at 660-668 nm on the G7115A) is left as it is: a wider interval would also
flatten real bands there. Unticking the option brings the raw data back.

**Spikes.** *Remove spikes* replaces a point with a straight line between its good neighbours when it is farther
from the running median of *Window* points than *Threshold* times the local noise. *From / to* limits the search to
an interval and *Whole interval* replaces every point of it (the way to cut out a known artefact). The replaced points
are marked with red crosses at their original value. A lower threshold replaces more points, and a narrow true band
can be taken for a spike: the search is best limited to where the spikes are.

**Smoothing.** As in LabSpectrumManager: the *Amount* slider goes from no smoothing to a window of about 10% of the
points (logarithmic scale), with a repeated moving average or a Savitzky-Golay filter of order 2, 3 or 4 (which keeps
band heights better); the window in use is shown below. It applies at once to all the picked spectra and to those
picked afterwards, after the spike removal. The raw data are kept (slider back to 0), and the CSV column headers say
what was used (e.g. `SG11/2`, `MA5`).

**Local baseline.** Tick *Subtract* in the *Local baseline* box to remove from each picked spectrum the background
under its peak: a straight line in time between the spectra at the two feet of the peak (found on the chromatogram or
taken from the peak table), or between the times typed in *At (min)* (one time = that spectrum). The times used are
listed in the box and written in the CSV header.

## 4. Library of standard spectra

**The library folder.** The *Library* box of the spectra window and the *Peaks* panel of the main window (button
*Library folder...*, with the folder in use shown beside it) share the same library: choosing the folder in either
changes both. The folder is remembered in `~/.hplcmanager.json`; without a choice the program uses the folder
`spectral library` beside it, if present. That folder is not in the repository, because spectra from public databases
such as PhotochemCAD are not ours to redistribute.

Every `.txt` or `.csv` table in it is read: the wavelength in the first column and one spectrum per further column,
separated by tab, `;`, `,` or spaces, after an optional header line that names the spectra. PhotochemCAD text files
read as they are, and so does the CSV of *Export picked spectra*, so a standard run on this instrument can join the
library. Subfolders are read too, and the first subfolder is the **class** of the standard (e.g. `carotenoids`,
`chlorophylls`, `flavonoids`, `phenolic acids`, `tocopherols`): it is shown in the matches window and counted in the
*Library* box. Folders named `77 K` are skipped (low-temperature spectra, with sharper bands than any HPLC eluent
gives).

**Comparing.** With *Compare with the library* ticked, every visible picked spectrum is compared with every standard
over the wavelengths they share (at least 20 points). The comparison follows what the plot shows, so zooming or
panning compares again over the visible wavelengths, and follows every change of the spectra (range, smoothing,
despike, baseline). The *Spectrum range* limits the comparison too, e.g. 350-600 nm for carotenoids, so that the UV
bands of other compounds stay out.

The score is **match = 100 x r²** (%), r being the correlation coefficient: 100% is the same shape whatever the
concentration and a constant offset. Only the points where the spectrum or the standard rises above 5% of its own
range count in r: the flat stretches outside the bands agree for any two spectra and would push every match towards
100%. The standard can move by up to *Max shift* nm (default 5), since the band position depends on the solvent and the
standards are seldom in the eluent; the best shift is reported. The assigned standard is drawn dashed over each
spectrum, scaled.

**Matches window.** Ticking *Compare with the library* (or *Matches...*) opens it: the compared spectra with the
standard assigned to each and its match %; the ten best candidates of the selected spectrum with class, match % and
shift (`!` = at the limit, the best may lie beyond); the spectrum with the selected candidate drawn over it; and a
short report of the settings (how the spectrum was taken, range, max shift, library, deuterium correction). Selecting a
candidate assigns it (marked *manual*; rank 1 returns to the automatic choice); a choice made by hand is kept when the
spectra are compared again, as long as that standard is still among the candidates.

![Library matches window](screenshot_library.png)

**What the match cannot tell.** The spectrum taken at a point of a group of overlapping peaks is a mixture, and
compounds with the same chromophore have nearly the same spectrum: on a real run, canthaxanthin scored 100.0% and
astaxanthin 99.9% for the same peak, and for another one beta-carotene, zeaxanthin and bixin scored within 0.3% of one
another. The match
narrows the candidates; the position of the maxima and the retention time of a standard decide.

## 5. Peaks

**Detection and integration.** A table with RT, height, area and area %; red triangles mark the peaks ChemStation
reported, for comparison. The top of the panel names the trace the table belongs to and its wavelength, bandwidth and
reference. Selecting rows fills their area in gold on the chromatogram, so the integrated region can be seen at once
(zoom unchanged; the fill is left out of saved figures). The panel also offers Smoothing (Savitzky-Golay), Trim and
Normalize; each result is a new trace.

**Identify peaks.** *Identify peaks* does the library comparison of section 4 for every peak of the table (also the
components of a deconvolution), using the spectrum of the peak: the mean of the three spectra at the apex minus a
straight line in time between the spectra at the start and at the end of the peak. It needs the DAD spectra of the
trace's `.D` folder; it uses the *Spectrum range*, the deuterium correction and the *Max shift* of the spectra window,
and the library folder (asked for if none is set), and opens the matches window for the peaks. A double click on a row
of the peak table opens it at that peak. The *Library* column shows the assigned standard; a peak whose spectrum spans
less than 1 mAU is marked `-` (too weak to compare). The peaks CSV gets the assigned standard, its match % and shift,
whether it is the best or chosen by hand, and all the candidates. The background at the ends of a valley-to-valley
peak still holds part of its neighbours, and a deconvolution component takes the background at the ends of the whole
group, so the spectrum of a component of an unresolved group is still a mixture.

**Deconvolution of overlapping peaks.** *Detect & integrate* draws each peak's baseline between the two minima beside
it; in a group of unresolved peaks those minima sit high on the neighbouring peaks and most of the area is lost (on a
real 475 nm group of five peaks, 98 of 307 mAU*s). In the *Deconvolution* box, type the start and end of the group
(just outside it, where the trace is back on its baseline: the baseline is the straight line between them), the
number of peaks (empty = the number of maxima; one more picks up a shoulder) and the shape, then *Deconvolve*. The
group is fitted by least squares as a sum of exponentially modified Gaussians (EMG: a Gaussian with an exponential
tail, the usual shape of a chromatographic peak, with one tail time shared by the group) or of Gaussians. The
components replace the peaks of the table that fall in the interval (marked `*`, type `Deconvolved EMG` in the CSV),
are drawn dashed, and can be used for the concentration. The box reports the residual (rms and R²) and the group area.
The areas of components that overlap strongly depend on the chosen shape and count: they are an estimate, not a
measurement, and a broad component may hide two compounds (the spectra across it tell).

**Automatic deconvolution.** The box *Deconvolve overlapping peaks* (off at every start) does the same without
typing the interval. After *Detect & integrate*, two neighbouring peaks are taken as one group when the lowest point
between them stays above the line joining the bases of the pair by at least 10% of the smaller peak's height. Each
group is fitted on its own, on an interval wider than the group by half its extent on each side (never into the next
peak): first one component per detected peak, then one more, which is kept if the residual falls to half or less and
no component holds less than 5% of the group's area (a peak hidden in a shoulder has no maximum of its own, so the
detection misses it). The result is kept only if its R² is at least 0.99; otherwise the valley-to-valley integration
stays and the label under the box says so. The sum of the components of each group is drawn as a red line. The
thresholds are first guesses from a few real groups; a split shape is not a proof of several compounds (an overloaded
peak can look like two).

**Concentration from the molar absorption coefficient.** Select one or more peaks in the table, enter epsilon
(L/mol/cm) and, optionally, the molar mass: the amount is *n = flow x area / (epsilon x cell path)*, the
concentration refers to the injected solution, and with the molar mass the injected nanograms are given too. Flow and
injected volume come from the folder; the cell path too for LTS 01.11 folders (to be typed otherwise). Epsilon must
refer to the wavelength and bandwidth of the trace and to the mobile phase: the result is an estimate, not a
substitute for a calibration with a standard.

## 6. Instrument data

The metadata panel shows the sample, method, ChemStation revision, column (as registered in ChemStation by its column
tag or column table: not necessarily the column mounted, if the registration was not updated; description, size,
particle size) and the instrument modules, read from `ACQRES.REG`. *Instrument curves* plots what the instrument
recorded during the run, from `LCDIAG.REG`: pressure, solvent composition (gradient), flow and column temperature, on
a common time axis.

## 7. Saving, exporting and compressing

**File menu.** *Save/Open Session* (`.hplcsession`: all traces, derived ones included, peaks, DAD spectra and
instrument curves); *Export Traces* (merged CSV); *Export Peaks* (HPLCManager and ChemStation peaks, one per row, with
a Source column); *Export Spectra* (the spectra picked on the plot); *Export Full DAD Data* (time x wavelength matrix);
*Export Instrument Curves* (slower signals interpolated onto the pump time base); *Save Figure Image* (PNG/PDF/SVG,
300 dpi); *Save Figure (pickle)* and *Edit Figure...* with the shared PlotStyleKit editor. Figures and images leave
out the cursor and the dashed lines of the picked spectra.

**Compressing a `.D` folder.** *File > Compress .D folder...* packs a whole ChemStation folder into one ordinary zip
archive (deflate and stored entries only, so Windows Explorer and any zip tool open it), and *File > Restore .D folder
from archive...* unpacks it again into a folder that ChemStation reads as the original: every file comes back byte for
byte, with its modification time (to 2 s). The `.uv` file, which is most of the size, is stored in a reversible compact
form (the spectra as their change from one spectrum to the next); if a `.uv` file cannot be reproduced exactly it is
stored as an ordinary file. Two real runs went from 13.9 MB to 3.0 MB (21%) and from 6.6 MB to 2.8 MB (42%).

After packing, the program unpacks the archive into a temporary folder and compares it with the original file by
file; only if everything is identical does it offer to delete the original folder (the answer is *No* unless chosen,
and the deletion cannot be undone).

**Opening a compressed folder.** *File > Open compressed .D folder (.zip)...*, *Open signal*, drag and drop and the
command line take the `.zip` like the `.D` folder itself: it is unpacked into a temporary folder that is deleted when
the program closes. Inside the zip two entries are not ordinary files: the `.uv` file (`.uvz`) and, when lzma packs it
much better than deflate, a large register file (`.hplcxz`). Extracting the zip by hand gives those two as they are;
only the restore function turns them back into files ChemStation can read. A zip made by hand with Explorer or 7-Zip
(plain deflate) is also restored correctly, with no compaction and no check.

## 8. Supported data and limits

ChemStation `.ch` versions 30 and 130, DAD `.uv` versions 31 and 131, and both layouts of the `LCDIAG.REG` /
`ACQRES.REG` registers, all decoded natively (no external tools; format notes in `CLAUDE.md`), plus two-column CSV.

These formats were worked out from **one run each** of ChemStation Rev. A.10.02 (1100 series, DAD G1315B, 200-600 nm
at 2 nm) and ChemStation Rev. LTS 01.11 (DAD G7115A, 190-800 nm at 2 nm). Other ChemStation versions, detectors or
methods may not load; if a folder does not, open an issue with the file names and sizes.

Known limits:

- For LTS 01.11 folders the ChemStation peak tables (`IRReport`) are not read, so no ChemStation peaks are marked;
  method settings come from `acq.txt`.
- On the LTS 01.11 run the extracted traces match the recorded signals within 0.5 mAU (RMS); the largest single
  deviation is 13 mAU on a 720 mAU signal. On the A.10.02 run the match is within about 0.2 mAU (RMS), with an
  empirical +0.45 nm shift of the wavelength axis that is not read from the files (no shift for LTS 01.11 files).
- Peak areas are close to ChemStation's for isolated peaks (the main peak is within 1%) and lower for overlapping or
  small ones: ChemStation's integrator is not replicated.
- The column size and the time origin of the instrument curves are inferred, not read from a labelled field.
- No calibration with standards: quantification only through a known molar absorption coefficient.
- Library identification narrows the candidates but does not prove an identity (see section 4); the spectra of a
  library come from different solvents and instruments.
- A restored `.D` folder is identical to the original byte for byte, but opening it in ChemStation itself has not
  been tried.

## 9. Running, tests, dependencies

```
pythonw HPLCManager.pyw [chromatogram_file_or_.D_folder]
```

Tests: `py -m unittest discover -s tests -v` (the tests that need real data are skipped when the sample folder is
missing).

`numpy`, `pandas`, `matplotlib` and `tkinter` (standard library) are required; `scipy` (peak detection, smoothing) and
`tkinterdnd2` (drag and drop) are optional. [PlotStyleKit](https://github.com/milanone/PlotStyleKit) is optional too:
it provides the Origin-like plot style and the figure editor. The program looks for it next to itself
(`../PlotStyleKit`), in `~/progetti/PlotStyleKit`, in the folder named by the environment variable `PLOTSTYLEKIT` and
in the folder chosen the last time; if it finds none it says so at start and asks for the folder, with *Cancel* for
going without it (it will not ask again; *File > PlotStyleKit...* changes that). Without it the plot keeps a plain
look, *Save Figure* writes the figure as drawn and *Edit Figure* offers to locate PlotStyleKit.

## License

MIT
