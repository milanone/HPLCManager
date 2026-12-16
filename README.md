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

**Trace list.** *Hide* / *Show* act on the selected traces; *Hide others* leaves only the selected ones on the plot
(showing them if they were hidden), and View -> *Show All* (also in the list's right-click menu) brings all back.
Hidden traces stay in the list, greyed.

**Detector signal panel.** Set wavelength, bandwidth and an optional reference band (checkbox off = no
reference). Enter or *Update trace* recomputes the extracted trace selected in the list; *Add as new* creates another
one, which becomes the selected one. Click a trace in the list and its wavelength, bandwidth and reference
come back into the panel, ready to edit; for a recorded channel (`.ch`) they are read from its signal description
(`Sig=475,16  Ref=700,100`; with `Ref=off` the reference is unticked). When a `.D` folder is opened, the first
extracted trace takes the wavelength and the reference of the first recorded signal, with a 4 nm band. The program
does not search for a reference by itself: the one of the trace is a starting point, to be adjusted by hand until
the trace is as flat as possible where nothing elutes.
*Several wavelengths...* opens a dialog: choose how many traces you want and, for each, wavelength,
bandwidth and an optional reference (every row has its own); all are extracted in one go.

**Spectra.** Click on the chromatogram (also while the toolbar's zoom/pan is active; dragging still
zooms/pans; Shift+click works even with the checkbox off) to see the spectrum at that time. A dashed line
marks each picked time. The deuterium lamp lines (486 and 656.1 nm) are shaded in the spectra plot and labelled as
artefacts: the detector does not cancel them exactly, and in low spectra they look like small bands (on the
G7115A detector about 2 mAU at 482-486 nm and 8 mAU at 652-658 nm, in every spectrum of the run; nothing was
seen at 486 nm on the G1315B). *Correct deuterium lines* (in the *Spikes* box, on by default) replaces 480-490 and
650-660 nm with a straight line between the points beside them, in every picked spectrum, before spike removal and
smoothing; the replaced points get red crosses and the CSV header says `D2`. The small dip after the 656 nm line
(about -1.4 mAU at 660-668 nm on the G7115A) is left as it is: a wider interval would also flatten real bands
there. Unticking it brings the raw data back. The wavelength range of the spectra is chosen beforehand in the panel (*Spectrum
range*, from / to; empty = the whole acquired range) in the panel or in the *Spectrum range* box of the spectra
window: the two show the same values, and every change cuts again all the picked spectra (from their full DAD
spectrum), the ones picked afterwards, their CSV export and the time-wavelength map. The *Smoothing* box in the spectra window works as in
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

**Compact DAD matrices (`.dad.xz`).** A full DAD matrix can be stored as an lzma-compressed file (0.001 mAU
resolution, spectra as differences in time: about 1.3 MB instead of 5.9 MB for a 90 min run). *Open Signal...* and
drag and drop open it like a `.uv`: the spectra are loaded and a trace at 280 nm is extracted to start from. The format is
written by an external script, not by the program.

**Compressing a `.D` folder.** A compressed folder opens directly: *File > Open compressed .D folder (.zip)...*, *Open signal*, drag and drop or the command line take a `.zip` like the `.D` folder itself (it is unpacked into a temporary folder, deleted when the program closes). *File > Compress .D folder...* packs a whole ChemStation folder into one ordinary zip archive
(deflate and stored entries only, so Windows Explorer and any zip tool open it) and *File > Restore .D folder from archive...* unpacks it again into a folder that ChemStation reads as the original:
every file comes back byte for byte, with its modification time (to 2 s). The `.uv` file, which is most of the size,
is stored in a reversible compact form (the spectra as their change from one spectrum to the next); if a `.uv` file cannot
be reproduced exactly it is stored as an ordinary file. After packing, the program unpacks the archive into a temporary
folder and compares it with the original file by file; only if everything is identical does it offer to delete the original
folder (the answer is *No* unless chosen, and the deletion cannot be undone). Two real runs: 13.9 MB became 3.0 MB (21%) and
6.6 MB became 2.8 MB (42%); the lossy `.dad.xz` of the DAD matrix alone is smaller still, but it cannot rebuild the folder.
Two entries are not ordinary files inside the zip: the `.uv` file (`.uvz`) and, when lzma packs it much better than deflate, a
large register file (`.hplcxz`); extracting the zip by hand gives those two as they are, and only the restore function
turns them back into files ChemStation can read. A zip made by hand with Explorer or 7-Zip (plain deflate, 7.0 MB and 4.5 MB for
the two runs above) is also restored correctly by the program, with no compaction and no check.

**Local baseline and matching range.** Tick *Subtract* in the *Local baseline* box of the spectra window to remove
from each picked spectrum the background under its peak: a straight line in time between the spectra at the two feet
of the peak (found on the chromatogram, or taken from the peak table), or between the times typed in *At (min)* (one
time = that spectrum). The times used are listed in the box and written in the CSV header. The library comparison of
picked spectra covers what the plot shows: zooming or panning compares again over the visible wavelengths.

**Identification with a library of standard spectra.** The *Library* box of the spectra window and the *Peaks* panel of
the main window (button *Library folder...*, with the folder in use shown beside it) share the same library: choosing the
folder in either changes both. The folder holds the standard spectra ( remembered in `~/.hplcmanager.json`; without a choice, the folder
`spectral library` beside the program, if present: it is not in the repository, since the spectra of public databases
such as PhotochemCAD are not ours to redistribute): every `.txt` or `.csv` table in it, with
the wavelength in the first column and one spectrum per further column, separated by tab, `;`, `,` or spaces, after
an optional header line that names the spectra (the PhotochemCAD text files read as they are, and so does the CSV of
*Export picked spectra*, so a standard run on this instrument can join the library). Subfolders are read too, and
the first subfolder is the class of the standard, shown in the matches window and counted in the *Library* box: the
library is organised by compound class just by putting each class in its folder (e.g. `carotenoids`, `tocopherols`,
`phenolic acids`). Folders named `77 K` are skipped (low-temperature spectra, with sharper bands than any HPLC
eluent gives). With *Compare with the
library* ticked, every visible picked spectrum is compared with every standard over the wavelengths they share (at
least 20 points; the *Spectrum range* limits them, e.g. 350-600 nm for carotenoids, so that the UV bands of other
compounds stay out): match = 100 x r² (%), r being the correlation coefficient, so 100% is the same shape whatever
the concentration and a constant offset. Only the points where the spectrum or the standard rises above 5% of its own
range count in r: the flat stretches outside the bands agree for any two spectra and would push every match towards
100%. Compounds with the same chromophore (beta-carotene and zeaxanthin) still score almost 100%, so the position of
the maxima is worth checking too. The standard can move by up to *Max shift* nm (default 5), since the band
position depends on the solvent and the standards are seldom in the eluent. The assigned standard is drawn dashed
over each spectrum, scaled. The comparison follows every change of the spectra (range, smoothing, despike).

**Library matches window.** Ticking *Compare with the library* (or *Matches...*) opens it: the compared spectra with
the standard assigned to each and its match %; the ten best candidates of the selected spectrum with class, match % and
shift (`!` = at the limit, the best may lie beyond); the spectrum with the selected candidate drawn over it; a short
report of the settings (how the spectrum was taken, range, max shift, library, deuterium correction). Selecting a
candidate assigns it (marked *manual*; rank 1 returns to the automatic choice); a choice made by hand is kept when
the spectra are compared again, as long as that standard is still among the candidates. Limits: the spectrum taken
at a point of a group of overlapping peaks is a mixture, and carotenoids of similar structure have nearly the same
spectrum (on a real run, canthaxanthin 100.0% and astaxanthin 99.9% for the same peak; beta-carotene, zeaxanthin and
bixin within 0.3%): the match narrows the candidates, the retention time of a standard decides.

![Library matches window](screenshot_library.png)

*Identify peaks* in the Peaks panel does the same for every peak of the table (also the components of a
deconvolution), with the spectrum of the peak: the mean of the three spectra at the apex minus the background, a
straight line in time between the spectra at the start and at the end of the peak. It needs the DAD spectra of the
trace's `.D` folder; it uses the *Spectrum range*, the deuterium correction and the *Max shift* of the spectra
window, and the library folder (asked for if none is set), and opens the matches window for the peaks; a double
click on a row of the peak table opens it at that peak. The *Library* column shows the assigned standard; a peak
whose spectrum spans less than 1 mAU is marked `-` (too weak to compare). The peaks CSV gets the assigned standard,
its match % and shift, whether it is the best or chosen by hand, and all the candidates with their match %. The background at the
ends of a valley-to-valley peak still holds part of its neighbours, and a deconvolution component takes the
background at the ends of the whole group, so the spectrum of a component of an unresolved group is still a
mixture.

**Peaks.** Detection and integration with a table (RT, height, area, area %); red triangles mark the peaks
ChemStation reported, for comparison. The top of the panel names the trace the table belongs to and its
wavelength, bandwidth and reference. Also Smoothing (Savitzky-Golay), Trim, Normalize.

Selecting a row of the peak table fills the area of that peak in gold on the chromatogram (several rows: all of
them), so the integrated region can be seen at once; the zoom is not changed and the fill is left out of saved figures.

**Deconvolution of overlapping peaks.** *Detect & integrate* draws each peak's baseline between the two minima
beside it: in a group of peaks that are not resolved, those minima sit high on the neighbouring peaks and most of
the area is lost (on a 475 nm group of five peaks in a real run, 98 of 307 mAU*s). In the *Deconvolution* box of the
Peaks panel, type the start and end of the group (just outside it, where the trace is back on its baseline: the
baseline is the straight line between them), the number of peaks (empty = the number of maxima; one more picks
up a shoulder, which starts where the previous fit leaves the largest residual) and the shape, then *Deconvolve*.
The group is fitted by least squares as a sum of exponentially modified Gaussians (EMG, a Gaussian with an
exponential tail, the usual shape of a chromatographic peak; one tail time shared by the whole group) or of
Gaussians. The components replace the peaks of the table that fall in the interval (marked `*`, type
`Deconvolved EMG` in the CSV), are drawn dashed on the plot, and can be used for the concentration. The box
reports the residual (rms and R²) and the group area. On that group, 5 EMG components leave a residual of
0.05 mAU (R² 0.9998) and add up to the whole area; Gaussians fit worse and split the first peak into two. The
areas of components that overlap strongly depend on the chosen shape and count: they are an estimate, not a
measurement, and a broad component may hide two compounds (the spectra across it tell).

The box *Deconvolve overlapping peaks* (off at every start) does this without typing the interval: after *Detect &
integrate*, two neighbouring peaks are taken as one group when the lowest point between them stays above the line
joining the bases of the pair by at least 10% of the smaller peak's height. Each group is fitted on its own, with an interval wider than the group by half
its extent on each side (never into the next peak): first one component per detected peak, then one more, which is kept
if the residual falls to half or less and no component holds less than 5% of the group's area (a peak hidden in a
shoulder has no maximum of its own, so detection misses it). The result is kept only if its R² is at least 0.99;
otherwise the valley-to-valley integration stays and the label under the box says so. The sum of the components of
each group is drawn as a red line over the trace (*Sum of components*). On the unresolved group at 30.5-31.2 min of a
calibration mixture, valley to valley gave a negative area for the first peak and 2784 mAU*s for the second; two
detected maxima give 13 319 and 11 808 mAU*s (R² 0.9963), and the hidden third peak raises R² to 0.9998 with 5625,
9188 and 10 130 mAU*s. All three have the spectrum of caffeic acid, so they may be one compound with a distorted
peak (overload): then only their sum means anything, and a split shape is not a proof of several compounds.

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
