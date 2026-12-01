# EscDat-Trans: corrected Python extraction scripts

These two scripts are installed next to `EscDat.exe` by `EscDatTrans_P2_Installer.exe`
(releases v1.0.0 and v1.0.1). The installed copies contain bugs that affect every per-cell
result written by step 5 ("Create HR ROI dataset"). The files in this folder are corrected
versions; each change is marked `# FIX n` in the code.

| Script | Role in EscDat-Trans |
|---|---|
| `PlotTestRead.py` | Builds the summed spectrum of all cells (`ROIsSummedSpectrum.txt`) used for peak picking |
| `CreatePeakPickedSpectra.py` | Builds the per-cell peak-picked spectra (`ROIspectra_*.mat`), from which the `EscDatResult_*.csv` files are written |

## What was wrong

1. **Every cell's spectrum was read one MSI pixel away from the cell (both scripts).** The
   MATLAB registration step lists, per cell, the MSI pixels it overlaps, using 1-based
   mirrored column numbers (frame X = max X - column + 1). The scripts converted these with
   `abs(xx - max(xx))`, which is 0-based, so each pixel's spectrum was taken from the
   neighbouring pixel along the frame X axis (one raster step, e.g. 5 um). For a typical cell
   only about 40 % of its spectrum came from pixels that actually overlap it. Pixel references at
   the edge of the measured area pointed to pixels that do not exist and were skipped
   ("No pixel at ..."), which can leave cells empty.
2. **Mass range read by row position (both scripts).** `MzAcqRangeLower`/`Upper` were taken from
   rows 9 and 10 of `GlobalMetadata`. This is correct for the files we checked, but would give a
   wrong range silently if the row order differs. Now looked up by key.
3. **Frame order assumed (both scripts).** Pixel positions are now read with `ORDER BY Frame`.
4. **Peak windows and m/z labels off by one bin (`CreatePeakPickedSpectra.py`).** The peak list
   from PEAPI (`peek`, `pwindow`) uses MATLAB 1-based, inclusive indices. The script integrated
   `spectrum[a:b]`, dropping the first 0.01 bin of every window (median about 4 % of a peak's
   signal), and labelled features `peek*0.01 + firstmass`, which is 0.01 m/z too high
   (about +29 ppm at m/z 340, +14 ppm at m/z 700, +9 ppm at m/z 1100).
5. **Whole pixels lost at the top of the mass range (both scripts).** A peak within 0.005 of the
   upper mass limit indexed past the end of the 0.01 grid; the error was caught by a bare
   `except` and the entire pixel was skipped. Such peaks are now dropped individually.

Not affected: the MATLAB registration (control-point fit) and the cell-to-pixel overlap weights
written to `ROIsOn.txt`; both were reproduced independently.

## How to fix an existing installation

1. Close EscDat-Trans.
2. In the installation folder (the folder that contains `EscDat.exe`), rename the old
   `CreatePeakPickedSpectra.py` and `PlotTestRead.py` (for example to `*_old.py`).
3. Copy the two files from this folder into the installation folder.

No MATLAB component needs to be rebuilt; the scripts are run by the bundled Python at step 5.

## Which results need regenerating

All `ROIspectra_*.mat` and `EscDatResult_*.csv` (including the `_Seurat_` and `_summary_`
files) produced with the original scripts carry issues 1 and 4. Rerun step 5 with the corrected
scripts; the registration from step 3 can be reused. Feature names in regenerated files are 0.01
lower than in old files for the same peak, so do not mix old and new tables.

## Verification

- With the original script, a rerun reproduces an existing lab result file exactly, so the
  installed script is what produced the published-format outputs.
- With the corrected script, the per-cell values agree best with an independent extraction of
  the same cells at zero pixel offset, where the original output agreed best at a one-pixel
  offset in X. Corrected m/z labels sit on the peak centroids (median -0.001 against +0.009 m/z).
- Cluster maps of the Xenium cells align with MSI ion images at the corrected pixel positions
  (within about 0.1 pixel in 4 of 5 sections tested).
