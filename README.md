# MTEX-PAG-Reconstruction

Reconstructs prior austenite grains (PAGs) from an EBSD map of partly transformed
steel and measures their size. You choose a CTF file and run one MATLAB Live Script.

![Reconstruction of a synthetic map](examples/synthetic/09_reconstruction.gif)

*Example made from an artificial map with a known grain structure. No experimental
data are stored in this repository.*

## Is this method suitable for my map?

Yes, if all of these are true:

- The map is an Oxford AZtec `.ctf` file that contains an FCC and a BCC phase.
- The BCC phase formed from the austenite (for example martensite).
- Retained austenite is spread through the whole map. It seeds the reconstruction.

It is not suitable for fully transformed maps, or for ferrite that did not form from
the austenite you want to measure.

## Quick start

1. Install MATLAB and MTEX: see [docs/INSTALLATION.md](docs/INSTALLATION.md).
2. Open `PAG_Reconstruction.mlx` in MATLAB and press **Run**.
3. Choose your `.ctf` file. The first time, you may also be asked where MTEX is.
4. Wait. A map of 650,000 pixels takes 5 to 10 minutes.
5. Open the new folder next to your CTF file, named `<file name>_PAG_<date>_<time>`.
6. Read `QualityChecks.csv` before you use any grain size.

Your CTF file is never changed.

## What you get

| File | Content |
|---|---|
| `01` to `03_raw_*.png` | Measured phases, orientations, and retained austenite |
| `04_fit_map.png` | Angle between each BCC pixel and its assigned parent |
| `05_PAG_IPF_X`, `_Y`, `_Z` (`.png`, `.pdf`) | Final austenite maps. White lines are twin boundaries |
| `06_PAG_twins_merged_IPF_Z.png` | The same map with twins joined to their parent |
| `07_grain_size_histogram.png` | Grain size distribution, by number and by area |
| `08_sensitivity.png` | How the result depends on the two main angles |
| `09_reconstruction.gif` | Animation of the calculation, step by step |
| `Statistics.csv` | Count, mean, median, SD, standard error, min, max, area-weighted mean |
| `Grains.csv` | One row per grain: size, shape, orientation, and how much was measured |
| `QualityChecks.csv` | Automatic checks, each marked `OK` or `REVIEW` |
| `HiddenAusteniteTest.csv` | Independent accuracy test |
| `PAG_results.xlsx` | All tables in one workbook |
| `PAG_workspace.mat` | MATLAB variables for further analysis |
| `run_report.txt` | Settings and software versions |

`Statistics.csv` reports four populations: twins counted as grains or merged into
their parent, each with and without grains cut by the map edge. The `Headline` column
marks the one printed at the end of the run. **When you quote a grain size, say which
population it is.** Twins can change the mean by more than any other setting.

## Changing settings

All settings are in Section 1 of the script, each with a comment. Use the same values
for all specimens that you compare. The ones most likely to matter:

| Setting | Default | Meaning |
|---|---|---|
| `orMode` | `'KS'` | Orientation relationship: `'KS'`, `'GT'`, `'NW'`, or `'refine'` to fit it |
| `mergeAngle` | 5° | Parent fragments closer than this are joined |
| `finalAngle` | 5° | Definition of a grain boundary in the final map |
| `twinPolicy` | `'separate'` | Which result is the headline: `'separate'` or `'merge'` |
| `measureMinPixels` | 50 | Smallest grain measured. Rescale it if your step size differs |
| `eulerCorrection` | 180° | Alignment of X and Y. Affects colours only, not sizes |

### Unattended runs

Set the environment variable `PAG_CONFIG` to a JSON text, or to a JSON file. It can
contain any setting from Section 1. With `ctfFile` set, no window opens.

```matlab
setenv('PAG_CONFIG','{"ctfFile":"C:/data/map.ctf","orMode":"refine"}')
run('src/PAG_Reconstruction.m')
setenv('PAG_CONFIG','')      % return to normal use
```

## Repository layout

```
PAG_Reconstruction.mlx       Live Script: this is the file to run
src/PAG_Reconstruction.m     the same code as a plain MATLAB script
src/build_live_script.m      rebuilds the .mlx after the .m has been edited
docs/INSTALLATION.md         MATLAB and MTEX set-up, common problems
docs/METHODOLOGY.md          how it works, why, and its limitations
docs/TESTING.md              tests performed and their results
examples/synthetic/          output for an artificial map
tests/                       artificial map generator and test suite
```

Edit the `.m` file, not the `.mlx`, and then run `build_live_script`, so that the two
stay identical.

## References

- F. Niessen, T. Nyyssönen, A. A. Gazder, R. Hielscher, *Parent grain reconstruction
  from partially or fully transformed microstructures in MTEX*, J. Appl. Cryst. 55
  (2022). [doi:10.1107/S1600576721011560](https://doi.org/10.1107/S1600576721011560)
- MTEX toolbox: <https://mtex-toolbox.github.io>
