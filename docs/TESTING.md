# Tests

Environment: Windows 11, 16 GB memory, MATLAB R2026a Update 5 without extra toolboxes,
MTEX development version (`mtex-7.0.0`). Date: 11 December 2026.

## How to repeat them

```matlab
startup_mtex
cd tests
run_tests
```

Allow 10 to 15 minutes. No experimental data are needed. `make_synthetic_ctf` writes
artificial maps with a known grain structure, and the complete workflow is run on each.

## Results on maps with a known answer

Artificial maps of 400 x 300 pixels, 0.34 µm step. Unless stated otherwise they use the
Greninger-Troiano (GT) relationship, 40% retained austenite, 83% indexing, twins in about
40% of the grains, 0.5° orientation noise and 3° of lattice bending. The reconstruction
uses the default settings, including ideal KS. Sizes are for complete grains.

| Case | Grains: true / found | Mean, µm: true / found | Error | Twins merged, mean: true / found | Purity / completeness |
|---|---|---|---|---|---|
| Baseline | 68 / 70 | 11.77 / 11.51 | -2.2% | 16.24 / 16.45 | 99.3% / 99.1% |
| `orMode = 'refine'` | 68 / 68 | 11.77 / 11.77 | 0.0% | 16.24 / 16.32 | 99.7% / 99.7% |
| Map made with KS | 68 / 68 | 11.77 / 11.76 | 0.0% | 16.24 / 16.32 | 99.7% / 99.7% |
| 15% retained austenite | 68 / 70 | 11.77 / 11.37 | -3.4% | 16.24 / 16.33 | 97.6% / 97.9% |
| 60% indexing | 68 / 70 | 11.77 / 11.51 | -2.1% | 16.24 / 16.36 | 99.3% / 99.2% |
| 12° lattice bending | 64 / 65 | 11.87 / 11.57 | -2.5% | 15.78 / 15.76 | 98.1% / 98.8% |
| Different map, 90 parent grains | 117 / 117 | 9.41 / 9.47 | +0.6% | 13.11 / 13.28 | 98.0% / 98.9% |

*Purity* falls when true grains are joined. *Completeness* falls when they are split.

Other checks in the same suite:

- **Negative control.** BCC with random orientations, unrelated to the austenite. The
  result is wrong, as expected, and the checks flag it: boundary misfit, coverage, empty
  area and the hidden-austenite test all say `REVIEW`. Note that *Fit after merging* still
  says `OK`, so it must never be used alone.
- **Repeatability.** Two separate runs of the same map gave identical numbers.
- **Input file.** The SHA-256 of the CTF file was the same before and after every run.
- **Consistency.** The sensitivity table reproduces the headline result exactly.
- **Wrong input.** A map without austenite stops with a clear message.

## Other tests

- The Live Script was built from the `.m` file and executed in the MATLAB Live Editor,
  from an empty workspace and without MTEX on the path, on an experimental map of about
  650,000 pixels. All figures were displayed. Experimental results are not published here.
- In that test the file selection window was replaced by a function that returned a file
  name, so the window itself was not clicked automatically.

## Problems found and corrected during development

| Problem | Correction |
|---|---|
| `l1TVFilter` fails with *Too many input arguments* | `halfQuadraticFilter` is used |
| Bent grains broke into many false grains | Pixels keep their local orientation (see METHODOLOGY) |
| `calcParent2Child` gave a fitted OR far from any known one | Only FCC/BCC boundaries are used, with a validity test |
| MTEX `isBoundary` also marks grains that touch a small empty area inside the map | Replaced by a test against the map frame. `GapPerimeter_pct` reports such gaps |
| MTEX figures were unreliable in the Live Editor, and dark mode hid text | Maps are drawn as ordinary images with a fixed light theme |

## Not tested

- Operating systems other than Windows, other MATLAB or MTEX versions
- Hexagonal grids, and files other than CTF
- Comparison with an independent measurement, such as etched micrographs or
  high-temperature EBSD. This is the most useful next step
- Artificial maps have straighter boundaries and simpler twins than real steel, so errors
  on real maps will be larger than in the table
