# Installation

## Requirements

| Software | Tested version | Notes |
|---|---|---|
| Windows | 11 | Other systems have not been tested |
| MATLAB | R2026a Update 5 | No extra toolboxes were installed during testing |
| MTEX | development version, reports `mtex-7.0.0` | Free. Older versions have not been tested |

Maps of 650,000 pixels were processed on a computer with 16 GB of memory.

## Steps

1. Install MATLAB.
2. Download MTEX from <https://mtex-toolbox.github.io/download> and unzip it, for
   example to `C:\mtex`. Do not put it inside a MATLAB toolbox folder.
3. Download this repository and unzip it.
4. Open `PAG_Reconstruction.mlx` and press **Run**.

The script looks for MTEX on the MATLAB path, in the place used last time, and in
folders near the script. If it finds nothing, it asks you to select the file
`startup_mtex.m` in the MTEX folder. It remembers the answer.

## Common problems

| Symptom | Solution |
|---|---|
| Many warnings *"Name is nonexistent or not a directory"* when MATLAB starts | The saved MATLAB path points to an MTEX folder that was moved or deleted. They are harmless. To remove them, click *Home > Set Path*, delete those entries, and save |
| The script uses the wrong MTEX copy | Run `rmpref('PAGReconstruction')`, then start the version you want with its `startup_mtex` before running the script |
| *No austenite (FCC) phase recognised* | Copy the exact phase name from the message into `opt.parentPhase` in Section 1. For the BCC phase use `opt.childPhase` |
| *Phase has no indexed pixels* | The map has no retained austenite or no BCC, so this method cannot be used |
| The run stays on one section for a while | Segmentation, cleaning and the hidden-austenite test can each take a minute or more on large maps |
| `l1TVFilter` gives *"Too many input arguments"* in your own scripts | In this MTEX version `l1TVFilter/smooth` does not accept the pixel quality that `EBSD/smooth` passes to it. Use `halfQuadraticFilter`, as this script does |
