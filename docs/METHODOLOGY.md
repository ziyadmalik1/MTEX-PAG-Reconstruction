# Methodology

## What the script does

1. **Import.** Reads the CTF file and identifies FCC and BCC from the space group
   (225 and 229), or from the phase name and lattice parameter if it is missing.
2. **Segmentation (3°).** Divides the map into small pieces of uniform orientation.
3. **Orientation relationship (OR).** Uses ideal Kurdjumov-Sachs (KS) by default and
   reports how well KS, Greninger-Troiano (GT), Nishiyama-Wassermann (NW) and a fitted
   OR match the measured FCC/BCC boundaries.
4. **Growth.** Each austenite piece votes on the parent orientation of the BCC pieces
   it touches (MTEX `calcGBVotes` with `'p2c'`). The most certain assignments are
   accepted first, with minimum probabilities of 0.8, 0.6, 0.4, 0.2, 0 and 0.
5. **Merging (5°).** Joins touching parent pieces with similar orientations, then
   absorbs enclosed islands below 50 pixels.
6. **Cleaning.** Fills missing pixels inside grains and reduces noise with
   `halfQuadraticFilter`, which preserves sharp steps.
7. **Final segmentation (5°)** and measurement.

## Decisions and the reasons for them

### The fit after merging is not an error measure

MTEX reports a *fit*: the angle between a BCC pixel and the nearest variant of its
parent. It rises sharply at the merging step, which can look like a failure. It is not.

Before merging, every BCC piece has a parent calculated from its own orientation, so the
fit is close to zero by construction. After merging, the piece is compared with the
average of the whole grain, and the true mismatch becomes visible. Most of that mismatch
is the difference between the ideal OR and the real one, plus bending of the crystal.

The test on an artificial map shows this. The map was made with the GT relationship and
reconstructed with KS. The median fit rose from 0.35° to 2.8° on merging, although about
99% of pixels were in the correct grain. With the correct OR it rose only to 0.65°.

### Accuracy is tested with hidden austenite

The script hides about 20% of the measured austenite, in squares of 25 pixels, and
repeats the reconstruction without it. Each hidden pixel is then compared with the
prediction from the nearest reconstructed BCC pixel. The hidden measurements are not used
in the reconstruction, so this is an independent check. With KS, merging normally
*reduces* this error, because averaging over many variants cancels the error of the OR.

Two limits: the test only covers places where austenite was retained, and it tests
orientations, not the exact position of grain boundaries.

### Merge angle

Below about 4° the parent pieces remain fragmented, because the KS error scatters their
orientations by a few degrees. Between about 5° and 7.5° the number of large grains
hardly changes. The default is 5°, the lower end of this range, because larger angles
can join neighbouring grains that are genuinely different. Every run prints this
comparison for its own map.

### Fitted OR

Calling MTEX `calcParent2Child` without options can give a poor result for partly
transformed maps. It averages a fit of the FCC/BCC boundaries with a separate fit of the
BCC/BCC boundaries, and the two can be different but equivalent descriptions of the same
OR, whose average is meaningless. This script uses only the FCC/BCC boundaries (option
`'p2c'`). It accepts the fit only if it lies within 6° of KS and matches the boundaries
better than KS does. Otherwise it returns to KS with a warning.

KS remains the default, so that specimens are compared on the same basis. If the quality
check *OR misfit above best candidate* says `REVIEW`, repeat the run with
`orMode = 'refine'` and report whether the grain size changes.

### Orientation used for the final map

After merging, MTEX gives all reconstructed pixels of a grain one average orientation,
while retained austenite keeps its measured one. In a bent grain the two differ by
several degrees, and segmenting again creates many false grains. Here the merged grains
decide which pixels belong together, but each pixel keeps the orientation of its own
piece. This was chosen because it recovered the known structure of a strongly bent
artificial map better, not because of its effect on any grain size.

### Missing pixels

Missing pixels inside a grain are filled from that grain. Gaps too large to be enclosed
by the segmentation stay empty. `Grains.csv` lists, for each grain, the percentage of
pixels that were measured as austenite, reconstructed from BCC, or filled. Treat grains
that are mostly filled with caution.

### Twins

Annealing twins split an austenite grain into parts with a Σ3 misorientation. Standard
grain size practice usually ignores twin boundaries, but many EBSD studies count twins as
grains. The choice can change the mean greatly, so both results are always reported. Two
grains are treated as twins if more than half of their shared boundary is within 5° of Σ3.

Some Σ3 boundaries may be errors, because a KS variant can fit both a grain and its
twin. The hidden-austenite table gives the share of pixels with a twin-related error.

### Grains cut by the map edge

Their full size is unknown, so they are excluded. Large grains are cut more often, so the
mean of the remaining grains is too small. `EdgeCorrectedMean_um` weights each grain by
the inverse of the chance that a grain of its width and height lies fully inside the map
(Miles-Lantuéjoul correction). It becomes unreliable when the largest grains are a large
fraction of the map size. The real solution is a larger map, or several maps.

## Limitations

- Sizes are measured on a 2D section. They are not 3D grain diameters.
- The method assumes that all BCC formed from the neighbouring austenite.
- Retained austenite may have rotated during transformation or deformation.
- One OR is used for the whole map.
- Boundaries between reconstructed grains follow the BCC pieces, so their position is
  uncertain by about the width of one piece.
- The standard error describes only the scatter between grains in this map. It does not
  include differences between areas or specimens, or errors of the method. Twins from one
  parent are also not independent grains.
- Grains below 50 pixels are ignored. Compare specimens at the same step size, or
  rescale this limit.
- The quality limits are practical guides chosen for this script, not standards.
- The X and Y directions depend on how the specimen was mounted and on the acquisition
  software. Compare the raw IPF maps with AZtec before interpreting texture.
- Only square-grid CTF maps have been tested.
