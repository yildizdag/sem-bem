# Integrated composite plates

Run from the repository root in MATLAB R2024b.

```matlab
addpath composite validation
main_skew30CompPlateFSILobatto                         % default mesh with figures
r = main_skew30CompPlateFSILobatto('skewComp_30_10x10_',false);
disp([r.freqHz(1:8), r.wfreq2(1:8)])                  % dry and wet Hz
results = validatePlateLobatto();                      % all six cases
```

Each main accepts a file prefix, plot flag, Lobatto point count per direction
(default 5) and dry mode count (default 128). Bare prefixes resolve under
`composite/geometry`. Include the trailing underscore. Explicit paths resolve
from the current folder or may be absolute. With no output, plotting defaults
to on. With an output, use `r.uModes*r.wetV` for physical wet modes.

Use the original ten-file layout with the plate at z = 0, free surface at
z = 2 and original panel orientations. Patch 1 is the clamped plate, patch 2
its matching wetted face, and patches 3–10 the rigid tank. Refine 1 and 2
together. Rigid patches may have different edge divisions. All four plate
edges are clamped by connectivity. Each main retains its original layup,
so these results are mesh comparisons within cases.

## MATLAB checks

First wet frequency in Hz with 128 dry modes and 5 Lobatto points.

| Case | 5×5 | 6×6 | 10×10 | 15×15 |
|---|---:|---:|---:|---:|
| skew0 | 8.853155 | — | 8.850942 | 8.850599 |
| skew30 | 13.622939 | — | 13.620285 | 13.619955 |
| skew45 | 16.264054 | 16.264523 | — | — |
| trap02 | 20.084655 | 20.084316 | — | — |
| trap04 | 19.262291 | — | 19.260273 | 19.259687 |
| trap06 | 12.346130 | 12.345955 | — | — |

The validation function creates temporary 6×6 inputs by inserting a midpoint
knot in both directions of patches 1 and 2. Other meshes are supplied files.
Each results row contains element count, first dry frequency and first eight
wet frequencies. The 2% mesh-change threshold is a regression guard.
These checks establish numerical consistency. Independent physical benchmarks
and convergence of the rigid tank mesh remain untested.
