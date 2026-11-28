# Projection-domain muscle lesion insertion

Presentation figures for the existing Case A and Case B muscle placements,
showing only projection-domain insertion. The canvas is transparent, labels
are white, and CT image panels remain opaque.

| Figure | Case A | Case B |
| --- | --- | --- |
| Full reconstruction and muscle detail | [Combined](case_a/01_projection_insertion.png) | [Combined](case_b/01_projection_insertion.png) |
| Standalone full reconstruction | [Full image](case_a/02_full_image.png) | [Full image](case_b/02_full_image.png) |
| Standalone muscle detail | [Detail](case_a/03_lesion_detail.png) | [Detail](case_b/03_lesion_detail.png) |

The orange rectangle identifies the lesion bounding box. Each case also has
`qa_dark.png`, an opaque dark-slide preview of its combined figure, and local
`arrays.mat` with the reconstruction, mask, placement, metadata and checks.

## Reconstruction provenance

Case A reuses the selected reconstruction in
`images/case_a_hann_filter/arrays.mat` exactly. Case B reconstructs its unchanged
saved combined projections from `case_b_muscle/arrays.mat` with that experiment's
exact numerical helper. Both use a Hann-windowed ramp with zero cutoff
960 cycles/radian and half amplitude at the grid-derived 480 cycles/radian.
This follows the owner's preferred Case A Hann appearance. Hann trades ringing
for resolution; it does not guarantee lower pixel error. The older hard-cutoff
figures remain unchanged in the original muscle folders.

The displayed result is `FBP(F(H) + F(delta))`, where
`delta = mask .* (lesion - H)`. The source projections, lesion sizes, masks,
placement and geometry are unchanged: 2,000 views at 0.18 degrees, 2,480 detector
elements, 0.35 mm pitch, 750 mm SID, 1,200 mm SDD and 400 mm FOV. Case A retains
the requested one-column net shift to the right of the initial placement.
No baseline restoration, fitted gain, error-map correction or image-domain
insertion panel is used.

Display values are stored values minus an assumed 8192, with window
[-200, 300]. These are not verified HU. Reconstruction calculations retain
the original stored units.

## Validation

Case A's saved healthy image, lesion patch, mask, delta and placement were
checked for exact equality with the current muscle arrays before reuse.
Case B's helper reproduced the original hard-cutoff detail to maximum absolute
difference 1.42e-10 stored units. With Hann, its independent matched-projection
reconstruction agreed within 4.01e-11 and FBP additivity within 5.03e-11 over
the displayed detail. These are consistency checks, not ground-truth errors.

Actual reconstruction-minus-intended-insertion RMSE in stored units:

| Region | Case A | Case B |
| --- | ---: | ---: |
| Lesion mask | 5.9610 | 3.7082 |
| Displayed muscle detail | 8.0888 | 3.6786 |

Full reconstruction arrays are finite. Export checks confirm image values,
black/white compositing accuracy and saved alpha channels. Both combined
figures were visually inspected on dark backgrounds. All 58 pre-existing files
in the insertion, Hann, annotated-original, golden-reference and kernel trees
were verified byte-identical after generation. PNGs and arrays are Git-ignored;
only reproduction code and this report are committed.

From the repository root in MATLAB R2023b:

```matlab
addpath('images/presentation');
render_projection_only('compute'); % Reuse A, reconstruct B, export both
render_projection_only('figures'); % Export only, using this folder's arrays
```

The numerical and transparency helpers are copied to a disposable temporary
directory from existing source/snapshots. The reference code is never edited.
