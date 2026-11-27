# Presentation images — start here

The current insertion figures are in **case_a_muscle** and **case_b_muscle**.
Both use the owner's marked muscle regions, the same source lesion, and the
selected grid-bandwidth reconstruction. Figure titles describe the images
without comparing them with earlier artifact-heavy reconstructions.

| Folder | Contents |
| --- | --- |
| [01_originals](01_originals/) | Clean Case A/B PV and DEL slices, the source lesion, and the earlier Case A annotation copy |
| [Case A muscle insertion](02_insertions/case_a_muscle/) | Placement overview, healthy reconstruction, insertion comparisons, errors, and lesion source/mask |
| [Case B muscle insertion](02_insertions/case_b_muscle/) | The same five panels for Case B |
| [03_registration](03_registration/) | Existing audited registration panels for both cases |
| [04_projections](04_projections/case_b_del_slice071/) | Eight Case B projection profiles at 45-degree intervals, overview, and sinogram |

The old `02_insertions/case_b_existing_placement/` folder is retained as a
historical experiment. Its location is not the current muscle target. The
owner-pasted `02_insertions/direct_reference_case_b_del_slice071/` reference
folder also remains untouched. Use the two **muscle** folders for presentations.

## Originals and target annotations

- [Case A DEL slice 71 — clean](01_originals/case_a_del_slice071.png)
- [Case B DEL slice 71 — clean](01_originals/case_b_del_slice071.png)
- [Case A PV slice 100](01_originals/case_a_pv_slice100.png)
- [Case B PV slice 91](01_originals/case_b_pv_slice091.png)
- [Case A owner's annotated original](../original_case_a/original_case_a_del_slice071.png)
- [Case B owner's annotated original](../original_case_a/original_case_b_del_slice071.png)
- [Source lesion PNG](01_originals/lesion_case_a_s13_i137_del.png)

The owner's annotated originals are preserved byte-for-byte. Reconstructions
read the clean raw scans, never the drawn-on PNG pixels.

## Muscle placement and lesion size

| Case | Selected muscle region, as viewed in the PNG | Geometric scale | Patch rows | Patch columns | Inserted mask pixels |
| --- | --- | ---: | --- | --- | ---: |
| A | Right side-wall strip | 95% | 230–247 | 440–458 | 215 |
| B | Left posterior marked muscle | 100% | 353–370 | 232–250 | 246 |

Coordinates are MATLAB one-based display coordinates: row is vertical and
column is horizontal. Patch ranges include background padding; only nonzero
mask pixels replace healthy tissue. These are display-side descriptions,
not patient-side labels inferred from unavailable DICOM orientation.

Both use `S13_I137_DEL_19x18.raw` from the Case A lesion source directory.
The source is 18 rows by 19 columns, with 246 nonzero pixels. Its original
file remains unchanged. The original lesion fits Case B without resampling.
For the selected Case A interior region, no integer translation contained the
whole native mask; 95% was the first fitting scale when testing 100%, 95%, ...
in descending order. The current Case A patch is one column right of the initial
fit, following the owner's request to move it two columns left of the previous
three-column-right placement. Its vertical position and size are unchanged.
208 of its 215 mask pixels (96.74%) remain inside the original manual placement
ROI; seven extend beyond it. Case B remains fully contained in its placement ROI.
Earlier Case A figures and arrays are preserved in the local
[initial placement archive](../presentation_archive/case_a_muscle_before_right3_20261126/)
and [three-column-right archive](../presentation_archive/case_a_muscle_before_left2_20261126/).

Case A uses uniform scaling in both directions, with no rotation or cropping.
Bilinear antialiasing resamples the lesion intensities; normalization by the
resampled foreground mask excludes zero padding from intensity averages.
The output mask uses nearest-neighbor sampling. The small scale change still
has an 18-by-19 padded output matrix because dimensions round upward; its
foreground mask is smaller. Source spacing is unknown, so the scale describes
pixel geometry, not a verified physical tumor size.

The cyan outlines in the placement panels are manually selected interior
placement regions informed by the owner's marks and the clean slices. They
are not independent anatomical segmentations. Orange outlines show the actual
inserted masks. The original Case A outline is retained so the requested shift
is visible; the reported containment check is false for this translated mask.
ROI overlap does not establish anatomical muscle containment.

## Figures in each muscle folder

| File | Panels |
| --- | --- |
| `00_muscle_placement.png` | Full healthy image and target, muscle close-up before insertion, direct insertion close-up |
| `01_healthy_input_reconstruction_error.png` | Input image, reconstructed image, signed reconstruction error |
| `02_insertion_comparison.png` | Two columns: direct image replacement on the left, projection insertion + FBP on the right; full images above and lesion details below |
| `03_insertion_errors.png` | Projection reconstruction minus direct insertion, its lesion detail, incremental lesion error, matched-method residual |
| `04_lesion_source_and_mask.png` | Source lesion, patch used for this case, insertion mask |

Quick links: [Case A comparison](02_insertions/case_a_muscle/02_insertion_comparison.png),
[Case B comparison](02_insertions/case_b_muscle/02_insertion_comparison.png),
[Case A placement](02_insertions/case_a_muscle/00_muscle_placement.png),
[Case B placement](02_insertions/case_b_muscle/00_muscle_placement.png).

The comparison uses direct replacement as the image-domain result; its two
image-domain-plus-FBP panels have been removed. The saved matched reconstruction
remains a numerical validation diagnostic, including its residual in the error
figure. This layout change reuses the saved arrays without rerunning projection
or reconstruction. Previous comparison figures are preserved in the local
[six-panel archive](../presentation_archive/insertion_comparison_before_two_columns_20261126/).

## Computation and error interpretation

For healthy image `H`, absolute lesion values `L`, and lesion mask `M`, the
replacement difference is `delta = M .* (L - H)`. Direct image insertion is
`I = H + delta`. Healthy pixels outside the mask stay exactly unchanged.
Within each case, both methods use exactly the same patch, mask, and delta.

With forward projector `F` and filtered backprojector `R`:

- Projection-domain reconstruction: `P = R(F(H) + F(delta))`.
- Matched image-domain reconstruction: `C = R(F(I))`, with `F(I)` computed independently.
- Direct replacement: `I`, without projection/reconstruction.

The forward model is the previously validated cubic sampled-ray integration
based on the professor's reference, with four exterior zero samples and bounded
midpoint integration. The FBP uses the previously validated normalized detector
interpolation and complete filtered-convolution domain. The ramp cutoff is
`SID/(2*dx) = 480 cycles/radian`, where `dx = 400/512 mm`. This is the same
**grid-derived bandwidth** selected in the owner's reference panels. Scanner
geometry remains 2000 views, 2480 physical detector elements, 0.35 mm detector
pitch, 750 mm SID, 1200 mm SDD, and 400 mm FOV.

Case A's healthy image was freshly projected and reconstructed. Case B's healthy
projections and selected grid-bandwidth reconstruction were reused after exact
raw-slice equality checking. The canonical arrays match the owner's pasted
reference file byte-for-byte. Both new lesion deltas and both combined image
inputs were freshly projected, followed by fresh insertion reconstructions.
The validated numerical helper bodies are reused directly; `li_fbp/` is not edited.

No baseline correction, source-error subtraction, fitted gain/offset, or
post-reconstruction denoising is applied. The healthy reconstruction is used
only as a diagnostic reference for measuring the reconstructed lesion change.

| Error, in stored pixel units | Case A | Case B |
| --- | ---: | ---: |
| Healthy reconstruction RMSE, all pixels | 65.16995 | 64.85631 |
| Healthy reconstruction RMSE, central radius 150 mm | 4.28997 | 4.56963 |
| Projection reconstruction minus direct insertion RMSE, lesion mask | 5.06115 | 3.57958 |
| Incremental lesion error RMSE, lesion mask | 3.18346 | 3.22202 |
| Maximum absolute difference after matched reconstruction, all pixels | 3.64e-11 | 5.46e-11 |

`P - I` includes reconstruction error; `P - C` tests agreement between the two
insertion routes after the same reconstruction. Their near machine-precision
agreement does not mean reconstruction is identical to the input. The
incremental diagnostic is `(P - R(F(H))) - delta`; it is not used to modify any
reconstruction. All-pixel errors include image boundaries and exterior regions;
local and central-region errors are reported separately rather than hidden.
Error-map color limits are fixed for comparison and can saturate; the saved
arrays and metrics contain the full, unclipped errors.

Additional checks passed: forward-projection linearity (relative L2 below
4e-17), FBP additivity (maximum absolute residual below 7.3e-11), unchanged pixels
outside the insertion mask, exact replacement values, finite arrays, and finer
ray-integration checks at 17 angles (relative L2 below 1.7e-7). Full aggregate
statistics, source hashes, placement coordinates, scale attempts, and checks
are in [metrics.json](metrics.json).

Each case's local `arrays.mat` contains the clean input, direct insertion,
lesion patch/mask/delta, placement ROI, all four sinograms, reconstructions,
signed pixel errors, and numerical helper snapshots. All image/mask arrays use
display orientation. The `grid` structure holds the displayed reconstructions
and error maps; sinograms use views by detector elements.

## Registration and projection figures

Registration presentation figures in [Case A](03_registration/case_a/)
and [Case B](03_registration/case_b/) now have transparent figure backgrounds
and white titles/colorbar labels for dark slides. Image panels remain opaque,
including black support for invalid samples. Display windows and numerical results are retained from the saved registration exports.
The original source figures and arrays remain byte-identical; prior presentation
PNGs are preserved in the local
[white-background archive](../presentation_archive/registration_white_background_20261127/).
All seven alpha channels and dark-background previews were checked. MATLAB R2023b
emitted colorbar listener warnings while laying out two figures; export completed,
compositing assertions passed, and their colorbars were visually verified.
Case B's comparison now places the final PV-green / registered-DEL-magenta
alignment overlay in panel six, matching Case A's final overlay. Its bottom row
is before registration, grayscale PV reference, and after demons. Case B has no
separate translation-only result. The former panel-six displacement magnitude
is saved separately as `case_b/04_displacement_magnitude.png`; blue/purple means
smaller sampling offsets and yellow means larger offsets, measured in pixels.
This is displacement, not an error map or CT intensity. Both new exports were
visually checked; the other presentation figures and saved registration arrays
remain byte-identical. The previous comparison is archived under
`images/presentation_archive/case_b_before_overlay_panel6_20261127/`.
Use `prepare_originals_registration('case_b_comparison')` to regenerate only
this comparison and its displacement diagnostic from saved arrays.

The earlier audit found no implementation defect requiring a Case B rerun.
Contrast sensitivity remains a limitation; PV and DEL are both post-contrast,
and local slab spatial correspondence is not verified from DICOM metadata.
See the [Case A/audit report](../registration_case_a_del_to_pv/README.md) and
[Case B report](../registration_case_b_del_to_pv/README.md).

The [eight-angle overview](04_projections/case_b_del_slice071/00_eight_angles.png)
and [sinogram](04_projections/case_b_del_slice071/09_sinogram.png) are unchanged.
Individual profiles cover 0, 45, 90, 135, 180, 225, 270, and 315 degrees. This is a
2D fan-beam slice model: each angle produces a 1D detector profile, not a 2D
radiograph. Units are stored pixel units times mm. The profiles previously
matched the corresponding full-sinogram rows exactly.

## Display, privacy, and reproduction

All five PNG figures in each muscle folder have transparent figure backgrounds
and white titles, annotations, and colorbar labels for dark slides. Image panels,
including black CT backgrounds, white anatomy, masks, and error maps, stay opaque.
The comparison retains its two-column layout. The previous white-background
figures are preserved in the local
[white-background archive](../presentation_archive/muscle_figures_white_background_20261126/).

The exporter renders a fixed canvas against black and white to recover alpha
coverage with antialiased text, then writes a PNG alpha channel. This avoids the
[raster transparency limitation of MATLAB exportgraphics](https://www.mathworks.com/help/matlab/creating_plots/saving-your-work.html).
Both background composites are checked before saving, and saved alpha is verified
on readback. All ten figures were inspected on dark/checkerboard previews; saved
numerical arrays and placement files remain byte-identical. This is a figure
export change only; numerical metrics retain their original computation hashes.

CT displays use the uniform assumed shift `stored - 8192` and window
`[-200,300]`. This is **not confirmed HU calibration**; numerical projections,
reconstructions, and errors retain stored units. Raw decoding remains the
previously inferred big-endian uint16. Display scaling does not change arrays.

Original research inputs/results, owner annotations, `li_fbp/`, and C++/CUDA
kernels are preserved. PNGs, masks, sinograms, and MAT outputs stay local and
Git-ignored; only reproduction code and aggregate reports are committed.

From the repository root, using MATLAB R2023b with Image Processing Toolbox
and the existing local raw scans and validated reference arrays:

```matlab
addpath('images/presentation');
prepare_originals_registration('registration'); % Transparent registration figures from saved arrays
insert_muscle_lesions('compute');       % Both cases: placement, projections, FBP, figures
insert_muscle_lesions('metrics');       % Update the aggregate report
```

Use `insert_muscle_lesions('compute','a')` or `'b'` for one case.
`insert_muscle_lesions('placement')` exports only fit previews.
`insert_muscle_lesions('figures')` regenerates figures from saved arrays without
recomputing or modifying numerical data. The existing entry point
`prepare_reconstruction_projections('reconstruction')` now computes both muscle
cases; its `'figures'` and `'metrics'` stages route to the same current workflow.
Its `'projections'` stage retains the eight-angle exporter.
