# Case A registration and preceding algorithm audit

Case A delayed slice 71 was registered to portal-venous (PV) slice 100 at
512 x 512. A separate exploratory 3D run used PV slices 92–108 and DEL slices
63–79 on a 256 x 256 x 17 grid. These are content-matched experiments, not
whole-volume registration in verified DICOM coordinates. Both phases are
post-contrast; this is not a pre-injection versus post-injection validation.

The numerical implementation checks passed **before** Case A registration.
No coding defect requiring a change to `demons_iodine_registration.m` was found.
Its SHA-256 remained
`ed375c02e5421b7694a5e90ce861361f83c24f14840f086e93ade6ab64b4cf8d`.
This establishes the tested software behavior, not clinical/anatomical accuracy.
The contrast-only control exposes a real limitation, described below.

## Audit findings

The function estimates a displacement field with MATLAB `imregdemons`, using
locally normalized feature copies by default. It then resamples the original
moving intensities. The displacement convention is backward sampling:
`registered(x,y,z) = moving(x+dx,y+dy,z+dz)`, with components ordered as columns,
rows, slices. This agrees with the documented
[imregdemons convention](https://www.mathworks.com/help/images/ref/imregdemons.html)
and [imwarp displacement mapping](https://www.mathworks.com/help/images/ref/imwarp.html).
The installed R2023b source/documentation was also inspected.

The [reproduction test](../../tests/audit_demons_registration.m) checks:

- Exact 2D/3D identity, preservation of original intensities when structural
  feature pairs are supplied, and rejection of invalid inputs.
- Signed translations and analytically generated nonlinear motions on
  asymmetric, nonsquare/noncubic phantoms, with known displacement truth.
- Agreement with independently queried `interp2`/`interp3`, full interpolation
  support masks, and NaNs outside that support.
- Exact agreement with a direct MATLAB demons call in intensity mode.
- Jacobian determinants against analytical affine maps, including coupled
  components, and detection of deliberately folded maps in 2D and 3D.

Errors below are measured on the declared informative interior phantom ROIs,
not uninformative background and not patient images:

| Known motion | Median endpoint error | 95th percentile |
| --- | ---: | ---: |
| 2D translation (+4, -3) | 0.080 pixels | 0.327 pixels |
| 2D translation (-3, +2.5) | 0.071 pixels | 0.439 pixels |
| 2D nonlinear | 0.186 pixels | 0.502 pixels |
| 3D translation (+2, -1, +1) | 0.090 voxels | 0.320 voxels |
| 3D nonlinear | 0.115 voxels | 0.391 voxels |

All met the predefined accuracy thresholds. Independent interpolation errors
were at most 2.23e-16; affine Jacobian errors were below 5.45e-15. Known-motion
fields had no detected nonpositive Jacobians.

**Contrast limitation:** adding localized enhancement with zero actual motion
produced a 2.516-pixel 95th-percentile spurious displacement and a 3.100-pixel
maximum. Local normalization therefore does not make demons iodine-invariant.
Supplying independent structural features worked in a controlled synthetic
example; no such contrast-independent paired ground truth is available here.
Neither successful software tests nor reduced intensity mismatch validates
quantitative iodine subtraction in patient data.

Full [audit metrics](../registration_algorithm_audit/audit_metrics.json) are
tracked; the synthetic figure and arrays stay local in that same directory.

## Case A method

PV100 was the highest-scoring match for DEL71 in a scan over all 206 PV slices,
using bright-structure cross-correlation with bounded translations. Visual
inspection supports the correspondence. Different phase coverage was not
stretched to fit. The local 17-slice pairing assumes equal slice ordering and
spacing; absent DICOM positions, this is not a verified spatial correspondence.

Native-resolution correlation estimated a moving-to-fixed translation
`t = [-12.167443, -0.126554]` pixels. Its direction was verified using a known
shift of the actual fixed-image feature copy. This is an image-grid offset;
reconstruction centering/origins can contribute, so it is not a direct measure
of patient motion.

The unchanged default demons function then estimated residual displacement
`u` after this global alignment. For initial image `A(q) = M(q - t)`, the
composed result is

```text
A(x + u(x)) = M(x + u(x) - t)
D_total(x) = u(x) - t
registered(x) = interpolate(original_moving, x + D_total(x))
```

The final image is resampled from the original moving image once, rather than
interpolating an already interpolated output again. Analytic 2D/3D composition
tests and an independent `imwarp` comparison verify this step. No per-pixel
intensity corrections or fitted subtraction baselines are applied. Invalid
samples are NaN. Zero fill is used only outside the initial image support when
estimating registration features; boundary behavior is not anatomical evidence.

Default local settings: iterations `[100 50 25]`, field smoothing 1.5 voxels,
normalization sigma 5 voxels, noise floor 0.03. Three-dimensional smoothing is
in voxel units, hence physically anisotropic on this slab. The only in-plane
resizing is the explicitly labeled 3D experiment, matching the earlier Case B
scope; the main 2D result retains native resolution.

## Results and interpretation

All three stages use identical evaluation support. The 2D intensity/edge ROI
contains 125,681 pixels inside the eroded fixed body. Body and bright-structure
Dice use the common-valid image support. Masks are threshold-based proxies,
not expert anatomical segmentations. Higher Dice is better; lower distance is
better. Phase mismatch includes genuine contrast differences and interpolation
effects, so it is **not ground-truth registration error**.

| 2D measure | Before | Translation only | Translation + demons |
| --- | ---: | ---: | ---: |
| Body Dice | 0.97033 | 0.99634 | 0.99910 |
| Bright-structure Dice | 0.16677 | 0.64099 | 0.69821 |
| Propagated-edge distance, pixels | 6.332 | 2.267 | 1.710 |
| Redetected-edge distance, pixels | 6.332 | 2.107 | 1.291 |
| Phase RMSE, stored units | 173.117 | 88.501 | 71.787 |
| Phase MAE, stored units | 75.626 | 31.182 | 22.369 |

The translation accounts for most of the improvement. The local deformation
improves these measures further. Full-resolution body and spine alignment look
better in the overlays; differences remain in bowel and enhancing structures.
The bright-structure proxy includes enhancement and is not contrast-invariant.

No nonpositive finite-difference Jacobians were detected. However, positive
Jacobians do not prove globally invertible or anatomically correct registration.
The 2D minimum is 0.03059 outside the body evaluation ROI; within the ROI the
minimum is 0.18775, and one pixel is below 0.2. The body's 1st–99th percentile
range is 0.62246–1.38779. Forward/reverse composition disagreement has median
0.479 pixels, 95th percentile 2.066 pixels, and maximum 6.142 pixels. This
indicates residual local uncertainty; it is not a measured truth error.

The local 3D slab has body Dice 0.97056 → 0.99613 → 0.99727, bright-structure
Dice 0.16210 → 0.62063 → 0.65814, and phase RMSE
158.062 → 93.415 → 79.922 stored units across the same 409,326-voxel ROI.
Its minimum Jacobian is 0.19574 globally and 0.48132 in the body ROI, with no
detected folds. The 95th percentile absolute residual slice displacement is
1.177 slices; absent slice-position metadata, this must not be converted into
a claimed physical displacement or used to establish slice-level truth.

The result supports improved image alignment in this bounded test. It does not
establish whole-volume accuracy, deformation accuracy at every structure, or
validity for quantitative iodine measurements. Those require verified geometry
and independent anatomical correspondence, ideally landmarks/segmentations and
actual pre/post-injection data. Retain the translation-only result when assessing
whether local warping is appropriate for a downstream measurement.

## Local outputs and reproduction

- `01_registration_comparison.png`: fixed PV, original DEL, registered DEL,
  and before/translation/final overlays.
- `02_phase_subtractions.png`: DEL minus PV at each stage on identical valid
  support, displayed at ±200 stored units.
- `03_deformation_checks.png`: total/residual displacement, Jacobian,
  forward/reverse disagreement, evaluation ROI and residual vectors.
- `04_local_slab.png`: central slice and overlays from the separate 3D run.
- `registration_arrays.mat`: input slices/slabs, original-intensity registered
  outputs, initial/residual/composed fields, masks, reverse run and diagnostics.
- [05_metrics.json](05_metrics.json): aggregate metrics and assumptions.

CT previews use `stored - 8192`, window `[-200,300]`, with the offset explicitly
labeled as assumed. This display conversion is not HU calibration and never
changes the stored/registered arrays or metrics. File lengths support big-endian
uint16 reading; the earlier float32 description conflicts with two bytes per
voxel. FOV is reported as 400 mm. Reported 3 mm slice thickness does not establish
inter-slice spacing. No DICOM origins/directions or raw HU conversion are present.

Run from the repository root with MATLAB and Image Processing Toolbox:

```matlab
addpath('tests');
audit_demons_registration('compute');
audit_demons_registration('metrics');
addpath('images/registration_case_a_del_to_pv');
validate_case_a_registration('compute');
validate_case_a_registration('metrics');
```

Tested on MATLAB R2023b Update 11, CPU. MATLAB emitted a colorbar-listener warning
while rendering the deformation figure; all four exported figures were inspected
and their axes/colorbars were intact. Numerical checks completed successfully.

All PNG/MAT destinations were checked against `.gitignore` before generation.
Only reproduction code and aggregate reports are committed; no new patient
images or arrays are tracked or pushed. All 133 pre-existing files in the
preservation inventory, including `li_fbp/`, kernels, raw data and prior results,
were verified byte-for-byte unchanged.
