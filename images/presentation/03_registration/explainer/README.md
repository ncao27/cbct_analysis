# Image registration presentation figures

Use **01_registration_workflow.png** to explain the process. It shows the real
Case A overlays before registration, after whole-image translation, and after
local demons refinement. **02_case_comparison.png** compares both cases without
presenting Case B as a uniformly successful result.

Both figures are 3200 × 1800 pixels (16:9). The main PNGs have transparent
backgrounds and light text for dark slides; `_dark.png` versions have a dark
background already applied. CT panels remain opaque. `qa/` contains reduced
dark previews. All images are local and Git-ignored.

## Suggested explanation

“We keep the portal venous image fixed and align the delayed image to it.
For Case A, we first correct a large whole-image shift, then use demons to
refine local alignment. Green represents portal venous and magenta represents
delayed. Similar displayed intensities combine into gray or white, although
color differences can remain because contrast enhancement differs by phase.”

“Case A benefits strongly from the initial translation. Case B already starts
closer and has a smaller, mixed improvement. The remaining differences cannot
all be attributed to either motion or contrast from this overlay alone.”

## What the measurements mean

| Case / stage | Propagated-edge distance (pixels) | Re-detected-edge distance (pixels) |
| --- | ---: | ---: |
| A: before | 6.332335 | 6.332335 |
| A: translation only | 2.267106 | 2.107495 |
| A: translation + demons | 1.709690 | 1.290931 |
| B: before | 1.721577 | 1.721577 |
| B: demons | 1.406336 | 1.938095 |

Propagated edges are extracted from the original moving image and warped using
the registration field. Re-detected edges are extracted again from the warped
image, so interpolation and contrast can affect this measure. Both are structural
proxies, not landmark errors or proof of anatomical accuracy.

Case A's initial translation has magnitude 12.168 pixels. Its overall
propagated-edge distance falls 73.0%; after translation, demons adds a 24.6%
reduction relative to the translation-only value. Case B's propagated-edge
distance falls 18.3%, while its re-detected-edge distance worsens. These are
within-case changes; evaluation masks differ between cases. Do not describe the
73% reduction as the isolated effect of demons.

These are content-matched 2D PV/DEL pairs, not pre-injection/post-injection data.
The whole-image measurements do not establish accuracy at the muscle lesion
site. The existing reports describe the missing DICOM spatial metadata and
other limitations: [Case A](../../../registration_case_a_del_to_pv/README.md),
[Case B](../../../registration_case_b_del_to_pv/README.md).

## Reproduction and checks

From the repository root in MATLAB:

```matlab
addpath('images/presentation');
render_registration_explainer;
```

The [renderer](../../render_registration_explainer.m) reads saved arrays and
their saved metrics. It does not run or alter registration. All overlays use
the full slices and the same stored-value-minus-8192 display mapping with
window [-200, 300]; this is not confirmed HU calibration. Case A's final values
were sampled from the original DEL image with the composed transformation;
the sequential panels explain the stages, not repeated resampling of the output.

Both figures were visually inspected at 1600 × 900. Exports passed alpha and
black/white compositing checks, and the final PNG dimensions were verified.
SHA-256 checks confirmed both source MAT files and all pre-existing registration
presentation PNGs stayed byte-identical. The source algorithm, numerical arrays,
original images, and existing presentation figures were not changed.
