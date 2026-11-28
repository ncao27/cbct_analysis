# Image registration presentation figures

Use **01_registration_workflow.png** for a two-panel comparison: before and
after registration. The intermediate translation panel and its uniform-arrow
diagram have been removed. The final saved result still includes global
initialization plus local demons refinement; this is a presentation change only.
Small motion diagrams show offset contours and a smoothly deformed grid with
spatially varying arrows. These diagrams are schematic,
not measured patient displacement fields. Real Case A overlays illustrate these
stages, but the figure contains no case-specific shift, pixel metrics, or
performance takeaway. **02_case_comparison.png** retains the separate quantitative
comparison of both cases without presenting Case B as a uniformly successful result.

The workflow figure is 3600 × 1800 pixels (2:1), with square CT panels that
preserve anatomy proportions. The companion comparison remains 3200 × 1800
pixels (16:9). The main PNGs have transparent
backgrounds and light text for dark slides; `_dark.png` versions have a dark
background already applied. CT panels remain opaque. `qa/` contains reduced
dark previews. All images are local and Git-ignored.

For independent placement on a slide, use **03_before_registration.png** and
**04_after_registration.png**. Each is 1080 × 1404 pixels and retains its panel
title, CT image, caption, and motion diagram. These are exact RGBA crops of the
combined workflow, with transparent margins and white/light text. Matching
`_dark.png` files are available. Both exports were visually checked, their saved
pixels and alpha match the source crops exactly, and all crop edges have clear
margins. The combined figure and other existing figures remain byte-identical.

## Suggested explanation

“We select a fixed reference and a moving scan. Translation shifts the whole
image together. Demons estimates smooth, locally varying displacements and
warps the moving scan to the reference.
In this example, green represents portal venous and magenta represents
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

Use `render_registration_explainer('workflow')` to regenerate only the general
workflow PNGs, standalone panels, and previews. Use
`render_registration_explainer('panels')` to export only the standalone panels
from the existing workflow PNG without re-rendering it or loading patient arrays.
The earlier case-specific workflow is preserved in
`images/presentation_archive/registration_workflow_before_generalization_20261127/`.
The version before adding the motion diagrams is preserved in
`images/presentation_archive/registration_workflow_before_motion_diagrams_20261127/`.
The previous 16:9 workflow is preserved in
`images/presentation_archive/registration_workflow_before_wider_layout_20261127/`.
The previous three-panel workflow is preserved in
`images/presentation_archive/registration_workflow_before_two_panels_20261127/`.

The [renderer](../../render_registration_explainer.m) reads saved arrays and
their saved metrics. It does not run or alter registration. All overlays use
the full slices and the same stored-value-minus-8192 display mapping with
window [-200, 300]; this is not confirmed HU calibration. Case A's final values
were sampled from the original DEL image with the composed transformation;
the sequential panels explain the stages, not repeated resampling of the output.

The wider workflow was visually inspected at 1600 × 800; the companion was
inspected at 1600 × 900. Exports passed alpha and
black/white compositing checks, and the final PNG dimensions were verified.
SHA-256 checks confirmed both source MAT files and all presentation figures
outside the requested workflow revision stayed byte-identical. The source
algorithm, numerical arrays, original images, and companion comparison are unchanged.
