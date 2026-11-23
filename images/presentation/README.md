# Presentation images — start here

This folder collects the current presentation material in four sections.
There are **30 PNGs**. Earlier result directories remain intact for provenance.
The old erroneous reconstruction panels are excluded from this set.

| Folder | Contents |
| --- | --- |
| [01_originals](01_originals/) | Clean Case A/B PV and DEL slices, the original lesion patch, and a separate copy of the owner's Case A muscle annotations |
| [02_insertions](02_insertions/case_b_existing_placement/) | Case B's existing insertion, corrected reconstruction comparisons, error maps and lesion source/mask |
| [03_registration](03_registration/) | Existing registration panels for both cases, including phase subtractions and local 3D results |
| [04_projections](04_projections/case_b_del_slice071/) | Eight Case B projection profiles at 45-degree intervals, a combined overview and a sinogram |

## Originals and muscle locations

- [Case A delayed slice 71 — clean original](01_originals/case_a_del_slice071.png)
- [Case A delayed slice 71 — owner's muscle annotations](01_originals/case_a_del_slice071_muscle_annotations.png)
- [Case A portal-venous slice 100](01_originals/case_a_pv_slice100.png)
- [Case B delayed slice 71 — ready to annotate](01_originals/case_b_del_slice071.png)
- [Case B portal-venous slice 91](01_originals/case_b_pv_slice091.png)
- [Original segmented lesion: Case A S13 I137 DEL](01_originals/lesion_case_a_s13_i137_del.png)

The project targets **muscle metastases**. The owner identified the marked
bilateral body-wall muscle strips in Case A as intended targets. Those markings
are preserved, not treated as a generated segmentation. The original annotated
file also remains unchanged in `images/original_case_a/`.

**Location changes and new insertions are deferred at the owner's request.**
Only Case B had an existing insertion experiment. Its placement remains
illustrative and is not an approved muscle target. No Case A insertion was
created and no Case B lesion was moved. Both await location instructions.

## Insertion comparisons and errors

Start with the corrected reference-bandwidth figures:

- [Healthy input, corrected reconstruction, and error](02_insertions/case_b_existing_placement/01_healthy_input_reconstruction_error.png)
- [Image-domain/projection-domain insertion comparison](02_insertions/case_b_existing_placement/02_insertion_comparison.png)
- [Insertion error maps](02_insertions/case_b_existing_placement/03_insertion_errors.png)
- [Lesion source and mask, enlarged for slides](02_insertions/case_b_existing_placement/04_lesion_source_and_mask.png)

The insertion comparison shows direct image replacement, projection insertion
followed by FBP, and image replacement followed by the same projection/FBP
pipeline. The bottom row zooms into the existing lesion location. No old
artifact-heavy reconstruction appears as a comparison panel.

The primary figures retain the corrected FBP's reference ramp bandwidth. This
is the numerically corrected result, not the original buggy reconstruction.
The [optional grid-bandwidth folder](02_insertions/case_b_existing_placement/grid_bandwidth_optional/)
contains the same three comparison/error layouts for the smoother bandwidth
alternative. Its different resolution/error tradeoff remains explicit:

| RMSE, stored units | Corrected reference bandwidth | Grid bandwidth |
| --- | ---: | ---: |
| Healthy reconstruction, all pixels | 21.97551 | 64.85631 |
| Projection insertion vs direct replacement, lesion mask | 20.26008 | 15.33304 |
| Reconstructed lesion change vs intended change, lesion mask | 2.72620 | 16.23050 |

Errors have distinct meanings. Projection reconstruction minus direct image
replacement includes reconstruction error. Comparing the two methods after
matched reconstruction tests numerical equivalence: the maximum difference is
below 1e-6 stored units for both bandwidths. The incremental lesion error is
`(inserted reconstruction - healthy reconstruction) - intended lesion change`;
this is a diagnostic difference, not a correction applied to an image.

The arrays and signed pixel errors are in
`02_insertions/case_b_existing_placement/arrays.mat`, in display orientation
(row vertical, column horizontal). [metrics.json](metrics.json) contains
aggregate errors and provenance. All insertion arrays were reused from the
[corrected numerical validation](../direct_reference_case_b_del_slice071/README.md);
only layouts and summaries changed.

## Registration for both cases

- [Case A main comparison](03_registration/case_a/01_registration_comparison.png)
- [Case A phase subtractions](03_registration/case_a/02_phase_subtractions.png)
- [Case A deformation checks](03_registration/case_a/03_deformation_checks.png)
- [Case A local 3D slab](03_registration/case_a/04_local_slab.png)
- [Case B main comparison](03_registration/case_b/01_registration_comparison.png)
- [Case B phase subtractions](03_registration/case_b/02_phase_subtractions.png)
- [Case B local slab and known-motion control](03_registration/case_b/03_local_slab_and_motion_control.png)

These are byte-for-byte copies of the existing panels. Case B uses its
previously prepared [-200,300] display-window previews. The algorithm audit
found no implementation defect and did not modify `demons_iodine_registration.m`,
so no Case B correction was necessary. The audit still found sensitivity to
contrast-only changes; improved alignment does not establish anatomical truth.
Both PV and DEL are post-contrast, and the 3D examples are local slabs with
unverified DICOM spatial correspondence. Phase subtraction includes real
contrast differences. Details remain in the
[Case A/audit report](../registration_case_a_del_to_pv/README.md) and
[Case B report](../registration_case_b_del_to_pv/README.md).

## Projections every 45 degrees

Open the [eight-angle overview](04_projections/case_b_del_slice071/00_eight_angles.png)
or the [full sinogram](04_projections/case_b_del_slice071/09_sinogram.png).
Individual files are `projection_000deg.png`, `projection_045deg.png`,
`projection_090deg.png`, `projection_135deg.png`, `projection_180deg.png`,
`projection_225deg.png`, `projection_270deg.png`, and `projection_315deg.png`.

The existing model is a **2D slice fan-beam projector**, so each angle produces
a 1D detector profile, not a 2D detector radiograph. These eight profiles were
freshly computed from the original Case B DEL71 image with the validated cubic
sampled-ray projector. They match the saved validated projections exactly
(maximum difference 0). They are views 1, 251, ..., 1751 of the unchanged
2000-view geometry. A 360-degree profile would duplicate 0 degrees.

All profile plots share the same axes and scale. Projection units are stored
pixel units times mm, without an invented offset, fitted gain, or baseline
subtraction. The sinogram reuses the saved complete 2000-view result and marks
the eight requested rows. `profiles.mat` stores the new eight profiles, detector
angles, view indices, geometry, and the projector helper snapshot.

## Display, preservation and reproduction

CT previews use the assumed display shift `stored - 8192` with window
`[-200,300]`; this is **not confirmed HU calibration**. The clean patient PNGs
are native 512 x 512, with no registration or inserted lesions. The lesion PNG
is 19 columns x 18 rows, with unknown physical pixel spacing. PNGs are display
previews; numerical values remain in the original raw/MAT data.

The existing reconstruction and registration data were not overwritten.
All 120 pre-existing files in the preservation inventory, excluding the
intentional `AGENTS.md` guidance update, were verified unchanged. All 30 PNGs
and two MAT outputs in this folder are Git-ignored. Code and aggregate reports
are committed separately; patient images/arrays are not committed or pushed.

To reproduce from the repository root in MATLAB R2023b with Image Processing
Toolbox, using the existing local raw scans and validated MAT files:

```matlab
addpath('images/presentation');
prepare_originals_registration;
prepare_reconstruction_projections('reconstruction');
prepare_reconstruction_projections('projections');
prepare_reconstruction_projections('metrics');
```

These commands regenerate the presentation copies only. They do not change or
add insertion locations. PNG pixels were checked against source inputs, copied
figures were checked byte-for-byte, corrected error summaries were checked
against the prior results, and the new layouts/projection plots were visually
reviewed.
