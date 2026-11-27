# Case A vertical-stripe investigation

The visible stripes are real numerical reconstruction residuals. The strongest
supported explanation is ringing from the hard reconstruction-bandwidth cutoff
interacting with the large image-boundary transition and sampled image grid.
They already occur in the healthy reconstruction and are inherited by projection
insertion. Transparency export and the lesion's location change did not create them.

This investigation uses the current Case A DEL slice 71 insertion, with its patch
at display rows 230–247 and columns 440–458. Quantitative crop results below cover
rows 210–267 and columns 420–476 (3,306 pixels), matching the detail region. The
lesion mask contains 215 pixels. All patient errors are in stored units, not HU.
The presentation files, saved patient arrays, `li_fbp/`, and kernels were checked
byte-for-byte against their pre-investigation hashes and remain unchanged.

The diagnostic figures and numerical arrays remain local and Git-ignored:

- [Saved-array details and errors](01_saved_array_details.png)
- [Filter controls](02_filter_controls.png)
- [Uniform-square control](03_synthetic_controls.png)
- [Angular-sampling controls](04_angle_controls.png)
- [Aggregate measurements](metrics.json)
- [Reproduction code](diagnose_case_a_stripes.m)

The [current projector](../direct_reference_case_b_del_slice071/validate_reference_numerics.m)
adds four exterior zero samples and integrates the cubic interpolant. At the
right image boundary over the crop's rows, the original stored values range from
7,175 to 7,347, with median 7,190.5. The resulting transition to the zero extension
is large. The displayed subtraction of 8192 occurs only after reconstruction;
it does not change this input boundary.

The same helper's FBP branch sets `cutoff = SID/(2*dx) = 480` cycles/radian and
builds the hard-bandlimited ramp. Its sin/cos kernel has oscillatory tails. A
sharp frequency cutoff produces ringing, as described in
[Fessler, sections 3.4.6–3.4.7 and 3.9.2.1](https://web.eecs.umich.edu/~fessler/book/c-tomo.pdf).
The cutoff corresponds to 0.64 cycles/mm at isocenter, or 0.5 cycles/pixel. The
measured column-mean residual has its dominant frequency near this limit:
0.474 cycles/pixel for insertion and 0.491 for the healthy reconstruction,
approximately a two-pixel period. The fan-beam spatial response varies with
position, so the isocenter conversion is not a uniform cutoff throughout the FOV.

Straight image boundaries and near-grid-limit oscillations explain the aligned
bands. The synthetic control below supports that mechanism; it does not establish
that every residual pixel has a single cause. Finite sampling, interpolation and
bandwidth also limit the inversion. [Kak and Slaney, chapter 5](https://engineering.purdue.edu/~malcolm/pct/CTI_Ch05.pdf)
discuss ringing, streaks and moire patterns in sampled CT reconstruction.

The saved-array errors are:

| Region / comparison | RMSE | Maximum absolute error |
| --- | ---: | ---: |
| Healthy reconstruction minus healthy input, detail crop | 5.51819 | 28.46289 |
| Projection insertion minus direct insertion, detail crop | 5.58440 | 28.36990 |
| Projection insertion minus direct insertion, lesion mask | 5.06115 | 19.73755 |
| Additional lesion reconstruction error, lesion mask | 3.18346 | 16.71246 |

Outside the lesion, within the detail crop, the healthy and insertion error maps
have correlation **0.993648**. The additional lesion error there has RMSE 0.63270.
Thus most of the stripe pattern is shared with the healthy reconstruction.
The additional lesion error is a diagnostic difference only; it is never used
to correct the reconstructed image.

For the controlled reconstructions, an isolated FFT implementation of the same
linear convolution and fan backprojection first reproduced the saved crop to
maximum difference **1.0186e-10**. No experimental result replaced a presentation
result. Each control changes only its stated component:

| Diagnostic | Detail-crop RMSE | Interpretation |
| --- | ---: | --- |
| Current 2,000 views, hard cutoff 480 | 5.58440 | Reference for this investigation |
| 4,000 views, same filter | 5.58393 | Stripes persist; more angles do not materially improve this crop |
| 1,000 views, same filter | 21.00811 | Deliberate angular undersampling makes artifacts substantially worse |
| PCHIP detector interpolation, same filter/views | 5.60820 | Replacing linear interpolation does not remove the stripes |
| Detector-Nyquist hard cutoff (1714.29 cycles/radian) | 19.91024 | Much stronger fine-scale artifacts |
| Hann taper at cutoff 480 | 19.81051 | Suppresses stripes but blurs anatomy and lesion boundaries |
| 256 extra simulated outer rays, same pitch/views/filter | 5.58440 | Actual detector-edge truncation is negligible in this crop |

The 4,000-view control freshly projects the 2,000 interleaved angles and retains
the original 2,000 samples. The image changes by RMS 0.17550 while its true error
and stripe frequency barely change. The outer-ray control adds 128 synthetic
channels on each side, preserving every original channel and angular coordinate.
It changes this patient crop by RMS 6.36e-7, maximum 2.85e-6. These are diagnostic
sampling variations; the presentation still uses 2,000 views at 0.18 degrees and
2,480 physical detector elements at 0.35 mm pitch.

A uniform unit-valued square, with no lesion or anatomy, was independently
forward-projected and reconstructed. Its error correlates **0.819003** with the
patient's healthy error. The square extends into corners beyond the physical
detector coverage; repeating its reconstruction with the extra simulated outer
rays removes that truncation confound. The stripes remain, with correlation
**0.844664** and unit-amplitude error RMSE 0.00063387. This is direct evidence that
the numerical boundary/filter combination can generate the observed pattern.

With the original detector range, the unit-square error's centered RMS falls
from 0.00068994 to 0.00005233 under a Hann taper. Its nonzero mean is partly a
truncation effect, so total RMSE alone understates that suppression. However,
for the actual patient the Hann control raises lesion-mask error from **5.06115**
to **9.13632** and crop error from **5.58440** to **19.81051**. A smoother-looking
result is therefore not automatically a more faithful lesion reconstruction.

The unit-square error is multiplied by 8192 only in one diagnostic figure to
make its pattern visible beside the stored-unit errors. This is neither an
estimate of physical attenuation nor a correction applied to patient data.
No source-derived error subtraction, baseline restoration, fitted scaling,
selective pixel adjustment, or post-reconstruction denoising was performed.

The previously reported near-machine-precision agreement has a different meaning.
For projector `A`, FBP `R`, healthy input `H` and replacement difference `delta`:

```text
R(A(H) + A(delta)) ≈ R(A(H + delta))    tests agreement of insertion routes
R(A(H + delta)) ≈ H + delta           tests reconstruction fidelity
```

The first follows from linearity and passed to roughly 1e-11. It does not establish
the second. Here the forward model represents a cubic interpolant, while the
reconstruction applies finite sampling and an explicit bandwidth limit; this
combination is not an exact inverse on arbitrary input images. The healthy
integration-step convergence check and normalized interpolation correction are
already present in the current workflow; the old unnormalized-weight bug is not
the explanation for these remaining stripes.

The research next step is to validate the boundary/intensity model and the
reconstruction's resolution response together. Real HU/attenuation calibration
would allow a physically meaningful air boundary; the raw export does not supply
it, so no new offset has been assumed here. Any filter revision should be evaluated
on independent edge/lesion phantoms, contrast and resolution, and patient errors.
The present controls do not justify adopting Hann merely because it looks smoother,
nor do they establish pixel-perfect reconstruction at the current settings.

Reproduce with MATLAB R2023b and the existing local saved Case A arrays:

```matlab
addpath('images/case_a_stripe_diagnosis');
for stage = {'inspect','filters','synthetic','angles','edges','summary'}
    diagnose_case_a_stripes(stage{1});
end
```

The `synthetic` stage must precede `edges`; `summary` reads all five saved metric
sets. In `controls.mat`, the field named `cubic` denotes the PCHIP interpolation
control. The final JSON was checked against all saved diagnostic measurements.
