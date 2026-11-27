# Case A Hann-filter experiment

Start with [02_insertion_comparison.png](02_insertion_comparison.png): direct
image-domain replacement on the left and Hann-filtered projection-domain
insertion on the right, with matching close-ups below. This is a separate
experiment. All previous presentation images, arrays and diagnostic results are
preserved byte-for-byte.

The main trial uses a Hann-windowed ramp with a **960 cycles/radian cutoff**.
The cutoff is the frequency where the Hann window reaches zero, not its
half-amplitude frequency. With output spacing `dx = 400/512 = 0.78125 mm`,
the image-grid Nyquist frequency is `1/(2*dx) = 0.64 cycles/mm`. At isocenter,
this corresponds to `SID/(2*dx) = 480 cycles/radian`.

For `W(f) = 0.5 * (1 + cos(pi*f/b))` inside `|f| <= b`, the half-amplitude
frequency is `b/2`. Choosing `b = 960` therefore puts that half-amplitude point
at the image-grid Nyquist frequency. This choice was declared before measuring
patient errors. It is a sampling-based resolution/ringing trial, not a cutoff
optimized against the patient image or a universal best setting.

The Hann window and resolution tradeoff follow
[Fessler, section 3.4.7](https://web.eecs.umich.edu/~fessler/book/c-tomo.pdf).
The existing equiangular fan correction `(gamma/sin(gamma))^2` is retained.
The main trial passes some frequencies above the output-grid Nyquist, so it is
not a strict antialias filter. Spatial response also varies with fan-beam position.
The comparison includes the conservative 480 endpoint and the detector-Nyquist
endpoint `1/(2*d_gamma) = 1714.285714 cycles/radian`, where `d_gamma = 0.35/1200`.

| Hann endpoint (cycles/radian) | Isocenter endpoint (cycles/mm) | Window amplitude at image Nyquist | Detail RMSE | Lesion RMSE | Local disk edge width, 10–90% (mm) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 480 | 0.64 | 0 | 19.81051 | 9.13632 | 1.49927 |
| **960 — main trial** | **1.28** | **0.5** | **8.08878** | **5.96103** | **0.76607** |
| 1714.285714 | 2.285714 | 0.818712 | 13.00528 | 12.80812 | 0.46737 |

Patient errors use stored pixel units, not confirmed HU. The detail region is
display rows 210–267, columns 420–476; the lesion mask has 215 pixels. The
previous hard-cutoff-480 reconstruction has detail RMSE **5.58440** and lesion
RMSE **5.06115**. The 960 Hann trial visibly reduces the aligned banding, but
has higher numerical error than that previous result. It retains more detail
than Hann at 480. The detector-Nyquist Hann result exhibits stronger fine-scale
texture. These results do not establish an overall accuracy improvement.

The local resolution control uses exact projections of a continuous unit disk
of radius 6 mm near the lesion location, with center `(x,y)=(-14.0625,150.390625)`
mm in reference coordinates. Edge profiles are sampled at 0.02 mm intervals.
No patient data are used to set the cutoff or phantom values. The main trial's
0.76607 mm edge width is approximately one image pixel; this is a local edge
measurement, not a full MTF characterization or a clinical resolution claim.

Files in this folder:

- [01_healthy_input_reconstruction_error.png](01_healthy_input_reconstruction_error.png): input, healthy Hann reconstruction and signed error.
- [02_insertion_comparison.png](02_insertion_comparison.png): the main four-panel insertion figure at cutoff 960.
- [03_insertion_errors.png](03_insertion_errors.png): full error, detail error, incremental lesion error and matched-method residual.
- [04_hann_cutoff_comparison.png](04_hann_cutoff_comparison.png): all three Hann cutoffs, their detail crops and signed errors at identical display limits.
- [05_filter_and_phantom.png](05_filter_and_phantom.png): Hann-window amplitudes and independent disk-edge profiles.
- [qa_overview.png](qa_overview.png): an opaque dark-background contact sheet used for visual checking.
- [metrics.json](metrics.json): aggregate measurements and experiment metadata.
- `arrays.mat`: local full reconstructions, source input/lesion arrays, phantom profiles and helper-source snapshots.

The five numbered PNGs have transparent canvases and white text for dark slides;
CT panels and error maps remain opaque. CT display uses `stored - 8192` and
window `[-200,300]`, consistent with the previous figures. This is a display
convention, not a new calibration or a numerical input offset. Error-map color
limits may saturate; saved metrics and arrays retain the full errors.

The experiment reuses the exact saved healthy, lesion-difference and combined
projections. It retains 2,000 views at 0.18 degrees, 2,480 detector elements,
0.35 mm detector pitch, 750 mm SID, 1200 mm SDD, the 400 mm FOV and 512-square
output grid. The lesion patch, mask, direct replacement and placement match
the previous Case A data exactly. Only the reconstruction filter changes.
There is no baseline restoration, error-map correction, fitted intensity
scaling or post-reconstruction smoothing.

Before experiments, the isolated numerical helper reproduced the previous
hard-cutoff reconstruction crop to maximum error **1.0186e-10**. The main
Hann reconstruction passed additivity to **6.5442e-11** and independently
reconstructed insertion-route agreement to **3.4561e-11**. These are consistency
tests, not ground-truth reconstruction errors. The matched reconstruction is
retained only for validation and its error diagnostic; it is not added back
as an image-domain-plus-FBP comparison panel.

All 85 pre-existing files in the protected presentation, stripe-diagnosis,
`li_fbp/` and kernel trees were verified unchanged. New patient PNGs and arrays
are Git-ignored. Reproduce from the repository root in MATLAB R2023b:

```matlab
addpath('images/case_a_hann_filter');
try_hann_case_a('compute'); % Reconstruct all cutoffs, check phantom, export figures
try_hann_case_a('metrics'); % Save aggregate JSON
```

`try_hann_case_a('figures')` regenerates the five figures from saved arrays.
Numerical and transparent-export helpers are read from the existing diagnostic
and presentation code and copied into a private temporary directory; neither
source file is edited. The output MAT file preserves those helper snapshots.
