# Spoiled GRE simulation results

TR 100 ms, TE 10 ms. The brain anatomy comes from the MRzero numerical phantom and uses the configured 3 T tissue values on a 960 × 960 grid at 0.25 mm.

## Head phantom

The MRzero brain is scaled to 167 mm front to back (average adult brain). A 7 mm signal-free skull and a 5 mm fat scalp (T1 404 ms, T2 48 ms) are added outward from the brain surface, giving a head 191 mm long. References for every value are in REFERENCES.md.

Fat precesses 3.4 ppm below water (-434 Hz at 3 T). Because the readout duration is fixed at 2.56 ms, the scalp is displaced by -1.11 pixels along the readout at every matrix size (chemical shift artefact); there is no shift along phase encoding.

## Uniform-phantom verification and imperfect spoiling

Uniform blocks of each tissue were simulated at every flip angle. At 5°, where spoiling is near-ideal, every tissue matched the equation within 2% (largest error 0.71%), which validates the signal scaling of the pipeline.

| Tissue | T2 (ms) | T2 / TR | Largest deviation | at |
| --- | ---: | ---: | ---: | ---: |
| WM | 80 | 0.8 | -3.4% | 90° |
| GM | 110 | 1.1 | -6.4% | 90° |
| CSF | 1886 | 18.9 | +30.1% | 60° |
| fat | 48 | 0.5 | -0.5% | 90° |

The equation assumes all transverse magnetization is destroyed before the next pulse. With TR = 100 ms, CSF keeps 95% of it per TR (T2 = 1886 ms). Every scan first plays 174 warm-up pulses, enough for that leftover to decay to 0.0001 of its size, so these numbers are settled steady-state values. What remains is imperfect spoiling: 117° RF spoiling only partly cancels the echoes that the long-lived leftover forms, so the CSF signal departs from the equation, up to +30% at 60°, while short-T2 tissues stay close. Without the transverse warm-up the deviation looked far larger at 90°; see verification/VERIFICATION.md.

[Deviation from the equation by tissue and flip angle](sanity/spoiling_deviation.png) · [table](sanity/spoiling_deviation.csv)

## Scenario 1 and hypothesis H1

The largest sampled WM–GM separation occurred at 45°. Local interpolation estimated the peak at 50.4° (analytical 47.8°). The interpolated crossover was 14.7° (analytical 15.6°). The largest sampled relative WM–GM contrast occurred at 90°.

The simulated peak estimates use local quadratic interpolation between sampled angles.

| Tissue | Analytical Ernst angle | Estimated simulated peak | True T1 (ms) | Fitted T1 (ms) | Error |
| --- | ---: | ---: | ---: | ---: | ---: |
| WM | 27.5° | 29.6° | 832 | 851 | +2.3% |
| GM | 21.9° | 23.3° | 1331 | 1401 | +5.3% |
| CSF | 12.3° | 13.7° | 4300 | 3628 | -15.6% |
| fat | 38.7° | 40.2° | 404 | 406 | +0.4% |

The largest absolute ROI signal error across all angles and tissues was 29.9%. The VFA errors report how closely each tissue followed the ideal spoiled-GRE model. Tissues with long T2 (CSF) deviate most, for the spoiling reason given in the verification section above: their signal sits above the equation at large flip angles, which flattens the VFA line and biases T1.

[Signal curves](scenario1/signal_vs_flip.png) · [Contrast curves](scenario1/wm_gm_contrast.png) · [Flip-angle images](scenario1/flip_angle_images.png) · [ROI measurements](scenario1/signals.csv)

## Scenario 2 and hypothesis H2

The sweep used 45°, selected from Scenario 1. The predicted WM-relative contrast of a pure lesion was -25.4%. Recovery divides the measured lesion contrast by that prediction. It is measured against a matched control: the same protocol simulated without lesions, so local anatomy and ringing around the lesion cancel. (The lesion-versus-surrounding-ring measure is kept in lesion_recovery.csv; it is biased by neighbouring structures at coarse resolution.) For lesions about one pixel across, recovery also depends on where the lesion falls on the pixel grid, so neighbouring sizes can come out close.

| Experiment | FOV (mm) | Matrix | Pixel (mm) | Nominal time (s) | Phase wrap | 1 mm recovery | 2 mm recovery | 3 mm recovery |
| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| A | 240 | 64² | 3.750 | 6.4 | No | 5% | 10% | 37% |
| A/B | 240 | 128² | 1.875 | 12.8 | No | 15% | 49% | 67% |
| A | 240 | 256² | 0.938 | 25.6 | No | 36% | 80% | 85% |
| B | 180 | 128² | 1.406 | 12.8 | Yes | 24% | 56% | 75% |
| B | 300 | 128² | 2.344 | 12.8 | No | 12% | 42% | 55% |

At fixed FOV, increasing the matrix from 64² to 256² reduced pixel size from 3.750 to 0.938 mm and raised nominal time from 6.4 to 25.6 s. The 1 mm lesion's matched-control recovery rose from 5% to 36%.

Object support along phase encoding spans -95.62 to 95.38 mm (191 mm, set by the scalp, not the brain). Any FOV below 191 mm folds the scalp back over the brain; the brain alone (167 mm) would fit at 180 mm. The phase-wrap check compares this interval with each centered FOV. Nominal scan times exclude dummy repetitions.

Fastest tested settings meeting the 2-pixel and no-phase-wrap criteria

- 1 mm lesion — no tested setting met both criteria.
- 2 mm lesion — 240 mm, 256², 25.6 s and 2.13 pixels across.
- 3 mm lesion — 240 mm, 256², 25.6 s and 3.20 pixels across.

[Protocol images and difference maps](scenario2/protocol_images.png) · [Lesion close-ups](scenario2/lesion_closeups.png) · [Protocol measurements](scenario2/protocols.csv) · [Lesion measurements](scenario2/lesion_recovery.csv)

The resolution criterion is evaluated in a noise-free numerical phantom.
