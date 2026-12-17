# Verification summary

What was checked beyond the main pipeline, with the numbers to quote. Two sources:
our own studies in this folder, and Alaa Abd El-Nasser's independent verification on the
`alaa-mri-implementation` branch of his fork (`Alaa-Fouad22/pypulseq-gre-sim`, commit
`e6a80ac`, run on the earlier 240 mm phantom). His numbers are quoted as he reported them,
not re-run here.

## 1. Steady state: the warm-up was too short for CSF (fixed)

**Finding (Alaa's convergence controls, quantified here).** The original warm-up count only
made Mz settle (longitudinal rule). CSF's leftover transverse magnetization lives for
T2 = 1886 ms ≈ 19 TRs per e-fold, so it had not died out when recording started.

**Study** (`steady_state/`): a uniform CSF block (240 mm, 128², 117° RF spoiling) at 30°, 45°,
60° and 90°, with the old warm-up plus 0 to 640 extra pulses, in steps of 40 (the period of the
117° phase pattern).

![CSF steady state](steady_state/csf_steady_state.png)

(a) Signal relative to the settled value (+640 extra pulses). Every angle settles after about
160 extra pulses and stays within 0.01% after that. (b) Deviation of CSF from the ideal spoiled
GRE equation, with the old warm-up and settled.

| Flip angle | Old warm-up (TRs) | Old: CSF vs equation | Settled: CSF vs equation |
| --- | ---: | ---: | ---: |
| 30° | 38 | +5.0% | +1.3% |
| 45° | 20 | +26.7% | +21.6% |
| 60° | 11 | +24.4% | +30.1% |
| 90° | 1 | +111.5% | +3.4% |

`steady_state/csf_settled_vs_equation.csv`

**Fix.** Warm-up = the larger of the longitudinal count and `ln(10⁴) · T2max / TR` = **174 TRs**
(CSF). Every scan now records only settled data. Cost on a real scanner: 17.4 s of extra
warm-up per scan (nominal scan times exclude it).

**What this changes in the story.** Two separate effects were mixed:
- the huge **90°** deviation was almost all **unsettled warm-up**, and is gone;
- the **45–60°** excess (+22% to +30%) **stays**: that is genuine **imperfect RF spoiling**
  of a very-long-T2 tissue, and it is what biases CSF's VFA T1.

## 2. Would a different RF-spoiling increment fix CSF?

Alaa tested other increments, but before the warm-up fix, so his numbers mix both effects.
Re-tested here with the full 174-TR warm-up: uniform blocks of each tissue, all 7 Scenario 1
angles, VFA fit on the uniform-image signals (`steady_state/spoiling_increment_settled.csv`).

| RF increment | WM VFA T1 | GM VFA T1 | CSF VFA T1 | CSF at 45° / 60° / 90° vs equation |
| --- | ---: | ---: | ---: | --- |
| 117° (used) | 854 ms, +2.6% | 1393 ms, +4.6% | 3608 ms, −16.1% | +21.6% / +30.1% / +3.4% |
| 169° | 835 ms, +0.4% | 1331 ms, 0.0% | 5198 ms, +20.9% | −17.7% / −11.5% / −6.1% |

So **no single increment makes CSF behave**: 169° nearly perfects WM and GM but flips CSF's
error to the other side. With T2 ≈ 19 × TR the residual echoes never vanish; RF spoiling only
decides which way they push. Quantitative VFA T1 of CSF-like tissue needs other measures
(longer TR, diffusion-weighted spoiling, or a model that includes the residual pathways).
117° stays the default because the proposal specifies it.

Why the brain-ROI numbers differ a little from these uniform-block numbers: ROIs allow 10%
partial volume. Before the warm-up fix, the unsettled CSF overshoot at 90° leaked into WM/GM
ROIs and happened to cancel part of their spoiling bias (WM VFA looked +0.8%, now +2.1%).

## 3. The simulator itself (Alaa's independent checks)

- An independent Bloch integration of the exported uniform-CSF sequence agreed with MRzero's
  phase-graph simulation within **0.10%** for the 60° and 90° echoes; MRzero's separate
  isochromat engine (262,144 spins) agreed within **0.34%**. So the CSF behaviour is physics of
  the modelled sequence, not a simulator artefact.
- Doubling MRzero's state limit (200 → 400) and lowering its thresholds tenfold changed the CSF
  brain signal by at most **0.059%**: the simulation settings are converged.
- The fast per-tissue method matched direct MRzero simulation to **4 × 10⁻⁷** (relative L2) on
  an asymmetric multi-tissue object; reconstruction orientation and scaling were checked
  against an independent inverse DFT.

## 4. The sequence files (Alaa's checks, now built into the code)

- Every `.seq` passed PyPulseq's timing check; TR 100 ms; TE 10.000 ms (9.995 ms at 256²,
  within half the 10 µs raster); block-pulse areas match the flip angles; the ADC phase follows
  the 117° quadratic RF phase; the k-space grid is Cartesian to within 0.00234 cycles/m.
- Per-axis gradient peaks 27.99 mT/m and 147.3 T/m/s (limits 28 and 150). The **vector** peaks
  reach 38.96 mT/m and 205 T/m/s, where the spoiler and the phase rewinder overlap: fine on
  scanners that limit each axis, worth a review on one that limits the combined gradient.
- These read-back checks now run on every file we write (`sequence.measure_acquisition`,
  results in `results/seq/acquisition_checks.csv`).

## 5. Other points to state in the report

- **Spoiler strength varies with matrix.** The Gx spoiler is two phase cycles per pixel, so in
  cycles per mm it grows fourfold from 64² to 256² (0.533 → 2.133 cycles/mm at 240 mm).
  Scenario 2 therefore compares whole protocols, not resolution alone; Alaa found the lesion
  results change by at most 1.8 percentage points between spoiling variants.
- **Native phantom values.** MRzero's own map gives CSF T2 = 550 ms (our Table 2 value: 1886 ms),
  which is why native-value runs show a much smaller CSF error. Results in `results_native/`.
- **Noise-free.** Contrast, resolution and wrap results are deterministic; detectability,
  SNR and the noise cost of higher bandwidth are outside the model.

## 6. Fat measured where the image shows it

The first full run put fat's signal 22% below its curve at every flip angle, while its VFA T1
was right (a constant factor cancels in the fit). Cause: the scanner shows fat 1.11 pixels
along the readout from where it is (chemical shift), and the scalp ring is only ~2.7 pixels
thick, so an ROI drawn at its true position missed much of it. ROIs are now shifted by each
tissue's predicted displacement; fat reads +1.3% to +1.8% (VFA T1 406 ms, +0.4%).

## 7. Three phantom modes side by side

Same sequence and pipeline, settled warm-up, three phantoms (proposal §3.1 asks for the
phantom's own values and a Shepp–Logan fallback). Reports: `results/`, `results_native/`,
`results_shepp_logan/`.

| | MRzero, Table 2 values | MRzero, native values | Shepp–Logan, Table 2 |
| --- | ---: | ---: | ---: |
| CSF T2 used | 1886 ms | 550 ms | 1886 ms |
| WM−GM crossover (equation) | 14.9° (15.6°) | 13.6° (14.3°) | 14.7° (15.6°) |
| WM−GM peak, interpolated (equation) | 50.6° (47.8°) | 49.0° (46.1°) | 50.4° (47.8°) |
| VFA T1 error WM / GM | +2.1% / +4.7% | +1.5% / +3.7% | +2.3% / +5.3% |
| VFA T1 error CSF | −14.7% | **−4.3%** | −15.6% |
| CSF largest deviation from equation | +30.1% at 60° | +13.5% at 60° | — |
| 2 mm lesion recovery at 240 / 256² | 78% | 78% | 80% |
| 3 mm lesion recovery at 240 / 256² | 82% | 83% | 85% |
| FOV 180 wraps | yes | yes | yes |

Readings:
- **H1 and H2 hold in all three**: contrast flips near 14–15°, peaks near 49–51°, the 2 mm
  and 3 mm lesions need 256², the 1 mm lesion is not resolved, FOV 180 folds the scalp.
- **The CSF T1 error tracks CSF's T2**: −15% with T2 = 1886 ms, −4% with T2 = 550 ms. Direct
  evidence that the long-T2 spoiling residue, not the anatomy, causes it.
- **Anatomy does not drive the conclusions**: the geometric Shepp–Logan head reproduces the
  MRzero results within a few percentage points.
- Native mode assumes T2' = 30 ms for every tissue (the MRzero file has no T2* channel), so
  its T2* values (WM 21 ms, GM 23 ms, CSF 28 ms, lesion 25 ms) are a model choice.
