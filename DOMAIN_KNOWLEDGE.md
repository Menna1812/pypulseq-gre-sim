# Domain knowledge: PyPulseq spoiled GRE simulation project

Read this first. It explains the physics, the design decisions and the code, from start to end,
for a person or an agent with no MRI background. Sources for every number are in
[REFERENCES.md](REFERENCES.md). Generated results are described in section 10.

---

## 0. One-paragraph summary

Medical Imaging course project (Team 16). We design a **Cartesian spoiled gradient-echo (GRE)**
MRI sequence in **PyPulseq**, export it as `.seq` files, simulate it on a digital head with the
**MRzero** Bloch simulator, reconstruct images with an **inverse FFT**, and compare what we
measure in the images with the **analytical spoiled GRE signal equation**. Two studies:
**Scenario 1** sweeps the flip angle to find the best grey/white matter (GM/WM) contrast and
estimates T1 with the variable-flip-angle (VFA) method. **Scenario 2** sweeps resolution and
field of view (FOV) to find the protocol that shows 1, 2 and 3 mm lesions, and checks phase
wrap-around. Everything runs on a laptop CPU in under a minute: `python run_project.py`.
For the talk there is a 20-slide Canva deck and a PyQt desktop app (`python -m app`) that shows
the saved results and can run new simulations live (section 7.1).

---

## 1. Goals and hypotheses

| | Question | Hypothesis (from the proposal) |
|---|---|---|
| **H1** (Scenario 1) | Which flip angle gives the best GM/WM contrast at TR 100 ms, TE 10 ms? | GM is brighter at small angles (proton-density weighting), WM at large angles (T1 weighting); they cross near 16°; the largest WM−GM difference is near 48°, above both tissues' Ernst angles. VFA recovers T1. |
| **H2** (Scenario 2) | What matrix and FOV make small lesions visible, and at what cost? | A lesion needs about 2 pixels across to be seen; 1 mm is poor even at 256²; scan time grows with matrix; a FOV smaller than the head wraps. |

Fixed protocol: TR 100 ms, TE 10 ms, 3 T, block RF pulse (no slice selection), 117° RF
spoiling, readout duration 2.56 ms, linear phase-encode order, NEX 1, noise-free.

---

## 2. Physics primer (assume zero knowledge)

### 2.1 Where the signal comes from
Hydrogen nuclei (protons) in water act as tiny magnets. In the scanner's main field **B0**
(3 T, along **z**), slightly more align with the field than against it, giving a net
magnetisation **M0** along z. M0 is proportional to **proton density (PD)**.

### 2.2 Precession (Larmor frequency)
Tilted magnetisation rotates around B0 at `f = γ̄ · B`, with γ̄ = 42.58 MHz/T (about 128 MHz
at 3 T). **Position-dependent frequency is how images are made** (2.7).

### 2.3 RF pulse and flip angle α
A radio-frequency pulse at the Larmor frequency tips the magnetisation by α:
`Mz = M0 cos α`, `Mxy = M0 sin α`. Only the transverse part **Mxy** induces a voltage in the
receive coil: that voltage is the MRI signal. For a block (rectangular) pulse,
`α = 360° × amplitude[Hz] × duration[s]`.

### 2.4 Relaxation
- **T1** (longitudinal recovery): `Mz(t) = M0 − (M0 − Mz(0)) e^(−t/T1)`. Short T1 = fast
  recovery. WM 832 ms < GM 1331 ms < CSF 4300 ms. Fat 404 ms.
- **T2** (transverse decay from spin-spin interactions, irreversible).
- **T2\*** (observed decay in a gradient echo) = T2 plus dephasing from field
  imperfections: `1/T2* = 1/T2 + 1/T2'`. MRzero takes T2 and **T2'** separately
  (`t2dash_seconds()` converts).

### 2.5 TR, TE
**TR** = time between RF pulses (100 ms). **TE** = time from the RF centre to the centre of
k-space in the readout (10 ms). TR controls T1 weighting, TE controls T2\* weighting. With
TE 10 ms ≪ T2\* 47 ms and equal T2\* for GM and WM, the GM/WM difference comes from PD and T1 only.

### 2.6 Steady state and the spoiled GRE equation
TR ≪ T1, so Mz never fully recovers. Let M⁻ be Mz just before a pulse, `E1 = e^(−TR/T1)`.
After the pulse Mz = M⁻ cos α; over one TR it recovers to `M0(1−E1) + E1 M⁻ cos α`.
In steady state these are equal:

```
M⁻ = M0 (1 − E1) / (1 − E1 cos α)
S  = PD · sin α · (1 − E1) / (1 − E1 cos α) · e^(−TE/T2*)      ← spoiled GRE equation
```

Consequences:
- **Ernst angle** (brightest flip angle for one tissue): `cos α_E = E1`.
  WM 27.5°, GM 21.9°, CSF 12.3°, fat 38.7°.
- **Contrast**: WM−GM difference crosses zero at 15.6° and peaks at 47.8°.
  The best-contrast angle is not either tissue's Ernst angle.
- **VFA T1 mapping**: dividing by sin α gives a straight line
  `S/sin α = E1 · (S/tan α) + b`. Fit the slope, `T1 = −TR / ln(slope)`.
- **Dummy (warm-up) scans**, two requirements:
  - *Longitudinal*: the approach of Mz to steady state shrinks by `q = E1 cos α` per TR.
    TRs to get within 1%: `n = ln(tol·Mss/(M0−Mss)) / ln q`. Worst case CSF at 10°: 109 TRs.
  - *Transverse*: RF spoiling scrambles leftover transverse magnetization but does not remove
    it; only T2 does. It must decay: `e^(−n·TR/T2) < 10⁻⁴`, so `n ≥ ln(10⁴)·T2/TR`.
    CSF (T2 1886 ms): **174 TRs**. The code uses the larger of the two (174 for every scan).
  - Found the hard way: with the longitudinal rule alone, CSF at 90° came out +105% above its
    settled value. The steady-state sweep (`verification/steady_state/`) shows every angle
    settles within 0.01% after about 160 extra TRs.

### 2.7 Spoiling
The equation assumes **no transverse magnetisation survives to the next pulse**. If it does,
the next pulse turns it into extra echoes and the signal departs from the equation.
- **Gradient spoiler**: a strong gradient at the end of each TR (area 2·N·Δk = two phase
  cycles across a pixel) twists the leftover so it cancels within each voxel.
- **RF spoiling**: the RF phase of pulse n is `φ_n = 117° · n(n+1)/2` (quadratic). The ADC
  (receiver) uses the same phase, so the fresh signal adds up and old echoes scramble.
- Spoiling is **imperfect when T2 ≫ TR**. CSF has T2 = 1886 ms ≈ 19 × TR, keeps 95% of its
  transverse magnetisation per TR, and departs from the equation by up to +112% at 90°.
  This is a **result** of the project, not a bug (section 10).

### 2.8 Making an image: gradients and k-space
- **Frequency encoding** (x, readout): a gradient Gx during recording makes frequency depend
  on x.
- **Phase encoding** (y): before readout, a Gy pulse gives each row a phase depending on y.
  Each TR records one line, with a different Gy area `m·Δk`, m = −N/2 … N/2−1 (linear order).
- **k-space** is the 2D Fourier transform of the image. Centre = contrast and coarse shape;
  edges = fine detail. **Reconstruction = inverse 2D FFT.**
- `Δk = 1/FOV`, `kmax = N/(2·FOV)`, pixel size `Δx = FOV/N`.
- **Aliasing (wrap-around)**: phase repeats every FOV, so anything outside the FOV along the
  phase direction folds onto the opposite side.
- **Partial volume**: an object smaller than a pixel is averaged with its surroundings. Rule
  of thumb: about 2 pixels across to see it.
- **Scan time** = TR × N_PE × NEX (dummies excluded): 6.4 / 12.8 / 25.6 s for N = 64/128/256.

### 2.9 Chemical shift (fat)
Fat precesses 3.4 ppm slower than water (−434 Hz at 3 T). The readout reads position from
frequency, so fat appears shifted along the **readout** by `Δf × T_readout` pixels =
−434 Hz × 2.56 ms = **−1.11 pixel at every matrix size** (readout duration is fixed). There is
no shift along the phase direction.

---

## 3. Sequence design (`sequence.py`)

One TR = 5 PyPulseq blocks:

| # | Block | Content |
|---|---|---|
| 1 | RF | Block pulse, 0.5 ms, flip angle α, phase from the quadratic RF-spoiling schedule |
| 2 | Prephasers | Gx prephaser (area −area(Gx)/2 − Δk/2) and Gy phase encode (area m·Δk), same duration |
| 3 | TE fill | Delay so that ADC sample N/2 (k = 0) lands exactly at TE |
| 4 | Readout | Gx trapezoid (flat area N·Δk over 2.56 ms) + ADC (N samples on the flat top), ADC phase = RF phase |
| 5 | Spoil | Gx spoiler (area 2·N·Δk) + Gy rewinder (−m·Δk) + delay to make TR exactly 100 ms |

Design decisions and why:
- **Block pulse, no slice selection**: the simulation is a single 2D slice. A sinc pulse would
  only matter for the slice profile (see 11).
- **Readout duration fixed at 2.56 ms; bandwidth scales with N** (25 / 50 / 100 kHz for
  N = 64 / 128 / 256). Keeps T2\* blur during readout and the chemical-shift displacement in
  pixels identical across matrices, so Scenario 2 isolates resolution. Real-world cost: more
  noise at high bandwidth (irrelevant here, noise-free).
- **−Δk/2 prephaser shift**: PyPulseq samples sit mid-dwell; the shift puts sample N/2 exactly
  on k = 0, which the centred FFT expects.
- **Dummy TRs** (no ADC, no phase encoding, spoiling running): `default_dummies()` = the larger
  of the longitudinal count for the longest T1 and the transverse count for the longest T2
  (174 TRs with CSF). Adds 17.4 s of real scanner time per scan; nominal scan time excludes it.
- **NEX**: NEX > 1 plays NEX identical passes after one warm-up, RF spoiling continuous; the
  simulation averages them sample by sample in k-space.
- **Read-back check** (`measure_acquisition`, ported from Alaa): every written `.seq` is
  re-opened and TR, TE at k = 0, the RF-spoiling increment (from the phases' second
  difference), receiver phase, ADC and the Cartesian grid are measured from the file itself.
- **Hardware limits** (from the PyPulseq GRE example): 28 mT/m, 150 T/m/s. The spoiler and Gy
  rewinder overlap, so the combined vector briefly reaches 38.7 mT/m; per-axis limits are met.
- 11 unique `.seq` files: 7 flip angles at FOV 240 / 128², plus 4 Scenario 2 settings at 45°
  (64², 256², FOV 180, FOV 300). The 45° / 240 / 128² file is shared.

---

## 4. Simulation method (`simulate.py`)

**MRzero** reads a `.seq` file and simulates the Bloch physics with **phase distribution
graphs (PDG)**: it tracks magnetisation "states" (pathways) through every pulse and gradient,
including imperfect spoiling, T1, T2, T2'.

**Per-tissue trick** (from Alaa): with uniform B0 and B1 and no diffusion, every voxel of one
tissue follows exactly the same pathway history; only its position changes the gradient
phase. So:
1. Run MRzero on **one voxel per tissue** at the origin (`_encode_tissue`), returning each
   pathway's magnetisation and its k-space trajectory at every ADC sample.
2. Apply the spatial encoding of the whole **tissue mask** at those k positions with
   **FINUFFT** (non-uniform FFT), times a sinc for the grid-cell box shape.
3. Sum over pathways and tissues.

This matches a direct full-grid MRzero simulation to 1e-4 (`tests/test_simulation.py`) and
needs seconds and little RAM instead of GBs. **Validity condition**: properties (including
off-resonance) must be uniform within each tissue. A constant per-tissue frequency offset
(fat chemical shift) is fine. B0/B1 maps varying in space would break it.

Settings: `max_states` 200, `min_state_magnitude` 1e-5, `signal_threshold` 1e-3,
`cpu_threads: auto`. k-space is scaled by `(grid spacing / FOV)²` so image values equal the
equation's units.

**Verification** (`sanity_check()`): a uniform block of each tissue at every Scenario 1 angle.
At the smallest angle (5°), where spoiling is near-ideal, every tissue must match the equation
within 2% (pass/fail). The deviation at all angles is saved to `results/sanity/` as a result.

---

## 5. Phantom (`phantom.py`)

1. Download MRzero's `numerical_brain_cropped.mat` (141 × 161 pixels) to `results/phantom/`.
2. Segment each pixel into WM, GM or CSF by nearest T1, then assign **our** configured 3 T
   values (not the file's).
3. **Scale** so the brain is `brain_length_mm` = 167 mm front to back (y, the phase
   direction); width comes out 131 mm. Resample (nearest neighbour) onto a 0.25 mm grid,
   240 mm wide (960 × 960).
4. **Head layers**, by distance outward from the filled brain outline: 7 mm **skull**
   (label 0, no signal) then 5 mm **fat scalp**. Head: 191 × 155 mm.
5. **Lesions** (Scenario 2): disks of 1, 2, 3 mm (T1 1400, T2 140, T2\* 60 ms, PD 0.75;
   −25.4% contrast against WM at 45°), placed at the deepest WM points inside the smallest
   FOV, at least 20 mm apart.

**Phantom modes** (`phantom.kind`, `phantom.properties`, see `configs/`):
- `mrzero` + `table2` (default): MRzero anatomy, configured (Table 2) values.
- `mrzero` + `native`: same anatomy, but WM/GM/CSF take the MRzero file's own values (median
  PD, T1, T2 per segmented class; T2* from an assumed T2' = 30 ms, the MRzero loader's default,
  because the file has no T2* channel). Proposal §3.1 asks for this. `resolve_config()` puts
  these values into the config so every prediction uses them. Segmentation stays on the
  Table 2 T1 values, so the anatomy is identical. MRzero's CSF has T2 = 550 ms (not 1886).
- `shepp_logan`: modified Shepp–Logan head (outer ring and small bright ellipses → GM,
  interior → WM, dark ellipses → CSF), scaled and given skull and scalp like the brain.
  Used automatically if the MRzero file cannot be read (`fallback: shepp_logan`).

Label values follow the order of `tissues` in `config.yaml` (1 = WM, 2 = GM, 3 = CSF,
4 = fat, then lesion). `Brain.mask(name)`, `Brain.phase_support()` (y-extent of all signal).

---

## 6. Reconstruction and measurement (`recon.py`, `scenario1.py`, `scenario2.py`)

- k-space array order is **[phase encode (y), readout (x)]**. Image =
  `fftshift(ifft2(ifftshift(k), norm="forward"))`, magnitude.
- **ROIs**: image pixels at least 90% covered by one tissue (`tissue_weights` computes exact
  sub-pixel overlap of the fine mask with each image pixel). Each tissue's mask is first moved
  along the readout by its chemical shift (fat: −1.11 pixels), so fat is measured where the
  image shows it. Without this the thin scalp ROI read 22% low at every angle.
- **Scenario 1**: mean ROI signal per tissue per angle → signal curves, WM−GM difference and
  relative contrast, crossover (linear interpolation), peak (local quadratic), VFA fit.
  Scenario 2's flip angle = the sampled angle with the largest |WM−GM| (45°).
- **Scenario 2**: each setting is simulated twice, with and without lesions.
  **Matched-control recovery** = (lesion − same pixels without lesion) / without, divided by
  the true contrast (−25.4%). This is the reported measure. The ring-background measure is
  kept in the CSV but is biased by neighbouring anatomy and ringing.
  Phase wrap = head's y-extent exceeds the FOV. Protocol choice: fastest setting with ≥ 2
  pixels across the lesion and no wrap.

---

## 7. Files and commands

| File | Role |
|---|---|
| `config.yaml` | **Single source of truth** for every number. Never hard-code values elsewhere. |
| `analytic.py` | Equations: `spgr_signal`, `ernst_angle`, `contrast_curve`, `vfa_fit`, `kspace_params`, `scan_time`, `readout_gradient`, `readout_bandwidth`, `dummy_scans`, `lesion_contrast`. `python analytic.py` prints proposal Tables 4–7. |
| `sequence.py` | `build_gre(fa, fov, N, cfg)`, `all_settings`, `plot_sequence`; writes `.seq` files. |
| `phantom.py` | `load_brain`, `add_head_layers`, `insert_lesions`, `Brain` dataclass. |
| `simulate.py` | `simulate_brain` (per-tissue PDG + FINUFFT), `simulate_cartesian` (direct MRzero), `off_resonance_hz`, `cpu_threads`, `sanity_check`. |
| `recon.py` | `reconstruct`, `tissue_weights`, `mean_roi`, coordinates. |
| `study.py` | `acquire` (export + simulate + reconstruct), CSV writer. |
| `scenario1.py`, `scenario2.py` | The two studies (also runnable alone). |
| `run_project.py` | Everything in order + `results/report.md`. |
| `tests/` | 56 checks: analytic tables, sequence timing/k-space/spoiling phases, simulation equivalence, head size, layers, chemical shift. |
| `REFERENCES.md` | Every source. |

Commands (inside the virtual environment):

```bash
pip install torch --index-url https://download.pytorch.org/whl/cpu   # CPU PyTorch
pip install -r requirements.txt
python -m pytest -q        # all checks, about 5 s
python run_project.py      # full pipeline + report, under 1 min
```

Outputs in `results/` (regenerate any time): `analytic/`, `seq/` (+ `plots/`),
`sanity/`, `scenario1/`, `scenario2/`, `report.md`. `.npz` files are git-ignored except the six
image arrays the app reads (`scenario1/images.npz`, `scenario2/gre_fa45_*.npz`, about 7 MB),
which `.gitignore` re-includes so the app works straight after a clone.

### 7.1 Presentation app (`app/`)

A PyQt6 + pyqtgraph desktop app, "GRE lab", in a pastel style with an animated mascot (Gree, a
small MRI scanner drawn with QPainter). Run from the repo folder inside the venv:

```bash
sudo apt install python3-venv libxcb-cursor0    # Ubuntu: venv + a library Qt needs
pip install -r app/requirements.txt numpy pyyaml
python -m app
```

| Screen | Shows | Live part |
|---|---|---|
| Scenario 1 · Flip angle and contrast | Slider and thumbnails over the 7 saved images (cross-fade), signal curves with a gliding marker, WM − GM tab with the crossover, weighting and Ernst-angle chips | Any angle 1–90° at 128² / FOV 240 → image fades in, measured ROI values drawn as stars |
| Scenario 2 · Lesions and resolution | Five protocol pills → full image with lesions circled, pixel-exact close-up and "lesions only" view, animated recovery bars, pixel / scan time / wrap chips | Any allowed matrix and FOV 160–320 mm at 45°, simulated with and without lesions → added as a coral "live" pill |

How it works:
- The saved screens only read `results/` (`data.py`), so they load instantly and need no MRzero.
  Stored images have row 0 at the bottom; `to_screen()` flips them once.
- Live runs (`live_sim.py`) are QThreads that call the project's own functions
  (`export_sequence`, `simulate_brain`, `reconstruct`; Scenario 2 also `insert_lesions` and
  `scenario2._measure_lesions`), so live numbers mean exactly what the saved ones mean. `.seq`
  files go to a temporary folder; `results/` is never touched. The phantom is loaded once and
  cached. Measured times: about 7 s (Scenario 1, 128²), 12 s (Scenario 2, 200², two scans).
- Live needs the full `requirements.txt` (CPU torch first, as above). Without it the button
  shows "Needs torch + MRzero" and the rest of the app works.
- Layout scales to the screen (designed for 1440 × 900; tested on the presenter laptop's
  1366 × 768). F11 = presenter mode (full screen, slightly larger), Esc leaves, Ctrl+1/2 switch.
- All colours and the stylesheet are in `theme.py`. A rounded font is used if present
  (Nunito, Quicksand, Ubuntu); drop a `.ttf` in `app/fonts/` to add one.

Files: `main.py` (window, sidebar, scaling), `theme.py`, `data.py`, `widgets.py` (cards, chips,
cross-fading image view, bars, page fade), `mascot.py`, `page_scenario1.py`,
`page_scenario2.py`, `live_sim.py`, `README.md`.

### 7.2 Presentation deck

Canva design "Blue and White Illustrated Radiology Presentation", built on the course template
(20 slides, speaker notes on every slide). 15 minutes, four speakers of about 3:45 each:
physics (slides 1–4), methods (5–9), Scenario 1 (10–14), Scenario 2 and conclusions (15–20).
Recommended protocol on the conclusions slide: α ≈ 45°, FOV 240 mm, 256², TR 100 ms,
TE 10 ms, 25.6 s per slice.

---

## 8. Config reference (`config.yaml`)

- `sequence`: TR, TE, readout_duration, rf_duration, rf_spoil_increment, NEX, dummy_tolerance.
- `tissues`: WM, GM, CSF, fat with PD, T1, T2, T2s (ms); fat also `chemical_shift_ppm`.
  **Order defines label numbers.**
- `lesions`: diameters, min_separation_mm, PD, T1, T2, T2s.
- `scenario1`: flip_angles, FOV, matrix. `scenario2`: flip_angle (standalone default),
  resolution_target_px, experiment_A (FOV, matrices), experiment_B (matrix, FOVs).
- `phantom`: source_url, grid_width_mm, spacing_mm, brain_tissues, brain_length_mm,
  head (skull_mm, scalp_mm, scalp_tissue), chemical_shift (on/off), roi_min_fraction.
- `simulation`: max_states, min_state_magnitude, signal_threshold, cpu_threads, sanity_tolerance.
- `system`: hardware limits and dead times. `physics`: B0, gamma_bar.

---

## 9. Constraints the code enforces

- Phantom grid must be finer than the finest image pixel and sample the 1 mm lesion with ≥ 4 cells.
- T2\* ≤ T2 for every tissue (else T2' is undefined).
- Lesion contrast at the Scenario 2 angle must be ≥ 10% (else the lesion study is meaningless).
- Readout must fit before TE; spoiler must fit in TR; PyPulseq timing check must pass.
- MRzero trajectory must be the expected Cartesian grid.
- ADC dwell time (2.56 ms / N) must sit on the 100 ns raster: N must divide 25 600. Allowed
  matrices up to 256: 32, 40, 50, 64, 80, 100, 128, 160, 200, 256 (192 fails). The app offers
  only these.
- The x prephaser must fit its fixed duration. Some fine-pixel combinations fail
  ("Requested area is too large for this gradient"), for example 200² at 170 mm and 128² at
  160 mm. The failures are scattered rather than a clean pixel-size cutoff, so the app tries to
  build the sequence and reports a too-fine combination instead of crashing.

---

## 10. Current results (from `results/report.md`)

All with the 174-TR warm-up (settled steady state). Mode comparison and the full verification
story: [verification/VERIFICATION.md](verification/VERIFICATION.md).

**Verification**: every tissue matches the equation within 0.71% at 5°. Largest settled
deviation: WM −3.4%, GM −6.4%, fat −0.5% (all at 90°), **CSF +30.1% at 60°** (+21.6% at 45°,
+3.4% at 90°). The CSF excess is imperfect RF spoiling of a tissue with T2 ≈ 19 × TR.

**Scenario 1 (H1 supported)**: GM brighter below about 15°, WM brighter above. Crossover 14.9°
(equation 15.6°). Best sampled WM−GM separation 45°, interpolated peak 50.6° (equation 47.8°).

| Tissue | True T1 | VFA T1 | Error |
|---|---|---|---|
| WM | 832 | 850 | +2.1% |
| GM | 1331 | 1393 | +4.7% |
| CSF | 4300 | 3667 | −14.7% (imperfect spoiling) |
| fat | 404 | 406 | +0.4% |

WM and GM carry a small spoiling bias too (uniform blocks: +2.6% / +4.6% at 117°; 169°
spoiling removes it but pushes CSF to +20.9%).

**Scenario 2 (H2 supported)**, matched-control lesion contrast recovery:

| FOV | Matrix | Pixel | Time | Wrap | 1 mm | 2 mm | 3 mm |
|---|---|---|---|---|---|---|---|
| 240 | 64² | 3.75 mm | 6.4 s | no | 4% | 15% | 38% |
| 240 | 128² | 1.88 mm | 12.8 s | no | 12% | 53% | 66% |
| 240 | 256² | 0.94 mm | 25.6 s | no | 44% | 78% | 82% |
| 180 | 128² | 1.41 mm | 12.8 s | **yes** (scalp) | 24% | 70% | 75% |
| 300 | 128² | 2.34 mm | 12.8 s | no | 9% | 48% | 48% |

Fastest protocol meeting ≥ 2 pixels and no wrap: 2 mm and 3 mm lesions → 240 mm, 256²,
25.6 s nominal (+17.4 s warm-up). 1 mm lesion: no tested setting. FOV 180 wraps because of
the scalp (head 191 mm); the brain alone (167 mm) would fit. Lesions about one pixel wide
recover unevenly depending on where they fall on the pixel grid (2 mm ≈ 3 mm at FOV 300).
The Shepp–Logan head (`results_shepp_logan/`) gives the same conclusions.

---

## 11. Decision log (what was chosen, and why)

| Decision | Reason |
|---|---|
| GM/WM T2 = 110 / 80 ms | Wansapura Table 1 (the abstract lists them in the opposite order) |
| Lesion T1 1400, PD 0.75 | T1 1100 would give only −9% contrast: longer T1 (darker) and higher PD (brighter) nearly cancel |
| Fixed readout duration | Isolates resolution in Scenario 2 (user's choice) |
| Per-tissue PDG + FINUFFT | Full-grid MRzero needed 8–16 GB RAM; this runs in seconds and is verified equivalent |
| Realistic head (brain 167 mm + skull + scalp) | Original 240 mm scaling made the brain 222 mm long, so FOV 180 wrapped for the wrong reason |
| Chemical shift on by default | Real effect, appears automatically, can be turned off in config |
| Sanity check split: 5° pass/fail + spoiling table | Spoiling deviation at high angles is physics, not an error |
| Chemical-shift-aware ROIs | The fat ROI, drawn at fat's true position, read −22% at every angle because the image shows fat 1.1 px away; shifting the ROI gives +1.8% |
| Matched-control lesion measure | Ring measure gave −19% and size inversions at coarse resolution after the brain got smaller |
| **No slice selection** | Slice profile would bias VFA and change little else; it costs 10–20× compute in 3D. Planned instead as a cheap side experiment: compute a sinc pulse's slice profile, average the equation over it, refit VFA T1, report the bias. **Not yet done.** |
| **No GPU, no Colab** | Not needed after the per-tissue method |
| **Transverse warm-up rule (174 TRs)** | Steady-state sweep: the longitudinal rule alone left CSF far from steady state (+105% at 90°); found by Alaa's convergence controls, quantified and fixed here |
| **Native and Shepp–Logan modes, NEX, read-back check** | Ported from Alaa's verification branch onto the realistic-head code; native mode and the fallback are proposal §3.1 requirements |
| **Presentation app on saved results + live runs** | Saved results can never lag or fail on stage; the live buttons show the pipeline is real, using the study's own functions |
| **Pastel style, Canva template kept for slides** | Team's choice after comparing three styles (app) and rejecting a custom editorial restyle (slides) |
| **Track the six app `.npz` files in git** | `.gitignore` excluded all `.npz`, so a fresh clone had no images and the app crashed |
| **App matrix choices limited to the ADC raster** | 192² failed the raster check; a dropdown of valid sizes avoids it |

---

## 12. Known limitations and open items

- Noise-free; uniform B0 and B1 (real 3 T B1 varies by ±20–30% across the head); no motion,
  diffusion or multiple coils; single 2D slice, no slice profile.
- PD values, T2\* (WM/GM/CSF/fat), fat PD and lesion values are assumptions (REFERENCES.md).
- No CSF layer between brain and skull.
- Anatomy detail is limited by the source image (≈1.0 mm pixels after scaling), coarser than
  the 0.94 mm pixels of the 256² protocol; lesions are drawn on the fine grid.
- One reference in REFERENCES.md (PMC7307677) needs its full citation confirmed.
- Quantitative VFA T1 of CSF stays biased (−15% at 117°, +21% at 169°) whatever the RF increment.
- Native mode assumes T2' = 30 ms for every tissue (the MRzero file has no T2* channel).
- Optional: slice-profile VFA side experiment (section 11); per-panel display scaling in
  `protocol_images.png` (the bright scalp dims the brain).
- App: live runs are fixed at 128² / FOV 240 (Scenario 1) and 45° (Scenario 2); which
  fine-pixel combinations build is only known by trying; live speed depends on the laptop.
- Slides still use "[Speaker N]" placeholders; the four speaker names are not filled in yet.

---

## 13. Working conventions for this repo

- **Explain the plan first, then write code** once the team says go.
- Work on a **branch**, open a **pull request**, merge after review. Don't commit to `main` directly.
- **No AI sign-off or Co-Authored-By trailers** in commits. Commits go under the team member's
  name (Menna1812 / Alaa-Fouad22).
- All tests must pass (`python -m pytest -q`) before pushing; add tests for new behaviour.
- Every number lives in `config.yaml`; every value needs a source in `REFERENCES.md` or is
  marked as an assumption.

---

## 14. Glossary

| Term | Meaning |
|---|---|
| ADC | Analogue-to-digital converter: the recording window that samples the signal |
| ADC raster | Time grid (100 ns) that ADC dwell times must sit on |
| Bandwidth (BW) | Total sampling frequency range of the readout, N / readout duration |
| Block pulse | Rectangular RF pulse; non-selective |
| Dummy scan | A TR played without recording, to reach steady state |
| Ernst angle | Flip angle giving maximum signal for one tissue: cos α = e^(−TR/T1) |
| FOV | Field of view: physical size of the image |
| FINUFFT | Library for non-uniform fast Fourier transforms |
| GRE | Gradient echo sequence |
| k-space | Raw data; the 2D Fourier transform of the image |
| Matrix (N) | Number of pixels per side |
| MRzero | Python Bloch simulator using phase distribution graphs |
| NEX | Number of averages |
| PD | Proton density |
| PDG | Phase distribution graph: MRzero's way of tracking magnetisation pathways |
| Phase wrap / aliasing | Object outside the FOV folding into the image along phase encoding |
| PyPulseq | Python library to write MRI sequences as `.seq` files |
| ROI | Region of interest: pixels averaged to measure a tissue |
| Spoiling | Destroying leftover transverse magnetisation each TR (gradient + RF) |
| T1, T2, T2\*, T2' | Relaxation times (2.4) |
| TE, TR | Echo time, repetition time (2.5) |
| VFA | Variable flip angle T1 estimation (2.6) |
