# PyPulseq spoiled GRE simulation

Medical Imaging course project, Team 16. The pipeline exports a Cartesian spoiled
GRE sequence from PyPulseq, runs MRzero phase distribution graph (PDG)
simulations, reconstructs by centered inverse FFT, and compares the images with
the analytical spoiled GRE model.

## Setup

Python 3.12 on Windows or Linux is recommended. A CPU build of PyTorch is sufficient.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install torch --index-url https://download.pytorch.org/whl/cpu
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run_project.py
```

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install torch --index-url https://download.pytorch.org/whl/cpu
python -m pip install -r requirements.txt
python run_project.py
```

The first brain run downloads the MRzero anatomy into `results/phantom/`.
Subsequent runs read the cached file. [MRzero numerical phantom and documentation](https://mrsources.github.io/MRzero-Core/)

## Run in proposal order

The analytical and sequence code was already implemented. The simulation,
reconstruction, studies, and report are now runnable.

| Step | Command | Result |
| --- | --- | --- |
| 1. Analytical predictions | `python analytic.py` | Proposal Tables 4–7 and reference curves in `results/analytic/` |
| 2. Sequence export and timing validation | `python sequence.py` | Eleven unique `.seq` files and waveform and trajectory plots in `results/seq/` |
| 3. Uniform phantom check | `python simulate.py` | Every tissue at every flip angle against the equation; spoiling deviation table and plot in `results/sanity/` |
| 4. Scenario 1 | `python scenario1.py` | Flip-angle images, WM/GM/CSF signal, WM–GM contrast, and VFA T1 estimates in `results/scenario1/` |
| 5. Scenario 2 | `python scenario2.py --flip-angle 45` | Protocol images, matched-control difference maps, contrast recovery, scan time, and phase wrap in `results/scenario2/` |
| 6. Integrated run and report | `python run_project.py` | Runs the pipeline, selects the Scenario 2 angle from Scenario 1, exports the sequences it uses, and writes `results/report.md` |

Use your virtual environment's Python for each command. Run the tests with
`python -m pytest -q`. The tests cover analytical predictions, PyPulseq timing
and k-space, and agreement between fine-grid and direct MRzero encoding.

## Modeling choices

- **Head phantom.** The MRzero brain is scaled to 167 mm front to back (average adult brain),
  then a 7 mm signal-free skull and a 5 mm fat scalp are added, giving a 191 mm head. FOV 180
  therefore folds the scalp over the brain, as on a real scanner. Fat is simulated at −434 Hz
  (−3.4 ppm), which shifts the scalp about 1.1 pixels along the readout (chemical shift);
  set `phantom.chemical_shift: false` to turn it off.
- **Verification.** `python simulate.py` simulates a uniform block of every tissue at every
  flip angle. At 5° all tissues must match the equation within 2%. The deviation at higher
  angles is saved to `results/sanity/` as a result: CSF (T2 ≈ 19 × TR) is poorly spoiled.
- **Warm-up (dummy) pulses.** Each scan gets the larger of two counts: enough TRs for the
  slowest T1 to settle (longitudinal, 1%) and for leftover transverse magnetization of the
  longest-T2 tissue to decay (e^(−n·TR/T2) < 10⁻⁴: 174 TRs for CSF). The longitudinal rule
  alone left CSF up to +105% off at 90°; see `verification/`.
- **Phantom modes** (each writes to its own results folder):
  `python run_project.py` (MRzero anatomy, Table 2 values, `results/`),
  `--config configs/native.yaml` (MRzero's own WM/GM/CSF values, proposal §3.1,
  `results_native/`), `--config configs/shepp_logan.yaml` (Shepp–Logan head, the §3.1
  fallback, `results_shepp_logan/`). If the MRzero file cannot be read, the Shepp–Logan head
  is used automatically. Each run saves the exact settings it used as `config_used.yaml`.
- **NEX** > 1 plays NEX complete passes after one warm-up and averages them in k-space.
- **Read-back check.** Every written `.seq` file is re-opened and measured (TR, TE at k = 0,
  RF-spoiling train, receiver phase, ADC, Cartesian grid); results in
  `results/seq/acquisition_checks.csv`.
- **Sources** for every value are in [REFERENCES.md](REFERENCES.md); the full background, design and decisions are in [DOMAIN_KNOWLEDGE.md](DOMAIN_KNOWLEDGE.md).

- The MRzero source anatomy is assigned WM, GM, or CSF by its source T1. The
  resulting labels are scaled to brain_length_mm and sampled on a 0.25 mm grid and assigned the literature
  and assumed tissue values in `config.yaml`. The anatomy retains the detail
  of the original source grid. Synthetic disks are inserted on the finer grid.
- WM and GM use T2 values of 80 and 110 ms, respectively, from the parietal WM
  and frontal GM rows in Table 1. [Wansapura et al., 1999, Table 1](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/%28SICI%291522-2586%28199904%299%3A4%3C531%3A%3AAID-JMRI4%3E3.0.CO%3B2-L#page=4)
- Readout stays at 2.56 ms as the matrix changes. Bandwidth is 25, 50, or
  100 kHz at matrix sizes 64, 128, or 256. The center readout sample is at kx = 0.
- MRzero computes the PDG pathway signals from each exported sequence.
  FINUFFT applies the spatial Fourier encoding of each tissue mask along
  the pathway trajectories. The simulation uses uniform B0 and B1, zero
  diffusion, and a single receive coil with uniform sensitivity.
- Nominal acquisition time excludes dummy pulses. The Scenario 2 protocol
  criterion uses at least two pixels across the lesion and requires the
  phase-encode extent to fit within the acquisition FOV.
