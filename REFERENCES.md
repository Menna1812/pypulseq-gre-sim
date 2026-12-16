# References

Every number in `config.yaml` and the physics choices in the code, with its source.
Items marked **assumed** have no direct source and are stated as assumptions in the report.

## Proposal references

| # | Reference | Used for |
|---|---|---|
| 1 | Ravi KS, Geethanath S, Vaughan JT. PyPulseq: A Python Package for MRI Pulse Sequence Design. *J Open Source Softw.* 2019;4(42):1725. doi:10.21105/joss.01725 | Sequence design (`sequence.py`) |
| 2 | Wansapura JP, Holland SK, Dunn RS, Ball WS. NMR relaxation times in the human brain at 3.0 tesla. *J Magn Reson Imaging.* 1999;9(4):531–538 | WM/GM T1 (832 / 1331 ms, abstract means); WM/GM T2 (80 / 110 ms, Table 1: parietal WM, frontal GM) |
| 3 | Jiang D, Gou Y, Wei Z, Hou X, Yedavalli V, Lu H. Quantification of T1 and T2 of subarachnoid CSF: Implications for water exchange between CSF and brain tissues. *Magn Reson Med.* 2023;90(6):2411–2419 | CSF T1 (4300 ms, measured 4309) and T2 (1886 ms) |
| 4 | Loktyushin A, et al. MRzero: Automated discovery of MRI sequences using supervised learning. *Magn Reson Med.* 2021;86(2):709–724. doi:10.1002/mrm.28727 | Bloch simulator (`simulate.py`) |
| 5 | MRzero Core documentation and numerical brain phantom. https://mrsources.github.io/MRzero-Core/ | Simulator API; brain anatomy (`numerical_brain_cropped.mat`) |

## Head phantom (added for realistic size and phase wrap)

| Value | Reference |
|---|---|
| Brain length 167 mm (width 140 mm, height 93 mm), used to scale the phantom | Chudler EH. Brain Facts and Figures. University of Washington. https://staff.washington.edu/chudler/facts.html (compiled from textbooks) |
| Check: skull length 179.8 ± 5.15 mm (A-P, n = 6 cadavers), consistent with brain 167 + 2 × 7 mm skull = 181 mm | PubMed Central PMC7307677, Table 2 (anthropometry of six post-mortem human subjects). https://pmc.ncbi.nlm.nih.gov/articles/PMC7307677/ — *confirm full author/title before citing* |
| Skull thickness 7 mm (mean frontal cranial thickness 7.4 mm female, 7.8 mm male; n = 177) | Ruenhunsa S, Vachirawongsakorn V. Cranial thickness in relation to age, gender and head circumference in Thai population. *Chula Med J.* 2022;66(3):337–342. doi:10.14456/clmj.2022.41 |
| Scalp thickness 5 mm (forehead soft tissue 3.4–5.6 mm over 80% of the area, 3 T MRI, 5 subjects) | Tissue segmentation from head MRI: a ground truth validation for feature-enhanced tracking. *Current Directions in Biomedical Engineering.* 2015. doi:10.1515/cdbme-2015-0057 |
| Compact bone gives no MR signal (skull modelled as a signal-free layer) | Standard MRI physics (very short T2* of cortical bone); also stated in Zhang J et al., Automatic analysis of skull thickness, scalp-to-cortex distance and association with age and sex in cognitively normal elderly, *Brain Stimulation* 2023 |
| Fat T1 404 ms, T2 48 ms at 3 T (subcutaneous fat) | Jordan CD, Saranathan M, Bangerter NK, Hargreaves BA, Gold GE. Musculoskeletal MRI at 3.0 T and 7.0 T: A comparison of relaxation times and image contrast. *Eur J Radiol.* 2013;82(5):734–739. doi:10.1016/j.ejrad.2011.09.021 |
| Fat chemical shift −3.4 ppm (−434 Hz at 3 T) | Standard value for the main methylene fat peak relative to water |
| Fat T2* 34 ms | **Assumed**: same extra dephasing (1/T2′ = 1/T2* − 1/T2) as WM |
| Fat PD 0.9 | **Assumed** |

## Methods used in the code

| Method | Reference |
|---|---|
| Phase distribution graph (PDG) simulation in MRzero | Endres J, Weinmüller S, Dang HN, Zaiss M. Phase distribution graphs for fast, differentiable, and spatially encoded Bloch simulations of arbitrary MRI sequences. *Magn Reson Med.* 2024 |
| Non-uniform FFT for spatial encoding of each tissue | Barnett AH, Magland J, af Klinteberg L. A parallel nonuniform fast Fourier transform library based on an "exponential of semicircle" kernel. *SIAM J Sci Comput.* 2019;41(5):C479–C504 |
| RF spoiling with a 117° quadratic phase increment | Zur Y, Wood ML, Neuringer LJ. Spoiling of transverse magnetization in steady-state sequences. *Magn Reson Med.* 1991;21(2):251–263 |
| Ernst angle | Ernst RR, Anderson WA. Application of Fourier transform spectroscopy to magnetic resonance. *Rev Sci Instrum.* 1966;37(1):93–102 |
| Variable flip angle (VFA) T1 mapping | Deoni SCL, Rutt BK, Peters TM. Rapid combined T1 and T2 mapping using gradient recalled acquisition in the steady state. *Magn Reson Med.* 2003;49(3):515–526 |

## Assumptions without a source (from the proposal)

- PD: WM 0.70, GM 0.80, CSF 1.00 (relative).
- T2*: WM and GM 47 ms, CSF 170 ms.
- Lesions: T1 1400 ms, T2 140 ms, T2* 60 ms, PD 0.75; chosen for −25% contrast against WM at 45°.
- Uniform B0 and B1, no noise, no diffusion, no motion, single receive coil, no slice selection.
- No CSF layer between brain and skull in the head phantom.
