# GRE lab: the presentation app

A small PyQt6 desktop app that shows our spoiled-GRE results live on stage.

## Run it

From the repository folder:

```bash
pip install -r app/requirements.txt
python -m app
```

The two scenario screens only read the saved files in `results/`, so they
start instantly and work without MRzero. The "Try any angle, live" button
runs the real pipeline (PyPulseq → MRzero → FFT) and needs the packages in
the main `requirements.txt`. If they are missing, it shows a message instead
of crashing.

## Screens

- **Scenario 1 · Flip angle and contrast.** A slider or thumbnails for the seven
  simulated angles. The image cross-fades and the marker glides along the
  signal curves. A second tab shows WM − GM with the crossover. "Simulate" runs
  any angle from 1° to 90° at 128², FOV 240 mm. The result appears as stars on
  the plot.
- **Scenario 2 · Lesions and resolution.** Five protocol pills. Each one shows the
  full image, a pixel-exact close-up of the 1, 2 and 3 mm lesions, and animated
  bars for the share of lesion contrast that survives. "Try your own protocol"
  simulates any allowed matrix (32 to 256) and FOV (160 to 320 mm) at 45°, with and
  without lesions, and measures them with the study's own function. The result is
  added as a coral "live" pill. Matrix sizes are limited to those whose ADC sample
  time fits the 2.56 ms readout raster. A few very fine pixel sizes are beyond the
  gradients, and the app says so.

## Keys

| Key | Action |
|---|---|
| F11 | Presenter mode: full screen, everything 1.35× bigger |
| Esc | Leave presenter mode |
| Ctrl+1 / Ctrl+2 | Switch scenario |

## Files

| File | Purpose |
|---|---|
| `main.py` | Window, sidebar, presenter mode |
| `theme.py` | All colours and the stylesheet |
| `data.py` | Loads the saved results |
| `widgets.py` | Cards, chips, the cross-fading image view, bars |
| `mascot.py` | Gree, the scanner mascot, drawn with QPainter |
| `page_scenario1.py` / `page_scenario2.py` | The two screens |
| `live_sim.py` | Runs a simulation in a background thread |

The app looks for a rounded font (Nunito, Quicksand, then Ubuntu). To use
Nunito, put its `.ttf` file in `app/fonts/`.
