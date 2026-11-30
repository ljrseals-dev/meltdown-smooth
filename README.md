# Meltdown Smooth

Python/NumPy study of the **zero-latency block-scanning limiter** idea from Chris Johnson's
[Airwindows Meltdown](https://www.airwindows.com/meltdown/) (released 2026-11-29), plus mitigation
layers for its known defects. This is a re-implementation of the *concept as Chris describes it on his
blog*, not his plugin source.

## What Meltdown does (per Chris's post)
Pre-scan the current host buffer, find the loudest sample, ramp gain linearly down to it, then hold that
gain to the end of the buffer. No lookahead beyond the buffer, so no added latency. Chris lists the
limits himself: infinite gain at full crank (so early-buffer audio is clipped), a peak on sample 1
cannot be handled, the hold-to-end behaviour is fundamental, and the current version has a "gnarly noise".
Bigger host buffers help it; tiny ones hurt it.

## Stages
| Stage | File | What it does |
|---|---|---|
| brutal | `meltdown_smooth.py` | single block minimum, linear ramp, hard clip (reference damage) |
| smooth | `meltdown_smooth.py` | running-min lookahead + per-sample log one-pole + tanh knee |
| repaired | `meltdown_smooth.py` | offline spline rebuild of flat-topped runs |
| **butterworth** | `meltdown_butter.py` | running-min lookahead -> **2nd-order Butterworth low-pass (RBJ biquad, Q = 1/sqrt 2) on the log-gain curve**, state carried across blocks, tail tanh |

## Measured results (`python measure.py`, 48 kHz, 512-sample host buffer, boost x8, ceiling 0.98)

| metric | brutal | smooth | repaired | **butterworth** |
|---|---|---|---|---|
| HF >8 kHz RMS (dBFS) | -71.1 | -56.9 | -61.3 | **-87.4** |
| worst block-edge step | 0.055 | **0.644** | 0.055 | 0.055 |
| worst sample step anywhere | 0.130 | 0.644 | 0.130 | 0.090 |
| samples pinned at ceiling | 1016 | 0 | 0 | 0 |
| peak | 0.980 | 0.910 | 0.979 | 0.978 |

Butterworth vs brutal: **-16.3 dB** HF. Butterworth vs smooth: **-30.5 dB** HF and block-edge step **x0.09**.
(0.055 is the signal's own slope, not a click.) Full table: `results/defects.md`; plot:
`results/spectrum_and_waveform.png`; all block sizes 64-2048: `results/block_sweep.md`.

### Correction to the earlier README
The previous version of this README claimed smoothing cut HF by 5-7 dB, repair a further 3-4 dB, and
that brutal improves with bigger buffers. Re-running the script shows the opposite on this signal:
brutal gets *worse* with bigger buffers, smooth is 10-20 dB *worse* than brutal in HF, and repair
stops beating smooth at 2048. `python meltdown_butter.py` prints the claim-by-claim PASS/FAIL audit.

### Why the shared defect exists
All of brutal / smooth / repaired change gain abruptly. `smooth`'s attack coefficient (0.40-0.95 per
sample) is a sub-sample time constant, so it behaves like a gain step (0.64 jump at a block edge), and
the soft knee also over-limits (peak 0.91 vs 0.98 ceiling). The Butterworth stage bandlimits the gain
curve itself instead of patching the audio afterwards.

## Known limits (honest)
- Butterworth lags a falling gain target, so some samples overshoot the ceiling before the final tanh
  (12-954 samples in the sweep, depending on cutoff and block size; peak stays <= 0.98). This is Chris's
  "can't see past the buffer" limit showing up, not something filtering removes.
- One synthetic torture signal. Butterworth uses knee 0.9 vs smooth's default 0.7; smooth was not re-run at 0.9.
- Cutoff 600-1200 Hz was the best balance in the sweep; it is a tuning parameter (`fc`).
- Python per-block loops are for study, not real-time.
- "Chris Johnson harmonic peak biquad filter": no plugin by that name was found. Airwindows Biquad offers
  low-pass, high-pass, band-pass and notch; Butterworth is simply Q = 0.7071.
- Historical references in the previous README (Falkner 1990 thesis, Optimod lineage) were not verified.

## Samples (`samples/`, 48 kHz float32)
`input_torture.wav`, `meltdown_brutal.wav`, `meltdown_smooth.wav`, `meltdown_repaired.wav`,
`meltdown_butterworth.wav`, `meltdown_butterworth_repaired.wav`. Listen at low volume: brutal and smooth are harsh.

## Run
```bash
pip install -r requirements.txt
python measure.py          # regenerates samples/ and results/
python meltdown_butter.py  # claim audit
```

MIT licence (see LICENSE).
