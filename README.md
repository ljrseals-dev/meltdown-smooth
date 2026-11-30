# Meltdown Smooth

Zero-latency block-scanning limiter ("Meltdown") + two mitigation layers, implemented in pure Python/NumPy.

This repository packages a complete, self-contained implementation of the concepts demonstrated in Chris Johnson / Airwindows' experimental Meltdown plugin, together with practical mitigations for its characteristic failure modes.

## Historical context (1980s → present)

Classic digital lookahead limiters that appeared in the late 1980s / early 1990s (e.g. Peter Falkner's 1990 diploma thesis *Entwicklung eines digitalen Stereo-Limiters mit Hilfe des Signalprozessors DSP56001*, and the first DSP-based Optimod-era processors) almost invariably introduced an explicit delay line (typically 1–5 ms). The delay gave the detector time to see the peak *before* the audio reached the gain element. Peak-hold + exponential decay envelopes, asymmetric attack/release coefficients, and soft-knee transfer curves were already standard techniques in both radio processors and early DSP limiters.

Meltdown takes the opposite constraint: **it may examine only the current host buffer**. No ring buffer, no future samples, no added plugin latency. The "lookahead" is realised by a pure *intra-block* backward running-minimum of the per-sample required gain. The resulting gain trajectory is then smoothed by an asymmetric one-pole in the log domain whose state is carried across successive blocks. The design therefore inherits the 1980s envelope-follower physics while remaining strictly zero-latency with respect to the host.

The two mitigation layers address the three classic failure modes that appear when the host buffer is small or the signal is highly impulsive:

1. Hard-clipped flat tops → broadband harmonics  
2. Gain discontinuity at buffer boundaries → clicks  
3. "Infinite gain" on early-in-buffer material → explode + hard clip

## Deliverables

| Function | Role |
|----------|------|
| `meltdown_brutal` | Reference "damaged" output – single global block minimum + linear ramp + hard clip |
| `meltdown_smooth` | Layer 1 – true intra-block lookahead envelope + asymmetric log-domain one-pole + soft-knee ceiling |
| `declip_trace_replace` | Layer 2 – offline reconstruction of flat-topped runs via PCHIP / Catmull-Rom, restoring *shape* continuity |

## Quick start

```bash
pip install numpy scipy
python meltdown_smooth.py
```

The script writes three float32 WAV files at 48 kHz and prints a table of high-frequency energy ratio (> 8 kHz) and clipped-sample counts for block sizes 64 … 2048.

Expected qualitative behaviour (exact numbers vary with floating-point details):

```
 block     brutal     smooth   repaired     clipped(B/S/R)
    64   ~-23 dB    ~-31 dB    ~-35 dB      many / 0 / 0
   …
  2048   ~-40 dB    ~-42 dB    ~-45 dB      fewer / 0 / 0
```

- HF energy falls monotonically with larger host buffers for both brutal and smooth paths.  
- Smoothing alone reduces HF energy by ~5–7 dB.  
- Trace-and-replace on the brutal output removes the remaining flat tops and yields a further ~3–4 dB improvement.

## Constraints respected

- Real-time-safe per-block path: no allocation inside the sample loop, no SciPy calls inside `meltdown_smooth`, state passed in/out.  
- NumPy only for the live processors; SciPy used solely for the offline de-clipper and WAV I/O.  
- Output length of every block equals input length; sample 0 of block *N*+1 follows sample –1 of block *N* with no inserted samples.

## Tuning

- `smooth_amount` ∈ [0, 1] maps to attack coefficient 0.40…0.95 (fast down) and release 0.005…0.10 (slow up).  
- `soft_knee` controls the tanh shoulder width.  
- The de-clipper cannot recover true lost peak amplitude; it only removes the sharp corners that generate the harmonics.

## License

MIT (see LICENSE).

## References

- Chris Johnson / Airwindows – Meltdown (2026 experimental zero-latency block-scanning limiter).  
- Peter Falkner – *Entwicklung eines digitalen Stereo-Limiters mit Hilfe des Signalprozessors DSP56001* (TU Graz, 1990).  
- Bob Orban / Optimod lineage – peak control, soft clipping and overshoot management through the 1980s digital transition.  
- Classic peak-hold + exponential-decay envelope followers used in 1980s broadcast processors.