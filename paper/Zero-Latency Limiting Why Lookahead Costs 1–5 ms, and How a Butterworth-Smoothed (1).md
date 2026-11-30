# Zero-Latency Limiting: Why Lookahead Costs 1–5 ms, and How a Butterworth-Smoothed Gain Curve Removes It

**A study of the Airwindows Meltdown block-scanning limiter and its defects**

 

**Author:** Lewis James Seals Jr. (Lewis Seals)

**Submitted to:** Chris Johnson, Airwindows

**Date:** November 30, 2026

**Accompanying code and samples:** meltdown-smooth-butterworth-github (meltdown\_smooth.py, meltdown\_butter.py, measure.py, samples/, results/)

 

---

## Abstract

Digital lookahead limiters traditionally add a delay of roughly 1–5 ms so that the detector can see a peak before the gain element has to react. Chris Johnson's Meltdown (released November 29, 2026) removes that delay by scanning only the host buffer that is already present, ramping gain linearly to the buffer's loudest peak and holding it. The idea works, but it inherits characteristic defects: broadband noise, gain steps at buffer boundaries, and clipping of early-buffer material at high gain. This paper (1) derives why conventional lookahead costs a delay on the order of 1–5 ms, (2) shows that three mitigation stages of an earlier Python study (brutal, smooth, repaired) share one underlying defect, namely abrupt gain change, and (3) proposes a solution: low-pass filtering the log-gain curve with a second-order Butterworth biquad (Q = 1/√2) whose state is carried across buffers. On a synthetic torture signal at a 512-sample buffer, the method lowers energy above 8 kHz by 16.3 dB relative to the single-minimum reference and by 30.5 dB relative to the earlier smoothing stage, removes block-edge gain steps, and eliminates flat-topped clipping, while remaining strictly zero-latency. Its main cost is a bounded gain-lag overshoot that a final soft clip catches. The limits that Johnson identifies as fundamental are not removed, and the evidence is from one synthetic signal.

**Keywords:** limiter, zero latency, lookahead, Butterworth filter, biquad, gain smoothing, Airwindows, Meltdown

---

## 1. Introduction

A peak limiter has a simple job: keep the output below a ceiling. Doing it without audible damage is hard, because the gain reduction has to arrive before the peak does, and any abrupt gain movement is itself a distortion. The standard answer is lookahead: delay the audio, let a detector see the peak early, and use the time gained to move the gain smoothly. The price is latency, typically a few milliseconds. A verifiable precedent from this field is the AES paper by Graber and Falkner (TU Graz, 1992) on a digital stereo limiter \[6\].

Meltdown, published by Chris Johnson on November 29, 2026 as an experiment, takes the opposite constraint. It adds no latency, yet still looks ahead, because plugins receive audio in buffers and the whole current buffer is available before it must be returned. Johnson states plainly that this has limits and a noisy character in its first version. This paper asks two questions:

1. Why does conventional lookahead need a delay on the order of 1–5 ms?
2. Given that Meltdown avoids the delay, can its defects be reduced without reintroducing latency?

The answer to the second question proposed here is to treat the gain curve as a signal and bandlimit it with a Butterworth filter, rather than patching the audio after the damage is done.

## 2. Why lookahead costs 1–5 ms

### 2.1 The causality problem

A limiter computes a gain g(n) from a detector and applies y(n) = g(n)·x(n). If the detector only sees samples up to n, then when a peak arrives at sample n\_p the gain can only start falling at n\_p. To keep the output under the ceiling at n\_p the gain must already be at its required value there, so the fall happens in zero time. A zero-time gain fall is a step, and a step multiplied into audio produces broadband distortion products. The alternatives are hard clipping the overshoot (also broadband) or accepting that the ceiling is exceeded.

### 2.2 Delay buys transition time

Lookahead solves this by delaying the audio by D samples and letting the detector work on the undelayed stream. The gain now has D samples to move from its current value to the required value before the delayed peak reaches the gain element. The gain transition can then be shaped (linear, raised-cosine, or low-pass filtered) so that its own spectrum is narrow.

The minimum useful D is set by how fast a shaped transition can be while staying inaudible. For a low-pass-shaped transition with cutoff f\_c, the 10–90% rise time is roughly 0.35 / f\_c, and a second-order Butterworth low-pass has a DC group delay of √2 / (2π f\_c) ≈ 0.225 / f\_c. Taking transitions that stay below the lower audio band, say f\_c between 100 Hz and 700 Hz, gives settling times of a few milliseconds:

| Cutoff f\_c | Rise time ≈ 0.35 / f\_c | Group delay ≈ 0.225 / f\_c |
| --- | --- | --- |
| 100 Hz | 3.5 ms | 2.3 ms |
| 300 Hz | 1.2 ms | 0.75 ms |
| 700 Hz | 0.5 ms | 0.32 ms |

At 48 kHz, 1 ms is 48 samples and 5 ms is 240 samples. This is the origin of the 1–5 ms figure used in this paper: it is the time a smooth, narrow-spectrum gain transition needs, and conventional designs buy it with a delay line. (The range is a design-practice figure used here for the argument, not a measurement from a specific product.)

### 2.3 The cost

That delay is added to every signal path through the plugin. In tracking, monitoring and live use, a few milliseconds is audible as a comb effect against the direct sound, and plugin delay compensation in a DAW cannot help a performer hearing themselves. This is the motivation for zero-latency designs.

### 2.4 Digital versus analog

This is a digital pipeline, and the distinction changes what the delay means. In an analog limiter the gain element responds continuously, and a lookahead needs a physical delay of the audio itself (a bucket-brigade or tape delay, for example), which costs noise and bandwidth. In a digital pipeline the delay is a buffer of samples, exact and noiseless, so the only price is latency. That is why the 1–5 ms question here is a latency question, not a fidelity one.

Digital processing adds two things an analog circuit does not have. First, audio arrives in host buffers, which is what makes the zero-latency approach possible at all. Second, gain changes are sampled, so a gain step produces products above Nyquist that fold back as aliasing instead of disappearing. The Butterworth stage is digital throughout: a cookbook biquad, the bilinear transform of the analog second-order prototype, running once per sample on the log-gain curve. The transform places the cutoff exactly at f\_c, and at 600 Hz with 48 kHz sampling its frequency warping is about 0.05%. The rise-time and group-delay figures in Section 2.2 come from the analog prototype and serve as design estimates. Aliasing was not measured separately (Section 8).

## 3. The zero-latency idea and its stated limits

As Johnson describes it, Meltdown does a pre-scan of the buffer it is about to process, marks where the highest sample is, and then runs a second pass that applies a linear gain ramp down to the lowest gain needed. After the ramp reaches the loudest peak the gain stays there until the end of the buffer, because the next buffer does not exist yet. At full input gain, a non-silent signal receives effectively unbounded gain, so material before the peak can be extremely loud and a clipper is added to catch it.

He lists limits that follow from the idea itself: a loudest peak on the first sample cannot be handled; the hold to the end of the buffer cannot be avoided; and effectiveness depends on host buffer size, larger buffers helping and very small ones hurting. At 48 kHz, buffers of 64, 512 and 2048 samples last about 1.3 ms, 10.7 ms and 42.7 ms, so a "zero-latency" lookahead is in effect a lookahead as long as the host buffer, supplied by the host rather than by the plugin.

These limits are taken as fixed in this paper. The goal is to reduce the defects that are not fundamental.

## 4. Defects of the reference stages

Three stages from an earlier Python study (meltdown\_smooth.py) were examined on the same signal.

- **Brutal:** one global block minimum, a linear ramp from the carried gain, hard clip, gain held to the block end.
- **Smooth:** a per-sample backward running minimum of the required gain (the in-buffer lookahead), a per-sample asymmetric one-pole in the log domain with state carried across buffers, and a tanh soft knee.
- **Repaired:** brutal output followed by offline spline reconstruction of flat-topped runs.

The three produce different waveforms, but they share one cause: the gain moves abruptly. In brutal it ramps to a block minimum and holds, then restarts at the next boundary. In smooth, the attack coefficient ranges from 0.40 to 0.95 per sample. A one-pole with coefficient a has a time constant of about −1/ln(1−a) samples, so a = 0.675 (the default) is under one sample, about 18 µs at 48 kHz. That is effectively a gain step, not a smooth transition. In repaired the repair is applied after the clipping has already spread energy upward.

## 5. Method: Butterworth smoothing of the log-gain curve

### 5.1 Pipeline

For each host buffer b(n), with boost B and ceiling C:

1. Required gain r(n) = min(1, C / |B·b(n)|).
2. Lookahead envelope e(n) = min over k ≥ n in the buffer of r(k) (backward running minimum).
3. Log gain L(n) = ln e(n).
4. Filtered log gain Lf(n) = H(z) L(n), where H is a second-order low-pass biquad with Q = 1/√2 (Butterworth) and cutoff f\_c, with its two state values carried to the next buffer.
5. Gain g(n) = exp(min(Lf(n), 0)).
6. Output y(n) = softclip(B·b(n)·g(n)), with the knee at 0.9·C.

Only the current buffer is read, so added latency is zero.

### 5.2 Filter

The biquad uses the standard cookbook low-pass form with ω0 = 2π f\_c / f\_s, α = sin(ω0) / (2Q) and Q = 1/√2:

b0 = (1 − cos ω0) / 2, b1 = 1 − cos ω0, b2 = (1 − cos ω0) / 2, a0 = 1 + α, a1 = −2 cos ω0, a2 = 1 − α

with all coefficients divided by a0. Q = 1/√2 gives the maximally flat passband magnitude of a second-order Butterworth response, so the gain curve is smoothed with no resonant peak that would itself add modulation. Working in the log domain makes equal dB moves take equal time at any depth of gain reduction.

### 5.3 Why it addresses the shared defect

The running minimum already starts the gain reduction at the first sample of the buffer, using the buffer's own lookahead. The Butterworth stage then limits how fast the gain may move, so the spectrum of the modulation is confined below roughly f\_c instead of being broadband. It replaces the sub-sample one-pole and the block-end hold-and-restart pattern with a continuous, differentiable gain trajectory that crosses buffer boundaries through the carried filter state.

## 6. Experiment

**Signal.** Two seconds at 48 kHz: a 1 kHz sine at 0.05 amplitude plus four 20 ms Hann-windowed 220 Hz bursts at 0.9, normalized to 0.99 peak. **Settings.** Ceiling 0.98, boost ×8, host buffer 512 samples (sweep 64–2048), Butterworth cutoff 600 Hz. **Metrics.** RMS above 8 kHz (8th-order Butterworth high-pass, zero-phase), largest sample step at buffer edges, largest sample step anywhere, samples pinned at the ceiling, and peak.

### 6.1 Results at 512 samples

| Metric | Brutal | Smooth | Repaired | Butterworth |
| --- | --- | --- | --- | --- |
| HF above 8 kHz (dBFS) | −71.1 | −56.9 | −61.3 | **−87.4** |
| Worst buffer-edge step | 0.055 | 0.644 | 0.055 | 0.055 |
| Worst step anywhere | 0.130 | 0.644 | 0.130 | 0.090 |
| Samples at ceiling | 1016 | 0 | 0 | 0 |
| Peak | 0.980 | 0.910 | 0.979 | 0.978 |

The Butterworth output is 16.3 dB lower in high-frequency energy than brutal and 30.5 dB lower than smooth. The 0.055 buffer-edge value is the signal's own slope and not a click. Smooth's 0.644 step is a genuine discontinuity from its sub-sample attack. Applying the offline repair to the Butterworth output changed nothing, so that stage has no work left to do.

### 6.2 Buffer size

| Buffer (samples) | Brutal HF | Smooth HF | Repaired HF | Butterworth HF | Smooth edge step | Butterworth edge step |
| --- | --- | --- | --- | --- | --- | --- |
| 64 | −75.8 | −54.2 | −61.2 | −79.5 | 0.356 | 0.070 |
| 128 | −75.6 | −54.7 | −62.7 | −81.8 | 0.499 | 0.070 |
| 256 | −73.8 | −55.7 | −62.3 | −84.9 | 0.622 | 0.070 |
| 512 | −71.1 | −56.9 | −61.3 | −87.4 | 0.644 | 0.055 |
| 1024 | −70.5 | −60.3 | −60.9 | −96.8 | 0.451 | 0.055 |
| 2048 | −67.0 | −62.2 | −60.1 | −98.2 | 0.243 | 0.055 |

High-frequency energy is in dBFS RMS above 8 kHz. Butterworth is lowest at every buffer size. Its advantage grows with buffer size, consistent with Johnson's remark that larger buffers suit the idea better. Brutal gets worse as the buffer grows, because longer holds make the restart at the next buffer more abrupt.

### 6.3 Cutoff and overshoot

A lower cutoff gives a smoother gain curve but more lag. Across cutoffs of 300–2400 Hz the number of samples exceeding the ceiling before the final soft clip ranged from 12 to 954, with the highest counts at the smallest buffers and lowest cutoffs. At 600 Hz it was 556 samples at 64-sample buffers, 75 at 512 and 51 at 2048. The final soft clip kept the peak at or below 0.98 in all runs. A cutoff of about 600–1200 Hz was the best balance in this sweep.

## 7. Discussion

**Relation to the 1–5 ms delay.** Section 2 showed that a smooth transition needs time, and that conventional designs buy it with a delay line. The proposed design buys it from the host buffer, which exists whether or not the plugin wants it. This is why behavior improves with buffer size and degrades when buffers are very small, and why the method does not contradict the delay argument: the delay is relocated into the host, not abolished.

**Lag as the price of smoothness.** A Butterworth low-pass delays the gain, so when a peak falls soon after the start of a buffer, the filtered gain has not yet reached the needed depth. This is the overshoot of Section 6.3. It is the same fundamental limit Johnson describes (a peak early in the buffer cannot be anticipated) appearing in a different form, and filtering cannot remove it. The final soft clip turns the residual into a rounded shoulder rather than a flat top.

**Level behavior.** In the waveform comparison, brutal holds a low gain after a peak and so lowers the following quiet material, while Butterworth recovers more naturally. This is a pumping defect separate from the spectral one and was observed qualitatively; it was not quantified here.

## 8. Threats to validity

- **One synthetic signal.** No music, speech or percussion corpus was tested.
- **Knee mismatch.** Butterworth uses a 0.9 knee against smooth's default 0.7, and smooth was not re-run at 0.9, so part of the HF gap may come from the knee.
- **No listening test.** All results are objective metrics.
- **Metric choice.** RMS above 8 kHz is one view of the defects. Intermodulation and aliasing were not measured separately.
- **Not Johnson's code.** The stages are Python re-implementations of the concept as described publicly, not the plugin's source.
- **Offline implementation.** The Python loops are for study, not real-time use; a real-time version would be written in C or C++.
- **Name not found.** A Chris Johnson "harmonic peak biquad filter" was searched for and not found. His Biquad plugin provides low-pass, high-pass, band-pass and notch types, and the Butterworth response used here is simply that low-pass at Q = 0.7071.

## 9. Conclusion

Conventional lookahead needs a delay of a few milliseconds because a smooth, narrow-spectrum gain transition takes that long to complete before the peak reaches the gain element. Meltdown borrows the time from the host buffer instead. Its defects, and those of the three earlier mitigation stages, trace back to abrupt gain movement. Filtering the log-gain curve with a second-order Butterworth biquad whose state crosses buffer boundaries reduced energy above 8 kHz by 16.3 dB against brutal and 30.5 dB against smooth at a 512-sample buffer, removed buffer-edge steps and flat tops, and added no latency. Fundamental limits remain, and the next steps are a real signal corpus, listening tests, a matched-knee comparison and a real-time implementation.

## References

1. Johnson, C. "Meltdown." Airwindows, November 29, 2026. https://www.airwindows.com/meltdown/
2. Johnson, C. "Biquad." Airwindows. https://airwindows.com/biquad
3. Bristow-Johnson, R. "Cookbook formulae for audio EQ biquad filter coefficients." (Audio EQ Cookbook, widely circulated.)
4. Butterworth, S. "On the theory of filter amplifiers." *Experimental Wireless and the Wireless Engineer*, 7, 536–541, 1930.
5. Seals, L. J. Jr. meltdown-smooth-butterworth-github: meltdown\_smooth.py, meltdown\_butter.py, measure.py, samples/ and results/, November 2026.
6. Graber, G.; Falkner, P. "Limiter of Digital Stereo Signals." Technical University Graz. AES Convention 92, March 1992, Paper No. 3228. https://www.aes.org/e-lib/browse.cfm?elib=6905
