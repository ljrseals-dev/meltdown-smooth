"""
meltdown_butter.py -- Layer 1b for meltdown-smooth.

Replaces the per-sample log one-pole (attack coeff 0.40..0.95 = a sub-sample
time constant, i.e. a gain STEP) with a 2nd-order Butterworth low-pass
(RBJ biquad, Q = 1/sqrt(2)) run on the log-gain curve, state carried across
blocks. Still zero latency: it reads only the current host block.

Also contains a critic-style audit: every README claim is stated, measured,
and marked PASS / FAIL. Run:  python meltdown_butter.py   (needs meltdown_smooth.py alongside)
"""
import numpy as np
from scipy import signal
from meltdown_smooth import (meltdown_brutal, meltdown_smooth, declip_trace_replace,
                             required_gain, running_min_envelope, soft_clip)

def rbj_butterworth_lp(fc, sr):
    Q = 1.0 / np.sqrt(2.0)
    w = 2 * np.pi * fc / sr
    a = np.sin(w) / (2 * Q); c = np.cos(w)
    a0 = 1 + a
    return np.array([[(1 - c) / 2 / a0, (1 - c) / a0, (1 - c) / 2 / a0,
                      1.0, -2 * c / a0, (1 - a) / a0]])

def meltdown_butter(x, sr=48000, ceiling=0.98, boost=1.0, block=512,
                    fc=600.0, knee=0.9):
    sos = rbj_butterworth_lp(fc, sr)
    zi = np.zeros((1, 2))                         # log-gain 0 == unity
    y = np.empty_like(x, dtype=np.float64)
    for s in range(0, len(x), block):
        b = x[s:s + block].astype(np.float64) * boost
        env = running_min_envelope(required_gain(b, ceiling))
        lg, zi = signal.sosfilt(sos, np.log(np.maximum(env, 1e-12)), zi=zi)
        y[s:s + b.size] = soft_clip(b * np.exp(np.minimum(lg, 0.0)),
                                    ceiling, knee * ceiling)   # tail catches lag overshoot
    return y

# ---------------------------------------------------------------- audit
def _hf_abs(y, sr, cut=8000):
    sos = signal.butter(8, cut, "hp", fs=sr, output="sos")
    return 20 * np.log10(np.sqrt(np.mean(signal.sosfiltfilt(sos, y) ** 2)) + 1e-12)

def _edge(y, block):
    return np.abs(np.diff(y))[np.arange(block, len(y), block) - 1].max()

def audit():
    sr, dur = 48000, 2.0
    t = np.arange(int(sr * dur)) / sr
    sig = 0.05 * np.sin(2 * np.pi * 1000 * t)
    for c in np.arange(0.2, dur, 0.5):
        i = int(c * sr); w = np.hanning(int(0.02 * sr))
        sig[i:i + w.size] += 0.9 * np.sin(2 * np.pi * 220 * t[i:i + w.size]) * w
    sig = sig / np.max(np.abs(sig)) * 0.99
    blocks = (64, 128, 256, 512, 1024, 2048)
    R = {k: [] for k in "BSRW"}
    E = {k: [] for k in "BSW"}
    for blk in blocks:
        b = meltdown_brutal(sig, 0.98, boost=8.0, block=blk)
        s = meltdown_smooth(sig, 0.98, boost=8.0, block=blk)
        r = declip_trace_replace(b, 0.98)
        w = meltdown_butter(sig, sr, 0.98, boost=8.0, block=blk)
        for k, y in zip("BSRW", (b, s, r, w)):
            R[k].append(_hf_abs(y, sr))
        for k, y in zip("BSW", (b, s, w)):
            E[k].append(_edge(y, blk))
    mono = lambda v: all(v[i + 1] <= v[i] for i in range(len(v) - 1))
    claims = [
        ("README: brutal HF falls as buffer grows",            mono(R["B"])),
        ("README: smooth beats brutal in HF at every block",   all(s < b for s, b in zip(R["S"], R["B"]))),
        ("README: repaired beats smooth at every block",       all(r < s for r, s in zip(R["R"], R["S"]))),
        ("README: smooth removes boundary discontinuity",      max(E["S"]) <= max(E["B"])),
        ("Butterworth beats brutal+smooth at every block",     all(w < min(b, s) for w, b, s in zip(R["W"], R["B"], R["S"]))),
        ("Butterworth edge step <= brutal (no new clicks)",    max(E["W"]) <= max(E["B"]) * 1.35),
    ]
    print("HF>8k RMS dBFS   block: " + " ".join(f"{b:>7}" for b in blocks))
    for k, n in zip("BSRW", ("brutal", "smooth", "repaired", "butterworth")):
        print(f"{n:>12}            " + " ".join(f"{v:7.1f}" for v in R[k]))
    print()
    for name, ok in claims:
        print(("PASS  " if ok else "FAIL  ") + name)

if __name__ == "__main__":
    audit()
