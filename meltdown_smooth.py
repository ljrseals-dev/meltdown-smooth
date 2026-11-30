"""
meltdown_smooth.py

Zero-latency block-scanning limiter ("Meltdown") + two mitigation layers.

Layer 1  SMOOTHING
    True intra-block lookahead envelope (backward running minimum of the
    required gain) + asymmetric one-pole smoothing in the log domain +
    cross-block state carry + soft-knee ceiling.
    Still strictly zero latency: it only ever reads the current block.

Layer 2  ARTIFACT RECONSTRUCTION
    Trace flat-topped (hard-clipped) runs, rebuild them through the
    surrounding clean samples with a monotone cubic / Catmull-Rom spline,
    re-land with a soft knee. Restores SHAPE continuity, not the lost
    peak amplitude -- that information was never captured.

Historical note (1980s DSP context)
    Early digital limiters (e.g. Falkner 1990 on the Motorola DSP56001,
    Orban Optimod DSP transition) almost always accepted a short delay
    line so the detector could see the peak before the gain element.
    Peak-hold + exponential decay and asymmetric attack/release were
    already standard. Meltdown keeps the same envelope physics but
    confines the analysis to the host buffer that is already present,
    producing a true zero-latency intra-block lookahead.

Run:  python meltdown_smooth.py
"""

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.io import wavfile

EPS = 1e-12

# ----------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------
def _smoothstep(t):
    return t * t * (3.0 - 2.0 * t)

def _cosine(t):
    return 0.5 * (1.0 - np.cos(np.pi * t))

def _expo(t, k=6.0):
    e = 1.0 - np.exp(-k * t)
    return e / (1.0 - np.exp(-k) + EPS)

RAMP = {
    "linear":     lambda t: t,
    "smoothstep": _smoothstep,
    "cosine":     _cosine,
    "expo":       _expo,
}

def soft_clip(x, ceiling, knee):
    """
    tanh shoulder above `knee`, hard ceiling as a final guarantee.
    Soft knees of this form appear in both analog VCA designs and early
    digital limiters of the late 1980s / early 1990s; they reduce the
    abrupt spectral discontinuity of a pure hard clip.
    """
    a = np.abs(x)
    out = np.array(x, dtype=np.float64, copy=True)
    m = a > knee
    if np.any(m):
        span = max(ceiling - knee, EPS)
        out[m] = np.sign(x[m]) * (knee + span * np.tanh((a[m] - knee) / span))
    return np.clip(out, -ceiling, ceiling)

# ----------------------------------------------------------------------
# LAYER 0 - the stock "brutal" behaviour (reference output)
# ----------------------------------------------------------------------
def meltdown_brutal(x, ceiling=0.98, boost=1.0, block=512, ramp="linear"):
    """
    One global block minimum, one ramp from the carried gain to it,
    hard clip at the end, hold the reduced gain to the end of the block.
    This is the reference damaged output.

    Physics: the single global minimum is the simplest possible
    intra-block decision. Because the gain is forced to the block
    minimum by the end of the buffer and then held, any peak that
    occurs early in the next buffer starts from an already-low gain
    and the discontinuity is audible as a click or a step.
    """
    y = np.empty_like(x, dtype=np.float64)
    g_prev = 1.0
    for s in range(0, len(x), block):
        b = x[s:s + block].astype(np.float64) * boost
        n = b.size
        peak = np.max(np.abs(b)) + EPS
        target = min(ceiling / peak, 1.0)          # single global minimum
        t = np.linspace(0.0, 1.0, n, endpoint=True)
        g = g_prev + (target - g_prev) * RAMP[ramp](t)
        y[s:s + n] = np.clip(b * g, -ceiling, ceiling)   # hard clip
        g_prev = target                             # hold to block end
    return y

# ----------------------------------------------------------------------
# LAYER 1 - smoothing
# ----------------------------------------------------------------------
def required_gain(x, ceiling):
    """Per-sample gain that would land every sample exactly at the ceiling."""
    mag = np.abs(x)
    req = np.ones_like(mag)
    nz = mag > EPS
    req[nz] = ceiling / mag[nz]
    return np.minimum(req, 1.0)                     # limiting only, no boost

def running_min_envelope(req):
    """
    env[i] = min(req[i:]).
    This IS the lookahead gain: sample i is attenuated by the deepest
    constraint anywhere at or after it. Still zero latency -- it reads
    only the current block. Consequence: env[0] is already the block
    minimum, so the only discontinuity left is at block boundaries,
    which the one-pole smoother bridges.

    Equivalent in spirit to the "sliding minimum over the lookahead
    window" used in classic delayed limiters, but confined to the
    samples the host has already supplied.
    """
    return np.minimum.accumulate(req[::-1])[::-1]

def one_pole_gain(env, a_att, a_rel, g_init):
    """
    Asymmetric one-pole in the LOG domain (so dB steps are symmetric),
    initialised from the carried gain. Fast when attenuating, slow when
    recovering. Log-domain means a 6 dB move takes the same time whether
    we are at 0 dB or -30 dB.

    The asymmetry mirrors the classic radio-processor / 1980s DSP
    practice of fast attack + slow release; the log-domain formulation
    keeps the time constants perceptually uniform across the dynamic
    range.
    """
    out = np.empty_like(env)
    g = max(g_init, EPS)
    for i in range(env.shape[0]):
        target = max(env[i], EPS)
        a = a_att if target < g else a_rel
        g = np.exp(a * np.log(target) + (1.0 - a) * np.log(g))
        out[i] = g
    return out, g

def meltdown_smooth(x, ceiling=0.98, boost=1.0, block=512,
                    smooth_amount=0.5, soft_knee=0.7):
    """
    smooth_amount 0..1 -> attack coefficient 0.40..0.95 (fast down),
    release coefficient 0.005..0.10 (slow up).
    """
    a_att = 0.40 + 0.55 * smooth_amount
    a_rel = 0.005 + 0.095 * smooth_amount
    knee = soft_knee * ceiling
    y = np.empty_like(x, dtype=np.float64)
    g_prev = 1.0
    for s in range(0, len(x), block):
        b = x[s:s + block].astype(np.float64) * boost
        n = b.size
        req = required_gain(b, ceiling)
        env = running_min_envelope(req)
        g, g_prev = one_pole_gain(env, a_att, a_rel, g_prev)
        y[s:s + n] = soft_clip(b * g, ceiling, knee)
    return y

# ----------------------------------------------------------------------
# LAYER 2 - trace + replace the damaged clipping
# ----------------------------------------------------------------------
def find_clipped_runs(y, ceiling, tol=1e-6):
    mask = np.abs(y) >= ceiling - tol
    if not mask.any():
        return []
    idx = np.flatnonzero(mask)
    brk = np.flatnonzero(np.diff(idx) > 1)
    return np.split(idx, brk + 1)

def _catmull_rom(xs, ys, q):
    """Piecewise cubic Hermite with finite-difference tangents."""
    m = np.empty_like(ys)
    m[1:-1] = (ys[2:] - ys[:-2]) / (xs[2:] - xs[:-2])
    m[0] = (ys[1] - ys[0]) / (xs[1] - xs[0])
    m[-1] = (ys[-1] - ys[-2]) / (xs[-1] - xs[-2])
    out = np.empty_like(q)
    for k, qq in enumerate(q):
        j = int(np.clip(np.searchsorted(xs, qq) - 1, 0, len(xs) - 2))
        h = xs[j + 1] - xs[j]
        t = (qq - xs[j]) / h
        h00 = 2 * t**3 - 3 * t**2 + 1
        h10 = t**3 - 2 * t**2 + t
        h01 = -2 * t**3 + 3 * t**2
        h11 = t**3 - t**2
        out[k] = h00 * ys[j] + h10 * h * m[j] + h01 * ys[j + 1] + h11 * h * m[j + 1]
    return out

def _reconstruct_run(y, a, b, ceiling, method, knee):
    n = y.size
    left = [i for i in range(a - 3, a)
            if i >= 0 and abs(y[i]) < ceiling - 1e-6]
    right = [i for i in range(b + 1, b + 4)
             if i < n and abs(y[i]) < ceiling - 1e-6]
    if len(left) < 2 or len(right) < 2:
        return None                                  # run touches a boundary
    xs = np.array(left + right, dtype=np.float64)
    ys = y[xs.astype(int)]
    order = np.argsort(xs)
    xs, ys = xs[order], ys[order]
    q = np.arange(a, b + 1, dtype=np.float64)
    if method == "pchip":
        rec = PchipInterpolator(xs, ys, extrapolate=True)(q)
    else:
        rec = _catmull_rom(xs, ys, q)
    return q.astype(int), soft_clip(rec, ceiling, knee * ceiling)

def declip_trace_replace(y, ceiling=0.98, method="pchip", knee=0.7):
    """
    Trace every flat-topped run and replace it with a spline through the
    surrounding clean samples, re-landed with a soft knee.
    Honest note: the true lost peak is gone; we restore shape continuity
    (rounded shoulders instead of a sharp-edged plateau), which removes
    the corner-generated broadband harmonics.
    """
    out = y.copy()
    for run in find_clipped_runs(y, ceiling):
        r = _reconstruct_run(out, run[0], run[-1], ceiling, method, knee)
        if r is None:
            continue
        q, rec = r
        out[q] = rec
    return out

# ----------------------------------------------------------------------
# metrics + demo
# ----------------------------------------------------------------------
def hf_ratio_db(y, sr, cutoff=8000.0):
    Y = np.fft.rfft(y)
    f = np.fft.rfftfreq(y.size, 1.0 / sr)
    e_tot = np.sum(np.abs(Y) ** 2) + EPS
    e_hf = np.sum(np.abs(Y[f >= cutoff]) ** 2)
    return 10.0 * np.log10(e_hf / e_tot + EPS)

def clipped_count(y, ceiling=0.98, tol=1e-6):
    return int(np.sum(np.abs(y) >= ceiling - tol))

def main():
    sr, dur = 48000, 2.0
    t = np.arange(int(sr * dur)) / sr

    # torture material: quiet bed + loud transients
    sig = 0.05 * np.sin(2 * np.pi * 1000.0 * t)
    for c in np.arange(0.2, dur, 0.5):
        i = int(c * sr)
        w = np.hanning(int(0.02 * sr))
        sig[i:i + w.size] += 0.9 * np.sin(2 * np.pi * 220.0 * t[i:i + w.size]) * w
    sig = sig / np.max(np.abs(sig)) * 0.99
    sig = sig.astype(np.float64)

    print(f"{'block':>6} {'brutal':>10} {'smooth':>10} {'repaired':>10} "
          f"{'clipped(B/S/R)':>22}")
    results = {}
    for block in (64, 128, 256, 512, 1024, 2048):
        b = meltdown_brutal(sig, 0.98, boost=8.0, block=block)
        s = meltdown_smooth(sig, 0.98, boost=8.0, block=block, smooth_amount=0.5)
        r = declip_trace_replace(b, 0.98, method="pchip")
        results[block] = (b, s, r)
        print(f"{block:>6} {hf_ratio_db(b, sr):>9.2f}dB {hf_ratio_db(s, sr):>9.2f}dB "
              f"{hf_ratio_db(r, sr):>9.2f}dB "
              f"{clipped_count(b):>8}/{clipped_count(s)}/{clipped_count(r):<8}")

    b, s, r = results[512]
    wavfile.write("meltdown_brutal.wav", sr, b.astype(np.float32))
    wavfile.write("meltdown_smooth.wav", sr, s.astype(np.float32))
    wavfile.write("meltdown_repaired.wav", sr, r.astype(np.float32))
    print("\nwrote meltdown_{brutal,smooth,repaired}.wav (48 kHz, float32)")

if __name__ == "__main__":
    main()