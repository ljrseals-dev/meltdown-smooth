"""Builds samples/ and results/ : same torture signal, 512-sample host buffer, boost=8."""
import numpy as np, json
from scipy import signal
from scipy.io import wavfile
from meltdown_smooth import meltdown_brutal, meltdown_smooth, declip_trace_replace
from meltdown_butter import meltdown_butter, rbj_butterworth_lp
from meltdown_smooth import required_gain, running_min_envelope

SR, BLOCK, CEIL, BOOST = 48000, 512, 0.98, 8.0

def torture():
    t = np.arange(int(SR * 2.0)) / SR
    s = 0.05 * np.sin(2 * np.pi * 1000 * t)
    for c in np.arange(0.2, 2.0, 0.5):
        i = int(c * SR); w = np.hanning(int(0.02 * SR))
        s[i:i + w.size] += 0.9 * np.sin(2 * np.pi * 220 * t[i:i + w.size]) * w
    return s / np.max(np.abs(s)) * 0.99

def hf(y, cut=8000):
    sos = signal.butter(8, cut, "hp", fs=SR, output="sos")
    return 20 * np.log10(np.sqrt(np.mean(signal.sosfiltfilt(sos, y) ** 2)) + 1e-12)

def metrics(y, x):
    d = np.abs(np.diff(y))
    edge = d[np.arange(BLOCK, len(y), BLOCK) - 1]
    ref = np.abs(np.diff(np.clip(x * 1.0, -CEIL, CEIL)))  # not used for pass/fail, context only
    return {
        "HF>8k RMS (dBFS)": round(float(hf(y)), 1),
        "worst block-edge step": round(float(edge.max()), 3),
        "worst sample step (anywhere)": round(float(d.max()), 3),
        "samples pinned at ceiling": int(np.sum(np.abs(y) >= CEIL - 1e-6)),
        "peak": round(float(np.max(np.abs(y))), 3),
        "RMS (dBFS)": round(float(20 * np.log10(np.sqrt(np.mean(y ** 2)))), 2),
    }

x = torture()
b = meltdown_brutal(x, CEIL, boost=BOOST, block=BLOCK)
s = meltdown_smooth(x, CEIL, boost=BOOST, block=BLOCK, smooth_amount=0.5)
r = declip_trace_replace(b, CEIL)
w = meltdown_butter(x, SR, CEIL, boost=BOOST, block=BLOCK, fc=600.0)
# Butterworth followed by the same offline repair, to see if the repair still has work to do
wr = declip_trace_replace(w, CEIL)
outs = {"brutal": b, "smooth": s, "repaired": r, "butterworth": w, "butterworth_repaired": wr}
for k, y in outs.items():
    wavfile.write(f"samples/meltdown_{k}.wav", SR, y.astype(np.float32))
wavfile.write("samples/input_torture.wav", SR, x.astype(np.float32))

M = {k: metrics(y, x) for k, y in outs.items()}
json.dump(M, open("results/defects.json", "w"), indent=2)

keys = list(next(iter(M.values())).keys())
names = list(M)
lines = ["| metric | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
for k in keys:
    lines.append(f"| {k} | " + " | ".join(str(M[n][k]) for n in names) + " |")
# deltas vs the two originals
lines += ["", "Change from Butterworth vs each original (negative HF / step = better):", ""]
for ref in ("brutal", "smooth"):
    dh = M["butterworth"]["HF>8k RMS (dBFS)"] - M[ref]["HF>8k RMS (dBFS)"]
    de = M["butterworth"]["worst block-edge step"] / M[ref]["worst block-edge step"]
    lines.append(f"- vs {ref}: HF {dh:+.1f} dB, block-edge step x{de:.2f}")
open("results/defects.md", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

# block-size sweep
sweep = ["| block | brutal HF | smooth HF | repaired HF | butterworth HF | smooth edge | butterworth edge |", "|---|---|---|---|---|---|---|"]
for blk in (64, 128, 256, 512, 1024, 2048):
    bb = meltdown_brutal(x, CEIL, BOOST, blk); ss = meltdown_smooth(x, CEIL, BOOST, blk)
    rr = declip_trace_replace(bb, CEIL); ww = meltdown_butter(x, SR, CEIL, BOOST, blk)
    e = lambda y: np.abs(np.diff(y))[np.arange(blk, len(y), blk) - 1].max()
    sweep.append(f"| {blk} | {hf(bb):.1f} | {hf(ss):.1f} | {hf(rr):.1f} | {hf(ww):.1f} | {e(ss):.3f} | {e(ww):.3f} |")
open("results/block_sweep.md", "w").write("\n".join(sweep) + "\n")
print("\n".join(sweep))

# plots
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, 1, figsize=(10, 8))
for k, c in (("brutal", "#c0392b"), ("smooth", "#e67e22"), ("repaired", "#8e44ad"), ("butterworth", "#27ae60")):
    f, p = signal.welch(outs[k], SR, nperseg=4096)
    ax[0].semilogx(f[1:], 10 * np.log10(p[1:] + 1e-20), label=k, color=c, lw=1.2)
ax[0].axvline(8000, color="k", ls=":", lw=0.8); ax[0].set_xlim(100, 24000); ax[0].set_ylim(-160, -30)
ax[0].set_title("Power spectrum (Welch) - 512-sample host buffer, boost x8"); ax[0].set_ylabel("dB"); ax[0].legend(); ax[0].grid(alpha=.3)
i0 = int(0.2 * SR); sl = slice(i0 + 300, i0 + 300 + 1100)
tt = np.arange(sl.start, sl.stop) / SR * 1000
for k, c in (("brutal", "#c0392b"), ("smooth", "#e67e22"), ("butterworth", "#27ae60")):
    ax[1].plot(tt, outs[k][sl], label=k, color=c, lw=1)
ax[1].set_title("Waveform zoom around first transient (block edges every 512 samples)"); ax[1].set_xlabel("ms"); ax[1].legend(); ax[1].grid(alpha=.3)
for e in range((sl.start // BLOCK + 1) * BLOCK, sl.stop, BLOCK): ax[1].axvline(e / SR * 1000, color="k", ls=":", lw=.6)
plt.tight_layout(); plt.savefig("results/spectrum_and_waveform.png", dpi=130)
