| metric | brutal | smooth | repaired | butterworth | butterworth_repaired |
|---|---|---|---|---|---|
| HF>8k RMS (dBFS) | -71.1 | -56.9 | -61.3 | -87.4 | -87.4 |
| worst block-edge step | 0.055 | 0.644 | 0.055 | 0.055 | 0.055 |
| worst sample step (anywhere) | 0.13 | 0.644 | 0.13 | 0.09 | 0.09 |
| samples pinned at ceiling | 1016 | 0 | 0 | 0 | 0 |
| peak | 0.98 | 0.91 | 0.979 | 0.978 | 0.978 |
| RMS (dBFS) | -10.12 | -10.22 | -10.19 | -10.18 | -10.18 |

Change from Butterworth vs each original (negative HF / step = better):

- vs brutal: HF -16.3 dB, block-edge step x1.00
- vs smooth: HF -30.5 dB, block-edge step x0.09
