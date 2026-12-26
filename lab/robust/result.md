# Robust XTC from one measurement: result
Winner: `best.py` `design(Hm)`: per-ear covariance, off-diagonal x exp(-(2*pi*f*8mm/c)^2/2), 1/24-oct smoothing after removing the inter-speaker delay,
leakage weight 4, 300-6000 Hz, 8 dB cap before EQ (9.5 dB peak after), 1/3-oct own-ear level correction. Tuned on seed 5.

bench.report, median/worst-10% improvement in dB (300-700, 700-1500, 1500-3000, 3000-6000)
| seed | filter | still | normal | loose |
|---|---|---|---|---|
|100|baseline|20.8/19.4 13.8/9.3 10.8/9.3 0.9/0.3|15.0/11.9 9.6/4.4 7.1/3.0 0.5/0.1|10.0/6.5 4.2/0.6 3.2/-0.0 0.0/-0.4|
|100|best|22.8/21.4 14.2/8.9 11.7/10.9 6.1/5.5|15.7/12.4 10.5/4.7 9.3/6.3 3.7/1.3|10.5/6.6 5.5/0.4 5.4/2.4 0.8/-1.3|
|777|baseline|21.3/19.4 14.3/9.1 10.8/8.8 0.9/0.3|15.0/12.9 9.3/4.3 7.7/3.1 0.5/0.1|10.0/7.4 4.8/0.3 4.1/-0.4 0.1/-0.3|
|777|best|22.8/21.4 14.5/8.7 11.6/10.8 6.0/5.6|15.8/13.1 10.1/5.2 9.1/6.1 3.8/1.4|10.6/7.9 6.3/0.6 5.8/2.0 1.2/-1.2|

Real multi-position references (seed 777, normal; same leakage weight, EQ and cap): 3 pos 15.6/13.4 10.8/6.4 9.7/7.1 4.7/2.8; 5 pos 15.7/13.3 10.8/6.2 9.4/6.3 4.6/2.5; 9 pos 15.9/13.5 10.6/6.4 9.8/6.9 4.5/3.5.
Colour, normal, seed 777 (own ear RMS / largest median 1/3-oct deviation / mono RMS), dB: baseline 0.4/0.4/3.0, best 0.8/2.3/3.1. Filter gain peak/rms: 10.0/1.9 vs 9.5/0.8.
Scripts: t1.py-t3.py (exploration, seed 5), final.py (held-out tests). Simulation only.
