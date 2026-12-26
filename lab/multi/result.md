# More than two speakers for XTC: result (simulation only)

Improvement over unfiltered dash mids, dB, median/worst 10 %, bands 300-700, 700-1500, 1500-3000, 3000-6000 Hz.
Files: `lib.py` (design + near-field sphere), `pre.py` (responses), `final.py` (tuning), `main.py` -> `main.log` (all layouts, 3 movements, hot cabin, drift, passenger), `cond.py` -> `cond.log`, `confirm.py` -> `report.log` (bench.report) and `cabins.log` (4 other random cabins).

Design: C = C0 + D, least squares over 12 windowed measured head positions (seed 1, +-40 mm, +-8 deg), own-ear target = own-side dash mid at each position, crosstalk rows weighted x3, regularisation 1e-3 of the mean energy, 10 dB cap, soft speaker band limits. Settings chosen on validation heads (seed 7), scored on seed 100.

| normal movement | 300-700 | 700-1500 | 1500-3000 | 3000-6000 | own-ear tone error rms |
|---|---|---|---|---|---|
| baseline (1 position) | 15.0/11.9 | 9.6/4.4 | 7.1/3.0 | 0.5/0.1 | 0.5 dB |
| mids, 12 positions | 17.4/11.8 | 9.8/6.7 | 10.0/4.0 | 4.6/1.6 | 6.5 |
| mids+doors | 22.7/15.8 | 18.6/16.8 | 13.9/11.0 | 4.6/1.6 | 4.5 |
| mids+tweeters | 17.4/11.8 | 9.8/6.7 | 9.1/7.9 | 8.0/6.8 | 3.6 |
| mids+centre | 21.5/16.5 | 13.8/11.3 | 12.9/10.8 | 5.7/3.2 | 3.8 |
| mids+rear | 21.6/15.3 | 15.3/13.2 | 10.3/5.7 | 3.2/0.8 | 4.9 |
| mids+doors+tw | 22.7/15.8 | 18.6/16.8 | 12.0/9.9 | 8.0/6.8 | 1.5 |
| mids+doors+tw+centre | 24.2/17.6 | 19.8/19.0 | 13.0/11.3 | 8.0/6.9 | 1.0 |
| all | 25.8/17.7 | 20.4/19.0 | 12.3/10.5 | 7.6/6.4 | 0.9 |
| mids+doors+tw, ONE position | 17.9/11.6 | 12.9/9.2 | 8.3/4.4 | 3.3/0.6 | 0.5 |
| headrest close, no filter | 11.8/2.8 | 10.9/9.6 | 16.5/13.6 | 15.4/11.0 | - |
| headrest close, 1 position | 25.7/13.3 | 19.4/14.1 | 20.2/13.8 | 15.2/10.8 | 0.0 (own reference) |
| headrest behind, no filter | 7.8/-0.3 | 8.7/7.5 | 12.2/9.9 | 11.1/6.5 | - |
| headrest behind, 1 position | 22.8/13.0 | 18.0/12.3 | 16.5/11.1 | 10.6/5.6 | 0.1 (own reference) |

Headrest close = 17 cm to the side, 4 cm behind head centre; behind = 15 cm, 12 cm. The headrest tone error is against the headrest itself, not the dash mids.

- Conditioning: mids alone have notches at 560-685 Hz (cond 26, 23 dB gain), 840-1026 (23, 22 dB), 1.25-1.9 kHz (20-27, 20-25 dB) and above 3.4 kHz (13-29, 17-25 dB). Doors fix 0.45-2.3 kHz (at most 7 dB needed); tweeters fix >3.4 kHz (at most 2 dB); neither fixes the 2.8-3.4 kHz handover well.
- Positions matter: 1 -> 3 -> 6 -> 12 positions, mids+doors+tw, loose, 700-1500 Hz: 7.7 -> 14.5 -> 15.3 -> 16.0.
- Cabin 12 C warmer than when measured, filter unchanged: baseline 8.7/3.3/3.2/0.0, mids+doors+tw+centre 11.8/9.1/7.1/3.5, headrest close 21.0/18.0/18.2/12.3 (medians, 12 heads).
- Failed: dipole behind the wheel (natural separation about 1 dB, ill-conditioned); headliner alone; tight narrow headrest; mids playing with headrest only cancelling (worse above 3 kHz, collapses when warm).
- Passenger: programme level changes -9 to +5 dB per band over all layouts, -1.7 to +1.3 dB for mids+doors+tw+centre. Level only, not colour or image.
- Limits: image-source box, rigid sphere, omnidirectional point speakers, no door directivity, no seat/headrest body, no torso or pinna. Doors above 1.5 kHz are therefore optimistic.
