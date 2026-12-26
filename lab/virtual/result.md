# What should XTC in the car aim for? (simulation only, nobody listened)
Model: bench.py (sphere head, box car, mid speakers). Reference: ideal +-30 deg pair without reflections, same moved head.
Azimuth model: cross-correlation at the sphere's ITD in 1/3-octave bands 315-1250 Hz (70 %) + Huber ILD distance, 4 dB scale (30 %), on about the first 8 ms at the ears.
Pos = rms image error over 7 pans, against the +-30 room (so +-30 has a home advantage; wider targets "err" by design).
Centre = 90th percentile of the error of the centre image. Blur = std of azimuth across bands for the centre. Moves = heads('normal') / heads('loose'), 24 heads each.

| mode | pos n/l | centre n/l | blur n | width (still) | centre tone vs flat / vs room | peak gain / row headroom |
|---|---|---|---|---|---|---|
| untouched | 56/54 | 84/87 | 27 | 56 | 2.0/3.3 | 0/0 |
| delay+gain | 6.8/9.6 | 12/16 | 28 | 53 | 1.6/2.5 | 0/0 |
| current XTC | 63/61 | 84/87 | 60 | 91 | 1.6/3.3 | 10/11.8 |
| current XTC + align | 24/27 | 9/9 | 29 | 91 | 1.8/3.5 | 9.9/11.4 |
| full, 4 dB cap | 17/20 | 4/5 | 2 | 83 | 0.9/2.9 | 4/6.7 |
| **+-30, 4 dB cap** | 3.1/5.1 | 4/5 | 2 | 56 | 2.9/0.9 | 4/6.5 |
| +-30, half far-ear path, 4 dB | 4.4/7.1 | 4/5 | 2 | 61 | 1.7/1.7 | 4/6.4 |
| +-45, 4 dB | 9.2/9.4 | 2/3 | 3 | 87 | 2.9/3.3 | 4/6.4 |
| +-60, 6 dB | 36/36 | 2/4 | 1 | 131 | 3.9/5.0 | 6/8.6 |
| +-90, 6 dB | 48/46 | 3/4 | 2 | 161 | 4.1/5.1 | 6/8.8 |
(run.py, 'vs30 300-1500' and '300-6k' are close to 300-3k; side gain, frequency-dependent angle and others are in run.py output / res.pkl.)

Gain without a cap (gain.py, 330-2700 Hz, rms): mid 9.8 full / 9.8 +-30; tweeters 9.2 / 7.9; doors 12.3 / 11.5. The target barely changes the gain; the car's response sets it.
Unknown row delay: within-row differences give p+q; tape-measured speaker angles split it. 8 deg angle error moves the centre by up to about 4 deg, 100 us by about 6 deg. trim_us corrects it by ear.
Limits: same sphere in design and test, reflection-free reference, simple azimuth model, no precedence or pre-ringing model, one box car.
