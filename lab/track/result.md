# Head-tracked XTC (simulation only)
Values: improvement over no filter, dB, median/worst 10%; bands 300-700, 700-1500, 1500-3000, 3000-6000 Hz. Columns split by | are listed per block.

## Final (every bin, scored with bench.sep) - final.py
First block: still | normal | loose. The "9 free poses" rows include 2 mm / 0.7 deg pose-label error and 30 dB SNR (3 random captures).
```
HEADS STILL IN PLACE, perfect tracker
static                        20.8/ 19.4  13.8/  9.3  10.8/  9.3   0.9/  0.3 |  15.0/ 11.9   9.6/  4.4   7.1/  3.0   0.5/  0.1 |  10.0/  6.5   4.2/  0.6   3.2/ -0.0   0.0/ -0.4
3 x positions, crossfade      22.5/ 19.5  14.5/  9.5  11.1/  9.7   0.9/  0.4 |  18.9/ 14.4  12.2/  8.1  10.0/  8.0   0.8/  0.3 |  14.1/  9.4   8.7/  3.9   6.6/  2.9   0.6/  0.2
3 x positions, switch         20.8/ 19.4  13.8/  9.3  10.8/  9.3   0.9/  0.3 |  17.8/ 14.1  11.1/  7.8   8.9/  5.7   0.9/  0.3 |  13.8/  9.4   8.7/  3.9   6.1/  2.3   0.6/  0.2
3x3 x-y 30 mm, crossfade      23.7/ 19.2  14.8/  9.2  10.7/  9.6   0.9/  0.4 |  19.8/ 17.0  15.4/  7.5   9.4/  6.4   0.8/  0.3 |  17.1/ 15.0  14.1/  8.8   9.0/  6.5   0.9/  0.3
9 free poses, model           23.9/ 19.9  14.8/  9.7  11.2/  9.9   0.9/  0.4 |  21.8/ 18.9  15.8/  9.7  10.8/  8.8   0.8/  0.4 |  19.1/ 16.9  15.2/ 10.3   8.6/  4.7   0.7/  0.3
9 free poses, 5x5 table       23.1/ 19.4  14.9/  9.1  11.3/  9.7   0.9/  0.4 |  20.5/ 18.1  15.7/  9.2  10.5/  8.3   0.8/  0.3 |  17.2/ 15.5  14.0/  9.1   8.4/  4.9   0.7/  0.3
oracle                        24.8/ 20.1  15.2/ 10.2  11.1/ 10.1   1.0/  0.4 |  22.7/ 19.1  16.9/ 10.2  11.2/  9.7   0.9/  0.4 |  20.4/ 17.6  18.3/ 11.1  11.1/  9.0   1.1/  0.4
MOVING, webcam noise x 2 mm, y 8 mm, yaw 2 deg; predictor on
normal calm static  15.2/ 10.6   8.4/  4.4   7.1/  2.4   0.4/ -0.0
normal calm 3 x positions, crossfade   cable 70ms  17.9/ 13.6  12.2/  7.3   9.7/  6.6   0.9/  0.3 | BT 250ms  17.6/ 13.5  10.9/  7.1   9.2/  5.8   0.8/  0.3
normal calm 9 free poses, 5x5 table    cable 70ms  19.5/ 16.9  14.9/  8.5  10.1/  7.2   0.8/  0.3 | BT 250ms  18.2/ 16.3  13.1/  8.1   9.6/  6.4   0.7/  0.3
normal restless static  16.3/ 10.9   9.5/  5.0   7.4/  4.0   0.5/  0.1
normal restless 3 x positions, crossfade   cable 70ms  18.8/ 12.7  12.6/  6.9   9.5/  6.7   0.7/  0.3 | BT 250ms  18.1/ 12.4  11.4/  6.4   8.7/  5.5   0.7/  0.2
normal restless 9 free poses, 5x5 table    cable 70ms  19.2/ 16.5  13.9/  8.2   9.8/  7.6   0.8/  0.3 | BT 250ms  17.9/ 14.6  11.9/  7.4   9.2/  5.8   0.8/  0.3
loose calm static   9.9/  5.7   3.9/ -0.3   3.5/ -0.6   0.1/ -0.4
loose calm 3 x positions, crossfade   cable 70ms  12.8/  7.6   7.2/  2.8   6.5/  1.4   0.5/  0.0 | BT 250ms  12.3/  7.6   6.9/  2.8   5.5/  0.7   0.5/  0.0
loose calm 9 free poses, 5x5 table    cable 70ms  16.4/ 13.4  12.1/  7.5   8.1/  3.5   0.6/  0.2 | BT 250ms  15.3/ 11.5  10.7/  6.7   7.2/  2.6   0.6/  0.2
loose restless static  11.5/  5.9   5.4/  0.6   3.7/  0.5   0.2/ -0.3
loose restless 3 x positions, crossfade   cable 70ms  14.8/  6.7   9.7/  3.1   7.7/  2.3   0.6/  0.1 | BT 250ms  14.0/  6.7   9.0/  2.6   6.1/  2.3   0.6/  0.0
loose restless 9 free poses, 5x5 table    cable 70ms  17.2/ 12.3  12.9/  6.9   8.6/  4.2   0.7/  0.3 | BT 250ms  14.6/ 10.1   9.7/  5.6   6.5/  2.7   0.5/  0.2
```

## Findings
- Exploration scripts use every 4th bin; the static filter matches the bench reference within about 0.2 dB.
- Axis (e1.py): sideways x dominates, fore-aft y is second, yaw is small. The head turns about its own centre here; a real neck also shifts the ears.
- Geometry from one centre measurement (e1.py): no gain, worse at 700-1500 Hz. Reflections do not shift with the direct sound.
- Grids (e2.py, e3.py): yaw-only grids fail. x spacing 20 mm works; switching at 40 mm gives nothing for normal movement. Complex H interpolation is best at 30-40 mm; delay alignment and log-magnitude do not help; filter crossfade is nearly as good up to 20 mm.
- Free poses (e3.py, e6.py): kernel sinc(k d) on ear displacement plus a scaled direct-sound mean. 9 poses come close to the oracle; pose labels should be within about 2 mm.
- Tracker error and lag (e5.py): 2 mm and 1 deg nearly free; 5 mm acceptable; 10 mm loses most of the benefit. 50 ms harmless, 150 ms small, 300 ms without prediction loses all of the 9-pose gain (most of the 3-position gain) for fast normal movement.
- Height (e4.py): 40 mm of height error removes much of the gain.

## Motion model (e5.py)
Gaussian x, y, yaw with the RMS of the bench ranges (normal 11.5 mm / 2.3 deg, loose 23 mm / 4.6 deg). calm: PSD 1/(1+(f/0.1 Hz)^2), cut at 1 Hz. restless: flat 0.02-1 Hz. White tracker noise per 30 fps frame. Predictor: least-squares linear, 2 s history, trained on a separate track of the same model (optimistic).

## Robustness runs (e6.py)
```
scatter N5 label 0mm/0.0deg nz0.005 snr30  21.0/ 18.6  15.4/  9.3  10.5/  8.6   0.7/  0.4 |  18.7/ 16.4  14.8/  9.7   8.9/  5.3   0.7/  0.3
scatter N5 label 0mm/0.0deg nz0.05 snr30  19.3/ 16.5  14.6/  8.5  10.1/  8.3   0.7/  0.3 |  15.7/ 12.2  13.5/  8.8   8.6/  4.7   0.7/  0.3
scatter N5 label 2mm/0.7deg nz0.005 snr30  20.5/ 18.6  14.7/  9.2  10.1/  8.1   0.7/  0.3 |  18.5/ 16.0  13.8/  9.1   8.4/  5.1   0.7/  0.3
scatter N5 label 2mm/0.7deg nz0.05 snr30  19.2/ 16.5  14.5/  8.3   9.9/  7.9   0.7/  0.3 |  15.7/ 12.2  13.2/  8.5   8.3/  4.7   0.7/  0.3
scatter N5 label 5mm/1.7deg nz0.005 snr30  20.1/ 17.5  13.3/  8.1   9.2/  5.7   0.6/  0.2 |  17.6/ 14.3  12.1/  7.7   7.0/  2.9   0.5/  0.0
scatter N5 label 5mm/1.7deg nz0.05 snr30  18.9/ 16.3  13.5/  7.7   9.5/  6.9   0.6/  0.3 |  15.6/ 11.8  12.1/  7.4   7.7/  3.7   0.6/  0.3
scatter N9 label 0mm/0.0deg nz0.005 snr30  21.7/ 18.8  16.2/  9.5  10.7/  9.2   0.9/  0.4 |  19.6/ 17.3  16.3/ 10.7   9.6/  6.7   0.9/  0.4
scatter N9 label 0mm/0.0deg nz0.05 snr30  20.4/ 17.8  15.6/  9.0  10.4/  8.8   0.9/  0.3 |  17.3/ 14.9  15.2/  9.8   9.1/  6.0   0.8/  0.4
scatter N9 label 2mm/0.7deg nz0.005 snr30  21.6/ 18.7  15.8/  9.5  10.6/  8.6   0.9/  0.3 |  19.3/ 17.3  15.8/ 10.1   9.3/  4.8   0.8/  0.3
scatter N9 label 2mm/0.7deg nz0.05 snr30  20.3/ 17.7  15.4/  9.1  10.2/  8.6   0.9/  0.4 |  17.1/ 14.8  14.8/  9.8   8.9/  5.6   0.8/  0.4
scatter N9 label 5mm/1.7deg nz0.005 snr30  20.8/ 18.5  14.4/  9.2   9.9/  7.2   0.7/  0.3 |  18.7/ 16.4  13.1/  8.9   8.1/  2.7   0.6/ -0.0
scatter N9 label 5mm/1.7deg nz0.05 snr30  20.0/ 17.4  14.4/  8.8  10.0/  7.8   0.9/  0.3 |  16.8/ 14.2  13.5/  9.3   8.4/  4.1   0.7/  0.3
scatter N15 label 0mm/0.0deg nz0.005 snr30  23.1/ 18.7  16.3/  9.5  10.8/  9.3   0.9/  0.4 |  20.0/ 17.7  16.9/ 10.8   9.9/  7.8   1.1/  0.4
scatter N15 label 0mm/0.0deg nz0.05 snr30  21.0/ 18.2  16.3/  9.2  10.6/  9.2   0.9/  0.4 |  18.4/ 15.8  15.9/ 10.4   9.4/  7.1   0.9/  0.4
scatter N15 label 2mm/0.7deg nz0.005 snr30  22.2/ 18.6  16.2/  9.6  10.7/  9.2   0.9/  0.4 |  19.8/ 17.5  16.3/ 10.2   9.8/  7.5   1.0/  0.4
scatter N15 label 2mm/0.7deg nz0.05 snr30  21.0/ 18.2  16.1/  9.3  10.5/  9.1   0.9/  0.4 |  18.3/ 15.7  15.8/ 10.3   9.4/  7.0   1.0/  0.4
scatter N15 label 5mm/1.7deg nz0.005 snr30  21.4/ 18.3  15.5/  9.6  10.5/  8.5   0.9/  0.3 |  19.2/ 16.6  14.2/  9.3   9.1/  5.2   0.8/  0.3
scatter N15 label 5mm/1.7deg nz0.05 snr30  20.6/ 17.9  15.4/  9.3  10.4/  8.7   0.9/  0.4 |  17.8/ 15.2  14.8/  9.7   9.2/  6.2   0.9/  0.4
static averaged over 9 poses +-20mm  15.3/ 12.3  10.2/  5.5   8.2/  5.8   0.4/ -0.0 |  10.5/  6.7   6.2/  2.3   5.6/  1.6   0.1/ -0.2
3x bias x 0  19.2/ 14.7  12.2/  8.2  10.0/  8.0   0.9/  0.3 | avg of both signs  19.2/ 14.7  12.2/  8.2  10.0/  8.0   0.9/  0.3
3x bias x 3  19.0/ 14.4  12.3/  7.9   9.4/  7.1   0.8/  0.3 | avg of both signs  19.1/ 14.5  12.2/  7.9   9.6/  7.6   0.9/  0.3
3x bias x 5  18.5/ 14.2  12.1/  7.4   8.9/  6.1   0.7/  0.3 | avg of both signs  18.6/ 14.0  11.9/  7.7   9.1/  7.3   0.9/  0.3
3x bias x 10  16.6/ 13.4  10.6/  5.7   8.0/  3.7   0.6/  0.3 | avg of both signs  16.7/ 13.5  10.1/  6.2   7.7/  5.7   0.9/  0.2

real	2m11.932s
user	0m58.715s
sys	0m0.124s
```
