# Wild ideas and measurement errors: results
Code: common.py (metrics), a.py / a2.py (ideas), b.py / b2.py (errors). Raw output: a.txt, a2.txt, b.txt, b2.txt.
All numbers: full-resolution bins 200-7000 Hz, true simulator H, 40 heads per movement class (a2 signal test: 1 centred + 4 moved heads).
Score = improvement over no filter, mean of the 700-1500 and 1500-3000 bands, median over heads and ears.
Tolerance = first size at which EITHER ear's median score drops to half of its own baseline (left 14.6, right 10.5 dB, still head).
See the .txt files for all bands. b.txt used both ears pooled, which hides one-ear errors: use b2.txt for tolerances (b.txt for the 3-take averaging).
no filter                                0.0/0.0 0.0/0.0 0.0/0.0 0.0/0.0 | 0.0/0.0 0.0/0.0 0.0/0.0 0.0/0.0 || 700-3k 0.0/0.0 | centre tint 0.0 move 0.2/0.8 | IACC 0.34/0.34 S-M 1.4 | gain 0.0
baseline                                 20.8/19.4 13.8/9.3 10.8/9.3 0.9/0.3 | 15.0/11.9 9.6/4.4 7.1/3.0 0.5/0.1 || 700-3k 12.1/8.3 | centre tint 2.7 move 0.3/0.9 | IACC 0.20/0.18 S-M -0.4 | gain 10.0
M/S: mid correction x0                   6.3/6.0 5.5/5.2 5.4/4.3 0.6/0.2 | 6.2/5.2 5.2/4.3 4.8/2.0 0.4/0.1 || 700-3k 5.5/5.0 | centre tint 0.0 move 0.2/0.8 | IACC 0.29/0.29 S-M -0.9 | gain 9.0
M/S: mid correction x0.25                8.3/8.0 7.6/6.6 7.1/6.0 0.7/0.3 | 8.0/7.1 6.8/5.1 6.1/2.8 0.4/0.1 || 700-3k 7.4/6.5 | centre tint 0.7 move 0.2/0.8 | IACC 0.28/0.26 S-M -0.3 | gain 9.1
M/S: mid correction x0.5                 11.4/10.7 10.1/8.0 9.0/7.8 0.8/0.3 | 10.4/9.3 8.4/5.1 7.2/3.5 0.4/0.1 || 700-3k 9.4/7.8 | centre tint 1.4 move 0.2/0.8 | IACC 0.25/0.23 S-M 0.1 | gain 9.2
M/S: mid correction x0.75                16.0/14.8 12.7/9.1 10.5/9.0 0.8/0.3 | 13.4/11.4 9.6/4.8 7.5/3.4 0.5/0.1 || 700-3k 11.4/8.6 | centre tint 2.2 move 0.2/0.8 | IACC 0.23/0.19 S-M -0.0 | gain 9.5
baseline + EQ on mid only                10.5/6.0 13.0/9.2 9.7/7.6 0.9/0.3 | 7.8/5.2 9.1/4.4 6.7/2.4 0.5/0.1 || 700-3k 11.2/8.0 | centre tint 1.9 move 0.3/0.9 | IACC 0.18/0.18 S-M 0.2 | gain 11.1
tape-measure delays us (np.float64(1246.369129990162), np.float64(-691.1894575859864))
RACE, tape-measure delays, g=.7          -1.4/-3.7 0.4/-4.6 -0.3/-3.2 -0.8/-1.1 | -1.1/-3.9 0.2/-4.9 -0.7/-3.4 -0.8/-1.2 || 700-3k 0.1/-0.1 | centre tint 3.5 move 0.2/0.7 | IACC 0.41/0.41 S-M 1.7 | gain 9.2
[9.05000e+01 1.98741e+03 3.20000e-01]
RACE 3 params, perfectly tuned           -0.9/-2.4 0.5/0.2 1.2/1.0 -0.1/-0.6 | -0.8/-2.4 0.5/0.1 1.2/0.7 -0.1/-0.7 || 700-3k 0.9/0.9 | centre tint 1.7 move 0.2/0.7 | IACC 0.33/0.34 S-M 0.8 | gain 3.2
[ 1.26620e+03  4.40000e-01 -1.86553e+03  3.90000e-01]
RACE 4 params, perfectly tuned           -2.0/-4.8 1.7/0.1 0.6/0.1 -0.2/-0.6 | -1.7/-5.0 1.3/-0.1 0.4/0.1 -0.1/-0.7 || 700-3k 1.2/1.0 | centre tint 1.9 move 0.2/0.8 | IACC 0.33/0.32 S-M 0.8 | gain 4.7
[ 1.27372e+03  3.80000e-01 -1.86306e+03  3.20000e-01 -5.00000e-01]
RACE 4 params + slope, tuned             -0.9/-2.3 1.7/0.0 0.7/0.3 -0.5/-1.5 | -0.6/-2.5 1.3/-0.1 0.6/0.2 -0.4/-1.7 || 700-3k 1.3/1.1 | centre tint 1.5 move 0.2/0.7 | IACC 0.32/0.32 S-M 0.6 | gain 6.4
sphere+geometry, no reflections          -2.2/-5.5 -1.0/-2.2 -0.2/-3.3 -0.1/-0.6 | -1.9/-5.7 -1.2/-2.4 -0.8/-3.4 -0.2/-1.0 || 700-3k -0.6/-1.0 | centre tint 3.2 move 0.2/0.7 | IACC 0.29/0.28 S-M 2.6 | gain 7.5
taps model, 1 per path                   -2.2/-4.8 -1.9/-2.3 0.2/-1.4 -0.3/-0.6 | -2.1/-4.9 -1.8/-2.3 0.0/-1.9 -0.4/-0.8 || 700-3k -0.8/-0.9 | centre tint 3.0 move 0.2/0.7 | IACC 0.32/0.33 S-M 1.0 | gain 7.0
taps model, 2 per path                   -0.7/-1.8 -1.1/-2.6 2.1/-0.2 0.3/0.1 | -0.7/-2.0 -1.1/-3.0 0.9/-0.9 0.1/-0.1 || 700-3k 0.4/0.0 | centre tint 2.4 move 0.2/0.7 | IACC 0.26/0.28 S-M 0.3 | gain 10.0
taps model, 4 per path                   1.1/-0.0 0.9/0.1 4.1/3.7 0.5/-0.2 | 0.9/-0.2 0.5/-0.3 3.8/2.0 0.3/-0.5 || 700-3k 2.6/2.3 | centre tint 2.7 move 0.2/0.8 | IACC 0.24/0.23 S-M -1.4 | gain 10.0
taps model, 8 per path                   2.9/2.6 3.2/0.1 2.8/-0.1 0.5/0.2 | 2.9/2.4 2.4/-0.2 1.1/-0.7 0.2/-0.2 || 700-3k 3.3/2.9 | centre tint 2.6 move 0.2/0.7 | IACC 0.20/0.20 S-M -0.7 | gain 10.0
taps model, 16 per path                  3.8/2.6 3.2/0.5 3.5/2.6 0.5/0.3 | 3.7/2.5 2.2/0.1 2.7/1.4 0.3/-0.0 || 700-3k 3.5/2.8 | centre tint 2.8 move 0.2/0.7 | IACC 0.22/0.19 S-M -1.0 | gain 10.0
taps model, 32 per path                  4.2/2.8 3.2/0.5 5.3/5.1 0.6/0.3 | 4.0/2.6 2.3/-0.1 4.4/2.1 0.3/0.0 || 700-3k 4.3/3.2 | centre tint 2.7 move 0.2/0.8 | IACC 0.26/0.22 S-M -0.9 | gain 10.0
noise, per-bin SNR 0 dB: raw 8.5 taps 8/16: 3.6 3.2
noise, per-bin SNR -5 dB: raw 4.7 taps 8/16: 1.8 3.4
153.85850739479065

RACE 4p tuned, NO reflections: gain dB 700-3k 11.7 [ 1.32891e+03  3.10000e-01 -6.50580e+02  7.50000e-01]
  measured filter, no reflections: 22.9
  RACE with reflections x0.75: 1.5
  RACE with reflections x0.5: 2.8
  RACE with reflections x0.25: 6.0
check: 60us+3dB 3.0 undone -0.7 12.3
sliders, judgement noise 0.0 dB, 32 trials: before 6.4 after 10.1 (p10 9.4); limit without column error 10.4
sliders, judgement noise 1.0 dB, 32 trials: before 2.9 after 9.5 (p10 8.7); limit without column error 10.1
sliders, judgement noise 2.0 dB, 32 trials: before 4.7 after 9.5 (p10 7.6); limit without column error 10.4
sliders, judgement noise 4.0 dB, 32 trials: before 5.2 after 6.7 (p10 3.1); limit without column error 10.6
share of frames flagged transient 0.52
always on (baseline)         improvement of panned sounds, centred head: [14.5 14.5 11.1] moved heads: [11.4  7.1  5.9] | centre tint 3.1 dB | centre pumping 0.55 dB
gated by L/R similarity      improvement of panned sounds, centred head: [5.3 5.3 5. ] moved heads: [4.8 4.1 3.8] | centre tint 0.7 dB | centre pumping 0.20 dB
gated, sharper               improvement of panned sounds, centred head: [6.1 6.2 5.8] moved heads: [5.5 4.6 4.1] | centre tint 0.8 dB | centre pumping 0.37 dB
gated, slow 0.4 s            improvement of panned sounds, centred head: [5.1 5.1 4.8] moved heads: [4.6 4.1 3.7] | centre tint 0.9 dB | centre pumping 0.34 dB
transients only (~45 ms)     improvement of panned sounds, centred head: [3.2 2.9 3. ] moved heads: [3.  2.3 2.3] | centre tint 1.6 dB | centre pumping 1.16 dB
M/S fixed (side only)        improvement of panned sounds, centred head: [5.8 5.5 5.3] moved heads: [5.1 4.6 4.4] | centre tint 0.0 dB | centre pumping 0.00 dB
132.46357345581055

H time/base 0.4066483974456787 [14.57401868 10.47845212  9.10188303  6.4929299 ] 20.8/19.4 13.8/9.3 10.8/9.3 0.9/0.3 | 15.0/11.9 9.6/4.4 7.1/3.0 0.5/0.1
heads 16.264328718185425
mic off BOTH ears, random dirs mm  half (worse ear): still   28.8 normal   34.8 | 5:10.0/6.4 10:8.9/6.4 20:6.9/5.0 30:5.2/3.8 45:3.2/2.2 60:1.9/1.1 80:1.0/0.5
head between L/R takes, x (left-right) mm half (worse ear): still   14.9 normal   20.1 | 5:9.3/6.5 10:7.1/6.6 20:3.4/3.3 30:0.9/0.9 45:-1.6/-1.7 60:-2.7/-2.7 80:-2.4/-2.6
head between L/R takes, y (fwd-back) mm half (worse ear): still   35.8 normal   41.8 | 5:10.1/6.4 10:9.3/6.1 20:7.5/5.2 30:6.0/4.2 45:4.1/3.0 60:2.7/2.2 80:1.4/1.1
head between L/R takes, z (up-down) mm half (worse ear): still   66.4 normal   68.8 | 5:10.4/6.5 10:10.2/6.4 20:9.4/6.1 30:8.5/5.7 45:7.2/4.8 60:5.8/3.9 80:4.1/2.5
mic round the head, ear_deg mm arc half (worse ear): still     22 normal   25.3 | 5:9.8/6.4 10:8.7/5.7 20:5.9/4.1 30:3.5/2.5 45:1.0/0.5 60:-0.6/-0.8 80:-1.9/-2.3
head turned between takes, deg     half (worse ear): still   15.3 normal   17.5 | 2:10.2/6.4 5:9.3/6.1 10:7.3/4.8 15:5.3/3.7 20:3.7/2.8 30:1.3/0.6
speaker timing (columns), us       half (worse ear): still   45.3 normal   59.1 | 1:10.5/6.5 5:10.3/6.7 10:9.9/6.8 25:8.0/5.7 50:4.6/3.9 100:0.6/0.3 200:-1.8/-2.0
speaker level (columns), dB        half (worse ear): still   4.21 normal   5.27 | 1:9.9/6.6 2:8.5/6.0 3:7.0/5.1 6:3.4/2.6 9:1.2/0.9
ear gain (rows), dB                half (worse ear): still    >12 normal    >12 | 1:10.5/6.5 3:10.5/6.5 6:10.5/6.5 12:10.6/6.6
ear delay (rows), us               half (worse ear): still  >1000 normal  >1000 | 25:10.5/6.5 100:10.5/6.5 1000:9.4/6.2
mic response common, 1-oct smooth, dB rms half (worse ear): still     >6 normal     >6 | 1:10.5/6.5 3:10.2/6.4 6:9.9/6.3
mic response DIFFERENT per ear, dB rms half (worse ear): still     >6 normal     >6 | 1:10.5/6.5 3:10.3/6.4 6:10.1/6.4
random phase, 1-oct smooth, deg    half (worse ear): still   24.5 normal   34.3 | 5:10.0/6.6 10:7.7/5.5 20:5.6/4.1 40:4.0/3.0 60:1.4/1.0
random mag, 1-oct smooth, dB       half (worse ear): still   4.27 normal   4.85 | 1:10.1/6.5 2:7.7/4.7 3:7.5/5.1 6:2.7/2.4 9:-0.5/-0.8
clock drift uncorrected ppm x 8 s  half (worse ear): still   5.73 normal   7.04 | 2:9.2/6.4 5:5.9/4.5 10:1.8/1.5 20:-1.3/-1.5 50:-1.3/-1.5 100:-0.3/-0.5
noise: -SNR dB (per bin)           half (worse ear): still   4.07 normal   4.94 | -20:10.4/6.5 -10:9.6/6.3 -5:8.9/6.1 0:7.3/5.0 5:5.0/3.2 10:2.1/1.7
random phase per path, deg rms     half (worse ear): still   18.7 normal   24.4 | 2:10.2/6.4 5:9.9/6.3 10:8.5/5.6 20:5.7/3.8 40:2.0/1.4 60:0.8/0.4
random mag per path, dB rms        half (worse ear): still   3.84 normal   5.31 | 0.5:10.2/6.4 1:9.8/6.4 2:8.2/5.9 3:6.7/4.4 6:4.3/3.6 9:-1.8/-2.1
ear recordings swapped [-17.  -16.5 -12.5 -12.4] -28.1/-36.5 -20.5/-23.1 -12.5/-13.9 -1.0/-1.0 | -22.8/-28.5 -16.3/-20.0 -9.1/-12.6 -0.9/-1.0
speaker columns swapped [-4.6 -3.8 -4.4 -3.9] -4.8/-22.1 -4.8/-9.9 -3.8/-7.9 -0.9/-2.2 | -4.9/-22.2 -4.8/-10.1 -4.6/-8.0 -0.8/-2.1
both swapped [-1.9 -2.7 -2.  -2.7] -4.2/-16.9 -3.5/-7.0 -1.0/-5.2 0.2/-0.7 | -4.0/-17.1 -3.2/-7.2 -1.4/-5.6 -0.0/-0.8
150.7092423439026
both swapped [-2.2 -2.3] -4.2/-16.9 -3.5/-7.0 -1.0/-5.2 0.2/-0.7 | -4.0/-17.1 -3.2/-7.2 -1.4/-5.6 -0.0/-0.8
3 takes 10 mm: single vs averaged filter, still / normal [10.5 11.1  7.9  8.2]
3 takes 20 mm: single vs averaged filter, still / normal [8.2 9.4 6.7 7.9]
45.39478158950806
