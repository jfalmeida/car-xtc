# Rear speakers as helpers for the front: result (simulation only)

Question: can the rears, driven by fixed FIR filters (2 inputs, 4 outputs), improve what the driver hears from the front?

Model: `lib.py`, image sources to order 14 (the shared bench stops at 3, too few for bass), rigid-sphere head. Front channel = under-seat woofer + door mid, LR4 at 200 Hz. Rears = 4" BMR in free air, fs 95 Hz, Q 0.85, Sd 37 cm2, 4 mm (typical of a Tectonic TEBM65; **the real driver, its place and its crossover are not confirmed**). Two places tried: side panels and rear shelf. Filters: least squares to the ideal ±30° pair, 8192 taps with 43 ms delay, limited in gain. Measurement errors included in `run1.py` (4 mm, 1 deg, 0.5 dB, 4 deg of phase).

Mean of 6 cabins, side panels, filter from 3 microphone positions, 10 heads within ±20 mm. Stage = dB closer to the target (higher is better); decay = time to fall 20 dB, 80-180 Hz.

| | bass error 70-176 Hz | decay | 150-300 | 300-700 | 700-1500 Hz |
|---|---|---|---|---|---|
| Original | 4.1 dB | 32 ms | 3.3 | 2.5 | -0.3 |
| XTC from 150 Hz + bass EQ per side (1 position) | 2.6 | 36 | 10.4 | 11.6 | 6.7 |
| XTC from 55 Hz, front only | 1.2 | 23 | 18.2 | 13.3 | 7.3 |
| the same + rears 90-200 Hz | 1.0 | 22 | 19.3 | 13.3 | 7.3 |
| the same + rears 90-700 Hz | 1.0 | 22 | 20.5 | 16.2 | 7.7 |

- **Most of the bass gain needs no rears.** Extending the 2x2 filter from 150 down to 55 Hz does it. The rears take 1 to 2 ms more off the decay.
- **The rears help the stage at 300-700 Hz:** +2.5 to +3 dB on average, +0.8 to +4.6 over 8 other cabins (`run3.py`). Almost nothing above 700 Hz (they are not used there).
- **Front and rear must share one clock.** An error of 0.1 ms costs about a third of the gain at 300-700 Hz; 0.3 ms makes it worse than no rears; 1 ms ruins it (`run2.py`). So: one recording, microphone untouched.
- Cabin 12 C warmer: the rears keep about 1 dB of their gain at 300-700 Hz. Head within ±60 mm: about 1.5 dB.
- Travel is not the limit in this model: the BMRs reach 4 mm above 110 dB SPL at the ear.
- The passenger loses about 2 dB of bass and 1 dB at 200-700 Hz, with or without rears.
- Front filter gain: up to 4 dB at 80-200 Hz, 6 dB at 200-700 Hz.

Limits: box-shaped cabin, omnidirectional point speakers, no seats or bodies, no noise in the recording. Whether +3 dB at 300-700 Hz can be heard is untested.
