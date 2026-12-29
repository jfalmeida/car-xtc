# XTC inside the miniDSP C-DSP 8x12 DL (28 Dec 2026)

Question: can the crosstalk filter run in the DSP that is already in the car, in the place of the Dirac filters?

**So far:** the real DSP took an FIR of ours in its playing memory, kept its flash as it was, and went back to the original after a power cycle. On 29 December 2026, measured at its RCA outputs, **our FIR changes the sound as calculated**. A real crosstalk filter has not been tried in it yet.

## Idea
Routing and Mixer sit before and after the eight Dirac FIRs, so four of them make a 2x2 filter: L>L, L>R, R>L, R>R for mids and tweeters. Sub and woofers keep Dirac on three other channels. Each FIR has 640 taps (13.3 ms).

## Simulation (`sim_atraso.py SEED`, three made-up cars)
Error against ideal loudspeakers at +-30 degrees, dB, at about 6 dB of filter gain; head in place, 300-700 / 700-1500 / 1500-3000 Hz.

| Filter | Error | Ripple of a centred voice |
|---|---|---|
| Best single filter per channel, no crossing | -6.7 / -2.8 / -1.7 | 4.3 dB |
| 640 taps, 8 ms delay | about -8.9 / -4.3 / -4.8 | 2.3 dB |
| 640 taps + 30 biquads side by side, 8 ms (the DSP starts them after the 640 taps: to be done again) | -9.4 / -4.4 / -4.7 | 2.5 dB |
| 4096 taps, 25 ms | about -10.7 / -5.8 / -5.7 | 2.2 dB |

With the head 3 cm to the side the gain above 1.5 kHz is gone; at 6 cm it is worse than no crossing. The first row is not Dirac: it is the limit of one filter per channel for this target.

## What an export of Dirac Live writes
Seen by recording four normal exports with the owner's licence (`gravar.patch` for the USB bridge of the c-dsp project). The contents of the licence and identity commands are never recorded. The recordings are not in this repository.

For channel c (0 to 7), b = 1976 + 833 c: gain at b+3, delay at b+6, FIR at b+43 (640 float32, first tap first), 30 biquads at b+683 (b0 b1 b2 -a1 -a2), added to the FIR but fed 640 samples later: they carry on where it ends (measured at the RCA outputs on 29 December 2026). Main tap always at 384 samples (8.0 ms). No checksum in what is sent. Check: FIR plus biquads gives 0.0 dB outside the corrected range.

## Tests on the real DSP (channel D7)
- Flash: all 790 values equal to the export.
- Playing memory: the 640 of the FIR equal; the 150 of the biquads read as zeros.
- FIR rewritten in the playing memory only (command 13, flag A0): read back equal, first with the same filter, then with ours (-6 dB). Flash unchanged. Original back after a power cycle.

## Sound at the RCA outputs (channel D1, 29 December 2026, `medir.py fir`, run twice)
Left output against the right one, which is not touched. Playing memory only.

| Written | Agrees with | Difference |
|---|---|---|
| FIR of two taps, 0.40 and 0.25 | new FIR + old biquads | -31 dB |
| the same, biquads at zero | new FIR alone | -20 dB |
| one tap, -6 dB | new FIR alone | -20 dB |
| original again | original | -47 dB, as two takes of the same |

So the biquads can be switched off with zeros in the playing memory, though they always read as zeros. What is left at -20 dB is in the lows, and is the crosstalk between the two sides that was already there (-20 dB at 20 Hz).

## Files
- `medir.py`: sweeps through the DSP with an audio interface. `presets.py`: does the sound change with each form of the preset command?
- `testar.py`: the write test. Amplifiers off. It can only write inside the FIR of D7 and only in the playing memory. It needs the recordings and `build/usbhost`, so it runs in the bench folder, not here.
- `analisar.py`, `sequencia.py`, `filtros.py`: read recordings. They do not talk to the DSP.

## Open
Clicks while writing with music, four channels at a time, and a real crosstalk filter.
