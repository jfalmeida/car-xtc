# XTC inside the miniDSP C-DSP 8x12 DL (28 Dec 2026)

Question: can the crosstalk filter run in the DSP that is already in the car, in the place of the Dirac filters?

**So far:** the real DSP took an FIR of ours in its playing memory, kept its flash as it was, and went back to the original after a power cycle. On 29 December 2026, measured at its RCA outputs, **our FIR changes the sound as calculated**. A made-up crosstalk filter of four FIRs was stored in a preset, played as calculated, and survived a power cycle and preset changes. A filter from a recording in a real car has not been tried.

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

## Crosstalk filter in the DSP (29 December 2026, `xtc4.py`, `gravar4.py`)
Input 1 goes to D1 (output 1) and D4 (output 2), input 2 to D2 (output 2) and D5 (output 1). The filter undoes a made-up car without reflections, 250 to 3000 Hz, 640 taps, 5.2 dB of gain.

- All four paths within -39 to -43 dB of the calculation: from the playing memory, stored and loaded again, after a power cycle, and after going to preset 2 and back.
- Separation at the ears of that car, 300-700 / 700-1500 / 1500-3000 Hz: 4 dB without filter, 26 / 35 / 21 calculated, 26 / 34 / 21 with what came out of the DSP. A real car has reflections and a head that moves: expect much less.
- Stored as Dirac Live does it: command 13 to the flash only (flag 40), then `25 pp 02` to load. The other three presets did not change, and the first was put back as it was.
- A preset change is 4 s without sound, with clicks of 1 to 3 ms about 45 dB below the most the DSP can give (at -20 dB of volume). Writing a filter while sound plays clicks at -12 to -16 dB of a tone.
- The on/off words of Routing and Mixer always read back as 1 in the playing memory. Take them from the flash.
- The USB Audio CODEC interface has one sample between its two sides, both playing and recording. Shown with crossed cables; `xtc4.py` takes it out.

## Do the filters of Dirac Live play as we read them? (29 December 2026, `dirac_real.py`)
Seven filters of a real export, one at a time in D1, playing memory only. All seven agree with what the coefficients, gain and delay say: -25 to -31 dB of difference, -32 to -42 dB once the leak of the audio interface is taken out (from its output to its input, 16 ms ahead of the sound that goes through the DSP). So nothing else happens in a channel.

## Keeping the filters of Dirac (`sim_dois.py`, 40 made-up cars)
Error of position only, without the colour of the sound, mean of three bands, dB; and ups and downs of a centred voice. Dirac is a simple stand-in here: one minimum-phase EQ per side.

| Filters | Head in place | 3 cm aside | Voice |
|---|---|---|---|
| Dirac only | -4.6 | -4.6 | 5.2 dB |
| Dirac on D1 and D2, crossed ones ours | -6.4 | -5.9 | 5.1 |
| Dirac outside 250-3500 Hz, all four ours inside | -7.9 | -6.7 | 2.4 |
| All four from nothing | -8.1 | -6.9 | 2.3 |

Plan for the car: preset 1 Dirac only, preset 2 the same with D4 and D5 of ours, preset 3 the third row.

## Files
- `dirac_real.py`: needs an export of one's own, which is not here. `sim_dois.py [cars] [processes]`: the table above.
- `xtc4.py`: the four filters, playing memory only. `gravar4.py`: stores them in preset 1, checks, and puts it back.
- `medir.py`: sweeps through the DSP with an audio interface. `presets.py`: does the sound change with each form of the preset command?
- `testar.py`: the write test. Amplifiers off. It can only write inside the FIR of D7 and only in the playing memory. It needs the recordings and `build/usbhost`, so it runs in the bench folder, not here.
- `analisar.py`, `sequencia.py`, `filtros.py`: read recordings. They do not talk to the DSP.

## Open
A filter from a recording in a real car, and whether it sounds better than Dirac there.
