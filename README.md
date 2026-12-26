# car-xtc

Measured crosstalk cancellation (XTC) for a car, tested on YouTube before buying any hardware.

**Status:** version 1.0 of the userscript worked on real YouTube in Firefox for Android, with some dropouts. Version 2.x has run only in desktop Chromium. All filter results so far come from simulated cars: nothing has been measured in a real one.

## The userscript
`xtc-youtube.user.js` runs the sound of YouTube through a measured 2x2 filter and switches between the modes in the filter file: 

- **Original:** untouched.
- **Alinhado:** only left/right delay and level.
- **Sala 30°:** each ear gets what an ideal pair of speakers at ±30° would give it.
- **Largo 45°:** the same at ±45°.
- **Separado:** full crosstalk cancellation, like headphones.

It has a blind mode and two sliders to centre the voice by ear. An optional centre slider (off by default) lowers what both channels share, for more space and a more distant voice. Test noise on one channel checks a filter by ear: with Separado it should sit beside your head, with Sala 30° about 30° to that side, with Original at the speaker. It works on Firefox for Android and on a computer; a laptop copes better with the long filters. The panel is in Portuguese.

1. In Firefox, install the Violentmonkey add-on.
2. Open [this link](https://raw.githubusercontent.com/jfalmeida/car-xtc/main/xtc-youtube.user.js) in Firefox and confirm the install.
3. Open m.youtube.com, play a video, tap **Importar filtro** and pick `XTC_teste.json`. With headphones, "Só esquerdo" plays only on the left and "Só direito" only on the right. That proves the script works.
4. For the real thing, import the `XTC_filtro.json` made from your own measurements.

## Making a filter
Needs Python with numpy, scipy and soundfile.

### Guided recording (one take)
`XTC_guia.flac` (7 min 13 s) is a spoken track in European Portuguese. It gives you two level checks, then tells you where to put the microphone for each sweep. Play it in the car and record all of it in one go, without pausing: mono WAV, 48 kHz, no processing.

```
python3 xtc.py split recording.wav              L1.wav R1.wav L2.wav R2.wav
python3 xtc.py filters L1.wav R1.wav L2.wav R2.wav --angles 21 48
python3 xtc.py export "My car"                  XTC_filtro.json
```

### Without the guide
`python3 xtc.py sweep` writes `XTC_sweep.wav` (36 s: left, right, left, right). Record the whole file four times, as L1, R1, L2 and R2, then run `filters` and `export`.

### Either way
`--angles` is the direction of the left and right speaker, in degrees from straight ahead, seen from the driver's head. Use one measurement microphone at the ear canal entrance, sitting in the driving position: left ear, right ear, and both again. The second pair only checks the result. Play the sweeps through the same path you will listen through, and do not touch the volume or the microphone gain once the levels are set.

A filter is valid only for the system, tuning, volume, seat position and roughly the cabin temperature it was measured with.

## Credits
The voice in `XTC_guia.flac` is synthetic: Piper, pt_PT "tugão" (medium), trained on a CC0 dataset.

## Flat modes
`xtc_plano.py` takes the same `filters` and `export` commands as `xtc.py` and adds two modes, Plano 30° and Plano sep. Their filters keep the loudspeaker signal nearly flat and cancel mostly through phase. The idea comes from the BACCH work (US patent 9,167,344), so keep this part private.

## Lab
`lab/` holds the simulator and the experiments behind these choices, each with its `result.md`. All of it is simulation, with paths from the original workspace (`/home/claude/lab`).
