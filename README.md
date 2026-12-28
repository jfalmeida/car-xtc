# car-xtc

Measured crosstalk cancellation (XTC) for a car, tested on YouTube before buying any hardware.

**Status:** version 1.0 of the userscript worked on real YouTube in Firefox for Android, with some dropouts. Version 2.x has run only in desktop Chromium. All filter results so far come from simulated cars: nothing has been measured in a real one.

## The userscript
`xtc-youtube.user.js` runs the sound of YouTube through a measured 2x2 filter and switches between the modes in the filter file: 

- **Original:** untouched.
- **Alinhado:** only left/right delay and level.
- **Sala 30°:** each ear gets what an ideal pair of speakers at ±30° would give it.
- **Sala 30° mais:** the same, with a finer common EQ on the centred voice.
- **Sala longa:** the same with longer filters from 150 Hz up: less drag after drums, at the cost of more computing.
- **Sala máxima:** the driest and most focused, from both takes of the recording. Works best with a still head and costs a little volume.

It has a blind mode and two sliders to centre the voice by ear. An optional centre slider (off by default) lowers what both channels share, for more space and a more distant voice. Test noise on one channel checks a filter by ear: with Sala 30° it should sit about 30° to that side, with Original at the speaker. It works on Firefox for Android and on a computer; a laptop copes better with the long filters. The panel is in Portuguese.

1. In Firefox, install the Violentmonkey add-on.
2. Open [this link](https://raw.githubusercontent.com/jfalmeida/car-xtc/main/xtc-youtube.user.js) in Firefox and confirm the install.
3. Open m.youtube.com, play a video, tap **Importar filtro** and pick `XTC_teste.json`. With headphones, "Só esquerdo" plays only on the left and "Só direito" only on the right. That proves the script works.
4. For the real thing, import the `XTC_filtro.json` made from your own measurements.

`XTC_auscultadores.json` is a headphone preview made with a simulated, tuned car. It is not for loudspeakers.

## CamillaDSP on a Mac
`python3 camilla.py XTC_filtro.json` plays everything on the Mac through [CamillaDSP](https://github.com/HEnquist/camilladsp) with the same filter file, and switches mode while it plays. It needs the `camilladsp` program (3 or 4) and BlackHole 2ch. With version 4 it adds a mode with CamillaDSP's own RACE crosstalk cancellation, which uses no measurement. Turn the userscript off while using it. Tested with CamillaDSP 3.0.1 and 4.0.0 on Linux; the Mac side is untested.

## Making a filter
Needs Python with numpy, scipy and soundfile.

### Guided recording (one take)
`XTC_guia.flac` (7 min 13 s) is a spoken track in European Portuguese. It gives you two level checks, then tells you where to put the microphone for each sweep. Play it in the car and record all of it in one go, without pausing: mono WAV, 48 kHz, no processing.

```
python3 xtc.py all recording.wav "My car" --pos 45 38 62 45 98 62     XTC_filtro.json
```


`XTC_curta.flac` (57 s) does the same without the level checks: ten seconds, left ear, ten seconds, right ear. Play it twice for a second take: `python3 xtc.py all first.wav second.wav "My car" --pos ...`

`XTC_graves.flac` (65 s) is laid out the same way, with sweeps from 40 Hz instead of 100, to measure the bass from about 50 Hz up. The tool tells the tracks apart by itself.

`XTC_posicoes.flac` (4 min 55 s) measures three head positions: in the middle, 2 cm to the left, 2 cm to the right, and in the middle again as a check. One filter is made from the first three. In simulation it stands head movement better and loses a little with the head in place. `python3 xtc.py all recording.wav "My car" --pos ...` as with the others.

### Without the guide
`python3 xtc.py sweep` writes `XTC_sweep.wav` (36 s: left, right, left, right). Record the whole file four times, as L1, R1, L2 and R2, then run `filters` and `export`.

### Either way
`--pos` is the distance in cm from the middle of the head to each midrange speaker: forward, sideways, down, first the left one, then the right one. Use one measurement microphone at the ear canal entrance, sitting in the driving position: left ear, right ear, and both again. The second pair only checks the result. Play the sweeps through the same path you will listen through, and do not touch the volume or the microphone gain once the levels are set.

A filter is valid only for the system, tuning, volume, seat position and roughly the cabin temperature it was measured with.

## Credits
The voice in `XTC_guia.flac` is synthetic: Piper, pt_PT "tugão" (medium), trained on a CC0 dataset.

## Flat modes
`xtc_plano.py` takes the same `filters` and `export` commands as `xtc.py` and adds two modes, Plano 30° and Plano sep. Their filters keep the loudspeaker signal nearly flat and cancel mostly through phase. The idea comes from the BACCH work (US patent 9,167,344), so keep this part private.

## Lab
`lab/` holds the simulator and the experiments behind these choices, each with its `result.md`. All of it is simulation, with paths from the original workspace (`/home/claude/lab`).

What the kept BMW filter does, step by step (in Portuguese): [FILTRO_NATURAL.md](FILTRO_NATURAL.md).

Ideas not tried in a car yet (in Portuguese): [IDEIAS.md](IDEIAS.md).
