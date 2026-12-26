# car-xtc

Measured crosstalk cancellation (XTC) for a car, tested on YouTube before buying any hardware.

**Status:** tried only in a simulated car and in desktop Chromium. Not yet tried in a real car, on Firefox for Android or on YouTube itself.

## The userscript
`xtc-youtube.user.js` runs the sound of YouTube through a measured 2x2 filter and switches instantly between Original, Suave (soft) and Forte (strong). It has a blind A/B/C mode. The panel is in Portuguese.

1. On Firefox for Android, install the Violentmonkey add-on.
2. Open [this link](https://raw.githubusercontent.com/jfalmeida/car-xtc/main/xtc-youtube.user.js) in Firefox and confirm the install.
3. Open m.youtube.com, play a video, tap **Importar filtro** and pick `XTC_teste.json`. With headphones, Suave plays only on the left and Forte only on the right. That proves the script works.
4. For the real thing, import the `XTC_filtro.json` made from your own measurements.

## Making a filter
Needs Python with numpy, scipy and soundfile.

```
python3 xtc.py sweep                            XTC_sweep.wav: 36 s, left, right, left, right
python3 xtc.py filters L1.wav R1.wav L2.wav R2.wav
python3 xtc.py export "My car"                  XTC_filtro.json
```

Record the whole sweep file four times with one measurement microphone at the ear canal entrance, sitting in the driving position: left ear, right ear, and both again. The second pair only checks the result. Play the sweep through the same path you will listen through, and do not touch the volume or the microphone gain.

A filter is valid only for the system, tuning, volume and seat position it was measured with.
