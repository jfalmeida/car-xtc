# BMW 220d scripts, 27 December 2026

Working scripts behind the listening files, kept as they ran (paths point at the workspace, `/home/claude/xtc`). The recordings are not here. The filters that came out are in `XTC_BMW2_referencia.json` at the top of the repository (modes 4 and 5 are the ones kept); they only fit that car, from the driver's seat.

Needs `irs.npy` and `L1.wav R1.wav L2.wav R2.wav` from `xtc.py split`, in the same folder.

| Script | What it does |
|---|---|
| `tempos.py` | Timing from the mids (500-1500 Hz), one estimate for both takes. Replaces `arrive()` in `xtc.py`, which can jump between peaks |
| `final2.py` | Tone curve and the first set of modes |
| `palco.py`, `palco2.py`, `final4.py` | Left edge, centre and right edge of the stage |
| `exp.py`, `exp2.py` | One change at a time, checked on the take the filter did not see. `exp.py` writes `/tmp/exp.pkl`, which the later ones read |
| `grave.py`, `zonas.py` | Bass boost, with a cut under 40 Hz |
| `baixo.py` | Bass response down to about 85 Hz out of the 100 Hz sweeps |
| `jorge.py`, `jorge2.py` | Bass corrected for each side on its own; `jorge2.py` makes the two kept versions |
| `comp.py` | Compares the modes of a file at the ears |
