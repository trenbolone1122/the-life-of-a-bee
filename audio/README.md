# Sound design

The render uses [bee_mix_v5.wav](out/bee_mix_v5.wav), a 78-second, 48 kHz, 24-bit stereo mix. It is ready for `finish.sh assemble`. Rebuilding the sound is optional and needs no network access.

The mixer blends [generated sound effects](raw/) with synthesized wing pulses, wind and contact sounds. The soundtrack has no music or narration.

## Remix

Run from the repository root with the Python environment active and FFmpeg available:

```bash
python3 audio/mix.py alternate
python3 audio/qa.py audio/out/bee_mix_alternate.wav
SOUND=audio/out/bee_mix_alternate.wav ./finish.sh assemble
```

The first command creates a WAV and an MP3. Choose a new tag each time. To raise the level of the nectar sounds by 3 dB relative to the default of -6 dB, use `python3 audio/mix.py closer '{"nectar":-3}'`. Set `BEE_OUT` to change the destination or `BEE_SCRATCH` to move the intermediate files.

## Timing

- [cues.py](cues.py) reads the action timings from the C++ headers. Foot contact times are specified separately; update them if you change the landing.
- [flightpath.py](flightpath.py) samples the flight path. The mixer uses it to control pitch, stereo position and the short reflection over the pond.
- [dsp.py](dsp.py) contains the filters, positioning, loudness and limiting code.
- [qa.py](qa.py) measures the complete track and individual shots. [swirl.py](swirl.py) checks the colony ambience, and [inspect_raw.py](inspect_raw.py) inspects the input effects.
