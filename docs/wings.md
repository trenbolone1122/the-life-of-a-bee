# Honey bee wing rig

Header-only C++17 geometry and motion for a worker's two pairs of wings. It makes triangles; an existing renderer draws them. No dependencies, no GPU code.

- [include/bee_wing.hpp](../include/bee_wing.hpp): the rig.
- [src/wings.cpp](../src/wings.cpp): the film's `bee::wings(Scene&, const Actor&)`.
- `tests/`: CPU tests.

## Build and test

Run from the repository root:

```sh
make -j2 wing-check
```

## Using the rig

Millimetres, body frame: +X the bee's left, +Y up, +Z towards the head. Phase 0 is the start of the downstroke, with the wings at the back.

```cpp
beewing::Rig rig;                                        // Rig(Detail, Fit) sets mesh density and where the wings meet the body
auto s = beewing::stateAt(beewing::Mode::Hover, .25);    // or Timeline({{0, Mode::Folded, 0}, {.1, Mode::Hover, .1}}).at(seconds)
beewing::Posed membrane, veins;                          // .p positions, .n normals
rig.pose(s, beewing::Side::Left, membrane, veins);
rig.membrane().indices(beewing::Side::Left);             // triangles; likewise rig.veins()
```

Modes are Folded, Open, Hover, Fanning and Takeoff. `Timeline` integrates frequency exactly, so frames can be rendered in any order.

## In the film

`wings()` reads these `Actor` fields:

| Field | Meaning |
|---|---|
| `deploy` | 0 folded, 1 spread. The hooks have closed by .8; beating fades in from .78 to .85 |
| `stroke` | 0 spread and still, 1 hover, about 1.3 climbing. The sweep is capped at 140 degrees |
| `beats` | Total wingbeats at the middle of the shutter. Integrate it; never multiply time by a changing speed |
| `speed` | Action seconds per screen second. Sets how much of a beat one exposure sees |
| `abdomen` | Above .08 to .115 while standing with wings going, she is fanning. When folded, the wings lift with it |
| `age` | Milky when new, browner and nicked at the edge when old |

Shutter: 180 degrees at 60 fps. Below one beat per exposure, the wing is built at evenly spaced moments across the real exposure. From one beat up, the moments cover exactly one whole beat, so the blur fan cannot flicker, and always the same moments, so its faint bands cannot crawl. That stands in for the real 1.92 beats.

Each moment is tagged `spec += 100*N + k`, as `include/render_params.h` asks. N is 4, 16 or 32. Use at least 32 samples per pixel for real-time close-ups.

At `speed` .017 the tip moves 1.83 mm between frames.

## Motion controls

The hover preset uses a 229.8 Hz beat with a 90.8 degree sweep. Fanning lowers the frequency to 173.9 Hz and widens the sweep to 118.3 degrees. Takeoff has its own preset with a 125 degree sweep.

The forewing and hindwing separate when folded. During a stroke the rig varies their relative angle, adds twist toward the tips and limits the rear reach so the two sides do not cross. At full speed the veins fade into the blur of the membrane.

## Limits

- The hindwing's base is pinned to its own hinge and stretches up to 45% at the front of the stroke. From the hooks outward, lengths stay within 98 to 102% in flight, and up to 108% while folding.
- Folded wings clear the bare body in the tests, but body hair touches them, and the first millimetre at the hinge sits partly inside the thorax on purpose.
- Hover curves come from one bee and one image. Pitch is least certain near the reversals, up to 11.5 degrees.
- Motion is prescribed. There is no aerodynamics or elastic simulation.
