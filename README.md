# The Life of a Bee

![A worker honeybee making her final approach to a daisy](stills/approach.jpg)

A 78-second animated short built with C++, CUDA and NVIDIA OptiX. A young worker receives a drop of food on the comb. Later, after her first flight across the woods, she returns with nectar and takes the other side of that exchange.

The bee is made in code, from the lenses of her compound eyes to the hairs on her legs. The wax, trees, meadow and flowers are generated in the same coordinate system, in millimetres. There are no imported character meshes or video plates. The [soundtrack](audio/README.md) includes generated sound effects, original synthesis and a stereo mix.

**13 shots · 4,680 frames · 1920 × 1080 · 60 fps · 48 kHz stereo**

| On the comb | First flight |
|:---:|:---:|
| ![Workers on the wax cells](stills/comb.jpg) | ![A worker just clear of the branch](stills/flight.jpg) |
| **The wild colony** | **Across the pond** |
| ![Wild comb suspended under a branch](stills/wild-comb.jpg) | ![Low flight over the pond](stills/pond.jpg) |

## Start with one frame

The production build uses x86-64 Linux, GCC with C++17 and OpenMP, GNU Make, CUDA 13.2 and the OptiX 9.1 headers. Install an NVIDIA driver with the matching OptiX runtime and denoiser data. The driver, SDK and CUDA toolkit are external dependencies. FFmpeg and ffprobe are needed for editing and sound; enable libx264, AAC and libmp3lame.

Place the OptiX 9.1 headers in `optix-dev/include/`, or set `OPTIX` to the directory containing `optix.h`. Run the commands from the repository root. Use `ARCH=sm_89` for an RTX 4090 or `ARCH=sm_120` for an RTX PRO 6000 Blackwell.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
make -j4 CUDA=/usr/local/cuda-13.2 ARCH=sm_89 smoke honey
./launch.sh ./smoke
./honey list
SNOW_CURVE=0 ./launch.sh ./honey 960 540 16 output/test 2577
python3 monitor.py output/test output/preview.jpg --width 960 --cols 1
```

Open `output/preview.jpg`. The executable accepts width, height, samples per pixel, output directory and a frame selection. Use a single number, a comma-separated list or an inclusive range such as `2565:2580`. Rebuild in a clean build directory when changing GPU architecture.

## Render the short

The preview samples every twelfth frame at 640 × 360. The final pass renders every frame independently at full resolution, with 48 to 80 samples per pixel depending on the shot. Allow at least 35 GB of scratch space. Rendering the full forest and colony also requires substantial host and GPU memory.

```bash
# Optional 5 fps review cut
./review.sh {0..12}

# Full render, then verification and encoding
./finish.sh {0..12}
./finish.sh assemble
```

The completed file is `output/film/The-Life-of-a-Bee.mp4`. Assembly checks the raw frame sizes and uniqueness, encodes H.264 in BT.709 with the supplied soundtrack, verifies presentation timestamps and decodes the result. It also writes a contact sheet and per-frame measurements. No finished movie is stored in this repository.

Rerun any interrupted shot with `./finish.sh 6`; complete frames are skipped. Use a fresh `OUT` directory if you change the scene or quality settings. Never point a preview and a final render at the same directory.

For two local GPUs, replace the full render command with the following. The processes own separate shots and share one output directory. Run assembly only if both exit successfully.

```bash
CUDA_VISIBLE_DEVICES=0 ./finish.sh 0 3 4 5 8 11 12 & first=$!
CUDA_VISIBLE_DEVICES=1 ./finish.sh 1 2 6 7 9 10 & second=$!
wait "$first" && wait "$second" && ./finish.sh assemble
```

## How the shots work

| Time | Action | Main files |
|---|---|---|
| 0:00 to 0:18 | Emergence, feeding and the passage between combs | [hive.cpp](src/hive.cpp), [comb.cpp](src/comb.cpp) |
| 0:18 to 0:29 | First wingbeats, turn and view of the hanging colony | [wings.cpp](src/wings.cpp), [wildwood.cpp](src/wildwood.cpp) |
| 0:29 to 0:39 | Flight through the meadow and over the water | [field.cpp](src/field.cpp), [meadow.cpp](src/meadow.cpp), [pond geometry](include/meadow_pool.inl) |
| 0:39 to 0:56 | Landing, pollen collection and drinking | [blossom.cpp](src/blossom.cpp), [legs.cpp](src/legs.cpp), [optics.cpp](src/optics.cpp) |
| 0:56 to 1:18 | Return flight, nectar handoff, dusk and another emergence | [field cues](include/field_cues.hpp), [hive cues](include/hive_cues.hpp) |

![The proboscis meets a drop of nectar](stills/nectar.jpg)

[shell.cpp](src/shell.cpp) constructs the head, thorax, six abdominal segments and coat. [main.cpp](src/main.cpp) assembles each exposure. [render.cpp](src/render.cpp) manages the OptiX scene and HDR denoiser, while [device.cu](src/device.cu) handles ray tracing and shading.

The [wing rig](docs/wings.md) has separate forewings and hindwings. It samples multiple positions during the shutter interval rather than drawing a single frozen pose. The first-person shots use a cinematic camera, not a simulation of compound vision. The open-air nest and compressed timeline are storytelling choices.

## CPU checks

No GPU is needed for the wing, wax and flower-contact tests. From the repository root, run `make -j2 cpu-check`. The checks exercise the wing rig, measure the six corners of cells at several depths, sample leg clearance, trace flower movement after touchdown and check the tongue against the droplet. The individual contact probes can also be run directly:

```bash
export SCRATCH="$PWD/build/contact" OMP_NUM_THREADS=3
bash checks/probe_contact.sh . land 42 45.4 60 build/landing.csv
python3 checks/probe_motion.py build/landing.csv
bash checks/probe_contact.sh . sip 50.7 54.5 60
```
