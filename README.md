
# Exercise 4 — Position Based Fluids

This package contains the completed Exercise 4 parts **a, b and c**, including:

- PBF dam-break simulation
- Fixed time-step and iteration comparison
- Particle-radius comparison
- PBF versus WCSPH measurements
- Custom OBJ runner for part d

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 6
./build/tests/learnSPH_tests
```

## Run a–c

```bash
./build/app/learnSPH_exercise4 --assignment a --output output/a
./build/app/learnSPH_exercise4 --assignment b --no-frames --output output/b
./build/app/learnSPH_exercise4 --assignment c --output output/c
```

Use `--quick` for a short test run.

## Tesla-valve scene — part d

Export the collision geometry from Blender as a triangulated OBJ with applied rotation and scale. Then run:

```bash
./build/app/learnSPH_custom_scene tesla_valves.obj output/tesla 2.0 0.005 \
  xmin1 ymin1 zmin1 xmax1 ymax1 zmax1 \
  xmin2 ymin2 zmin2 xmax2 ymax2 zmax2
```

The coordinates define two initial fluid reservoirs. They are not continuous emitters.

Use watertight geometry and walls at least two particle diameters thick. Output is written as a VTK sequence and can be opened in ParaView.

The official configuration uses a **5 mm particle radius**, **five PBF iterations** and a **maximum time step of 1 ms**.
