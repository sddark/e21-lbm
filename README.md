# 1981 BMW 320i E21 · Lattice Boltzmann

Explore the airflow around a dark green E21 at 30 mph. This Rev 07 simulation uses a D3Q19 lattice Boltzmann solver, a rolling road, rotating wheel boundaries and an estimated intake flow of 10 g/s.

![Animated Rev 07 LBM view of streamlines over the E21 and blue wake surfaces behind the wheels and trunk](assets/e21.gif)

**[Download the standalone 3D viewer](https://raw.githubusercontent.com/sddark/e21-lbm/main/index.html)** · [Download the entire project](https://github.com/sddark/e21-lbm/archive/refs/heads/main.zip)

Save the first link as `index.html` and open the file in a modern WebGL 2 browser. If the browser shows the source, use **Save Link As** or download the ZIP and open `index.html` after extraction. All geometry, flow fields and recorded slices are embedded. No server or solver installation is required for viewing.

## Explore the wake

- **Car + wake** shows the mean flow around the body and behind the trunk. Drag to orbit, scroll to zoom and Shift-drag to pan. Use **Shuffle starts** to sample other streamlines.
- **Front wheel** and **Rear wheel** focus on individual axles. The blue surfaces mark equal axial speed. At the default 50% level, air is moving downstream at 6.71 m/s. Toggle the tire and trunk regions separately.
- **Cut plane** lets you inspect air speed, axial velocity or relative pressure. Hover over a cell for its value.
- **Wheel wakes** plays 180 recorded horizontal slices at 150 or 330 mm above the road. Pause and step through frames to follow changes in vorticity and velocity.

The GIF and 3D highlights animate a time-averaged field. The wheel-wake slices show the time-dependent simulation, sampled every 5.37 ms. Vorticity includes shear, and a low-speed wake surface alone does not identify a vortex.

## Simulation

| Setting | Value |
| --- | --- |
| Vehicle | Approximate 1981 BMW 320i E21 geometry, revision 07 |
| Freestream and road speed | 13.4112 m/s |
| Wheel speed | 435 rpm at a 294.6 mm radius |
| Grid | 288 × 136 × 72 cells, 60 mm spacing |
| Domain | 17.28 × 8.16 × 4.32 m |
| Run | 6,800 steps, approximately 1.825 s |
| Mean and playback window | Approximately 0.86–1.83 s |

This is the original Rev 07 coarse-grid case. Each tire spans about ten cells across the diameter and three across its width. Rotation is imposed on fixed geometry. The intake is a distributed mass sink. Alternating wheel-force noise is present, and each recorded slice averages two adjacent steps. Use the results for qualitative comparisons within the flow field. The model cannot establish wheel-induced shedding frequencies or validated aerodynamic loads.

## Run the solver

On Apple Silicon with Apple Clang and libdispatch, run these commands from the repository root.

```sh
cd case
clang++ -O3 -ffast-math -mcpu=native -std=c++17 -fblocks capture.cpp -o capture
./capture 6800 3201 .06 .50000336 .18 500
```

The solver reads `config`, the voxel labels in `grid.bin` and the wall intersection fractions in `q.bin`. It writes `history.csv`, `extraction.csv`, `mean.bin` and `slice.bin`. Rerunning the solver leaves the bundled viewer unchanged.

The mean file stores four little-endian float32 arrays in lattice units, ordered by X, Y and Z velocity followed by density deviation. X varies fastest. The slice file has shape `[340, 2, 48, 138, 4]` in time, height, Y, X and channel order. Channels are three velocity components in m/s and vertical vorticity in s⁻¹. The viewer uses the last 180 frames.
