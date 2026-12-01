# Jacket Load Explorer

Whole-jacket wave and current loads for our hydrodynamic loading coursework. We search wave direction, current direction and wave phase to find the largest horizontal load in Part 2(a) and the largest downward foundation load in Part 2(b).

## Calculations

| Report section | Main file | Output |
| --- | --- | --- |
| **Part 2(a)** | **[part2a.py](part2a.py)** | Horizontal resultant, governing headings and phase, member contributions and plots. |
| **Part 2(b)** | **[part2b.py](part2b.py)** | Vertical forces, foundation compression, cycle means and semi-ranges, governing headings and phase. |
| **Part 3(a)** | [Single-file NumPy script](part3a/part3a_numpy.py) | Peak seabed overturning moment at 40 m, with and without steady buoyancy, and the governing headings and phase for each. |
| **Parts 3(b) and 3(c)** | [Single-file NumPy script](part3b/part3bc_numpy.py) | 40 m and 42 m overturning moments, member contributions, corner compression and horizontal/downward force ratio. |
| Part 1(a-d) | [jacket-wave-loading](https://github.com/olgarozturk1/jacket-wave-loading) | Separate drag and inertia forces on individual members. |

[Methods and result tables](REPORT_MAP.md) lists the numerical settings and reference cases. [The Part 2(a) explanation](docs/Hydro%20CW%20Part%202%20-%20a.pdf) introduces the search and visualisation.

## Main results

| Quantity | Maximum | Wave heading | Current heading | Phase at origin |
| --- | ---: | ---: | ---: | ---: |
| Horizontal resultant, Part 2(a) | **9.080 MN** | 179.65° | 179.80° | 37.75° |
| Downward compression, Part 2(b) | **54.70 MN** | 135.05° | 135.05° | 266.495° |

The Part 2(b) reference case at headings 135°/135° and phase 266.5358° gives the same load to the reported precision. These maxima come from separate searches and occur at different instants.

## Run the calculations

Use Python 3.10 or later. From the downloaded repository:

```bash
python -m pip install -r requirements.txt
python part2a.py
python part2b.py
```

In Spyder, open either main file and run the whole script. Each search prints its progress, result tables and spatial refinement check. In Part 2(a), closing the first plot windows allows the separate 3D surface plot to open.

For Part 3(a) in Spyder, download [part3a_numpy.py](part3a/part3a_numpy.py), open it and press **F5**. This single file uses NumPy 2.0 or later. It uses sampled linear interpolation for the wave number and wetted length, trapezoidal integration, and a grid search with progressively smaller heading and phase steps. The final step is 0.005 degrees with 2049 points per member, followed by an integration check up to 4097 points. The search maximises the wave-current moment and the total including steady buoyancy independently, giving **238.19 MN·m** and **236.50 MN·m** respectively. Run it from the repository root with `python part3a/part3a_numpy.py`.

For Parts 3(b) and 3(c), download [part3bc_numpy.py](part3b/part3bc_numpy.py) and run the whole file in Spyder. It also needs only NumPy 2.0 or later and no helper files. It searches both water depths independently, using the same sampling, interpolation and trapezoidal methods. The raised-water calculation caps each diagonal at its physical endpoint and accounts for partial immersion of the upper beams. The total moments including buoyancy are **236.50 MN·m at 40 m** and **304.72 MN·m at 42 m**, matching the reviewed calculations to the reported precision. The full run and integration checks are in [part3bc_numpy_results.txt](part3b/part3bc_numpy_results.txt). Small changes in the reported angles can occur between equally high symmetric peaks or different refinement methods. From the repository root, run `python part3b/part3bc_numpy.py`.

The earlier [SciPy version](part3a/part3a_spyder.py) and [two-file implementation](part3a/part3a.py) are also available.

The optional [Part 2(b) checks](verify_part2b.py) cover no-flow equilibrium, current-only forces, wetting limits and reference cases:

```bash
python verify_part2b.py --full-search
```

Without `--full-search`, only the reference-case and physical-limit checks run. Results are saved in [results/part2b_verification.json](results/part2b_verification.json).

## Geometry and assumptions

- A 30 m by 30 m jacket in 40 m water depth; wave amplitude 6 m, period 10 s and uniform current speed 1.6 m/s.
- The origin is the front-left column at still water level. Positive headings rotate from +x towards +y; reference phase is `omega*t` at the origin.
- Wave and current headings vary independently. Linear wave-current kinematics use the current component along the wave direction and first-order material acceleration.
- We integrate drag and inertia to the instantaneous local water surface, stopping at each member's physical endpoints. Linear kinematics are continued above still water level.
- Columns use horizontal vector drag. Beams and diagonals use separate normal-component drag, so coupling between the two normal directions is omitted.
- Signed member loads are summed at the same instant. Axial drag, lift, shielding, diffraction and impact are excluded.
- The upper beams are dry in this baseline linear-wave model. Raised water levels and partially immersed upper beams require a different wetting calculation.

For Part 2(b), we use an 8000-tonne structural mass and constant SWL buoyancy of **24.861303 MN**. The lower beams have a 26 m clear span for buoyancy; Morison loads retain the 30 m centreline spans. Diagonal-joint overlap remains idealised.

The default `EXPOSED_BASES=True` includes hydrostatic uplift and oscillatory wave pressure on the four column undersides. Setting it to `False` removes both contributions for the impermeable-contact sensitivity.

Vertical fluid forces are positive upwards; foundation compression is positive downwards:

`C = W - B - F_D,z - F_I,z - F_base`

Weight and buoyancy are positive magnitudes in this expression. The other terms retain their signs. Semi-range is `(maximum - minimum)/2` and need not equal the distance from the mean to either extreme.

## Interactive load viewer

**[Open the rotatable viewer](https://jacket-load-explorer.y655375436.chatgpt.site)**

Rotate or zoom the view, select a wave phase, or play a full cycle. The two horizontal axes are wave and current headings; height represents the horizontal resultant in MN, not a physical elevation. The red point marks the largest sampled load at the selected phase.

The viewer uses 12-degree heading spacing, 100 phases and 129 integration points. Its coarser grid illustrates how the load varies; the reported 9.080 MN peak comes from the refined search in `part2a.py`.

[Offline interactive copy](https://jacket-load-explorer.y655375436.chatgpt.site/jacket_load_interactive.html) · [AVI recording](https://jacket-load-explorer.y655375436.chatgpt.site/jacket_load_cycle.avi)

## Build the viewer or video

```bash
python build_viewer.py
```

This creates `viewer/jacket_load_interactive.html`, a self-contained file that can be opened or shared without Python. The browser source files are in `viewer/`; the force data are generated from `part2a.py`.

For an AVI with a fixed viewpoint:

```bash
python -m pip install -r requirements-video.txt
python export_avi.py
```

The output is `generated/jacket_load_cycle.avi`. The public viewer is published separately from this repository, so repository changes do not automatically update the hosted page.

Plotly provides the browser chart. Its licence notices are retained; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
