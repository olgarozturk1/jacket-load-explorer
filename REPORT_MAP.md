# Methods and result tables

This page links the report sections to our calculation files and records the inputs, search settings and principal results.

## Report-to-code map

| Report section | Calculation files | Scope |
| --- | --- | --- |
| Part 1(a), (b) | [Wave-only member scripts](https://github.com/olgarozturk1/jacket-wave-loading/tree/main/just%20wave) | Separate drag and inertia maxima for each member. |
| Part 1(c) | [part1c_current_only.py](https://github.com/olgarozturk1/jacket-wave-loading/blob/main/part1c_current_only.py) | Current-only horizontal forces. |
| Part 1(d) | [Wave-current member scripts](https://github.com/olgarozturk1/jacket-wave-loading/tree/main/wave%20and%20current) | Signed drag and inertia extrema for following current. |
| Part 2(a), Tables 8-9 | [part2a.py](part2a.py) | Whole-jacket horizontal resultant. |
| Part 2(b), Tables 10-11 | [part2b.py](part2b.py) | Vertical member loads, base pressure and foundation compression. |
| Part 2(c) | Worked estimates in the report | Additional-load estimates are not implemented in these scripts. |
| Part 3 | Report equations and calculations | The moment and support-reaction solver is not included in this repository. |

The detailed Part 1 grids, fixed limits and KC definitions are in [PART1_CHECK.md](https://github.com/olgarozturk1/jacket-wave-loading/blob/main/PART1_CHECK.md). Part 1 estimates separate force peaks using component-specific fixed limits. Part 2 combines simultaneous loads using the instantaneous local waterline. These are different wetting assumptions.

## Common inputs and coordinates

The baseline jacket has a 30 m square plan in 40 m water depth. The origin is at SWL on the front-left column. Columns occupy the four plan corners. Lower beams are at z=-35 m, upper beams at z=+7 m, and the diagonals have a 42 m rise over a 30 m span. Positive z is upwards.

We use density 1025 kg/m³, gravity 9.81 m/s², drag coefficient 1.2, inertia coefficient 0.8, wave amplitude 6 m, nominal period 10 s and uniform current speed 1.6 m/s. Both headings are measured from +x towards +y. Local phase is `theta = omega*t - k*(x*cos(beta_w) + y*sin(beta_w))`.

For each heading pair, the wave-current dispersion relation uses the current component along the wave direction. Velocity amplitudes use the intrinsic frequency `sigma`; inertia uses the first-order material acceleration. Columns use horizontal vector drag. Beams and diagonals retain independent normal-component drag.

We sum signed member loads at the same phase. Adding individual member maxima would not give the simultaneous load on the jacket.

## Search and integration

Both main scripts use NumPy sampling and interpolation, composite trapezoidal integration and successive grid refinement.

| Stage | Heading spacing | Phase spacing | Points per member |
| --- | ---: | ---: | ---: |
| Full heading grid | 12° | 4° | 65 |
| First local refinement | 2° | 1° | 129 |
| Second local refinement | 0.25° | 0.25° | 257 |
| Third local refinement | 0.05° | 0.05° | 513 |
| Final phase refinement | Fixed refined headings | 0.005° | 2049 |

All local peaks of the coarse heading map are refined, treating 0° and 360° as the same direction. The largest refined candidate is reported. These are numerical search maxima; the finite search grid does not prove a continuous global optimum.

Wetted lengths are bounded by the actual member endpoints. The baseline horizontal-beam treatment assumes lower beams are fully wet and upper beams dry. Part 3's raised-waterline case requires partial-immersion treatment for upper beams and is outside these scripts' scope.

## Part 2(a): horizontal resultant

| Result | Value |
| --- | ---: |
| Maximum horizontal resultant | 9.079649681 MN |
| Wave heading | 179.65° |
| Current heading | 179.80° |
| Reference phase | 37.75° |
| Time | 1.048611 s |
| Simultaneous Fx | -9.079595615 MN |
| Simultaneous Fy | +0.031333823 MN |

The report rounds the peak to **9.080 MN**. Increasing the spatial grid from 257 to 2049 points changes the peak by **39.52 N**. The original calculation version is [part2a.py at d164e74](https://github.com/olgarozturk1/jacket-load-explorer/blob/d164e74ce27c271f78a644a07ce56d8ed63b98b4/part2a.py).

The committed viewer data use 12-degree headings, 100 phases and 129 spatial points. Their sampled maximum is **9.076768 MN**. Five heading pairs over all 100 phases match fresh evaluations within 0.5 N, consistent with the saved rounding. The viewer is a visualisation of the coarser grid, while the report uses the refined calculation above.

## Part 2(b): vertical loads

Structural weight is **78.480000 MN** and constant SWL buoyancy is **24.861303400 MN**. We use 26 m clear lower-beam spans for buoyancy and the full centreline geometry for member Morison loads. The exposed-base model includes both hydrostatic uplift and oscillatory pressure on column undersides.

Upward fluid forces are positive. Downward compression is

`C = W - B - F_D,z - F_I,z - F_base`.

| Result | Value |
| --- | ---: |
| Largest compression found | 54.695871169 MN |
| Wave/current headings | 135.05° / 135.05° |
| Reference phase | 266.495° |
| Compression at the report reference, 135° / 135°, phase 266.5358° | 54.695871177 MN |

The two cases differ by **0.008 N** and both round to **54.70 MN**. At the 135° reference case, the simultaneous vertical contributions are drag **-12.141718 kN**, inertia **+66.014832 kN** and base pressure **-1131.047692 kN**.

At the Part 2(a) heading pair, vertical hydrodynamic force has mean **146.099982 kN** and semi-range **1267.316434 kN**. Column-base pressure has amplitude **1128.171866 kN**. Current alone along -x gives **+52.1254 kN** upward fluid force and **53.5666 MN** compression.

For `EXPOSED_BASES=False`, both column-base hydrostatic uplift and oscillatory pressure are removed. Evaluating the report's impermeable-contact reference headings and phase gives **74.41537 MN**. The saved check evaluates that reference case; it does not repeat a global search for the impermeable alternative.

## Result checks

[verify_part2b.py](verify_part2b.py) checks no-flow equilibrium, steady-current forces, zero wave inertia in current-only flow, finite member-end wetting, selected reference cases and, optionally, the full exposed-base search.

- [part2b_verification.json](results/part2b_verification.json): calculated checks, spatial refinement and source-file hash.
- [part2b_reference_cases.json](results/part2b_reference_cases.json): wave-only, opposing-current and following-current cycle statistics.
- [part2b_run.txt](results/part2b_run.txt): console output from the full calculation.

The calculations retain linear kinematics above SWL, independent normal-component drag, constant SWL buoyancy and the chosen pressure-access model. The result checks assess numerical consistency within these assumptions.
