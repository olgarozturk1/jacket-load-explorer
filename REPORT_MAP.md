# Report calculations and repository coverage

Checked on 1 December 2026 against the latest group draft. "Reproduced" means the stated numerical model reproduces the reported values; it does not remove the model's stated approximations.

## Which repository?

| Work | Source | Status |
| --- | --- | --- |
| Part 1(a), (b): individual members, waves only | [jacket-wave-loading / just wave](https://github.com/olgarozturk1/jacket-wave-loading/tree/main/just%20wave) | All eight scripts executed; separate drag and inertia values match Tables 3 and 4 at reported rounding. |
| Part 1(c): current only | [part1c_current_only.py](https://github.com/olgarozturk1/jacket-wave-loading/blob/main/part1c_current_only.py) | Reproduces Table 5. |
| Part 1(d): individual members, waves and current | [jacket-wave-loading / wave and current](https://github.com/olgarozturk1/jacket-wave-loading/tree/main/wave%20and%20current) | All eight scripts executed; signed force extrema match Table 7 at reported rounding. |
| Part 2(a): whole-jacket horizontal load | [part2a.py](part2a.py) | Refined maximum and member contributions match Tables 8 and 9. |
| Part 2(b): whole-jacket vertical load | [part2b.py](part2b.py) | Updated to the report's exposed-base pressure and clear-span buoyancy model; see below. |
| Part 2(c): additional loads | Worked estimates in the report | The 0.99 m crest and 0.72 MN screening estimates have equations. The detailed 0.58 MN estimate needs its worked integration or original source file. |
| Part 3: moments, raised water level, support reactions | Report equations; original solver not supplied in these repositories | Request the author's actual calculation file and verify the raised-level member-end bounds. |
| Bridge-deck CFD | Separate `bridge-deck-cfd` project | Unrelated to the jacket coursework; not a source for these results. |

No separate repository is required for every contributor. Once supplied, Part 2(c) support calculations and Part 3 can be added to clearly named folders in this repository, retaining authorship and run instructions.

## Part 1: preserved assumptions

The detailed integration limits, force directions, coordinates, KC definitions and verification results belong in [the Part 1 repository](https://github.com/olgarozturk1/jacket-wave-loading). Its red diagonal now consistently uses the front-left SWL origin, with `x=(30/42)*(z+35)`.

Part 1 uses the agreed fixed limits for separate force peaks. Part 2 uses the instantaneous local free surface for both drag and inertia. This distinction must remain explicit in the report. The separate maxima in Part 1 are not to be added together to obtain a simultaneous total load.

## Part 2(a): verified main result

- Horizontal resultant: **9.079649681 MN**, reported as **9.080 MN**.
- Wave heading: **179.65 degrees**; current heading: **179.80 degrees**.
- Reference phase at the common origin: **37.75 degrees**; time **1.048611 s**.
- Simultaneous components: **Fx=-9.079595615 MN**, **Fy=+0.031333823 MN**.
- Spatial check, 257 to 2049 points per member: peak change **39.52 N**.

The signed forces on all members are summed at the same instant before calculating `sqrt(Fx**2+Fy**2)`. Individual member maxima are not added.

The calculation is unchanged from the report's pinned version, [d164e74](https://github.com/olgarozturk1/jacket-load-explorer/blob/d164e74ce27c271f78a644a07ce56d8ed63b98b4/part2a.py). The search starts at 12-degree heading and 4-degree phase spacing with 65 integration points. All periodic local candidates are refined using heading/phase spacings of 2/1, 0.25/0.25 and 0.05/0.05 degrees with 129, 257 and 513 points. The final phase spacing is 0.005 degrees with 2049 points. This is a numerically searched maximum, not a proof of a continuous global optimum.

The committed viewer uses a coarser 12-degree heading grid, 100 phases and 129 spatial points. Its sampled maximum is **9.076768 MN**. Five heading pairs over all 100 phases agree with fresh code evaluations within 0.5 N, matching saved rounding. The viewer illustrates the search space; it is not the source of the final reported peak. These checks verify repository assets, not an independently inspected version of the deployed Site.

## Part 2(b): what changed and why

The earlier public script gave **53.6927 MN** using an older model. The current script reconstructs the latest report's stated equations by adding oscillatory pressure on the four exposed column bases and correcting lower-beam buoyancy to a 26 m clear length. It is not claimed to be the original script used by another report author.

With the supplied inputs:

| Quantity | Updated value |
| --- | ---: |
| Structural weight | 78.480000 MN downwards |
| Constant SWL buoyancy | 24.861303400 MN upwards |
| Compression at following wave/current headings 135/135 degrees, phase 266.5358 degrees | 54.695871177 MN |
| Vertical member drag at that instant | -12.141718 kN |
| Vertical member inertia at that instant | +66.014832 kN |
| Column-base pressure at that instant | -1131.047692 kN |

The full independent-heading grid search finds **54.695871169 MN** at headings **135.05/135.05 degrees** and phase **266.495 degrees**. Its load differs from the report's 135-degree reference case by only **0.008 N**, so the small angle difference is immaterial at the report's force precision. These are separately identified in [the saved verification results](results/part2b_verification.json).

At the Part 2(a) heading pair, the updated code also reproduces the vertical cycle statistics: hydrodynamic mean **146.099982 kN**, semi-range **1267.316434 kN**, and column-base pressure amplitude **1128.171866 kN**. A prescribed impermeable-base reference case gives **74.41537 MN**; the default full search validation applies to exposed bases, not a separately rerun global search for that alternative.

Upward fluid forces are positive. Compression is `W - B - F_drag,z - F_inertia,z - F_base`. Thus a negative base-pressure force increases compression. Both hydrostatic and oscillatory base forces are removed for the optional impermeable-base sensitivity.

**One report correction remains:** for current alone along -x, the declared member model gives **+52.1254 kN** vertical fluid force and **53.5666 MN** compression (53.57 MN rounded). Table 11 currently contains **+59.90 kN** and **53.56 MN**. Update that row, or obtain the alternative assumptions that produced it. Do not alter a verified calculation just to fit a stale table entry.

## Part 3: check with the calculation author

The original Part 3 executable solver is not present in the supplied repositories. Independent reconstruction reproduces the baseline 40 m depth moment, **238.1873 MN m**, and its reported group contributions. This establishes numerical agreement with the described model; it does not establish how the author's original program is written.

At 42 m depth, the same physical diagonal extends from **z=-37 m to z=+5 m**, while the linear crest can reach **z=+6 m**. The wetted integration must stop at the physical end when the diagonal is fully submerged. An independent reconstruction reproduces the draft's **308.9029 MN m** when that end cap is removed; enforcing the actual member endpoint gives **306.0085 MN m**, with the other stated assumptions retained. This strongly identifies a check to make, but the original source is required to confirm the cause in the author's implementation.

Ask the author to supply:

1. The script or spreadsheet that generates Tables 12-14, including inputs and a short run instruction.
2. The member endpoint coordinates at both water levels, the instantaneous wetting limits, and the treatment of partially immersed upper beams.
3. The heading/phase search and spatial refinement settings, with convergence evidence.
4. Regenerated moment, member-contribution and support-reaction tables after checking the diagonal-end cap.

Do not automatically reuse `part2a.py` for the raised-waterline case. Its horizontal-beam wetting shortcut is valid for the baseline geometry; partly immersed upper beams need the separate treatment described in Part 3.

## What belongs in the report and appendix

The report already contains most force equations. For reproducibility, give each calculation its inputs, coordinate/phase convention, actual integration limits, approximation and result. Keep the key method and assumptions in the main text; put numerical settings, source-file links and version references in a compact appendix. Appendix A already supports Part 2(a). Extend the source mapping to Parts 1 and 2(b), then add Part 3 once its actual source is supplied. A repository link alone does not replace an explanation of the calculation.

The report itself was not edited as part of this repository update.
