"""Part 3(a): peak overturning moment at the seabed for the 40 m water depth.

Run from the repository root with: python part3a/part3a.py
The axes pass through the footprint centre (15, 15, -40) m. Both load
cases include wave pressure on the four exposed column bases.
"""

import numpy as np

from part3_model import calc, optimum


DEPTH = 40.0
HEADINGS = np.arange(0.0, 360.0, 6.0)
PHASES = np.arange(0.0, 360.0, 3.0)
CASES = ("Wave-current", "Wave-current + steady buoyancy")


def heading_search():
    """Keep the peak over one cycle for every wave and current heading pair."""
    shape = (len(CASES), len(HEADINGS), len(HEADINGS))
    peaks = np.empty(shape)
    peak_phases = np.empty(shape)

    for i, wave in enumerate(HEADINGS):
        for j, current in enumerate(HEADINGS):
            loads = calc(wave, current, PHASES, DEPTH, n=24)
            wave_moment = loads["M"]  # simultaneous (Mx, My), one row per phase
            total_moment = wave_moment + loads["Mb"]  # steady buoyancy vector
            for case, moment in enumerate((wave_moment, total_moment)):
                magnitude = np.linalg.norm(moment, axis=1)
                index = np.argmax(magnitude)
                peaks[case, i, j] = magnitude[index]
                peak_phases[case, i, j] = PHASES[index]

    return peaks, peak_phases


def refine_peak(peaks, peak_phases, include_buoyancy):
    """Refine each local maximum of this heading map in all three angles."""
    local = np.ones(peaks.shape, dtype=bool)
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            if di or dj:
                # Headings wrap through 360 degrees at the edges of the map.
                local &= peaks >= np.roll(peaks, (di, dj), axis=(0, 1))

    candidates = []
    for i, j in np.argwhere(local):
        start = [HEADINGS[i], HEADINGS[j], peak_phases[i, j]]
        result = optimum(start, DEPTH, buoy_moment=include_buoyancy, n=96)
        if not result["success"]:
            raise RuntimeError(f"Peak refinement did not converge from {start}.")
        candidates.append(result)

    # Symmetry gives equal peaks. For peaks tied within 0.01 N m, report
    # the solution with wave heading nearest 180 degrees as in Table 13.
    largest = max(result["value"] for result in candidates)
    tied = [result for result in candidates if largest - result["value"] < 0.01]
    return min(tied, key=lambda result: abs(result["point"][0] - 180.0))


def main():
    print("Part 3(a) | 40 m water depth | exposed column bases", flush=True)
    print("Searching wave heading, current heading and phase...", flush=True)
    peaks, peak_phases = heading_search()
    print("Moments in MN m. Headings and reference phase in degrees.")
    print(f"{'Load case':<30} {'Peak':>9} {'Mx':>9} {'My':>10}"
          f" {'Wave':>8} {'Current':>8} {'Phase':>8}")
    for index, name in enumerate(CASES):
        result = refine_peak(peaks[index], peak_phases[index], include_buoyancy=bool(index))
        mx, my = result["M"] / 1e6
        wave, current, phase = result["point"]
        print(f"{name:<30} {result['value'] / 1e6:9.2f} {mx:9.2f} {my:10.2f}"
              f" {wave:8.2f} {current:8.2f} {phase:8.2f}", flush=True)


if __name__ == "__main__":
    main()
