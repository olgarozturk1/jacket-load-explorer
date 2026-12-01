"""Part 3(a), 40 m depth. Open in Spyder and run the whole file (F5).

Uses NumPy, sampled linear interpolation, trapezoidal integration and grid searches.
Units: metres, seconds, newtons; headings and reference phase in degrees.
The wave and current headings are measured from +x towards +y.

Model assumptions match the reviewed calculation:
* linear waves with a uniform 1.6 m/s current and material acceleration;
* signed Morison drag and independent member-normal drag components;
* instantaneous wetted length, with linear kinematics extended above SWL;
* exposed column bases, with wave pressure acting on them;
* constant SWL buoyancy in the second load case.
This file is for the original 40 m depth geometry.
"""
import numpy as np

RHO, G = 1025.0, 9.81
CD, CM = 1.2, 0.8
DEPTH, AMPLITUDE, PERIOD, CURRENT = 40.0, 6.0, 10.0, 1.6
OMEGA = 2 * np.pi / PERIOD
CORNERS = [(0, 0), (0, 30), (30, 0), (30, 30)]
CASE_NAMES = ["Waves and current", "Waves/current + steady buoyancy"]


# 1. Geometry: each row contains diameter, bottom/start, top/end, column flag.
def make_members():
    members = []
    for x, y in CORNERS:
        members.append((4.0, [x, y, -40], [x, y, 12], True))
    for y in [0, 30]:
        members.append((2.0, [0, y, -35], [30, y, -35], False))
    for x in [0, 30]:
        members.append((2.0, [x, 0, -35], [x, 30, -35], False))
    for y in [0, 30]:
        members.append((1.0, [0, y, -35], [30, y, 7], False))
    for x in [0, 30]:
        members.append((1.0, [x, 30, -35], [x, 0, 7], False))
    # Upper beams have undersides at +6 m, equal to the maximum crest.
    # Their wetted area is zero in this 40 m depth model.
    return members


MEMBERS = make_members()


# 2. Find the wave number by sampling the dispersion equation and interpolating.
def wave_parameters(wave_heading, current_heading):
    wave_angle = np.deg2rad(wave_heading)
    current_angle = np.deg2rad(current_heading)
    ex, ey = np.cos(wave_angle), np.sin(wave_angle)
    current_x = CURRENT * np.cos(current_angle)
    current_y = CURRENT * np.sin(current_angle)
    current_along_wave = current_x * ex + current_y * ey

    lower, upper = 0.0001, 0.12
    for refinement in range(3):
        samples = np.linspace(lower, upper, 101)
        residual = (np.sqrt(G * samples * np.tanh(samples * DEPTH))
                    + current_along_wave * samples - OMEGA)
        # This interval contains the long-wave root for the stated inputs.
        crossing = np.where(residual[:-1] * residual[1:] <= 0)[0]
        if crossing.size == 0:
            raise ValueError("No dispersion root in the sampled interval.")
        i = crossing[0]
        lower, upper = samples[i], samples[i + 1]
    k = np.interp(0.0, residual[i:i + 2], samples[i:i + 2])
    sigma = OMEGA - k * current_along_wave
    return ex, ey, current_x, current_y, k, sigma


# 3. Steady buoyancy moments about (15, 15, -40).
def buoyancy_moments():
    mx, my = 0.0, 0.0
    for diameter, start, end, column in MEMBERS:
        if diameter != 1.0:
            continue  # Other submerged groups have symmetric buoyancy moments.
        start, end = np.array(start), np.array(end)
        vector = end - start
        fraction = -start[2] / vector[2]
        wet_length = fraction * np.sqrt(np.sum(vector**2))
        centre = start + fraction * vector / 2
        force = RHO * G * np.pi * diameter**2 / 4 * wet_length
        mx += (centre[1] - 15) * force
        my -= (centre[0] - 15) * force
    return np.array([mx, my])


BUOYANCY_MOMENT = buoyancy_moments()


# 4. Simultaneous moments for one heading pair and an array of phases.
def moments(wave_heading, current_heading, phases, points):
    ex, ey, current_x, current_y, k, sigma = wave_parameters(
        wave_heading, current_heading)
    phases = np.atleast_1d(phases)
    phase_radians = np.deg2rad(phases)
    total = np.zeros((len(phases), 2))
    fractions = np.linspace(0, 1, points)

    for diameter, start, end, column in MEMBERS:
        start, end = np.array(start), np.array(end)
        dx, dy, dz = end - start
        length = np.sqrt(dx**2 + dy**2 + dz**2)
        horizontal_span = np.sqrt(dx**2 + dy**2)

        # Find where each local wave surface crosses the member.
        wet_fraction = np.ones(len(phases))
        if dz > 0:
            sample_x = start[0] + fractions * dx
            sample_y = start[1] + fractions * dy
            sample_z = start[2] + fractions * dz
            for j, phase in enumerate(phase_radians):
                local_phase = phase - k * (ex * sample_x + ey * sample_y)
                surface = AMPLITUDE * np.sin(local_phase)
                height_above_surface = sample_z - surface
                wet_fraction[j] = np.interp(
                    0.0, height_above_surface, fractions)

        # Rows are phases; columns are positions along the wetted member.
        position = wet_fraction[:, None] * fractions[None, :]
        distance = position * length
        x = start[0] + position * dx
        y = start[1] + position * dy
        z = start[2] + position * dz
        theta = phase_radians[:, None] - k * (ex * x + ey * y)

        scale = AMPLITUDE * sigma / np.sinh(k * DEPTH)
        horizontal_amplitude = scale * np.cosh(k * (z + DEPTH))
        vertical_amplitude = scale * np.sinh(k * (z + DEPTH))
        u = horizontal_amplitude * np.sin(theta)
        w = vertical_amplitude * np.cos(theta)
        horizontal_acceleration = sigma * horizontal_amplitude * np.cos(theta)
        vertical_acceleration = -sigma * vertical_amplitude * np.sin(theta)
        vx, vy = current_x + ex * u, current_y + ey * u
        ax, ay = ex * horizontal_acceleration, ey * horizontal_acceleration
        area = np.pi * diameter**2 / 4

        fx, fy, fz = np.zeros_like(x), np.zeros_like(x), np.zeros_like(x)
        if column:
            speed = np.sqrt(vx**2 + vy**2)
            fx = 0.5 * RHO * CD * diameter * vx * speed + RHO * CM * area * ax
            fy = 0.5 * RHO * CD * diameter * vy * speed + RHO * CM * area * ay
        else:
            along_x, along_y = dx / horizontal_span, dy / horizontal_span
            normals = [
                [-along_y, along_x, 0],
                [dz / length * along_x, dz / length * along_y,
                 -horizontal_span / length],
            ]
            for nx, ny, nz in normals:
                normal_velocity = nx * vx + ny * vy + nz * w
                normal_acceleration = nx * ax + ny * ay + nz * vertical_acceleration
                force = (0.5 * RHO * CD * diameter
                         * normal_velocity * np.abs(normal_velocity)
                         + RHO * CM * area * normal_acceleration)
                fx += force * nx
                fy += force * ny
                fz += force * nz

        # r cross F, evaluated before integration and summation.
        moment_x = (y - 15) * fz - (z + DEPTH) * fy
        moment_y = (z + DEPTH) * fx - (x - 15) * fz
        total[:, 0] += np.trapezoid(moment_x, distance, axis=1)
        total[:, 1] += np.trapezoid(moment_y, distance, axis=1)

    # Oscillating pressure acts upward on the exposed column bases.
    pressure_force = (RHO * G * AMPLITUDE * np.pi * 4**2 / 4
                      / np.cosh(k * DEPTH))
    for x, y in CORNERS:
        force = pressure_force * np.sin(phase_radians - k * (ex * x + ey * y))
        total[:, 0] += (y - 15) * force
        total[:, 1] -= (x - 15) * force
    return total


# 5. Coarse search over both headings and a full wave cycle.
def coarse_search():
    headings = np.arange(0.0, 360.0, 6.0)
    phases = np.arange(0.0, 360.0, 3.0)
    peaks = np.zeros((2, len(headings), len(headings)))
    peak_phases = np.zeros_like(peaks)
    for i, wave in enumerate(headings):
        for j, current in enumerate(headings):
            wave_moment = moments(wave, current, phases, 65)
            for case in range(2):
                combined = wave_moment + case * BUOYANCY_MOMENT
                magnitude = np.sqrt(np.sum(combined**2, axis=1))
                index = np.argmax(magnitude)
                peaks[case, i, j] = magnitude[index]
                peak_phases[case, i, j] = phases[index]
        if (i + 1) % 10 == 0:
            print(f"Coarse search: {i + 1}/{len(headings)} wave headings", flush=True)

    # Retain every local peak, including those across the 0/360 boundary.
    starts = [[], []]
    for case in range(2):
        for i in range(len(headings)):
            for j in range(len(headings)):
                neighbour_values = []
                for di in [-1, 0, 1]:
                    for dj in [-1, 0, 1]:
                        neighbour_values.append(peaks[
                            case, (i + di) % len(headings),
                            (j + dj) % len(headings)])
                if peaks[case, i, j] >= max(neighbour_values):
                    starts[case].append(
                        [headings[i], headings[j], peak_phases[case, i, j]])
    return starts


# 6. Repeat a smaller grid around each candidate with finer steps.
def refine(start, case):
    centre = np.array(start, dtype=float)
    # Heading half-width, heading step, phase half-width, phase step, points.
    stages = [
        (6.0, 2.0, 6.0, 1.0, 129),
        (2.0, 0.5, 1.0, 0.25, 257),
        (0.5, 0.1, 0.25, 0.05, 513),
        (0.1, 0.02, 0.05, 0.01, 1025),
        (0.02, 0.005, 0.01, 0.005, 2049),
    ]
    for width, step, phase_width, phase_step, points in stages:
        # If a peak reaches an edge, recenter this grid before refining further.
        for attempt in range(20):
            offsets = np.arange(-round(width / step), round(width / step) + 1) * step
            phase_offsets = np.arange(
                -round(phase_width / phase_step),
                round(phase_width / phase_step) + 1) * phase_step
            phases = centre[2] + phase_offsets
            best_value = -np.inf
            for i, dw in enumerate(offsets):
                for j, dc in enumerate(offsets):
                    values = moments(centre[0] + dw, centre[1] + dc, phases, points)
                    values += case * BUOYANCY_MOMENT
                    magnitude = np.sqrt(np.sum(values**2, axis=1))
                    index = np.argmax(magnitude)
                    if magnitude[index] > best_value:
                        best_value = magnitude[index]
                        best_point = np.array([centre[0] + dw, centre[1] + dc, phases[index]])
                        best_moment = values[index].copy()
                        edge = (i in [0, len(offsets) - 1]
                                or j in [0, len(offsets) - 1]
                                or index in [0, len(phases) - 1])
            centre = best_point
            if not edge:
                break
        else:
            raise RuntimeError("Refinement reached its recentering limit.")
    return best_value, centre % 360, best_moment


def main():
    print("PART 3(a) - NUMPY / TRAPEZOIDAL RULE / GRID SEARCH", flush=True)
    starts = coarse_search()
    results = []
    for case in range(2):
        candidates = []
        for number, start in enumerate(starts[case]):
            print(f"Case {case + 1}: refining candidate {number + 1}/{len(starts[case])}",
                  flush=True)
            candidates.append(refine(start, case))
        largest = max(result[0] for result in candidates)
        # Symmetric peaks can differ by tiny numerical errors.
        # Among peaks within 1 N m, use the heading nearest 180 degrees.
        tied = [result for result in candidates if largest - result[0] < 1.0]
        best = min(tied, key=lambda result: abs(result[1][0] - 180))
        results.append(best)

    print("\nPeak moments in MN m; headings and phase in degrees")
    print(f"{'Load case':<34} {'Peak':>9} {'Mx':>9} {'My':>9}"
          f" {'Wave':>9} {'Current':>9} {'Phase':>9}")
    for name, (peak, angles, components) in zip(CASE_NAMES, results):
        print(f"{name:<34} {peak / 1e6:9.2f}"
              f" {components[0] / 1e6:9.2f} {components[1] / 1e6:9.2f}"
              f" {angles[0]:9.3f} {angles[1]:9.3f} {angles[2]:9.3f}")

    print("\nIntegration check at each selected heading and phase (MN m)")
    print(f"{'Points per member':>18} {'Waves/current':>18} {'With buoyancy':>18}")
    for points in [513, 1025, 2049, 4097]:
        checked = []
        for case, (_, angles, _) in enumerate(results):
            vector = moments(angles[0], angles[1], [angles[2]], points)[0]
            vector += case * BUOYANCY_MOMENT
            checked.append(np.sqrt(np.sum(vector**2)) / 1e6)
        print(f"{points:18d} {checked[0]:18.5f} {checked[1]:18.5f}")


if __name__ == "__main__":
    main()
