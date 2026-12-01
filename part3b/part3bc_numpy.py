"""Parts 3(b) and 3(c) with NumPy. Run this whole file in Spyder (F5).

Calculates both 40 m and 42 m cases independently. The reference origin
moves with SWL, while the physical jacket stays fixed.
Uses the same physical assumptions as part3a_numpy.py, including exposed bases,
independent normal-component drag, linear wave-current kinematics extended to
the local surface and steady SWL buoyancy. Upper beams use their submerged
circular area and projected widths; kinematics use their centreline.
NumPy 2.0 or later is required for np.trapezoid.
"""
import numpy as np

RHO, G = 1025.0, 9.81
CD, CM = 1.2, 0.8
AMPLITUDE, PERIOD, CURRENT = 6.0, 10.0, 1.6
OMEGA = 2 * np.pi / PERIOD
CORNERS = [(0, 0), (0, 30), (30, 0), (30, 30)]
GROUP_NAMES = ["Columns", "Lower beams", "xz diagonals", "yz diagonals", "Upper beams", "Base pressure"]


# 1. Geometry: each row contains diameter, bottom/start, top/end, column flag.
def make_members(depth):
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
    for y in [0, 30]:
        members.append((2.0, [0, y, 7], [30, y, 7], False))
    for x in [0, 30]:
        members.append((2.0, [x, 0, 7], [x, 30, 7], False))
    shifted = []
    for diameter, start, end, column in members:
        start, end = np.array(start, dtype=float), np.array(end, dtype=float)
        start[2] -= depth - 40
        end[2] -= depth - 40
        shifted.append((diameter, start, end, column))
    return shifted




# 2. Find the wave number by sampling the dispersion equation and interpolating.
def wave_parameters(wave_heading, current_heading, depth):
    wave_angle = np.deg2rad(wave_heading)
    current_angle = np.deg2rad(current_heading)
    ex, ey = np.cos(wave_angle), np.sin(wave_angle)
    current_x = CURRENT * np.cos(current_angle)
    current_y = CURRENT * np.sin(current_angle)
    current_along_wave = current_x * ex + current_y * ey

    lower, upper = 0.0001, 0.12
    for refinement in range(3):
        samples = np.linspace(lower, upper, 101)
        residual = (np.sqrt(G * samples * np.tanh(samples * depth))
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
def steady_buoyancy(depth):
    group_moments = np.zeros((6, 2))
    for member, (diameter, start, end, column) in enumerate(make_members(depth)):
        if diameter != 1.0:
            continue  # Other submerged groups have symmetric buoyancy moments.
        start, end = np.array(start), np.array(end)
        vector = end - start
        fraction = -start[2] / vector[2]
        wet_length = fraction * np.sqrt(np.sum(vector**2))
        centre = start + fraction * vector / 2
        force = RHO * G * np.pi * diameter**2 / 4 * wet_length
        group = 2 if member < 10 else 3
        group_moments[group, 0] += (centre[1] - 15) * force
        group_moments[group, 1] -= (centre[0] - 15) * force
    sine_angle = 42 / np.sqrt(42**2 + 30**2)
    volume = (4 * np.pi * 4**2 / 4 * depth
              + 4 * np.pi * 2**2 / 4 * 26
              + 4 * np.pi / 4 * (depth - 5) / sine_angle)
    return RHO * G * volume, group_moments




# 4. Simultaneous moments for one heading pair and an array of phases.
def loads(wave_heading, current_heading, phases, depth, points):
    ex, ey, current_x, current_y, k, sigma = wave_parameters(
        wave_heading, current_heading, depth)
    phases = np.atleast_1d(phases)
    phase_radians = np.deg2rad(phases)
    group_moments = np.zeros((6, len(phases), 2))
    total_force = np.zeros((len(phases), 3))
    fractions = np.linspace(0, 1, points)

    for member, (diameter, start, end, column) in enumerate(make_members(depth)):
        if member < 4:
            group = 0
        elif member < 8:
            group = 1
        elif member < 10:
            group = 2
        elif member < 12:
            group = 3
        else:
            group = 4
        if group == 4 and depth == 40:
            continue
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

        scale = AMPLITUDE * sigma / np.sinh(k * depth)
        horizontal_amplitude = scale * np.cosh(k * (z + depth))
        vertical_amplitude = scale * np.sinh(k * (z + depth))
        u = horizontal_amplitude * np.sin(theta)
        w = vertical_amplitude * np.cos(theta)
        horizontal_acceleration = sigma * horizontal_amplitude * np.cos(theta)
        vertical_acceleration = -sigma * vertical_amplitude * np.sin(theta)
        vx, vy = current_x + ex * u, current_y + ey * u
        ax, ay = ex * horizontal_acceleration, ey * horizontal_acceleration
        area = np.full_like(x, np.pi * diameter**2 / 4)
        horizontal_width = np.full_like(x, diameter)
        vertical_width = np.full_like(x, diameter)
        if group == 4:
            # Partly submerged circular cross-section of an upper beam.
            wet_height = np.clip(AMPLITUDE * np.sin(theta) - (z - diameter / 2),
                                 0, diameter)
            radius = diameter / 2
            offset = wet_height - radius
            half_chord = np.sqrt(np.maximum(0, radius**2 - offset**2))
            area = radius**2 * (np.pi / 2 + np.arcsin(offset / radius)) + offset * half_chord
            horizontal_width = wet_height
            vertical_width = np.where(wet_height < radius, 2 * half_chord, diameter)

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
            for direction, (nx, ny, nz) in enumerate(normals):
                width = horizontal_width if direction == 0 else vertical_width
                normal_velocity = nx * vx + ny * vy + nz * w
                normal_acceleration = nx * ax + ny * ay + nz * vertical_acceleration
                force = (0.5 * RHO * CD * width
                         * normal_velocity * np.abs(normal_velocity)
                         + RHO * CM * area * normal_acceleration)
                fx += force * nx
                fy += force * ny
                fz += force * nz

        # r cross F, evaluated before integration and summation.
        moment_x = (y - 15) * fz - (z + depth) * fy
        moment_y = (z + depth) * fx - (x - 15) * fz
        group_moments[group, :, 0] += np.trapezoid(moment_x, distance, axis=1)
        group_moments[group, :, 1] += np.trapezoid(moment_y, distance, axis=1)
        for component, force in enumerate([fx, fy, fz]):
            total_force[:, component] += np.trapezoid(force, distance, axis=1)

    # Oscillating pressure acts upward on the exposed column bases.
    pressure_force = (RHO * G * AMPLITUDE * np.pi * 4**2 / 4
                      / np.cosh(k * depth))
    for x, y in CORNERS:
        force = pressure_force * np.sin(phase_radians - k * (ex * x + ey * y))
        group_moments[5, :, 0] += (y - 15) * force
        group_moments[5, :, 1] -= (x - 15) * force
        total_force[:, 2] += force
    buoyancy, steady_moments = steady_buoyancy(depth)
    wave_moment = np.sum(group_moments, axis=0)
    total_moment = wave_moment + np.sum(steady_moments, axis=0)
    downward = 8e6 * G - buoyancy - total_force[:, 2]
    horizontal = np.sqrt(total_force[:, 0]**2 + total_force[:, 1]**2)
    least = downward / 4 - (np.abs(total_moment[:, 0]) + np.abs(total_moment[:, 1])) / 60
    greatest = downward / 4 + (np.abs(total_moment[:, 0]) + np.abs(total_moment[:, 1])) / 60
    # All search scores are maximised; negate minimum compression.
    scores = np.column_stack([
        np.sqrt(np.sum(wave_moment**2, axis=1)) / 1e6,
        np.sqrt(np.sum(total_moment**2, axis=1)) / 1e6,
        -least / 1e6,
        greatest / 1e6,
        horizontal / downward,
    ])
    return scores, total_moment, downward, horizontal, group_moments, steady_moments




OBJECTIVES = ["Wave-current moment", "Moment including buoyancy",
              "Minimum corner compression", "Maximum corner compression",
              "Maximum horizontal/downward ratio"]


def coarse_search(depth):
    headings = np.arange(0.0, 360.0, 6.0)
    phases = np.arange(0.0, 360.0, 3.0)
    peaks = np.zeros((5, len(headings), len(headings)))
    peak_phases = np.zeros_like(peaks)
    for i, wave in enumerate(headings):
        for j, current in enumerate(headings):
            scores = loads(wave, current, phases, depth, 65)[0]
            for objective in range(5):
                index = np.argmax(scores[:, objective])
                peaks[objective, i, j] = scores[index, objective]
                peak_phases[objective, i, j] = phases[index]
        if (i + 1) % 10 == 0:
            print(f"{depth} m coarse search: {i + 1}/60 wave headings", flush=True)
    starts = [[] for objective in range(5)]
    for objective in range(5):
        for i in range(len(headings)):
            for j in range(len(headings)):
                neighbours = []
                for di in [-1, 0, 1]:
                    for dj in [-1, 0, 1]:
                        neighbours.append(peaks[
                            objective, (i + di) % len(headings),
                            (j + dj) % len(headings)])
                if peaks[objective, i, j] >= max(neighbours):
                    starts[objective].append(
                        [headings[i], headings[j], peak_phases[objective, i, j]])
    return starts


def refine(start, objective, depth):
    centre = np.array(start, dtype=float)
    stages = [(6, 2, 6, 1, 129), (2, 0.5, 1, 0.25, 257),
              (0.5, 0.1, 0.25, 0.05, 513),
              (0.1, 0.02, 0.05, 0.01, 1025),
              (0.02, 0.005, 0.01, 0.005, 2049)]
    for width, step, phase_width, phase_step, points in stages:
        for attempt in range(20):
            offsets = np.arange(-round(width / step), round(width / step) + 1) * step
            phase_offsets = np.arange(-round(phase_width / phase_step),
                                      round(phase_width / phase_step) + 1) * phase_step
            phases = centre[2] + phase_offsets
            best_value = -np.inf
            for i, dw in enumerate(offsets):
                for j, dc in enumerate(offsets):
                    scores = loads(centre[0] + dw, centre[1] + dc,
                                   phases, depth, points)[0][:, objective]
                    index = np.argmax(scores)
                    if scores[index] > best_value:
                        best_value = scores[index]
                        best_point = np.array([centre[0] + dw, centre[1] + dc, phases[index]])
                        edge = (i in [0, len(offsets) - 1]
                                or j in [0, len(offsets) - 1]
                                or index in [0, len(phases) - 1])
            centre = best_point
            if not edge:
                break
        else:
            raise RuntimeError("Refinement reached its recentering limit.")
    return best_value, centre % 360


def main():
    comparisons = []
    for depth in [40.0, 42.0]:
        print(f"\nPART 3 - {depth:.0f} m WATER DEPTH", flush=True)
        starts = coarse_search(depth)
        results = []
        for objective, name in enumerate(OBJECTIVES):
            candidates = []
            for number, start in enumerate(starts[objective]):
                print(f"{depth:.0f} m | {name} | candidate {number + 1}/{len(starts[objective])}",
                      flush=True)
                candidates.append(refine(start, objective, depth))
            largest = max(value for value, angles in candidates)
            tied = [r for r in candidates if largest - r[0] < 1e-6]
            results.append(min(tied, key=lambda r: abs(r[1][0] - 180)))

        print("\nEach row is maximised/minimised separately.")
        print(f"{'Quantity':<37} {'Value':>12} {'Wave':>10} {'Current':>10} {'Phase':>10}")
        for objective, (name, (score, angles)) in enumerate(zip(OBJECTIVES, results)):
            value = -score if objective == 2 else score
            units = "MN m" if objective < 2 else "MN" if objective < 4 else "ratio"
            print(f"{name:<37} {value:12.6f} {angles[0]:10.3f}"
                  f" {angles[1]:10.3f} {angles[2]:10.3f} {units}")

        # Signed projections of simultaneous member moments onto the total moment.
        angles = results[1][1]
        scores, total, downward, horizontal, groups, steady = loads(
            angles[0], angles[1], [angles[2]], depth, 4097)
        direction = total[0] / np.sqrt(np.sum(total[0]**2))
        projections = np.sum((groups[:, 0] + steady) * direction, axis=1) / 1e6
        comparisons.append(projections)
        print("\nMember contributions at the peak including buoyancy (MN m)")
        for name, value in zip(GROUP_NAMES, projections):
            print(f"{name:<20} {value:12.6f}")
        print(f"{'Sum':<20} {np.sum(projections):12.6f}")

        print("\nIntegration check at the five selected heading/phase combinations")
        print("Points       Wave moment   With buoyancy   Min corner   Max corner   FH/N")
        for points in [513, 1025, 2049, 4097]:
            checked = []
            for objective, (_, angles) in enumerate(results):
                score = loads(angles[0], angles[1], [angles[2]], depth, points)[0][0, objective]
                checked.append(-score if objective == 2 else score)
            print(f"{points:6d} " + " ".join(f"{value:13.6f}" for value in checked))

        print("\nCorner compression at the minimum-corner case (MN)")
        angles = results[2][1]
        _, total, downward, _, _, _ = loads(angles[0], angles[1], [angles[2]], depth, 4097)
        mx, my = total[0]
        for x, y in CORNERS:
            compression = downward[0] / 4 - mx * (y - 15) / 900 + my * (x - 15) / 900
            print(f"Corner ({x:2d}, {y:2d})   {compression / 1e6:.6f}")

    print("\nPART 3(b)(ii) - MEMBER COMPARISON AT EACH DEPTH'S TOTAL PEAK")
    print(f"{'Member group':<20} {'40 m':>12} {'42 m':>12} {'Change':>12}")
    for name, baseline, raised in zip(GROUP_NAMES, comparisons[0], comparisons[1]):
        print(f"{name:<20} {baseline:12.6f} {raised:12.6f} {raised - baseline:12.6f}")
    baseline, raised = np.sum(comparisons[0]), np.sum(comparisons[1])
    print(f"{'Total (MN m)':<20} {baseline:12.6f} {raised:12.6f} {raised - baseline:12.6f}")
    print(f"Increase: {100 * (raised / baseline - 1):.3f} percent")


if __name__ == "__main__":
    main()
