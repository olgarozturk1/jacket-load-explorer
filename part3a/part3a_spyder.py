"""Part 3(a): peak overturning moment at the seabed for 40 m water depth.

Open this file in Spyder and run the whole file (F5).
Both load cases include wave pressure on the four exposed column bases.
Moments are taken about the footprint centre (15, 15, -40) m.
Headings and reference phase are in degrees. Output moments are in MN m.
"""

import numpy as np
from scipy.optimize import brentq, minimize
from numpy.polynomial.legendre import leggauss
from functools import lru_cache

rho, g, cd, cm = 1025.0, 9.81, 1.2, 0.8
a, T, Uc = 6.0, 10.0, 1.6
omega = 2 * np.pi / T
alpha = np.arctan2(42.0, 30.0)
sa, ca = np.sin(alpha), np.cos(alpha)


@lru_cache(None)
def quad(n):
    q, w = leggauss(n)
    return (q + 1) / 2, w / 2


def members(depth):
    shift = depth - 40
    out = []
    for x, y in [(0, 0), (0, 30), (30, 0), (30, 30)]:
        out.append((0, 4.0, np.array([x, y, -40.0]), np.array([x, y, 12.0])))
    for z, group in [(-35, 1), (7, 4)]:
        for p, q in [
            ((0, 0, z), (30, 0, z)),
            ((0, 30, z), (30, 30, z)),
            ((0, 0, z), (0, 30, z)),
            ((30, 0, z), (30, 30, z)),
        ]:
            out.append((group, 2.0, np.array(p, dtype=float), np.array(q, dtype=float)))
    for y in [0, 30]:
        out.append((2, 1.0, np.array([0.0, y, -35]), np.array([30.0, y, 7])))
    for x in [0, 30]:
        out.append((3, 1.0, np.array([x, 30.0, -35]), np.array([x, 0.0, 7])))
    for group, D, p, q in out:
        p[2] -= shift
        q[2] -= shift
    return out


def steady(depth):
    B = (
        rho
        * g
        * (
            4 * np.pi * 4**2 / 4 * depth
            + 4 * np.pi * 2**2 / 4 * 26
            + 4 * np.pi / 4 * (depth - 5) / sa
        )
    )
    bp = 2 * rho * g * np.pi / 4 * (depth - 5) / sa
    mb = (15 - 15 * (depth - 5) / 42) * bp
    return B, np.array([mb, mb])


def steady_group_moments(depth):
    """Horizontal moment of each group's still-water buoyancy about the base centre."""
    moments = np.zeros((6, 2))
    # Column and lower-beam buoyancy is symmetric. Upper beams are dry in still water.
    for group, diameter, foot, top in members(depth):
        if group not in (2, 3):
            continue
        axis = top - foot
        wet_fraction = np.clip(-foot[2] / axis[2], 0.0, 1.0)
        wet_length = wet_fraction * np.linalg.norm(axis)
        buoyancy = rho * g * (np.pi * diameter**2 / 4) * wet_length
        centre = foot + 0.5 * wet_fraction * axis
        # A vertical force F at (x, y) gives (Mx, My) = ((y-15)F, (15-x)F).
        moments[group] += buoyancy * np.array([centre[1] - 15.0, 15.0 - centre[0]])
    return moments


def wavepars(bw, bc, depth):
    ew = np.array([np.cos(np.deg2rad(bw)), np.sin(np.deg2rad(bw))])
    cur = Uc * np.array([np.cos(np.deg2rad(bc)), np.sin(np.deg2rad(bc))])
    c = cur @ ew
    k = brentq(
        lambda k: np.sqrt(g * k * np.tanh(k * depth)) + k * c - omega, 0.0001, 0.12, xtol=1e-14
    )
    return ew, cur, k, omega - k * c


def calc(
    bw,
    bc,
    phases,
    depth=40,
    n=48,
    base=True,
    buoy_moment=False,
    upper=True,
    centroid=False,
):
    phases = np.atleast_1d(phases)
    P = len(phases)
    phase = np.deg2rad(phases)
    ew, cur, k, sigma = wavepars(bw, bc, depth)
    fg = np.zeros((6, P, 3))
    mg = np.zeros((6, P, 2))
    mgv = np.zeros_like(mg)
    q, w = quad(n)
    for group, D, p, end in members(depth):
        delta = end - p
        L = np.linalg.norm(delta)
        span = np.linalg.norm(delta[:2])
        dz = delta[2]
        t0 = phase - k * (p[:2] @ ew)
        dt = k * (delta[:2] @ ew)
        if group == 4 and (depth == 40 or not upper):
            continue
        if dz:
            lo = np.zeros(P)
            # The integration coordinate runs from the lower joint (0) to
            # the upper joint (1), even where the crest rises above it.
            hi = np.ones(P)
            for _ in range(42):
                mid = (lo + hi) / 2
                above = p[2] + dz * mid > a * np.sin(t0 - dt * mid)
                hi = np.where(above, mid, hi)
                lo = np.where(above, lo, mid)
            wet = (lo + hi) / 2
            f = wet[:, None] * q
            wt = wet[:, None] * w * L
        else:
            # Split exact upper-beam wetting/centreline crossings for a single phase.
            cuts = [0.0, 1.0]
            if group == 4 and P == 1 and abs(dt) > 1e-12:
                for level in [p[2] - D / 2, p[2], p[2] + D / 2]:
                    if abs(level / a) <= 1:
                        ang = np.arcsin(level / a)
                        for aa in [ang, np.pi - ang]:
                            for turn in range(-3, 4):
                                fr = (t0[0] - aa - 2 * np.pi * turn) / dt
                                if 0 < fr < 1:
                                    cuts.append(fr)
            cuts = sorted(set(cuts))
            qs = np.concatenate([l + (r - l) * q for l, r in zip(cuts[:-1], cuts[1:])])
            ws = np.concatenate([(r - l) * w for l, r in zip(cuts[:-1], cuts[1:])])
            f = np.broadcast_to(qs, (P, len(qs)))
            wt = np.broadcast_to(ws * L, f.shape)
        xyz = p[None, None, :] + f[:, :, None] * delta
        theta = t0[:, None] - dt * f
        z = xyz[:, :, 2]
        area = np.full(f.shape, np.pi * D**2 / 4)
        width_h = np.full(f.shape, D)
        width_v = np.full(f.shape, D)
        if group == 4:
            h = np.clip(a * np.sin(theta) - (p[2] - D / 2), 0, D)
            R = D / 2
            qh = h - R
            area = R**2 * (np.pi / 2 + np.arcsin(qh / R)) + qh * np.sqrt(
                np.maximum(0, R * R - qh * qh)
            )
            width_h = h
            width_v = np.where(h < R, 2 * np.sqrt(np.maximum(0, R * R - qh * qh)), 2 * R)
            if centroid:
                offset = np.divide(
                    -2 / 3 * np.maximum(0, R * R - qh * qh) ** 1.5,
                    area,
                    out=np.zeros_like(area),
                    where=area > 1e-15,
                )
                z = z + offset
                xyz[:, :, 2] = z
        B = a * sigma / np.sinh(k * depth)
        uu = B * np.cosh(k * (z + depth)) * np.sin(theta)
        ww = B * np.sinh(k * (z + depth)) * np.cos(theta)
        ax = B * sigma * np.cosh(k * (z + depth)) * np.cos(theta)
        az = -B * sigma * np.sinh(k * (z + depth)) * np.sin(theta)
        vel = np.stack([cur[0] + ew[0] * uu, cur[1] + ew[1] * uu, ww], axis=-1)
        acc = np.stack([ew[0] * ax, ew[1] * ax, az], axis=-1)
        force = np.zeros_like(vel)
        if group == 0:
            speed = np.linalg.norm(vel[:, :, :2], axis=-1)
            force[:, :, :2] = (
                0.5 * rho * cd * D * vel[:, :, :2] * speed[:, :, None]
                + rho * cm * np.pi * D * D / 4 * acc[:, :, :2]
            )
        else:
            exy = delta[:2] / span
            nx = np.array([-exy[1], exy[0], 0])
            nv = np.array([dz / L * exy[0], dz / L * exy[1], -span / L])
            for normal, width in [(nx, width_h), (nv, width_v)]:
                un = vel @ normal
                an = acc @ normal
                fn = 0.5 * rho * cd * width * un * np.abs(un) + rho * cm * area * an
                force += fn[:, :, None] * normal
        fg[group] += np.sum(force * wt[:, :, None], axis=1)
        arm = xyz - np.array([15.0, 15.0, -depth])
        moment = np.cross(arm, force)
        mg[group] += np.sum(moment[:, :, :2] * wt[:, :, None], axis=1)
        vmoment = np.stack([arm[:, :, 1] * force[:, :, 2], -arm[:, :, 0] * force[:, :, 2]], axis=-1)
        mgv[group] += np.sum(vmoment * wt[:, :, None], axis=1)
    if base:
        Pb = rho * g * a * (np.pi * 4**2 / 4) / np.cosh(k * depth)
        for x, y in [(0, 0), (0, 30), (30, 0), (30, 30)]:
            fb = Pb * np.sin(phase - k * (np.array([x, y]) @ ew))
            fg[5, :, 2] += fb
            mg[5, :, 0] += (y - 15) * fb
            mg[5, :, 1] -= (x - 15) * fb
    B, Mb = steady(depth)
    F = fg.sum(axis=0)
    M = mg.sum(axis=0) + (Mb if buoy_moment else 0)
    if not base:
        B -= rho * g * 4 * np.pi * 4**2 / 4 * depth
    N = 8e6 * g - B - F[:, 2]
    FH = np.linalg.norm(F[:, :2], axis=1)
    return dict(
        F=F,
        M=M,
        fg=fg,
        mg=mg,
        mgv=mgv,
        N=N,
        FH=FH,
        MOT=np.linalg.norm(M, axis=1),
        Rmin=N / 4 - np.abs(M).sum(axis=1) / 60,
        Rmax=N / 4 + np.abs(M).sum(axis=1) / 60,
        ratio=FH / N,
        k=k,
        sigma=sigma,
        B=B,
        Mb=Mb,
    )


def optimum(
    start, depth=40, key="MOT", base=True, buoy_moment=False, upper=True, centroid=False, n=48
):
    sign = 1 if key == "Rmin" else -1
    scale = 1 if key == "ratio" else 1e6
    fun = (
        lambda p: sign
        * calc(*p[:2], p[2], depth, n, base, buoy_moment, upper, centroid)[key][0]
        / scale
    )
    opt = minimize(
        fun, start, method="Nelder-Mead", options={"maxiter": 500, "xatol": 2e-5, "fatol": 1e-9}
    )
    p = opt.x % 360
    r = calc(*p[:2], p[2], depth, n, base, buoy_moment, upper, centroid)
    group_moments = r["mg"][:, 0]
    if buoy_moment:
        group_moments = group_moments + steady_group_moments(depth)
    return dict(
        point=p,
        value=r[key][0],
        F=r["F"][0],
        M=r["M"][0],
        FH=r["FH"][0],
        N=r["N"][0],
        group_projection=(group_moments @ r["M"][0] / np.linalg.norm(r["M"][0])),
        k=r["k"],
        sigma=r["sigma"],
        success=opt.success,
    )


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
