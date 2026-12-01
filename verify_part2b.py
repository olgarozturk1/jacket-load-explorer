"""Verify the reconstructed report model; optionally repeat its full grid search.

Run: python verify_part2b.py --full-search
Uses NumPy checks of physical limits and the independently audited report values.
Results are written to results/part2b_verification.json. No report is edited.
"""

from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import part2b as model


def cycle(wave, current, n_points=2049):
    """0.25-degree phase grid, in batches to limit memory use."""
    phases = np.arange(0.0, 360.0, 0.25)
    chunks = [model.jacket_forces(wave, current, p, n_points)
              for p in np.array_split(phases, 12)]
    names = ["drag", "inertia", "base_pressure", "hydrodynamic", "compression"]
    result = {name: np.concatenate([c[name] for c in chunks]) for name in names}
    for name in ["drag_groups", "inertia_groups"]:
        result[name] = np.concatenate([c[name] for c in chunks], axis=1)
    return phases, result


def statistics(values):
    return {"mean_N": float(np.mean(values)),
            "half_range_N": float((np.max(values) - np.min(values)) / 2),
            "minimum_N": float(np.min(values)), "maximum_N": float(np.max(values))}


def run_checks(full_search=False):
    saved = model.AMPLITUDE, model.CURRENT_SPEED, model.EXPOSED_BASES
    output = {"model": "Report-equation reconstruction with exposed column bases",
              "phase_step_for_statistics_deg": 0.25,
              "spatial_points_for_statistics": 2049,
              "original_author_solver_inspected": False}
    try:
        model.EXPOSED_BASES = True
        np.testing.assert_allclose(model.BUOYANCY, 24861303.400, rtol=0, atol=0.01)
        np.testing.assert_allclose(model.COLUMN_BASE_UPLIFT, 20217279.6992, rtol=0, atol=0.01)
        output["buoyancy_N"] = float(model.constant_buoyancy())

        # The free surface may lie above a raised-water diagonal's actual top.
        fractions = np.linspace(0.0, 1.0, 101)
        wet = model.submerged_fraction(-37, 42, np.array([np.pi/2]), 0, fractions)
        np.testing.assert_array_equal(wet, [1.0])
        dry = model.submerged_fraction(7, 42, np.array([np.pi/2]), 0, fractions)
        np.testing.assert_array_equal(dry, [0.0])

        # A steady current has zero inertia/base-wave pressure and a known
        # vertical drag from the two x-z diagonals, independent of phase.
        model.AMPLITUDE = 0.0
        current = model.jacket_forces(180, 180, [0, 45, 180], 2049)
        np.testing.assert_allclose(current["drag"], 52125.4054, rtol=0, atol=0.01)
        np.testing.assert_array_equal(current["inertia"], [0.0]*3)
        np.testing.assert_array_equal(current["base_pressure"], [0.0]*3)
        np.testing.assert_allclose(current["compression"], 53566571.194, rtol=0, atol=0.02)
        output["current_only"] = {"upward_force_N": float(current["drag"][0]),
                                  "compression_N": float(current["compression"][0])}

        # With neither waves nor current, only weight and SWL buoyancy remain.
        model.CURRENT_SPEED = 0.0
        quiet = model.jacket_forces(0, 0, [0, 90], 129)
        np.testing.assert_array_equal(quiet["hydrodynamic"], [0.0, 0.0])
        np.testing.assert_allclose(quiet["compression"], model.WEIGHT-model.BUOYANCY)
        model.AMPLITUDE, model.CURRENT_SPEED = saved[:2]

        # Report's horizontal governing headings; Table 10 uses fixed headings.
        phases, at_horizontal = cycle(179.65, 179.80)
        group_stats = {}
        for i, name in enumerate(model.GROUPS):
            group_stats[name] = {
                "drag": statistics(at_horizontal["drag_groups"][i]),
                "inertia": statistics(at_horizontal["inertia_groups"][i])}
        output["table10_at_horizontal_headings"] = {
            "wave_heading_deg": 179.65, "current_heading_deg": 179.80,
            "groups": group_stats,
            **{name: statistics(at_horizontal[name]) for name in
               ["drag", "inertia", "base_pressure", "hydrodynamic", "compression"]}}
        np.testing.assert_allclose(np.mean(at_horizontal["hydrodynamic"]),146100,rtol=0, atol=10)
        np.testing.assert_allclose(statistics(at_horizontal["base_pressure"])["half_range_N"],1128173,rtol=0, atol=10)

        at_peak = model.jacket_forces(135, 135, [266.5358], 2049)
        np.testing.assert_allclose(at_peak["compression"], 54695871, rtol=0, atol=2)
        np.testing.assert_allclose(at_peak["drag"], -12140, rtol=0, atol=10)
        np.testing.assert_allclose(at_peak["inertia"], 66010, rtol=0, atol=10)
        np.testing.assert_allclose(at_peak["base_pressure"], -1131050, rtol=0, atol=10)
        output["reported_vertical_peak_check"] = {
            "wave_heading_deg":135,"current_heading_deg":135,"phase_deg":266.5358,
            **{name:float(at_peak[name][0]) for name in
               ["drag","inertia","base_pressure","hydrodynamic","compression"]}}

        # A reference evaluation of the report's impermeable-contact optimum;
        # this check is not an independent global search for that alternative.
        model.EXPOSED_BASES = False
        no_pressure = model.jacket_forces(276.73, 285.45, [95.93], 2049)
        np.testing.assert_allclose(model.constant_buoyancy(),4644023.7010,rtol=0, atol=0.01)
        np.testing.assert_array_equal(no_pressure["base_pressure"], [0.0])
        np.testing.assert_allclose(no_pressure["compression"],74416000,rtol=0, atol=2000)
        output["impermeable_reference_check"] = {
            "global_search_repeated":False,
            "wave_heading_deg":276.73,"current_heading_deg":285.45,"phase_deg":95.93,
            "buoyancy_N":float(model.constant_buoyancy()),
            "compression_N":float(no_pressure["compression"][0])}

        model.EXPOSED_BASES = True
        if full_search:
            best, _, _ = model.find_maximum()
            final = model.jacket_forces(best["wave"],best["current"],[best["phase"]],2049)
            np.testing.assert_allclose(best["force"],54695871,rtol=0, atol=2)
            output["full_search"] = {key:float(value) for key,value in best.items()}
            output["search_minus_report_reference_N"] = float(
                best["force"] - at_peak["compression"][0])
            output["spatial_refinement"] = {
                str(n):float(model.jacket_forces(best["wave"],best["current"],
                                                [best["phase"]],n)["compression"][0])
                for n in [257,513,1025,2049]}
            output["full_search_peak_components"] = {
                name:float(final[name][0]) for name in
                ["drag","inertia","base_pressure","hydrodynamic","compression"]}
        output["checks_passed"] = True
    finally:
        model.AMPLITUDE, model.CURRENT_SPEED, model.EXPOSED_BASES = saved
    output["part2b_file_sha256"] = hashlib.sha256(Path(model.__file__).read_bytes()).hexdigest()
    return output


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-search", action="store_true")
    args=parser.parse_args()
    result=run_checks(args.full_search)
    output_path=Path(__file__).parent/"results"/"part2b_verification.json"
    output_path.parent.mkdir(exist_ok=True)
    output_path.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
    print(f"Saved {output_path}")
