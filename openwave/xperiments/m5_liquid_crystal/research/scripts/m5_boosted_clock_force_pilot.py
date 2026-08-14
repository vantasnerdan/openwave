"""Scan the ansatz-level two-center boosted-clock interaction and force."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import curve_fit

from m5_boosted_clock_force_instrument import (
    evaluate_pair,
    evaluate_single,
    pair_configs,
)

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"


def force_and_power(separations: np.ndarray, potential: np.ndarray) -> dict:
    spline = CubicSpline(separations, potential, bc_type="natural")
    force = -spline(separations, 1)
    interior = slice(1, -1)

    def power(distance, amplitude, exponent):
        return amplitude * distance ** (-exponent)

    parameters, covariance = curve_fit(
        power,
        separations[interior],
        force[interior],
        p0=(float(np.median(force[interior] * separations[interior] ** 2)), 2.0),
        maxfev=20000,
    )
    predicted = power(separations[interior], *parameters)
    residual = force[interior] - predicted
    plateau = force[interior] * separations[interior] ** 2
    exponent_standard_error = float(np.sqrt(covariance[1, 1]))
    if not np.isfinite(exponent_standard_error):
        exponent_standard_error = None
    return {
        "force_spline": force.tolist(),
        "fit_amplitude": float(parameters[0]),
        "fit_exponent_p": float(parameters[1]),
        "fit_exponent_standard_error": exponent_standard_error,
        "power_residual_rms": float(np.sqrt(np.mean(residual**2))),
        "minus_force_d2_plateau": (-plateau).tolist(),
        "plateau_cv": float(np.std(plateau) / max(abs(np.mean(plateau)), 1e-300)),
        "all_interior_forces_attractive": bool(np.all(force[interior] < 0.0)),
    }


def run(args: argparse.Namespace) -> dict:
    cfg3, cfg4 = pair_configs(args.n, args.box, args.kind)
    single = evaluate_single(
        cfg3,
        cfg4,
        boost_amplitude=args.boost,
        boost_core=args.boost_core,
        boost_range=args.boost_range,
        clock_radius=args.clock_radius,
        current_value=args.current,
    )
    compositions = {}
    for composition in ("sum", "12", "21"):
        rows = [
            evaluate_pair(
                cfg3,
                cfg4,
                separation,
                boost_amplitude=args.boost,
                boost_core=args.boost_core,
                boost_range=args.boost_range,
                clock_radius=args.clock_radius,
                current_value=args.current,
                composition=composition,
            )
            for separation in args.separations
        ]
        potential = np.asarray(
            [row["delta_fixed_J"] - 2.0 * single["delta_fixed_J"] for row in rows]
        )
        compositions[composition] = {
            "rows": rows,
            "U_boosted_clock_interaction": potential.tolist(),
            "force_fit": force_and_power(np.asarray(args.separations), potential),
        }
        print(
            json.dumps(
                {
                    "composition": composition,
                    "U": potential.tolist(),
                    "force_fit": compositions[composition]["force_fit"],
                },
                indent=2,
            )
        )

    primary = np.asarray(compositions["sum"]["U_boosted_clock_interaction"])
    composition_curves = [primary] + [
        np.asarray(compositions[name]["U_boosted_clock_interaction"]) for name in ("12", "21")
    ]
    composition_spread = max(
        float(
            np.linalg.norm(composition_curves[first] - composition_curves[second])
            / max(np.linalg.norm(primary), 1e-300)
        )
        for first in range(len(composition_curves))
        for second in range(first)
    )

    # Exact controls from the quadratic fixed-J definition and b=0 identity.
    zero_rows = [
        evaluate_pair(
            cfg3,
            cfg4,
            separation,
            boost_amplitude=0.0,
            boost_core=args.boost_core,
            boost_range=args.boost_range,
            clock_radius=args.clock_radius,
            current_value=args.current,
            composition="sum",
        )
        for separation in (args.separations[1], args.separations[-2])
    ]
    minus_b_rows = [
        evaluate_pair(
            cfg3,
            cfg4,
            separation,
            boost_amplitude=-args.boost,
            boost_core=args.boost_core,
            boost_range=args.boost_range,
            clock_radius=args.clock_radius,
            current_value=args.current,
            composition="sum",
        )
        for separation in (args.separations[1], args.separations[-2])
    ]
    minus_j_rows = [
        evaluate_pair(
            cfg3,
            cfg4,
            separation,
            boost_amplitude=args.boost,
            boost_core=args.boost_core,
            boost_range=args.boost_range,
            clock_radius=args.clock_radius,
            current_value=-args.current,
            composition="sum",
        )
        for separation in (args.separations[1], args.separations[-2])
    ]
    plus_subset = [compositions["sum"]["rows"][1], compositions["sum"]["rows"][-2]]
    b_evenness_error = max(
        abs(minus["delta_fixed_J"] - plus["delta_fixed_J"])
        / max(abs(plus["delta_fixed_J"]), 1e-300)
        for minus, plus in zip(minus_b_rows, plus_subset)
    )
    j_evenness_error = max(
        abs(minus["delta_fixed_J"] - plus["delta_fixed_J"])
        / max(abs(plus["delta_fixed_J"]), 1e-300)
        for minus, plus in zip(minus_j_rows, plus_subset)
    )
    zero_error = max(abs(row["delta_fixed_J"]) for row in zero_rows)
    primary_fit = compositions["sum"]["force_fit"]
    all_reads = [single] + [row for value in compositions.values() for row in value["rows"]]
    result = {
        "status": "ansatz-level construction diagnostic; not a Newton-limit measurement",
        "config": vars(args),
        "single_self_correction": single,
        "compositions": compositions,
        "controls": {
            "b_zero_max_abs_delta_fixed_J": zero_error,
            "b_sign_evenness_relative_error": b_evenness_error,
            "J_sign_evenness_relative_error": j_evenness_error,
            "composition_spread_rel_l2": composition_spread,
        },
        "gates": {
            "all_lorentz_residuals_lt_1e_minus_10": max(
                row["lorentz_residual"] for row in all_reads
            )
            < 1e-10,
            "all_inertia_matrices_positive": all(
                read[side]["K_positive_definite"]
                for read in all_reads
                for side in ("base", "dressed")
            ),
            "b_zero_control_lt_1e_minus_10": zero_error < 1e-10,
            "b_sign_evenness_lt_1e_minus_8": b_evenness_error < 1e-8,
            "J_sign_evenness_lt_1e_minus_12": j_evenness_error < 1e-12,
            "composition_spread_lt_0p1": composition_spread < 0.1,
            "all_interior_forces_attractive": primary_fit["all_interior_forces_attractive"],
            "force_exponent_standard_error_lt_0p25": (
                primary_fit["fit_exponent_standard_error"] is not None
                and primary_fit["fit_exponent_standard_error"] < 0.25
            ),
            "force_exponent_compatible_with_2_at_2sigma": (
                primary_fit["fit_exponent_standard_error"] is not None
                and abs(primary_fit["fit_exponent_p"] - 2.0)
                < 2.0 * primary_fit["fit_exponent_standard_error"]
            ),
            "inverse_square_plateau_cv_lt_0p15": primary_fit["plateau_cv"] < 0.15,
        },
        "not_computed": [
            "a model-owner-approved two-center boost composition",
            "a canonical two-local-clock mass dictionary",
            "stationary constrained two-body fields or a reaction-force estimator",
            "h, box, profile, constraint, and fit-window refinement",
            "an observed Newton constant G",
        ],
    }
    result["all_gates_pass"] = all(result["gates"].values())
    output = DATA / f"m5_boosted_clock_force_pilot_n{args.n}_{args.kind}.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"controls": result["controls"], "gates": result["gates"]}, indent=2))
    print(f"wrote {output}")
    return result


def parser() -> argparse.ArgumentParser:
    out = argparse.ArgumentParser()
    out.add_argument("--n", type=int, default=16)
    out.add_argument("--box", type=float, default=48.0)
    out.add_argument("--kind", choices=("same", "anti"), default="anti")
    out.add_argument(
        "--separations",
        type=float,
        nargs="+",
        default=[10.0, 12.0, 15.0, 18.0, 21.0, 24.0, 27.0, 30.0],
    )
    out.add_argument("--boost", type=float, default=0.08)
    out.add_argument("--boost-core", type=float, default=3.0)
    out.add_argument("--boost-range", type=float, default=8.0)
    out.add_argument("--clock-radius", type=float, default=7.0)
    out.add_argument("--current", type=float, default=0.1)
    return out


def main() -> int:
    args = parser().parse_args()
    result = run(args)
    return 0 if result["all_gates_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
