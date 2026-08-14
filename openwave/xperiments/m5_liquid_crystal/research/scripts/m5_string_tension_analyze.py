"""Aggregate the candidate M5 constrained-tube pilot and promotion gates.

This analysis is deliberately stricter than the per-rung pilot.  A positive
slope at one constraint/grid is not a tension measurement.  The aggregate
requires estimator agreement, a stable strong-constraint limit, a fixed-box
h trend, and small constraint-energy contamination.  Box/support refinement
and a same-functional physical-unit bridge remain separately required.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
DATA = RESEARCH / "data"
PLOT = RESEARCH / "plots" / "m5_string_tension_pilot.png"
OUT = DATA / "m5_string_tension_analysis.json"


def load(name: str) -> dict:
    return json.loads((DATA / name).read_text())


def linear_intercept(x: np.ndarray, y: np.ndarray) -> dict:
    design = np.column_stack((np.ones_like(x), x))
    coefficient, _, _, _ = np.linalg.lstsq(design, y, rcond=None)
    residual = y - design @ coefficient
    return {
        "intercept": float(coefficient[0]),
        "slope": float(coefficient[1]),
        "residual_rms": float(np.sqrt(np.mean(residual**2))),
        "predicted": (design @ coefficient).tolist(),
    }


def run() -> dict:
    h_rows = [
        load("m5_string_tension_pilot_n16_tube_k1.json"),
        load("m5_string_tension_pilot_n24_tube_k1.json"),
        load("m5_string_tension_pilot_n32_tube_k1.json"),
    ]
    kappa_rows = [
        load("m5_string_tension_pilot_n16_tube_k0p3.json"),
        h_rows[0],
        load("m5_string_tension_pilot_n16_tube_k3.json"),
    ]
    support_row = load("m5_string_tension_pilot_n16_tube_k1_pin3p5.json")
    box_row = load("m5_string_tension_pilot_n20_tube_k1_box60.json")
    rejected_core = load("m5_string_tension_pilot_n16_cores_k1.json")

    h = np.asarray([row["cfg"]["h"] for row in h_rows])
    sigma_augmented = np.asarray([row["fit_augmented"]["sigma"] for row in h_rows])
    sigma_physical = np.asarray([row["fit_physical"]["sigma"] for row in h_rows])
    h2_augmented = linear_intercept(h**2, sigma_augmented)
    h2_physical = linear_intercept(h**2, sigma_physical)

    kappas = np.asarray([row["config"]["kappa"] for row in kappa_rows])
    kappa_sigma = np.asarray([row["fit_augmented"]["sigma"] for row in kappa_rows])
    strong_constraint = linear_intercept(1.0 / kappas, kappa_sigma)

    validation_rows = h_rows + kappa_rows + [support_row, box_row]
    reaction_errors = [row["reaction_vs_curve_rel_l2"] for row in validation_rows]
    all_stationary = all(row["gates"]["all_rows_stationary"] for row in validation_rows)
    k1_k3_difference = float(abs(kappa_sigma[1] - kappa_sigma[2]) / abs(kappa_sigma[2]))
    fine_to_continuum = float(
        abs(sigma_augmented[-1] - h2_augmented["intercept"]) / abs(h2_augmented["intercept"])
    )
    fine_constraint_fraction = float(
        abs(sigma_augmented[-1] - sigma_physical[-1]) / abs(sigma_augmented[-1])
    )
    support_relative = float(
        abs(support_row["fit_augmented"]["sigma"] - h_rows[0]["fit_augmented"]["sigma"])
        / abs(h_rows[0]["fit_augmented"]["sigma"])
    )
    box_relative = float(
        abs(box_row["fit_augmented"]["sigma"] - h_rows[0]["fit_augmented"]["sigma"])
        / abs(h_rows[0]["fit_augmented"]["sigma"])
    )

    gates = {
        "all_rows_stationary": all_stationary,
        "all_reaction_vs_curve_rel_l2_lt_0p15": bool(max(reaction_errors) < 0.15),
        "all_h_rung_sigmas_positive": bool(np.all(sigma_augmented > 0.0)),
        "fine_to_h2_intercept_rel_lt_0p10": bool(fine_to_continuum < 0.10),
        "kappa_1_vs_3_rel_lt_0p10": bool(k1_k3_difference < 0.10),
        "fine_constraint_fraction_lt_0p10": bool(fine_constraint_fraction < 0.10),
        "endpoint_only_candidate_rejected": (
            rejected_core["fit_augmented"]["sigma"] <= 0.0
            or not rejected_core["gates"]["reaction_matches_curve_rel_l2_lt_0p15"]
        ),
        "fixed_h_box_shift_rel_lt_0p10": bool(box_relative < 0.10),
        "constraint_support_shift_rel_lt_0p10": bool(support_relative < 0.10),
        "smooth_continuum_pair_target": False,
        "measured_post_relax_inter_core_separation": False,
        "constraint_definition_fixed_across_h": False,
        "resolution_scaled_stationarity_tolerance": False,
        "topologically_trivial_counterexample_rejected": False,
        "fixed_boundary_penalty_negligible_at_all_h": False,
        "same_functional_cornell_unit_bridge_complete": False,
    }

    result = {
        "status": (
            "constrained-tube cost pilot; independent interpretation gates reject "
            "an inter-core tension reading"
        ),
        "h_ladder": [
            {
                "n": row["cfg"]["n"],
                "box": row["cfg"]["L"],
                "h": row["cfg"]["h"],
                "sigma_augmented": row["fit_augmented"]["sigma"],
                "sigma_physical": row["fit_physical"]["sigma"],
                "reaction_vs_curve_rel_l2": row["reaction_vs_curve_rel_l2"],
            }
            for row in h_rows
        ],
        "h2_extrapolation_augmented": h2_augmented,
        "h2_extrapolation_physical": h2_physical,
        "fine_to_h2_intercept_relative": fine_to_continuum,
        "kappa_ladder": [
            {
                "kappa": row["config"]["kappa"],
                "sigma_augmented": row["fit_augmented"]["sigma"],
                "sigma_physical": row["fit_physical"]["sigma"],
            }
            for row in kappa_rows
        ],
        "linear_in_inverse_kappa_diagnostic": strong_constraint,
        "kappa_1_vs_3_relative": k1_k3_difference,
        "fine_constraint_fraction": fine_constraint_fraction,
        "constraint_support_probe": {
            "baseline_pin_radius": h_rows[0]["config"]["pin_radius"],
            "probe_pin_radius": support_row["config"]["pin_radius"],
            "baseline_sigma_augmented": h_rows[0]["fit_augmented"]["sigma"],
            "probe_sigma_augmented": support_row["fit_augmented"]["sigma"],
            "relative_shift": support_relative,
        },
        "fixed_h_box_probe": {
            "baseline_n": h_rows[0]["cfg"]["n"],
            "baseline_box": h_rows[0]["cfg"]["L"],
            "probe_n": box_row["cfg"]["n"],
            "probe_box": box_row["cfg"]["L"],
            "h": h_rows[0]["cfg"]["h"],
            "baseline_sigma_augmented": h_rows[0]["fit_augmented"]["sigma"],
            "probe_sigma_augmented": box_row["fit_augmented"]["sigma"],
            "relative_shift": box_relative,
        },
        "rejected_endpoint_only_candidate": {
            "sigma_augmented": rejected_core["fit_augmented"]["sigma"],
            "reaction_vs_curve_rel_l2": rejected_core["reaction_vs_curve_rel_l2"],
            "gates": rejected_core["gates"],
        },
        "cornell_conversion": {
            "formula": "sigma_GeV_per_fm = sigma_code * E0_GeV / length0_fm",
            "value": None,
            "reason": "no energy/length calibration from the same T2 functional and state family",
        },
        "gates": gates,
        "instrument_grade_tension_established": all(gates.values()),
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n")
    plot(result, h_rows)
    return result


def plot(result: dict, h_rows: list[dict]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for row in h_rows:
        d = [item["d_constraint"] for item in row["rows"]]
        energy = [item["energies"]["E_augmented"] for item in row["rows"]]
        axes[0].plot(d, energy, "o-", label=f"N={row['cfg']['n']}, h={row['cfg']['h']:.2f}")
    axes[0].set(xlabel="constraint separation d", ylabel="stationary augmented energy")
    axes[0].legend(frameon=False)

    h2 = np.asarray([item["h"] ** 2 for item in result["h_ladder"]])
    sigma = np.asarray([item["sigma_augmented"] for item in result["h_ladder"]])
    axes[1].plot(h2, sigma, "o", label="constrained slopes")
    fit = result["h2_extrapolation_augmented"]
    xx = np.linspace(0.0, 1.05 * max(h2), 100)
    axes[1].plot(xx, fit["intercept"] + fit["slope"] * xx, "--", label="linear in h^2")
    axes[1].set(xlabel="h^2", ylabel="sigma in code energy / code length")
    axes[1].legend(frameon=False)
    fig.tight_layout()
    PLOT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(PLOT, dpi=180)
    plt.close(fig)


def main() -> int:
    result = run()
    print(json.dumps({"gates": result["gates"]}, indent=2))
    print(f"wrote {OUT}")
    print(f"wrote {PLOT}")
    return 0 if result["instrument_grade_tension_established"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
