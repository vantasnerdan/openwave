"""Aggregate the two-center boosted-clock construction diagnostics.

This reader does not repair or reinterpret failed force curves.  It compares
the primary core sector at two lattice spacings and a second seed sector at
the coarse spacing, then emits the compact panel used by the method note.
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
OUT = DATA / "m5_boosted_clock_force_analysis.json"
PLOT = RESEARCH / "plots" / "m5_boosted_clock_force_pilot.png"


def load(name: str) -> dict:
    return json.loads((DATA / name).read_text())


def compact(row: dict) -> dict:
    fit = row["compositions"]["sum"]["force_fit"]
    return {
        "n": row["config"]["n"],
        "h": row["config"]["box"] / row["config"]["n"],
        "kind": row["config"]["kind"],
        "fit_exponent_p": fit["fit_exponent_p"],
        "fit_exponent_standard_error": fit["fit_exponent_standard_error"],
        "plateau_cv": fit["plateau_cv"],
        "all_interior_forces_attractive": fit["all_interior_forces_attractive"],
        "composition_spread_rel_l2": row["controls"]["composition_spread_rel_l2"],
        "gates": row["gates"],
    }


def run() -> dict:
    rows = [
        load("m5_boosted_clock_force_pilot_n16_anti.json"),
        load("m5_boosted_clock_force_pilot_n24_anti.json"),
        load("m5_boosted_clock_force_pilot_n16_same.json"),
    ]
    construction_gates = (
        "all_lorentz_residuals_lt_1e_minus_10",
        "all_inertia_matrices_positive",
        "b_zero_control_lt_1e_minus_10",
        "b_sign_evenness_lt_1e_minus_8",
        "J_sign_evenness_lt_1e_minus_12",
        "composition_spread_lt_0p1",
    )
    force_gates = (
        "all_interior_forces_attractive",
        "force_exponent_standard_error_lt_0p25",
        "force_exponent_compatible_with_2_at_2sigma",
        "inverse_square_plateau_cv_lt_0p15",
    )
    gates = {
        "all_construction_controls_pass": all(
            row["gates"][gate] for row in rows for gate in construction_gates
        ),
        "all_force_gates_pass_at_both_anti_resolutions": all(
            row["gates"][gate] for row in rows[:2] for gate in force_gates
        ),
        "seed_sector_independence": all(rows[2]["gates"][gate] for gate in force_gates),
        "model_owner_approved_two_center_mass_state": False,
        "stationary_two_body_refinement_complete": False,
    }
    result = {
        "status": "tested construction fails the inverse-square oracle; Newton-limit row remains open",
        "reads": [compact(row) for row in rows],
        "gates": gates,
        "newton_limit_established": all(gates.values()),
        "interpretation": (
            "The exact Lorentz, fixed-J, sign, null, and composition controls pass, "
            "but the spline forces change sign and neither the exponent nor -F d^2 "
            "is stable.  This rejects the tested ansatz family; it does not refute "
            "a Newton limit for an as-yet unspecified canonical M5 mass state."
        ),
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n")
    plot(rows)
    return result


def plot(rows: list[dict]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for row in rows:
        label = f"N={row['config']['n']} {row['config']['kind']}"
        d = np.asarray(row["config"]["separations"])
        composition = row["compositions"]["sum"]
        potential = np.asarray(composition["U_boosted_clock_interaction"])
        plateau = np.asarray(composition["force_fit"]["minus_force_d2_plateau"])
        axes[0].plot(d, potential, "o-", label=label)
        axes[1].plot(d[1:-1], plateau, "o-", label=label)
    axes[0].axhline(0.0, color="0.7", linewidth=0.8)
    axes[1].axhline(0.0, color="0.7", linewidth=0.8)
    axes[0].set(xlabel="separation d", ylabel="matched boosted-clock interaction U(d)")
    axes[1].set(xlabel="separation d", ylabel="inverse-square diagnostic -F(d) d^2")
    for axis in axes:
        axis.legend(frameon=False)
    fig.tight_layout()
    PLOT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(PLOT, dpi=180)
    plt.close(fig)


def main() -> int:
    result = run()
    print(json.dumps({"gates": result["gates"]}, indent=2))
    print(f"wrote {OUT}")
    print(f"wrote {PLOT}")
    return 0 if result["newton_limit_established"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
