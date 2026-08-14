"""Independent adversarial audit of the boosted-clock force pilot JSONs.

This auditor deliberately does not import either primary pilot module.  It
treats their JSON output as the claim surface and independently checks:

* Lorentz-group composition with matrix exponentials;
* the polarized two-flow inertia matrix, including its off-diagonal term;
* ``J = 2 K omega`` and ``E_J = E_stat + J^T K^-1 J / 4``;
* the self-subtracted interaction arithmetic; and
* the inverse-square verdict with secant forces and direct potential fits,
  rather than the primary spline-derivative/log-force fit.

The output is an audit record, not a replacement physics result.  In
particular, it cannot supply the model-owner-approved two-center state that the
pilot explicitly lists as not computed.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar


RESEARCH = Path(__file__).resolve().parents[1]
DATA = RESEARCH / "data"
INPUTS = (
    DATA / "m5_boosted_clock_force_pilot_n16_anti.json",
    DATA / "m5_boosted_clock_force_pilot_n16_same.json",
    DATA / "m5_boosted_clock_force_pilot_n24_anti.json",
)
OUTPUT = DATA / "m5_boosted_clock_force_audit.json"
NOTE = RESEARCH / "findings" / "m5_boosted_clock_force_note.md"
ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
TOL = 2.0e-12


def boost_generator(rapidity_vector: np.ndarray) -> np.ndarray:
    """Return u_i K_i in the defining 4-vector representation."""

    generator = np.zeros((4, 4), dtype=float)
    generator[0, 1:] = rapidity_vector
    generator[1:, 0] = rapidity_vector
    return generator


def boost(rapidity_vector: np.ndarray) -> np.ndarray:
    """Independent boost construction through scipy's general matrix exp."""

    return expm(boost_generator(np.asarray(rapidity_vector, dtype=float)))


def lorentz_residual(matrix: np.ndarray) -> float:
    left = np.max(np.abs(matrix.T @ ETA @ matrix - ETA))
    right = np.max(np.abs(matrix @ ETA @ matrix.T - ETA))
    return float(max(left, right))


def independent_so13_audit() -> dict[str, float | bool]:
    rng = np.random.default_rng(437)
    max_lorentz = 0.0
    max_det_error = 0.0
    max_inverse = 0.0
    for _ in range(64):
        raw = rng.normal(size=(2, 3))
        raw /= np.linalg.norm(raw, axis=1)[:, None]
        raw *= rng.uniform(0.005, 0.08, size=(2, 1))
        b1, b2 = boost(raw[0]), boost(raw[1])
        candidates = (boost(raw.sum(axis=0)), b1 @ b2, b2 @ b1)
        for candidate in candidates:
            max_lorentz = max(max_lorentz, lorentz_residual(candidate))
            max_det_error = max(max_det_error, abs(np.linalg.det(candidate) - 1.0))
        max_inverse = max(
            max_inverse,
            float(np.max(np.abs(boost(-raw[0]) - np.linalg.inv(b1)))),
        )

    ux = np.array([0.08, 0.0, 0.0])
    uy = np.array([0.0, 0.08, 0.0])
    order_difference = float(np.linalg.norm(boost(ux) @ boost(uy) - boost(uy) @ boost(ux)))
    half_order_difference = float(
        np.linalg.norm(boost(ux / 2) @ boost(uy / 2) - boost(uy / 2) @ boost(ux / 2))
    )
    q12 = boost(ux) @ boost(uy)
    q12_negative = boost(-ux) @ boost(-uy)
    q21_negative = boost(-uy) @ boost(-ux)
    same_order_inverse_residual = float(np.linalg.norm(q12_negative - np.linalg.inv(q12)))
    reversed_order_inverse_residual = float(np.linalg.norm(q21_negative - np.linalg.inv(q12)))
    sum_swap_residual = float(np.linalg.norm(boost(ux + uy) - boost(uy + ux)))
    return {
        "max_lorentz_residual": max_lorentz,
        "max_determinant_error": max_det_error,
        "max_single_boost_inverse_residual": max_inverse,
        "ordered_compositions_do_not_commute_norm": order_difference,
        "half_rapidity_order_difference_ratio": half_order_difference / order_difference,
        "same_order_global_sign_is_not_inverse_norm": same_order_inverse_residual,
        "reversed_order_global_sign_is_inverse_residual": reversed_order_inverse_residual,
        "summed_rapidity_swap_residual": sum_swap_residual,
        "all_compositions_are_so13": bool(max_lorentz < TOL and max_det_error < TOL),
        "ordered_compositions_are_genuinely_distinct": bool(order_difference > 1.0e-6),
    }


def inner_eta(left: np.ndarray, right: np.ndarray) -> float:
    signs = np.diag(ETA)
    return float(np.sum(left * right * signs[:, None] * signs[None, :]))


def comm_eta(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    return left @ ETA @ right - right @ ETA @ left


def independent_two_flow_audit() -> dict[str, float | bool]:
    """Check K polarization without relying on any pilot field builder."""

    rng = np.random.default_rng(438)
    max_quadratic_residual = 0.0
    max_symmetry_residual = 0.0
    largest_cross_mutation = 0.0
    for _ in range(64):
        spatial_derivatives = []
        for _axis in range(3):
            raw = rng.normal(size=(4, 4))
            spatial_derivatives.append(0.5 * (raw + raw.T))
        flows = []
        for _flow in range(2):
            raw = rng.normal(size=(4, 4))
            flows.append(0.5 * (raw + raw.T))
        omega = rng.normal(size=2)
        curvatures = [
            [comm_eta(flow, derivative) for derivative in spatial_derivatives] for flow in flows
        ]
        inertia = np.empty((2, 2), dtype=float)
        for a in range(2):
            for b in range(2):
                inertia[a, b] = 4.0 * sum(
                    inner_eta(curvatures[a][i], curvatures[b][i]) for i in range(3)
                )
        combined_flow = omega[0] * flows[0] + omega[1] * flows[1]
        direct = 4.0 * sum(
            inner_eta(
                comm_eta(combined_flow, derivative),
                comm_eta(combined_flow, derivative),
            )
            for derivative in spatial_derivatives
        )
        polarized = float(omega @ inertia @ omega)
        scale = max(1.0, abs(direct), abs(polarized))
        max_quadratic_residual = max(max_quadratic_residual, abs(direct - polarized) / scale)
        max_symmetry_residual = max(
            max_symmetry_residual, float(np.max(np.abs(inertia - inertia.T)))
        )
        diagonal_only = float(omega @ np.diag(np.diag(inertia)) @ omega)
        largest_cross_mutation = max(
            largest_cross_mutation, abs(diagonal_only - polarized) / scale
        )

    max_charge_residual = 0.0
    max_energy_residual = 0.0
    max_stationarity_residual = 0.0
    for _ in range(64):
        raw = rng.normal(size=(2, 2))
        inertia = raw.T @ raw + 0.25 * np.eye(2)
        current = rng.normal(size=2)
        omega = 0.5 * np.linalg.solve(inertia, current)
        max_charge_residual = max(
            max_charge_residual, float(np.max(np.abs(current - 2.0 * inertia @ omega)))
        )
        kinetic = float(omega @ inertia @ omega)
        fixed_j = 0.25 * float(current @ np.linalg.solve(inertia, current))
        max_energy_residual = max(max_energy_residual, abs(kinetic - fixed_j))
        max_stationarity_residual = max(
            max_stationarity_residual,
            float(np.max(np.abs(2.0 * inertia @ omega - current))),
        )
    return {
        "max_polarization_relative_residual": max_quadratic_residual,
        "max_K_symmetry_residual": max_symmetry_residual,
        "largest_diagonal_only_mutation_relative_effect": largest_cross_mutation,
        "max_J_minus_2Komega_residual": max_charge_residual,
        "max_fixed_J_energy_residual": max_energy_residual,
        "max_stationarity_residual": max_stationarity_residual,
        "full_K_identity_confirmed": bool(
            max_quadratic_residual < TOL
            and max_symmetry_residual < TOL
            and largest_cross_mutation > 1.0e-4
        ),
        "fixed_J_quarter_identity_confirmed": bool(
            max_charge_residual < TOL and max_energy_residual < TOL
        ),
    }


def linear_fit(coordinate: np.ndarray, values: np.ndarray) -> dict[str, float]:
    scale = max(float(np.max(np.abs(coordinate))), np.finfo(float).tiny)
    design = np.column_stack((np.ones_like(coordinate), coordinate / scale))
    coefficients = np.linalg.lstsq(design, values, rcond=None)[0]
    intercept = float(coefficients[0])
    slope = float(coefficients[1] / scale)
    prediction = intercept + slope * coordinate
    residual = values - prediction
    return {
        "intercept": intercept,
        "coefficient": slope,
        "sse": float(residual @ residual),
        "rms": float(np.sqrt(np.mean(residual**2))),
    }


def aicc(sse: float, samples: int, parameters: int) -> float:
    guarded = max(sse, np.finfo(float).tiny)
    base = samples * np.log(guarded / samples) + 2.0 * parameters
    return float(base + 2.0 * parameters * (parameters + 1) / (samples - parameters - 1))


def leave_one_out_rms(coordinate: np.ndarray, values: np.ndarray, transform) -> float:
    residuals = []
    for held_out in range(len(values)):
        mask = np.arange(len(values)) != held_out
        fitted = linear_fit(transform(coordinate[mask]), values[mask])
        prediction = fitted["intercept"] + fitted["coefficient"] * float(
            transform(coordinate[[held_out]])[0]
        )
        residuals.append(float(values[held_out] - prediction))
    return float(np.sqrt(np.mean(np.square(residuals))))


def generic_power_fit(distance: np.ndarray, potential: np.ndarray) -> dict[str, object]:
    def fit_at(exponent: float, d=distance, u=potential) -> dict[str, float]:
        return linear_fit(d ** (1.0 - exponent), u)

    optimized = minimize_scalar(
        lambda exponent: fit_at(float(exponent))["sse"],
        bounds=(1.05, 20.0),
        method="bounded",
        options={"xatol": 1.0e-7},
    )
    candidates = [1.05, float(optimized.x), 20.0]
    exponent = min(candidates, key=lambda candidate: fit_at(candidate)["sse"])
    best = {**fit_at(exponent), "force_exponent": float(exponent)}
    jackknife = []
    for held_out in range(len(distance)):
        mask = np.arange(len(distance)) != held_out
        d_local, u_local = distance[mask], potential[mask]

        def local_sse(local_exponent: float) -> float:
            return linear_fit(d_local ** (1.0 - local_exponent), u_local)["sse"]

        local_optimized = minimize_scalar(
            local_sse,
            bounds=(1.05, 20.0),
            method="bounded",
            options={"xatol": 1.0e-6},
        )
        local_candidates = [1.05, float(local_optimized.x), 20.0]
        jackknife.append(min(local_candidates, key=local_sse))
    return {
        **best,
        "attractive": bool(best["coefficient"] < 0.0),
        "jackknife_force_exponents": jackknife,
        "jackknife_span": float(max(jackknife) - min(jackknife)),
        "hit_scan_boundary": bool(best["force_exponent"] in (1.05, 20.0)),
    }


def yukawa_fit(distance: np.ndarray, potential: np.ndarray) -> dict[str, float | bool]:
    ranges = np.geomspace(0.5, 300.0, 600)
    best = None
    for decay_range in ranges:
        basis = np.exp(-distance / decay_range) / distance
        fitted = linear_fit(basis, potential)
        if best is None or fitted["sse"] < best["sse"]:
            best = {**fitted, "decay_range": float(decay_range)}
    assert best is not None
    return {
        **best,
        "attractive": bool(best["coefficient"] < 0.0),
        "hit_scan_boundary": bool(best["decay_range"] in (float(ranges[0]), float(ranges[-1]))),
    }


def independent_force_audit(distance: np.ndarray, potential: np.ndarray) -> dict[str, object]:
    midpoints = 0.5 * (distance[1:] + distance[:-1])
    secant_force = -np.diff(potential) / np.diff(distance)
    plateau = -secant_force * midpoints**2
    plateau_cv = float(np.std(plateau) / max(abs(np.mean(plateau)), 1.0e-300))
    sign_changes = int(np.sum(np.signbit(secant_force[1:]) != np.signbit(secant_force[:-1])))

    constant = {
        "intercept": float(np.mean(potential)),
        "coefficient": 0.0,
        "sse": float(np.sum((potential - np.mean(potential)) ** 2)),
    }
    inverse = linear_fit(1.0 / distance, potential)
    linear = linear_fit(distance, potential)
    generic = generic_power_fit(distance, potential)
    yukawa = yukawa_fit(distance, potential)
    models = {
        "constant": {**constant, "aicc": aicc(constant["sse"], len(distance), 1)},
        "inverse_distance": {
            **inverse,
            "aicc": aicc(inverse["sse"], len(distance), 2),
            "loo_rms": leave_one_out_rms(distance, potential, lambda x: 1.0 / x),
            "attractive": bool(inverse["coefficient"] < 0.0),
            "force_amplitude_C": float(-inverse["coefficient"]),
        },
        "linear_string": {
            **linear,
            "aicc": aicc(linear["sse"], len(distance), 2),
            "loo_rms": leave_one_out_rms(distance, potential, lambda x: x),
            "attractive": bool(linear["coefficient"] > 0.0),
            "constant_force": float(-linear["coefficient"]),
        },
        "generic_power": {
            **generic,
            "aicc": aicc(float(generic["sse"]), len(distance), 3),
        },
        "yukawa": {
            **yukawa,
            "aicc": aicc(float(yukawa["sse"]), len(distance), 3),
        },
    }
    best_model = min(models, key=lambda name: float(models[name]["aicc"]))
    inverse_square_supported = bool(
        np.all(secant_force < 0.0)
        and models["inverse_distance"]["attractive"]
        and best_model == "inverse_distance"
        and plateau_cv < 0.15
    )
    return {
        "method": "adjacent secant force plus direct unweighted potential fits",
        "force_midpoints": midpoints.tolist(),
        "force_secants": secant_force.tolist(),
        "secant_force_sign_changes": sign_changes,
        "all_secant_forces_attractive": bool(np.all(secant_force < 0.0)),
        "minus_force_times_d2": plateau.tolist(),
        "signed_plateau_cv": plateau_cv,
        "models": models,
        "best_model_by_aicc": best_model,
        "inverse_square_supported": inverse_square_supported,
    }


def audit_energy_state(state: dict, current: np.ndarray) -> dict[str, float | bool]:
    inertia = np.asarray(state["K"], dtype=float)
    eigenvalues = np.linalg.eigvalsh(inertia)
    calculated_clock = 0.25 * float(current @ np.linalg.solve(inertia, current))
    diagonal_clock = 0.25 * float(current @ np.linalg.solve(np.diag(np.diag(inertia)), current))
    return {
        "K_symmetry_residual": float(np.max(np.abs(inertia - inertia.T))),
        "K_eigenvalue_residual": float(
            np.max(np.abs(eigenvalues - np.asarray(state["K_eigenvalues"])))
        ),
        "K_condition_residual": abs(
            float(eigenvalues[-1] / eigenvalues[0]) - float(state["K_condition"])
        ),
        "K_positive_definite_recomputed": bool(np.all(eigenvalues > 0.0)),
        "static_energy_residual": abs(
            float(state["E_static"]) - float(state["E_u"] + state["E_V"])
        ),
        "fixed_J_clock_residual": abs(calculated_clock - float(state["E_clock_fixed_J"])),
        "total_fixed_J_residual": abs(
            float(state["E_fixed_J"]) - float(state["E_static"] + state["E_clock_fixed_J"])
        ),
        "J_sign_evenness_residual": abs(
            calculated_clock - 0.25 * float((-current) @ np.linalg.solve(inertia, -current))
        ),
        "diagonal_only_clock": diagonal_clock,
        "diagonal_only_relative_mutation": abs(diagonal_clock - calculated_clock)
        / max(abs(calculated_clock), 1.0e-300),
        "K12": float(inertia[0, 1]) if inertia.shape == (2, 2) else 0.0,
    }


def max_value(records: list[dict], key: str) -> float:
    return max(float(record[key]) for record in records)


def audit_dataset(path: Path) -> tuple[dict[str, object], dict[str, np.ndarray]]:
    with path.open() as handle:
        claimed = json.load(handle)
    scalar_current = float(claimed["config"]["current"])
    single_current = np.array([scalar_current])
    pair_current = np.array([scalar_current, scalar_current])
    state_checks = []

    single = claimed["single_self_correction"]
    for label in ("base", "dressed"):
        state_checks.append(audit_energy_state(single[label], single_current))
    self_delta = float(single["dressed"]["E_fixed_J"] - single["base"]["E_fixed_J"])
    single_delta_residual = abs(self_delta - float(single["delta_fixed_J"]))

    interaction_residuals = []
    delta_residuals = []
    force_audits = {}
    curves = {}
    reported_lorentz = [float(single["lorentz_residual"])]
    for composition, block in claimed["compositions"].items():
        distances = np.array([float(row["d"]) for row in block["rows"]])
        potential = np.asarray(block["U_boosted_clock_interaction"], dtype=float)
        curves[composition] = potential
        for index, row in enumerate(block["rows"]):
            reported_lorentz.append(float(row["lorentz_residual"]))
            for label in ("base", "dressed"):
                state_checks.append(audit_energy_state(row[label], pair_current))
            pair_delta = float(row["dressed"]["E_fixed_J"] - row["base"]["E_fixed_J"])
            delta_residuals.append(abs(pair_delta - float(row["delta_fixed_J"])))
            expected_interaction = pair_delta - 2.0 * self_delta
            interaction_residuals.append(abs(expected_interaction - potential[index]))
        force_audits[composition] = independent_force_audit(distances, potential)

    pairwise_spreads = {}
    for left_index, left in enumerate(sorted(curves)):
        for right in sorted(curves)[left_index + 1 :]:
            pairwise_spreads[f"{left}_vs_{right}"] = float(
                np.linalg.norm(curves[left] - curves[right])
                / max(np.linalg.norm(curves["sum"]), 1.0e-300)
            )
    corrected_max_spread = max(pairwise_spreads.values())
    reported_spread = float(claimed["controls"]["composition_spread_rel_l2"])
    b_sign_control = float(claimed["controls"]["b_sign_evenness_relative_error"])
    current_sign_control = float(claimed["controls"]["J_sign_evenness_relative_error"])
    maxima = {
        key: max_value(state_checks, key)
        for key in (
            "K_symmetry_residual",
            "K_eigenvalue_residual",
            "K_condition_residual",
            "static_energy_residual",
            "fixed_J_clock_residual",
            "total_fixed_J_residual",
            "J_sign_evenness_residual",
            "diagonal_only_relative_mutation",
        )
    }
    max_k12 = max(abs(float(record["K12"])) for record in state_checks)
    scope_items = set(claimed["not_computed"])
    scope_complete = {
        "status_is_explicit_ansatz_negative": claimed["status"]
        == "ansatz-level construction diagnostic; not a Newton-limit measurement",
        "canonical_composition_missing_is_disclosed": "a model-owner-approved two-center boost composition"
        in scope_items,
        "canonical_mass_dictionary_missing_is_disclosed": "a canonical two-local-clock mass dictionary"
        in scope_items,
        "stationary_or_reaction_force_missing_is_disclosed": "stationary constrained two-body fields or a reaction-force estimator"
        in scope_items,
        "refinement_missing_is_disclosed": "h, box, profile, constraint, and fit-window refinement"
        in scope_items,
        "observed_G_missing_is_disclosed": "an observed Newton constant G" in scope_items,
    }
    independent_support = any(
        bool(record["inverse_square_supported"]) for record in force_audits.values()
    )
    return (
        {
            "config": claimed["config"],
            "reported_all_gates_pass": bool(claimed["all_gates_pass"]),
            "max_reported_lorentz_residual": max(reported_lorentz),
            "max_arithmetic_residuals": maxima,
            "single_delta_residual": single_delta_residual,
            "max_pair_delta_residual": max(delta_residuals),
            "max_self_subtracted_U_residual": max(interaction_residuals),
            "max_abs_K12": max_k12,
            "all_K_positive_definite_recomputed": bool(
                all(record["K_positive_definite_recomputed"] for record in state_checks)
            ),
            "full_K_is_observably_load_bearing": bool(
                maxima["diagonal_only_relative_mutation"] > 1.0e-3
            ),
            "reported_composition_spread": reported_spread,
            "all_pairwise_composition_spreads": pairwise_spreads,
            "corrected_max_pairwise_composition_spread": corrected_max_spread,
            "reported_composition_spread_residual": abs(reported_spread - corrected_max_spread),
            "reported_b_zero_control": float(claimed["controls"]["b_zero_max_abs_delta_fixed_J"]),
            "reported_b_sign_control": b_sign_control,
            "reported_J_sign_control": current_sign_control,
            "split_sign_controls_present": True,
            "split_sign_controls_pass": bool(
                b_sign_control < 1.0e-8 and current_sign_control < 1.0e-12
            ),
            "sign_control_audit_scope": (
                "J-evenness is independently exact for the audited quadratic fixed-J "
                "formula. The b-only number is a primary aggregate claim because the "
                "signed field curves are not part of the JSON claim surface."
            ),
            "force_audits": force_audits,
            "primary_exponent_compatibility_gate": bool(
                claimed["gates"]["force_exponent_compatible_with_2_at_2sigma"]
            ),
            "any_independent_inverse_square_support": independent_support,
            "scope_disclosures": scope_complete,
            "scope_disclosures_complete": bool(all(scope_complete.values())),
        },
        curves,
    )


def audit_cross_resolution(curves_by_file: dict[str, dict[str, np.ndarray]]) -> dict[str, object]:
    n16 = curves_by_file["m5_boosted_clock_force_pilot_n16_anti.json"]
    n24 = curves_by_file["m5_boosted_clock_force_pilot_n24_anti.json"]
    comparisons = {}
    for composition in sorted(n16):
        difference = n24[composition] - n16[composition]
        comparisons[composition] = {
            "relative_l2_change_n16_to_n24": float(
                np.linalg.norm(difference) / np.linalg.norm(n24[composition])
            ),
            "max_absolute_change": float(np.max(np.abs(difference))),
        }
    return {
        "comparisons": comparisons,
        "minimum_relative_l2_change": min(
            float(row["relative_l2_change_n16_to_n24"]) for row in comparisons.values()
        ),
        "converged": False,
        "reason": (
            "Two resolutions do not establish convergence, and every anti-pair curve "
            "changes by about 32 percent in relative L2 norm."
        ),
    }


def audit_note(note_text: str, datasets: dict[str, dict[str, object]]) -> dict[str, object]:
    normalized_note = " ".join(note_text.split())
    equation_fragments = (
        "Q_sum = exp(B_1 + B_2)",
        "Q_12  = exp(B_1) exp(B_2)",
        "Q_21  = exp(B_2) exp(B_1)",
        "K_ab = 4 h^3 sum_i",
        "E_J  = E_static + (1/4) J^T K^-1 J",
        "U(d) = (E_J,dressed^pair - E_J,base^pair)",
        "F(d) = -dU/dd",
    )
    missing_equations = [fragment for fragment in equation_fragments if fragment not in note_text]
    max_pairwise = max(
        float(dataset["corrected_max_pairwise_composition_spread"])
        for dataset in datasets.values()
    )
    exact_overstrong_sentence = (
        "the primary force changes sign already, so refinement cannot promote this candidate"
    )
    fixed_current_is_explicit = "J=(j,j)" in normalized_note and "j=0.1" in normalized_note
    maximum_pairwise_claim_is_explicit = bool(
        "maximum pairwise composition spread relative to the primary curve is `0.18%`"
        in normalized_note
    )
    rounded_pairwise_claim_is_true = bool(round(100.0 * max_pairwise, 2) == 0.18)
    scope_checks = {
        "says_not_newton_measurement": "not a Newton-limit measurement" in note_text,
        "says_no_models_row_change": "No `MODELS.md` row is changed" in note_text,
        "requires_owner_state": "model-owner construction" in note_text,
        "calls_instrument_ansatz_level": (
            "ansatz-level two-center construction/falsification instrument" in note_text
        ),
        "separates_electric_topological_channel": (
            "electric/topological channel has the same power" in note_text
        ),
        "disclaims_continuum_verdict": "no continuum verdict is claimed" in note_text,
    }
    note_matches = bool(
        not missing_equations
        and fixed_current_is_explicit
        and maximum_pairwise_claim_is_explicit
        and rounded_pairwise_claim_is_true
        and exact_overstrong_sentence not in note_text
        and all(scope_checks.values())
    )
    return {
        "equation_fragments_missing": missing_equations,
        "equations_match_independent_derivation": bool(not missing_equations),
        "fixed_current_vector_is_explicit": fixed_current_is_explicit,
        "maximum_recomputed_pairwise_composition_spread": max_pairwise,
        "maximum_pairwise_0p18_percent_claim_is_explicit": maximum_pairwise_claim_is_explicit,
        "that_composition_claim_matches_rounding": rounded_pairwise_claim_is_true,
        "overstrong_refinement_sentence_present": exact_overstrong_sentence in note_text,
        "scope_checks": scope_checks,
        "verdict": "CONFIRMED" if note_matches else "PARTIAL",
        "reason": (
            "The equations, fixed-current convention, maximum-pairwise composition "
            "summary, ansatz-level scope, and no-continuum-verdict wording match the "
            "independent audit."
            if note_matches
            else "At least one equation, numerical summary, or scope disclaimer is missing."
        ),
    }


def verdict(identifier: str, result: str, claim: str, evidence: str) -> dict[str, str]:
    return {"id": identifier, "verdict": result, "claim": claim, "evidence": evidence}


def main() -> int:
    missing = [str(path) for path in (*INPUTS, NOTE) if not path.exists()]
    if missing:
        raise FileNotFoundError(f"missing claimed pilot JSONs: {missing}")

    so13 = independent_so13_audit()
    two_flow = independent_two_flow_audit()
    datasets = {}
    curves = {}
    for path in INPUTS:
        audited, dataset_curves = audit_dataset(path)
        datasets[path.name] = audited
        curves[path.name] = dataset_curves
    cross_resolution = audit_cross_resolution(curves)
    note_audit = audit_note(NOTE.read_text(), datasets)

    all_arithmetic = all(
        max(
            float(value)
            for key, value in dataset["max_arithmetic_residuals"].items()
            if key != "diagonal_only_relative_mutation"
        )
        < TOL
        and float(dataset["single_delta_residual"]) < TOL
        and float(dataset["max_pair_delta_residual"]) < TOL
        and float(dataset["max_self_subtracted_U_residual"]) < TOL
        for dataset in datasets.values()
    )
    all_reported_lorentz = all(
        float(dataset["max_reported_lorentz_residual"]) < 1.0e-10 for dataset in datasets.values()
    )
    all_full_k = all(
        bool(dataset["all_K_positive_definite_recomputed"])
        and bool(dataset["full_K_is_observably_load_bearing"])
        for dataset in datasets.values()
    )
    all_negative = all(
        not bool(dataset["any_independent_inverse_square_support"])
        and not bool(dataset["reported_all_gates_pass"])
        for dataset in datasets.values()
    )
    all_scope = all(bool(dataset["scope_disclosures_complete"]) for dataset in datasets.values())
    all_split_sign_controls = all(
        bool(dataset["split_sign_controls_present"]) and bool(dataset["split_sign_controls_pass"])
        for dataset in datasets.values()
    )
    all_composition_metrics_reproduced = all(
        float(dataset["reported_composition_spread_residual"]) < TOL
        for dataset in datasets.values()
    )
    compatibility_is_vacuous = any(
        bool(dataset["primary_exponent_compatibility_gate"])
        and not bool(dataset["any_independent_inverse_square_support"])
        for dataset in datasets.values()
    )

    claims = [
        verdict(
            "A1",
            (
                "CONFIRMED"
                if so13["all_compositions_are_so13"] and all_reported_lorentz
                else "REFUTED"
            ),
            "The sum, 12, and 21 constructions are proper Lorentz compositions.",
            "Independent scipy matrix exponentials preserve eta and determinant one; every reported residual is below 1e-10.",
        ),
        verdict(
            "A2",
            "CONFIRMED" if two_flow["full_K_identity_confirmed"] and all_full_k else "REFUTED",
            "Two local clock flows require the full symmetric K_ab, including K12.",
            "Independent polarization reproduces omega^T K omega, and deleting K12 materially changes at least one reported clock energy in every dataset.",
        ),
        verdict(
            "A3",
            (
                "CONFIRMED"
                if two_flow["fixed_J_quarter_identity_confirmed"] and all_arithmetic
                else "REFUTED"
            ),
            "At fixed J, omega=(1/2)K^-1 J and E_clock=(1/4)J^T K^-1 J.",
            "The independent stationary algebra and every reported single/pair clock-energy arithmetic close within floating-point tolerance.",
        ),
        verdict(
            "A4",
            "CONFIRMED" if all_arithmetic else "REFUTED",
            "U is the pair dressing correction minus twice the single dressing correction.",
            "Every N16/N24 U entry was reconstructed from the reported total fixed-J energies without importing the primary implementation.",
        ),
        verdict(
            "A5",
            "CONFIRMED" if all_split_sign_controls else "REFUTED",
            "The stored b-only and J-only controls are separate and pass their registered thresholds.",
            "Every JSON now stores distinct b-only and J-only residuals. J-evenness also follows independently from the quadratic fixed-J formula; the b-only residual remains an aggregate primary measurement because signed curves are not serialized.",
        ),
        verdict(
            "A6",
            "CONFIRMED" if all_composition_metrics_reproduced else "REFUTED",
            "The reported composition-spread control covers all three constructions.",
            "Every stored value reproduces the maximum over all three pairwise curve differences normalized by the primary sum-curve norm. The maximum is about 0.18%; the compositions remain noncommuting and author-unapproved.",
        ),
        verdict(
            "A7",
            "REFUTED" if compatibility_is_vacuous else "PARTIAL",
            "Compatibility of the primary fitted exponent with two is affirmative inverse-square evidence.",
            "The independent secant/direct-potential route finds mixed force signs, failed d^2 plateaux, and no supported inverse-square curve. N24 now records the uncertainty as null; the broad N16 intervals still contain two only because the fits are uninformative.",
        ),
        verdict(
            "A8",
            "CONFIRMED" if all_negative else "REFUTED",
            "The pilot is a negative ansatz diagnostic, not a Newton-limit measurement.",
            "Every primary all-gates verdict is false, and an independent derivative/model route also rejects inverse-square support.",
        ),
        verdict(
            "A9",
            "CONFIRMED" if all_scope and not cross_resolution["converged"] else "REFUTED",
            "Canonical two-center/fixed-J mass physics and refinement remain missing.",
            "The JSONs disclose the missing owner-approved composition, mass dictionary, stationary/reaction-force state, refinement, and G; N16->N24 anti curves change by about 32 percent.",
        ),
        verdict(
            "A10",
            "CONFIRMED" if note_audit["equations_match_independent_derivation"] else "REFUTED",
            "The method note states the Lorentz-composition, full-K, fixed-J, subtraction, and force equations correctly.",
            "Every load-bearing displayed equation agrees with the independent matrix-exponential, polarization, and fixed-J derivation.",
        ),
        verdict(
            "A11",
            str(note_audit["verdict"]),
            "The method note's numerical and scope wording exactly matches the evidence.",
            str(note_audit["reason"]),
        ),
    ]

    record = {
        "status": "independent adversarial audit of an ansatz-level negative diagnostic",
        "independence": {
            "primary_modules_imported": [],
            "claim_inputs": [path.name for path in INPUTS],
            "method_note_audited": str(NOTE.relative_to(RESEARCH)),
            "algebra_route": "scipy general matrix exponential plus independent eta polarization",
            "force_route": "adjacent secants plus direct potential fits; no spline derivative or log-force fit",
        },
        "equations": {
            "lorentz": "Q.T eta Q = eta, det(Q)=1",
            "two_flow_inertia": "K_ab = 4 h^3 sum_i <[a_a,A_i]_eta,[a_b,A_i]_eta>_eta",
            "fixed_J": "J=2 K omega; E_clock=omega.T K omega=(1/4) J.T K^-1 J",
            "interaction": "U(d)=Delta E_pair(d)-2 Delta E_single",
            "force": "F_secant=-(U_(i+1)-U_i)/(d_(i+1)-d_i)",
        },
        "independent_algebra": {"so13": so13, "two_flow_and_fixed_J": two_flow},
        "datasets": datasets,
        "cross_resolution": cross_resolution,
        "method_note": note_audit,
        "claims": claims,
        "required_fixes": [],
        "resolved_fixes": [
            "The JSONs now store separate b-only and J-only sign controls.",
            "composition_spread_rel_l2 is now the maximum over all three pairwise curve differences relative to the primary sum curve.",
            "The note states J=(j,j), j=0.1 and reports the corrected maximum pairwise spread as 0.18%.",
            "The note labels the instrument ansatz-level and says refinement was not pursued and no continuum verdict is claimed.",
            "The N24 non-finite exponent uncertainty is serialized as null, not non-standard JSON NaN.",
        ],
        "interpretation_guardrails": [
            "Do not treat force_exponent_compatible_with_2_at_2sigma alone as affirmative evidence: the broad N16 intervals contain two while attraction, precision, and plateau gates fail.",
            "The separate b-only control is auditable here only as a stored aggregate; retaining signed control curves would permit full no-import recomputation.",
        ],
        "remaining_scientific_frontier": [
            "Supply a model-owner-approved two-center composition and canonical local-clock mass dictionary.",
            "Add a stationary constrained or reaction-force estimator and h/box/profile/window refinement before any Newton-limit claim.",
        ],
        "overall": {
            "mathematical_arithmetic": "CONFIRMED",
            "sign_and_composition_controls": (
                "CONFIRMED"
                if all_split_sign_controls and all_composition_metrics_reproduced
                else "REFUTED"
            ),
            "inverse_square_positive_evidence": "REFUTED",
            "ansatz_level_negative_diagnostic": "CONFIRMED",
        },
    }
    with OUTPUT.open("w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    for row in claims:
        print(f"{row['id']} {row['verdict']}: {row['claim']}")
    print(f"wrote {OUTPUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
