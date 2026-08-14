"""Independent adversarial audit of the constrained string-tension pilot.

This file deliberately imports none of ``m5_string_tension_instrument``,
``m5_string_tension_pilot``, ``m5_string_tension_analyze``, or the older M5
instrument.  It reconstructs the T2/symmetric-stencil functional, its gradient,
the tube penalty, the five-point reaction, and the Cornell regression directly.

The audit writes ``../data/m5_string_tension_audit.json`` only after every
declared pilot input is a complete five-separation record.  An interrupted
producer therefore cannot leave a final-looking partial audit artifact.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
OUTPUT = DATA / "m5_string_tension_audit.json"

W2 = 0.000724023879
DELTA = 0.3
SEPARATIONS = np.asarray((12.0, 15.0, 18.0, 21.0, 24.0))
REQUIRED = {
    "h_n16": "m5_string_tension_pilot_n16_tube_k1.json",
    "h_n24": "m5_string_tension_pilot_n24_tube_k1.json",
    "h_n32": "m5_string_tension_pilot_n32_tube_k1.json",
    "kappa_0p3": "m5_string_tension_pilot_n16_tube_k0p3.json",
    "kappa_3": "m5_string_tension_pilot_n16_tube_k3.json",
    "support_3p5": "m5_string_tension_pilot_n16_tube_k1_pin3p5.json",
    "box_60": "m5_string_tension_pilot_n20_tube_k1_box60.json",
    "cores": "m5_string_tension_pilot_n16_cores_k1.json",
}
EXPECTED_CONFIG = {
    "h_n16": {"n": 16, "L": 48.0, "kappa": 1.0, "pin_radius": 4.5, "mode": "tube"},
    "h_n24": {"n": 24, "L": 48.0, "kappa": 1.0, "pin_radius": 4.5, "mode": "tube"},
    "h_n32": {"n": 32, "L": 48.0, "kappa": 1.0, "pin_radius": 4.5, "mode": "tube"},
    "kappa_0p3": {
        "n": 16,
        "L": 48.0,
        "kappa": 0.3,
        "pin_radius": 4.5,
        "mode": "tube",
    },
    "kappa_3": {"n": 16, "L": 48.0, "kappa": 3.0, "pin_radius": 4.5, "mode": "tube"},
    "support_3p5": {
        "n": 16,
        "L": 48.0,
        "kappa": 1.0,
        "pin_radius": 3.5,
        "mode": "tube",
    },
    "box_60": {"n": 20, "L": 60.0, "kappa": 1.0, "pin_radius": 4.5, "mode": "tube"},
    "cores": {"n": 16, "L": 48.0, "kappa": 1.0, "pin_radius": 4.5, "mode": "cores"},
}


def coordinates(n: int, spacing: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cell-centred Cartesian coordinates, independently reconstructed."""
    points = (np.arange(n, dtype=float) - (n - 1) / 2.0) * spacing
    return np.meshgrid(points, points, points, indexing="ij")


def derivative(values: np.ndarray, axis: int, spacing: float, branch: str) -> np.ndarray:
    """Forward/backward lattice derivative using an axis-first representation."""
    source = np.moveaxis(values, axis, 0)
    result = np.zeros_like(source)
    if branch == "forward":
        result[:-1] = (source[1:] - source[:-1]) / spacing
    elif branch == "backward":
        result[1:] = (source[1:] - source[:-1]) / spacing
    else:
        raise ValueError(branch)
    return np.moveaxis(result, 0, axis)


def derivative_adjoint(values: np.ndarray, axis: int, spacing: float, branch: str) -> np.ndarray:
    """Euclidean adjoint of :func:`derivative`."""
    source = np.moveaxis(values, axis, 0)
    result = np.zeros_like(source)
    if branch == "forward":
        result[:-1] -= source[:-1] / spacing
        result[1:] += source[:-1] / spacing
    elif branch == "backward":
        result[:-1] -= source[1:] / spacing
        result[1:] += source[1:] / spacing
    else:
        raise ValueError(branch)
    return np.moveaxis(result, 0, axis)


def physical_energy(field: np.ndarray, spacing: float, w2: float = W2) -> float:
    """T2 energy with the symmetric forward/backward energy stencil."""
    curvature = 0.0
    for branch in ("forward", "backward"):
        spatial = [derivative(field, axis, spacing, branch) for axis in range(3)]
        for first in range(3):
            for second in range(first + 1, 3):
                commutator = spatial[first] @ spatial[second] - spatial[second] @ spatial[first]
                curvature += 2.0 * float(np.sum(commutator * commutator))
    eigenvalues = np.linalg.eigvalsh(field)
    vacuum = np.asarray((0.0, DELTA, 1.0))
    potential = w2 * float(np.sum((eigenvalues - vacuum) ** 2))
    return spacing**3 * (curvature + potential)


def physical_gradient(field: np.ndarray, spacing: float, w2: float = W2) -> np.ndarray:
    """Exact ambient-matrix gradient of :func:`physical_energy`."""
    gradient = np.zeros_like(field)
    for branch in ("forward", "backward"):
        spatial = [derivative(field, axis, spacing, branch) for axis in range(3)]
        spatial_gradient = [np.zeros_like(field) for _ in range(3)]
        for first in range(3):
            for second in range(first + 1, 3):
                commutator = spatial[first] @ spatial[second] - spatial[second] @ spatial[first]
                spatial_gradient[first] += 4.0 * (
                    commutator @ spatial[second] - spatial[second] @ commutator
                )
                spatial_gradient[second] += 4.0 * (
                    spatial[first] @ commutator - commutator @ spatial[first]
                )
        for axis in range(3):
            gradient += derivative_adjoint(spatial_gradient[axis], axis, spacing, branch)

    eigenvalues, eigenvectors = np.linalg.eigh(field)
    vacuum = np.asarray((0.0, DELTA, 1.0))
    spectral_weights = 2.0 * w2 * (eigenvalues - vacuum)
    potential_gradient = np.einsum(
        "...k,...ik,...jk->...ij", spectral_weights, eigenvectors, eigenvectors
    )
    return spacing**3 * (gradient + potential_gradient)


def tube_weight(
    n: int,
    spacing: float,
    separation: float,
    pin_radius: float,
    end_softness: float,
) -> np.ndarray:
    """The disclosed moving tube support, reconstructed without imports."""
    x_coord, y_coord, z_coord = coordinates(n, spacing)
    between = 0.5 * (
        np.tanh((z_coord + 0.5 * separation) / end_softness)
        - np.tanh((z_coord - 0.5 * separation) / end_softness)
    )
    return np.exp(-(x_coord**2 + y_coord**2) / pin_radius**2) * between


def tube_weight_derivative(
    n: int,
    spacing: float,
    separation: float,
    pin_radius: float,
    end_softness: float,
) -> np.ndarray:
    """Analytic partial derivative of the tube support with respect to separation."""
    x_coord, y_coord, z_coord = coordinates(n, spacing)
    upper = 1.0 / np.cosh((z_coord + 0.5 * separation) / end_softness) ** 2
    lower = 1.0 / np.cosh((z_coord - 0.5 * separation) / end_softness) ** 2
    radial = np.exp(-(x_coord**2 + y_coord**2) / pin_radius**2)
    return radial * (upper + lower) / (4.0 * end_softness)


def isotropic_target(n: int) -> np.ndarray:
    value = (1.0 + DELTA) / 3.0
    return np.broadcast_to(value * np.eye(3), (n, n, n, 3, 3)).copy()


def penalty_energy(
    field: np.ndarray,
    target: np.ndarray,
    weight: np.ndarray,
    spacing: float,
    kappa: float,
) -> float:
    difference = field - target
    norm_squared = np.sum(difference * difference, axis=(-2, -1))
    return 0.5 * kappa * spacing**3 * float(np.sum(weight * norm_squared))


def penalty_gradient(
    field: np.ndarray,
    target: np.ndarray,
    weight: np.ndarray,
    spacing: float,
    kappa: float,
) -> np.ndarray:
    return kappa * spacing**3 * weight[..., None, None] * (field - target)


def directional_check(
    energy, gradient, field: np.ndarray, direction: np.ndarray, step: float = 1e-6
) -> dict:
    plus = float(energy(field + step * direction))
    minus = float(energy(field - step * direction))
    finite_difference = (plus - minus) / (2.0 * step)
    analytic = float(np.sum(gradient(field) * direction))
    scale = max(abs(finite_difference), abs(analytic), 1e-14)
    return {
        "finite_difference": finite_difference,
        "analytic": analytic,
        "relative_error": abs(finite_difference - analytic) / scale,
    }


def gradient_audit() -> dict:
    rng = np.random.default_rng(20260814)
    n, spacing, kappa = 5, 0.8, 0.7
    vacuum = np.diag((0.04, 0.31, 0.96))
    noise = rng.normal(scale=0.025, size=(n, n, n, 3, 3))
    field = vacuum + 0.5 * (noise + np.swapaxes(noise, -1, -2))
    direction = rng.normal(size=field.shape)
    direction = 0.5 * (direction + np.swapaxes(direction, -1, -2))
    direction /= np.linalg.norm(direction)
    weight = tube_weight(n, spacing, 2.4, 1.7, 1.1)
    target = isotropic_target(n)

    physical = directional_check(
        lambda value: physical_energy(value, spacing),
        lambda value: physical_gradient(value, spacing),
        field,
        direction,
    )
    penalty = directional_check(
        lambda value: penalty_energy(value, target, weight, spacing, kappa),
        lambda value: penalty_gradient(value, target, weight, spacing, kappa),
        field,
        direction,
    )
    augmented = directional_check(
        lambda value: physical_energy(value, spacing)
        + penalty_energy(value, target, weight, spacing, kappa),
        lambda value: physical_gradient(value, spacing)
        + penalty_gradient(value, target, weight, spacing, kappa),
        field,
        direction,
    )
    wrong_physical = directional_check(
        lambda value: physical_energy(value, spacing),
        lambda value: 0.9 * physical_gradient(value, spacing),
        field,
        direction,
    )
    wrong_penalty = directional_check(
        lambda value: penalty_energy(value, target, weight, spacing, kappa),
        lambda value: penalty_gradient(value, target, weight, spacing, kappa) / spacing**3,
        field,
        direction,
    )
    return {
        "precision": "numpy float64",
        "grid": {"n": n, "h": spacing},
        "physical": physical,
        "penalty": penalty,
        "augmented": augmented,
        "mutations": {
            "physical_gradient_scaled_0p9": wrong_physical,
            "penalty_gradient_missing_h3": wrong_penalty,
            "both_mutations_rejected": (
                wrong_physical["relative_error"] > 1e-3 and wrong_penalty["relative_error"] > 1e-3
            ),
        },
        "all_correct_gradients_rel_lt_2e-7": max(
            physical["relative_error"],
            penalty["relative_error"],
            augmented["relative_error"],
        )
        < 2e-7,
    }


def reaction_audit() -> dict:
    rng = np.random.default_rng(914)
    n, spacing, separation = 7, 0.9, 4.5
    pin_radius, softness, kappa = 1.8, 1.2, 0.6
    random_field = rng.normal(size=(n, n, n, 3, 3))
    field = 0.5 * (random_field + np.swapaxes(random_field, -1, -2))
    target = isotropic_target(n)
    step = 0.25 * spacing

    def value(distance: float) -> float:
        weight = tube_weight(n, spacing, distance, pin_radius, softness)
        return penalty_energy(field, target, weight, spacing, kappa)

    five_point = (
        value(separation - 2.0 * step)
        - 8.0 * value(separation - step)
        + 8.0 * value(separation + step)
        - value(separation + 2.0 * step)
    ) / (12.0 * step)
    three_point = (value(separation + step) - value(separation - step)) / (2.0 * step)
    derivative_weight = tube_weight_derivative(n, spacing, separation, pin_radius, softness)
    difference = field - target
    analytic = (
        0.5
        * kappa
        * spacing**3
        * float(np.sum(derivative_weight * np.sum(difference * difference, axis=(-2, -1))))
    )
    scale = max(abs(analytic), 1e-14)
    five_error = abs(five_point - analytic) / scale
    three_error = abs(three_point - analytic) / scale
    sign_mutation_error = abs(-five_point - analytic) / scale
    return {
        "step": step,
        "analytic": analytic,
        "five_point": five_point,
        "three_point_alternative": three_point,
        "five_point_relative_error": five_error,
        "three_point_relative_error": three_error,
        "five_point_more_accurate_than_three_point": five_error < three_error,
        "five_point_rel_lt_1e-3": five_error < 1e-3,
        "sign_flip_mutation_relative_error": sign_mutation_error,
        "sign_flip_mutation_rejected": sign_mutation_error > 1.0,
    }


def rational_map_tensor_point(
    radius: float,
    azimuth: float,
    z_coord: float,
    separation: float,
    core_radius: float,
    tube_radius: float,
    softness: float,
) -> np.ndarray:
    """Pointwise reconstruction of the claimed smooth initial target."""
    top_angle = np.arctan2(radius, z_coord - 0.5 * separation)
    bottom_angle = np.arctan2(radius, z_coord + 0.5 * separation)
    magnitude = np.clip(np.tan(0.5 * top_angle) * np.tan(0.5 * bottom_angle), 0.0, 1e12)
    denominator = 1.0 + magnitude**2
    director = np.asarray(
        (
            2.0 * magnitude * np.cos(2.0 * azimuth) / denominator,
            -2.0 * magnitude * np.sin(2.0 * azimuth) / denominator,
            (1.0 - magnitude**2) / denominator,
        )
    )
    second = np.asarray((-np.sin(azimuth), np.cos(azimuth), 0.0))
    second -= np.dot(second, director) * director
    second /= max(float(np.linalg.norm(second)), 1e-300)
    anisotropic = np.outer(director, director) + DELTA * np.outer(second, second)

    top_distance = np.hypot(radius, z_coord - 0.5 * separation)
    bottom_distance = np.hypot(radius, z_coord + 0.5 * separation)
    core_weight = (1.0 - np.exp(-((top_distance / core_radius) ** 2))) * (
        1.0 - np.exp(-((bottom_distance / core_radius) ** 2))
    )
    between = 0.5 * (
        np.tanh((z_coord + 0.5 * separation) / softness)
        - np.tanh((z_coord - 0.5 * separation) / softness)
    )
    tube_factor = 1.0 - np.exp(-((radius / tube_radius) ** 2)) * between
    anisotropy_weight = np.clip(core_weight * tube_factor, 0.0, 1.0)
    isotropic = ((1.0 + DELTA) / 3.0) * np.eye(3)
    return anisotropy_weight * anisotropic + (1.0 - anisotropy_weight) * isotropic


def charge_two_boundary_grid(n: int, spacing: float) -> np.ndarray:
    """Independently reconstruct the disclosed d=0 outer texture."""
    x_coord, y_coord, z_coord = coordinates(n, spacing)
    radius = np.hypot(x_coord, y_coord)
    theta = np.arctan2(radius, z_coord)
    magnitude = np.clip(np.tan(0.5 * theta) ** 2, 0.0, 1e12)
    radius_safe = np.where(radius < 1e-12, 1e-12, radius)
    director = np.stack(
        (
            2.0 * magnitude * (x_coord**2 - y_coord**2) / radius_safe**2,
            -2.0 * magnitude * (2.0 * x_coord * y_coord) / radius_safe**2,
            1.0 - magnitude**2,
        ),
        axis=-1,
    )
    director /= (1.0 + magnitude**2)[..., None]
    second = np.stack(
        (-y_coord / radius_safe, x_coord / radius_safe, np.zeros_like(z_coord)), axis=-1
    )
    second[radius < 1e-12] = np.asarray((0.0, 1.0, 0.0))
    second -= np.einsum("...a,...a->...", second, director)[..., None] * director
    second /= np.maximum(np.linalg.norm(second, axis=-1)[..., None], 1e-300)
    return (
        director[..., :, None] * director[..., None, :]
        + DELTA * second[..., :, None] * second[..., None, :]
    )


def common_boundary_audit(records: dict[str, dict]) -> dict:
    """Check the d=0 boundary construction separately for every stored row."""
    comparisons = {}
    for label, record in records.items():
        n = int(record["cfg"]["n"])
        spacing = float(record["cfg"]["h"])
        reference = charge_two_boundary_grid(n, spacing)
        maximum_difference = 0.0
        for _row in record["rows"]:
            candidate = charge_two_boundary_grid(n, spacing)
            maximum_difference = max(
                maximum_difference, float(np.max(np.abs(candidate - reference)))
            )
        comparisons[label] = {
            "d_boundary": 0.0,
            "number_of_separation_rows": len(record["rows"]),
            "maximum_reconstructed_difference": maximum_difference,
            "frobenius_norm": float(np.linalg.norm(reference)),
        }
    return {
        "definition": (
            "The independently reconstructed outer texture fixes the rational-map "
            "separation to d_boundary=0 for every constrained-separation row."
        ),
        "comparisons": comparisons,
        "all_reconstructed_rows_exactly_common": all(
            row["maximum_reconstructed_difference"] == 0.0 for row in comparisons.values()
        ),
        "raw_boundary_fingerprint_stored_per_row": False,
        "qualification": (
            "The static construction is exactly common, but the pilot JSON has no raw "
            "boundary fingerprint. The moving penalty is also nonzero on fixed shell cells."
        ),
    }


def smoothness_audit() -> dict:
    records = []
    for spacing in (3.0, 2.0, 1.5, 0.75):
        softness = max(spacing, 1.75)
        for separation in (12.0, 18.0, 24.0):
            z_values = np.linspace(-0.5 * separation, 0.5 * separation, 1201)
            jumps = []
            for z_coord in z_values:
                first = rational_map_tensor_point(
                    1e-8, 0.0, z_coord, separation, 3.5, 3.0, softness
                )
                second = rational_map_tensor_point(
                    1e-8, np.pi / 4.0, z_coord, separation, 3.5, 3.0, softness
                )
                jumps.append(float(np.linalg.norm(first - second)))
            maximum_index = int(np.argmax(jumps))
            records.append(
                {
                    "h": spacing,
                    "end_softness": softness,
                    "d": separation,
                    "axis_azimuthal_jump_max": jumps[maximum_index],
                    "z_at_max": float(z_values[maximum_index]),
                    "axis_azimuthal_jump_at_center": jumps[len(jumps) // 2],
                }
            )
    finest_max = max(row["axis_azimuthal_jump_max"] for row in records if row["h"] == 0.75)
    return {
        "probe_radius": 1e-8,
        "azimuths": [0.0, float(np.pi / 4.0)],
        "records": records,
        "finest_max_jump": finest_max,
        "smooth_target_axis_limit_lt_1e-6": finest_max < 1e-6,
        "finding": (
            "The finite-tanh blend leaves a nonzero azimuth-dependent tensor limit "
            "on parts of the inter-core axis; the initial target is not a smooth "
            "continuum field."
        ),
    }


def pin_shell(n: int, spacing: float, depth: float = 1.6) -> np.ndarray:
    width = max(1, int(np.ceil(depth / spacing)))
    fixed = np.zeros((n, n, n), dtype=bool)
    for axis in range(3):
        lower = [slice(None)] * 3
        lower[axis] = slice(0, width)
        fixed[tuple(lower)] = True
        upper = [slice(None)] * 3
        upper[axis] = slice(n - width, n)
        fixed[tuple(upper)] = True
    return fixed


def qr_cornell_fit(separations: np.ndarray, energies: np.ndarray) -> dict:
    """Cornell fit through an explicit reduced QR solve, not ``lstsq``."""
    design = np.column_stack((np.ones_like(separations), 1.0 / separations, separations))
    orthogonal, triangular = np.linalg.qr(design, mode="reduced")
    coefficient = np.linalg.solve(triangular, orthogonal.T @ energies)
    residual = energies - design @ coefficient
    return {
        "C": float(coefficient[0]),
        "A": float(coefficient[1]),
        "sigma": float(coefficient[2]),
        "residual_rms": float(np.sqrt(np.mean(residual**2))),
        "predicted_derivative": (coefficient[2] - coefficient[1] / separations**2).tolist(),
        "design_condition_number": float(np.linalg.cond(design)),
    }


def linear_fit(x_values: np.ndarray, y_values: np.ndarray) -> dict:
    design = np.column_stack((np.ones_like(x_values), x_values))
    orthogonal, triangular = np.linalg.qr(design, mode="reduced")
    coefficient = np.linalg.solve(triangular, orthogonal.T @ y_values)
    residual = y_values - design @ coefficient
    return {
        "intercept": float(coefficient[0]),
        "slope": float(coefficient[1]),
        "residual_rms": float(np.sqrt(np.mean(residual**2))),
    }


def complete_record(record: dict) -> bool:
    expected = record.get("config", {}).get("separations", [])
    return bool(
        record.get("status")
        and record.get("fit_augmented")
        and record.get("fit_physical")
        and record.get("gates")
        and len(record.get("rows", [])) == len(expected) == len(SEPARATIONS)
        and np.array_equal(np.asarray(expected, dtype=float), SEPARATIONS)
    )


def expected_configuration(label: str, record: dict) -> bool:
    """Require each comparison row to differ only along its declared axis."""
    expected = EXPECTED_CONFIG[label]
    return bool(
        record["cfg"]["n"] == expected["n"]
        and np.isclose(record["cfg"]["L"], expected["L"])
        and np.isclose(record["config"]["kappa"], expected["kappa"])
        and np.isclose(record["config"]["pin_radius"], expected["pin_radius"])
        and record["config"].get("constraint_mode") == expected["mode"]
        and record["cfg"]["term"] == "T2"
        and record["cfg"]["stencil"] == "sym"
        and record["cfg"]["bc"] == "pinned"
        and np.isclose(record["cfg"]["w2"], W2)
        and np.isclose(record["cfg"]["delta"], DELTA)
        and np.isclose(record["config"]["f_tol"], 1e-4)
        and np.isclose(record["config"]["core_radius"], 3.5)
        and np.isclose(record["config"]["tube_radius"], 3.0)
        and np.isclose(record["config"]["initial_tube_radius"], 4.0)
    )


def load_records() -> tuple[dict[str, dict], list[str]]:
    records = {}
    incomplete = []
    for label, filename in REQUIRED.items():
        path = DATA / filename
        if not path.exists():
            incomplete.append(filename + " (missing)")
            continue
        record = json.loads(path.read_text())
        if not complete_record(record):
            incomplete.append(filename + " (incomplete)")
            continue
        records[label] = record
    return records, incomplete


def alternative_curve_checks(record: dict) -> dict:
    separations = np.asarray([row["d_constraint"] for row in record["rows"]])
    energy = np.asarray([row["energies"]["E_augmented"] for row in record["rows"]])
    reaction = np.asarray([row["reaction_dE_dd"] for row in record["rows"]])
    finite_difference = np.gradient(energy, separations, edge_order=2)
    finite_difference_error = float(
        np.linalg.norm(reaction - finite_difference)
        / max(np.linalg.norm(finite_difference), 1e-300)
    )
    energy_increments = np.diff(energy)
    reaction_integrals = 0.5 * (reaction[:-1] + reaction[1:]) * np.diff(separations)
    integral_error = float(
        np.linalg.norm(energy_increments - reaction_integrals)
        / max(np.linalg.norm(energy_increments), 1e-300)
    )
    leave_one_out = []
    for omitted in range(len(separations)):
        keep = np.arange(len(separations)) != omitted
        leave_one_out.append(qr_cornell_fit(separations[keep], energy[keep])["sigma"])
    baseline = qr_cornell_fit(separations, energy)
    loo_spread = (max(leave_one_out) - min(leave_one_out)) / max(abs(baseline["sigma"]), 1e-300)
    return {
        "finite_difference_derivative": finite_difference.tolist(),
        "reaction_vs_nonparametric_derivative_rel_l2": finite_difference_error,
        "energy_increments": energy_increments.tolist(),
        "trapezoid_reaction_integrals": reaction_integrals.tolist(),
        "reaction_integral_rel_l2": integral_error,
        "leave_one_out_cornell_sigmas": leave_one_out,
        "leave_one_out_sigma_span_relative_to_full": float(loo_spread),
    }


def fixed_boundary_penalty(record: dict) -> dict:
    """Exact d-dependent penalty paid on cells the solver cannot move."""
    n = int(record["cfg"]["n"])
    spacing = float(record["cfg"]["h"])
    kappa = float(record["config"]["kappa"])
    pin_radius = float(record["config"]["pin_radius"])
    softness = max(spacing, 0.5 * float(record["config"]["core_radius"]))
    fixed = pin_shell(n, spacing)
    spectrum_distance = float(np.sum((np.asarray((0.0, DELTA, 1.0)) - (1.0 + DELTA) / 3.0) ** 2))
    energies = []
    reactions = []
    for separation in SEPARATIONS:
        weight = tube_weight(n, spacing, separation, pin_radius, softness)
        derivative_weight = tube_weight_derivative(n, spacing, separation, pin_radius, softness)
        energies.append(
            0.5 * kappa * spacing**3 * spectrum_distance * float(np.sum(weight[fixed]))
        )
        reactions.append(
            0.5 * kappa * spacing**3 * spectrum_distance * float(np.sum(derivative_weight[fixed]))
        )
    fit = qr_cornell_fit(SEPARATIONS, np.asarray(energies))
    reported_sigma = float(record["fit_augmented"]["sigma"])
    return {
        "pin_shell_cells": int(np.sum(fixed)),
        "end_softness": softness,
        "energies": energies,
        "reactions": reactions,
        "sigma": fit["sigma"],
        "fraction_of_reported_sigma": abs(fit["sigma"]) / max(abs(reported_sigma), 1e-300),
    }


def neutral_stationary_counterexample() -> dict:
    """Exact commuting, topologically trivial state accepted by the pilot gates."""
    n, spacing, kappa, pin_radius, softness = 16, 3.0, 1.0, 4.5, 3.0
    vacuum = np.asarray((0.0, DELTA, 1.0))
    target_value = (1.0 + DELTA) / 3.0
    fixed = pin_shell(n, spacing)
    energies = []
    physical_energies = []
    reactions = []
    maximum_free_residual = 0.0
    for separation in SEPARATIONS:
        weight = tube_weight(n, spacing, separation, pin_radius, softness)
        denominator = 2.0 * W2 + kappa * weight
        diagonal = (2.0 * W2 * vacuum + kappa * weight[..., None] * target_value) / denominator[
            ..., None
        ]
        diagonal[fixed] = vacuum
        field = np.zeros((n, n, n, 3, 3))
        indices = np.arange(3)
        field[..., indices, indices] = diagonal
        target = isotropic_target(n)
        physical = physical_energy(field, spacing)
        constrained = penalty_energy(field, target, weight, spacing, kappa)
        derivative_weight = tube_weight_derivative(n, spacing, separation, pin_radius, softness)
        norm_squared = np.sum((field - target) ** 2, axis=(-2, -1))
        reaction = 0.5 * kappa * spacing**3 * float(np.sum(derivative_weight * norm_squared))
        total_gradient = physical_gradient(field, spacing) + penalty_gradient(
            field, target, weight, spacing, kappa
        )
        maximum_free_residual = max(
            maximum_free_residual, float(np.max(np.abs(total_gradient[~fixed])))
        )
        physical_energies.append(physical)
        energies.append(physical + constrained)
        reactions.append(reaction)

    fit = qr_cornell_fit(SEPARATIONS, np.asarray(energies))
    predicted = np.asarray(fit["predicted_derivative"])
    reaction_error = float(
        np.linalg.norm(np.asarray(reactions) - predicted) / max(np.linalg.norm(predicted), 1e-300)
    )
    gates = {
        "stationary_fmax_lt_1e-4": maximum_free_residual < 1e-4,
        "reaction_matches_curve_rel_l2_lt_0p15": reaction_error < 0.15,
        "positive_augmented_sigma": fit["sigma"] > 0.0,
    }
    return {
        "construction": (
            "Every field matrix is diagonal, so all spatial commutators vanish. "
            "Each free cell is the exact local minimum of T2 plus the tube penalty; "
            "the state has no charge-two boundary and no pair of cores."
        ),
        "number_of_constructed_core_centers": 0,
        "maximum_free_gradient_component": maximum_free_residual,
        "physical_energies": physical_energies,
        "augmented_energies": energies,
        "reactions": reactions,
        "fit": fit,
        "reaction_vs_curve_rel_l2": reaction_error,
        "pilot_gates": gates,
        "all_pilot_gates_pass": all(gates.values()),
    }


def data_audit(records: dict[str, dict]) -> dict:
    recomputed = {}
    for label, record in records.items():
        separations = np.asarray([row["d_constraint"] for row in record["rows"]])
        augmented = np.asarray([row["energies"]["E_augmented"] for row in record["rows"]])
        physical = np.asarray([row["energies"]["E_physical"] for row in record["rows"]])
        augmented_fit = qr_cornell_fit(separations, augmented)
        physical_fit = qr_cornell_fit(separations, physical)
        recomputed[label] = {
            "source": REQUIRED[label],
            "configuration_matches_expected": expected_configuration(label, record),
            "all_rows_f_tol": all(row["solver"]["stop"] == "f_tol" for row in record["rows"]),
            "maximum_fmax": max(row["solver"]["fmax"] for row in record["rows"]),
            "maximum_fmax_over_h3": max(row["solver"]["fmax"] for row in record["rows"])
            / float(record["cfg"]["h"]) ** 3,
            "augmented_fit": augmented_fit,
            "physical_fit": physical_fit,
            "reported_augmented_sigma": record["fit_augmented"]["sigma"],
            "reported_physical_sigma": record["fit_physical"]["sigma"],
            "augmented_sigma_absolute_disagreement": abs(
                augmented_fit["sigma"] - record["fit_augmented"]["sigma"]
            ),
            "alternative_curve_checks": alternative_curve_checks(record),
            "constraint_fraction": abs(augmented_fit["sigma"] - physical_fit["sigma"])
            / max(abs(augmented_fit["sigma"]), 1e-300),
            "has_measured_core_positions": all(
                "core_positions" in row or "measured_core_separation" in row
                for row in record["rows"]
            ),
        }

    h_labels = ("h_n16", "h_n24", "h_n32")
    h_values = np.asarray([records[label]["cfg"]["h"] for label in h_labels])
    h_sigmas = np.asarray([recomputed[label]["augmented_fit"]["sigma"] for label in h_labels])
    h_fit = linear_fit(h_values**2, h_sigmas)
    fine_shift = abs(h_sigmas[-1] - h_fit["intercept"]) / max(abs(h_fit["intercept"]), 1e-300)
    h_force_density = np.asarray([recomputed[label]["maximum_fmax_over_h3"] for label in h_labels])
    stationarity_density_ratio = float(max(h_force_density) / min(h_force_density))

    kappa_labels = ("kappa_0p3", "h_n16", "kappa_3")
    kappas = np.asarray([records[label]["config"]["kappa"] for label in kappa_labels])
    kappa_sigmas = np.asarray(
        [recomputed[label]["augmented_fit"]["sigma"] for label in kappa_labels]
    )
    kappa_fit = linear_fit(1.0 / kappas, kappa_sigmas)
    kappa_shift = abs(kappa_sigmas[1] - kappa_sigmas[2]) / max(abs(kappa_sigmas[2]), 1e-300)

    support_sigma = recomputed["support_3p5"]["augmented_fit"]["sigma"]
    baseline_sigma = recomputed["h_n16"]["augmented_fit"]["sigma"]
    support_shift = abs(support_sigma - baseline_sigma) / max(abs(baseline_sigma), 1e-300)
    box_sigma = recomputed["box_60"]["augmented_fit"]["sigma"]
    box_shift = abs(box_sigma - baseline_sigma) / max(abs(baseline_sigma), 1e-300)

    softness = [
        max(
            float(records[label]["cfg"]["h"]),
            0.5 * float(records[label]["config"]["core_radius"]),
        )
        for label in h_labels
    ]
    boundary_terms = {
        label: fixed_boundary_penalty(records[label])
        for label in ("h_n16", "h_n24", "h_n32", "box_60")
    }
    return {
        "records": recomputed,
        "h_ladder": {
            "h": h_values.tolist(),
            "sigma": h_sigmas.tolist(),
            "linear_h2": h_fit,
            "fine_to_intercept_relative": float(fine_shift),
            "constraint_end_softness": softness,
            "same_continuum_problem_across_h": len(set(softness)) == 1,
            "maximum_fmax_over_h3": h_force_density.tolist(),
            "stationarity_density_ratio": stationarity_density_ratio,
            "stationarity_tolerance_scaled_across_h": stationarity_density_ratio < 2.0,
            "warning": (
                "end_softness=max(h, core_radius/2) changes the physical constraint "
                "across this ladder, and a fixed fmax loosens the force-density stop "
                "on finer grids; the three points are not a clean h refinement"
            ),
        },
        "kappa_ladder": {
            "kappa": kappas.tolist(),
            "sigma": kappa_sigmas.tolist(),
            "linear_inverse_kappa": kappa_fit,
            "kappa_1_vs_3_relative": float(kappa_shift),
        },
        "support_probe": {
            "baseline_pin_radius": records["h_n16"]["config"]["pin_radius"],
            "probe_pin_radius": records["support_3p5"]["config"]["pin_radius"],
            "baseline_sigma": baseline_sigma,
            "probe_sigma": support_sigma,
            "relative_shift": float(support_shift),
        },
        "box_probe": {
            "baseline": {"n": 16, "L": 48.0, "h": 3.0},
            "probe": {
                "n": records["box_60"]["cfg"]["n"],
                "L": records["box_60"]["cfg"]["L"],
                "h": records["box_60"]["cfg"]["h"],
            },
            "baseline_sigma": baseline_sigma,
            "probe_sigma": box_sigma,
            "relative_shift": float(box_shift),
        },
        "fixed_shell_penalty": boundary_terms,
        "separation_observable": {
            "tube_rows_with_measured_core_positions": all(
                recomputed[label]["has_measured_core_positions"]
                for label in (
                    "h_n16",
                    "h_n24",
                    "h_n32",
                    "kappa_0p3",
                    "kappa_3",
                    "support_3p5",
                    "box_60",
                )
            ),
            "finding": (
                "d_constraint controls the length of the imposed isotropic support; "
                "the JSON contains no post-relax pair-core positions or measured separation"
            ),
        },
    }


def verdict_mutation_audit(measurements: dict, smoothness: dict, counterexample: dict) -> dict:
    """Require load-bearing input mutations to reverse their targeted gate."""
    h_ladder = measurements["h_ladder"]
    kappa_ladder = measurements["kappa_ladder"]
    support = measurements["support_probe"]
    box = measurements["box_probe"]
    fine = measurements["records"]["h_n32"]

    baseline_sigma = support["baseline_sigma"]
    kappa_mutated_relative = abs(baseline_sigma - baseline_sigma) / abs(baseline_sigma)
    support_mutated_relative = abs(baseline_sigma - baseline_sigma) / abs(baseline_sigma)
    box_mutated_relative = abs(0.75 * baseline_sigma - baseline_sigma) / abs(baseline_sigma)
    fine_mutated_constraint_fraction = abs(
        fine["augmented_fit"]["sigma"] - fine["augmented_fit"]["sigma"]
    ) / abs(fine["augmented_fit"]["sigma"])
    baseline_force_density = h_ladder["maximum_fmax_over_h3"][0]
    mutated_force_density = [baseline_force_density] * len(h_ladder["h"])
    mutated_stationarity_ratio = max(mutated_force_density) / min(mutated_force_density)
    mutated_softness = [h_ladder["constraint_end_softness"][-1]] * len(h_ladder["h"])
    negative_control_with_core_gate_passes = bool(
        counterexample["all_pilot_gates_pass"]
        and counterexample["number_of_constructed_core_centers"] == 2
    )

    tests = {
        "kappa3_sigma_replaced_by_baseline_flips_failed_gate": (
            not (kappa_ladder["kappa_1_vs_3_relative"] < 0.10) and kappa_mutated_relative < 0.10
        ),
        "support_sigma_replaced_by_baseline_flips_failed_gate": (
            not (support["relative_shift"] < 0.10) and support_mutated_relative < 0.10
        ),
        "box_sigma_shifted_by_25pct_flips_passing_gate": (
            box["relative_shift"] < 0.10 and not (box_mutated_relative < 0.10)
        ),
        "fine_physical_sigma_replaced_by_augmented_flips_constraint_gate": (
            not (fine["constraint_fraction"] < 0.10) and fine_mutated_constraint_fraction < 0.10
        ),
        "axis_jump_replaced_by_zero_flips_smoothness_gate": (
            not smoothness["smooth_target_axis_limit_lt_1e-6"] and 0.0 < 1e-6
        ),
        "h3_scaled_force_tolerances_flip_stationarity_gate": (
            not h_ladder["stationarity_tolerance_scaled_across_h"]
            and mutated_stationarity_ratio < 2.0
        ),
        "fixed_softness_flips_common_problem_gate": (
            not h_ladder["same_continuum_problem_across_h"] and len(set(mutated_softness)) == 1
        ),
        "explicit_core_presence_gate_rejects_neutral_counterexample": (
            counterexample["all_pilot_gates_pass"] and not negative_control_with_core_gate_passes
        ),
    }
    return {
        "method": (
            "One load-bearing observable at a time is replaced by a value on the "
            "opposite side of its preregistered threshold; all unrelated values are held fixed."
        ),
        "mutated_values": {
            "kappa_3_sigma": baseline_sigma,
            "support_probe_sigma": baseline_sigma,
            "box_probe_sigma": 0.75 * baseline_sigma,
            "fine_physical_sigma": fine["augmented_fit"]["sigma"],
            "smoothness_axis_jump": 0.0,
            "maximum_fmax_over_h3": mutated_force_density,
            "constraint_end_softness": mutated_softness,
            "neutral_has_measured_pair_of_cores": False,
        },
        "tests": tests,
        "all_targeted_verdicts_mutation_sensitive": all(tests.values()),
    }


def assemble(records: dict[str, dict]) -> dict:
    gradients = gradient_audit()
    reaction = reaction_audit()
    boundary = common_boundary_audit(records)
    smoothness = smoothness_audit()
    measurements = data_audit(records)
    counterexample = neutral_stationary_counterexample()
    verdict_mutations = verdict_mutation_audit(measurements, smoothness, counterexample)

    h_ladder = measurements["h_ladder"]
    kappa_ladder = measurements["kappa_ladder"]
    support = measurements["support_probe"]
    box = measurements["box_probe"]
    fine_record = measurements["records"]["h_n32"]
    all_stationary = all(row["all_rows_f_tol"] for row in measurements["records"].values())
    all_expected_configs = all(
        row["configuration_matches_expected"] for row in measurements["records"].values()
    )
    gates = {
        "independent_physical_and_penalty_gradients_verified": gradients[
            "all_correct_gradients_rel_lt_2e-7"
        ],
        "five_point_reaction_verified": reaction["five_point_rel_lt_1e-3"],
        "common_boundary_field_by_construction": boundary["all_reconstructed_rows_exactly_common"],
        "comparison_configs_match_declared_axes": all_expected_configs,
        "all_completed_rows_reach_declared_f_tol": all_stationary,
        "stationarity_tolerance_scaled_across_h": h_ladder[
            "stationarity_tolerance_scaled_across_h"
        ],
        "smooth_initial_target": smoothness["smooth_target_axis_limit_lt_1e-6"],
        "measured_inter_core_separation": measurements["separation_observable"][
            "tube_rows_with_measured_core_positions"
        ],
        "h_ladder_holds_constraint_fixed": h_ladder["same_continuum_problem_across_h"],
        "fine_to_h2_intercept_rel_lt_0p10": h_ladder["fine_to_intercept_relative"] < 0.10,
        "kappa_1_vs_3_rel_lt_0p10": kappa_ladder["kappa_1_vs_3_relative"] < 0.10,
        "support_shift_rel_lt_0p10": support["relative_shift"] < 0.10,
        "fixed_h_box_shift_rel_lt_0p10": box["relative_shift"] < 0.10,
        "fine_constraint_fraction_lt_0p10": fine_record["constraint_fraction"] < 0.10,
        "moving_penalty_zero_on_fixed_boundary": all(
            max(abs(energy) for energy in row["energies"]) < 1e-12
            for row in measurements["fixed_shell_penalty"].values()
        ),
        "pilot_gates_reject_neutral_no_core_counterexample": not counterexample[
            "all_pilot_gates_pass"
        ],
        "targeted_verdicts_mutation_sensitive": verdict_mutations[
            "all_targeted_verdicts_mutation_sensitive"
        ],
        "same_functional_cornell_unit_bridge": False,
    }
    headline_established = all(gates.values())
    return {
        "audit": {
            "date": "2026-08-14",
            "independence": (
                "No primary string-tension module, pilot, analyzer, or legacy M5 "
                "instrument is imported. Only tracked JSON records are consumed."
            ),
            "precision": "numpy float64",
        },
        "gradient_checks": gradients,
        "reaction_check": reaction,
        "common_boundary": boundary,
        "smoothness": smoothness,
        "data_recomputation": measurements,
        "neutral_no_core_counterexample": counterexample,
        "verdict_mutations": verdict_mutations,
        "gates": gates,
        "instrument_grade_inter_core_tension_established": headline_established,
        "verdicts": [
            {
                "claim": "T2/symmetric physical and penalty gradients are implemented consistently",
                "verdict": (
                    "CONFIRMED"
                    if gates["independent_physical_and_penalty_gradients_verified"]
                    else "REFUTED"
                ),
            },
            {
                "claim": "The five-point fixed-field reaction differentiates the tube penalty",
                "verdict": "CONFIRMED" if gates["five_point_reaction_verified"] else "REFUTED",
            },
            {
                "claim": "The new initial pair target removes the continuum singular line",
                "verdict": "CONFIRMED" if gates["smooth_initial_target"] else "REFUTED",
                "reason": smoothness["finding"],
            },
            {
                "claim": "The favored tube branch measures force between two located cores",
                "verdict": "CONFIRMED" if gates["measured_inter_core_separation"] else "REFUTED",
                "reason": measurements["separation_observable"]["finding"],
            },
            {
                "claim": "The completed endpoints meet one resolution-comparable stationarity bar",
                "verdict": (
                    "CONFIRMED" if gates["stationarity_tolerance_scaled_across_h"] else "QUALIFIED"
                ),
                "reason": (
                    "Every row reaches fmax < 1e-4, but fmax/h^3 varies across the h ladder."
                ),
            },
            {
                "claim": "The pilot establishes a support-, kappa-, grid-, and box-stable tension",
                "verdict": "CONFIRMED" if headline_established else "REFUTED",
                "reason": "Multiple preregistered stability and interpretation gates fail.",
            },
            {
                "claim": "The pilot is useful as a disclosed constrained-tube cost experiment",
                "verdict": "QUALIFIED",
                "reason": (
                    "Its arithmetic and reaction derivative are reproducible, but the imposed "
                    "tube is not yet an inter-core force observable."
                ),
            },
        ],
        "required_fixes": [
            "Constrain and locate two cores, not the full would-be string; store measured post-relax core positions and use their separation as the independent variable.",
            "Replace the initial target with a field whose rho->0 tensor limit is azimuth independent, then store an endpoint smoothness/cross-stencil diagnostic.",
            "Hold end_softness and the physical pin-shell definition fixed across the h ladder before fitting any h^2 intercept.",
            "Exclude the moving penalty on fixed boundary cells from the objective/reaction, or compactly support it away from the shell and demonstrate a zero boundary contribution.",
            "Resolve the failed kappa and support-radius shifts; two coarse support values do not define a support-independent limit.",
            "Add a topologically trivial constrained negative control; the current three pilot gates accept the exact neutral commuting counterexample in this audit.",
            "Store raw endpoint fields locally plus tracked core, charge, cross-stencil, and tighter-tolerance summaries so stationarity and smoothness can be audited on the measured states.",
            "Scale the stopping criterion with the discrete variational measure, and replay at a tighter tolerance; fixed fmax=1e-4 is not a common force-density bar across h.",
            "Keep the result in code units; no same-functional energy/length bridge to GeV/fm exists.",
        ],
    }


def main() -> int:
    records, incomplete = load_records()
    if incomplete:
        preview = {
            "status": "WAITING; no audit JSON written",
            "incomplete_inputs": incomplete,
            "gradient_checks": gradient_audit(),
            "reaction_check": reaction_audit(),
        }
        print(json.dumps(preview, indent=2))
        return 2
    result = assemble(records)
    OUTPUT.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"gates": result["gates"], "verdicts": result["verdicts"]}, indent=2))
    print(f"wrote {OUTPUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
