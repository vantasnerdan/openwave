"""Two-center boosted-clock force diagnostic on the actual M5 4D functional.

This pilot makes the missing construction choices explicit.  A 3D two-core M5
seed is embedded in the certified 4x4 field and dressed by two localized
Lorentz boosts.  Three boost compositions are kept separate:

    Q_sum = exp(B1 + B2),       Q_12 = exp(B1) exp(B2),
    Q_21  = exp(B2) exp(B1).

Here B_a(x)=b(r_a) n_a.K and

    b(r)=b0 tanh(r/r_core) exp(-(r/range)^4).

The sum exponential is exactly core-swap symmetric; the ordered products are
construction-sensitivity probes.  All are pointwise SO(1,3) transformations.

For two localized clock-flow fields a_a, this module retains the cross inertia

    K_ab = 4 h^3 sum_i <[a_a,A_i]_eta,[a_b,A_i]_eta>_eta,
    E_J = E_static + (1/4) J^T K^-1 J.

Adding J_a^2/(4 K_aa) independently would omit K_12 and is not used.  The
clock-flow choice remains a pilot ansatz, not a canonical M5 mass dictionary.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, HERE / filename)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


PAIR = _load("m5_newton_pair", "m5_21_4_a_pair.py")
INS4 = _load("m5_newton_ins4", "m5_21_3_a_4d.py")
ETA = np.diag((-1.0, 1.0, 1.0, 1.0))
CLOCK_GENERATOR = np.zeros((4, 4))
CLOCK_GENERATOR[2, 3], CLOCK_GENERATOR[3, 2] = -1.0, 1.0


def pair_configs(n: int, box: float, kind: str) -> tuple[dict, dict]:
    """Return matched 3D and 4D configurations."""
    cfg3 = PAIR.INS.base_cfg(term="T2", n=n, L=box, bc="pinned", stencil="sym", eps=0.0)
    cfg4 = INS4.base_cfg(s=-1.0, g=8.0, n=n, L=box, stencil="sym")
    cfg3["kind"] = kind
    return cfg3, cfg4


def embedded_pair(cfg3: dict, cfg4: dict, separation: float) -> np.ndarray:
    """Embed the disclosed same/anti M5.21.4 seed into the 4D field."""
    field3 = PAIR.seed_pair(cfg3, cfg3["kind"], separation)
    return INS4.embed34(field3, cfg4)


def embedded_single(cfg3: dict, cfg4: dict) -> np.ndarray:
    return INS4.embed34(PAIR.seed_pair(cfg3, "single", 0.0), cfg4)


def boost_generator(
    cfg4: dict,
    center_z: float,
    *,
    amplitude: float,
    core_scale: float,
    range_scale: float,
) -> np.ndarray:
    """Return B=b(r) n.K, smooth at its center and compact in practice."""
    x, y, z = INS4.coords(cfg4["n"], cfg4["h"])
    dz = z - center_z
    radius = np.sqrt(x * x + y * y + dz * dz)
    safe = np.where(radius < 1e-12, 1.0, radius)
    direction = np.stack((x / safe, y / safe, dz / safe), axis=-1)
    profile = amplitude * np.tanh(radius / core_scale) * np.exp(-((radius / range_scale) ** 4))
    generator = np.zeros(radius.shape + (4, 4))
    generator[..., 0, 1:] = profile[..., None] * direction
    generator[..., 1:, 0] = profile[..., None] * direction
    return generator


def compose_boost(first: np.ndarray, second: np.ndarray, mode: str) -> np.ndarray:
    """Compose two local Lorentz generators by a preregistered route."""
    if mode == "sum":
        return expm(first + second)
    q_first = expm(first)
    q_second = expm(second)
    if mode == "12":
        return q_first @ q_second
    if mode == "21":
        return q_second @ q_first
    raise ValueError(mode)


def dress(field: np.ndarray, transform: np.ndarray) -> np.ndarray:
    return INS4.sym4(transform @ field @ np.swapaxes(transform, -1, -2))


def local_clock_flow(field: np.ndarray, cfg4: dict, center_z: float, radius: float) -> np.ndarray:
    """Localized internal rotation flow used only as the pilot clock ansatz."""
    x, y, z = INS4.coords(cfg4["n"], cfg4["h"])
    envelope = np.exp(-(((x * x + y * y + (z - center_z) ** 2) / radius**2) ** 2))
    generator = np.broadcast_to(CLOCK_GENERATOR, field.shape)
    flow = generator @ field + field @ np.swapaxes(generator, -1, -2)
    return envelope[..., None, None] * flow


def inertia_bilinear(
    field: np.ndarray, first: np.ndarray, second: np.ndarray, cfg4: dict
) -> float:
    """Polarize the certified kinetic functional to obtain K(first,second)."""
    diagonal_first = INS4.kin_of(field, first, cfg4)
    diagonal_second = INS4.kin_of(field, second, cfg4)
    combined = INS4.kin_of(field, first + second, cfg4)
    return float(0.5 * (combined - diagonal_first - diagonal_second))


def inertia_matrix(field: np.ndarray, flows: list[np.ndarray], cfg4: dict) -> np.ndarray:
    count = len(flows)
    matrix = np.empty((count, count), dtype=float)
    for a in range(count):
        matrix[a, a] = float(INS4.kin_of(field, flows[a], cfg4))
        for b in range(a):
            matrix[a, b] = matrix[b, a] = inertia_bilinear(field, flows[a], flows[b], cfg4)
    return matrix


def fixed_j_energy(
    field: np.ndarray, inertia: np.ndarray, current: np.ndarray, cfg4: dict
) -> dict:
    """Return E_static + J^T K^-1 J/4, rejecting non-positive K."""
    static_parts = INS4.e_parts(field, cfg4)
    eigenvalues = np.linalg.eigvalsh(inertia)
    condition = float(np.linalg.cond(inertia))
    positive = bool(np.all(eigenvalues > 0.0) and np.isfinite(condition))
    clock = float(0.25 * current @ np.linalg.solve(inertia, current)) if positive else float("nan")
    return {
        "E_u": float(static_parts[0]),
        "E_V": float(static_parts[1]),
        "E_static": float(sum(static_parts)),
        "E_clock_fixed_J": clock,
        "E_fixed_J": float(sum(static_parts) + clock),
        "K": inertia.tolist(),
        "K_eigenvalues": eigenvalues.tolist(),
        "K_condition": condition,
        "K_positive_definite": positive,
    }


def lorentz_residual(transform: np.ndarray) -> float:
    actual = np.swapaxes(transform, -1, -2) @ ETA @ transform
    return float(np.max(np.abs(actual - ETA)))


def evaluate_pair(
    cfg3: dict,
    cfg4: dict,
    separation: float,
    *,
    boost_amplitude: float,
    boost_core: float,
    boost_range: float,
    clock_radius: float,
    current_value: float,
    composition: str,
) -> dict:
    """Evaluate dressed and undressed fixed-J energies for one separation."""
    base = embedded_pair(cfg3, cfg4, separation)
    centers = (0.5 * separation, -0.5 * separation)
    generators = [
        boost_generator(
            cfg4,
            center,
            amplitude=boost_amplitude,
            core_scale=boost_core,
            range_scale=boost_range,
        )
        for center in centers
    ]
    transform = compose_boost(generators[0], generators[1], composition)
    dressed = dress(base, transform)
    base_flows = [local_clock_flow(base, cfg4, center, clock_radius) for center in centers]
    dressed_flows = [dress(flow, transform) for flow in base_flows]
    current = np.full(2, current_value)
    base_read = fixed_j_energy(base, inertia_matrix(base, base_flows, cfg4), current, cfg4)
    dressed_read = fixed_j_energy(
        dressed, inertia_matrix(dressed, dressed_flows, cfg4), current, cfg4
    )
    return {
        "d": separation,
        "composition": composition,
        "lorentz_residual": lorentz_residual(transform),
        "base": base_read,
        "dressed": dressed_read,
        "delta_fixed_J": dressed_read["E_fixed_J"] - base_read["E_fixed_J"],
    }


def evaluate_single(
    cfg3: dict,
    cfg4: dict,
    *,
    boost_amplitude: float,
    boost_core: float,
    boost_range: float,
    clock_radius: float,
    current_value: float,
) -> dict:
    """Matched one-center self correction for interaction subtraction."""
    base = embedded_single(cfg3, cfg4)
    generator = boost_generator(
        cfg4,
        0.0,
        amplitude=boost_amplitude,
        core_scale=boost_core,
        range_scale=boost_range,
    )
    transform = expm(generator)
    dressed = dress(base, transform)
    base_flow = local_clock_flow(base, cfg4, 0.0, clock_radius)
    dressed_flow = dress(base_flow, transform)
    current = np.asarray((current_value,))
    base_read = fixed_j_energy(base, inertia_matrix(base, [base_flow], cfg4), current, cfg4)
    dressed_read = fixed_j_energy(
        dressed, inertia_matrix(dressed, [dressed_flow], cfg4), current, cfg4
    )
    return {
        "base": base_read,
        "dressed": dressed_read,
        "delta_fixed_J": dressed_read["E_fixed_J"] - base_read["E_fixed_J"],
        "lorentz_residual": lorentz_residual(transform),
    }
