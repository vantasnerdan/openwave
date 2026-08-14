"""Candidate constrained-tube instrument for an M5 string-tension measurement.

The physical functional is the certified M5.21.2b T2/symmetric-stencil energy

    E[M] = h^3 sum_x (4 sum_{i<j} ||[d_i M,d_j M]||_F^2
                      + w2 sum_k (lambda_k(M)-v_k)^2).

To impose and test a proposed collective-coordinate separation while every
other field degree of freedom relaxes, this module adds a disclosed penalty

    E_k[M;d] = E[M] + (kappa h^3/2) sum_x w_d(x)||M-T_d||_F^2.

The initial field is a charge-two seed whose inter-core anisotropy is
attenuated toward the isotropic tensor.  An independent continuum-axis probe
shows that the finite-tanh attenuation does not fully remove the old seed's
azimuth-dependent line limit; this is a tested candidate, not a certified
smooth pair.  Two preregistered constraints are compared: an endpoint-only
target and an isotropic-tube target.  The outer boundary is a single
d-independent charge-two texture, so changing d does not move the box data.

At a stationary constrained field, the envelope theorem gives an independent
reaction read,

    d E_k^*(d)/dd = partial E_k[M;d]/partial d |_(M=M_d).

The driver compares that reaction with the derivative of the minimized energy
curve.  This validates differentiation of the imposed constraint cost only.
Located post-relax cores, a trivial-sector rejection, and the limit
kappa/support -> an ideal collective-coordinate constraint are required before
interpreting the slope as an inter-core string tension.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
import time

import numpy as np

HERE = Path(__file__).resolve().parent
_SPEC = importlib.util.spec_from_file_location("m5_tension_ins", HERE / "m5_21_2b_a_instrument.py")
INS = importlib.util.module_from_spec(_SPEC)
assert _SPEC.loader is not None
_SPEC.loader.exec_module(INS)


def _charge_two_director(cfg: dict, d: float) -> np.ndarray:
    """Degree-two rational-map director with two axial centers."""
    x, y, z = INS.coords(cfg["n"], cfg["h"])
    rho = np.hypot(x, y)
    z_top, z_bottom = 0.5 * d, -0.5 * d
    theta_top = np.arctan2(rho, z - z_top)
    theta_bottom = np.arctan2(rho, z - z_bottom)
    u_abs = np.clip(np.tan(0.5 * theta_top) * np.tan(0.5 * theta_bottom), 0.0, 1e12)
    rho_safe = np.where(rho < 1e-12, 1e-12, rho)
    cos_two_phi = (x * x - y * y) / rho_safe**2
    sin_two_phi = -(2.0 * x * y) / rho_safe**2
    denominator = 1.0 + u_abs * u_abs
    return np.stack(
        (
            2.0 * u_abs * cos_two_phi / denominator,
            2.0 * u_abs * sin_two_phi / denominator,
            (1.0 - u_abs * u_abs) / denominator,
        ),
        axis=-1,
    )


def _tensor_from_director(director: np.ndarray, cfg: dict) -> np.ndarray:
    """Return the (1,delta,0) tensor using an orthogonal azimuthal vector."""
    x, y, z = INS.coords(cfg["n"], cfg["h"])
    rho = np.hypot(x, y)
    rho_safe = np.where(rho < 1e-12, 1e-12, rho)
    phi = np.stack((-y / rho_safe, x / rho_safe, np.zeros_like(z)), axis=-1)
    phi[rho < 1e-12] = np.array((0.0, 1.0, 0.0))
    phi = phi - np.einsum("...a,...a->...", phi, director)[..., None] * director
    phi /= np.maximum(np.linalg.norm(phi, axis=-1)[..., None], 1e-300)
    return (
        director[..., :, None] * director[..., None, :]
        + cfg["delta"] * phi[..., :, None] * phi[..., None, :]
    )


def charge_two_boundary(cfg: dict) -> np.ndarray:
    """A common d-independent outer texture (coincident rational map)."""
    return _tensor_from_director(_charge_two_director(cfg, 0.0), cfg)


def smooth_pair_target(
    cfg: dict,
    d: float,
    *,
    core_radius: float,
    tube_radius: float,
    end_softness: float = 1.5,
) -> np.ndarray:
    """Charge-two candidate with attenuated inter-core anisotropy.

    The finite-tanh attenuation is smooth at finite lattice points but leaves
    a nonzero azimuth-dependent rho->0 limit near its endpoints.  The audit
    records that continuum obstruction explicitly.
    """
    x, y, z = INS.coords(cfg["n"], cfg["h"])
    rho = np.hypot(x, y)
    director = _charge_two_director(cfg, d)
    anisotropic = _tensor_from_director(director, cfg)
    z_top, z_bottom = 0.5 * d, -0.5 * d
    distance_top = np.sqrt(rho * rho + (z - z_top) ** 2)
    distance_bottom = np.sqrt(rho * rho + (z - z_bottom) ** 2)
    core_weight = (1.0 - np.exp(-((distance_top / core_radius) ** 2))) * (
        1.0 - np.exp(-((distance_bottom / core_radius) ** 2))
    )
    between = 0.5 * (np.tanh((z - z_bottom) / end_softness) - np.tanh((z - z_top) / end_softness))
    tube_weight = 1.0 - np.exp(-((rho / tube_radius) ** 2)) * between
    anisotropy_weight = np.clip(core_weight * tube_weight, 0.0, 1.0)
    isotropic = ((1.0 + cfg["delta"]) / 3.0) * np.eye(3)
    return (
        anisotropy_weight[..., None, None] * anisotropic
        + (1.0 - anisotropy_weight[..., None, None]) * isotropic
    )


def core_constraint(
    cfg: dict,
    d: float,
    *,
    core_radius: float,
    tube_radius: float,
    pin_radius: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Return target T_d and a smooth two-core support w_d in [0,1]."""
    target = smooth_pair_target(cfg, d, core_radius=core_radius, tube_radius=tube_radius)
    x, y, z = INS.coords(cfg["n"], cfg["h"])
    rho2 = x * x + y * y
    z_top, z_bottom = 0.5 * d, -0.5 * d
    w_top = np.exp(-(rho2 + (z - z_top) ** 2) / pin_radius**2)
    w_bottom = np.exp(-(rho2 + (z - z_bottom) ** 2) / pin_radius**2)
    weight = 1.0 - (1.0 - w_top) * (1.0 - w_bottom)
    return target, weight


def tube_constraint(
    cfg: dict,
    d: float,
    *,
    pin_radius: float,
    end_softness: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Constrain an isotropic tube cost; leave its exterior free."""
    x, y, z = INS.coords(cfg["n"], cfg["h"])
    rho2 = x * x + y * y
    z_top, z_bottom = 0.5 * d, -0.5 * d
    between = 0.5 * (np.tanh((z - z_bottom) / end_softness) - np.tanh((z - z_top) / end_softness))
    weight = np.exp(-rho2 / pin_radius**2) * between
    isotropic = ((1.0 + cfg["delta"]) / 3.0) * np.eye(3)
    target = np.broadcast_to(isotropic, (cfg["n"],) * 3 + (3, 3)).copy()
    return target, weight


def build_constraint(
    cfg: dict,
    d: float,
    *,
    mode: str,
    core_radius: float,
    tube_radius: float,
    pin_radius: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Dispatch the preregistered endpoint-only and tube constraint designs."""
    if mode == "cores":
        return core_constraint(
            cfg,
            d,
            core_radius=core_radius,
            tube_radius=tube_radius,
            pin_radius=pin_radius,
        )
    if mode == "tube":
        return tube_constraint(
            cfg,
            d,
            pin_radius=pin_radius,
            end_softness=max(cfg["h"], 0.5 * core_radius),
        )
    raise ValueError(f"unknown constraint mode: {mode}")


def penalty_energy(
    field: np.ndarray, target: np.ndarray, weight: np.ndarray, cfg: dict, kappa: float
) -> float:
    delta = field - target
    return float(
        0.5 * kappa * cfg["h"] ** 3 * np.sum(weight * np.einsum("...ab,...ab->...", delta, delta))
    )


def penalty_gradient(
    field: np.ndarray, target: np.ndarray, weight: np.ndarray, cfg: dict, kappa: float
) -> np.ndarray:
    return kappa * cfg["h"] ** 3 * weight[..., None, None] * (field - target)


def total_parts(
    field: np.ndarray, target: np.ndarray, weight: np.ndarray, cfg: dict, kappa: float
) -> dict:
    e_u, e_d, e_v = INS.e_parts(field, cfg)
    e_pin = penalty_energy(field, target, weight, cfg, kappa)
    return {
        "E_u": float(e_u),
        "E_D": float(e_d),
        "E_V": float(e_v),
        "E_physical": float(e_u + e_d + e_v),
        "E_constraint": e_pin,
        "E_augmented": float(e_u + e_d + e_v + e_pin),
    }


def constrained_fire(
    initial: np.ndarray,
    target: np.ndarray,
    weight: np.ndarray,
    boundary: np.ndarray,
    cfg: dict,
    *,
    kappa: float,
    max_iter: int,
    f_tol: float = 1e-6,
    log_every: int = 250,
) -> tuple[np.ndarray, dict]:
    """FIRE relaxation of E_k, with only the common outer shell fixed."""
    field = initial.copy()
    fixed = INS.pin_shell(cfg["n"], cfg["h"])
    field[fixed] = boundary[fixed]
    free = (~fixed)[..., None, None].astype(float)
    velocity = np.zeros_like(field)
    dt, alpha, n_up = 0.02, 0.1, 0

    def force(value: np.ndarray) -> np.ndarray:
        gradient = INS.grad(value, cfg) + penalty_gradient(value, target, weight, cfg, kappa)
        return -gradient * free

    current_force = force(field)
    trace = []
    start = time.time()
    stop = "max_iter"
    for iteration in range(1, max_iter + 1):
        power = float(np.sum(current_force * velocity))
        if power > 0.0:
            n_up += 1
            velocity_norm = float(np.linalg.norm(velocity))
            force_norm = float(np.linalg.norm(current_force))
            velocity = (1.0 - alpha) * velocity + alpha * (
                current_force / max(force_norm, 1e-300)
            ) * velocity_norm
            if n_up > 5:
                dt = min(1.1 * dt, 0.2)
                alpha *= 0.99
        else:
            velocity.fill(0.0)
            dt *= 0.5
            alpha = 0.1
            n_up = 0
        velocity += dt * current_force
        field += dt * velocity
        field = 0.5 * (field + np.swapaxes(field, -1, -2))
        field[fixed] = boundary[fixed]
        current_force = force(field)
        fmax = float(np.max(np.abs(current_force)))
        if not np.isfinite(fmax):
            stop = "non-finite"
            break
        if iteration % log_every == 0 or iteration == max_iter:
            parts = total_parts(field, target, weight, cfg, kappa)
            trace.append({"iteration": iteration, "fmax": fmax, **parts})
        if fmax < f_tol:
            stop = "f_tol"
            break
    return field, {
        "stop": stop,
        "iterations": iteration,
        "fmax": fmax,
        "wall_s": time.time() - start,
        "trace": trace,
    }


def constraint_reaction(
    field: np.ndarray,
    cfg: dict,
    d: float,
    *,
    mode: str,
    core_radius: float,
    tube_radius: float,
    pin_radius: float,
    kappa: float,
    step: float,
) -> float:
    """Five-point partial dE_k/dd at fixed field (envelope-force read)."""

    def value(separation: float) -> float:
        target, weight = build_constraint(
            cfg,
            separation,
            mode=mode,
            core_radius=core_radius,
            tube_radius=tube_radius,
            pin_radius=pin_radius,
        )
        return penalty_energy(field, target, weight, cfg, kappa)

    return float(
        (
            value(d - 2.0 * step)
            - 8.0 * value(d - step)
            + 8.0 * value(d + step)
            - value(d + 2.0 * step)
        )
        / (12.0 * step)
    )


def tube_melt_profile(field: np.ndarray, cfg: dict, radius: float) -> dict:
    """Transverse integral of isotropy deficit, used only to locate the tube."""
    x, y, z = INS.coords(cfg["n"], cfg["h"])
    trace = np.einsum("...aa->...", field)
    deviator = field - trace[..., None, None] * np.eye(3) / 3.0
    anisotropy = np.einsum("...ab,...ab->...", deviator, deviator)
    bulk = (1.0**2 + cfg["delta"] ** 2) - (1.0 + cfg["delta"]) ** 2 / 3.0
    melt = np.clip(bulk - anisotropy, 0.0, None)
    disk = x * x + y * y <= radius**2
    integral = cfg["h"] ** 2 * np.sum(np.where(disk, melt, 0.0), axis=(0, 1))
    z_axis = z[0, 0, :]
    return {"z": z_axis, "melt_integral": integral}
