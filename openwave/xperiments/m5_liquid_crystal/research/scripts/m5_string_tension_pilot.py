"""Run a bounded constrained-tube candidate for an M5 tension instrument.

This is an instrument-validation pilot, not a continuum or Cornell-unit result.
It writes one JSON row per completed separation so interrupted runs remain
recoverable.

Example quick run from the repository root:

    python3 openwave/xperiments/m5_liquid_crystal/research/scripts/\
        m5_string_tension_pilot.py --n 24 --iterations 800
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from m5_string_tension_instrument import (
    INS,
    build_constraint,
    charge_two_boundary,
    constrained_fire,
    constraint_reaction,
    smooth_pair_target,
    total_parts,
    tube_melt_profile,
)

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"


def cornell_fit(separations: np.ndarray, energies: np.ndarray) -> dict:
    """Linear least-squares fit E(d)=C+A/d+sigma*d."""
    design = np.column_stack((np.ones_like(separations), 1.0 / separations, separations))
    coefficient, _, _, _ = np.linalg.lstsq(design, energies, rcond=None)
    residual = energies - design @ coefficient
    dof = max(len(energies) - 3, 1)
    covariance = np.linalg.inv(design.T @ design) * float(residual @ residual) / dof
    return {
        "C": float(coefficient[0]),
        "A": float(coefficient[1]),
        "sigma": float(coefficient[2]),
        "sigma_standard_error": float(np.sqrt(covariance[2, 2])),
        "residual_rms": float(np.sqrt(np.mean(residual**2))),
        "predicted_dE_dd": (coefficient[2] - coefficient[1] / separations**2).tolist(),
    }


def run(args: argparse.Namespace) -> dict:
    cfg = INS.base_cfg(
        term="T2",
        n=args.n,
        L=args.box,
        bc="pinned",
        stencil="sym",
        eps=0.0,
    )
    boundary = charge_two_boundary(cfg)
    rows = []
    output = DATA / f"m5_string_tension_pilot_n{args.n}_{args.tag}.json"
    output.parent.mkdir(parents=True, exist_ok=True)

    for separation in args.separations:
        target, weight = build_constraint(
            cfg,
            separation,
            mode=args.constraint_mode,
            core_radius=args.core_radius,
            tube_radius=args.tube_radius,
            pin_radius=args.pin_radius,
        )
        initial = smooth_pair_target(
            cfg,
            separation,
            core_radius=args.core_radius,
            tube_radius=args.initial_tube_radius,
        )
        field, solver = constrained_fire(
            initial,
            target,
            weight,
            boundary,
            cfg,
            kappa=args.kappa,
            max_iter=args.iterations,
            f_tol=args.f_tol,
            log_every=max(args.iterations // 4, 1),
        )
        parts = total_parts(field, target, weight, cfg, args.kappa)
        reaction = constraint_reaction(
            field,
            cfg,
            separation,
            mode=args.constraint_mode,
            core_radius=args.core_radius,
            tube_radius=args.tube_radius,
            pin_radius=args.pin_radius,
            kappa=args.kappa,
            step=0.25 * cfg["h"],
        )
        tube = tube_melt_profile(field, cfg, radius=2.0 * args.tube_radius)
        row = {
            "d_constraint": separation,
            "reaction_dE_dd": reaction,
            "solver": solver,
            "energies": parts,
            "tube": {"z": tube["z"].tolist(), "melt_integral": tube["melt_integral"].tolist()},
        }
        rows.append(row)
        output.write_text(
            json.dumps({"config": vars(args), "cfg": cfg, "rows": rows}, indent=2) + "\n"
        )
        print(
            json.dumps(
                {"d": separation, "reaction": reaction, "solver": solver, **parts}, indent=2
            )
        )

    separations = np.asarray([row["d_constraint"] for row in rows], dtype=float)
    augmented = np.asarray([row["energies"]["E_augmented"] for row in rows])
    physical = np.asarray([row["energies"]["E_physical"] for row in rows])
    fit_augmented = cornell_fit(separations, augmented)
    fit_physical = cornell_fit(separations, physical)
    reaction = np.asarray([row["reaction_dE_dd"] for row in rows])
    predicted = np.asarray(fit_augmented["predicted_dE_dd"])
    reaction_rel_l2 = float(np.linalg.norm(reaction - predicted) / np.linalg.norm(predicted))
    result = {
        "status": "instrument pilot; no continuum or Cornell-unit tension",
        "config": vars(args),
        "cfg": cfg,
        "rows": rows,
        "fit_augmented": fit_augmented,
        "fit_physical": fit_physical,
        "reaction_vs_curve_rel_l2": reaction_rel_l2,
        "gates": {
            "all_rows_stationary": all(row["solver"]["stop"] == "f_tol" for row in rows),
            "reaction_matches_curve_rel_l2_lt_0p15": reaction_rel_l2 < 0.15,
            "positive_augmented_sigma": fit_augmented["sigma"] > 0.0,
        },
        "not_computed": [
            "h, box, pin-support, kappa, and smooth-branch continuum extrapolation",
            "a same-functional energy/length conversion to GeV/fm",
            "the Cornell approximately 1 GeV/fm comparison",
        ],
    }
    result["all_gates_pass"] = all(result["gates"].values())
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"fit_augmented": fit_augmented, "gates": result["gates"]}, indent=2))
    print(f"wrote {output}")
    return result


def parser() -> argparse.ArgumentParser:
    out = argparse.ArgumentParser()
    out.add_argument("--n", type=int, default=24)
    out.add_argument("--box", type=float, default=48.0)
    out.add_argument("--iterations", type=int, default=800)
    out.add_argument("--f-tol", type=float, default=1e-6)
    out.add_argument(
        "--separations", type=float, nargs="+", default=[12.0, 15.0, 18.0, 21.0, 24.0]
    )
    out.add_argument("--core-radius", type=float, default=3.5)
    out.add_argument("--tube-radius", type=float, default=3.0)
    out.add_argument("--initial-tube-radius", type=float, default=4.0)
    out.add_argument("--pin-radius", type=float, default=4.5)
    out.add_argument("--kappa", type=float, default=0.03)
    out.add_argument("--constraint-mode", choices=("tube", "cores"), default="tube")
    out.add_argument("--tag", default="base")
    return out


def main() -> int:
    args = parser().parse_args()
    result = run(args)
    return 0 if result["all_gates_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
