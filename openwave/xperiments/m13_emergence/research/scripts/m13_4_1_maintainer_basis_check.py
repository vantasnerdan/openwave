"""M13.4.1 maintainer check of the angular vectors that gate G3 (c) reads for the charged components (pull request #845).

Written by an AI agent for the maintainers, at the review of the plan. It runs no solver and reads no file.

The plan reads the rotating-frame tangential 4-vector (v1_theta, v1_phi, v2_theta, v2_phi) of the T1 and T2 components
on four real vector harmonics per l, built from u_l = P_l'(cos theta) and w_l = d/dtheta P_l^1(cos theta):

    TE1 = (0, -w, +u, 0)    TE2 = (-u, 0, 0, -w)    phase read on E
    TM1 = (+w, 0, 0, +u)    TM2 = (0, -u, +w, 0)    phase read on F_perp = (F_r_theta, F_r_phi)

and states that for a free massive vector wave the first pair carries h_l(k r) on E, the second pair carries h_l(k r)
on F_perp, and the longitudinal polarization has no projection on either reading.

This script does not start from those vectors. It builds the wave in the fixed frame from potentials, with every
derivative taken by finite differences in Cartesian coordinates, for W = A^1 + i A^2 of azimuthal number +1:

    psi = h_l(k r) P_l^1(cos theta) exp(i phi)
    electric-field-transverse type (TE):  W = x cross grad psi
    magnetic-field-transverse type (TM):  W = (1/k) curl (x cross grad psi)
    longitudinal (L):                     W = (1/k) grad psi

The tangential electric field is along the tangential part of W in all three, and B = curl W. The field is turned
into the rotating frame with the plan's H(phi) = exp(-i phi T3), as 2 x 2 matrices, and projected on the plan's
vectors with a Gauss-Legendre quadrature on the sphere, at six radii across the two shells.

Checks (the script exits 1 if one fails, and prints how many it read):
  0. arming: the scalar solves the Helmholtz equation, the TE potential has no divergence and curl curl W = k^2 W,
     the 32 vectors are orthogonal on the sphere, and the rotating-frame field does not depend on phi;
  1. TE wave: E and F_perp lie on the TE pair of the own l; E has the radial profile h_l, F_perp has (r h_l)'/r;
  2. TM wave: E and F_perp lie on the TM pair of the own l; F_perp has the profile h_l, E has (r h_l)'/r;
  3. L wave: F_perp vanishes; E has no part on the TE pair; it lies on the TM pair with the profile h_l/r, so it
     enters the flux weight of a TM bin and not its phase, which is read on F_perp;
  4. every field above lies inside the span of the 32 vectors (the shares of 1 to 3 are not shares of a part);
  5. two controls that must fail: a TE wave of azimuthal number -1 placed in the same components is not read on the
     TE pair of its own l (the rotating-frame field then depends on phi); and a TE wave whose T1 and T2 components
     are exchanged is not read on the TE pair of its own l.

Run: python3 m13_4_1_maintainer_basis_check.py
"""

import sys

import numpy as np
from scipy.special import spherical_jn as jn
from scipy.special import spherical_yn as yn

STEP = 2e-3
AXES = np.eye(3)
RADII = np.array([1.38, 1.50, 1.62, 1.78, 1.90, 2.02])
CASES = [(8.378, 10.5), (19.822, 22.0)]  # (mass, frequency), in units of f_pi
FAILED = []
READ = 0


def check(label, ok):
    global READ
    READ += 1
    if not ok:
        FAILED.append(label)


def h1(ell, x):
    return jn(ell, x) + 1j * yn(ell, x)


def legendre_derivative(ell, c, order):
    p = np.zeros(ell + 1)
    p[ell] = 1.0
    return np.polynomial.legendre.legval(c, np.polynomial.legendre.legder(p, order))


def psi(points, ell, k, m):
    r = np.linalg.norm(points, axis=-1)
    c = points[..., 2] / r
    s = np.sqrt(np.maximum(0.0, 1 - c * c))
    phi = np.arctan2(points[..., 1], points[..., 0])
    return h1(ell, k * r) * (s * legendre_derivative(ell, c, 1)) * np.exp(1j * m * phi)


def d_dx(f, points, a):
    e = AXES[a] * STEP
    return (-f(points + 2 * e) + 8 * f(points + e) - 8 * f(points - e) + f(points - 2 * e)) / (
        12 * STEP
    )


def grad(f, points):
    return np.stack([d_dx(f, points, a) for a in range(3)], axis=-1)


def curl(field, points):
    d = [d_dx(field, points, a) for a in range(3)]  # d[a][..., b] = d_a W_b
    return np.stack(
        [d[1][..., 2] - d[2][..., 1], d[2][..., 0] - d[0][..., 2], d[0][..., 1] - d[1][..., 0]],
        axis=-1,
    )


def frame(points):
    r = np.linalg.norm(points, axis=-1, keepdims=True)
    r_hat = points / r
    phi = np.arctan2(points[..., 1], points[..., 0])
    theta = np.arccos(r_hat[..., 2])
    e_theta = np.stack(
        [np.cos(theta) * np.cos(phi), np.cos(theta) * np.sin(phi), -np.sin(theta)], axis=-1
    )
    e_phi = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], axis=-1)
    return r_hat, e_theta, e_phi, phi


def potentials(ell, k, m=+1):
    scalar = lambda x: psi(x, ell, k, m)  # noqa: E731
    w_te = lambda x: np.cross(x, grad(scalar, x))  # noqa: E731
    w_tm = lambda x: curl(w_te, x) / k  # noqa: E731
    w_l = lambda x: grad(scalar, x) / k  # noqa: E731
    return scalar, w_te, w_tm, w_l


def rotating_4vector(v_theta, v_phi, phi):
    """(v1_theta, v1_phi, v2_theta, v2_phi) of W = A^1 + i A^2 after A = H a H^dagger, H = exp(-i phi T3)."""
    t1 = 0.5 * np.array([[0, 1], [1, 0]], complex)
    t2 = 0.5 * np.array([[0, -1j], [1j, 0]], complex)
    out = np.zeros(v_theta.shape + (4,))
    for i in np.ndindex(v_theta.shape):
        h = np.diag(np.exp(-1j * phi[i] * np.array([0.5, -0.5])))
        for j, v in enumerate((v_theta[i], v_phi[i])):
            a = h.conj().T @ (v.real * t1 + v.imag * t2) @ h
            out[i + (j,)] = 2 * np.trace(a @ t1).real
            out[i + (2 + j,)] = 2 * np.trace(a @ t2).real
    return out


def plan_vectors(theta, ell_max=8):
    c, s = np.cos(theta), np.sin(theta)
    zero = np.zeros_like(theta)
    names, vectors = [], []
    for ell in range(1, ell_max + 1):
        u = legendre_derivative(ell, c, 1)
        w = c * legendre_derivative(ell, c, 1) - s * s * legendre_derivative(ell, c, 2)
        for name, v in (
            ("TE1", (zero, -w, u, zero)),
            ("TE2", (-u, zero, zero, -w)),
            ("TM1", (w, zero, zero, u)),
            ("TM2", (zero, -u, w, zero)),
        ):
            names.append((name, ell))
            vectors.append(np.stack(v, -1))
    return names, np.array(vectors)


NODES, WEIGHTS = np.polynomial.legendre.leggauss(48)
THETA = np.arccos(NODES)
NAMES, VECTORS = plan_vectors(THETA)
GRAM = np.einsum("t,atc,btc->ab", WEIGHTS, VECTORS, VECTORS)
NORMS = np.sqrt(np.diag(GRAM))
UNIT = VECTORS / NORMS[:, None, None]


def sphere(r, phi):
    return np.stack(
        [r * np.sin(THETA) * np.cos(phi), r * np.sin(THETA) * np.sin(phi), r * np.cos(THETA)], -1
    )


def read(field, points, has_curl=True):
    """Rotating-frame 4-vectors of the tangential field and of F_perp = (B_phi, -B_theta)."""
    _, e_theta, e_phi, phi = frame(points)
    w = field(points)
    e4 = rotating_4vector(np.sum(w * e_theta, -1), np.sum(w * e_phi, -1), phi)
    if not has_curl:
        return e4, np.zeros_like(e4)
    b = curl(field, points)
    return e4, rotating_4vector(np.sum(b * e_phi, -1), -np.sum(b * e_theta, -1), phi)


def project(v4):
    return np.einsum("t,atc,tc->a", WEIGHTS, UNIT, v4)


def shares(coefficients, ell):
    """Share of the squared projection on the TE pair and on the TM pair of the own l."""
    total = (coefficients**2).sum()
    own = {"TE": 0.0, "TM": 0.0}
    for j, (name, ell_j) in enumerate(NAMES):
        if ell_j == ell:
            own[name[:2]] += (coefficients[:, j] ** 2).sum()
    return own["TE"] / total, own["TM"] / total


def outside(v4, coefficients):
    """Share of the squared field that lies outside the span of the 32 vectors."""
    norm = np.einsum("t,tc,tc->", WEIGHTS, v4, v4)
    return abs(1 - (coefficients**2).sum() / norm) if norm > 1e-30 else 0.0


def spread(coefficients, pair, ell, profile):
    j = NAMES.index((pair + "1", ell))
    ratio = (coefficients[:, j] + 1j * coefficients[:, j + 1]) / profile
    return np.abs(ratio / ratio.mean() - 1).max()


def main():
    offdiag = np.abs(GRAM / np.outer(NORMS, NORMS) - np.eye(len(NAMES))).max()
    check("vectors orthogonal on the sphere", offdiag < 1e-10)
    print(f"0. arming: largest overlap between two of the 32 vectors {offdiag:.1e}")

    worst = {"TE": 0.0, "TM": 0.0, "L": 0.0, "profile": 0.0, "outside": 0.0}
    for mass, omega in CASES:
        k = np.sqrt(omega * omega - mass * mass)
        x = sphere(1.7, 0.3)
        for ell in (1, 4, 8):
            scalar, w_te, _, _ = potentials(ell, k)
            lap = sum(d_dx(lambda y, a=a: d_dx(scalar, y, a), x, a) for a in range(3))
            div = sum(d_dx(lambda y, a=a: w_te(y)[..., a], x, a) for a in range(3))
            cc = curl(lambda y: curl(w_te, y), x[::8])
            r_helm = np.abs(lap + k * k * scalar(x)).max() / np.abs(k * k * scalar(x)).max()
            r_div = np.abs(div).max() / (k * np.abs(w_te(x)).max())
            r_cc = np.abs(cc - k * k * w_te(x[::8])).max() / (k * k * np.abs(w_te(x[::8])).max())
            check(f"Helmholtz l={ell}", r_helm < 1e-6)
            check(f"divergence l={ell}", r_div < 1e-8)
            check(f"curl curl l={ell}", r_cc < 1e-4)
            print(
                f"   k = {k:.3f}, l = {ell}: Helmholtz {r_helm:.1e}, divergence {r_div:.1e}, "
                f"curl curl {r_cc:.1e}"
            )
        _, w_te, _, _ = potentials(2, k)
        a, _ = read(w_te, sphere(1.6, 0.2))
        b, _ = read(w_te, sphere(1.6, 2.9))
        change = np.abs(a - b).max() / np.abs(a).max()
        check("rotating frame independent of phi", change < 1e-7)
        print(
            f"   k = {k:.3f}: change of the rotating-frame field between phi = 0.2 and 2.9: {change:.1e}"
        )

        for ell in range(1, 9):
            _, w_te, w_tm, w_l = potentials(ell, k)
            x = k * RADII
            h = h1(ell, x)
            dh = jn(ell, x, True) + 1j * yn(ell, x, True)
            rh_prime = (h + x * dh) / RADII
            for kind, field in (("TE", w_te), ("TM", w_tm), ("L", w_l)):
                both = [read(field, sphere(r, 0.4), has_curl=kind != "L") for r in RADII]
                c_e = np.array([project(e) for e, _ in both])
                c_f = np.array([project(f) for _, f in both])
                span = max(max(outside(e, project(e)), outside(f, project(f))) for e, f in both)
                check(f"{kind} wave lies inside the span of the 32 vectors, l={ell}", span < 1e-10)
                worst["outside"] = max(worst["outside"], span)
                if kind == "TE":
                    miss = max(1 - shares(c_e, ell)[0], 1 - shares(c_f, ell)[0])
                    prof = max(spread(c_e, "TE", ell, h), spread(c_f, "TE", ell, rh_prime))
                elif kind == "TM":
                    miss = max(1 - shares(c_e, ell)[1], 1 - shares(c_f, ell)[1])
                    prof = max(spread(c_f, "TM", ell, h), spread(c_e, "TM", ell, rh_prime))
                else:
                    curl_l = (
                        np.abs(curl(field, sphere(1.7, 0.4))).max()
                        / np.abs(field(sphere(1.7, 0.4))).max()
                    )
                    check(f"L wave has no curl, l={ell}", curl_l < 1e-8)
                    te_part = shares(c_e, ell)[0]
                    check(f"L wave has no part on the TE pair, l={ell}", te_part < 1e-12)
                    miss = 1 - shares(c_e, ell)[1]
                    prof = spread(c_e, "TM", ell, h / RADII)
                check(f"{kind} wave lies on its pair, l={ell}", miss < 1e-8)
                check(f"{kind} wave has its radial profile, l={ell}", prof < 1e-6)
                worst[kind] = max(worst[kind], miss)
                worst["profile"] = max(worst["profile"], prof)
    print(
        "1 to 3. over both cases and l = 1..8: largest share outside the own pair: "
        f"TE {worst['TE']:.1e}, TM {worst['TM']:.1e}, L (on the TM pair) {worst['L']:.1e}; "
        f"largest deviation from the radial profile {worst['profile']:.1e}"
    )
    print(
        f"4. largest share of a field outside the span of the 32 vectors: {worst['outside']:.1e}"
    )

    mass, omega = CASES[0]
    k = np.sqrt(omega * omega - mass * mass)
    _, w_te, _, _ = potentials(2, k, m=-1)
    a, _ = read(w_te, sphere(1.6, 0.0))
    b, _ = read(w_te, sphere(1.6, 1.1))
    change = np.abs(a - b).max() / np.abs(a).max()
    te_share = shares(np.array([project(a)]), 2)[0]
    check("control: azimuthal number -1 depends on phi", change > 0.1)
    check("control: azimuthal number -1 is not read on the TE pair", te_share < 0.9)
    print(
        f"5. control (azimuthal number -1): change with phi {change:.2f}, share on the TE pair of "
        f"the own l at phi = 0: {te_share:.3f}"
    )
    _, w_te, _, _ = potentials(2, k)
    a, _ = read(w_te, sphere(1.6, 0.4))
    swapped = a[:, [2, 3, 0, 1]]
    te_swapped = shares(np.array([project(swapped)]), 2)[0]
    check("control: T1 and T2 exchanged is not read on the TE pair", te_swapped < 0.9)
    print(f"   control (T1 and T2 exchanged): share on the TE pair of the own l: {te_swapped:.3f}")

    print(f"\n{READ} checks read, {len(FAILED)} failed")
    for label in FAILED:
        print("   FAILED:", label)
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
