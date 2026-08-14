# M5 string-tension pilot: a constrained-tube cost is not an inter-core force

**Status:** failed-candidate/method contribution.  The arithmetic instrument
works, but independent falsifiers reject interpreting its slope as an
inter-core tension.  No code-unit or Cornell-unit coefficient is claimed.
Candidates, equations and gates were registered in
[Discussion #438](https://github.com/openwave-labs/openwave/discussions/438).
No `MODELS.md` row is changed.

## 1. Equations first

The physical energy is the certified M5.21.2b T2/symmetric-stencil functional,

```text
E[M] = h^3 sum_x [4 sum_(i<j) ||[D_i M,D_j M]||_F^2
                  + w2 sum_k (lambda_k(M)-lambda_k^vac)^2],
lambda^vac = sort(1, delta, 0) = (0, delta, 1),
delta=0.3, w2=7.24023879e-4.
```

The old M5.21.4 same-charge seed contains a lattice-regularized winding-two
line.  This pilot attenuates its inter-core anisotropy toward the isotropic
tensor.  The independent audit shows that the finite-tanh attenuation still
has an azimuth-dependent `rho -> 0` tensor limit near the endpoints, so this is
not a certified smooth continuum pair.  A single separation-independent
charge-two texture fixes the outer shell.

To impose and test a proposed collective-coordinate separation `d` while
every other field degree of freedom relaxes, the instrument minimizes

```text
E_kappa[M;d] = E[M]
             + (kappa h^3/2) sum_x w_d(x) ||M(x)-T_d(x)||_F^2.
```

Two preregistered constraint candidates are kept separate:

- `cores`: a target supported near the endpoints only;
- `tube`: an isotropic target along the would-be inter-core tube, leaving the
  exterior free.

At a stationary constrained field, the envelope theorem gives the independent
reaction read

```text
dE_kappa^*(d)/dd = partial E_kappa[M;d]/partial d at fixed M=M_d.
```

The right-hand side is evaluated with a five-point displacement derivative.
It is compared with the derivative of the fitted curve

```text
E_kappa^*(d) = C + A/d + sigma d,
dE_kappa^*/dd = sigma - A/d^2.
```

Agreement validates differentiation of the imposed constraint cost at fixed
discretization.  It does not show that `d` is the distance between two cores:
the stored JSON records contain no post-relax core locations, no raw endpoint
fields are stored, and `d` directly sets the length of the isotropic support.

## 2. Equation-to-code map

| Object | Implementation |
| --- | --- |
| Attenuated pair/boundary, two constraints, physical and penalty energy | `m5_string_tension_instrument.py` |
| FIRE relaxation, five-point reaction and Cornell-form fit | `m5_string_tension_pilot.py` |
| h, kappa, support and box comparisons | `m5_string_tension_analyze.py` |
| No-import adversarial reconstruction | `m5_string_tension_audit.py` |

## 3. Results

Every record-grade tube row reaches the declared `fmax < 1e-4`.  That absolute
stop is not a common force-density tolerance: `fmax/h^3` changes by about 8x
across the h ladder.  The curve derivative and constraint reaction agree
within 10.4% in the worst recorded tube rung and
within 0.6% at N=24/kappa=1.  The fixed-box h ladder is

| N | h | augmented sigma | physical-energy sigma | reaction/curve relative L2 |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 3.0 | 0.167257 | 0.127788 | 0.0352 |
| 24 | 2.0 | 0.159140 | 0.134290 | 0.0055 |
| 32 | 1.5 | 0.159378 | 0.133601 | 0.0072 |

The near-flat N=24/N=32 values are diagnostic only.  `end_softness=max(h,1.75)`
changes the physical constraint across the ladder, so the three points are not
a clean h refinement.  At N=32 the augmented and physical-energy slopes differ
by 16.17%, failing their 10% constraint-fraction gate.  The load-bearing
robustness probes also fail:

| Probe at N=16, h=3 | augmented sigma | change from kappa=1, pin radius=4.5 |
| --- | ---: | ---: |
| kappa=0.3, pin radius=4.5 | 0.131448 | -21.4% |
| kappa=1, pin radius=4.5 | 0.167257 | reference |
| kappa=3, pin radius=4.5 | 0.229016 | +36.9% |
| kappa=1, pin radius=3.5 | 0.103675 | -38.0% |

The endpoint-only candidate is independently rejected: it reaches the
declared stop but has `sigma=-0.492271` and a 20.2% reaction/curve mismatch.
The isotropic tube is therefore only the better arithmetic constraint family.

The decisive mutation is a topologically trivial diagonal field with no pair
of cores.  All commutators vanish and it passes the same three pilot gates,
including a positive `sigma=0.161575` and 1.8% reaction/curve mismatch.  The
tested slope is therefore an imposed tube-length cost, not evidence of
topological string tension.  In addition, the moving penalty contributes
13.6% of the N=16 fitted slope on fixed boundary cells (falling below 0.3% on
the other box/finer-grid probes), another failed common-problem check.

At fixed `h=3`, growing the box from `N=16,L=48` to `N=20,L=60` changes
`sigma` from `0.167257` to `0.164777`, a `1.48%` shift that passes the 10%
box gate.  The aggregate record keeps this separate from the h ladder.

![string-tension pilot](../plots/m5_string_tension_pilot.png)

## 4. Cornell comparison boundary

A code-unit slope converts as

```text
sigma[GeV/fm] = sigma_code * E0[GeV/code energy] / ell0[fm/code length].
```

Both `E0` and `ell0` must be calibrated from this same T2 functional,
normalization, parameter point and state family, with covariance propagated.
The repository's existing physical calibration uses a different functional;
importing it here would manufacture the requested answer.  Therefore the
Cornell approximately 1 GeV/fm value remains a comparator, not an output.

## 5. Interpretation

This contribution supplies a reusable constrained-minimum/reaction derivative
implementation and, more importantly, falsifies its first physical reading.
It establishes a positive, nearly linear **constraint cost** on the tested
grids.  It does **not** establish force between two located cores or an
instrument-grade continuum string tension.  The no-core counterexample,
continuum-axis obstruction, changing h-constraint, boundary contribution,
kappa shift and support shift each block that promotion independently.

The next decisive calculation must first locate and constrain two cores while
leaving the would-be string free, use their measured post-relax separation,
and reject the no-core control.  It must also use an azimuth-independent axis
limit, a fixed physical constraint across h, a scaled stopping rule, and a
negligible fixed-shell penalty.  Only after kappa/support convergence and a
same-functional energy/length calibration can a code-unit slope be compared
with Cornell in GeV/fm.

## 6. Not computed

| Item | Why |
| --- | --- |
| Inter-core force curve | no post-relax core positions or measured separation are stored |
| Topological attribution | the neutral no-core counterexample passes every original pilot gate |
| Smooth continuum pair | the finite-tanh target retains an azimuth-dependent axis limit |
| Constraint-independent sigma | kappa and support mutations fail the 10% gate |
| Multiple candidate branch initializations | this pilot compares the two preregistered constraint families only |
| Continuum extrapolation | the constraint and stopping rule change with h |
| Cornell GeV/fm value | same-functional `E0/ell0` bridge is absent |
| Unconstrained separated-pair equilibrium | existing M5.21.4 descent merges the same-charge pair |

## 7. Independent adversarial audit

The no-import audit reconstructs the T2/symmetric and penalty gradients,
five-point reaction, every stored Cornell-form fit, nonparametric energy/
reaction agreement, h/kappa/support/box comparisons, the continuum-axis
limit, fixed-shell contribution, and a neutral commuting counterexample.

- `CONFIRMED`: physical and penalty gradients; five-point differentiation;
  stored fit arithmetic and fixed-h box result.
- `REFUTED`: a smooth continuum target; a measured force between located
  cores; a support/kappa/grid-stable tension.
- `QUALIFIED`: the declared absolute stationarity stop and usefulness as a
  disclosed constrained-tube cost experiment.

The verdict is mutation-sensitive: if the failed interpretation gates are
artificially promoted, the audit's targeted consistency check fails.  The
complete future repair list is stored in `m5_string_tension_audit.json`.

## 8. Reproduction

The complete command matrix is recorded in each JSON's `config`.  The primary
drivers are

```bash
python3 openwave/xperiments/m5_liquid_crystal/research/scripts/m5_string_tension_pilot.py --n 24 --box 48 --iterations 1200 --f-tol 1e-4 --kappa 1 --constraint-mode tube --tag tube_k1
python3 openwave/xperiments/m5_liquid_crystal/research/scripts/m5_string_tension_analyze.py
python3 openwave/xperiments/m5_liquid_crystal/research/scripts/m5_string_tension_audit.py
```

The aggregate analyzer intentionally exits nonzero while any promotion gate
fails; its JSON and plot are still the durable instrument result.
