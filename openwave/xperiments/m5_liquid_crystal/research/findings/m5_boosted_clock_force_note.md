# M5 boosted-clock force pilot: controlled construction, failed inverse-square oracle

**Status:** construction diagnostic, not a Newton-limit measurement.  Proposed
scope and gates were registered in
[Discussion #438](https://github.com/openwave-labs/openwave/discussions/438).
No `MODELS.md` row is changed.

## 1. Equations first

The field and static functional are the certified M5.21.3 4-by-4 instrument,
with Lorentz metric

```text
eta = diag(-1, 1, 1, 1)
E_static[M] = E_u[M] + E_V[M].
```

The disclosed M5.21.4 two-core seeds are embedded into that field.  Around
each center `a`, this pilot builds a localized rapidity generator

```text
B_a(x) = b0 tanh(r_a/r_core) exp(-(r_a/r_range)^4) n_a.K.
```

Because local boosts need not commute, no composition is silently selected.
The preregistered primary construction and two ordered probes are

```text
Q_sum = exp(B_1 + B_2),
Q_12  = exp(B_1) exp(B_2),
Q_21  = exp(B_2) exp(B_1),
M_dressed = Q M_base Q^T.
```

`Q_sum` is core-swap symmetric.  Every construction is checked pointwise for
`Q^T eta Q = eta`; none is asserted to be the model owner's canonical
two-mass state.

For two localized clock-flow fields `a_1,a_2`, the full inertia matrix is
retained by polarization of the M5.21.3 kinetic functional:

```text
K_ab = 4 h^3 sum_i <[a_a,A_i]_eta,[a_b,A_i]_eta>_eta,
E_J  = E_static + (1/4) J^T K^-1 J.
```

This is load-bearing: replacing it with two diagonal terms would discard
`K_12`.  The pilot uses `J=(j,j)` with `j=0.1`.  Positive definiteness and
conditioning of `K` are checked at every separation.

The matched construction-dependent channel is

```text
U(d) = (E_J,dressed^pair - E_J,base^pair)
       - 2 (E_J,dressed^single - E_J,base^single),
F(d) = -dU/dd.
```

The predeclared inverse-square diagnostics are a stable attractive sign, a
fit `F=-C d^-p` compatible with `p=2`, and a plateau in `-F d^2`.

## 2. Equation-to-code map

| Object | Implementation |
| --- | --- |
| Pair embedding, boost generators and three compositions | `m5_boosted_clock_force_instrument.py` |
| Local clock flows, full 2-by-2 inertia and fixed-J energy | `m5_boosted_clock_force_instrument.py` |
| Separation scan, matched subtraction, force and controls | `m5_boosted_clock_force_pilot.py` |
| Cross-resolution/sector summary and plot | `m5_boosted_clock_force_analyze.py` |
| No-import adversarial reconstruction | `m5_boosted_clock_force_audit.py` |

## 3. Results

The algebraic controls pass on all recorded reads: Lorentz residuals are below
`1e-10`, every inertia matrix is positive definite, the `b=0` channel vanishes,
the `b` and `J` sign mutations are independently even, and the maximum
pairwise composition spread relative to the primary curve is `0.18%`.

The force oracle fails decisively:

| Grid / seed sector | fitted `p` | `-F d^2` CV | all interior forces attractive? |
| --- | ---: | ---: | --- |
| N=16, antipair | 5.12 +/- 2.35 | 2.67 | no |
| N=24, antipair | 15.66, unresolved uncertainty | 3.00 | no |
| N=16, same charge | -1.27 +/- 1.66 | 0.77 | no |

The nominal two-sigma compatibility of the broad N=16 exponent fits is
non-dispositive: their uncertainty gate fails, while the direct sign and
plateau gates fail independently.  The N=24 covariance is unresolved and its
compatibility gate is false.

The spline force changes sign in every scan.  The N=16 to N=24 antipair
interaction curve shifts by `31.9%` in relative L2 and does not move toward a
stable inverse-square plateau; changing the disclosed M5.21.4 seed sector also
materially changes the curve.  The tested ansatz family therefore fails the
preregistered Newton oracle.

![boosted-clock force pilot](../plots/m5_boosted_clock_force_pilot.png)

## 4. Interpretation

This is an ansatz-level two-center construction/falsification instrument, plus
a negative result for the tested family.  It is **not** evidence against every
possible M5 Newton limit: the repository does not yet specify a canonical
covariant two-center, boost-dressed, fixed-J state with two local clock flows.
The next decisive input is that model-owner construction.  Once supplied, the
same force, composition-sensitivity and mutation gates can test it without
changing the oracle.

An observed `1/d^2` shape would also be insufficient by itself, because the
existing electric/topological channel has the same power and the same-charge
sector contains a larger string force.  A future stationary calculation must
report total, eta-time-mixing, and matched dressed-minus-undressed reactions
separately.

## 5. Not computed

| Item | Why |
| --- | --- |
| Model-owner-approved two-center mass state | no canonical construction is present in the repository; requested in Discussion #438 |
| Stationary constrained pair and independent reaction force | this bounded pilot evaluates disclosed analytic seed families |
| Local-clock phase/orbit average | a canonical two-clock state must precede the averaging rule |
| Full h, box, profile and fit-window refinement | refinement was not pursued after the bounded pilot failed; no continuum verdict is claimed |
| Newton constant `G` | no stable attractive inverse-square coefficient was measured |

## 6. Reproduction

```bash
python3 openwave/xperiments/m5_liquid_crystal/research/scripts/m5_boosted_clock_force_pilot.py --n 16 --box 48 --kind anti
python3 openwave/xperiments/m5_liquid_crystal/research/scripts/m5_boosted_clock_force_pilot.py --n 24 --box 48 --kind anti
python3 openwave/xperiments/m5_liquid_crystal/research/scripts/m5_boosted_clock_force_pilot.py --n 16 --box 48 --kind same
python3 openwave/xperiments/m5_liquid_crystal/research/scripts/m5_boosted_clock_force_analyze.py
python3 openwave/xperiments/m5_liquid_crystal/research/scripts/m5_boosted_clock_force_audit.py
```

The pilot and aggregate analyzer intentionally exit nonzero while the Newton
gates fail.  Their JSON and plots are still the durable result.
