# M13.4.2 Method Note: Prospective Fresh-Arm 5D Parent `P282` $`U(2)`$ YM+CS Pair Annihilation & Clean-Room Spatial-Operator Audit

> Task specification: [`../tasks/m13_4_2_task_details.md`](../tasks/m13_4_2_task_details.md) (pre-registered & merged at PR [#854](https://github.com/openwave-labs/openwave/pull/854)). Target criterion: [`MODELS.md`](../../../../../MODELS.md) **Row 8 (Antimatter + annihilation)** on active candidate pin `vantasnerdan/emergence@v0.2.1` (`5f409928a37a2bb99b100a798d293ae198895e66`, zero new strong couplings).
>
> **Frozen pre-execution solver pin (zero prior `A_fast` runs):** `vantasnerdan/emergence` tag `openwave-m13-4-2-pin` (`3c366006e16cd66291f6d527e7abe83312a74e6e`).
>
> **Permanent raw archive (zero solver or replay edits, zero supplemental reruns):** `vantasnerdan/emergence` branch `collab/openwave-m13-4-2-p282`, tag `openwave-m13-4-2-archive` (commit `1667926e2b13974bfb95d6350e074def7c66925d`, annotated tag object `e6ec240ee8adf971a37f85dfdf4cd1234ff48080`).
>
> **Headline frozen registered verdict (untouched [`../scripts/m13_4_2_replay.py`](../scripts/m13_4_2_replay.py)):** **`PRIORITY 2: AUDIT CONFLICT — UNRESOLVED`** (`G1 = True, G2 = True, G3 = False, G4 = True, G6 = False`). Submitted for Row 8 maintainer review; `MODELS.md` untouched.

---

## 1. Headline Registered Verdict & Summary of Findings

`M13.4.2` executed the pre-registered 4-run prospective fresh arm **`A_fast`** ($`v = \pm 0.30`$, $`d_0 = 1.30\ f_\pi^{-1}`$, novel on both speed and separation) strictly on the frozen pre-execution solver commit `3c366006e16cd66291f6d527e7abe83312a74e6e` on NVIDIA A100-SXM4-40GB (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, strict RFC-8259 JSONs verified byte-for-byte against [`../data/m13_4_2_receipt.json`](../data/m13_4_2_receipt.json)). No code, grid, time step, flux definition, taper half-width, or gate limit was altered after merge of `#854`, and no supplemental reruns were performed.

Replaying the completed 4-run gzipped archive with the exact untouched frozen verifier [`../scripts/m13_4_2_replay.py`](../scripts/m13_4_2_replay.py) reproduces [`../data/m13_4_2_summary.json`](../data/m13_4_2_summary.json) bit-for-bit with **`Verdict (Priority 2): AUDIT CONFLICT — UNRESOLVED`**:

```text
Verdict (Priority 2): AUDIT CONFLICT — UNRESOLVED
Gates: {'G1': True, 'G2': True, 'G3': False, 'G4': True, 'G6': False}
  G3_physical: ['R1_A_fast:kk_share_below_060(0.5829870693146798)']
  G6: [
    'G6_A_fast:bal1_var_fail(1.338e-03>=1.0e-03)',
    'G6_A_fast:bal2_var_fail(1.313e-03>=1.0e-03)',
    'G6_vs_R1_max_e_ratio_opposite_side(R1=0.0205,G6=0.1207)',
    'G6_vs_R1_kk_opposite_side'
  ]
```

**Converged fine-grid physics vs. coarse/audit misses:**
1. **Fine primary `R2_A_fast` (`360 × 720 × 24`, $`\Delta t = 0.0025`$, $`T = 10.0`$) and $`\Delta t/2`$ prefix `dt2_A_fast` (`360 × 720 × 24`, $`\Delta t = 0.00125`$, $`T = 5.0`$) satisfy every frozen integrity, convergence, and physical annihilation-to-radiation limit of `#854`:** on `R2_A_fast`, the pair captures at $`t_{0.70} = 1.01095`$, unwinds at $`t_{\mathrm{ann}} = 4.55`$, transfers $`\Delta Q_{\mathrm{mid}} = +0.99986`$ across $`z = 0`$ with negligible outer leakage $`\Delta Q_{\mathrm{outer}} = +1.26\times 10^{-5}`$ (half-ball balance $`5.00\times 10^{-7}`$), fades to $`H_{\chi_1}(T)/H_0 = 0.00677 \lt 0.15`$ and $`\max e(T)/\max e(0) = 0.01722 \lt 0.10`$ with trivial final half-degrees $`(0, 0)`$ ($`\min_{z=0} = 1.99996 \ge 0.15`$), radiates $`W_2^{\mathrm{var}}(T)/H_0 = 0.98645 \ge 0.65`$ ($`W_{2,\mathrm{win}}^{\mathrm{step}}/H_0 = 0.71527 \ge 0.25`$), carries **`60.502% >= 60%`** verified pion + massive vector KK radiation (massless singlet $`\theta`$ `3.022%`, Parseval residuals $`7.25\times 10^{-17}`$ and $`2.90\times 10^{-16}`$), and holds dual-shell full-action $`P_{\mathrm{var}}`$ balances `3.835e-4 / 4.605e-4 < 5.0e-4` and `postG = 9.82e-12 < 1e-8`. Halving $`\Delta t`$ on `dt2_A_fast` drops $`P_{\mathrm{var}}`$ balances by $`42\times / 46\times`$ to `9.080e-6 / 9.968e-6` ($`O(\Delta t^4)`$ `RKMK4` scaling), matches `R2` at $`t = 5.0`$ to $`\lvert\Delta(H_{\chi_1}/H_0)\rvert = 1.59\times 10^{-4}`$ and $`\lvert\Delta(W_2/H_0)\rvert = 5.79\times 10^{-5}`$, and matches $`t_{0.70}`$ to 9 significant digits (`1.010948596` vs `1.010948595`).
2. **Primary `G1`, `G2`, and `G4` all pass (`True`), while `G3` fails on coarse `R1_A_fast` alone and `G6` fails on three code-verified items:** all three root causes are isolated directly from the frozen solver code and raw records in § 2 below.
3. **Slice 1 wall-clock stop disclosure under `#854` rule 2:** `R1_A_fast` and `R2_A_fast` completed in Slice 1 (`m13-4-2-a100`), whereas `dt2_A_fast` reached step `2000/4000` ($`t = 2.50`$, zero numerical faults) when the user-configured `--wall-seconds 14400` GCE wall-clock cap expired, and was restarted from step `0` alongside `G6_A_fast` in Slice 2 (`m13-4-2-a100-r2`) on the identical frozen pin `3c366006` preserving `pre_exec`, `R1_A_fast`, and `R2_A_fast` untouched. Per the `#854` Deviations Log reading of "Spot preemption", if that user wall-cap stop were read under rule 2 as terminating Attempt 1 prior to `dt2_A_fast` completion, Attempt 1 would score **Priority 1 (`INCONCLUSIVE — NUMERICS`)** on missing `dt2_A_fast`, whereas the completed 4-run archive scores **Priority 2 (`AUDIT CONFLICT — UNRESOLVED`)**. Full verified UTC timestamps appear in § 5.

![M13.4.2 prospective A_fast summary: core fade and outward shell work, dual-shell P_var balances, midplane cancellation and peak density ratio, and Hann-windowed KK spectral budget](../plots/m13_4_2_summary.png)

---

## 2. Code-Verified Root Causes of the Five Frozen Replay Failure Strings

Every failure string emitted by `m13_4_2_replay.py` maps to an exact numerical or discretization mechanism verified in the frozen `3c366006` source:

1. **Coarse-grid `R1_A_fast` KK share below `0.60` (`R1_A_fast:kk_share_below_060(0.5829870693146798)` and `G6_vs_R1_kk_opposite_side`):**
   - On coarse `R1_A_fast` (`288 × 576 × 24`, $`h = 0.109375`$), the individually verified pion + massive vector KK share is `0.582987` (`58.30%`, `0.01701` below the `60.0%` `G3(c)` floor), while resolved-basis power is `3.0193 / 4.4249 = 68.23%` and singlet $`\theta`$ share is `3.22%`.
   - Refining the spatial grid to `R2_A_fast` (`360 × 720 × 24`, $`h = 0.0875`$) raises the verified KK share by `+0.02204` (`+2.20` percentage points, well within `G4`'s `0.05` refinement tolerance) to **`0.605023` (`60.50% >= 60%`)**.
   - Independently, clean-room `G6_A_fast` (`288 × 576 × 24`) yields **`0.607025` (`60.70% >= 60%`)**, agreeing with `R1_A_fast` within `0.02404 <= 0.05` quantitatively but sitting on the opposite side of the `0.60` threshold, which triggers `G6_vs_R1_kk_opposite_side`.
2. **Clean-room 2nd-order Verlet–Midpoint–CS `G6_A_fast` $`P_{\mathrm{var}}`$ balance miss (`G6_A_fast:bal1_var_fail(1.338e-03>=1.0e-03)` and `G6_A_fast:bal2_var_fail(1.313e-03>=1.0e-03)`):**
   - `G6_A_fast` uses the pre-pinned 2nd-order staggered Verlet–Midpoint–CS integrator at fixed `native_dt_fpi = 0.0025` (`verlet_order = 2.0006` in `g6_audit.json`, continuous-time `var_energy_work_err = 1.30e-13`, `gauss_conservation_err = 1.22e-12`).
   - At the faster `A_fast` impact speed ($`v = \pm 0.30`$ vs. `A_close` $`v = \pm 0.25`$, where `84×168` calibration gave `bal1/bal2 = 3.00e-4 / 2.67e-4`), the $`O(\Delta t^2)`$ time-truncation error plus midpoint-CS projection work (`W_proj_evol/H0 = 3.72e-4` vs. Primary `R1` `1.72e-6`) reaches `bal1_var = 1.3384e-3` and `bal2_var = 1.3125e-3`, exceeding the tightened `1.0e-3` limit by `34%` and `31%`. By contrast, Primary's 4th-order `RKMK4` holds `2.923e-4 / 3.497e-4` on `R1`, `3.835e-4 / 4.605e-4` on `R2`, and `9.080e-6 / 9.968e-6` on `dt2`.
3. **Clean-room `G6_A_fast` peak energy density ratio opposite side (`G6_vs_R1_max_e_ratio_opposite_side(R1=0.0205,G6=0.1207)`):**
   - Although `G6_A_fast`'s integrated core energy fades deeply to $`H_{\chi_1}(T)/H_0 = 0.01133 \ll 0.15`$ (matching Primary `R1 = 0.00751` and `R2 = 0.00677` within `0.00383 << 0.05`), its pointwise peak density ratio reads `max_e_chi1(T)/max_e_chi1(0) = 0.172127 / 1.426648 = 0.12065 >= 0.10`, whereas Primary reads `0.018811 / 0.919638 = 0.02046` (`R1`) and `0.015896 / 0.922901 = 0.01722` (`R2`).
   - Source inspection of `3c366006` isolates the exact estimator difference:
     * **Primary** (`collab/openwave_m13_4_2/m13_4b_observables.py:98–109, 360, 1488`) computes a **cell-centered** density `e_tot_2d = E_cell / area_c` on dual cell `(ir, iz)` with midpoint radius `rm = (ir + 0.5) * h` and cylindrical volume `area_c = 2 * pi * rm * h^2` (`pi * h^3` at `ir = 0`), splitting interior edge/face contributions evenly across adjacent cells.
     * **Clean-room `G6`** (`collab/openwave_m13_4_2/m13_4_2_g6_indep.py:953, 1429–1431` and `m13_4_2_g6_kernels.cu:2539–2597`) computes a **vertex-centered** density `e2d_vol[ij] = H_col / (2 * pi * wrV[i] * wzV[j])` at every vertex `0 <= i < Nr, 0 < j < Nz` **including the symmetry axis `i = 0`**, where `wrV[0] = h^2 / 8` gives volume `pi * h^3 / 4` ($`4\times`$ smaller than Primary's `ir = 0` cell) while `H_col` at `i = 0` assigns 100% of the forward radial-edge and plaquette terms (`wrE[0] = h^2 / 2`, `wirE[0] = 2.0`) to vertex `i = 0` rather than splitting them with `i = 1`. This axis-cell denominator inflates `e2d_vol[0, j]` both at $`t = 0`$ (`1.4266` vs. Primary `0.9196`) and in late radiation ripples along the axis at $`t = 10`$ (`0.1721` vs. Primary `0.0188`), pushing `G6` above `0.10` while the integrated core energy `H_chi1/H0 = 0.01133` remains in close agreement with Primary.

---

## 3. Complete Quantitative Results, `P_band` Balances & Full `G6` Charge/Topology Accounting

### 3.1 Pre-Execution Verification (`pre_exec.json` & `g6_audit.json`)

Both pre-execution verification artifacts executed on the A100 directly on `3c366006` and pass every frozen numeric bound of `G1` and `G6`:

| Artifact | Key Verification Checks (Exact Recorded Values from Archive) | Frozen Limit | Status |
| --- | --- | --- | --- |
| **`pre_exec.json`** (Primary `RKMK4`) | Pure-gauge: `e = 5.845e-14`, `S = 3.600e-17`, `P_var = 1.388e-17`, `Q = 5.585e-18`; static `A_fast` face BCs: `0.0 / 0.0`; unprojected `RKMK4` order: Gauss `4.0066` (fine `5.248e-9`), energy `4.1840` (fine `6.770e-11`); continuous full-action `var_energy_work_err = 1.464e-10`; static `R1` single core: `Q_dP = 1.00000000`, `Q_FF = 0.99162550`, `B_U = 1`; runnable `P_var` sensitivity mutation (`84×168×24` `A_close`): baseline `bal1/bal2 = 3.249e-5 / 3.318e-5`, `noang_mut = 0.2170 / 0.1882`, `pde_damp_mut = 0.2061 / 0.2286` | `G1` pre-exec bounds | **PASS** |
| **`g6_audit.json`** (Clean-room `G6`) | `native_dt_fpi = 0.0025`, `solver_family = g6_indep_2x2_su2_verlet_midpoint_cs`, `verlet_order = 2.00058`; pure-gauge: `e = 2.274e-13`, `S = 7.105e-15`, `P_var = 5.773e-15`, `Q = 1.318e-16`; `action_fd_deriv_rel_err = 5.881e-10`; `gauss_conservation_err = 1.221e-12`; `var_energy_work_err = 1.302e-13`; `stokes_flux_err = 1.992e-13`; `parseval_unit_err = 2.622e-16`; face BCs: `1.022e-16` (`-Y`) / `6.687e-11` (`+Y`); `init_H0_cigar = 6.1253864379`, `final_HT_cigar = 6.1243440855`, `init_Q_dP = 4.81e-17`, `final_Q_dP = -3.51e-17`, `B_U = 0 -> 0` | `G6` unit-test & parity bounds | **PASS** |

### 3.2 All Four Registered `A_fast` Runs (Exact Reduction from Raw JSONs, Including `#854` `P_band` Balances)

Per `#854` review requests, the table below reports **both** the gated full-action $`P_{\mathrm{var}}`$ dual-shell balances and the non-gated cell-band $`P_{\mathrm{band}}`$ balance at $`r_2 = 1.90\ f_\pi^{-1}`$ across all four runs (verified against `per_step_extrema['max_balance_r2_band']` on `R1`/`R2`/`dt2` and recomputed identically from `step_series['P2_band']` with cigar-time step $`\Delta t_{\mathrm{cig}} = \Delta t_{f_\pi}/f`$ on `G6_A_fast`, where `max_balance_r2_band` is not stored in `per_step_extrema`):

| Metric | `R1_A_fast` (`288×576×24`) | `R2_A_fast` (`360×720×24`) | `dt2_A_fast` (`360×720×24`, $`T=5`$) | `G6_A_fast` (`288×576×24`, Verlet) | Frozen Limit (`#854`) |
| --- | --- | --- | --- | --- | --- |
| $`\Delta t`$ ($`f_\pi^{-1}`$) / Steps / Wall (s) | `0.0025` / `4000` / `3940.2` | `0.0025` / `4000` / `6884.6` | `0.00125` / `4000` / `5544.6` | `0.0025` / `4000` / `2126.3` | Exact grid/step pin |
| Initial $`H_0`$ (cigar) / $`H_{\chi_2}(0)/H_0`$ | `6.1268343579` / `0.999834` | `6.1284254371` / `0.999834` | `6.1284254371` / `0.999834` | `6.1253864379` / `0.999841` | $`H_{\chi_2}(0)/H_0 \ge 0.98`$ |
| Initial half-charges $`(Q_L, Q_R)`$ | `(+0.999904, -0.999904)` | `(+0.999904, -0.999904)` | `(+0.999904, -0.999904)` | `(+0.999904, -0.999904)` | Within `0.02` of `(+1, -1)` |
| Final core energy $`H_{\chi_1}(T)/H_0`$ | `0.007506` | **`0.006770`** (`t=5`: `0.135769`) | `0.135928` (`t=5`) | `0.011335` | $`\lt 0.15`$ (`T=10`) |
| Peak density ratio $`\max e(T)/\max e(0)`$ | `0.020455` (`0.9196 -> 0.0188`) | **`0.017224`** (`0.9229 -> 0.0159`) | `0.078874` (`t=5`) | **`0.120652`** (`1.4266 -> 0.1721`, **FAIL**) | $`\lt 0.10`$ (`T=10`) |
| Outward work $`W_2^{\mathrm{var}}(T)/H_0`$ (`P_band`) | `0.985337` (`0.972464`) | **`0.986448`** (`0.976105`; `t=5`: `0.702564`) | `0.702622` (`0.697062`, `t=5`) | `0.979248` (`0.980760`) | $`\ge 0.65`$ (`T=10`) |
| Dual-shell $`P_{\mathrm{var}}`$ `bal1 / bal2` | `2.923e-4 / 3.497e-4` | **`3.835e-4 / 4.605e-4`** | **`9.080e-6 / 9.968e-6`** | **`1.338e-3 / 1.313e-3`** (**FAIL**) | $`\lt 10^{-3}`$ (`R1`/`G6`), $`\lt 5\times 10^{-4}`$ (`R2`/`dt2`) |
| Cell-band $`P_{\mathrm{band}}`$ `bal2_band` (un-gated `#854` report) | `1.322e-2` (`bal1`: `1.305e-2`) | `1.080e-2` (`bal1`: `1.048e-2`) | `5.570e-3` (`bal1`: `8.114e-3`) | `1.351e-3` (recomputed at $`\Delta t_{\mathrm{cig}}`$) | Reported (not gated) |
| Inbound shell work $`W_{2,\mathrm{in}}(T)/H_0`$ | `1.356e-4` | `1.361e-4` | `1.361e-4` | `1.361e-4` | $`\lt 0.02`$ |
| Max `postG` / $`W_{\mathrm{proj}}^{\mathrm{evol}}/H_0`$ | `8.77e-12` / `1.721e-6` | `9.82e-12` / `1.373e-6` | `5.29e-13` / `8.252e-8` | `1.00e-11` / `3.721e-4` | $`\lt 10^{-8}`$ / $`\lt 10^{-3}`$ |
| Max Nyquist tail `high_k` / min core width ($`4h`$) | `4.661e-4` / `0.5301` (`0.4375`) | `2.238e-4` / `0.5314` (`0.3500`) | `2.241e-4` / `0.5314` (`0.3500`) | `6.914e-4` / `0.5281` (`0.4375`) | $`\lt 0.02`$ / $`\ge 4h`$ |
| Capture $`t_{0.70}`$ / Unwinding $`t_{\mathrm{ann}}`$ | `1.011484` / `4.60` | **`1.010949` / `4.55`** | `1.010949` / `None` (`T=5`) | `1.011437` / `4.65` | Matched status, $`\Delta t_{\mathrm{ann}} \le 0.25`$ |
| Midplane $`\Delta Q_{\mathrm{mid}}`$ / Outer $`\Delta Q_{\mathrm{outer}}`$ | `+0.999893` / `-1.52e-5` | **`+0.999863`** / `+1.26e-5` | `+0.998495` / `+1.04e-3` (`t=5`) | **`+0.999773`** / **`-2.20e-6`** | Within `0.05` of `1` / $`\le 0.02`$ |
| Half-ball balance / max $`\lvert Q_{dP}\rvert`$, $`\lvert Q_{F\wedge F}\rvert`$, $`B_U`$ | `6.20e-7` / `8.36e-16`, `1.15e-5`, `0` | `5.00e-7` / `1.23e-15`, `4.76e-6`, `0` | `8.73e-8` / `8.57e-16`, `4.76e-6`, `0` | **`1.05e-4` / `6.71e-16`, `5.24e-6`, `0`** | $`\le 0.02`$, $`B_U \equiv 0`$ all snaps |
| Post-fade $`\min_{z=0}`$ antipode / `half_deg(T)` | `1.999954` / `(0, 0)` | **`1.999957` / `(0, 0)`** | `1.999701` / `(0, 0)` (`t=5`) | **`1.999956` / `(0, 0)`** | $`\ge 0.15`$ / `(0, 0)` |
| Windowed flux $`W_{2,\mathrm{win}}^{\mathrm{step}}/H_0`$ (`[1.5, 9.5]`) | `0.722217` | **`0.715266`** | Inapplicable (`null`) | `0.723419` | $`\ge 0.25`$ |
| Verified pion + vector KK share / Singlet $`\theta`$ | **`58.299%`** (**FAIL**) / `3.221%` | **`60.502%`** (**PASS**) / `3.022%` | Inapplicable (`null`) | **`60.702%`** (**PASS**, opp. side vs `R1`) / `3.027%` | $`\ge 60.0\%`$ |
| Parseval (i) / Closure (ii) residuals | `1.45e-16` / `2.90e-16` | `7.25e-17` / `2.90e-16` | Inapplicable | `7.25e-17` / `4.35e-16` | $`\lt 10^{-10}`$ / $`\lt 10^{-3}`$ |

### 3.3 Refinement (`R1 -> R2`), Timestep (`R2 -> dt2`), and Cross-Solver (`G6` vs `R1`) Comparisons

- **`R1 -> R2` spatial refinement (`G4` PASS):** $`\lvert\Delta t_{\mathrm{ann}}\rvert = 0.05 \le 0.25`$, $`\lvert\Delta(W_2/H_0)\rvert = 0.00111 \le 0.05`$, $`\lvert\Delta(H_{\chi_1}/H_0)\rvert = 0.00074 \le 0.05`$, $`\lvert\Delta(\mathrm{KK\ share})\rvert = 0.02204 \le 0.05`$, and `high_k` shrinks by $`2.08\times`$ (`4.661e-4 -> 2.238e-4`).
- **`R2 -> dt2` timestep halving on $`[0, 5.0]`$ (`G4` PASS):** $`\lvert\Delta(W_2(5)/H_0)\rvert = 5.79\times 10^{-5} \le 0.02`$, $`\lvert\Delta(H_{\chi_1}(5)/H_0)\rvert = 1.59\times 10^{-4} \le 0.02`$, $`W_{\mathrm{proj}}^{\mathrm{evol}}(5)/H_0`$ drops $`16.6\times`$ (`1.373e-6 -> 8.252e-8`), `bal1_var / bal2_var` drop $`42\times / 46\times`$ (`3.835e-4 -> 9.080e-6`, `4.605e-4 -> 9.968e-6`), and $`t_{\mathrm{ann}}^{R2} = 4.55 \gt 4.25`$ so `dt2` is not required to complete the `0.50` persistence window by $`T = 5.0`$.
- **`G6` vs `R1` independent spatial-operator comparison (`G6` FAIL on 3 causes above, quantitative agreement on every global metric):** $`\lvert\Delta t_{\mathrm{ann}}\rvert = 0.05 \le 0.25`$, $`\lvert\Delta(W_2/H_0)\rvert = 0.00609 \le 0.05`$, $`\lvert\Delta(H_{\chi_1}/H_0)\rvert = 0.00383 \le 0.05`$, $`\lvert\Delta(W_{2,\mathrm{win}}/H_0)\rvert = 0.00120 \le 0.05`$, $`\lvert\Delta(\mathrm{KK\ share})\rvert = 0.02404 \le 0.05`$, $`\lvert\Delta(\Delta Q_{\mathrm{mid}})\rvert = 0.00012 \le 0.05`$, and $`\lvert\Delta(\Delta Q_{\mathrm{outer}})\rvert = 1.30\times 10^{-5} \le 0.02`$. On `G6_A_fast`, all global triple charges vanish across all `201` snapshots ($`\max\lvert Q_{dP}\rvert = 6.71\times 10^{-16}`$, $`\max\lvert Q_{F\wedge F}\rvert = 5.24\times 10^{-6}`$, $`B_U(t) \equiv 0`$), midplane transfer reaches `dQ_mid = +0.999773` with `dQ_outer = -2.205e-6` and `half_ball_bal = 1.048e-4`, post-fade antipode margin is `1.999956 >= 0.15`, and final half-degrees are `(0, 0)`.

---

## 4. Archive Manifest & Byte-Exact SHA-256 Receipt

All six scored JSON artifacts (with the four raw dynamical records stored as `.json.gz` in `results/m13_4_2/raw/` on `vantasnerdan/emergence` tag `openwave-m13-4-2-archive`, commit `1667926e2b13974bfb95d6350e074def7c66925d`) match [`../data/m13_4_2_receipt.json`](../data/m13_4_2_receipt.json) (`commit_pin = 3c366006e16cd66291f6d527e7abe83312a74e6e`) on both decompressed byte count and SHA-256 digest:

| Archive Relative Path | Decompressed Bytes | Gzipped Bytes (Archive) | Exact Decompressed SHA-256 (`m13_4_2_receipt.json`) |
| --- | --- | --- | --- |
| `pre_exec.json` | `1,470` | `1,470` (uncompressed) | `99dbfc5a9de83ee354a94056a34b438b0820850e3e6510bd49d217cae988f678` |
| `g6_audit.json` | `1,306` | `1,306` (uncompressed) | `397051a0f73ebcc9f2fee04d263cb6cd1f3edd2c2f0d8578578b9ccf3e5a5ac1` |
| `raw/R1_A_fast.json.gz` | `76,443,622` | `32,428,080` (`30.93 MB`) | `4aa686aabf06cf5a7afdcf244fbd06b9effff471a12f01f6f82acf026f9489f5` |
| `raw/R2_A_fast.json.gz` | `76,522,748` | `32,461,322` (`30.96 MB`) | `8086ba01a5ee6095c205fb5672d84a139562691162e835331d2a861bde11eebf` |
| `raw/dt2_A_fast.json.gz` | `522,107` | `215,584` (`0.21 MB`) | `b69ea5240c230e236d11d461e621224bb3c629e8015ad6f83684a5459375cb13` |
| `raw/G6_A_fast.json.gz` | `79,899,371` | `32,753,925` (`31.24 MB`) | `432893ccaeb02e7afc4e3e9a8f77924110e8f5eb1c419010c160ddd7e577b581` |

---

## 5. Complete UTC Launch, Stop & Resume Provenance Ledger (`#854` Rule 2 Disclosure)

Both GCE Spot A100-SXM4-40GB slices (`us-central1-a`) ran strictly on the frozen commit pin `3c366006e16cd66291f6d527e7abe83312a74e6e` with `RELEASE_M13_4_2=YES` and zero code or parameter modifications:

| Slice / VM | Event (UTC, 2026-12-28) | Exact Recorded Outcome & Provenance |
| --- | --- | --- |
| **Slice 1** (`m13-4-2-a100`, `--wall-seconds 14400`) | `00:46:14Z` -> `00:47:13Z` | VM provisioned & job started on pinned commit `3c366006` |
| Slice 1 | `00:59:51Z` | `pre_exec.json` completed and synced to remote storage |
| Slice 1 | `02:05:36Z` | `R1_A_fast.json` completed (`3940.2 s`, `resumed_from_step = null`) and synced |
| Slice 1 | `04:00:28Z` | `R2_A_fast.json` completed (`6884.6 s`, `resumed_from_step = null`) and synced |
| Slice 1 | `04:00:28Z` -> `04:46:34Z` | `dt2_A_fast` reached step `2000/4000` ($`t = 2.50`$, `H1/H0 = 0.9999`, `bal1 = 2.29e-6`, `bal2 = 2.31e-6`, `postG = 5.3e-13`, local checkpoints saved at steps `1000` and `2000`, zero numerical faults) when the user-configured `--wall-seconds 14400` wall-clock cap terminated the job (not a cloud Spot reclaim); VM deleted `04:47:38Z` |
| **Slice 2** (`m13-4-2-a100-r2`, `--wall-seconds 14400`) | `04:48:30Z` -> `04:49:32Z` | VM provisioned & started on identical commit `3c366006`; pulled Slice 1 `pre_exec.json`, `R1_A_fast.json`, and `R2_A_fast.json` (`[RESUME PRESERVE]`, untouched byte-for-byte) |
| Slice 2 | `04:49:32Z` -> `06:26:33Z` | `dt2_A_fast` restarted from step `0` (`resumed_from_step = null`, as Slice 1's local `dt2_A_fast.pkl` checkpoint had not synced before wall-cap stop) and completed (`5544.6 s`, `4000` steps) |
| Slice 2 | `06:26:33Z` -> `07:03:13Z` | `G6_A_fast` + `g6_audit.json` completed uninterrupted (`2126.3 s`, `4000` steps) |
| Slice 2 | `07:03:13Z` -> `07:09:46Z` | Receipt built, untouched frozen replay executed (`Priority 2`), final artifacts synced `07:08:49Z`, job exited `0` at `07:08:51Z`, VM deleted `07:09:46Z` |

**Explicit `#854` registered-attempt rule 2 disclosure:** The `#854` Deviations Log records the maintainers' reading of "Spot preemption" as a stop of the Spot instance by the cloud platform (reclaim or rollover), with any other stop falling under rule 2. Because Slice 1 ended on the user-configured `--wall-seconds 14400` GCE wall-clock cap during `dt2_A_fast` (at step `2000/4000`, with zero numerical faults) rather than a cloud Spot reclaim, reviewers applying that strict reading may classify Slice 1 as an unfinished Attempt 1 scoring **Priority 1 (`INCONCLUSIVE — NUMERICS`)** on missing `dt2_A_fast`, while the completed 4-run archive on the identical frozen pin `3c366006` (preserving Slice 1's `R1_A_fast` and `R2_A_fast` verbatim) scores **Priority 2 (`AUDIT CONFLICT — UNRESOLVED`)**. Both readings are reported transparently here with zero supplemental reruns and zero post-execution edits.

---

## 6. Standalone Hardened Replay & Reproduction Commands

1. **Run all `42/42` pre-registered mutation fixtures (untouched [`../scripts/m13_4_2_replay.py`](../scripts/m13_4_2_replay.py), zero external data):**

   ```bash
   python3 openwave/xperiments/m13_emergence/research/scripts/m13_4_2_replay.py --run-fixtures
   ```

2. **Reproduce the exact Priority 2 verdict and SHA-256 receipt check from the permanent `openwave-m13-4-2-archive` tag (`1667926e`):**

   ```bash
   git clone --branch collab/openwave-m13-4-2-p282 --single-branch https://github.com/vantasnerdan/emergence.git emergence_m13_4_2
   git -C emergence_m13_4_2 checkout --detach 1667926e2b13974bfb95d6350e074def7c66925d
   python3 openwave/xperiments/m13_emergence/research/scripts/m13_4_2_replay.py \
     --data-dir emergence_m13_4_2/results/m13_4_2 \
     --receipt-json openwave/xperiments/m13_emergence/research/data/m13_4_2_receipt.json \
     --summary-json openwave/xperiments/m13_emergence/research/data/m13_4_2_summary.json
   ```
