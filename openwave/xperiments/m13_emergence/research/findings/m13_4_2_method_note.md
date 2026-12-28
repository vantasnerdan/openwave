# M13.4.2 Method Note: Prospective Fresh-Arm 5D Parent `P282` $`U(2)`$ YM+CS Pair Annihilation & Clean-Room Spatial-Operator Audit

> Task specification: [`../tasks/m13_4_2_task_details.md`](../tasks/m13_4_2_task_details.md) (pre-registered & merged at PR [#854](https://github.com/openwave-labs/openwave/pull/854)). Target criterion: [`MODELS.md`](../../../../../MODELS.md) **Row 8 (Antimatter + annihilation)** on active candidate pin `vantasnerdan/emergence@v0.2.1` (`5f409928a37a2bb99b100a798d293ae198895e66`, zero new strong couplings).
>
> **Frozen pre-execution solver pin (zero prior `A_fast` runs):** `vantasnerdan/emergence` tag `openwave-m13-4-2-pin` (`3c366006e16cd66291f6d527e7abe83312a74e6e`).
>
> **Immutable full archive (zero solver or replay edits, zero retries beyond Slice 2 completion):** `vantasnerdan/emergence` branch `collab/openwave-m13-4-2-p282`, tag `openwave-m13-4-2-archive` (commit `1667926e2b13974bfb95d6350e074def7c66925d`, annotated tag object `e6ec240ee8adf971a37f85dfdf4cd1234ff48080`).
>
> **Registered Attempt 1 verdict (Slice 1 first-attempt view: `pre_exec.json` + `raw/{R1,R2}_A_fast.json.gz` only, per `#854` § 2 rules 2–4 & Deviations Log; summary [`../data/m13_4_2_pass1_summary.json`](../data/m13_4_2_pass1_summary.json)):** **`PRIORITY 1: INCONCLUSIVE — NUMERICS`** (`G1 = False [missing_primary_run:dt2_A_fast]`, `G2 = True`, `G3 = False [R1_A_fast:kk_share_below_060]`, `G4 = True` [absent `dt2` comparison not executed], `G6 = False`).
>
> **Supplemental completed-bundle verdict (all 4 runs + `pre_exec.json` + `g6_audit.json`, receipt [`../data/m13_4_2_receipt.json`](../data/m13_4_2_receipt.json), summary [`../data/m13_4_2_summary.json`](../data/m13_4_2_summary.json)):** **`PRIORITY 2: AUDIT CONFLICT — UNRESOLVED`** (`G1 = True, G2 = True, G3 = False, G4 = True, G6 = False`). Submitted for Row 8 maintainer review; `MODELS.md` untouched.

---

## 1. Registered Attempt 1 Verdict vs. Supplemental Completed-Bundle View

`M13.4.2` executed the pre-registered prospective fresh arm **`A_fast`** ($`v = \pm 0.30`$, $`d_0 = 1.30\ f_\pi^{-1}`$, novel on both speed and separation) strictly on the frozen pre-execution solver commit `3c366006e16cd66291f6d527e7abe83312a74e6e` on NVIDIA A100-SXM4-40GB (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`). No code, grid, time step, flux definition, taper half-width, or gate limit was altered after merge of `#854`, and the frozen verifier [`../scripts/m13_4_2_replay.py`](../scripts/m13_4_2_replay.py) is untouched.

### 1.1 Registered Verdict — Attempt 1 (`Priority 1: INCONCLUSIVE — NUMERICS`)

Under merged `#854` § 2 rules 2–4, § 4, and the `#854` Deviations Log (with no pre-launch objection recorded on that thread), "Spot preemption" is defined as a stop of the Spot instance by the cloud platform (reclaim or rollover), and any other stop falls under rule 2. As documented in the author-reported GCE ledger (§ 5), Slice 1 (`m13-4-2-a100`) completed `pre_exec.json`, `R1_A_fast`, and `R2_A_fast`, then terminated at `dt2_A_fast` step `2000/4000` on the user-configured `--wall-seconds 14400` cap (not a cloud reclaim/rollover), and `dt2_A_fast` was subsequently restarted from step `0` in Slice 2 (`m13-4-2-a100-r2`) alongside `G6_A_fast`. Accordingly, Slice 1 is the scored **Registered Attempt 1** (`pre_exec.json` + `raw/R1_A_fast.json.gz` + `raw/R2_A_fast.json.gz` only, with no completed `dt2_A_fast` or `G6_A_fast`), and its registered verdict is **`Priority 1: INCONCLUSIVE — NUMERICS`**:

```text
Verdict (Priority 1): INCONCLUSIVE — NUMERICS
Gates: {'G1': False, 'G2': True, 'G3': False, 'G4': True, 'G6': False}
  G1: ['missing_primary_run:dt2_A_fast']
  G3_physical: ['R1_A_fast:kk_share_below_060(0.5829870693146798)']
  G6: ['receipt_json_not_provided', 'missing_G6_A_fast', 'g6_audit_missing_or_bad_schema']
```

- **Important gate-flag note:** in this emitted Registered Attempt 1 output ([`../data/m13_4_2_pass1_summary.json`](../data/m13_4_2_pass1_summary.json), SHA-256 `65afc75425e0df556a22107e8353bdb2318722084f625a6299c5e49919d33a41` on NumPy `2.5.5`), `G4 = True` reflects only that the present `R1_A_fast` / `R2_A_fast` single-run and `R1 -> R2` checks passed; it does **not** mean the absent `R2 -> dt2` prefix comparison ran. In addition to `missing_primary_run:dt2_A_fast`, `R1_A_fast` independently misses `G3(c)` at `kk_verified_pos_share = 0.5829870693` (`< 0.60`).

### 1.2 Supplemental Completed-Bundle View (`Priority 2: AUDIT CONFLICT — UNRESOLVED`)

The immutable full archive (`1667926e`, preserving Slice 1 `pre_exec.json`, `R1_A_fast`, and `R2_A_fast` plus Slice 2 `dt2_A_fast`, `G6_A_fast`, and `g6_audit.json`, verified byte-for-byte by [`../data/m13_4_2_receipt.json`](../data/m13_4_2_receipt.json) and [`../data/m13_4_2_summary.json`](../data/m13_4_2_summary.json), SHA-256 `f912de9c00950f5ac0457bc4da47c095a3aefd41f019f3cc766b7afe8e2ab6b6`) is retained strictly as **supplemental evidence** (not as proof of a complete Attempt 1). Replaying the completed 4-run bundle with untouched `m13_4_2_replay.py` emits **`Priority 2: AUDIT CONFLICT — UNRESOLVED`**:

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

**Scope of what each run meets and misses (reported factually without claiming converged positive physics):**
- **`R2_A_fast`** (`360 × 720 × 24`, $`T = 10.0`$): clears every single-run `G1`, `G2`, `G3`, and `G4` inequality (`H1/H0 = 0.00677`, `max_e_ratio = 0.01722`, `W2_var/H0 = 0.98645`, `W2_win/H0 = 0.71527`, `kk_share = 0.60502 >= 0.60`, `bal1/bal2 = 3.835e-4 / 4.605e-4 < 5.0e-4`, `dQ_mid = +0.99986`, `half_deg = (0, 0)`).
- **`dt2_A_fast`** (`360 × 720 × 24`, $`T = 5.0`$, supplemental Slice 2): **prefix-only** (`[0, 5.0]`, `kk_applicable = false`, no KK spectrum or Hann window, no full-horizon `G2`/`G3` test); clears its `G1`/`G4` prefix checks (`bal1/bal2 = 9.080e-6 / 9.968e-6 < 5.0e-4`, `R2 -> dt2` $`t = 5`$ deltas `1.59e-4` on `H1/H0` and `5.79e-5` on `W2/H0`).
- **Observed misses:** `R1_A_fast` misses `G3(c)` (`58.30% < 60%`), so the verified KK share straddles `0.60` across the three `T = 10` runs (`58.30%`, `60.50%`, `60.70%`) and is **not** claimed as converged positive physics. In the supplemental bundle, `G6_A_fast` misses both $`P_{\mathrm{var}}`$ balance limits (`1.338e-3 / 1.313e-3 >= 1.0e-3`), misses the `max_e_chi1` fade limit (`0.1207 >= 0.10`, opposite side vs `R1 = 0.0205`), and sits on the opposite side of `0.60` from `R1` on KK share (`60.70%` vs `58.30%`).

![M13.4.2 prospective A_fast summary: core fade and outward shell work, full-horizon dual-shell P_var balances, midplane cancellation and unclipped peak density ratio, and Hann-windowed KK spectral budget](../plots/m13_4_2_summary.png)

---

## 2. Factual Accounting of the Observed Misses & Unobserved Attribution Limits

We report each observed miss and the relevant verified source definitions directly, without claiming isolated causal attributions where archived outputs do not separate candidate mechanisms:

1. **Coarse `R1_A_fast` KK share below `0.60` (`R1_A_fast:kk_share_below_060(0.5829870693146798)` and `G6_vs_R1_kk_opposite_side`):**
   - Verified pion + massive vector KK share reads `0.582987` (`58.30%`, `0.01701` below `60.0%`) on `R1_A_fast` (`288 × 576 × 24`), `0.605023` (`60.50%`) on `R2_A_fast` (`360 × 720 × 24`, `+0.02204` shift, within `G4`'s `0.05` tolerance), and `0.607025` (`60.70%`) on supplemental `G6_A_fast` (`288 × 576 × 24`, `0.02404` from `R1`, triggering `G6_vs_R1_kk_opposite_side`). Because the three runs straddle the `0.60` boundary, KK share is reported as an unresolved boundary straddle, not converged positive physics.
2. **Supplemental `G6_A_fast` $`P_{\mathrm{var}}`$ balance misses (`G6_A_fast:bal1_var_fail(1.338e-03>=1.0e-03)` and `G6_A_fast:bal2_var_fail(1.313e-03>=1.0e-03)`):**
   - At the pre-pinned `native_dt_fpi = 0.0025`, `G6_A_fast` records `bal1_var = 1.3384e-3` and `bal2_var = 1.3125e-3` (exceeding `1.0e-3` by `34%` and `31%`), alongside `W_proj_evol/H0 = 3.721e-4` (compared to Primary `R1` `1.721e-6`).
   - **Attribution limit:** `m13_4_2_g6_indep.py:1304, 2144` accumulates `W_proj_evol` as the global sum of $`\lvert\Delta T\rvert`$ across the domain (not signed local shell work), and `G6_A_fast` was executed at only one time step (`dt = 0.0025`). The archived record therefore does **not** isolate 2nd-order time-truncation error from projection work or other discretization terms.
3. **Supplemental `G6_A_fast` peak density ratio miss (`G6_vs_R1_max_e_ratio_opposite_side(R1=0.0205,G6=0.1207)`):**
   - `G6_A_fast` records `max_e_chi1(0) = 1.426648`, a transient contact peak of `max_e_chi1 / e0 = 41.468` at $`t = 2.20`$ (vs `20.319` on `R1`, `21.870` on `R2`, and `21.872` on `dt2`, all at $`t = 2.20`$), and `max_e_chi1(T) = 0.172127` (ratio `0.120652 >= 0.10`), while its integrated core energy reads `H_chi1(T)/H0 = 0.011335` (vs `R1 = 0.007506`, `R2 = 0.006770`).
   - **Verified estimator difference and attribution limit:** Primary (`m13_4b_observables.py:98–109, 360, 1488`) computes a cell-centered density `E_cell / (2 * pi * rm * h^2)` at midpoint radius `rm = (ir + 0.5) * h` (`pi * h^3` at `ir = 0`) with interior half-incidence splitting, whereas clean-room `G6` (`m13_4_2_g6_indep.py:953, 1429–1431` and `m13_4_2_g6_kernels.cu:2539–2597`) computes a vertex-centered density `H_col / (2 * pi * wrV[i] * wzV[j])` over `0 <= i < Nr, 0 < j < Nz`, with `wrV[0] = h^2 / 8` (`pi * h^3 / 4`) and forward-shifted edge/plaquette assembly at `i = 0`. However, `m13_4_2_g6_indep.py:1429–1431` archives **only the scalar maximum `max_e_chi1`** (neither `argmax` coordinates nor 3D field snapshots). Consequently, the spatial location of the maximum at $`t = 0`$ and $`t = T`$ and the causal effect of the axis-cell definition on the ratio `e(T)/e(0)` are **unobserved** (notably, a constant site volume denominator would cancel in `e(T)/e(0)` if both maxima occurred at the same site).
   - **Consequence for `G6` final topology fields:** because `G6_A_fast` fails the `max_e_chi1` fade clause (`0.1207 >= 0.10`), its final `min_z0_antipode = 1.999956` and `half_deg(T) = (0, 0)` are **descriptive readings**, not post-fade gate passes.

---

## 3. Complete Quantitative Results, `P_band` Balances & Charge/Topology Accounting

### 3.1 `pre_exec.json` (Registered Attempt 1) & `g6_audit.json` (Supplemental Slice 2, Includes End-of-Run Data)

`pre_exec.json` ran before `R1_A_fast` in Slice 1 and passes every `G1` pre-execution bound. `g6_audit.json` ran in Slice 2 and combines pre-run unit checks with **end-of-run `G6_A_fast` data** (`final_HT_cigar`, `final_Q_dP`, `final_Q_FF`, `final_B_U`, `wall_sec`, `ms_per_step`); it is therefore a combined unit-check and end-of-run audit summary rather than solely a pre-execution artifact:

| Artifact & Scope | Exact Recorded Values from Archive (`1667926e`) | Frozen Limit | Status |
| --- | --- | --- | --- |
| **`pre_exec.json`** (Slice 1, Registered Attempt 1) | Pure-gauge: `e = 5.845e-14`, `S = 3.600e-17`, `P_var = 1.388e-17`, `Q = 5.585e-18`; static `A_fast` face BCs: `0.0 / 0.0`; unprojected `RKMK4` order: Gauss `4.0066` (fine `5.248e-9`), energy `4.1840` (fine `6.770e-11`); continuous full-action `var_energy_work_err = 1.464e-10`; static `R1` single core: `Q_dP = 1.00000000`, `Q_FF = 0.99162550`, `B_U = 1`; runnable `P_var` sensitivity mutation (`84×168×24` `A_close`): baseline `bal1/bal2 = 3.249e-5 / 3.318e-5`, `noang_mut = 0.2170 / 0.1882`, `pde_damp_mut = 0.2061 / 0.2286` | `G1` pre-exec bounds | **PASS** |
| **`g6_audit.json`** (Slice 2, Supplemental; unit tests + end-of-run `G6_A_fast`) | `native_dt_fpi = 0.0025`, `solver_family = g6_indep_2x2_su2_verlet_midpoint_cs`, `verlet_order = 2.00058`; pure-gauge: `e = 2.274e-13`, `S = 7.105e-15`, `P_var = 5.773e-15`, `Q = 1.318e-16`; `action_fd_deriv_rel_err = 5.881e-10`; `gauss_conservation_err = 1.221e-12`; `var_energy_work_err = 1.302e-13`; `stokes_flux_err = 1.992e-13`; `parseval_unit_err = 2.622e-16`; face BCs: `1.022e-16` (`-Y`) / `6.687e-11` (`+Y`); end-of-run parity: `init_H0_cigar = 6.1253864379`, `final_HT_cigar = 6.1243440855`, `init_Q_dP = 4.81e-17`, `final_Q_dP = -3.51e-17`, `init_Q_FF = 5.34e-9`, `final_Q_FF = 3.86e-8`, `B_U = 0 -> 0`, `wall_sec = 2126.25` | `G6` audit bounds | **PASS** (audit file only; `G6` run fails `G6` gate) |

### 3.2 All Four Archived `A_fast` Runs (Slice 1 Registered + Slice 2 Supplemental, Including Un-Gated `P_band` Balances)

Per `#854` review requests, the table below reports **both** the gated full-action $`P_{\mathrm{var}}`$ dual-shell balances and the un-gated cell-band $`P_{\mathrm{band}}`$ balance at $`r_2 = 1.90\ f_\pi^{-1}`$ across all four archived runs (matching `per_step_extrema['max_balance_r2_band']` on `R1`/`R2`/`dt2` and recomputed identically from `step_series['P2_band']` with cigar-time step $`\Delta t_{\mathrm{cig}} = \Delta t_{f_\pi}/f`$ on `G6_A_fast`):

| Metric | `R1_A_fast` (Slice 1, Reg.) | `R2_A_fast` (Slice 1, Reg.) | `dt2_A_fast` (Slice 2, Supp., `[0, 5]` prefix) | `G6_A_fast` (Slice 2, Supp., Verlet) | Frozen Limit (`#854`) |
| --- | --- | --- | --- | --- | --- |
| Grid / $`\Delta t`$ / Horizon $`T`$ / Wall (s) | `288×576×24` / `0.0025` / `10.0` / `3940.2` | `360×720×24` / `0.0025` / `10.0` / `6884.6` | `360×720×24` / `0.00125` / `5.0` / `5544.6` | `288×576×24` / `0.0025` / `10.0` / `2126.3` | Exact grid/step pin |
| Initial $`H_0`$ (cigar) / $`H_{\chi_2}(0)/H_0`$ | `6.1268343579` / `0.999834` | `6.1284254371` / `0.999834` | `6.1284254371` / `0.999834` | `6.1253864379` / `0.999841` | $`H_{\chi_2}(0)/H_0 \ge 0.98`$ |
| Initial half-charges $`(Q_L, Q_R)`$ | `(+0.999904, -0.999904)` | `(+0.999904, -0.999904)` | `(+0.999904, -0.999904)` | `(+0.999904, -0.999904)` | Within `0.02` of `(+1, -1)` |
| Final core energy $`H_{\chi_1}(T)/H_0`$ | `0.007506` | `0.006770` (`t=5`: `0.135769`) | `0.135928` (`t=5` prefix) | `0.011335` | $`\lt 0.15`$ (`T=10`) |
| Peak density ratio $`\max e(T)/\max e(0)`$ (transient peak at $`t=2.20`$) | `0.020455` (pk `20.319`) | `0.017224` (pk `21.870`) | `0.078874` (`t=5`; pk `21.872`) | **`0.120652`** (**FAIL**; pk `41.468`) | $`\lt 0.10`$ (`T=10`) |
| Outward work $`W_2^{\mathrm{var}}(T)/H_0`$ (`P_band`) | `0.985337` (`0.972464`) | `0.986448` (`0.976105`; `t=5`: `0.702564`) | `0.702622` (`0.697062`, `t=5`) | `0.979248` (`0.980760`) | $`\ge 0.65`$ (`T=10`) |
| Full-horizon $`P_{\mathrm{var}}`$ `bal1 / bal2` | `2.923e-4 / 3.497e-4` | `3.835e-4 / 4.605e-4` (`[0,5]`: `2.901e-4 / 3.126e-4`) | `9.080e-6 / 9.968e-6` (`[0,5]`) | **`1.338e-3 / 1.313e-3`** (**FAIL**) | $`\lt 10^{-3}`$ (`R1`/`G6`), $`\lt 5\times 10^{-4}`$ (`R2`/`dt2`) |
| Cell-band $`P_{\mathrm{band}}`$ `bal2_band` (un-gated) | `1.322e-2` (`bal1`: `1.305e-2`) | `1.080e-2` (`bal1`: `1.048e-2`) | `5.570e-3` (`bal1`: `8.114e-3`) | `1.351e-3` (recomputed at $`\Delta t_{\mathrm{cig}}`$) | Reported (not gated) |
| Inbound shell work $`W_{2,\mathrm{in}}(T)/H_0`$ | `1.356e-4` | `1.361e-4` | `1.361e-4` | `1.361e-4` | $`\lt 0.02`$ |
| Max `postG` / $`W_{\mathrm{proj}}^{\mathrm{evol}}/H_0`$ | `8.77e-12` / `1.721e-6` | `9.82e-12` / `1.373e-6` | `5.29e-13` / `8.252e-8` | `1.00e-11` / `3.721e-4` | $`\lt 10^{-8}`$ / $`\lt 10^{-3}`$ |
| Max Nyquist tail `high_k` / min core width ($`4h`$) | `4.661e-4` / `0.5301` (`0.4375`) | `2.238e-4` / `0.5314` (`0.3500`) | `2.241e-4` / `0.5314` (`0.3500`) | `6.914e-4` / `0.5281` (`0.4375`) | $`\lt 0.02`$ / $`\ge 4h`$ |
| Capture $`t_{0.70}`$ / Unwinding $`t_{\mathrm{ann}}`$ | `1.011484` / `4.60` | `1.010949` / `4.55` | `1.010949` / `None` (`T=5`) | `1.011437` / `4.65` | Matched status, $`\Delta t_{\mathrm{ann}} \le 0.25`$ |
| Midplane $`\Delta Q_{\mathrm{mid}}`$ / Outer $`\Delta Q_{\mathrm{outer}}`$ | `+0.999893` / `-1.52e-5` | `+0.999863` / `+1.26e-5` | `+0.998495` / `+1.04e-3` (`t=5`) | `+0.999773` / `-2.20e-6` | Within `0.05` of `1` / $`\le 0.02`$ |
| Half-ball balance / max $`\lvert Q_{dP}\rvert`$, $`\lvert Q_{F\wedge F}\rvert`$, $`B_U`$ | `6.20e-7` / `8.36e-16`, `1.15e-5`, `0` | `5.00e-7` / `1.23e-15`, `4.76e-6`, `0` | `8.73e-8` / `8.57e-16`, `4.76e-6`, `0` | `1.05e-4` / `6.71e-16`, `5.24e-6`, `0` | $`\le 0.02`$, $`B_U \equiv 0`$ all snaps |
| Final $`\min_{z=0}`$ antipode / `half_deg(T)` | `1.999954` / `(0, 0)` | `1.999957` / `(0, 0)` | `1.999701` / `(0, 0)` (`t=5`, prefix) | `1.999956` / `(0, 0)` (**descriptive only**; fade failed) | $`\ge 0.15`$ / `(0, 0)` (post-fade) |
| Windowed flux $`W_{2,\mathrm{win}}^{\mathrm{step}}/H_0`$ (`[1.5, 9.5]`) | `0.722217` | `0.715266` | Inapplicable (`null`) | `0.723419` | $`\ge 0.25`$ |
| Verified pion + vector KK share / Singlet $`\theta`$ | **`58.299%`** (**FAIL**) / `3.221%` | `60.502%` / `3.022%` | Inapplicable (`null`) | `60.702%` (**opp. side vs `R1`**) / `3.027%` | $`\ge 60.0\%`$ |
| Parseval (i) / Closure (ii) residuals | `1.45e-16` / `2.90e-16` | `7.25e-17` / `2.90e-16` | Inapplicable | `7.25e-17` / `4.35e-16` | $`\lt 10^{-10}`$ / $`\lt 10^{-3}`$ |

### 3.3 Refinement (`R1 -> R2`), Shared-Window Prefix (`R2 -> dt2` on `[0, 5]`), and Supplemental Cross-Solver (`G6` vs `R1`)

- **`R1 -> R2` spatial refinement (Slice 1):** $`\lvert\Delta t_{\mathrm{ann}}\rvert = 0.05 \le 0.25`$, $`\lvert\Delta(W_2/H_0)\rvert = 0.00111 \le 0.05`$, $`\lvert\Delta(H_{\chi_1}/H_0)\rvert = 0.00074 \le 0.05`$, $`\lvert\Delta(\mathrm{KK\ share})\rvert = 0.02204 \le 0.05`$, and `high_k` shrinks `4.661e-4 -> 2.238e-4`.
- **`R2 -> dt2` shared-window prefix comparison on $`[0, 5.0]`$ (supplemental Slice 2 `dt2_A_fast`):** $`\lvert\Delta(W_2(5)/H_0)\rvert = 5.79\times 10^{-5} \le 0.02`$, $`\lvert\Delta(H_{\chi_1}(5)/H_0)\rvert = 1.59\times 10^{-4} \le 0.02`$, $`W_{\mathrm{proj}}^{\mathrm{evol}}(5)/H_0`$ drops `1.373e-6 -> 8.252e-8` (`16.64×`), and on the **shared `[0, 5.0]` window** (trapezoidal `step_series` `P_var`), `R2` attains maxima `bal1 = 2.901233806e-4` and `bal2 = 3.125806444e-4` (both at $`t = 5.0`$) versus `dt2` maxima `bal1 = 9.080215863e-6` and `bal2 = 9.967499748e-6` — reduction factors of **`31.95×` and `31.36×`** (not the full-horizon `[0, 10]` vs `[0, 5]` ratios `42× / 46×`, and no $`O(\Delta t^4)`$ convergence-order claim is inferred from two step sizes). Because $`t_{\mathrm{ann}}^{R2} = 4.55 \gt 4.25`$, `dt2` is not required to complete the `0.50` persistence window by $`T = 5.0`$, and `dt2` carries no KK or full-horizon `G2`/`G3` evaluation.
- **`G6` vs `R1` cross-solver comparison (supplemental Slice 2 `G6_A_fast`):** $`\lvert\Delta t_{\mathrm{ann}}\rvert = 0.05 \le 0.25`$, $`\lvert\Delta(W_2/H_0)\rvert = 0.00609 \le 0.05`$, $`\lvert\Delta(H_{\chi_1}/H_0)\rvert = 0.00383 \le 0.05`$, $`\lvert\Delta(W_{2,\mathrm{win}}/H_0)\rvert = 0.00120 \le 0.05`$, $`\lvert\Delta(\mathrm{KK\ share})\rvert = 0.02404 \le 0.05`$, $`\lvert\Delta(\Delta Q_{\mathrm{mid}})\rvert = 0.00012 \le 0.05`$, and $`\lvert\Delta(\Delta Q_{\mathrm{outer}})\rvert = 1.30\times 10^{-5} \le 0.02`$. On `G6_A_fast`, global triple charges vanish across all `201` snapshots ($`\max\lvert Q_{dP}\rvert = 6.71\times 10^{-16}`$, $`\max\lvert Q_{F\wedge F}\rvert = 5.24\times 10^{-6}`$, $`B_U(t) \equiv 0`$), `dQ_mid = +0.999773`, `dQ_outer = -2.205e-6`, `half_ball_bal = 1.048e-4`, and final `min_z0_antipode = 1.999956` and `half_deg = (0, 0)` are descriptive because `G6_A_fast` fails `max_e_chi1` fade (`0.1207 >= 0.10`).

---

## 4. Immutable Archive Manifest & Supplemental SHA-256 Receipt

All six archived JSON records (with raw dynamical runs gzip-compressed under `results/m13_4_2/raw/` on `vantasnerdan/emergence` tag `openwave-m13-4-2-archive`, commit `1667926e2b13974bfb95d6350e074def7c66925d`) match the **supplemental completed-bundle receipt** [`../data/m13_4_2_receipt.json`](../data/m13_4_2_receipt.json) (`commit_pin = 3c366006e16cd66291f6d527e7abe83312a74e6e`). That full receipt authenticates byte integrity of the supplemental 4-run bundle and is **not** offered as proof of a complete Attempt 1; Registered Attempt 1 comprises only the first three rows marked `(Slice 1, Reg.)`:

| Archive Relative Path | View Membership | Decompressed Bytes | Gzipped Bytes (Archive) | Exact Decompressed SHA-256 (`m13_4_2_receipt.json`) |
| --- | --- | --- | --- | --- |
| `pre_exec.json` | Slice 1 (Reg.) + Supp. | `1,470` | `1,470` (uncompressed) | `99dbfc5a9de83ee354a94056a34b438b0820850e3e6510bd49d217cae988f678` |
| `raw/R1_A_fast.json.gz` | Slice 1 (Reg.) + Supp. | `76,443,622` | `32,428,080` (`30.93 MB`) | `4aa686aabf06cf5a7afdcf244fbd06b9effff471a12f01f6f82acf026f9489f5` |
| `raw/R2_A_fast.json.gz` | Slice 1 (Reg.) + Supp. | `76,522,748` | `32,461,322` (`30.96 MB`) | `8086ba01a5ee6095c205fb5672d84a139562691162e835331d2a861bde11eebf` |
| `raw/dt2_A_fast.json.gz` | Slice 2 (Supp. only) | `522,107` | `215,584` (`0.21 MB`) | `b69ea5240c230e236d11d461e621224bb3c629e8015ad6f83684a5459375cb13` |
| `raw/G6_A_fast.json.gz` | Slice 2 (Supp. only) | `79,899,371` | `32,753,925` (`31.24 MB`) | `432893ccaeb02e7afc4e3e9a8f77924110e8f5eb1c419010c160ddd7e577b581` |
| `g6_audit.json` | Slice 2 (Supp. only) | `1,306` | `1,306` (uncompressed) | `397051a0f73ebcc9f2fee04d263cb6cd1f3edd2c2f0d8578578b9ccf3e5a5ac1` |

---

## 5. Author-Reported UTC Launch, Stop & Restart Ledger

The timeline below is **author-reported** from GCE job logs for the two A100-SXM4-40GB Spot slices (`us-central1-a`, both pinned to `3c366006e16cd66291f6d527e7abe83312a74e6e` with `RELEASE_M13_4_2=YES`); it is **not** independently evidenced by the `resumed_from_step = null` fields inside the archived JSON files (which read `null` whenever a run executes from step `0`):

| Slice / VM | Event (UTC, 2026-12-28) | Author-Reported Event & Provenance |
| --- | --- | --- |
| **Slice 1 — Registered Attempt 1** (`m13-4-2-a100`, `--wall-seconds 14400`) | `00:46:14Z` -> `00:47:13Z` | VM provisioned & job started on pinned commit `3c366006` |
| Slice 1 | `00:59:51Z` | `pre_exec.json` completed and synced to remote storage |
| Slice 1 | `02:05:36Z` | `R1_A_fast.json` completed (`3940.2 s`, `resumed_from_step = null`) and synced |
| Slice 1 | `04:00:28Z` | `R2_A_fast.json` completed (`6884.6 s`, `resumed_from_step = null`) and synced |
| Slice 1 | `04:00:28Z` -> `04:46:34Z` | `dt2_A_fast` reached step `2000/4000` ($`t = 2.50`$, `H1/H0 = 0.9999`, `bal1 = 2.29e-6`, `bal2 = 2.31e-6`, `postG = 5.3e-13`, local checkpoints saved at steps `1000` and `2000`) when the user-configured `--wall-seconds 14400` cap terminated the job (not a cloud Spot reclaim/rollover; terminates Attempt 1 under `#854` rule 2); VM deleted `04:47:38Z` |
| **Slice 2 — Supplemental Completion** (`m13-4-2-a100-r2`, `--wall-seconds 14400`) | `04:48:30Z` -> `04:49:32Z` | New VM provisioned on identical commit `3c366006`; pulled Slice 1 `pre_exec.json`, `R1_A_fast.json`, and `R2_A_fast.json` untouched |
| Slice 2 | `04:49:32Z` -> `06:26:33Z` | `dt2_A_fast` launched fresh from step `0` (`resumed_from_step = null`, as Slice 1's local `dt2_A_fast.pkl` had not synced prior to wall-cap stop) and completed (`5544.6 s`, `4000` steps) |
| Slice 2 | `06:26:33Z` -> `07:03:13Z` | `G6_A_fast` + `g6_audit.json` completed (`2126.3 s`, `4000` steps) |
| Slice 2 | `07:03:13Z` -> `07:09:46Z` | Supplemental receipt built, frozen replay executed (`Priority 2`), final sync `07:08:49Z`, job exited `0` at `07:08:51Z`, VM deleted `07:09:46Z` |

---

## 6. Reproducible Replay Commands (Registered Attempt 1 & Supplemental Completed Bundle)

1. **Run all `42/42` pre-registered mutation fixtures (untouched [`../scripts/m13_4_2_replay.py`](../scripts/m13_4_2_replay.py), zero external data):**

   ```bash
   python3 openwave/xperiments/m13_emergence/research/scripts/m13_4_2_replay.py --run-fixtures
   ```

2. **Reproduce the Registered Attempt 1 verdict (`Priority 1: INCONCLUSIVE — NUMERICS`, `data/m13_4_2_pass1_summary.json`, SHA-256 `65afc75425e0df556a22107e8353bdb2318722084f625a6299c5e49919d33a41` on NumPy `2.5.5`) from the Slice 1 input view (`pre_exec.json` + `raw/{R1,R2}_A_fast.json.gz` only):**

   ```bash
   git clone --branch collab/openwave-m13-4-2-p282 --single-branch https://github.com/vantasnerdan/emergence.git emergence_m13_4_2
   git -C emergence_m13_4_2 checkout --detach 1667926e2b13974bfb95d6350e074def7c66925d
   mkdir -p attempt1_view/raw
   cp emergence_m13_4_2/results/m13_4_2/pre_exec.json attempt1_view/
   cp emergence_m13_4_2/results/m13_4_2/raw/R1_A_fast.json.gz attempt1_view/raw/
   cp emergence_m13_4_2/results/m13_4_2/raw/R2_A_fast.json.gz attempt1_view/raw/
   python3 openwave/xperiments/m13_emergence/research/scripts/m13_4_2_replay.py \
     --data-dir attempt1_view \
     --summary-json openwave/xperiments/m13_emergence/research/data/m13_4_2_pass1_summary.json
   ```

3. **Reproduce the Supplemental Completed-Bundle verdict (`Priority 2: AUDIT CONFLICT — UNRESOLVED`, `data/m13_4_2_summary.json`, SHA-256 `f912de9c00950f5ac0457bc4da47c095a3aefd41f019f3cc766b7afe8e2ab6b6`) from the full immutable archive (`1667926e`):**

   ```bash
   python3 openwave/xperiments/m13_emergence/research/scripts/m13_4_2_replay.py \
     --data-dir emergence_m13_4_2/results/m13_4_2 \
     --receipt-json openwave/xperiments/m13_emergence/research/data/m13_4_2_receipt.json \
     --summary-json openwave/xperiments/m13_emergence/research/data/m13_4_2_summary.json
   ```
