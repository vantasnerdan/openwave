# M5.65, findings: the energy per length of a straight half-turn line, and a closed line without a whole turn

> The record of parts T and N of [M5.65](m5_65_task_details.md), run in one go with the second part of [M5.78](m5_78_task_details.md) under the plan of 2026-12-25 and its Amendments [1](m5_65_task_details.md#amendment-1-2026-12-25-utc-written-after-the-authors-answers-and-before-any-run), [2](m5_65_task_details.md#amendment-2-2026-12-25-utc-written-after-the-code-was-read-and-before-any-control-or-run-in-part-n-the-other-input-of-cn3-the-surface-around-two-lines-a-split-over-consecutive-reads) and [3](m5_65_task_details.md#amendment-3-2026-12-26-utc-written-after-the-pilot-of-part-n-and-before-any-row-of-part-n-the-time-step-of-the-rows-at-rest-a-pilot-for-each-strength-of-the-drive). The section numbers P1 to P11, A1 to A5 and B1 to B4 are those of that page.

The script of each part was written by an AI agent and read against the plan by a second AI agent in a fresh context before anything of the go ran (Amendment 2). The words were given by the frozen scripts.

## Part T: the tension of a straight half-turn line

### T.1 What was asked, what ran, and the words

**The ask** (the author, 2026-12-24 UTC, quoted on the [task page](m5_65_task_details.md#joined-on-2026-12-25-two-runs-asked-with-version-50-of-the-chain-paper)): "The tension of a straight half-turn line about the charge axis, for δ = 0.4, 0.2, 0.1. We find 5.4 δ²." The author's answer of 2026-12-25 UTC placed that number: "The number is for the quadratic term ½|∂M|² with the potential, without the curvature term, inside 30 core widths". It added: "So part T is a check of the instrument, as you write, and the rows without the quadratic term are the new part." The second run of the author's later list, "A charge at rest and a straight half-turn line with the same potential", was taken up by two rows and a print (A3).

**What ran.** 24 new rows, relaxed from the analytic line, with two stored rows of [M5.63](m5_63_task_details.md) read and not rerun: 9 with the quadratic gradient term, 13 without it, and 2 of a line of the long axis at δ = 0.3. Five controls ran as items before the rows they guard; CT5 and the ladder half of CT1 were read from the finished rows. Every item ended, no row was cut, and every control was met at its first try.

**The words in short.** With the quadratic term the row T40-12 gave UPRIGHT IS LOWEST. Without it, LEAVES BY A BREAK OF THE GRID was read on the upright start of Z40-12; the rule asks for it at either spacing, and it held at both. The four leaning starts of Z40-12 gave no word. In P4's words, LEAVES BY A BREAK OF THE GRID says no more than this: "It is a state the grid sets, and nothing is said by it about the continuum".

| Read On | Word | Given By | The Margin |
| --- | --- | --- | --- |
| T40-12, with the quadratic term, from the leaning start | **UPRIGHT IS LOWEST** | the rule of P4, first table | energy per length 5.7e-12 from the upright end, relative, against a bar of 1e-4; lean 2.4e-07 against 0.01 |
| Z40-12, without the quadratic term, the upright start, at both spacings (the rule asks either) | **LEAVES BY A BREAK OF THE GRID** | the rule of P4, second table | 60.36 and 48.02 percent under the plateau at spacings 0.3 and 0.25 against a bar of 5; largest change 0.4160 and 0.4255 against 0.2 |
| Z40-12, the word HOLDS UPRIGHT | not given | the rule of P4 | no start ended CONVERGED |
| Z40-12, the word LEAVES BY LEANING, on the four leaning starts | not given | the rule of P4 | each held a break at the cap; the numbers follow |

The rider of P4 on the second word, once more beside the table: "It is a state the grid sets, and nothing is said by it about the continuum".

At the cap the four leaning starts of Z40-12 lay 81.91 to 83.20 percent under the plateau with a lean of 0.291 to 0.297, and each held a break, a largest change of 0.4087 to 0.4244, so the rule, which asks for no break, gave no word LEAVES BY LEANING.

| What The Run Gives | What It Does Not |
| --- | --- |
| the three terms of the energy per length of a relaxed upright line about the long axis, at δ = 0.4, 0.2 and 0.1, in stated boxes | a weight per length without a box: the quadratic term grew with the logarithm of the box, as known before the run |
| a check of the instrument: the coefficient of that logarithm | a comparison with the author's 5.4 δ²: the energies, the core width and the box differ (A1) |
| at δ = 0.4, spacing 0.3 and half-width 12, a line started leaning by 0.3 came back to the upright line | the same at another δ, box, spacing or lean |
| without the quadratic term, no end on any of 13 rows: every row stood at the cap with a break | a weight per length without that term, or a statement about the continuum |
| the energy per length of a line of the long axis at δ = 0.3 beside the energy of the charge at rest on the same potential | a test of the author's relation between the two (A3) |

**Scope**: static relaxations of one straight line of class I (δ = 0.4, 0.2, 0.1) or class K (δ = 0.3) on the action of P1, in cubes of half-width 9 to 48 with held faces, at one or two spacings; it licenses the two words above and the printed energies in those boxes, and no weight per length free of the box, no statement on the author's action or on what a line is as a particle, and no continuum limit.

### T.2 The equations

The field is a real symmetric 3 × 3 matrix M on a cubic grid of spacing h, half-width H, the outer shell of nodes held at the untilted analytic line. The static energy (P1), on the mirror-averaged stencil:

```math
U = h^{3} \sum_{n} \Big[ L_{1} \sum_{i} \lvert \partial_{i} M \rvert^{2} + \kappa \sum_{i \lt j} \lvert [\partial_{i} M, \partial_{j} M] \rvert^{2} + v \sum_{k=1}^{3} \big( \mathrm{tr}\, M^{k} - c_{k} \big)^{2} \Big] = U_{2} + U_{4} + U_{V} , \qquad c_{k} = 1 + \delta^{k}
```

with κ = v = 1 and $`L_{1} = 0.03`$, or $`L_{1} = 0`$ on the rows Z. The vacuum has the lengths 1, δ, 0 on the axes $`e_{1}, e_{2}, e_{3}`$.

**The start.** A line of class I (a = 1) or K (a = 3) along x, with φ the angle and r the distance about the x axis:

```math
M = R_{a}(\phi / 2) \, D' \, R_{a}(\phi / 2)^{T} , \qquad D' : \ \lambda_{\pm} = m \pm \tfrac12 \, w \, g , \qquad w = 1 - e^{-(r / r_{s})^{2}}
```

m and g are the mean and the difference of the two lengths the line turns, so g is δ for class I and 1 − δ for class K; the third length is the vacuum's. The blend $`r_{s}`$ is 0.6, and in the scaled rows 0.6 · 0.4/δ. A leaning start is that field turned about y by

```math
\varepsilon \, e^{-(r/2)^{2}} \cos^{2} \frac{\pi x}{2H} , \qquad \varepsilon = 0.1 \ \text{or} \ 0.3
```

with the faces at the untilted line.

**The descent and its end.** L-BFGS-B on the six components, by the continuation of M5.63: memory 20; the first segment with a relative-reduction test of $`10^{-15}`$; at a stop above the gate a restart from the last iterate, at most three; a cap of 10 000 iterations. The gate is the largest entry of $`\partial U / \partial m`$ over $`h^{3}`$, with the bar

```math
10^{-5} \Big( \frac{\delta}{0.4} \Big)^{3} \ \text{(class I)} , \qquad 10^{-5} \ \text{(class K)}
```

A row at or under the bar is CONVERGED, and only such a row gives a read of a weight. A row at the cap is CAPPED.

**The reads (P3).** With $`u_{t}(x_{i})`$ the energy of the term t in the plane $`x_{i}`$, and end planes at half weight,

```math
\frac{U_{t}}{\text{length}} = \frac{1}{H} \sum_{\lvert x_{i} \rvert \le H/2}{}^{\prime} \; u_{t}(x_{i}) , \qquad t = 2, 4, V
```

| Read | Definition |
| --- | --- |
| the core radius $`r_{c}`$ | in the plane x = 0, the radius at which the azimuthal mean of the least gap of the three lengths first reaches $`g_{\ast} = \tfrac12 \min(\delta, 1 - \delta)`$, on radii from 0 to H/2. The reader returns 0 where the axis itself already has that gap |
| the class | the holonomy of the frame on circles in the plane x = 0: around the axis at radii H/4, 3H/8, H/2, and beside it. A circle with a gap under $`g_{\ast}`$ or a step above 30 degrees is not valid; the class is NOT READ where no circle is |
| the lean | the largest $`\lvert M_{xy} \rvert`$ or $`\lvert M_{xz} \rvert`$ over the middle half |
| the largest change, a break | the largest change of an entry of M between two neighboring free nodes; δ/2 or more is a break |
| RES | $`r_{c} \ge h`$ |

**The logarithm (P4).** Away from its core an upright line of class I has $`U_{4} = U_{V} = 0`$ and, between the radii a and R,

```math
\frac{U_{2}}{\text{length}} = \pi L_{1} \delta^{2} \ln \frac{R}{a}
```

**The prints of A1.** $`w_{2}`$, $`w_{2V}`$ and w are $`U_{2}`$, $`U_{2} + U_{V}`$ and $`U_{2} + U_{4} + U_{V}`$ per length, each over $`\pi L_{1} \delta^{2}`$.

**The words (P4), in the plan's text.**

| Word | Rule |
| --- | --- |
| UPRIGHT IS LOWEST | "T40-12 from its leaning start ends CONVERGED with an energy per length within $`10^{-4}`$, relative, of the upright end and a lean under 0.01" |
| LEANS | "that end is CONVERGED, lower than the upright end by more than $`10^{-4}`$, relative, with a lean of 0.01 or more" |
| HOLDS UPRIGHT | "every start ends CONVERGED within 1 percent of the plateau of the upright row of its spacing, with a lean under 0.01 and no break" |
| LEAVES BY A BREAK OF THE GRID | "at either spacing the energy per length at the cap is more than 5 percent under the plateau, with a break" |
| LEAVES BY LEANING | "at both spacings a leaning start is, at the cap, more than 5 percent under the plateau of the upright row of the same spacing, with a lean of 0.01 or more and no break" |

The plateau of an upright row is "its energy per length at the smallest gate among its first 1000 iterations, logged every 100".

**The equation-to-code map.** The first two scripts hold the physics.

| Term Or Read | Script | Function |
| --- | --- | --- |
| $`U_{2}, U_{4}, U_{V}`$ and the gradient | [`m5_42_eq42.py`](../scripts/m5_42_eq42.py) | [`kernel`](../scripts/m5_42_eq42.py#L107), [`evaluate`](../scripts/m5_42_eq42.py#L380) |
| the same per node, for the planes | [`m5_62_e_run.py`](../scripts/m5_62_e_run.py) | [`udens`](../scripts/m5_62_e_run.py#L132) |
| the analytic line, its blend | [`m5_62_e_seeds.py`](../scripts/m5_62_e_seeds.py) | [`line_M`](../scripts/m5_62_e_seeds.py#L158), [`blend`](../scripts/m5_62_e_seeds.py#L52) |
| the leaning start, the field of CT3 | [`m5_65_t_run.py`](../scripts/m5_65_t_run.py) | [`line_seed`](../scripts/m5_65_t_run.py#L336), [`broken_seed`](../scripts/m5_65_t_run.py#L354) |
| the energy per length | [`m5_65_t_run.py`](../scripts/m5_65_t_run.py) | [`plane_terms`](../scripts/m5_65_t_run.py#L365), [`per_length`](../scripts/m5_65_t_run.py#L376) |
| the core radius | [`m5_63_s_reads.py`](../scripts/m5_63_s_reads.py) | [`reader_l`](../scripts/m5_63_s_reads.py#L293), called by [`core_radius`](../scripts/m5_65_t_run.py#L403) |
| the class | [`m5_62_e_reads.py`](../scripts/m5_62_e_reads.py) | [`holonomy`](../scripts/m5_62_e_reads.py#L217), called by [`line_class`](../scripts/m5_65_t_run.py#L414) |
| the lean, the largest change | [`m5_65_t_run.py`](../scripts/m5_65_t_run.py) | [`lean_of`](../scripts/m5_65_t_run.py#L389), [`jump_of`](../scripts/m5_65_t_run.py#L394) |
| the descent, the end rule | [`m5_65_t_run.py`](../scripts/m5_65_t_run.py) | [`Descent`](../scripts/m5_65_t_run.py#L583), [`run_segment`](../scripts/m5_65_t_run.py#L497), [`decide`](../scripts/m5_65_t_run.py#L529); the routine of record is [`run_cont`](../scripts/m5_63_s40_run.py#L129) |
| the plateau and the words | [`m5_65_t_run.py`](../scripts/m5_65_t_run.py) | [`plateau_of`](../scripts/m5_65_t_run.py#L1059), [`words_quadratic`](../scripts/m5_65_t_run.py#L1073), [`z_outcomes`](../scripts/m5_65_t_run.py#L1103), [`words_no_quadratic`](../scripts/m5_65_t_run.py#L1150) |
| the controls | [`m5_65_t_run.py`](../scripts/m5_65_t_run.py) | [`control_ct1`](../scripts/m5_65_t_run.py#L767), [`ladder_ct1`](../scripts/m5_65_t_run.py#L1195), [`control_ct2`](../scripts/m5_65_t_run.py#L798), [`control_ct3`](../scripts/m5_65_t_run.py#L829), [`control_ct4`](../scripts/m5_65_t_run.py#L848), [`read_ct5`](../scripts/m5_65_t_run.py#L1205), [`control_ct6`](../scripts/m5_65_t_run.py#L817) |
| the prints of P4, A1 and A3 | [`m5_65_t_run.py`](../scripts/m5_65_t_run.py) | [`prints_row`](../scripts/m5_65_t_run.py#L1171), [`exponents`](../scripts/m5_65_t_run.py#L1183), [`print_a3`](../scripts/m5_65_t_run.py#L1226) |
| this page's tables and plots | [`m5_65_t_report.py`](../scripts/m5_65_t_report.py) | [`tables`](../scripts/m5_65_t_report.py#L212), [`along`](../scripts/m5_65_t_report.py#L78), [`plane_reads`](../scripts/m5_65_t_report.py#L125) |

### T.3 The controls

A control was met only when its other input also returned the other answer (B4). All were met at the first try.

| Control | Input | Bar | What It Read | On The Input That Must Give The Other Answer | Met (Try) |
| --- | --- | --- | --- | --- | --- |
| CT1, the seeds | the analytic line of class I, half-widths 9, 12, 18, spacing 0.3 | slope of U2 per length in ln H over π L1 δ² within 0.01 of 1 | 1.00006, 1.00003 | the line of class K: 2.25015, 2.25007 | yes (1) |
| CT1, the ladder | the relaxed rows at half-widths 9, 12, 18 | the same within 0.05 of 1 | 0.9932, 0.9971 | read on the seeds | yes |
| CT2, the terms | the stored end of T40-12, spacing 0.3 | the sum of the three terms equals the stored U to 1e-12 | difference 0.0e+00 | L1 = 0.3: difference 8.3033 | yes (1) |
| CT2, the continuation | that row run again | CONVERGED, U within 1e-9, relative | CONVERGED at 370, relative difference 0.0e+00 | L1 = 0.3: CONVERGED at 278, relative difference 4.9689 | yes (1) |
| CT3, the lean | the seed leaning by 0.3 | a lean above 0.01 and U above the upright seed's | lean 0.2415, U 2.493961 against 2.327789 | the upright seed: lean 0.0e+00 | yes (1) |
| CT3, the break | the upright seed with the half-space z above 3 turned by a quarter turn about x | a largest change of δ = 0.4 | 0.4000000000 | the upright seed: 0.0822, under δ/2 | yes (1) |
| CT4 | the analytic line of class I at δ = 0.2 and 0.1, scaled blend, six grids | I around, 1 beside; r_c within 8 percent of the closed form | I and 1 on all; r_c off by at most 0.50 percent | a blend twice as wide: off by at least 100.0 percent | yes (1) |
| CT5, δ = 0.2 | `T20-24-h060-up` and `T20-12-h030-up` | the difference of U2 per length over π L1 δ² ln(H/12) within 0.05 of 1; guards no word | 0.9938 | the analytic K lines: 15.48 | yes |
| CT5, δ = 0.1 | `T10-48-h120-up` and `T10-12-h030-up` | the difference of U2 per length over π L1 δ² ln(H/12) within 0.05 of 1; guards no word | 0.9787 | the analytic K lines: 79.35 | yes |
| CT6 | the stored row R-K40-030 run again | CONVERGED, U within 1e-9, relative, of 4.902100701941859 | CONVERGED at 426, relative difference 0.0e+00 | L1 = 0.3: relative difference 3.8128 | yes (1) |

CT2 and CT6 returned the stored energies exactly, at the stored iteration counts. They test the new driver against the record, not the record itself.

### T.4 The rows with the quadratic term

Every row ended CONVERGED in its first segment; no restart was made. Energies per length are by the read of P3; the lean is not printed for class K, whose line is itself a turn of the long axis.

| Row | δ | H | Spacing (Nodes) | End | Iterations | Gate | Bar | U2 | U4 | UV | Sum | r_c | Class Around, Beside | Lean | RES |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `T40-09-h030-up` | 0.4 | 9 | 0.3 (61) | CONVERGED | 288 | 6.80e-07 | 1.00e-05 | 0.033132 | 0.005127 | 0.012559 | 0.050818 | 1.0199 | I; 1 | 0.0e+00 | yes |
| `T40-12-h030-up` | 0.4 | 12 | 0.3 (81) | CONVERGED | 370 | 2.66e-06 | 1.00e-05 | 0.037441 | 0.005124 | 0.012579 | 0.055144 | 1.0199 | I; 1 | 0.0e+00 | yes |
| `T40-12-h030-lean03` | 0.4 | 12 | 0.3 (81) | CONVERGED | 723 | 2.03e-06 | 1.00e-05 | 0.037441 | 0.005124 | 0.012579 | 0.055144 | 1.0199 | I; 1 | 2.4e-07 | yes |
| `T40-12-h025-up` | 0.4 | 12 | 0.25 (97) | CONVERGED | 422 | 7.82e-07 | 1.00e-05 | 0.037439 | 0.005125 | 0.012601 | 0.055165 | 1.0189 | I; 1 | 0.0e+00 | yes |
| `T40-18-h030-up` | 0.4 | 18 | 0.3 (121) | CONVERGED | 418 | 3.86e-06 | 1.00e-05 | 0.043537 | 0.005124 | 0.012588 | 0.061250 | 1.0199 | I; 1 | 0.0e+00 | yes |
| `T20-24-h060-up` | 0.2 | 24 | 0.6 (81) | CONVERGED | 482 | 2.71e-08 | 1.25e-06 | 0.010920 | 0.000194 | 0.002053 | 0.013166 | 1.2780 | I; 1 | 0.0e+00 | yes |
| `T20-24-h050-up` | 0.2 | 24 | 0.5 (97) | CONVERGED | 492 | 4.01e-07 | 1.25e-06 | 0.010920 | 0.000194 | 0.002060 | 0.013174 | 1.2823 | I; 1 | 0.0e+00 | yes |
| `T10-48-h120-up` | 0.1 | 48 | 1.2 (81) | CONVERGED | 802 | 4.75e-08 | 1.56e-07 | 0.002862 | 0.000004 | 0.000468 | 0.003334 | 2.1996 | I; 1 | 0.0e+00 | yes |
| `T10-48-h100-up` | 0.1 | 48 | 1 (97) | CONVERGED | 819 | 1.86e-08 | 1.56e-07 | 0.002862 | 0.000004 | 0.000470 | 0.003336 | 2.1855 | I; 1 | 0.0e+00 | yes |
| `T20-12-h030-up` | 0.2 | 12 | 0.3 (81) | CONVERGED | 333 | 9.16e-08 | 1.25e-06 | 0.008323 | 0.000194 | 0.002061 | 0.010579 | 1.2776 | I; 1 | 0.0e+00 | yes |
| `T10-12-h030-up` | 0.1 | 12 | 0.3 (81) | CONVERGED | 344 | 3.08e-08 | 1.56e-07 | 0.001583 | 0.000004 | 0.000456 | 0.002044 | 2.1762 | I; 1 (1 of 2 circles) | 0.0e+00 | yes |
| `K30-12-h030-up` | 0.3 | 12 | 0.3 (81) | CONVERGED | 518 | 4.45e-06 | 1.00e-05 | 0.129223 | 0.077215 | 0.099082 | 0.305521 | 0.3069 | K; 1 |  | yes |
| `K30-12-h025-up` | 0.3 | 12 | 0.25 (97) | CONVERGED | 644 | 7.87e-06 | 1.00e-05 | 0.129231 | 0.077209 | 0.099446 | 0.305886 | 0.3080 | K; 1 |  | yes |

![The least gap of the three lengths and the largest change to a neighboring node in the plane x = 0, at the start and at the end, for the class I line started leaning by 0.3 at δ = 0.4 and for the class K line at δ = 0.3, spacing 0.3](../plots/m5_65_t_fields_quadratic.png)

**The word.** The leaning start of T40-12 ended at 0.0551436114 per length after 723 iterations; the stored upright end reads 0.0551436114. The relative difference was 5.7e-12 and the lean fell from 0.2415 at the start to 2.4e-07. By the rule of P4 the word is UPRIGHT IS LOWEST.

**The prints of P4 and A1.** The author's column is 5.38, 5.39 and 5.40 over π/2, and $`w_{2V}`$ is the number of the same kind as theirs. In the words of A1 the print "carries no word", and "The constant beside the logarithm is not compared". Its reasons, quoted: "the post does not say what the width of a core is against the reader's $`r_{c}`$, nor the shape of the region "inside 30 core widths" against a square box of half-width H with held faces"; "the author's energy has no curvature term and OpenWave's has one"; "the rows of this plan reach at most about 18 core radii, not 30. No extrapolation to 30 is made." The rows of the run reached 22.0 core radii at most, more than the 18 A1 expected and under 30.

| Row | T / (L1 δ²) | w2 | w2V | w | ln(H / r_c) | The Author's Number Over π/2 | ln 30 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `T40-09-h030-up` | 10.5870 | 2.1972 | 3.0300 | 3.3700 | 2.1775 | 3.4250 | 3.4012 |
| `T40-12-h030-up` | 11.4883 | 2.4829 | 3.3170 | 3.6568 | 2.4652 | 3.4250 | 3.4012 |
| `T40-12-h030-lean03` | 11.4883 | 2.4829 | 3.3170 | 3.6568 | 2.4652 | 3.4250 | 3.4012 |
| `T40-12-h025-up` | 11.4927 | 2.4828 | 3.3184 | 3.6582 | 2.4662 | 3.4250 | 3.4012 |
| `T40-18-h030-up` | 12.7603 | 2.8872 | 3.7220 | 4.0617 | 2.8707 | 3.4250 | 3.4012 |
| `T20-24-h060-up` | 10.9719 | 2.8966 | 3.4411 | 3.4925 | 2.9328 | 3.4314 | 3.4012 |
| `T20-24-h050-up` | 10.9779 | 2.8965 | 3.4430 | 3.4944 | 2.9294 | 3.4314 | 3.4012 |
| `T10-48-h120-up` | 11.1137 | 3.0368 | 3.5333 | 3.5376 | 3.0829 | 3.4377 | 3.4012 |
| `T10-48-h100-up` | 11.1207 | 3.0368 | 3.5355 | 3.5398 | 3.0894 | 3.4377 | 3.4012 |
| `T20-12-h030-up` | 8.8155 | 2.2078 | 2.7545 | 2.8061 | 2.2399 | 3.4314 | 3.4012 |
| `T10-12-h030-up` | 6.8124 | 1.6800 | 2.1640 | 2.1685 | 1.7073 | 3.4377 | 3.4012 |

**The core radius depends on the reader.** A second AI agent recomputed the reads with its own code. With a cubic interpolation of the gap its $`r_{c}`$ was 0.1 to 2.3 percent lower on the rows of class I, most at δ = 0.1.

**The exponent of the energy per length in δ**, between neighboring δ:

| Series | Between | Exponent |
| --- | --- | --- |
| scaled rows, 81 nodes | `T40-12-h030-up` and `T20-24-h060-up` | 2.0663 |
| scaled rows, 81 nodes | `T20-24-h060-up` and `T10-48-h120-up` | 1.9815 |
| scaled rows, 97 nodes | `T40-12-h025-up` and `T20-24-h050-up` | 2.0661 |
| scaled rows, 97 nodes | `T20-24-h050-up` and `T10-48-h100-up` | 1.9814 |
| fixed box, 81 nodes | `T40-12-h030-up` and `T20-12-h030-up` | 2.3820 |
| fixed box, 81 nodes | `T20-12-h030-up` and `T10-12-h030-up` | 2.3719 |

**The logarithm of the box.** On the relaxed ladder at δ = 0.4 the slope of $`U_{2}`$ per length in ln H was 0.9932 and 0.9971 of $`\pi L_{1} \delta^{2}`$; between the two boxes at δ = 0.2 and 0.1 it was 0.9938 and 0.9787.

![The quadratic energy per length over π L1 δ² against the half-width of the box, on the relaxed rows of class I with 61, 81 and 121 nodes per side](../plots/m5_65_t_logarithm.png)

### T.5 The rows without the quadratic term

All 13 rows stood at the cap of 10 000 iterations, none CONVERGED, all with a break. No weight per length is stated for them; the energies below are those of the state at the cap.

Under $`r_{c}`$, "no core found" stands where the reader returned 0: it looks for the radius about the axis at which the least gap reaches $`g_{\ast}`$, and at the cap the gap was already open on the axis itself. Where a class rests on fewer circles than were drawn, three around the axis and two beside it, the count of the valid ones is printed.

| Row | δ | H | Spacing (Nodes) | End | Gate | U4 | UV | Sum | Sum, Whole Box | Lean | Largest Change | Break Bar δ/2 | r_c | Class Around, Beside |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `Z40-12-h030-up` | 0.4 | 12 | 0.3 (81) | CAPPED at 10000 | 8.7e-03 | 5.662e-03 | 6.081e-04 | 6.270e-03 | 1.128e-02 | 0.000 | 0.4160 | 0.20 | no core found | NOT READ (0 of 3 circles); NOT READ (0 of 2 circles) |
| `Z40-12-h030-lean01` | 0.4 | 12 | 0.3 (81) | CAPPED at 10000 | 4.7e-03 | 1.575e-03 | 1.083e-03 | 2.658e-03 | 7.497e-03 | 0.291 | 0.4161 | 0.20 | no core found | I; 1 |
| `Z40-12-h030-lean03` | 0.4 | 12 | 0.3 (81) | CAPPED at 10000 | 1.5e-02 | 1.551e-03 | 1.303e-03 | 2.854e-03 | 7.605e-03 | 0.297 | 0.4244 | 0.20 | no core found | I; 1 |
| `Z40-12-h025-up` | 0.4 | 12 | 0.25 (97) | CAPPED at 10000 | 1.4e-02 | 6.716e-03 | 1.519e-03 | 8.235e-03 | 1.240e-02 | 0.000 | 0.4255 | 0.20 | no core found | NOT READ (0 of 3 circles); 1 (1 of 2 circles) |
| `Z40-12-h025-lean01` | 0.4 | 12 | 0.25 (97) | CAPPED at 10000 | 9.2e-03 | 1.618e-03 | 1.186e-03 | 2.803e-03 | 7.461e-03 | 0.294 | 0.4123 | 0.20 | no core found | I; 1 |
| `Z40-12-h025-lean03` | 0.4 | 12 | 0.25 (97) | CAPPED at 10000 | 1.2e-02 | 1.635e-03 | 1.232e-03 | 2.866e-03 | 7.498e-03 | 0.295 | 0.4087 | 0.20 | no core found | I; 1 |
| `Z40-18-h030-up` | 0.4 | 18 | 0.3 (121) | CAPPED at 10000 | 1.5e-02 | 5.706e-03 | 8.261e-04 | 6.532e-03 | 1.006e-02 | 0.000 | 0.4246 | 0.20 | no core found | I (1 of 3 circles); 1 (1 of 2 circles) |
| `Z40-18-h030-lean01` | 0.4 | 18 | 0.3 (121) | CAPPED at 10000 | 1.7e-02 | 1.214e-03 | 9.578e-04 | 2.172e-03 | 5.653e-03 | 0.306 | 0.4429 | 0.20 | no core found | I; 1 |
| `Z40-18-h030-lean03` | 0.4 | 18 | 0.3 (121) | CAPPED at 10000 | 1.2e-02 | 1.265e-03 | 1.000e-03 | 2.265e-03 | 5.719e-03 | 0.306 | 0.4532 | 0.20 | no core found | I; 1 |
| `Z20-12-h030-up` | 0.2 | 12 | 0.3 (81) | CAPPED at 10000 | 2.1e-03 | 4.025e-04 | 4.041e-05 | 4.430e-04 | 7.819e-04 | 0.000 | 0.2093 | 0.10 | no core found | I (1 of 3 circles); 1 (1 of 2 circles) |
| `Z20-12-h030-lean03` | 0.2 | 12 | 0.3 (81) | CAPPED at 10000 | 1.2e-03 | 6.284e-05 | 1.794e-06 | 6.463e-05 | 4.178e-04 | 0.158 | 0.2434 | 0.10 | no core found | I; 1 |
| `Z10-12-h030-up` | 0.1 | 12 | 0.3 (81) | CAPPED at 10000 | 1.8e-04 | 2.451e-05 | 1.666e-06 | 2.618e-05 | 4.927e-05 | 0.000 | 0.1041 | 0.05 | no core found | I (1 of 3 circles); 1 (1 of 2 circles) |
| `Z10-12-h030-lean03` | 0.1 | 12 | 0.3 (81) | CAPPED at 10000 | 1.7e-04 | 3.334e-06 | 7.648e-09 | 3.341e-06 | 2.529e-05 | 0.072 | 0.1290 | 0.05 | no core found | I; 1 |

**Every row was still falling at its cap.** The change of the energy per length of the middle half over the last 1000 iterations:

| Row | Sum At Iteration 9000 | Sum At 10000 | Change | Change, Percent Of The Value At 10000 |
| --- | --- | --- | --- | --- |
| `Z40-12-h030-up` | 6.5011e-03 | 6.2702e-03 | -2.31e-04 | -3.68 |
| `Z40-12-h030-lean01` | 2.6791e-03 | 2.6580e-03 | -2.11e-05 | -0.79 |
| `Z40-12-h030-lean03` | 2.8901e-03 | 2.8539e-03 | -3.61e-05 | -1.27 |
| `Z40-12-h025-up` | 8.5506e-03 | 8.2350e-03 | -3.16e-04 | -3.83 |
| `Z40-12-h025-lean01` | 2.8280e-03 | 2.8035e-03 | -2.46e-05 | -0.88 |
| `Z40-12-h025-lean03` | 2.8897e-03 | 2.8662e-03 | -2.35e-05 | -0.82 |
| `Z40-18-h030-up` | 7.0114e-03 | 6.5322e-03 | -4.79e-04 | -7.34 |
| `Z40-18-h030-lean01` | 2.2251e-03 | 2.1721e-03 | -5.30e-05 | -2.44 |
| `Z40-18-h030-lean03` | 2.3151e-03 | 2.2651e-03 | -5.00e-05 | -2.21 |
| `Z20-12-h030-up` | 4.6789e-04 | 4.4296e-04 | -2.49e-05 | -5.63 |
| `Z20-12-h030-lean03` | 6.6222e-05 | 6.4631e-05 | -1.59e-06 | -2.46 |
| `Z10-12-h030-up` | 2.6930e-05 | 2.6180e-05 | -7.50e-07 | -2.86 |
| `Z10-12-h030-lean03` | 3.3974e-06 | 3.3413e-06 | -5.61e-08 | -1.68 |

**What the words were read on.** The words read the middle half (P3). The whole box is printed beside it; read on the whole box alone the words would have been the same.

| Row | Plateau (At Iteration) | At The Cap | Percent Under | Percent Under, Whole Box | Lean | Largest Change | Break |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `Z40-12-h030-up` | 0.015818 (400) | 0.006270 | 60.36 | 32.71 | 0.000 | 0.4160 | yes |
| `Z40-12-h030-lean01` | 0.015818 (400) | 0.002658 | 83.20 | 55.27 | 0.291 | 0.4161 | yes |
| `Z40-12-h030-lean03` | 0.015818 (400) | 0.002854 | 81.96 | 54.62 | 0.297 | 0.4244 | yes |
| `Z40-12-h025-up` | 0.015842 (400) | 0.008235 | 48.02 | 26.06 | 0.000 | 0.4255 | yes |
| `Z40-12-h025-lean01` | 0.015842 (400) | 0.002803 | 82.30 | 55.51 | 0.294 | 0.4123 | yes |
| `Z40-12-h025-lean03` | 0.015842 (400) | 0.002866 | 81.91 | 55.29 | 0.295 | 0.4087 | yes |

![The energy per length of the middle half and the largest change between neighboring free nodes against the iteration, for the three starts of Z40-12 at spacings 0.3 and 0.25, with the plateau of the upright row and the bar of a break](../plots/m5_65_t_descent.png)

**Along the descent of Z40-12**, energy per length and largest change; the series of every row is in the [summary](../data/m5_65_t_summary.json):

| Iteration | `Z40-12-h030-up` | `Z40-12-h030-lean01` | `Z40-12-h030-lean03` | `Z40-12-h025-up` | `Z40-12-h025-lean01` | `Z40-12-h025-lean03` |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.043947, 0.082 | 0.044424, 0.083 | 0.048236, 0.085 | 0.044682, 0.068 | 0.045162, 0.068 | 0.049002, 0.069 |
| 100 | 0.015819, 0.056 | 0.012331, 0.136 | 0.012462, 0.138 | 0.015843, 0.049 | 0.014529, 0.064 | 0.014005, 0.084 |
| 400 | 0.015818, 0.056 | 0.007197, 0.274 | 0.007198, 0.298 | 0.015842, 0.049 | 0.007755, 0.293 | 0.007721, 0.279 |
| 500 | 0.015544, 0.302 | 0.006677, 0.301 | 0.006585, 0.320 | 0.015842, 0.049 | 0.007228, 0.288 | 0.007182, 0.291 |
| 600 | 0.015233, 0.372 | 0.006183, 0.315 | 0.006243, 0.335 | 0.015639, 0.300 | 0.006805, 0.307 | 0.006741, 0.305 |
| 1000 | 0.014249, 0.379 | 0.005070, 0.355 | 0.005255, 0.353 | 0.015047, 0.402 | 0.005727, 0.328 | 0.005639, 0.330 |
| 2000 | 0.012001, 0.417 | 0.003713, 0.398 | 0.004140, 0.386 | 0.013572, 0.430 | 0.004557, 0.360 | 0.004509, 0.359 |
| 5000 | 0.008439, 0.418 | 0.002899, 0.415 | 0.003192, 0.415 | 0.010854, 0.424 | 0.003441, 0.405 | 0.003298, 0.400 |
| 10000 | 0.006270, 0.416 | 0.002658, 0.416 | 0.002854, 0.424 | 0.008235, 0.425 | 0.002803, 0.412 | 0.002866, 0.409 |

**Where each row left the plateau: computed after the run, and no read of the plan.** The records were logged every 100 iterations, so an entry is the first logged iteration, not the first iteration. The plateau is that of the upright row of the same δ, box and spacing. The rule of P4 reads the cap, and no word follows from this table.

| Row | Plateau Of The Upright Row (At Iteration) | First More Than 1 Percent Under, Middle Half | First More Than 5 Percent Under, Middle Half: Iteration, Largest Change, Lean | First Break: Iteration, Largest Change, Percent Under | At The Cap: Percent Under |
| --- | --- | --- | --- | --- | --- |
| `Z40-12-h030-up` | 1.582e-02 (400) | 500 | 700, 0.3918, 0.000 | 500, 0.3018, 1.73 | 60.36 |
| `Z40-12-h030-lean01` | 1.582e-02 (400) | 100 | 100, 0.1359, 0.214 | 200, 0.2634, 42.05 | 83.20 |
| `Z40-12-h030-lean03` | 1.582e-02 (400) | 100 | 100, 0.1381, 0.233 | 200, 0.2333, 42.23 | 81.96 |
| `Z40-12-h025-up` | 1.584e-02 (400) | 600 | 1000, 0.4019, 0.000 | 600, 0.3004, 1.28 | 48.02 |
| `Z40-12-h025-lean01` | 1.584e-02 (400) | 100 | 100, 0.0635, 0.149 | 200, 0.2220, 38.04 | 82.30 |
| `Z40-12-h025-lean03` | 1.584e-02 (400) | 100 | 100, 0.0844, 0.217 | 200, 0.2371, 36.56 | 81.91 |
| `Z40-18-h030-up` | 1.582e-02 (300) | 500 | 700, 0.3911, 0.000 | 500, 0.3100, 2.34 | 58.70 |
| `Z40-18-h030-lean01` | 1.582e-02 (300) | 100 | 100, 0.1442, 0.220 | 200, 0.2401, 42.43 | 86.27 |
| `Z40-18-h030-lean03` | 1.582e-02 (300) | 100 | 100, 0.1389, 0.233 | 200, 0.2580, 41.32 | 85.68 |
| `Z20-12-h030-up` | 1.221e-03 (500) | 1000 | 1200, 0.1963, 0.000 | 1100, 0.1783, 4.66 | 63.72 |
| `Z20-12-h030-lean03` | 1.221e-03 (500) | 100 | 200, 0.0829, 0.135 | 300, 0.1012, 42.21 | 94.71 |
| `Z10-12-h030-up` | 8.399e-05 (800) | 1700 | 1800, 0.0800, 0.000 | 1700, 0.0515, 3.33 | 68.83 |
| `Z10-12-h030-lean03` | 8.399e-05 (800) | 300 | 300, 0.0410, 0.094 | 500, 0.0554, 41.59 | 96.02 |

The upright rows held their plateau, with a gate above the bar at every logged iteration, and left it at the logged iteration of their first break or within 100 iterations of it. On the leaning starts of Z40-12 and Z40-18 the first logged record already lay more than 5 percent under the plateau, with a lean above 0.01 and without a break; the next one, at iteration 200, held a break.

![The least gap, the largest change to a neighboring node and the lean in the plane x = 0, at the start and at the cap, for the upright row and the row started leaning by 0.3 of Z40-12 at spacing 0.3](../plots/m5_65_t_fields_z.png)

**The plane x = 0 at the cap.** The core of the start had closed gaps on the axis. At the cap no upright row had a node with a gap under $`g_{\ast}`$ in this plane, and the change by about δ sat on sheets one spacing wide. The leaning rows at δ = 0.4 kept 4 to 6 such nodes, off the axis.

| Row | Least Gap On The Axis | Smallest Least Gap Of A Node | Its Distance From The Axis | Nodes Under g* | Nodes With A Break | Nodes In The Plane |
| --- | --- | --- | --- | --- | --- | --- |
| `Z40-12-h030-up` | 0.4034 | 0.3253 | 7.82 | 0 | 553 | 6561 |
| `Z40-12-h030-lean01` | 0.3914 | 0.1325 | 0.67 | 4 | 97 | 6561 |
| `Z40-12-h030-lean03` | 0.3863 | 0.1150 | 0.67 | 6 | 97 | 6561 |
| `Z40-12-h025-up` | 0.4195 | 0.2505 | 3.88 | 0 | 544 | 9409 |
| `Z40-12-h025-lean01` | 0.3673 | 0.0956 | 0.56 | 6 | 72 | 9409 |
| `Z40-12-h025-lean03` | 0.3604 | 0.0861 | 0.56 | 6 | 63 | 9409 |
| `Z40-18-h030-up` | 0.3989 | 0.2729 | 6.16 | 0 | 550 | 14641 |
| `Z40-18-h030-lean01` | 0.3958 | 0.1639 | 0.67 | 4 | 93 | 14641 |
| `Z40-18-h030-lean03` | 0.3894 | 0.1663 | 0.67 | 4 | 69 | 14641 |
| `Z20-12-h030-up` | 0.2018 | 0.1512 | 5.47 | 0 | 514 | 6561 |
| `Z20-12-h030-lean03` | 0.1982 | 0.1868 | 0.85 | 0 | 65 | 6561 |
| `Z10-12-h030-up` | 0.0998 | 0.0844 | 7.21 | 0 | 512 | 6561 |
| `Z10-12-h030-lean03` | 0.1000 | 0.0986 | 1.53 | 0 | 32 | 6561 |

**The fall against the box (P4, printed).** The starts at spacing 0.3 in the two boxes, on both reads. The two reads order the boxes differently for the upright starts: at the cap the middle half stood 60.4 percent under its plateau in the box of half-width 12 and 58.7 in that of 18, the whole box 32.7 and 38.8. The leaning starts stood farther under in the larger box on both reads. P4 asked whether the fall is slower in the larger box; these reads give no single answer for the upright starts, and none is stated.

| Row | H | Percent Under At The Cap: Middle Half | Whole Box | First More Than 1 Percent Under: Middle Half | Whole Box | First More Than 5 Percent Under: Middle Half | Whole Box |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `Z40-12-h030-up` | 12 | 60.36 | 32.71 | 500 | 600 | 700 | 1000 |
| `Z40-18-h030-up` | 18 | 58.70 | 38.82 | 500 | 500 | 700 | 900 |
| `Z40-12-h030-lean01` | 12 | 83.20 | 55.27 | 100 | 100 | 100 | 100 |
| `Z40-18-h030-lean01` | 18 | 86.27 | 65.62 | 100 | 100 | 100 | 100 |
| `Z40-12-h030-lean03` | 12 | 81.96 | 54.62 | 100 | 100 | 100 | 100 |
| `Z40-18-h030-lean03` | 18 | 85.68 | 65.22 | 100 | 100 | 100 | 100 |

### T.6 The line of the long axis at δ = 0.3 and the charge at rest (A3)

The two rows K30-12 ended CONVERGED, and CT6 was met, so b is printed. RES was met at both spacings, with $`r_{c} / h`$ of 1.02 at spacing 0.3 and 1.23 at 0.25.

| Row | Spacing | b | U2 | U4 | UV | r_c | r_c / h | RES |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `K30-12-h030-up` | 0.3 | 0.305521 | 0.129223 | 0.077215 | 0.099082 | 0.3069 | 1.02 | yes |
| `K30-12-h025-up` | 0.25 | 0.305886 | 0.129231 | 0.077209 | 0.099446 | 0.3080 | 1.23 | yes |

The margin at spacing 0.3 is smaller than the spread between readers. The recomputation read $`r_{c}`$ from 0.2785 to 0.3093 there over eight variants of its own reader, by how the gap is interpolated between nodes; the one with a linear interpolation of the gap falls under one spacing and would carry the label UNRESOLVED of A3. The reader of the plan interpolates the field, and the label it gives stands.

M is the energy of the whole box of the charge at rest, from the ends of the ladder QB of [M5.78](m5_78_q_findings.md) that were SMOOTH and CONVERGED. No row of QZ gave a radius, so no M is printed for that ladder.

| Ladder Of M5.78 | Half-Box | Spacing | M | U2 | U4 | UV | Gate | Printed For |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QB | 6 | 0.375 | 14.2034 | 5.8634 | 5.8350 | 2.5051 | 1.8e-06 | the ladder |
| QB | 9 | 0.375 | 18.3582 | 9.3469 | 5.9425 | 3.0689 | 4.2e-06 | the ladder |
| QB | 12 | 0.375 | 22.7104 | 13.2109 | 6.1268 | 3.3728 | 3.4e-06 | the ladder |
| QB | 18 | 0.375 | 31.4674 | 21.3889 | 6.4220 | 3.6565 | 4.6e-06 | the ladder |
| QB | 9 | 0.25 | 18.4777 | 9.3536 | 6.0288 | 3.0952 | 1.1e-04 | the pair of spacings at half-box 9 |

The end at half-box 9 and spacing 0.25 is CONVERGED by the rule of [M5.42](m5_42_task_details.md), which part Q uses and whose bar on the gate is $`10^{-3}`$; its gate is 1.1e-04, above the $`10^{-5}`$ asked of the lines of this part. It enters no ratio.

| M² / b | M: Spacing, Half-Box | b: Spacing, Half-Box |
| --- | --- | --- |
| 1688.15 | 22.7104: 0.375, 12 | 0.305521: 0.3, 12 |
| 1686.13 | 22.7104: 0.375, 12 | 0.305886: 0.25, 12 |

The print is without a word, and A3 states with it why "it is not set against 2.76":

1. With the quadratic term both numbers follow the box, "so M and b are numbers of a stated box and not of the state alone".
2. "Without the quadratic term the record holds one converged charge at δ = 0.3 (half-box 6) and no line at that δ". That was the record before the run; part Q added two more CONVERGED ends without the quadratic term, and none of them gave a radius to a word.
3. The relation is stated for the chain's action, for a hedgehog whose core the potential melts and a potential proportional to $`(1 - g)^{p}`$, "while the charge at rest on OpenWave's action is a closed loop with the hedgehog outside it".
4. "And α in OpenWave's units is not read in this go."

### T.7 What was known, what was expected, what the run returned

| Source | Before The Run | The Run |
| --- | --- | --- |
| P4, known | the stored I line: 0.055144 and 0.055165 per length, $`r_{c}`$ 1.0199 and 1.0189 at spacings 0.3 and 0.25 | read again: 0.055144 and 0.055165, 1.0199 and 1.0189 |
| P4, known | the same line over the whole box: 0.0384, 0.0066 and 0.0118 for the three terms | 0.0384, 0.0066 and 0.0118 |
| A1, known | the stored row: w = 3.657, ln(H/$`r_{c}`$) = 2.465; over the whole box $`w_{2}`$ = 2.55 and $`w_{2V}`$ = 3.33 | 3.657, 2.465; on the middle half $`w_{2}`$ = 2.48 and $`w_{2V}`$ = 3.32 |
| P4, known | the probe of the upright row without the quadratic term: 0.01505 per length of the whole box at iteration 1500, 10 percent under the plateau, largest change 0.40 | at iteration 1500: 0.01505 on the whole box, 10.2 percent under; 18.6 percent under on the middle half; largest change 0.40 |
| P4, expected | "an exponent a little under 2 in the scaled rows" | 2.0663 and 1.9815 at 81 nodes, 2.0661 and 1.9814 at 97: above 2 between δ = 0.4 and 0.2, not as expected there |
| P4, expected | "above 2 in the fixed box, where the logarithm shrinks with the core" | 2.3820 and 2.3719 |
| P4, expected | "the upright line lowest with the quadratic term" | UPRIGHT IS LOWEST |
| P4, expected | "the upright start is expected to read LEAVES BY A BREAK OF THE GRID" | LEAVES BY A BREAK OF THE GRID |
| P4, expected | "no expectation is written for the leaning starts, which are where a line that leans as page 207 of the paper describes could show" | no word; T.1 and T.5 print them. The break of the upright start had a lean of zero and does not show a line that leans. The leaning starts fell with a lean and with a break, and gave no word for or against the statement of that page |
| A3, known | class K at δ = 0.32: 0.281373 and 0.281702 per length, $`r_{c}`$ = 0.3383 at spacing 0.3 | not rerun |
| A3, expected | "both rows CONVERGED, near 0.30 per length" | CONVERGED, 0.305521 and 0.305886 |
| A3, expected | "RES may read not met at spacing 0.3" | met, $`r_{c}`$ = 0.3069 |

B4 recorded one correction before the run: the 10 percent of the probe was a read of the whole box, so the outcome of the second word on the read of P3 was not known.

### T.8 Deviations and readings

The first eight are the readings of part T in B4 of Amendment 2, recorded before any row ran.

| # | The Plan's Sentence | The Reading Taken, Or What Was Done | Its Consequence |
| --- | --- | --- | --- |
| 1 | P4, "the energy per length" in the words without the quadratic term | the read of P3, over the middle half, for the plateau and for the cap | none on the words: the whole box gives the same |
| 2 | P4, "the smallest gate among its first 1000 iterations, logged every 100" | the records at iterations 100 to 1000 only | none: no row stopped before the cap |
| 3 | P2, "CONVERGED by the rule of M5.63" | the flag RESTART MOVED withholds a read on class I as well | none: no restart was made |
| 4 | P2, "The rows Z are read at their cap" | a row that ends before its cap is read at its last state | none: all 13 reached the cap |
| 5 | P2, the core blend | multiplied by 0.4/δ in the scaled rows only | the rows Z20-12 and Z10-12, which have no end, started from a blend of 0.6 |
| 6 | P2, "adds the reader's window for δ = 0.2 and 0.1" | the window of δ = 0.4 multiplied by 0.4/δ | none: it enters no read and no word |
| 7 | P4, "at both spacings a leaning start" | at least one leaning start at each spacing, the wider of two readings | none: no leaning start met the rule |
| 8 | P5, "a control not met gives no word from what it guards"; the last column of P5; CT2 and CT6 at $`L_{1} = 0.3`$ | the map of guards of B4; a control is met only when the other input returned the other answer; a second descent in CT2 and in CT6 | none on the words: every control was met. The second descents are in the sizes of T.10 |
| 9 | P5, CT1: "the analytic line of class I at H = 9, 12, 18" | at spacing 0.3, that of the ladder; the plan-time probe had used 0.5 | none: met |
| 10 | P5, CT3: "a largest change of δ between neighbors" | equal to δ to $`10^{-6}`$, and a break; the energies compared at $`L_{1} = 0.03`$ | none: met |
| 11 | P5, CT4: "the scaled blend" | on the four scaled grids and the two of the fixed box, all to be met | none: met |
| 12 | P5, CT5: "the same on the analytic K lines at those δ: 16 and 81" | one blend, that of the scaled row, on both grids, since the logarithm cancels otherwise; the grids differ in spacing | the K lines read 15.48 and 79.35 |
| 13 | P3, "circles around the axis" | the radii of T.2 around; beside, circles of radius H/8 and H/6 centered H/4 and 2H/3 off the axis; a class is named only where all valid circles agree | the class of the upright rows Z40-12 is NOT READ |
| 14 | P2, `run_cont` "with those three numbers as arguments" | scipy's loop of L-BFGS-B was written out, so that its whole workspace could be stored; the log of the symmetry defect of class J was left out | CT2 and CT6 returned the stored ends |
| 15 | P3 and P4 on the rows K30-12 | the lean and the largest change hold the turn of the line itself and are not read as a lean or a break | none |

**What the plan did not foresee.** Three facts, each with its consequence:

| Fact | Consequence |
| --- | --- |
| every leaning start without the quadratic term also broke, at a logged iteration between 200 and 500 | the word LEAVES BY LEANING, which asks for no break at the cap, was reached by no row |
| on the rows Z the axis was no longer the place of a melted core | the reader returned 0, printed as "no core found", and the summary holds RES as not met on all 13; both are reads about the axis and say nothing of a core elsewhere |
| on the upright rows Z the gap interpolated along the smaller circles around the axis fell under $`g_{\ast}`$, though no node of the plane x = 0 had such a gap | the class around was NOT READ on the two rows of Z40-12, and on the three other upright rows it rests on the largest circle only |

### T.9 Not computed, and what stays open

| Not Computed | Where The Plan Says So |
| --- | --- |
| the crossing of two lines | P11 |
| the author's own solver or files; any action but the one of P1, the author's quadratic term with the potential and no curvature term among them | P11, A1 |
| a continuum limit | P11 |
| what the lines are as particles; no cell of [`MODELS.md`](../../../../../MODELS.md) moved | P11, A5 |
| a line of class J, and a row of class K without the quadratic term | A3 |
| α in OpenWave's units | A3 |
| the magnetic dipole of a steady clock, the first run of the author's list | [M5.72](m5_72_task_details.md#a-tenth-test-the-authors-notice-of-2026-12-25-utc) |

Three questions stay open. Whether a line without the quadratic term has an end at all on this grid: every row was above its bar and still falling at 10 000 iterations. Whether a leaning line loses its energy per length without a break: the starts of this run did not separate the two. Whether the state at the cap says anything of the action in the continuum: the curvature term does not see a change of M along one direction only (P4), and the word given is that of a state the grid sets.

### T.10 Reproduction

One go is capped at 48 hours of wall time on one workstation. The items ran as single-threaded processes under [`m5_65_pool.py`](../scripts/m5_65_pool.py). From `research/scripts/`, with DIR an empty run folder whose parent holds `cap_epoch.txt`:

| Step | Command |
| --- | --- |
| the tests on toys | `python3 -I -B m5_65_t_run.py --run-dir DIR --selftest` |
| the freeze | `python3 -I -B m5_65_t_run.py --run-dir DIR --freeze` |
| one item, NAME from the table below | `python3 -I -B DIR/scripts_frozen/m5_65_t_run.py --run-dir DIR --one NAME` |
| the items that may start | `python3 -I -B DIR/scripts_frozen/m5_65_t_run.py --run-dir DIR --next` |
| the reads and the words | `python3 -I -B DIR/scripts_frozen/m5_65_t_run.py --run-dir DIR --reads --q-summary Q_SUMMARY` |
| the summary, the plots, the tables | `python3 -I -B m5_65_t_report.py --run-dir DIR --plots ../plots --tables OUT.md` |

Q_SUMMARY is the summary of [`m5_78_q_run.py`](../scripts/m5_78_q_run.py). CT2, CT6 and the read of T40-12 upright need the stored ends R-I40-030, R-I40-025 and R-K40-030 of M5.63, rebuilt by the commands of its [section S40.23](m5_63_task_details.md#s4023-the-local-arrays-and-their-regeneration).

**The frozen identity** of part T, the sha256 over the sorted per-file lines of the script and the eleven scripts it imports: `f68b6b69761cb937c27c640343ad9317018d5adb2245b78c2b7bdbc6815a0020`. The report script is outside it.

**The sizes.** An evaluation is one pass of the energy and its gradient over the grid. The size at the cap counts one evaluation per iteration; the line searches took a few more, so a row that reached its cap stands slightly above it.

| Item | Nodes Per Side | Evaluations | Node-Evaluations As Run | At The Cap |
| --- | --- | --- | --- | --- |
| `CT1` | 121 |  | 5.06e+06 | 5.06e+06 |
| `CT2` | 81 | 405, 304 | 3.77e+08 | 1.06e+10 |
| `CT3` | 81 |  | 3.19e+06 | 3.19e+06 |
| `CT4` | 97 |  | 9.01e+04 | 9.01e+04 |
| `CT6` | 81 | 452, 391 | 4.48e+08 | 1.06e+10 |
| `T40-09-h030-up` | 61 | 319 | 7.24e+07 | 2.27e+09 |
| `T40-12-h030-lean03` | 81 | 755 | 4.01e+08 | 5.31e+09 |
| `T40-18-h030-up` | 121 | 436 | 7.72e+08 | 1.77e+10 |
| `T20-24-h060-up` | 81 | 613 | 3.26e+08 | 5.31e+09 |
| `T20-24-h050-up` | 97 | 574 | 5.24e+08 | 9.13e+09 |
| `T10-48-h120-up` | 81 | 919 | 4.88e+08 | 5.31e+09 |
| `T10-48-h100-up` | 97 | 870 | 7.94e+08 | 9.13e+09 |
| `T20-12-h030-up` | 81 | 369 | 1.96e+08 | 5.31e+09 |
| `T10-12-h030-up` | 81 | 362 | 1.92e+08 | 5.31e+09 |
| `Z40-12-h030-up` | 81 | 10210 | 5.43e+09 | 5.31e+09 |
| `Z40-12-h030-lean01` | 81 | 10228 | 5.44e+09 | 5.31e+09 |
| `Z40-12-h030-lean03` | 81 | 10234 | 5.44e+09 | 5.31e+09 |
| `Z40-12-h025-up` | 97 | 10212 | 9.32e+09 | 9.13e+09 |
| `Z40-12-h025-lean01` | 97 | 10255 | 9.36e+09 | 9.13e+09 |
| `Z40-12-h025-lean03` | 97 | 10231 | 9.34e+09 | 9.13e+09 |
| `Z40-18-h030-up` | 121 | 10227 | 1.81e+10 | 1.77e+10 |
| `Z40-18-h030-lean01` | 121 | 10234 | 1.81e+10 | 1.77e+10 |
| `Z40-18-h030-lean03` | 121 | 10230 | 1.81e+10 | 1.77e+10 |
| `Z20-12-h030-up` | 81 | 10260 | 5.45e+09 | 5.31e+09 |
| `Z20-12-h030-lean03` | 81 | 10219 | 5.43e+09 | 5.31e+09 |
| `Z10-12-h030-up` | 81 | 10283 | 5.46e+09 | 5.31e+09 |
| `Z10-12-h030-lean03` | 81 | 10227 | 5.44e+09 | 5.31e+09 |
| `K30-12-h030-up` | 81 | 554 | 2.94e+08 | 5.31e+09 |
| `K30-12-h025-up` | 97 | 683 | 6.23e+08 | 9.13e+09 |
| all |  |  | 1.26e+11 | 2.18e+11 |

**The heavy fields.** The end field of every item stays local under `research/checkpoints/m5_65/run/t/states/`, one file per descent, with its sha256 in the summary's `end_fields_sha256`; each is rebuilt by the `--one` command of its item. The total energies of the box at every end, for a check of a rebuilt field:

| Row | Label | Iteration | Gate | U | U2 | U4 | UV |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `T40-09-h030-up` | CONVERGED | 288 | 6.80e-07 | 0.95678021 | 0.62028489 | 0.12860513 | 0.20789019 |
| `T40-12-h030-up` | CONVERGED | 370 | 2.66e-06 | 1.36552322 | 0.92258482 | 0.15934742 | 0.28359098 |
| `T40-12-h030-lean03` | CONVERGED | 723 | 2.03e-06 | 1.36552322 | 0.92258483 | 0.15934743 | 0.28359095 |
| `T40-12-h025-up` | CONVERGED | 422 | 7.82e-07 | 1.36570138 | 0.92248810 | 0.15939523 | 0.28381805 |
| `T40-18-h030-up` | CONVERGED | 418 | 3.86e-06 | 2.24707438 | 1.59138990 | 0.22083383 | 0.43485065 |
| `T20-24-h060-up` | CONVERGED | 482 | 2.71e-08 | 0.63510082 | 0.52924156 | 0.00998686 | 0.09587240 |
| `T20-24-h050-up` | CONVERGED | 492 | 4.01e-07 | 0.63533591 | 0.52919459 | 0.00999945 | 0.09614187 |
| `T10-48-h120-up` | CONVERGED | 802 | 4.75e-08 | 0.32099711 | 0.27651394 | 0.00040690 | 0.04407626 |
| `T10-48-h100-up` | CONVERGED | 819 | 1.86e-08 | 0.32115663 | 0.27650208 | 0.00040782 | 0.04424673 |
| `T20-12-h030-up` | CONVERGED | 333 | 9.16e-08 | 0.26108723 | 0.20882056 | 0.00734434 | 0.04492233 |
| `T10-12-h030-up` | CONVERGED | 344 | 3.08e-08 | 0.05202535 | 0.04249392 | 0.00030754 | 0.00922389 |
| `K30-12-h030-up` | CONVERGED | 518 | 4.45e-06 | 7.64550939 | 3.17082839 | 2.12677968 | 2.34790132 |
| `K30-12-h025-up` | CONVERGED | 644 | 7.87e-06 | 7.64343102 | 3.17245948 | 2.12711773 | 2.34385381 |
| `Z40-12-h030-up` | CAPPED | 10000 | 8.69e-03 | 0.27063720 | 0.00000000 | 0.21263907 | 0.05799813 |
| `Z40-12-h030-lean01` | CAPPED | 10000 | 4.68e-03 | 0.17992312 | 0.00000000 | 0.13176227 | 0.04816085 |
| `Z40-12-h030-lean03` | CAPPED | 10000 | 1.51e-02 | 0.18250924 | 0.00000000 | 0.13048483 | 0.05202441 |
| `Z40-12-h025-up` | CAPPED | 10000 | 1.37e-02 | 0.29760080 | 0.00000000 | 0.22125683 | 0.07634397 |
| `Z40-12-h025-lean01` | CAPPED | 10000 | 9.25e-03 | 0.17907136 | 0.00000000 | 0.13052548 | 0.04854589 |
| `Z40-12-h025-lean03` | CAPPED | 10000 | 1.21e-02 | 0.17995097 | 0.00000000 | 0.12991125 | 0.05003972 |
| `Z40-18-h030-up` | CAPPED | 10000 | 1.48e-02 | 0.36221471 | 0.00000000 | 0.28750150 | 0.07471321 |
| `Z40-18-h030-lean01` | CAPPED | 10000 | 1.71e-02 | 0.20351165 | 0.00000000 | 0.14535082 | 0.05816082 |
| `Z40-18-h030-lean03` | CAPPED | 10000 | 1.25e-02 | 0.20588203 | 0.00000000 | 0.14657264 | 0.05930939 |
| `Z20-12-h030-up` | CAPPED | 10000 | 2.10e-03 | 0.01876542 | 0.00000000 | 0.01491367 | 0.00385175 |
| `Z20-12-h030-lean03` | CAPPED | 10000 | 1.19e-03 | 0.01002814 | 0.00000000 | 0.00832796 | 0.00170018 |
| `Z10-12-h030-up` | CAPPED | 10000 | 1.83e-04 | 0.00118250 | 0.00000000 | 0.00095618 | 0.00022632 |
| `Z10-12-h030-lean03` | CAPPED | 10000 | 1.73e-04 | 0.00060690 | 0.00000000 | 0.00050816 | 0.00009874 |

## Part N: a closed line without a whole turn, at rest and driven

**The ask.** "A closed line without charge, started from its time derivative. In a tensor field with a quadratic gradient term it splits into −1, 0 and +1. Does it in M5?" (the author, 2026-12-24, quoted on the [task page](m5_65_task_details.md#joined-on-2026-12-25-two-runs-asked-with-version-50-of-the-chain-paper)). The run followed a closed half-turn line of the long axis, class K, on the action of P1 at δ = 0.4: six rows at rest and one driven by OpenWave's own start. The other two strengths of the drive did not run.

**The words.** Part N gave no word. Every absence below was given under [Amendment 3](m5_65_task_details.md), written after the pilot of part N had run and its numbers were known.

- **The rows at rest: no word, given by the rules of P7 and P8.** GONE, GONE LATE and STAYS ask that the energy of both rows stay within $`10^{-3}`$ of $`E(0)`$; it changed by 0.00343 on NR-30 and 0.00383 on NR-45. By P8 a word at rest also needs the four repeats of NR-30, and the comparisons CN5 to CN7 were not met, since NR-30 had no word. The reads print that no line was left from $`t = 3.25`$ on in the five rows of radius 3 and from $`t = 5.5`$ on in the row of radius 4.5, and the rule gave no word.
- **ND-2: no word, given by the rule of P7** ("other", reported as found). NO SPLIT asks for no read with more than one line, and five reads had two or three; SPLITS asks for three lines with whole turns 1, 0 and 1, and no read met it. By the rule of P8 no word could have stood either, since the repeats of ND-4 did not run.
- **ND-4 and ND-8: no word, given by the rule of Amendment 3.** They did not run: the energy of their legs moved by more than the bar at every step of the list.

The author's question, whether the line splits, was not answered for the author's start, which was not run (A2 of Amendment 1), and was not read from OpenWave's own start either (Amendment 3, the last row of its table of cases).

| What The Run Gives | What It Does Not Give |
| --- | --- |
| the time from which no line was left, in six rows at rest and one driven row, each with its step and its energy change | a word on whether the line at rest is GONE, GONE LATE or STAYS |
| the energy change of four legs at three steps, and which strengths of the drive the scheme could follow under the bar | a word on whether a driven line splits; anything on the author's own start |
| the time from which the reads of the long axis found no line | the vacuum after that time: the kinetic and static energy stayed in the held box, and what the state was then is not said |
| five controls met at their first try, among them the reader on three closed lines of the kind the word SPLITS asks for | a comparison met: none of CN5 to CN7 was |

**Scope**: one seed of class K at δ = 0.4, $`L_{1} = 0.03`$, κ = v = 1, radius 3 and 4.5, half-widths 12 and 15, spacings 0.3 and 0.25, to $`t = 12`$ and 15, one driven row; it licenses the prints below and does not license a statement that such a line goes or stays, that a driven line does or does not split, a continuum limit, or a claim on what the line is as a particle.

### The equations

The field is a real symmetric 3 × 3 matrix M on a cubic grid of spacing h, the outer shell of nodes held. The energy and the time part are those of P1:

```math
U = h^{3} \sum_{n} \Big[ L_{1} \sum_{i} \lvert \partial_{i} M \rvert^{2} + \kappa \sum_{i \lt j} \lvert [\partial_{i} M, \partial_{j} M] \rvert^{2} + v \sum_{k=1}^{3} \big( \mathrm{tr}\, M^{k} - c_{k} \big)^{2} \Big] = U_{2} + U_{4} + U_{V}, \qquad c_{k} = 1 + \delta^{k}
```

```math
T = h^{3} \sum_{n} \Big[ L_{1} \lvert R \rvert^{2} + \kappa \sum_{i} \lvert [R, \partial_{i} M] \rvert^{2} \Big], \qquad R = \partial_{t} M, \qquad E = T + U
```

with the equations of motion stepped on (M, p) by the classical fourth-order Runge-Kutta scheme:

```math
p = \frac{\partial T}{\partial R}, \qquad \partial_{t} M = R, \qquad \partial_{t} p = \frac{\partial T}{\partial M} - \frac{\partial U}{\partial M}
```

**The seed** (P6): a ring of radius $`R_{0}`$ in the plane z = 0.07, its axis through (0.11, 0.17), Ω the solid angle of its disc and d the distance to the core circle:

```math
M = \lambda_{1}(d)\, e_{1} e_{1}^{T} + \lambda_{2}(d)\, e_{2} e_{2}^{T} + \lambda_{3}(d)\, e_{3} e_{3}^{T}, \qquad e_{1} = \cos \tfrac{\Omega}{4}\, \hat{x} + \sin \tfrac{\Omega}{4}\, \hat{z}, \quad e_{2} = - \sin \tfrac{\Omega}{4}\, \hat{x} + \cos \tfrac{\Omega}{4}\, \hat{z}, \quad e_{3} = \hat{y}
```

The three lengths are the azimuthal means of the stored relaxed straight K line of M5.63 at the same distance from its axis.

**The default start** (P6, OpenWave's own): $`x_{0}`$ the x of the ring's axis, $`G_{z}`$ the generator of the turn about z, zero on the shell:

```math
\partial_{t} M = \Omega_{t}\, [G_{z}, M], \qquad \Omega_{t} = \omega_{0}\; \tfrac12 \Big( 1 + \tanh \frac{x - x_{0}}{1} \Big)\; e^{-(d/2)^{2}}
```

**The reads** (P7, with Amendment 2), every 0.25 of time:

| Read | Definition |
| --- | --- |
| a line | a connected set of 8 or more pierced plaquettes of the long axis, with its center, its radius (mean distance of the plaquette centers from their axis) and its spread |
| the whole number of a line | the degree, up to its sign, of the long axis on the smallest box of grid nodes that stays 1.5 away from every plaquette of the line and of every other line, enlarged by one spacing up to five times until it is liftable |
| the box around two lines | the same on the smallest box that holds both and stays 1.5 away from every plaquette of every line; it may hold others, which are named |
| $`t_{g}`$ | the first read time from which no line was left up to the last read |
| the energy change | the largest $`\lvert E(t) - E(0) \rvert / E(0)`$ over every step |
| the resolution, printed | $`r_{c} / (\gamma h)`$ with $`\gamma = (1 - (dR/dt)^{2})^{-1/2}`$ between two reads in a row, $`r_{c} = 0.4926`$ |

### The equation-to-code map

The lines are those of the tracked scripts, which are the frozen ones byte for byte.

| Term Or Read | Function |
| --- | --- |
| $`U_{2}, U_{4}, U_{V}`$, T, p and the forces, in one pass over the nodes | [`stage`](../scripts/m5_47_evolve.py#L225) in `m5_47_evolve.py` |
| the Runge-Kutta step | [`RK4.step`](../scripts/m5_47_evolve.py#L480) in `m5_47_evolve.py` |
| Ω | [`solid_angle`](../scripts/m5_65_n_run.py#L404) |
| $`\lambda_{1}, \lambda_{2}, \lambda_{3}`$ against d | [`stored_profile`](../scripts/m5_65_n_run.py#L462), [`line_lengths`](../scripts/m5_65_n_run.py#L437), [`Profile`](../scripts/m5_65_n_run.py#L422) |
| the seed | [`ring_field_m6`](../scripts/m5_65_n_run.py#L506) |
| $`\Omega_{t}`$ and the default start | [`drive_profile`](../scripts/m5_65_n_run.py#L517), [`driven_rate`](../scripts/m5_65_n_run.py#L524) |
| the turned seed of NR-30-L | [`turned_seed`](../scripts/m5_65_n_run.py#L531) |
| the evolution, its reads at 0.25, its saves | [`Evolution`](../scripts/m5_65_n_run.py#L688) |
| the lines | [`pierced_plaquettes`](../scripts/m5_44_loops.py#L50), [`loop_stats`](../scripts/m5_44_loops.py#L83) in `m5_44_loops.py`; [`line_read`](../scripts/m5_46_degree.py#L189) in `m5_46_degree.py` |
| the whole number on a surface | [`Surface.read`](../scripts/m5_46_degree.py#L134) in `m5_46_degree.py` |
| the box around one line, around two lines | [`box_number`](../scripts/m5_65_n_run.py#L600), [`box_of_two`](../scripts/m5_65_n_run.py#L612) |
| the printed resolution | [`resolution_print`](../scripts/m5_65_n_run.py#L668) |
| the energy change | [`drift_of`](../scripts/m5_65_n_run.py#L811) |
| the step of a row from its leg (Amendment 3) | [`row_step`](../scripts/m5_65_n_run.py#L860) |
| the words at rest, on one row and on both | [`rest_row_word`](../scripts/m5_65_n_run.py#L1395), [`rest_words`](../scripts/m5_65_n_run.py#L1404) |
| the three conditions of SPLITS, the unbroken run, the driven words | [`is_split`](../scripts/m5_65_n_run.py#L1417), [`split_runs`](../scripts/m5_65_n_run.py#L1430), [`driven_word`](../scripts/m5_65_n_run.py#L1444) |
| CN5 to CN7, and what withholds a word | [`compare_rows`](../scripts/m5_65_n_run.py#L1453), [`all_words`](../scripts/m5_65_n_run.py#L1468) |

### The controls

Each of the controls CN1 to CN4 and CN3b was met at its first try, the bar of P8 and Amendment 2 beside it. A control was met only when its other input returned the other answer. The comparisons of rows, CN5 to CN7, were not met; they are shown with the rows at rest.

| Control | Input | Bar | What It Returned | The Other Input | What That Returned | Met | Try |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CN1 | the input E1 of M5.47, step 0.015; the vacuum job V1 of M5.47 | the recorded drift and ratio, and the vacuum dispersion, each within 1 percent | drift over $`T(0)`$ $`8.018 \times 10^{-8}`$, ratio 30.13, both the recorded numbers; largest gap of the dispersion 0.000248 | E1 at twice the step | 30.13 times the recorded drift | yes | 1 |
| CN2 | the straight K line built as the seed is, at rest, to $`t = 10`$, step 0.02 | largest $`T`$ per length under 2 percent of the line's energy per length | $`2.26 \times 10^{-6}`$ on the whole box, $`2.37 \times 10^{-6}`$ on its middle half | the analytic line, blend 0.6 | 0.4997 and 0.5087 | yes | 1 |
| CN3 | two rings of radius 3 of opposite sense, a ring of radius 2 beside them | three lines; 1, 1 and 0; 0 around the first two | 1, 1, 0; 0 around the two; radii 3.01, 3.01, 2.00 | two point sources of one sign | 1 around both | yes | 1 |
| CN3b | the same with the ring of radius 2 at 4.5 from the axis | as CN3, the box around the two holding the third | 1, 1, 0; 0 around the two, which held the third and 0 sets under 8 | one ring with a whole turn, one without beside it | 1 around both | yes | 1 |
| CN4 | the seed at $`R_{0} = 4.5`$ | one line, radius within 0.15 of 4.5; 0 on a box at least 3 inside the faces | 1 line, radius 4.489; 0, 8.7 inside | the ring opened from a hedgehog | 1 | yes | 1 |

CN1 was run on the scheme at δ = 0.05, the input of M5.47. The box around the two rings of CN3 held no other line.

### The pilots

The energy change of each leg to $`t = 3`$ at the three steps. The bar is a change under $`2 \times 10^{-4}`$; each family of rows took the largest step at which its own leg passed (Amendment 3).

| Leg | Kind | $`E(0)`$ | $`T(0)`$ | At Step 0.02 | At 0.01 | At 0.005 | Factors Between Steps | The Bar | Largest Step That Passed |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NR-30 | at rest | 2.75441 | 0 | $`2.64 \times 10^{-6}`$ | $`8.12 \times 10^{-8}`$ | $`2.36 \times 10^{-9}`$ | 32.5 and 34.4 | $`2 \times 10^{-4}`$ | 0.02 |
| ND-2 | driven, $`\omega_{0} = 2`$ | 40.8472 | 36.3017 | 0.012 | 0.00139 | 0.000102 | 8.61 and 13.6 | $`2 \times 10^{-4}`$ | 0.005 |
| ND-4 | driven, $`\omega_{0} = 4`$ | 149.752 | 145.207 | 0.0336 | 0.00957 | 0.00145 | 3.51 and 6.59 | $`2 \times 10^{-4}`$ | none |
| ND-8 | driven, $`\omega_{0} = 8`$ | 585.372 | 580.827 | 0.238 | 0.0283 | 0.00944 | 8.42 and 3.00 | $`2 \times 10^{-4}`$ | none |

The leg of ND-2 passed at the smallest step only, at 0.51 of the bar. The leg of ND-4 stood 7.3 times above it at that step, and that of ND-8 47 times.

**The rows that did not run.**

| Row | Reason, As The Script Printed It |
| --- | --- |
| ND-4 | not run: its leg passed at no step (0.0336 at 0.02, 0.00957 at 0.01, 0.00145 at 0.005; the bar 0.0002) |
| ND-4-B | not run: the leg ND-4 passed at no step (0.0336 at 0.02, 0.00957 at 0.01, 0.00145 at 0.005; the bar 0.0002) |
| ND-4-D | not run: the leg ND-4 passed at no step (0.0336 at 0.02, 0.00957 at 0.01, 0.00145 at 0.005; the bar 0.0002) |
| ND-4-F | not run: the leg ND-4 passed at no step (0.0336 at 0.02, 0.00957 at 0.01, 0.00145 at 0.005; the bar 0.0002) |
| ND-8 | not run: its leg passed at no step (0.238 at 0.02, 0.0283 at 0.01, 0.00944 at 0.005; the bar 0.0002) |

The row NA, held for the author's start, had been struck by Amendment 1 (A2).

### The rows at rest: no word, and what the reads print

| Row | $`R_{0}`$ | Step | Largest Energy Change | Within $`10^{-3}`$ | No Line From $`t_{g}`$ | $`t_{g} / R_{0}`$ | Change Up To $`t_{g}`$ | First Time Over $`10^{-3}`$ | Last Read At |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NR-30 | 3 | 0.02 | 0.00343 | no | 3.25 | 1.08 | $`3.44 \times 10^{-6}`$ | 9.18 | 12 |
| NR-30-D | 3 | 0.01 | 0.000108 | yes | 3.25 | 1.08 | $`1.06 \times 10^{-7}`$ | none | 12 |
| NR-30-B | 3 | 0.02 | 0.00343 | no | 3.25 | 1.08 | $`3.45 \times 10^{-6}`$ | 9.18 | 12 |
| NR-30-F | 3 | 0.02 | 0.00634 | no | 3.25 | 1.08 | $`1.13 \times 10^{-5}`$ | 6.94 | 12 |
| NR-30-L | 3 | 0.02 | 0.00191 | no | 3.25 | 1.08 | $`2.76 \times 10^{-6}`$ | 10.74 | 12 |
| NR-45 | 4.5 | 0.02 | 0.00383 | no | 5.5 | 1.22 | $`9.65 \times 10^{-7}`$ | 10.14 | 15 |
| ND-2 | 4.5 | 0.005 | 0.00011 | yes | 7.75 | 1.72 | 0.000106 | none | 15 |

The columns up to $`t_{g} / R_{0}`$ and the last are reads of P7. "Change Up To $`t_{g}`$" and "First Time Over $`10^{-3}`$" were taken from the recorded energies by the report script after the run; no rule reads them. ND-2 is listed for its numbers; its own section is below.

**When the energy left the bound, beside when no line was left.** The energy of NR-30 and NR-30-B first changed by more than $`10^{-3}`$ of $`E(0)`$ at $`t = 9.18`$, of NR-30-F at 6.94, of NR-30-L at 10.74, of NR-45 at 10.14; no line was left from 3.25 and, on NR-45, from 5.5. An independent recomputation from the stored records gave the same times. The leg at rest of the pilot ended at $`t = 3`$, before the line closed, so it could not see the later change.

**Which rows left the bound.** The energy of NR-30, NR-30-B, NR-30-F, NR-30-L and NR-45 changed by more than $`10^{-3}`$ of $`E(0)`$ before the last read; that of NR-30-D, the row at half the step, did not. In no row did the energy rise above $`E(0)`$. In the five rows that left the bound it did so after $`t_{g}`$: at $`t_{g}`$ the change was $`3.4 \times 10^{-6}`$ on NR-30 and $`9.7 \times 10^{-7}`$ on NR-45. P7 asks for the bound over the whole row, so the rule gave no word.

**The times beside the paper's.** $`t_{g} / R_{0}`$ was 1.08 at radius 3 and 1.22 at 4.5. The author's paper gives 2 ("without the turn it is gone after 2R/c", p. 207 of version 5.0) and "about" 1 (p. 208, a line about the middle or the short axis closed to a ring; pages 215 and 216 of version 6.0), on another action. $`t_{g}`$ is known to one read, 0.25.

![Radius of the largest line against time for every row at rest and for ND-2](../plots/m5_65_n_radius.png)

![Energy change against time for every row, with the bar of P7](../plots/m5_65_n_energy.png)

**What "no line" means.** The reads of P7 are of the long axis, and a set of fewer than 8 pierced plaquettes is not a line. At the read of $`t_{g}`$ one such set remained on NR-45 and one on ND-2, and none on the five rows of radius 3; the records hold no size for it. Counting it as a line would move $`t_{g}`$ one read later, to 5.75 and to 8.

**The comparisons.** None was met. The five rows of radius 3 agreed on the time from which no line was left, 3.25. CN5 to CN7 were not met because the row NR-30 has no word, as B4 of Amendment 2 reads "the same word". The other clauses of CN5 held: the same $`t_{g}`$, and a drift ratio of 31.6 against the 8 asked.

| Comparison | Row | Repeat | Met | Word Of The Single Row / Of The Repeat | $`t_{g}`$ | Lines At The Last Read | Largest Energy Change |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CN5 | NR-30 | NR-30-D | no | no word / GONE | 3.25 / 3.25 | 0 / 0 | 0.00343 / 0.000108 |
| CN6 | NR-30 | NR-30-B | no | no word / no word | 3.25 / 3.25 | 0 / 0 | 0.00343 / 0.00343 |
| CN7 | NR-30 | NR-30-F | no | no word / no word | 3.25 / 3.25 | 0 / 0 | 0.00343 / 0.00634 |
| CN7 | NR-30 | NR-30-L | no | no word / no word | 3.25 / 3.25 | 0 / 0 | 0.00343 / 0.00191 |
| CN5 | ND-4 | ND-4-D | no | a row is missing |  |  |  |
| CN6 | ND-4 | ND-4-B | no | a row is missing |  |  |  |
| CN7 | ND-4 | ND-4-F | no | a row is missing |  |  |  |

- CN5 on NR-30: the single row had no word, since its energy left the bound, while its repeat at half the step read GONE by the same rule. A word on the repeat alone is an entry of the comparison and not a word of part N.
- CN6 and CN7 on NR-30: neither the row nor its repeats had a word, for the same reason, and a row without a word gives a comparison not met (Amendment 2, B4). $`t_{g}`$ was the same in all of them.
- CN5 to CN7 on ND-4: none of the rows ran.

**The radius at each read.** Every line in the rows at rest, and in ND-2 at the reads with one line, read a whole number of 0 on a liftable box around it. In ND-2 the entries with more than one radius are the reads of the table further down. The radius is the mean over the plaquettes of the line; the recomputation's own reader, the locus of the least gap, read the ring at $`t = 3`$ up to 0.10 smaller (0.71 against 0.78 on NR-30).

| $`t`$ | NR-30 | NR-30-D | NR-30-B | NR-30-F | NR-30-L | NR-45 | ND-2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.00 | 2.98 | 2.98 | 2.98 | 2.99 | 2.98 | 4.49 | 4.49 |
| 0.25 | 2.98 | 2.98 | 2.98 | 3.00 | 2.98 | 4.49 | 4.51 |
| 0.50 | 2.98 | 2.98 | 2.98 | 2.98 | 2.98 | 4.49 | 4.46 |
| 0.75 | 2.94 | 2.94 | 2.94 | 2.94 | 2.94 | 4.47 | 4.44 |
| 1.00 | 2.83 | 2.83 | 2.83 | 2.83 | 2.83 | 4.40 | 4.40 |
| 1.25 | 2.69 | 2.69 | 2.69 | 2.69 | 2.69 | 4.29 | 4.34 |
| 1.50 | 2.46 | 2.46 | 2.46 | 2.48 | 2.47 | 4.17 | 4.24 |
| 1.75 | 2.22 | 2.22 | 2.22 | 2.24 | 2.24 | 3.98 | 4.18 |
| 2.00 | 1.98 | 1.98 | 1.98 | 1.99 | 2.03 | 3.83 | 4.12 |
| 2.25 | 1.72 | 1.72 | 1.72 | 1.73 | 1.74 | 3.64 | 3.98 |
| 2.50 | 1.44 | 1.44 | 1.44 | 1.46 | 1.44 | 3.45 | 3.90 |
| 2.75 | 1.18 | 1.18 | 1.18 | 1.20 | 1.18 | 3.25 | 3.64 |
| 3.00 | 0.78 | 0.78 | 0.78 | 0.84 | 0.81 | 3.05 | 3.53 |
| 3.25 | no line | no line | no line | no line | no line | 2.81 | 3.42, 0.25 |
| 3.50 | no line | no line | no line | no line | no line | 2.58 | 3.28 |
| 3.75 | no line | no line | no line | no line | no line | 2.34 | 3.21 |
| 4.00 | no line | no line | no line | no line | no line | 2.08 | 2.99 |
| 4.25 | no line | no line | no line | no line | no line | 1.82 | 2.88, 0.25 |
| 4.50 | no line | no line | no line | no line | no line | 1.54 | 2.76 |
| 4.75 | no line | no line | no line | no line | no line | 1.24 | 2.40 |
| 5.00 | no line | no line | no line | no line | no line | 0.96 | 2.22 |
| 5.25 | no line | no line | no line | no line | no line | 0.66 | 2.05 |
| 5.50 | no line | no line | no line | no line | no line | no line | 1.99, 0.21, 0.27 |
| 5.75 | no line | no line | no line | no line | no line | no line | 1.74, 0.30 |
| 6.00 | no line | no line | no line | no line | no line | no line | 1.61 |
| 6.25 | no line | no line | no line | no line | no line | no line | 1.42, 0.26 |
| 6.50 | no line | no line | no line | no line | no line | no line | 1.21 |
| 6.75 | no line | no line | no line | no line | no line | no line | 1.00 |
| 7.00 | no line | no line | no line | no line | no line | no line | 0.79 |
| 7.25 | no line | no line | no line | no line | no line | no line | 0.54 |
| 7.50 | no line | no line | no line | no line | no line | no line | 0.36 |
| 7.75 | no line | no line | no line | no line | no line | no line | no line |

**The resolution at each read** ($`r_{c} / (\gamma h)`$ of the largest line; it gated nothing). "none" stands where the radius changed by 1 or more per unit time, so that γ has no value, and at the first read.

| $`t`$ | NR-30 | NR-30-D | NR-30-B | NR-30-F | NR-30-L | NR-45 | ND-2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.00 | none | none | none | none | none | none | none |
| 0.25 | 1.64 | 1.64 | 1.64 | 1.97 | 1.64 | 1.64 | 1.64 |
| 0.50 | 1.64 | 1.64 | 1.64 | 1.97 | 1.64 | 1.64 | 1.61 |
| 0.75 | 1.63 | 1.63 | 1.63 | 1.95 | 1.63 | 1.64 | 1.64 |
| 1.00 | 1.47 | 1.47 | 1.47 | 1.75 | 1.48 | 1.57 | 1.62 |
| 1.25 | 1.36 | 1.36 | 1.36 | 1.63 | 1.34 | 1.48 | 1.60 |
| 1.50 | 0.64 | 0.64 | 0.64 | 1.04 | 0.73 | 1.46 | 1.51 |
| 1.75 | 0.49 | 0.49 | 0.49 | 0.66 | 0.70 | 1.05 | 1.59 |
| 2.00 | 0.47 | 0.47 | 0.47 | 0.16 | 0.88 | 1.32 | 1.59 |
| 2.25 | none | none | none | none | none | 1.05 | 1.33 |
| 2.50 | none | none | none | none | none | 1.05 | 1.56 |
| 2.75 | none | none | none | none | none | 1.02 | none |
| 3.00 | none | none | none | none | none | 0.93 | 1.47 |
| 3.25 |  |  |  |  |  | 0.53 | 1.48 |
| 3.50 |  |  |  |  |  | 0.68 | 1.32 |
| 3.75 |  |  |  |  |  | 0.43 | 1.58 |
| 4.00 |  |  |  |  |  | none | 0.80 |
| 4.25 |  |  |  |  |  | none | 1.47 |
| 4.50 |  |  |  |  |  | none | 1.44 |
| 4.75 |  |  |  |  |  | none | none |
| 5.00 |  |  |  |  |  | none | 1.15 |
| 5.25 |  |  |  |  |  | none | 1.18 |
| 5.50 |  |  |  |  |  |  | 1.60 |
| 5.75 |  |  |  |  |  |  | none |
| 6.00 |  |  |  |  |  |  | 1.41 |
| 6.25 |  |  |  |  |  |  | 1.11 |
| 6.50 |  |  |  |  |  |  | 0.82 |
| 6.75 |  |  |  |  |  |  | 0.95 |
| 7.00 |  |  |  |  |  |  | 0.83 |
| 7.25 |  |  |  |  |  |  | 0.32 |
| 7.50 |  |  |  |  |  |  | 1.10 |

| Row | Least Printed Value | At $`t`$ | First Read Under 1 | Reads Without A Value | Largest $`\lvert dR/dt \rvert`$ Among Them |
| --- | --- | --- | --- | --- | --- |
| NR-30 | 0.473 | 2 | 1.5 | 2.25, 2.5, 2.75, 3 | 1.62 |
| NR-30-D | 0.473 | 2 | 1.5 | 2.25, 2.5, 2.75, 3 | 1.62 |
| NR-30-B | 0.473 | 2 | 1.5 | 2.25, 2.5, 2.75, 3 | 1.62 |
| NR-30-F | 0.159 | 2 | 1.75 | 2.25, 2.5, 2.75, 3 | 1.46 |
| NR-30-L | 0.704 | 1.75 | 1.5 | 2.25, 2.5, 2.75, 3 | 1.49 |
| NR-45 | 0.425 | 3.75 | 3 | 4, 4.25, 4.5, 4.75, 5, 5.25 | 1.21 |
| ND-2 | 0.323 | 7.25 | 4 | 2.75, 4.75, 5.75 | 1.43 |

The least printed value is taken over the reads that have one. The reads without a value were left out of it because the radius changed by 1 or more per unit time between the two reads, where γ does not exist, so no least value over all reads can be formed; the quantity tends to 0 as the rate tends to 1. Near the closing the printed resolution fell under one spacing in every row.

In the rows at rest the lines fell under one spacing by this measure before they closed, and then the radius fell faster than 1 per unit time. P7 had foreseen the first ("a line that closes at a speed near 1 falls under it before it goes") and had named the rows at the finer spacing as the guard; NR-30-F gave the same $`t_{g}`$ and left the bound on the energy.

**The field at the scale of the grid.** The largest change of an entry of M between two neighboring nodes, at the stored times. The report script took it from the stored fields after the run; it is not a read of the plan and no rule uses it.

| Row | $`t = 0`$ | $`t = 3`$ | $`t = 6`$ | $`t = 9`$ | $`t = 12`$ | $`t = 15`$ |
| --- | --- | --- | --- | --- | --- | --- |
| NR-30 | 0.09 | 0.45 | 0.96 | 0.88 | 1.08 |  |
| NR-30-D | 0.09 | 0.45 | 0.96 | 0.84 | 0.72 |  |
| NR-30-B | 0.09 | 0.45 | 0.96 | 0.88 | 1.08 |  |
| NR-30-F | 0.08 | 0.44 | 0.97 | 0.68 | 0.86 |  |
| NR-30-L | 0.09 | 0.44 | 1.06 | 1.12 | 0.71 |  |
| NR-45 | 0.08 | 0.13 | 1.00 | 0.87 | 0.65 | 0.61 |
| ND-2 | 0.08 | 0.51 | 0.57 | 0.64 | 0.88 | 0.92 |

It was under 0.1 at the start of every row and between 0.61 and 1.12 at every stored time from 6 on in the rows at rest, at both spacings and at both steps. At $`t = 3`$ it was 0.44 to 0.45 in the rows of radius 3.

![NR-30: the long axis and the gap in a plane through the ring's axis, at the start and at the stored times](../plots/m5_65_n_sections_nr30.png)

In the section at $`t = 3`$ the gap is low on a flat strip in the plane of the ring that reaches past the line's radius at that read, 0.78.

**After the line had closed.** At the last read of NR-30 the box still held 1.26 of kinetic energy, of 2.745 in all. The independent recomputation observed that at the stored times after the closing the middle axis comes back reversed around connected sets of plaquettes, on NR-30 around sets of 110, 536 and 204 at $`t = 6`$, 9 and 12. It is an observation and not a read of the plan. The report script counted them again:

| Row | $`t`$ | Plaquettes | Largest Connected Set | Of The Plaquettes, With An Edge At A Right Angle | Least $`\lambda_{2} - \lambda_{3}`$ |
| --- | --- | --- | --- | --- | --- |
| NR-30 | 6 | 110 | 110 | 110 | 0.002 |
| NR-30 | 9 | 554 | 536 | 554 | 0.000 |
| NR-30 | 12 | 204 | 204 | 204 | 0.001 |
| NR-30-L | 6 | 46 | 38 | 0 | 0.010 |
| NR-30-L | 9 | 8 | 4 | 0 | 0.006 |
| NR-30-L | 12 | 10 | 6 | 0 | 0.008 |
| NR-45 | 6 | 18 | 18 | 18 | 0.054 |
| NR-45 | 9 | 148 | 128 | 148 | 0.000 |
| NR-45 | 12 | 1064 | 1018 | 1064 | 0.000 |
| NR-45 | 15 | 980 | 946 | 980 | 0.000 |
| ND-2 | 9 | 0 | 0 | 0 | 0.016 |
| ND-2 | 12 | 1028 | 888 | 0 | 0.001 |
| ND-2 | 15 | 550 | 490 | 0 | 0.002 |

On NR-30 and NR-45 every such plaquette has an edge along which the middle axes of two neighboring nodes are orthogonal. There the entries $`M_{xy}`$ and $`M_{yz}`$ are 0 at every node, so an axis lies along y or in the plane of x and z, and where the two shorter lengths change order the middle axis jumps by a right angle. The sign of the product along that edge is 0, so a reversal around the plaquette is not defined, and the counts on these two rows follow from taking 0 as positive. On NR-30-L and ND-2 no edge was orthogonal. The state after the closing was not the vacuum, by its energy; the page says nothing more about it.

### The driven row ND-2, as found

The starts of every row that ran, with the energy put in:

| Row | Step | Leg | $`E(0)`$ | $`U(0)`$ | Energy Put In, $`T(0)`$ | Over $`U(0)`$ | Most Lines At A Read | Lines At The Last Read |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NR-30 | 0.02 | NR-30 | 2.75441 | 2.75441 | 0 | 0 | 1 | 0 |
| NR-30-D | 0.01 | NR-30 | 2.75441 | 2.75441 | 0 | 0 | 1 | 0 |
| NR-30-B | 0.02 | NR-30 | 2.75608 | 2.75608 | 0 | 0 | 1 | 0 |
| NR-30-F | 0.02 | NR-30 | 2.76119 | 2.76119 | 0 | 0 | 1 | 0 |
| NR-30-L | 0.02 | NR-30 | 2.78006 | 2.78006 | 0 | 0 | 1 | 0 |
| NR-45 | 0.02 | NR-30 | 4.54547 | 4.54547 | 0 | 0 | 1 | 0 |
| ND-2 | 0.005 | ND-2 | 40.8472 | 4.54547 | 36.3017 | 7.99 | 3 | 0 |

The start put 36.3 of kinetic energy into a line whose energy at rest is 4.545. The energy stayed within 0.00011 of $`E(0)`$ to $`t = 15`$, inside the bound. No line was left from $`t = 7.75`$ on, $`t_{g} / R_{0} = 1.72`$; NR-45, the same ring at rest, read 5.5.

At five reads there was more than one line:

| $`t`$ | Lines | Radii | Plaquettes | Whole Number Of Each | What No Number Stood For | Around Each Two (Lines Held Beside Them) | Around All | Sets Under 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3.25 | 2 | 3.42, 0.25 | 194, 8 | none, none | another line is inside the box or under 1.5 from it | 1 and 2: 0 (none) | 0 | 0 |
| 4.25 | 2 | 2.88, 0.25 | 184, 8 | none, none | another line is inside the box or under 1.5 from it | 1 and 2: 0 (none) | 0 | 1 |
| 5.50 | 3 | 1.99, 0.21, 0.27 | 122, 12, 10 | none, none, none | another line is inside the box or under 1.5 from it | 1 and 2: 0 (3); 1 and 3: 0 (2); 2 and 3: 0 (1) | 0 | 0 |
| 5.75 | 2 | 1.74, 0.30 | 118, 8 | none, none | another line is inside the box or under 1.5 from it | 1 and 2: 0 (none) | 0 | 1 |
| 6.25 | 2 | 1.42, 0.26 | 64, 8 | none, none | another line is inside the box or under 1.5 from it | 1 and 2: 0 (none) | 0 | 0 |

At each of them the first line was the ring and the others were small closed sets beside its driven half. None had a whole number of its own: for each, the item records give as the reason that another line was inside its box or under 1.5 from it. The number around each two and around all was 0. No read met the three conditions of SPLITS, so the longest unbroken run was none.

The outcome "other" rests on sets of 8 to 12 plaquettes with radii at or under one spacing. The limit of 8 plaquettes for a line is the plan's (P7). The next table was computed after the run and is no read of the plan: the lines there would be at every read, up to the last that had a set, for other limits. For a limit of 4 the records give bounds only, since the size of a set of fewer than 8 was not recorded; at the stored times 3 and 6 the recomputation, by its own count, read one set of 176 plaquettes at $`t = 3`$ and sets of 80, 4 and 4 at $`t = 6`$, which are 1 line and 3 lines for a limit of 4.

| $`t`$ | Plaquettes Of Each Set Of 8 Or More | Sets Under 8 | Limit 4 | Limit 8 (P7) | Limit 13 | Limit 20 |
| --- | --- | --- | --- | --- | --- | --- |
| 0.00 | 120 | 0 | 1 | 1 | 1 | 1 |
| 0.25 | 120 | 0 | 1 | 1 | 1 | 1 |
| 0.50 | 124 | 0 | 1 | 1 | 1 | 1 |
| 0.75 | 128 | 0 | 1 | 1 | 1 | 1 |
| 1.00 | 130 | 0 | 1 | 1 | 1 | 1 |
| 1.25 | 134 | 0 | 1 | 1 | 1 | 1 |
| 1.50 | 146 | 0 | 1 | 1 | 1 | 1 |
| 1.75 | 138 | 0 | 1 | 1 | 1 | 1 |
| 2.00 | 130 | 0 | 1 | 1 | 1 | 1 |
| 2.25 | 158 | 0 | 1 | 1 | 1 | 1 |
| 2.50 | 166 | 0 | 1 | 1 | 1 | 1 |
| 2.75 | 186 | 1 | 1 to 2 | 1 | 1 | 1 |
| 3.00 | 176 | 0 | 1 | 1 | 1 | 1 |
| 3.25 | 194, 8 | 0 | 2 | 2 | 1 | 1 |
| 3.50 | 182 | 3 | 1 to 4 | 1 | 1 | 1 |
| 3.75 | 188 | 3 | 1 to 4 | 1 | 1 | 1 |
| 4.00 | 196 | 2 | 1 to 3 | 1 | 1 | 1 |
| 4.25 | 184, 8 | 1 | 2 to 3 | 2 | 1 | 1 |
| 4.50 | 180 | 4 | 1 to 5 | 1 | 1 | 1 |
| 4.75 | 184 | 2 | 1 to 3 | 1 | 1 | 1 |
| 5.00 | 180 | 3 | 1 to 4 | 1 | 1 | 1 |
| 5.25 | 146 | 1 | 1 to 2 | 1 | 1 | 1 |
| 5.50 | 122, 12, 10 | 0 | 3 | 3 | 1 | 1 |
| 5.75 | 118, 8 | 1 | 2 to 3 | 2 | 1 | 1 |
| 6.00 | 80 | 2 | 1 to 3 | 1 | 1 | 1 |
| 6.25 | 64, 8 | 0 | 2 | 2 | 1 | 1 |
| 6.50 | 48 | 0 | 1 | 1 | 1 | 1 |
| 6.75 | 36 | 0 | 1 | 1 | 1 | 1 |
| 7.00 | 28 | 1 | 1 to 2 | 1 | 1 | 1 |
| 7.25 | 26 | 1 | 1 to 2 | 1 | 1 | 1 |
| 7.50 | 12 | 0 | 1 | 1 | 0 | 0 |
| 7.75 | none | 1 | 0 to 1 | 0 | 0 | 0 |

No word follows from it. ND-2 has no word in any case, since its word stands on the repeats of ND-4, which did not run.

![ND-2: the long axis and the gap at the start and at the stored times, in a plane through the axis and in the plane of the ring](../plots/m5_65_n_sections_nd2.png)

![The terms of the energy at each read, for NR-30 and ND-2](../plots/m5_65_n_terms.png)

| Condition Of SPLITS (P7, Amendment 2) | ND-2 |
| --- | --- |
| exactly three lines | at one read, $`t = 5.5`$ |
| whole numbers 1, 0 and 1 around each | at no read |
| 0 on the box around the two that read 1 | not reached |
| an unbroken run of reads spanning one unit of time | none |

The energies at the stored times, by term:

| Row | $`t`$ | $`E`$ | $`T`$ | $`U_{2}`$ | $`U_{4}`$ | $`U_{V}`$ |
| --- | --- | --- | --- | --- | --- | --- |
| NR-30 | 0 | 2.7544 | 0 | 0.8778 | 0.7621 | 1.114 |
| NR-30 | 3 | 2.7544 | 1.199 | 0.6327 | 0.803 | 0.1193 |
| NR-30 | 6 | 2.754 | 1.317 | 1.001 | 0.3028 | 0.1334 |
| NR-30 | 9 | 2.7519 | 1.108 | 0.8988 | 0.3708 | 0.3745 |
| NR-30 | 12 | 2.745 | 1.263 | 0.8149 | 0.4041 | 0.2634 |
| NR-45 | 0 | 4.5455 | 0 | 1.684 | 1.19 | 1.671 |
| NR-45 | 3 | 4.5455 | 1.364 | 1.206 | 1.368 | 0.6076 |
| NR-45 | 6 | 4.5455 | 2.434 | 0.8084 | 1.231 | 0.07202 |
| NR-45 | 9 | 4.5424 | 2.188 | 1.195 | 0.9521 | 0.2069 |
| NR-45 | 12 | 4.5371 | 1.745 | 1.453 | 0.7299 | 0.6085 |
| NR-45 | 15 | 4.528 | 1.997 | 1.382 | 0.6287 | 0.5203 |
| ND-2 | 0 | 40.847 | 36.3 | 1.684 | 1.19 | 1.671 |
| ND-2 | 3 | 40.843 | 18.5 | 7.512 | 9.774 | 5.052 |
| ND-2 | 6 | 40.843 | 18.81 | 8.747 | 9.489 | 3.801 |
| ND-2 | 9 | 40.843 | 18.6 | 10 | 9.145 | 3.093 |
| ND-2 | 12 | 40.843 | 18.02 | 10.56 | 8.909 | 3.359 |
| ND-2 | 15 | 40.843 | 17.68 | 11.01 | 8.727 | 3.43 |

### Known before the run, expected, and returned

| Stated Before | Where | Returned |
| --- | --- | --- |
| every closed vortex loop followed before on other actions unwound | P6, on record | the prints above: no line at the last read of any row |
| the reader's answers on CN3 and CN4, probed without a core at spacing 0.5 | P8 | the same numbers with the lengths of P6 at spacing 0.3 |
| the two inputs of CN3b, probed without a core | Amendment 2 | the same numbers |
| CN2 had not been probed: if not met in three tries, part N does not run | P11 | met at the first try |
| the legs NR-30 and ND-8 | Amendment 3 | known when the amendment was written |
| the drafter's expectation, not scored: "the legs of ND-2 and ND-4 are not expected to pass" | Amendment 3 | the leg of ND-2 passed at step 0.005 with 0.000102 against $`2 \times 10^{-4}`$ and at neither larger step; the leg of ND-4 passed at none |
| a word of ND-2 needs the repeats of ND-4, so without them it "runs and is printed without a word" | Amendment 3 | so it was; the rule of P7 gave none either |
| the rows at rest run at step 0.02; "Their guard is the condition of P7" | Amendment 3 | the condition was not kept by five of the six rows |

### Deviations and readings

**The amendments.** Amendment 1 struck the row NA. Amendment 2 corrected the other input of CN3 (1 around two sources of one sign, not 2), let the box around two lines hold a third, added CN3b, and read "at reads spanning at least one unit of time" as an unbroken run. Amendment 3, written with the first pilot's numbers known, lifted the rule by which no row would have run, gave each family its own leg, and left ND-8 out.

**Readings recorded before any row ran** (Amendment 2, B4):

| Sentence | Reading | Consequence In This Run |
| --- | --- | --- |
| P8, the last column | a control is met only when its other input returned the other answer | all five did |
| P8, "the same word" as the row | a row without a word gives its comparison as not met; for the rows at rest the rule is read on the single row and on its repeat | CN5, CN6 and CN7 were not met on NR-30 |
| P8, CN2 | half-width 12, spacing 0.3, the step of the rows at rest; T per length on the whole box and on its middle half | both reads were far under the bar |
| P8, CN3 | half-width 15, spacing 0.3, the rings at heights ±5, the third centered 9 from their axis | none |
| P6, the lengths of the seed | the plane x = 0, 72 directions, to a distance of 12; beyond, the departure from the vacuum falls with the square of the distance | none |
| P6, reads every 0.25 | at step 0.02 every second read fell between two steps and was read on the cubic interpolant of the field and its rate | the energies printed at those reads are linear between the two steps |
| P7, STAYS | read on either row, the energy condition asked of both | no line was left at a last read |
| P7, $`r_{c}`$ | 0.4926 for both spacings | none |

**Readings of the script beside the page.** A row or a repeat that did not reach its last read would have given a comparison not met; every row reached it. ND-2 waited for the leg of ND-4 as well as for its own. Both new legs ran at all three steps.

**Two identities.** CN1, CN3, CN3b, CN4 and the first pilot ran from the first frozen scripts; the script was then changed for Amendment 3 and frozen again. The items of the first identity were kept, by a list written by hand.

**What the run showed that the plan had not foreseen.**

- The leg at rest ended at $`t = 3`$, one read before the lines of radius 3 were gone. The change of the energy passed the bound of P7 later, at $`t = 9.18`$ on NR-30. So the pilot chose a step that the rows did not keep to their ends.
- The finer spacing, meant as the guard on a closing core, changed the energy more (0.00634 against 0.00343).
- In ND-2 the reader found closed sets of 8 or more plaquettes with radii of 0.2 to 0.3, at or under one spacing. By P7 each counts as a line, and they alone kept the reads from meeting the condition of NO SPLIT; by P8 no word could have stood either way, since the word of ND-2 stands on the repeats of ND-4, which did not run.

### Not computed, and left open

- The author's start of the splitting run, a merger run forward on this action, and the two stronger drives (ND-4, ND-8).
- The share of a ring's energy that leaves as light, a continuum limit, the author's own solver or files, any action but that of P1 (P11).
- Point defects of the long axis: the readers of P7 do not read them.
- Why the energy falls faster at the later times, and at which step the rows at rest would keep the bound at every spacing: only NR-30-D ran at a smaller step.
- Whether a word at rest would stand under a rule that asks for the bound only up to $`t_{g}`$: the frozen rule does not ask that, and no such word is given.

### Reproduction

From the research folder, with the run folder `checkpoints/m5_65/run/n` (local, not tracked). The scripts ran from its frozen copy, identity `0625884d6e442abb284043ce8a51c87c29c040ada854cea870edd7a56359d3f7`; the items named above under the first identity ran under `39332e41d25a4a0247698eff1539d94b80cd02f02064fd4b9c811b5ab6cad00d`. A new run needs a run folder of its own whose parent holds `cap_epoch.txt`.

```bash
python -I -B scripts/m5_65_n_run.py --run-dir DIR --selftest
python -I -B scripts/m5_65_n_run.py --run-dir DIR --freeze
python -I -B DIR/scripts_frozen/m5_65_n_run.py --run-dir DIR --next
python -I -B DIR/scripts_frozen/m5_65_n_run.py --run-dir DIR --one NAME
python -I -B DIR/scripts_frozen/m5_65_n_run.py --run-dir DIR --reads
python -I -B scripts/m5_65_n_report.py --run-dir DIR --summary --figures
```

One go is capped at 48 hours of wall time on one workstation. The size of an item is four evaluations per node and step; "at the cap" is its size at the smallest step of the pilots (half of it for NR-30-D). CN1 also ran its record backward, as M5.47 does.

| Item (`--one <name>`) | Kind | Nodes Per Side | Node-Evaluations At The Cap | As Run |
| --- | --- | --- | --- | --- |
| `CN1` | control | 33 | $`1.32 \times 10^{9}`$ | $`1.32 \times 10^{9}`$ |
| `CN2` | control | 81 | $`8.5 \times 10^{9}`$ | $`2.13 \times 10^{9}`$ |
| `CN3` | control | 101 | $`2.06 \times 10^{6}`$ | $`2.06 \times 10^{6}`$ |
| `CN3b` | control | 101 | $`2.06 \times 10^{6}`$ | $`2.06 \times 10^{6}`$ |
| `CN4` | control | 101 | $`2.06 \times 10^{6}`$ | $`2.06 \times 10^{6}`$ |
| `PILOT` | pilot | 81 and 101 | $`6.56 \times 10^{9}`$ | $`6.56 \times 10^{9}`$ |
| `PILOT-ND2` | pilot | 101 | $`4.33 \times 10^{9}`$ | $`4.33 \times 10^{9}`$ |
| `PILOT-ND4` | pilot | 101 | $`4.33 \times 10^{9}`$ | $`4.33 \times 10^{9}`$ |
| `NR-30` | row | 81 | $`5.1 \times 10^{9}`$ | $`1.28 \times 10^{9}`$ |
| `NR-30-D` | row | 81 | $`1.02 \times 10^{10}`$ | $`2.55 \times 10^{9}`$ |
| `NR-30-B` | row | 101 | $`9.89 \times 10^{9}`$ | $`2.47 \times 10^{9}`$ |
| `NR-30-F` | row | 97 | $`8.76 \times 10^{9}`$ | $`2.19 \times 10^{9}`$ |
| `NR-30-L` | row | 81 | $`5.1 \times 10^{9}`$ | $`1.28 \times 10^{9}`$ |
| `NR-45` | row | 101 | $`1.24 \times 10^{10}`$ | $`3.09 \times 10^{9}`$ |
| `ND-2` | row | 101 | $`1.24 \times 10^{10}`$ | $`1.24 \times 10^{10}`$ |

The items sum to $`4.39 \times 10^{10}`$ node-evaluations as run. The fields at $`t = 0`$, at every 3 units of time and at the last read, and the energies at every step, are local (`states/<row>/` in the run folder); `--one <row>` rebuilds them, after the pilots and controls that `--next` puts before it. Two local inputs are needed: the relaxed K line of M5.63 (`R-K40-030`, regenerated as its page states) and the state B0a of M5.46.

An AI agent wrote the scripts and this part of the page; a second AI agent read the script against the plan before anything ran, and another read its change for Amendment 3 before it was frozen again. An independent AI agent recomputed this part from the stored fields and records with its own code; it refuted no result, and its observations are named as its own above.

### Records of part N

- Plan and amendments: [`m5_65_task_details.md`](m5_65_task_details.md), P6 to P9, Amendments 1 (A2), 2 and 3
- The run: [`m5_65_n_run.py`](../scripts/m5_65_n_run.py); the report: [`m5_65_n_report.py`](../scripts/m5_65_n_report.py)
- Imported unchanged: [`m5_47_evolve.py`](../scripts/m5_47_evolve.py), [`m5_47_waves.py`](../scripts/m5_47_waves.py), [`m5_47_reads.py`](../scripts/m5_47_reads.py), [`m5_46_degree.py`](../scripts/m5_46_degree.py), [`m5_44_loops.py`](../scripts/m5_44_loops.py), [`m5_42_eq42.py`](../scripts/m5_42_eq42.py), [`m5_62_e_seeds.py`](../scripts/m5_62_e_seeds.py)
- Plan-time probes: [`m5_65_probe_rings.py`](../scripts/m5_65_probe_rings.py), [`m5_65_probe_rings_b.py`](../scripts/m5_65_probe_rings_b.py), [output](../data/m5_65_plan_probes.txt)
- Summary: [`m5_65_n_summary.json`](../data/m5_65_n_summary.json)
- Plots: [radius](../plots/m5_65_n_radius.png), [energy change](../plots/m5_65_n_energy.png), [energy terms](../plots/m5_65_n_terms.png), [sections of NR-30](../plots/m5_65_n_sections_nr30.png), [sections of ND-2](../plots/m5_65_n_sections_nd2.png)

## What was checked, and by whom

Every check below was made by an AI agent in a context of its own. None of them wrote the script or the text it checked, and each was asked to refute, not to confirm.

| When | What Was Checked | What It Found |
| --- | --- | --- |
| before any item ran | the script of part T, read against the plan | no departure that would change a read, a word or a control; nine points, among them two rulings on the words without the quadratic term (the read of P3 alone, the plateau from logged records only), recorded in B4 of Amendment 2 |
| before any item ran | the script of part N, read against the plan | one clause that kept a word from ever being given (the box around two lines) and three clauses left open; settled by Amendment 2 |
| before it was final | Amendment 2, two refuting reads and two checks of its quotations and numbers | four faults, then two, all in the wording of the draft; a loosening of the comparisons CN5 to CN7 in the first draft was withdrawn for the stricter reading |
| after the pilot, before any row of part N | Amendment 3, two refuting reads | two overstatements of why the driven leg failed, and one sentence that would have lifted a second stop rule; corrected before it was final |
| after Amendment 3, before any row of part N | the changed script of part N, read against the page | no row could run at a step other than its family's; nothing outside the pilot logic had changed |
| after the run | part T, recomputed from the stored fields with independent code | below |
| after the run | part N, recomputed from the stored fields and records with independent code | below |

**The recomputation of part T.** Its own energy by term, its own gradient, core-radius reader, class reader and seeds; the part's script was not imported.

| Claim | Verdict | Its Numbers |
| --- | --- | --- |
| the three terms per length and of the whole box, 26 ends | confirmed | largest difference $`1.1 \times 10^{-11}`$ |
| the gates of the ends, the lean, the largest change between neighbors | confirmed | every end with the quadratic term and both ends K30-12 under their bars |
| UPRIGHT IS LOWEST | confirmed | the two ends $`5.7 \times 10^{-12}`$ apart, relative; 55 trial leans of its own on the upright end all raised the energy |
| LEAVES BY A BREAK OF THE GRID | confirmed | 60.36 and 48.02 percent under the plateau; largest change 1.04 δ and 1.06 δ |
| no word LEAVES BY LEANING | confirmed | the leaning starts 82 to 83 percent under, each with a break |
| CT1 to CT6, CT5 and the ladder of CT1 | confirmed | seeds 1.00006 and 1.00003, the K input 2.2501; the ladder 0.99317 and 0.99712; CT5 0.9938 and 0.9787; the reruns of CT2 and CT6 equal the stored ends bit for bit |
| the prints of P4, A1 and A3 | confirmed | within $`4 \times 10^{-5}`$; b 0.305521 and 0.305886; M²/b 1688.146 and 1686.131 |
| the core radius of the rows of class I | qualified | a cubic interpolation of the gap reads 0.1 to 2.3 percent lower than the reader's |
| the core radius and RES of K30-12 | qualified | 0.2785 to 0.3093 at spacing 0.3 over eight variants of its reader; one of them falls under one spacing |

It could not check the plateaus and the logged records between the start and the end of a row, since no field is stored between them, and it reran no descent, so UPRIGHT IS LOWEST rests on one leaning start at one spacing and on its trial fields.

**The recomputation of part N.** Its own energy on all 37 stored fields, its own kinetic energy from the stored momenta, its own seeds, its own whole number on closed surfaces and its own locus of the line; the controls CN3, CN3b and CN4 rebuilt.

| Claim | Verdict | Its Numbers |
| --- | --- | --- |
| the three terms of the static energy, 37 fields | confirmed | relative difference at most $`4 \times 10^{-13}`$ on two terms and $`4 \times 10^{-11}`$ on the curvature term |
| the kinetic energy and E at the last read, 7 rows | confirmed | to $`5 \times 10^{-14}`$; the same changes of the energy |
| the seeds; the kinetic energy of the three drives | confirmed | within $`7.1 \times 10^{-6}`$ per entry; 36.3017, 145.207 and 580.827 |
| the changes of the energy in the pilots and in every row | confirmed | from the stored series |
| the whole number 0 of a single line | confirmed | at t = 0 and 3 on every row and at t = 6 on ND-2 |
| the time at which no line was left | qualified | the stored fields bracket it only (a line at t = 3 and none at 6; on ND-2 at 6 and 9); the times to a quarter come from the records |
| the radii of the small rings | qualified | its locus of the least gap reads up to 0.10 smaller than the reader at t = 3 |
| CN1 to CN4 and CN3b | confirmed | CN3 and CN3b: 1, 1, 0 and 0, with the third line inside the box on CN3b |
| no word on the rows at rest; no word on ND-2; CN5 to CN7 not met | confirmed | by its own application of the rules |

One observation of that recomputation did not hold as stated and is printed with its correction in part N: counts of plaquettes around which the middle axis reverses, after the line had closed, which on NR-30 and NR-45 follow from a sign taken at an exact right angle. It could not check the reads of ND-2 with more than one line against a field, since none is stored at those times, nor the time evolution itself, the pilots and CN2 beyond their stored series.

## Records

| Record | Where |
| --- | --- |
| the plan, the amendments, the author's words | [`m5_65_task_details.md`](m5_65_task_details.md) |
| the scripts of part T | [`m5_65_t_run.py`](../scripts/m5_65_t_run.py), [`m5_65_t_report.py`](../scripts/m5_65_t_report.py) |
| the pool | [`m5_65_pool.py`](../scripts/m5_65_pool.py) |
| the summary of part T | [`m5_65_t_summary.json`](../data/m5_65_t_summary.json) |
| the plots of part T | [descent](../plots/m5_65_t_descent.png), [fields without the quadratic term](../plots/m5_65_t_fields_z.png), [fields with it](../plots/m5_65_t_fields_quadratic.png), [logarithm](../plots/m5_65_t_logarithm.png) |
| the plan-time probes | [`m5_65_plan_probes.txt`](../data/m5_65_plan_probes.txt) |
| the charge at rest | [`m5_78_q_findings.md`](m5_78_q_findings.md) |
| the stored lines | [`m5_63_task_details.md`](m5_63_task_details.md) |
