# M5.78, part Q, findings: does the loop of a charge at rest keep a radius of its own when the box grows?

## 1. What this is

> The record of part Q of [M5.78](m5_78_task_details.md#task-planning-2026-12-25-the-second-part-q-what-holds-the-loop-of-a-charge-at-rest) under its plan (sections Q1 to Q5) and the print of section A3 of [M5.65](m5_65_task_details.md#a3-two-rows-of-a-line-of-the-long-axis-at-δ--03-and-a-print-for-the-second-run-of-the-authors-list-of-2026-12-25), run once from one frozen set of scripts, identity `401244c11bb0fdb98a0007e089f14fae28033a428a2b4775b31b72bab833cd6f`. Two kinds of numbers were formed after the run and are marked as such: the reads of the stored fields in § 4, § 5 and § 7, and those of the recomputation. Every number of a table is printed from [`m5_78_q_summary.json`](../data/m5_78_q_summary.json) by [`m5_78_q_report.py`](../scripts/m5_78_q_report.py), apart from the numbers of the recomputation in the last section but one, which are its own.

**The ask.** The third of the three runs the author named with version 5.0 of the chain paper: "The core of a charge at rest. The curvature term and a potential of the lengths don't hold it. Which term of M5 does?" Part Q answered one part of it, as its scope states: "whether the loop has a radius that does not follow the box, with the quadratic term and without it. It gives no word on which single term holds the loop beyond that comparison."

**What ran.** The unit charge was relaxed at rest with the faces held, in growing boxes, at four values of the coefficient $`L_1`$ of the quadratic gradient term and without that term: 24 rows, three controls before them and two controls read from their ends. Every item finished; nothing was cut.

**The words,** each returned by the rule of section Q3 between the two largest boxes of its ladder, where the box grew by a half. Two of them do not stand as words of the plan: after the run an independent recomputation found ends outside the symmetric sector, which the plan states for every ladder and the script did not read, and the read of § 4 confirmed it. That is a ruling made after the words were seen: Q3 and Q4 as written return SATURATES and NEITHER, and Q1 and Q5 state the sector without a clause that withholds a word.

| Ladder | δ | L₁ | Half-Boxes Read | The Script's Rule Returned | Stands As A Word Of The Plan | The Two Changes Of The Radius, % (Reader, Second Method) | Under The Bar Of 5 By, Points |
| --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 0.05 | 0.03 | 15, 22.5 | SATURATES | yes | +0.00, +0.00 | 5.00, 5.00 |
| QB | 0.3 | 0.03 | 12, 18 | SATURATES | yes | +4.36, +4.55 | 0.64, 0.45 |
| QC | 0.3 | 0.01 | 12, 18 | SATURATES | no: Q1 and Q5, the end at half-box 12 and the end at half-box 18 are outside the symmetric sector | +3.15, +3.49 | 1.85, 1.51 |
| QD | 0.3 | 0.1 | 18, 27 | NEITHER | no: Q1 and Q5, the end at half-box 27 is outside the symmetric sector | +13.82, +13.24 | not under it |
| QE | 0.3 | 0.3 | 18, 27 | NEITHER | yes | +30.12, +30.49 | not under it |
| QZ | 0.3 | 0 | 12, 18 | no word | none was returned | four pairings of two starts, § 7 | withheld |

SATURATES says that the radius changed by less than 5 percent between those two boxes, by both methods. It does not say that the radius had stopped: on QB the radius was still rising at the largest box, 3.780, 4.622, 4.944, 5.159, and the last step stood 0.64 and 0.45 points under the bar (§ 5). That margin is smaller than the step of the second method's search, 1.8 to 1.9 percent of the radius; the finer search and the recomputation's own line, +4.53 and +4.55 percent, are not reads of the plan. Whether the ends of QB on half-boxes 12 and 18, the two the word reads, are minima was not settled by the recomputation (the last section but one).

| What The Run Gives | What It Does Not Give |
| --- | --- |
| at $`L_1`$ = 0.03, for δ = 0.3 and δ = 0.05, a loop in the symmetric sector whose radius changed by under 5 percent when the box grew by a half | a radius in an unbounded box: no extrapolation in the box was made |
| at $`L_1`$ = 0.3 (δ = 0.3), a loop in the symmetric sector that still grew at half-box 27, more slowly than the box | a law of that growth |
| at $`L_1`$ = 0.01 and 0.1 (δ = 0.3), ends that left the symmetric sector: at 0.01 from half-box 9 on, at 0.1 on half-box 27 | a word of the plan at those two coefficients |
| without the quadratic term, the radii, energies and largest changes between neighbors of ten states, seven of them at the cap | a word on whether the curvature term and the potential of the lengths alone give the loop a radius: in the plan's words, "a ladder of QZ without a word leaves the sentence open on OpenWave" |
| the three terms of every end | which single term holds the loop |

**Scope**: the unit charge on the action of section 2, relaxed at rest from the seed of M5.42 with the faces held, on cubic boxes of half-width 6 to 27 at spacings 0.5, 0.375 and 0.25; it licenses the three words that stand, QA, QB and QE, each for the symmetric sector, and the printed numbers of these states, and it licenses no radius without a box, no statement on a ladder outside the symmetric sector, on a state without the quadratic term, on the author's chain action or on a particle, and no move of any mark.

## 2. The action, the relaxation and the reads

**The action** (section P1 of M5.65). $`M(x)`$ is a real symmetric 3×3 matrix on a cubic grid of spacing h, half-box H, with the faces held:

```math
U = h^{3} \sum_{n} \Big[ L_{1} \sum_{i} \lvert \partial_{i} M \rvert^{2} + \kappa \sum_{i \lt j} \lvert [\partial_{i} M, \partial_{j} M] \rvert^{2} + v \sum_{k=1}^{3} \big( \mathrm{tr}\, M^{k} - c_{k} \big)^{2} \Big] = U_{2} + U_{4} + U_{V} , \qquad c_{k} = 1 + \delta^{k}
```

with κ = v = 1. $`U_2`$ is the quadratic gradient term, $`U_4`$ the curvature term, $`U_V`$ the potential of the lengths, whose vacuum has the lengths 1, δ, 0. The differences are one-sided and the sum is averaged over their eight orientations.

**The start and the faces.** With n the radial direction and m the author's second axis on the sphere around the center, $`\bar m = (1 + \delta)/3`$ and r the distance to the center, the seed is

```math
M_{0}(x) = \bar m \, \mathbf{1} + \tanh \frac{r}{1.2} \, \big( n n^{T} + \delta \, m m^{T} - \bar m \, \mathbf{1} \big)
```

and the outer shell of nodes keeps its values.

**The relaxation** (Q1). L-BFGS-B on the six components of every free node, stops at 1000, 3000 and 10 000 iterations, the cap; for QZ a cap of 20 000, which is one more stop. With g the largest entry of $`\lvert \partial U / \partial m \rvert / h^{3}`$, the gate, and I the inertia of a rigid turn about the radial axis (M5.42):

```math
\mathrm{CONVERGED}: \quad g \le 10^{-3} \quad \text{and either an end by the function tolerance, or} \quad \frac{\lvert \Delta U \rvert}{\lvert U \rvert} , \ \frac{\lvert \Delta I \rvert}{\lvert I \rvert} \le 10^{-3} \ \text{since the stop before}
```

SMOOTH: no node holds more than 1 percent of I, and none that holds more than $`10^{-4}`$ of it holds more than 50 times the mean of its 26 neighbors.

**The loop** (M5.44). The long axis is the eigenvector of the largest length, known up to its sign. A plaquette is pierced when the axis comes back reversed around it. The loop is the largest connected set of pierced plaquettes; with $`p_k`$ their centers, c the mean of these and ν the direction of their least spread,

```math
R = \frac{1}{K} \sum_{k=1}^{K} \big\lvert (p_{k} - c) - \big( (p_{k} - c) \cdot \nu \big) \nu \big\rvert
```

The spread is the standard deviation of the same distances, and the distance off the plane the root mean square of $`(p_k - c) \cdot \nu`$. The second method takes, on 72 half planes through the axis $`c + \zeta \nu`$, the place of the smallest gap of the two larger lengths of the interpolated field; its radius is the mean of the 72 distances to the axis. Its search runs on a grid of step h/4 laid from the reader's R (§ 5).

**The whole turn** (M5.46). On a closed cube of nodes cut into triangles (a, b, c), with the axis lifted to one sign,

```math
\lvert q \rvert = \Big\lvert \frac{1}{4 \pi} \sum_{t} 2 \arctan \frac{n_{a} \cdot (n_{b} \times n_{c})}{1 + n_{a} \cdot n_{b} + n_{b} \cdot n_{c} + n_{c} \cdot n_{a}} \Big\rvert
```

read only where no triangle is pierced and the gap is above 0.2 everywhere on the surface.

**The rates under a dilation.** For $`M(x) \to M(x / s)`$ in open space the three terms go as s, 1/s and s³, so their rates at s = 1 are

```math
\frac{d U_{2}}{d s} = U_{2} , \qquad \frac{d U_{4}}{d s} = - U_{4} , \qquad \frac{d U_{V}}{d s} = 3 \, U_{V}
```

In a box with held faces they do not sum to zero, and the wall carries the rest; they are printed without a word.

**The words** (Q3), between the two largest boxes a and b of a ladder at its coarser spacing:

```math
\text{SATURATES:} \ \Big\lvert \frac{R_{b}}{R_{a}} - 1 \Big\rvert \lt 0.05 , \qquad \text{SCALES WITH THE BOX:} \ \Big\lvert \frac{R_{b} / H_{b}}{R_{a} / H_{a}} - 1 \Big\rvert \lt 0.05 , \qquad \text{each by both methods}
```

and NEITHER otherwise. A radius went to a word only from an end that was SMOOTH and CONVERGED, with 40 plaquettes or more, R of at least 4 spacings, one loop, and at most 1 percent of the nodes at a gap under 0.05; for QZ, only when both starts gave such an end with radii within 5 percent of each other.

**The equation-to-code map.** Line anchors in the tracked scripts, which equal their frozen copies.

| Term Or Read | Script | Function (Line Anchor) |
| --- | --- | --- |
| U₂, U₄, U_V and the gradient of U | [`m5_42_eq42.py`](../scripts/m5_42_eq42.py) | [`kernel`](../scripts/m5_42_eq42.py#L107), [`Model`](../scripts/m5_42_eq42.py#L345) |
| the seed and the frame on the faces | [`m5_42_eq42.py`](../scripts/m5_42_eq42.py) | [`vacuum_frame`](../scripts/m5_42_eq42.py#L58), [`Model`](../scripts/m5_42_eq42.py#L345) |
| the descent, its stops, CONVERGED | [`m5_42_relax.py`](../scripts/m5_42_relax.py) | [`run_path`](../scripts/m5_42_relax.py#L165) |
| SMOOTH | [`m5_42_relax.py`](../scripts/m5_42_relax.py) | [`reads`](../scripts/m5_42_relax.py#L121) |
| the optimizer's loop and its memory | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`Descent`](../scripts/m5_78_q_run.py#L410), [`relax`](../scripts/m5_78_q_run.py#L508) |
| the list of rows, the continued rows | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`catalog`](../scripts/m5_78_q_run.py#L134), [`stored_stop`](../scripts/m5_78_q_run.py#L561), [`run_row`](../scripts/m5_78_q_run.py#L575) |
| pierced plaquettes, the loop, R | [`m5_44_loops.py`](../scripts/m5_44_loops.py) | [`pierced_plaquettes`](../scripts/m5_44_loops.py#L50), [`group`](../scripts/m5_44_loops.py#L74), [`loop_stats`](../scripts/m5_44_loops.py#L83) |
| the second method | [`m5_44_loops.py`](../scripts/m5_44_loops.py) | [`second_method`](../scripts/m5_44_loops.py#L101) |
| the whole turn on a surface | [`m5_46_degree.py`](../scripts/m5_46_degree.py) | [`Surface`](../scripts/m5_46_degree.py#L91) |
| the box surface, the largest cube | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`whole_turn`](../scripts/m5_78_q_run.py#L630), [`cube_read`](../scripts/m5_78_q_run.py#L623) |
| the rates under a dilation | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`dilation_rates`](../scripts/m5_78_q_run.py#L657) |
| the largest change between neighbors | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`largest_jump`](../scripts/m5_78_q_run.py#L650) |
| what lets a radius go to a word | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`objections`](../scripts/m5_78_q_run.py#L684), [`qz_gives_radius`](../scripts/m5_78_q_run.py#L711), [`qz_objections`](../scripts/m5_78_q_run.py#L717) |
| SATURATES, SCALES WITH THE BOX, NEITHER | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`changes`](../scripts/m5_78_q_run.py#L724), [`rule`](../scripts/m5_78_q_run.py#L732), [`ladder_word`](../scripts/m5_78_q_run.py#L775) |
| CQ1, CQ2, CQ3 | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`control_cq1`](../scripts/m5_78_q_run.py#L803), [`control_cq2`](../scripts/m5_78_q_run.py#L824), [`control_cq3`](../scripts/m5_78_q_run.py#L841) |
| CQ4, CQ5 | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`read_cq4`](../scripts/m5_78_q_run.py#L897), [`read_cq5`](../scripts/m5_78_q_run.py#L920) |
| the ring without a whole turn | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`ring_solid_angle`](../scripts/m5_78_q_run.py#L860), [`line_lengths`](../scripts/m5_78_q_run.py#L874), [`neutral_ring`](../scripts/m5_78_q_run.py#L884) |
| M of A3 | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) | [`charge_energy`](../scripts/m5_78_q_run.py#L1147) |

## 3. The controls

The five controls were set before the run (Q4). CQ1 to CQ3 ran before the rows, and each was met at its first try; CQ4 and CQ5 were read from the ends. CQ1, CQ2 and CQ3 guard every word, CQ4 the word of the ladder it reads, CQ5 the words of QA, QB, QC and QZ.

| Control | What It Guards | Met | On The Input That Must Give The Other Answer |
| --- | --- | --- | --- |
| CQ1, the relaxation | every word | yes | with $`L_1`$ = 0.1 the energy and the radius both differ |
| CQ2, the loop reader | every word | yes | a uniform field: 0 loops, 0 pierced plaquettes |
| CQ3, the rule | every word | yes | the stored base states: SATURATES |
| CQ4, the whole turn | the ladder's word | yes, on all six ladders | the ring without a whole turn: 0 |
| CQ5, the spacing | the ladder's word | yes on QA, QB, QC; **no on QZ** | the stored states without the quadratic term on half-box 6: 19.4 percent apart, outside 3 |

**CQ1.** Input: the seed at δ = 0.05, $`L_1`$ = 0.03, half-box 8, spacing 0.5. Bar: U within $`10^{-6}`$ of the stored end's, recomputed from the stored field; one loop, its radius within 0.01 of 3.293. The new driver returned the stored energy to every digit of a double.

| Input | L₁ | U | U Less The Stored End's | Loops | Radius | Second Method | Iterations | U Agrees | Radius Agrees |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| the control | 0.03 | 27.300867 | 0.0e+00 | 1 | 3.293 | 3.293 | 817 | yes | yes |
| the other input | 0.1 | 51.543855 | 2.4e+01 | 1 | 4.102 | 4.102 | 468 | no | no |

**CQ2.** Input: the twelve manufactured loops of M5.44. Bar: one loop, the radius within half a spacing.

| Spacing | Radius Made | Normal | Loops | Radius Read | Off By | Bar (h / 2) | Second Method |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.375 | 3 | z | 1 | 2.948 | 0.052 | 0.1875 | 2.948 |
| 0.375 | 3 | (1, -1, 0) | 1 | 2.945 | 0.055 | 0.1875 | 2.951 |
| 0.375 | 4.25 | z | 1 | 4.254 | 0.004 | 0.1875 | 4.249 |
| 0.375 | 4.25 | (1, -1, 0) | 1 | 4.210 | 0.040 | 0.1875 | 4.218 |
| 0.375 | 7 | z | 1 | 6.997 | 0.003 | 0.1875 | 6.991 |
| 0.375 | 7 | (1, -1, 0) | 1 | 7.000 | 0.000 | 0.1875 | 7.000 |
| 0.25 | 3 | z | 1 | 2.951 | 0.049 | 0.125 | 2.955 |
| 0.25 | 3 | (1, -1, 0) | 1 | 2.976 | 0.024 | 0.125 | 2.979 |
| 0.25 | 4.25 | z | 1 | 4.208 | 0.042 | 0.125 | 4.205 |
| 0.25 | 4.25 | (1, -1, 0) | 1 | 4.226 | 0.024 | 0.125 | 4.230 |
| 0.25 | 7 | z | 1 | 6.983 | 0.017 | 0.125 | 6.990 |
| 0.25 | 7 | (1, -1, 0) | 1 | 6.995 | 0.005 | 0.125 | 7.007 |

**CQ3.** Input: the stored ladder of M5.42 at $`L_1`$ = 0.3. Bar: NEITHER, +36 and -9 percent in whole percents by the reader, as M5.44 recorded.

| Input | Radii (Reader) | Radii (Second) | Change Of The Radius, % (Reader, Second) | Change Of R / H, % (Reader, Second) | The Rule |
| --- | --- | --- | --- | --- | --- |
| L₁ = 0.3, half-boxes 12 and 18 | 7.674, 10.465 | 7.627, 10.459 | +36.4, +37.1 | -9.1, -8.6 | NEITHER |
| the base states, half-boxes 8 and 10 | 3.293, 3.293 | 3.293, 3.293 | +0.0, +0.0 | -20.0, -20.0 | SATURATES |

**CQ4.** Input: every end, the stored ones included. Bar: 1 on the largest liftable cube around the loop that stays two spacings inside the faces. All 37 ends read 1, each on the largest cube the bar allows. The other input was the closed line without a whole turn of section P6 of M5.65, at radius 4.5 in half-box 15, spacing 0.3: the reader found 1 loop of radius 4.489, and its cube of half-width 14.4 read 0.

| Ladder | Ends Read | Ends That Read 1 | Half-Width Of The Cube In The Half-Box | Met |
| --- | --- | --- | --- | --- |
| QA | 7 | 7 | 7 in 8, 9 in 10, 14 in 15, 21.5 in 22.5, 7.5 in 8 (h = 0.25), 9.5 in 10 (h = 0.25), 14.5 in 15 (h = 0.25) | yes |
| QB | 5 | 5 | 5.25 in 6, 8.25 in 9, 11.25 in 12, 17.25 in 18, 8.5 in 9 (h = 0.25) | yes |
| QC | 5 | 5 | 5.25 in 6, 8.25 in 9, 11.25 in 12, 17.25 in 18, 8.5 in 9 (h = 0.25) | yes |
| QD | 5 | 5 | 5.25 in 6, 8.25 in 9, 11.25 in 12, 17.25 in 18, 26.25 in 27 | yes |
| QE | 5 | 5 | 5.25 in 6, 8.25 in 9, 11.25 in 12, 17.25 in 18, 26.25 in 27 | yes |
| QZ | 10 | 10 | 5.25 in 6, 8.25 in 9, 11.25 in 12, 17.25 in 18, 5.5 in 6 (h = 0.25), 8.5 in 9 (h = 0.25) | yes |

**CQ5.** Input: the two spacings on one box. Bar: the two radii within 3 percent of each other, over the smaller one, both from ends that can give a radius.

| Ladder | Half-Box | Start Of The Coarser Row | Radius, Coarser | Radius, Finer | Apart, % | Apart By The Second Method, % | Ends Not CONVERGED | Pair Met |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 15 | seed | 3.389 | 3.361 | 0.82 | 0.82 | none | yes |
| QB | 9 | seed | 4.622 | 4.629 | 0.17 | 0.14 | none | yes |
| QC | 9 | seed | 4.408 | 4.471 | 1.43 | 1.87 | none | yes |
| QZ | 6 | seed | 3.150 | 3.768 | 19.60 | 18.78 | spacing 0.25 | no |
| QZ | 6 | end of QB | 3.727 | 3.768 | 1.09 | 0.13 | spacing 0.25 | no |
| QZ | 9 | seed | 3.291 | 3.878 | 17.84 | 18.85 | spacing 0.25, spacing 0.375 | no |
| QZ | 9 | end of QB | 4.306 | 3.878 | 11.03 | 12.62 | spacing 0.25 | no |

QD and QE have no pair of their own, as Q4 states: M5.44 read 4.097, 4.100 and 4.103 at three spacings on half-box 6 at $`L_1`$ = 0.3.

## 4. The sector of every end, read after the run

Q1: "Every ladder is in the symmetric sector of M5.42, the one the mirror-averaged stencil reaches from the seed." Q5: "every ladder is stated as the symmetric sector; the broken sector is not read", and the broken sector is on the list "Not in part Q". The script held this as a statement and printed no read of it. After the run an AI agent recomputed part Q with code of its own and reported ends that are not mirror symmetric. The reads of this section were then made from the stored fields by the report script; no descent was rerun.

**How the record tells its two sectors apart.** M5.42 (section 10): "The frame is symmetric under the x and y mirrors. The upper state keeps that symmetry to 10⁻⁷, and at the center its long axis lies along z, with the two smaller eigenvalues equal"; "The lower state breaks it by 0.84 in the largest entry: at the center its long axis lies along the diagonal" of the plane z = 0. M5.44 (section 8): "The sector is the placement of the loop", around the z axis in the symmetric sector, on the face diagonal in the broken one. Read here, with $`R_x = \mathrm{diag}(-1, 1, 1)`$, $`R_y = \mathrm{diag}(1, -1, 1)`$ and the largest entry over all nodes:

```math
D_{x} = \max_{x, a, b} \big\lvert \big( R_{x} \, M(R_{x} x) \, R_{x} - M(x) \big)_{ab} \big\rvert , \qquad D_{y} \ \text{with} \ R_{y} , \qquad D_{xy} \ \text{with} \ R_{x} R_{y}
```

The seed has the mirrors x and y to rounding; it does not have the mirror z, which it breaks by δ. The mirror test of M5.42's gate 2 is a test of the functional, met at rounding by the averaged stencil on any state, and tells no sector. On states of M5.42 whose sector is on record the read returns both answers:

| State Of M5.42 | Its Sector There | Mirror x | Mirror y | Both | Long Axis At The Center, Degrees Off z | The Two Smaller Lengths There | Normal Of The Loop, Degrees Off z | Radius | Off Its Plane |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| r4_hb6_L0.3 j0 | symmetric | 6.0e-08 | 7.6e-08 | 1.6e-08 | 0.0 | 0.151, 0.152 | 0.0 | 4.097 | 0.79 |
| r4_hb9_L0.3 j0 | symmetric | 4.7e-08 | 2.1e-07 | 1.6e-07 | 0.0 | 0.148, 0.149 | 0.0 | 5.967 | 0.85 |
| g3x_avg_g33 j0f | broken | 8.4e-01 | 8.4e-01 | 7.8e-06 | 90.0 | 0.114, 0.194 | 89.9 | 4.259 | 0.29 |
| g3b_avg_hb9 j0b | broken | 8.8e-01 | 8.8e-01 | 5.0e-06 | 90.0 | 0.109, 0.190 | 89.9 | 6.162 | 0.35 |

Every end of part Q:

| Ladder | Half-Box | Spacing | Start | Mirror x | Mirror y | Both | Long Axis At The Center, Degrees Off z | The Two Smaller Lengths There | Normal Of The Loop, Degrees Off z | Sector |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 8 | 0.5 | seed | 5.6e-05 | 7.3e-05 | 7.4e-05 | 0.0 | 0.026, 0.026 | 0.0 | symmetric |
| QA | 10 | 0.5 | seed | 6.9e-05 | 4.3e-04 | 4.3e-04 | 0.0 | 0.026, 0.026 | 0.0 | symmetric |
| QA | 15 | 0.5 | seed | 4.6e-06 | 2.9e-04 | 2.9e-04 | 0.0 | 0.026, 0.026 | 0.0 | symmetric |
| QA | 22.5 | 0.5 | seed | 1.1e-04 | 7.3e-05 | 1.1e-04 | 0.0 | 0.026, 0.026 | 0.0 | symmetric |
| QA | 8 | 0.25 | seed | 1.4e-04 | 9.5e-05 | 1.4e-04 | 0.0 | 0.025, 0.025 | 0.0 | symmetric |
| QA | 10 | 0.25 | seed | 3.2e-04 | 2.6e-04 | 3.2e-04 | 0.0 | 0.025, 0.025 | 0.0 | symmetric |
| QA | 15 | 0.25 | seed | 3.8e-04 | 4.9e-05 | 3.8e-04 | 0.0 | 0.025, 0.025 | 0.0 | symmetric |
| QB | 6 | 0.375 | seed | 9.9e-06 | 1.0e-05 | 1.1e-05 | 0.0 | 0.147, 0.147 | 0.0 | symmetric |
| QB | 9 | 0.375 | seed | 7.3e-06 | 4.5e-06 | 5.9e-06 | 0.0 | 0.147, 0.148 | 0.0 | symmetric |
| QB | 12 | 0.375 | seed | 1.1e-05 | 1.3e-05 | 1.3e-05 | 0.0 | 0.147, 0.148 | 0.0 | symmetric |
| QB | 18 | 0.375 | seed | 2.1e-05 | 7.5e-06 | 2.1e-05 | 0.0 | 0.147, 0.148 | 0.0 | symmetric |
| QB | 9 | 0.25 | seed | 1.5e-05 | 2.0e-05 | 1.7e-05 | 0.0 | 0.147, 0.148 | 0.0 | symmetric |
| QC | 6 | 0.375 | seed | 1.0e-05 | 4.9e-06 | 1.0e-05 | 0.0 | 0.147, 0.148 | 0.0 | symmetric |
| QC | 9 | 0.375 | seed | 3.4e-01 | 3.4e-01 | 4.1e-05 | 0.0 | 0.147, 0.148 | 0.0 | **outside** |
| QC | 12 | 0.375 | seed | 4.5e-01 | 4.5e-01 | 7.7e-05 | 0.0 | 0.146, 0.148 | 0.0 | **outside** |
| QC | 18 | 0.375 | seed | 5.0e-01 | 5.0e-01 | 1.3e-04 | 0.0 | 0.146, 0.149 | 0.0 | **outside** |
| QC | 9 | 0.25 | seed | 4.2e-01 | 4.2e-01 | 3.9e-05 | 0.0 | 0.147, 0.148 | 0.0 | **outside** |
| QD | 6 | 0.375 | seed | 9.9e-08 | 4.5e-08 | 5.4e-08 | 0.0 | 0.148, 0.149 | 0.0 | symmetric |
| QD | 9 | 0.375 | seed | 2.1e-07 | 2.1e-07 | 1.3e-07 | 0.0 | 0.147, 0.148 | 0.0 | symmetric |
| QD | 12 | 0.375 | seed | 2.1e-07 | 3.2e-07 | 1.1e-07 | 0.0 | 0.147, 0.148 | 0.0 | symmetric |
| QD | 18 | 0.375 | seed | 1.4e-05 | 1.4e-05 | 1.0e-06 | 0.0 | 0.147, 0.148 | 0.0 | symmetric |
| QD | 27 | 0.375 | seed | 2.5e-01 | 2.5e-01 | 5.2e-06 | 0.0 | 0.025, 0.273 | 0.0 | **outside** |
| QE | 6 | 0.375 | seed | 6.0e-08 | 7.6e-08 | 1.6e-08 | 0.0 | 0.151, 0.152 | 0.0 | symmetric |
| QE | 9 | 0.375 | seed | 4.7e-08 | 2.1e-07 | 1.6e-07 | 0.0 | 0.148, 0.149 | 0.0 | symmetric |
| QE | 12 | 0.375 | seed | 6.8e-09 | 6.7e-09 | 6.1e-09 | 0.0 | 0.148, 0.148 | 0.0 | symmetric |
| QE | 18 | 0.375 | seed | 1.7e-08 | 1.6e-08 | 5.3e-09 | 0.0 | 0.148, 0.148 | 0.0 | symmetric |
| QE | 27 | 0.375 | seed | 4.5e-08 | 4.5e-08 | 2.2e-08 | 0.0 | 0.147, 0.147 | 0.0 | symmetric |
| QZ | 6 | 0.375 | seed | 3.9e-01 | 2.4e-06 | 3.9e-01 | 0.0 | 0.116, 0.178 | 0.0 | **outside**, one mirror kept |
| QZ | 6 | 0.375 | end of QB | 4.6e-06 | 1.1e-05 | 7.1e-06 | 0.0 | 0.126, 0.169 | 0.0 | symmetric |
| QZ | 9 | 0.375 | seed | 9.5e-01 | 9.5e-01 | 6.7e-01 | 0.1 | 0.143, 0.156 | 7.7 | **outside** |
| QZ | 9 | 0.375 | end of QB | 6.6e-01 | 6.6e-01 | 6.1e-01 | 0.0 | 0.146, 0.148 | 0.0 | **outside** |
| QZ | 12 | 0.375 | seed | 9.6e-01 | 9.1e-01 | 9.5e-01 | 2.7 | 0.146, 0.154 | 13.9 | **outside** |
| QZ | 12 | 0.375 | end of QB | 7.3e-01 | 8.0e-01 | 8.2e-01 | 0.3 | 0.074, 0.223 | 0.0 | **outside** |
| QZ | 18 | 0.375 | seed | 9.3e-01 | 9.3e-01 | 7.9e-01 | 0.6 | 0.077, 0.235 | 29.1 | **outside** |
| QZ | 18 | 0.375 | end of QB | 7.4e-01 | 7.4e-01 | 7.5e-01 | 0.8 | 0.010, 0.296 | 1.8 | **outside** |
| QZ | 6 | 0.25 | seed | 6.9e-01 | 6.9e-01 | 6.0e-01 | 0.0 | 0.148, 0.157 | 0.0 | **outside** |
| QZ | 9 | 0.25 | seed | 7.4e-01 | 7.4e-01 | 7.4e-01 | 0.3 | 0.123, 0.169 | 0.2 | **outside** |

**What it shows.** On QA, QB and QE every end is in the symmetric sector. On QC the ends at half-boxes 9 (both spacings), 12 and 18 break both mirrors, by 0.34 to 0.50 in an entry of M, and on QD the end at half-box 27 by 0.25; their other ends are symmetric. No end lies between 4.3e-04 and 0.24, so the divide of 0.01, set after the run, decides nothing. These five ends are outside the symmetric sector, and they are not the broken state of M5.42 either: they keep the half turn about z that both mirrors make together, to 1.3e-04 or better, the long axis at the center lies along z, and the loop lies around the z axis. On QD at half-box 27 the two smaller lengths at the center are 0.025 and 0.273, where every symmetric end of QB, QC, QD and QE has them equal to 0.0011 or better. On QZ one end of ten is symmetric.

The mirrors at the stops at 1000 and 3000 iterations, those of M5.42 for the continued rows included:

| Ladder | Half-Box | Spacing | Start | Stop At | Mirror x | Mirror y | Both | Radius | Second Method | Gate | Sector |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 15 | 0.5 | seed | 1000 | 9.2e-06 | 3.1e-04 | 3.1e-04 | 3.389 | 3.389 | 3.9e-05 | symmetric |
| QA | 22.5 | 0.5 | seed | 1000 | 1.4e-04 | 9.6e-05 | 1.4e-04 | 3.389 | 3.389 | 4.1e-04 | symmetric |
| QA | 15 | 0.25 | seed | 1000 | 3.9e-04 | 6.2e-05 | 3.9e-04 | 3.361 | 3.361 | 4.3e-03 | symmetric |
| QB | 18 | 0.375 | seed | 1000 | 5.5e-05 | 1.9e-05 | 5.5e-05 | 5.159 | 5.191 | 3.8e-05 | symmetric |
| QB | 9 | 0.25 | seed | 1000 | 1.6e-04 | 1.9e-04 | 1.9e-04 | 4.629 | 4.605 | 1.2e-03 | symmetric |
| QC | 9 | 0.375 | seed | 1000 | 1.8e-04 | 1.8e-04 | 3.6e-05 | 4.315 | 4.279 | 1.4e-05 | symmetric |
| QC | 9 | 0.375 | seed | 3000 | 3.4e-01 | 3.4e-01 | 1.3e-04 | 4.408 | 4.397 | 2.5e-05 | **outside** |
| QC | 12 | 0.375 | seed | 1000 | 6.0e-04 | 5.9e-04 | 2.2e-04 | 4.390 | 4.410 | 3.1e-04 | symmetric |
| QC | 12 | 0.375 | seed | 3000 | 4.5e-01 | 4.5e-01 | 1.3e-03 | 4.721 | 4.707 | 1.5e-04 | **outside** |
| QC | 18 | 0.375 | seed | 1000 | 1.0e-03 | 7.8e-04 | 2.2e-04 | 4.449 | 4.460 | 7.4e-03 | symmetric |
| QC | 18 | 0.375 | seed | 3000 | 5.0e-01 | 5.0e-01 | 4.1e-04 | 4.875 | 4.875 | 1.1e-04 | **outside** |
| QC | 9 | 0.25 | seed | 1000 | 1.8e-04 | 2.6e-04 | 1.6e-04 | 4.309 | 4.326 | 1.3e-02 | symmetric |
| QC | 9 | 0.25 | seed | 3000 | 4.3e-01 | 4.4e-01 | 3.4e-02 | 4.495 | 4.487 | 3.8e-03 | **outside** |
| QD | 27 | 0.375 | seed | 1000 | 2.1e-01 | 2.1e-01 | 8.2e-04 | 9.065 | 9.071 | 5.0e-02 | **outside** |
| QE | 27 | 0.375 | seed | 1000 | 2.0e-07 | 9.4e-08 | 1.7e-07 | 13.617 | 13.648 | 2.2e-05 | symmetric |
| QZ | 6 | 0.375 | end of QB | 1000 | 1.5e-02 | 1.2e-02 | 6.9e-03 | 3.847 | 3.826 | 2.9e-01 | **outside** |
| QZ | 6 | 0.375 | end of QB | 3000 | 1.5e-04 | 5.7e-04 | 6.6e-04 | 3.727 | 3.709 | 3.0e-03 | symmetric |
| QZ | 9 | 0.375 | seed | 1000 | 3.6e-02 | 3.9e-02 | 2.1e-02 | 3.486 | 3.416 | 4.0e-01 | **outside** |
| QZ | 9 | 0.375 | seed | 3000 | 4.4e-01 | 4.4e-01 | 4.4e-01 | 3.169 | 2.951 | 5.7e-01 | **outside** |
| QZ | 9 | 0.375 | end of QB | 1000 | 6.0e-01 | 6.0e-01 | 6.0e-01 | 4.341 | 4.352 | 2.3e-01 | **outside** |
| QZ | 9 | 0.375 | end of QB | 3000 | 6.6e-01 | 6.6e-01 | 6.6e-01 | 4.329 | 4.349 | 2.5e-02 | **outside** |
| QZ | 12 | 0.375 | seed | 1000 | 9.6e-02 | 1.2e-01 | 1.2e-01 | 3.607 | 3.540 | 5.5e-01 | **outside** |
| QZ | 12 | 0.375 | seed | 3000 | 7.5e-01 | 7.4e-01 | 7.5e-01 | 3.298 | 2.874 | 1.3e-01 | **outside** |
| QZ | 12 | 0.375 | end of QB | 1000 | 6.1e-01 | 6.9e-01 | 6.9e-01 | 4.630 | 4.663 | 2.8e-01 | **outside** |
| QZ | 12 | 0.375 | end of QB | 3000 | 6.9e-01 | 7.7e-01 | 7.7e-01 | 4.627 | 4.661 | 1.7e-01 | **outside** |
| QZ | 18 | 0.375 | seed | 1000 | 1.6e-02 | 2.7e-02 | 1.5e-02 | 3.609 | 3.494 | 2.1e+00 | **outside** |
| QZ | 18 | 0.375 | seed | 3000 | 5.6e-01 | 6.6e-01 | 6.6e-01 | 3.393 | 3.270 | 2.0e-01 | **outside** |
| QZ | 18 | 0.375 | end of QB | 1000 | 6.2e-01 | 6.2e-01 | 6.2e-01 | 4.690 | 4.639 | 2.4e-01 | **outside** |
| QZ | 18 | 0.375 | end of QB | 3000 | 7.3e-01 | 7.3e-01 | 7.3e-01 | 4.626 | 4.636 | 9.3e-02 | **outside** |
| QZ | 6 | 0.25 | seed | 1000 | 2.5e-02 | 2.4e-02 | 3.4e-02 | 3.611 | 3.519 | 1.9e+00 | **outside** |
| QZ | 6 | 0.25 | seed | 3000 | 5.9e-01 | 5.9e-01 | 5.9e-01 | 3.765 | 3.700 | 3.6e-01 | **outside** |
| QZ | 9 | 0.25 | seed | 1000 | 2.4e-01 | 1.8e-01 | 2.2e-01 | 3.737 | 3.604 | 2.1e+00 | **outside** |
| QZ | 9 | 0.25 | seed | 3000 | 6.5e-01 | 6.3e-01 | 6.3e-01 | 3.895 | 3.850 | 2.3e+00 | **outside** |

On QC the stops at 1000 iterations were still symmetric and those at 3000 were not. The reason M5.42 gave for its ladder has this exception in it: "a mirror-symmetric functional keeps the symmetry of a symmetric seed unless an instability breaks it". The recomputation looked for one on the symmetric stop of QC at half-box 9, among changes odd under the mirror x, and reached a curvature of -1.5e-03 in its units, negative; the value is an upper bound of the lowest one. That search was not repeated here.

The two sets of numbers side by side, where the recomputation printed them:

| Ladder | Half-Box | Spacing | Field | Mirrors x, y (This Script) | Mirrors x, y (Recomputation) | Radius (Reader) | Radius Of The Line, Least To Largest (Recomputation) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| QB | 18 | 0.375 | end | 2.1e-05, 7.5e-06 | 2.1e-05, 7.5e-06 | 5.159 | 5.179 (5.154 to 5.205) |
| QB | 18 | 0.375 | stop at 1000 | 5.5e-05, 1.9e-05 | 5.5e-05, 1.9e-05 | 5.159 | 5.179 (5.154 to 5.205) |
| QC | 12 | 0.375 | end | 4.5e-01, 4.5e-01 | 4.5e-01, 4.5e-01 | 4.723 | 4.717 (4.675 to 4.767) |
| QC | 12 | 0.375 | stop at 1000 | 6.0e-04, 5.9e-04 | 6.0e-04, 5.9e-04 | 4.390 | 4.408 (4.330 to 4.497) |
| QC | 12 | 0.375 | stop at 3000 | 4.5e-01, 4.5e-01 | 4.5e-01, 4.5e-01 | 4.721 | 4.717 (4.675 to 4.767) |
| QC | 18 | 0.375 | end | 5.0e-01, 5.0e-01 | 5.0e-01, 5.0e-01 | 4.872 | 4.891 (4.844 to 4.942) |
| QC | 18 | 0.375 | stop at 1000 | 1.0e-03, 7.8e-04 | 1.0e-03, 7.8e-04 | 4.449 | 4.455 (4.375 to 4.543) |
| QC | 18 | 0.375 | stop at 3000 | 5.0e-01, 5.0e-01 | 5.0e-01, 5.0e-01 | 4.875 | 4.891 (4.844 to 4.942) |
| QC | 9 | 0.25 | end | 4.2e-01, 4.2e-01 | 4.2e-01, 4.2e-01 | 4.471 | 4.487 (4.418 to 4.557) |
| QC | 9 | 0.25 | stop at 1000 | 1.8e-04, 2.6e-04 | 1.8e-04, 2.6e-04 | 4.309 | 4.326 (4.247 to 4.411) |
| QC | 9 | 0.25 | stop at 3000 | 4.3e-01, 4.4e-01 | 4.3e-01, 4.4e-01 | 4.495 | 4.489 (4.404 to 4.572) |
| QC | 9 | 0.375 | end | 3.4e-01, 3.4e-01 | 3.4e-01, 3.4e-01 | 4.408 | 4.405 (4.337 to 4.478) |
| QC | 9 | 0.375 | stop at 1000 | 1.8e-04, 1.8e-04 | 1.8e-04, 1.8e-04 | 4.315 | 4.282 (4.194 to 4.377) |
| QC | 9 | 0.375 | stop at 3000 | 3.4e-01, 3.4e-01 | 3.4e-01, 3.4e-01 | 4.408 | 4.405 (4.337 to 4.478) |
| QD | 27 | 0.375 | end | 2.5e-01, 2.5e-01 | 2.5e-01, 2.5e-01 | 9.023 | 9.010 (8.581 to 9.485) |
| QD | 27 | 0.375 | stop at 1000 | 2.1e-01, 2.1e-01 | 2.1e-01, 2.1e-01 | 9.065 | 9.059 (8.878 to 9.250) |

**The consequence, by a ruling made after the words were seen.** Q1 and Q5 state the sector; they hold no clause that withholds a word, and Q3 and Q4 as written return SATURATES on QC and NEITHER on QD. The ruling taken, the stricter of the two readings: a ladder whose two largest boxes hold an end outside the symmetric sector is not read by part Q. SATURATES on QC and NEITHER on QD are what the script's rule returned, and they do not stand as words of the plan. On QD the ends stored by M5.42, half-boxes 6 to 18, are symmetric; M5.44 "gave that coefficient no word, and its radii stand" (section P9 of M5.65), and nothing here touches them.

QC, the symmetric stops beside the ends. The stops are not ends: only the one on half-box 9 at spacing 0.375 and the one on half-box 12 had their gate under 1e-3, none had ended, and no word was asked of them.

| Half-Box | Spacing | Symmetric Stop, Iteration | Its Radius | Second Method | Radius Of The Line (Recomputation) | Its U | Its Gate | Radius Of The End, Outside The Sector | Second Method Of The End | U Of The End |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 9 | 0.375 | 1000, a stop and not an end | 4.315 | 4.279 | 4.282 | 11.970020 | 1.4e-05 | 4.408 | 4.397 | 11.956749 |
| 12 | 0.375 | 1000, a stop and not an end | 4.390 | 4.410 | 4.408 | 13.701827 | 3.1e-04 | 4.723 | 4.707 | 13.649338 |
| 18 | 0.375 | 1000, a stop and not an end | 4.449 | 4.460 | 4.455 | 16.956500 | 7.4e-03 | 4.872 | 4.872 | 16.869368 |
| 9 | 0.25 | 1000, a stop and not an end | 4.309 | 4.326 | 4.326 | 12.068325 | 1.3e-02 | 4.471 | 4.480 | 12.037390 |

## 5. The radius against the box

![The radius of the loop against the half-box for the six ladders, by both methods and at both spacings, with the band of 5 percent that the word reads](../plots/m5_78_q_radius.png)

*The radius of the loop against the half-box. Filled circles are CONVERGED ends, open ones are not; the black bars are the second method; the band is 5 percent either side of the radius on the smaller of the two boxes that the rule reads. Squares are ends outside the symmetric sector; the diamonds on QC are its symmetric stops at 1000 iterations. Each panel has its own vertical scale, from zero.*

What the rule returned on every pairing, with the distance of each change to the bar (negative: over it):

| Ladder | δ | L₁ | Half-Boxes | The Script's Rule Returned | Stands As A Word Of The Plan | Starts | Change Of The Radius, % (Reader, Second) | Distance Under The Bar Of 5, Points | Change Of R / H, % (Reader, Second) | The Rule On This Pairing |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 0.05 | 0.03 | 15 to 22.5 | SATURATES | yes | seed | +0.00, +0.00 | +5.00, +5.00 | -33.3, -33.3 | SATURATES |
| QB | 0.3 | 0.03 | 12 to 18 | SATURATES | yes | seed | +4.36, +4.55 | +0.64, +0.45 | -30.4, -30.3 | SATURATES |
| QC | 0.3 | 0.01 | 12 to 18 | SATURATES | no: Q1 and Q5, the end at half-box 12 and the end at half-box 18 are outside the symmetric sector | seed | +3.15, +3.49 | +1.85, +1.51 | -31.2, -31.0 | SATURATES |
| QD | 0.3 | 0.1 | 18 to 27 | NEITHER | no: Q1 and Q5, the end at half-box 27 is outside the symmetric sector | seed | +13.82, +13.24 | -8.82, -8.24 | -24.1, -24.5 | NEITHER |
| QE | 0.3 | 0.3 | 18 to 27 | NEITHER | yes | seed | +30.12, +30.49 | -25.12, -25.49 | -13.3, -13.0 | NEITHER |
| QZ | 0.3 | 0 | 12 to 18 | no word | none was returned | seed and seed | -1.01, -8.50 | +3.99, -3.50 | -34.0, -39.0 | NEITHER (two stops at the cap, not ends; gates 2.5e-03, 5.0e-02) |
| QZ | 0.3 | 0 | 12 to 18 | no word | none was returned | seed and end of QB | +36.17, +41.66 | -31.17, -36.66 | -9.2, -5.6 | NEITHER (two stops at the cap, not ends; gates 2.5e-03, 7.8e-03) |
| QZ | 0.3 | 0 | 12 to 18 | no word | none was returned | end of QB and seed | -27.55, -35.75 | -22.55, -30.75 | -51.7, -57.2 | NEITHER (two stops at the cap, not ends; gates 7.0e-03, 5.0e-02) |
| QZ | 0.3 | 0 | 12 to 18 | no word | none was returned | end of QB and end of QB | -0.33, -0.52 | +4.67, +4.48 | -33.6, -33.7 | SATURATES (two stops at the cap, not ends; gates 7.0e-03, 7.8e-03) |

The radii of every box of every ladder, so that a reader sees how each change stands on its ladder:

| Ladder | L₁ | Spacing | Start | Half-Box | Radius | Second Method | Change From The Box Before, % (Reader, Second) | R / H | SMOOTH And CONVERGED | In The Symmetric Sector |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 0.03 | 0.5 | seed | 8 | 3.293 | 3.293 | first | 0.412 | yes | yes |
| QA | 0.03 | 0.5 | seed | 10 | 3.293 | 3.293 | +0.00, +0.00 | 0.329 | yes | yes |
| QA | 0.03 | 0.5 | seed | 15 | 3.389 | 3.389 | +2.91, +2.91 | 0.226 | yes | yes |
| QA | 0.03 | 0.5 | seed | 22.5 | 3.389 | 3.389 | +0.00, +0.00 | 0.151 | yes | yes |
| QA | 0.03 | 0.25 | seed | 8 | 3.316 | 3.316 | first | 0.414 | yes | yes |
| QA | 0.03 | 0.25 | seed | 10 | 3.316 | 3.316 | +0.00, +0.00 | 0.332 | yes | yes |
| QA | 0.03 | 0.25 | seed | 15 | 3.361 | 3.361 | +1.37, +1.37 | 0.224 | yes | yes |
| QB | 0.03 | 0.375 | seed | 6 | 3.780 | 3.793 | first | 0.630 | yes | yes |
| QB | 0.03 | 0.375 | seed | 9 | 4.622 | 4.611 | +22.28, +21.59 | 0.514 | yes | yes |
| QB | 0.03 | 0.375 | seed | 12 | 4.944 | 4.965 | +6.97, +7.67 | 0.412 | yes | yes |
| QB | 0.03 | 0.375 | seed | 18 | 5.159 | 5.191 | +4.36, +4.55 | 0.287 | yes | yes |
| QB | 0.03 | 0.25 | seed | 9 | 4.629 | 4.605 | first | 0.514 | yes | yes |
| QC | 0.01 | 0.375 | seed | 6 | 3.753 | 3.738 | first | 0.626 | yes | yes |
| QC | 0.01 | 0.375 | seed | 9 | 4.408 | 4.397 | +17.44, +17.65 | 0.490 | yes | **no** |
| QC | 0.01 | 0.375 | seed | 12 | 4.723 | 4.707 | +7.15, +7.04 | 0.394 | yes | **no** |
| QC | 0.01 | 0.375 | seed | 18 | 4.872 | 4.872 | +3.15, +3.49 | 0.271 | yes | **no** |
| QC | 0.01 | 0.25 | seed | 9 | 4.471 | 4.480 | first | 0.497 | yes | **no** |
| QD | 0.1 | 0.375 | seed | 6 | 4.001 | 3.969 | first | 0.667 | yes | yes |
| QD | 0.1 | 0.375 | seed | 9 | 5.472 | 5.438 | +36.79, +37.01 | 0.608 | yes | yes |
| QD | 0.1 | 0.375 | seed | 12 | 6.512 | 6.535 | +19.00, +20.17 | 0.543 | yes | yes |
| QD | 0.1 | 0.375 | seed | 18 | 7.927 | 7.958 | +21.73, +21.77 | 0.440 | yes | yes |
| QD | 0.1 | 0.375 | seed | 27 | 9.023 | 9.012 | +13.82, +13.24 | 0.334 | yes | **no** |
| QE | 0.3 | 0.375 | seed | 6 | 4.097 | 4.087 | first | 0.683 | yes | yes |
| QE | 0.3 | 0.375 | seed | 9 | 5.967 | 5.962 | +45.65, +45.90 | 0.663 | yes | yes |
| QE | 0.3 | 0.375 | seed | 12 | 7.674 | 7.627 | +28.60, +27.92 | 0.639 | yes | yes |
| QE | 0.3 | 0.375 | seed | 18 | 10.465 | 10.459 | +36.37, +37.14 | 0.581 | yes | yes |
| QE | 0.3 | 0.375 | seed | 27 | 13.617 | 13.648 | +30.12, +30.49 | 0.504 | yes | yes |
| QZ | 0 | 0.375 | seed | 6 | 3.150 | 3.127 | first | 0.525 | yes | **no** |
| QZ | 0 | 0.375 | seed | 9 | 3.291 | 3.244 | +4.46, +3.74 | 0.366 | no | **no** |
| QZ | 0 | 0.375 | seed | 12 | 3.384 | 3.269 | +2.81, +0.77 | 0.282 | no | **no** |
| QZ | 0 | 0.375 | seed | 18 | 3.349 | 2.991 | -1.01, -8.50 | 0.186 | no | **no** |
| QZ | 0 | 0.25 | seed | 6 | 3.768 | 3.714 | first | 0.628 | no | **no** |
| QZ | 0 | 0.25 | seed | 9 | 3.878 | 3.856 | +2.92, +3.81 | 0.431 | no | **no** |
| QZ | 0 | 0.375 | end of QB | 6 | 3.727 | 3.709 | first | 0.621 | yes | yes |
| QZ | 0 | 0.375 | end of QB | 9 | 4.306 | 4.342 | +15.52, +17.07 | 0.478 | yes | **no** |
| QZ | 0 | 0.375 | end of QB | 12 | 4.623 | 4.655 | +7.36, +7.21 | 0.385 | no | **no** |
| QZ | 0 | 0.375 | end of QB | 18 | 4.607 | 4.631 | -0.33, -0.52 | 0.256 | no | **no** |

The change from each box to the next on the three ladders on which the rule returned SATURATES, by the two readings of the plan and by two that are not in it, the finer search of this page and the line found by the recomputation:

| Ladder | Half-Boxes | Reader, % | Second Method, % | Under The Bar Of 5 By, Points (Reader, Second) | Finer Search After The Run, % | Recomputation's Line, % | Both Ends In The Symmetric Sector |
| --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 8 to 10 | +0.00 | +0.00 | not read by the rule | +1.19 | +1.29 | yes |
| QA | 10 to 15 | +2.91 | +2.91 | not read by the rule | +0.70 | +0.73 | yes |
| QA | 15 to 22.5 | +0.00 | +0.00 | 5.00, 5.00 | +0.25 | +0.20 | yes |
| QB | 6 to 9 | +22.28 | +21.59 | not read by the rule | +21.79 | +21.79 | yes |
| QB | 9 to 12 | +6.97 | +7.67 | not read by the rule | +7.39 | +7.36 | yes |
| QB | 12 to 18 | +4.36 | +4.55 | 0.64, 0.45 | +4.53 | +4.55 | yes |
| QC | 6 to 9 | +17.44 | +17.65 | not read by the rule | +18.04 | +18.01 | **no** |
| QC | 9 to 12 | +7.15 | +7.04 | not read by the rule | +7.06 | +7.07 | **no** |
| QC | 12 to 18 | +3.15 | +3.49 | 1.85, 1.51 | +3.68 | +3.70 | **no** |

- QA: the change of 0.00 percent is quantized (below). The recomputation's own line radii are 3.288, 3.331, 3.355 and 3.362 on half-boxes 8, 10, 15 and 22.5, a change of +0.20 percent between the last two.
- QB: +4.36 and +4.55 percent against a bar of 5, so 0.64 and 0.45 points under it, a margin smaller than the step of the second method's search. The radius was still rising at the largest box.
- QC: +3.15 and +3.49 percent, 1.85 and 1.51 points under the bar, still rising at the largest box, between two ends outside the symmetric sector (§ 4).
- QD and QE at half-box 27: the radius grew by +13.8 and +30.1 percent while the box grew by 50. The end of QD is outside the symmetric sector. Its radius has a spread of 0.340, against 0.096 on QE at the same box and 0.094 on QD at half-box 18; the recomputation reads its line as a loop with a two-fold distortion, its radius running from 8.58 to 9.49.

**How fine the two readings are.** The reader's radius is a mean over plaquettes and moves when a plaquette enters or leaves the set. The second method looks for the smallest gap on a grid of distances of step h/4 that starts 2.5 inside the reader's own radius, so on every ladder the second method is not independent of the reader at changes near that step, and at spacings 0.5 and 0.25 the reader's radius is itself a point of the grid. On all seven ends of QA the smallest gap fell on that point in every one of the 72 half planes: the second radius equals the first to every digit, with no spread. On these ends the second method says that the smallest gap lies within about half a step of the reader's radius, and not more. The two zeros of QA between half-boxes 15 and 22.5, and the equal 3.293 on half-boxes 8 and 10, are therefore quantized: changes that the two readings do not separate from zero.

| Ladder | Half-Box | Start | Plaquettes | Radius | Spread | Second Method Less The Reader | Spread Of The Second Method | Its Step, h / 4 | That Step, % Of The Radius |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 15 | seed | 56 | 3.389 | 0.111 | +0.000 | 0.000 | 0.125 | 3.7 |
| QA | 22.5 | seed | 56 | 3.389 | 0.111 | +0.000 | 0.000 | 0.125 | 3.7 |
| QB | 12 | seed | 120 | 4.944 | 0.088 | +0.021 | 0.029 | 0.09375 | 1.9 |
| QB | 18 | seed | 120 | 5.159 | 0.078 | +0.031 | 0.000 | 0.09375 | 1.8 |
| QC | 12 | seed | 120 | 4.723 | 0.081 | -0.016 | 0.047 | 0.09375 | 2.0 |
| QC | 18 | seed | 112 | 4.872 | 0.109 | +0.000 | 0.044 | 0.09375 | 1.9 |
| QD | 18 | seed | 192 | 7.927 | 0.094 | +0.031 | 0.000 | 0.09375 | 1.2 |
| QD | 27 | seed | 216 | 9.023 | 0.340 | -0.010 | 0.326 | 0.09375 | 1.0 |
| QE | 18 | seed | 248 | 10.465 | 0.099 | -0.005 | 0.046 | 0.09375 | 0.9 |
| QE | 27 | seed | 320 | 13.617 | 0.096 | +0.031 | 0.000 | 0.09375 | 0.7 |
| QZ | 12 | seed | 148 | 3.384 | 0.445 | -0.115 | 0.437 | 0.09375 | 2.8 |
| QZ | 12 | end of QB | 176 | 4.623 | 0.319 | +0.033 | 0.259 | 0.09375 | 2.0 |
| QZ | 18 | seed | 144 | 3.349 | 0.779 | -0.358 | 0.974 | 0.09375 | 2.8 |
| QZ | 18 | end of QB | 170 | 4.607 | 0.412 | +0.023 | 0.357 | 0.09375 | 2.0 |

**Two readings that are not in the plan.** The finer search was computed after the run, by the report script: the smallest gap on 72 half planes, on a grid of step h/40 that is not laid from the reader's radius. It is no read of the plan and no word rests on it. The line of the recomputation is that agent's number: on each half plane, the point where the two larger lengths are equal.

| Ladder | Half-Box | Spacing | Reader | Second Method | Finer Search After The Run (Its Spread) | Recomputation's Line | Least To Largest On The Line |
| --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 8 | 0.5 | 3.293 | 3.293 | 3.290 (0.006) | 3.288 | 3.281 to 3.295 |
| QA | 10 | 0.5 | 3.293 | 3.293 | 3.329 (0.007) | 3.331 | 3.323 to 3.337 |
| QA | 15 | 0.5 | 3.389 | 3.389 | 3.352 (0.007) | 3.355 | 3.348 to 3.362 |
| QA | 22.5 | 0.5 | 3.389 | 3.389 | 3.361 (0.006) | 3.362 | 3.354 to 3.368 |
| QA | 8 | 0.25 | 3.316 | 3.316 | 3.292 (0.000) | 3.291 | 3.290 to 3.293 |
| QA | 10 | 0.25 | 3.316 | 3.316 | 3.333 (0.003) | 3.333 | 3.331 to 3.334 |
| QA | 15 | 0.25 | 3.361 | 3.361 | 3.356 (0.000) | 3.356 | 3.355 to 3.358 |
| QB | 6 | 0.375 | 3.780 | 3.793 | 3.789 (0.082) | 3.789 | 3.669 to 3.908 |
| QB | 9 | 0.375 | 4.622 | 4.611 | 4.614 (0.034) | 4.614 | 4.564 to 4.661 |
| QB | 12 | 0.375 | 4.944 | 4.965 | 4.955 (0.022) | 4.954 | 4.923 to 4.984 |
| QB | 18 | 0.375 | 5.159 | 5.191 | 5.180 (0.018) | 5.179 | 5.154 to 5.205 |
| QB | 9 | 0.25 | 4.629 | 4.605 | 4.613 (0.031) | 4.613 | 4.566 to 4.657 |
| QC | 6 | 0.375 | 3.753 | 3.738 | 3.730 (0.102) | 3.733 | 3.586 to 3.885 |
| QC | 9 | 0.375 | 4.408 | 4.397 | 4.403 (0.047) | 4.405 | 4.337 to 4.478 |
| QC | 12 | 0.375 | 4.723 | 4.707 | 4.714 (0.033) | 4.717 | 4.675 to 4.767 |
| QC | 18 | 0.375 | 4.872 | 4.872 | 4.887 (0.035) | 4.891 | 4.844 to 4.942 |
| QC | 9 | 0.25 | 4.471 | 4.480 | 4.486 (0.048) | 4.487 | 4.418 to 4.557 |
| QD | 6 | 0.375 | 4.001 | 3.969 | 3.969 (0.084) | 3.970 | 3.846 to 4.095 |
| QD | 9 | 0.375 | 5.472 | 5.438 | 5.430 (0.048) | 5.430 | 5.357 to 5.499 |
| QD | 12 | 0.375 | 6.512 | 6.535 | 6.532 (0.027) | 6.532 | 6.491 to 6.570 |
| QD | 18 | 0.375 | 7.927 | 7.958 | 7.936 (0.010) | 7.936 | 7.922 to 7.949 |
| QD | 27 | 0.375 | 9.023 | 9.012 | 9.011 (0.318) | 9.010 | 8.581 to 9.485 |
| QE | 6 | 0.375 | 4.097 | 4.087 | 4.094 (0.095) | 4.093 | 3.958 to 4.234 |
| QE | 9 | 0.375 | 5.967 | 5.962 | 5.967 (0.089) | 5.967 | 5.841 to 6.094 |
| QE | 12 | 0.375 | 7.674 | 7.627 | 7.641 (0.073) | 7.641 | 7.534 to 7.746 |
| QE | 18 | 0.375 | 10.465 | 10.459 | 10.477 (0.043) | 10.477 | 10.416 to 10.537 |
| QE | 27 | 0.375 | 13.617 | 13.648 | 13.623 (0.008) | 13.623 | 13.610 to 13.634 |

On both of them the change of QA, QB and QC between the two boxes of the rule stayed under 5 percent, and that of QB stood within half a point of it.

## 6. The ends and the three terms

| Ladder | Half-Box | Spacing | Start | Stop | SMOOTH | CONVERGED | Gate | Loops (Plaquettes) | Radius | Spread | Second Method | Its Spread | Off Its Plane | Radius In Spacings | To The Faces | Box Surface | Largest Cube Around |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 8 | 0.5 | seed | stored | yes | yes | 1.2e-06 | 1 (56) | 3.293 | 0.095 | 3.293 | 0.000 | 0.241 | 6.6 | 4.75 | 1 (7.5) | 1 (7.5) |
| QA | 10 | 0.5 | seed | stored | yes | yes | 9.0e-07 | 1 (56) | 3.293 | 0.095 | 3.293 | 0.000 | 0.241 | 6.6 | 6.75 | 1 (9.5) | 1 (9.5) |
| QA | 15 | 0.5 | seed | end, 1193 | yes | yes | 4.5e-07 | 1 (56) | 3.389 | 0.111 | 3.389 | 0.000 | 0.241 | 6.8 | 11.75 | 1 (14.5) | 1 (14.5) |
| QA | 22.5 | 0.5 | seed | end, 1591 | yes | yes | 1.4e-06 | 1 (56) | 3.389 | 0.111 | 3.389 | 0.000 | 0.241 | 6.8 | 19.25 | 1 (22) | 1 (22) |
| QA | 8 | 0.25 | seed | stored | yes | yes | 7.5e-06 | 1 (112) | 3.316 | 0.055 | 3.316 | 0.000 | 0.123 | 13.3 | 4.62 | 1 (7.75) | 1 (7.75) |
| QA | 10 | 0.25 | seed | stored | yes | yes | 1.2e-05 | 1 (112) | 3.316 | 0.055 | 3.316 | 0.000 | 0.123 | 13.3 | 6.62 | 1 (9.75) | 1 (9.75) |
| QA | 15 | 0.25 | seed | end, 1688 | yes | yes | 4.1e-05 | 1 (112) | 3.361 | 0.061 | 3.361 | 0.000 | 0.123 | 13.4 | 11.62 | 1 (14.75) | 1 (14.75) |
| QB | 6 | 0.375 | seed | end, 515 | yes | yes | 1.8e-06 | 1 (104) | 3.780 | 0.130 | 3.793 | 0.082 | 0.890 | 10.1 | 2.44 | 1 (5.625) | 1 (5.625) |
| QB | 9 | 0.375 | seed | end, 882 | yes | yes | 4.2e-06 | 1 (120) | 4.622 | 0.090 | 4.611 | 0.047 | 0.621 | 12.3 | 4.31 | 1 (8.625) | 1 (8.625) |
| QB | 12 | 0.375 | seed | end, 935 | yes | yes | 3.4e-06 | 1 (120) | 4.944 | 0.088 | 4.965 | 0.029 | 0.448 | 13.2 | 6.94 | 1 (11.625) | 1 (11.625) |
| QB | 18 | 0.375 | seed | end, 1342 | yes | yes | 4.6e-06 | 1 (120) | 5.159 | 0.078 | 5.191 | 0.000 | 0.426 | 13.8 | 12.94 | 1 (17.625) | 1 (17.625) |
| QB | 9 | 0.25 | seed | end, 1638 | yes | yes | 1.1e-04 | 1 (176) | 4.629 | 0.063 | 4.605 | 0.030 | 0.602 | 18.5 | 4.38 | 1 (8.75) | 1 (8.75) |
| QC | 6 | 0.375 | seed | end, 910 | yes | yes | 2.5e-06 | 1 (112) | 3.753 | 0.111 | 3.738 | 0.109 | 1.153 | 10.0 | 2.44 | 1 (5.625) | 1 (5.625) |
| QC | 9 | 0.375 | seed | end, 3474 | yes | yes | 3.9e-06 | 1 (120) | 4.408 | 0.081 | 4.397 | 0.047 | 0.812 | 11.8 | 4.69 | 1 (8.625) | 1 (8.625) |
| QC | 12 | 0.375 | seed | end, 3729 | yes | yes | 1.1e-06 | 1 (120) | 4.723 | 0.081 | 4.707 | 0.047 | 0.593 | 12.6 | 7.31 | 1 (11.625) | 1 (11.625) |
| QC | 18 | 0.375 | seed | end, 4411 | yes | yes | 4.9e-06 | 1 (112) | 4.872 | 0.109 | 4.872 | 0.044 | 0.438 | 13.0 | 13.31 | 1 (17.625) | 1 (17.625) |
| QC | 9 | 0.25 | seed | end, 5490 | yes | yes | 1.1e-05 | 1 (176) | 4.471 | 0.077 | 4.480 | 0.051 | 0.784 | 17.9 | 4.62 | 1 (8.75) | 1 (8.75) |
| QD | 6 | 0.375 | seed | stored | yes | yes | 6.0e-06 | 1 (112) | 4.001 | 0.103 | 3.969 | 0.099 | 0.842 | 10.7 | 2.06 | 1 (5.625) | 1 (5.625) |
| QD | 9 | 0.375 | seed | stored | yes | yes | 1.1e-05 | 1 (136) | 5.472 | 0.085 | 5.438 | 0.058 | 0.678 | 14.6 | 3.56 | 1 (8.625) | 1 (8.625) |
| QD | 12 | 0.375 | seed | stored | yes | yes | 1.5e-05 | 1 (160) | 6.512 | 0.080 | 6.535 | 0.026 | 0.630 | 17.4 | 5.44 | 1 (11.625) | 1 (11.625) |
| QD | 18 | 0.375 | seed | stored | yes | yes | 1.9e-05 | 1 (192) | 7.927 | 0.094 | 7.958 | 0.000 | 0.628 | 21.1 | 9.94 | 1 (17.625) | 1 (17.625) |
| QD | 27 | 0.375 | seed | end, 1841 | yes | yes | 2.5e-05 | 1 (216) | 9.023 | 0.340 | 9.012 | 0.326 | 0.666 | 24.1 | 17.81 | 1 (26.625) | 1 (26.625) |
| QE | 6 | 0.375 | seed | stored | yes | yes | 6.8e-06 | 1 (112) | 4.097 | 0.112 | 4.087 | 0.105 | 0.793 | 10.9 | 2.06 | 1 (5.625) | 1 (5.625) |
| QE | 9 | 0.375 | seed | stored | yes | yes | 1.6e-05 | 1 (152) | 5.967 | 0.099 | 5.962 | 0.100 | 0.847 | 15.9 | 3.19 | 1 (8.625) | 1 (8.625) |
| QE | 12 | 0.375 | seed | stored | yes | yes | 1.4e-06 | 1 (192) | 7.674 | 0.124 | 7.627 | 0.078 | 0.877 | 20.5 | 4.31 | 1 (11.625) | 1 (11.625) |
| QE | 18 | 0.375 | seed | stored | yes | yes | 2.5e-06 | 1 (248) | 10.465 | 0.099 | 10.459 | 0.046 | 0.896 | 27.9 | 7.69 | 1 (17.625) | 1 (17.625) |
| QE | 27 | 0.375 | seed | end, 1134 | yes | yes | 4.3e-06 | 1 (320) | 13.617 | 0.096 | 13.648 | 0.000 | 0.943 | 36.3 | 13.31 | 1 (26.625) | 1 (26.625) |
| QZ | 6 | 0.375 | seed | stored | yes | yes | 4.9e-05 | 1 (124) | 3.150 | 0.228 | 3.127 | 0.193 | 1.900 | 8.4 | 2.81 | 1 (5.625) | 1 (5.625) |
| QZ | 6 | 0.375 | end of QB | end, 5572 | yes | yes | 5.1e-06 | 1 (136) | 3.727 | 0.171 | 3.709 | 0.155 | 1.833 | 9.9 | 2.44 | 1 (5.625) | 1 (5.625) |
| QZ | 9 | 0.375 | seed | cap, 20000 | yes | no | 4.3e-04 | 1 (146) | 3.291 | 0.369 | 3.244 | 0.347 | 2.092 | 8.8 | 5.44 | 1 (8.625) | 1 (8.625) |
| QZ | 9 | 0.375 | end of QB | end, 16046 | yes | yes | 1.4e-05 | 1 (168) | 4.306 | 0.354 | 4.342 | 0.291 | 1.689 | 11.5 | 4.31 | 1 (8.625) | 1 (8.625) |
| QZ | 12 | 0.375 | seed | cap, 20000 | yes | no | 2.5e-03 | 1 (148) | 3.384 | 0.445 | 3.269 | 0.437 | 2.007 | 9.0 | 8.44 | 1 (11.625) | 1 (11.625) |
| QZ | 12 | 0.375 | end of QB | cap, 20000 | yes | no | 7.0e-03 | 1 (176) | 4.623 | 0.319 | 4.655 | 0.259 | 1.607 | 12.3 | 6.94 | 1 (11.625) | 1 (11.625) |
| QZ | 18 | 0.375 | seed | cap, 20000 | yes | no | 5.0e-02 | 1 (144) | 3.349 | 0.779 | 2.991 | 0.974 | 2.031 | 8.9 | 14.06 | 1 (17.625) | 1 (17.625) |
| QZ | 18 | 0.375 | end of QB | cap, 20000 | yes | no | 7.8e-03 | 1 (170) | 4.607 | 0.412 | 4.631 | 0.357 | 1.573 | 12.3 | 12.94 | 1 (17.625) | 1 (17.625) |
| QZ | 6 | 0.25 | seed | cap, 20000 | yes | no | 7.2e-05 | 1 (224) | 3.768 | 0.185 | 3.714 | 0.167 | 2.137 | 15.1 | 2.38 | 1 (5.75) | 1 (5.75) |
| QZ | 9 | 0.25 | seed | cap, 20000 | yes | no | 6.2e-02 | 1 (252) | 3.878 | 0.164 | 3.856 | 0.183 | 2.411 | 15.5 | 4.88 | 1 (8.75) | 1 (8.75) |

"Stop" gives how a row stopped and at which iteration: an end by the function tolerance, or the cap. "Gate" is g of section 2, in units where the bar is 1e-3. The surfaces are given as the whole number read and the half-width of the cube. No end had a second loop, a fragment, or more than 1 percent of its nodes at a gap under 0.05.

![The three terms of the energy against the half-box for the six ladders](../plots/m5_78_q_terms.png)

*The three terms of the ends at the coarser spacing. Each panel has its own scale; QZ has no quadratic term.*

| Ladder | Half-Box | Spacing | Start | U | U₂ | U₄ | U_V | Rate Of U₂ | Rate Of U₄ | Rate Of U_V | Sum Of The Rates |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QA | 8 | 0.5 | seed | 27.3009 | 10.6982 | 11.3000 | 5.3027 | 10.6982 | -11.3000 | 15.9080 | 15.3062 |
| QA | 10 | 0.5 | seed | 31.1976 | 14.1122 | 11.6845 | 5.4009 | 14.1122 | -11.6845 | 16.2028 | 18.6305 |
| QA | 15 | 0.5 | seed | 40.5354 | 22.8033 | 12.2689 | 5.4633 | 22.8033 | -12.2689 | 16.3898 | 26.9243 |
| QA | 22.5 | 0.5 | seed | 54.0814 | 35.9182 | 12.6789 | 5.4843 | 35.9182 | -12.6789 | 16.4529 | 39.6922 |
| QA | 8 | 0.25 | seed | 27.5012 | 10.7221 | 11.3337 | 5.4454 | 10.7221 | -11.3337 | 16.3362 | 15.7246 |
| QA | 10 | 0.25 | seed | 31.3993 | 14.1377 | 11.7179 | 5.5437 | 14.1377 | -11.7179 | 16.6312 | 19.0510 |
| QA | 15 | 0.25 | seed | 40.7389 | 22.8309 | 12.3022 | 5.6058 | 22.8309 | -12.3022 | 16.8173 | 27.3461 |
| QB | 6 | 0.375 | seed | 14.2034 | 5.8634 | 5.8350 | 2.5051 | 5.8634 | -5.8350 | 7.5153 | 7.5436 |
| QB | 9 | 0.375 | seed | 18.3582 | 9.3469 | 5.9425 | 3.0689 | 9.3469 | -5.9425 | 9.2068 | 12.6112 |
| QB | 12 | 0.375 | seed | 22.7104 | 13.2109 | 6.1268 | 3.3728 | 13.2109 | -6.1268 | 10.1183 | 17.2024 |
| QB | 18 | 0.375 | seed | 31.4674 | 21.3889 | 6.4220 | 3.6565 | 21.3889 | -6.4220 | 10.9696 | 25.9365 |
| QB | 9 | 0.25 | seed | 18.4777 | 9.3536 | 6.0288 | 3.0952 | 9.3536 | -6.0288 | 9.2857 | 12.6105 |
| QC | 6 | 0.375 | seed | 10.1793 | 2.1357 | 5.7538 | 2.2898 | 2.1357 | -5.7538 | 6.8693 | 3.2513 |
| QC | 9 | 0.375 | seed | 11.9567 | 3.4666 | 5.9827 | 2.5075 | 3.4666 | -5.9827 | 7.5224 | 5.0064 |
| QC | 12 | 0.375 | seed | 13.6493 | 4.9171 | 6.1631 | 2.5692 | 4.9171 | -6.1631 | 7.7075 | 6.4615 |
| QC | 18 | 0.375 | seed | 16.8694 | 7.7670 | 6.4429 | 2.6594 | 7.7670 | -6.4429 | 7.9783 | 9.3024 |
| QC | 9 | 0.25 | seed | 12.0374 | 3.5806 | 6.0072 | 2.4496 | 3.5806 | -6.0072 | 7.3489 | 4.9223 |
| QD | 6 | 0.375 | seed | 27.5557 | 18.7880 | 5.6820 | 3.0857 | 18.7880 | -5.6820 | 9.2572 | 22.3633 |
| QD | 9 | 0.375 | seed | 39.5692 | 29.7563 | 5.4716 | 4.3413 | 29.7563 | -5.4716 | 13.0239 | 37.3086 |
| QD | 12 | 0.375 | seed | 52.4731 | 41.4977 | 5.4963 | 5.4790 | 41.4977 | -5.4963 | 16.4371 | 52.4385 |
| QD | 18 | 0.375 | seed | 79.5546 | 66.7041 | 5.7279 | 7.1227 | 66.7041 | -5.7279 | 21.3680 | 82.3442 |
| QD | 27 | 0.375 | seed | 121.4278 | 106.8083 | 6.0584 | 8.5610 | 106.8083 | -6.0584 | 25.6831 | 126.4330 |
| QE | 6 | 0.375 | seed | 64.1971 | 53.7799 | 5.2012 | 5.2160 | 53.7799 | -5.2012 | 15.6481 | 64.2269 |
| QE | 9 | 0.375 | seed | 97.6522 | 85.5329 | 4.6989 | 7.4204 | 85.5329 | -4.6989 | 22.2611 | 103.0951 |
| QE | 12 | 0.375 | seed | 133.0459 | 118.3822 | 4.4916 | 10.1722 | 118.3822 | -4.4916 | 30.5165 | 144.4070 |
| QE | 18 | 0.375 | seed | 207.9444 | 187.6863 | 4.4857 | 15.7725 | 187.6863 | -4.4857 | 47.3174 | 230.5181 |
| QE | 27 | 0.375 | seed | 326.5606 | 298.8818 | 4.7760 | 22.9028 | 298.8818 | -4.7760 | 68.7083 | 362.8142 |
| QZ | 6 | 0.375 | seed | 7.6526 | 0.0000 | 5.8331 | 1.8195 | 0.0000 | -5.8331 | 5.4584 | -0.3747 |
| QZ | 6 | 0.375 | end of QB | 7.5099 | 0.0000 | 5.6099 | 1.9000 | 0.0000 | -5.6099 | 5.7001 | 0.0902 |
| QZ | 9 | 0.375 | seed | 7.5134 | 0.0000 | 5.7917 | 1.7217 | 0.0000 | -5.7917 | 5.1650 | -0.6267 |
| QZ | 9 | 0.375 | end of QB | 7.4802 | 0.0000 | 5.6614 | 1.8188 | 0.0000 | -5.6614 | 5.4565 | -0.2048 |
| QZ | 12 | 0.375 | seed | 7.6038 | 0.0000 | 5.7668 | 1.8370 | 0.0000 | -5.7668 | 5.5109 | -0.2560 |
| QZ | 12 | 0.375 | end of QB | 7.5995 | 0.0000 | 5.6853 | 1.9142 | 0.0000 | -5.6853 | 5.7425 | 0.0572 |
| QZ | 18 | 0.375 | seed | 7.8231 | 0.0000 | 6.0046 | 1.8184 | 0.0000 | -6.0046 | 5.4553 | -0.5493 |
| QZ | 18 | 0.375 | end of QB | 7.9398 | 0.0000 | 5.9917 | 1.9480 | 0.0000 | -5.9917 | 5.8441 | -0.1476 |
| QZ | 6 | 0.25 | seed | 7.6291 | 0.0000 | 5.7899 | 1.8392 | 0.0000 | -5.7899 | 5.5177 | -0.2722 |
| QZ | 9 | 0.25 | seed | 7.6312 | 0.0000 | 5.7837 | 1.8475 | 0.0000 | -5.7837 | 5.5425 | -0.2412 |

The quadratic term rose with the box on every ladder that has it, on QB from 5.86 to 21.39, while the curvature term went from 5.83 to 6.42 and the potential from 2.51 to 3.66.

**The radius against the coefficient.** Q3 asks this print "for the ladders that read SATURATES". At δ = 0.3 one such ladder stands, QB, and QA is at another δ, so no comparison of saturated radii against $`L_1`$ is made. Like with like, box by box, at δ = 0.3 and spacing 0.375, the ends in the symmetric sector, with those outside it named:

| Half-Box | L₁ = 0.01 (QC) | L₁ = 0.03 (QB) | L₁ = 0.1 (QD) | L₁ = 0.3 (QE) |
| --- | --- | --- | --- | --- |
| 6 | 3.753 | 3.780 | 4.001 | 4.097 |
| 9 | outside the sector (4.408) | 4.622 | 5.472 | 5.967 |
| 12 | outside the sector (4.723) | 4.944 | 6.512 | 7.674 |
| 18 | outside the sector (4.872) | 5.159 | 7.927 | 10.465 |
| 27 | not run | not run | outside the sector (9.023) | 13.617 |

In the symmetric sector the radius was the larger the larger the coefficient, on every box with two such ends or more.

## 7. Without the quadratic term: QZ, no word

The rule withheld the word for six reasons, as the frozen script listed them; the recomputation found five of the six to hold each on its own:

1. Control CQ5 not met [Q4, the spacing]: half-box 6, seed: 19.60 percent apart (at most 3), spacing 0.25: not CONVERGED [Q2, the end], half-box 6, the end of QB: 1.09 percent apart (at most 3), spacing 0.25: not CONVERGED [Q2, the end], half-box 9, seed: 17.84 percent apart (at most 3), spacing 0.375: not CONVERGED [Q2, the end], spacing 0.25: not CONVERGED [Q2, the end], half-box 9, the end of QB: 11.03 percent apart (at most 3), spacing 0.25: not CONVERGED [Q2, the end].
2. Half-box 12: from seed: not CONVERGED [Q2, the end].
3. Half-box 12: from the end of QB: not CONVERGED [Q2, the end].
4. Half-box 18: from seed: not CONVERGED [Q2, the end].
5. Half-box 18: from the end of QB: not CONVERGED [Q2, the end].
6. The pairings of the two starts do not give one word [Q3 on every pairing of the starts of Q1]: seed with seed NEITHER, seed with the end of QB NEITHER, the end of QB with seed NEITHER, the end of QB with the end of QB SATURATES.

Beside the script's list, the rule of Q1 between the two starts was not met on half-box 6 either: both starts ended CONVERGED, with radii 3.150 and 3.727, 18.3 percent apart against 5. That box is not one that the word reads. In CQ5 the pair "1.09 percent apart" on half-box 6 sets a state that started from the end of QB, at spacing 0.375, against a finer state that started from the seed.

What kept each of the seven rows at the cap from CONVERGED:

| Half-Box | Spacing | Start | Gate At The Cap (Bar 1e-3) | Gate Met | Change Of U Since Iteration 10 000 (Bar 1e-3) | Change Of The Inertia (Bar 1e-3) |
| --- | --- | --- | --- | --- | --- | --- |
| 9 | 0.375 | seed | 4.3e-04 | yes | 9.8e-04 | 6.5e-02 |
| 12 | 0.375 | seed | 2.5e-03 | no | 2.4e-03 | 5.6e-02 |
| 12 | 0.375 | end of QB | 7.0e-03 | no | 5.4e-04 | 4.1e-02 |
| 18 | 0.375 | seed | 5.0e-02 | no | 1.3e-02 | 1.3e-01 |
| 18 | 0.375 | end of QB | 7.8e-03 | no | 4.6e-04 | 1.9e-02 |
| 6 | 0.25 | seed | 7.2e-05 | yes | 1.6e-04 | 3.4e-02 |
| 9 | 0.25 | seed | 6.2e-02 | no | 1.6e-03 | 4.1e-02 |

Two of the seven, the seed's row on half-box 9 at spacing 0.375 and the one on half-box 6 at 0.25, met the gate and had U steady (9.8e-04 and 1.6e-04 of its value over the last 10 000 iterations); the inertia had still moved by 6.5e-02 and 3.4e-02, against a bar of 1e-3.

Between half-boxes 12 and 18 the two rows that started from the end of QB read radii 0.33 percent apart by the reader and 0.52 by the second method, the pairing on which the rule returned SATURATES, and the rule gave no word. That pairing compares two stops and not two ends: both rows were at the cap, not CONVERGED, with gates of 7.0e-03 and 7.8e-03 against 1e-3.

**The state depended on its start.** On half-box 6 both starts gave a CONVERGED end, with radii 3.150 and 3.727, 18.3 percent apart, and energies 7.6526 and 7.5099. On half-boxes 9 and 12 the start from QB also ended lower, on half-box 18 higher (7.9398 against 7.8231, both at the cap).

**The change between neighbors** (Q2, printed without a word). The largest change of an entry of M from a free node to the next was 0.78 to 0.99 on the ends of QZ and 0.14 to 0.15 on those of QB. The report script also counted the links between neighboring nodes, both at a gap above 0.3, across which the long axis itself turns by more than 60 degrees: 132 to 2008 on the ends of QZ and none on any end of the five other ladders, equal on every end to the counts of the recomputation.

| Ladder | Half-Box | Spacing | Start | Largest Change Of An Entry Of M | Links Turned By More Than 60° | The Same, By The Recomputation | Radius | Off Its Plane |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QB | 6 | 0.375 | seed | 0.152 | 0 | 0 | 3.780 | 0.890 |
| QB | 9 | 0.375 | seed | 0.142 | 0 | 0 | 4.622 | 0.621 |
| QB | 12 | 0.375 | seed | 0.140 | 0 | 0 | 4.944 | 0.448 |
| QB | 18 | 0.375 | seed | 0.139 | 0 | 0 | 5.159 | 0.426 |
| QB | 9 | 0.25 | seed | 0.147 | 0 | 0 | 4.629 | 0.602 |
| QZ | 6 | 0.375 | seed | 0.925 | 244 | 244 | 3.150 | 1.900 |
| QZ | 6 | 0.375 | end of QB | 0.833 | 140 | 140 | 3.727 | 1.833 |
| QZ | 9 | 0.375 | seed | 0.933 | 1203 | 1203 | 3.291 | 2.092 |
| QZ | 9 | 0.375 | end of QB | 0.837 | 238 | 238 | 4.306 | 1.689 |
| QZ | 12 | 0.375 | seed | 0.969 | 1532 | 1532 | 3.384 | 2.007 |
| QZ | 12 | 0.375 | end of QB | 0.860 | 305 | 305 | 4.623 | 1.607 |
| QZ | 18 | 0.375 | seed | 0.989 | 2008 | 2008 | 3.349 | 2.031 |
| QZ | 18 | 0.375 | end of QB | 0.873 | 382 | 382 | 4.607 | 1.573 |
| QZ | 6 | 0.25 | seed | 0.776 | 132 | 132 | 3.768 | 2.137 |
| QZ | 9 | 0.25 | seed | 0.784 | 504 | 504 | 3.878 | 2.411 |

Every end of QZ carries such jumps. That the "loop" of QZ is an object of the grid is the inference of the agent that recomputed part Q; it is not a word of the plan, and it says nothing about the continuum.

![Cross-sections of the end of QB and of the end of QZ on half-box 9: the gap of the two larger lengths with the long axis, before and after, and the largest change to a neighbor](../plots/m5_78_q_sections.png)

*The plane y = 0.375 on half-box 9, spacing 0.375. Left, the starts; middle, the ends, both CONVERGED; the lines are the long axis, the orange circles the pierced plaquettes within half a spacing of the plane. Right, the largest change of an entry of M from each node to its six neighbors. On the end of QZ patches with a change above 0.6 lie beside the loop; on the end of QB there are none.*

The loops of QZ were not flat either: their distance off the plane read 1.57 to 2.41, against radii of 3.15 to 4.62. The radius is the mean distance in the plane of least spread.

The energy at every stop, the stored stops of M5.42 included:

| Half-Box | Spacing | Start | Iteration | From | U | Gate | Gate Under 1e-3 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 6 | 0.375 | end of QB | 1000 | this run | 7.522678 | 2.9e-01 | no |
| 6 | 0.375 | end of QB | 3000 | this run | 7.509893 | 3.0e-03 | no |
| 6 | 0.375 | end of QB | 5572 | this run | 7.509890 | 5.1e-06 | yes |
| 9 | 0.375 | seed | 1000 | stored, M5.42 | 8.280109 | 4.0e-01 | no |
| 9 | 0.375 | seed | 3000 | stored, M5.42 | 7.801599 | 5.7e-01 | no |
| 9 | 0.375 | seed | 10000 | stored, M5.42 | 7.520788 | 6.8e-02 | no |
| 9 | 0.375 | seed | 20000 | this run | 7.513405 | 4.3e-04 | yes |
| 9 | 0.375 | end of QB | 1000 | this run | 7.582893 | 2.3e-01 | no |
| 9 | 0.375 | end of QB | 3000 | this run | 7.492143 | 2.5e-02 | no |
| 9 | 0.375 | end of QB | 10000 | this run | 7.480556 | 2.7e-02 | no |
| 9 | 0.375 | end of QB | 16046 | this run | 7.480221 | 1.4e-05 | yes |
| 12 | 0.375 | seed | 1000 | stored, M5.42 | 8.626268 | 5.5e-01 | no |
| 12 | 0.375 | seed | 3000 | stored, M5.42 | 8.046503 | 1.3e-01 | no |
| 12 | 0.375 | seed | 10000 | stored, M5.42 | 7.621968 | 8.2e-02 | no |
| 12 | 0.375 | seed | 20000 | this run | 7.603799 | 2.5e-03 | no |
| 12 | 0.375 | end of QB | 1000 | this run | 7.845772 | 2.8e-01 | no |
| 12 | 0.375 | end of QB | 3000 | this run | 7.623095 | 1.7e-01 | no |
| 12 | 0.375 | end of QB | 10000 | this run | 7.603611 | 1.4e-02 | no |
| 12 | 0.375 | end of QB | 20000 | this run | 7.599471 | 7.0e-03 | no |
| 18 | 0.375 | seed | 1000 | this run | 9.049089 | 2.1e+00 | no |
| 18 | 0.375 | seed | 3000 | this run | 8.488739 | 2.0e-01 | no |
| 18 | 0.375 | seed | 10000 | this run | 7.929337 | 9.9e-02 | no |
| 18 | 0.375 | seed | 20000 | this run | 7.823079 | 5.0e-02 | no |
| 18 | 0.375 | end of QB | 1000 | this run | 8.291133 | 2.4e-01 | no |
| 18 | 0.375 | end of QB | 3000 | this run | 8.015410 | 9.3e-02 | no |
| 18 | 0.375 | end of QB | 10000 | this run | 7.943419 | 4.4e-02 | no |
| 18 | 0.375 | end of QB | 20000 | this run | 7.939755 | 7.8e-03 | no |
| 6 | 0.25 | seed | 1000 | stored, M5.42 | 7.830820 | 1.9e+00 | no |
| 6 | 0.25 | seed | 3000 | stored, M5.42 | 7.667623 | 3.6e-01 | no |
| 6 | 0.25 | seed | 10000 | stored, M5.42 | 7.630314 | 4.3e-02 | no |
| 6 | 0.25 | seed | 20000 | this run | 7.629130 | 7.2e-05 | yes |
| 9 | 0.25 | seed | 1000 | stored, M5.42 | 8.393574 | 2.1e+00 | no |
| 9 | 0.25 | seed | 3000 | stored, M5.42 | 7.874505 | 2.3e+00 | no |
| 9 | 0.25 | seed | 10000 | stored, M5.42 | 7.643524 | 8.8e-02 | no |
| 9 | 0.25 | seed | 20000 | this run | 7.631151 | 6.2e-02 | no |

## 8. The print for section A3 of M5.65

M, "the energy of the charge at rest", for every end of QB at spacing 0.375 that was SMOOTH and CONVERGED, and on half-box 9 at both spacings; for QZ, "for each of the two starts of a row of QZ at spacing 0.375 that gives a radius by the rule of Q1". No row of QZ gave one, so no M of QZ is printed under A3; the energies stand here as found. The energy per length of the line and the ratio with it belong to part T of M5.65.

| Ladder | Half-Box | Spacing | Start | M = U₂ + U₄ + U_V | U₂ | U₄ | U_V | SMOOTH | CONVERGED | Radius Given | Printed As M By A3 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| QB | 6 | 0.375 | seed | 14.203423 | 5.863363 | 5.834976 | 2.505085 | yes | yes | yes | yes |
| QB | 9 | 0.375 | seed | 18.358239 | 9.346870 | 5.942452 | 3.068917 | yes | yes | yes | yes |
| QB | 12 | 0.375 | seed | 22.710444 | 13.210916 | 6.126774 | 3.372754 | yes | yes | yes | yes |
| QB | 18 | 0.375 | seed | 31.467373 | 21.388859 | 6.421983 | 3.656531 | yes | yes | yes | yes |
| QB | 9 | 0.25 | seed | 18.477674 | 9.353646 | 6.028796 | 3.095232 | yes | yes | yes | yes |
| QZ | 6 | 0.375 | seed | 7.652591 | 0.000000 | 5.833128 | 1.819463 | yes | yes | no | no |
| QZ | 6 | 0.375 | end of QB | 7.509890 | 0.000000 | 5.609870 | 1.900020 | yes | yes | no | no |
| QZ | 9 | 0.375 | seed | 7.513405 | 0.000000 | 5.791724 | 1.721682 | yes | no | no | no |
| QZ | 9 | 0.375 | end of QB | 7.480221 | 0.000000 | 5.661376 | 1.818846 | yes | yes | no | no |
| QZ | 12 | 0.375 | seed | 7.603799 | 0.000000 | 5.766845 | 1.836954 | yes | no | no | no |
| QZ | 12 | 0.375 | end of QB | 7.599471 | 0.000000 | 5.685292 | 1.914180 | yes | no | no | no |
| QZ | 18 | 0.375 | seed | 7.823079 | 0.000000 | 6.004646 | 1.818433 | yes | no | no | no |
| QZ | 18 | 0.375 | end of QB | 7.939755 | 0.000000 | 5.991726 | 1.948029 | yes | no | no | no |

Between the two spacings on half-box 9 M read 18.3582 and 18.4777. M follows the box through its quadratic term (§ 6), so each value belongs to its box.

## 9. What was known and what was expected

| Item | As The Task Page States It | What The Run Returned |
| --- | --- | --- |
| known before the run | the base states: one loop, 3.293 on half-boxes 8 and 10 at spacing 0.5, 3.316 on both at 0.25 | 3.293, 3.293, 3.316, 3.316, read again |
| known before the run | between them the quadratic term rose from 10.70 to 14.11, the curvature term went from 11.30 to 11.68, the potential from 5.30 to 5.40 | 10.70 to 14.11, 11.30 to 11.68, 5.30 to 5.40 |
| known before the run | the stored radii at $`L_1`$ = 0.3: 4.10, 5.97, 7.67, 10.47; at 0.1: 4.00, 5.47, 6.51, 7.93 | 4.097, 5.967, 7.674, 10.465; 4.001, 5.472, 6.512, 7.927, read again |
| known before the run | QZ on half-box 6: "the stored pair of spacings on half-box 6 (3.15 against 3.76) already fails CQ5" | 3.150 against 3.768 from the seed after 20 000 iterations; 3.727 from the end of QB at the coarser spacing |
| the drafter's expectation, not scored | "QA, QB and QC read SATURATES" | the rule returned SATURATES on all three; on QC it does not stand, its ends at half-boxes 12 and 18 being outside the symmetric sector |
| the drafter's expectation, not scored | "the saturated radius is larger for a larger $`L_1`$" | not read: at δ = 0.3 one SATURATES stands. In the symmetric sector on half-box 18: 5.159, 7.927, 10.465 at 0.03, 0.1, 0.3; on half-box 6 also 3.753 at 0.01, against 3.780 at 0.03 |
| the drafter's expectation, not scored | "QD and QE still read NEITHER at half-box 27" | the rule returned NEITHER on both; on QD it does not stand, its end at half-box 27 being outside the symmetric sector |
| the drafter's expectation, not scored | QZ "to end without a word for want of converged ends" | no word; seven of its nine rows not CONVERGED at the cap |
| the author's statement (version 5.0, p. 207, on the chain's action) | "At rest nothing holds it yet (constraint). Far from other charges its energy is the curvature term and a potential of the lengths." | not read: the ladder without the quadratic term has no word |

## 10. Deviations and readings

No clause of part Q was changed before or during the run. After it, the ruling of § 4 on the sector was made with the words known. Amendment 1 of M5.65 added the print of § 8; Amendments 2 and 3 change part N only. An AI agent wrote the script and this page; a second AI agent read the script against the plan in a fresh context before anything ran, and a third recomputed part Q from the stored fields with code of its own after the run. It confirmed the numbers of the 37 ends and found no rule misapplied; what it found on the sector and on QZ is folded in, named as its own where the number is.

**Readings,** taken where a sentence left a choice open and recorded before the run on the [task page](m5_78_task_details.md#readings-recorded-before-the-run-2026-12-25-utc) (1 to 8) or in the log of the script (9 to 13):

| # | Sentence | Reading | Consequence In This Run |
| --- | --- | --- | --- |
| 1 | Q1: the two rows of QZ at spacing 0.25, listed with no stored state | continued from the stops of M5.42 at 10 000 iterations to 20 000 in all | both stopped at the cap, not CONVERGED |
| 2 | Q1: "continued from the stored stop of M5.42 where one exists" | with a new optimizer memory, since none was stored | four rows: half-boxes 9 and 12 at 0.375, 6 and 9 at 0.25 |
| 3 | Q2 and Q3: when an end gives a radius to a word | also one loop, and at most 1 percent of the nodes at a gap under 0.05 (M5.44, section 2, row 5) | withheld nothing: every end met both |
| 4 | Q1: two starts per row of QZ, one word | the rule is asked of all four pairings of the starts | the pairings disagree, the sixth reason of § 7 |
| 4b | Q4, CQ5: "the difference is printed beside every radius of the ladder as its resolution" | printed once per ladder, in the table of CQ5 (§ 3), and not repeated beside each radius of § 5 and § 6 | a reader finds the resolution of a radius in § 3 |
| 5 | Q4, CQ1 | relaxed from the seed, against U recomputed from the stored field | met with no difference |
| 6 | Q4, CQ4: "every end" | the stored ends and the finer rows included; one failing end withholds the ladder's word | withheld nothing |
| 7 | Q4, CQ5 | both ends of a pair have to give a radius; on QZ each start is set against the finer row | the pair of half-box 6 from the end of QB stood 1.09 percent apart and was not met, its finer end not CONVERGED |
| 8 | Q2: the largest liftable cube of M5.46 | cubes at whole numbers of spacings, with their true half-widths | the half-widths of CQ4 |
| 9 | Q1: "with a cap of 20 000 iterations" | counted from the seed; 20 000 is one more stop, so CONVERGED at the cap compares with 10 000 | seven rows of QZ |
| 10 | Q1 "within 5 percent", CQ5 "within 3 percent" | over the smaller radius, by the reader; the second method is printed beside CQ5 | both methods gave the same side of the bar on every pair of CQ5 |
| 11 | Q4, CQ4: "the neutral ring of M5.65, CN4" | built as P6 states from the stored K line at spacing 0.3; the vacuum lengths beyond 11.5 from its core | read 0 |
| 12 | Q4: "+36 percent and −9 percent" | the reader's changes in whole percents | met |
| 13 | A3: which ends of QB | SMOOTH and CONVERGED; the resolution rule is not asked | all five ends of QB are printed |

**Facts of the run that the plan did not foresee.**

1. The script held the sector as a statement of the plan and not as a read, so the guard of Q5 against "one valley taken for the minimum" could not fail. Five ends with the quadratic term were outside the symmetric sector. It was found after the run, by the recomputation, and read again here (§ 4). Consequence: what the rule returned on QC and QD does not stand as a word of the plan; no number changed. The pair of CQ5 on QC is a pair of ends outside the sector.
2. The second method is not independent of the reader below its step h/4, and at spacings 0.5 and 0.25 it can return the reader's radius itself (§ 5). On QA the clause "by the reader and by the second method" was in effect one reading. On QB, QC, QD and QE the two readings differed by up to 0.031 on the boxes of the words.
3. Two of the rows of QZ not CONVERGED were kept from it by the inertia alone, a quantity that does not enter U at rest (§ 7).
4. On half-box 6 the two starts of QZ gave two CONVERGED ends at different radii (§ 7).

**The driver.** It imports the relaxation of M5.42 and carries only the optimizer's outer loop, a copy of the loop of the library that calls the same compiled routine, so that a stopped row could continue with its memory. No row was stopped or restarted, so that provision was not used. CQ1 returned the stored energy to every digit. The scripts were frozen a second time before anything ran, to add a lock against two starts of one item; the identity in § 1 is that of the second freeze, under which every item ran.

## 11. Not computed

From section Q5 and the scope of the plan:

| Item | State |
| --- | --- |
| a box beyond half-box 18 (QB, QC, QZ), 22.5 (QA) or 27 (QD, QE); a limit in the box | not run; no extrapolation made |
| the broken sector, which the forward stencil reaches | not run. The ends of QC and QD outside the symmetric sector were reached from the seed on the averaged stencil and are printed, with no word |
| the symmetric state of QC on half-boxes 9 to 18 and of QD on half-box 27, relaxed to an end | not run: a descent held in the sector would be a new row |
| the term $`g^{2} V \lvert \partial M \rvert^{2}`$, or a connection of the tensor's own | not in OpenWave's action |
| the author's chain action | no statement is made about it |
| a finer spacing on the largest boxes; any second spacing on QD and QE | not run |
| the three minima of the census, the rest of the second part of M5.78 | no plan |

**What stays open.** Whether the ends of QB on half-boxes 12 and 18 are minima; whether the radius of QB stops or goes on rising slowly beyond half-box 18; whether QE reaches a radius in a larger box; what QC and QD do in the symmetric sector on the boxes where their ends left it, and what the states outside it are; whether a CONVERGED ladder exists without the quadratic term, and which of its states the energy prefers.

## 12. Reproduction

The commands, from the research folder; the run folder must hold the frozen scripts and, one level up, a file `cap_epoch.txt` with the wall cap:

```bash
python3 -I -B scripts/m5_78_q_run.py --run-dir checkpoints/m5_65/run/q --selftest
python3 -I -B scripts/m5_78_q_run.py --run-dir checkpoints/m5_65/run/q --freeze
python3 -I -B checkpoints/m5_65/run/q/scripts_frozen/m5_78_q_run.py --run-dir checkpoints/m5_65/run/q --one NAME
python3 -I -B checkpoints/m5_65/run/q/scripts_frozen/m5_78_q_run.py --run-dir checkpoints/m5_65/run/q --reads
python3 -I -B scripts/m5_78_q_report.py --summary data/m5_78_q_summary.json --figures plots --check tasks/m5_78_q_findings.md
```

The report script reads the stored fields for the reads made after the run, and copies the numbers of the recomputation from its local files.

Every item in node-evaluations (iterations times nodes), at its cap and as run; a continued row counts the iterations of this run only. The wall cap was a run rule: one go is capped at 48 hours of wall time on one workstation.

| Item | Nodes Per Side | At Its Cap | As Run | Command |
| --- | --- | --- | --- | --- |
| CQ1 | 33 | 7.187e+08 | 4.618e+07 | `--one CQ1` |
| CQ2 | 73 | 3.040e+06 | 3.040e+06 | `--one CQ2` |
| CQ3 | stored fields | none | none | `--one CQ3` |
| QA-hb15-h0500-seed | 61 | 2.270e+09 | 2.708e+08 | `--one QA-hb15-h0500-seed` |
| QA-hb22p5-h0500-seed | 91 | 7.536e+09 | 1.199e+09 | `--one QA-hb22p5-h0500-seed` |
| QA-hb15-h0250-seed | 121 | 1.772e+10 | 2.990e+09 | `--one QA-hb15-h0250-seed` |
| QB-hb6-h0375-seed | 33 | 3.594e+08 | 1.851e+07 | `--one QB-hb6-h0375-seed` |
| QB-hb9-h0375-seed | 49 | 1.176e+09 | 1.038e+08 | `--one QB-hb9-h0375-seed` |
| QB-hb12-h0375-seed | 65 | 2.746e+09 | 2.568e+08 | `--one QB-hb12-h0375-seed` |
| QB-hb18-h0375-seed | 97 | 9.127e+09 | 1.225e+09 | `--one QB-hb18-h0375-seed` |
| QB-hb9-h0250-seed | 73 | 3.890e+09 | 6.372e+08 | `--one QB-hb9-h0250-seed` |
| QC-hb6-h0375-seed | 33 | 3.594e+08 | 3.270e+07 | `--one QC-hb6-h0375-seed` |
| QC-hb9-h0375-seed | 49 | 1.176e+09 | 4.087e+08 | `--one QC-hb9-h0375-seed` |
| QC-hb12-h0375-seed | 65 | 2.746e+09 | 1.024e+09 | `--one QC-hb12-h0375-seed` |
| QC-hb18-h0375-seed | 97 | 9.127e+09 | 4.026e+09 | `--one QC-hb18-h0375-seed` |
| QC-hb9-h0250-seed | 73 | 3.890e+09 | 2.136e+09 | `--one QC-hb9-h0250-seed` |
| QD-hb27-h0375-seed | 145 | 3.049e+10 | 5.613e+09 | `--one QD-hb27-h0375-seed` |
| QE-hb27-h0375-seed | 145 | 3.049e+10 | 3.457e+09 | `--one QE-hb27-h0375-seed` |
| QZ-hb6-h0375-fromQB | 33 | 7.187e+08 | 2.002e+08 | `--one QZ-hb6-h0375-fromQB` |
| QZ-hb9-h0375-seed | 49 | 1.176e+09 | 1.176e+09 | `--one QZ-hb9-h0375-seed` |
| QZ-hb9-h0375-fromQB | 49 | 2.353e+09 | 1.888e+09 | `--one QZ-hb9-h0375-fromQB` |
| QZ-hb12-h0375-seed | 65 | 2.746e+09 | 2.746e+09 | `--one QZ-hb12-h0375-seed` |
| QZ-hb12-h0375-fromQB | 65 | 5.492e+09 | 5.492e+09 | `--one QZ-hb12-h0375-fromQB` |
| QZ-hb18-h0375-seed | 97 | 1.825e+10 | 1.825e+10 | `--one QZ-hb18-h0375-seed` |
| QZ-hb18-h0375-fromQB | 97 | 1.825e+10 | 1.825e+10 | `--one QZ-hb18-h0375-fromQB` |
| QZ-hb6-h0250-seed | 49 | 1.176e+09 | 1.176e+09 | `--one QZ-hb6-h0250-seed` |
| QZ-hb9-h0250-seed | 73 | 3.890e+09 | 3.890e+09 | `--one QZ-hb9-h0250-seed` |
| the whole of part Q |  | 1.779e+11 | 7.652e+10 |  |

**The fields** are local, not tracked: the ends and stops of the rows under `checkpoints/m5_65/run/q/states/`, each rebuilt by the command of its item, with the sha256 of every end in the summary. A row of QZ that starts from the end of QB needs that row first. The stored ends that the ladders and controls read are those of [M5.42](m5_42_task_details.md) (`m5_42_relax.py --chain NAME`), [M5.46](m5_46_task_details.md) (`m5_46_pull.py`, chains B0a to B0d) and, for the ring of CQ4, the row R-K40-030 of [M5.63](m5_63_task_details.md), whose section S40.23 gives its command.

## What was checked, and by whom

Every check below was made by an AI agent in a context of its own. None of them wrote the script or the text it checked, and each was asked to refute, not to confirm.

| When | What Was Checked | What It Found |
| --- | --- | --- |
| before any item ran | the script of part Q, read against the plan | no departure that would change a read, a word or a control; one print of section A3 that could not appear, corrected before the freeze; the readings recorded on the [task page](m5_78_task_details.md#readings-recorded-before-the-run-2026-12-25-utc) |
| after the run | part Q, recomputed from the stored fields with independent code | below |

**The recomputation.** Its own energy with the plan's stencil; its own pierced faces, joined through shared cubes; its own line where the two larger lengths meet, followed on 144 half planes of the interpolated field; its own whole number on spheres. The part's script was not imported.

| Claim | Verdict | Its Numbers |
| --- | --- | --- |
| the three terms of 37 ends | confirmed | within $`4 \times 10^{-13}`$, relative |
| the loops, their plaquettes and radii, the largest change between neighbors, 37 ends | confirmed | identical |
| the rule of Q3 on QA, QB and QE | confirmed | +0.20, +4.55 and +30.0 percent by its own line |
| the rule of Q3 on QC and QD | confirmed as arithmetic, +3.70 and +13.5 percent | the ends are outside the symmetric sector (§ 4), so the two words do not stand as words of the plan |
| no word on QZ | confirmed | five of the six reasons hold each on its own |
| CQ1 to CQ5 | confirmed | CQ1: U 27.3008667, the other input 51.544; CQ3: +36.4 and −9.1 percent; CQ4: 1 on spheres around all 37 ends, 0 on its own ring without a whole turn; CQ5: 0.04, 0.03 and 1.85 percent on QA, QB and QC by its own line, 19.1 and 18.6 percent on QZ |

**What it found beyond the numbers,** each folded into the section named: the ends outside the symmetric sector (§ 4); the jumps of the long axis on every end without the quadratic term, from which it infers that the loop there is an object of the grid, two converged starts on half-box 6 that are 18 percent apart, and a pairing that compares two stops (§ 7); the second method as a search on a grid laid from the reader's own radius, so that the two methods are one reading where the change is small (§ 5).

**What it could not check.** Whether the ends of QB are minima: the lowest curvature it found against a mirror-odd change was positive on half-box 9 and not settled on half-boxes 12 and 18. The finer spacing on the boxes that the words read, where no state exists. The label SMOOTH and the gradient of the end of QD at half-box 27. The nested cubes of M5.46, for which it used spheres. The descents themselves, which were not run again.

## 13. Records

| Record | Where |
| --- | --- |
| the plan, the readings, the author's answer | [`m5_78_task_details.md`](m5_78_task_details.md) |
| the action, the budget, section A3 | [`m5_65_task_details.md`](m5_65_task_details.md) |
| the script of the run | [`m5_78_q_run.py`](../scripts/m5_78_q_run.py) |
| the scripts it imports | [`m5_42_eq42.py`](../scripts/m5_42_eq42.py), [`m5_42_relax.py`](../scripts/m5_42_relax.py), [`m5_44_loops.py`](../scripts/m5_44_loops.py), [`m5_46_degree.py`](../scripts/m5_46_degree.py) |
| the report script | [`m5_78_q_report.py`](../scripts/m5_78_q_report.py) |
| the summary | [`m5_78_q_summary.json`](../data/m5_78_q_summary.json) |
| the plots | [`m5_78_q_radius.png`](../plots/m5_78_q_radius.png), [`m5_78_q_terms.png`](../plots/m5_78_q_terms.png), [`m5_78_q_sections.png`](../plots/m5_78_q_sections.png) |
| the first part of M5.78 | [`m5_78_findings.md`](m5_78_findings.md) |
