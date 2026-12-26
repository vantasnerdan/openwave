# M5.65: the crossing of two lines at δ = 0.4, from relaxed states

> Opened 2026-12-01 when [M5.63](m5_63_task_details.md) was closed at its static stage: the crossing that M5.63 planned as its stage X continues here, under the author's answers of 2026-12-01 on discussion #186 ([discussioncomment-20044536](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20044536), 05:35 UTC, and [discussioncomment-20057093](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20057093), 15:23 UTC). Roadmap row: [`m5_roadmap.md`](../m5_roadmap.md). Thread record: [`m5_32_convo.md`](m5_32_convo.md). The runs it follows: part E of [M5.62](m5_62_task_details.md) and the static rows of M5.63.

**Status: parts T and N ran on 2026-12-25 and 2026-12-26 (UTC) in one go, on [the plan](#task-planning-2026-12-25-parts-t-and-n-one-go-with-the-second-part-of-m578) of 2026-12-25 with its Amendments 1, 2 and 3 ([findings](m5_65_findings.md); the review is the last section of this page); they were joined from the author's ask of 2026-12-24; the crossing is a stub.** No plan was written when this document was opened; nothing runs before a plan, its audit and the user's go. The draft of the crossing inside M5.63 (its stage X, sections X.1 to X.15) was never frozen and never ran; it is superseded by the plan this task will write, and stays in that document as written.

## The ask

The ask is the one M5.63 opened with (the author's answer of 2026-11-30 to the interim post of M5.62, quoted there): a crossing of two lines of different class from "a pair relaxed at rest, with the stepper's controls repeated on that seed", on the action of M5.42 with $L_1 = 0.03$ and the time part of M5.47, with a same-class pair as a control and every core resolved. Two posts of 2026-12-01 fixed what M5.63 had left open (evidence, not resolution).

| Point | The Author's Words | What It Fixes |
| --- | --- | --- |
| The gaps | "For unequal gaps with resolved cores, δ = 0.4 is a compromise (gaps 0.6 and 0.4)." "Either is fine with us if the plan states the core radius in spacings." | the crossing runs at δ = 0.4, the choice recorded in M5.63 on 2026-12-01 |
| Which J to cross | "the split state, reported as such. It is lower, both tilt sizes reach it, and it is what we expected on 29 Nov" | the J/K rows start from the split state (an I line off the axis beside a K-like core) |
| A second row | "If it is cheap, keep the symmetric J crossing as a second row, labelled as a crossing from a state that is not the minimum." | an optional row from the untilted symmetric J structure, with that label |
| The core radius on a moving line | "contracted, as you propose, with both radii printed. Please gate on the contracted radius (at least about two spacings at γ = 1.25), so a speed that fails it drops out instead of being read." | the resolution rule reads the contracted core; a speed that fails it is not run or not read |
| OW62-E1 | "yes, at δ = 0.4 at each speed whose core stays resolved, with the equal-gap pair at δ = 0.5 printed beside." | the same-class pair is scored at δ = 0.4; the pair at δ = 0.5 is a print |

**The author's expectation, registered on 2026-12-01 and, in their words, "not yours to score":** "the K line passes or reconnects with the K piece (commuting classes), and its crossing with the I piece leaves a −1 tether, or two ½ lines of one class (I and K do not commute)." A plan quotes it beside the words of its rows and does not score it. The author restated it on 2026-12-01 at 20:34 UTC ([discussioncomment-20063697](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20063697)), naming this run "the M5.62 crossing": "Our registered expectation for the M5.62 crossing is unchanged: the K line passes or reconnects with the K piece, and the I piece leaves a −1 tether or two ½ lines of one class." Capstone 5.1 (Part I, Sec. I.0b), read that day, lists the crossing as the test of one of its routes to a protected proton in the 3×3 reading: "non-commuting lines cannot cross without a −1 tether".

## What the static rows of M5.63 hand over

All at δ = 0.4, half-width 12, read from the record of M5.63 (its sections S40.14 to S40.39); the end fields are local, with their regeneration commands in its section S40.23.

| Item | State On 2026-12-01 |
| --- | --- |
| The relaxed K lines and I lines | CONVERGED at spacings 0.3 and 0.25; $r_c$ 0.4926 and 0.4912 (K), 1.0199 and 1.0189 (I) |
| The untilted symmetric J structure | R-J40-030 CONVERGED, R-J40-025 LOOSE (gate 0.4 percent above the bar); K-like core $r_c$ 0.4831 and 0.4820, the band 3.21 to 4.47 |
| The split state | T-J40-030-a CONVERGED on a gate 0.6 percent under the bar: an I piece 5.01 to 5.10 from a K-like core 0.43 to 0.45 off the axis; the three other tilted rows LOOSE, with the same reads as prints |
| The resolution at rest | RES met at both spacings ($r_c / h$ 1.61 and 1.93 on the twin, 1.64 and 1.96 on the K line) |
| Whether the split state is lower | not read at δ = 0.4 under the frozen rule (LOOSE ends); printed: 10.6 and 10.7 percent below the twin at spacings 0.3 and 0.25 |
| The box | not read; printed: the piece 4.2, 5.0 and 6.3 from the core in half-boxes 9, 12 and 18, two of the three from LOOSE ends |

## What a plan has to settle

1. **An end rule for the static states.** In the runs of M5.63 of 2026-12-01, twelve of twenty-three relaxations (five of the twelve rows at δ = 0.4, five of the seven continued rows, two of the four box rows) stopped above the gate of $10^{-5}$ at stops where the optimizer no longer lowered $U$; on the rows at δ = 0.4 and the continued rows the restarts moved $U$ by at most $2.2 \times 10^{-11}$ of its value. A plan states, before its rows, what such a stop gives: a gate tied to the precision of $U$, another optimizer or precision, or a second test that a stopped end must pass; with a control that a state that is not an end fails it.
2. **The reading of the author's gate on the contracted radius.** The rule of M5.63 reads "every core spans at least about two spacings" as $r_c \ge h$, and for a moving line $r_c / (\gamma h) \ge 1$. At γ = 1.25 the K-like core of the twin then reads 1.29 spacings at spacing 0.3 and 1.54 at 0.25, and passes. Read as a contracted radius of two spacings it passes at neither spacing and asks a spacing of 0.19 or finer. The plan puts the two readings to the author with its default. Settled by the author's answer of 2026-12-02 (the section at the end of this document): the first reading.
3. **The start states of the pairs.** The split state is on record from one CONVERGED row at one spacing; the plan states how a pair with a split J is relaxed at rest at two spacings, in the box of the pairs, and which stored end it starts from; whether the symmetric J row is cheap enough to keep.
4. **The box.** The distance of the piece from the core followed the box in the prints of M5.63. The plan states the box of the pairs, what the piece's distance is in it, and what the crossing reads if the I piece and the K line meet before the cores do.
5. **The reader of the crossing on a split J.** The typed graph of the draft in M5.63 read a J structure with a ring; the split state has no ring and a second line. The words (PASS, RECONNECT, TETHER, BRIDGE and the rest) need their reachability shown in the geometry of the rows, for the K piece and for the I piece.
6. **The open findings of the fourth audit of the draft** (M5.63, the section on the author's answer on the gaps): a reconnection of two K lines whose corners still touch read BRIDGE; TETHER on a J/K row readable only at small separations; the critical path against the cap; the bound of one control of the stepper without a basis; a default start that the reachability checks never covered. Each is settled in the new geometry or shown not to arise there.
7. **The scoring of OW62-E1** by the table the author accepted on 2026-11-29, with the stricter reading printed beside it (the question EQ4 of the draft is withdrawn), at δ = 0.4, at each speed whose contracted core passes the gate.
8. **The stepper's controls on the relaxed seed**, the two that were not met on the analytic seed in part E of M5.62 among them.

## The author's answer of 2026-12-02: the gate is on the diameter, the box print reads as a pair pushed apart

The author answered the results post that closes M5.62 on 2026-12-02 at 06:55 UTC ([discussioncomment-20073321](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20073321); [thread record](m5_32_convo.md)). Two of its points bear on this task (evidence, not resolution), and its order puts [M5.64](m5_64_task_details.md) before it: "Order: M5.64 first."

| Point | The Author's Words | What It Fixes |
| --- | --- | --- |
| The gate on a moving core | "your default, the contracted radius of at least one spacing, both radii printed. My \"two spacings\" meant the diameter." | item 2 of the list above is settled: a speed is read while $r_c / (\gamma h) \ge 1$. On the twin's K-like core that holds up to $\gamma = r_c / h$ of 1.61 at spacing 0.3 and 1.93 at 0.25, and γ = 1.25 passes at both (1.29 and 1.54 spacings) |
| The print of the box | "As a print, the piece-to-core distance growing with the box (4.2, 5.0, 6.3 in half-boxes 9, 12, 18) reads like a pair pushed apart until the faces stop it, not a bound pair; we do not ask for more on it now." | no further box rows are asked. For items 3 and 4: on the author's reading the split state is two lines that repel, held at a distance the box sets, so the plan states the distance of the I piece from the K-like core as a property of the box of the pairs, not of the state, and says what a "J" row crosses when its two lines stand that far apart |

**After the record: the author's post of 2026-12-02 18:57 UTC.** In the answer to the plan post of [M5.64](m5_64_task_details.md) ([discussioncomment-20088379](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20088379); [thread record](m5_32_convo.md)) the author proposes a protected barrier "later (M5.65 or after)". It is filed as its own stub, [M5.66](m5_66_task_details.md); the scope of this task is unchanged.

## Held on 2026-12-13, behind the series M5.71

The author's answer of 2026-12-13 to the post on the medium under the field ([discussioncomment-20371335](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20371335); [thread record](m5_32_convo.md)) reads: "After M5.70, let your next runs go to the medium question. Hold the queued tasks meanwhile". This task was a queued task of that day. Its roadmap row moved from NEXT to BACKLOG, and it stays as written until the series [M5.71](m5_71_task_details.md) is reviewed or the author asks for it.

## Released on 2026-12-18

The series [M5.71](m5_71_task_details.md) closed on the author's answer of 2026-12-18 ([discussioncomment-20504117](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20504117); [thread record](m5_32_convo.md)): "The series stops, as its rule says, and the records stay." The reply does not name the held tasks: the reading made on OpenWave, on the user's decision, is that a hold given for the time of the series ended with it, and the roadmap row returned from BACKLOG to NEXT. Nothing else on this page changed: the task was a stub at that date, and its place among the released tasks was put on the list of questions for the next post from OpenWave.

## Joined on 2026-12-25: two runs asked with version 5.0 of the chain paper

With version 5.0 of the chain paper the author named three runs "that would help most, if they fit into M5" ([discussioncomment-20705895](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20705895), 2026-12-24 19:12 UTC; [thread record](m5_32_convo.md); evidence, not resolution). On the user's decision of 2026-12-25 the open list does not grow, and two of the three joined this task, which holds the relaxed lines at δ = 0.4; the third joined the second part of [M5.78](m5_78_task_details.md). The crossing of two lines stays this task's last part, as written above, with no plan.

| Part | The Author's Words | What The Paper Says (version 5.0; [citations](../../theory/_CITATIONS.md); not checked) |
| --- | --- | --- |
| T, the tension | "The tension of a straight half-turn line about the charge axis, for δ = 0.4, 0.2, 0.1. We find 5.4 δ²." | p. 208: "Take the lengths 1, δ, 0. A half-turn line about the charge axis weighs 5.4 δ² per length", and a line about the middle or the short axis "weighs 1.9 to 5.3 (at δ = 0.4)"; the numbers are from a second solver, which the paper elsewhere describes as running a tensor with a connection of its own. p. 207: where an axis leans, a line "has no tension", for "every line of an axis whose tilts have no stiffness of second order". p. 204: of the three half-turn lines at the lengths 1, 0.4, 0, "the third such line falls apart into the other two" |
| N, the closed line without charge | "A closed line without charge, started from its time derivative. In a tensor field with a quadratic gradient term it splits into −1, 0 and +1. Does it in M5?" | p. 207: a closed half-turn line of the charge axis with one whole turn carries charge 1.0000; "without the turn it is gone after 2R/c"; "driven by its time derivative one closed line without charge splits into three, with −1, 0 and +1 turns. From the same M the reversed derivative closes them". p. 208: a line about the middle or the short axis, "closed to a ring", "is gone after about R/c with 57 to 81 % of its energy in light". The splitting run is cited from section 11.9 of the companion paper on beta decays; the deposited version 8.0 of that paper holds no such section, so the start of that run (the field and its time derivative) was not available when this plan was written |

## TASK PLANNING (2026-12-25): parts T and N, one go with the second part of M5.78

**Status of this plan.** Drafted on 2026-12-25. An independent AI agent tried to refute the draft and another checked its numbers and quotations against the record and the paper; their findings are folded into the text below. The go waits for the post of the plan on the thread and the author's answer. The crossing is not in this plan.

**Scope.** Part T reads the energy per length of a straight half-turn line about the long axis on OpenWave's action, term by term, at δ = 0.4, 0.2 and 0.1, with and without the quadratic gradient term, from upright and from leaning starts. Part N releases a closed half-turn line of the long axis without a whole turn, at rest and with a time derivative, and reads whether it goes, and whether it splits into closed lines with whole turns. Both parts and part Q of [M5.78](m5_78_task_details.md#task-planning-2026-12-25-the-second-part-q-what-holds-the-loop-of-a-charge-at-rest) run in one go.

### P1. The action, the names and the reading of "the charge axis"

The field is a real symmetric 3 × 3 matrix M on a cubic grid of spacing h, with the faces held. The static energy is that of [M5.42](m5_42_task_details.md) ([`m5_42_eq42.py`](../scripts/m5_42_eq42.py)), which the author accepted for the crossing on 2026-11-30:

```math
U = h^{3} \sum_{n} \Big[ L_{1} \sum_{i} \lvert \partial_{i} M \rvert^{2} + \kappa \sum_{i \lt j} \lvert [\partial_{i} M, \partial_{j} M] \rvert^{2} + v \sum_{k=1}^{3} \big( \mathrm{tr}\, M^{k} - c_{k} \big)^{2} \Big] = U_{2} + U_{4} + U_{V}
```

with $`c_{k} = 1 + \delta^{k}`$, so that the vacuum has the lengths 1, δ, 0 on the axes $`e_{1}, e_{2}, e_{3}`$; κ = v = 1; the mirror-averaged stencil. $`U_{2}`$ is the quadratic gradient term, $`U_{4}`$ the curvature term, $`U_{V}`$ a potential of the lengths. The time part is that of [M5.47](m5_47_task_details.md) ([`m5_47_evolve.py`](../scripts/m5_47_evolve.py), unchanged): with $`R = \partial_{t} M`$,

```math
T = h^{3} \sum_{n} \Big[ L_{1} \lvert R \rvert^{2} + \kappa \sum_{i} \lvert [R, \partial_{i} M] \rvert^{2} \Big], \qquad E = T + U
```

stepped by the fourth-order Runge-Kutta scheme on (M, p), $`p = \partial T / \partial R`$, the outer shell of nodes held.

| Name | Meaning On OpenWave |
| --- | --- |
| the long axis | $`e_{1}`$, the eigenvector of the largest length |
| a line of class I, J, K | a half-turn line about $`e_{1}, e_{2}, e_{3}`$: once around it the two other axes turn by half a turn ([M5.62](m5_62_task_details.md), part E) |
| the gap of a line | the difference of the two lengths it turns: δ for I, 1 for J, 1 − δ for K |
| a half-turn line of the long axis | a line around which the long axis itself comes back reversed: class J or K |
| a whole turn along a closed line | the degree of the long axis on a closed surface around the line, read up to its sign |

**The reading used, put to the author as a question.** "The charge axis" is read as the long axis. The line of part T is then class I, whose gap is δ, which is what a weight proportional to δ² asks for; the paper's 1.9 to 5.3 for the two other lines at δ = 0.4 is 5.4 times the squares of their gaps, 0.36 and 1. The closed line of part N is a closed half-turn line of the long axis: at δ = 0.4 that is class K, since the one converged tilted row of [M5.63](m5_63_task_details.md) at that δ showed the J line falling apart into an I line and a K-like core, as page 204 of the paper reports for the author's own lines.

### P2. Part T: the rows

The instrument is that of stage S40 of M5.63: L-BFGS-B on the six components from the analytic line of class I along x (core blend $`r_{s} = 0.6`$ at δ = 0.4, scaled as below), all six faces held at the untilted seed, at most three restarts ([`m5_63_s40_run.py`](../scripts/m5_63_s40_run.py), `run_cont`). That script fixes its gate, its restart tolerance and $`L_{1}`$; the new driver, `m5_65_t_run.py`, carries the same continuation with those three numbers as arguments, lists the rows, adds the reader's window for δ = 0.2 and 0.1, and logs the energy by term, the gate, the lean and the largest change between neighboring free nodes every 100 iterations. The iteration cap is 10 000 per row.

| Family | Rows | δ | $`L_{1}`$ | Half-Width H | Spacing (Nodes Per Side) | Start |
| --- | --- | --- | --- | --- | --- | --- |
| the box ladder | T40-09, T40-12, T40-18 | 0.4 | 0.03 | 9, 12, 18 | 0.3 (61, 81, 121); T40-12 also at 0.25 (97) | upright; T40-12 also leaning by 0.3 |
| the scaled rows | T20-24, T10-48 | 0.2, 0.1 | 0.03 | 24, 48 | 0.6 and 0.5; 1.2 and 1.0 (81 and 97) | upright |
| the fixed box | T20-12, T10-12 | 0.2, 0.1 | 0.03 | 12 | 0.3 (81) | upright |
| without the quadratic term | Z40-12, Z40-18 | 0.4 | 0 | 12, 18 | 0.3 (81, 121); Z40-12 also at 0.25 (97), from the same three starts | upright, leaning by 0.1, leaning by 0.3 |
| without the quadratic term, smaller δ | Z20-12, Z10-12 | 0.2, 0.1 | 0 | 12 | 0.3 (81) | upright and leaning by 0.3 |

T40-12 upright at both spacings is the stored pair R-I40-030 and R-I40-025 of M5.63 and is read, not rerun. In the scaled rows the box, the spacing and the blend are those of T40-12 multiplied by 0.4/δ.

**A leaning start.** The upright seed keeps the long axis along the line at every node, and the energy cannot move it off: the components that would lean it stay zero to rounding in the stored ends of M5.63. The paper's way for a line to lose its tension is an axis that leans. So a leaning row starts from the seed turned about y by the angle $`\varepsilon\, e^{-(r/2)^{2}} \cos^{2}(\pi x / 2H)`$, r the distance to the axis, ε = 0.1 or 0.3, with the faces at the untilted line. The sizes and the factor along the line are those of the tilt of M5.63, section S.4; the turn here is about y, with a width of 2. T40-12 leans at spacing 0.3 only; Z40-12 leans at both spacings. Every end and every stop is printed with its energy.

**The end rule (item 1 of the list above, for these rows).** Only an end that is CONVERGED by the rule of M5.63 gives a read. The gate is that of M5.63, $`10^{-5}`$ on the largest gradient entry over h³, multiplied by (δ/0.4)³, the factor by which the gradient of the turned components falls with δ, and the restart tolerance is multiplied by the same factor, so that a restart cannot stop above the gate by its own rule. An end that stops above the gate gives no read of a weight; the stopped-state readings that M5.63 printed are not used here. The rows Z are read at their cap by the rule of P4, whether or not they end.

### P3. Part T: the reads

| Read | Definition |
| --- | --- |
| the energy per length, by term | $`U_{2}, U_{4}, U_{V}`$ summed over the planes $`\lvert x \rvert \le H/2`$ (trapezoid, end planes at half weight), divided by H: the middle half of the box, the rule of the box rows of M5.63. At H = 12 it is the read of stage S |
| the core radius $`r_{c}`$ | reader (l) of M5.63 in the plane x = 0: the radius at which the azimuthal mean of the least gap first reaches $`g_{\ast} = \tfrac12 \min(\delta, 1 - \delta)`$, on radii from 0 to H/2 |
| the class | the holonomy on circles around the axis, reader (a) of M5.62: I around, 1 beside |
| the lean | the largest of $`\lvert M_{xy} \rvert, \lvert M_{xz} \rvert`$ over the middle half |
| RES | $`r_{c} \ge h`$ on the row itself |

### P4. Part T: what is stated before the run, the checks and the words

Away from its core an upright straight line of class I is a rigid half turn of the pair $`e_{2}, e_{3}`$: its two derivatives are multiples of one matrix, so $`U_{4} = 0`$ there, the lengths are the vacuum's, so $`U_{V} = 0`$, and the quadratic term alone is left, with density $`L_{1} \delta^{2} / (2 r^{2})`$. Between the radii a and R that is

```math
\frac{U_{2}}{\text{length}} = \pi L_{1} \delta^{2} \ln \frac{R}{a}
```

So on this action, with its quadratic gradient term, the weight of an upright line grows with the logarithm of the distance to the wall. A weight of 5.4 δ² with no box then names a box, or an action in which that logarithm is cut off. That is the first question to the author (P10).

**With the quadratic term part T gives numbers, checks and one word.** The logarithm in the box is known before the run and is run as a check of the instrument (CT1 and CT5 of P5). The dependence on δ is not known in closed form: the potential carries a part in the third power of M that does not scale with the rest, and the curvature term changes the shape of the core, so neither the energy per length over δ² nor the core radius times δ is a constant.

| Item | Rule |
| --- | --- |
| printed, without a word | for every row the three terms per length, $`r_{c}`$, and $`T / (L_{1} \delta^{2})`$; between neighboring δ the exponent of the whole energy per length, in the scaled rows and in the fixed box |
| UPRIGHT IS LOWEST | T40-12 from its leaning start ends CONVERGED with an energy per length within $`10^{-4}`$, relative, of the upright end and a lean under 0.01 |
| LEANS | that end is CONVERGED, lower than the upright end by more than $`10^{-4}`$, relative, with a lean of 0.01 or more |
| no word | anything else: an end that is higher, an end that did not converge, a lower end without a lean. It is printed as found |

**Without the quadratic term a plan-time probe changed the words.** On 2026-12-25 the row Z40-12 was run from its upright start at spacing 0.3 for 1500 iterations ([`m5_65_probe_z_row.py`](../scripts/m5_65_probe_z_row.py); [output](../data/m5_65_plan_probes.txt)). The energy per length of the whole box fell from 0.0439 at the seed to a plateau of 0.016759, held from iteration 100 to 400 while the gate fell no lower than $`4 \times 10^{-4}`$ at the logged iterations. Then the row left the plateau and was still falling at the cap, at 0.01505, 10 percent under the plateau, the potential falling and the curvature term steady. With the fall, the largest change of an entry of M between neighboring nodes rose from 0.082, the seed's own value, to 0.30 at iteration 500 and 0.40 at the cap: the whole of δ within one spacing. The lean stayed zero, as it must from an upright start. So on this grid the upright line without the quadratic term leaves its plateau by a break. The curvature term does not see a gradient in which M changes along one direction only, so the field can jump across a sheet at no cost in that term. A CONVERGED end is not expected, and words that need one could not fire.

The words below replace them, read at the cap of 10 000 iterations. The plateau of an upright row is its energy per length at the smallest gate among its first 1000 iterations, logged every 100. A break is a change of δ/2 or more in an entry of M between two neighboring free nodes; the seeds read 0.082 and 0.068 at spacings 0.3 and 0.25.

| Word | Read On | Rule |
| --- | --- | --- |
| HOLDS UPRIGHT | Z40-12 at spacings 0.3 and 0.25, all three starts | every start ends CONVERGED within 1 percent of the plateau of the upright row of its spacing, with a lean under 0.01 and no break |
| LEAVES BY A BREAK OF THE GRID | the upright start of Z40-12 | at either spacing the energy per length at the cap is more than 5 percent under the plateau, with a break. It is a state the grid sets, and nothing is said by it about the continuum |
| LEAVES BY LEANING | the leaning starts of Z40-12 | at both spacings a leaning start is, at the cap, more than 5 percent under the plateau of the upright row of the same spacing, with a lean of 0.01 or more and no break |
| no word | | anything else, a fall with neither a lean nor a break among it; it is printed as found |

The second and the third word are read on different starts and can both hold; both are then stated. The upright start at spacing 0.3 already met the second word at iteration 1500 of the probe, so that branch is known before the run; what the run adds is the leaning starts, the finer spacing, the larger box, the smaller δ and the cap.

Printed without a word: for every row Z the energy per length by term, the gate, the lean and the largest change between neighbors every 100 iterations, at both boxes and both spacings; whether the fall is slower in the larger box; the same for δ = 0.2 and 0.1. No weight per length is stated for a row that has no end.

$`T / (L_{1} \delta^{2})`$ is OpenWave's number in OpenWave's units: at δ = 0.4 and H = 12 the stored row gives 11.49. It is not set against the author's 5.4, whose units, box and action differ.

**Known before the run (not blind).** The stored rows: 0.055144 and 0.055165 per length and $`r_{c}`$ of 1.0199 and 1.0189 for the I line at spacings 0.3 and 0.25; 0.196958 and 0.4926 for the K line. A probe of 2026-12-25 split the stored I line of the whole box into 0.0384, 0.0066 and 0.0118 per length for $`U_{2}, U_{4}, U_{V}`$. **The drafter's expectation, not scored:** an exponent a little under 2 in the scaled rows and above 2 in the fixed box, where the logarithm shrinks with the core; the upright line lowest with the quadratic term. Without the quadratic term the upright start is expected to read LEAVES BY A BREAK OF THE GRID, as the probe did; no expectation is written for the leaning starts, which are where a line that leans as page 207 of the paper describes could show.

### P5. Part T: controls (three tries each; a control not met gives no word from what it guards)

| Control | Input | Met When | An Input On Which It Returns The Other Answer |
| --- | --- | --- | --- |
| CT1, the log law | the analytic line of class I at H = 9, 12, 18, not relaxed; then the relaxed box ladder | the slope of $`U_{2}`$ per length in ln H over $`\pi L_{1} \delta^{2} = 0.015080`$ within 0.01 of 1 on the seeds (probe of 2026-12-25: 1.000, 1.000) and within 0.05 on the ladder | the analytic line of class K: 2.25 on both intervals (probe: 2.250, 2.250) |
| CT2, the terms and the continuation | the stored T40-12 end under the evaluator of M5.42; T40-12 upright at spacing 0.3 run again by the new driver with the gate and the tolerance of M5.63 | $`U_{2} + U_{4} + U_{V}`$ equals the stored U to $`10^{-12}`$; the rerun ends CONVERGED with U within $`10^{-9}`$, relative, of the stored end | $`L_{1}`$ set to 0.3: both differ |
| CT3, the lean and the break | the leaning seed at ε = 0.3; the upright seed with the field of one half-space (z above 3) turned by a quarter turn about x | the lean read is above 0.01 on the first and its energy is above the upright seed's; the second reads a break, a largest change of δ between neighbors | the upright seed: a lean of zero to rounding and a largest change of 0.082, under δ/2 |
| CT4, the reader's window | the analytic I line at δ = 0.2 and 0.1 with the scaled blend | class I around, 1 beside; $`r_{c}`$ within 8 percent of the closed form of M5.63 | a blend twice as wide: $`r_{c}`$ outside 8 percent |
| CT5, the logarithm between boxes | at δ = 0.2 and at 0.1, the scaled row of 81 nodes and the fixed-box row | the difference of their $`U_{2}`$ per length over $`\pi L_{1} \delta^{2} \ln (H_{\text{scaled}} / 12)`$ within 0.05 of 1; printed, and it guards no word | the same on the analytic K lines at those δ: 16 and 81 |

### P6. Part N: the seed, the rows and the default start

**On record.** [M5.20](m5_20_task_details.md) and [M5.20.1](m5_20_1_task_details.md) followed a closed vortex loop in time on the action and with the instrument of that series: every run unwound, in M5.20.1 nine at the lengths 1, δ, 0 and one at δ = 0, with the energy conserved in the closed boxes. The relaxed unit that [M5.47](m5_47_task_details.md) evolved holds one loop with a whole turn. No closed line without a whole turn was followed on the action of P1.

**The seed.** A closed line of class K in the plane z = 0.07 (set off the nodes), radius $`R_{0}`$, its axis through (0.11, 0.17), off the nodes. With Ω(x) the solid angle under which the ring's disc is seen from x, which jumps by 4π across the disc and tends to 0 far away:

```math
e_{1} = \cos \tfrac{\Omega}{4}\, \hat{x} + \sin \tfrac{\Omega}{4}\, \hat{z}, \qquad e_{2} = - \sin \tfrac{\Omega}{4}\, \hat{x} + \cos \tfrac{\Omega}{4}\, \hat{z}, \qquad e_{3} = \hat{y}
```

Around the core circle the long axis makes its half turn; far away the field is uniform, so the line has no whole turn. Ω is harmonic, so away from the core the seed is a rest state of the quadratic term for a turn in one fixed plane, and the curvature term vanishes there. At a distance d from the core circle the three lengths are those of the stored relaxed straight K line of M5.63 at the same distance from its axis (the azimuthal mean of its end at spacing 0.3), so that the core starts near its own rest shape.

**The grid.** δ = 0.4, $`L_{1} = 0.03`$, spacing 0.3, reads every 0.25. The time step is fixed by a pilot before any row: NR-30 and ND-8 run to t = 3 at steps 0.02, 0.01 and 0.005 in turn, and the largest step at which the energy of both moves by less than $`2 \times 10^{-4}`$ of E(0) is the step of every row; if none does, no row of part N runs.

| Row | $`R_{0}`$ | Half-Width (Nodes) | Start | Runs To t |
| --- | --- | --- | --- | --- |
| NR-30 | 3.0 | 12 (81) | at rest | 12 |
| NR-30-D, NR-30-B, NR-30-F | 3.0 | 12; 15 (101); 12 at spacing 0.25 (97) | at rest: half the time step; the larger box; the finer spacing | 12 |
| NR-30-L | 3.0 | 12 (81) | at rest, the seed turned about z by the angle 0.1 on half of the ring (the profile of the default start below) | 12 |
| NR-45 | 4.5 | 15 (101) | at rest | 15 |
| ND-2, ND-4, ND-8 | 4.5 | 15 (101) | the default start below, $`\omega_{0} = 2, 4, 8`$ | 15 |
| ND-4-D, ND-4-B, ND-4-F | 4.5 | 15; 18 (121); 15 at spacing 0.25 (121) | ND-4 at half the time step; in the larger box; at the finer spacing | 15 |
| NA | as given | | the author's start, if the answer to P10 gives it, by a dated amendment | |

A wave that leaves the ring, or the driven region two units outside it, and reflects at the held faces is back at the ring after 17.7 on the rows at $`R_{0} = 3`$ and after 16.7 at the earliest on the rows at 4.5, later than every last read.

**The default start (OpenWave's own, not the author's).** The frame is set turning about z on one half of the ring: $`\partial_{t} M = \Omega_{t}(x)\, [G_{z}, M]`$ with $`G_{z}`$ the generator of the turn about z and

```math
\Omega_{t} = \omega_{0}\; \tfrac12 \Big( 1 + \tanh \frac{x - x_{0}}{1} \Big)\; e^{-(d/2)^{2}}
```

$`x_{0}`$ the x of the ring's axis and d the distance to the core circle, set to zero on the shell. Around the core the long axis sweeps a half circle in its plane, so where the frame has turned once about z on one half of the ring and not on the other, the two arcs between them carry one whole turn each, in opposite senses. One turn takes $`2\pi / \omega_{0}`$, which is 3.1, 1.6 and 0.8 for the three strengths, against 4.5 for a wave to cross the radius. The start can wind the line up, with the energy put in by hand; a null on it says nothing about the author's start.

### P7. Part N: the reads and the words

| Read | Definition |
| --- | --- |
| the lines | the pierced plaquettes of the long axis and their connected sets, the reader of [M5.44](m5_44_task_details.md): a set of 8 or more is a line, with its center, radius and spread |
| the whole turns of a line | the degree of the long axis on a closed box surface of grid nodes around that line alone, the reader of [M5.46](m5_46_task_details.md): the smallest box that stays 1.5 away from every plaquette of the line and of every other line, enlarged by one spacing up to five times until it is liftable (no pierced triangle, gap above 0.2); a whole number up to its sign, or no number |
| the sense of two lines | the same read on a box around both: 0 for opposite senses |
| the resolution, printed | for a line read at two reads in a row: $`r_{c} / (\gamma h)`$ with γ from the rate of change of its radius, the quantity of the author's gate of 2026-12-02 for the crossing. It gates no word here: a line that closes at a speed near 1 falls under it before it goes, so the gate would void the event it guards. The rows at the finer spacing are the guard |
| the energies | T, U and E at every step |

A row gives a word only when its energy stays within $`10^{-3}`$ of E(0). $`t_{g}`$ is the first time from which no line is left up to the last read.

| Word | Read On | Rule |
| --- | --- | --- |
| GONE | NR-30 and NR-45 | $`t_{g} \le 3 R_{0}`$ on both. $`t_{g} / R_{0}`$ is printed beside the paper's 2 (p. 207) and its "about" 1 (p. 208) |
| GONE LATE | the same | no line at the last read of both, and $`t_{g} > 3 R_{0}`$ on at least one |
| STAYS | the same | at the last read of either a line of radius at least $`R_{0} / 2`$ is left |
| no word | | anything else |
| SPLITS INTO THREE WITH WHOLE TURNS 1, 0, 1 | each driven row | at reads spanning at least one unit of time: exactly three lines, whole numbers 1, 0 and 1 on the surfaces around each, and 0 on a surface around the two that read 1 |
| NO SPLIT | each driven row | at no read more than one line; whether the line goes is printed |
| other | each driven row | any other count or set of whole turns, reported as found, with no word |

GONE and STAYS are words for the line of the seed, whose third axis points one way everywhere; NR-30-L says whether a start off that plane ends the same (CN7).

### P8. Part N: controls (three tries each)

| Control | Input | Met When | An Input On Which It Returns The Other Answer |
| --- | --- | --- | --- |
| CN1, the stepper's record | the input of E1 of M5.47 | its recorded drift and ratio within 1 percent; the vacuum dispersion within 1 percent | the same input at twice the time step: a drift about thirty times the recorded one |
| CN2, the seed's quiet | the straight K line built as the seed is, from the lengths of the stored relaxed line, at rest, to t = 10 | the largest T per length under 2 percent of the line's energy per length | the analytic line with the blend $`r_{s} = 0.6`$ of M5.62: above 2 percent |
| CN3, the event | a manufactured field of three closed lines: two coaxial rings of radius 3 of opposite sense and a ring of radius 2 without a whole turn | three lines; 1, 1 and 0 on the surfaces around each; 0 around the first two (probe of 2026-12-25: met, at spacing 0.5, on a field without a core, with the angle of the ring taken in its meridian plane and not as the solid angle of P6) | two point sources of the same sign (`pair_field` of M5.46): 2 around both |
| CN4, the seed | the seed at $`R_{0} = 4.5`$ | one line of radius within half a spacing of 4.5; 0 on a liftable surface around it that stays at least 3 inside the faces (probe, under the conditions of CN3: met) | the ring opened from a hedgehog (`ring_field` of M5.46): 1 |
| CN5, the step | NR-30-D and ND-4-D | the same word as the row; $`t_{g}`$ within 0.25 where both have one, otherwise the same count of lines at the last read and the radius of each within one spacing; the energy drift at least 8 times smaller | a comparison of two rows |
| CN6, the box | NR-30-B and ND-4-B | the same word; $`t_{g}`$ within 0.5 where both have one, otherwise the same count of lines at the last read and the radius of each within one spacing | a comparison of two rows |
| CN7, the spacing and the plane | NR-30-F, NR-30-L and ND-4-F | the same word as the row; $`t_{g}`$ within 0.5 where both have one | a comparison of two rows |

A word of the rest rows needs CN1, CN2, CN4 and the four repeats of NR-30 (NR-30-D, -B, -F, -L); NR-45 has no repeat of its own and stands on those of NR-30. The word of ND-4 needs CN1 to CN4 and its three repeats (ND-4-D, -B, -F); ND-2 and ND-8 have no repeats of their own, and their words stand on the repeats of ND-4 and are stated so. The reversal control of the stepper (K5 of M5.62, part E) is not asked: the scheme damps content the grid does not resolve ([M5.47](m5_47_task_details.md)), and a seed that is not a solution turns part of its energy into motion at once, as part E recorded on its analytic seed of two lines.

### P9. The run budget, the parallel shape and the cut order

| Item | Value |
| --- | --- |
| part T at its caps | about $`2 \times 10^{11}`$ node-evaluations: 22 new rows of 61³ to 121³ nodes at 10 000 iterations, and the rerun of CT2 |
| part N at its caps | about $`4 \times 10^{10}`$ node-steps of four evaluations each: twelve rows, the pilot and the controls, at the smallest step of the pilot |
| part Q (M5.78) at its caps | about $`1.9 \times 10^{11}`$ node-evaluations |
| the fit | the three parts together fit one go, which is capped at 48 hours of wall time on one workstation ([roadmap conventions](../m5_roadmap.md#conventions)); the rate is measured on the first rows, before the rest are queued |
| the parallel shape | independent rows in a pool of single-threaded processes, the largest grids first; the dynamics rows in the same pool. No row is split inside |

| Cut, In This Order, If The Rate At The Go Asks For It | What It Withholds |
| --- | --- |
| the ladder QE of part Q at half-box 27 | the word of QE; the stored word of M5.44 for that coefficient stands |
| the ladder QD at half-box 27 | the word of QD; M5.44 gave that coefficient no word, and its radii stand |
| ND-8, then ND-2 | those two rows; ND-4 and its controls stay |
| T10-12 | its prints and its half of CT5 |

No control row is cut: a cut that would remove one removes the words it guards, and is stated so.

Sustained compute load: yes.

### P10. Questions to the author, with the defaults the run takes

| # | Question | Default |
| --- | --- | --- |
| 1 | On which action and in which box does a half-turn line about the charge axis weigh 5.4 δ²? On OpenWave's action, with its quadratic term, the energy per length of that line grows with the logarithm of the distance to the wall | the numbers of P4 are printed in OpenWave's units; no number is set against 5.4 |
| 2 | The start of the run in which a closed line without charge splits, as a formula or a file: the field and its time derivative at t = 0, the action and its couplings, the box. The deposited version 8.0 of the companion paper does not hold its section 11.9 | the default start of P6, stated as OpenWave's own |
| 3 | Is the charge axis the long axis, so that the line of part T is class I, the closed line of part N a closed half-turn line of the long axis (class K at δ = 0.4), and the charge of part Q the closed loop of the relaxed unit of M5.42? | yes |

### P11. Blindspot pass, consumers, and what this go does not do

| Risk | Guard |
| --- | --- |
| a reader trusted before it showed the other answer | every control of a reader names an input on which it returns the other answer; CN5 to CN7 are comparisons of two rows |
| a number set by the spacing or the box | two spacings on T40-12, Z40-12 and the scaled rows; the box ladder; NR-30-B, NR-30-F, ND-4-B |
| a stop read as an end | only CONVERGED ends give a read (P2) |
| a start that cannot reach the state in question | leaning starts in part T; NR-30-L in part N |
| a word that cannot fire, or is decided before the run | CT1, CN3 and CN4 were probed on 2026-12-25 with the readers of the run, under the conditions stated in P8; CN2 was not probed, and if it is not met in three tries part N does not run; the logarithm, known before the run, is a check without a word; the words without the quadratic term were rewritten twice at plan time, first because they needed an end the row does not reach, then because the first reading of the probe had missed its break |
| a start that manufactures the event | the default start is OpenWave's own and is named so; the rows at rest are the baseline; the energy put in is printed beside every driven row |
| a moving core the grid does not resolve | the rows at the finer spacing, NR-30-F and ND-4-F; the resolution is printed at every read |
| the long-axis reader on a field with a melted region | a read on a surface with a gap at or under 0.2 gives no whole number |

**Consumers.** The author's statements of pages 204, 207 and 208, read against OpenWave's action. The crossing of this task (the K line's blend and its quiet under the stepper, CN2). No cell of [`MODELS.md`](../../../../../MODELS.md) moves from this go: a line that splits is not a beta decay, and the row of the weak force is not read here.

**Not in this go.** The crossing; the author's own solver or files; any action but the one of P1; the share of a ring's energy that leaves as light; a continuum limit; a claim on what the lines are as particles.

**Research body.** The plan-time probes of 2026-12-25 are stored: [`m5_65_probe_terms.py`](../scripts/m5_65_probe_terms.py), [`m5_65_probe_loop.py`](../scripts/m5_65_probe_loop.py), [`m5_65_probe_slope.py`](../scripts/m5_65_probe_slope.py), [`m5_65_probe_rings.py`](../scripts/m5_65_probe_rings.py), [`m5_65_probe_z_row.py`](../scripts/m5_65_probe_z_row.py), with their [output](../data/m5_65_plan_probes.txt). The findings go in `m5_65_findings.md`; scripts `m5_65_t_run.py`, `m5_65_n_run.py`, `m5_65_reads.py`; a summary JSON and plots under `data/` and `plots/`; the heavy fields local, with their regeneration commands.

## The author's answers to the plan's three questions (2026-12-25 UTC)

The author answered the plan post on 2026-12-25 at 19:05 UTC ([discussioncomment-20743900](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20743900); [thread record](m5_32_convo.md); evidence, not resolution), with version 6.0 of the chain paper ([citations](../../theory/_CITATIONS.md)): "Your readings are right, and one of our numbers was printed without its box."

| # | The Author's Answer | What It Settles |
| --- | --- | --- |
| 1 | "The number is for the quadratic term ½\|∂M\|² with the potential, without the curvature term, inside 30 core widths: 5.38, 5.39 and 5.40 δ² for δ = 0.4, 0.2 and 0.1, against (π/2) ln 30 = 5.34. In your units this is L₁ = ½, and for another box the logarithm changes." "So part T is a check of the instrument, as you write, and the rows without the quadratic term are the new part." | the 5.4 δ² is the logarithm of P4 with $`L_{1} = \tfrac12`$ between two radii in the ratio 30: $`\pi \cdot \tfrac12 \cdot \ln 30 = 5.3426`$, recomputed on OpenWave. The author gave the action and the box, so the default of P10 (no number set against 5.4) is replaced by a print (A1) |
| 2 | "The file is `split_line_start.c` (attached), with the command in its head. Three lines with −1, 0 and +1 whole turns lie in one plane, the outer ones of radius 8 at ±23, the middle one of radius 6.5 (in core sizes). They are pushed together with 0.7 c until one line without charge is left. At t = 32.64 the time derivative is reversed, and that state is the start." The field is "a traceless symmetric 3×3 tensor" with a potential of the second, third and fourth powers, "the term ½\|∂Q\|², no curvature term, 260×140×100 points of 0.4, open walls". "Three things to know before you run it: the two short axes are equal there, so your δ is 0. The energy is put in, and at rest the line does not split. The equation is even in time, so a start built this way has to split again. What M5 can answer is whether your curvature term and δ > 0 still allow it." | the default start is accepted beside the author's own: "Your default start is fine as a second, independent one." The row held for the author's start is not run in this go (A2) |
| 3 | "Yes, the charge axis is the long axis, for all three parts." | the reading of P1 stands for parts T and N and for part Q of [M5.78](m5_78_task_details.md) |

Of the plan-time probe of P4 the author wrote that an upright line without the quadratic term breaking at the grid "fits our page 207: without that term a line loses its tension by leaning", and corrected the page at the end of the post to 215 of version 6.0. In that probe the lean was zero throughout, as it must be from an upright start, so the probe does not show a line that leans; the leaning starts of the rows Z read that. The pages 207 and 208 of version 5.0 that this plan cites are pages 215 and 216 of version 6.0.

The same post names three runs "that would help most, if they fit into M5". The third is the question of part Q, unchanged. The second, "A charge at rest and a straight half-turn line with the same potential", is taken up by two rows and a print (A3). The first, the magnetic dipole of a steady clock about the charge axis, is not in this go: it needs a steady turning state and a reader of a magnetic field on this action, which this plan does not have. It is recorded as the tenth test of [M5.72](m5_72_task_details.md#a-tenth-test-the-authors-notice-of-2026-12-25-utc).

## Amendment 1 (2026-12-25 UTC), written after the author's answers and before any run

**Status of this amendment.** Written on 2026-12-25, before any row of the go. An independent AI agent tried to refute a first draft, a second read the rewritten text, and a third checked the numbers and the consistency of the last version; their findings are folded into the text below. No word, no control and no end rule of the plan above is changed. One row (NA) is struck. One sentence of P4 and the first default of P10 are replaced by the print of A1. Two rows, one control (CT6) and one further print (A3) are added, and the count and the cut order of P9 are extended (A4).

### A1. Part T: the print beside the author's number

With the author's answer the units of the 5.4 δ² are known. The sentence of P4 "It is not set against the author's 5.4, whose units, box and action differ" is replaced by a print. For every row of P2 with the quadratic term, and beside the prints of P4:

| Print | Definition |
| --- | --- |
| $`w_{2}`$, $`w_{2V}`$, $`w`$ | $`U_{2}`$, $`U_{2} + U_{V}`$ and $`U_{2} + U_{4} + U_{V}`$ per length (the read of P3), each divided by $`\pi L_{1} \delta^{2}`$ |
| the logarithm of the row | $`\ln (H / r_{c})`$, with $`r_{c}`$ the core radius of P3 |
| the author's numbers in the same form | 5.38, 5.39 and 5.40 divided by π/2: 3.425, 3.431 and 3.438 at δ = 0.4, 0.2 and 0.1, beside ln 30 = 3.401 |

The author's energy is the quadratic term with the potential, so $`w_{2V}`$ is the number of the same kind. On the stored row T40-12, $`w = 0.055144 / (\pi \cdot 0.03 \cdot 0.16) = 3.657`$ by the read of P3, beside $`\ln (12 / 1.0199) = 2.465`$; the plan-time probe split the same end over the whole box into 0.0384, 0.0066 and 0.0118 per length, which give $`w_{2} = 2.55`$ and $`w_{2V} = 3.33`$ on that other read.

The print carries no word. The growth with the box is the logarithm, which CT1 and CT5 check as before. The constant beside the logarithm is not compared: the post does not say what the width of a core is against the reader's $`r_{c}`$, nor the shape of the region "inside 30 core widths" against a square box of half-width H with held faces; the author's energy has no curvature term and OpenWave's has one; and the rows of this plan reach at most about 18 core radii, not 30. No extrapolation to 30 is made.

**Known before the run (not blind), added to P4.** The author's three numbers and their logarithm, above.

### A2. Part N: the row NA is not run in this go

The row NA of P6 was held for the author's start. It is struck from this go, for three reasons.

| # | Reason |
| --- | --- |
| 1 | The file was not available when this amendment was written: the post carries no file, and the deposit of version 6.0, read on 2026-12-25, lists one file, the paper |
| 2 | The start is a state of another field and another action: a traceless tensor with its own potential, a quadratic gradient term and no curvature term, with the two short axes equal ("so your δ is 0"). The rows of part N are at δ = 0.4 on the action of P1, and P11 lists "the author's own solver or files" and "any action but the one of P1" as not in this go |
| 3 | On the author's own equation the start has to split again, since it is the time reverse of a merger. On the action of P1 the outcome is open, and it is what the author asks. To read it, either the author's field and its time derivative are carried over to the lengths 1, δ, 0, for which the file and a rule for carrying it are needed, or a merger is run forward on the action of P1, three closed lines pushed together until one without a whole turn is left, for which this plan has no row and no control |

The driven rows ND-2, ND-4 and ND-8 read a part of the author's question, "whether your curvature term and δ > 0 still allow it": a SPLITS on one of them would show that the action of P1 at δ = 0.4 allows a split from OpenWave's own start, which the answer accepts as "a second, independent one"; a NO SPLIT leaves the author's question open, as P6 states. A row for the author's start needs the file and a dated amendment of its own. Two statements of the answer agree with the plan as written: the energy put in is printed beside every driven row (P11), and the rows at rest are the baseline against "at rest the line does not split".

### A3. Two rows of a line of the long axis at δ = 0.3, and a print for the second run of the author's list of 2026-12-25

**The ask and the paper.** "A charge at rest and a straight half-turn line with the same potential. Classically they are tied, for a quadratic potential Mc² = 2.76 √(α b ħc), with b the line's energy per length." Version 6.0 (the author's statements, not checked), p. 183: "Half a turn of the charge axis has one energy per length, but this paper reads three from it (Table 14; constraint)"; if the electron is a hedgehog of this axis at rest, "the axis melts in its core", with a potential proportional to $`(1 - g)^{p}`$, g the order of the axis. Page 184: the potential that gives a line its tension σ "also melts the core of a hedgehog", and the two are tied as $`M c^{2} = c_{p} \sqrt{\alpha \sigma}`$, with $`c_{p} = 2.76`$ for p = 2; "So if the strand between quarks is a line of the charge axis", one unit of charge at rest weighs 75 to 106 MeV over p from 3/2 to 6, 103 for the simplest potential, a value the paper itself lists as a constraint ("Nature has nothing like it").

**Which line.** The line of pages 183 and 184 is a half turn of the charge axis itself. On OpenWave that is a half-turn line of the long axis, class J or K (P1), and not the class I line of part T, which is a line about the charge axis (p. 216). The post says only "a straight half-turn line"; the pages it rests on settle that much. K is OpenWave's choice between the two: it turns the smaller gap (1 − δ against 1), its relaxed energy per length is the lower at δ = 0.5, 0.4 and 0.32 (0.281 against 0.451 at 0.32, where the untilted J end is LOOSE), and P1 took it at δ = 0.4.

**Why rows are added.** The potential of P1 depends on δ through $`c_{k} = 1 + \delta^{k}`$. The charges of part Q are at δ = 0.3 and 0.05, and the record's relaxed K lines are at δ = 0.5, 0.4 and 0.32 ([M5.63](m5_63_task_details.md)), so neither the plan nor the record holds a charge and a line of the long axis on one potential. Two rows are added at δ = 0.3, the δ of the ladders QB and QZ.

| Row | Class | δ | $`L_{1}`$ | Half-Width H | Spacing (Nodes Per Side) | Start |
| --- | --- | --- | --- | --- | --- | --- |
| K30-12 | K | 0.3 | 0.03 | 12 | 0.3 (81) and 0.25 (97) | the analytic K line, upright |

They run as the rows R-K40 of M5.63 ran at δ = 0.4, through the new driver: the analytic line of class K along x with core blend 0.6, the continuation `run_cont` with the gate $`10^{-5}`$ and the restart tolerance of M5.63 unscaled (the gap of a K line is 1 − δ, not δ), all six faces held at the seed, the cap of 10 000 iterations. The driver's window table for reader (k) of M5.63 gets an entry for δ = 0.3, 2.0 to 9.0, the entry of δ = 0.32; that reader is used here only for the flag RESTART MOVED of M5.63 (S40.3), and a row with that flag gives no read. Only a CONVERGED end gives a read. The reads are those of P3: the energy per length by term over the middle half, $`r_{c}`$, the class (K around, 1 beside), the lean, and RES, printed with the row. RES does not gate the print: where $`r_{c} \lt h`$, b and M²/b at that spacing carry the label UNRESOLVED beside the number. No row without the quadratic term is added for this class: the drafter of part Q expects the ladder QZ to end without converged states (Q3 of M5.78), so such a line would have no partner.

| Control | Input | Met When | An Input On Which It Returns The Other Answer |
| --- | --- | --- | --- |
| CT6, the K line through the new driver | the stored row R-K40-030 of M5.63, run again by the new driver | the rerun ends CONVERGED with U within $`10^{-9}`$, relative, of the U of the stored end, 4.902100701941859 (4.902101 in the table of M5.63) | $`L_{1}`$ set to 0.3: it differs |

CT6 has three tries, as the controls of P5. If it is not met, the rows K30-12 are printed as found, and b and M²/b are not printed; M is printed from part Q in any case.

**Known before the run (not blind).** M5.63 holds CONVERGED K lines on half-width 12 at $`L_{1} = 0.03`$: at δ = 0.32, 0.281373 and 0.281702 per length at spacings 0.3 and 0.25, with $`r_{c} = 0.3383`$, 1.13 spacings at 0.3; at δ = 0.4 and spacing 0.3, 0.196958 per length with $`r_{c} = 0.4926`$. Those rows ended within 426 to 624 iterations. At δ = 0.3 the closed form of the seed's core radius is 0.295, under one spacing of 0.3, where the reader reads about 10 percent low on the analytic line. **The drafter's expectation, not scored:** both rows CONVERGED, near 0.30 per length; RES may read not met at spacing 0.3.

**The print, without a word.** In OpenWave's units, on the potential of δ = 0.3:

| Print | From |
| --- | --- |
| M, the energy of the charge at rest | $`U_{2} + U_{4} + U_{V}`$ of the whole box, the three terms printed beside it, for every end of QB at spacing 0.375 (half-boxes 6, 9, 12, 18) that is SMOOTH and CONVERGED; the same for each of the two starts of a row of QZ at spacing 0.375 that gives a radius by the rule of Q1 of M5.78 |
| b, the energy per length of the line | the sum of the three terms per length by the read of P3, each term printed beside it, for K30-12 at each spacing that ends CONVERGED |
| M²/b | QB at half-box 12 with K30-12 at spacing 0.3, and with K30-12 at spacing 0.25: two numbers, each with the two spacings and the two boxes stated beside it. A number is formed only where M of that QB end and b of that spacing are both printed. No ratio is formed for QZ |

In the ratio M²/b the charge enters at spacing 0.375 and the line at 0.3 and 0.25, each on one box, of half-width 12. The two values of b measure the spacing of the line. For the charge, M at half-box 9 is printed at spacings 0.375 and 0.25 where both ends are SMOOTH and CONVERGED (the finer row is the control CQ5 of part Q); the finer one enters no ratio.

**Why it is not set against 2.76.** Four things are stated with the print, so that it is not read as a test of the relation. With the quadratic term both numbers follow the box: outside its loop the charge is the hedgehog of the long axis, whose quadratic energy grows in proportion to the box (Q3 of M5.78), and the line's grows with the logarithm (the K line of CT1), so M and b are numbers of a stated box and not of the state alone. Without the quadratic term the record holds one converged charge at δ = 0.3 (half-box 6) and no line at that δ; the only line without that term is the probe of P4, of class I at δ = 0.4, which left its plateau by a break. The relation is stated for the chain's action, for a hedgehog whose core the potential melts and a potential proportional to $`(1 - g)^{p}`$, while the charge at rest on OpenWave's action is a closed loop with the hedgehog outside it and the potential of P1 is the sum of the squared deviations of the three traces from $`c_{k}`$. And α in OpenWave's units is not read in this go. The print gives the author the two numbers on one potential, in one system of units, with their boxes.

### A4. The budget and the cut order

The two added rows and the rerun of CT6 are three runs, of 81, 97 and 81 nodes per side: at their cap about $`1.4 \times 10^{10}`$ node-evaluations for the two rows, 7 percent of part T, which then holds 24 new runs in place of 22; the stored K rows ended far below the cap. The fit into one go is measured on the first rows, as P9 states. In the cut order of P9 the two rows stand third, after the two ladders at half-box 27 and before ND-8: cut, CT6 goes with them, their own prints are withheld, and b and M²/b are not printed; M is printed from part Q in any case, and no word depends on them.

### A5. What stands

Every section of the plan above stands as written, with its words, its controls and its end rules, apart from the one sentence of P4 and the first default of P10 (A1), the row NA (A2), and the count and the cut order of P9 (A4). Of the three defaults of P10: the third is the author's answer; the second is accepted by the author as a second start beside their own; the first is replaced by the print of A1. The lists of P11 stand, with one consumer added: the author's relation of pages 183 and 184 of version 6.0, for the print of A3. No cell of [`MODELS.md`](../../../../../MODELS.md) moves from this go.

## Amendment 2 (2026-12-25 UTC), written after the code was read and before any control or run: in part N, the other input of CN3, the surface around two lines, a split over consecutive reads

**What prompted it.** The scripts of the three parts were written by AI agents, and each script was read against this plan by a second AI agent in a fresh context, before anything of the go ran. In part N three clauses of P7 and P8 could not be carried out as written, or left open a choice that decides whether a word can be given. A first draft of this amendment was read by a third AI agent, which tried to refute it, and a fourth checked its quotations and numbers; their findings are folded into the text. The plan and Amendment 1 are not edited: each item names the clause, what it read and what it reads. No control had run at its own input, and no pilot and no row had run. No row, bar, grid, cap or start changes; one control, CN3b, is added. Parts T and Q are not changed; B4 lists the readings the scripts took where the plan left a sentence open.

### B1. The other input of CN3

P8 gives, as the input on which CN3 returns the other answer, "two point sources of the same sign (`pair_field` of M5.46): 2 around both". The number is wrong. Far from two sources of one sign the unit field is that of one source, and between the two it has a zero of index −1, so a surface around both reads 1. The record of [M5.46](m5_46_task_details.md) states it for its control K4: "two sources of the same sign: 1 around both (a zero of index −1 sits between them)".

| Clause | It Read | It Reads |
| --- | --- | --- |
| CN3, the input on which it returns the other answer | "2 around both" | 1 around both, as the record of M5.46 gives it |

The column "Met When" of CN3 is unchanged.

### B2. The surface around the two lines that read 1

P7 reads the sense of two lines by "the same read on a box around both: 0 for opposite senses", and the word SPLITS asks "0 on a surface around the two that read 1". The read of one line takes "the smallest box that stays 1.5 away from every plaquette of the line and of every other line". Carried over to two lines, the sentence does not say whether the box may hold a third line. If it may not, the word cannot be given whenever the line without a whole turn lies between the two others, or inside the smallest box that holds them. That is the geometry from which the author's run builds its start: "Three lines with −1, 0 and +1 whole turns lie in one plane, the outer ones of radius 8 at ±23, the middle one of radius 6.5".

| Clause | It Read | It Reads |
| --- | --- | --- |
| P7, the sense of two lines | "the same read on a box around both" | the smallest box that holds both lines and whose surface stays 1.5 away from every plaquette of every line, enlarged by the rule of P7 until it is liftable. The box may hold other lines, and the read states which |
| P7, SPLITS | "0 on a surface around the two that read 1" | 0 on that box. Where the box also holds the third line, the read stands only when the box holds no set of fewer than 8 pierced plaquettes; the count of such sets in the box is printed |

The reason the read stands: on a liftable surface the whole number is the sum of the whole numbers of what the surface holds, taken with one orientation of the long axis between them, and in the rule of SPLITS each of the three lines has a liftable surface of its own, on which the third reads 0. The sum also counts what the line reader does not list: a set of fewer than 8 pierced plaquettes, which the proviso excludes where the box holds the third line and which is otherwise counted and printed, and a point defect of the long axis, which the readers of P7 do not read, in this box as in every box of P7.

CN3 gains a second manufactured field, CN3b, on the grid of CN3. The fields of CN3 and CN3b are built in one way: the angle of the rings with a whole turn is that of `ring_field` of M5.46, a ring of the opposite sense entering with the opposite sign; the angle of the ring without one is a quarter of the solid angle of P6, added to it in the meridian plane of the common axis; the three lengths are those of P6 at the distance to the nearest circle. The word SPLITS needs CN3b besides the controls that P8 names for it; the word NO SPLIT does not need CN3b.

| Control | Input | Met When | An Input On Which It Returns The Other Answer |
| --- | --- | --- | --- |
| CN3b, a third line inside the box | the field of CN3 with the ring without a whole turn, of radius 2, centered 4.5 from the axis of the two others along x, at the height midway between them, so that the box of this section around the two holds it | three lines; 1, 1 and 0 on the surfaces around each; 0 on the box around the two that read 1, which holds the third | one ring with a whole turn, of radius 3, on that axis at the middle height (the ring opened from a hedgehog, by the formula of `ring_field` of M5.46), and the ring without one, of radius 2, centered 9 from the axis along x: 1 on the box around both. That input has no third line: it shows that a box that holds a line without a whole turn can return a number other than 0 |

Both inputs of CN3b were probed when this amendment was written, with the two readers of the run: 1, 1 and 0 around the three lines and 0 on the box that holds all three; 1 on the box around both lines of the other input ([`m5_65_probe_rings_b.py`](../scripts/m5_65_probe_rings_b.py); [output](../data/m5_65_plan_probes.txt)). The probe is not the control: its spacing is 0.5, its fields have no core, its boxes were placed by hand and not by the rule of the smallest box, the formula of `ring_field` is written out in it, and it turns the ring without a whole turn about one fixed direction where the control adds its angle in the meridian plane. The agent that read this amendment recomputed both inputs with the control's construction, without a core, at spacings 0.5 and 0.3 and with the rule of the smallest box, and read the same numbers (not stored).

### B3. A split over consecutive reads

P7 asks the conditions of SPLITS "at reads spanning at least one unit of time". It does not say whether every read in the span has to meet them.

| Clause | It Read | It Reads |
| --- | --- | --- |
| P7, SPLITS | "at reads spanning at least one unit of time" | at an unbroken run of consecutive reads, one every 0.25, the first and the last at least one unit of time apart, each of which meets the three conditions |

This is the stricter of the two readings. A row in which the conditions are met at some reads but in no unbroken run of that length is reported as found, with no word; the longest unbroken run and the times of every read that met the conditions are printed beside it.

### B4. What stands, and what the scripts settle with no clause changed

Every section of the plan and of Amendment 1 stands as written, apart from the three clauses above and the control CN3b added to P8. The scripts took the readings below where a sentence left a choice open; none changes a bar, a grid, a cap, a start or the rule of a word, and each is recorded before any row ran. The readings of part Q are on the page of [M5.78](m5_78_task_details.md#readings-recorded-before-the-run-2026-12-25-utc).

| Part | Sentence | Reading |
| --- | --- | --- |
| T | P4, "the energy per length" in the words without the quadratic term | the read of P3, over the middle half, for the plateau and for the cap; the numbers of the whole box are printed beside every word. The fall of 10 percent of the plan-time probe was read on the whole box, so the sentence of P4 that the upright start "already met the second word" holds for the whole box only, and its outcome on this read is not known |
| T | P4, "the smallest gate among its first 1000 iterations, logged every 100" | the logged records at iterations 100 to 1000 only |
| T | P2, "CONVERGED by the rule of M5.63" | the flag RESTART MOVED of M5.63 withholds the read of a row of class I, as A3 states it for the rows K30-12 |
| T | P2, "The rows Z are read at their cap" | a row that ends before its cap is read at its last state |
| T | P2, the core blend | multiplied by 0.4/δ in the scaled rows only; 0.6 in the rows of the fixed box |
| T | P2, "adds the reader's window for δ = 0.2 and 0.1" | the entry of δ = 0.4, 2.5 to 9.0, multiplied by 0.4/δ. The window sets the flag of a piece only and enters no read and no word |
| T | P4, "at both spacings a leaning start" | at least one leaning start at each spacing, not necessarily at the same angle: the literal reading and the wider of two, since asking one angle at both spacings would give the word less easily. The starts that met it are named beside the word |
| T | P5, "a control not met gives no word from what it guards" | the words on T40-12 need CT1, CT2 and CT3; the words on Z40-12 need CT2 and CT3; CT4 guards the rows at δ = 0.2 and 0.1; CT6 the rows K30-12 |
| T, N | the last column of P5, P8 and A3 | where that column names an input, a control is met only when the input returned the other answer |
| T | CT2 and CT6, "$`L_{1}`$ set to 0.3" | a second descent in each control, about $`1.1 \times 10^{10}`$ node-evaluations at the cap that P9 and A4 did not count; part T is then about $`2.2 \times 10^{11}`$ at its caps |
| N | CN5 to CN7, "the same word" as the row | a row without a word gives its comparison as not met. The words at rest are stated for NR-30 and NR-45 together; for a comparison the same rules are read on the single row and on its repeat. A row that ends without a word then withholds the words that stand on its repeats: those of ND-2 and ND-8 if it is ND-4, the words at rest if it is NR-30. The rows are printed as found |
| N | CN2 names no box, step or place of its read | half-width 12, spacing 0.3, the time step of the pilot, so CN2 runs after the pilot; T per length over the line's energy per length at t = 0, on the whole box and on its middle half: both under 2 percent on the seed, both above on the other input |
| N | CN3 gives the radii of its three rings, 3, 3 and 2, and no grid or places | half-width 15, spacing 0.3, the two rings of radius 3 at heights ±5 on one axis, the ring of radius 2 centered 9 from that axis along x at the middle height; built as B2 states |
| N | P6, "the azimuthal mean of its end" | in the plane x = 0 over 72 directions, to a distance of 12; beyond it the departure from the vacuum, at most $`3.3 \times 10^{-4}`$ there, falls with the square of the distance |
| N | P6, "reads every 0.25", at a time step that does not divide it | read on the cubic interpolant of the field and its rate between two steps, as in part E of [M5.62](m5_62_task_details.md) |
| N | P7, STAYS, and the condition on the energy | STAYS is read on either row, as P7 states; the condition on the energy is asked of both |
| N | P7, $`r_{c}`$ of the printed resolution | 0.4926, the stored line at rest at spacing 0.3, used for the rows of both spacings (the stored line at spacing 0.25 reads 0.4912) |

## Amendment 3 (2026-12-26 UTC), written after the pilot of part N and before any row of part N: the time step of the rows at rest, a pilot for each strength of the drive

**What prompted it.** The pilot of P6 ran both of its legs to t = 3 at the three steps. The energy of the leg at rest stayed under the bar at every step; the energy of the driven leg stayed under it at none. By the rule of P6, "if none does, no row of part N runs", and none ran.

| Leg | E(0) | Kinetic Part Of E(0) | Largest Change Of E Over E(0) At Step 0.02 | At 0.01 | At 0.005 | The Bar |
| --- | --- | --- | --- | --- | --- | --- |
| NR-30, at rest (radius 3, half-width 12) | 2.7544 | 0 | $`2.6 \times 10^{-6}`$ | $`8.1 \times 10^{-8}`$ | $`2.4 \times 10^{-9}`$ | $`2 \times 10^{-4}`$ |
| ND-8, the default start at $`\omega_{0} = 8`$ (radius 4.5, half-width 15) | 585.37 | 580.83 | 0.24 | 0.028 | 0.0094 | $`2 \times 10^{-4}`$ |

Between two steps the change of the leg at rest fell by factors of 32.5 and 34.4; that of the driven leg fell by 8.4 and 3.0, and at the smallest step it stood 47 times above the bar. The driven leg does not yet fall at the scheme's rate at these steps; the numbers do not say why. The start at $`\omega_{0} = 8`$ carries in its motion about 130 times the energy of its own line at rest, 4.55.

The rule of P6 tied every row to the strongest of the three drives, so the rows at rest fell with it. **This amendment is written with the numbers above known. It is not blind to them. It lifts, for the rows named below, a stop rule that had fired: without it part N ends with no rows. Any word that part N gives is stated as given under an amendment written after the pilot.** It changes which rows run and at which step, and adds two legs; the cut of ND-8 in the cut order of P9 is void, since that row does not run. It changes no bar, no step of the list, no length of a leg, no read, no word and no control.

| Clause | It Read | It Reads |
| --- | --- | --- |
| P6, the time step | "NR-30 and ND-8 run to t = 3 at steps 0.02, 0.01 and 0.005 in turn, and the largest step at which the energy of both moves by less than $`2 \times 10^{-4}`$ of E(0) is the step of every row; if none does, no row of part N runs" | each family of rows takes the largest of the three steps at which the energy of its own leg moved by less than $`2 \times 10^{-4}`$ of E(0) up to t = 3, and does not run if its leg passed at none. The rows at rest (NR-30, NR-30-B, NR-30-F, NR-30-L and NR-45) and the control CN2 take the leg NR-30: step 0.02; NR-30-D takes half of it. Each strength of the drive has a leg of its own: ND-8 has run and does not pass, so the row ND-8 does not run; ND-2 and ND-4 each run a leg to t = 3 at the three steps, in the box and at the spacing of the rows ND-2 and ND-4 (half-width 15, spacing 0.3). ND-4-B and ND-4-F take the step of ND-4, and ND-4-D half of it. ND-2 takes the smaller of its own step and that of ND-4 where ND-4 has one, so that the repeat at half the step still tests the step of ND-2 |

As in P6, a leg is run on one grid and the other rows of its family take its step: the leg at rest tested radius 3 in the box of half-width 12 at spacing 0.3, and NR-45, NR-30-B, NR-30-F and NR-30-L take its step without a leg of their own, as the finer spacing and the larger boxes did in P6. NR-45 loses the test at its own radius and box that the leg of ND-8 gave under P6. Their guard is the condition of P7, a word only when the energy of the row stays within $`10^{-3}`$ of E(0).

**What follows from it, stated before those legs and rows run.**

| Case | What It Gives |
| --- | --- |
| CN2 is met | the rows at rest run at step 0.02, the row NR-30-D at 0.01; their words and the controls they need are those of P7 and P8, unchanged |
| CN2 is not met in three tries | no row of part N runs (P11, unchanged) |
| the leg of ND-4 passes at no step | ND-4 and its three repeats do not run. ND-2, if its own leg passes, runs and is printed without a word, since its word stands on the repeats of ND-4 (P8) |
| the leg of ND-2 passes at no step | ND-2 does not run |
| a driven row that runs | its word needs what P7, P8 and Amendment 2 ask, unchanged: its energy within $`10^{-3}`$ of E(0) over the whole row, a longer time than the leg; CN1 to CN4, and CN3b for SPLITS; for ND-4 its three repeats, for ND-2 the repeats of ND-4. CN5 asks that the change of the energy be at least 8 times smaller at half the step; between the two smaller steps the leg of ND-8 fell by 3.0, so a leg of ND-4 that passes does not secure a word |
| no driven row gives a word | the question whether the line splits from OpenWave's start is not read in this go. The findings state the numbers above, those of the two new legs, and every driven row that ran, printed as found |

**What was known when it was written (not blind).** The numbers of the table. The controls CN1, CN3, CN3b and CN4 had run and were met at their first try; CN2 had not run. Of the rows at rest nothing beyond the table: the record of the pilot holds the energies of its legs over time and no read of a line, and those series were not opened beyond the numbers above. Of ND-2 and ND-4 nothing: their starts carry one sixteenth and one quarter of the kinetic energy of ND-8's, and no leg of theirs had run. **The drafter's expectation, not scored:** the legs of ND-2 and ND-4 are not expected to pass, since the change of the driven leg fell more slowly than that of the leg at rest and stayed 47 times above the bar at the smallest step.

**The script.** The script of part N held one step for every row and stopped all of them after the pilot. It is changed for the rule above and frozen again; the items that ran under its first identity (the four controls and the pilot) are kept and are named as such in the summary.

**The budget.** The rows at rest and CN2 at step 0.02, and the two new legs at the three steps, are about $`2.4 \times 10^{10}`$ node-evaluations. If the legs of ND-2 and ND-4 pass, their rows add up to $`9.2 \times 10^{10}`$ at the smallest step. Both cases are inside the count of P9 for part N, which was made at the smallest step for every row.

## TASK REVIEW (2026-12-26 UTC), parts T and N

**Task Duration:** 11:44 (from the go to the review; one go with part Q of [M5.78](m5_78_task_details.md); the script of part N was frozen a second time after Amendment 3)
**Usage Cap Triggered:** NO

**Results.** Every item of both parts ended, no row was cut for the budget, and no code fault occurred. Five rows of part N did not run, by the rule of the pilot as amended (ND-4 with its three repeats, and ND-8). Every control that names an input, CT1 to CT6, CN1 to CN4 and CN3b, was met at its first try with that input returning the other answer; the comparisons of rows CN5 to CN7 were not met ([findings](m5_65_findings.md)).

| Read | Status |
| --- | --- |
| Part T, with the quadratic term, on T40-12: UPRIGHT IS LOWEST | ✅ measured: the leaning start ended $`5.7 \times 10^{-12}`$, relative, from the upright end with a lean of $`2.4 \times 10^{-7}`$; all eleven ends with the quadratic term CONVERGED |
| Part T, without it, on the upright start of Z40-12: LEAVES BY A BREAK OF THE GRID | ✅ measured: 60.36 and 48.02 percent under the plateau at spacings 0.3 and 0.25, with a break. In the words of P4, "a state the grid sets, and nothing is said by it about the continuum" |
| The leaning starts of Z40-12: no word | ✅ by the rule: 81.91 to 83.20 percent under the plateau with a lean of 0.291 to 0.297, each with a break, where LEAVES BY LEANING asks for none |
| The checks of the instrument: the logarithm on the ladder (0.9932 and 0.9971) and between boxes (0.9938 and 0.9787) | ✅ measured |
| The prints of A1 and A3: $`w_{2V}`$ 3.317, 3.441 and 3.533 at δ = 0.4, 0.2 and 0.1 beside the author's 3.425, 3.431 and 3.438; b = 0.305521 and 0.305886; M²/b = 1688.1 and 1686.1 | ✅ measured, without a word and not compared, as A1 and A3 state |
| Part N, the rows at rest: no word | ✅ by the rules of P7 and P8: the energy changed by 0.00343 on NR-30 and 0.00383 on NR-45 against a bound of $`10^{-3}`$. The reads print no line from t = 3.25 on in the five rows of radius 3 and from t = 5.5 on in the row of radius 4.5, at 1.08 and 1.22 of the radius |
| Part N, the driven rows: no word | ✅ by the rules of Amendment 3 and P8: ND-4 and ND-8 did not run, their legs passing at no step; ND-2 ran and was printed as found, one line that was gone from t = 7.75 on, with sets of 8 to 12 plaquettes at five reads |

![The energy per length against the iteration for the rows without the quadratic term, with the plateau of the upright rows](../plots/m5_65_t_descent.png)

![The radius of the line against time for the rows at rest and for ND-2](../plots/m5_65_n_radius.png)

**Issues / blockers.**

| Issue | Family |
| --- | --- |
| The pilot of P6 tied the rows at rest to the strongest drive, and its legs ended at t = 3, before the line closed at t = 3.25. Amendment 3 untied the families after the pilot was seen; the energy of the rows at rest then left its bound at t of 7 to 11, at the step the leg had passed, and the rule gave no word | wrong diagnostic for the regime |
| The other answer of CN3 was derived in the plan and was wrong (1, not 2) | unfalsifiable check (closed by Amendment 2 before any run of part N; its second occurrence, after the first part of M5.78) |
| The box of P7 around two lines could not be drawn when the third line lay inside it, so one word could not have been given in the geometry of the author's own run | unfalsifiable check (closed by Amendment 2, with the control CN3b) |
| The other lines of ND-2 are sets of 8 to 12 plaquettes with radii at or under one spacing; the limit of 8 plaquettes of P7 counts them as lines | artifact read as result (guarded: no word follows either way, and the findings print the count at other limits, marked as made after the run) |
| On Z40-12 the leaning starts lay 21 to 22 percent under the plateau with a lean at iteration 100, before the first logged break at 200; the rule reads the cap, where each held a break | wrong diagnostic for the regime (printed in the findings, marked as made after the run, with no word) |
| The core radius of K30-12 at spacing 0.3 passes RES by 2 percent and depends on how the gap is interpolated (0.2785 to 0.3093 over eight variants) | resolution mistaken for accuracy (guarded: the margin and the variants are printed beside RES) |
| A tracked file of plan-time probes carried a field of machine timing | none: removed with this record |

**Checks of the record.** Before anything ran, each script was read against the plan by an AI agent that had not written it; Amendments 2 and 3 were each read twice by agents asked to refute them, and the changed script of part N was read again. After the run, two AI agents recomputed parts T and N from the stored fields with code of their own and refuted no number and no word; a further agent read the findings as a record and found one sentence that would have misled on ND-2, corrected; a numbers check compared about 2,300 cells of the findings with the tracked summaries and found none that differs. What the recomputations could not check is listed on the [findings page](m5_65_findings.md#what-was-checked-and-by-whom).

**Deviations from plan.** (1) Amendment 1, written after the author's answers and before any run. (2) Amendment 2, written after the code was read and before any control or run of part N. (3) Amendment 3, written after the pilot of part N with its numbers known: it is not blind, and every outcome of part N is stated as given under it. (4) The readings of B4 of Amendment 2. (5) Tables made after the run, each marked as such and carrying no word.

**Action needed.** The results go to the author in one post. By the rule as it stands, what would give the rows at rest a word is the same rows at a time step of 0.01, at which the row at half the step kept its energy within $`1.1 \times 10^{-4}`$; that run was not made. The crossing, the last part of this task, has no plan.

**Scope**: 24 relaxed states of a straight line on OpenWave's action in boxes of half-width 9 to 48, and seven evolutions of a closed line without a whole turn to t = 12 or 15; it licenses the two words of part T for the starts that were run and the printed numbers, and it licenses no weight per length without a box, no statement on the continuum without the quadratic term, no word of part N, no statement on the author's chain action, and no move of a cell of [`MODELS.md`](../../../../../MODELS.md).

**Findings.** On OpenWave's action a straight half-turn line about the long axis was lowest upright with the quadratic gradient term, and without that term it left its plateau by a break of the grid, a state the grid sets. A closed line without a whole turn at rest was gone at 1.08 and 1.22 of its radius in every row, as a print without a word; the driven rows gave no word.

**Research docs created / updated.** [`m5_65_findings.md`](m5_65_findings.md); [`m5_65_t_summary.json`](../data/m5_65_t_summary.json), [`m5_65_n_summary.json`](../data/m5_65_n_summary.json), [`m5_65_plan_probes.txt`](../data/m5_65_plan_probes.txt); the scripts [`m5_65_t_run.py`](../scripts/m5_65_t_run.py), [`m5_65_n_run.py`](../scripts/m5_65_n_run.py), [`m5_65_pool.py`](../scripts/m5_65_pool.py), [`m5_65_t_report.py`](../scripts/m5_65_t_report.py), [`m5_65_n_report.py`](../scripts/m5_65_n_report.py), [`m5_65_probe_rings_b.py`](../scripts/m5_65_probe_rings_b.py); the figures [`m5_65_t_descent.png`](../plots/m5_65_t_descent.png), [`m5_65_t_logarithm.png`](../plots/m5_65_t_logarithm.png), [`m5_65_t_fields_z.png`](../plots/m5_65_t_fields_z.png), [`m5_65_t_fields_quadratic.png`](../plots/m5_65_t_fields_quadratic.png), [`m5_65_n_radius.png`](../plots/m5_65_n_radius.png), [`m5_65_n_energy.png`](../plots/m5_65_n_energy.png), [`m5_65_n_terms.png`](../plots/m5_65_n_terms.png), [`m5_65_n_sections_nr30.png`](../plots/m5_65_n_sections_nr30.png), [`m5_65_n_sections_nd2.png`](../plots/m5_65_n_sections_nd2.png); the [roadmap](../m5_roadmap.md); the [registry of recipes](../m5_theory_canonical.md) § 6; the [thread record](m5_32_convo.md).

## The author's reading of the results (2026-12-26 UTC)

On the results post the author answered the same day ([discussioncomment-20768768](https://github.com/vantasnerdan/substrate-framework/discussions/186#discussioncomment-20768768); [thread record](m5_32_convo.md); evidence, not resolution). A note after the close; it changes no word of this page. From its first paragraph: "I accept the words, the rows without a word, and your ruling on the sector of QC and QD. I ask for no new run." From its last: "With this M5.65 and part Q of M5.78 can be closed from my side." The crossing, the last part of this task, is not touched by the answer and stays in the roadmap's NEXT table without a plan.

| # | The Author's Answer | Checked At The Desk |
| --- | --- | --- |
| 1 | Four straight lines of part T, all with the quadratic term, solved again with a program of the author's own: "your action, the three lengths as functions of the radius only, no box grid", the square box counted as a circle of radius 1.116 H. Four rows are printed beside OpenWave's, with the three terms and the core radius by OpenWave's reader. "The gradient terms agree to 0.05 %, the potential to 1 %, and that rest gets smaller with your finer spacing at every δ." | The column printed as OpenWave's is the finer row of each pair in the [findings](m5_65_findings.md), T.4 and T.6 (`T40-12-h025-up`, `T20-24-h050-up`, `T10-48-h100-up`, `K30-12-h025-up`): all sixteen values agree with the page. From the two printed columns: U2 within 0.02 percent, U4 within 0.04 percent where the printed digits allow (equal as printed at δ = 0.2 and 0.1), UV at 0.40, 0.82, 1.05 and 0.82 percent, the core radius within 0.5 percent. Against the coarser row of each pair UV stands 0.58, 1.16, 1.47 and 1.18 percent from the author's, so the difference falls with the spacing on all four. The circle: the integral of $`1/r^{2}`$ over a square of half-width H outside a small core equals that over a circle of radius $`2\,e^{-2G/\pi}\,H = 1.1163\,H`$, with G Catalan's constant; recomputed by quadrature. The author's program was not shared, and its column was not recomputed |
| 2 | The constant beside the logarithm. The author's unit of length is 1/m, "with m the mass of a small change of the lengths"; read with OpenWave's reader the core of the author's line is 1.38, 1.35 and 1.35 of these units wide. Both actions then follow $`w_{2V} = \ln(R / r_{c}) + C`$, with C of 0.345, 0.335 and 0.333 on the author's action and 0.745, 0.404 and 0.338 on OpenWave's, at δ = 0.4, 0.2 and 0.1. "For small δ it is one law. At δ = 0.4 your action has a different core." | With R = 1.1163 H, the column $`w_{2V}`$ and the core radius of the same three rows of T.4 give C of 0.742, 0.404 and 0.336; the author's own column of item 1 gives 0.745, 0.4035 and 0.338. The constants of the author's action and the three core widths were not recomputed. The answer does not define R; R = 1.1163 H is a reading made at the desk, and it returns the author's three constants from the author's column. On the first of Amendment 1's three reasons the answer gives the width of the author's core by OpenWave's reader and the circle that counts for OpenWave's square box, and not the shape of the author's own region; the other two reasons stand, and the print of P4 and A1 keeps its text and carries no word. The reading of the two quoted sentences is the author's |
| 3 | Two sentences of the chain paper "stay open on your action". The one that belongs to this task: a line without the quadratic term loses its tension by leaning (page 215 of version 6.0, 216 of version 7.0). "The next version will say that M5.65 and M5.78 give no word for or against them" | Agrees with T.1 and T.9 of the findings: without the quadratic term the upright start left by a break of the grid, "a state the grid sets", the leaning starts gave no word, and whether a leaning line loses its energy per length without a break stays open. Version 7.0 was not read on OpenWave. The second sentence is recorded on [M5.78](m5_78_task_details.md) |
| 4 | Part N, a correction of the author's own. "Gone after 2R/c" was "read too coarsely": the logs of that run say 1.5 R/c, for a radius of 11 core sizes, with friction and with a trial core that was still settling; closed lines let go without friction, of 8.5 core sizes, are gone after 0.9 to 1.2 R/c. "Your 1.08 and 1.22 fit that, and the next version is corrected." | The 1.08 and 1.22 are the print of the rows at rest of part N. The author's times are on the author's action and from the author's own runs, and were not recomputed; the print stays a print without a word. The 2 R/c that the findings print beside the rows is the paper's sentence as versions 5.0 and 6.0 have it |
| 5 | "You are right not to set 1688 against 2.76. My relation holds for an action without the quadratic term, and for an upright line." | Agrees with T.6 of the findings: the two numbers are printed and not compared |
| 6 | The start of the author's own closed line: `split_line_start.c` is attached to the answer, with the command in its head. "It is a state of another field, as you write, so I do not ask you to carry it over." | The file was not downloaded, and no code of the author's was run. No row for the author's start is planned |
