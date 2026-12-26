"""M5.65, part T: the tracked summary, the plots and the tables of the findings page, from the finished run.

It reads the summary and the item files that m5_65_t_run.py wrote (--reads, --one) and the stored end fields, changes no
number and gives no word. What it adds to them, each from the same records and marked `derived` in the summary:

    along the descent     for every row without the quadratic term: the first logged iteration at which the energy per
                          length (the read of P3) lay more than 1 and more than 5 percent under the plateau of the upright
                          row of its delta, box and spacing, on the middle half and on the whole box; the first logged
                          iteration with a break (delta/2 or more); the change over the last 1000 iterations
    the state at 1500     the upright row at spacing 0.3 at the iteration where the plan-time probe stopped
    the evaluations       of every descent, times its nodes
    the plane x = 0       of every end field: the least gap on the axis and at its smallest, the nodes with a break
    the charge at rest    the gates of the ends of the ladder QB, copied from the tracked summary of M5.78, part Q
    the hashes            sha256 of every stored end field

The plots: the least gap of a node is the smaller of the two differences of neighboring lengths of M; the largest change of
a node is the largest change of an entry of M to one of its six neighbors.

    python3 -I -B m5_65_t_report.py --run-dir DIR [--summary OUT.json] [--plots DIR] [--tables OUT.md] [--fill TEMPLATE.md PAGE.md]
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import re  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
DROP = ("path", "power_guard", "circles", "reads", "history")
COLUMNS = ("it", "kind", "U2", "U4", "UV", "total", "total_box", "gate", "lean", "jump")
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"


# ----------------------------------------------------------------------------- the tracked summary

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def clean(o, drop=DROP):
    if isinstance(o, dict):
        return {k: clean(v, drop) for k, v in o.items() if k not in drop}
    if isinstance(o, list):
        return [clean(v, drop) for v in o]
    return o


def columns(log):
    """The log of a descent as columns, thinned: every 100 iterations to 1000, then every 500, the seed and every stop."""
    keep = [r for r in log if r["it"] <= 1000 or r["it"] % 500 == 0 or r["kind"] != "log"]
    val = dict(it=lambda r: r["it"], kind=lambda r: r["kind"], total=lambda r: r["per_length"]["total"], total_box=lambda r: r["per_length_box"]["total"],
               gate=lambda r: r["gate"], lean=lambda r: r["lean"], jump=lambda r: r["jump"])
    return {c: [val[c](r) if c in val else r["per_length"][c] for r in keep] for c in COLUMNS}


def plateau(log):
    c = [r for r in log if r["kind"] == "log" and 0 < r["it"] <= 1000 and r["it"] % 100 == 0]
    b = min(c, key=lambda r: r["gate"])
    return dict(it=b["it"], gate=b["gate"], total=b["per_length"]["total"], total_box=b["per_length_box"]["total"])


def along(rows):
    """Where each descent without the quadratic term first fell under the plateau and first held a break."""
    out = {}
    for n, r in rows.items():
        if r["spec"]["L1"] > 0:
            continue
        pl = plateau(rows[n.rsplit("-", 1)[0] + "-up"]["log"])
        half = 0.5 * r["spec"]["delta"]
        d = dict(plateau=pl, delta_half=half)
        for s in (1, 5):
            hit = next((q for q in r["log"] if q["it"] > 0 and (pl["total"] - q["per_length"]["total"]) / pl["total"] > s / 100), None)
            d[f"first_{s}_percent_under"] = None if hit is None else dict(it=hit["it"], jump=hit["jump"], lean=hit["lean"], percent=100 * (pl["total"] - hit["per_length"]["total"]) / pl["total"])
            hit = next((q["it"] for q in r["log"] if q["it"] > 0 and (pl["total_box"] - q["per_length_box"]["total"]) / pl["total_box"] > s / 100), None)
            d[f"first_{s}_percent_under_box"] = hit
        hit = next((q for q in r["log"] if q["it"] > 0 and q["jump"] >= half), None)
        d["first_break"] = None if hit is None else dict(it=hit["it"], jump=hit["jump"], percent=100 * (pl["total"] - hit["per_length"]["total"]) / pl["total"])
        last = r["log"][-1]
        d["last"] = dict(it=last["it"], jump=last["jump"], lean=last["lean"], percent=100 * (pl["total"] - last["per_length"]["total"]) / pl["total"],
                         percent_box=100 * (pl["total_box"] - last["per_length_box"]["total"]) / pl["total_box"])
        a = next(q for q in r["log"] if q["it"] == last["it"] - 1000)["per_length"]["total"]
        b = last["per_length"]["total"]
        d["last_1000"] = dict(before=a, at_the_cap=b, change=b - a, percent_of_the_value_at_the_cap=100 * (b - a) / b)
        out[n] = d
    return out


def charge_gates():
    """The gate and the label of every end of the ladder QB in the tracked summary of part Q."""
    s = json.loads((RESEARCH / "data" / "m5_78_q_summary.json").read_text())
    return {f"half-box {e['half_box']:g}, spacing {e['spacing']}": dict(gate=e["gmax_over_h3"], smooth=e["smooth"], converged=e["converged"]) for e in s["ends"] if e["ladder"] == "QB"}


def costs(run, rows):
    """Node-evaluations at the cap and as run. A control without a descent has its fixed count."""
    out = {}
    for f in sorted((run / "items").glob("*.json")):
        it = json.loads(f.read_text())
        n = it["name"]
        if n in rows:
            ev = [it["result"]["evaluations"]]
        else:
            ev = [json.loads(q.read_text())["evaluations"] for q in sorted((run / "states").glob(f"{n}.*.done.json"))]
        out[n] = dict(nodes=it["nodes"], at_cap=it["cost_at_cap"], evaluations=ev or None, as_run=sum(ev) * it["nodes"] ** 3 if ev else it["cost_at_cap"], tries=it["tries"])
    out["total"] = dict(at_cap=sum(q["at_cap"] for q in out.values()), as_run=sum(q["as_run"] for q in out.values()))
    return out


def plane_reads(run, rows):
    """In the plane x = 0 of every end field: the smallest least gap of a node, and the count of nodes with a break."""
    out = {}
    for n, r in rows.items():
        p = run / "states" / f"{n}.npz"
        if p.exists():
            with np.load(p, allow_pickle=False) as z:
                m6, x = np.array(z["m6"]), z["x"]
            i = int(np.argmin(np.abs(x)))
            g, c = least_gap(m6[i]), node_change(m6, i)
            j = np.unravel_index(int(np.argmin(g)), g.shape)
            out[n] = dict(least_gap_on_the_axis=float(g[i, i]), smallest_least_gap=float(g.min()), its_distance_from_the_axis=float(np.hypot(x[j[0]], x[j[1]])), gap_bar=0.5 * min(r["spec"]["delta"], 1 - r["spec"]["delta"]),
                          nodes_under_the_gap_bar=int((g < 0.5 * min(r["spec"]["delta"], 1 - r["spec"]["delta"])).sum()), nodes_with_a_break=int((c >= 0.5 * r["spec"]["delta"]).sum()), nodes=int(g.size))
    return out


def build(run):
    s = json.loads((run / "summary.json").read_text())
    rows = s["rows"]
    out = {k: clean(v) for k, v in s.items() if k != "rows"}
    out["rows"] = {}
    for n, r in rows.items():
        q = clean({k: v for k, v in r.items() if k not in ("log", "reads")})
        q["reads"] = clean(r["reads"], ("circles",))
        q["reads"]["circles"] = {k: [dict(center=c["center"], radius=c["radius"], cls=c["cls"], least_gap=c["least_gap"]) for c in v] for k, v in r["reads"]["circles"].items()}
        if r["log"]:
            q["log"] = columns(r["log"])
        out["rows"][n] = q
    al = along(rows)
    p = next(q for q in rows["Z40-12-h030-up"]["log"] if q["it"] == 1500)
    w = s["words"]["without_the_quadratic_term"]["detail"]
    out["derived"] = dict(
        note="computed by m5_65_t_report.py from the records of the run; no word rests on it", along_the_descent=al,
        upright_at_1500=dict(total=p["per_length"]["total"], total_box=p["per_length_box"]["total"], jump=p["jump"], percent=100 * (1 - p["per_length"]["total"] / al["Z40-12-h030-up"]["plateau"]["total"]),
                             percent_box=100 * (1 - p["per_length_box"]["total"] / al["Z40-12-h030-up"]["plateau"]["total_box"])),
        r_c_over_h={n: r["reads"]["r_c"] / r["spec"]["h"] for n, r in rows.items() if n[0] != "Z"}, charge_gates=charge_gates(),
        most_core_radii_in_a_box=max(r["spec"]["half"] / r["reads"]["r_c"] for n, r in rows.items() if n[0] == "T"),
        leaning_least_percent_under=min(r["percent_under_mid"] for t in w.values() for r in t["rows"] if "lean" in r["name"]),
        leaning_most_percent_under=max(r["percent_under_mid"] for t in w.values() for r in t["rows"] if "lean" in r["name"]),
        leaning_least_jump=min(r["reads"]["jump"] for n, r in rows.items() if n.startswith("Z40-12") and "lean" in n),
        leaning_most_jump=max(r["reads"]["jump"] for n, r in rows.items() if n.startswith("Z40-12") and "lean" in n),
        leaning_least_lean=min(r["reads"]["lean"] for n, r in rows.items() if n.startswith("Z40-12") and "lean" in n),
        leaning_most_lean=max(r["reads"]["lean"] for n, r in rows.items() if n.startswith("Z40-12") and "lean" in n),
        plane_x0=plane_reads(run, rows), restarts_in_the_rows=sum(r["restarts"] for r in rows.values()), costs=costs(run, rows),
        end_fields_sha256={f.name: sha(f) for f in sorted((run / "states").glob("*.npz"))})
    text = json.dumps(out, indent=2, sort_keys=True) + "\n"
    bad = re.findall(r'"(?:/|~|[A-Za-z]:\\)[^"]*"|"[^"]*(?:wall|clock|duration|host|memory|speed)[^"]*":', text)  # no absolute path, nothing of the machine
    assert not bad, bad
    return json.loads(text), text


# ----------------------------------------------------------------------------- the tables

def f(v, spec="%.6f"):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    return spec % v if isinstance(v, (int, float)) else str(v)


def table(head, body):
    return "\n".join(["| " + " | ".join(head) + " |", "|" + " --- |" * len(head)] + ["| " + " | ".join(str(c) for c in r) + " |" for r in body])


def start_word(sp):
    return "upright" if sp["eps"] == 0 else f"leaning by {sp['eps']}"


def grid_word(sp):
    n = int(round(2 * sp["half"] / sp["h"])) + 1
    return f"{sp['h']:g} ({n})"


def core_word(r):
    return "no core found" if r == 0 else f(r, "%.4f")


def class_words(q):
    """The names of the class around and beside, with the count of valid circles where it is not all of them."""
    out = []
    for name, cs in ((q["class_around"], q["circles"]["around"]), (q["class_beside"], q["circles"]["beside"])):
        k = sum(c["cls"] != "INVALID" for c in cs)
        out.append(name if k == len(cs) else f"{name} ({k} of {len(cs)} circles)")
    return "; ".join(out)


def tables(s):
    rows, der = s["rows"], s["derived"]
    fam = ("T40-09", "T40-12", "T40-18", "T20-24", "T10-48", "T20-12", "T10-12", "Z40-12", "Z40-18", "Z20-12", "Z10-12", "K30-12")
    order = sorted(rows, key=lambda n: (fam.index(n[:6]), -rows[n]["spec"]["h"], rows[n]["spec"]["eps"]))
    quad, zs = [n for n in order if n[0] == "T"], [n for n in order if n[0] == "Z"]
    ks = [n for n in order if n[0] == "K"]
    t = {}
    t["rows_quadratic"] = table(
        ["Row", "δ", "H", "Spacing (Nodes)", "End", "Iterations", "Gate", "Bar", "U2", "U4", "UV", "Sum", "r_c", "Class Around, Beside", "Lean", "RES"],
        [[f"`{n}`", r["spec"]["delta"], f"{r['spec']['half']:g}", grid_word(r["spec"]), r["end"], r["iteration"], f(q["gate"], "%.2e"), f(r["gate_bar"], "%.2e"), f(e["U2"]), f(e["U4"]), f(e["UV"]), f(e["total"]),
          f(q["r_c"], "%.4f"), class_words(q), f(q["lean"], "%.1e") if r["spec"]["cls"] == "I" else "", f(q["res"])]
         for n in quad + ks for r in [rows[n]] for q in [r["reads"]] for e in [q["per_length"]]])
    t["totals"] = table(["Row", "Label", "Iteration", "Gate", "U", "U2", "U4", "UV"], [
        [f"`{n}`", r["end"], r["iteration"], f(q["gate"], "%.2e")] + [f(q[k], "%.8f") for k in ("U", "U2", "U4", "UV")] for n in quad + ks + zs for r in [rows[n]] for q in [r["reads"]]])
    t["rows_z"] = table(
        ["Row", "δ", "H", "Spacing (Nodes)", "End", "Gate", "U4", "UV", "Sum", "Sum, Whole Box", "Lean", "Largest Change", "Break Bar δ/2", "r_c", "Class Around, Beside"],
        [[f"`{n}`", r["spec"]["delta"], f"{r['spec']['half']:g}", grid_word(r["spec"]), f"{r['end']} at {r['iteration']}", f(q["gate"], "%.1e"), f(e["U4"], "%.3e"), f(e["UV"], "%.3e"), f(e["total"], "%.3e"),
          f(q["per_length_box"]["total"], "%.3e"), f(q["lean"], "%.3f"), f(q["jump"], "%.4f"), f(0.5 * r["spec"]["delta"], "%.2f"), core_word(q["r_c"]), class_words(q)]
         for n in zs for r in [rows[n]] for q in [r["reads"]] for e in [q["per_length"]]])
    w = s["words"]["without_the_quadratic_term"]["detail"]
    t["words_z"] = table(
        ["Row", "Plateau (At Iteration)", "At The Cap", "Percent Under", "Percent Under, Whole Box", "Lean", "Largest Change", "Break"],
        [[f"`{r['name']}`", f"{f(d['plateau']['mid'])} ({d['plateau']['it']})", f(r["e_mid"]), f(r["percent_under_mid"], "%.2f"), f(r["percent_under_box"], "%.2f"), f(r["lean"], "%.3f"),
          f(rows[r["name"]]["reads"]["jump"], "%.4f"), f(r["is_break"])] for d in (w["0.3"], w["0.25"]) for r in d["rows"]])

    def at(q, *keys):
        return "none" if q is None else ", ".join([str(q["it"])] + [f(q[k], g) for k, g in keys])
    t["along"] = table(
        ["Row", "Plateau Of The Upright Row (At Iteration)", "First More Than 1 Percent Under, Middle Half", "First More Than 5 Percent Under, Middle Half: Iteration, Largest Change, Lean", "First Break: Iteration, Largest Change, Percent Under", "At The Cap: Percent Under"],
        [[f"`{n}`", f"{f(a['plateau']['total'], '%.3e')} ({a['plateau']['it']})", at(a["first_1_percent_under"]), at(a["first_5_percent_under"], ("jump", "%.4f"), ("lean", "%.3f")),
          at(a["first_break"], ("jump", "%.4f"), ("percent", "%.2f")), f(a["last"]["percent"], "%.2f")] for n in zs for a in [der["along_the_descent"][n]]])
    t["plane"] = table(["Row", "Least Gap On The Axis", "Smallest Least Gap Of A Node", "Its Distance From The Axis", "Nodes Under g*", "Nodes With A Break", "Nodes In The Plane"],
                       [[f"`{n}`", f(q["least_gap_on_the_axis"], "%.4f"), f(q["smallest_least_gap"], "%.4f"), f(q["its_distance_from_the_axis"], "%.2f"), q["nodes_under_the_gap_bar"], q["nodes_with_a_break"], q["nodes"]]
                        for n in zs for q in [der["plane_x0"][n]]])
    show = (0, 100, 400, 500, 600, 1000, 2000, 5000, 10000)
    pick = ("Z40-12-h030-up", "Z40-12-h030-lean01", "Z40-12-h030-lean03", "Z40-12-h025-up", "Z40-12-h025-lean01", "Z40-12-h025-lean03")

    def cell(n, i):
        g = rows[n]["log"]
        j = g["it"].index(i)
        return f"{g['total'][j]:.6f}, {g['jump'][j]:.3f}"
    t["descent"] = table(["Iteration"] + [f"`{n}`" for n in pick], [[i] + [cell(n, i) for n in pick] for i in show])
    t["box"] = table(["Row", "H", "Percent Under At The Cap: Middle Half", "Whole Box", "First More Than 1 Percent Under: Middle Half", "Whole Box", "First More Than 5 Percent Under: Middle Half", "Whole Box"],
                     [[f"`{n}`", f"{rows[n]['spec']['half']:g}", f(a["last"]["percent"], "%.2f"), f(a["last"]["percent_box"], "%.2f"), a["first_1_percent_under"]["it"], a["first_1_percent_under_box"],
                       a["first_5_percent_under"]["it"], a["first_5_percent_under_box"]]
                      for st in ("up", "lean01", "lean03") for n in (f"Z40-12-h030-{st}", f"Z40-18-h030-{st}") for a in [der["along_the_descent"][n]]])
    t["last"] = table(["Row", "Sum At Iteration 9000", "Sum At 10000", "Change", "Change, Percent Of The Value At 10000"],
                      [[f"`{n}`", f(a["before"], "%.4e"), f(a["at_the_cap"], "%.4e"), f(a["change"], "%.2e"), f(a["percent_of_the_value_at_the_cap"], "%.2f")] for n in zs for a in [der["along_the_descent"][n]["last_1000"]]])
    t["prints"] = table(["Row", "T / (L1 δ²)", "w2", "w2V", "w", "ln(H / r_c)", "The Author's Number Over π/2", "ln 30"],
                        [[f"`{n}`"] + [f(rows[n]["prints"][k], "%.4f") for k in ("T_over_L1_delta2", "w2", "w2V", "w", "ln_H_over_rc", "author_over_half_pi", "ln_30")] for n in quad])
    t["exponents"] = table(["Series", "Between", "Exponent"], [[e["series"], " and ".join(f"`{q}`" for q in e["rows"]), f(e["exponent"], "%.4f")] for e in s["exponents"]])
    c = s["controls"]
    c1, c2, c3, c4, c6 = (c[k] for k in ("CT1", "CT2", "CT3", "CT4", "CT6"))

    def pair(v, g="%.4f"):
        return ", ".join(g % q for q in v)
    n3 = c3["numbers"]
    t["controls"] = table(["Control", "Input", "Bar", "What It Read", "On The Input That Must Give The Other Answer", "Met (Try)"], [
        ["CT1, the seeds", "the analytic line of class I, half-widths 9, 12, 18, spacing 0.3", "slope of U2 per length in ln H over π L1 δ² within 0.01 of 1", pair(c1["numbers"]["I"]["slope_over_unit"], "%.5f"),
         "the line of class K: " + pair(c1["numbers"]["K"]["slope_over_unit"], "%.5f"), f"{f(c1['met'])} ({c1['tries']})"],
        ["CT1, the ladder", "the relaxed rows at half-widths 9, 12, 18", "the same within 0.05 of 1", pair(s["CT1_ladder"]["slope_over_unit"]), "read on the seeds", f(s["CT1_ladder"]["met"])],
        ["CT2, the terms", "the stored end of T40-12, spacing 0.3", "the sum of the three terms equals the stored U to 1e-12", f"difference {f(c2['terms']['difference'], '%.1e')}", f"L1 = 0.3: difference {f(c2['terms_other']['difference'], '%.4f')}", f"{f(c2['met'])} ({c2['tries']})"],
        ["CT2, the continuation", "that row run again", "CONVERGED, U within 1e-9, relative", f"{c2['rerun']['end']} at {c2['rerun']['iteration']}, relative difference {f(c2['rerun']['relative_difference'], '%.1e')}",
         f"L1 = 0.3: {c2['other']['end']} at {c2['other']['iteration']}, relative difference {f(c2['other']['relative_difference'], '%.4f')}", f"{f(c2['met'])} ({c2['tries']})"],
        ["CT3, the lean", "the seed leaning by 0.3", "a lean above 0.01 and U above the upright seed's", f"lean {f(n3['leaning']['lean'], '%.4f')}, U {f(n3['leaning']['U'])} against {f(n3['upright']['U'])}", f"the upright seed: lean {f(n3['upright']['lean'], '%.1e')}", f"{f(c3['met'])} ({c3['tries']})"],
        ["CT3, the break", "the upright seed with the half-space z above 3 turned by a quarter turn about x", "a largest change of δ = 0.4", f(n3["broken"]["jump"], "%.10f"), f"the upright seed: {f(n3['upright']['jump'], '%.4f')}, under δ/2", f"{f(c3['met'])} ({c3['tries']})"],
        ["CT4", "the analytic line of class I at δ = 0.2 and 0.1, scaled blend, six grids", "I around, 1 beside; r_c within 8 percent of the closed form", f"I and 1 on all; r_c off by at most {f(100 * max(q['relative_error'] for q in c4['cases']), '%.2f')} percent",
         f"a blend twice as wide: off by at least {f(100 * min(q['relative_error_twice_the_blend'] for q in c4['cases']), '%.1f')} percent", f"{f(c4['met'])} ({c4['tries']})"]]
        + [["CT5, δ = " + str(q["delta"]), " and ".join(f"`{n}`" for n in q["rows"]), "the difference of U2 per length over π L1 δ² ln(H/12) within 0.05 of 1; guards no word", f(q["ratio"], "%.4f"), f"the analytic K lines: {f(q['K_line_ratio'], '%.2f')}", f(q["met"])] for q in s["CT5"]]
        + [["CT6", "the stored row R-K40-030 run again", "CONVERGED, U within 1e-9, relative, of 4.902100701941859", f"{c6['rerun']['end']} at {c6['rerun']['iteration']}, relative difference {f(c6['rerun']['relative_difference'], '%.1e')}",
            f"L1 = 0.3: relative difference {f(c6['other']['relative_difference'], '%.4f')}", f"{f(c6['met'])} ({c6['tries']})"]])
    a = s["a3"]
    t["a3_b"] = table(["Row", "Spacing", "b", "U2", "U4", "UV", "r_c", "r_c / h", "RES"], [[f"`{b['row']}`", b["spacing"], f(b["b"]), f(b["U2"]), f(b["U4"]), f(b["UV"]), f(b["r_c"], "%.4f"), f(der["r_c_over_h"][b["row"]], "%.2f"), f(rows[b["row"]]["reads"]["res"])] for b in a["b"]])
    ms = [(m, "the ladder") for m in a["M"]] + [(a["pair"][1], "the pair of spacings at half-box 9")]
    t["a3_m"] = table(["Ladder Of M5.78", "Half-Box", "Spacing", "M", "U2", "U4", "UV", "Gate", "Printed For"], [[m["ladder"], f"{m['half_box']:g}", m["spacing"]] + [f(m[k], "%.4f") for k in ("M", "U2", "U4", "UV")] + [f(der["charge_gates"][f"half-box {m['half_box']:g}, spacing {m['spacing']}"]["gate"], "%.1e"), why] for m, why in ms])
    t["a3_ratio"] = table(["M² / b", "M: Spacing, Half-Box", "b: Spacing, Half-Box"], [[f(q["M2_over_b"], "%.2f"), f"{f(q['M'], '%.4f')}: {q['charge_spacing']}, {q['charge_half_box']:g}", f"{f(q['b'])}: {q['line_spacing']}, {q['line_half_box']:g}"] for q in a["ratios"]])
    cs = der["costs"]
    t["costs"] = table(["Item", "Nodes Per Side", "Evaluations", "Node-Evaluations As Run", "At The Cap"],
                       [[f"`{n}`", q["nodes"], ", ".join(str(v) for v in q["evaluations"]) if q["evaluations"] else "", f(q["as_run"], "%.2e"), f(q["at_cap"], "%.2e")] for n in sorted((k for k in cs if k != "total"), key=lambda k: (k[0] != "C", order.index(k) if k in order else 0, k)) for q in [cs[n]]]
                       + [["all", "", "", f(cs["total"]["as_run"], "%.2e"), f(cs["total"]["at_cap"], "%.2e")]])
    return t


def lookup(s, path):
    o = s
    for k in path.split("/"):
        o = o[int(k)] if isinstance(o, list) else o[k]
    return o


def fill(s, template):
    """{{table:NAME}} becomes a table, {{path/in/the/summary|%.4f}} a number of the tracked summary,
    {{code:SCRIPT:FUNCTION}} a link to the line of the function."""
    t = tables(s)

    def code(m):
        lines = (HERE / m.group(1)).read_text().splitlines()
        k = next(i for i, ln in enumerate(lines, 1) if re.match(rf"\s*(def|class) {m.group(2)}\b", ln))
        return f"[`{m.group(2)}`](../scripts/{m.group(1)}#L{k})"
    template = re.sub(r"\{\{code:([\w.]+):(\w+)\}\}", code, template)
    text = re.sub(r"\{\{table:(\w+)\}\}", lambda m: t[m.group(1)], template)
    return re.sub(r"\{\{([^|{}]+)\|([^{}]+)\}\}", lambda m: f(lookup(s, m.group(1)), m.group(2)), text)


# ----------------------------------------------------------------------------- the plots

def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7, "axes.axisbelow": True, "legend.frameon": False, "figure.facecolor": "white"})
    return plt


def plot_descent(plt, s, out):
    fig, ax = plt.subplots(2, 2, figsize=(9.6, 6.4), sharex=True, sharey="row", layout="constrained")
    for j, tag in enumerate(("h030", "h025")):
        for n, c, lab in ((f"Z40-12-{tag}-up", BLUE, "upright"), (f"Z40-12-{tag}-lean01", ORANGE, "leaning by 0.1"), (f"Z40-12-{tag}-lean03", AQUA, "leaning by 0.3")):
            g = s["rows"][n]["log"]
            k = [i for i, q in enumerate(g["it"]) if q > 0 and g["kind"][i] == "log"]
            it = [g["it"][i] for i in k]
            ax[0, j].plot(it, [g["total"][i] for i in k], color=c, lw=2, label=lab)
            ax[1, j].plot(it, [g["jump"][i] for i in k], color=c, lw=2, label=lab)
        p = s["derived"]["along_the_descent"][f"Z40-12-{tag}-up"]["plateau"]
        ax[0, j].axhline(p["total"], color=INK2, lw=1, ls="--")
        ax[0, j].text(10000, p["total"], f"plateau {p['total']:.6f} (iteration {p['it']})", ha="right", va="bottom", color=INK2)
        ax[1, j].axhline(0.2, color=INK2, lw=1, ls="--")
        ax[1, j].text(10000, 0.2, "a break: δ/2 = 0.2", ha="right", va="bottom", color=INK2)
        ax[0, j].set_title(f"spacing {'0.3' if tag == 'h030' else '0.25'}", loc="left")
        ax[1, j].set_xlabel("iteration (logarithmic)")
        ax[0, j].set_xscale("log")
    ax[0, 0].set_ylim(0, 0.018)
    ax[1, 0].set_ylim(0, 0.45)
    ax[0, 0].set_ylabel("energy per length, middle half")
    ax[1, 0].set_ylabel("largest change between neighbors")
    ax[0, 0].legend(loc="lower left")
    fig.savefig(out / "m5_65_t_descent.png", dpi=130)
    plt.close(fig)


def least_gap(p6):
    M = p6[..., np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]])]
    lam = np.linalg.eigvalsh(M)
    return np.minimum(lam[..., 1] - lam[..., 0], lam[..., 2] - lam[..., 1])


def node_change(m6, i):
    """The largest change of an entry of M from each node of the plane x[i] to one of its six neighbors."""
    c = np.zeros(m6.shape[1:3])
    for a in range(3):
        d = np.abs(np.diff(m6[i - 1:i + 2], axis=a)).max(-1)
        if a == 0:
            c = np.maximum(c, np.maximum(d[0], d[1]))
        else:
            d = d[1]
            lo = [slice(None)] * 2
            hi = [slice(None)] * 2
            lo[a - 1], hi[a - 1] = slice(None, -1), slice(1, None)
            c[tuple(lo)] = np.maximum(c[tuple(lo)], d)
            c[tuple(hi)] = np.maximum(c[tuple(hi)], d)
    return c


def seed_of(sp):
    """The start of a row, by the functions of the run."""
    sys.path.insert(0, str(HERE))
    import m5_65_t_run as T
    x = T.S.grid(sp["h"], sp["half"])
    return x, T.line_seed(x, sp["delta"], sp["cls"], sp["rs"], sp["eps"])


def fields(plt, s, run, out):
    from matplotlib.colors import LinearSegmentedColormap
    cm = LinearSegmentedColormap.from_list("blue", ["#ffffff", "#bcd8f7", "#257de0", "#0b2f5e"])

    def end_of(n):
        with np.load(run / "states" / f"{n}.npz", allow_pickle=False) as z:
            return np.array(z["m6"])

    def grid_of(items, name, lim, lean):
        reads = [("least gap", lambda m, i: least_gap(m[i])), ("largest change to a neighbor", node_change)]
        if lean:
            reads.append(("lean: largest of |M_xy|, |M_xz|", lambda m, i: np.abs(m[i][..., 1:3]).max(-1)))
        fig, ax = plt.subplots(len(reads), len(items), figsize=(2.55 * len(items) + 0.9, 2.65 * len(reads)), sharex=True, sharey=True, layout="constrained", squeeze=False)
        for r, (lab, read) in enumerate(reads):
            vals = [read(m6, int(np.argmin(np.abs(x)))) for _, x, m6 in items]
            top = max(v.max() for v in vals)
            for j, (title, x, _) in enumerate(items):
                e = np.append(x - (x[1] - x[0]) / 2, x[-1] + (x[1] - x[0]) / 2)
                im = ax[r, j].pcolormesh(e, e, vals[j].T, cmap=cm, vmin=0, vmax=top, rasterized=True)
                ax[r, j].set_aspect("equal")
                ax[r, j].grid(False)
                ax[r, j].set_xlim(-lim, lim)
                ax[r, j].set_ylim(-lim, lim)
                if r == 0:
                    ax[r, j].set_title(title, loc="left", fontsize=9)
            ax[r, 0].set_ylabel("z")
            fig.colorbar(im, ax=ax[r, :], label=lab, shrink=0.9)
        for q in ax[-1]:
            q.set_xlabel("y")
        fig.savefig(out / name, dpi=110)
        plt.close(fig)

    def pairs(names):
        its = []
        for n, lab in names:
            x, m = seed_of(s["rows"][n]["spec"])
            its += [(f"{lab}: start", x, m), (f"{lab}: iteration {s['rows'][n]['iteration']}", x, end_of(n))]
        return its
    grid_of(pairs((("Z40-12-h030-up", "upright"), ("Z40-12-h030-lean03", "leaning by 0.3"))), "m5_65_t_fields_z.png", 12, True)
    grid_of(pairs((("T40-12-h030-lean03", "I, leaning by 0.3"), ("K30-12-h030-up", "K at δ = 0.3"))), "m5_65_t_fields_quadratic.png", 6, False)


def plot_log(plt, s, out):
    """U2 per length over pi L1 delta^2 against the half-width, with lines of slope 1 in ln H."""
    fig, ax = plt.subplots(figsize=(6.6, 4.4), layout="constrained")
    xs = np.array([8.5, 52.0])
    for d, c, names in ((0.4, BLUE, ("T40-09-h030-up", "T40-12-h030-up", "T40-18-h030-up")), (0.2, ORANGE, ("T20-12-h030-up", "T20-24-h060-up")), (0.1, AQUA, ("T10-12-h030-up", "T10-48-h120-up"))):
        H = np.array([s["rows"][n]["spec"]["half"] for n in names])
        w = np.array([s["rows"][n]["prints"]["w2"] for n in names])
        ax.plot(xs, w[0] + np.log(xs / H[0]), color=c, lw=1, ls="--")
        ax.plot(H, w, "o", color=c, ms=8, mec="white", mew=1.5, label=f"δ = {d}")
    ax.plot([], [], color=INK2, lw=1, ls="--", label="slope 1 in ln H, through the smallest box")
    ax.set_xscale("log")
    ax.set_xticks([9, 12, 18, 24, 48], ["9", "12", "18", "24", "48"])
    ax.minorticks_off()
    ax.set_xlim(*xs)
    ax.set_xlabel("half-width H of the box (logarithmic)")
    ax.set_ylabel("U2 per length over π L1 δ²")
    ax.legend(loc="upper left")
    fig.savefig(out / "m5_65_t_logarithm.png", dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--summary", default=str(RESEARCH / "data" / "m5_65_t_summary.json"))
    ap.add_argument("--plots")
    ap.add_argument("--tables")
    ap.add_argument("--fill", nargs=2, metavar=("TEMPLATE", "PAGE"))
    a = ap.parse_args()
    run = Path(a.run_dir).resolve()
    s, text = build(run)
    Path(a.summary).write_text(text)
    if a.plots:
        plt = style()
        out = Path(a.plots)
        plot_descent(plt, s, out)
        plot_log(plt, s, out)
        fields(plt, s, run, out)
    if a.tables:
        Path(a.tables).write_text("\n\n".join(f"## {k}\n\n{v}" for k, v in tables(s).items()) + "\n")
    if a.fill:
        Path(a.fill[1]).write_text(fill(s, Path(a.fill[0]).read_text()))


if __name__ == "__main__":
    main()
