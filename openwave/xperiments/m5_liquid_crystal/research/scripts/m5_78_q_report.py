"""M5.78, part Q, the report: a reader of the run's result files, written by the frozen copy of m5_78_q_run.py.

It was written after the words. It decides no word and changes none, relaxes nothing and evaluates no energy. It copies
the words, the reads and the per-row records into the tracked summary, prints the tables of the findings page from that
summary, draws the figures, and checks that the page carries the tables as printed.

WHAT IT READS (the plan's numbering, m5_78_task_details.md, Q1 to Q4, and A3 of m5_65_task_details.md)
    U = U2 + U4 + UV on the grid of spacing h, the loop's radius R by the reader and by the second method, the whole
    turn |q|, the labels SMOOTH and CONVERGED, the words between two half-boxes H_a, H_b:
        SATURATES             | R_b / R_a - 1 | below 0.05 by both methods
        SCALES WITH THE BOX   | (R_b / H_b) / (R_a / H_a) - 1 | below 0.05 by both
        NEITHER               anything else

WHAT IT READS FROM THE STORED FIELDS, AFTER THE RUN (no read of the plan's list; summary key `after_the_run`)
    the mirrors: the largest difference of an entry of M under M'(x) = R M(R x) R, R = diag(-1, 1, 1) and diag(1, -1, 1),
        the two mirrors that the seed has, and under both; the long axis and the two smaller lengths at the center; the
        tilt of the loop's normal: what M5.42 (section 10) and M5.44 (section 8) tell the two sectors apart by  sector
    the links between neighboring nodes, both at a gap above 0.3, across which the long axis turns by more than 60
        degrees                                                                                            turned_links
    the place of the smallest gap on 72 half planes on a grid of step h/40 that is not laid from the reader's R  finer
    the numbers of the independent recomputation of part Q, copied from its files                          recomputation

WHAT IT FORMS (arithmetic on recorded numbers)
    the margin of a change to its bar, 5 - 100 |change|                        words
    the change of R from a box to the next one of its ladder                   radii
    the step h/4 of the second method over the radius                          grid
    the size of an item as run, iterations of this run times nodes             sizes
    for the figure of the cross-sections: the gap of the two larger lengths, the long axis and the largest change to a
    neighbor, in the plane y = 0.375 of two stored fields and of their starts  figure_sections

COMMANDS (from this folder; the run folder defaults to ../checkpoints/m5_65/run/q)
    python3 -I -B m5_78_q_report.py --summary ../data/m5_78_q_summary.json
    python3 -I -B m5_78_q_report.py --tables OUT.md
    python3 -I -B m5_78_q_report.py --figures ../plots
    python3 -I -B m5_78_q_report.py --check ../tasks/m5_78_q_findings.md
"""
import argparse
import ast
import hashlib
import json
import os
import re
import sys
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
RDIR = HERE.parent
KDEF = RDIR / "checkpoints" / "m5_65" / "run" / "q"
SUMMARY = RDIR / "data" / "m5_78_q_summary.json"
SCRIPTS = ("m5_78_q_run.py", "m5_42_eq42.py", "m5_42_relax.py", "m5_44_loops.py", "m5_46_degree.py")
STOP_KEYS = ("iteration", "kind", "U", "U2", "U4", "UV", "I", "gmax_over_h3", "label", "largest_share", "largest_over_neighbors")


# ------------------------------------------------------------------------------------------------ the tracked summary

def clean(v):
    """A record in which a file keeps its name only."""
    if isinstance(v, dict):
        return {k: (Path(w).name if k == "file" and isinstance(w, str) else clean(w)) for k, w in v.items()}
    return [clean(w) for w in v] if isinstance(v, list) else v


def row_record(r):
    """The record of one row of the run, without its fields."""
    q, first = r["result"], r["result"]["resumed_at"][0] if r["continued"] else 0
    return dict(name=r["name"], ladder=r["ladder"], half_box=r["half_box"], spacing=r["spacing"], start=r["start"], delta=r["delta"], L1=r["L1"], nodes=r["nodes"],
                cap=r["cap"], status=r["status"], source=clean(r["source"]) if isinstance(r["source"], dict) else "the seed", continued_from_iteration=first, iterations=q["iterations"],
                message=q["message"], label=q["label"], converged=q["converged"], gate_met=q["gate_met"], change_from_the_stop_before=q["pair"], restarts=q["restarts"],
                stops=[{k: s[k] for k in STOP_KEYS} for s in q["stops"]], end_file=q["end_file"], end_sha256=r["state_sha256"],
                node_evaluations_at_cap=r["cost"], node_evaluations_as_run=(q["iterations"] - first) * r["nodes"] ** 3)


SECTOR_CUT = 0.01     # set after the run: no end lies between 4.4e-4 and 0.25, on either side of it
KNOWN = (("r4_hb6_L0.3 j0", "m5_42_r4_hb6_L0.3_j0_end.npz", "symmetric"), ("r4_hb9_L0.3 j0", "m5_42_r4_hb9_L0.3_j0_end.npz", "symmetric"),
         ("g3x_avg_g33 j0f", "m5_42_g3x_avg_g33_j0f_end.npz", "broken"), ("g3b_avg_hb9 j0b", "m5_42_g3b_avg_hb9_j0b_end.npz", "broken"))


def sector(LP, m6, x):
    """The mirrors of a field and what M5.42 and M5.44 tell its two sectors apart by."""
    import numpy as np
    off = lambda q: float(np.abs(LP.reflect(m6, q) - m6).max())  # noqa: E731
    c = len(x) // 2
    w, v = np.linalg.eigh(m6[c, c, c][LP.IDX])
    lp = LP.read_state(m6, x, second=True)["loop"]
    tilt = lambda n: float(np.degrees(np.arccos(min(1.0, abs(n[2])))))  # noqa: E731
    d = dict(mirror_x=off((-1, 1, 1)), mirror_y=off((1, -1, 1)), both=off((-1, -1, 1)), mirror_z=off((1, 1, -1)), center_axis_tilt=tilt(v[:, 2]), center_smaller_lengths=[float(w[0]), float(w[1])],
             loop_normal_tilt=tilt(lp["normal"]), radius=lp["radius"], radius2=lp["second_method"]["radius"], off_plane=lp["off_plane"])
    return dict(d, symmetric=max(d["mirror_x"], d["mirror_y"]) < SECTOR_CUT)


def turned_links(LP, m6):
    import numpy as np
    w, v = np.linalg.eigh(m6[..., LP.IDX])
    n, g, count = v[..., 2], w[..., 2] - w[..., 1], 0
    for a in range(3):
        k = np.arange(n.shape[a] - 1)
        turn = np.abs((n.take(k, a) * n.take(k + 1, a)).sum(-1)) < 0.5
        count += int((turn & (np.minimum(g.take(k, a), g.take(k + 1, a)) > 0.3)).sum())
    return count


def finer(LP, m6, x, e):
    import numpy as np
    h, c, R, out = x[1] - x[0], np.array(e["center"]), e["radius"], []
    P, Z = np.meshgrid(np.arange(R - 1.2 + 0.0137, R + 1.2, h / 40), np.arange(-2.2, 2.2, h / 10), indexing="ij")
    for phi in (np.arange(72) + 0.31) * 2 * np.pi / 72:
        w = np.linalg.eigvalsh(LP.sample6(m6, x, np.stack([c[0] + P * np.cos(phi), c[1] + P * np.sin(phi), c[2] + Z], -1))[..., LP.IDX])
        out.append(P[np.unravel_index(np.argmin(w[..., 2] - w[..., 1]), P.shape)])
    return dict(radius=float(np.mean(out)), spread=float(np.std(out)))


def recomputation(folder):
    """Numbers of the independent recomputation: the radius of the line where the two larger lengths are equal, the
    turned links, the mirrors and radii of the ends and stops it read for them, the lowest curvature it reached."""
    out = dict(line_radius={}, turned_links={}, mirrors={}, negative_curvature=None)
    key = lambda a, b, h, t: f"{a}-{float(b):g}-{float(h):g}-{t}"  # noqa: E731
    for f in sorted(folder.glob("ends_*.jsonl")):
        for q in map(json.loads, f.read_text().splitlines()):
            c = q["curve3"]
            if c["found"] == c["of"]:
                out["line_radius"][key(q["ladder"], q["hb"], q["h"], q["start"])] = dict(mean=c["mean"], least=c["rmin"], largest=c["rmax"])
    for t in (folder / "sym.txt").read_text().splitlines():
        a, b, h, st = t.split()[:4]
        out["turned_links"][key(a, b, h, st)] = int(re.search(r"gap>.3: (\d+)", t).group(1))
    for t in (folder / "run6.txt").read_text().splitlines():
        m = re.match(r"(\S+)_j0_(\S+)\.npz .*broken by (\S+) (\S+) R (\S+) C3 \d+ (\S+) (\S+) (\S+) ", t)
        out["mirrors"][f"{m.group(1)} {m.group(2)}"] = dict(zip(("mirror_x", "mirror_y", "radius", "line_radius", "least", "largest"), map(float, m.groups()[2:])))
    last = (folder / "h_qc9.txt").read_text().splitlines()[-1]
    out["negative_curvature"] = dict(state="QC-hb9-h0375-seed s01000", lowest=float(re.search(r"lowest \[(\S+)", last).group(1)), residual=float(last.split()[-1]))
    return out


def after_the_run(kdir, ends, items):
    """Reads of the stored fields made after the words. No descent, no energy, no word."""
    import numpy as np
    sys.path.insert(0, str(HERE))
    import m5_44_loops as LP

    def field(p):
        with np.load(p, allow_pickle=False) as z:
            return z["m6"].astype(float), z["x"].astype(float)

    out = dict(cut=SECTOR_CUT, known=[], ends=[], stops=[])
    for name, f, which in KNOWN:
        out["known"].append(dict(sector(LP, *field(RDIR / "data" / f)), name=name, sector_of_record=which))
    for e in ends:
        m6, x = field((RDIR / "data" if e["stored"] else kdir / "states") / Path(e["file"]).name)
        d = dict(sector(LP, m6, x), ladder=e["ladder"], half_box=e["half_box"], spacing=e["spacing"], start=e["start"], turned_links=turned_links(LP, m6))
        if e["ladder"] != "QZ":
            d["finer"] = finer(LP, m6, x, e)
        out["ends"].append(d)
    for r in items:
        if r["kind"] != "row":
            continue
        for q in r["result"]["stops"]:
            if q["iteration"] in (1000, 3000) and q["kind"] == "target":
                own = kdir / "states" / q["file"]
                p = own if own.exists() else RDIR / "data" / q["file"]
                out["stops"].append(dict(sector(LP, *field(p)), name=r["name"], ladder=r["ladder"], half_box=r["half_box"], spacing=r["spacing"], start=r["start"], iteration=q["iteration"], U=q["U"],
                                         gmax_over_h3=q["gmax_over_h3"], stored=not own.exists()))
    out["recomputation"] = recomputation(kdir.parent / "recompute_q")
    return out


def build_summary(kdir):
    s = json.loads((kdir / "summary.json").read_text())
    ident = s["identity"]
    frozen = {f: hashlib.sha256((kdir / "scripts_frozen" / f).read_bytes()).hexdigest() for f in SCRIPTS}
    same = {f: hashlib.sha256((HERE / f).read_bytes()).hexdigest() == frozen[f] for f in SCRIPTS}
    todo = {f.stem: json.loads(f.read_text()) for f in sorted((kdir / "items").glob("*.json"))}
    assert all(r["identity"] == ident for r in todo.values()) and not s["not_read"]
    ends = [clean(e) for e in s["ends"]]
    controls = clean(s["controls"])
    c = todo["CQ1"]
    size = dict(CQ1=dict(nodes=33, at_cap=c["cost"], as_run=(c["numbers"]["iterations"] + c["other_input"]["iterations"]) * 33 ** 3),
                CQ2=dict(nodes=todo["CQ2"]["nodes"], at_cap=todo["CQ2"]["cost"], as_run=todo["CQ2"]["cost"]), CQ3=dict(nodes=0, at_cap=0, as_run=0))
    return dict(task="M5.78, part Q", identity=ident, frozen_sha256=frozen, tracked_scripts_equal_frozen=same, words=s["words"], controls_met=s["controls_met"], controls=controls,
                ends=ends, rows=[row_record(r) for r in todo.values() if r["kind"] == "row"], control_sizes=size, control_tries={n: todo[n]["tries"] for n in ("CQ1", "CQ2", "CQ3")},
                saturated_radius_against_L1=s["saturated_radius_against_L1"], a3_charge_energy=s["a3_charge_energy"], not_read=s["not_read"], after_the_run=after_the_run(kdir, s["ends"], todo.values()))


# ------------------------------------------------------------------------------------------------ the tables

def table(head, rows):
    return ["| " + " | ".join(head) + " |", "| " + " | ".join(["---"] * len(head)) + " |"] + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]


def pc(v, d=1):
    return f"{100 * v:+.{d}f}"


def begin(e):
    return {"seed": "seed", "fromQB": "end of QB"}[e if isinstance(e, str) else e["start"]]


def cube(q):
    return "none" if q is None else f"{q['abs_q'] if q['liftable'] else q['reason']} ({q['half_width']:g})"


def coarse(s, lad):
    return [e for e in s["ends"] if e["ladder"] == lad and e["spacing"] == (0.5 if lad == "QA" else 0.375)]


def key_of(e):
    return f"{e['ladder']}-{e['half_box']:g}-{e['spacing']:g}-{e['start']}"


def sector_of(s, e):
    return next(q for q in s["after_the_run"]["ends"] if key_of(q) == key_of(e))


def stands(s, n):
    """Whether what the rule returned on a ladder is a word of the plan: Q1 and Q5 state every ladder in the symmetric sector."""
    w = s["words"][n]
    if not w["word"]:
        return "none was returned"
    out = [f"{e['half_box']:g}" for e in coarse(s, n) if e["half_box"] in w["half_boxes"] and not sector_of(s, e)["symmetric"]]
    return "yes" if not out else "no: Q1 and Q5, " + " and ".join(f"the end at half-box {b}" for b in out) + (" is" if len(out) == 1 else " are") + " outside the symmetric sector"


def t_words(s):
    out = []
    for n, w in s["words"].items():
        e = coarse(s, n)[0]
        for p in w["pairings"]:
            c = p["changes"]
            two = [next(q for q in coarse(s, n) if q["half_box"] == b and q["start"] == t) for b, t in zip(w["half_boxes"], p["starts"])]
            note = "" if all(q["converged"] for q in two) else " (two stops at the cap, not ends; gates {:.1e}, {:.1e})".format(*(q["gmax_over_h3"] for q in two))
            margin = [5 - 100 * abs(c[k]["radius"]) for k in ("reader", "second")]
            out.append([n, f"{e['delta']:g}", f"{e['L1']:g}", "{:g} to {:g}".format(*w["half_boxes"]), w["word"] or "no word", stands(s, n),
                        " and ".join(begin(t) for t in p["starts"]) if n == "QZ" else "seed", f"{pc(c['reader']['radius'], 2)}, {pc(c['second']['radius'], 2)}",
                        f"{margin[0]:+.2f}, {margin[1]:+.2f}", f"{pc(c['reader']['share'])}, {pc(c['second']['share'])}", p["rule"] + note])
    return table(["Ladder", "δ", "L₁", "Half-Boxes", "The Script's Rule Returned", "Stands As A Word Of The Plan", "Starts", "Change Of The Radius, % (Reader, Second)", "Distance Under The Bar Of 5, Points", "Change Of R / H, % (Reader, Second)",
                  "The Rule On This Pairing"], out)


def t_radii(s):
    out = []
    for n in s["words"]:
        starts = ["seed", "fromQB"] if n == "QZ" else ["seed"]
        for st in starts:
            for h in sorted({e["spacing"] for e in s["ends"] if e["ladder"] == n}, reverse=True):
                prev = None
                for e in [e for e in s["ends"] if (e["ladder"], e["spacing"], e["start"]) == (n, h, st)]:
                    ch = "first" if prev is None else f"{pc(e['radius'] / prev['radius'] - 1, 2)}, {pc(e['radius2'] / prev['radius2'] - 1, 2)}"
                    out.append([n, f"{e['L1']:g}", f"{h:g}", begin(e), f"{e['half_box']:g}", f"{e['radius']:.3f}", f"{e['radius2']:.3f}", ch, f"{e['radius_over_half_box']:.3f}",
                                "yes" if e["smooth"] and e["converged"] else "no", "yes" if sector_of(s, e)["symmetric"] else "**no**"])
                    prev = e
    return table(["Ladder", "L₁", "Spacing", "Start", "Half-Box", "Radius", "Second Method", "Change From The Box Before, % (Reader, Second)", "R / H", "SMOOTH And CONVERGED", "In The Symmetric Sector"], out)


def t_grid(s):
    """How fine the two readings of a radius are on the boxes that the words read."""
    out = []
    for n, w in s["words"].items():
        for e in coarse(s, n):
            if e["half_box"] in w["half_boxes"]:
                out.append([n, f"{e['half_box']:g}", begin(e), e["count"], f"{e['radius']:.3f}", f"{e['spread']:.3f}", f"{e['radius2'] - e['radius']:+.3f}", f"{e['second_spread']:.3f}",
                            f"{e['spacing'] / 4:g}", f"{25 * e['spacing'] / e['radius']:.1f}"])
    return table(["Ladder", "Half-Box", "Start", "Plaquettes", "Radius", "Spread", "Second Method Less The Reader", "Spread Of The Second Method", "Its Step, h / 4", "That Step, % Of The Radius"], out)


def t_ends(s):
    it = {(r["ladder"], r["half_box"], r["spacing"], r["start"]): r for r in s["rows"]}
    out = []
    for e in s["ends"]:
        r = it.get((e["ladder"], e["half_box"], e["spacing"], e["start"]))
        out.append([e["ladder"], f"{e['half_box']:g}", f"{e['spacing']:g}", begin(e), "stored" if e["stored"] else ("cap, " if r["status"] == "cap" else "end, ") + str(r["iterations"]),
                    "yes" if e["smooth"] else "no", "yes" if e["converged"] else "no", f"{e['gmax_over_h3']:.1e}", f"{e['loops']} ({e['count']})", f"{e['radius']:.3f}", f"{e['spread']:.3f}",
                    f"{e['radius2']:.3f}", f"{e['second_spread']:.3f}", f"{e['off_plane']:.3f}", f"{e['radius'] / e['spacing']:.1f}", f"{e['distance_to_faces']:.2f}", cube(e["turn"]["box"]),
                    cube(e["turn"]["around"])])
    return table(["Ladder", "Half-Box", "Spacing", "Start", "Stop", "SMOOTH", "CONVERGED", "Gate", "Loops (Plaquettes)", "Radius", "Spread", "Second Method", "Its Spread", "Off Its Plane",
                  "Radius In Spacings", "To The Faces", "Box Surface", "Largest Cube Around"], out)


def t_terms(s):
    return table(["Ladder", "Half-Box", "Spacing", "Start", "U", "U₂", "U₄", "U_V", "Rate Of U₂", "Rate Of U₄", "Rate Of U_V", "Sum Of The Rates"],
                 [[e["ladder"], f"{e['half_box']:g}", f"{e['spacing']:g}", begin(e), *(f"{e[k]:.4f}" for k in ("U", "U2", "U4", "UV")),
                   *(f"{e['dilation'][k]:.4f}" for k in ("U2", "minus_U4", "three_UV", "sum"))] for e in s["ends"]])


def t_jump(s):
    rec, out = s["after_the_run"]["recomputation"]["turned_links"], []
    for e in s["ends"]:
        if e["ladder"] in ("QB", "QZ"):
            q = sector_of(s, e)
            out.append([e["ladder"], f"{e['half_box']:g}", f"{e['spacing']:g}", begin(e), f"{e['jump']:.3f}", q["turned_links"], rec[key_of(e)], f"{e['radius']:.3f}", f"{e['off_plane']:.3f}"])
    return table(["Ladder", "Half-Box", "Spacing", "Start", "Largest Change Of An Entry Of M", "Links Turned By More Than 60°", "The Same, By The Recomputation", "Radius", "Off Its Plane"], out)


def sector_cells(q):
    a, b = q["center_smaller_lengths"]
    return [f"{q['mirror_x']:.1e}", f"{q['mirror_y']:.1e}", f"{q['both']:.1e}", f"{q['center_axis_tilt']:.1f}", f"{a:.3f}, {b:.3f}", f"{q['loop_normal_tilt']:.1f}"]


SECTOR_HEAD = ["Mirror x", "Mirror y", "Both", "Long Axis At The Center, Degrees Off z", "The Two Smaller Lengths There", "Normal Of The Loop, Degrees Off z"]


def verdict(q):
    if q["symmetric"]:
        return "symmetric"
    return "**outside**" + ("" if min(q["mirror_x"], q["mirror_y"]) >= SECTOR_CUT else ", one mirror kept")


def t_known(s):
    return table(["State Of M5.42", "Its Sector There", *SECTOR_HEAD, "Radius", "Off Its Plane"],
                 [[q["name"], q["sector_of_record"], *sector_cells(q), f"{q['radius']:.3f}", f"{q['off_plane']:.2f}"] for q in s["after_the_run"]["known"]])


def t_sector(s):
    return table(["Ladder", "Half-Box", "Spacing", "Start", *SECTOR_HEAD, "Sector"],
                 [[q["ladder"], f"{q['half_box']:g}", f"{q['spacing']:g}", begin(q), *sector_cells(q), verdict(q)] for q in s["after_the_run"]["ends"]])


def t_sector_stops(s):
    order = {n: i for i, n in enumerate(s["words"])}
    rows = sorted(s["after_the_run"]["stops"], key=lambda q: (order[q["ladder"]], -q["spacing"], q["half_box"], q["start"] != "seed", q["iteration"]))
    return table(["Ladder", "Half-Box", "Spacing", "Start", "Stop At", "Mirror x", "Mirror y", "Both", "Radius", "Second Method", "Gate", "Sector"],
                 [[q["ladder"], f"{q['half_box']:g}", f"{q['spacing']:g}", begin(q), q["iteration"], *(f"{q[k]:.1e}" for k in ("mirror_x", "mirror_y", "both")), f"{q['radius']:.3f}", f"{q['radius2']:.3f}",
                   f"{q['gmax_over_h3']:.1e}", verdict(q)] for q in rows])


def t_two_reads(s):
    """The mirrors of the ends and stops that the recomputation read for them, beside this script's."""
    a, out = s["after_the_run"], []
    for name, r in a["recomputation"]["mirrors"].items():
        row, stop = name.split()
        lad, hb, h, st = row.split("-")
        q = next(q for q in (a["ends"] if stop == "end" else a["stops"]) if (q["ladder"], f"hb{q['half_box']:g}", q["start"]) == (lad, hb, st) and f"h{q['spacing']:.3f}".replace(".", "") == h
                 and (stop == "end" or q["iteration"] == int(stop[1:])))
        out.append([lad, hb[2:], f"{q['spacing']:g}", "end" if stop == "end" else f"stop at {int(stop[1:])}", f"{q['mirror_x']:.1e}, {q['mirror_y']:.1e}", f"{r['mirror_x']:.1e}, {r['mirror_y']:.1e}",
                    f"{q['radius']:.3f}", f"{r['line_radius']:.3f} ({r['least']:.3f} to {r['largest']:.3f})"])
    return table(["Ladder", "Half-Box", "Spacing", "Field", "Mirrors x, y (This Script)", "Mirrors x, y (Recomputation)", "Radius (Reader)", "Radius Of The Line, Least To Largest (Recomputation)"], out)


def t_qc_stops(s):
    a, out = s["after_the_run"], []
    for q in sorted((q for q in a["stops"] if q["ladder"] == "QC" and q["symmetric"]), key=lambda q: (-q["spacing"], q["half_box"])):
        e = next(e for e in s["ends"] if key_of(e) == key_of(q))
        out.append([f"{q['half_box']:g}", f"{q['spacing']:g}", f"{q['iteration']}, a stop and not an end", f"{q['radius']:.3f}", f"{q['radius2']:.3f}", f"{a['recomputation']['mirrors'][q['name'] + ' s01000']['line_radius']:.3f}",
                    f"{q['U']:.6f}", f"{q['gmax_over_h3']:.1e}", f"{e['radius']:.3f}", f"{e['radius2']:.3f}", f"{e['U']:.6f}"])
    return table(["Half-Box", "Spacing", "Symmetric Stop, Iteration", "Its Radius", "Second Method", "Radius Of The Line (Recomputation)", "Its U", "Its Gate", "Radius Of The End, Outside The Sector", "Second Method Of The End",
                  "U Of The End"], out)


def t_steps(s):
    """The change of the radius from each box to the next, on the three ladders on which the rule returned SATURATES."""
    line, out = s["after_the_run"]["recomputation"]["line_radius"], []
    for n in ("QA", "QB", "QC"):
        e = coarse(s, n)
        for a, b in zip(e, e[1:]):
            f = [sector_of(s, q)["finer"]["radius"] for q in (a, b)]
            read = [a["half_box"], b["half_box"]] == s["words"][n]["half_boxes"]
            last = 5 - 100 * abs(b["radius"] / a["radius"] - 1), 5 - 100 * abs(b["radius2"] / a["radius2"] - 1)
            out.append([n, f"{a['half_box']:g} to {b['half_box']:g}", pc(b["radius"] / a["radius"] - 1, 2), pc(b["radius2"] / a["radius2"] - 1, 2), "{:.2f}, {:.2f}".format(*last) if read else "not read by the rule",
                        pc(f[1] / f[0] - 1, 2), pc(line[key_of(b)]["mean"] / line[key_of(a)]["mean"] - 1, 2), "yes" if all(sector_of(s, q)["symmetric"] for q in (a, b)) else "**no**"])
    return table(["Ladder", "Half-Boxes", "Reader, %", "Second Method, %", "Under The Bar Of 5 By, Points (Reader, Second)", "Finer Search After The Run, %", "Recomputation's Line, %", "Both Ends In The Symmetric Sector"], out)


def t_finer(s):
    line = s["after_the_run"]["recomputation"]["line_radius"]
    return table(["Ladder", "Half-Box", "Spacing", "Reader", "Second Method", "Finer Search After The Run (Its Spread)", "Recomputation's Line", "Least To Largest On The Line"],
                 [[e["ladder"], f"{e['half_box']:g}", f"{e['spacing']:g}", f"{e['radius']:.3f}", f"{e['radius2']:.3f}", "{radius:.3f} ({spread:.3f})".format(**sector_of(s, e)["finer"]), f"{line[key_of(e)]['mean']:.3f}",
                   "{least:.3f} to {largest:.3f}".format(**line[key_of(e)])] for e in s["ends"] if e["ladder"] != "QZ"])


def t_stops(s):
    out = []
    for r in s["rows"]:
        if r["ladder"] == "QZ":
            for q in r["stops"]:
                src = "stored, M5.42" if q["iteration"] <= r["continued_from_iteration"] else "this run"
                out.append([f"{r['half_box']:g}", f"{r['spacing']:g}", begin(r), q["iteration"], src, f"{q['U']:.6f}", f"{q['gmax_over_h3']:.1e}", "yes" if q["gmax_over_h3"] <= 1e-3 else "no"])
    key = lambda t: (-float(t[1]), float(t[0]), t[2] != "seed", t[3])  # noqa: E731
    return table(["Half-Box", "Spacing", "Start", "Iteration", "From", "U", "Gate", "Gate Under 1e-3"], sorted(out, key=key))


def t_withheld(s):
    out = []
    for r in sorted((r for r in s["rows"] if r["ladder"] == "QZ" and not r["converged"]), key=lambda r: (-r["spacing"], r["half_box"], r["start"] != "seed")):
        d = r["change_from_the_stop_before"]["drift"]
        out.append([f"{r['half_box']:g}", f"{r['spacing']:g}", begin(r), f"{r['stops'][-1]['gmax_over_h3']:.1e}", "yes" if r["gate_met"] else "no", f"{d['U']:.1e}", f"{d['I']:.1e}"])
    return table(["Half-Box", "Spacing", "Start", "Gate At The Cap (Bar 1e-3)", "Gate Met", "Change Of U Since Iteration 10 000 (Bar 1e-3)", "Change Of The Inertia (Bar 1e-3)"], out)


def t_cq1(s):
    c = s["controls"]["CQ1"]
    return table(["Input", "L₁", "U", "U Less The Stored End's", "Loops", "Radius", "Second Method", "Iterations", "U Agrees", "Radius Agrees"],
                 [[n, f"{q['L1']:g}", f"{q['U']:.6f}", f"{q['U_minus_stored']:.1e}", q["loops"], f"{q['radius']:.3f}", f"{q['radius2']:.3f}", q["iterations"], "yes" if q["U_agrees"] else "no",
                   "yes" if q["radius_agrees"] else "no"] for n, q in (("the control", c["numbers"]), ("the other input", c["other_input"]))])


def t_cq2(s):
    return table(["Spacing", "Radius Made", "Normal", "Loops", "Radius Read", "Off By", "Bar (h / 2)", "Second Method"],
                 [[f"{r['spacing']:g}", f"{r['R0']:g}", "z" if r["normal"] == [0, 0, 1] else "(1, -1, 0)", r["loops"], f"{r['radius']:.3f}", f"{abs(r['radius'] - r['R0']):.3f}", f"{r['spacing'] / 2:g}",
                   f"{r['radius2']:.3f}"] for r in s["controls"]["CQ2"]["numbers"]])


def t_cq3(s):
    c = s["controls"]["CQ3"]
    return table(["Input", "Radii (Reader)", "Radii (Second)", "Change Of The Radius, % (Reader, Second)", "Change Of R / H, % (Reader, Second)", "The Rule"],
                 [[n, "{:.3f}, {:.3f}".format(*q["radii"]), "{:.3f}, {:.3f}".format(*q["radii2"]), f"{pc(q['changes']['reader']['radius'])}, {pc(q['changes']['second']['radius'])}",
                   f"{pc(q['changes']['reader']['share'])}, {pc(q['changes']['second']['share'])}", q["rule"]]
                  for n, q in (("L₁ = 0.3, half-boxes 12 and 18", c["numbers"]), ("the base states, half-boxes 8 and 10", c["other_input"]))])


def t_cq4(s):
    out = []
    for n in s["words"]:
        r = [q for q in s["controls"]["CQ4"]["numbers"] if q["ladder"] == n]
        out.append([n, len(r), sum(q["ok"] for q in r), ", ".join(f"{q['cube']['half_width']:g} in {q['half_box']:g}" + (" (h = 0.25)" if q["spacing"] == 0.25 else "") for q in r
                                                               if n != "QZ" or q["start"] == "seed" or q["half_box"] == 6.0 and q["spacing"] == 0.25),
                    "yes" if s["controls_met"]["CQ4:" + n] else "no"])
    return table(["Ladder", "Ends Read", "Ends That Read 1", "Half-Width Of The Cube In The Half-Box", "Met"], out)


def t_cq5(s):
    return table(["Ladder", "Half-Box", "Start Of The Coarser Row", "Radius, Coarser", "Radius, Finer", "Apart, %", "Apart By The Second Method, %", "Ends Not CONVERGED", "Pair Met"],
                 [[r["ladder"], f"{r['half_box']:g}", begin(r), f"{r['radius']:.3f}", f"{r['radius_fine']:.3f}", f"{100 * r['apart']:.2f}", f"{100 * r['apart_second_method']:.2f}",
                   ", ".join(sorted(o.split(":")[0] for o in r["objections"] if "not CONVERGED" in o)) or "none", "yes" if r["ok"] else "no"] for r in s["controls"]["CQ5"]["numbers"]])


def t_against(s):
    """At delta = 0.3 and spacing 0.375, box by box: the ends in the symmetric sector, and those outside it named."""
    at = {(e["ladder"], e["half_box"]): f"{e['radius']:.3f}" if sector_of(s, e)["symmetric"] else f"outside the sector ({e['radius']:.3f})" for n in ("QC", "QB", "QD", "QE") for e in coarse(s, n)}
    return table(["Half-Box", "L₁ = 0.01 (QC)", "L₁ = 0.03 (QB)", "L₁ = 0.1 (QD)", "L₁ = 0.3 (QE)"],
                 [[f"{b:g}", *(at.get((n, b), "not run") for n in ("QC", "QB", "QD", "QE"))] for b in (6.0, 9.0, 12.0, 18.0, 27.0)])


def t_a3(s):
    return table(["Ladder", "Half-Box", "Spacing", "Start", "M = U₂ + U₄ + U_V", "U₂", "U₄", "U_V", "SMOOTH", "CONVERGED", "Radius Given", "Printed As M By A3"],
                 [[e["ladder"], f"{e['half_box']:g}", f"{e['spacing']:g}", begin(e), f"{e['U']:.6f}", f"{e['U2']:.6f}", f"{e['U4']:.6f}", f"{e['UV']:.6f}", *("yes" if e[k] else "no" for k in
                   ("smooth", "converged", "radius_given")), "yes" if (e["smooth"] and e["converged"] if e["ladder"] == "QB" else e["radius_given"]) else "no"] for e in s["a3_charge_energy"]])


def t_sizes(s):
    out = [[n, q["nodes"] or "stored fields", f"{q['at_cap']:.3e}" if q["at_cap"] else "none", f"{q['as_run']:.3e}" if q["as_run"] else "none", f"`--one {n}`"] for n, q in s["control_sizes"].items()]
    order = {n: i for i, n in enumerate(s["words"])}
    rows = sorted(s["rows"], key=lambda r: (order[r["ladder"]], -r["spacing"], r["half_box"], r["start"] != "seed"))
    out += [[r["name"], r["nodes"], f"{r['node_evaluations_at_cap']:.3e}", f"{r['node_evaluations_as_run']:.3e}", f"`--one {r['name']}`"] for r in rows]
    cap = sum(q["at_cap"] for q in s["control_sizes"].values()) + sum(r["node_evaluations_at_cap"] for r in rows)
    run = sum(q["as_run"] for q in s["control_sizes"].values()) + sum(r["node_evaluations_as_run"] for r in rows)
    return table(["Item", "Nodes Per Side", "At Its Cap", "As Run", "Command"], out + [["the whole of part Q", "", f"{cap:.3e}", f"{run:.3e}", ""]])


def t_map(_):
    """The equation-to-code map, with the line of each function in the tracked scripts."""
    lines = {}
    for f in SCRIPTS:
        for node in ast.walk(ast.parse((HERE / f).read_text())):
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                lines.setdefault((f, node.name), node.lineno)
    q, e, r, lo, dg = SCRIPTS
    rows = [("U₂, U₄, U_V and the gradient of U", e, ["kernel", "Model"]), ("the seed and the frame on the faces", e, ["vacuum_frame", "Model"]),
            ("the descent, its stops, CONVERGED", r, ["run_path"]), ("SMOOTH", r, ["reads"]), ("the optimizer's loop and its memory", q, ["Descent", "relax"]),
            ("the list of rows, the continued rows", q, ["catalog", "stored_stop", "run_row"]), ("pierced plaquettes, the loop, R", lo, ["pierced_plaquettes", "group", "loop_stats"]),
            ("the second method", lo, ["second_method"]), ("the whole turn on a surface", dg, ["Surface"]), ("the box surface, the largest cube", q, ["whole_turn", "cube_read"]),
            ("the rates under a dilation", q, ["dilation_rates"]), ("the largest change between neighbors", q, ["largest_jump"]), ("what lets a radius go to a word", q, ["objections", "qz_gives_radius", "qz_objections"]),
            ("SATURATES, SCALES WITH THE BOX, NEITHER", q, ["changes", "rule", "ladder_word"]), ("CQ1, CQ2, CQ3", q, ["control_cq1", "control_cq2", "control_cq3"]), ("CQ4, CQ5", q, ["read_cq4", "read_cq5"]),
            ("the ring without a whole turn", q, ["ring_solid_angle", "line_lengths", "neutral_ring"]), ("M of A3", q, ["charge_energy"])]
    return table(["Term Or Read", "Script", "Function (Line Anchor)"],
                 [[a, f"[`{f}`](../scripts/{f})", ", ".join(f"[`{n}`](../scripts/{f}#L{lines[(f, n)]})" for n in names)] for a, f, names in rows])


TABLES = dict(words=t_words, radii=t_radii, grid=t_grid, ends=t_ends, terms=t_terms, known=t_known, sector=t_sector, sector_stops=t_sector_stops, two_reads=t_two_reads, qc_stops=t_qc_stops, steps=t_steps, finer=t_finer, jump=t_jump, stops=t_stops, withheld=t_withheld, cq1=t_cq1, cq2=t_cq2, cq3=t_cq3, cq4=t_cq4, cq5=t_cq5, against=t_against,
              a3=t_a3, sizes=t_sizes, map=t_map)


# ------------------------------------------------------------------------------------------------ the figures

SURFACE, INK, MUTED, GRID = "#ffffff", "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
NAMES = dict(QA="QA: δ = 0.05, L₁ = 0.03", QB="QB: δ = 0.3, L₁ = 0.03", QC="QC: δ = 0.3, L₁ = 0.01", QD="QD: δ = 0.3, L₁ = 0.1", QE="QE: δ = 0.3, L₁ = 0.3", QZ="QZ: δ = 0.3, L₁ = 0")


def pyplot(kdir):
    os.environ.setdefault("MPLCONFIGDIR", str(kdir / "cache" / "mpl"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID, "axes.titlesize": 10, "axes.titlelocation": "left",
                         "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True, "figure.facecolor": SURFACE})
    return plt


def figure_radius(s, plt, out):
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig, axes = plt.subplots(2, 3, figsize=(11, 7.3), constrained_layout=True)
    for ax, n in zip(axes.flat, NAMES):
        ends = [e for e in s["ends"] if e["ladder"] == n]
        a, b = s["words"][n]["half_boxes"]
        for st, col in (("seed", BLUE), ("fromQB", AQUA)):
            for fine in (False, True):
                e = [q for q in ends if q["start"] == st and (q["spacing"] == 0.25) == fine]
                if not e:
                    continue
                c = ORANGE if fine else col
                x = [q["half_box"] for q in e]
                ax.plot(x, [q["radius"] for q in e], "-", color=c, lw=2, zorder=3)
                for q in e:
                    ax.plot(q["half_box"], q["radius"], "o" if sector_of(s, q)["symmetric"] else "s", ms=8, mfc=c if q["converged"] else SURFACE, mec=c, mew=2, zorder=4)
                    ax.plot(q["half_box"], q["radius2"], "_", ms=17, mec=INK, mew=1.4, zorder=5)
                if not fine:
                    r = next(q["radius"] for q in e if q["half_box"] == a)
                    ax.fill_between([a, b], [0.95 * r] * 2, [1.05 * r] * 2, color=c, alpha=0.12, lw=0, zorder=1)
        if n == "QC":
            for q in s["after_the_run"]["stops"]:
                if q["ladder"] == "QC" and q["symmetric"] and q["spacing"] == 0.375:
                    ax.plot(q["half_box"], q["radius"], "D", ms=6, mfc=SURFACE, mec=INK, mew=1.4, zorder=6)
        word = s["words"][n]["word"]
        ax.set_title(f"{NAMES[n]}\n" + ("no word" if not word else word if stands(s, n) == "yes" else f"{word} returned; does not stand"))
        ax.set_ylim(0, 1.18 * max(q["radius"] for q in ends))
        ax.set_xlim(0, 28.5)
        ticks = [0, 6, 9, 12, 18, 27] if n != "QA" else [0, 8, 10, 15, 22.5]
        ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
        ax.set_xlabel("half-box")
        ax.set_ylabel("radius of the loop")
    key = [Line2D([], [], color=BLUE, marker="o", ms=8, lw=2, label="from the seed, coarser spacing"), Line2D([], [], color=ORANGE, marker="o", ms=8, lw=2, label="from the seed, spacing 0.25"),
           Line2D([], [], color=AQUA, marker="o", ms=8, lw=2, label="from the end of QB (QZ only)"), Line2D([], [], color=INK, marker="_", ms=15, mew=1.4, lw=0, label="second method"),
           Line2D([], [], color=MUTED, marker="o", mfc=SURFACE, mew=2, ms=8, lw=0, label="open: not CONVERGED"), Line2D([], [], color=MUTED, marker="s", ms=8, lw=0, label="square: outside the symmetric sector"),
           Line2D([], [], color=INK, marker="D", mfc=SURFACE, mew=1.4, ms=6, lw=0, label="QC: symmetric stop at iteration 1000"), Patch(color=BLUE, alpha=0.15, label="within 5 percent of the smaller box of the word")]
    fig.legend(handles=key, loc="outside lower center", ncols=3, frameon=False)
    fig.savefig(out / "m5_78_q_radius.png", dpi=130)
    plt.close(fig)


def figure_terms(s, plt, out):
    from matplotlib.lines import Line2D
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.6), constrained_layout=True)
    names = (("U2", BLUE, "quadratic gradient term"), ("U4", ORANGE, "curvature term"), ("UV", AQUA, "potential of the lengths"))
    for ax, n in zip(axes.flat, NAMES):
        for st, ls in (("seed", "-"), ("fromQB", ":")):
            e = [q for q in coarse(s, n) if q["start"] == st]
            for k, c, _ in names:
                if e and not (n == "QZ" and k == "U2"):
                    ax.plot([q["half_box"] for q in e], [q[k] for q in e], ls, marker="o", ms=6 if st == "seed" else 7, mfc=c if st == "seed" else SURFACE, mec=c, color=c, lw=2)
        ax.set_title(NAMES[n])
        ax.set_ylim(0)
        ax.set_xlim(0, 28.5)
        ticks = [0, 6, 9, 12, 18, 27] if n != "QA" else [0, 8, 10, 15, 22.5]
        ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
        ax.set_xlabel("half-box")
        ax.set_ylabel("energy (each panel its own scale)")
    key = [Line2D([], [], color=c, marker="o", ms=6, lw=2, label=t) for _, c, t in names] + [Line2D([], [], color=MUTED, ls=":", marker="o", mfc=SURFACE, ms=7, lw=2, label="QZ from the end of QB")]
    fig.legend(handles=key, loc="outside lower center", ncols=4, frameon=False)
    fig.savefig(out / "m5_78_q_terms.png", dpi=130)
    plt.close(fig)


def figure_sections(s, plt, kdir, out):
    """QB and QZ (from the end of QB) on half-box 9, spacing 0.375: both ends CONVERGED. The plane y = 0.375, which holds
    one of the two nodes of the largest change of the end of QZ."""
    import numpy as np
    from matplotlib.colors import LinearSegmentedColormap
    os.environ.setdefault("NUMBA_CACHE_DIR", str(kdir / "cache" / "numba"))
    sys.path.insert(0, str(HERE))
    import m5_42_eq42 as Q
    import m5_44_loops as LP
    ramp = LinearSegmentedColormap.from_list("blue", ["#0e3d7e", "#257de0", "#84b9f3", "#f4f9ff"])
    heat = LinearSegmentedColormap.from_list("orange", ["#ffffff", "#f9b48f", "#f47230", "#9c3b0d"])
    pick = {e["start"] + e["ladder"]: e for e in s["ends"] if e["half_box"] == 9.0 and e["spacing"] == 0.375 and e["ladder"] in ("QB", "QZ")}
    x = np.linspace(-9, 9, 49)
    c = len(x) // 2 + 1

    def field(e):
        with np.load(kdir / "states" / e["file"], allow_pickle=False) as z:
            return z["m6"]

    seed, qb, qz = Q.Model(49, 9.0, 0.3, 0.03).seed6(), field(pick["seedQB"]), field(pick["fromQBQZ"])
    fig, axes = plt.subplots(2, 3, figsize=(11, 8.6), constrained_layout=True)
    panels = (("QB: the seed", seed, "QB: the end", qb), ("QZ: the start, the end of QB", qb, "QZ: the end", qz))
    for row, (ta, a, tb, b) in zip(axes, panels):
        for ax, t, m in ((row[0], ta, a), (row[1], tb, b)):
            w, v = np.linalg.eigh(m[:, c][..., LP.IDX])
            im = ax.pcolormesh(x, x, (w[..., 2] - w[..., 1]).T, cmap=ramp, vmin=0, vmax=0.7, shading="nearest", rasterized=True)
            n = v[..., 2]
            X, Z = np.meshgrid(x, x, indexing="ij")
            k = slice(None, None, 2)
            ax.quiver(X[k, k], Z[k, k], n[k, k, 0], n[k, k, 2], pivot="mid", headwidth=0, headlength=0, headaxislength=0, scale=26, width=0.004, color=INK)
            P, _ = LP.pierced_plaquettes(m, x)
            near = P[np.abs(P[:, 1] - x[c]) <= 0.2]
            ax.plot(near[:, 0], near[:, 2], "o", ms=8, mfc=ORANGE, mec=SURFACE, mew=1.5)
            ax.set_title(t)
        jump = np.zeros((49, 49))
        for axis in range(3):
            d = np.abs(np.diff(b, axis=axis)).max(-1)
            for side in (0, 1):
                pad = [(0, 0)] * 3
                pad[axis] = (side, 1 - side)
                jump = np.maximum(jump, np.pad(d, pad)[:, c])
        im2 = row[2].pcolormesh(x, x, jump.T, cmap=heat, vmin=0, vmax=0.9, shading="nearest", rasterized=True)
        row[2].set_title(tb + ", change to a neighbor")
    for ax in axes.flat:
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_xlabel("x")
        ax.set_ylabel("z")
    fig.colorbar(im, ax=axes[:, :2], location="bottom", shrink=0.6, aspect=36, label="gap of the two larger lengths")
    fig.colorbar(im2, ax=axes[:, 2], location="bottom", shrink=0.95, label="largest change of an entry of M")
    fig.savefig(out / "m5_78_q_sections.png", dpi=84)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kdir", type=Path, default=KDEF, help="the run folder")
    ap.add_argument("--summary", type=Path)
    ap.add_argument("--tables", type=Path)
    ap.add_argument("--figures", type=Path)
    ap.add_argument("--check", type=Path)
    a = ap.parse_args()
    if a.summary:
        a.summary.write_text(json.dumps(build_summary(a.kdir), indent=2, sort_keys=True, ensure_ascii=False) + "\n")
    s = json.loads((a.summary or SUMMARY).read_text())
    s["words"] = {n: s["words"][n] for n in NAMES}
    s["ends"].sort(key=lambda e: (list(NAMES).index(e["ladder"]), -e["spacing"], e["half_box"], e["start"] != "seed"))
    if a.tables:
        a.tables.write_text("\n".join(line for n, f in TABLES.items() for line in [f"## {n}", "", *f(s), ""]) )
    if a.figures:
        plt = pyplot(a.kdir)
        figure_radius(s, plt, a.figures)
        figure_terms(s, plt, a.figures)
        figure_sections(s, plt, a.kdir, a.figures)
    if a.check:
        page = a.check.read_text()
        bad = [n for n, f in TABLES.items() if "\n".join(f(s)) not in page]
        print("tables of the page equal to the summary:", len(TABLES) - len(bad), "of", len(TABLES), bad or "")
        sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
