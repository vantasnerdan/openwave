"""M5.65, part N, the report: a reader of the result files of m5_65_n_run.py. It gives no word and changes none, evolves
nothing and evaluates no energy. It copies the words, the numbers and the prints into the tracked summary, draws the
figures from the recorded reads, energies and stored fields, and fills the tables and the numbers of the findings page.

WHAT IT FORMS FROM THE RECORDED NUMBERS (arithmetic, no word depends on it)
    c(t) = (E(t) - E(0)) / E(0) at every step                                           energy_change
        its value at the end of a pilot's leg (t = 3), at t_g and at the last step, its first passage of 1e-3
    the factor between the changes of a leg at two steps                                 pilot_factors
    node-evaluations of an item: 4 x nodes x steps (four evaluations per step)           costs
    the largest change of an entry of M between two neighboring nodes, at the stored times    neighbors
    the plaquettes around which the middle axis comes back reversed, at the stored times      middle_axis
    the least printed resolution and the reads that have none                                least_resolution
    the count of lines for other limits of plaquettes than the 8 of P7, from the set sizes    other_limits
    in a figure, the long axis n (eigenvector of the largest eigenvalue) and the gap
        l_max - l_mid on the grid plane nearest to the ring's axis or plane              section

MODES (DIR is the run folder of part N; paths default to this script's own folder)
    python -I -B m5_65_n_report.py --run-dir DIR --summary              writes ../data/m5_65_n_summary.json
    python -I -B m5_65_n_report.py --run-dir DIR --figures              writes ../plots/m5_65_n_*.png
    python -I -B m5_65_n_report.py --fill TEMPLATE --out PAGE           the page from its template and the summary
In a template {{table:NAME}} is a table of this script, {{line:SCRIPT:FUNCTION}} a link to a function, and {{A/B/C|F}} the
number at that place of the summary in the format F.
"""

import argparse
import ast
import hashlib
import json
import os
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
RDIR = HERE.parent
SUMMARY = RDIR / "data" / "m5_65_n_summary.json"
RUN = "m5_65_n_run.py"
REST = ["NR-30", "NR-30-D", "NR-30-B", "NR-30-F", "NR-30-L", "NR-45"]
ROWS = REST + ["ND-2"]
DROP = ("second", "power", "traceback")   # the beginnings of the keys that hold machine facts
BAR = 1e-3


def load(p):
    return json.loads(Path(p).read_text())


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items() if not k.startswith(DROP)}
    return [clean(v) for v in o] if isinstance(o, list) else o


# ----------------------------------------------------------------------------- the tracked summary

def energy_change(run, name):
    """c(t) at every step of a row, from its recorded series."""
    import numpy as np

    with np.load(run / "states" / name / f"{name}.series.npz", allow_pickle=False) as z:
        S = z["series"]
    return S[:, 0], (S[:, 1] - S[0, 1]) / S[0, 1]


def at(t, c, when):
    return None if when is None else float(c[int(abs(t - when).argmin())])


def neighbors(run, name):
    """The largest change of an entry of M between neighboring nodes, at every stored time of a row (added by the report;
    not a read of the plan)."""
    import numpy as np

    out = []
    for f in sorted((run / "states" / name).glob(f"{name}.field_t*.npz")):
        with np.load(f, allow_pickle=False) as z:
            out.append(dict(t=float(z["t"]), change=max(float(abs(np.diff(z["m6"], axis=a)).max()) for a in range(3))))
    return out


def middle_axis(run, name):
    """Stored times: the plaquettes whose four corner products of the middle axis multiply to a negative sign, a product of
    zero taken as positive; how many of them have an edge at a right angle (the two axes orthogonal to 1e-9, where the
    sign, and so the reversal, is not defined); the largest connected set; the least l2 - l3. Not a read of the plan."""
    import numpy as np

    sys.path.insert(0, str(HERE))
    import m5_44_loops as L

    out = []
    for f in sorted((run / "states" / name).glob(f"{name}.field_t*.npz")):
        with np.load(f, allow_pickle=False) as z:
            t, x, m6 = float(z["t"]), z["x"], z["m6"]
        w, v = np.linalg.eigh(m6[..., L.IDX])
        X, pts, right = np.stack(np.meshgrid(x, x, x, indexing="ij"), -1), [], 0
        for a, b in ((0, 1), (0, 2), (1, 2)):
            def corner(arr, da, db):
                sl = [slice(None)] * 3
                sl[a], sl[b] = slice(da, arr.shape[a] - 1 + da), slice(db, arr.shape[b] - 1 + db)
                return arr[tuple(sl)]
            c = [corner(v[..., 1], *d) for d in ((0, 0), (1, 0), (1, 1), (0, 1))]
            dots = np.stack([(c[i] * c[(i + 1) % 4]).sum(-1) for i in range(4)])
            hit = np.where(dots < 0, -1, 1).prod(0) < 0
            pts.append(((corner(X, 0, 0) + corner(X, 1, 1)) / 2)[hit])
            right += int((abs(dots).min(0)[hit] < 1e-9).sum())
        P = np.concatenate(pts)
        out.append(dict(t=t, plaquettes=len(P), with_an_edge_at_a_right_angle=right, least_gap_of_the_two_shorter=float((w[..., 1] - w[..., 0]).min()),
                        largest_set=int(np.bincount(L.group(P, x[1] - x[0])).max()) if len(P) else 0,
                        largest_xy_or_yz_entry=float(max(abs(m6[..., 1]).max(), abs(m6[..., 4]).max()))))
    return out


def least_resolution(r):
    """The least printed resolution of the largest line, the first read under one spacing, and the reads without a value:
    where the radius changed by 1 or more per unit time, gamma does not exist."""
    q = [z for z in r["resolution"] if z["line"] == 0]
    has = [z for z in q if z["spacings"] is not None]
    low = min(has, key=lambda z: z["spacings"])
    return dict(least=low["spacings"], at=low["t"], first_under_1=next((z["t"] for z in has if z["spacings"] < 1), None),
                without_a_value=[dict(t=z["t"], rate=z["rate"]) for z in q if z["spacings"] is None])


def other_limits(r):
    """At each read up to the first without a set: the lines there would be for a limit of 8, 13 and 20 plaquettes, from the
    recorded sizes; for 4 only the bounds, since the size of a set of fewer than 8 was not recorded."""
    out = []
    for q in r["lines"]:
        if q["counts"] or q["fragments"]:
            out.append(dict(t=q["t"], sizes=q["counts"], sets_under_8=q["fragments"], limit_4=[len(q["counts"]), len(q["counts"]) + q["fragments"]],
                            **{f"limit_{k}": sum(c >= k for c in q["counts"]) for k in (8, 13, 20)}))
    return out


def costs(items):
    """Node-evaluations of the items as run, and at the smallest step of the pilots."""
    def nodes(s):
        return int(round(2 * s["H"] / s["h"])) + 1

    out = {}
    for n, d in items.items():
        s, r = d["spec"], d["result"]
        N = nodes(s)
        if s["kind"] == "row":
            run_, cap = 4 * N ** 3 * r["steps"], 4 * N ** 3 * int(round(s["t_end"] / (0.0025 if s["half_step"] else 0.005)))
        elif s["kind"] == "pilot":
            grid = {"NR-30": 81}
            run_ = cap = sum(4 * grid.get(q["row"], 101) ** 3 * int(round(s["t_end"] / q["step"])) for q in r["legs"])
        elif s["what"] == "stepper":
            run_ = cap = 4 * N ** 3 * (2 * sum(q["steps"] for q in r["e1"]) + int(round(s["vacuum_length"] / s["vacuum"]["dt"])))
        elif s["what"] == "quiet":
            run_, cap = (2 * 4 * N ** 3 * int(round(s["t_end"] / k)) for k in (r["step"], 0.005))
        else:
            run_ = cap = 2 * N ** 3
        out[n] = dict(kind=s["kind"], nodes=N, as_run=run_, at_the_cap=cap)
    return out


def build(run):
    s = load(run / "summary.json")
    items = {p.stem: load(p) for p in sorted((run / "items").glob("*.json"))}
    frozen = run / "scripts_frozen"
    if sha(frozen / RUN) != sha(HERE / RUN) or (frozen / "IDENTITY").read_text().split()[0] != s["identity"]:
        raise SystemExit("the tracked script of the run is not the frozen one")
    s["controls"]["CN1"]["result"]["e1"] = items["CN1"]["result"]["e1"]
    for n in ("CN3", "CN3b", "CN4"):
        s["controls"][n]["result"]["lines_read"] = [dict(radius=q["radius"], count=q["count"], center=q["center"], number=q["whole"]["number"])
                                                    for q in items[n]["result"]["read"]["lines"]]
    for n, r in s["rows"].items():
        t, c = energy_change(run, n)
        over = abs(c) > BAR
        r["energy_change"] = dict(at_t_3=at(t, c, 3.0), at_t_g=at(t, c, r["t_g"]), at_the_end=float(c[-1]), largest_rise=float(c.max()),
                                  first_time_over_the_bar=float(t[int(over.argmax())]) if over.any() else None, t_end=float(t[-1]))
        r["spec"] = items[n]["spec"]
        r["largest_change_between_neighbors"] = neighbors(run, n)
        for q, z in zip(r["lines"], items[n]["result"]["reads"]):
            q["counts"] = [ln["count"] for ln in z["lines"]]
        r["middle_axis"] = middle_axis(run, n)
        r["least_resolution_of_the_largest_line"] = least_resolution(r)
        r["lines_for_other_limits"] = other_limits(r)
        r["reads_with_more_than_one_line"] = [q for q in r["lines"] if q["count"] > 1]
    for g in s["pilot_legs"].values():
        q = [g["records"][k]["drift"] for k in ("0.02", "0.01", "0.005")]
        g["factors_between_steps"] = [q[0] / q[1], q[1] / q[2]]
        g["smallest_over_the_bar"] = q[2] / g["bar"]
    s["costs"] = costs(items)
    s["cost_total_as_run"] = sum(q["as_run"] for q in s["costs"].values())
    s["scripts"] = {p.name: sha(p) for p in sorted(frozen.glob("*.py"))}
    s["step_ratio"] = dict(NR_30_over_NR_30_D=s["rows"]["NR-30"]["drift"] / s["rows"]["NR-30-D"]["drift"])
    text = json.dumps(clean(s), indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    if re.search(r'"/[A-Za-z]', text):
        raise SystemExit("the summary holds an absolute path")
    SUMMARY.write_text(text)
    print(SUMMARY.name, len(text))


# ----------------------------------------------------------------------------- the figures

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
HUES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
STYLE = {"NR-30": (HUES[0], 5.0, "-"), "NR-30-D": (HUES[1], 2.6, "-"), "NR-30-B": (HUES[2], 1.6, (0, (4, 3))), "NR-30-F": (HUES[3], 1.8, "-"),
         "NR-30-L": (HUES[4], 1.8, "-"), "NR-45": (HUES[0], 2.0, "-"), "ND-2": (HUES[1], 2.0, "-")}
WHAT = {"NR-30": "NR-30", "NR-30-D": "NR-30-D, half the step", "NR-30-B": "NR-30-B, larger box", "NR-30-F": "NR-30-F, finer spacing",
        "NR-30-L": "NR-30-L, turned seed", "NR-45": "NR-45, at rest", "ND-2": "ND-2, driven"}


def plotting(run):
    os.environ["MPLCONFIGDIR"] = str(run / "cache" / "mpl")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                         "axes.titlesize": 9.5, "axes.titlecolor": INK, "legend.frameon": False, "legend.fontsize": 8, "axes.grid": True,
                         "grid.color": GRID, "grid.linewidth": 0.7, "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False})
    return plt


def two_panels(plt, title):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.1), constrained_layout=True)
    fig.suptitle(title, fontsize=10.5, x=0.01, ha="left")
    ax[0].set_title("Rows of radius 3 at rest", loc="left")
    ax[1].set_title("Rows of radius 4.5", loc="left")
    for a in ax:
        a.set_xlabel("t")
    return fig, ax


def fig_radius(plt, s, out):
    fig, ax = two_panels(plt, "Radius of the largest line at each read; the curve ends at the last read that had a line")
    for n in ROWS:
        col, lw, ls = STYLE[n]
        a = ax[0] if n.startswith("NR-30") else ax[1]
        q = [z for z in s["rows"][n]["lines"] if z["count"]]
        a.plot([z["t"] for z in q], [z["radii"][0] for z in q], color=col, lw=lw, ls=ls, label=WHAT[n], solid_capstyle="round")
        g = s["rows"][n]["t_g"]
        a.plot([g], [0], "o", ms=6, color=col, mec="white", mew=1, clip_on=False, zorder=5)
        small = [(z["t"], r) for z in q for r in z["radii"][1:]]
        if small:
            a.plot(*zip(*small), "D", ms=5, mfc="white", mec=col, mew=1.4, label="ND-2, the other sets of 8 or more")
    ax[0].annotate("no line from t = 3.25 on\nin all five rows", (3.25, 0), (3.6, 0.75), color=INK2, fontsize=8, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax[0].set_xlim(0, 6)
    ax[1].set_xlim(0, 9)
    for a, top in zip(ax, (3.4, 5.0)):
        a.set_ylim(0, top)
        a.set_ylabel("radius")
        a.legend(loc="upper right")
    fig.savefig(out / "m5_65_n_radius.png", dpi=130)
    plt.close(fig)


def fig_energy(plt, s, run, out):
    fig, ax = two_panels(plt, "Energy change |E(t) - E(0)| / E(0) at every step; the dot is the time from which no line was left")
    for n in ROWS:
        col, lw, ls = STYLE[n]
        a = ax[0] if n.startswith("NR-30") else ax[1]
        t, c = energy_change(run, n)
        k = max(1, len(t) // 600)
        a.semilogy(t[1:][::k], abs(c[1:][::k]).clip(1e-12), color=col, lw=min(lw, 3.4), ls=ls, label=WHAT[n])
        g = s["rows"][n]["t_g"]
        a.plot([g], [abs(at(t, c, g))], "o", ms=6.5, color=col, mec="white", mew=1, zorder=5)
    for a in ax:
        a.axhline(BAR, color=INK, lw=1.2, ls=(0, (5, 3)))
        a.text(0.1, BAR * 1.25, "the bar of P7, 1e-3", fontsize=8, color=INK)
        a.set_ylim(1e-10, 3e-2)
        a.set_ylabel("energy change over E(0)")
        a.legend(loc="lower right")
    fig.savefig(out / "m5_65_n_energy.png", dpi=130)
    plt.close(fig)


def fig_terms(plt, s, out):
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.9), constrained_layout=True)
    fig.suptitle("The terms of the energy at each read", fontsize=10.5, x=0.01, ha="left")
    names = (("T", "T, motion"), ("U2", "U2, quadratic"), ("U4", "U4, curvature"), ("UV", "UV, potential"))
    for a, n in zip(ax, ("NR-30", "ND-2")):
        e = s["rows"][n]["energies"]
        for (k, lab), col in zip(names, HUES):
            a.plot([q["t"] for q in e], [q[k] for q in e], color=col, lw=2, label=lab)
        a.axvline(s["rows"][n]["t_g"], color=INK2, lw=1, ls=(0, (4, 3)))
        a.set_title(f"{WHAT[n]}; the dashed line is t_g", loc="left")
        a.set_xlabel("t")
        a.set_ylabel("energy")
        a.set_ylim(0)
        a.legend(loc="upper right", ncols=2)
    fig.savefig(out / "m5_65_n_terms.png", dpi=130)
    plt.close(fig)


def section(f, axis, where):
    """(x, gap l_max - l_mid, the long axis n) on the grid plane of `axis` nearest to `where`."""
    import numpy as np

    with np.load(f, allow_pickle=False) as z:
        x, m6 = z["x"], z["m6"]
    k = int(abs(x - where).argmin())
    p = np.take(m6, k, axis=axis)
    w, v = np.linalg.eigh(p[..., np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]])])
    return x, w[..., 2] - w[..., 1], v[..., :, 2], x[k]


def fig_sections(plt, run, out, name, times, planes, half):
    import numpy as np
    from matplotlib.collections import LineCollection

    fig, ax = plt.subplots(len(planes), len(times), figsize=(2.15 * len(times) + 0.7, 2.35 * len(planes) + 0.55), constrained_layout=True, squeeze=False)
    for i, (axis, where, (a, b), lab) in enumerate(planes):
        for j, t in enumerate(times):
            x, gap, n, at_ = section(run / "states" / name / f"{name}.field_t{t:05.2f}.npz", axis, where)
            q = ax[i, j]
            im = q.pcolormesh(x, x, gap.T, cmap="Blues_r", vmin=0.0, vmax=0.8, shading="nearest", snap=True, rasterized=True)
            pick = np.flatnonzero(abs(x) <= half)[::3]
            P, R = np.meshgrid(x[pick], x[pick], indexing="ij")
            d = n[np.ix_(pick, pick)]
            L = 0.4
            seg = np.stack([np.stack([P - L * d[..., a], R - L * d[..., b]], -1), np.stack([P + L * d[..., a], R + L * d[..., b]], -1)], -2).reshape(-1, 2, 2)
            q.add_collection(LineCollection(seg, colors=INK, linewidths=0.7))
            q.set(xlim=(-half, half), ylim=(-half, half), aspect="equal")
            q.grid(False)
            q.tick_params(labelsize=7)
            if i == 0:
                q.set_title(f"t = {t:g}", loc="left")
            if j == 0:
                q.set_ylabel(f"{'xyz'[b]}   (plane {lab} = {at_:.1f})", fontsize=8)
            q.set_xlabel("xyz"[a], fontsize=8, labelpad=1)
    cb = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.01)
    cb.set_label("gap of the two larger lengths (dark: the core)", fontsize=8, color=INK2)
    cb.outline.set_visible(False)
    fig.suptitle(f"{WHAT[name]}: the long axis (bars, projected on the plane) and the gap", fontsize=10, x=0.01, ha="left")
    f = out / f"m5_65_n_sections_{name.lower().replace('-', '')}.png"
    fig.savefig(f, dpi=110)
    from PIL import Image

    Image.open(f).convert("RGB").quantize(128, dither=Image.Dither.NONE).save(f, optimize=True)   # 128 colors, for the size
    plt.close(fig)


def figures(run, out):
    s = load(SUMMARY)
    plt = plotting(run)
    fig_radius(plt, s, out)
    fig_energy(plt, s, run, out)
    fig_terms(plt, s, out)
    y, z = (1, 0.17, (0, 2), "y"), (2, 0.07, (0, 1), "z")
    fig_sections(plt, run, out, "NR-30", [0, 3, 6, 9, 12], [y], 7.0)
    fig_sections(plt, run, out, "ND-2", [0, 3, 6, 9, 12, 15], [y, z], 8.0)
    for p in sorted(out.glob("m5_65_n_*.png")):
        print(p.name, p.stat().st_size)


# ----------------------------------------------------------------------------- the tables of the page

def g(v, f=".3g"):
    if v is None:
        return "none"
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, str):
        return v
    t = format(v, f)
    if "e" in t:
        m, e = t.split("e")
        return f"$`{m} \\times 10^{{{int(e)}}}`$"
    return t


def table(head, rows):
    return "\n".join(["| " + " | ".join(head) + " |", "|" + " --- |" * len(head)] + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows])


def tables(s):
    T, R, P = {}, s["rows"], s["pilot_legs"]
    T["pilots"] = table(["Leg", "Kind", "$`E(0)`$", "$`T(0)`$", "At Step 0.02", "At 0.01", "At 0.005", "Factors Between Steps", "The Bar", "Largest Step That Passed"],
                        [[n, "at rest" if n == "NR-30" else f"driven, $`\\omega_{{0}} = {n[-1]}`$", g(P[n]["records"]["0.02"]["E0"], ".6g"), g(P[n]["records"]["0.02"]["T0"], ".6g")]
                         + [g(P[n]["records"][k]["drift"]) for k in ("0.02", "0.01", "0.005")]
                         + [" and ".join(g(q, "#.3g") for q in P[n]["factors_between_steps"]), g(P[n]["bar"]).replace("0.0002", "$`2 \\times 10^{-4}`$"), g(P[n]["step"])]
                         for n in ("NR-30", "ND-2", "ND-4", "ND-8")])
    T["notrun"] = table(["Row", "Reason, As The Script Printed It"], [[n, w] for n, w in s["not_run"].items()])
    T["words"] = table(["Rows", "Word", "Why None, As The Script Printed It", "Comparisons Not Met"],
                       [[n, w["word"] or "no word", w["why"], ", ".join(w["controls_not_met"])] for n, w in s["words"].items()])
    T["rest"] = table(["Row", "$`R_{0}`$", "Step", "Largest Energy Change", "Within $`10^{-3}`$", "No Line From $`t_{g}`$", "$`t_{g} / R_{0}`$", "Change Up To $`t_{g}`$",
                       "First Time Over $`10^{-3}`$", "Last Read At"],
                      [[n, g(R[n]["R0"]), g(R[n]["step"]), g(R[n]["drift"]), g(R[n]["energy_ok"]), g(R[n]["t_g"]), g(R[n]["t_g_over_R0"]), g(abs(R[n]["energy_change"]["at_t_g"])),
                        g(R[n]["energy_change"]["first_time_over_the_bar"], ".4g"), g(R[n]["energy_change"]["t_end"])] for n in ROWS])
    T["start"] = table(["Row", "Step", "Leg", "$`E(0)`$", "$`U(0)`$", "Energy Put In, $`T(0)`$", "Over $`U(0)`$", "Most Lines At A Read", "Lines At The Last Read"],
                       [[n, g(R[n]["step"]), R[n]["leg"], g(R[n]["E0"], ".6g"), g(R[n]["U0"], ".6g"), g(R[n]["energy_put_in"], ".6g"), g(R[n]["energy_put_in_over_U0"]),
                         R[n]["most_lines"], len(R[n]["last_radii"])] for n in ROWS])
    grid = [k * 0.25 for k in range(0, 32)]
    look = {n: {q["t"]: q for q in R[n]["lines"]} for n in ROWS}
    T["radius"] = table(["$`t`$"] + ROWS, [[f"{t:.2f}"] + [", ".join(f"{r:.2f}" for r in look[n][t]["radii"]) or "no line" for n in ROWS] for t in grid])
    res = {n: {(q["t"], q["line"]): q for q in R[n]["resolution"]} for n in ROWS}

    def one(n, t):
        q = res[n].get((t, 0))
        return "" if not look[n][t]["count"] else ("none" if q is None or q["spacings"] is None else f"{q['spacings']:.2f}")

    T["resolution"] = table(["$`t`$"] + ROWS, [[f"{t:.2f}"] + [one(n, t) for n in ROWS] for t in grid[:31]])
    cmp_ = []
    for base in ("NR-30", "ND-4"):
        for c, rs in s["comparisons"][base].items():
            for r, v in rs.items():
                if "why" in v:
                    cmp_.append([c, base, r, g(v["met"]), v["why"], "", "", ""])
                else:
                    cmp_.append([c, base, r, g(v["met"]), " / ".join(w or "no word" for w in v["words"]), " / ".join(g(q) for q in v["t_g"]),
                                 " / ".join(str(len(q)) for q in v["last_radii"]), " / ".join(g(q) for q in v["drift"])])
    T["comparisons"] = table(["Comparison", "Row", "Repeat", "Met", "Word Of The Single Row / Of The Repeat", "$`t_{g}`$", "Lines At The Last Read", "Largest Energy Change"], cmp_)
    T["more"] = table(["$`t`$", "Lines", "Radii", "Plaquettes", "Whole Number Of Each", "What No Number Stood For", "Around Each Two (Lines Held Beside Them)", "Around All", "Sets Under 8"],
                      [[f"{q['t']:.2f}", q["count"], ", ".join(f"{r:.2f}" for r in q["radii"]), ", ".join(map(str, q["counts"])), ", ".join(g(w) for w in q["whole"]), "; ".join(sorted({w for w in q["reasons"] if w})),
                        "; ".join(f"{p['of'][0] + 1} and {p['of'][1] + 1}: {g(p['number'])} ({', '.join(str(h + 1) for h in p['holds']) or 'none'})" for p in q["pairs"]),
                        g(q["around_all"]), q["fragments"]] for q in R["ND-2"]["reads_with_more_than_one_line"]])
    T["energies"] = table(["Row", "$`t`$", "$`E`$", "$`T`$", "$`U_{2}`$", "$`U_{4}`$", "$`U_{V}`$"],
                          [[n, g(q["t"]), g(q["E"], ".5g")] + [g(q[k], ".4g") for k in ("T", "U2", "U4", "UV")] for n in ("NR-30", "NR-45", "ND-2")
                           for q in R[n]["energies"] if q["t"] in (0, 3, 6, 9, 12, 15)])
    ch = {n: {q["t"]: q["change"] for q in R[n]["largest_change_between_neighbors"]} for n in ROWS}
    T["neighbors"] = table(["Row"] + [f"$`t = {t}`$" for t in (0, 3, 6, 9, 12, 15)], [[n] + [g(ch[n][t], ".2f") if t in ch[n] else "" for t in (0, 3, 6, 9, 12, 15)] for n in ROWS])
    T["least"] = table(["Row", "Least Printed Value", "At $`t`$", "First Read Under 1", "Reads Without A Value", "Largest $`\\lvert dR/dt \\rvert`$ Among Them"],
                       [[n, g(z["least"], ".3f"), g(z["at"]), g(z["first_under_1"]), ", ".join(f"{q['t']:g}" for q in z["without_a_value"]) or "none",
                         g(max((abs(q["rate"]) for q in z["without_a_value"]), default=None), ".2f")]
                        for n in ROWS for z in (R[n]["least_resolution_of_the_largest_line"],)])
    T["limits"] = table(["$`t`$", "Plaquettes Of Each Set Of 8 Or More", "Sets Under 8", "Limit 4", "Limit 8 (P7)", "Limit 13", "Limit 20"],
                        [[f"{q['t']:.2f}", ", ".join(map(str, q["sizes"])) or "none", q["sets_under_8"],
                          str(q["limit_4"][0]) if q["limit_4"][0] == q["limit_4"][1] else f"{q['limit_4'][0]} to {q['limit_4'][1]}",
                          q["limit_8"], q["limit_13"], q["limit_20"]] for q in R["ND-2"]["lines_for_other_limits"]])
    T["middle"] = table(["Row", "$`t`$", "Plaquettes", "Largest Connected Set", "Of The Plaquettes, With An Edge At A Right Angle", "Least $`\\lambda_{2} - \\lambda_{3}`$"],
                        [[n, g(q["t"]), q["plaquettes"], q["largest_set"], q["with_an_edge_at_a_right_angle"], g(q["least_gap_of_the_two_shorter"], ".3f")]
                         for n in ("NR-30", "NR-30-L", "NR-45", "ND-2") for q in R[n]["middle_axis"] if R[n]["t_g"] is not None and q["t"] > R[n]["t_g"]])
    C = {n: c["result"] for n, c in s["controls"].items()}
    c2 = C["CN2"]
    T["controls"] = table(["Control", "Input", "Bar", "What It Returned", "The Other Input", "What That Returned", "Met", "Try"], [
        ["CN1", "the input E1 of M5.47, step 0.015; the vacuum job V1 of M5.47", "the recorded drift and ratio, and the vacuum dispersion, each within 1 percent",
         f"drift over $`T(0)`$ {g(C['CN1']['drift_over_T0'], '.4g')}, ratio {g(C['CN1']['ratio'], '.4g')}, both the recorded numbers; largest gap of the dispersion {g(C['CN1']['vacuum_worst_gap'])}",
         "E1 at twice the step", f"{g(C['CN1']['other_input']['found'], '.4g')} times the recorded drift", g(C["CN1"]["met"]), s["controls"]["CN1"]["tries"]],
        ["CN2", "the straight K line built as the seed is, at rest, to $`t = 10`$, step 0.02", "largest $`T`$ per length under 2 percent of the line's energy per length",
         f"{g(c2['built']['whole'])} on the whole box, {g(c2['built']['middle'])} on its middle half", "the analytic line, blend 0.6",
         f"{g(c2['analytic']['whole'], '.4g')} and {g(c2['analytic']['middle'], '.4g')}", g(c2["met"]), s["controls"]["CN2"]["tries"]],
        ["CN3", "two rings of radius 3 of opposite sense, a ring of radius 2 beside them", "three lines; 1, 1 and 0; 0 around the first two",
         f"{', '.join(map(str, C['CN3']['numbers']))}; {C['CN3']['around_the_two']} around the two; radii {', '.join(f'{r:.2f}' for r in C['CN3']['radii'])}",
         "two point sources of one sign", f"{C['CN3']['other_input']['found']} around both", g(C["CN3"]["met"]), s["controls"]["CN3"]["tries"]],
        ["CN3b", "the same with the ring of radius 2 at 4.5 from the axis", "as CN3, the box around the two holding the third",
         f"{', '.join(map(str, C['CN3b']['numbers']))}; {C['CN3b']['around_the_two']} around the two, which held the third and {C['CN3b']['small_sets_in_the_box']} sets under 8",
         "one ring with a whole turn, one without beside it", f"{C['CN3b']['other_input']['found']} around both", g(C["CN3b"]["met"]), s["controls"]["CN3b"]["tries"]],
        ["CN4", "the seed at $`R_{0} = 4.5`$", "one line, radius within 0.15 of 4.5; 0 on a box at least 3 inside the faces",
         f"{C['CN4']['lines']} line, radius {g(C['CN4']['radius'], '.4g')}; {C['CN4']['number']}, {g(C['CN4']['inside_the_faces'])} inside", "the ring opened from a hedgehog",
         str(C["CN4"]["other_input"]["found"]), g(C["CN4"]["met"]), s["controls"]["CN4"]["tries"]]])
    order = ["CN1", "CN2", "CN3", "CN3b", "CN4", "PILOT", "PILOT-ND2", "PILOT-ND4"] + ROWS
    T["costs"] = table(["Item (`--one <name>`)", "Kind", "Nodes Per Side", "Node-Evaluations At The Cap", "As Run"],
                       [[f"`{n}`", s["costs"][n]["kind"], "81 and 101" if n == "PILOT" else s["costs"][n]["nodes"], g(s["costs"][n]["at_the_cap"]), g(s["costs"][n]["as_run"])] for n in order])
    return T


def where(script, name):
    """The first line of a function, or of a method written Class.method, by the syntax tree of the tracked script."""
    body = ast.parse((HERE / script).read_text()).body
    for part in name.split("."):
        node = next(q for q in body if getattr(q, "name", None) == part)
        body = getattr(node, "body", [])
    return node.lineno


def fill(template, out):
    s = load(SUMMARY)
    T = tables(s)

    def put(m):
        key = m.group(1)
        if key.startswith("table:"):
            return T[key[6:]]
        if key.startswith("line:"):
            _, script, name = key.split(":")
            return f"[`{name}`](../scripts/{script}#L{where(script, name)})"
        path, _, f = key.partition("|")
        v = s
        for k in path.split("/"):
            v = v[int(k)] if isinstance(v, list) else v[k]
        return g(abs(v) if f.startswith("abs") else v, f.removeprefix("abs") or ".3g")

    text = re.sub(r"\{\{([^{}]+)\}\}", put, Path(template).read_text())
    Path(out).write_text(text)
    print(Path(out).name, len(text))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", type=Path)
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--figures", action="store_true")
    ap.add_argument("--plots-dir", type=Path, default=RDIR / "plots")
    ap.add_argument("--fill", type=Path)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    if a.summary:
        build(a.run_dir.resolve())
    if a.figures:
        figures(a.run_dir.resolve(), a.plots_dir)
    if a.fill:
        fill(a.fill, a.out)


if __name__ == "__main__":
    main()
