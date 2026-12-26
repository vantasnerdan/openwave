"""M5.65, part T: the energy per length of a straight half-turn line, term by term (sections P1 to P5 of the plan in
m5_65_task_details.md and A1, A3, A4 of its Amendment 1): the rows, the controls, the reads and the words.

The action (P1). M is a real symmetric 3 x 3 matrix on a cubic grid of spacing h, the outer shell of nodes held:

    U = h^3 sum_n [ L1 sum_i |d_i M|^2 + kappa sum_{i<j} |[d_i M, d_j M]|^2 + v sum_k (tr M^k - c_k)^2 ] = U2 + U4 + UV

with c_k = 1 + delta^k, kappa = v = 1 and the mirror-averaged stencil (m5_42_eq42.Model, unchanged). The vacuum has the
lengths 1, delta, 0 on e1, e2, e3. A line of class I or K runs along x and turns the pair of axes about e1 or e3 by half
a turn once around it.

The rows (P2, A3). The start is the analytic line along x with the core blend r_s (0.6; in the scaled rows the box, the
spacing and the blend are those of T40-12 multiplied by 0.4 / delta). A leaning start is that seed turned about y by

    eps exp(-(r / 2)^2) cos^2(pi x / 2H),     r the distance to the axis,

with the faces at the untilted line. The descent is the continuation of M5.63 (run_cont of m5_63_s40_run.py) with its gate,
its restart tolerance and L1 made arguments:

    segment 1   L-BFGS-B on the six components, memory 20, ftol 1e-15, gtol 0
    a stop      gate = max |dU/dm| / h^3 at or under the bar: CONVERGED; above it a restart from the last iterate with a
                fresh memory, ftol 0, gtol = (restart tolerance) h^3; at most three; a restart without an iteration ends
    the cap     10000 iterations over the segments: CAPPED, which wins over CONVERGED
    the bar     1e-5, and the restart tolerance 1e-6, both times (delta / 0.4)^3 on the rows of class I, unscaled on class K
    LOOSE       the continuation ended above the bar and at most at 1e-3; ABNORMAL above 1e-3
    RESTART MOVED   reader (k) of M5.63 changed its pieces, or its core cluster moved by more than 0.5, over a restart; a
                row with that flag gives no read

The optimizer's loop is that of scipy's own driver of L-BFGS-B, written out here so that its whole workspace can be stored:
a descent that was stopped and continued takes the same steps as one that was not.

The reads (P3), on the last state of a row:

    energy per length   U2, U4, UV summed over the planes |x| <= H/2 (trapezoid, end planes at half weight), over H
    r_c                 reader (l) of M5.63 in the plane x = 0, on radii from 0 to H/2
    class               reader (a) of M5.62 on circles around the axis (radii H/4, 3H/8, H/2) and beside it (centers
                        H/4 and 2H/3 off the axis, radii H/8 and H/6)
    lean                the largest |M_xy|, |M_xz| over |x| <= H/2
    jump                the largest change of an entry of M between two neighboring free nodes; a break is delta/2 or more
    RES                 r_c >= h

The prints (P4, A1): T / (L1 delta^2); w2, w2V, w = U2, U2 + UV, U2 + U4 + UV per length over pi L1 delta^2; ln(H / r_c); the
exponent of the energy per length between neighboring delta. The print of A3: b, the energy per length of the line K30-12,
and M^2 / b with M the energy of the charge at rest that part Q stores.

The words (P4): UPRIGHT IS LOWEST, LEANS (T40-12); HOLDS UPRIGHT, LEAVES BY A BREAK OF THE GRID, LEAVES BY LEANING (Z40-12).
How the text was read where it left a choice, fixed before the run:

    the energy per length of the words on Z40-12   the read of P3 (the middle half), at the plateau and at the cap; the
                    whole box is printed beside it, with a sentence where it alone would have given another outcome
    the state read at the cap    the last state of the descent, also where the row ended before 10000 iterations
    the plateau     among the records logged at 100, 200, ... 1000 iterations; a stop of a segment is not one of them
    RESTART MOVED   withholds the read on the rows of class I as well as on K30-12
    the words       T40-12 needs CT1 (the seeds and the ladder), CT2 and CT3; Z40-12 needs CT2 and CT3

The controls (P5, A3): CT1 to CT6; CT5 and the ladder half of CT1 are read from finished rows by --reads.

Equation-to-code map

    U2, U4, UV of the box                     m5_42_eq42.Model.evaluate
    U2, U4, UV per plane                      plane_terms (m5_62_e_run.udens with one coefficient at a time)
    the energy per length of P3               per_length
    the analytic line, the leaning start      line_seed, m5_63_s_seeds.line_x
    the continuation, gate, restart rule      Descent, decide
    the L-BFGS-B loop and its stored state    Workspace, run_segment
    r_c, class, lean, jump                    core_radius, line_class, lean_of, jump_of
    the plateau of P4                         plateau_of
    the words of P4                           words_quadratic, words_no_quadratic
    CT1 to CT6                                control_ct1 ... control_ct6, ladder_ct1, read_ct5
    the prints of P4 and A1                   prints_row, exponents
    the print of A3                           print_a3

Commands (python -I -B m5_65_t_run.py MODE --run-dir DIR; DIR holds the results, its parent cap_epoch.txt and STOP)

    --selftest                     tests on toys and planted records
    --next                         one JSON object: the items ready to run
    --one NAME [--try k]           run or continue one item; writes DIR/items/NAME.json
    --rate NAME --iters N          a fixed number of iterations of an item's own evaluation, nothing kept
    --reads [--q-summary PATH]     the reads, the controls on finished rows, the prints and the words
    --status                       a table of the items
    --costs                        the node-evaluations of every item at its cap
    --freeze                       copy this script and the scripts it imports to DIR/scripts_frozen with their hashes

--one, --next and --reads run only from the frozen folder. Every item file, stored state and summary carries the identity of
that folder; a state of another identity is not continued and an item of another identity is not read.
"""

import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import shutil  # noqa: E402
import signal  # noqa: E402
import subprocess  # noqa: E402
import tempfile  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
from pathlib import Path  # noqa: E402


def _argv_run_dir():
    for i, a in enumerate(sys.argv):
        if a == "--run-dir" and i + 1 < len(sys.argv):
            return Path(sys.argv[i + 1]).resolve()
        if a.startswith("--run-dir="):
            return Path(a.split("=", 1)[1]).resolve()
    return None


# caches and bytecode go under the run folder, never beside the scripts of record
_cache = _argv_run_dir()
_cache = (_cache / "cache") if _cache is not None and _cache.is_dir() else Path(tempfile.mkdtemp(prefix="m5_65_t_"))
for _k, _s in (("NUMBA_CACHE_DIR", "numba"), ("MPLCONFIGDIR", "mpl"), ("TMPDIR", "tmp")):
    (_cache / _s).mkdir(parents=True, exist_ok=True)
    os.environ[_k] = str(_cache / _s)
sys.dont_write_bytecode = True
sys.pycache_prefix = str(_cache / "pyc")

import numpy as np  # noqa: E402
from scipy.optimize import _lbfgsb_py as LP  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import m5_42_eq42 as Q  # noqa: E402
import m5_62_e_run as RUN  # noqa: E402
import m5_62_e_seeds as SD  # noqa: E402
import m5_63_s40_reads as R40  # noqa: E402
import m5_63_s_reads as RD3  # noqa: E402
import m5_63_s_seeds as S  # noqa: E402

DELTA0 = 0.4
GATE0 = 1e-5
RESTART_TOL0 = 1e-6
GATE_LOOSE = 1e-3
MAX_RESTARTS = 3
MAXCOR = 20
MAXLS = 20
CAP = 10000
LOG_EVERY = 100
SAVE_SECONDS = 1800.0
TRIES = 3
LEAN_BAR = 0.01
AUTHOR_W = {0.4: 5.38, 0.2: 5.39, 0.1: 5.40}  # the author's energy per length over delta^2 at L1 = 1/2, 30 core widths
FINISHED = ("end", "cap")
STOPPED = ("wall", "stop", "ups")
# reader (k)'s window table (it sets flags of a piece only, never the count of pieces or RESTART MOVED):
# delta 0.3 as at 0.32 (A3); delta 0.2 and 0.1 the entry of 0.4 multiplied by 0.4 / delta
WINDOWS = {0.3: (2.0, 9.0), 0.2: (5.0, 18.0), 0.1: (10.0, 36.0)}
RD3.WINDOW.update(WINDOWS)


def research_root():
    for p in [HERE] + list(HERE.parents):
        if (p / "scripts" / "m5_42_eq42.py").exists() and (p / "data").is_dir():
            return p
    raise RuntimeError("the research folder was not found above this script")


# ============================================================================= the items

def tag_h(h):
    return "%03d" % int(round(100 * h))


def tag_eps(e):
    return "up" if e == 0.0 else "lean%02d" % int(round(10 * e))


def real_config():
    """The inputs of the plan. Every number here is one of P2, P5 or A3."""
    d1, d2, d3 = 0.4, 0.2, 0.1
    rows = {}

    def add(fam, delta, L1, half, h, rs, eps=0.0, cls="I", label=None):
        rows[f"{fam}-h{tag_h(h)}-{label or tag_eps(eps)}"] = dict(
            family=fam, cls=cls, delta=delta, L1=L1, half=half, h=h, rs=rs, eps=eps, start=label or tag_eps(eps))

    add("T40-09", d1, 0.03, 9.0, 0.3, 0.6)
    add("T40-12", d1, 0.03, 12.0, 0.3, 0.6, 0.3)
    add("T40-18", d1, 0.03, 18.0, 0.3, 0.6)
    for fam, d, half in (("T20-24", d2, 24.0), ("T10-48", d3, 48.0)):
        for h in (0.3, 0.25):
            f = d1 / d
            add(fam, d, 0.03, half, h * f, 0.6 * f)
    add("T20-12", d2, 0.03, 12.0, 0.3, 0.6)
    add("T10-12", d3, 0.03, 12.0, 0.3, 0.6)
    for h in (0.3, 0.25):
        for e in (0.0, 0.1, 0.3):
            add("Z40-12", d1, 0.0, 12.0, h, 0.6, e)
    for e in (0.0, 0.1, 0.3):
        add("Z40-18", d1, 0.0, 18.0, 0.3, 0.6, e)
    for fam, d in (("Z20-12", d2), ("Z10-12", d3)):
        for e in (0.0, 0.3):
            add(fam, d, 0.0, 12.0, 0.3, 0.6, e)
    for h in (0.3, 0.25):
        add("K30-12", 0.3, 0.03, 12.0, h, 0.6, cls="K")
    rec = research_root() / "checkpoints" / "m5_63" / "s40" / "rows"
    return dict(
        toy=False, cap=CAP, delta0=DELTA0, lean_width=2.0, rows=rows,
        stored={"T40-12-h030-up": dict(path=str(rec), row="R-I40-030", family="T40-12", cls="I", delta=d1, L1=0.03, half=12.0, h=0.3, rs=0.6, eps=0.0, start="up"),
                "T40-12-h025-up": dict(path=str(rec), row="R-I40-025", family="T40-12", cls="I", delta=d1, L1=0.03, half=12.0, h=0.25, rs=0.6, eps=0.0, start="up")},
        ct1=dict(delta=d1, L1=0.03, h=0.3, rs=0.6, halves=[9.0, 12.0, 18.0]),
        ct2=dict(stored="T40-12-h030-up", L1_other=0.3),
        ct3=dict(delta=d1, L1=0.03, half=12.0, h=0.3, rs=0.6, eps=0.3, z_cut=3.0),
        ct4=dict(cases=[dict(delta=d, half=half, h=h, rs=0.6 * d1 / d) for d, half, h in
                        ((d2, 24.0, 0.6), (d2, 24.0, 0.5), (d2, 12.0, 0.3), (d3, 48.0, 1.2), (d3, 48.0, 1.0), (d3, 12.0, 0.3))]),
        ct6=dict(stored=dict(path=str(rec), row="R-K40-030", family="R-K40", cls="K", delta=d1, L1=0.03, half=12.0, h=0.3, rs=0.6, eps=0.0, start="up"),
                 L1_other=0.3, U=4.902100701941859),
        ladder=["T40-09-h030-up", "T40-12-h030-up", "T40-18-h030-up"],
        ct5=[dict(delta=d2, scaled="T20-24-h060-up", fixed="T20-12-h030-up"), dict(delta=d3, scaled="T10-48-h120-up", fixed="T10-12-h030-up")],
        exponents=[("scaled rows, 81 nodes", ["T40-12-h030-up", "T20-24-h060-up", "T10-48-h120-up"]),
                   ("scaled rows, 97 nodes", ["T40-12-h025-up", "T20-24-h050-up", "T10-48-h100-up"]),
                   ("fixed box, 81 nodes", ["T40-12-h030-up", "T20-12-h030-up", "T10-12-h030-up"])],
        lean_row="T40-12-h030-lean03", lean_ref="T40-12-h030-up",
        z_rows={"0.3": dict(up="Z40-12-h030-up", leaning=["Z40-12-h030-lean01", "Z40-12-h030-lean03"]),
                "0.25": dict(up="Z40-12-h025-up", leaning=["Z40-12-h025-lean01", "Z40-12-h025-lean03"])},
        z_boxes=("Z40-12-h030-up", "Z40-18-h030-up"),
        k_rows=["K30-12-h030-up", "K30-12-h025-up"], k_ratio_box=12.0, q_spacing=0.375, q_fine=0.25, q_pair_box=9.0)


CONTROLS = ("CT1", "CT2", "CT3", "CT4", "CT6")


def nodes_of(half, h):
    return int(round(2 * half / h)) + 1


def row_nodes(sp):
    return nodes_of(sp["half"], sp["h"])


def guards_of(cfg, name):
    """The controls that come before a row, and on which its reads stand."""
    if name in CONTROLS:
        return []
    sp = cfg["rows"][name]
    if sp["cls"] == "K":
        return ["CT6"]
    g = ["CT2", "CT3"]
    if sp["L1"] > 0.0:
        g = ["CT1"] + g
    if sp["delta"] != cfg["delta0"]:
        g.append("CT4")
    return g


def item_list(cfg):
    """Every pool item: name -> kind, nodes per side, node-evaluations at the cap (one evaluation per iteration)."""
    out = {}
    c1, c2, c3, c4, c6 = (cfg[k] for k in ("ct1", "ct2", "ct3", "ct4", "ct6"))
    n1 = [nodes_of(H, c1["h"]) for H in c1["halves"]]
    out["CT1"] = dict(kind="control", nodes=max(n1), cost=2 * sum(n ** 3 for n in n1))
    n2 = row_nodes(cfg["stored"][c2["stored"]])
    out["CT2"] = dict(kind="control", nodes=n2, cost=2 * n2 ** 3 * cfg["cap"])
    n3 = nodes_of(c3["half"], c3["h"])
    out["CT3"] = dict(kind="control", nodes=n3, cost=6 * n3 ** 3)
    n4 = [nodes_of(c["half"], c["h"]) for c in c4["cases"]]
    out["CT4"] = dict(kind="control", nodes=max(n4), cost=2 * sum(n ** 2 for n in n4))
    n6 = row_nodes(c6["stored"])
    out["CT6"] = dict(kind="control", nodes=n6, cost=2 * n6 ** 3 * cfg["cap"])
    for name, sp in cfg["rows"].items():
        n = row_nodes(sp)
        out[name] = dict(kind="row", nodes=n, cost=n ** 3 * cfg["cap"])
    return out


# ============================================================================= files

def write_json(path, d):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    t = path.with_name(path.name + ".tmp%d" % os.getpid())
    t.write_text(json.dumps(RD3.jsonable(d), indent=1) + "\n")
    os.replace(t, path)


def read_json(path):
    path = Path(path)
    return json.loads(path.read_text()) if path.exists() else None


def save_npz(path, **arrays):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    t = path.with_name(path.name + ".tmp%d" % os.getpid())
    with open(t, "wb") as f:
        np.savez(f, **arrays)
        f.flush()
        os.fsync(f.fileno())
    os.replace(t, path)


def sha(path):
    d = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            d.update(b)
    return d.hexdigest()


def my_identity():
    """The identity of the frozen folder this script runs from."""
    f = HERE / "IDENTITY"
    return f.read_text().strip() if f.exists() else "not frozen"


def state_identities(states, name):
    """The identities stored in the states of an item: file name -> identity (None where a file has none)."""
    out = {}
    for p in sorted(Path(states).glob(f"{name}.*")):
        if p.suffix == ".npz":
            with np.load(p, allow_pickle=False) as z:
                out[p.name] = str(z["identity"]) if "identity" in z.files else None
        elif p.suffix == ".json":
            out[p.name] = read_json(p).get("identity")
    return out


def item_file(run_dir, name):
    return Path(run_dir) / "items" / f"{name}.json"


def mark(run_dir, name, text):
    (Path(run_dir) / name).write_text(text.rstrip() + "\n")
    with open(Path(run_dir) / "marks_log.txt", "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {name}: {text.splitlines()[0] if text else ''}\n")


# ============================================================================= the field: seeds, terms, reads

def line_seed(x, delta, cls, rs, eps=0.0, width=2.0):
    """The analytic line along x; with eps the leaning start of P2, the outer shell held at the untilted line."""
    half = float(x[-1])
    up = SD.grid_m6(x, lambda X, Y, Z: S.line_x(X, Y, Z, delta, cls, rs))
    if eps == 0.0:
        return up

    def fn(X, Y, Z):
        ang = eps * np.exp(-(Y * Y + Z * Z) / width ** 2) * np.cos(np.pi * X / (2 * half)) ** 2
        R = SD.rot(1, ang)
        return np.einsum("...ik,...kl,...jl->...ij", R, S.line_x(X, Y, Z, delta, cls, rs), R)
    m6 = SD.grid_m6(x, fn)
    shell = np.ones(m6.shape[:3], bool)
    shell[1:-1, 1:-1, 1:-1] = False
    m6[shell] = up[shell]
    return m6


def broken_seed(x, delta, rs, z_cut):
    """CT3: the upright seed with the field of the half-space z > z_cut turned by a quarter turn about x."""
    R = SD.rot(0, np.array(0.5 * np.pi))

    def fn(X, Y, Z):
        M = S.line_x(X, Y, Z, delta, "I", rs)
        T = np.einsum("ik,...kl,jl->...ij", R, M, R)
        return np.where((Z > z_cut + 1e-9)[..., None, None], T, M)
    return SD.grid_m6(x, fn)


def plane_terms(mod, m6):
    """The energy of every plane x = const, by term (h^3 times the sum of the density of the evaluator of record)."""
    m6 = np.ascontiguousarray(np.asarray(m6, float).reshape(mod.shape6))
    out = {}
    for key, c in (("U2", (float(mod.L1), 0.0, 0.0)), ("U4", (0.0, float(mod.kappa), 0.0)), ("UV", (0.0, 0.0, float(mod.v)))):
        u = np.zeros(m6.shape[:3])
        RUN.udens(m6, mod.wts, mod.h, c[0], c[1], c[2], mod.ck[0], mod.ck[1], mod.ck[2], Q.IDX, u)
        out[key] = u.sum((1, 2)) * mod.h ** 3
    return out


def per_length(planes, x):
    """P3: the trapezoid over |x| <= H/2, end planes at half weight, over H; beside it the whole box over 2H."""
    half = float(x[-1])
    sl = np.abs(x) <= 0.5 * half + 1e-9
    w = np.where(sl, 1.0, 0.0)
    w[np.where(sl)[0][[0, -1]]] = 0.5
    mid = {k: float((w * p).sum() / half) for k, p in planes.items()}
    box = {k: float(p.sum() / (2 * half)) for k, p in planes.items()}
    mid["total"] = mid["U2"] + mid["U4"] + mid["UV"]
    box["total"] = box["U2"] + box["U4"] + box["UV"]
    return dict(mid=mid, box=box)


def lean_of(m6, x):
    mid = np.abs(x) <= 0.5 * float(x[-1]) + 1e-9
    return float(np.abs(m6[mid][..., 1:3]).max())


def jump_of(m6):
    f = m6[1:-1, 1:-1, 1:-1]
    return float(max(np.abs(np.diff(f, axis=a)).max() for a in range(3)))


def mid_plane(x):
    return int(np.argmin(np.abs(x)))


def core_radius(m6, x, delta):
    """Reader (l) of M5.63 in the plane x = 0, on radii from 0 to H/2 in its own step."""
    old = RD3.RC_RADII
    try:
        RD3.RC_RADII = np.arange(0.0, 0.5 * float(x[-1]) + 1e-9, 0.02)
        r = RD3.reader_l(np.asarray(m6[mid_plane(x)], float), x, delta, (0.0, 0.0))
    finally:
        RD3.RC_RADII = old
    return r["r_c"]


def line_class(m6, x, delta):
    """Reader (a) of M5.62 in the plane x = 0: around the axis and beside it. A name is given only where every valid
    circle of its kind agrees and at least one is valid."""
    H = float(x[-1])
    cube = S.plane_cube(np.asarray(m6[mid_plane(x)], float))

    def read(yz, r):
        q = RD3.short(RD3.hol_plane(cube, x, 0.0, yz, r, delta))
        return dict(center=list(yz), radius=r, cls=q["cls"], valid=bool(q["valid"]), least_gap=q["least_gap"])

    def name(cs):
        got = {c["cls"] for c in cs if c["valid"]}
        return got.pop() if len(got) == 1 else ("NOT READ" if not got else "CIRCLES DIFFER")
    around = [read((0.0, 0.0), f * H) for f in (0.25, 0.375, 0.5)]
    beside = [read((c * H, 0.0), f * H) for c, f in ((0.25, 0.125), (2.0 / 3.0, 1.0 / 6.0))]
    return dict(around=name(around), beside=name(beside), circles=dict(around=around, beside=beside))


def make_model(sp):
    N = row_nodes(sp)
    mod = Q.Model(N, float(sp["half"]), delta=sp["delta"], L1=sp["L1"])
    return mod


def reads_p3(mod, m6, cls):
    x, d = mod.x, mod.delta
    m6 = np.asarray(m6, float).reshape(mod.shape6)
    e = per_length(plane_terms(mod, m6), x)
    p = mod.evaluate(m6, 0.0, need_grad=True, need_I=False)
    rc = core_radius(m6, x, d)
    c = line_class(m6, x, d)
    jump = jump_of(m6)
    return dict(per_length=e["mid"], per_length_box=e["box"], U=float(p["U"]), U2=float(p["U2"]), U4=float(p["U4"]), UV=float(p["UV"]),
                gate=float(np.abs(p["grad"]).max() / mod.h ** 3), r_c=rc, class_around=c["around"], class_beside=c["beside"],
                class_as_expected=bool(c["around"] == cls and c["beside"] == "1"), circles=c["circles"], lean=lean_of(m6, x),
                jump=jump, is_break=bool(jump >= 0.5 * d), res=bool(rc is not None and rc >= mod.h))


# ============================================================================= L-BFGS-B with a workspace that can be stored

class Workspace:
    """The arrays of scipy's driver of L-BFGS-B without bounds (scipy.optimize._lbfgsb_py._minimize_lbfgsb)."""

    ARRAYS = ("x", "g", "wa", "iwa", "task", "ln_task", "lsave", "isave", "dsave")

    def __init__(self, x0, m=MAXCOR):
        n = x0.size
        it = np.int64 if LP.HAS_ILP64 else np.int32
        self.m, self.n = m, n
        self.x = np.array(x0, dtype=np.float64)
        self.f = np.array(0.0, dtype=np.float64)
        self.g = np.zeros(n)
        self.wa = np.zeros(2 * m * n + 5 * n + 11 * m * m + 8 * m)
        self.iwa = np.zeros(3 * n, dtype=it)
        self.task, self.ln_task = np.zeros(2, dtype=it), np.zeros(2, dtype=it)
        self.lsave, self.isave = np.zeros(4, dtype=it), np.zeros(44, dtype=it)
        self.dsave = np.zeros(29)
        self.nit, self.nfev = 0, 0
        self.no_bounds()

    def no_bounds(self):
        self.nbd = np.zeros(self.n, dtype=self.task.dtype)
        self.low, self.up = np.zeros(self.n), np.zeros(self.n)

    def arrays(self):
        d = {"ws_" + k: getattr(self, k) for k in self.ARRAYS}
        d.update(ws_f=np.float64(self.f), ws_counts=np.array([self.nit, self.nfev, self.m, self.n]))
        return d

    @classmethod
    def load(cls, z):
        w = cls.__new__(cls)
        for k in cls.ARRAYS:
            setattr(w, k, z["ws_" + k])
        w.f = float(z["ws_f"])
        w.nit, w.nfev, w.m, w.n = (int(q) for q in z["ws_counts"])
        w.no_bounds()
        return w

    def message(self):
        return LP.status_messages[self.task[0]] + ": " + LP.task_messages[self.task[1]]


def run_segment(w, fun, ftol, gtol, maxiter, maxfun, on_iter, resumed=False):
    """The loop of scipy's driver. on_iter(w) returns None, 'halt' (a stop asked by the caller, as a StopIteration in a
    callback) or one of STOPPED: then the loop returns at once with the workspace as it stood at that iterate."""
    factr = ftol / np.finfo(float).eps

    def after(halt):
        if halt == "halt":
            w.task[0], w.task[1] = 5, 505
        if w.nit >= maxiter:
            w.task[0], w.task[1] = 5, 504
        elif w.nfev > maxfun:
            w.task[0], w.task[1] = 5, 502
    if resumed:
        after(None)
    while True:
        w.g = w.g.astype(np.float64)
        LP._lbfgsb.setulb(w.m, w.x, w.low, w.up, w.nbd, w.f, w.g, factr, gtol, w.wa, w.iwa, w.task, w.lsave, w.isave, w.dsave, MAXLS, w.ln_task)
        if w.task[0] == 3:
            w.f, w.g = fun(w.x)
            w.nfev += 1
        elif w.task[0] == 1:
            w.nit += 1
            halt = on_iter(w)
            if halt in STOPPED:
                return halt
            after(halt)
        else:
            return None


# ============================================================================= the continuation of M5.63

def decide(gate, k, iters, bar):
    """At the stop of segment k (S40.3 of M5.63): the end word, or None for a restart."""
    if gate <= bar:
        return "CONVERGED"
    if (k > 1 and iters == 0) or k - 1 >= MAX_RESTARTS:
        return "LOOSE" if gate <= GATE_LOOSE else "ABNORMAL"
    return None


def stop_label(gate, bar):
    """The label of one stop by its gate alone (S.4 of M5.63)."""
    return "CONVERGED" if gate <= bar else ("LOOSE" if gate <= GATE_LOOSE else "ABNORMAL")


class Context:
    """One process: where it writes, when it stops."""

    def __init__(self, run_dir, cfg, name=None, guard=None, save_seconds=SAVE_SECONDS):
        self.run_dir, self.cfg, self.name = Path(run_dir), cfg, name
        self.states = self.run_dir / "states"
        cap = self.run_dir.parent / "cap_epoch.txt"
        self.cap_epoch = float(cap.read_text().split()[0])
        self.stop_file = self.run_dir.parent / "STOP"
        self.guard, self.save_seconds = guard, save_seconds
        self.guard_note = None
        self.identity = my_identity()
        self.asked_to_end = False
        self._log = None

    def log(self, msg):
        line = f"[{time.strftime('%m-%d %H:%M:%S')}] {msg}"
        if self._log is None:
            f = self.run_dir / "logs" / f"{self.name or 'misc'}.log"
            f.parent.mkdir(parents=True, exist_ok=True)
            self._log = open(f, "a")
        self._log.write(line + "\n")
        self._log.flush()

    def interrupted(self, it=None):
        if time.time() >= self.cap_epoch:
            return "wall"
        if self.asked_to_end or self.stop_file.exists():
            return "stop"
        if self.guard is not None and self.guard.wrap_up():
            return "ups"
        return None


class Interrupted(Exception):
    def __init__(self, why, progress):
        super().__init__(why)
        self.why, self.progress = why, progress


class Descent:
    """One descent under the continuation of M5.63 (run_cont of m5_63_s40_run.py) with the gate, the restart tolerance
    and L1 as arguments. Its files: states/TAG.ck.npz (to continue), states/TAG.npz and states/TAG.done.json (ended)."""

    def __init__(self, tag, sp, ctx, seed6=None):
        self.tag, self.sp, self.ctx = tag, sp, ctx
        d0 = ctx.cfg["delta0"]
        scale = (sp["delta"] / d0) ** 3 if sp["cls"] == "I" else 1.0
        self.bar = GATE0 * scale
        self.restart_tol = RESTART_TOL0 * scale
        self.cap = ctx.cfg["cap"]
        self.seed6 = seed6
        self.ck = ctx.states / f"{tag}.ck.npz"
        self.field = ctx.states / f"{tag}.npz"
        self.done = ctx.states / f"{tag}.done.json"

    def settings(self, k):
        h = float(self.mod.h)
        return dict(ftol=1e-15, gtol=0.0) if k == 1 else dict(ftol=0.0, gtol=self.restart_tol * h ** 3)

    def evaluate(self, z):
        p = self.mod.evaluate(np.asarray(z, float).reshape(self.mod.shape6), 0.0, need_grad=True, need_I=False)
        self.last = dict(x=np.array(z, copy=True), p=p)
        return p

    def fun(self, z):
        p = self.evaluate(z)
        if self.st["current"]["U_first"] is None:
            self.st["current"]["U_first"] = float(p["U"])
        return float(p["U"]), p["grad"].ravel()

    def record(self, z, kind):
        """The log of P2: the energy by term, the gate, the lean, the largest change between neighboring free nodes."""
        last = getattr(self, "last", None)
        p = last["p"] if last is not None and np.array_equal(last["x"], z) else self.evaluate(z)
        m6 = np.asarray(z, float).reshape(self.mod.shape6)
        e = per_length(plane_terms(self.mod, m6), self.mod.x)
        r = dict(it=int(self.st["iteration"]), kind=kind, U=float(p["U"]), U2=float(p["U2"]), U4=float(p["U4"]), UV=float(p["UV"]), gate=float(np.abs(p["grad"]).max() / self.mod.h ** 3),
                 per_length=e["mid"], per_length_box=e["box"], lean=lean_of(m6, self.mod.x), jump=jump_of(m6))
        self.st["log"].append(r)
        self.ctx.log(f"{self.tag} it {r['it']} {kind} U {r['U']:.12f} gate {r['gate']:.3e} per length {e['mid']['total']:.8f} "
                     f"(box {e['box']['total']:.8f}) lean {r['lean']:.3e} jump {r['jump']:.4f}")
        return r

    def save(self, kind, w=None, z=None):
        a = dict(identity=np.array(self.ctx.identity), kind=np.array(kind), st=np.array(json.dumps(RD3.jsonable(self.st))))
        if w is not None:
            a.update(w.arrays())
        if z is not None:
            a["z"] = np.asarray(z)
        save_npz(self.ck, **a)
        self.saved_at = time.time()

    def on_iter(self, w):
        st = self.st
        st["iteration"] += 1
        it = st["iteration"]
        if it % LOG_EVERY == 0:
            self.record(w.x, "log")
        if it >= self.cap:
            self.capped = np.array(w.x, copy=True)
            return "halt"
        why = self.ctx.interrupted(it)
        if why is not None:
            self.save("segment", w)
            return why
        if time.time() - self.saved_at > self.ctx.save_seconds:
            self.save("segment", w)
        return None

    def progress(self):
        return dict(tag=self.tag, iteration=self.st["iteration"], segments_ended=len(self.st["segments"]))

    def run(self):
        """Returns (record, m6) at the end; raises Interrupted where the run was asked to stop."""
        sp, ctx = self.sp, self.ctx
        if self.done.exists():
            with np.load(self.field, allow_pickle=False) as q:
                return read_json(self.done), np.array(q["m6"])
        self.mod = make_model(sp)
        x = self.mod.x
        assert np.allclose(x, S.grid(sp["h"], sp["half"])), "the grid of the model differs from the grid of the seeds"
        self.saved_at = time.time()
        self.capped = None
        w = z0 = None
        if self.ck.exists():
            with np.load(self.ck, allow_pickle=False) as q:
                self.st = json.loads(str(q["st"]))
                if str(q["kind"]) == "segment":
                    w = Workspace.load(q)
                else:
                    z0 = np.array(q["z"])
            self.st["resumes"].append(self.st["iteration"])
            ctx.log(f"{self.tag} continues at iteration {self.st['iteration']} ({'inside a segment' if w is not None else 'at a restart'})")
        else:
            seed = self.seed6 if self.seed6 is not None else line_seed(x, sp["delta"], sp["cls"], sp["rs"], sp["eps"], ctx.cfg["lean_width"])
            z0 = np.asarray(seed, float).reshape(-1).copy()
            self.st = dict(iteration=0, nfev=0, segments=[], log=[], resumes=[], current=None)
            why = ctx.interrupted(0)
            if why is not None:
                raise Interrupted(why, self.progress())
            r = self.record(z0, "seed")
            self.st.update(U_seed=r["U"], gate_seed=r["gate"])
        st = self.st
        end = None
        while end is None:
            resumed = w is not None
            if not resumed:
                k = len(st["segments"]) + 1
                st["current"] = dict(k=k, start_iteration=st["iteration"], U_first=None, **self.settings(k))
                w = Workspace(z0)
            cur = st["current"]
            k = cur["k"]
            left = self.cap - cur["start_iteration"]
            why = run_segment(w, self.fun, cur["ftol"], cur["gtol"], max(left, 1), 20 * CAP, self.on_iter, resumed)
            if why in STOPPED:
                raise Interrupted(why, self.progress())
            st["nfev"] += w.nfev
            zs = self.capped if self.capped is not None else np.array(w.x, copy=True)
            iters = st["iteration"] - cur["start_iteration"]
            seg = dict(cur, end_iteration=st["iteration"], iterations=iters)
            if self.capped is not None:
                r = self.record(zs, "cap")
                seg.update(message="the iteration cap", label="CAPPED", gate=r["gate"], U_stop=r["U"], U2=r["U2"], U4=r["U4"], UV=r["UV"], reads=None, cap=True)
                st["segments"].append(seg)
                end = "CAPPED"
            else:
                r = self.record(zs, "stop")
                reads = R40.stop_reads(zs.reshape(self.mod.shape6), x, sp["delta"], sp["delta"])
                seg.update(message=w.message(), label=stop_label(r["gate"], self.bar), gate=r["gate"], U_stop=r["U"], U2=r["U2"], U4=r["U4"], UV=r["UV"], reads=reads)
                if k > 1:
                    prev = st["segments"][-1]["reads"]
                    seg["restart_moved"] = bool(R40.restart_moved(prev, reads))
                st["segments"].append(seg)
                end = decide(r["gate"], k, iters, self.bar)
            st["current"] = None
            ctx.log(f"{self.tag} segment {k} ended at iteration {st['iteration']} ({iters}): {seg['message']}; gate {r['gate']:.3e}, bar {self.bar:.3e}")
            w = None
            if end is None:
                z0 = zs
                self.save("restart", z=z0)
        m6 = zs.reshape(self.mod.shape6)
        moved = [s["k"] - 1 for s in st["segments"] if s.get("restart_moved")]
        rec = dict(tag=self.tag, identity=ctx.identity, spec=sp, nodes=len(x), end=end, iteration=st["iteration"], evaluations=st["nfev"], gate=r["gate"], gate_bar=self.bar,
                   restart_tolerance=self.restart_tol, U=r["U"], U_seed=st["U_seed"], gate_seed=st["gate_seed"], restarts=len(st["segments"]) - 1,
                   restart_moved=bool(moved), restart_moved_at=moved, segments=st["segments"], resumes=st["resumes"], log=st["log"])
        save_npz(self.field, m6=m6, x=x, identity=np.array(ctx.identity))
        write_json(self.done, rec)
        if self.ck.exists():
            self.ck.unlink()
        ctx.log(f"{self.tag} END {end} at iteration {st['iteration']}, U {r['U']:.15g}")
        return rec, m6


def gives_read(rec):
    """P2, A3: only a CONVERGED end without the flag RESTART MOVED gives a read."""
    return bool(rec is not None and rec["end"] == "CONVERGED" and not rec["restart_moved"])


# ============================================================================= the stored ends of M5.63

def load_stored(sp):
    p = Path(sp["path"])
    d = read_json(p / f"{sp['row']}.end.json")
    with np.load(p / sp["row"] / "end.npz", allow_pickle=False) as z:
        m6, x = np.array(z["m6"], float), np.array(z["x"], float)
    assert len(x) == row_nodes(sp) and abs(x[-1] - sp["half"]) < 1e-9, "the stored end is on another grid"
    return d, m6, x


def stored_files(cfg):
    out = []
    for sp in list(cfg["stored"].values()) + [cfg["ct6"]["stored"]]:
        p = Path(sp["path"])
        out += [p / f"{sp['row']}.end.json", p / sp["row"] / "end.npz"]
    return out


# ============================================================================= the controls that are pool items

def slopes(per, halves, unit):
    return [float((b - a) / np.log(h2 / h1) / unit) for a, b, h1, h2 in zip(per, per[1:], halves, halves[1:])]


def control_ct1(ctx):
    """The log law on the analytic lines, not relaxed: the slope of U2 per length in ln H over pi L1 delta^2."""
    c = ctx.cfg["ct1"]
    unit = np.pi * c["L1"] * c["delta"] ** 2
    out = {}
    for cls in "IK":
        per, box = [], []
        for H in c["halves"]:
            mod = make_model(dict(half=H, h=c["h"], delta=c["delta"], L1=c["L1"]))
            e = per_length(plane_terms(mod, line_seed(mod.x, c["delta"], cls, c["rs"])), mod.x)
            per.append(e["mid"]["U2"])
            box.append(e["box"]["U2"])
        out[cls] = dict(U2_per_length=per, U2_per_length_box=box, slope_over_unit=slopes(per, c["halves"], unit), slope_over_unit_box=slopes(box, c["halves"], unit))
    main = all(abs(s - 1.0) <= 0.01 for s in out["I"]["slope_over_unit"])
    other = all(abs(s - 1.0) > 0.01 for s in out["K"]["slope_over_unit"])
    return dict(met=bool(main and other), main_met=main, other_returns_other=other, bar="within 0.01 of 1 on both intervals", halves=c["halves"],
                unit=unit, numbers=out, other_expected=((1 - c["delta"]) / c["delta"]) ** 2, note="the seeds; the ladder half is read by --reads")


def rerun_control(ctx, tag, sp, L1_other, U_ref):
    """A stored end again by this driver, and the same start at another L1."""
    rec, _ = Descent(f"{tag}.main", sp, ctx).run()
    rel = abs(rec["U"] - U_ref) / abs(U_ref)
    main = rec["end"] == "CONVERGED" and rel <= 1e-9
    oth, _ = Descent(f"{tag}.other", dict(sp, L1=L1_other), ctx).run()
    rel_o = abs(oth["U"] - U_ref) / abs(U_ref)
    keep = ("end", "iteration", "gate", "gate_bar", "U", "restarts", "restart_moved")
    return dict(main_met=bool(main), other_returns_other=bool(rel_o > 1e-9), bar="CONVERGED, U within 1e-9 relative", U_stored=U_ref,
                rerun=dict({k: rec[k] for k in keep}, relative_difference=rel), other=dict({k: oth[k] for k in keep}, L1=L1_other, relative_difference=rel_o))


def control_ct2(ctx):
    c = ctx.cfg["ct2"]
    sp = ctx.cfg["stored"][c["stored"]]
    d, m6, _ = load_stored(sp)

    def total(L1):
        p = make_model(dict(sp, L1=L1)).evaluate(m6, 0.0, need_grad=False, need_I=False)
        return dict(U2=float(p["U2"]), U4=float(p["U4"]), UV=float(p["UV"]), sum=float(p["U2"] + p["U4"] + p["UV"]))
    a, b = total(sp["L1"]), total(c["L1_other"])
    terms = abs(a["sum"] - d["U"]) <= 1e-12
    terms_other = abs(b["sum"] - d["U"]) > 1e-12
    r = rerun_control(ctx, "CT2", {k: v for k, v in sp.items() if k not in ("path", "row")}, c["L1_other"], d["U"])
    r.update(terms=dict(a, stored_U=d["U"], difference=a["sum"] - d["U"], bar=1e-12, met=bool(terms)), terms_other=dict(b, L1=c["L1_other"], difference=b["sum"] - d["U"]))
    r["main_met"] = bool(r["main_met"] and terms)
    r["other_returns_other"] = bool(r["other_returns_other"] and terms_other)
    r["met"] = bool(r["main_met"] and r["other_returns_other"])
    return r


def control_ct6(ctx):
    c = ctx.cfg["ct6"]
    sp = c["stored"]
    d, _, _ = load_stored(sp)
    r = rerun_control(ctx, "CT6", {k: v for k, v in sp.items() if k not in ("path", "row")}, c["L1_other"], d["U"])
    if c.get("U") is not None:
        r["stored_U_is_that_of_the_plan"] = bool(d["U"] == c["U"])
        r["main_met"] = bool(r["main_met"] and r["stored_U_is_that_of_the_plan"])
    r["met"] = bool(r["main_met"] and r["other_returns_other"])
    return r


def control_ct3(ctx):
    c = ctx.cfg["ct3"]
    d = c["delta"]
    mod = make_model(c)
    x = mod.x
    mod0 = make_model(dict(c, L1=0.0))
    up = line_seed(x, d, "I", c["rs"])
    seeds = dict(upright=up, leaning=line_seed(x, d, "I", c["rs"], c["eps"], ctx.cfg["lean_width"]), broken=broken_seed(x, d, c["rs"], c["z_cut"]))
    n = {}
    for k, m6 in seeds.items():
        n[k] = dict(lean=lean_of(m6, x), jump=jump_of(m6), U=float(mod.evaluate(m6, 0.0, need_grad=False, need_I=False)["U"]),
                    U_without_quadratic_term=float(mod0.evaluate(m6, 0.0, need_grad=False, need_I=False)["U"]))
    a = n["leaning"]["lean"] > LEAN_BAR and n["leaning"]["U"] > n["upright"]["U"]
    b = n["broken"]["jump"] >= 0.5 * d and abs(n["broken"]["jump"] - d) <= 1e-6
    o = n["upright"]["lean"] <= 1e-12 and n["upright"]["jump"] < 0.5 * d
    return dict(met=bool(a and b and o), main_met=bool(a and b), other_returns_other=bool(o), numbers=n, delta=d,
                bar="lean above 0.01 and U above the upright seed's; a largest change of delta (to 1e-6), a break")


def control_ct4(ctx):
    out = []
    ok = other = True
    for c in ctx.cfg["ct4"]["cases"]:
        x, d = S.grid(c["h"], c["half"]), c["delta"]
        cube = S.plane_cube(S.plane_m6(x, lambda X, Y, Z: S.line_x(X, Y, Z, d, "I", c["rs"])))
        wide = S.plane_cube(S.plane_m6(x, lambda X, Y, Z: S.line_x(X, Y, Z, d, "I", 2 * c["rs"])))
        cf = RD3.closed_rc(d, "I", c["rs"])
        q = line_class(cube, x, d)
        rc, rw = core_radius(cube, x, d), core_radius(wide, x, d)
        e = abs(rc - cf) / cf if rc is not None else None
        ew = abs(rw - cf) / cf if rw is not None else None
        good = q["around"] == "I" and q["beside"] == "1" and e is not None and e <= 0.08
        bad = ew is None or ew > 0.08
        ok &= good
        other &= bad
        out.append(dict(c, class_around=q["around"], class_beside=q["beside"], r_c=rc, closed_form=cf, relative_error=e, met=bool(good),
                        r_c_twice_the_blend=rw, relative_error_twice_the_blend=ew))
    return dict(met=bool(ok and other), main_met=bool(ok), other_returns_other=bool(other), cases=out, bar="I around, 1 beside, r_c within 8 percent of the closed form")


CONTROL_FN = dict(CT1=control_ct1, CT2=control_ct2, CT3=control_ct3, CT4=control_ct4, CT6=control_ct6)


# ============================================================================= --one

def run_row(ctx, name):
    sp = ctx.cfg["rows"][name]
    rec, m6 = Descent(name, sp, ctx).run()
    return dict(status="cap" if rec["end"] == "CAPPED" else "end", result=rec, gives_read=gives_read(rec), reads=reads_p3(make_model(sp), m6, sp["cls"]))


def alive(pid):
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


def take_lock(lock):
    """Creates the lock, or returns False where a living process holds it."""
    lock.parent.mkdir(parents=True, exist_ok=True)
    for _ in range(2):
        try:
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, f"{os.getpid()}\n".encode())
            os.close(fd)
            return True
        except FileExistsError:
            pid = (lock.read_text().split() or ["0"])[0]
            if pid == "0" or alive(int(pid)):
                return False
            lock.unlink(missing_ok=True)
    return False


def one(ctx, name, k=None):
    """Runs or continues one item; returns the exit code. Every way out of a run writes the item's file; a refusal
    changes nothing."""
    if name not in item_list(ctx.cfg):
        print(f"no such item: {name}")
        return 2
    lock = ctx.states / f"{name}.lock"
    if not take_lock(lock):  # before anything is read or deleted
        print(f"{name} is running in another process; nothing was run")
        return 0
    try:
        return one_locked(ctx, name, k)
    finally:
        lock.unlink(missing_ok=True)


def one_locked(ctx, name, k):
    run_dir, cfg = ctx.run_dir, ctx.cfg
    items = item_list(cfg)
    f = item_file(run_dir, name)
    old = read_json(f)
    control = items[name]["kind"] == "control"
    history = (old or {}).get("history", [])
    attempt = (old or {}).get("tries", 0) if (old or {}).get("status") in STOPPED + ("fault",) else None
    if old is not None and old["status"] in FINISHED:
        if not (control and k is not None and old["met"] is False and k == old["tries"] + 1 and k <= TRIES):
            print(f"{name} has ended already ({old['status']}); nothing was run")
            if old.get("identity") != ctx.identity:
                print(f"refused: its result was written under another identity ({old.get('identity')})")
                return 4
            return 0
        history = history + [{q: v for q, v in old.items() if q != "history"}]
        attempt = k
        for p in ctx.states.glob(f"{name}.*"):  # a new try starts anew
            if p.suffix != ".lock":
                p.unlink()
    other = {q: v for q, v in state_identities(ctx.states, name).items() if v != ctx.identity}
    if other:
        print(f"refused: a state of {name} was written under another identity, nothing was changed: {json.dumps(other)}; this one is {ctx.identity}")
        return 4
    attempt = attempt or 1
    base = dict(name=name, identity=ctx.identity, kind=items[name]["kind"], nodes=items[name]["nodes"], cost_at_cap=items[name]["cost"], tries=attempt, history=history,
                power_guard=ctx.guard_note)
    ctx.log(f"{name} starts, try {attempt}")
    code = 0
    try:
        if control:
            why = ctx.interrupted(0)
            if why is not None:
                raise Interrupted(why, None)
            r = CONTROL_FN[name](ctx)
            write_json(f, dict(base, status="end", **r))
            m = run_dir / f"CHECKS_NOT_MET_{name}"
            if not r["met"]:
                mark(run_dir, m.name, f"try {attempt} of {TRIES}: main {r['main_met']}, the other input returned the other answer: {r['other_returns_other']}")
            elif m.exists():
                m.unlink()
        else:
            write_json(f, dict(base, **run_row(ctx, name)))
    except Interrupted as e:
        write_json(f, dict(base, status=e.why, progress=e.progress, met=None, note="not read; the same command continues it"))
        ctx.log(f"{name} stopped: {e.why} {e.progress}")
    except Exception:  # noqa: BLE001
        tb = traceback.format_exc()
        write_json(f, dict(base, status="fault", met=None, traceback=tb))
        mark(run_dir, "CODE_FAULT", f"{name}\n{tb}")
        ctx.log(tb)
        code = 3
    return code


# ============================================================================= --next, --status

def read_cuts(run_dir, cfg):
    """cuts.txt: one name per line, an item or a row of the plan (T10-12). Cutting K30-12 cuts CT6 with it (A4)."""
    f = Path(run_dir) / "cuts.txt"
    names = {ln.split("#")[0].strip() for ln in f.read_text().splitlines()} - {""} if f.exists() else set()
    cut = {n for n in item_list(cfg) if n in names or (n in cfg["rows"] and cfg["rows"][n]["family"] in names)}
    if all(k in cut for k in cfg["k_rows"]):
        cut.add("CT6")
    return cut


def control_state(it, cut):
    """'met', 'open' (no result, stopped, or not met with tries left), 'not met' (the tries used, or cut)."""
    if cut:
        return "not met"
    if it is None or it["status"] not in FINISHED:
        return "open"
    if it["met"]:
        return "met"
    return "not met" if it["tries"] >= TRIES else "open"


def next_items(run_dir, cfg, identity=None):
    run_dir = Path(run_dir)
    identity = identity or my_identity()
    items = item_list(cfg)
    cut = read_cuts(run_dir, cfg)
    res = {n: read_json(item_file(run_dir, n)) for n in items}
    ctl = {n: control_state(res[n], n in cut) for n in CONTROLS}
    ready, held = [], []
    for n, it in items.items():
        if n in cut or res[n] is not None:
            continue
        if any(ctl[g] == "open" for g in guards_of(cfg, n)):
            held.append(n)
        else:
            ready.append(dict(name=n, **it))
    ready.sort(key=lambda q: (q["kind"] != "control", -q["cost"], q["name"]))
    other = [n for n in items if res[n] is not None and res[n].get("identity") != identity]
    to_continue = [n for n in items if n not in cut and res[n] is not None and res[n]["status"] in STOPPED]
    more = dict(held=held, to_continue=[n for n in to_continue if n not in other], other_identity=other)
    faults = [n for n in items if res[n] is not None and res[n]["status"] == "fault"]
    m = run_dir / "CODE_FAULT"
    if faults or m.exists():
        named = faults or [(m.read_text().split("\n") or [""])[0]]
        return dict(ready=[], running_ok=True, done=False, blocked="CODE_FAULT: " + ", ".join(named), **more)
    blocked = None
    not_met = [n for n in CONTROLS if n not in cut and res[n] is not None and res[n]["status"] in FINISHED and not res[n]["met"]]
    for n in not_met:
        if ctl[n] == "open" and any(n in guards_of(cfg, q) for q in held):
            blocked = f"CHECKS_NOT_MET_{n}"
            break
    return dict(ready=ready, running_ok=True, done=not (ready or held or to_continue), blocked=blocked, **more)


def status_table(run_dir, cfg):
    cut = read_cuts(run_dir, cfg)
    lines = ["%-22s %-8s %5s  %s" % ("item", "kind", "nodes", "state")]
    for n, it in item_list(cfg).items():
        r = read_json(item_file(run_dir, n))
        lock = Path(run_dir) / "states" / f"{n}.lock"
        running = lock.exists() and alive(int(lock.read_text().split()[0]))
        if n in cut:
            s = "cut"
        elif running:
            s = "running"
        elif r is None:
            s = "missing"
        elif r["status"] not in FINISHED:
            s = f"{r['status']} {json.dumps(r.get('progress'))}"
        elif it["kind"] == "control":
            s = f"finished, {'met' if r['met'] else 'NOT MET'}, try {r['tries']}"
        else:
            s = f"finished, {r['result']['end']} at iteration {r['result']['iteration']}"
        lines.append("%-22s %-8s %5d  %s" % (n, it["kind"], it["nodes"], s))
    return "\n".join(lines)


# ============================================================================= the words of P4

def plateau_of(log):
    """P4: the energy per length at the smallest gate among the first 1000 iterations, logged every 100. A stop of a
    segment is not one of those records."""
    c = [r for r in log if r["kind"] == "log" and 0 < r["it"] <= 1000 and r["it"] % LOG_EVERY == 0]
    if not c:
        return None
    b = min(c, key=lambda r: r["gate"])
    return dict(it=b["it"], gate=b["gate"], mid=b["per_length"]["total"], box=b["per_length_box"]["total"])


def missing_controls(met, need):
    return [n for n in need if not met.get(n)]


def words_quadratic(lean, ref, met):
    """UPRIGHT IS LOWEST, LEANS or no word. lean, ref: dict(gives_read, e, lean) of T40-12 from its leaning start and of
    the upright end, or None. met: the controls met."""
    need = ("CT1", "CT1 ladder", "CT2", "CT3")
    why = [f"control {n} not met" for n in missing_controls(met, need)]
    for who, r in (("the leaning row", lean), ("the upright row", ref)):
        if r is None:
            why.append(f"{who} has no finished result")
        elif not r["gives_read"]:
            why.append(f"{who} gives no read")
    rel = None
    if lean is not None and ref is not None:
        rel = (lean["e"] - ref["e"]) / ref["e"]
    out = dict(word=None, relative_difference=rel, lean=None if lean is None else lean["lean"], reasons=why, needs=list(need))
    if why:
        return out
    if abs(rel) <= 1e-4 and lean["lean"] < LEAN_BAR:
        out["word"] = "UPRIGHT IS LOWEST"
    elif rel < -1e-4 and lean["lean"] >= LEAN_BAR:
        out["word"] = "LEANS"
    else:
        out["reasons"] = ["an end that is higher" if rel > 1e-4 else ("a lower end without a lean" if rel < -1e-4 else "the energy of the upright end with a lean")]
    return out


def fall(r, pl, key):
    """The share by which the energy per length of a row lies under the plateau. key: 'mid' (P3) or 'box'."""
    return (pl[key] - r["e"][key]) / pl[key]


def z_outcomes(table, key):
    """The three conditions of P4 at every spacing with the energies of one read, and the words they give."""
    det = {}
    for h, t in table.items():
        up = t["up"]
        pl = up["plateau"] if up is not None else None
        rows = [r for r in [up] + t["leaning"] if r is not None]
        d = dict(hold={}, brk=False, lean=[])
        if pl is not None:
            d["hold"] = {r["name"]: bool(r["converged"] and abs(fall(r, pl, key)) <= 0.01 and r["lean"] < LEAN_BAR and not r["is_break"]) for r in rows}
            d["brk"] = bool(fall(up, pl, key) > 0.05 and up["is_break"])
            d["lean"] = [r["name"] for r in t["leaning"] if r is not None and fall(r, pl, key) > 0.05 and r["lean"] >= LEAN_BAR and not r["is_break"]]
        d["holds"] = len(d["hold"]) == 1 + len(t["leaning"]) and all(d["hold"].values())
        det[h] = d
    words = []
    if det and all(d["holds"] for d in det.values()):
        words.append("HOLDS UPRIGHT")
    if any(d["brk"] for d in det.values()):
        words.append("LEAVES BY A BREAK OF THE GRID")
    if det and all(d["lean"] for d in det.values()):
        words.append("LEAVES BY LEANING")
    return words, det


def box_sentences(table, mid, box):
    """Where the whole box alone would have given another outcome: one sentence per word, with both percentages."""
    out = []
    for word in ("HOLDS UPRIGHT", "LEAVES BY A BREAK OF THE GRID", "LEAVES BY LEANING"):
        if (word in mid[0]) == (word in box[0]):
            continue
        names = []
        for h, t in table.items():
            a, b = mid[1][h], box[1][h]
            for r in [t["up"]] + t["leaning"]:
                if r is None:
                    continue
                n = r["name"]
                differs = {"HOLDS UPRIGHT": a["hold"].get(n) != b["hold"].get(n), "LEAVES BY LEANING": (n in a["lean"]) != (n in b["lean"]),
                           "LEAVES BY A BREAK OF THE GRID": r is t["up"] and a["brk"] != b["brk"]}[word]
                if differs:
                    pl = t["up"]["plateau"]
                    names.append("%s %.2f percent under the plateau on the middle half and %.2f percent on the whole box" % (n, 100 * fall(r, pl, "mid"), 100 * fall(r, pl, "box")))
        gave = "was given by the read of P3 and the whole box alone would not have given it" if word in mid[0] else "was not given by the read of P3 and the whole box alone would have given it"
        out.append(f"{word} {gave}: " + "; ".join(names))
    return out


def words_no_quadratic(table, met):
    """The words without the quadratic term, by the read of P3 (the middle half). table: spacing -> dict(up=r,
    leaning=[r, ...]), r = None (no finished result) or dict(name, end, it, converged, e=dict(mid, box), lean, is_break,
    plateau (the upright rows)). The whole box is printed beside every number."""
    need = ("CT2", "CT3")
    why = [f"control {n} not met" for n in missing_controls(met, need)]
    mid, box = z_outcomes(table, "mid"), z_outcomes(table, "box")
    detail = {}
    for h, t in table.items():
        pl = t["up"]["plateau"] if t["up"] is not None else None
        rows = [r for r in [t["up"]] + t["leaning"] if r is not None]
        d = mid[1][h]
        detail[h] = dict(plateau=pl, holds=d["holds"], upright_leaves_by_a_break=d["brk"], leaning_starts_that_leave_by_leaning=d["lean"], without_a_result=1 + len(t["leaning"]) - len(rows),
                         rows=[dict(name=r["name"], end=r.get("end"), read_at_iteration=r.get("it"), e_mid=r["e"]["mid"], e_box=r["e"]["box"], lean=r["lean"], is_break=r["is_break"],
                                    percent_under_mid=None if pl is None else 100 * fall(r, pl, "mid"), percent_under_box=None if pl is None else 100 * fall(r, pl, "box")) for r in rows])
    words = [] if why else mid[0]
    return dict(words=words, no_word=not words, reasons=why, whole_box=[] if why else box_sentences(table, mid, box), detail=detail, needs=list(need))


# ============================================================================= the prints

def prints_row(sp, r, read):
    """P4 and A1, for a row with the quadratic term that gives a read."""
    if not read or sp["L1"] <= 0.0:
        return None
    e, d = r["per_length"], sp["delta"]
    u = np.pi * sp["L1"] * d * d
    a = AUTHOR_W.get(d)
    return dict(T_over_L1_delta2=e["total"] / (sp["L1"] * d * d), w2=e["U2"] / u, w2V=(e["U2"] + e["UV"]) / u, w=e["total"] / u,
                ln_H_over_rc=None if not r["r_c"] else float(np.log(sp["half"] / r["r_c"])),
                author_over_half_pi=None if a is None else a / (np.pi / 2), ln_30=float(np.log(30.0)))


def exponents(cfg, table):
    out = []
    for label, names in cfg["exponents"]:
        for a, b in zip(names, names[1:]):
            ra, rb = table.get(a), table.get(b)
            v = None
            if ra and rb and ra["gives_read"] and rb["gives_read"]:
                v = float(np.log(ra["reads"]["per_length"]["total"] / rb["reads"]["per_length"]["total"]) / np.log(ra["spec"]["delta"] / rb["spec"]["delta"]))
            out.append(dict(series=label, rows=[a, b], exponent=v))
    return out


def ladder_ct1(cfg, table):
    """The ladder half of CT1 (P5): within 0.05 of 1 on the relaxed box ladder."""
    c = cfg["ct1"]
    rs = [table.get(n) for n in cfg["ladder"]]
    if not all(r and r["gives_read"] for r in rs):
        return dict(met=False, reason="a row of the ladder gives no read", slope_over_unit=None, rows=cfg["ladder"])
    s = slopes([r["reads"]["per_length"]["U2"] for r in rs], c["halves"], np.pi * c["L1"] * c["delta"] ** 2)
    return dict(met=bool(all(abs(q - 1.0) <= 0.05 for q in s)), slope_over_unit=s, rows=cfg["ladder"], bar="within 0.05 of 1 on both intervals")


def read_ct5(cfg, table):
    """CT5 (P5): the logarithm between two boxes at one delta; printed, it guards no word."""
    out = []
    for c in cfg["ct5"]:
        a, b = table.get(c["scaled"]), table.get(c["fixed"])
        sa, sb = cfg["rows"][c["scaled"]], cfg["rows"][c["fixed"]]
        d = c["delta"]
        u = np.pi * sa["L1"] * d * d * np.log(sa["half"] / sb["half"])
        ratio = None
        if a and b and a["gives_read"] and b["gives_read"]:
            ratio = (a["reads"]["per_length"]["U2"] - b["reads"]["per_length"]["U2"]) / u
        k = []
        for sp in (sa, sb):  # the analytic K lines on the two grids, with one blend, that of the scaled row
            mod = make_model(sp)
            k.append(per_length(plane_terms(mod, line_seed(mod.x, d, "K", sa["rs"])), mod.x)["mid"]["U2"])
        rk = float((k[0] - k[1]) / u)
        out.append(dict(delta=d, rows=[c["scaled"], c["fixed"]], ratio=ratio, met=bool(ratio is not None and abs(ratio - 1.0) <= 0.05),
                        K_line_ratio=rk, K_line_expected=((1 - d) / d) ** 2, other_returns_other=bool(abs(rk - 1.0) > 0.05), bar="within 0.05 of 1"))
    return out


def print_a3(cfg, table, ct6_met, q_path):
    """A3: M, b and M^2 / b, without a word."""
    out = dict(b=[], M=[], ratios=[], pair=None, notes=[])
    bs = {}
    for n in cfg["k_rows"]:
        r = table.get(n)
        h = cfg["rows"][n]["h"]
        rec = dict(row=n, spacing=h, half_box=cfg["rows"][n]["half"], b=None)
        if not ct6_met:
            rec["why"] = "CT6 was not met (or was cut)"
        elif not (r and r["gives_read"]):
            rec["why"] = "the row gives no read"
        else:
            e = r["reads"]["per_length"]
            rec.update(b=e["total"], U2=e["U2"], U4=e["U4"], UV=e["UV"], r_c=r["reads"]["r_c"], label=None if r["reads"]["res"] else "UNRESOLVED")
            bs[n] = rec
        out["b"].append(rec)

    def no_ratio(why):
        out["notes"].append("M^2 / b was not formed: " + why)
    if q_path is None:
        no_ratio("no summary of part Q was given")
        return out
    try:
        entries = json.loads(Path(q_path).read_text())["a3_charge_energy"]
        assert isinstance(entries, list)
    except Exception as e:  # noqa: BLE001
        no_ratio(f"the summary of part Q was not read ({type(e).__name__})")
        return out

    def is_at(e, ladder, spacing, box=None):
        return e.get("ladder") == ladder and abs(e["spacing"] - spacing) < 1e-9 and (box is None or abs(e["half_box"] - box) < 1e-9)

    def m_of(e):
        tot = e["U2"] + e["U4"] + e["UV"]
        return dict(ladder=e["ladder"], half_box=e["half_box"], spacing=e["spacing"], start=e.get("start"), M=tot, U2=e["U2"], U4=e["U4"], UV=e["UV"],
                    terms_sum_to_U=bool(abs(tot - e["U"]) <= 1e-9 * abs(e["U"])))

    def good(e):
        return e.get("smooth") is True and e.get("converged") is True
    for e in entries:
        if (is_at(e, "QB", cfg["q_spacing"]) and good(e)) or (is_at(e, "QZ", cfg["q_spacing"]) and e.get("radius_given") is True):
            out["M"].append(m_of(e))
    pair = [[e for e in entries if is_at(e, "QB", h, cfg["q_pair_box"]) and good(e)] for h in (cfg["q_spacing"], cfg["q_fine"])]
    out["pair"] = [m_of(p[0]) for p in pair] if all(pair) else None
    if out["pair"] is None:
        out["notes"].append("M at two spacings was not printed: one of the two ends is missing or is not SMOOTH and CONVERGED")
    at = [e for e in entries if is_at(e, "QB", cfg["q_spacing"], cfg["k_ratio_box"])]
    use = [m_of(e) for e in at if good(e)]
    if not at:
        no_ratio("the entry of QB at the half-box of the line is missing")
    elif not use:
        no_ratio("the end of QB at the half-box of the line is not SMOOTH and CONVERGED")
    for n in cfg["k_rows"]:
        if use and n not in bs:
            no_ratio(f"b of {n} is not printed")
        for m in use:
            if not m["terms_sum_to_U"]:
                no_ratio("the three terms of the charge do not sum to its U")
            elif n in bs:
                b = bs[n]
                out["ratios"].append(dict(M2_over_b=m["M"] ** 2 / b["b"], M=m["M"], b=b["b"], charge_spacing=m["spacing"], charge_half_box=m["half_box"], charge_start=m["start"],
                                          line_row=n, line_spacing=b["spacing"], line_half_box=b["half_box"], label=b["label"]))
    return out


# ============================================================================= --reads

def fall_table(cfg, table):
    """P4, printed: is the fall slower in the larger box? The iterations at which the energy per length of an upright row
    was first 1 and 5 percent under its own plateau, and its place at the last state."""
    out = []
    for n in cfg["z_boxes"]:
        r = table.get(n)
        if not r:
            out.append(dict(row=n, result=None))
            continue
        pl = plateau_of(r["log"])
        rec = dict(row=n, half_box=r["spec"]["half"], plateau=pl)
        if pl is not None:
            for s in (0.01, 0.05):
                for k, key in (("mid", "per_length"), ("box", "per_length_box")):
                    hit = [q["it"] for q in r["log"] if q["it"] > pl["it"] and (pl[k] - q[key]["total"]) / pl[k] > s]
                    rec[f"first_{int(100 * s)}_percent_under_{k}"] = hit[0] if hit else None
            last = r["log"][-1]
            rec["last"] = dict(it=last["it"], under_mid=(pl["mid"] - last["per_length"]["total"]) / pl["mid"], under_box=(pl["box"] - last["per_length_box"]["total"]) / pl["box"])
        out.append(rec)
    return out


def do_reads(run_dir, cfg, q_path=None, identity=None):
    run_dir = Path(run_dir)
    identity = identity or my_identity()
    items = item_list(cfg)
    cut = read_cuts(run_dir, cfg)
    raw = {n: read_json(item_file(run_dir, n)) for n in items}
    table, not_read = {}, {}
    foreign = {n: f"written under another identity, {r.get('identity')}" for n, r in raw.items() if r is not None and r.get("identity") != identity}
    for n, sp in cfg["stored"].items():
        d, m6, _ = load_stored(sp)
        r = reads_p3(make_model(sp), m6, sp["cls"])
        table[n] = dict(name=n, spec=sp, source=f"the stored end {sp['row']} of M5.63", end=d["end"], iteration=d["iteration"], restarts=d["restarts"], gate_bar=GATE0,
                        restart_moved=d["restart_moved"], gives_read=gives_read(d), reads=r, log=[], segments=d["segments"], stored_U=d["U"], U_agrees=bool(abs(r["U"] - d["U"]) <= 1e-12 * abs(d["U"])))
    for n, sp in cfg["rows"].items():
        it = raw[n]
        if n in cut or it is None or it["status"] not in FINISHED:
            not_read[n] = "cut" if n in cut else ("missing" if it is None else it["status"])
            continue
        if n in foreign:
            not_read[n] = foreign[n]
            continue
        with np.load(run_dir / "states" / f"{n}.npz", allow_pickle=False) as z:
            if "identity" not in z.files or str(z["identity"]) != identity:
                not_read[n] = "its state was written under another identity"
                continue
            m6 = np.array(z["m6"])
        r = reads_p3(make_model(sp), m6, sp["cls"])
        same = RD3.jsonable(r) == it["reads"]
        rec = it["result"]
        table[n] = dict(name=n, spec=sp, source="this run", end=rec["end"], iteration=rec["iteration"], restarts=rec["restarts"], gate_bar=rec["gate_bar"],
                        restart_moved=rec["restart_moved"], gives_read=gives_read(rec), reads=r, log=rec["log"], segments=rec["segments"], reads_agree_with_the_item=same, resumes=rec["resumes"])
    not_read.update({n: foreign[n] for n in CONTROLS if n in foreign and n not in cut})
    ctl = {n: (raw[n] if n not in cut and n not in foreign and raw[n] is not None and raw[n]["status"] in FINISHED else None) for n in CONTROLS}
    met = {n: bool(c and c["met"]) for n, c in ctl.items()}
    lad = ladder_ct1(cfg, table)
    met["CT1 ladder"] = lad["met"]

    def t_view(n):
        r = table.get(n)
        return None if r is None else dict(gives_read=r["gives_read"], e=r["reads"]["per_length"]["total"], lean=r["reads"]["lean"])

    def z_view(n):
        r = table.get(n)
        if r is None:
            return None
        q = r["reads"]
        return dict(name=n, end=r["end"], it=r["iteration"], converged=r["gives_read"], e=dict(mid=q["per_length"]["total"], box=q["per_length_box"]["total"]), lean=q["lean"], is_break=q["is_break"],
                    plateau=plateau_of(r["log"]))
    zt = {h: dict(up=z_view(t["up"]), leaning=[z_view(n) for n in t["leaning"]]) for h, t in cfg["z_rows"].items()}
    for r in table.values():
        r["prints"] = prints_row(r["spec"], r["reads"], r["gives_read"]) if r["spec"]["cls"] == "I" else None
        r["guards_not_met"] = [g for g in guards_of(cfg, r["name"]) if not met[g]] if r["name"] in cfg["rows"] else []
    out = dict(part="T", identity=identity, rows=table, not_read=not_read, controls={n: ({k: v for k, v in c.items() if k != "history"} if c else None) for n, c in ctl.items()},
               controls_met=met, CT1_ladder=lad, CT5=read_ct5(cfg, table), exponents=exponents(cfg, table),
               words=dict(with_the_quadratic_term=words_quadratic(t_view(cfg["lean_row"]), t_view(cfg["lean_ref"]), met), without_the_quadratic_term=words_no_quadratic(zt, met)),
               fall_against_the_box=fall_table(cfg, table), a3=print_a3(cfg, table, met["CT6"], q_path),
               tries={n: (raw[n]["tries"] if raw[n] else 0) for n in CONTROLS})
    write_json(run_dir / "summary.json", out)
    (run_dir / "summary.md").write_text(summary_md(cfg, out))
    return out


def fmt(v, f="%.6f"):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    return f % v if isinstance(v, (int, float)) else str(v)


def md_table(head, rows):
    return ["| " + " | ".join(head) + " |", "|" + " --- |" * len(head)] + ["| " + " | ".join(str(c).replace("|", "\\|") for c in r) + " |" for r in rows] + [""]


def summary_md(cfg, out):
    L = ["# M5.65 part T: the reads", "", f"Identity of the scripts: `{out['identity']}`.", ""]
    w1, w2 = out["words"]["with_the_quadratic_term"], out["words"]["without_the_quadratic_term"]
    L += ["## The words", ""] + md_table(["Read On", "Word", "Reasons"], [
        ["T40-12, with the quadratic term", w1["word"] or "no word", "; ".join(w1["reasons"])],
        ["Z40-12, without it", " and ".join(w2["words"]) or "no word", "; ".join(w2["reasons"])]])
    L += [q + "." for q in w2["whole_box"]] + ([""] if w2["whole_box"] else [])
    L += ["The numbers behind the words on Z40-12. The words read the middle half (P3); the whole box is a print.", ""]
    z = []
    for t in w2["detail"].values():
        pl = t["plateau"]
        for r in t["rows"]:
            z.append([r["name"], r["end"], r["read_at_iteration"], fmt(pl and pl["it"], "%d"), fmt(pl and pl["mid"]), fmt(r["e_mid"]), fmt(r["percent_under_mid"], "%.2f"), fmt(pl and pl["box"]),
                      fmt(r["e_box"]), fmt(r["percent_under_box"], "%.2f"), fmt(r["lean"], "%.2e"), fmt(r["is_break"])])
    L += md_table(["Row", "End", "Read At Iteration", "Plateau At Iteration", "Plateau", "Last State", "Percent Under", "Plateau, Whole Box", "Last State, Whole Box", "Percent Under, Whole Box", "Lean", "Break"], z)
    L += ["## The controls", ""] + md_table(["Control", "Met", "Tries"], [[n, "no result" if out["controls"][n] is None else fmt(out["controls_met"][n]), out["tries"][n]] for n in CONTROLS]
                                            + [["CT1, the ladder", fmt(out["CT1_ladder"]["met"]) + " " + str(out["CT1_ladder"]["slope_over_unit"]), ""]]
                                            + [[f"CT5 at {c['delta']}", f"{fmt(c['met'])}: {fmt(c['ratio'], '%.4f')}; the K lines {c['K_line_ratio']:.2f}", ""] for c in out["CT5"]])
    head = ["Row", "End", "Iterations", "Restarts", "Gate", "Bar", "Read", "U2", "U4", "UV", "Sum", "Sum, Whole Box", "r_c", "Class", "Beside", "Lean", "Jump", "RES", "Flags"]
    body = []
    for n, r in out["rows"].items():
        q = r["reads"]
        fl = (["RESTART MOVED"] if r["restart_moved"] else []) + (["BREAK"] if q["is_break"] and r["spec"]["cls"] == "I" else []) + [f"{g} not met" for g in r["guards_not_met"]]
        fl += [] if r.get("reads_agree_with_the_item", True) and r.get("U_agrees", True) else ["READS DIFFER FROM THE RECORD"]
        e = q["per_length"]
        body.append([n, r["end"], r["iteration"], r["restarts"], fmt(q["gate"], "%.2e"), fmt(r["gate_bar"], "%.2e"), fmt(r["gives_read"]), fmt(e["U2"]), fmt(e["U4"]), fmt(e["UV"]),
                     fmt(e["total"]), fmt(q["per_length_box"]["total"]), fmt(q["r_c"], "%.4f"), q["class_around"], q["class_beside"], fmt(q["lean"], "%.2e"), fmt(q["jump"], "%.4f"), fmt(q["res"]), ", ".join(fl)])
    L += ["## The rows", "", "Energies per length by the read of P3, on the last state of the row. A row whose column Read says no gives no weight per length. "
          "On a line of class K the columns Lean and Jump hold the turn of the long axis that is the line itself.", ""] + md_table(head, body)
    if out["not_read"]:
        L += ["Not read: " + ", ".join(f"{n} ({s})" for n, s in out["not_read"].items()) + ".", ""]
    stops = []
    for n, r in out["rows"].items():
        for g in r["segments"]:
            stops.append([n, f"stop of segment {g['k']}", g["end_iteration"], g.get("label") or g.get("s4_word"), fmt(g["gate"], "%.2e"), fmt(g["U_stop"], "%.10f")]
                         + [fmt(g.get(k), "%.10f") for k in ("U2", "U4", "UV")])
        q = r["reads"]
        stops.append([n, "end", r["iteration"], r["end"], fmt(q["gate"], "%.2e")] + [fmt(q[k], "%.10f") for k in ("U", "U2", "U4", "UV")])
    L += ["## Every end and every stop", "", "Energies of the whole box. The record of M5.63 holds no terms at the stops of its two rows.", ""]
    L += md_table(["Row", "State", "Iteration", "Label", "Gate", "U", "U2", "U4", "UV"], stops)
    L += ["## The prints of P4 and A1", ""] + md_table(
        ["Row", "T / (L1 delta^2)", "w2", "w2V", "w", "ln(H / r_c)", "The Author's Number Over pi/2", "ln 30"],
        [[n] + [fmt(r["prints"][k], "%.4f") for k in ("T_over_L1_delta2", "w2", "w2V", "w", "ln_H_over_rc", "author_over_half_pi", "ln_30")] for n, r in out["rows"].items() if r["prints"]])
    L += md_table(["Series", "Between", "Exponent"], [[e["series"], " and ".join(e["rows"]), fmt(e["exponent"], "%.4f") or "not formed"] for e in out["exponents"]])
    L += ["## The rows without the quadratic term, along the descent", ""]
    for n, r in out["rows"].items():
        if r["spec"]["L1"] > 0.0:
            continue
        last = r["log"][-1]["it"]
        pick = [q for q in r["log"] if q["it"] <= 1000 or q["it"] % 1000 == 0 or q["it"] == last or q["kind"] != "log"]
        L += [f"### {n}", ""] + md_table(["Iteration", "Kind", "U4", "UV", "Sum", "Sum, Whole Box", "Gate", "Lean", "Jump"], [
            [q["it"], q["kind"], fmt(q["per_length"]["U4"]), fmt(q["per_length"]["UV"]), fmt(q["per_length"]["total"]), fmt(q["per_length_box"]["total"]), fmt(q["gate"], "%.2e"),
             fmt(q["lean"], "%.2e"), fmt(q["jump"], "%.4f")] for q in pick])
    L += ["The full series, every 100 iterations, is in summary.json.", "", "## The fall against the box", ""]
    L += md_table(["Row", "First 1 Percent Under Its Plateau", "First 5 Percent Under", "Under At The Last State"], [
        [f["row"], fmt(f.get("first_1_percent_under_mid"), "%d"), fmt(f.get("first_5_percent_under_mid"), "%d"), fmt(f["last"]["under_mid"], "%.4f") if f.get("last") else ""] for f in out["fall_against_the_box"]])
    a = out["a3"]
    L += ["## The print of A3, without a word", ""] + md_table(["Row", "b", "U2", "U4", "UV", "r_c", "Label"], [
        [b["row"], fmt(b["b"]) or "not printed: " + b["why"], fmt(b.get("U2")), fmt(b.get("U4")), fmt(b.get("UV")), fmt(b.get("r_c"), "%.4f"), b.get("label") or ""] for b in a["b"]])
    L += md_table(["Ladder", "Half-Box", "Spacing", "Start", "M", "U2", "U4", "UV"], [[m["ladder"], m["half_box"], m["spacing"], m["start"], fmt(m["M"], "%.4f"), fmt(m["U2"], "%.4f"), fmt(m["U4"], "%.4f"), fmt(m["UV"], "%.4f")]
                                                                                       for m in a["M"] + [dict(p, ladder=p["ladder"] + ", the pair of spacings") for p in (a["pair"] or [])]])
    L += md_table(["M^2 / b", "M", "Charge: Spacing, Half-Box", "b", "Line: Spacing, Half-Box", "Label"], [
        [fmt(r["M2_over_b"], "%.3f"), fmt(r["M"], "%.4f"), f"{r['charge_spacing']}, {r['charge_half_box']}", fmt(r["b"]), f"{r['line_spacing']}, {r['line_half_box']}", r["label"] or ""] for r in a["ratios"]])
    L += [n + "." for n in a["notes"]] + [""]
    return "\n".join(L)


# ============================================================================= --rate, --freeze, the frozen folder

def rate(run_dir, cfg, name, iters):
    """iters iterations of an item's own descent (or evaluations of its own largest grid), nothing kept as a result."""
    items = item_list(cfg)
    if name in cfg["rows"]:
        sp = cfg["rows"][name]
    elif name == "CT2":
        sp = cfg["stored"][cfg["ct2"]["stored"]]
    elif name == "CT6":
        sp = cfg["ct6"]["stored"]
    else:
        sp = dict(cls="I", delta=cfg["ct1"]["delta"], L1=cfg["ct1"]["L1"], rs=cfg["ct1"]["rs"], eps=0.0, half=items[name]["nodes"] * 0.15, h=0.3)
        sp["half"] = 0.3 * (items[name]["nodes"] - 1) / 2
    mod = make_model(sp)
    z = line_seed(mod.x, sp["delta"], sp["cls"], sp["rs"], sp["eps"], cfg["lean_width"]).reshape(-1)
    mod.evaluate(z, 0.0, need_grad=True, need_I=False)  # the compiled kernel is loaded before the clock starts

    def fun(q):
        p = mod.evaluate(q, 0.0, need_grad=True, need_I=False)
        return float(p["U"]), p["grad"].ravel()
    w = Workspace(z)
    t0 = time.time()
    run_segment(w, fun, 1e-15, 0.0, iters, 20 * CAP, lambda q: None)
    sec = time.time() - t0
    out = dict(name=name, nodes=len(mod.x), iterations=w.nit, evaluations=w.nfev, node_evaluations=w.nfev * len(mod.x) ** 3, seconds=sec)
    write_json(Path(run_dir) / "rate" / f"{name}.json", out)
    return out


def imported_scripts():
    """This script and every script of its folder that it imported."""
    out = {Path(__file__).resolve()}
    for m in list(sys.modules.values()):
        f = getattr(m, "__file__", None)
        if f and Path(f).resolve().parent == HERE:
            out.add(Path(f).resolve())
    return sorted(out)


def hash_lines(folder):
    return sorted(f"{sha(p)}  {p.name}" for p in Path(folder).glob("*.py"))


def identity(lines):
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def freeze(run_dir, cfg):
    fz = Path(run_dir) / "scripts_frozen"
    if fz.exists():
        raise SystemExit("scripts_frozen exists already; nothing was written")
    fz.mkdir(parents=True)
    for p in imported_scripts():
        shutil.copyfile(p, fz / p.name)
    lines = hash_lines(fz)
    (fz / "SHA256SUMS").write_text("\n".join(lines) + "\n")
    (fz / "INPUTS.json").write_text(json.dumps({f"{p.parent.name}/{p.name}": sha(p) for p in stored_files(cfg)}, indent=1) + "\n")
    (fz / "IDENTITY").write_text(identity(lines) + "\n")
    return fz


def frozen_problem(run_dir, cfg):
    """None when this script runs from the frozen folder and every hash there stands."""
    fz = Path(run_dir).resolve() / "scripts_frozen"
    if not (fz / "IDENTITY").exists():
        return "the scripts are not frozen"
    if HERE != fz:
        return "the running script is not the frozen one"
    lines = hash_lines(fz)
    if lines != (fz / "SHA256SUMS").read_text().split("\n")[:-1] or identity(lines) != (fz / "IDENTITY").read_text().strip():
        return "a frozen script changed"
    want = json.loads((fz / "INPUTS.json").read_text())
    if want != {f"{p.parent.name}/{p.name}": sha(p) for p in stored_files(cfg)}:
        return "a stored end changed"
    return None


# ============================================================================= the selftest

def toy_config(run_dir):
    """The same items at toy sizes: none of the grids, lengths, blends or boxes of a row or a control of the plan."""
    d1, d2, d3, dk = 0.44, 0.31, 0.23, 0.27
    H, h1, h2, rs = 4.4, 0.55, 0.44, 0.9
    c = real_config()
    dmap = {0.4: d1, 0.2: d2, 0.1: d3, 0.3: dk}
    emap = {0.0: 0.0, 0.1: 0.15, 0.3: 0.35}
    rows = {}
    for n, sp in c["rows"].items():
        d = dmap[sp["delta"]]
        q = dict(sp, delta=d, eps=emap[sp["eps"]], L1=0.05 if sp["L1"] else 0.0, rs=rs, half=H * sp["half"] / 12.0, h=h1 if sp["h"] == 0.3 else h2)
        if sp["family"] in ("T20-24", "T10-48"):
            f = d1 / d
            q.update(half=H * f, h=(h1 if abs(sp["h"] * sp["delta"] - 0.12) < 1e-9 else h2) * f, rs=rs * f)
        if sp["half"] == 9.0:
            q["half"] = 3.3
        if sp["half"] == 18.0:
            q["half"] = 6.6
        rows[n] = q
    st = Path(run_dir) / "stored"
    base = dict(path=str(st), cls="I", delta=d1, L1=0.05, half=H, rs=rs, eps=0.0, start="up")
    c.update(toy=True, cap=250, delta0=d1, lean_width=1.3, rows=rows,
             stored={"T40-12-h030-up": dict(base, row="toy-I-a", family="T40-12", h=h1), "T40-12-h025-up": dict(base, row="toy-I-b", family="T40-12", h=h2)},
             ct1=dict(delta=d1, L1=0.05, h=h1, rs=rs, halves=[3.3, 4.4, 6.6]), ct2=dict(stored="T40-12-h030-up", L1_other=0.2),
             ct3=dict(delta=d1, L1=0.05, half=H, h=h1, rs=rs, eps=0.35, z_cut=3.3),
             ct4=dict(cases=[dict(delta=d, half=H * d1 / d, h=h1 * d1 / d, rs=1.1 * d1 / d) for d in (d2, d3)]),
             ct6=dict(stored=dict(base, cls="K", row="toy-K", family="R-K40", h=h1, rs=1.0), L1_other=0.2, U=None),
             k_ratio_box=H, z_rows={"a": c["z_rows"]["0.3"], "b": c["z_rows"]["0.25"]})
    c["ct5"] = [dict(q, delta=dmap[q["delta"]]) for q in c["ct5"]]
    for d in (d1, d2, d3, dk):
        RD3.WINDOW.setdefault(d, (2.0, 9.0))
    return c


class Tests:
    def __init__(self):
        self.rows = []

    def check(self, name, ok, note=""):
        self.rows.append((name, bool(ok), str(note)))
        print(("ok    " if ok else "FAIL  ") + name + (f"  [{note}]" if note else ""), flush=True)


def fresh(p):
    if p.exists():
        shutil.rmtree(p)
    p.mkdir(parents=True)
    return p


def toy_run_dir(base, name, cap_in=3600.0):
    top = fresh(base / name)
    (top / "cap_epoch.txt").write_text(f"{time.time() + cap_in:.0f}\n")
    rd = top / "t"
    rd.mkdir()
    return rd


def make_toy_stored(rd, cfg, record):
    """The stored ends of the toys, by the continuation of record (m5_63_s40_run.run_cont) and not by this driver."""
    for sp in list(cfg["stored"].values()) + [cfg["ct6"]["stored"]]:
        x = S.grid(sp["h"], sp["half"])
        old = record.L1
        try:
            record.L1 = sp["L1"]
            d = record.run_cont(sp["row"], dict(delta=sp["delta"], h=sp["h"], step="six", eps=0.0), time.time() + 3600, lambda m: None, Path(sp["path"]) / sp["row"],
                                line_seed(x, sp["delta"], sp["cls"], sp["rs"]), x, test=dict(mode="selftest-cr"))
        finally:
            record.L1 = old
        write_json(Path(sp["path"]) / f"{sp['row']}.end.json", d)


def call(rd, *args, **kw):
    cmd = [sys.executable, "-I", "-B", str(Path(__file__).resolve()), "--run-dir", str(rd), "--toy"] + [str(a) for a in args]
    return subprocess.run(cmd, capture_output=True, text=True, timeout=280, **kw)


def st_instruments(T, base):
    from scipy.optimize import minimize
    rng = np.random.default_rng(65)
    # the terms
    sp = dict(half=3.0, h=0.5, delta=0.37, L1=0.08, cls="I", rs=0.8, eps=0.25)
    mod = make_model(sp)
    m6 = line_seed(mod.x, sp["delta"], "I", 0.8, 0.25, 1.1) + 0.05 * rng.standard_normal(mod.shape6)
    p = mod.evaluate(m6, 0.0, need_grad=False, need_I=False)
    pt = plane_terms(mod, m6)
    T.check("terms: the planes sum to U2, U4, UV of the evaluator of record", all(abs(pt[k].sum() - p[k]) <= 1e-12 * p[k] for k in ("U2", "U4", "UV")))
    e = per_length(pt, mod.x)
    k = np.where(np.abs(mod.x) <= 1.5 + 1e-9)[0]
    tot = pt["U2"] + pt["U4"] + pt["UV"]
    T.check("terms: the trapezoid over the middle half", abs(e["mid"]["total"] - (tot[k].sum() - 0.5 * (tot[k[0]] + tot[k[-1]])) / 3.0) < 1e-13)
    up6 = line_seed(mod.x, 0.37, "I", 0.8)
    pu = plane_terms(mod, up6)
    T.check("terms: an upright line gives one number on every inner plane", np.ptp(sum(pu.values())[1:-1]) < 1e-12)
    T.check("terms: another L1 changes U2 and the sum", abs(plane_terms(make_model(dict(sp, L1=0.2)), m6)["U2"].sum() / p["U2"] - 2.5) < 1e-12)
    sm = S.row_seed(S.grid(0.5, 5.0), 0.37, "I", 0.0)
    T.check("seed: at the blend 0.6 the upright seed is that of record", np.array_equal(line_seed(S.grid(0.5, 5.0), 0.37, "I", 0.6), sm))
    ln = line_seed(mod.x, 0.37, "I", 0.8, 0.25, 1.1)
    sh = np.ones(ln.shape[:3], bool)
    sh[1:-1, 1:-1, 1:-1] = False
    T.check("seed: a leaning start has the faces of the upright line and its lengths", np.array_equal(ln[sh], up6[sh])
            and np.allclose(np.linalg.eigvalsh(SD.from6(ln)), np.linalg.eigvalsh(SD.from6(up6))))
    c0 = mid_plane(mod.x)
    v = np.linalg.eigh(SD.from6(ln[c0, c0, c0]))[1][:, 2]
    T.check("seed: on the axis at x = 0 the long axis leans by eps in the plane x z", abs(np.arccos(abs(v[0])) - 0.25) < 1e-9 and abs(v[1]) < 1e-12)
    # lean and jump
    T.check("lean: zero on the upright line, above the bar on the leaning one", lean_of(up6, mod.x) < 1e-12 and lean_of(ln, mod.x) > LEAN_BAR)
    far = up6.copy()
    far[1, 4, 4, 1] = 0.3
    T.check("lean: a tilt outside the middle half is not read", lean_of(far, mod.x) < 1e-12)
    bk = broken_seed(mod.x, 0.37, 0.8, 1.0)
    T.check("jump: under delta/2 on the seed, delta on the broken seed", jump_of(up6) < 0.185 and jump_of(bk) >= 0.185, "%.4f, %.4f" % (jump_of(up6), jump_of(bk)))
    face = up6.copy()
    face[0, 3, 3, 0] += 5.0
    T.check("jump: a change at a held node is not read", jump_of(face) == jump_of(up6))
    # class and core radius
    x = S.grid(0.45, 9.0)
    for cls, d in (("I", 0.35), ("K", 0.35), ("I", 0.15)):
        cube = S.plane_cube(S.plane_m6(x, lambda X, Y, Z: S.line_x(X, Y, Z, d, cls, 0.95)))
        q = line_class(cube, x, d)
        T.check(f"class: {cls} around, 1 beside at delta {d}", q["around"] == cls and q["beside"] == "1")
    cube = S.plane_cube(S.plane_m6(x, lambda X, Y, Z: S.line_x(X, Y, Z, 0.35, "I", 0.95)))
    rc, cf = core_radius(cube, x, 0.35), RD3.closed_rc(0.35, "I", 0.95)
    T.check("r_c: within 8 percent of the closed form, and not on a blend twice as wide", abs(rc / cf - 1) <= 0.08 and abs(
        core_radius(S.plane_cube(S.plane_m6(x, lambda X, Y, Z: S.line_x(X, Y, Z, 0.35, "I", 1.9))), x, 0.35) / cf - 1) > 0.08, "%.4f against %.4f" % (rc, cf))
    flat = np.broadcast_to(np.array([1.0, 0, 0, 0.35, 0, 0]), (len(x),) * 3 + (6,))
    q = line_class(flat, x, 0.35)
    T.check("class: the vacuum reads 1 around", q["around"] == "1" and core_radius(flat, x, 0.35) == 0.0)
    melted = np.broadcast_to(np.array([1.0, 0, 0, 0.02, 0, 0]), (len(x),) * 3 + (6,))
    T.check("class: no name where the gap is closed", line_class(melted, x, 0.35)["around"] == "NOT READ" and core_radius(melted, x, 0.35) is None)
    # the optimizer's loop against scipy's own
    z0 = line_seed(mod.x, 0.37, "I", 0.8, 0.25, 1.1).reshape(-1)

    def fun(z):
        p = mod.evaluate(z, 0.0, need_grad=True, need_I=False)
        return float(p["U"]), p["grad"].ravel()
    for lab, ftol, gtol, mi in (("ftol 1e-15", 1e-15, 0.0, 5000), ("gtol", 0.0, 1e-6 * 0.125, 5000), ("maxiter 17", 1e-15, 0.0, 17)):
        r = minimize(fun, z0, jac=True, method="L-BFGS-B", options=dict(maxiter=mi, maxfun=200000, ftol=ftol, gtol=gtol, maxcor=20))
        w = Workspace(z0)
        run_segment(w, fun, ftol, gtol, mi, 200000, lambda q: None)
        T.check(f"optimizer: bit for bit scipy's own driver ({lab})", np.array_equal(w.x, r.x) and w.nit == r.nit and w.nfev == r.nfev and w.message() == r.message, f"{w.nit} iterations")


def st_continuation(T, base):
    import m5_63_s40_run as record
    rd = toy_run_dir(base, "continuation")
    cfg = toy_config(rd)
    cfg.update(cap=CAP, delta0=0.37)
    ctx = Context(rd, cfg, "continuation")
    sp = dict(cls="I", delta=0.37, L1=0.03, half=3.5, h=0.5, rs=0.85, eps=0.3)
    RD3.WINDOW.setdefault(0.37, (2.0, 9.0))
    mod = make_model(sp)
    seed = line_seed(mod.x, 0.37, "I", 0.85, 0.3, 1.3)
    d = record.run_cont("rec", dict(delta=0.37, h=0.5, step="six", eps=0.3), time.time() + 3600, lambda m: None, rd / "record", seed, mod.x, test=dict(mode="selftest-cr"))
    rec, m6 = Descent("mine", sp, ctx).run()
    with np.load(rd / "record" / "end.npz", allow_pickle=False) as z:
        same = np.array_equal(z["m6"], m6)
    segs = [(s["iterations"], s["gate"], s["U_stop"], s["message"]) for s in d["segments"]] == [(s["iterations"], s["gate"], s["U_stop"], s["message"]) for s in rec["segments"]]
    T.check("continuation: bit for bit run_cont of record at its own gate, tolerance and L1", same and segs and rec["end"] == d["end"] and rec["U"] == d["U"],
            f"{rec['end']}, {rec['iteration']} iterations, {rec['restarts']} restarts")
    # a restart: the same comparison where the first segment stops above a gate that is out of reach
    old = (record.GATE_CONVERGED, record.L1)
    try:
        record.GATE_CONVERGED, record.L1 = GATE0 * (0.10 / 0.37) ** 3, 0.045
        sp2 = dict(sp, delta=0.10, L1=0.045, rs=1.3)
        RD3.WINDOW.setdefault(0.10, (2.0, 9.0))
        mod2 = make_model(sp2)
        sd2 = line_seed(mod2.x, 0.10, "I", 1.3, 0.3, 1.3)
        rs = record.restart_settings
        record.restart_settings = lambda h: dict(rs(h), gtol=RESTART_TOL0 * (0.10 / 0.37) ** 3 * h ** 3)
        d2 = record.run_cont("rec2", dict(delta=0.10, h=0.5, step="six", eps=0.3), time.time() + 3600, lambda m: None, rd / "record2", sd2, mod2.x, test=dict(mode="selftest-cr"))
    finally:
        record.GATE_CONVERGED, record.L1 = old
        record.restart_settings = rs
    r2, m2 = Descent("mine2", sp2, ctx).run()
    with np.load(rd / "record2" / "end.npz", allow_pickle=False) as z:
        same = np.array_equal(z["m6"], m2)
    T.check("continuation: the same with a scaled gate and tolerance and another L1", same and r2["end"] == d2["end"] and r2["restarts"] == d2["restarts"],
            f"{r2['end']}, {r2['iteration']} iterations, {r2['restarts']} restarts, bar {r2['gate_bar']:.2e}")
    T.check("continuation: the bar follows (delta / delta0)^3 on class I only", abs(r2["gate_bar"] / (GATE0 * (0.1 / 0.37) ** 3) - 1) < 1e-12
            and Descent("k", dict(sp2, cls="K"), ctx).bar == GATE0 and Descent("k", dict(sp2, cls="K"), ctx).restart_tol == RESTART_TOL0)
    # the restarts of a descent whose bar is out of reach
    ds = EarlyStop("restarts", sp, ctx)
    r3, m3 = ds.run()
    d3 = record.run_cont("rec3", dict(delta=0.37, h=0.5, step="six", eps=0.3), time.time() + 3600, lambda m: None, rd / "record3", seed, mod.x, test=dict(mode="selftest-cr", seg1_ftol=1e-6))
    with np.load(rd / "record3" / "end.npz", allow_pickle=False) as z:
        same = np.array_equal(z["m6"], m3)
    T.check("continuation: with a restart that iterates, bit for bit run_cont of record", same and d3["restarts"] == r3["restarts"] >= 1 and d3["end"] == r3["end"] and r3["segments"][1]["iterations"] > 0
            and [(s["iterations"], s["gate"], s["message"], s.get("restart_moved")) for s in d3["segments"]] == [(s["iterations"], s["gate"], s["message"], s.get("restart_moved")) for s in r3["segments"]],
            f"{r3['end']}, segments of {[s['iterations'] for s in r3['segments']]} iterations")
    dl = Descent("out_of_reach", sp, ctx)
    dl.bar = 0.0
    r5, _ = dl.run()
    T.check("end rule: a bar out of reach gives a restart and then LOOSE, not CONVERGED", r5["end"] == "LOOSE" and r5["restarts"] >= 1 and not gives_read(r5), f"{r5['end']}, {r5['restarts']} restarts")
    T.check("end rule: a restart starts at the last iterate", all(b["U_first"] == a["U_stop"] for a, b in zip(r3["segments"], r3["segments"][1:])))
    # the decisions
    t = [decide(1e-6, 1, 40, 1e-5) == "CONVERGED", decide(2e-5, 1, 40, 1e-5) is None, decide(2e-5, 4, 9, 1e-5) == "LOOSE", decide(2e-3, 4, 9, 1e-5) == "ABNORMAL",
         decide(2e-5, 2, 0, 1e-5) == "LOOSE", decide(2e-5, 3, 5, 1e-5) is None, decide(1e-6, 1, 40, 1e-7) is None]
    T.check("end rule: the table of S40.3 of M5.63", all(t))
    # a descent stopped early is refused
    cfg2 = dict(cfg, cap=12)
    r4, m4 = Descent("early", sp, Context(rd, cfg2, "early")).run()
    T.check("end rule: a descent stopped at a cap is CAPPED and gives no read", r4["end"] == "CAPPED" and r4["iteration"] == 12 and not gives_read(r4))
    T.check("gate: the read of the stopped state is above the bar, that of the end is not", reads_p3(mod, m4, "I")["gate"] > GATE0 >= reads_p3(mod, m6, "I")["gate"])
    a = [dict(pieces=0, classes=[], core=[0.0, 0.0])] * 5
    b = [dict(pieces=0, classes=[], core=[0.0, 0.7])] * 5
    T.check("RESTART MOVED: a moved core cluster is flagged and withholds the read", R40.restart_moved(a, b) and not R40.restart_moved(a, a)
            and not gives_read(dict(end="CONVERGED", restart_moved=True)) and gives_read(dict(end="CONVERGED", restart_moved=False)))


class StopAt:
    """A stand-in for the power guard, or a trigger of any other stop, at a chosen call."""

    def __init__(self, n, act=None):
        self.n, self.k, self.act = n, 0, act

    def wrap_up(self):
        self.k += 1
        if self.k == self.n:
            if self.act is None:
                return True
            self.act()
        return False


class EarlyStop(Descent):
    """A descent whose first segment stops early, so that a restart has iterations to make."""

    def settings(self, k):
        return dict(super().settings(k), ftol=1e-6) if k == 1 else super().settings(k)


def st_resume(T, base):
    name = "Z40-12-h030-lean03"
    rd0 = toy_run_dir(base, "whole")
    cfg = toy_config(rd0)
    one(Context(rd0, cfg, name), name)
    ref = read_json(item_file(rd0, name))
    with np.load(rd0 / "states" / f"{name}.npz", allow_pickle=False) as z:
        mref = np.array(z["m6"])

    def strip(d):
        d = json.loads(json.dumps(d))
        d["result"].pop("resumes")
        return {k: d[k] for k in ("status", "result", "reads", "gives_read")}
    for why in ("ups", "stop", "wall"):
        rd = toy_run_dir(base, f"resume_{why}")
        codes, seen = [], []
        for n in (3, 60, 101):
            ctx = Context(rd, cfg, name)
            if why == "ups":
                ctx.guard = StopAt(n)
            elif why == "stop":
                ctx.guard = StopAt(n, lambda c=ctx: c.stop_file.write_text("x"))
            else:
                ctx.guard = StopAt(n, lambda c=ctx: setattr(c, "cap_epoch", 0.0))
            codes.append(one(ctx, name))
            it = read_json(item_file(rd, name))
            seen.append((it["status"], it["progress"]["iteration"]))
            ctx.stop_file.unlink(missing_ok=True)
        held = next_items(rd, cfg)
        not_read = it["status"] not in FINISHED
        one(Context(rd, cfg, name), name)
        fin = read_json(item_file(rd, name))
        with np.load(rd / "states" / f"{name}.npz", allow_pickle=False) as z:
            same = np.array_equal(np.array(z["m6"]), mref)
        T.check(f"stop by {why}: exit 0, the status, the state kept", codes == [0, 0, 0] and all(s == why for s, _ in seen) and not_read and name in held["to_continue"], seen)
        T.check(f"resume after {why}: the end is that of the uninterrupted descent, bit for bit", same and strip(fin) == strip(ref) and len(fin["result"]["resumes"]) == 3,
                f"{fin['result']['end']} at {fin['result']['iteration']}")
    import m5_63_s40_run as record
    rd = toy_run_dir(base, "resume_control")
    cfgc = toy_config(rd)
    make_toy_stored(rd, cfgc, record)
    one(Context(rd, cfgc, "CT2"), "CT2")
    whole = read_json(item_file(rd, "CT2"))
    n = whole["rerun"]["iteration"]
    item_file(rd, "CT2").unlink()
    for q in (rd / "states").glob("CT2.*"):
        q.unlink()
    one(Context(rd, cfgc, "CT2", guard=StopAt(n + 20)), "CT2")
    half = read_json(item_file(rd, "CT2"))
    one(Context(rd, cfgc, "CT2"), "CT2")
    T.check("resume of a control inside its second descent: the same numbers, one try", half["status"] == "ups" and half["progress"]["tag"] == "CT2.other" and read_json(item_file(rd, "CT2")) == whole
            and whole["tries"] == 1, half["progress"])
    rd = toy_run_dir(base, "resume_identity")
    one(Context(rd, cfg, name, guard=StopAt(40)), name)
    ck, itf = rd / "states" / f"{name}.ck.npz", item_file(rd, name)
    before = {q: (sha(q), q.stat().st_mtime_ns) for q in [p for p in rd.rglob("*") if p.is_file()]}
    ctx = Context(rd, cfg, name)
    ctx.identity = "another"
    code = one(ctx, name)
    after = {q: (sha(q), q.stat().st_mtime_ns) for q in [p for p in rd.rglob("*") if p.is_file()]}
    T.check("identity: a checkpoint of another identity is refused with exit 4, nothing changed", code == 4 and before == after and ck in before and itf in before)
    T.check("identity: the same identity continues it", one(Context(rd, cfg, name), name) == 0 and strip(read_json(itf)) == strip(ref))
    rd = toy_run_dir(base, "resume_restart")
    sp = dict(cls="I", delta=0.37, L1=0.03, half=3.5, h=0.5, rs=0.85, eps=0.3)
    cfg3 = dict(cfg, cap=CAP, delta0=0.37)
    RD3.WINDOW.setdefault(0.37, (2.0, 9.0))
    r, m = EarlyStop("whole", sp, Context(rd, cfg3, "w")).run()
    n_stop = r["segments"][0]["iterations"] + max(1, r["segments"][1]["iterations"] // 2)
    ctx = Context(rd, cfg3, "p", guard=StopAt(n_stop + 1))
    why = None
    try:
        EarlyStop("part", sp, ctx).run()
    except Interrupted as e:
        why = e.why
    r2, m2 = EarlyStop("part", sp, Context(rd, cfg3, "p")).run()
    T.check("resume inside a restart: bit for bit", why == "ups" and np.array_equal(m, m2) and r["U"] == r2["U"] and r["iteration"] == r2["iteration"] and len(r2["resumes"]) == 1,
            f"stopped at {r2['resumes']} of {r2['iteration']}, segments {[s['iterations'] for s in r['segments']]}")


def plant(rd, cfg, name, **kw):
    it = item_list(cfg)[name]
    write_json(item_file(rd, name), dict(dict(name=name, identity=my_identity(), kind=it["kind"], nodes=it["nodes"], status="end", tries=1, met=True if it["kind"] == "control" else None, history=[]), **kw))


def st_next(T, base):
    rd = toy_run_dir(base, "next")
    cfg = real_config()

    def names():
        return {q["name"] for q in next_items(rd, cfg)["ready"]}
    items = item_list(cfg)
    rows = set(cfg["rows"])
    T.check("next: 24 new rows (22 of P2, two of A3) and five controls", len(rows) == 24 and len(items) == 29 and "T40-12-h030-up" not in items)
    T.check("next: the controls come first, no row before them", names() == set(CONTROLS))
    plant(rd, cfg, "CT2")
    plant(rd, cfg, "CT3")
    T.check("next: CT2 and CT3 open the rows at delta 0.4 without the quadratic term", names() == {"CT1", "CT4", "CT6"} | {n for n in rows if n.startswith("Z40")})
    plant(rd, cfg, "CT4", met=False)
    n = next_items(rd, cfg)
    T.check("next: a control not met holds its rows and names the mark", n["blocked"] == "CHECKS_NOT_MET_CT4" and not any(q["name"].startswith(("T20", "T10", "Z20", "Z10")) for q in n["ready"]) and not n["done"])
    plant(rd, cfg, "CT4", met=False, tries=3)
    n = next_items(rd, cfg)
    T.check("next: after three tries the rows run, their words withheld", n["blocked"] is None and "Z10-12-h030-up" in names())
    plant(rd, cfg, "CT1", status="wall", met=None)
    n = next_items(rd, cfg)
    T.check("next: a stopped control opens nothing and is listed to continue", "T40-09-h030-up" not in names() and n["to_continue"] == ["CT1"])
    plant(rd, cfg, "CT1")
    T.check("next: K30-12 waits for CT6", "T40-09-h030-up" in names() and "K30-12-h030-up" not in names())
    plant(rd, cfg, "CT6")
    n = next_items(rd, cfg)
    T.check("next: every row ready, the largest first", names() == rows and n["ready"][0]["nodes"] == 121 and [q["cost"] for q in n["ready"]] == sorted((q["cost"] for q in n["ready"]), reverse=True))
    (rd / "cuts.txt").write_text("T10-12\n")
    T.check("next: a cut row is not listed", names() == rows - {"T10-12-h030-up"})
    for q in rows - {"T10-12-h030-up"}:
        plant(rd, cfg, q)
    T.check("next: done when nothing is left", next_items(rd, cfg)["done"] and not names())
    item_file(rd, "CT6").unlink()
    for q in cfg["k_rows"]:
        item_file(rd, q).unlink()
    (rd / "cuts.txt").write_text("T10-12\nK30-12  # third in the cut order\n")
    T.check("next: cutting K30-12 cuts CT6 with it", next_items(rd, cfg)["done"])
    (rd / "cuts.txt").unlink()
    mark(rd, "CODE_FAULT", "planted")
    n = next_items(rd, cfg)
    T.check("next: a code fault launches nothing more", n["ready"] == [] and n["blocked"] == "CODE_FAULT: planted" and not n["done"])
    (rd / "CODE_FAULT").unlink()
    T.check("next: without the mark the items left are ready again", next_items(rd, cfg)["done"] is False and names() == {"CT6", "T10-12-h030-up"})
    plant(rd, cfg, "Z40-18-h030-up", status="fault")
    n = next_items(rd, cfg)
    T.check("next: a faulted row without the mark is not done and is named", n["done"] is False and n["ready"] == [] and n["blocked"] == "CODE_FAULT: Z40-18-h030-up")
    plant(rd, cfg, "Z40-18-h030-up")
    for q in items:
        plant(rd, cfg, q)
    T.check("next: with every item finished the part is done", next_items(rd, cfg)["done"] is True)
    plant(rd, cfg, "Z40-18-h030-up", status="fault")
    a = next_items(rd, cfg)
    mark(rd, "CODE_FAULT", "Z40-18-h030-up")
    b = next_items(rd, cfg)
    T.check("next: one faulted item among finished ones never counts as done, mark or no mark", not a["done"] and not b["done"] and a["blocked"] == b["blocked"] == "CODE_FAULT: Z40-18-h030-up")
    (rd / "CODE_FAULT").unlink()
    plant(rd, cfg, "Z40-18-h030-up")
    plant(rd, cfg, "CT4", status="fault", met=None)
    n = next_items(rd, cfg)
    T.check("next: a faulted control keeps the part blocked", n["blocked"] == "CODE_FAULT: CT4" and not n["done"])
    plant(rd, cfg, "CT4")
    plant(rd, cfg, "Z40-18-h030-up", status="wall", identity="another")
    n = next_items(rd, cfg)
    T.check("next: a stopped item of another identity is listed as such, not to continue, not done", n["other_identity"] == ["Z40-18-h030-up"] and n["to_continue"] == [] and not n["done"])


def st_words(T):
    allmet = {n: True for n in CONTROLS + ("CT1 ladder",)}
    ref = dict(gives_read=True, e=0.07, lean=0.0)

    def wq(e, lean, read=True, met=allmet, r=ref):
        return words_quadratic(dict(gives_read=read, e=e, lean=lean), r, met)["word"]
    T.check("word UPRIGHT IS LOWEST: reached", wq(0.07 * (1 + 5e-5), 0.002) == "UPRIGHT IS LOWEST")
    T.check("word LEANS: reached", wq(0.069, 0.2) == "LEANS")
    T.check("no word: a higher end, a lower end without a lean, the upright energy with a lean", wq(0.0702, 0.0) is None and wq(0.069, 0.001) is None and wq(0.07, 0.05) is None)
    T.check("no word: an end not converged, no upright end, no row", wq(0.07, 0.0, read=False) is None and wq(0.07, 0.0, r=dict(ref, gives_read=False)) is None and words_quadratic(None, ref, allmet)["word"] is None)
    T.check("no word: CT1, its ladder, CT2 or CT3 not met", all(wq(0.07, 0.0, met=dict(allmet, **{c: False})) is None and wq(0.069, 0.2, met=dict(allmet, **{c: False})) is None for c in ("CT1", "CT1 ladder", "CT2", "CT3")))

    def row(n, f, lean=0.0, brk=False, conv=False, up=False, box=None):
        r = dict(name=n, converged=conv, e=dict(mid=0.02 * f, box=0.021 * (f if box is None else box)), lean=lean, is_break=brk, plateau=None)
        if up:
            r["plateau"] = dict(it=300, gate=1e-4, mid=0.02, box=0.021)
        return r

    def z(a, b, met=allmet):
        return words_no_quadratic(dict(a=dict(up=a[0], leaning=a[1:]), b=dict(up=b[0], leaning=b[1:])), met)["words"]
    hold = [row("u", 1.0, conv=True, up=True), row("l1", 1.004, conv=True), row("l3", 0.995, conv=True)]
    T.check("word HOLDS UPRIGHT: reached", z(hold, hold) == ["HOLDS UPRIGHT"])
    for lab, bad in (("a start not converged", row("l3", 0.995)), ("a start 2 percent off", row("l3", 0.98, conv=True)), ("a lean", row("l3", 1.0, lean=0.02, conv=True)),
                     ("a break", row("l3", 1.0, brk=True, conv=True)), ("a start missing", None)):
        T.check(f"no HOLDS UPRIGHT with {lab}", z(hold, hold[:2] + [bad]) == [])
    ub = row("u", 0.9, brk=True, up=True)
    still = row("u", 0.99, up=True)
    l0 = [row("l1", 0.99), row("l3", 0.99)]
    T.check("word LEAVES BY A BREAK: reached from one spacing", z([ub] + l0, [still] + l0) == ["LEAVES BY A BREAK OF THE GRID"])
    T.check("no LEAVES BY A BREAK: a fall without a break, a break with 4 percent", z([row("u", 0.9, up=True)] + l0, [still] + l0) == []
            and z([row("u", 0.96, brk=True, up=True)] + l0, [still] + l0) == [])

    def full(a, b, met=allmet):
        return words_no_quadratic(dict(a=dict(up=a[0], leaning=a[1:]), b=dict(up=b[0], leaning=b[1:])), met)
    m9, b9 = row("u", 0.91, brk=True, up=True, box=0.955), row("u", 0.955, brk=True, up=True, box=0.91)
    q = full([m9] + l0, [still] + l0)
    T.check("the read of P3 gives the word: 9 percent on the middle half, 4.5 on the whole box, with the sentence", q["words"] == ["LEAVES BY A BREAK OF THE GRID"] and len(q["whole_box"]) == 1
            and "9.00 percent" in q["whole_box"][0] and "4.50 percent" in q["whole_box"][0] and "would not have given it" in q["whole_box"][0], q["whole_box"])
    q = full([b9] + l0, [still] + l0)
    T.check("the reverse gives no word, with the sentence", q["words"] == [] and len(q["whole_box"]) == 1 and "4.50 percent" in q["whole_box"][0] and "9.00 percent" in q["whole_box"][0]
            and "would have given it" in q["whole_box"][0], q["whole_box"])
    T.check("no sentence where both reads agree, or where a control withholds the word", full([ub] + l0, [still] + l0)["whole_box"] == [] and full([m9] + l0, [still] + l0, dict(allmet, CT2=False))["whole_box"] == [])
    lm, lb = [row("l1", 0.99), row("l3", 0.91, lean=0.3, box=0.955)], [row("l1", 0.99), row("l3", 0.955, lean=0.3, box=0.91)]
    qa, qb = full([still] + lm, [still] + lm), full([still] + lb, [still] + lb)
    T.check("the same for LEAVES BY LEANING", qa["words"] == ["LEAVES BY LEANING"] and qb["words"] == [] and len(qa["whole_box"]) == len(qb["whole_box"]) == 1)
    hb = hold[:2] + [row("l3", 0.995, conv=True, box=0.98)]
    hm = hold[:2] + [row("l3", 0.98, conv=True, box=0.995)]
    qa, qb = full(hold, hb), full(hold, hm)
    T.check("the same for HOLDS UPRIGHT", qa["words"] == ["HOLDS UPRIGHT"] and qb["words"] == [] and len(qa["whole_box"]) == len(qb["whole_box"]) == 1)
    ll = [row("l1", 0.99), row("l3", 0.8, lean=0.3)]
    T.check("word LEAVES BY LEANING: reached at both spacings", z([still] + ll, [still] + ll) == ["LEAVES BY LEANING"])
    T.check("no LEAVES BY LEANING: at one spacing only, with a break, without a lean", z([still] + ll, [still] + l0) == []
            and z([still] + ll, [still, l0[0], row("l3", 0.8, lean=0.3, brk=True)]) == [] and z([still] + ll, [still, l0[0], row("l3", 0.8, lean=0.005)]) == [])
    T.check("both words LEAVES can hold", z([ub] + ll, [still] + ll) == ["LEAVES BY A BREAK OF THE GRID", "LEAVES BY LEANING"])
    T.check("no word without CT2 or CT3", all(z([ub] + ll, [ub] + ll, dict(allmet, **{c: False})) == [] and z(hold, hold, dict(allmet, **{c: False})) == [] for c in ("CT2", "CT3")))

    def lg(it, gate, e, kind="log"):
        return dict(it=it, gate=gate, kind=kind, per_length=dict(total=e), per_length_box=dict(total=e + 1))
    lo = [lg(0, 1e-9, 9.0, "seed"), lg(100, 3e-3, 0.5), lg(200, 1e-3, 0.4), lg(300, 2e-3, 0.3), lg(1100, 1e-6, 0.2)]
    p = plateau_of(lo)
    T.check("plateau: the smallest gate of the first 1000 iterations, not the seed, not later", p["it"] == 200 and p["mid"] == 0.4 and p["box"] == 1.4 and plateau_of(lo[:1]) is None)
    p = plateau_of(lo[:1] + [lg(100, 3e-3, 0.5), lg(200, 1e-3, 0.4), lg(237, 1e-7, 0.1, "stop"), lg(300, 2e-3, 0.3)])
    T.check("plateau: a stop at iteration 237 with the smallest gate is not the plateau", p["it"] == 200 and plateau_of([lg(237, 1e-7, 0.1, "stop")]) is None)
    # the print of A3
    cfg = real_config()

    def part_q(e, given):
        """One object of a3_charge_energy, by the keys and fields of charge_energy of m5_78_q_run.py."""
        return dict(ladder=e["ladder"], half_box=e["half_box"], spacing=e["spacing"], start=e["start"], U=e["U"], U2=e["U2"], U4=e["U4"], UV=e["UV"],
                    smooth=e["smooth"], converged=e["converged"], radius_given=given)
    tb = {n: dict(gives_read=True, reads=dict(per_length=dict(total=0.3, U2=0.1, U4=0.1, UV=0.1), r_c=0.28, res=cfg["rows"][n]["h"] < 0.28)) for n in cfg["k_rows"]}
    en = [part_q(dict(ladder=a, half_box=float(b), spacing=c, start="seed", U=6.0, U2=1.0, U4=2.0, UV=3.0, smooth=s, converged=k), g) for a, b, c, s, k, g in
          (("QB", 12, 0.375, True, True, True), ("QB", 9, 0.375, True, True, True), ("QB", 9, 0.25, True, True, True), ("QB", 6, 0.375, True, False, False),
           ("QZ", 9, 0.375, True, True, True), ("QZ", 12, 0.375, True, True, False))]
    return cfg, tb, en


def st_a3(T, base, cfg, tb, en):
    f = fresh(base / "a3") / "q.json"

    def go(entries=en, tab=tb, met=True, path=f):
        f.write_text(json.dumps(dict(a3_charge_energy=entries)))
        return print_a3(cfg, tab, met, path)
    r = go()
    T.check("A3: two ratios, 36 / 0.3, the coarse one UNRESOLVED", [abs(q["M2_over_b"] - 120.0) < 1e-9 for q in r["ratios"]] == [True, True] and [q["label"] for q in r["ratios"]] == ["UNRESOLVED", None])
    T.check("A3: M printed for the ends that give one, none formed for QZ", [(m["ladder"], m["half_box"]) for m in r["M"]] == [("QB", 12), ("QB", 9), ("QZ", 9)] and len(r["pair"]) == 2)
    T.check("A3: the pair of spacings of the charge, on half-box 9", [(m["half_box"], m["spacing"]) for m in r["pair"]] == [(9, 0.375), (9, 0.25)] and not any("two spacings" in n for n in r["notes"]))
    fine = dict(en[2], half_box=12.0, U=60.0, U2=10.0, U4=20.0, UV=30.0)
    T.check("A3: a finer end enters no ratio, and none without the coarse one", [q["charge_spacing"] for q in go(entries=en + [fine])["ratios"]] == [0.375, 0.375] and not go(entries=en[1:] + [fine])["ratios"])
    r = go(entries=en[:2] + en[3:])
    T.check("A3: without the finer end the pair is not printed, and said so", r["pair"] is None and any("two spacings" in n for n in r["notes"]) and len(r["ratios"]) == 2)
    r = go(met=False)
    T.check("A3: CT6 not met: no b, no ratio, M printed", all(b["b"] is None for b in r["b"]) and not r["ratios"] and r["M"] and r["notes"])
    r = go(tab={cfg["k_rows"][0]: tb[cfg["k_rows"][0]], cfg["k_rows"][1]: dict(tb[cfg["k_rows"][1]], gives_read=False)})
    T.check("A3: a line without a read gives no ratio", len(r["ratios"]) == 1 and any("K30-12-h025" in n for n in r["notes"]))
    r = go(entries=[dict(en[0], converged=False)] + en[1:])
    T.check("A3: a charge not CONVERGED gives no ratio", not r["ratios"] and any("SMOOTH" in n for n in r["notes"]))
    T.check("A3: an entry missing, a file missing, no file given: said so", all(not q["ratios"] and any("not formed" in n for n in q["notes"]) for q in (go(entries=en[1:]), go(path=base / "a3" / "none.json"), print_a3(cfg, tb, True, None))))


def st_pipeline(T, base):
    """The commands themselves, in processes of their own, on the toy items: --next, --one, --reads, the exits."""
    import m5_63_s40_run as record
    rd = toy_run_dir(base, "pipeline")
    cfg = toy_config(rd)
    make_toy_stored(rd, cfg, record)
    r = subprocess.run([sys.executable, "-I", "-B", str(Path(__file__).resolve()), "--run-dir", str(rd), "--next"], capture_output=True, text=True)
    T.check("frozen folder: --next refuses outside it", r.returncode == 4 and "not frozen" in r.stdout)
    n = json.loads(call(rd, "--next").stdout)
    T.check("command --next: one JSON object with the controls", {q["name"] for q in n["ready"]} == set(CONTROLS) and set(n) >= {"ready", "running_ok", "done", "blocked"})
    order, codes = [], []
    while True:
        n = next_items(rd, cfg)
        if not n["ready"]:
            break
        # two processes of its own for the commands, the rest in this process with the same function
        q = n["ready"][0]["name"]
        if q in ("CT2", "T40-09-h030-up"):
            codes.append(call(rd, "--one", q).returncode)
        else:
            codes.append(one(Context(rd, cfg, q), q))
        if read_json(item_file(rd, q)) is None:
            break
        order.append(q)
    ctl = {c: read_json(item_file(rd, c)) for c in CONTROLS}
    T.check("command --one: every toy item ended with exit 0", len(order) == 29 and not any(codes) and n["done"], n["blocked"] or "")
    for c in CONTROLS:
        T.check(f"{c} on its toy input: its other input returned the other answer", ctl[c]["status"] == "end" and ctl[c]["other_returns_other"], f"main met: {ctl[c]['main_met']}")
    T.check("CT2 and CT6 on toys: the end of record, bit for bit", all(ctl[c]["rerun"]["relative_difference"] == 0.0 and ctl[c]["main_met"] for c in ("CT2", "CT6")))
    r = call(rd, "--reads")
    s = read_json(rd / "summary.json")
    T.check("command --reads: both files, every row read, the reads those of the items", r.returncode == 0 and s is not None and (rd / "summary.md").exists() and len(s["rows"]) == 26
            and all(q.get("reads_agree_with_the_item", True) and q.get("U_agrees", True) for q in s["rows"].values()), r.stderr[-300:])
    T.check("reads: CT5's K lines return the other answer", all(c["other_returns_other"] for c in s["CT5"]), [round(c["K_line_ratio"], 2) for c in s["CT5"]])
    T.check("reads: a log every 100 iterations with the six quantities", all({"per_length", "gate", "lean", "jump", "U", "it"} <= set(q) for q in s["rows"]["Z40-12-h030-up"]["log"]) and [q["it"] for q in s["rows"]["Z40-12-h030-up"]["log"]][:2] == [0, 100])
    md = (rd / "summary.md").read_text()
    n_stops = sum(len(q["segments"]) for q in s["rows"].values())
    sec = md.split("## Every end and every stop")[1].split("\n## ")[0]
    T.check("summary: every end and every stop with its U, its terms, its gate and its label", sec.count("| end |") == 26 and sec.count("| stop of segment") == n_stops >= 26
            and all(g.get("U2") is not None and g["label"] and abs(g["U2"] + g["U4"] + g["UV"] - g["U_stop"]) <= 1e-12 for q in s["rows"].values() if q["source"] == "this run" for g in q["segments"]))
    det = [r for t in s["words"]["without_the_quadratic_term"]["detail"].values() for r in t["rows"]]
    T.check("summary: the words hold the end and the iteration of every row they read", len(det) == 6 and all(r["end"] and r["read_at_iteration"] for r in det) and "Read At Iteration" in md)
    # the identity
    me = my_identity()
    with np.load(rd / "states" / "Z40-12-h030-up.npz", allow_pickle=False) as z:
        idf = str(z["identity"])
    T.check("identity: in the items, the states and the summary", idf == me == s["identity"] and all(read_json(item_file(rd, q))["identity"] == me for q in item_list(cfg))
            and set(state_identities(rd / "states", "CT2").values()) == {me} and me in md)
    s3 = do_reads(rd, cfg, identity="another")
    T.check("identity: --reads reads no item of another identity and says why", len(s3["rows"]) == 2 and len(s3["not_read"]) == 29 and all("another identity" in v for v in s3["not_read"].values())
            and not any(s3["controls_met"].values()) and not s3["words"]["without_the_quadratic_term"]["words"])
    st = item_file(rd, "Z40-12-h030-up")
    keep = st.read_text()
    write_json(st, dict(json.loads(keep), status="wall"))
    do_reads(rd, cfg)
    s2 = read_json(rd / "summary.json")
    T.check("reads: an item with a stopped status is not read", "Z40-12-h030-up" not in s2["rows"] and s2["not_read"]["Z40-12-h030-up"] == "wall")
    st.write_text(keep)
    before = st.stat().st_mtime_ns
    T.check("command --one: a finished item is not run again", call(rd, "--one", "Z40-12-h030-up").returncode == 0 and st.stat().st_mtime_ns == before)
    T.check("command --status", "finished" in call(rd, "--status").stdout)
    # a fault
    rf = toy_run_dir(base, "fault")
    r = call(rf, "--one", "CT2")  # no stored end there
    it = read_json(item_file(rf, "CT2"))
    T.check("a fault: exit 3, the traceback in the item, the mark", r.returncode == 3 and it["status"] == "fault" and "Traceback" in it["traceback"] and (rf / "CODE_FAULT").exists())
    # the tries of a control
    c1 = dict(read_json(item_file(rd, "CT3")), met=False)
    write_json(item_file(rd, "CT3"), c1)
    probe = rd / "states" / "CT3.planted.npz"
    save_npz(probe, identity=np.array(my_identity()))
    lk = rd / "states" / "CT3.lock"
    lk.write_text(f"{os.getppid()}\n")
    a = one(Context(rd, cfg, "CT3"), "CT3", 2)
    T.check("lock: a second call with --try deletes nothing while the first one runs", a == 0 and probe.exists() and lk.exists() and read_json(item_file(rd, "CT3")) == RD3.jsonable(c1))
    lk.write_text("999999\n")
    a = one(Context(rd, cfg, "CT3"), "CT3")
    T.check("lock: that of a process that is gone does not hold the item", not lk.exists() and probe.exists())
    t1 = read_json(item_file(rd, "CT3"))["tries"]
    one(Context(rd, cfg, "CT3"), "CT3", 2)
    c2 = read_json(item_file(rd, "CT3"))
    T.check("tries: a control not met runs again only with --try 2, and keeps its history", a == 0 and t1 == 1 and c2["tries"] == 2 and len(c2["history"]) == 1)
    bad = dict(cfg, ct3=dict(cfg["ct3"], eps=0.001))
    item_file(rd, "CT3").unlink()
    one(Context(rd, bad, "CT3"), "CT3")
    T.check("a control not met writes its mark", (rd / "CHECKS_NOT_MET_CT3").exists() and read_json(item_file(rd, "CT3"))["met"] is False)
    # the stops as a process sees them: the file STOP, the cap, the signal of the power guard
    rs = toy_run_dir(base, "stops")
    shutil.copytree(rd / "stored", rs / "stored")
    (rs.parent / "STOP").write_text("x")
    a = call(rs, "--one", "T40-18-h030-up").returncode
    s1 = read_json(item_file(rs, "T40-18-h030-up"))["status"]
    (rs.parent / "STOP").unlink()
    cap = (rs.parent / "cap_epoch.txt").read_text()
    (rs.parent / "cap_epoch.txt").write_text("1\n")
    b = call(rs, "--one", "T40-18-h030-up").returncode
    s2 = read_json(item_file(rs, "T40-18-h030-up"))["status"]
    (rs.parent / "cap_epoch.txt").write_text(cap)
    T.check("process stops: the file STOP and the cap epoch, exit 0", (a, s1, b, s2) == (0, "stop", 0, "wall"))
    pr = subprocess.Popen([sys.executable, "-I", "-B", str(Path(__file__).resolve()), "--run-dir", str(rs), "--toy", "--one", "Z40-18-h030-lean03"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    lg = rs / "logs" / "Z40-18-h030-lean03.log"
    t0 = time.time()
    while time.time() - t0 < 120 and not (lg.exists() and " seed " in lg.read_text()):
        time.sleep(0.02)
    pr.send_signal(signal.SIGUSR1)
    code = pr.wait(timeout=120)
    it = read_json(item_file(rs, "Z40-18-h030-lean03"))
    T.check("process stops: the signal of the power guard", code == 0 and it["status"] == "ups", f"{it['status']}, {it.get('progress')}, guard: {it['power_guard']}")
    pr = subprocess.Popen([sys.executable, "-I", "-B", str(Path(__file__).resolve()), "--run-dir", str(rs), "--toy", "--one", "Z40-18-h030-lean01"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    lg = rs / "logs" / "Z40-18-h030-lean01.log"
    t0 = time.time()
    while time.time() - t0 < 120 and not (lg.exists() and " seed " in lg.read_text()):
        time.sleep(0.02)
    pr.terminate()
    code = pr.wait(timeout=120)
    it = read_json(item_file(rs, "Z40-18-h030-lean01"))
    T.check("process stops: a request to end the process", code == 0 and it["status"] == "stop", f"{it['status']}, {it.get('progress')}")
    r = call(rs, "--rate", "T40-09-h030-up", "--iters", 5)
    T.check("command --rate: a timing and no result", r.returncode == 0 and (rs / "rate" / "T40-09-h030-up.json").exists() and not item_file(rs, "T40-09-h030-up").exists())


def st_freeze(T, base):
    rd = toy_run_dir(base, "freeze")
    cfg = toy_config(rd)
    (rd / "stored").mkdir()
    for p in stored_files(cfg):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("x")
    fz = freeze(rd, cfg)
    T.check("freeze: this script and its imports, the hash of the sorted lines", (fz / Path(__file__).name).exists() and (fz / "m5_42_eq42.py").exists() and (fz / "m5_62_e_run.py").exists()
            and identity(hash_lines(fz)) == (fz / "IDENTITY").read_text().strip(), f"{len(list(fz.glob('*.py')))} scripts")
    T.check("freeze: a run from another folder is refused", "not the frozen one" in frozen_problem(rd, cfg))

    def ask():
        # the frozen copy, asked through the same function with the toy inputs
        code = ("import sys; sys.argv=['x','--run-dir',%r]; sys.path.insert(0,%r); import m5_65_t_run as t; from pathlib import Path; "
                "rd=Path(%r); print(t.frozen_problem(rd, t.toy_config(rd)))") % (str(rd), str(fz), str(rd))
        return subprocess.run([sys.executable, "-I", "-B", "-c", code], capture_output=True, text=True, timeout=280).stdout.strip()
    a = ask()
    with open(fz / "m5_63_s_seeds.py", "a") as f:
        f.write("# changed\n")
    b = ask()
    T.check("freeze: the frozen folder is accepted, a changed script is refused", a == "None" and b == "a frozen script changed", f"{a}; {b}")


def selftest(run_dir, only=None):
    base = Path(run_dir) / "dev" / "selftest"
    fresh(base)
    T = Tests()
    groups = dict(instruments=lambda: st_instruments(T, base), continuation=lambda: st_continuation(T, base), resume=lambda: st_resume(T, base), next=lambda: st_next(T, base),
                  words=lambda: st_a3(T, base, *st_words(T)), pipeline=lambda: st_pipeline(T, base), freeze=lambda: st_freeze(T, base))
    for n, g in groups.items():
        if only and n not in only:
            continue
        print(f"--- {n}", flush=True)
        try:
            g()
        except Exception:  # noqa: BLE001
            T.check(f"{n}: no exception", False, traceback.format_exc())
    bad = [r for r in T.rows if not r[1]]
    (Path(run_dir) / "dev" / "selftest.txt").write_text("\n".join(("ok    " if o else "FAIL  ") + n + (f"  [{q}]" if q else "") for n, o, q in T.rows) + "\n")
    print(f"{len(T.rows) - len(bad)} of {len(T.rows)} passed")
    return 0 if T.rows and not bad else 1


# ============================================================================= main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    for m in ("selftest", "next", "reads", "status", "costs", "freeze"):
        g.add_argument(f"--{m}", action="store_true")
    g.add_argument("--one")
    g.add_argument("--rate")
    ap.add_argument("--try", dest="attempt", type=int)
    ap.add_argument("--iters", type=int, default=10)
    ap.add_argument("--q-summary")
    ap.add_argument("--only", nargs="*", help="groups of the selftest")
    ap.add_argument("--toy", action="store_true", help="the toy items, inside the folder of the selftest only")
    a = ap.parse_args()
    rd = Path(a.run_dir).resolve()
    if a.toy and "selftest" not in rd.parts:
        raise SystemExit("--toy runs inside a folder of the selftest only")
    if a.selftest:
        sys.exit(selftest(rd, a.only))
    cfg = toy_config(rd) if a.toy else real_config()
    if (a.one or a.next or a.reads) and not a.toy:
        p = frozen_problem(rd, cfg)
        if p is not None:
            print(f"refused: {p}")
            sys.exit(4)
    if a.next:
        print(json.dumps(next_items(rd, cfg)))
    elif a.one:
        ctx = Context(rd, cfg, a.one)
        notes = []
        ctx.guard = RUN.power_guard(notes.append)
        ctx.guard_note = notes[0] if notes else "registered"
        signal.signal(signal.SIGTERM, lambda *_: setattr(ctx, "asked_to_end", True))  # read as the file STOP is
        sys.exit(one(ctx, a.one, a.attempt))
    elif a.rate:
        print(json.dumps(rate(rd, cfg, a.rate, a.iters)))
    elif a.reads:
        out = do_reads(rd, cfg, a.q_summary)
        print(json.dumps(RD3.jsonable(out["words"]), indent=1))
    elif a.status:
        print(status_table(rd, cfg))
    elif a.costs:
        it = item_list(cfg)
        for n, q in it.items():
            print("%-22s %-8s %5d  %.4g" % (n, q["kind"], q["nodes"], q["cost"]))
        rows = sum(q["cost"] for q in it.values() if q["kind"] == "row")
        print("rows %.4g, controls %.4g, total %.4g node-evaluations at the caps" % (rows, sum(q["cost"] for q in it.values()) - rows, sum(q["cost"] for q in it.values())))
    elif a.freeze:
        print(freeze(rd, cfg))


if __name__ == "__main__":
    main()
