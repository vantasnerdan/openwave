"""M5.78, part Q: does the loop of a unit charge at rest keep a radius of its own when the box grows?

The plan is m5_78_task_details.md, "TASK PLANNING (2026-12-25)", sections Q1 to Q5, with sections P1 and P9 and
Amendment 1 (A3) of m5_65_task_details.md. This driver lists the rows, runs them, and reads them.

THE ACTION (P1). M(x) is a real symmetric 3 x 3 matrix on a cubic grid of spacing h, the faces held:

    U = h^3 sum_n [ L1 sum_i |d_i M|^2 + kappa sum_{i<j} |[d_i M, d_j M]|^2 + v sum_k (tr M^k - c_k)^2 ]
      = U2 + U4 + UV,      c_k = 1 + delta^k,   kappa = v = 1,   the mirror-averaged stencil, J = 0

THE RELAXATION (Q1) is that of M5.42: `run_path` of m5_42_relax.py, imported. L-BFGS-B on the six components (20
correction pairs, relative tolerance 1e-15 on U, at most three restarts after a failed line search), stops saved at
1000, 3000 and 10 000 iterations, the cap. For the rows of QZ the cap is 20 000 and is one more stop. Labels:

    SMOOTH      no node holds more than 1 percent of the inertia, and none that holds more than 1e-4 of it holds
                more than 50 times the mean of its 26 neighbors
    CONVERGED   max |dU/dm| / h^3 <= 1e-3 at the last stop, and either an end by the function tolerance, or U and I
                within 1e-3, relative, of the stop of the previous target

Only the optimizer's own loop is carried here (`Descent`): it calls the same compiled routine as scipy's `minimize`,
in the same order, and can store the whole memory of the descent, so that a stopped row continues with the same
arithmetic. The selftest compares the two loops to the last bit.

THE READS (Q2)
    the loop        reader of M5.44: the largest connected set of pierced plaquettes, its radius, spread, distance
                    off its plane, and the second method (the smallest gap of the two larger lengths, 72 half planes)
    the whole turn  reader of M5.46: |q| = |(1 / 4 pi) sum of the solid angles of the lifted long axis| on the box
                    surface (one cell inside the faces) and on the largest liftable centered cube around the loop
    the terms       U2, U4, UV, and their rates under a uniform dilation of the field: U2, -U4, 3 UV
    the jump        the largest change of an entry of M between two neighboring free nodes
    the resolution  a loop has 40 plaquettes or more and a radius of at least 4 spacings

THE WORDS (Q3), between the two largest boxes a < b of a ladder at its coarser spacing, R the radius, H the half-box:

    SATURATES             | R_b / R_a - 1 | < 0.05                          by the reader and by the second method
    SCALES WITH THE BOX   | (R_b / H_b) / (R_a / H_a) - 1 | < 0.05          by both
    NEITHER               anything else, both changes printed

A radius goes to a word only from an end that is SMOOTH and CONVERGED, resolved, with one loop and with at most 1
percent of its nodes at a gap under 0.05 (M5.44, section 2, row 5). A row of QZ gives a radius only when both of its
starts do and the two radii are within 5 percent; the word is then the one that every pairing of the starts gives.

THE CONTROLS (Q4). CQ1, CQ2 and CQ3 guard every word and run before the rows; CQ4 guards the ladder of the end it
reads; CQ5 guards QA, QB, QC and QZ. CQ4 and CQ5 are computed from finished ends, in --reads.

    CQ1  the stored base state of M5.46 on half-box 8 relaxed again: U within 1e-6, one loop, radius within 0.01 of
         3.293; with L1 = 0.1 both differ
    CQ2  the twelve manufactured loops of M5.44: one loop, radius within h / 2; a uniform field: no loop
    CQ3  the stored ladder at L1 = 0.3, half-boxes 12 and 18: NEITHER, +36 and -9 percent; the stored base states on
         half-boxes 8 and 10: under 5 percent by both methods
    CQ4  every end: 1 on the largest liftable cube around the loop that stays two spacings inside the faces; the ring
         without a whole turn of M5.65 (P6, CN4): 0. With Omega the solid angle of the ring's disc, that ring is
         e1 = cos(Omega/4) x + sin(Omega/4) z,  e2 = -sin(Omega/4) x + cos(Omega/4) z,  e3 = y,
         with the lengths of the relaxed straight K line at the same distance from its axis
    CQ5  the radii of each pair of spacings within 3 percent of each other; the stored states without the quadratic
         term on half-box 6: 19 percent

EQUATION-TO-CODE MAP
    U2, U4, UV, dU/dM                      m5_42_eq42.kernel, Model.evaluate        (imported)
    the seed and the faces                 m5_42_eq42.Model.seed                    (imported)
    the descent, SMOOTH, CONVERGED         m5_42_relax.run_path, reads              (imported)
    the optimizer's loop, stop, resume     Descent
    the loop and the second method         m5_44_loops.read_state, second_method    (imported)
    the whole turn                         m5_46_degree.Surface.read (imported), whole_turn
    U2, -U4, 3 UV                          dilation_rates
    the jump between neighbors             largest_jump
    what lets a radius go to a word        objections, qz_objections
    SATURATES, SCALES, NEITHER             changes, rule, ladder_word
    CQ1, CQ2, CQ3                          control_cq1, control_cq2, control_cq3
    CQ4, CQ5                               read_cq4, read_cq5
    the ring without a whole turn          ring_solid_angle, line_lengths, neutral_ring
    M of A3 (a3_charge_energy)             charge_energy    (QB and QZ at 0.375, and QB at half-box 9, spacing 0.25)

COMMANDS (python stands for the interpreter with -I -B; DIR is the run folder)
    python m5_78_q_run.py --run-dir DIR --selftest
    python m5_78_q_run.py --run-dir DIR --next
    python m5_78_q_run.py --run-dir DIR --one NAME [--try K]
    python m5_78_q_run.py --run-dir DIR --rate NAME --iters N
    python m5_78_q_run.py --run-dir DIR --reads
    python m5_78_q_run.py --run-dir DIR --status
    python m5_78_q_run.py --run-dir DIR --freeze

--one, --next and --reads run only from DIR/scripts_frozen, whose files must match DIR/scripts_frozen/IDENTITY. That
identity is written into every item, stored descent, stored field and the summary. A descent of another identity is not
continued (exit 4), and an item of another identity is listed as not read.
"""

import argparse
import fcntl
import hashlib
import itertools
import json
import os
import shutil
import signal
import subprocess
import sys
import time
import traceback
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
SELF = Path(__file__).name
IMPORTED = ("m5_42_eq42.py", "m5_42_relax.py", "m5_44_loops.py", "m5_46_degree.py")
FINISHED = ("end", "cap", "done")
INTERRUPTED = ("wall", "stop", "ups")
CHECK_EVERY = 25          # iterations between two looks at the wall, the stop file and the power guard
SAVE_SECONDS = 1800.0     # the regular save of the whole descent
TRIES = 3
TARGETS = (1000, 3000, 10000)
CAP = 10000
CAP_Z = 20000
PLAQUETTES, SPACINGS, FIVE, THREE, GAP_SHARE = 40, 4.0, 0.05, 0.03, 0.01


# ------------------------------------------------------------------------------------------------ the catalog (Q1, Q4)

def tag(v, digits=0):
    return (f"{v:.3f}".replace(".", "") if digits else f"{v:g}".replace(".", "p"))


def item_name(ladder, hb, h, start):
    return f"{ladder}-hb{tag(hb)}-h{tag(h, 3)}-{start}"


def nodes_of(hb, h):
    return int(round(2 * hb / h)) + 1


def catalog():
    """The rows and the controls of the plan. Half-boxes `run` and `stored` are (half_box, spacing, ...)."""
    L = {}
    L["QA"] = dict(delta=0.05, L1=0.03, spacing=0.5, word=[15.0, 22.5], pairs=[15.0], fine=0.25, cap=CAP, starts=["seed"],
                   run=[[15.0, 0.5], [22.5, 0.5], [15.0, 0.25]],
                   stored=[[8.0, 0.5, "m5_46_B0a_end.npz", "chain:m5_46_chain_B0a.json"], [10.0, 0.5, "m5_46_B0c_end.npz", "chain:m5_46_chain_B0c.json"],
                           [8.0, 0.25, "m5_46_B0b_end.npz", "chain:m5_46_chain_B0b.json"], [10.0, 0.25, "m5_46_B0d_end.npz", "chain:m5_46_chain_B0d.json"]])
    for name, L1 in (("QB", 0.03), ("QC", 0.01)):
        L[name] = dict(delta=0.3, L1=L1, spacing=0.375, word=[12.0, 18.0], pairs=[9.0], fine=0.25, cap=CAP, starts=["seed"],
                       run=[[6.0, 0.375], [9.0, 0.375], [12.0, 0.375], [18.0, 0.375], [9.0, 0.25]], stored=[])
    for name, L1 in (("QD", 0.1), ("QE", 0.3)):
        ends = {(18.0, 0.1): "m5_42_r4_hb18_L0.1_j0_s01000.npz"}
        L[name] = dict(delta=0.3, L1=L1, spacing=0.375, word=[18.0, 27.0], pairs=[], fine=None, cap=CAP, starts=["seed"], run=[[27.0, 0.375]],
                       stored=[[hb, 0.375, ends.get((hb, L1), f"m5_42_r4_hb{hb:g}_L{L1}_j0_end.npz"), f"path:r4_hb{hb:g}_L{L1}"] for hb in (6.0, 9.0, 12.0, 18.0)])
    L["QZ"] = dict(delta=0.3, L1=0.0, spacing=0.375, word=[12.0, 18.0], pairs=[6.0, 9.0], fine=0.25, cap=CAP_Z, starts=["seed", "fromQB"],
                   run=[[6.0, 0.375, "fromQB"], [9.0, 0.375, "seed"], [9.0, 0.375, "fromQB"], [12.0, 0.375, "seed"], [12.0, 0.375, "fromQB"],
                        [18.0, 0.375, "seed"], [18.0, 0.375, "fromQB"], [6.0, 0.25, "seed"], [9.0, 0.25, "seed"]],
                   stored=[[6.0, 0.375, "m5_42_r3_g33_L0.0_j0_end.npz", "path:r3_g33_L0.0"]],
                   continued=[[9.0, 0.375, "r4b_hb9"], [12.0, 0.375, "r4b_hb12"], [6.0, 0.25, "r3_g49_L0.0"], [9.0, 0.25, "r4b_hb9_h025"]])
    base = dict(CQ1=dict(half_box=8.0, spacing=0.5, delta=0.05, L1=0.03, L1_other=0.1, stored="m5_46_B0a_end.npz", radius=3.293, cap=CAP),
                CQ2=dict(radii=[3.0, 4.25, 7.0], spacings=[0.375, 0.25], normals=[[0, 0, 1], [1, -1, 0]], half_box=9.0, delta=0.3),
                CQ3=dict(ladder=[[12.0, "m5_42_r4_hb12_L0.3_j0_end.npz"], [18.0, "m5_42_r4_hb18_L0.3_j0_end.npz"]], expect=[36, -9],
                         other=[[8.0, "m5_46_B0a_end.npz"], [10.0, "m5_46_B0c_end.npz"]]),
                CQ4=dict(ring=dict(R0=4.5, half_box=15.0, spacing=0.3, delta=0.4, center=[0.11, 0.17, 0.07],
                                   line="checkpoints/m5_63/s40/rows/R-K40-030/end.npz")),
                CQ5=dict(other=[["m5_42_r3_g33_L0.0_j0_end.npz", 0.375], ["m5_42_r3_g49_L0.0_j0_s10000.npz", 0.25]]))
    return dict(ladders=L, controls=base, targets=list(TARGETS), paths="m5_42_paths.json", data=None, toy=False)


def load_catalog(run_dir):
    """The plan's catalog; a run folder of the selftest carries its own (`toy_catalog.json`)."""
    f = run_dir / "toy_catalog.json"
    if f.exists():
        c = json.loads(f.read_text())
        assert c["toy"] is True
        return c
    return catalog()


def research_root():
    for p in [HERE, *HERE.parents]:
        if (p / "data" / "m5_42_paths.json").exists() and (p / "scripts" / "m5_42_eq42.py").exists():
            return p
    raise RuntimeError("the research folder was not found above the script")


def data_dir(cat):
    return Path(cat["data"]) if cat["data"] else research_root() / "data"


def items(cat):
    """name -> dict(kind, nodes, cost, needs, ...) in the plan's order. cost: node-evaluations at the cap."""
    out = {}
    q = cat["controls"]["CQ1"]
    n = nodes_of(q["half_box"], q["spacing"])
    out["CQ1"] = dict(kind="control", nodes=n, cost=2 * n ** 3 * q["cap"], needs=[])
    q = cat["controls"]["CQ2"]
    out["CQ2"] = dict(kind="control", nodes=max(nodes_of(q["half_box"], h) for h in q["spacings"]),
                      cost=sum(nodes_of(q["half_box"], h) ** 3 for h in q["spacings"]) * len(q["radii"]) * len(q["normals"]), needs=[])
    out["CQ3"] = dict(kind="control", nodes=0, cost=0, needs=[])
    for lad, s in cat["ladders"].items():
        done = {(c[0], c[1]): c[2] for c in s.get("continued", [])}
        for r in s["run"]:
            hb, h = r[0], r[1]
            start = r[2] if len(r) > 2 else "seed"
            n = nodes_of(hb, h)
            cont = done.get((hb, h)) if start == "seed" else None
            left = s["cap"] - (max(cat["targets"]) if cont else 0)
            needs = [item_name("QB", hb, h, "seed")] if start == "fromQB" else []
            out[item_name(lad, hb, h, start)] = dict(kind="row", nodes=n, cost=n ** 3 * left, needs=needs, ladder=lad, half_box=hb, spacing=h,
                                                      start=start, delta=s["delta"], L1=s["L1"], cap=s["cap"], continued=cont)
    return out


# ------------------------------------------------------------------------------------------------ files, marks, freeze

def plain(v):
    if isinstance(v, dict):
        return {str(k): plain(w) for k, w in v.items()}
    if isinstance(v, (list, tuple)):
        return [plain(w) for w in v]
    if hasattr(v, "tolist"):
        return plain(v.tolist())
    return v


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(text)
    os.replace(tmp, path)


def write_json(path, obj):
    write_text(path, json.dumps(plain(obj), indent=1) + "\n")


def read_item(run_dir, name):
    f = run_dir / "items" / f"{name}.json"
    return json.loads(f.read_text()) if f.exists() else None


def sha256(path):
    d = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            d.update(block)
    return d.hexdigest()


def identity(folder):
    lines = sorted(f"{sha256(folder / f)}  {f}" for f in (SELF, *IMPORTED))
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest(), lines


def freeze(run_dir):
    dst = run_dir / "scripts_frozen"
    if dst.exists():
        raise SystemExit("scripts_frozen exists; it is not overwritten")
    dst.mkdir(parents=True)
    for f in (SELF, *IMPORTED):
        shutil.copyfile(HERE / f, dst / f)
    ident, lines = identity(dst)
    (dst / "IDENTITY").write_text(ident + "\n" + "\n".join(lines) + "\n")
    print("frozen:", ident)


def frozen_or_refuse(run_dir):
    dst = run_dir / "scripts_frozen"
    if (run_dir / "toy_catalog.json").exists() and not dst.exists():
        return "toy"
    if not (dst / "IDENTITY").exists():
        raise SystemExit("REFUSED: the scripts are not frozen")
    if (run_dir / "toy_catalog.json").exists() and "selftest" not in run_dir.parts:
        raise SystemExit("REFUSED: a toy catalog in a frozen run folder")
    if HERE != dst.resolve():
        raise SystemExit("REFUSED: the running script is not the frozen copy")
    extra = sorted(p.name for p in dst.iterdir() if p.suffix in (".py", ".so") and p.name not in (SELF, *IMPORTED))
    if extra:
        raise SystemExit(f"REFUSED: other modules in the frozen folder: {extra}")
    ident, _ = identity(dst)
    if ident != (dst / "IDENTITY").read_text().split()[0]:
        raise SystemExit("REFUSED: a frozen file changed")
    return ident


def code_identity(run_dir):
    """The identity of the frozen scripts of the run folder, written into all that a run writes."""
    f = run_dir / "scripts_frozen" / "IDENTITY"
    return f.read_text().split()[0] if f.exists() else "toy"


def foreign_descents(run_dir, name):
    """The stored descents and finished parts of an item that were written under another identity."""
    import numpy as np
    ident, out = code_identity(run_dir), []
    for f in sorted((run_dir / "work" / name).glob("*_descent.npz")):
        with np.load(f, allow_pickle=False) as z:
            if json.loads(str(z["text"]))["meta"].get("identity") != ident:
                out.append(f.name)
    return out + [f.name for f in sorted((run_dir / "work" / name).glob("*_result.json")) if json.loads(f.read_text()).get("identity") != ident]


def stamp(path, ident):
    """Add the identity to a field that `run_path` stored (m6, x, J unchanged)."""
    import numpy as np
    with np.load(path, allow_pickle=False) as z:
        if "identity" in z.files:
            return
        d = {k: z[k] for k in z.files}
    tmp = path.with_name(path.name + ".tmp.npz")
    np.savez(tmp, identity=np.array(ident), **d)
    os.replace(tmp, path)


def pid_file(run_dir, name):
    return run_dir / "work" / f"{name}.pid"


def running(run_dir, name):
    """The process of the pid file is alive and its command line is this script on this item (a pid can be reused)."""
    try:
        pid = int(pid_file(run_dir, name).read_text())
    except (OSError, ValueError):
        return False
    if pid == os.getpid():
        return False
    line = subprocess.run(["/bin/ps", "-ww", "-p", str(pid), "-o", "command="], capture_output=True, text=True).stdout
    return SELF in line and name in line.split()


def take(run_dir, name):
    """The lock of an item, held by the open file until the process ends; None when another process holds it."""
    f = run_dir / "work" / f"{name}.lock"
    f.parent.mkdir(parents=True, exist_ok=True)
    lock = open(f, "a")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return lock
    except OSError:
        lock.close()
        return None


def mark(run_dir, name, text):
    write_text(run_dir / name, text.rstrip() + "\n")


class Halt(Exception):
    """A stop at a save boundary: wall, stop or ups."""


class Guard:
    """The three things a save boundary looks at: the wall cap, the stop file, the power guard."""

    def __init__(self, run_dir, register=False):
        top = run_dir.parent
        f = top / "cap_epoch.txt"
        self.cap_epoch = float(f.read_text().split()[0]) if f.exists() else None
        self.stop_file = top / "STOP"
        self.asked = False
        self.note = "present"
        self.ups = None
        folder = os.path.expanduser("~/Library/Application Support/UPSSentinel")
        sys.path.insert(0, folder)
        try:
            import ups_guard
            if register:
                ups_guard.register()
            self.ups = ups_guard
        except Exception as e:  # noqa: BLE001
            self.note = f"absent: {e}"
        finally:
            sys.path.remove(folder)
        if register:
            signal.signal(signal.SIGTERM, self._term)

    def _term(self, signum, frame):
        self.asked = True

    def reason(self):
        if self.asked or self.stop_file.exists():
            return "stop"
        if self.ups is not None and self.ups.wrap_up():
            return "ups"
        if self.cap_epoch is not None and time.time() >= self.cap_epoch:
            return "wall"
        return None


# ------------------------------------------------------------------------------------------------ the modules of record

def modules(run_dir):
    """The scripts of record, imported from this script's own folder. The compile cache goes to the run folder."""
    os.environ.setdefault("NUMBA_CACHE_DIR", str(run_dir / "cache" / "numba"))
    os.environ.setdefault("MPLCONFIGDIR", str(run_dir / "cache" / "mpl"))
    Path(os.environ["NUMBA_CACHE_DIR"]).mkdir(parents=True, exist_ok=True)
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    import m5_42_eq42 as Q
    import m5_42_relax as RX
    import m5_44_loops as LP
    import m5_46_degree as DG
    for m in (Q, RX, LP, DG):
        assert Path(m.__file__).resolve().parent == HERE, m.__file__
    return Q, RX, LP, DG


def model(Q, hb, h, delta, L1):
    mod = Q.Model(nodes_of(hb, h), hb, delta, L1, stencil="averaged", fixed_chart=True, free_faces=False, band=None)
    assert abs(mod.h - h) < 1e-12
    return mod


# ------------------------------------------------------------------------------------------------ the descent (Q1)

class Descent:
    """scipy's `minimize(method="L-BFGS-B")` without bounds, with its memory stored and restored.

    An instance stands in for the name `minimize` inside m5_42_relax. Each call follows scipy's own loop around the
    compiled routine `setulb` (one evaluation at the start point first; the callback after every iteration; the
    iteration and evaluation limits after the callback). `save` writes, in one file, the arrays the routine works on,
    the point, U, the gradient, and the record of `run_path` (stops, restarts, counts)."""

    ARRAYS = ("x", "g", "wa", "iwa", "task", "ln_task", "lsave", "isave", "dsave")

    def __init__(self, path, meta, record, guard, save_seconds=SAVE_SECONDS):
        self.path, self.meta, self.record, self.guard, self.save_seconds = path, meta, record, guard, save_seconds
        self.it, self.nfev = record["iteration"], record["nfev"]
        self.t0, self.seconds0 = time.time(), record["seconds"]
        self.last_save = time.time()
        self.memory = None
        self.after = None          # called after each callback of `run_path`

    def save(self, w, f, n_it, n_ev):
        rec = dict(self.record, iteration=self.it, nfev=self.nfev, seconds=self.seconds0 + time.time() - self.t0)
        text = json.dumps(plain(dict(record=rec, meta=self.meta, n_iterations=n_it, n_evaluations=n_ev)))
        tmp = self.path.with_name(self.path.name + ".tmp.npz")
        import numpy as np
        np.savez(tmp, f=np.float64(f), text=np.array(text), **{k: w[k] for k in self.ARRAYS})
        os.replace(tmp, self.path)
        self.last_save = time.time()

    def load(self):
        """Called before `run_path`: the stored memory and record, or None."""
        import numpy as np
        with np.load(self.path, allow_pickle=False) as z:
            d = json.loads(str(z["text"]))
            if d["meta"] != plain(self.meta):
                raise RuntimeError("the stored descent belongs to another start")
            self.memory = dict(f=float(z["f"]), n_iterations=d["n_iterations"], n_evaluations=d["n_evaluations"], **{k: z[k].copy() for k in self.ARRAYS})
        self.record.update(d["record"])
        self.it, self.nfev, self.seconds0 = d["record"]["iteration"], d["record"]["nfev"], d["record"]["seconds"]
        return self.memory["x"]

    def __call__(self, fun, x0, jac=None, method=None, callback=None, options=None):
        import numpy as np
        from scipy.optimize import OptimizeResult
        from scipy.optimize import _lbfgsb_py as S
        o = dict(options)
        m, factr, pgtol, maxiter, maxfun = o.pop("maxcor"), o.pop("ftol") / np.finfo(float).eps, o.pop("gtol"), o.pop("maxiter"), o.pop("maxfun")
        assert jac is True and method == "L-BFGS-B" and not o
        ity = np.int64 if S.HAS_ILP64 else np.int32
        n = x0.size
        seen = dict(x=None, f=None, g=None)

        def evaluate(x):
            if seen["x"] is None or not np.array_equal(x, seen["x"]):
                seen["x"] = x.copy()
                seen["f"], seen["g"] = fun(seen["x"])
                self.nfev += 1
                seen["n"] = seen.get("n", 0) + 1
            return seen["f"], seen["g"]

        w = dict(x=np.array(x0, dtype=np.float64).ravel(), g=np.zeros(n), wa=np.zeros(2 * m * n + 5 * n + 11 * m * m + 8 * m), iwa=np.zeros(3 * n, dtype=ity),
                 task=np.zeros(2, dtype=ity), ln_task=np.zeros(2, dtype=ity), lsave=np.zeros(4, dtype=ity), isave=np.zeros(44, dtype=ity), dsave=np.zeros(29))
        f, n_it = np.array(0.0), 0
        if self.memory is None:
            evaluate(w["x"])
        else:
            for k in self.ARRAYS:
                assert w[k].shape == self.memory[k].shape and w[k].dtype == self.memory[k].dtype
                w[k] = self.memory[k]
            f, seen["n"] = self.memory["f"], self.memory["n_evaluations"]
            self.memory = None
        nbd, low, up = np.zeros(n, dtype=ity), np.zeros(n), np.zeros(n)
        while True:
            w["g"] = w["g"].astype(np.float64)
            S._lbfgsb.setulb(m, w["x"], low, up, nbd, f, w["g"], factr, pgtol, w["wa"], w["iwa"], w["task"], w["lsave"], w["isave"], w["dsave"], 20, w["ln_task"])
            if w["task"][0] == 3:
                f, w["g"] = evaluate(w["x"])
            elif w["task"][0] == 1:
                n_it += 1
                self.it += 1
                if callback is not None:
                    callback(np.copy(w["x"]))
                if self.after is not None:
                    self.after()
                if n_it >= maxiter:
                    w["task"][:] = (5, 504)
                elif seen["n"] > maxfun:
                    w["task"][:] = (5, 502)
                elif self.it % CHECK_EVERY == 0:
                    why = self.guard.reason()
                    if why or time.time() - self.last_save > self.save_seconds:
                        self.save(w, f, n_it, seen["n"])
                    if why:
                        raise Halt(why)
            else:
                break
        msg = S.status_messages[w["task"][0]] + ": " + S.task_messages[w["task"][1]]
        return OptimizeResult(x=w["x"], fun=f, jac=w["g"], nit=n_it, nfev=seen["n"], message=msg)


def relax(mods, run_dir, name, part, mod, x0, meta, cap, targets, guard, record=None, save_seconds=SAVE_SECONDS):
    """One descent of U by `run_path` of M5.42, continued from its stored memory where there is one."""
    Q, RX, _, _ = mods
    import numpy as np
    work, states = run_dir / "work" / name, run_dir / "states"
    work.mkdir(parents=True, exist_ok=True)
    states.mkdir(parents=True, exist_ok=True)
    ident = code_identity(run_dir)
    done = work / f"{part}_result.json"
    if done.exists():
        res = json.loads(done.read_text())
        assert res["identity"] == ident
        return res
    record = dict(record or dict(iteration=0, stops=[], restarts=[], resumed_at=[], nfev=0, seconds=0.0))
    d = Descent(work / f"{part}_descent.npz", dict(meta, cap=cap, targets=list(targets), identity=ident), record, guard, save_seconds)
    x0 = Q.to6(np.where(mod.mask[..., None, None], Q.from6(np.asarray(x0).reshape(mod.shape6)), mod.seed)).reshape(-1)
    if d.path.exists():
        x0 = d.load()
        record["resumed_at"].append(record["iteration"])
    seen = [len(record["stops"])]
    own = work / f"{part}_ckpt.npz", work / f"{part}_state.json"

    def after():
        """The stops carry the identity; the field-only copy that `run_path` keeps for itself is not used and not kept."""
        for q in record["stops"][seen[0]:]:
            stamp(states / q["file"], ident)
        seen[0] = len(record["stops"])
        for f in own:
            f.unlink(missing_ok=True)

    d.after = after
    keep = RX.minimize, RX.CAP, RX.TARGETS
    RX.minimize, RX.CAP, RX.TARGETS = d, cap, tuple(targets)
    log = open(work / "log.txt", "a")

    def say(msg):
        log.write(f"[{time.strftime('%m-%d %H:%M:%S')}] {msg}\n")
        log.flush()

    try:
        say(f"{part} starts at iteration {record['iteration']}")
        _, res = RX.run_path(mod, dict(name=part, j="j0", start=meta["start"], clip=False), x0, 0.0, work, states, name, record, float("inf"), None, say)
        say(f"{part} ends at iteration {res['iterations']}: {res['message']} {res['label']} converged {res['converged']}")
    finally:
        RX.minimize, RX.CAP, RX.TARGETS = keep
        log.close()
    after()
    res["identity"] = ident
    write_json(done, res)
    d.path.unlink(missing_ok=True)
    return res


def stored_stop(cat, chain):
    """The last stop of a stored path of M5.42 at J = 0 and its record, as `run_path` takes them."""
    import numpy as np
    paths = json.loads((data_dir(cat) / cat["paths"]).read_text())
    p = {q["name"]: q for q in paths[chain]["paths"]}["j0"]
    assert p["J"] == 0.0 and p["iterations"] == max(cat["targets"]) == p["stops"][-1]["iteration"] and p["stops"][-1]["kind"] == "target"
    f = data_dir(cat) / p["end_file"]
    with np.load(f, allow_pickle=False) as z:
        x = z["m6"].reshape(-1)
    rec = dict(iteration=p["iterations"], stops=list(p["stops"]), restarts=list(p["restarts"]), resumed_at=list(p["resumed_at"]) + [p["iterations"]],
               nfev=p["evaluations"], seconds=0.0)
    return x, rec, dict(file=f.name, sha256=sha256(f), chain=chain, model=paths[chain]["model"])


def run_row(mods, run_dir, cat, name, it, guard):
    import numpy as np
    Q = mods[0]
    mod = model(Q, it["half_box"], it["spacing"], it["delta"], it["L1"])
    rec, source = None, "the seed of m5_42_eq42.Model"
    if it["start"] == "fromQB":
        qb = read_item(run_dir, it["needs"][0])
        f = run_dir / qb["state"]
        assert sha256(f) == qb["state_sha256"]
        with np.load(f, allow_pickle=False) as z:
            x0 = z["m6"].reshape(-1)
        source = dict(item=it["needs"][0], file=qb["state"], sha256=qb["state_sha256"], converged=qb["result"]["converged"])
    elif it["continued"]:
        x0, rec, source = stored_stop(cat, it["continued"])
        s = source["model"]
        assert (s["N"], s["half_box"], s["delta"], s["L1"], s["stencil"], s["free_faces"], s["band"]) == (mod.N, mod.half_box, mod.delta, mod.L1, "averaged", False, None)
    else:
        x0 = mod.seed6().reshape(-1)
    targets = list(cat["targets"]) + ([it["cap"]] if it["cap"] > max(cat["targets"]) else [])
    meta = dict(item=name, half_box=it["half_box"], spacing=it["spacing"], delta=it["delta"], L1=it["L1"], start=it["start"])
    res = relax(mods, run_dir, name, "j0", mod, x0, meta, it["cap"], targets, guard, record=rec)
    state = Path("states") / res["end_file"]
    return dict(status="cap" if res["ended_at_cap"] else "end", source=source, result=res, smooth=res["label"] == "SMOOTH", converged=res["converged"],
                state=str(state), state_sha256=sha256(run_dir / state))


# ------------------------------------------------------------------------------------------------ the reads (Q2)

def load_field(path):
    import numpy as np
    with np.load(path, allow_pickle=False) as z:
        return z["m6"].astype(np.float64), z["x"].astype(np.float64)


def loop_read(LP, m6, x):
    """The reader of M5.44 with the second method. Returns the record and the plaquettes of the largest set."""
    r = LP.read_state(m6, x, second=True)
    pts = r.pop("_points", None)
    lp = r["loop"]
    out = dict(loops=r["loops"], fragments=r["fragments"], pierced=r["pierced"], small_gap_share=r["small_gap_share"], count=0, radius=None, radius2=None)
    if lp:
        s = lp["second_method"]
        out.update(count=lp["count"], radius=lp["radius"], radius2=s["radius"], spread=lp["spread"], off_plane=lp["off_plane"], center=lp["center"], normal=lp["normal"],
                   gap_mean=lp["gap_mean"], second_spread=s["spread"], second_off_plane=s["off_plane"], radius_over_half_box=lp["radius"] / float(x[-1]),
                   distance_to_faces=float(x[-1] - abs(pts).max()), other_loops=[dict(count=o["count"], radius=o["radius"]) for o in r["other_loops"]])
    return out, pts


def cube_read(DG, n, gap, N, m, h):
    """|q| on the centered cube of half-width m h. The half-width is that of the nodes used, at any spacing."""
    c = (N - 1) // 2
    r = DG.Surface(N, [c - m] * 3, [c + m] * 3, half_width=m * h).read(n, gap)
    return dict(half_width=m * h, liftable=r["liftable"], abs_q=r["abs_q"] if r["liftable"] else None, reason=r["reason"], min_gap=r["min_gap"])


def whole_turn(DG, m6, x, pts):
    """The box surface, the largest liftable cube around the loop, and the largest one two spacings inside the faces."""
    N, h = len(x), float(x[1] - x[0])
    c = (N - 1) // 2
    n, gap = DG.director(m6)
    out = dict(box=cube_read(DG, n, gap, N, c - 1, h), around=None, around_inside_two=None)
    if pts is not None and len(pts):
        far = float(abs(pts).max())
        for m in range(c - 1, 0, -1):
            if m * h <= far + 1e-9:
                break
            r = out["box"] if m == c - 1 else cube_read(DG, n, gap, N, m, h)
            if r["liftable"]:
                out["around"] = out["around"] or r
                if m <= c - 2:
                    out["around_inside_two"] = r
                    break
    return out


def largest_jump(m6):
    """The largest change of an entry of M between two neighboring free nodes (the held shell left out)."""
    import numpy as np
    f = m6[1:-1, 1:-1, 1:-1]
    return max(float(np.abs(np.diff(f, axis=a)).max()) for a in range(3))


def dilation_rates(U2, U4, UV):
    return dict(U2=U2, minus_U4=-U4, three_UV=3 * UV, sum=U2 - U4 + 3 * UV)


def end_read(mods, m6, x, hb, h, delta, L1):
    Q, _, LP, DG = mods
    mod = model(Q, hb, h, delta, L1)
    assert m6.shape == mod.shape6 and abs(x - mod.x).max() < 1e-9
    p = mod.evaluate(m6.reshape(-1), 0.0, need_grad=True, need_I=False)
    lp, pts = loop_read(LP, m6, x)
    return dict(lp, U=p["U"], U2=p["U2"], U4=p["U4"], UV=p["UV"], dilation=dilation_rates(p["U2"], p["U4"], p["UV"]),
                gmax_over_h3=float(abs(p["grad"]).max() / mod.h ** 3), jump=largest_jump(m6), turn=whole_turn(DG, m6, x, pts))


def stored_labels(mods, cat, source, m6, hb, h, delta, L1):
    """SMOOTH and CONVERGED of a stored end: from the record of M5.42, or by its rule on a base state of M5.46."""
    kind, key = source.split(":")
    if kind == "path":
        p = {q["name"]: q for q in json.loads((data_dir(cat) / cat["paths"]).read_text())[key]["paths"]}["j0"]
        return p["label"] == "SMOOTH", bool(p["converged"])
    rec = json.loads((data_dir(cat) / key).read_text())
    r = mods[1].reads(model(mods[0], hb, h, delta, L1), m6.reshape(-1), 0.0)
    return r["label"] == "SMOOTH", bool(r["gmax_over_h3"] <= 1e-3 and any(e["event"] == "function tolerance" for e in rec["events"]))


# ------------------------------------------------------------------------------------------------ the words (Q3)

def objections(e):
    """What keeps the radius of an end from a word, each with the rule it comes from (empty: it goes to a word)."""
    if e is None:
        return ["no finished end [Q2, the end]"]
    why = []
    if not e["smooth"]:
        why.append("not SMOOTH [Q2, the end]")
    if not e["converged"]:
        why.append("not CONVERGED [Q2, the end]")
    if e["radius"] is None:
        return why + ["no loop [Q2, the loop]"]
    if e["loops"] != 1:
        why.append(f"{e['loops']} loops [M5.44, section 2, row 5: one loop]")
    if e["small_gap_share"] > GAP_SHARE:
        why.append(f"{100 * e['small_gap_share']:.2f} percent of the nodes at a gap under 0.05 [M5.44, section 2, row 5: at most 1]")
    if e["count"] < PLAQUETTES:
        why.append(f"{e['count']} plaquettes [Q2, the resolution: at least {PLAQUETTES}]")
    if e["radius"] < SPACINGS * e["spacing"]:
        why.append(f"a radius of {e['radius'] / e['spacing']:.2f} spacings [Q2, the resolution: at least 4]")
    return why


def apart(a, b):
    """|a - b| over the smaller one."""
    return abs(a - b) / min(a, b)


def qz_gives_radius(ends):
    """The rule of Q1: both starts SMOOTH and CONVERGED, with a loop, and the two radii within 5 percent."""
    return (all(e is not None and e["smooth"] and e["converged"] and e["radius"] is not None for e in ends) and
            max(apart(a["radius"], b["radius"]) for a in ends for b in ends) <= FIVE)


def qz_objections(ends, starts):
    why = [f"from {s}: {t}" for s, e in zip(starts, ends) for t in objections(e)]
    if not why and not qz_gives_radius(ends):
        why.append(f"the radii of the two starts are {100 * apart(*(e['radius'] for e in ends)):.2f} percent apart [Q1, the rows of QZ: within 5]")
    return why


def changes(a, b):
    """The change of the radius and of the radius over the half-box from end a to the larger box b, by both methods."""
    out = {}
    for k, r in (("reader", "radius"), ("second", "radius2")):
        out[k] = dict(radius=b[r] / a[r] - 1, share=(b[r] / b["half_box"]) / (a[r] / a["half_box"]) - 1)
    return out


def rule(ch):
    if all(abs(c["radius"]) < FIVE for c in ch.values()):
        return "SATURATES"
    if all(abs(c["share"]) < FIVE for c in ch.values()):
        return "SCALES WITH THE BOX"
    return "NEITHER"


def find(ends, ladder, hb, h, start):
    return next((e for e in ends if e["ladder"] == ladder and e["half_box"] == hb and e["spacing"] == h and e["start"] == start), None)


GUARDS = dict(CQ1="the relaxation", CQ2="the loop reader", CQ3="the rule", CQ4="the whole turn", CQ5="the spacing")


def grounds(ctl, cq4, cq5, unread, todo):
    """For the reasons of `ladder_word`: what in each control was not met, and why an end is absent."""
    out = {}
    for n, r in ctl.items():
        if not r or r["status"] != "done":
            out[n] = f"no result read ({r['status'] if r else 'missing'})"
        elif not r["met"]:
            out[n] = f"try {r['tries']} did not meet: {r.get('bar')}"
    for key, met in cq4["met"].items():
        bad = [f"half-box {r['half_box']:g}, spacing {r['spacing']:g}, {r['start']} reads {cube_text(r['cube'])}" for r in cq4["numbers"] if f"CQ4:{r['ladder']}" == key and not r["ok"]]
        if not cq4["other_input"]["reads_zero"]:
            bad.append("the ring without a whole turn does not read 0")
        if not met:
            out[key] = ", ".join(bad) or "no end of the ladder"
    for key, met in cq5["met"].items():
        bad = [f"half-box {r['half_box']:g}, {r['start']}: " + (f"{100 * r['apart']:.2f} percent apart (at most 3)" if r["apart"] is not None else "no pair of radii")
               + "".join(f", {t}" for t in r["objections"]) for r in cq5["numbers"] if f"CQ5:{r['ladder']}" == key and not r["ok"]]
        if not cq5["other_input"]["outside"]:
            bad.append("the stored states without the quadratic term are not more than 3 percent apart")
        if not met:
            out[key] = ", ".join(bad)
    for u in unread:
        t = todo.get(u["name"])
        if t and t["kind"] == "row":
            out[(t["ladder"], t["half_box"], t["spacing"], t["start"])] = f"the row {u['name']} is absent: {u['status']}"
    return out


def ladder_word(name, spec, ends, met, detail=None):
    """The word of a ladder, or none with the reasons. `met` maps CQ1, CQ2, CQ3, CQ4:<ladder>, CQ5:<ladder> to a bool;
    `detail` (of `grounds`) only adds to the text of a reason."""
    why, detail = [], detail or {}
    guards = ["CQ1", "CQ2", "CQ3", f"CQ4:{name}"] + ([f"CQ5:{name}"] if spec["pairs"] else [])
    for g in guards:
        if not met.get(g):
            c = g.split(":")[0]
            why.append(f"control {c} not met [Q4, {GUARDS[c]}]" + (f": {detail[g]}" if g in detail else ""))
    a, b = ([find(ends, name, hb, spec["spacing"], s) for s in spec["starts"]] for hb in spec["word"])
    for hb, row in zip(spec["word"], (a, b)):
        t = qz_objections(row, spec["starts"]) if len(row) > 1 else objections(row[0])
        why += [f"half-box {hb:g}: {v}" for v in t]
        why += [f"half-box {hb:g}: {detail[k]}" for k in ((name, hb, spec["spacing"], s) for s in spec["starts"]) if k in detail]
    pairings, found = [], set()
    for (s, p), (t, q) in itertools.product(zip(spec["starts"], a), zip(spec["starts"], b)):
        if p is not None and q is not None and p["radius"] is not None and q["radius"] is not None:
            ch = changes(p, q)
            pairings.append(dict(starts=[s, t], changes=ch, rule=rule(ch)))
            found.add(pairings[-1]["rule"])
    if len(found) > 1 or not (why or found):
        why.append("the pairings of the two starts do not give one word [Q3 on every pairing of the starts of Q1]: "
                   + ", ".join(f"{p['starts'][0]} with {p['starts'][1]} {p['rule']}" for p in pairings))
    return dict(ladder=name, half_boxes=spec["word"], word=None if why else found.pop(), withheld_because=why, pairings=pairings)


# ------------------------------------------------------------------------------------------------ the controls (Q4)

def control_cq1(mods, run_dir, cat, guard):
    Q, _, LP, _ = mods
    c = cat["controls"]["CQ1"]
    m6, x = load_field(data_dir(cat) / c["stored"])
    U0 = model(Q, c["half_box"], c["spacing"], c["delta"], c["L1"]).evaluate(m6.reshape(-1), 0.0, need_grad=False, need_I=False)["U"]
    out = {}
    for part, L1 in (("main", c["L1"]), ("other", c["L1_other"])):
        mod = model(Q, c["half_box"], c["spacing"], c["delta"], L1)
        meta = dict(item="CQ1", half_box=c["half_box"], spacing=c["spacing"], delta=c["delta"], L1=L1, start="seed")
        res = relax(mods, run_dir, "CQ1", part, mod, mod.seed6().reshape(-1), meta, c["cap"], cat["targets"], guard)
        f, xx = load_field(run_dir / "states" / res["end_file"])
        lp, _ = loop_read(LP, f, xx)
        U = res["stops"][-1]["U"]
        out[part] = dict(L1=L1, U=U, U_minus_stored=U - U0, loops=lp["loops"], radius=lp["radius"], radius2=lp["radius2"], label=res["label"], converged=res["converged"],
                         iterations=res["iterations"], message=res["message"], U_agrees=bool(abs(U - U0) <= 1e-6),
                         radius_agrees=bool(lp["loops"] == 1 and abs(lp["radius"] - c["radius"]) <= 0.01))
    a, b = out["main"], out["other"]
    return dict(met=a["U_agrees"] and a["radius_agrees"] and not b["U_agrees"] and not b["radius_agrees"], U_stored=U0, radius_stored=c["radius"],
                bar="U within 1e-6 (absolute) of the stored end; one loop, radius within 0.01", numbers=a, other_input=b)


def control_cq2(mods, cat):
    import numpy as np
    LP = mods[2]
    c = cat["controls"]["CQ2"]
    rows = []
    for h, R0, nu in itertools.product(c["spacings"], c["radii"], c["normals"]):
        m6, x = LP.manufactured(R0, nu, h, half_box=c["half_box"], delta=c["delta"])
        r, _ = loop_read(LP, m6, x)
        ok = r["loops"] == 1 and abs(r["radius"] - R0) <= h / 2
        rows.append(dict(spacing=h, R0=R0, normal=nu, loops=r["loops"], fragments=r["fragments"], radius=r["radius"], radius2=r["radius2"], ok=bool(ok)))
    u = np.zeros((len(x),) * 3 + (6,))
    u[..., 3], u[..., 5] = c["delta"], 1.0
    other = loop_read(LP, u, x)[0]
    return dict(met=all(r["ok"] for r in rows) and other["loops"] == 0 and other["pierced"] == 0, bar="one loop, radius within half a spacing", numbers=rows,
                other_input=dict(field="uniform", loops=other["loops"], pierced=other["pierced"]))


def control_cq3(mods, cat):
    LP = mods[2]
    c = cat["controls"]["CQ3"]

    def pair(p):
        e = []
        for hb, f in p:
            m6, x = load_field(data_dir(cat) / f)
            assert abs(x[-1] - hb) < 1e-9
            e.append(dict(loop_read(LP, m6, x)[0], half_box=hb, file=f))
        ch = changes(*e)
        return dict(files=[q["file"] for q in e], radii=[q["radius"] for q in e], radii2=[q["radius2"] for q in e], changes=ch, rule=rule(ch))

    a, b = pair(c["ladder"]), pair(c["other"])
    got = [round(100 * a["changes"]["reader"][k]) for k in ("radius", "share")]
    return dict(met=a["rule"] == "NEITHER" and got == c["expect"] and all(abs(v["radius"]) < FIVE for v in b["changes"].values()),
                bar=f"NEITHER, {c['expect']} percent by the reader, in whole percents", numbers=dict(a, percent=got), other_input=b)


def ring_solid_angle(X, R0, center):
    """The solid angle of the disc of a circle of radius R0 in the plane z = center_z, signed by the side of the plane:
    it jumps by 4 pi across the disc and tends to 0 far away (complete elliptic integrals K and Pi)."""
    import numpy as np
    from scipy.special import ellipk, elliprf, elliprj
    r = np.hypot(X[..., 0] - center[0], X[..., 1] - center[1])
    z = X[..., 2] - center[2]
    top = np.sqrt(z * z + (r + R0) ** 2)
    k2, a2 = 4 * r * R0 / top ** 2, 4 * r * R0 / (r + R0) ** 2
    pi3 = elliprf(0.0, 1 - k2, 1.0) + a2 / 3 * elliprj(0.0, 1 - k2, 1.0, 1 - a2)
    lift = 2 * np.abs(z) / top
    return np.sign(z) * (np.where(r < R0, 2 * np.pi, 0.0) - lift * ellipk(k2) + lift * (r - R0) / (r + R0) * pi3)


def line_lengths(LP, m6, x):
    """The three lengths of a straight line along x against the distance to its axis: azimuthal means in the plane x = 0."""
    import numpy as np
    d = np.arange(0.0, x[-1] - 0.5, (x[1] - x[0]) / 2)
    phi = np.arange(72) * 2 * np.pi / 72
    pts = np.stack([np.zeros((len(d), 72)), d[:, None] * np.cos(phi), d[:, None] * np.sin(phi)], -1)
    w = np.linalg.eigvalsh(LP.sample6(m6, x, pts)[..., LP.IDX])
    return d, w.mean(1)[:, ::-1]


def neutral_ring(LP, hb, h, R0, center, delta, profile):
    """The closed line of M5.65, P6: no whole turn. profile = (distances, lengths in falling order)."""
    import numpy as np
    x = np.linspace(-hb, hb, nodes_of(hb, h))
    X = np.stack(np.meshgrid(x, x, x, indexing="ij"), -1)
    a = ring_solid_angle(X, R0, center) / 4
    c, s, o = np.cos(a), np.sin(a), np.zeros_like(a)
    frame = (np.stack([c, o, s], -1), np.stack([-s, o, c], -1), np.stack([o, o + 1, o], -1))
    dist = np.hypot(np.hypot(X[..., 0] - center[0], X[..., 1] - center[1]) - R0, X[..., 2] - center[2])
    M = sum(np.interp(dist, profile[0], profile[1][:, k], right=(1.0, delta, 0.0)[k])[..., None, None] * np.einsum("...i,...j->...ij", e, e) for k, e in enumerate(frame))
    return LP.to6(M), x


def read_cq4(mods, cat, ends, ladders):
    """CQ4 on every end, and on the ring without a whole turn."""
    import numpy as np
    _, _, LP, DG = mods
    c = cat["controls"]["CQ4"]["ring"]
    if c.get("line"):
        profile = line_lengths(LP, *load_field(research_root() / c["line"]))
    else:
        profile = (np.array([0.0, 1.0]), np.array([[(1 + c["delta"]) / 2, (1 + c["delta"]) / 2, 0.0], [1.0, c["delta"], 0.0]]))
    m6, x = neutral_ring(LP, c["half_box"], c["spacing"], c["R0"], c["center"], c["delta"], profile)
    lp, pts = loop_read(LP, m6, x)
    t = whole_turn(DG, m6, x, pts)["around_inside_two"]
    other = dict(loops=lp["loops"], radius=lp["radius"], cube=t, reads_zero=bool(t is not None and t["abs_q"] == 0))
    met, rows = {}, []
    for e in ends:
        q = e["turn"]["around_inside_two"]
        rows.append(dict(ladder=e["ladder"], half_box=e["half_box"], spacing=e["spacing"], start=e["start"], cube=q, ok=bool(q is not None and q["abs_q"] == 1)))
    for lad in ladders:
        mine = [r["ok"] for r in rows if r["ladder"] == lad]
        met[f"CQ4:{lad}"] = bool(mine and all(mine) and other["reads_zero"])
    return dict(met=met, bar="1 on the largest liftable cube around the loop, two spacings inside the faces", numbers=rows, other_input=other)


def read_cq5(mods, cat, ends):
    """CQ5 on every pair of spacings. Every start of the coarser row is set against the finer row."""
    LP = mods[2]
    r = [loop_read(LP, *load_field(data_dir(cat) / f))[0]["radius"] for f, _ in cat["controls"]["CQ5"]["other"]]
    other = dict(files=[f for f, _ in cat["controls"]["CQ5"]["other"]], radii=r, apart=apart(*r) if None not in r else None)
    other["outside"] = bool(other["apart"] is not None and other["apart"] > THREE)
    met, rows = {}, []
    for lad, s in cat["ladders"].items():
        if not s["pairs"]:
            continue
        oks = []
        for hb in s["pairs"]:
            fine = find(ends, lad, hb, s["fine"], "seed")
            for st in s["starts"]:
                e = find(ends, lad, hb, s["spacing"], st)
                why = [f"spacing {s['spacing']:g}: {t}" for t in objections(e)] + [f"spacing {s['fine']:g}: {t}" for t in objections(fine)]
                both = e is not None and fine is not None and e["radius"] is not None and fine["radius"] is not None
                d = apart(e["radius"], fine["radius"]) if both else None
                d2 = apart(e["radius2"], fine["radius2"]) if both else None
                ok = bool(not why and d is not None and d <= THREE)
                oks.append(ok)
                rows.append(dict(ladder=lad, half_box=hb, start=st, radius=e and e["radius"], radius_fine=fine and fine["radius"], apart=d, apart_second_method=d2,
                                 objections=why, ok=ok))
        met[f"CQ5:{lad}"] = bool(oks and all(oks) and other["outside"])
    return dict(met=met, bar="the two radii within 3 percent, both from ends that can give a radius", numbers=rows, other_input=other)


# ------------------------------------------------------------------------------------------------ --one

def one(run_dir, name, try_k=None, guard=None):
    cat = load_catalog(run_dir)
    todo = items(cat)
    if name not in todo:
        print("no such item:", name)
        return 2
    it = todo[name]
    out = run_dir / "items" / f"{name}.json"
    prev = read_item(run_dir, name)
    tries = prev["tries"] if prev else 1
    history = prev.get("history", []) if prev else []
    ident, retry = code_identity(run_dir), False
    if prev and prev["status"] in FINISHED:
        if prev.get("identity") != ident and try_k in (None, tries):
            print(f"{name} is finished under another identity ({prev.get('identity')}); nothing changed")
            return 4
        if not (it["kind"] == "control" and not prev["met"] and try_k is not None):
            print(name, "is finished:", prev["status"])
            return 0
        if try_k != tries + 1 or try_k > TRIES:
            print(f"try {try_k} refused: {tries} counted, the limit is {TRIES}")
            return 2
        history = history + [{k: v for k, v in prev.items() if k != "history"}]
        tries, retry = try_k, True
    elif try_k is not None and try_k != tries:
        print(f"try {try_k} refused: this is try {tries}")
        return 2
    for need in it["needs"]:
        q = read_item(run_dir, need)
        if not q or q["status"] not in FINISHED:
            print(f"{name} waits for {need}")
            return 2
        if q.get("identity") != ident:
            print(f"{name} starts from {need}, written under another identity ({q.get('identity')}); nothing changed")
            return 4
    if running(run_dir, name):
        print(name, "is running in another process")
        return 4
    bad = [] if retry else foreign_descents(run_dir, name)
    if bad:
        print(f"{name}: work/{name}/{', '.join(bad)} was written under another identity than {ident}; not continued, nothing changed")
        return 4
    lock = take(run_dir, name)
    if lock is None:
        print(name, "is held by another process")
        return 4
    if read_item(run_dir, name) != prev:
        print(name, "was written by another process meanwhile; nothing changed")
        lock.close()
        return 4
    write_text(pid_file(run_dir, name), str(os.getpid()))
    if retry:
        shutil.rmtree(run_dir / "work" / name, ignore_errors=True)
    rec = dict(name=name, identity=ident, **{k: v for k, v in it.items() if k != "needs"}, tries=tries, history=history)
    code = 0
    try:
        guard = guard or Guard(run_dir, register=True)
        rec["power_guard"] = guard.note
        why = guard.reason()
        if why:
            raise Halt(why)
        mods = modules(run_dir)
        if it["kind"] == "row":
            rec.update(run_row(mods, run_dir, cat, name, it, guard))
        else:
            r = control_cq1(mods, run_dir, cat, guard) if name == "CQ1" else control_cq2(mods, cat) if name == "CQ2" else control_cq3(mods, cat)
            rec.update(r, status="done")
    except Halt as e:
        rec["status"] = str(e)
    except BaseException:  # noqa: BLE001
        rec.update(status="fault", traceback=traceback.format_exc())
        code = 3
    rec["written"] = time.strftime("%Y-%m-%d %H:%M:%S")
    write_json(out, rec)
    if rec["status"] == "fault":
        mark(run_dir, "CODE_FAULT", f"{name}\n{rec['traceback']}")
    if it["kind"] == "control" and rec["status"] == "done":
        f = run_dir / f"CHECKS_NOT_MET_{name}"
        if rec["met"]:
            f.unlink(missing_ok=True)
        else:
            mark(run_dir, f.name, f"{name} not met at try {tries} of {TRIES}")
    pid_file(run_dir, name).unlink(missing_ok=True)
    lock.close()
    print(name, rec["status"], "" if rec.get("met") is None else f"met {rec['met']}")
    return code


# ------------------------------------------------------------------------------------------------ --next and --status

def cuts(run_dir, todo):
    """The items cut by `cuts.txt`, with the rows that start from a cut row, and the names in it that are no item."""
    f = run_dir / "cuts.txt"
    names = {t.split("#")[0].strip() for t in f.read_text().splitlines()} - {""} if f.exists() else set()
    return {n for n, it in todo.items() if n in names or names & set(it["needs"])}, sorted(names - set(todo))


def next_items(run_dir, clear=None):
    """What can be launched now. An interrupted item can be launched again once nothing asks it to stop (`clear`).

    A fault, an unknown name in cuts.txt, a control not met with a try left, or an item written under another identity
    is named in `blocked`; nothing is listed and the part is not done until it is settled by hand."""
    todo, ident = items(load_catalog(run_dir)), code_identity(run_dir)
    cut, unknown = cuts(run_dir, todo)
    rec = {n: read_item(run_dir, n) for n in todo}
    if clear is None:
        clear = Guard(run_dir).reason() is None
    status = {n: ("running" if running(run_dir, n) else r["status"] if r else "missing") for n, r in rec.items()}
    faults = [n for n, r in rec.items() if r and r["status"] == "fault"]
    f = run_dir / "CODE_FAULT"
    if f.exists():
        faults += [n for n in f.read_text().split("\n")[:1] if n not in faults]
    other = [n for n, r in rec.items() if r and r.get("identity") != ident]
    blocked = None
    held = False
    for n, it in todo.items():
        if it["kind"] != "control" or n in cut:
            continue
        r = rec[n]
        if status[n] == "done" and not r["met"]:
            f = run_dir / f"CHECKS_NOT_MET_{n}"
            if not f.exists():
                mark(run_dir, f.name, f"{n} not met at try {r['tries']} of {TRIES}")
            if r["tries"] < TRIES:         # a further try may come: what the control guards waits for it
                blocked, held = blocked or f.name, True
        elif status[n] != "done":
            held = True
    ready, waiting = [], False
    for n, it in todo.items():
        if n in cut or status[n] in FINISHED:
            continue
        launchable = status[n] == "missing" or (status[n] in INTERRUPTED and clear)
        if not launchable or (it["kind"] == "row" and held) or any(status[q] not in FINISHED for q in it["needs"]):
            waiting = True
            continue
        ready.append(dict(name=n, kind=it["kind"], nodes=it["nodes"], cost=it["cost"]))
    if faults:
        blocked = "CODE_FAULT " + ", ".join(faults)
    elif unknown:
        blocked = "CUTS_UNKNOWN_NAME " + ", ".join(unknown)
    elif other:
        blocked = blocked or "OTHER_IDENTITY " + ", ".join(other)
    if faults or unknown or other:
        waiting, ready = True, []
    ready.sort(key=lambda r: (r["kind"] != "control", -r["cost"]))
    return dict(ready=ready, running_ok=True, done=not ready and not waiting, blocked=blocked,
                interrupted=[n for n, s in status.items() if s in INTERRUPTED], running=[n for n, s in status.items() if s == "running"])


def show_status(run_dir):
    todo, ident = items(load_catalog(run_dir)), code_identity(run_dir)
    cut, unknown = cuts(run_dir, todo)
    for n in unknown:
        print("ERROR: cuts.txt names no item:", n)
    print(f"{'item':28s} {'kind':8s} {'nodes':>5s} {'cost':>9s}  status")
    for n, it in todo.items():
        r = read_item(run_dir, n)
        s = "cut" if n in cut and not (r and r["status"] in FINISHED) else "running" if running(run_dir, n) else r["status"] if r else "missing"
        if r and r["status"] in FINISHED:
            s += f", met {r['met']}, try {r['tries']}" if it["kind"] == "control" else f", {r['result']['label']}, converged {r['converged']}, iteration {r['result']['iterations']}"
        if r and r.get("identity") != ident:
            s += ", another identity"
        print(f"{n:28s} {it['kind']:8s} {it['nodes']:5d} {it['cost']:9.2e}  {s}")


# ------------------------------------------------------------------------------------------------ --rate

def rate(run_dir, name, iters):
    """n iterations of the item's own descent from the seed of its box; only counts and seconds are written."""
    it = items(load_catalog(run_dir))[name]
    if it["kind"] != "row" and name != "CQ1":
        raise SystemExit("this item has no descent")
    c = it if it["kind"] == "row" else load_catalog(run_dir)["controls"]["CQ1"]
    mods = modules(run_dir)
    warm = model(mods[0], 2.0, 0.5, c["delta"], c["L1"])
    warm.evaluate(warm.seed6().reshape(-1), 0.0)
    mod = model(mods[0], c["half_box"], c["spacing"], c["delta"], c["L1"])

    class Free:
        def reason(self):
            return None

    d = Descent(None, {}, dict(iteration=0, nfev=0, seconds=0.0), Free(), float("inf"))

    def fun(z):
        p = mod.evaluate(z, 0.0)
        return p["E"], p["grad"].ravel()

    t = time.time()
    d(fun, mod.seed6().reshape(-1), jac=True, method="L-BFGS-B", options=dict(maxiter=iters, maxfun=20 * CAP, ftol=1e-15, gtol=0.0, maxcor=20))
    s = time.time() - t
    write_json(run_dir / "rate" / f"{name}.json", dict(name=name, nodes=mod.N, iterations=d.it, evaluations=d.nfev, node_evaluations=d.nfev * mod.N ** 3, seconds=s,
                                                        node_evaluations_per_second=d.nfev * mod.N ** 3 / s))
    print(name, "timed:", d.it, "iterations,", d.nfev, "evaluations")


# ------------------------------------------------------------------------------------------------ --reads

def charge_energy(ends, coarse=0.375, pair=(9.0, 0.25), single="QB", double="QZ", starts=("seed", "fromQB")):
    """A3 of M5.65: the energy of the charge at rest for the ends of QB and QZ at the coarser spacing, and for the one
    finer end of QB that A3 prints beside its coarser one (`pair`: its half-box and spacing)."""
    out = []
    for e in ends:
        if e["ladder"] not in (single, double) or (e["spacing"] != coarse and (e["ladder"], e["half_box"], e["spacing"]) != (single, *pair)):
            continue
        if e["ladder"] == single:
            given = bool(e["smooth"] and e["converged"] and e["radius"] is not None)
        else:
            given = bool(qz_gives_radius([find(ends, double, e["half_box"], coarse, s) for s in starts]))
        out.append(dict(ladder=e["ladder"], half_box=e["half_box"], spacing=e["spacing"], start=e["start"], U=e["U"], U2=e["U2"], U4=e["U4"], UV=e["UV"],
                        smooth=e["smooth"], converged=e["converged"], radius_given=given))
    return out


def all_ends(mods, run_dir, cat):
    """Every stored end of the ladders and every finished row, read by Q2."""
    ends, unread = [], []
    for lad, s in cat["ladders"].items():
        for hb, h, f, source in s["stored"]:
            p = data_dir(cat) / f
            m6, x = load_field(p)
            e = end_read(mods, m6, x, hb, h, s["delta"], s["L1"])
            e["smooth"], e["converged"] = stored_labels(mods, cat, source, m6, hb, h, s["delta"], s["L1"])
            ends.append(dict(e, ladder=lad, half_box=hb, spacing=h, start="seed", L1=s["L1"], delta=s["delta"], stored=True, status="stored", iterations=None, message=None,
                             file=f, sha256=sha256(p)))
    todo, ident = items(cat), code_identity(run_dir)
    cut, unknown = cuts(run_dir, todo)
    unread += [dict(name=n, status="an unknown name in cuts.txt") for n in unknown]
    for n, it in todo.items():
        r = read_item(run_dir, n)
        if r and r.get("identity") != ident:
            unread.append(dict(name=n, status=f"written under another identity ({r.get('identity')})"))
            continue
        if it["kind"] != "row":
            continue
        if not r or r["status"] not in FINISHED:
            unread.append(dict(name=n, status=r["status"] if r else "cut" if n in cut else "missing"))
            continue
        p = run_dir / r["state"]
        if sha256(p) != r["state_sha256"]:
            raise RuntimeError(f"the stored end of {n} changed after its item was written")
        m6, x = load_field(p)
        e = end_read(mods, m6, x, it["half_box"], it["spacing"], it["delta"], it["L1"])
        ends.append(dict(e, ladder=it["ladder"], half_box=it["half_box"], spacing=it["spacing"], start=it["start"], L1=it["L1"], delta=it["delta"], stored=False,
                         status=r["status"], iterations=r["result"]["iterations"], message=r["result"]["message"], smooth=r["smooth"], converged=r["converged"],
                         file=r["state"], sha256=r["state_sha256"]))
    order = list(cat["ladders"])
    ends.sort(key=lambda e: (order.index(e["ladder"]), -e["spacing"], e["half_box"], e["start"] != "seed"))
    return ends, unread


def summarize(run_dir):
    cat = load_catalog(run_dir)
    mods = modules(run_dir)
    ends, unread = all_ends(mods, run_dir, cat)
    for e in ends:
        e["objections"] = objections(e)
    cq4, cq5 = read_cq4(mods, cat, ends, cat["ladders"]), read_cq5(mods, cat, ends)
    ident = code_identity(run_dir)
    ctl = {n: read_item(run_dir, n) for n in ("CQ1", "CQ2", "CQ3")}
    ctl = {n: dict(status="written under another identity") if r and r.get("identity") != ident else r for n, r in ctl.items()}
    met = {n: bool(r and r["status"] == "done" and r["met"]) for n, r in ctl.items()}
    met.update(cq4["met"])
    met.update(cq5["met"])
    detail = grounds(ctl, cq4, cq5, unread, items(cat))
    words = {n: ladder_word(n, s, ends, met, detail) for n, s in cat["ladders"].items()}
    against = [dict(ladder=n, L1=cat["ladders"][n]["L1"], delta=cat["ladders"][n]["delta"],
                    radii=[dict(half_box=e["half_box"], start=e["start"], radius=e["radius"]) for e in ends
                           if e["ladder"] == n and e["spacing"] == cat["ladders"][n]["spacing"] and e["half_box"] in w["half_boxes"]])
               for n, w in words.items() if w["word"] == "SATURATES"]
    qb = cat["ladders"]["QB"]
    a3 = charge_energy(ends, coarse=qb["spacing"], pair=(qb["pairs"][0], qb["fine"]))
    s = dict(identity=ident, words=words, controls_met=met, controls=dict({n: (r and {k: r.get(k) for k in ("status", "met", "tries", "bar", "numbers", "other_input")}) for n, r in ctl.items()},
                                                          CQ4=cq4, CQ5=cq5), ends=ends, not_read=unread, saturated_radius_against_L1=against, a3_charge_energy=a3)
    write_json(run_dir / "summary.json", s)
    write_text(run_dir / "summary.md", tables(cat, s))
    print("ends read:", len(ends), " not read:", len(unread), " words:", {n: w["word"] for n, w in words.items()})


def num(v, d=3):
    return "none" if v is None else f"{v:.{d}f}"


def pct(v, sign=True):
    return "none" if v is None else f"{100 * v:{'+' if sign else ''}.1f}"


def cube_text(q):
    return "none" if q is None else f"{q['abs_q'] if q['liftable'] else q['reason']} ({q['half_width']:g})"


def tables(cat, s):
    T = ["# Part Q: the loop of a charge at rest against the box", "", f"Identity of the frozen scripts: `{s['identity']}`", "", "## Words", "",
         "| Ladder | δ | L₁ | Half-Boxes | Word | Starts | Radius Change % (Reader, Second) | Share Change % (Reader, Second) | Rule Of The Pairing | Withheld Because |",
         "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for n, w in s["words"].items():
        for p in w["pairings"] or [None]:
            c = p and p["changes"]
            T.append(f"| {n} | {cat['ladders'][n]['delta']:g} | {cat['ladders'][n]['L1']:g} | {w['half_boxes'][0]:g}, {w['half_boxes'][1]:g} | {w['word'] or 'no word'} | "
                     + (f"{p['starts'][0]}, {p['starts'][1]} | {pct(c['reader']['radius'])}, {pct(c['second']['radius'])} | {pct(c['reader']['share'])}, {pct(c['second']['share'])} | {p['rule']}"
                        if p else "none | none | none | none") + f" | {'nothing' if w['word'] else 'the list under this table'} |")
    for n, w in s["words"].items():
        if not w["word"]:
            T += ["", f"### {n}: no word, withheld by", ""] + [f"{i + 1}. {t}" for i, t in enumerate(w["withheld_because"])]
    T += ["", "## Ends", "", "The resolution of a radius is the difference between the two spacings on the box where the ladder has a pair (CQ5).", "",
          "| Ladder | Half-Box | Spacing | Start | Source | Iterations | SMOOTH | CONVERGED | Loops (Plaquettes) | Radius | Second Method | Spread | Off Plane | To The Faces | "
          "Resolution % | Box Surface (Half-Width) | Largest Cube Around | What Keeps It From A Word |", "| " + " | ".join(["---"] * 18) + " |"]
    pair = {}
    for r in s["controls"]["CQ5"]["numbers"]:
        pair.setdefault(r["ladder"], []).append(f"{pct(r['apart'], False)} at {r['half_box']:g}" + (f" {r['start']}" if r["ladder"] == "QZ" else ""))
    for e in s["ends"]:
        T.append(f"| {e['ladder']} | {e['half_box']:g} | {e['spacing']:g} | {e['start']} | {'stored' if e['stored'] else e['status']} | {e['iterations'] or 'none'} | {e['smooth']} | {e['converged']} | "
                 f"{e['loops']} ({e['count']}) | {num(e['radius'])} | {num(e['radius2'])} | {num(e.get('spread'))} | {num(e.get('off_plane'))} | {num(e.get('distance_to_faces'), 2)} | "
                 f"{', '.join(pair.get(e['ladder'], ['no pair']))} | {cube_text(e['turn']['box'])} | {cube_text(e['turn']['around'])} | {'; '.join(e['objections']) or 'nothing'} |")
    T += ["", "## Terms", "", "| Ladder | Half-Box | Spacing | Start | U | U₂ | U₄ | U_V | −U₄ | 3 U_V | Sum Of The Three Rates | Largest Gradient Over h³ |".replace("−", "-"),
          "| " + " | ".join(["---"] * 12) + " |"]
    for e in s["ends"]:
        d = e["dilation"]
        T.append(f"| {e['ladder']} | {e['half_box']:g} | {e['spacing']:g} | {e['start']} | {num(e['U'], 4)} | {num(e['U2'], 4)} | {num(e['U4'], 4)} | {num(e['UV'], 4)} | {num(d['minus_U4'], 4)} | "
                 f"{num(d['three_UV'], 4)} | {num(d['sum'], 4)} | {e['gmax_over_h3']:.1e} |")
    T += ["", "## The largest change between neighboring free nodes, QZ beside QB", "", "| Half-Box | Spacing | QZ From The Seed | QZ From The End Of QB | QB |", "| --- | --- | --- | --- | --- |"]
    for hb, h in sorted({(e["half_box"], e["spacing"]) for e in s["ends"] if e["ladder"] == "QZ"}, key=lambda t: (-t[1], t[0])):
        T.append(f"| {hb:g} | {h:g} | " + " | ".join(num((find(s["ends"], *k) or {}).get("jump")) for k in (("QZ", hb, h, "seed"), ("QZ", hb, h, "fromQB"), ("QB", hb, h, "seed"))) + " |")
    T += ["", "## Controls", "", "| Control | Met |", "| --- | --- |"] + [f"| {k} | {v} |" for k, v in s["controls_met"].items()]
    c4, c5 = s["controls"]["CQ4"], s["controls"]["CQ5"]
    T += ["", f"CQ4 on the ring without a whole turn: {cube_text(c4['other_input']['cube'])}. CQ5 on the stored states without the quadratic term: "
          f"{pct(c5['other_input']['apart'], False)} percent apart.", "", "| CQ4: Ladder | Half-Box | Spacing | Start | Cube Two Spacings Inside The Faces | Reads 1 |", "| --- | --- | --- | --- | --- | --- |"]
    T += [f"| {r['ladder']} | {r['half_box']:g} | {r['spacing']:g} | {r['start']} | {cube_text(r['cube'])} | {r['ok']} |" for r in c4["numbers"]]
    T += ["", "| CQ5: Ladder | Half-Box | Start | Radius | Radius, Finer | Apart % | Apart %, Second Method | Within 3 Percent, Both Able To Give A Radius | What Stands Against |", "| " + " | ".join(["---"] * 9) + " |"]
    T += [f"| {r['ladder']} | {r['half_box']:g} | {r['start']} | {num(r['radius'])} | {num(r['radius_fine'])} | {pct(r['apart'], False)} | {pct(r['apart_second_method'], False)} | {r['ok']} | "
          f"{'; '.join(r['objections']) or 'nothing'} |" for r in c5["numbers"]]
    if s["saturated_radius_against_L1"]:
        T += ["", "## The radius against L₁, ladders that read SATURATES", "", "| Ladder | δ | L₁ | Radii (Half-Box) |", "| --- | --- | --- | --- |"]
        T += [f"| {r['ladder']} | {r['delta']:g} | {r['L1']:g} | {', '.join(num(q['radius']) + ' (' + format(q['half_box'], 'g') + ')' for q in r['radii'])} |" for r in s["saturated_radius_against_L1"]]
    if s["not_read"]:
        T += ["", "## Items not read", "", "| Item | Why |", "| --- | --- |"] + [f"| {r['name']} | {r['status']} |" for r in s["not_read"]]
    return "\n".join(T) + "\n"


# ------------------------------------------------------------------------------------------------ the selftest (toys only)

def toy_catalog(run_dir):
    """A run of toy size: none of its boxes, spacings, lengths or coefficients is one of the plan's."""
    L = {}
    L["QA"] = dict(delta=0.2, L1=0.07, spacing=0.8, word=[4.0, 5.6], pairs=[4.0], fine=0.4, cap=70, starts=["seed"], run=[[4.0, 0.8], [5.6, 0.8], [4.0, 0.4]], stored=[])
    L["QB"] = dict(delta=0.35, L1=0.07, spacing=0.7, word=[4.2, 5.6], pairs=[4.2], fine=0.6, cap=70, starts=["seed"], run=[[4.2, 0.7], [5.6, 0.7], [4.2, 0.6]], stored=[])
    L["QZ"] = dict(delta=0.35, L1=0.0, spacing=0.7, word=[4.2, 5.6], pairs=[4.2], fine=0.6, cap=90, starts=["seed", "fromQB"],
                   run=[[4.2, 0.7, "seed"], [4.2, 0.7, "fromQB"], [5.6, 0.7, "seed"], [5.6, 0.7, "fromQB"], [4.2, 0.6, "seed"]], stored=[], continued=[[5.6, 0.7, "toyz"]])
    c = dict(CQ1=dict(half_box=4.8, spacing=0.6, delta=0.2, L1=0.07, L1_other=0.4, stored="toy_base.npz", radius=0.0, cap=900),
             CQ2=dict(radii=[2.6, 3.7], spacings=[0.4], normals=[[0, 0, 1], [0, 1, 1]], half_box=6.4, delta=0.25),
             CQ3=dict(ladder=[[5.6, "toy_ring_a.npz"], [8.4, "toy_ring_b.npz"]], expect=[0, 0], other=[[5.6, "toy_ring_c.npz"], [6.8, "toy_ring_d.npz"]]),
             CQ4=dict(ring=dict(R0=3.3, half_box=7.6, spacing=0.4, delta=0.25, center=[0.07, 0.13, 0.05], line=None)),
             CQ5=dict(other=[["toy_ring_a.npz", 0.4], ["toy_ring_b.npz", 0.4]]))
    return dict(ladders=L, controls=c, targets=[20, 50], paths="toy_paths.json", data=str(run_dir / "toy_data"), toy=True)


def selftest(run_dir):
    import numpy as np
    root = run_dir / "dev" / "selftest"
    shutil.rmtree(root, ignore_errors=True)
    toy = root / "toy" / "q"
    (toy / "toy_data").mkdir(parents=True)
    mods = Q, RX, LP, DG = modules(run_dir)
    results = []

    def check(name, ok, note=""):
        results.append(bool(ok))
        print(("PASS  " if ok else "FAIL  ") + name + (f"   {note}" if note else ""), flush=True)

    class Plan:
        """A guard that asks for a stop at chosen looks."""

        def __init__(self, at=(), why="stop"):
            self.at, self.why, self.n, self.note = set(at), why, 0, "test"

        def reason(self):
            self.n += 1
            return self.why if self.n in self.at else None

    # 1. the energy by term against a direct sum over the eight orientations
    mod = model(Q, 2.4, 0.6, 0.35, 0.07)
    rng = np.random.default_rng(7)
    m6 = mod.seed6() + 0.2 * rng.standard_normal(mod.shape6)

    def direct(m6, h, L1, delta):
        M, U = Q.from6(m6), np.zeros(3)
        for s in itertools.product((0, 1), repeat=3):
            here = tuple(slice(0, -1) if b else slice(1, None) for b in s)
            D = []
            for a in range(3):
                nb = list(here)
                nb[a] = slice(1, None) if s[a] else slice(0, -1)
                D.append((M[tuple(nb)] - M[here]) / h)
            U[0] += L1 * sum((d ** 2).sum() for d in D)
            U[1] += sum(((D[i] @ D[j] - D[j] @ D[i]) ** 2).sum() for i, j in ((0, 1), (0, 2), (1, 2)))
            P = np.eye(3)
            for k in (1, 2, 3):
                P = P @ M[here]
                U[2] += ((np.trace(P, axis1=-2, axis2=-1) - 1 - delta ** k) ** 2).sum()
        return U * h ** 3 / 8

    p = mod.evaluate(m6.reshape(-1), 0.0)
    ref = direct(m6, mod.h, mod.L1, mod.delta)
    got = np.array([p["U2"], p["U4"], p["UV"]])
    check("energy by term equals the direct sum", np.abs(got / ref - 1).max() < 1e-12, f"{np.abs(got / ref - 1).max():.1e}")
    off = direct(m6, mod.h, 2 * mod.L1, mod.delta + 0.01)
    check("  other answer: another L1 and delta differ in U2 and UV, not in U4", abs(got[0] / off[0] - 1) > 0.1 and abs(got[2] / off[2] - 1) > 1e-6 and abs(got[1] / off[1] - 1) < 1e-12)
    e = 1e-6 * rng.standard_normal(mod.shape6) * mod.mask[..., None]
    num_d = (mod.evaluate((m6 + e).reshape(-1), 0.0)["U"] - mod.evaluate((m6 - e).reshape(-1), 0.0)["U"]) / 2
    check("gradient equals the difference quotient", abs(num_d / (p["grad"] * e).sum() - 1) < 1e-6)
    check("the three dilation rates", dilation_rates(2.0, 3.0, 5.0) == dict(U2=2.0, minus_U4=-3.0, three_UV=15.0, sum=14.0))
    scale = [model(Q, 2.4 * s, 0.6 * s, 0.35, 0.07).evaluate(m6.reshape(-1), 0.0) for s in (1 - 1e-5, 1 + 1e-5)]
    slope = [(scale[1][k] - scale[0][k]) / 2e-5 for k in ("U2", "U4", "UV")]
    d = dilation_rates(*got)
    check("  they are the slopes of the terms under a dilation", max(abs(a / b - 1) for a, b in zip(slope, (d["U2"], d["minus_U4"], d["three_UV"]))) < 1e-6)

    # 2. the descent: scipy's own loop, this loop, and a stopped and continued one
    toymod = model(Q, 4.8, 0.6, 0.2, 0.07)
    x0 = toymod.seed6().reshape(-1)
    meta = dict(start="seed", toy=1)

    def go(name, guard, cap=900, targets=(40, 90), save=float("inf")):
        while True:
            try:
                return relax(mods, toy, name, "j0", toymod, x0, meta, cap, targets, guard, save_seconds=save)
            except Halt:
                pass

    (root / "scipy").mkdir()
    keep = RX.CAP, RX.TARGETS
    RX.CAP, RX.TARGETS = 900, (40, 90)
    xs, rs = RX.run_path(toymod, dict(name="j0", j="j0", start="seed", clip=False), x0, 0.0, root / "scipy", root / "scipy", "s", {}, float("inf"), None, lambda m: None)
    RX.CAP, RX.TARGETS = keep
    a = go("whole", Plan())
    fa = load_field(toy / "states" / a["end_file"])[0]
    slim = [{k: v for k, v in s.items() if k not in ("seconds", "file")} for s in rs["stops"]]
    same = lambda r: [{k: v for k, v in plain(s).items() if k not in ("seconds", "file")} for s in r["stops"]] == plain(slim)  # noqa: E731
    check("this loop equals scipy's minimize to the last bit", np.array_equal(fa.reshape(-1), xs) and same(a) and (a["iterations"], a["evaluations"], a["message"]) == (rs["iterations"], rs["evaluations"], rs["message"]),
          f"{a['iterations']} iterations, {a['evaluations']} evaluations, {a['message'][:46]}")
    b = go("resumed", Plan(at=(2, 3, 5, 9)))
    fb = load_field(toy / "states" / b["end_file"])[0]
    check("a descent stopped four times and continued equals it to the last bit", np.array_equal(fa, fb) and same(b) and b["evaluations"] == a["evaluations"] and len(b["resumed_at"]) == 4,
          f"continued at {b['resumed_at']}")
    st = toy / "states" / "m5_42_whole_j0_s00040.npz"
    xr = RX.run_path
    RX.CAP, RX.TARGETS = 900, (40, 90)
    xo, _ = xr(toymod, dict(name="j0", j="j0", start="seed", clip=False), load_field(st)[0].reshape(-1), 0.0, root / "scipy", root / "scipy", "o", dict(iteration=40), float("inf"), None, lambda m: None)
    RX.CAP, RX.TARGETS = keep
    check("  other answer: continued from the field alone, without the memory, it differs", not np.array_equal(xo, xs), f"largest difference {np.abs(xo - xs).max():.1e}")

    class Faulty:
        """The toy box with a gradient 1e9 times too large on evaluations 150 to 197: the line search fails there."""

        def __init__(self):
            self.n = 0

        def __getattr__(self, k):
            return getattr(toymod, k)

        def evaluate(self, z, J, **kw):
            p = toymod.evaluate(z, J, **kw)
            if not kw:
                self.n += 1
                p["grad"] = p["grad"] * 1e9 if 150 <= self.n <= 197 else p["grad"]
            return p

    RX.CAP, RX.TARGETS = 900, (40, 90)
    xf, rf = RX.run_path(Faulty(), dict(name="j0", j="j0", start="seed", clip=False), x0, 0.0, root / "scipy", root / "scipy", "f", {}, float("inf"), None, lambda m: None)
    RX.CAP, RX.TARGETS = keep
    box, rg = Faulty(), None
    looks = Plan(at=(3, 6, 8))
    while rg is None:
        try:
            rg = relax(mods, toy, "faulty", "j0", box, x0, meta, 900, (40, 90), looks)
        except Halt:
            pass
    check("a failed line search and its restart, stopped three times: equal to scipy's to the last bit", len(rf["restarts"]) >= 1 and rg["restarts"] == rf["restarts"] and rg["evaluations"] == rf["evaluations"]
          and np.array_equal(load_field(toy / "states" / rg["end_file"])[0].reshape(-1), xf) and max(rg["resumed_at"]) > rf["restarts"][0]["iteration"], f"restarts at {[q['iteration'] for q in rf['restarts']]}, continued at {rg['resumed_at']}, {rf['iterations']} iterations")
    check("the finished descent is read, not run again", go("whole", Plan(at=(1,)))["evaluations"] == a["evaluations"])
    c = go("short", Plan(), cap=30, targets=(20, 50))
    check("the end rule: the whole descent CONVERGED, one stopped at iteration 30 refused", a["converged"] and a["label"] == "SMOOTH" and not c["converged"] and c["ended_at_cap"] and c["iterations"] == 30,
          f"gates {a['stops'][-1]['gmax_over_h3']:.1e}, {c['stops'][-1]['gmax_over_h3']:.1e}")
    spike = x0.reshape(toymod.shape6).copy()
    spike[9, 8, 8] = (3.0, 0.5, 0, -3.0, 0, 0)
    check("  the label: a planted spike is not SMOOTH", RX.reads(toymod, spike.reshape(-1), 0.0)["label"] != "SMOOTH" and RX.reads(toymod, x0, 0.0)["label"] == "SMOOTH")
    try:
        d = Descent(toy / "work" / "x.npz", dict(meta, L1=9), dict(iteration=0, stops=[], restarts=[], resumed_at=[], nfev=0, seconds=0.0), Plan())
        d.save(dict.fromkeys(Descent.ARRAYS, np.zeros(1)), 0.0, 1, 1)
        d.meta = meta
        d.load()
        check("a stored descent of another start is refused", False)
    except RuntimeError:
        check("a stored descent of another start is refused", True)

    # 3. the readers
    m6, x = LP.manufactured(3.4, (0, 1, 1), 0.4, half_box=7.2, delta=0.25)
    r, pts = loop_read(LP, m6, x)
    check("loop reader: one loop of radius 3.4, both methods", r["loops"] == 1 and abs(r["radius"] - 3.4) < 0.2 and abs(r["radius2"] - 3.4) < 0.4, f"{r['radius']:.3f}, {r['radius2']:.3f}")
    u = np.zeros(m6.shape)
    u[..., 0], u[..., 5] = 1.0, 0.25
    check("  other answer: a uniform field has none", loop_read(LP, u, x)[0]["loops"] == 0 and loop_read(LP, u, x)[0]["radius"] is None)
    _, X = DG.grid(7.2, 0.4)
    two = loop_read(LP, DG.ring_field(X, (-2.8, 2.8), 2.7, delta=0.25), x)[0]
    check("  other answer: two rings are two loops, and give no radius to a word", two["loops"] == 2 and any(t.startswith("2 loops") for t in objections(dict(two, smooth=True, converged=True, spacing=0.4))))
    m6 = DG.ring_field(X, (0.0,), 3.4, delta=0.25)
    r, pts = loop_read(LP, m6, x)
    t = whole_turn(DG, m6, x, pts)
    check("whole turn: 1 around the ring opened from a hedgehog, on the box surface and two spacings inside", t["box"]["abs_q"] == t["around"]["abs_q"] == t["around_inside_two"]["abs_q"] == 1
          and abs(t["box"]["half_width"] - 6.8) < 1e-9 and abs(t["around_inside_two"]["half_width"] - 6.4) < 1e-9, f"cube {t['around_inside_two']['half_width']:g}")
    line = lambda k: (np.array([0.0, 0.9, 2.0]), np.array([[0.62, 0.62, 0.0], [0.9, 0.35, 0.0], [1.0, k, 0.0]]))  # noqa: E731
    m6, xn = neutral_ring(LP, 7.2, 0.4, 3.1, (0.07, 0.13, 0.05), 0.25, line(0.25))
    r, pts = loop_read(LP, m6, xn)
    t = whole_turn(DG, m6, xn, pts)
    check("  other answer: 0 around the ring without a whole turn", r["loops"] == 1 and abs(r["radius"] - 3.1) < 0.2 and t["around"]["abs_q"] == t["around_inside_two"]["abs_q"] == 0, f"radius {r['radius']:.3f}")
    m6 = DG.ring_field(X, (0.0,), 6.5, delta=0.25)
    r, pts = loop_read(LP, m6, x)
    t = whole_turn(DG, m6, x, pts)
    check("  other answer: a loop within two spacings of the faces has no cube", t["around_inside_two"] is None)
    pts3 = rng.uniform(-6, 6, (40, 3))
    rr, ph = (np.arange(400) + 0.5) / 400 * 2.3, (np.arange(720) + 0.5) / 720 * 2 * np.pi
    Rr, Ph = np.meshgrid(rr, ph, indexing="ij")
    quad = []
    for q in pts3:
        v = q - np.stack([Rr * np.cos(Ph) + 0.2, Rr * np.sin(Ph) - 0.1, 0 * Rr + 0.3], -1)
        quad.append((v[..., 2] / np.linalg.norm(v, axis=-1) ** 3 * Rr).sum() * (rr[1] - rr[0]) * (ph[1] - ph[0]))
    an = ring_solid_angle(pts3, 2.3, (0.2, -0.1, 0.3))
    far = np.abs(pts3[:, 2] - 0.3) > 0.3
    check("solid angle of the disc against a sum over it", np.abs(an - quad)[far].max() < 2e-3, f"{np.abs(an - quad)[far].max():.1e}")
    jump = ring_solid_angle(np.array([[0.2, 0.5, 0.3 + 1e-9], [0.2, 0.5, 0.3 - 1e-9], [0.2, 4.0, 0.3 + 1e-9]]), 2.3, (0.2, -0.1, 0.3))
    check("  it jumps by 4 pi across the disc and vanishes beside it", abs(jump[0] - jump[1] - 4 * np.pi) < 1e-6 and abs(jump[2]) < 1e-6)
    X6 = np.stack(np.meshgrid(x, x, x, indexing="ij"), -1)
    d = np.hypot(X6[..., 1], X6[..., 2])
    f = np.zeros(d.shape + (6,))
    f[..., 0], f[..., 3], f[..., 5] = 1 + 0.1 * np.exp(-d ** 2), 0.4, 0.1 * np.exp(-d ** 2)
    prof = line_lengths(LP, f, x)
    check("lengths of a straight line against the distance", np.abs(prof[1][:, 0] - 1 - 0.1 * np.exp(-prof[0] ** 2)).max() < 0.01 and np.abs(prof[1][:, 1] - 0.4).max() < 1e-12)
    m6 = np.zeros((9, 9, 9, 6))
    m6[0] = 5.0
    m6[5:, 3, 3, 4] = 0.3
    check("largest change between free neighbors: a planted 0.3; the held shell is left out", abs(largest_jump(m6) - 0.3) < 1e-15 and largest_jump(0 * m6) == 0)

    # 4. every word, on planted ends
    base = dict(smooth=True, converged=True, loops=1, count=90, small_gap_share=0.0, spacing=0.5)
    spec1 = dict(spacing=0.5, word=[10.0, 14.0], pairs=[10.0], starts=["seed"])
    spec2 = dict(spec1, starts=["seed", "fromQB"])
    good = {k: True for k in ("CQ1", "CQ2", "CQ3", "CQ4:QX", "CQ5:QX")}

    def end(hb, r, start="seed", r2=None, **kw):
        return dict(base, ladder="QX", half_box=hb, start=start, radius=r, radius2=r if r2 is None else r2, **kw)

    def word(ends, spec=spec1, met=good):
        return ladder_word("QX", spec, ends, met)["word"]

    check("word SATURATES", word([end(10.0, 5.0), end(14.0, 5.2)]) == "SATURATES")
    check("word SCALES WITH THE BOX", word([end(10.0, 5.0), end(14.0, 7.1)]) == "SCALES WITH THE BOX")
    check("word NEITHER", word([end(10.0, 5.0), end(14.0, 6.0)]) == "NEITHER")
    check("  SATURATES by the reader alone, SCALES by the reader alone: NEITHER", word([end(10.0, 5.0), end(14.0, 5.2, r2=5.3)]) == word([end(10.0, 5.0), end(14.0, 7.1, r2=6.4)]) == "NEITHER")
    check("  the bar itself (5 percent) is not under it", word([end(10.0, 4.0), end(14.0, 4.2000001)]) == "NEITHER")
    bad = dict(smooth=False), dict(converged=False), dict(count=39), dict(loops=2), dict(small_gap_share=0.02), dict(spacing=0.5, radius=1.99)
    check("  no word: not SMOOTH, not CONVERGED, 39 plaquettes, two loops, a gap share of 2 percent, 1.99 for 4 spacings",
          all(word([dict(end(10.0, 5.0), **b), end(14.0, 5.2)]) is None and word([end(10.0, 5.0), dict(end(14.0, 5.2), **b)]) is None for b in bad))
    check("  no word: a missing box, no loop", word([end(10.0, 5.0)]) is None and word([end(10.0, 5.0), dict(end(14.0, 5.0), radius=None, radius2=None, loops=0, count=0)]) is None)
    check("  no word: each control not met or absent", all(word([end(10.0, 5.0), end(14.0, 5.2)], met={**good, k: False}) is None for k in good) and word([end(10.0, 5.0), end(14.0, 5.2)], met={}) is None)
    nopair = {k: v for k, v in good.items() if k != "CQ5:QX"}
    check("  a ladder without a pair of spacings does not ask for CQ5", word([end(10.0, 5.0), end(14.0, 5.2)], dict(spec1, pairs=[]), nopair) == "SATURATES")
    four = lambda a, b, c, d: [end(10.0, a), end(10.0, b, "fromQB"), end(14.0, c), end(14.0, d, "fromQB")]  # noqa: E731
    check("two starts: SATURATES, SCALES, NEITHER", [word(four(*v), spec2) for v in ((5, 5.05, 5.1, 5.12), (5, 5.02, 7.0, 7.05), (5, 5.02, 6, 6.02))] == ["SATURATES", "SCALES WITH THE BOX", "NEITHER"])
    check("  no word: the starts 6 percent apart; the pairings disagree; one start not CONVERGED; one start missing",
          word(four(5, 5.3, 5.1, 5.1), spec2) is None and word(four(5, 5.2, 5.24, 5.3), spec2) is None and word([dict(q, converged=q["start"] == "seed") for q in four(5, 5, 5, 5)], spec2) is None
          and word(four(5, 5, 5, 5)[:3], spec2) is None)
    qe = [dict(end(6.3, 3.0), ladder="QB", U=1.0, U2=0.5, U4=0.3, UV=0.2, spacing=0.7), dict(end(6.3, 3.0), ladder="QZ", U=1.0, U2=0.0, U4=0.6, UV=0.4, spacing=0.7),
          dict(end(6.3, 3.1, "fromQB"), ladder="QZ", U=1.1, U2=0.0, U4=0.6, UV=0.5, spacing=0.7), dict(end(9.1, 3.0), ladder="QZ", U=1.0, U2=0.0, U4=0.6, UV=0.4, spacing=0.7),
          dict(end(9.1, 3.3, "fromQB"), ladder="QZ", U=1.0, U2=0.0, U4=0.6, UV=0.4, spacing=0.7)]
    a3 = charge_energy(qe, coarse=0.7, pair=(6.3, 0.45))
    check("the print of A3: a radius given at 3 percent, not at 10, with every key", [r["radius_given"] for r in a3] == [True, True, True, False, False]
          and all(set(r) == {"ladder", "half_box", "spacing", "start", "U", "U2", "U4", "UV", "smooth", "converged", "radius_given"} for r in a3)
          and [r["radius_given"] for r in charge_energy([dict(q, converged=False) for q in qe], coarse=0.7)] == [False] * 5)
    more = [dict(qe[0], spacing=0.45, U=7.0), dict(qe[0], half_box=9.1, spacing=0.45), dict(qe[1], spacing=0.45), dict(qe[0], ladder="QC", spacing=0.45)]
    fine = [r for r in charge_energy(qe + more, coarse=0.7, pair=(6.3, 0.45)) if r["spacing"] == 0.45]
    check("  the one finer end of QB is in it, no other finer end", len(fine) == 1 and (fine[0]["ladder"], fine[0]["half_box"], fine[0]["U"], fine[0]["radius_given"]) == ("QB", 6.3, 7.0, True) and set(fine[0]) == set(a3[0])
          and len(charge_energy(qe + more, coarse=0.7, pair=(6.3, 0.45))) == 6)
    plan = [dict(qe[0], half_box=hb, spacing=h) for hb, h in ((9.0, 0.375), (9.0, 0.25), (12.0, 0.25))]
    check("  the plan's own pair is half-box 9 at 0.25", [(r["half_box"], r["spacing"]) for r in charge_energy(plan)] == [(9.0, 0.375), (9.0, 0.25)]
          and (catalog()["ladders"]["QB"]["pairs"], catalog()["ladders"]["QB"]["fine"]) == ([9.0], 0.25))

    # 5. CQ4 and CQ5 on planted ends, their files toy fields
    cat = toy_catalog(toy)
    data = toy / "toy_data"
    for f, R0, hb in (("a", 3.3, 5.6), ("b", 4.2, 8.4), ("c", 2.9, 5.6), ("d", 2.95, 6.8)):
        m6, x = LP.manufactured(R0, (0, 0, 1), 0.4, half_box=hb, delta=0.25)
        np.savez(data / f"toy_ring_{f}.npz", m6=m6, x=x)
    turn = lambda q: dict(around_inside_two=q)  # noqa: E731
    ends = [dict(end(4.0, 3.0), ladder="QA", spacing=0.8, turn=turn(dict(abs_q=1))), dict(end(5.6, 3.0), ladder="QA", spacing=0.8, turn=turn(dict(abs_q=0))),
            dict(end(4.0, 3.05), ladder="QA", spacing=0.4, turn=turn(dict(abs_q=1))), dict(end(4.2, 3.0), ladder="QB", spacing=0.7, turn=turn(dict(abs_q=1))),
            dict(end(4.2, 3.2), ladder="QB", spacing=0.6, turn=turn(dict(abs_q=1))), dict(end(4.2, 3.0), ladder="QZ", spacing=0.7, turn=turn(None))]
    ends[0]["count"] = ends[2]["count"] = 90
    for e in ends:
        e["radius"] *= 2 if e["ladder"] == "QA" else 1
    q4, q5 = read_cq4(mods, cat, ends, cat["ladders"]), read_cq5(mods, cat, ends)
    check("CQ4: 0 on the toy ring; met with every end at 1, not met with an end at 0 or without a cube", q4["other_input"]["reads_zero"] and q4["met"] == {"CQ4:QA": False, "CQ4:QB": True, "CQ4:QZ": False})
    check("CQ5: met at 1.7 percent, not met at 6.7, not met with a missing row", q5["met"] == {"CQ5:QA": True, "CQ5:QB": False, "CQ5:QZ": False} and q5["other_input"]["outside"],
          f"{[r['apart'] and round(r['apart'], 3) for r in q5['numbers']]}")
    for r in q4["numbers"]:
        r["cube"] = r["cube"] and dict(r["cube"], liftable=True, half_width=3.2)
    todo = items(cat)
    gone = [dict(name=item_name("QB", 5.6, 0.7, "seed"), status="cut")]
    det = grounds(dict(CQ1=dict(status="done", met=False, tries=2, bar="the bar"), CQ2=None, CQ3=dict(status="done", met=True)), q4, q5, gone, todo)
    check("the grounds: each control and end not met is named with its numbers", "try 2" in det["CQ1"] and "missing" in det["CQ2"] and "CQ3" not in det and "half-box 5.6" in det["CQ4:QA"] and "reads 0 (3.2)" in det["CQ4:QA"]
          and "CQ4:QB" not in det and "reads none" in det["CQ4:QZ"] and "6.67 percent apart" in det["CQ5:QB"] and "CQ5:QA" not in det and "no finished end" in det["CQ5:QZ"] and "absent: cut" in det[("QB", 5.6, 0.7, "seed")])
    w = ladder_word("QB", cat["ladders"]["QB"], ends, {"CQ2": True, "CQ3": True, "CQ4:QB": True}, det)["withheld_because"]
    check("  a withheld word states them", "try 2" in w[0] and "CQ5" in w[1] and "6.67 percent" in w[1] and any("no finished end" in t for t in w) and any("absent: cut" in t for t in w), "; ".join(w))
    w = ladder_word("QX", spec2, four(5, 5.2, 5.24, 5.3), good)["withheld_because"]
    v = ladder_word("QX", spec2, four(5, 5.3, 5.1, 5.1), good)["withheld_because"]
    check("  and the pairing, or the two starts, that withheld it", len(w) == 1 and "seed with fromQB NEITHER" in w[0] and "seed with seed SATURATES" in w[0] and "6.00 percent apart" in v[0], w[0])
    check("  every reason names its rule", all("[" in t for b in bad for t in ladder_word("QX", spec1, [dict(end(10.0, 5.0), **b), end(14.0, 5.2)], {})["withheld_because"]))
    cat2 = json.loads(json.dumps(cat))
    cat2["controls"]["CQ5"]["other"] = [["toy_ring_c.npz", 0.4], ["toy_ring_d.npz", 0.4]]
    ends[0]["converged"] = False
    check("  other answer: not met when the failing input agrees, or an end is not CONVERGED", not any(read_cq5(mods, cat2, ends)["met"].values()) and not read_cq5(mods, cat, ends)["met"]["CQ5:QA"])

    # 6. the controls CQ1, CQ2, CQ3 on their toy inputs, met and not met
    np.savez(data / "toy_base.npz", m6=fa, x=toymod.x)
    r_toy = loop_read(LP, fa, toymod.x)[0]
    e = [dict(loop_read(LP, *load_field(data / f"toy_ring_{f}.npz"))[0], half_box=hb) for f, hb in (("a", 5.6), ("b", 8.4))]
    ch = changes(*e)["reader"]
    cat["controls"]["CQ1"]["radius"] = r_toy["radius"] or 0.0
    cat["controls"]["CQ3"]["expect"] = [round(100 * ch["radius"]), round(100 * ch["share"])]
    zmod = model(Q, 5.6, 0.7, 0.35, 0.0)
    rz = relax(mods, toy, "toyz", "j0", zmod, zmod.seed6().reshape(-1), dict(start="seed"), 50, (20, 50), Plan())
    shutil.copyfile(toy / "states" / rz["end_file"], data / rz["end_file"])
    write_json(data / "toy_paths.json", dict(toyz=dict(model=dict(N=17, half_box=5.6, delta=0.35, L1=0.0, stencil="averaged", fixed_chart=True, free_faces=False, band=None), paths=[rz])))
    write_json(toy / "toy_catalog.json", cat)
    bad3 = json.loads(json.dumps(cat))
    bad3["controls"]["CQ3"]["expect"] = [1, 2]
    bad3["controls"]["CQ2"]["radii"] = [0.3]
    check("CQ3 met on a toy ladder, not met on another expectation", control_cq3(mods, cat)["met"] and not control_cq3(mods, bad3)["met"], f"{cat['controls']['CQ3']['expect']}")
    check("CQ2 met on toy loops, not met on a loop the grid cannot carry", control_cq2(mods, cat)["met"] and not control_cq2(mods, bad3)["met"])

    # 7. --next and --one through the command line, on the toy run
    exe = [sys.executable, "-I", "-B", str(Path(__file__).resolve()), "--run-dir", str(toy)]

    def call(*a, **k):
        return subprocess.run([*exe, *a], capture_output=True, text=True, **k)

    def nxt():
        return json.loads(call("--next").stdout)

    names = lambda d: [r["name"] for r in d["ready"]]  # noqa: E731
    d = nxt()
    check("--next: only the controls at first", sorted(names(d)) == ["CQ1", "CQ2", "CQ3"] and not d["done"] and d["blocked"] is None)
    codes = [call("--one", n).returncode for n in ("CQ1", "CQ2", "CQ3")]
    ctl = [read_item(toy, n) for n in ("CQ1", "CQ2", "CQ3")]
    check("--one: the three toy controls met, each with its other answer", codes == [0, 0, 0] and all(c["met"] for c in ctl),
          f"CQ1 U {ctl[0]['numbers']['U_minus_stored']:.1e}, other {ctl[0]['other_input']['U_minus_stored']:.2f}, radius {ctl[0]['numbers']['radius']}, other {ctl[0]['other_input']['radius']}")
    d = nxt()
    want = [n for n, i in items(cat).items() if i["kind"] == "row" and i["start"] == "seed"]
    check("--next: then every row whose start exists, largest first", sorted(names(d)) == sorted(want) and [r["cost"] for r in d["ready"]] == sorted((r["cost"] for r in d["ready"]), reverse=True))
    first = item_name("QB", 4.2, 0.7, "seed")
    check("--one: a row that starts from a missing end is refused", call("--one", item_name("QZ", 4.2, 0.7, "fromQB")).returncode == 2)

    def planted(item, **kw):
        write_json(toy / "items" / f"{item}.json", dict(name=item, tries=1, identity="toy", **kw))

    keep_cq = (toy / "items" / "CQ2.json").read_text()
    planted("CQ2", status="done", met=False)
    d = nxt()
    check("--next: a control not met holds the rows and names its mark", names(d) == [] and d["blocked"] == "CHECKS_NOT_MET_CQ2" and not d["done"] and (toy / "CHECKS_NOT_MET_CQ2").exists())
    write_json(toy / "items" / "CQ2.json", dict(name="CQ2", tries=3, status="done", met=False, identity="toy"))
    d = nxt()
    check("  after the third try the rows run for their prints, the words withheld", len(names(d)) == len(want) and d["blocked"] is None)
    check("  a fourth try is refused", call("--one", "CQ2", "--try", "4").returncode == 2)
    planted("CQ2", status="done", met=False)
    check("  try 3 after one try is refused; try 2 runs, is counted, and clears the mark", call("--one", "CQ2", "--try", "3").returncode == 2 and call("--one", "CQ2", "--try", "2").returncode == 0
          and read_item(toy, "CQ2")["tries"] == 2 and read_item(toy, "CQ2")["met"] and len(read_item(toy, "CQ2")["history"]) == 1 and not (toy / "CHECKS_NOT_MET_CQ2").exists())
    write_text(toy / "items" / "CQ2.json", keep_cq)
    write_text(toy / "cuts.txt", first + "  # a cut\n")
    d = nxt()
    check("--next: a cut item is not listed", first not in names(d) and len(names(d)) == len(want) - 1 and d["blocked"] is None)
    child = item_name("QZ", 4.2, 0.7, "fromQB")
    st = {t.split()[0]: t for t in call("--status").stdout.splitlines() if t.strip()}
    absent = {u["name"]: u["status"] for u in all_ends(mods, toy, cat)[1]}
    check("  the row that starts from it is listed as cut, the others as missing", st[first].endswith(" cut") and st[child].endswith(" cut") and absent[child] == absent[first] == "cut"
          and absent[item_name("QZ", 5.6, 0.7, "fromQB")] == "missing" and st[item_name("QZ", 5.6, 0.7, "fromQB")].endswith("missing"))
    write_text(toy / "cuts.txt", first + "\nQB-hb42-h0700-seed\n")
    d = nxt()
    check("  a name that is no item is an error: named in `blocked`, nothing listed, not done", d["blocked"] == "CUTS_UNKNOWN_NAME QB-hb42-h0700-seed" and d["ready"] == [] and not d["done"]
          and "ERROR" in call("--status").stdout)
    (toy / "cuts.txt").unlink()
    sleeper = subprocess.Popen(["/bin/sleep", "60"])
    write_text(pid_file(toy, first), str(sleeper.pid))
    d = nxt()
    alive = sleeper.poll() is None
    sleeper.kill()
    sleeper.wait()
    check("  a pid file whose process is another program is not a running item", alive and first in names(d) and d["running"] == [])
    pid_file(toy, first).unlink()

    # 8. the exits: stop file, wall, power, fault; each continued to the same end
    ref = root / "ref" / "q"
    shutil.copytree(toy, ref)
    row = item_name("QA", 4.0, 0.8, "seed")
    one(ref, row, guard=Plan())
    whole = read_item(ref, row)
    for why in INTERRUPTED:
        here = root / f"exit_{why}" / "q"
        shutil.copytree(toy, here)
        code = one(here, row, guard=Plan(at=(3,), why=why))     # the first look is at the start, then every 25 iterations
        r = read_item(here, row)
        ok = code == 0 and r["status"] == why and (here / "work" / row / "j0_descent.npz").exists()
        check(f"--one: status {why} at a save boundary, state saved", ok and row in next_items(here, clear=True)["interrupted"] and row in names(next_items(here, clear=True)) and row not in names(next_items(here, clear=False)))
        if why == "stop":
            strange = root / "strange" / "q"
            shutil.copytree(here, strange)
            write_text(strange / "scripts_frozen" / "IDENTITY", "another\n")
            tree = lambda p: {str(f.relative_to(p)): sha256(f) for f in p.rglob("*") if f.is_file()}  # noqa: E731
            was = tree(strange)
            d = next_items(strange, clear=True)
            check("  a stored descent of another identity: exit 4, nothing changed, named by --next", one(strange, row, guard=Plan()) == 4 and tree(strange) == was and d["blocked"].startswith("OTHER_IDENTITY")
                  and row in d["blocked"] and d["ready"] == [] and not d["done"])
            (strange / "work" / row / "j0_descent.npz").unlink()
            check("    without a stored descent the same command starts afresh under its own identity", one(strange, row, guard=Plan()) == 0 and read_item(strange, row)["identity"] == "another"
                  and read_item(strange, row)["result"]["resumed_at"] == [])
        with np.load(here / "work" / row / "j0_descent.npz", allow_pickle=False) as z:
            check("  the stored descent carries the identity", json.loads(str(z["text"]))["meta"]["identity"] == "toy" and foreign_descents(here, row) == [])
        one(here, row, guard=Plan())
        r = read_item(here, row)
        check("  the same command continues it to the same end, bit for bit", r["status"] == whole["status"] and np.array_equal(load_field(here / r["state"])[0], load_field(ref / whole["state"])[0])
              and r["result"]["evaluations"] == whole["result"]["evaluations"] and r["result"]["resumed_at"] == [50])
    (toy.parent / "STOP").write_text("")
    code = call("--one", row).returncode
    check("the stop file is seen by the command itself", code == 0 and read_item(toy, row)["status"] == "stop" and row not in names(nxt()))
    (toy.parent / "STOP").unlink()
    write_text(toy.parent / "cap_epoch.txt", str(int(time.time()) - 5))
    check("the wall cap is seen by the command itself", call("--one", row).returncode == 0 and read_item(toy, row)["status"] == "wall")
    write_text(toy.parent / "cap_epoch.txt", str(int(time.time()) + 86400))
    big = json.loads(json.dumps(cat))
    big["ladders"]["QA"]["cap"], big["ladders"]["QA"]["run"], big["targets"] = 5000, [[7.2, 0.4]], [2000, 5000]
    slow = root / "slow" / "q"
    slow.mkdir(parents=True)
    write_json(slow / "toy_catalog.json", big)
    sname = item_name("QA", 7.2, 0.4, "seed")
    p = subprocess.Popen([*exe[:-1], str(slow), "--one", sname], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    log = slow / "work" / sname / "log.txt"
    for _ in range(600):
        if log.exists() and "starts" in log.read_text():
            break
        time.sleep(0.1)
    second = subprocess.run([*exe[:-1], str(slow), "--one", sname], capture_output=True).returncode
    was = next_items(slow, clear=True)
    has_guard = Path("~/Library/Application Support/UPSSentinel/ups_guard.py").expanduser().exists()
    p.send_signal(signal.SIGUSR1 if has_guard else signal.SIGTERM)
    p.communicate(timeout=120)
    r = read_item(slow, sname)
    check("a power warning sent to the running command: it saves and exits 0", p.returncode == 0 and r["status"] == ("ups" if has_guard else "stop") and (slow / "work" / sname / "j0_descent.npz").exists(), f"guard {r['power_guard']}")
    check("  while it ran, a second command on the item was refused and --next did not list it", second == 4 and sname in was["running"] and sname not in names(was) and not was["done"])
    here = root / "locked" / "q"
    shutil.copytree(toy, here)
    write_json(here / "items" / "CQ1.json", dict(read_item(here, "CQ1"), met=False))
    holder = subprocess.Popen([sys.executable, "-I", "-B", "-c", "import time; time.sleep(60)", SELF, "--one", "CQ1"])
    write_text(pid_file(here, "CQ1"), str(holder.pid))
    time.sleep(0.5)
    was = tree(here)
    code = one(here, "CQ1", try_k=2, guard=Plan())
    check("a further try on an item that another process holds: exit 4, nothing deleted", code == 4 and tree(here) == was and (here / "work" / "CQ1" / "main_result.json").exists())
    holder.kill()
    holder.wait()
    pid_file(here, "CQ1").unlink()
    lock = take(here, "CQ1")
    was = tree(here)
    f = subprocess.run([*exe[:-1], str(here), "--one", "CQ1", "--try", "2"], capture_output=True, text=True)
    check("  the same when only the lock is held, as between two commands started together", f.returncode == 4 and "held" in f.stdout and tree(here) == was)
    lock.close()
    code = one(here, "CQ1", try_k=2, guard=Plan(at=(1,)))
    check("  once it is free the further try deletes the earlier work", code == 0 and read_item(here, "CQ1")["tries"] == 2 and not (here / "work" / "CQ1" / "main_result.json").exists())
    bad = root / "fault" / "q"
    shutil.copytree(toy, bad)
    write_json(bad / "toy_catalog.json", dict(cat, data=str(bad / "nowhere")))
    (bad / "items" / "CQ1.json").unlink()
    f = subprocess.run([*exe[:-1], str(bad), "--one", "CQ1"], capture_output=True, text=True)
    r = read_item(bad, "CQ1")
    d = next_items(bad, clear=True)
    check("a fault: traceback in the item, exit 3, the mark, nothing more launched", f.returncode == 3 and r["status"] == "fault" and "FileNotFoundError" in r["traceback"] and (bad / "CODE_FAULT").exists()
          and d["blocked"] == "CODE_FAULT CQ1" and d["ready"] == [] and not d["done"])
    (bad / "CODE_FAULT").unlink()
    d = next_items(bad, clear=True)
    check("  without the mark file the faulted item still blocks", d["blocked"] == "CODE_FAULT CQ1" and d["ready"] == [] and not d["done"])

    # 9. the whole toy run through the commands, then the reads
    for _ in range(40):
        d = nxt()
        if d["done"] or not d["ready"]:
            break
        for n in names(d):
            assert call("--one", n).returncode == 0
    rows = {n: read_item(toy, n) for n in items(cat)}
    cont = rows[item_name("QZ", 5.6, 0.7, "seed")]
    check("the toy run ends: done, every item finished", d["done"] and all(r["status"] in FINISHED for r in rows.values()))
    check("  a continued row starts at the stored stop and its last stop is the cap", cont["result"]["resumed_at"] == [50] and [s["iteration"] for s in cont["result"]["stops"]] == [20, 50, 90] and cont["status"] == "cap")
    check("  a row from the end of QB carries that end's hash and the faces of its own seed", rows[item_name("QZ", 4.2, 0.7, "fromQB")]["source"]["sha256"] == rows[first]["state_sha256"])
    last = root / "last" / "q"
    shutil.copytree(toy, last)
    r = rows[row]
    write_json(last / "items" / f"{row}.json", dict(r, status="fault", traceback="planted"))
    d = next_items(last, clear=True)
    check("  a run whose last item is a fault, no mark file, is not done", d["blocked"] == f"CODE_FAULT {row}" and not d["done"] and next_items(toy, clear=True)["done"])
    ids = set()
    for r in rows.values():
        ids.add(r["identity"])
        for q in r.get("result", {}).get("stops", []):
            f = toy / "states" / q["file"]
            if f.exists():
                with np.load(f, allow_pickle=False) as z:
                    ids.add(str(z["identity"]))
    check("  every item and every field it stored carry the identity", ids == {"toy"} and not list((toy / "work").rglob("*_ckpt.npz")))
    q = call("--reads")
    s = json.loads((toy / "summary.json").read_text()) if (toy / "summary.json").exists() else {}
    check("--reads: every row read, words withheld on unresolved toy ends, the tables written", q.returncode == 0 and len(s["ends"]) == 11 and all(w["word"] is None for w in s["words"].values())
          and len(s["a3_charge_energy"]) == 7 and s["identity"] == "toy" and all(t in (toy / "summary.md").read_text() for t in ("## Terms", "no word, withheld by", "Identity")), q.stderr[-300:])
    st = toy / rows[row]["state"]
    st.write_bytes(st.read_bytes()[:-1] + b"x")
    check("  a changed end is refused", call("--reads").returncode != 0)
    check("--status lists every item", call("--status").stdout.count("\n") == len(items(cat)) + 1)

    # 10. the freeze
    q = call("--freeze")
    froz = [*exe[:3], str(toy / "scripts_frozen" / SELF), "--run-dir", str(toy), "--next"]
    check("the frozen copy runs, the other copy is refused", q.returncode == 0 and subprocess.run(froz, capture_output=True).returncode == 0 and call("--next").returncode != 0)
    mine = identity(toy / "scripts_frozen")[0]
    d = json.loads(subprocess.run(froz, capture_output=True, text=True).stdout)
    q = subprocess.run([*froz[:-1], "--reads"], capture_output=True, text=True)
    s = json.loads((toy / "summary.json").read_text())
    check("  under the new identity --next names the earlier items and --reads lists each as not read, with the reason", d["blocked"].startswith("OTHER_IDENTITY") and not d["done"] and q.returncode == 0
          and s["identity"] == mine and s["ends"] == [] and len(s["not_read"]) == len(items(cat)) and all("another identity (toy)" in u["status"] for u in s["not_read"])
          and all(w["word"] is None and "another identity" in " ".join(w["withheld_because"]) for w in s["words"].values()), q.stderr[-300:])
    check("  and a finished item of it is refused, exit 4", subprocess.run([*froz[:-1], "--one", row], capture_output=True).returncode == 4)
    with open(toy / "scripts_frozen" / IMPORTED[0], "a") as fh:
        fh.write("\n")
    check("  a changed frozen file is refused", subprocess.run(froz, capture_output=True).returncode != 0)
    empty = root / "none" / "q"
    empty.mkdir(parents=True)
    check("  a run folder without a freeze is refused", all(subprocess.run([*exe[:-1], str(empty), *a], capture_output=True).returncode != 0 for a in (["--next"], ["--reads"], ["--one", "CQ2"])) and not (empty / "items").exists())

    # 11. the plan's own list
    c = catalog()
    todo = items(c)
    check("the plan's list: 24 rows and 3 controls, every stored file present", len(todo) == 27 and all((data_dir(c) / t[2]).exists() for s in c["ladders"].values() for t in s["stored"]),
          f"total cost {sum(t['cost'] for t in todo.values()):.3e}")
    q, ok = c["controls"], True
    want = [(t[2], t[0], t[1]) for s in c["ladders"].values() for t in s["stored"]] + [(q["CQ1"]["stored"], q["CQ1"]["half_box"], q["CQ1"]["spacing"])]
    want += [(f, hb, 0.375) for hb, f in q["CQ3"]["ladder"]] + [(f, hb, 0.5) for hb, f in q["CQ3"]["other"]] + [(f, 6.0, h) for f, h in q["CQ5"]["other"]]
    for f, hb, h in want + [(str(data_dir(c).parent / q["CQ4"]["ring"]["line"]), 12.0, 0.3)]:
        with np.load(data_dir(c) / f, allow_pickle=False) as z:
            ok &= "m6" in z.files and len(z["x"]) == nodes_of(hb, h) and abs(z["x"][-1] - hb) < 1e-9
    check("  the axis of every stored file is the one the plan states (the axes alone are read)", ok, f"{len(want) + 1} files")
    boxes = {t["half_box"] for t in todo.values() if "half_box" in t} | {t[0] for s in c["ladders"].values() for t in s["stored"]} | {q[k]["half_box"] for k in ("CQ1", "CQ2")} | {q["CQ4"]["ring"]["half_box"]}
    mine = {t["half_box"] for t in items(cat).values() if "half_box" in t} | {cat["controls"][k]["half_box"] for k in ("CQ1", "CQ2")} | {cat["controls"]["CQ4"]["ring"]["half_box"], 7.2, 5.6, 6.8, 8.4}
    check("no toy field is on a half-box of the plan", not boxes & mine)
    keys = {json.dumps([s["delta"], s["L1"]]) for s in c["ladders"].values()}
    check("no toy row has a spacing or a pair (delta, L1) of the plan", not keys & {json.dumps([s["delta"], s["L1"]]) for s in cat["ladders"].values()}
          and not {t["spacing"] for t in todo.values() if "spacing" in t} & {t["spacing"] for t in items(cat).values() if "spacing" in t})
    shutil.rmtree(root, ignore_errors=True)
    print(f"SELFTEST: {sum(results)} of {len(results)} pass")
    return 0 if all(results) else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", type=Path, required=True)
    for a in ("--selftest", "--next", "--reads", "--status", "--freeze"):
        ap.add_argument(a, action="store_true")
    ap.add_argument("--one")
    ap.add_argument("--try", dest="try_k", type=int)
    ap.add_argument("--rate")
    ap.add_argument("--iters", type=int, default=20)
    a = ap.parse_args()
    run_dir = a.run_dir.resolve()
    if a.selftest:
        sys.exit(selftest(run_dir))
    if a.freeze:
        return freeze(run_dir)
    if a.status:
        return show_status(run_dir)
    if a.rate:
        return rate(run_dir, a.rate, a.iters)
    if a.next or a.one or a.reads:
        frozen_or_refuse(run_dir)
    if a.next:
        print(json.dumps(next_items(run_dir)))
    elif a.one:
        sys.exit(one(run_dir, a.one, a.try_k))
    elif a.reads:
        summarize(run_dir)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
