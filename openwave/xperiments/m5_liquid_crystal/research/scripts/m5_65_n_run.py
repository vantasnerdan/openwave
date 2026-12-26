"""M5.65, part N: a closed half-turn line of the long axis without a whole turn, at rest and driven
(m5_65_task_details.md, sections P1 and P6 to P9, with Amendment 1, A2: the row NA is not run; Amendment 2, B1
to B4; and Amendment 3, written after the pilot: a leg and a step for each family of rows).

The field is a real symmetric 3 x 3 matrix M(x) on a cubic grid of spacing h, six components per node in the order
(xx, xy, xz, yy, yz, zz), delta = 0.4, L1 = 0.03, kappa = v = 1, the outer shell of nodes held.

EQUATIONS, WITH THE FUNCTION THAT HOLDS EACH

P1  U = h^3 sum_n [ L1 sum_i |d_i M|^2 + kappa sum_{i<j} |[d_i M, d_j M]|^2 + v sum_k (tr M^k - c_k)^2 ],
    c_k = 1 + delta^k                                                       m5_47_evolve.stage (imported, unchanged)
    T = h^3 sum_n [ L1 |R|^2 + kappa sum_i |[R, d_i M]|^2 ],  R = d_t M,  E = T + U                  the same
    fourth-order Runge-Kutta on (M, p), p = dT/dR                           m5_47_evolve.RK4 (imported, unchanged)

P6  The seed, a ring of class K in the plane z = 0.07, radius R0, its axis through (0.11, 0.17):
      e1 = cos(W/4) x + sin(W/4) z,  e2 = - sin(W/4) x + cos(W/4) z,  e3 = y                          ring_field_m6
      W the solid angle of the ring's disc, 4 pi of jump across the disc, 0 far away                    solid_angle
          a = R0, s = rho, q = sqrt((s + a)^2 + z^2), k^2 = 4 a s / q^2, n = 4 a s / (a + s)^2, for z > 0
          W = 2 pi [s < a] - (2 z / q) [ K(k) + (a - s)/(a + s) Pi(n, k) ],  odd in z
      the lengths l1, l2, l3 at the distance d from the core circle: the mean over 72 azimuths, in the plane x = 0,
      of the eigenvalues of the stored relaxed straight K line of M5.63 (R-K40-030) at the distance d from its axis;
      cubic interpolation of the six components; past d = 12 the departure from (1, delta, 0) falls as 1/d^2   Profile
    The default start of the driven rows:
      d_t M = Wt [G_z, M],  Wt = w0 (1/2) (1 + tanh((x - x0) / 1)) exp(-(d/2)^2),  0 on the shell      driven_rate
    The turned seed of NR-30-L: M -> R_z(a) M R_z(a)^T, a = 0.1 (Wt / w0), 0 on the shell               turned_seed
    The pilots: a leg to t = 3 at the steps 0.02, 0.01, 0.005 (item_pilot). Amendment 3: each family takes the largest
      step at which max_t |E(t) - E(0)| < 2e-4 E(0) on its own leg, and does not run if there is none        row_step
          the rows at rest and CN2 the leg NR-30 (NR-30-D half of it); ND-8 the leg ND-8 (both in PILOT)
          ND-4, ND-4-B, ND-4-F the leg ND-4 in PILOT-ND4 (ND-4-D half of it)
          ND-2 the leg ND-2 in PILOT-ND2, or the step of the leg ND-4 where that leg has one and it is smaller

P7  The reads, every 0.25 of time, inside the row's process (a time between two steps is read on the cubic Hermite
    interpolant of M and its rate at the two steps):                                             Evolution, read_field
      lines         the sets of 8 or more pierced plaquettes of the long axis  m5_44_loops, m5_46_degree.line_read
      whole turns   |degree| of the long axis on the smallest box of grid nodes whose surface is at least 1.5 from
                    every plaquette center of the line and of every other line, the other lines outside, enlarged by
                    one spacing up to five times until it is liftable          box_number, m5_46_degree.Surface.read
      sense (B2)    the same read on the smallest box that holds both lines and whose surface is at least 1.5 from every
                    plaquette center of every line; it may hold other lines, and the read names them      box_of_two
                    where it holds the third line, SPLITS takes the read only when the box holds no set of fewer than 8
                    pierced plaquettes; their count is printed                                                stands
      resolution    r_c / (gamma h), gamma = (1 - (dR/dt)^2)^(-1/2) between two reads in a row; printed only
                                                                                                     resolution_print
      energies      T, U2, U4, UV and E at every step                                                       Evolution
    The words (a row gives one only while |E(t) - E(0)| <= 1e-3 E(0)):                    rest_words, driven_word
      t_g           the first read time from which no line is left up to the last read
      GONE          t_g <= 3 R0 on NR-30 and NR-45
      GONE LATE     no line at the last read of both, t_g > 3 R0 on at least one
      STAYS         at the last read of either a line of radius at least R0 / 2
      SPLITS INTO THREE WITH WHOLE TURNS 1, 0, 1    at an unbroken run of reads spanning at least one unit of time:
                    (B3: every read of the run), exactly three lines, the whole numbers 1, 0, 1, and 0 on the box
                    around the two that read 1
      NO SPLIT      at no read more than one line

P8  CN1 the stepper's record (item_cn1); CN2 the seed's quiet (item_cn2); CN3 the event (item_cn3; B1: its other
    input reads 1); CN3b a third line inside the box (B2, item_cn3b); CN4 the seed (item_cn4);
    CN5 the step, CN6 the box, CN7 the spacing and the plane (compare_rows, computed in --reads; a row without a
    word gives a comparison not met, B4). A control that names another input is met only when that input returned the
    other answer (B4).

COMMANDS (every mode takes --run-dir DIR; DIR's parent holds cap_epoch.txt and, to stop, a file STOP)
    python -I -B m5_65_n_run.py --run-dir DIR --selftest          tests on toys and planted records
    python -I -B m5_65_n_run.py --run-dir DIR --freeze            copy this script and its imports to DIR/scripts_frozen
    python -I -B m5_65_n_run.py --run-dir DIR --next              one JSON object: what can be launched now
    python -I -B m5_65_n_run.py --run-dir DIR --one NAME [--try k]   one item, resumed from its saved state
    python -I -B m5_65_n_run.py --run-dir DIR --rate NAME --iters n  a fixed-work timing
    python -I -B m5_65_n_run.py --run-dir DIR --reads             the checks, the words and the tables
    python -I -B m5_65_n_run.py --run-dir DIR --status            a table of the items
--one, --next and --reads run only from DIR/scripts_frozen with its files unchanged; every item, state and summary carries
the identity of those files, and a state or an item of another identity is neither continued nor read; the finished items
of an earlier identity are accepted when DIR/IDENTITIES_ACCEPTED, written by hand, lists it (one sha256 per line, then the
reason). One go is capped at 48 hours of wall
time on one workstation; an item that meets the cap saves its state and is not read.
"""

import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import shutil  # noqa: E402
import tempfile  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

DELTA, L1, KAPPA, V = 0.4, 0.03, 1.0, 1.0
CENTER = (0.11, 0.17, 0.07)
READ_EVERY = 0.25
FIELD_EVERY = 3.0
MARGIN = 1.5
GROW = 5
WORD_ENERGY = 1e-3
PILOT_STEPS = (0.02, 0.01, 0.005)
PILOT_BAR = 2e-4
MAX_TRIES = 3
E1_RECORD = dict(drift_over_T0=8.017957336963592e-08, ratio=30.125268282834053)   # data/m5_47_controls_stepper.json, K4
SPLITS, NO_SPLIT = "SPLITS INTO THREE WITH WHOLE TURNS 1, 0, 1", "NO SPLIT"
GONE, GONE_LATE, STAYS = "GONE", "GONE LATE", "STAYS"
FINISHED = "done"
HALTED = ("wall", "stop", "ups")


# ----------------------------------------------------------------------------- the items of the plan (P6, P8)

def plan_items():
    """Every item of the plan. The row NA is struck (A2); CN5 to CN7 compare rows and are computed in --reads."""
    def row(family, R0, H, h, t_end, **kw):
        return dict(dict(kind="row", family=family, R0=R0, H=H, h=h, t_end=t_end, delta=DELTA, omega0=0.0, tilt=0.0, half_step=False,
                         profile="stored"), **kw)

    I = {}
    I["CN1"] = dict(kind="control", what="stepper", H=8.0, h=0.5, e1_steps=[0.015, 0.03], e1_length=10.0,
                    vacuum=dict(kind="vacuum", hb=8.0, N=33, v=1.0, amp=1e-5, dt=0.01, seed=4721), vacuum_length=72.0)
    I["CN2"] = dict(kind="control", what="quiet", H=12.0, h=0.3, t_end=10.0, delta=DELTA, blend=0.6, bar=0.02, profile="stored",
                    leg="NR-30")
    I["CN3"] = dict(kind="control", what="event", H=15.0, h=0.3, delta=DELTA, R_pair=3.0, z_pair=5.0, R_neutral=2.0,
                    c_neutral=[9.11, 0.17, 0.07], points=[[0.1, 0.07, 3.2], [0.1, 0.07, -3.2]], profile="stored")
    I["CN3b"] = dict(kind="control", what="held", H=15.0, h=0.3, delta=DELTA, R_pair=3.0, z_pair=5.0, R_neutral=2.0,
                     c_neutral=[CENTER[0] + 4.5, CENTER[1], CENTER[2]], R_open=3.0, c_beside=[9.11, 0.17, 0.07], profile="stored")
    I["CN4"] = dict(kind="control", what="seed", H=15.0, h=0.3, delta=DELTA, R0=4.5, inside=3.0, profile="stored")
    I["PILOT"] = dict(kind="pilot", H=15.0, h=0.3, legs=["NR-30", "ND-8"], t_end=3.0, steps=list(PILOT_STEPS), bar=PILOT_BAR)
    for w in (2, 4):
        I[f"PILOT-ND{w}"] = dict(I["PILOT"], legs=[f"ND-{w}"])
    I["NR-30"] = row("rest", 3.0, 12.0, 0.3, 12.0)     # its leg (Amendment 3): NR-30, set for every row below
    I["NR-30-D"] = row("rest", 3.0, 12.0, 0.3, 12.0, half_step=True)
    I["NR-30-B"] = row("rest", 3.0, 15.0, 0.3, 12.0)
    I["NR-30-F"] = row("rest", 3.0, 12.0, 0.25, 12.0)
    I["NR-30-L"] = row("rest", 3.0, 12.0, 0.3, 12.0, tilt=0.1)
    I["NR-45"] = row("rest", 4.5, 15.0, 0.3, 15.0)
    for w in (2, 4, 8):
        I[f"ND-{w}"] = row("driven", 4.5, 15.0, 0.3, 15.0, omega0=float(w))
    I["ND-4-D"] = row("driven", 4.5, 15.0, 0.3, 15.0, omega0=4.0, half_step=True)
    I["ND-4-B"] = row("driven", 4.5, 18.0, 0.3, 15.0, omega0=4.0)
    I["ND-4-F"] = row("driven", 4.5, 15.0, 0.25, 15.0, omega0=4.0)
    for n, s in I.items():
        if s["kind"] == "row":
            s["leg"] = "NR-30" if s["family"] == "rest" else n[:4]
    I["ND-2"]["not_above"] = "ND-4"   # the smaller of its own step and that of ND-4, where ND-4 has one
    return I


GUARDS = dict(rest=("CN1", "CN2", "CN4"), driven=("CN1", "CN2", "CN3", "CN3b", "CN4"))
SPLITS_ONLY = ("CN3b",)   # B2: guards the word SPLITS, not NO SPLIT
REPEATS = {"NR-30": dict(CN5=["NR-30-D"], CN6=["NR-30-B"], CN7=["NR-30-F", "NR-30-L"]),
           "ND-4": dict(CN5=["ND-4-D"], CN6=["ND-4-B"], CN7=["ND-4-F"])}


def nodes_of(H, h):
    return int(round(2 * H / h)) + 1


def item_cost(name, items, step=None):
    """Node-evaluations of an item (four per step and node), at the step `step` of its family, or at the smallest."""
    s = items[name]
    small = min(items["PILOT"]["steps"]) if "PILOT" in items else min(PILOT_STEPS)
    dt = step or small
    if s["kind"] == "row":
        dt = dt / 2 if s["half_step"] else dt
        return 4 * nodes_of(s["H"], s["h"]) ** 3 * int(round(s["t_end"] / dt))
    if s["kind"] == "pilot":
        return sum(4 * nodes_of(items[r]["H"], items[r]["h"]) ** 3 * int(round(s["t_end"] / d)) for r in s["legs"] for d in s["steps"])
    N3 = nodes_of(s["H"], s["h"]) ** 3
    if s["what"] == "stepper":
        return 4 * N3 * (2 * sum(int(round(s["e1_length"] / d)) for d in s["e1_steps"])) + \
            4 * s["vacuum"]["N"] ** 3 * int(round(s["vacuum_length"] / s["vacuum"]["dt"]))
    if s["what"] == "quiet":
        return 2 * 4 * N3 * int(round(s["t_end"] / dt))
    return 2 * N3  # two fields read once each


# ----------------------------------------------------------------------------- the run folder

def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if hasattr(o, "tolist"):
        return jsonable(o.tolist())
    if isinstance(o, float) and o != o:
        return None
    if isinstance(o, float) and o in (float("inf"), float("-inf")):
        return "inf" if o > 0 else "-inf"
    return o


def write_json(path, d):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    tmp.write_text(json.dumps(jsonable(d), indent=1) + "\n")
    os.replace(tmp, path)


def sha256(path):
    s = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            s.update(b)
    return s.hexdigest()


def identity(folder):
    """sha256 over the sorted per-file lines '<sha256>  <name>' of the .py files of a folder."""
    lines = sorted(f"{sha256(p)}  {p.name}\n" for p in Path(folder).glob("*.py"))
    return hashlib.sha256("".join(lines).encode()).hexdigest(), lines


class Run:
    """The run folder: the table of items, the item files, the marks, and the three reasons to stop."""

    def __init__(self, run_dir, power=None):
        self.dir = Path(run_dir).resolve()
        self.top = self.dir.parent
        toy = self.dir / "toy_items.json"
        self.toy = toy.exists()
        if self.toy:
            if (self.dir / "scripts_frozen").exists():
                raise SystemExit("a folder of toys cannot hold a frozen run")
            t = json.loads(toy.read_text())
            self.items = plan_items() if t.get("plan_table") else t["items"]
            self.ident = t.get("identity") or identity(HERE)[0]
        else:
            self.items = plan_items()
            idf = self.dir / "scripts_frozen" / "IDENTITY"
            self.ident = idf.read_text().split()[0] if idf.exists() else None
        self.power = power
        self.power_note = None

    # the frozen folder
    def require_frozen(self):
        if self.toy:
            return
        fz = self.dir / "scripts_frozen"
        if not (fz / "IDENTITY").exists():
            raise SystemExit(f"refused: {fz.name}/IDENTITY is missing, the scripts are not frozen")
        if HERE != fz.resolve():
            raise SystemExit("refused: this script does not run from the frozen folder")
        want = (fz / "IDENTITY").read_text().split()[0]
        if identity(fz)[0] != want:
            raise SystemExit("refused: a frozen file has changed")

    # the item files
    def item_file(self, name):
        return self.dir / "items" / f"{name}.json"

    def raw_item(self, name):
        f = self.item_file(name)
        return json.loads(f.read_text()) if f.exists() else None

    def item(self, name):
        """The item of the current try; the file of an earlier try, left by a stopped cleanup, does not count."""
        d = self.raw_item(name)
        return d if d and d.get("tries", 1) >= self.try_count(name)["tries"] else None

    def finished(self, name):
        d = self.item(name)
        return d if d and d.get("status") == FINISHED and d.get("identity") in self.accepted() else None

    def accepted(self):
        """This identity, and the earlier ones that IDENTITIES_ACCEPTED lists (written by hand, never by this script)."""
        f = self.dir / "IDENTITIES_ACCEPTED"
        first = [ln.split()[0].lower() for ln in f.read_text().splitlines() if ln.strip()] if f.exists() else []
        return {self.ident} | {w for w in first if len(w) == 64 and set(w) <= set("0123456789abcdef")}

    # the count of tries, in a file of its own, written before anything of the earlier try is moved
    def try_file(self, name):
        return self.dir / "tries" / f"{name}.json"

    def try_count(self, name):
        f = self.try_file(name)
        return json.loads(f.read_text()) if f.exists() else dict(tries=1, history=[])

    def cuts(self):
        f = self.dir / "cuts.txt"
        return {ln.split("#")[0].strip() for ln in f.read_text().splitlines() if ln.split("#")[0].strip()} if f.exists() else set()

    def mark(self, name, text=""):
        (self.dir / name).write_text(text + "\n")

    def unmark(self, name):
        if (self.dir / name).exists():
            (self.dir / name).unlink()

    def marks(self):
        return sorted(p.name for p in self.dir.iterdir() if p.is_file() and p.name.startswith(("CHECKS_NOT_MET_", "NO_ROWS_", "CODE_FAULT"))
                      and not p.name.startswith("NO_ROWS_PILOT"))   # the mark of P6, superseded by Amendment 3

    # the lock of a running item
    def lock_file(self, name):
        return self.dir / "running" / f"{name}.pid"

    def running(self, name):
        """The process number that holds the item's lock, if it is alive and runs this script."""
        import subprocess

        f = self.lock_file(name)
        try:
            pid = int(f.read_text())
        except (FileNotFoundError, ValueError):
            return None
        c = subprocess.run(["/bin/ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True).stdout
        return pid if Path(__file__).name in c else None

    def lock(self, name):
        """Takes the item's lock; False when a live process holds it."""
        f = self.lock_file(name)
        f.parent.mkdir(parents=True, exist_ok=True)
        for _ in range(2):
            try:
                with open(f, "x") as h:
                    h.write(str(os.getpid()))
                return True
            except FileExistsError:
                if self.running(name):
                    return False
                f.unlink(missing_ok=True)
        return False

    # the reasons to stop
    def cap(self):
        return float((self.top / "cap_epoch.txt").read_text().split()[0])

    def register_power(self):
        if self.power is not None:
            return
        try:
            sys.path.insert(0, os.path.expanduser("~/Library/Application Support/UPSSentinel"))
            import ups_guard
            ups_guard.register()
            self.power = ups_guard
        except Exception as e:  # noqa: BLE001
            self.power_note = f"no power guard: {type(e).__name__}: {e}"
        finally:
            sys.path.pop(0)

    def why_stop(self):
        if (self.top / "STOP").exists():
            return "stop"
        if time.time() >= self.cap():
            return "wall"
        if self.power is not None:
            try:
                if self.power.wrap_up():
                    return "ups"
            except Exception as e:  # noqa: BLE001
                self.power_note = f"power guard failed: {type(e).__name__}: {e}"
        return None


class Halt(Exception):
    """An item stopped with its state saved (wall, stop or ups)."""

    def __init__(self, why):
        super().__init__(why)
        self.why = why


def research_dir():
    for p in HERE.parents:
        if (p / "data" / "m5_47_controls_stepper.json").exists():
            return p
    raise FileNotFoundError("the research folder was not found above this script")


# ----------------------------------------------------------------------------- the instruments of record

np = Q = E = WV = R47 = L = D = SD = None


def heavy(cache_dir):
    """Loads NumPy and the scripts of record; compiled code goes under the run folder, never beside a script."""
    global np, Q, E, WV, R47, L, D, SD
    if np is not None:
        return
    cache = Path(cache_dir)
    for var, sub in (("NUMBA_CACHE_DIR", "numba"), ("MPLCONFIGDIR", "mpl"), ("TMPDIR", "tmp")):
        (cache / sub).mkdir(parents=True, exist_ok=True)
        os.environ[var] = str(cache / sub)
    tempfile.tempdir = None
    import numpy as _np
    import m5_42_eq42 as _Q
    import m5_44_loops as _L
    import m5_46_degree as _D
    import m5_47_evolve as _E
    import m5_47_reads as _R47
    import m5_47_waves as _WV
    import m5_62_e_seeds as _SD
    np, Q, E, WV, R47, L, D, SD = _np, _Q, _E, _WV, _R47, _L, _D, _SD


# ----------------------------------------------------------------------------- P6: the seed

def solid_angle(rho, z, a):
    """The solid angle of the disc of radius a (axis z, center at the origin) seen from (rho, z), odd in z."""
    from scipy.special import ellipk, elliprf, elliprj

    rho, z = np.asarray(rho, float), np.asarray(z, float)
    az = np.abs(z)
    q2 = (rho + a) ** 2 + z * z
    m = 4 * a * rho / q2                                     # k^2
    n = 4 * a * rho / (a + rho) ** 2
    mc = ((rho - a) ** 2 + z * z) / q2                       # 1 - k^2, without cancellation
    nc = ((rho - a) / (rho + a)) ** 2                        # 1 - n
    on = nc == 0.0
    Pi = elliprf(0.0, mc, 1.0) + n / 3 * elliprj(0.0, mc, 1.0, np.where(on, 1.0, nc))
    K = np.where(m < 0.5, ellipk(m), elliprf(0.0, mc, 1.0))
    W = np.where(rho < a, 2 * np.pi, np.where(on, np.pi, 0.0)) - 2 * az / np.sqrt(q2) * (K + np.where(on, 0.0, (a - rho) / (a + rho) * Pi))
    return np.where(z < 0, -W, W)


class Profile:
    """The three lengths against the distance d from the core of a relaxed straight K line."""

    def __init__(self, r, lam, delta, r_c, source):
        self.r, self.lam, self.delta, self.r_c, self.source = r, lam, delta, r_c, source
        self.vac = np.array([1.0, delta, 0.0])

    def __call__(self, d):
        d = np.asarray(d, float)
        rm = self.r[-1]
        out = np.stack([np.interp(d, self.r, self.lam[:, k]) for k in range(3)], -1)
        tail = (rm / np.maximum(d, rm)) ** 2
        return np.where((d > rm)[..., None], self.vac + (self.lam[-1] - self.vac) * tail[..., None], out)


def line_lengths(p6, x, r, order):
    """The mean over 72 azimuths of the lengths (l1 >= l2 of the turned pair, l3 of the axis z) of a cross-section
    p6 (ny, nz, 6) of a K line along x, by spline interpolation of the six components of the given order."""
    from scipy.ndimage import map_coordinates

    h = x[1] - x[0]
    ph = 2 * np.pi * np.arange(72) / 72
    c = [(np.outer(r, np.cos(ph)) - x[0]) / h, (np.outer(r, np.sin(ph)) - x[0]) / h]
    v = np.stack([map_coordinates(p6[..., k], c, order=order, mode="nearest") for k in range(6)], -1)
    b = np.sqrt((v[..., 0] - v[..., 3]) ** 2 / 4 + v[..., 1] ** 2)
    a = (v[..., 0] + v[..., 3]) / 2
    return np.stack([a + b, a - b, v[..., 5]], -1).mean(1)


def core_radius(r, lam, delta):
    """The radius at which the least gap first reaches g* = min(delta, 1 - delta) / 2 (linear between radii)."""
    gs = 0.5 * min(delta, 1 - delta)
    s = np.sort(lam, axis=-1)
    g = np.diff(s, axis=-1).min(-1)
    k = int(np.argmax(g >= gs))
    if g[k] < gs:
        return None
    return float(r[k]) if k == 0 else float(r[k - 1] + (gs - g[k - 1]) / (g[k] - g[k - 1]) * (r[k] - r[k - 1]))


def stored_profile():
    """The profile of the stored relaxed K line of M5.63 at spacing 0.3 (row R-K40-030), in the plane x = 0."""
    f = research_dir() / "checkpoints" / "m5_63" / "s40" / "rows" / "R-K40-030" / "end.npz"
    z = np.load(f, allow_pickle=False)
    m6, x = z["m6"], z["x"]
    if m6.shape != (81, 81, 81, 6) or abs(x[-1] - 12.0) > 1e-12 or abs(x[40]) > 1e-12:
        raise ValueError("the stored K line is not the row of record")
    p6 = m6[40]
    if max(np.abs(p6[..., 2]).max(), np.abs(p6[..., 4]).max()) > 1e-9:
        raise ValueError("the third axis of the stored K line leans")
    r = np.linspace(0.0, 12.0, 1201)
    rl = np.arange(0.0, 6.0 + 1e-9, 0.02)
    r_c = core_radius(rl, line_lengths(p6, x, rl, 1), DELTA)  # the reader of M5.63: linear interpolation
    return Profile(r, line_lengths(p6, x, r, 3), DELTA, r_c, dict(file="checkpoints/m5_63/s40/rows/R-K40-030/end.npz", sha256=sha256(f)))


def toy_profile(delta):
    """A made-up profile for the tests: not the lengths of any relaxed line."""
    r = np.linspace(0.0, 9.0, 901)
    w = np.tanh(r / 0.9)
    m, dl = 0.5 * (1 + delta) + 0.03 * np.exp(-r ** 2), 1 - delta
    lam = np.stack([m + w * dl / 2, m - w * dl / 2, -0.05 * np.exp(-(r / 1.1) ** 2)], -1)
    return Profile(r, lam, delta, core_radius(r, lam, delta), dict(file=None, toy=True))


def profile_of(spec):
    return stored_profile() if spec["profile"] == "stored" else toy_profile(spec["delta"])


def m6_plane_frame(alpha, lam):
    """M with e1 = cos a x + sin a z, e2 = - sin a x + cos a z, e3 = y and the lengths lam (..., 3)."""
    c, s = np.cos(alpha), np.sin(alpha)
    z = np.zeros_like(c)
    return np.stack([lam[..., 0] * c * c + lam[..., 1] * s * s, z, (lam[..., 0] - lam[..., 1]) * c * s, lam[..., 2], z,
                     lam[..., 0] * s * s + lam[..., 1] * c * c], -1)


def ring_distance(X, Y, Z, R0, center=CENTER):
    """(rho about the ring's axis, height over its plane, distance to the core circle)."""
    rho = np.hypot(X - center[0], Y - center[1])
    z = Z - center[2]
    return rho, z, np.hypot(rho - R0, z)


def ring_field_m6(x, R0, prof, center=CENTER):
    """The seed of P6 on the cube of axis x, slab by slab."""
    N = len(x)
    out = np.zeros((N, N, N, 6))
    for i0 in range(0, N, 8):
        X, Y, Z = np.meshgrid(x[i0:i0 + 8], x, x, indexing="ij")
        rho, z, d = ring_distance(X, Y, Z, R0, center)
        out[i0:i0 + 8] = m6_plane_frame(solid_angle(rho, z, R0) / 4, prof(d))
    return out


def drive_profile(x, R0, interior, center=CENTER):
    """(1/2)(1 + tanh((x - x0) / 1)) exp(-(d/2)^2), zero on the shell."""
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    d = ring_distance(X, Y, Z, R0, center)[2]
    return 0.5 * (1 + np.tanh((X - center[0]) / 1.0)) * np.exp(-(d / 2) ** 2) * interior


def driven_rate(m6, Wt):
    """Wt [G_z, M] over the six components, G_z the generator of the turn about z."""
    G = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    M = Q.from6(m6)
    return Q.to6(G @ M - M @ G) * Wt[..., None]


def turned_seed(m6, angle):
    """R_z(angle) M R_z(angle)^T."""
    R = SD.rot(2, angle)
    return Q.to6(np.einsum("...ik,...kl,...jl->...ij", R, Q.from6(m6), R))


def straight_line_m6(x, delta, prof=None, blend=None):
    """A straight K line along x through the origin: the lengths of a profile, or the analytic blend of M5.62."""
    Y, Z = np.meshgrid(x, x, indexing="ij")
    if prof is None:
        p6 = SD.to6(SD.line_M(Y, Z, 0.0 * Y, delta, "K", blend))
    else:
        p6 = SD.to6(SD.compose(SD.rot(2, 0.5 * np.arctan2(Z, Y)), prof(np.hypot(Y, Z))))
    return np.ascontiguousarray(np.broadcast_to(p6[None], (len(x),) + p6.shape)).copy()


def row_start(spec):
    """(field of the stepper, M, p, facts of the start)."""
    F = E.Field(nodes_of(spec["H"], spec["h"]), spec["H"], delta=spec["delta"], L1=L1, kappa=KAPPA, v=V)
    if abs(F.h - spec["h"]) > 1e-12:
        raise ValueError("the spacing does not fit the box")
    prof = profile_of(spec)
    m = ring_field_m6(F.x, spec["R0"], prof)
    if spec["tilt"]:
        m = turned_seed(m, spec["tilt"] * drive_profile(F.x, spec["R0"], F.interior))
    m = np.ascontiguousarray(m)
    p = np.zeros(F.shape6)
    if spec["omega0"]:
        F.momentum(m, driven_rate(m, spec["omega0"] * drive_profile(F.x, spec["R0"], F.interior)), p)
        p[~F.interior] = 0.0
    return F, m, p, dict(r_c=prof.r_c, profile=prof.source)


# ----------------------------------------------------------------------------- P7: the reads of a field

def surface_distance(q, lo, hi):
    """The distance of points to the surface of the box [lo, hi], and whether each is inside."""
    out = np.linalg.norm(np.maximum(np.maximum(lo - q, q - hi), 0.0), axis=1)
    inside = (q > lo).all(1) & (q < hi).all(1)
    return np.where(inside, np.minimum(q - lo, hi - q).min(1), out), inside


def smallest_box(pts, x):
    """Index bounds of the smallest box of grid nodes whose surface is at least 1.5 from every point, all inside."""
    h = x[1] - x[0]
    return (np.floor((pts.min(0) - MARGIN - x[0]) / h + 1e-9).astype(int), np.ceil((pts.max(0) + MARGIN - x[0]) / h - 1e-9).astype(int))


def liftable_number(n, gap, x, lo, hi, allowed):
    """The whole number on the box, enlarged by one spacing up to five times until it is liftable, while the box fits
    the grid and allowed(lo, hi) holds; number None with the reason when there is none."""
    N = len(x)
    out = dict(number=None, reason=None, enlarged=None, lo=None, hi=None, min_gap=None)
    for g in range(GROW + 1):
        a, b = lo - g, hi + g
        if (a < 0).any() or (b > N - 1).any():
            out["reason"] = out["reason"] or "the box leaves the grid"
            break
        if not allowed(x[a], x[b]):
            out["reason"] = out["reason"] or "another line is inside the box or under 1.5 from it"
            break
        r = D.Surface(N, a, b).read(n, gap)
        out.update(enlarged=g, lo=x[a].tolist(), hi=x[b].tolist(), min_gap=r["min_gap"], reason=r["reason"])
        if r["liftable"]:
            out.update(number=r["abs_q"], reason=None)
            break
    return out


def box_number(n, gap, x, own, others):
    """The whole number of the long axis on the box surface of P7 around the plaquettes `own` (centers), with every
    point of `others` outside the box and at least 1.5 from it."""
    def allowed(a, b):
        if not len(others):
            return True
        d, inside = surface_distance(others, a, b)
        return not inside.any() and d.min() >= MARGIN - 1e-9

    return liftable_number(n, gap, x, *smallest_box(own, x), allowed)


def box_of_two(n, gap, x, pts, i, j, small=()):
    """B2: the smallest box that holds the lines i and j and whose surface is at least 1.5 from every plaquette center
    of every line. A line under 1.5 from the surface of the smallest box around the lines held so far has to be held by
    any larger box that keeps the distance, so adding it until none is left gives the smallest. holds: the lines held
    beside the two; small_sets: how many of the sets of fewer than 8 plaquettes (small) have a plaquette in the box."""
    def close(q, a, b):
        return surface_distance(q, a, b)[0].min() < MARGIN - 1e-9

    held = {i, j}
    while True:
        lo, hi = smallest_box(np.concatenate([pts[k] for k in sorted(held)]), x)
        if (lo < 0).any() or (hi > len(x) - 1).any():
            break
        new = {k for k, q in enumerate(pts) if k not in held and close(q, x[lo], x[hi])}
        if not new:
            break
        held |= new
    out = liftable_number(n, gap, x, lo, hi, lambda a, b: not any(close(q, a, b) for q in pts))
    out["holds"] = out["small_sets"] = None
    if out["lo"] is not None:
        a, b = np.array(out["lo"]), np.array(out["hi"])
        out["holds"] = [k for k, q in enumerate(pts) if k not in (i, j) and surface_distance(q, a, b)[1].all()]
        out["small_sets"] = sum(bool(surface_distance(q, a, b)[1].any()) for q in small)
    return out


def stands(w):
    """B2: whether the number on the box around two lines may be used by the rule of SPLITS."""
    return w["number"] is not None and (not w["holds"] or w["small_sets"] == 0)


def read_field(m6, x):
    """The lines of a field with their whole numbers, and the boxes around pairs (P7, B2)."""
    line, P, lab = D.line_read(m6, x)
    idx = sorted((np.flatnonzero(lab == i) for i in range(lab.max() + 1 if len(lab) else 0)), key=lambda s: -len(s))
    pts = [P[s] for s in idx if len(s) >= D.FRAGMENT]
    small = [P[s] for s in idx if len(s) < D.FRAGMENT]
    if len(pts) != len(line["sets"]):
        raise AssertionError("the sets of the reader and their plaquettes do not match")
    out = dict(fragments=line["fragments"], lines=[], pairs=[], all_lines=None)
    if not pts:
        return out
    n, gap = D.director(m6)
    none = np.zeros((0, 3))
    for k, s in enumerate(line["sets"]):
        o = [q for j, q in enumerate(pts) if j != k]
        out["lines"].append(dict({q: s[q] for q in ("count", "center", "normal", "radius", "spread", "off_plane", "touches", "gap_mean")},
                                 whole=box_number(n, gap, x, pts[k], np.concatenate(o) if o else none)))
    if 2 <= len(pts) <= 6:
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                out["pairs"].append(dict(of=[i, j], whole=box_of_two(n, gap, x, pts, i, j, small)))
        out["all_lines"] = box_number(n, gap, x, np.concatenate(pts), none)
    return out


def resolution_print(reads, r_c, h):
    """r_c / (gamma h) for every line matched between two reads in a row (nearest center and radius); no gate."""
    rows = []
    for a, b in zip(reads[:-1], reads[1:]):
        cand = sorted((sum((p - q) ** 2 for p, q in zip(u["center"], w["center"])) ** 0.5 + abs(u["radius"] - w["radius"]), i, j)
                      for i, u in enumerate(a["lines"]) for j, w in enumerate(b["lines"]))
        ui, uj = set(), set()
        for _, i, j in cand:
            if i in ui or j in uj:
                continue
            ui.add(i)
            uj.add(j)
            v = (b["lines"][j]["radius"] - a["lines"][i]["radius"]) / (b["t"] - a["t"])
            ok = abs(v) < 1 and r_c is not None
            rows.append(dict(t=b["t"], line=j, rate=v, spacings=(r_c * (1 - v * v) ** 0.5 / h) if ok else None))
    return rows


# ----------------------------------------------------------------------------- the evolution, with its saves

class Evolution:
    """One evolution of (M, p) by the stepper of M5.47, its reads, its series and its saved state.

    The state file holds (M, p, step, series, reads, samples) after a whole step, so a resumed run repeats the
    arithmetic of an uninterrupted one."""

    def __init__(self, run, folder, key, F, m, p, dt, t_end, read=None, read_every=READ_EVERY, field_every=None, sample=None,
                 check_every=None, save_every=None):
        self.run, self.folder, self.key, self.F, self.dt = run, Path(folder), key, F, dt
        self.n = int(round(t_end / dt))
        if abs(self.n * dt - t_end) > 1e-9:
            raise ValueError("the length is not a whole number of steps")
        self.m, self.p, self.j = m, p, 0
        self.read, self.sample, self.field_every = read, sample, field_every
        self.series, self.reads, self.samples, self.resumes = [], [], [], []
        self.end = "COMPLETE"
        self.due = {}
        if read is not None:
            for k in range(int(round(t_end / read_every)) + 1):
                t = k * read_every
                s = t / dt
                j = int(np.floor(s + 1e-9))
                self.due.setdefault(j, []).append((t, max(s - j, 0.0) if s - j > 1e-9 else 0.0))
        N3 = F.N ** 3
        self.check_every = check_every or max(1, int(6e7 // (4 * N3)))
        self.save_every = save_every or 20 * self.check_every
        self.folder.mkdir(parents=True, exist_ok=True)
        self.state = self.folder / f"{key}.state.npz"

    def save(self):
        tmp = self.folder / f"{self.key}.state.tmp.npz"
        note = json.dumps(jsonable(dict(reads=self.reads, resumes=self.resumes, dt=self.dt, n=self.n)))
        extra = dict(samples=np.array(self.samples)) if self.sample else {}
        np.savez(tmp, m=self.m, p=self.p, j=self.j, series=np.array(self.series).reshape(-1, 7), note=np.array(note),
                 identity=np.array(str(self.run.ident)), **extra)
        os.replace(tmp, self.state)

    def load(self):
        if not self.state.exists():
            return
        z = np.load(self.state, allow_pickle=False)
        if str(z["identity"]) != str(self.run.ident):
            raise ValueError("the saved state was written by other scripts")
        note = json.loads(str(z["note"]))
        if note["dt"] != self.dt or note["n"] != self.n or z["m"].shape != self.F.shape6:
            raise ValueError("the saved state belongs to another run")
        self.m, self.p, self.j = z["m"].copy(), z["p"].copy(), int(z["j"])
        self.series, self.reads = [tuple(r) for r in z["series"].tolist()], note["reads"]
        self.resumes = note["resumes"] + [self.j]
        if self.sample:
            self.samples = list(z["samples"])

    def do_read(self, t, m):
        self.reads.append(dict(t=t, **self.read(t, m)))

    def save_field(self, t, m, p=None):
        f = self.folder / f"{self.key}.field_t{t:05.2f}.npz"
        tmp = f.with_name(f.name + ".tmp.npz")
        np.savez(tmp, m6=m, x=self.F.x, t=t, identity=np.array(str(self.run.ident)), **(dict(p=p) if p is not None else {}))
        os.replace(tmp, f)

    def go(self):
        F, dt = self.F, self.dt
        self.load()
        rk = E.RK4(F)
        rt = ft = None
        while self.j < self.n:
            j = self.j
            t = j * dt
            due = self.due.get(j, [])
            mid = [q for q in due if q[1] > 0.0]
            for tr, s in due:
                if s == 0.0:
                    self.do_read(tr, self.m)
            if self.field_every and abs(t / self.field_every - round(t / self.field_every)) < 1e-9:
                self.save_field(round(t, 9), self.m)
            if self.sample:
                self.samples.append(self.sample(self.m))
            if mid:
                if rt is None:
                    rt, ft = np.zeros(F.shape6), np.zeros(F.shape6)
                F.rhs(self.m, self.p, rt, ft)
                ma, ra = self.m.copy(), rt.copy()
            e = rk.step(self.m, self.p, dt)
            self.series.append((t, e["E"], e["T"], e["U2"], e["U4"], e["UV"], e["bad"]))
            finite = bool(np.isfinite(e["E"]) and e["bad"] == 0 and np.isfinite(self.m).all() and np.isfinite(self.p).all())
            if mid and finite:
                F.rhs(self.m, self.p, rt, ft)
                for tr, s in mid:
                    h00, h10, h01, h11 = 2 * s ** 3 - 3 * s ** 2 + 1, s ** 3 - 2 * s ** 2 + s, -2 * s ** 3 + 3 * s ** 2, s ** 3 - s ** 2
                    self.do_read(tr, h00 * ma + h10 * dt * ra + h01 * self.m + h11 * dt * rt)
            self.j += 1
            if not finite:
                self.end = "NOT FINITE" if e["bad"] == 0 else "A NOT POSITIVE"
                break
            if self.j % self.check_every == 0:
                why = self.run.why_stop()
                if why or self.j % self.save_every == 0:
                    self.save()
                if why:
                    raise Halt(why)
        if self.end == "COMPLETE":
            t = self.n * dt
            if rt is None:
                rt, ft = np.zeros(F.shape6), np.zeros(F.shape6)
            e = F.rhs(self.m, self.p, rt, ft)
            self.series.append((t, e["E"], e["T"], e["U2"], e["U4"], e["UV"], e["bad"]))
            for tr, s in self.due.get(self.n, []):
                self.do_read(tr, self.m)
            if self.sample:
                self.samples.append(self.sample(self.m))
            if self.field_every:
                self.save_field(round(t, 9), self.m, self.p)
        S = np.array(self.series)
        np.savez(self.folder / f"{self.key}.series.npz", columns=np.array(["t", "E", "T", "U2", "U4", "UV", "bad"]), series=S,
                 identity=np.array(str(self.run.ident)))
        return S

    def drop_state(self):
        if self.state.exists():
            self.state.unlink()


def drift_of(S):
    """max_t |E(t) - E(0)| / E(0); infinite when an energy is not finite."""
    d = np.abs(S[:, 1] - S[0, 1]).max() / abs(S[0, 1])
    return float(d) if np.isfinite(d) else float("inf")


def leg(run, name, key, compute):
    """A finished part of an item is stored and never repeated."""
    f = run.dir / "states" / name / f"{key}.done.json"
    if f.exists():
        return json.loads(f.read_text())["part"]
    d = jsonable(compute())
    write_json(f, dict(identity=run.ident, part=d))
    return d


def other_identity(run, name):
    """The first file of the item written by other scripts than those that run, or None. Nothing is changed."""
    old = run.item(name)
    if old and old.get("identity") != run.ident:
        return run.item_file(name).name
    folder = run.dir / "states" / name
    raw = run.raw_item(name)
    if (raw and not old) or not folder.exists():
        return None  # the folder of an earlier try, which is moved away
    for f in sorted(folder.glob("*.done.json")):
        if json.loads(f.read_text()).get("identity") != run.ident:
            return f.name
    for f in sorted(folder.glob("*.state.npz")):
        with np.load(f, allow_pickle=False) as z:
            if str(z["identity"]) != str(run.ident):
                return f.name
    return None


# ----------------------------------------------------------------------------- the items

def leg_record(run, leg_):
    """What a leg of a pilot gave: finished, its numbers by step, and the largest step at which it passed (or None)."""
    n, s = next((n, s) for n, s in run.items.items() if s["kind"] == "pilot" and leg_ in s["legs"])
    d = run.finished(n)
    recs = {q["step"]: q for q in d["result"]["legs"] if q["row"] == leg_} if d else {}
    if not d or not set(s["steps"]) <= set(recs):
        return dict(leg=leg_, pilot=n, finished=False, step=None, numbers=None, records=recs, bar=s["bar"])
    passed = [k for k, q in recs.items() if isinstance(q["drift"], (int, float)) and q["drift"] < s["bar"]]
    return dict(leg=leg_, pilot=n, finished=True, step=max(passed) if passed else None, records=recs, bar=s["bar"],
                numbers=", ".join(f"{fmt(q['drift'], 3)} at {k:g}" for k, q in sorted(recs.items(), reverse=True)))


def row_step(run, name):
    """Amendment 3: the step of a row or of CN2 from the pilot items. state: 'waits' (a leg it needs has not finished),
    'not run' (its leg passed at no step), or 'runs', with dt (half of the family's step for a row at half the step)."""
    s = run.items[name]
    a = leg_record(run, s["leg"])
    out = dict(state="waits", family_step=None, dt=None, leg=a["leg"], pilot=a["pilot"], why=f"the leg {a['leg']} has not finished")
    if not a["finished"]:
        return out
    if a["step"] is None:
        whose = "its leg" if name == a["leg"] else f"the leg {a['leg']}"
        return dict(out, state="not run", why=f"not run: {whose} passed at no step ({a['numbers']}; the bar {a['bar']:g})")
    if s.get("not_above"):
        b = leg_record(run, s["not_above"])
        if not b["finished"]:
            return dict(out, why=f"the leg {b['leg']} has not finished")
        if b["step"] is not None and b["step"] < a["step"]:
            a = b
    return dict(state="runs", family_step=a["step"], dt=a["step"] / 2 if s.get("half_step") else a["step"], leg=a["leg"], pilot=a["pilot"], why=None)


def will_not_run(run, name):
    """The reason why an item never runs under Amendment 3, or None: its leg passed at no step, or a control that the plan
    puts before it does not run for that reason."""
    s = run.items[name]
    if "leg" not in s:
        return None
    st = row_step(run, name)
    if st["state"] == "not run":
        return st["why"]
    if s["kind"] == "row":
        for c in GUARDS[s["family"]]:
            if c in run.items and not run.finished(c) and will_not_run(run, c):
                return f"not run: {c} does not run"
    return None


def other_step(run, name, d):
    """The reason why a finished row or CN2 does not stand at the step of its family, or None."""
    if "leg" not in run.items[name]:
        return None
    st, got = row_step(run, name), d["result"].get("step")
    if st["state"] == "runs" and got is not None and abs(got - st["dt"]) < 1e-12:
        return None
    return f"it ran at the step {got}, its family gives {st['dt'] if st['state'] == 'runs' else st['why']}"


def saved_at_another_step(run, name):
    """The first saved state or stored part of a row or of CN2 whose step is not the one of its family, or None."""
    st, folder = row_step(run, name), run.dir / "states" / name
    if st["state"] != "runs" or not folder.exists():
        return None
    found = [(f.name, json.loads(f.read_text())["part"].get("step")) for f in sorted(folder.glob("*.done.json"))]
    for f in sorted(folder.glob("*.state.npz")):
        with np.load(f, allow_pickle=False) as z:
            found.append((f.name, json.loads(str(z["note"]))["dt"]))
    return next((f"{n} has the step {v}, its family gives {st['dt']:g}" for n, v in found if v is None or abs(v - st["dt"]) > 1e-12), None)


def item_row(run, name, spec):
    st = row_step(run, name)
    dt = st["dt"]
    folder = run.dir / "states" / name
    F, m, p, facts = row_start(spec)
    ev = Evolution(run, folder, name, F, m, p, dt, spec["t_end"], read=lambda t, q: read_field(q, F.x), read_every=spec.get("read_every", READ_EVERY),
                   field_every=spec.get("field_every", FIELD_EVERY), check_every=spec.get("check_every"), save_every=spec.get("save_every"))
    S = ev.go()
    en = [dict(t=r["t"], **{k: float(np.interp(r["t"], S[:, 0], S[:, c])) for k, c in (("E", 1), ("T", 2), ("U2", 3), ("U4", 4), ("UV", 5))})
          for r in ev.reads]
    res = dict(step=dt, leg=st["leg"], pilot=st["pilot"], steps=ev.n, end=ev.end, E0=S[0, 1], T0=S[0, 2], U0=S[0, 3:6].sum(), energy_put_in=S[0, 2],
               energy_put_in_over_U0=S[0, 2] / S[0, 3:6].sum(), drift=drift_of(S), reads=ev.reads, energies_at_reads=en, r_c=facts["r_c"],
               resolution=resolution_print(ev.reads, facts["r_c"], spec["h"]), resumed_at=ev.resumes, profile=facts["profile"])
    return res, ev.drop_state


def item_pilot(run, name, spec):
    """Every leg at every step of the list; step: the largest at which all legs of the item passed (P6), which Amendment 3
    no longer asks: a family reads its own leg (leg_record)."""
    legs, step = [], None
    for dt in spec["steps"]:
        both = []
        for r in spec["legs"]:
            def compute(r=r, dt=dt):
                F, m, p, _ = row_start(run.items[r])
                ev = Evolution(run, run.dir / "states" / name, f"{r}_{dt:g}", F, m, p, dt, spec["t_end"], check_every=spec.get("check_every"))
                S = ev.go()
                d = dict(row=r, step=dt, E0=S[0, 1], T0=S[0, 2], drift=drift_of(S) if ev.end == "COMPLETE" else float("inf"), end=ev.end)
                ev.drop_state()
                return d
            d = leg(run, name, f"{r}_{dt:g}", compute)
            d["under"] = bool(d["drift"] != "inf" and d["drift"] < spec["bar"])
            both.append(d)
        legs += both
        if step is None and all(d["under"] for d in both):
            step = dt
    return dict(legs=legs, step=step, bar=spec["bar"]), None


def cn1_verdict(e1, vac, record=E1_RECORD):
    """e1: the two runs of E1, the recorded step first and twice that step second."""
    fine, coarse = e1
    ratio = coarse["drift"] / fine["drift"]
    a = abs(fine["drift_over_T0"] / record["drift_over_T0"] - 1)
    b = abs(ratio / record["ratio"] - 1)
    twice = coarse["drift_over_T0"] / record["drift_over_T0"]
    return dict(met=bool(a <= 0.01 and b <= 0.01 and vac["worst_rel"] <= 0.01), bar="each within 1 percent",
                drift_over_T0=fine["drift_over_T0"], recorded=record, gap_of_drift=a, ratio=ratio, gap_of_ratio=b, vacuum_worst_gap=vac["worst_rel"],
                vacuum_worst_per_direction=vac["worst_rel_per_direction"],
                other_input=dict(input="the same start at twice the time step", found=twice, returns_the_other=bool(abs(twice - 1) > 0.01)))


def vacuum_job(run, name, spec):
    """The vacuum job V1 of M5.47 (its start, its step, its length, its projections), read by the K6 of M5.47."""
    job = spec["vacuum"]
    folder = run.dir / "states" / name
    m0, m = WV.start_state(job, None)
    F = E.Field(job["N"], job["hb"], v=job["v"])
    S = WV.sine_table(job["N"])
    ev = Evolution(run, folder, "vacuum", F, np.ascontiguousarray(m), np.zeros(F.shape6), job["dt"], spec["vacuum_length"],
                   sample=lambda q: WV.mode_projections(S, q - m0), check_every=spec.get("check_every"))
    en = ev.go()
    if ev.end != "COMPLETE":
        raise FloatingPointError(f"the vacuum job ended {ev.end}")
    np.savez(folder / "m5_47_VAC_modes.npz", series=np.array(ev.samples), modes=np.array(WV.MODES), dt=job["dt"], m0=Q.from6(m0[0, 0, 0]))
    write_json(folder / "m5_47_VAC.json", dict(spec=job, spacing=F.h))
    r = R47.read_modes("VAC", folder)
    ev.drop_state()
    return dict(worst_rel=r["worst_rel"], worst_rel_per_direction=r["worst_rel_per_direction"], masses=r["masses"], read_masses=r["read_masses"],
                drift=drift_of(en))


def item_cn1(run, name, spec):
    data = research_dir() / "data"
    folder = run.dir / "states" / name
    e1 = []
    for dt in spec["e1_steps"]:
        def compute(dt=dt):
            d = E.run_e1(dt, data, folder, length=spec["e1_length"])
            d.pop("series")
            return d
        e1.append(leg(run, name, f"e1_{dt:g}", compute))
        why = run.why_stop()
        if why:
            raise Halt(why)
    vac = leg(run, name, "vacuum", lambda: vacuum_job(run, name, spec))
    return dict(cn1_verdict(e1, vac), e1=e1, vacuum=vac, input_sha256=sha256(data / "m5_46_B0a_end.npz")), None


def cn2_verdict(built, analytic, bar):
    """The largest T per length over the line's energy per length, on the whole box and on its middle half."""
    if not (built["complete"] and analytic["complete"]):
        return dict(met=False, bar=bar, built=built, analytic=analytic, why="an energy was not finite",
                    other_input=dict(input="the analytic line with the blend of M5.62", found=None, returns_the_other=False))
    worst = max(built["whole"], built["middle"])
    least = min(analytic["whole"], analytic["middle"])
    return dict(met=bool(worst < bar and least > bar), bar=bar, built=built, analytic=analytic,
                other_input=dict(input="the analytic line with the blend of M5.62", found=least, returns_the_other=bool(least > bar)))


def quiet_leg(run, name, spec, key, dt):
    F = E.Field(nodes_of(spec["H"], spec["h"]), spec["H"], delta=spec["delta"], L1=L1, kappa=KAPPA, v=V)
    if key == "built":
        m = straight_line_m6(F.x, spec["delta"], prof=profile_of(spec))
    else:
        m = straight_line_m6(F.x, spec["delta"], blend=spec["blend"])
    r, f = np.zeros(F.shape6), np.zeros(F.shape6)
    wt = np.where(np.abs(F.x) < spec["H"] / 2 - 1e-9, 1.0, np.where(np.abs(np.abs(F.x) - spec["H"] / 2) <= 1e-9, 0.5, 0.0))
    ev = None

    def middle(m_):
        F.rhs(m_, ev.p, r, f)
        return np.array([float((0.5 * (r * ev.p).sum((1, 2, 3)) * wt).sum() / (wt.sum() * F.h))])

    ev = Evolution(run, run.dir / "states" / name, key, F, m, np.zeros(F.shape6), dt, spec["t_end"], check_every=spec.get("check_every"))
    every = max(1, int(round(0.05 / dt)))
    ev.sample = lambda q: middle(q) if ev.j % every == 0 else np.array([0.0])
    S = ev.go()
    U_len = S[0, 3:6].sum() / (2 * spec["H"])
    d = dict(step=dt, U_per_length=U_len, T_per_length_whole=S[:, 2].max() / (2 * spec["H"]), T_per_length_middle=float(np.max(ev.samples)),
             drift=drift_of(S))
    d.update(whole=d["T_per_length_whole"] / U_len, middle=d["T_per_length_middle"] / U_len, complete=ev.end == "COMPLETE")
    ev.drop_state()
    return d


def item_cn2(run, name, spec):
    st = row_step(run, name)
    dt = st["dt"]
    legs = {k: leg(run, name, k, lambda k=k: quiet_leg(run, name, spec, k, dt)) for k in ("built", "analytic")}
    return dict(cn2_verdict(legs["built"], legs["analytic"], spec["bar"]), step=dt, leg=st["leg"], pilot=st["pilot"]), None


def lines_m6(x, prof, rings, R_neutral, c_neutral, center=CENTER):
    """Rings with one whole turn each on one axis, given as (radius, height over the ring's plane, sense), and a ring
    without a whole turn. The angle psi is that of m5_46_degree.ring_field, a ring of the sense -1 taken with the opposite
    sign; the angle of the plain ring is the solid angle W of P6, added in the meridian plane:
        psi = pi (rings - 1) + sum_i s_i arg[ (zeta - zeta_i)(zeta + conj(zeta_i)) ],
        n = cos(psi/2 + W/4) rho_hat + sin(psi/2 + W/4) z,  the lengths by the distance to the nearest circle."""
    N = len(x)
    out = np.zeros((N, N, N, 6))
    for i0 in range(0, N, 8):
        X, Y, Z = np.meshgrid(x[i0:i0 + 8], x, x, indexing="ij")
        rho, z, _ = ring_distance(X, Y, Z, 0.0, center)
        zeta = rho + 1j * z
        r3, z3, d = ring_distance(X, Y, Z, R_neutral, c_neutral)
        psi = np.pi * (len(rings) - 1) + 0.0 * rho
        for R, height, sense in rings:
            zi = R + 1j * height
            psi = psi + sense * np.angle((zeta - zi) * (zeta + np.conj(zi)))
            d = np.minimum(d, np.abs(zeta - zi))
        al = psi / 2 + solid_angle(r3, z3, R_neutral) / 4
        rh = np.stack([(X - center[0]) / rho, (Y - center[1]) / rho, 0 * rho], -1)
        zh = np.array([0.0, 0.0, 1.0])
        n = np.cos(al)[..., None] * rh + np.sin(al)[..., None] * zh
        q = -np.sin(al)[..., None] * rh + np.cos(al)[..., None] * zh
        k = np.cross(zh, rh)
        lam = prof(d)
        M = sum(lam[..., c, None, None] * u[..., :, None] * u[..., None, :] for c, u in enumerate((n, q, k)))
        out[i0:i0 + 8] = Q.to6(M)
    return out


def three_lines_m6(x, prof, R_pair, z_pair, R_neutral, c_neutral):
    """The field of CN3: two rings of opposite sense at the heights +-z_pair, and a ring without a whole turn."""
    return lines_m6(x, prof, ((R_pair, z_pair, 1), (R_pair, -z_pair, -1)), R_neutral, c_neutral)


def three_numbers(rd):
    """(the numbers of three lines are 1, 0, 1 with 0 on the smallest ring; the box around the two that read 1)."""
    nums = [ln["whole"]["number"] for ln in rd["lines"]]
    ones = [i for i, q in enumerate(nums) if q == 1]
    pair = next((p["whole"] for p in rd["pairs"] if p["of"] == ones), None) if len(ones) == 2 else None
    ok = len(nums) == 3 and len(ones) == 2 and nums[min(range(3), key=lambda i: rd["lines"][i]["radius"])] == 0
    return ok, nums, pair


def event_verdict(rd, both, two=None):
    """CN3 with B1: rd a read of the three lines; both: the number on the box around two point sources of one sign, which
    is 1 (between the sources sits a zero of index -1). two: the number of the map
    w -> w^2 on the same box, a print."""
    ok, nums, pair = three_numbers(rd)
    other = both["number"] == 1
    return dict(met=bool(ok and pair and pair["number"] == 0 and other), bar="three lines; 1, 1, 0; 0 around the first two", numbers=nums,
                around_the_two=pair["number"] if pair else None, held_beside_the_two=pair["holds"] if pair else None,
                radii=[ln["radius"] for ln in rd["lines"]], read=rd,
                other_input=dict(input="two point sources of one sign", found=both["number"], around_both=both, returns_the_other=other,
                                 the_degree_2_map_on_the_same_box=two))


def held_verdict(rd, other_rd):
    """CN3b (B2): the third line inside the box around the two that read 1; other_rd: the read of a ring opened from a
    hedgehog with a ring without a whole turn beside it, 1 on the box around both."""
    ok, nums, pair = three_numbers(rd)
    third = nums.index(0) if ok else None
    op = other_rd["pairs"][0]["whole"] if len(other_rd["lines"]) == 2 else None
    found = op["number"] if op else None
    other = found == 1
    return dict(met=bool(ok and pair and pair["number"] == 0 and pair["holds"] == [third] and stands(pair) and other),
                bar="three lines; 1, 1, 0; 0 on the box around the two that read 1, which holds the third", numbers=nums,
                around_the_two=pair["number"] if pair else None, held_beside_the_two=pair["holds"] if pair else None,
                small_sets_in_the_box=pair["small_sets"] if pair else None, radii=[ln["radius"] for ln in rd["lines"]], read=rd, other_read=other_rd,
                other_input=dict(input="a ring opened from a hedgehog with a ring without a whole turn beside it", found=found,
                                 numbers=[ln["whole"]["number"] for ln in other_rd["lines"]], returns_the_other=other))


def item_cn3(run, name, spec):
    x = np.linspace(-spec["H"], spec["H"], nodes_of(spec["H"], spec["h"]))
    m6 = three_lines_m6(x, profile_of(spec), spec["R_pair"], spec["z_pair"], spec["R_neutral"], spec["c_neutral"])
    rd = read_field(m6, x)
    X = np.stack(np.meshgrid(x, x, x, indexing="ij"), -1)
    pts, none, nums = np.array(spec["points"]), np.zeros((0, 3)), []
    for v in (D.pair_field(X, *spec["points"], same=True), D.degree_map(X, 2)):
        n, gap = D.director(D.uniaxial(v))
        nums.append(box_number(n, gap, x, pts, none))
    return event_verdict(rd, *nums), None


def held_reads(spec):
    """The two reads of CN3b, both fields built as that of CN3."""
    x = np.linspace(-spec["H"], spec["H"], nodes_of(spec["H"], spec["h"]))
    prof = profile_of(spec)
    rd = read_field(three_lines_m6(x, prof, spec["R_pair"], spec["z_pair"], spec["R_neutral"], spec["c_neutral"]), x)
    return rd, read_field(lines_m6(x, prof, ((spec["R_open"], 0.0, 1),), spec["R_neutral"], spec["c_beside"]), x)


def item_cn3b(run, name, spec):
    return held_verdict(*held_reads(spec)), None


def seed_verdict(rd, other, R0, h, H, inside):
    """CN4: rd the read of the seed; other the read of the ring opened from a hedgehog."""
    one = rd["lines"][0] if len(rd["lines"]) == 1 else None
    w = one["whole"] if one else None
    clear = H - max(abs(v) for v in w["lo"] + w["hi"]) if w and w["lo"] else None
    o = other["lines"][0]["whole"]["number"] if len(other["lines"]) == 1 else None
    met = bool(one and abs(one["radius"] - R0) <= h / 2 and w["number"] == 0 and clear >= inside - 1e-9)
    return dict(met=met and o == 1, bar=f"one line, radius within h/2 of {R0}; 0 on a surface at least {inside} inside the faces", lines=len(rd["lines"]),
                radius=one["radius"] if one else None, number=w["number"] if w else None, inside_the_faces=clear, read=rd,
                other_input=dict(input="the ring opened from a hedgehog", found=o, returns_the_other=o == 1))


def item_cn4(run, name, spec):
    x = np.linspace(-spec["H"], spec["H"], nodes_of(spec["H"], spec["h"]))
    rd = read_field(ring_field_m6(x, spec["R0"], profile_of(spec)), x)
    X = np.stack(np.meshgrid(x, x, x, indexing="ij"), -1)
    other = read_field(D.ring_field(X, (CENTER[2],), spec["R0"], axis_xy=CENTER[:2], delta=spec["delta"]), x)
    return seed_verdict(rd, other, spec["R0"], spec["h"], spec["H"], spec["inside"]), None


RUNNERS = dict(row=item_row, pilot=item_pilot, stepper=item_cn1, quiet=item_cn2, event=item_cn3, held=item_cn3b, seed=item_cn4)


# ----------------------------------------------------------------------------- --one

def control_state(run, c):
    """'met', 'spent' (three tries, no word from what it guards), 'retry', 'missing', or 'another step' (it ran at a step
    that its family does not give, so it counts neither as met nor as not met)."""
    if c not in run.items:
        return "met"
    if c in run.cuts():
        return "spent"
    d = run.finished(c)
    if d is None:
        return "missing"
    if other_step(run, c, d):
        return "another step"
    if d["result"]["met"]:
        return "met"
    return "spent" if d["tries"] >= MAX_TRIES else "retry"


def no_rows(run):
    """The mark that no row of part N runs: CN2 is not met in three tries (P11, kept by Amendment 3)."""
    c = next((n for n, s in run.items.items() if s.get("what") == "quiet"), None)
    if c and run.finished(c) and control_state(run, c) == "spent":
        run.mark(f"NO_ROWS_{c}", "not met in three tries")
    return next((m for m in run.marks() if m.startswith("NO_ROWS_")), None)


def not_open(run, name):
    """Why the item may not start now, by the order of the plan and Amendment 3: (reason, the control that holds it or
    None), or None."""
    s = run.items[name]
    if s["kind"] != "row" and s.get("what") != "quiet":
        return None
    stop = no_rows(run)
    if stop:
        return stop, None
    never = will_not_run(run, name)
    if never:
        return never, None
    st = row_step(run, name)
    if st["state"] != "runs":
        return st["why"], None
    if s["kind"] == "row":
        st = {c: control_state(run, c) for c in GUARDS[s["family"]]}
        retry = next((c for c, v in st.items() if v == "retry"), None)
        if retry:
            return f"{retry} is not met and has tries left", retry
        wrong = next((c for c, v in st.items() if v == "another step"), None)
        if wrong:
            return f"{wrong}: {other_step(run, wrong, run.finished(wrong))}", None
        miss = [c for c, v in st.items() if v == "missing"]
        if miss:
            return f"{', '.join(miss)} has not finished", None
    return None


def refuse(why):
    print(f"refused: {why}", file=sys.stderr)
    return 4


def run_one(run, name, tr=None):
    """Runs one item to its end or to a stop; always leaves the item's file, unless it is refused (exit 4, nothing
    changed). Returns the exit code."""
    run.require_frozen()
    if name not in run.items:
        return refuse(f"no item {name}")
    if run.running(name):
        return refuse(f"another process runs {name}")
    spec = run.items[name]
    heavy(run.dir / "cache")
    count, old = run.try_count(name), run.item(name)
    tries = count["tries"]
    if run.finished(name) and other_step(run, name, old):
        return refuse(f"{name}: {other_step(run, name, old)}")
    again = old and old["status"] == FINISHED and tr is not None and tr != tries
    if again:
        if spec["kind"] != "control" or old["result"]["met"] or tr != tries + 1 or tr > MAX_TRIES:
            return refuse(f"try {tr} of {name} (a control not met has tries up to {MAX_TRIES}, one after the other)")
    else:
        if tr is not None and tr != tries:
            return refuse(f"{name} is at try {tries}")
        foreign = None if run.finished(name) else other_identity(run, name)
        if foreign:
            return refuse(f"{name}: {foreign} was written by other scripts (another identity); it is neither continued nor changed")
        if old and old["status"] == FINISHED:
            print(f"{name}: finished already")
            return 0
    shut = not_open(run, name)
    if shut:
        return refuse(f"{name}: {shut[0]}")
    if "leg" in spec and not again and not (run.raw_item(name) and not old):   # else the folder of an earlier try, moved away
        was = saved_at_another_step(run, name)
        if was:
            return refuse(f"{name}: {was}")
    if not run.lock(name):
        return refuse(f"another process runs {name}")
    try:
        if again:
            # the count first: a stop between two of these lines leaves a file of the earlier try, which does not count
            count = dict(tries=tr, history=count["history"] + [dict(try_=tries, identity=old.get("identity"), result=old["result"])])
            write_json(run.try_file(name), count)
            tries = tr
        elif not run.try_file(name).exists() and spec["kind"] == "control":
            write_json(run.try_file(name), count)
        if run.raw_item(name) and not run.item(name):
            st, to = run.dir / "states" / name, run.dir / "states" / f"{name}_try{tries - 1}"
            if st.exists() and not to.exists():
                os.replace(st, to)
            (run.dir / "earlier_tries").mkdir(exist_ok=True)
            os.replace(run.item_file(name), run.dir / "earlier_tries" / f"{name}_try{tries - 1}.json")
        return run_locked(run, name, spec, count)
    finally:
        run.lock_file(name).unlink(missing_ok=True)


def run_locked(run, name, spec, count):
    tries = count["tries"]
    run.register_power()
    base = dict(name=name, kind=spec["kind"], spec=spec, tries=tries, history=count["history"], identity=run.ident)
    try:
        why = run.why_stop()
        if why:
            raise Halt(why)
        res, after = RUNNERS[spec["what"] if spec["kind"] == "control" else spec["kind"]](run, name, spec)
        write_json(run.item_file(name), dict(base, status=FINISHED, power=run.power_note, result=res))
        if after:
            after()
        if spec["kind"] == "control":
            if res["met"]:
                run.unmark(f"CHECKS_NOT_MET_{name}")
            else:
                run.mark(f"CHECKS_NOT_MET_{name}", f"try {tries} of {MAX_TRIES}")
        no_rows(run)
        return 0
    except Halt as h:
        write_json(run.item_file(name), dict(base, status=h.why, power=run.power_note))
        return 0
    except Exception as e:  # noqa: BLE001
        write_json(run.item_file(name), dict(base, status="fault", power=run.power_note, traceback=traceback.format_exc()))
        run.mark("CODE_FAULT", f"{name}: {type(e).__name__}: {e}")
        return 3


# ----------------------------------------------------------------------------- --next, --status

def next_items(run):
    items, cuts = run.items, run.cuts()
    out = dict(ready=[], running_ok=True, done=False, blocked=None, halted=[], other_identity=[], not_run={})
    res = {n: run.item(n) for n in items}
    out["halted"] = [n for n, d in res.items() if d and d["status"] in HALTED and n not in cuts]
    out["other_identity"] = [n for n, d in res.items() if d and d.get("identity") != run.ident and not run.finished(n)]
    faults = [n for n, d in res.items() if d and d["status"] == "fault"]
    if faults or "CODE_FAULT" in run.marks():
        out["blocked"] = "CODE_FAULT" + (": " + ", ".join(faults) if faults else "")
        return out
    stop, held, left = no_rows(run), None, 0
    wrong = {n: other_step(run, n, run.finished(n)) for n in items if n not in cuts and run.finished(n) and other_step(run, n, run.finished(n))}
    for n, s in items.items():
        if n in cuts or (run.finished(n) and n not in wrong):
            continue
        never = will_not_run(run, n)
        if never:
            out["not_run"][n] = never
            continue
        if stop and (s["kind"] == "row" or s.get("what") == "quiet"):
            continue
        left += 1
        if res[n] is not None or run.running(n):
            continue
        shut = not_open(run, n)
        if shut:
            held = held or (f"CHECKS_NOT_MET_{shut[1]}" if shut[1] else None)
            continue
        out["ready"].append(dict(name=n, kind=s["kind"], nodes=nodes_of(s["H"], s["h"]), cost=item_cost(n, items, row_step(run, n)["family_step"] if "leg" in s else None)))
    if left == 0:
        held = next((f"CHECKS_NOT_MET_{c}" for c in items if items[c]["kind"] == "control" and control_state(run, c) == "retry"), None)
        out["done"] = held is None
    out["blocked"] = stop or held or ("ANOTHER_STEP: " + "; ".join(f"{n}: {w}" for n, w in wrong.items()) if wrong else None) or ("OTHER_IDENTITY: " + ", ".join(out["other_identity"]) if out["other_identity"] else None)
    out["ready"].sort(key=lambda d: -d["cost"])
    return out


def status_table(run):
    cuts = run.cuts()
    rows = [("item", "kind", "nodes", "state", "try", "note")]
    for n, s in run.items.items():
        d = run.item(n)
        st = "running" if run.running(n) else (d["status"] if d else ("cut" if n in cuts else "missing"))
        note = ""
        if d and d["status"] == FINISHED:
            r = d["result"]
            note = f"met {r['met']}" if s["kind"] == "control" else f"step {r['step']:g}, end {r['end']}" if s["kind"] == "row" else \
                "; ".join(f"{q}: {fmt(leg_record(run, q)['step'])} ({leg_record(run, q)['numbers']})" for q in s["legs"])
        elif st in ("missing", "cut") and will_not_run(run, n):
            st, note = "not run", will_not_run(run, n)
        elif "leg" in s and row_step(run, n)["state"] == "runs":
            note = f"step {row_step(run, n)['dt']:g} from the leg {row_step(run, n)['leg']}"
        rows.append((n, s["kind"], str(nodes_of(s["H"], s["h"])), st, str(d["tries"]) if d else "", note))
    w = [max(len(r[c]) for r in rows) for c in range(6)]
    return "\n".join("  ".join(v.ljust(w[c]) for c, v in enumerate(r)).rstrip() for r in rows) + "\nmarks: " + (", ".join(run.marks()) or "none")


# ----------------------------------------------------------------------------- P7, P8: the words

def row_facts(d):
    """What the word rules read of a finished row: d = dict(spec, result)."""
    s, r = d["spec"], d["result"]
    reads = r["reads"]
    drift = float("inf") if r["drift"] in ("inf", None) else r["drift"]
    complete = r["end"] == "COMPLETE" and abs(reads[-1]["t"] - s["t_end"]) < 1e-9
    t_g = None
    for q in reversed(reads):
        if q["lines"]:
            break
        t_g = q["t"]
    f = dict(R0=s["R0"], h=s["h"], drift=drift, energy_ok=bool(complete and drift <= WORD_ENERGY), complete=complete, t_g=t_g if complete else None,
             last_radii=sorted((ln["radius"] for ln in reads[-1]["lines"]), reverse=True), most_lines=max(len(q["lines"]) for q in reads))
    f["word"] = (rest_row_word if s["family"] == "rest" else driven_word)(f, reads)
    if s["family"] == "driven":
        f["longest_run"], f["reads_that_met_the_conditions"] = split_runs(reads)
    return f


def rest_row_word(f, reads=None):
    """The rule of the rest words on one row, for the comparisons CN5 to CN7."""
    if not f["energy_ok"]:
        return None
    if f["t_g"] is not None:
        return GONE if f["t_g"] <= 3 * f["R0"] + 1e-9 else GONE_LATE
    return STAYS if any(r >= f["R0"] / 2 for r in f["last_radii"]) else None


def rest_words(a, b):
    """The word of NR-30 and NR-45 together."""
    if a is None or b is None:
        return None, "a row is missing"
    if not (a["energy_ok"] and b["energy_ok"]):
        return None, "the energy of a row left 1e-3 of E(0), or the row did not reach its last read"
    if any(r >= f["R0"] / 2 for f in (a, b) for r in f["last_radii"]):
        return STAYS, None
    if a["t_g"] is not None and b["t_g"] is not None:
        return (GONE if all(f["t_g"] <= 3 * f["R0"] + 1e-9 for f in (a, b)) else GONE_LATE), None
    return None, "a line under R0 / 2 is left at a last read"


def is_split(q):
    """The three conditions of P7 on one read: three lines; 1, 0, 1; 0 on the box around the two that read 1, where that
    read stands (B2)."""
    if len(q["lines"]) != 3:
        return False
    nums = [ln["whole"]["number"] for ln in q["lines"]]
    if any(v is None for v in nums) or sorted(nums) != [0, 1, 1]:
        return False
    ones = [i for i, v in enumerate(nums) if v == 1]
    w = next((p["whole"] for p in q["pairs"] if sorted(p["of"]) == ones), None)
    return bool(w and w["number"] == 0 and stands(w))


def split_runs(reads):
    """B3: the longest unbroken run of consecutive reads that meet the three conditions, and every such time."""
    best, start, times = None, None, []
    for q in reads:
        if not is_split(q):
            start = None
            continue
        start = q["t"] if start is None else start
        times.append(q["t"])
        if best is None or q["t"] - start > best["span"] + 1e-9:
            best = dict(first=start, last=q["t"], span=q["t"] - start)
    return best, times


def driven_word(f, reads):
    if not f["energy_ok"]:
        return None
    run_ = split_runs(reads)[0]
    if run_ and run_["span"] >= 1.0 - 1e-9:
        return SPLITS
    return NO_SPLIT if f["most_lines"] <= 1 else None


def compare_rows(control, a, b):
    """CN5, CN6, CN7: the row a against its repeat b (facts). A row without a word gives a comparison not met (B4)."""
    if a is None or b is None:
        return dict(met=False, why="a row is missing")
    c = dict(words=[a["word"], b["word"]], t_g=[a["t_g"], b["t_g"]], last_radii=[a["last_radii"], b["last_radii"]], drift=[a["drift"], b["drift"]])
    ok = a["word"] is not None and a["word"] == b["word"] and a["complete"] and b["complete"]
    if a["t_g"] is not None and b["t_g"] is not None:
        ok &= abs(a["t_g"] - b["t_g"]) <= (0.25 if control == "CN5" else 0.5) + 1e-9
    elif control in ("CN5", "CN6"):
        ok &= len(a["last_radii"]) == len(b["last_radii"]) and all(abs(p - q) <= a["h"] + 1e-9 for p, q in zip(a["last_radii"], b["last_radii"]))
    if control == "CN5":
        ok &= 8 * b["drift"] <= a["drift"]
    return dict(met=bool(ok), **c)


def all_words(rows, controls):
    """rows: name -> facts or None; controls: name -> met (bool) or None. The words of part N with what withheld them."""
    cmp_ = {base: {c: {r: compare_rows(c, rows.get(base), rows.get(r)) for r in rs} for c, rs in d.items()} for base, d in REPEATS.items()}

    def missing(family, base, w):
        bad = [c for c in GUARDS[family] if not controls.get(c) and (c not in SPLITS_ONLY or w == SPLITS)]
        return bad + [f"{c} ({r})" for c, d in cmp_[base].items() for r, v in d.items() if not v["met"]]

    out = dict(comparisons=cmp_, words={})
    w, why = rest_words(rows.get("NR-30"), rows.get("NR-45"))
    bad = missing("rest", "NR-30", w)
    out["words"]["NR-30, NR-45"] = dict(word=None if bad else w, read_by_the_rule=w, why=why, controls_not_met=bad,
                                        stands_on="NR-45 has no repeat of its own and stands on those of NR-30")
    for n in ("ND-2", "ND-4", "ND-8"):
        f = rows.get(n)
        w = f["word"] if f else None
        bad = missing("driven", "ND-4", w)
        why = None if w else ("the row is missing" if f is None else "the energy left 1e-3 of E(0), or the row did not reach its last read"
                              if not f["energy_ok"] else "other: reported as found")
        out["words"][n] = dict(word=None if bad else w, read_by_the_rule=w, why=why, controls_not_met=bad,
                               stands_on=None if n == "ND-4" else "no repeat of its own: stands on the repeats of ND-4")
    return out


def fmt(v, nd=4):
    if v is None:
        return "none"
    return f"{v:.{nd}g}" if isinstance(v, float) else str(v)


def pattern(q):
    return "/".join("-" if ln["whole"]["number"] is None else str(ln["whole"]["number"]) for ln in q["lines"]) or "no line"


def did_not_run(run, n):
    """The reason to print for an item that has no file and gets none: Amendment 3, or CN2 not met in three tries (P11)."""
    c = next((c for c, s in run.items.items() if s.get("what") == "quiet"), None)
    if will_not_run(run, n):
        return will_not_run(run, n)
    if run.items[n]["kind"] == "row" and c and run.finished(c) and control_state(run, c) == "spent":
        return f"not run: {c} is not met in three tries, so no row of part N runs (P11)"
    return None


GIVEN = "given under Amendment 3, written after the pilot of part N had run and its numbers were known"


def reads_all(run):
    rows, ctr, skipped = {}, {}, {}
    for n, s in run.items.items():
        d = run.item(n)
        if d is None or d["status"] != FINISHED:
            skipped[n] = d["status"] if d else (did_not_run(run, n) or "missing")
            continue
        if d.get("identity") not in run.accepted():
            skipped[n] = "written by other scripts (another identity)"
            continue
        if other_step(run, n, d):
            skipped[n] = other_step(run, n, d)
            continue
        if s["kind"] == "row":
            rows[n] = (d, row_facts(d))
        elif s["kind"] == "control":
            ctr[n] = d
    facts = {n: f for n, (_, f) in rows.items()}
    W = all_words(facts, {n: d["result"]["met"] for n, d in ctr.items()})
    never = {n: did_not_run(run, n) for n in run.items if run.item(n) is None and did_not_run(run, n)}
    for n, w in W["words"].items():
        w["amendment"] = GIVEN
        if n in never:
            w["why"] = never[n]
    legs = {q: leg_record(run, q) for s in run.items.values() if s["kind"] == "pilot" for q in s["legs"]}
    earlier = {n: run.item(n)["identity"] for n in run.items if run.finished(n) and run.item(n)["identity"] != run.ident}
    summ = dict(identity=run.ident, items_of_an_accepted_earlier_identity=earlier, the_words=GIVEN, pilot_legs=legs, not_run=never, cuts=sorted(run.cuts()), marks=run.marks(), not_read=skipped,
                controls={n: dict(met=d["result"]["met"], tries=d["tries"], result={k: v for k, v in d["result"].items() if k not in ("read", "other_read", "e1")})
                          for n, d in ctr.items()}, **W)
    summ["rows"] = {}
    for n, (d, f) in rows.items():
        r = d["result"]
        res = [q["spacings"] for q in r["resolution"] if q["spacings"] is not None]
        summ["rows"][n] = dict(f, step=r["step"], leg=r.get("leg"), pilot=r.get("pilot"), end=r["end"], E0=r["E0"], T0=r["T0"], U0=r["U0"], energy_put_in=r["energy_put_in"],
                               energy_put_in_over_U0=r["energy_put_in_over_U0"], t_g_over_R0=(f["t_g"] / f["R0"]) if f["t_g"] is not None else None,
                               r_c=r["r_c"], least_resolution=min(res) if res else None, reads_without_a_rate_under_1=sum(q["spacings"] is None for q in r["resolution"]),
                               lines=[dict(t=q["t"], count=len(q["lines"]), radii=[ln["radius"] for ln in q["lines"]], centers=[ln["center"] for ln in q["lines"]],
                                           whole=[ln["whole"]["number"] for ln in q["lines"]], reasons=[ln["whole"]["reason"] for ln in q["lines"]],
                                           pairs=[dict(of=p["of"], number=p["whole"]["number"], reason=p["whole"]["reason"], holds=p["whole"]["holds"], small_sets=p["whole"]["small_sets"]) for p in q["pairs"]],
                                           around_all=q["all_lines"]["number"] if q["all_lines"] else None, fragments=q["fragments"]) for q in r["reads"]],
                               resolution=r["resolution"], energies=r["energies_at_reads"])
    write_json(run.dir / "summary.json", summ)
    o = ["# Part N: the words, the controls and the rows", "", f"Identity of the scripts: {run.ident}. Items of an accepted earlier identity: {', '.join(f'{k} ({v})' for k, v in earlier.items()) or 'none'}. Not read: {', '.join(f'{k} ({v})' for k, v in skipped.items()) or 'none'}. "
         f"Cut: {', '.join(summ['cuts']) or 'none'}. Marks: {', '.join(summ['marks']) or 'none'}.", "",
         "## The pilots (Amendment 3)", "", "The largest change of E over E(0) to t = 3, at each step.", "",
         "| Leg | Item | E(0) | T(0) | " + " | ".join(f"At {k:g}" for k in PILOT_STEPS) + " | The Bar | Largest Step That Passed |", "| --- | --- | --- | --- |" + " --- |" * (len(PILOT_STEPS) + 2)]
    for q, g in legs.items():
        z = next(iter(g["records"].values()), {})
        o.append(f"| {q} | {g['pilot']} | {fmt(z.get('E0'), 6)} | {fmt(z.get('T0'), 6)} | " + " | ".join(fmt(g["records"].get(k, {}).get("drift"), 3) for k in PILOT_STEPS)
                 + f" | {g['bar']:g} | {fmt(g['step']) if g['finished'] else 'not finished'} |")
    o += ["", "## Rows that did not run", ""] + ([f"- {n}: {w}" for n, w in never.items()] or ["None."])
    o += ["", "## Words", "", f"Every word below is {GIVEN}.", "",
         "| Row | Word | By The Rule Alone | Why None | Controls Not Met | Stands On |", "| --- | --- | --- | --- | --- | --- |"]
    for n, w in W["words"].items():
        o.append(f"| {n} | {w['word'] or 'no word'} | {w['read_by_the_rule'] or 'none'} | {w['why'] or ''} | {', '.join(w['controls_not_met'])} | {w['stands_on'] or ''} |")
    o += ["", "## The conditions of SPLITS on the driven rows (B3)", "", "| Row | Longest Unbroken Run | Reads That Met The Three Conditions |", "| --- | --- | --- |"]
    for n, r in summ["rows"].items():
        if "longest_run" in r:
            b = r["longest_run"]
            o.append(f"| {n} | {f'{b['first']:g} to {b['last']:g}' if b else 'none'} | {', '.join(f'{t:g}' for t in r['reads_that_met_the_conditions']) or 'none'} |")
    o += ["", "## Controls", "", "| Control | Met | Tries | The Other Input | Found There | The Other Answer |", "| --- | --- | --- | --- | --- | --- |"]
    for n, c in summ["controls"].items():
        o.append(f"| {n} | {c['met']} | {c['tries']} | {c['result']['other_input'].get('input')} | {fmt(c['result']['other_input'].get('found'))} | "
                 f"{c['result']['other_input']['returns_the_other']} |")
    for n, c in summ["controls"].items():
        if "held_beside_the_two" in c["result"]:
            z = c["result"]
            o.append(f"\n{n}: the box around the two that read 1 held the lines {z['held_beside_the_two']} beside them"
                     + (f" and {fmt(z['small_sets_in_the_box'])} sets of fewer than 8 plaquettes." if "small_sets_in_the_box" in z else "."))
    o += ["", "| Control | Row | Repeat | Met | Words | t_g | Radii At The Last Read | Drift |", "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for base, d in W["comparisons"].items():
        for c, rs in d.items():
            for r, v in rs.items():
                if "why" in v:
                    o.append(f"| {c} | {base} | {r} | {v['met']} | {v['why']} | | | |")
                else:
                    o.append(f"| {c} | {base} | {r} | {v['met']} | {' / '.join(str(q) for q in v['words'])} | {' / '.join(fmt(q) for q in v['t_g'])} | "
                             f"{' / '.join(str([round(z, 2) for z in q]) for q in v['last_radii'])} | {' / '.join(fmt(q, 3) for q in v['drift'])} |")
    o += ["", "## Rows", "", "The paper's times beside t_g / R0: 2 (p. 207) and about 1 (p. 208).", "",
          "| Row | Step | From The Leg | E(0) | Energy Put In | Over U(0) | Drift | t_g | t_g / R0 | Most Lines | Radii At The Last Read | Least r_c / (gamma h) |",
          "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for n, r in summ["rows"].items():
        o.append(f"| {n} | {r['step']:g} | {r['leg']} ({r['pilot']}) | {fmt(r['E0'], 6)} | {fmt(r['energy_put_in'])} | {fmt(r['energy_put_in_over_U0'], 3)} | {fmt(r['drift'], 3)} | {fmt(r['t_g'])} | "
                 f"{fmt(r['t_g_over_R0'], 3)} | {r['most_lines']} | {[round(q, 2) for q in r['last_radii']]} | {fmt(r['least_resolution'], 3)} |")
    o += ["", "## Lines at each read (whole numbers; - is no number)", ""]
    for n, (d, _) in rows.items():
        o += [f"### {n}", "", "| t | Lines | Whole Numbers | Radii | Around Two (Lines Held Beside Them; Sets Under 8 In The Box) | Around All |", "| --- | --- | --- | --- | --- | --- |"]
        for q in d["result"]["reads"]:
            o.append(f"| {q['t']:.2f} | {len(q['lines'])} | {pattern(q)} | {', '.join(f'{ln['radius']:.2f}' for ln in q['lines'])} | "
                     f"{', '.join(f'{p['of'][0]}+{p['of'][1]}: {fmt(p['whole']['number'])} ({p['whole']['holds'] or 'none'}; {fmt(p['whole']['small_sets'])})' for p in q['pairs'])} | "
                     f"{fmt(q['all_lines']['number']) if q['all_lines'] else ''} |")
        o.append("")
    o += ["## The printed resolution at each read: r_c / (gamma h), with dR/dt since the read before", "",
          "It gates no word. A line with no line to match at the read before, or with a rate of 1 or more, has no value.", ""]
    for n, (d, _) in rows.items():
        o += [f"### Resolution of {n}", "", "| t | Lines | r_c / (gamma h) | dR/dt |", "| --- | --- | --- | --- |"]
        for q in d["result"]["reads"]:
            z = {v["line"]: v for v in d["result"]["resolution"] if abs(v["t"] - q["t"]) < 1e-9}
            k = range(len(q["lines"]))
            o.append(f"| {q['t']:.2f} | {len(k)} | {', '.join(fmt(z[i]['spacings'], 3) if i in z else 'none' for i in k)} | "
                     f"{', '.join(fmt(z[i]['rate'], 3) if i in z else 'none' for i in k)} |")
        o.append("")
    (run.dir / "summary.md").write_text("\n".join(o).rstrip() + "\n")
    return summ


# ----------------------------------------------------------------------------- --rate, --freeze

def rate(run, name, iters):
    heavy(run.dir / "cache")
    s = run.items[name]
    if s["kind"] == "pilot":
        s = run.items[s["legs"][-1]]
    if s["kind"] == "row":
        F, m, p, _ = row_start(s)
    else:
        F = E.Field(nodes_of(s["H"], s["h"]), s["H"], delta=DELTA, L1=L1)
        m = straight_line_m6(F.x, DELTA, prof=toy_profile(DELTA))
        p = np.zeros(F.shape6)
    rk = E.RK4(F)
    rk.step(m, p, min(PILOT_STEPS))
    t = time.time()
    for _ in range(iters):
        rk.step(m, p, min(PILOT_STEPS))
    dt = time.time() - t
    t = time.time()
    read_field(m, F.x)
    d = dict(item=name, nodes=F.N, steps=iters, node_evaluations=4 * F.N ** 3 * iters, seconds=dt, seconds_of_one_read=time.time() - t)
    write_json(run.dir / "rate" / f"{name}.json", d)
    print(json.dumps(d))


def freeze(run):
    if run.toy:
        raise SystemExit("refused: a folder of toys")
    heavy(run.dir / "cache")
    fz = run.dir / "scripts_frozen"
    if HERE == fz.resolve():
        raise SystemExit("refused: the frozen script does not freeze itself")
    if (run.dir / "items").exists() and any((run.dir / "items").iterdir()):
        # a second freeze: the scripts that wrote the items must have been kept, and nothing may run
        kept = {(k / "IDENTITY").read_text().split()[0] for k in run.dir.glob("scripts_frozen_v*") if (k / "IDENTITY").exists() and identity(k)[0] == (k / "IDENTITY").read_text().split()[0]}
        if not (fz / "IDENTITY").exists() or (fz / "IDENTITY").read_text().split()[0] not in kept:
            raise SystemExit("refused: an item file exists and the present frozen folder has no kept copy scripts_frozen_v<n>")
        if any(run.running(n) for n in run.items):
            raise SystemExit("refused: an item runs")
    fz.mkdir(parents=True, exist_ok=True)
    for f in list(fz.iterdir()):
        if f.is_file():
            f.unlink()
    files = {Path(__file__).resolve()} | {Path(m.__file__).resolve() for m in list(sys.modules.values()) if getattr(m, "__file__", None)
                                          and Path(m.__file__).resolve().parent == HERE}
    for f in sorted(files):
        shutil.copyfile(f, fz / f.name)
    ident, lines = identity(fz)
    (fz / "SHA256SUMS").write_text("".join(lines))
    (fz / "IDENTITY").write_text(ident + "\n")
    if (run.dir / "NO_ROWS_PILOT").exists():
        os.replace(run.dir / "NO_ROWS_PILOT", run.dir / "NO_ROWS_PILOT.superseded_by_amendment_3")
    print(ident, len(lines), "files")


# ----------------------------------------------------------------------------- --selftest: toys and planted records

def planted_read(t, nums, radii=None, pair=0, around_all=0, small=0):
    """A read with one line per entry of nums; pair is the number on every box around two lines, each holding the rest."""
    ln = [dict(count=40, center=[3.0 * i, 0.0, 0.0], normal=[0, 0, 1], radius=(radii[i] if radii else 2.0), spread=0.1, off_plane=0.1,
               touches=False, gap_mean=0.1, whole=dict(number=v, reason=None if v is not None else "gap")) for i, v in enumerate(nums)]
    pr = [dict(of=[i, j], whole=dict(number=pair, reason=None, holds=[k for k in range(len(nums)) if k not in (i, j)], small_sets=small)) for i in range(len(nums)) for j in range(i + 1, len(nums))]
    return dict(t=t, fragments=0, lines=ln, pairs=pr, all_lines=dict(number=around_all, reason=None) if len(nums) > 1 else None)


def planted_row(spec, at, drift=1e-5, end="COMPLETE"):
    """A finished row item whose read at the time t is at(t) = (nums, radii, pair)."""
    reads = [planted_read(k * READ_EVERY, *at(k * READ_EVERY)) for k in range(int(round(spec["t_end"] / READ_EVERY)) + 1)]
    return dict(name="planted", kind="row", spec=spec, tries=1, history=[], status=FINISHED,
                result=dict(step=0.01, leg="planted", pilot="planted", end=end, E0=10.0, T0=1.0, U0=9.0, energy_put_in=1.0, energy_put_in_over_U0=1 / 9, drift=drift, reads=reads,
                            energies_at_reads=[], r_c=0.4926, resolution=resolution_print(reads, 0.4926, spec["h"])))


def planted_control(name, spec, met, tries=1):
    return dict(name=name, kind=spec["kind"], spec=spec, tries=tries, history=[], status=FINISHED,
                result=dict(met=met, other_input=dict(input="planted", found=1, returns_the_other=True)))


def planted_pilot(name, spec, passes):
    """A finished pilot; passes: leg -> the steps at which it stays under the bar."""
    steps = sorted(set(spec["steps"]) | {k for v in passes.values() for k in v}, reverse=True)
    legs = [dict(row=q, step=k, E0=2.0, T0=0.0, drift=1e-6 if k in passes.get(q, ()) else 0.02, end="COMPLETE") for k in steps for q in spec["legs"]]
    return dict(name=name, kind="pilot", spec=spec, tries=1, history=[], status=FINISHED, result=dict(step=None, legs=legs, bar=PILOT_BAR))


def selftest(outer):
    """Tests on inputs that belong to no control and no row of the plan."""
    import subprocess

    global HERE
    heavy(outer.dir / "cache")
    root = outer.dir / "dev" / "selftest"
    if root.exists():
        shutil.rmtree(root)
    root.mkdir(parents=True)
    fails, count, t0 = [], [0], time.time()

    def ck(name, ok, note=""):
        count[0] += 1
        if not ok:
            fails.append(name)
        print(f"{'pass' if ok else 'FAIL'}  {name}  {note}", flush=True)

    def refused(fn):
        try:
            fn()
        except SystemExit:
            return True
        return False

    # ---- the solid angle
    rng = np.random.default_rng(65)
    a = 1.7
    pr, pz = rng.uniform(0.05, 4.0, 40), rng.uniform(-3.0, 3.0, 40)
    ph, wp = np.arange(400) * 2 * np.pi / 400, 2 * np.pi / 400
    s, ws = np.polynomial.legendre.leggauss(400)
    s, ws = 0.5 * a * (s + 1), 0.5 * a * ws
    keep = np.abs(pz) > 0.15
    ref = np.array([(ws[:, None] * wp * s[:, None] * zz / (rr ** 2 + s[:, None] ** 2 - 2 * rr * s[:, None] * np.cos(ph) + zz ** 2) ** 1.5).sum()
                    for rr, zz in zip(pr[keep], pz[keep])])
    err = np.abs(solid_angle(pr, pz, a)[keep] - ref).max()
    ck("solid angle against a quadrature over the disc", err < 1e-8, f"{err:.1e}")
    ck("another radius differs", np.abs(solid_angle(pr, pz, 1.8)[keep] - ref).max() > 1e-2)
    jump = float(solid_angle(0.6, 1e-9, a) - solid_angle(0.6, -1e-9, a))
    ck("it jumps by 4 pi across the disc and not outside", abs(jump - 4 * np.pi) < 1e-6 and abs(float(solid_angle(2.4, 1e-9, a))) < 1e-6)
    ck("on the cylinder of the ring it is the mean of its two sides",
       abs(float(solid_angle(a, 0.8, a)) - 0.5 * float(solid_angle(a - 1e-6, 0.8, a) + solid_angle(a + 1e-6, 0.8, a))) < 1e-6)

    # ---- the profile and the seed
    pf = stored_profile()
    ck("the stored K line: r_c of the record by the reader of M5.63", abs(pf.r_c - 0.4926) < 5e-5, f"{pf.r_c:.5f}")
    ck("its lengths stay ordered, meet at the core, and are continuous where the tail begins",
       (np.diff(pf.lam, axis=1) < 1e-12).all() and pf.lam[0, 0] - pf.lam[0, 1] < 1e-6
       and np.abs(pf(np.array([12.0])) - pf(np.array([12.0 + 1e-9]))).max() < 1e-9 and np.abs(pf(np.array([500.0]))[0] - pf.vac).max() < 1e-6)
    spec = dict(kind="row", family="driven", R0=2.3, H=4.8, h=0.4, t_end=1.0, delta=0.35, omega0=3.0, tilt=0.0, half_step=False, profile="toy",
                check_every=3, save_every=6, field_every=0.5)
    F, m, p, facts = row_start(spec)
    tp = toy_profile(0.35)
    lam = np.linalg.eigvalsh(Q.from6(m))[..., ::-1]
    X, Y, Z = np.meshgrid(F.x, F.x, F.x, indexing="ij")
    d = ring_distance(X, Y, Z, 2.3)[2]
    ck("the seed carries the lengths of the profile", np.abs(lam - tp(d)).max() < 1e-12)
    rd = read_field(m, F.x)
    w = rd["lines"][0]["whole"] if rd["lines"] else {}
    ck("toy ring: one line at its radius, whole number 0", len(rd["lines"]) == 1 and abs(rd["lines"][0]["radius"] - 2.3) < 0.2 and w["number"] == 0, str(w))
    op = read_field(D.ring_field(np.stack([X, Y, Z], -1), (0.07,), 2.3, delta=0.35), F.x)
    ck("toy ring opened from a hedgehog: whole number 1", op["lines"][0]["whole"]["number"] == 1)
    ck("a uniform field: no line", read_field(np.broadcast_to(np.array([1.0, 0, 0, 0.35, 0, 0]), F.shape6).copy(), F.x)["lines"] == [])

    # ---- energies, the drive, the turned seed
    f6 = np.zeros(F.shape6)
    e = F.static(m, f6)
    q = Q.Model(F.N, 4.8, delta=0.35, L1=L1).evaluate(m, 0.0, need_grad=False, need_I=False)
    ck("U2, U4, UV against the evaluator of M5.42", all(abs(e[k] / q[k] - 1) < 1e-12 for k in ("U2", "U4", "UV")))
    q3 = Q.Model(F.N, 4.8, delta=0.35, L1=0.3).evaluate(m, 0.0, need_grad=False, need_I=False)
    ck("L1 = 0.3 differs", abs(e["U2"] / q3["U2"] - 1) > 0.5)
    pr1 = drive_profile(F.x, 2.3, F.interior)
    fd = (turned_seed(m, 1e-5 * pr1) - turned_seed(m, -1e-5 * pr1)) / 2e-5
    ck("the rate Wt [G_z, M] is the derivative of the turn about z", np.abs(fd - driven_rate(m, pr1)).max() < 1e-8)
    ck("the drive is on one half of the ring and off the shell", pr1[~F.interior].max() == 0 and pr1[X > 1.5].max() > 0.8 and pr1[X < -1.5].max() < 0.05)
    tl = turned_seed(m, 0.1 * pr1)
    ck("the turned seed keeps the lengths and the shell, and moves the field",
       np.abs(np.linalg.eigvalsh(Q.from6(tl))[..., ::-1] - lam).max() < 1e-12 and (tl[~F.interior] == m[~F.interior]).all() and np.abs(tl - m).max() > 1e-2)

    # ---- the boxes, the event
    x15 = np.linspace(-10.8, 10.8, 55)
    tri = read_field(three_lines_m6(x15, toy_profile(DELTA), 2.2, 3.4, 1.6, [7.31, 0.17, 0.07]), x15)
    X3 = np.stack(np.meshgrid(x15, x15, x15, indexing="ij"), -1)

    def around(points, same):
        n_, g_ = D.director(D.uniaxial(D.pair_field(X3, *points, same=same)))
        return box_number(n_, g_, x15, np.array(points), np.zeros((0, 3)))

    pts = [[0.13, 0.09, 2.6], [0.13, 0.09, -2.6]]
    two, nul = around(pts, True), around(pts, False)
    v = event_verdict(tri, two)
    ck("CN3 states the number found on its other input", v["other_input"]["found"] == 1 and v["held_beside_the_two"] == [])
    # B2: toys of a third line inside the box
    hs = dict(H=12.0, h=0.4, delta=DELTA, R_pair=2.6, z_pair=4.1, R_neutral=1.8, c_neutral=[4.01, 0.17, 0.07], R_open=2.4, c_beside=[8.11, 0.17, 0.07], profile="toy")
    hr = held_reads(hs)
    hv = held_verdict(*hr)
    ck("CN3b on toys: a plain ring off the axis: 1, 1, 0, and 0 on the box, which holds it", hv["met"] and len(hv["held_beside_the_two"]) == 1 and is_split(hr[0]),
       f"{hv['numbers']} {hv['around_the_two']} holds {hv['held_beside_the_two']} radii {[round(r, 2) for r in hv['radii']]}")
    ck("its other input reads 1 on the box around both", hv["other_input"]["found"] == 1 and sorted(hv["other_input"]["numbers"]) == [0, 1], str(hv["other_input"]))
    rf = D.ring_field(X3, (0.07,), 2.4, axis_xy=CENTER[:2])
    far_ = lines_m6(x15, toy_profile(DELTA), ((2.4, 0.0, 1),), 1.8, [0.11, 0.17, 1e6])
    ck("one ring built as in CN3 has the long axis of ring_field of M5.46", (np.abs((D.director(far_)[0] * D.director(rf)[0]).sum(-1)) > 1 - 1e-9).all())
    o2 = json.loads(json.dumps(jsonable(hr[1])))
    o2["pairs"][0]["whole"]["number"] = 2
    p2 = dict(two, number=2)
    ck("B1, B2: another whole number than 1 on the other input is not met", not event_verdict(tri, p2)["met"] and not held_verdict(hr[0], o2)["met"])
    sm_ = json.loads(json.dumps(jsonable(hr[0])))
    for q_ in sm_["pairs"]:
        q_["whole"]["small_sets"] = 1
    ck("B2: with a set of fewer than 8 plaquettes in the box CN3b is not met and the read is no split", not held_verdict(sm_, hr[1])["met"] and not is_split(sm_))
    ck("CN3b is refused: the other input at 0, the third line outside the box, a line missing", not held_verdict(hr[0], tri)["met"]
       and not held_verdict(tri, hr[1])["met"] and not held_verdict(dict(hr[0], lines=hr[0]["lines"][:2]), hr[1])["met"])
    uni = np.broadcast_to(np.array([0.0, 0.0, 1.0]), X3.shape).copy()
    own = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    g = np.ones(X3.shape[:3])
    ck("another line under 1.5 from the box, or inside it: no number",
       all(box_number(uni, g, x15, own, np.array([c]))["number"] is None for c in ([3.5, 0, 0], [0.5, 0, 0])) and
       box_number(uni, g, x15, own, np.array([[4.6, 0, 0]]))["number"] == 0)
    ln = [np.array([[-3.0, 0, 0], [-2.6, 0, 0]]), np.array([[3.0, 0, 0], [2.6, 0, 0]]), np.array([[0.0, 1.2, 0], [0.4, 1.2, 0]])]
    b0 = box_of_two(uni, g, x15, ln, 0, 1)
    b2 = box_of_two(uni, g, x15, ln[:2] + [ln[2] + [0, 4.8, 0]], 0, 1)
    ck("the box of two grows to hold a line near its surface, and leaves a far one out", b0["holds"] == [2] and b0["hi"][1] >= 2.7 - 1e-9 and b0["number"] == 0
       and b2["holds"] == [] and b2["hi"][1] < 2.0, f"{b0['hi']} {b2['hi']}")
    sets_ = [np.array([[0.0, 0.4, 0.0]]), np.array([[0.0, -0.4, 0.2]]), np.array([[0.0, 8.0, 0.0]])]
    ck("the sets of fewer than 8 plaquettes are counted inside the box only", box_of_two(uni, g, x15, ln, 0, 1, sets_)["small_sets"] == 2 and b0["small_sets"] == 0)
    first = box_number(uni, g, x15, own, np.zeros((0, 3)))
    on = np.linalg.norm(X3 - np.array(first["hi"]), axis=-1) < 1e-6
    b1 = box_number(uni, np.where(on, 0.15, 1.0), x15, own, np.zeros((0, 3)))
    ck("a gap under 0.2 on the first box: enlarged by one spacing", first["enlarged"] == 0 and b1["enlarged"] == 1 and b1["number"] == 0
       and abs(b1["hi"][0] - first["hi"][0] - 0.4) < 1e-9)
    ck("a gap under 0.2 everywhere: no number after five enlargements", box_number(uni, 0.15 * g, x15, own, np.zeros((0, 3)))["number"] is None)
    ck("a box that leaves the grid: no number", box_number(uni, g, x15, own + 9.0, np.zeros((0, 3)))["number"] is None)
    ra = [planted_read(0.0, [0], [3.0]), planted_read(0.25, [0], [2.85]), planted_read(0.5, [0], [2.55])]
    rp = resolution_print(ra, 0.5, 0.3)
    ck("the resolution print", abs(rp[0]["spacings"] - 0.5 * 0.8 / 0.3) < 1e-9 and rp[1]["spacings"] is None)

    # ---- the machinery on toy items: the stops, the resume identity, a fault
    spec = dict(spec, leg="TD")
    row = dict(spec, omega0=0.0, family="rest", R0=2.1, leg="TR")
    toy = dict(items=dict(PILOT=dict(kind="pilot", H=4.8, h=0.4, legs=["TR", "TD"], t_end=0.4, steps=[0.1, 0.04, 0.02], bar=2e-4),
                          TR=row, TD=spec, TX=dict(row, h=0.37)))

    class Power:
        def __init__(self, at):
            self.at, self.k = at, 0

        def wrap_up(self):
            self.k += 1
            return self.k == self.at

    def folder(name, cap=1e9, table=toy):
        t = root / name / "n"
        t.mkdir(parents=True)
        (root / name / "cap_epoch.txt").write_text(f"{time.time() + cap}\n")
        write_json(t / "toy_items.json", table)
        return t

    A = Run(folder("a"), Power(-1))
    ck("--next opens with the pilot alone", [q["name"] for q in next_items(A)["ready"]] == ["PILOT"])
    ck("a row before the pilot is refused", run_one(A, "TR") == 4 and not A.item_file("TR").exists())
    ck("the pilot ends", run_one(A, "PILOT") == 0)
    pl = A.item("PILOT")["result"]
    by = {q: {z["step"]: z["drift"] for z in pl["legs"] if z["row"] == q} for q in ("TR", "TD")}
    want = {q: max((k for k, z in v_.items() if z != "inf" and z < 2e-4), default=None) for q, v_ in by.items()}
    ck("a pilot runs every leg at every step, and each family reads its own leg", all(set(v_) == {0.1, 0.04, 0.02} for v_ in by.values())
       and {q: leg_record(A, q)["step"] for q in by} == want, str(by))
    P = Run(folder("p"), Power(-1))
    P.items["PILOT"]["bar"] = 1e-13
    run_one(P, "PILOT")
    nx = next_items(P)
    ck("no leg passes: no row runs, each with its reason, no mark, nothing blocked, the part is done", nx["blocked"] is None and P.marks() == [] and nx["ready"] == []
       and set(nx["not_run"]) == {"TR", "TD", "TX"} and nx["not_run"]["TR"].startswith("not run: its leg passed at no step (") and nx["done"] and run_one(P, "TR") == 4)

    def with_pilot(name, step=0.02, cap=1e9):
        t = folder(name, cap)
        write_json(t / "items" / "PILOT.json", dict(planted_pilot("PILOT", toy["items"]["PILOT"], dict(TR=[step], TD=[step])), identity=identity(HERE)[0]))
        return t

    A2, B = Run(with_pilot("a2"), Power(-1)), Run(with_pilot("b"), Power(4))
    ck("an uninterrupted toy row ends", run_one(A2, "TD") == 0 and A2.item("TD")["status"] == FINISHED)
    ck("a power warning stops the row with its state saved", run_one(B, "TD") == 0 and B.item("TD")["status"] == "ups"
       and (B.dir / "states" / "TD" / "TD.state.npz").exists())
    ck("--next lists it as halted, not as ready or done", "TD" in next_items(B)["halted"] and "TD" not in [q["name"] for q in next_items(B)["ready"]] and not next_items(B)["done"])
    ck("the same command ends it", run_one(B, "TD") == 0 and B.item("TD")["status"] == FINISHED and B.item("TD")["result"]["resumed_at"] == [9])

    def arrays(r):
        fo = r.dir / "states" / "TD"
        out_ = {}
        for f_ in sorted(fo.glob("*.npz")):
            z_ = np.load(f_, allow_pickle=False)
            out_.update({f"{f_.name}/{k_}": z_[k_] for k_ in z_.files if k_ != "columns"})
        return out_

    ua, ub = arrays(A2), arrays(B)
    ck("resume identity: every field, momentum and energy to the last bit", ua.keys() == ub.keys() and len(ua) >= 8 and all((ua[k] == ub[k]).all() for k in ua))
    ck("resume identity: every read", A2.item("TD")["result"]["reads"] == B.item("TD")["result"]["reads"])
    R1 = A2.item("TD")["result"]
    ck("the reads sit at every 0.25 and the energy put in is T(0)", [q["t"] for q in R1["reads"]] == [0, 0.25, 0.5, 0.75, 1.0] and R1["energy_put_in"] == R1["T0"] > 0)
    ck("the finished command does nothing more", run_one(A2, "TD") == 0 and A2.item("TD")["result"] == R1)
    H1, H2 = Run(with_pilot("h1", 0.02), Power(-1)), Run(with_pilot("h2", 0.01), Power(-1))
    fields = []
    for r in (H1, H2):
        r.items["TR"]["t_end"] = 0.5
        got = []
        spec_ = r.items["TR"]
        F_, m_, p_, _ = row_start(spec_)
        ev = Evolution(r, r.dir / "states" / "X", "X", F_, m_, p_, row_step(r, "TR")["dt"], 0.5, read=lambda t, z: got.append(z.copy()) or {})
        en = ev.go()
        fields.append((got, en))
    dm = np.abs(fields[0][0][1] - fields[1][0][1]).max()
    mv = np.abs(fields[1][0][1] - fields[1][0][0]).max()
    ck("a read between two steps agrees with a read on a step", len(fields[0][0]) == 3 and dm < 2e-3 * mv, f"{dm:.1e} of a motion of {mv:.1e}")
    ck("the drift falls with the step", drift_of(fields[1][1]) * 8 < drift_of(fields[0][1]), f"{drift_of(fields[0][1]):.1e} {drift_of(fields[1][1]):.1e}")
    Wl = Run(with_pilot("w", cap=-1), Power(-1))
    ck("past the cap: status wall, exit 0", run_one(Wl, "TR") == 0 and Wl.item("TR")["status"] == "wall")
    Bs = with_pilot("s")
    (Bs.parent / "STOP").write_text("")
    cmd = [sys.executable, "-I", "-B", str(Path(__file__).resolve()), "--run-dir", str(Bs)]
    rc = subprocess.run(cmd + ["--one", "TR"], capture_output=True, text=True)
    ck("the command line with STOP present: status stop, exit 0", rc.returncode == 0 and Run(Bs).item("TR")["status"] == "stop", rc.stderr[-200:])
    ck("a halted row is not read", "TR" in reads_all(Run(Bs))["not_read"])
    nx = json.loads(subprocess.run(cmd + ["--next"], capture_output=True, text=True).stdout)
    ck("--next on the command line is one JSON object with its keys", {"ready", "running_ok", "done", "blocked"} <= set(nx))
    (Bs.parent / "STOP").unlink()
    rc = subprocess.run(cmd + ["--one", "TX"], capture_output=True, text=True)
    Rs = Run(Bs)
    ck("a fault: exit 3, the traceback, the mark, nothing more is launched", rc.returncode == 3 and "Traceback" in Rs.item("TX")["traceback"]
       and next_items(Rs)["blocked"] == "CODE_FAULT: TX" and next_items(Rs)["ready"] == [], str(rc.returncode))
    Rs.unmark("CODE_FAULT")
    ck("a faulted item blocks and is not done, also without the mark", next_items(Rs)["blocked"] == "CODE_FAULT: TX" and not next_items(Rs)["done"])
    lk = Run(with_pilot("l"), Power(-1))
    lk.lock_file("TR").parent.mkdir(parents=True)
    lk.lock_file("TR").write_text(str(os.getpid()))
    ck("an item that runs is not started twice, and --next does not list it", run_one(lk, "TR") == 4 and lk.lock_file("TR").exists()
       and "TR" not in [q["name"] for q in next_items(lk)["ready"]] and "TD" in [q["name"] for q in next_items(lk)["ready"]] and not next_items(lk)["done"])
    lk.lock_file("TR").write_text("1")
    ck("a lock left by a process that is not this script does not hold it", "TR" in [q["name"] for q in next_items(lk)["ready"]] and lk.lock("TR"))

    # ---- the identity of the scripts
    J = Run(with_pilot("j"), Power(4))
    run_one(J, "TD")
    names_ = {f_: sha256(f_) for f_ in J.dir.rglob("*") if f_.is_file() and "cache" not in f_.parts}
    z_ = np.load(J.dir / "states" / "TD" / "TD.state.npz", allow_pickle=False)
    ck("the identity is in the item and in its state", J.item("TD")["identity"] == J.ident == str(z_["identity"]))
    J.ident, J.power = "another", Power(-1)
    p1 = J.raw_item("PILOT")
    write_json(J.item_file("PILOT"), dict(p1, identity="another"))
    names_[J.item_file("PILOT")] = sha256(J.item_file("PILOT"))
    rc1 = run_one(J, "TD")
    keep_ = dict(names_)
    ck("an item of another identity is not continued and nothing changes", rc1 == 4 and all(sha256(f_) == h_ for f_, h_ in keep_.items()))
    hd = J.item_file("TD").read_text()
    J.item_file("TD").unlink()
    ck("a state of another identity alone is refused as well", run_one(J, "TD") == 4 and not J.item_file("TD").exists())
    J.item_file("TD").write_text(hd)
    write_json(J.item_file("PILOT"), p1)
    nx = next_items(J)
    ck("items of another identity open nothing and are named", nx["ready"] == [] and not nx["done"] and set(nx["other_identity"]) == {"PILOT", "TD"} and nx["blocked"].startswith("OTHER_IDENTITY"))
    ck("--reads names them as not read, with the reason", "another identity" in reads_all(J)["not_read"]["PILOT"] and json.loads((J.dir / "summary.json").read_text())["identity"] == "another")

    D1 = Run(with_pilot("d1"), Power(4))
    run_one(D1, "TD")
    write_json(D1.item_file("PILOT"), dict(planted_pilot("PILOT", D1.items["PILOT"], dict(TR=[0.02], TD=[0.01])), identity=D1.ident))
    before_ = D1.item_file("TD").read_text()
    ck("a state saved at another step than the family's is refused, nothing changed", run_one(D1, "TD") == 4 and D1.item_file("TD").read_text() == before_)
    write_json(D1.item_file("TD"), dict(planted_row(D1.items["TD"], lambda t: ([0], [2.3], 0)), identity=D1.ident))
    ok_ = run_one(D1, "TD") == 0 and "TD" in reads_all(D1)["rows"]
    write_json(D1.item_file("PILOT"), dict(planted_pilot("PILOT", D1.items["PILOT"], dict(TR=[0.02], TD=[0.02])), identity=D1.ident))
    ck("a finished row at the family's step is read; at another step it is refused and not read", ok_ and run_one(D1, "TD") == 4 and "it ran at the step 0.01" in reads_all(D1)["not_read"]["TD"])

    qi = dict(kind="control", what="quiet", H=3.2, h=0.4, t_end=0.4, delta=0.35, blend=0.9, bar=0.02, profile="toy", leg="TR", check_every=4)
    C1 = Run(folder("c1", table=dict(items=dict(toy["items"], CN2=qi))), Power(4))

    def pilot_at(step):
        write_json(C1.item_file("PILOT"), dict(planted_pilot("PILOT", C1.items["PILOT"], dict(TR=[step], TD=[step])), identity=C1.ident))

    def tree():
        return {f_: sha256(f_) for f_ in C1.dir.rglob("*") if f_.is_file() and "cache" not in f_.parts}

    pilot_at(0.02)
    run_one(C1, "CN2")
    pilot_at(0.01)
    t1 = tree()
    ck("CN2 stopped inside a part, the pilot record at another step: refused, nothing changed", C1.item("CN2")["status"] == "ups" and run_one(C1, "CN2") == 4 and tree() == t1)
    pilot_at(0.02)
    C1.power = Power(8)
    run_one(C1, "CN2")
    parts_ = sorted(f_.name for f_ in (C1.dir / "states" / "CN2").glob("*.done.json"))
    for f_ in (C1.dir / "states" / "CN2").glob("*.state.npz"):
        f_.unlink()
    pilot_at(0.01)
    t1 = tree()
    ck("a stored part of CN2 at another step, alone: refused, nothing changed", parts_ == ["built.done.json"] and run_one(C1, "CN2") == 4 and tree() == t1, str(parts_))
    pilot_at(0.02)
    C1.power = Power(-1)
    ck("at the step of the record CN2 ends", run_one(C1, "CN2") == 0 and C1.item("CN2")["result"]["step"] == 0.02 and C1.finished("CN2") is not None)
    write_json(C1.item_file("CN2"), dict(C1.raw_item("CN2"), result=dict(C1.raw_item("CN2")["result"], met=True)))
    s1, o1 = control_state(C1, "CN2"), {q["name"] for q in next_items(C1)["ready"]}
    pilot_at(0.01)
    nx, t1 = next_items(C1), tree()
    ck("a finished CN2 at another step: refused by --one also with a further try, not met in --next, which says so, and not read", s1 == "met" and "TR" in o1
       and control_state(C1, "CN2") == "another step" and nx["ready"] == [] and not nx["done"] and nx["blocked"].startswith("ANOTHER_STEP: CN2: it ran at the step 0.02")
       and run_one(C1, "CN2") == 4 and run_one(C1, "CN2", 2) == 4 and run_one(C1, "TR") == 4 and tree() == t1
       and "it ran at the step 0.02" in reads_all(C1)["not_read"]["CN2"] and "CN2" not in reads_all(C1)["controls"], str(nx["blocked"]))

    Bl = Run(with_pilot("blow", step=0.25), Power(-1))
    Bl.items["TR"]["t_end"] = 10.0
    ck("a step far too large: the row ends NOT FINITE, without a fault and without a word", run_one(Bl, "TR") == 0 and Bl.item("TR")["result"]["end"] != "COMPLETE"
       and row_facts(Bl.item("TR"))["word"] is None, Bl.item("TR")["result"]["end"] if Bl.finished("TR") else "")

    y1, y2, y3 = "a" * 64, "b" * 64, "c" * 64
    Y = Run(with_pilot("y"), Power(-1))
    Y.ident = y2
    write_json(Y.item_file("PILOT"), dict(Y.raw_item("PILOT"), identity=y1))
    pr_ = planted_row(Y.items["TD"], lambda t: ([0], [2.3], 0))
    pr_["result"]["step"] = 0.02
    write_json(Y.item_file("TD"), dict(pr_, identity=y1))
    ready_ = lambda: [q["name"] for q in next_items(Y)["ready"]]
    ck("an earlier identity is not accepted without the file", ready_() == [] and set(next_items(Y)["other_identity"]) == {"PILOT", "TD"} and "TD" not in reads_all(Y)["rows"])
    (Y.dir / "IDENTITIES_ACCEPTED").write_text(f"{y3}  another one\nnot-a-hash {y1}\n")
    ck("nor with a file that lists another", ready_() == [])
    (Y.dir / "IDENTITIES_ACCEPTED").write_text(f"{y3}  another one\n{y1}  the reason\n")
    ck("listed there, its finished items count in --next and in --reads, and the summary names them", "TR" in ready_() and next_items(Y)["other_identity"] == []
       and "TD" in reads_all(Y)["rows"] and reads_all(Y)["items_of_an_accepted_earlier_identity"] == {"PILOT": y1, "TD": y1} and run_one(Y, "TD") == 0)
    write_json(Y.item_file("TD"), dict(status="stop", tries=1, identity=y1))
    ck("an unfinished item of an accepted identity is still not continued", run_one(Y, "TD") == 4 and next_items(Y)["other_identity"] == ["TD"])

    # ---- the frozen folder
    fz = root / "fz" / "n"
    fz.mkdir(parents=True)
    r0 = subprocess.run([sys.executable, "-I", "-B", str(Path(__file__).resolve()), "--run-dir", str(fz), "--freeze"], capture_output=True, text=True)
    fs = fz / "scripts_frozen"
    cmd = [sys.executable, "-I", "-B", str(fs / Path(__file__).name), "--run-dir", str(fz), "--next"]
    r1 = subprocess.run(cmd, capture_output=True, text=True)
    with open(fs / "m5_47_evolve.py", "a") as fh:
        fh.write("# changed\n")
    r2 = subprocess.run(cmd, capture_output=True, text=True)
    names = sorted(q_.name for q_ in fs.glob("*.py"))
    fcmd = [sys.executable, "-I", "-B", str(Path(__file__).resolve()), "--run-dir", str(fz), "--freeze"]
    subprocess.run(fcmd, capture_output=True, text=True)
    (fz / "items").mkdir()
    (fz / "items" / "CN4.json").write_text("{}")
    (fz / "NO_ROWS_PILOT").write_text("the old mark")
    r3 = subprocess.run(fcmd, capture_output=True, text=True)
    shutil.copytree(fs, fz / "scripts_frozen_v1")
    kept_mark = (fz / "NO_ROWS_PILOT").exists()
    r4 = subprocess.run(fcmd, capture_output=True, text=True)
    ck("a second freeze needs a kept copy of the first; it renames the superseded mark", r3.returncode != 0 and kept_mark and r4.returncode == 0
       and not (fz / "NO_ROWS_PILOT").exists() and (fz / "NO_ROWS_PILOT.superseded_by_amendment_3").exists() and Run(fz).marks() == [], r3.stderr[-90:] + r4.stderr[-90:])
    ck("--freeze copies the script and its imports; the copy answers --next; a changed import is refused", r0.returncode == 0 and r1.returncode == 0
       and len(json.loads(r1.stdout)["ready"]) == 7 and r2.returncode != 0 and "changed" in r2.stderr, f"{len(names)} files")
    fr = root / "f" / "n"
    fr.mkdir(parents=True)
    ck("a run folder without frozen scripts is refused", refused(Run(fr).require_frozen))
    (fr / "scripts_frozen").mkdir()
    (fr / "scripts_frozen" / "one.py").write_text("a = 1\n")
    (fr / "scripts_frozen" / "IDENTITY").write_text(identity(fr / "scripts_frozen")[0] + "\n")
    ck("a script outside the frozen folder is refused", refused(Run(fr).require_frozen))
    here = HERE
    HERE = (fr / "scripts_frozen").resolve()
    ok1 = not refused(Run(fr).require_frozen)
    (fr / "scripts_frozen" / "one.py").write_text("a = 2\n")
    ok2 = refused(Run(fr).require_frozen)
    HERE = here
    ck("the frozen folder is accepted, and refused once a file changed", ok1 and ok2)

    # ---- the vacuum job and the quiet line on toys
    V1 = Run(folder("v", table=dict(items={})), Power(-1))
    vs = dict(vacuum=dict(kind="vacuum", hb=5.0, N=21, v=1.0, amp=1e-5, dt=0.02, seed=99), vacuum_length=16.0)
    vj = vacuum_job(V1, "TV", vs)
    ck("a toy vacuum job: the branches of the read of M5.47", vj["worst_rel"] < 0.05 and abs(vj["read_masses"][4] / vj["masses"][4] - 1) < 0.05, f"{vj['worst_rel']:.2e}")
    qs = dict(H=3.2, h=0.4, t_end=0.4, delta=0.35, blend=0.9, profile="toy")
    ql = quiet_leg(V1, "TQ", qs, "built", 0.02)
    ck("a toy straight line: T per length read on the whole box and on its middle half", ql["complete"] and 0 < ql["whole"] and 0 < ql["middle"] < 1, f"{ql['whole']:.3f} {ql['middle']:.3f}")
    V2 = Run(folder("v2", table=dict(items={})), Power(3))
    try:
        quiet_leg(V2, "TQ", dict(qs, check_every=4), "built", 0.02)
        halted = False
    except Halt as h_:
        halted = h_.why == "ups"
    V2.power = Power(-1)
    ck("the toy line resumed gives the same numbers to the last bit", halted and quiet_leg(V2, "TQ", dict(qs, check_every=4), "built", 0.02) == ql)
    sl = straight_line_m6(np.linspace(-3.2, 3.2, 17), 0.35, blend=0.9)
    fq = np.zeros((17,) * 3 + (6,))
    F17 = E.Field(17, 3.2, delta=0.35, L1=L1)
    ck("a line along x: its energy per length is one plane's", abs(F17.static(sl, fq)["U"] / 6.4 - F17.static(np.ascontiguousarray(sl), fq)["U"] / (16 * 0.4)) < 1e-12
       and np.abs(sl - sl[:1]).max() == 0)

    # ---- the verdicts of the controls on planted numbers
    fine = dict(drift=2.189e-8, drift_over_T0=8.018e-8)
    crs = dict(drift=6.594e-7, drift_over_T0=2.4154e-6)
    vac = dict(worst_rel=2e-4, worst_rel_per_direction=[])
    ck("CN1 met on the recorded numbers, not on the others", cn1_verdict([fine, crs], vac)["met"] and cn1_verdict([fine, crs], vac)["other_input"]["returns_the_other"]
       and not cn1_verdict([crs, crs], vac)["met"] and not cn1_verdict([fine, dict(crs, drift=7e-7)], vac)["met"] and not cn1_verdict([fine, crs], dict(vac, worst_rel=0.02))["met"])
    lo, hi = dict(whole=0.01, middle=0.015, complete=True), dict(whole=0.3, middle=0.4, complete=True)
    ck("CN2 under and over 2 percent", cn2_verdict(lo, hi, 0.02)["met"] and not cn2_verdict(dict(lo, middle=0.021), hi, 0.02)["met"]
       and not cn2_verdict(lo, lo, 0.02)["met"] and not cn2_verdict(dict(lo, complete=False), hi, 0.02)["met"])
    ck("CN4 on toys", seed_verdict(rd, op, 2.3, 0.4, 4.8, 0.2)["met"] and not seed_verdict(rd, op, 2.3, 0.4, 4.8, 3.0)["met"]
       and not seed_verdict(rd, op, 2.9, 0.4, 4.8, 0.2)["met"] and not seed_verdict(op, op, 2.3, 0.4, 4.8, 0.2)["met"] and not seed_verdict(rd, rd, 2.3, 0.4, 4.8, 0.2)["met"])

    # ---- --next on planted item files of the plan's table
    N = Run(folder("n", table=dict(plan_table=True)), Power(-1))
    T = N.items

    def put(name, d_):
        if name == "CN2" and "step" not in d_["result"]:
            d_["result"]["step"] = row_step(N, "CN2")["dt"] or 0.02
        write_json(N.item_file(name), dict(d_, identity=N.ident))
        write_json(N.try_file(name), dict(tries=d_["tries"], history=[]))

    def ready():
        return {q["name"] for q in next_items(N)["ready"]}

    new = {"PILOT-ND2", "PILOT-ND4"}

    def pilots(rest_=(0.02, 0.01, 0.005), nd2=(0.01, 0.005), nd4=(0.01, 0.005), nd8=()):
        put("PILOT", planted_pilot("PILOT", T["PILOT"], {"NR-30": rest_, "ND-8": nd8}))
        for w_, z_ in ((2, nd2), (4, nd4)):
            if z_ is None:
                N.item_file(f"PILOT-ND{w_}").unlink(missing_ok=True)
            else:
                put(f"PILOT-ND{w_}", planted_pilot(f"PILOT-ND{w_}", T[f"PILOT-ND{w_}"], {f"ND-{w_}": z_}))

    def steps_():
        return {n_: (row_step(N, n_)["dt"] if row_step(N, n_)["state"] == "runs" else row_step(N, n_)["state"]) for n_, z_ in T.items() if "leg" in z_}

    ck("first the controls CN1, CN3, CN3b, CN4 and the three pilots", ready() == {"CN1", "CN3", "CN3b", "CN4", "PILOT"} | new)
    ck("a row alone on the command line is refused: exit 4, no item file", run_one(N, "NR-30") == 4 and not N.item_file("NR-30").exists() and run_one(N, "CN2") == 4)
    pilots(nd2=None, nd4=None)
    N.mark("NO_ROWS_PILOT", "the old mark")
    nx = next_items(N)
    ck("the first pilot opens CN2, not a row; ND-8 is not run, with its numbers; the old mark is not read", ready() == {"CN1", "CN2", "CN3", "CN3b", "CN4"} | new
       and nx["blocked"] is None and set(nx["not_run"]) == {"ND-8"} and nx["not_run"]["ND-8"] == "not run: its leg passed at no step (0.02 at 0.02, 0.02 at 0.01, 0.02 at 0.005; the bar 0.0002)"
       and run_one(N, "ND-8") == 4 and "not run" in [ln for ln in status_table(N).splitlines() if ln.startswith("ND-8 ")][0], nx["not_run"].get("ND-8", ""))
    N.unmark("NO_ROWS_PILOT")
    for c in ("CN1", "CN2", "CN3b", "CN4"):
        put(c, planted_control(c, T[c], True))
    rest = {n for n, z in T.items() if z.get("family") == "rest"}
    drv = {n for n, z in T.items() if z.get("family") == "driven"}
    ck("CN1, CN2, CN4 open the rows at rest; the driven rows wait for their legs", ready() == rest | {"CN3"} | new and len(rest) == 6 and len(drv) == 6)
    pilots(nd2=None)
    put("CN3", planted_control("CN3", T["CN3"], True))
    ck("the leg of ND-4 opens ND-4 and its repeats, not ND-2", ready() == rest | {"ND-4", "ND-4-B", "ND-4-D", "ND-4-F", "PILOT-ND2"})
    pilots(nd4=None)
    ck("ND-2 waits for the leg of ND-4 as well", ready() == rest | {"PILOT-ND4"})
    N.item_file("CN3").unlink()
    pilots()
    drv -= {"ND-8"}
    ck("the driven rows wait for CN3", ready() == rest | {"CN3"})
    S5, S1, S2 = (0.005,), (0.01, 0.005), (0.02, 0.01, 0.005)
    fam = {"NR-30": 0.02, "NR-30-B": 0.02, "NR-30-F": 0.02, "NR-30-L": 0.02, "NR-45": 0.02, "CN2": 0.02, "NR-30-D": 0.01}
    pilots(nd2=S2, nd4=S1)
    z1 = steps_()
    ck("the steps: at rest from the leg NR-30, half of it on NR-30-D; ND-4 its own, half on ND-4-D; ND-2 the smaller", all(z1[k_] == q_ for k_, q_ in fam.items())
       and z1["ND-4"] == z1["ND-4-B"] == z1["ND-4-F"] == 0.01 and z1["ND-4-D"] == 0.005 and z1["ND-2"] == 0.01 and z1["ND-8"] == "not run", str(z1))
    pilots(rest_=S5, nd2=S5, nd4=S2)
    z2 = steps_()
    ck("a leg that passes at the smallest step only", z2["NR-45"] == z2["CN2"] == 0.005 and z2["NR-30-D"] == 0.0025 and z2["ND-2"] == 0.005 and z2["ND-4"] == 0.02 and z2["ND-4-D"] == 0.01)
    pilots(nd2=S1, nd4=())
    z3, nx = steps_(), next_items(N)
    ck("ND-4 passes at none: ND-4 and its three repeats do not run, ND-2 runs at its own step", z3["ND-2"] == 0.01 and nx["blocked"] is None
       and set(nx["not_run"]) == {"ND-4", "ND-4-B", "ND-4-D", "ND-4-F", "ND-8"} and nx["not_run"]["ND-4-B"].startswith("not run: the leg ND-4 passed at no step"))
    put("CN3", planted_control("CN3", T["CN3"], True))
    ck("and then only ND-2 is ready of the driven rows", ready() == rest | {"ND-2"} and run_one(N, "ND-4-D") == 4)
    pilots(nd2=(), nd4=S1)
    ck("ND-2 passes at none: it does not run, ND-4 does", ready() == rest | {"ND-4", "ND-4-B", "ND-4-D", "ND-4-F"} and set(next_items(N)["not_run"]) == {"ND-2", "ND-8"})
    pilots(rest_=())
    N.item_file("CN2").unlink()
    nx = next_items(N)
    ck("the leg at rest passes at none: neither its rows nor CN2 run, nor the driven rows that wait for CN2", nx["ready"] == [] and nx["done"] and nx["blocked"] is None
       and set(nx["not_run"]) == rest | drv | {"CN2", "ND-8"} and nx["not_run"]["ND-4"] == "not run: CN2 does not run")
    put("CN2", planted_control("CN2", T["CN2"], True))
    pilots(nd8=S5)
    ck("a planted leg of ND-8 that passes would give that family its step: no name is a constant", steps_()["ND-8"] == 0.005)
    g_ = N.raw_item("PILOT")
    g_["result"]["legs"] = [q_ for q_ in g_["result"]["legs"] if q_["step"] != 0.005]
    put("PILOT", g_)
    ck("a pilot item that lacks one of the three steps is not a finished leg: its families wait", steps_()["NR-30"] == steps_()["ND-8"] == "waits")
    pilots()
    put("CN3", planted_control("CN3", T["CN3"], False))
    nx = next_items(N)
    ck("CN3 not met: the driven rows are held, the rows at rest go on", {q["name"] for q in nx["ready"]} == rest and nx["blocked"] == "CHECKS_NOT_MET_CN3" and not nx["done"]
       and run_one(N, "ND-4") == 4 and not N.item_file("ND-4").exists())
    put("CN3", planted_control("CN3", T["CN3"], False, tries=3))
    ck("after three tries they run, without a word", ready() == rest | drv)
    put("CN3", planted_control("CN3", T["CN3"], True))
    N.item_file("CN3b").unlink()
    ck("CN3b not finished: the driven rows wait", ready() == rest | {"CN3b"} and run_one(N, "ND-2") == 4)
    put("CN3b", planted_control("CN3b", T["CN3b"], True))
    c1 = {q["name"]: q["cost"] for q in next_items(N)["ready"]}
    ck("costs follow the step each item takes, the half-step rows double", c1["NR-45"] == 4 * 101 ** 3 * 750 and c1["NR-30-D"] == 4 * 81 ** 3 * 1200 and c1["ND-4"] == 4 * 101 ** 3 * 1500 and c1["ND-4-D"] == 2 * c1["ND-4"] and item_cost("ND-4", T) == 2 * c1["ND-4"])
    ck("the largest first", [q["cost"] for q in next_items(N)["ready"]] == sorted(c1.values(), reverse=True))
    (N.dir / "cuts.txt").write_text("ND-2  # cut\n")
    ck("a cut row is not launched", ready() == rest | drv - {"ND-2"})
    put("CN2", planted_control("CN2", T["CN2"], False))
    ck("CN2 not met: every row is held", ready() == set() and next_items(N)["blocked"] == "CHECKS_NOT_MET_CN2" and not next_items(N)["done"]
       and run_one(N, "NR-30") == 4)
    put("CN2", planted_control("CN2", T["CN2"], False, tries=3))
    ck("CN2 not met in three tries: no row, at rest or driven, the part is done", (N.dir / "NO_ROWS_CN2").exists() is False and next_items(N)["done"] and next_items(N)["blocked"] == "NO_ROWS_CN2" and ready() == set())
    ck("a fourth try, a skipped try, a try of a met control: refused", run_one(N, "CN2", 4) == 4 and run_one(N, "CN1", 2) == 4 and run_one(N, "CN1", 3) == 4)
    sm = reads_all(N)
    md = (N.dir / "summary.md").read_text().split("## Rows that did not run")[1].split("## Words")[0]
    ck("CN2 not met in three tries: every row is listed as not run with the reason, ND-8 with its own", set(sm["not_run"]) == rest | drv | {"ND-8"}
       and all(f"- {n_}: not run: CN2 is not met in three tries, so no row of part N runs (P11)" in md for n_ in rest | drv) and "- ND-8: not run: its leg passed at no step (" in md
       and "missing" not in [sm["not_read"][n_] for n_ in rest | drv])
    N.unmark("NO_ROWS_CN2")
    put("CN2", planted_control("CN2", T["CN2"], True))

    # the count of tries survives a try that is killed at any point
    K = Run(folder("k", table=dict(items=dict(CX=dict(T["CN4"], H=6.0, h=0.4, R0=2.4, inside=0.1, delta=0.35, profile="toy")))), Power(-1))
    write_json(K.item_file("CX"), dict(planted_control("CX", K.items["CX"], False, 2), identity=K.ident))
    write_json(K.try_file("CX"), dict(tries=2, history=[dict(try_=1)]))
    (K.dir / "states" / "CX").mkdir(parents=True)
    (K.dir / "states" / "CX" / "old").write_text("old")
    K.lock_file("CX").parent.mkdir(parents=True)
    K.lock_file("CX").write_text(str(os.getpid()))
    ck("the lock is checked before anything of a try is moved", run_one(K, "CX", 3) == 4 and K.raw_item("CX")["tries"] == 2 and K.try_count("CX")["tries"] == 2)
    K.lock_file("CX").unlink()
    write_json(K.try_file("CX"), dict(tries=3, history=[dict(try_=1), dict(try_=2)]))    # killed right after the count was written
    ck("a killed try 3 is still try 3: listed again, its earlier files not counted", K.item("CX") is None and [q["name"] for q in next_items(K)["ready"]] == ["CX"])
    rc = run_one(K, "CX")
    d_ = K.item("CX")
    ck("it ends as try 3 with its history, the earlier files kept aside", rc == 0 and d_["tries"] == 3 and len(d_["history"]) == 2 and d_["result"]["met"]
       and (K.dir / "states" / "CX_try2" / "old").exists() and (K.dir / "earlier_tries" / "CX_try2.json").exists() and run_one(K, "CX", 4) == 4)
    write_json(K.item_file("CX"), dict(planted_control("CX", K.items["CX"], False), identity=K.ident))
    K.try_file("CX").unlink()
    ck("--try 2 after a control not met runs and counts", run_one(K, "CX", 2) == 0 and K.item("CX")["tries"] == 2 and K.try_count("CX")["tries"] == 2 and len(K.item("CX")["history"]) == 1)

    # ---- the words on planted rows
    def alive(r):
        return lambda t: ([0], [r], 0)

    def dies(tg, r=3.0):
        return lambda t: (([0], [r], 0) if t < tg else ([], [], 0))

    def three(t1, t2, nums=(1, 0, 1), pair=0):
        return lambda t: ((list(nums), [2.0, 2.0, 2.0], pair) if t1 <= t <= t2 else ([0], [4.0], 0))

    def table(ch, ctl=None, drift=None):
        """Every row planted by the choice ch: base name -> function of time; repeats follow their row unless named."""
        rows_ = {}
        for n_ in rest | drv | {"ND-8"}:   # the rule on every driven strength, also the one that does not run
            at = ch.get(n_) or ch.get(n_.rsplit("-", 1)[0] if n_.count("-") == 2 else n_)
            if at is None:
                continue
            dr = (drift or {}).get(n_, 1e-6 if n_.endswith("-D") else 1e-5)
            rows_[n_] = row_facts(planted_row(T[n_], at, drift=dr))
        return all_words(rows_, dict(dict(CN1=True, CN2=True, CN3=True, CN3b=True, CN4=True), **(ctl or {})))

    def rw(z):
        return z["words"]["NR-30, NR-45"]["word"]

    def dw(z, n_="ND-4"):
        return z["words"][n_]["word"]

    gone = {"NR-30": dies(6.0), "NR-45": dies(9.0)}
    ck("GONE", rw(table(gone)) == GONE)
    ck("GONE at 3 R0 exactly, GONE LATE one read later", rw(table({"NR-30": dies(9.0), "NR-45": dies(13.5)})) == GONE and rw(table({"NR-30": dies(6.0), "NR-45": dies(13.75)})) == GONE_LATE)
    ck("STAYS on either row", rw(table({"NR-30": dies(6.0), "NR-45": alive(2.25)})) == STAYS and rw(table({"NR-30": alive(1.5), "NR-45": dies(9.0)})) == STAYS)
    ck("no word: a line under R0 / 2 is left", rw(table({"NR-30": dies(6.0), "NR-45": alive(2.2)})) is None)
    back = {"NR-30": lambda t: (([], [], 0) if 5.0 <= t < 10.0 else ([0], [2.0], 0)), "NR-45": dies(9.0)}
    ck("a line that comes back is not gone", rw(table(back)) == STAYS)
    ck("no word when the energy left 1e-3", rw(table(gone, drift={"NR-45": 1.1e-3})) is None)
    ck("no word for want of CN1, CN2 or CN4; CN3 is not needed", all(rw(table(gone, {c: False})) is None for c in ("CN1", "CN2", "CN4")) and rw(table(gone, dict(CN3=False))) == GONE)
    ck("CN5: t_g within 0.25, the drift 8 times smaller", rw(table(dict(gone, **{"NR-30-D": dies(6.25)}))) == GONE and rw(table(dict(gone, **{"NR-30-D": dies(6.5)}))) is None
       and rw(table(gone, drift={"NR-30-D": 1.3e-6})) is None)
    ck("CN6, CN7: t_g within 0.5, the same word", all(rw(table(dict(gone, **{r_: dies(6.5)}))) == GONE and rw(table(dict(gone, **{r_: dies(6.75)}))) is None
                                                      and rw(table(dict(gone, **{r_: alive(1.0)}))) is None for r_ in ("NR-30-B", "NR-30-F", "NR-30-L")))
    st = {"NR-30": alive(2.0), "NR-45": alive(3.0)}
    ck("where the line stays, the radius of the repeat within one spacing", rw(table(dict(st, **{"NR-30-B": alive(2.29)}))) == STAYS and rw(table(dict(st, **{"NR-30-B": alive(2.31)}))) is None
       and rw(table(dict(st, **{"NR-30-F": alive(2.29)}))) == STAYS and rw(table(dict(st, **{"NR-30-F": alive(2.31)}))) == STAYS)
    small = {"NR-30": alive(1.4), "NR-45": alive(3.0)}
    ck("B4: NR-30 without a word gives its comparisons as not met and withholds the words at rest", rw(table(small)) is None
       and table(small)["words"]["NR-30, NR-45"]["read_by_the_rule"] == STAYS)
    dr_ = {"ND-2": alive(4.0), "ND-4": three(5.0, 6.0), "ND-8": three(5.0, 6.0)}
    ck("SPLITS over exactly one unit of time, on each driven row; NO SPLIT on ND-2", dw(table(dr_)) == SPLITS and dw(table(dr_), "ND-8") == SPLITS and dw(table(dr_), "ND-2") == NO_SPLIT)

    def four(ch, **k_):
        return dw(table({"ND-4": ch}, **k_))

    ck("not SPLITS: 0.75 of time, a broken run, 1 1 1, no number, the same sense", all(four(c) is None for c in (
        three(5.0, 5.75), lambda t: three(5.0, 7.0)(t) if t != 6.0 else ([0], [4.0], 0), three(5.0, 7.0, (1, 1, 1)), three(5.0, 7.0, (1, None, 1)),
        three(5.0, 7.0, pair=2), three(5.0, 7.0, pair=None), three(5.0, 7.0, (1, 1)))))
    ck("B2: 0 on a box that holds the third line gives the word, another number does not", planted_read(0.0, [1, 0, 1])["pairs"][1]["whole"]["holds"] == [1]
       and is_split(planted_read(0.0, [1, 0, 1])) and not is_split(planted_read(0.0, [1, 0, 1], small=1)) and not is_split(planted_read(0.0, [1, 0, 1], pair=2)) and not is_split(planted_read(0.0, [1, 1, 1])))
    ck("SPLITS needs CN3b, NO SPLIT does not", four(three(5.0, 7.0), ctl=dict(CN3b=False)) is None and four(alive(4.0), ctl=dict(CN3b=False)) == NO_SPLIT)
    alone = planted_read(0.0, [1, 0, 1], small=1)
    alone["pairs"][1]["whole"]["holds"] = []
    ck("B2: the proviso asks nothing of a box that does not hold the third line", is_split(alone))
    broken = lambda t: ([1, 0, 1], [2.0, 2.0, 2.0], 0) if t in (3.0, 3.25, 5.0, 5.25, 5.5, 5.75) else ([0], [4.0], 0)
    bf = row_facts(planted_row(T["ND-4"], broken))
    ck("B3: the longest unbroken run and every read that met the conditions", bf["word"] is None and bf["longest_run"] == dict(first=5.0, last=5.75, span=0.75)
       and bf["reads_that_met_the_conditions"] == [3.0, 3.25, 5.0, 5.25, 5.5, 5.75])
    oth = dict(dr_, **{"ND-4": three(5.0, 5.0, (0, 0)), "ND-2": three(5.0, 7.0)})
    ck("B4: ND-4 without a word withholds ND-2 and ND-8, which are printed as found", dw(table(oth), "ND-2") is None and dw(table(oth), "ND-8") is None
       and table(oth)["words"]["ND-2"]["read_by_the_rule"] == SPLITS)
    nf = [row_facts(planted_row(T[q_], alive(4.0), end="NOT FINITE")) for q_ in ("ND-4", "ND-4-B")]
    ck("two rows that did not reach their last read are not compared as alike", not compare_rows("CN6", *nf)["met"])
    ck("NO SPLIT also where the line goes; other: two lines once", four(dies(7.0)) == NO_SPLIT and four(three(5.0, 5.0, (0, 0))) is None)
    ck("a driven word needs CN3 and the repeats of ND-4", four(three(5.0, 7.0), ctl=dict(CN3=False)) is None
       and dw(table(dict(dr_, **{"ND-4-F": alive(4.0)})), "ND-8") is None and dw(table(dict(dr_, **{"ND-4-F": alive(4.0)}))) is None)
    bad = row_facts(planted_row(T["ND-4"], three(5.0, 7.0), end="NOT FINITE"))
    ck("a row that did not reach its last read gives no word", bad["word"] is None)
    ck("a row whose energy left 1e-3 gives no word", four(three(5.0, 7.0), drift={"ND-4": 2e-3}) is None)

    noted = table({"ND-2": three(5.0, 7.0)})["words"]["ND-2"]
    ck("ND-2 gets no word when ND-4 did not run", noted["word"] is None and noted["read_by_the_rule"] == SPLITS and len(noted["controls_not_met"]) == 3)

    # ---- --reads on planted files
    for n_ in sorted(rest | drv):
        base_ = n_.rsplit("-", 1)[0] if n_.count("-") == 2 else n_
        w_ = planted_row(T[n_], dict(gone, **dr_)[base_], drift=1e-6 if n_.endswith("-D") else 1e-5)
        w_["result"].update(step=row_step(N, n_)["dt"], leg=row_step(N, n_)["leg"], pilot=row_step(N, n_)["pilot"])
        put(n_, w_)
    put("CN2", dict(planted_control("CN2", T["CN2"], True), result=dict(met=True, step=0.02, other_input=dict(input="planted", found=1, returns_the_other=True))))
    N.item_file("ND-2").unlink()
    write_json(N.item_file("ND-2"), dict(status="wall", tries=1, identity=N.ident))
    sm = reads_all(N)
    ck("--reads writes both summaries; a halted row is not read", sm["words"]["NR-30, NR-45"]["word"] == GONE and sm["words"]["ND-4"]["word"] == SPLITS
       and sm["words"]["ND-2"]["word"] is None and set(sm["not_read"]) == {"ND-2", "ND-8"} and sm["not_read"]["ND-2"] == "wall" and (N.dir / "summary.md").exists())
    md = (N.dir / "summary.md").read_text()
    ck("the summary prints the number found, the runs of B3 and the resolution at every read of every row", "| CN3 | True | 1 | planted | 1 | True |" in md and "| ND-4 | 5 to 6 | 5, 5.25, 5.5, 5.75, 6 |" in md
       and md.count("### Resolution of ") == 10 and md.split("### Resolution of NR-30\n")[1].split("###")[0].count("\n| ") == 51 and N.ident in md)
    ck("Amendment 3 in the summary: the four legs with their numbers, the step and the leg of a row, the row that did not run, the note on every word",
       "| ND-4 | PILOT-ND4 | 2 | 0 | 0.02 | 1e-06 | 1e-06 | 0.0002 | 0.01 |" in md and "| ND-8 | PILOT | 2 | 0 | 0.02 | 0.02 | 0.02 | 0.0002 | none |" in md
       and "| NR-30-D | 0.01 | NR-30 (PILOT) |" in md and "| ND-4 | 0.01 | ND-4 (PILOT-ND4) |" in md and "- ND-8: not run: its leg passed at no step (" in md
       and f"Every word below is {GIVEN}." in md and all(w_["amendment"] == GIVEN for w_ in sm["words"].values()) and sm["words"]["ND-8"]["why"].startswith("not run"))
    ck("--status lists every item", all(n_ in status_table(N) for n_ in T))
    print(f"{count[0] - len(fails)} of {count[0]} passed" + (f"; failed: {fails}" if fails else ""), flush=True)
    write_json(outer.dir / "dev" / "selftest_last.json", dict(checks=count[0], failed=fails, seconds=time.time() - t0))
    return 1 if fails else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--freeze", action="store_true")
    ap.add_argument("--next", action="store_true")
    ap.add_argument("--one")
    ap.add_argument("--try", dest="tr", type=int)
    ap.add_argument("--rate")
    ap.add_argument("--iters", type=int, default=3)
    ap.add_argument("--reads", action="store_true")
    ap.add_argument("--status", action="store_true")
    a = ap.parse_args()
    a.run_dir.mkdir(parents=True, exist_ok=True)
    run = Run(a.run_dir)
    if a.selftest:
        sys.exit(selftest(run))
    elif a.freeze:
        freeze(run)
    elif a.next:
        run.require_frozen()
        print(json.dumps(jsonable(next_items(run))))
    elif a.one:
        sys.exit(run_one(run, a.one, a.tr))
    elif a.rate:
        rate(run, a.rate, a.iters)
    elif a.reads:
        run.require_frozen()
        heavy(run.dir / "cache")
        print(json.dumps(jsonable(reads_all(run)["words"]), indent=1))
    elif a.status:
        print(status_table(run))
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
