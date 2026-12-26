"""M5.65 (parts T, N) and M5.78 (part Q): the pool that ran the items of the three parts in one go.

The plan (M5.65, P9) asked for "independent rows in a pool of single-threaded processes, the largest
grids first; the dynamics rows in the same pool. No row is split inside", with at most 12 processes
and a wall cap of 48 hours for the go. This script is that pool and nothing else: it holds no physics.
Each part's script decides what may start (its mode --next) and runs one item per process (its mode
--one); the pool asks, orders and launches.

Order of launch among the items that are ready: controls and the pilot first, then rows by their size
in node-evaluations at the cap, the largest first, across the three parts.

Commands (from the research folder):

  python scripts/m5_65_pool.py --run-dir <run folder> --part t=<script> --part n=<script> --part q=<script>
  python scripts/m5_65_pool.py --run-dir <run folder> --status
  python scripts/m5_65_pool.py --selftest

The run folder holds go_epoch.txt and cap_epoch.txt, one folder per part (t, n, q) and the pool's own
folder (pool). A file STOP in the run folder ends the launching; the items stop at their next save.
While a file pool/HOLD_OPEN exists the pool does not end when nothing is left to launch.

Two options bound the pool beyond the count of processes. --mem-gb with --mem-coef part=<bytes per
node> holds the sum of the items' memory, estimated as the coefficient times the cube of the item's
nodes per side, under a budget: an item that does not fit waits and a smaller one is taken. --resume
also takes the items a part lists as stopped by the wall, a STOP file or a power warning.
A file pool/parts.json in the run folder ({"name": "script"}) is read again at every cycle, so that a
part whose script is ready later joins the running pool.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import time

KIND_ORDER = {"control": 0, "pilot": 1, "row": 2}
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
               "NUMBA_NUM_THREADS")


def now():
    return time.time()


def write_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


class Pool:
    def __init__(self, run_dir, parts, max_procs, python, poll, margin, mem_gb=0.0, mem_coef=None, resume=False):
        self.run = os.path.abspath(run_dir)
        self.parts = parts                      # {name: script path}
        self.max = max_procs
        self.python = python
        self.poll = poll
        self.margin = margin
        self.mem_budget = mem_gb * 1e9
        self.mem_coef = mem_coef or {}
        self.resume = resume
        self.dir = os.path.join(self.run, "pool")
        os.makedirs(os.path.join(self.dir, "logs"), exist_ok=True)
        self.cap = float(open(os.path.join(self.run, "cap_epoch.txt")).read().strip())
        self.running = {}                       # key -> {pid, proc, part, name, t0, kind, cost}
        self.launched = {}                      # key -> number of launches in this session
        self.finished = []                      # records of ended processes
        self.stopped_parts = {}                 # part -> reason
        self.notes = []
        self.adopt()

    # -- bookkeeping -------------------------------------------------------
    def log(self, msg):
        line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
        with open(os.path.join(self.dir, "pool_log.txt"), "a") as f:
            f.write(line + "\n")

    def adopt(self):
        """Processes a former pool left running are counted, never launched twice."""
        path = os.path.join(self.dir, "running.json")
        if not os.path.exists(path):
            return
        for key, rec in json.load(open(path)).items():
            if alive(rec["pid"]):
                rec["proc"] = None
                self.running[key] = rec
                self.launched[key] = self.launched.get(key, 0) + 1
                self.log("adopted %s pid %d" % (key, rec["pid"]))

    def save_state(self, done=False):
        write_json(os.path.join(self.dir, "running.json"),
                   {k: {x: v.get(x, 0) for x in ("pid", "part", "name", "t0", "kind", "cost", "mem")} for k, v in self.running.items()})
        write_json(os.path.join(self.dir, "status.json"),
                   {"time": now(), "cap": self.cap, "running": sorted(self.running), "finished": self.finished,
                    "stopped_parts": self.stopped_parts, "notes": self.notes, "done": done})

    def env(self, part):
        e = dict(os.environ)
        for k in THREAD_VARS:
            e[k] = "1"
        scratch = os.path.join(self.run, part, "tmp")
        os.makedirs(scratch, exist_ok=True)
        e["PYTHONPYCACHEPREFIX"] = os.path.join(scratch, "pycache")
        e["TMPDIR"] = scratch
        e["MPLCONFIGDIR"] = os.path.join(scratch, "mpl")
        e["NUMBA_CACHE_DIR"] = os.path.join(scratch, "numba")
        return e

    def mem(self, part, item):
        """The memory estimate of an item in bytes: the part's coefficient times nodes per side cubed."""
        found = [int(x) for x in re.findall(r"\d+", str(item.get("nodes", 0)))]
        return self.mem_coef.get(part, 0.0) * float(max(found) if found else 0) ** 3

    # -- the parts ---------------------------------------------------------
    def ask(self, part):
        """The part's own answer to: what may start now? None on a failure of the call."""
        cmd = [self.python, "-I", "-B", self.parts[part], "--next", "--run-dir", os.path.join(self.run, part)]
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=600, env=self.env(part))
        except subprocess.TimeoutExpired:
            self.log("%s --next timed out" % part)
            return None
        if out.returncode != 0:
            self.log("%s --next exit %d: %s" % (part, out.returncode, out.stderr.strip()[-400:]))
            return None
        for line in reversed(out.stdout.strip().splitlines()):
            line = line.strip()
            if line.startswith("{"):
                try:
                    return json.loads(line)
                except json.JSONDecodeError:
                    break
        self.log("%s --next gave no JSON object" % part)
        return None

    def launch(self, part, item):
        key = part + ":" + item["name"]
        logf = open(os.path.join(self.dir, "logs", "%s_%s.log" % (part, item["name"])), "a")
        cmd = [self.python, "-I", "-B", self.parts[part], "--one", item["name"], "--run-dir", os.path.join(self.run, part)]
        proc = subprocess.Popen(cmd, stdout=logf, stderr=subprocess.STDOUT, env=self.env(part), start_new_session=True)
        self.running[key] = {"pid": proc.pid, "proc": proc, "part": part, "name": item["name"], "t0": now(),
                             "kind": item.get("kind", "row"), "cost": item.get("cost", 0), "mem": self.mem(part, item)}
        self.launched[key] = self.launched.get(key, 0) + 1
        self.log("launched %s pid %d kind %s cost %.3g" % (key, proc.pid, item.get("kind"), item.get("cost", 0)))

    def reap(self):
        for key in list(self.running):
            rec = self.running[key]
            proc = rec.get("proc")
            if proc is not None:
                code = proc.poll()
                if code is None:
                    continue
            else:
                if alive(rec["pid"]):
                    continue
                code = None                      # an adopted process: its exit code is not known
            del self.running[key]
            self.finished.append({"key": key, "exit": code, "seconds": round(now() - rec["t0"], 1)})
            self.log("ended %s exit %s after %.0f s" % (key, code, now() - rec["t0"]))
            if code == 3:
                self.stopped_parts[rec["part"]] = "code fault in " + rec["name"]
                self.log("part %s stopped: code fault in %s" % (rec["part"], rec["name"]))
            elif code not in (0, None):
                self.notes.append("%s ended with exit %s" % (key, code))

    def stopping(self):
        if os.path.exists(os.path.join(self.run, "STOP")):
            return "STOP file"
        if now() >= self.cap - self.margin:
            return "wall cap"
        return None

    def candidates(self):
        """Ready items of every part that this pool has not launched yet, in launch order."""
        cands, all_done = [], True
        for part in self.parts:
            if part in self.stopped_parts:
                continue
            ans = self.ask(part)
            if ans is None:
                all_done = False
                continue
            if ans.get("blocked"):
                note = "%s blocked: %s" % (part, ans["blocked"])
                if note not in self.notes:
                    self.notes.append(note)
                    self.log(note)
            if not ans.get("done", False):
                all_done = False
            listed = list(ans.get("ready", []))
            if self.resume:
                for extra in ("to_continue", "halted", "interrupted"):
                    for it in ans.get(extra, []) or []:
                        listed.append(it if isinstance(it, dict) else {"name": it, "kind": "row", "cost": 0})
            seen = set()
            for item in listed:
                key = part + ":" + item["name"]
                if key in seen or key in self.running or self.launched.get(key, 0) >= 1:
                    continue
                seen.add(key)
                cands.append((KIND_ORDER.get(item.get("kind", "row"), 2), -float(item.get("cost", 0)), part, item))
        cands.sort(key=lambda c: (c[0], c[1], c[2], c[3]["name"]))
        return cands, all_done

    def reload_parts(self):
        """Parts named in pool/parts.json join the pool; a part is never dropped or re-pointed."""
        path = os.path.join(self.dir, "parts.json")
        if not os.path.exists(path):
            return
        try:
            listed = json.load(open(path))
        except (json.JSONDecodeError, OSError):
            return
        for name, script in listed.items():
            if name not in self.parts and os.path.exists(script):
                self.parts[name] = script
                self.log("part %s joined: %s" % (name, script))

    def run_loop(self):
        self.log("pool started, parts %s, at most %d processes" % (sorted(self.parts), self.max))
        while True:
            self.reload_parts()
            self.reap()
            why = self.stopping()
            if why:
                if not self.running:
                    self.log("pool ended: " + why)
                    self.save_state(done=False)
                    write_json(os.path.join(self.dir, "ENDED_EARLY"), {"why": why, "time": now()})
                    return 2
            else:
                free = self.max - len(self.running)
                all_done = False
                if free > 0:
                    cands, all_done = self.candidates()
                    for _, _, part, item in cands:
                        if free <= 0:
                            break
                        used = sum(r.get("mem", 0.0) for r in self.running.values())
                        if self.mem_budget and self.running and used + self.mem(part, item) > self.mem_budget:
                            continue
                        self.launch(part, item)
                        free -= 1
                if not self.running:
                    parts_left = [p for p in self.parts if p not in self.stopped_parts]
                    if (all_done or not parts_left or free == self.max and not cands) and not os.path.exists(
                            os.path.join(self.dir, "HOLD_OPEN")):
                        self.log("pool ended: nothing left to launch (all done: %s)" % all_done)
                        self.save_state(done=True)
                        write_json(os.path.join(self.dir, "ALL_DONE"),
                                   {"time": now(), "all_parts_done": bool(all_done), "stopped_parts": self.stopped_parts,
                                    "notes": self.notes})
                        return 0
            self.save_state()
            time.sleep(self.poll)


def status(run_dir):
    path = os.path.join(run_dir, "pool", "status.json")
    if not os.path.exists(path):
        print("no pool status in", run_dir)
        return
    s = json.load(open(path))
    print("running :", ", ".join(s["running"]) or "none")
    print("finished:", len(s["finished"]))
    for k, v in s["stopped_parts"].items():
        print("stopped part", k, ":", v)
    for n in s["notes"]:
        print("note    :", n)
    for mark in ("ALL_DONE", "ENDED_EARLY"):
        if os.path.exists(os.path.join(run_dir, "pool", mark)):
            print("mark    :", mark)


DUMMY = r'''
import argparse, json, os, sys, time
ap = argparse.ArgumentParser(); ap.add_argument("--next", action="store_true"); ap.add_argument("--one")
ap.add_argument("--run-dir"); a = ap.parse_args()
plan = json.load(open(os.path.join(a.run_dir, "plan.json")))
items = os.path.join(a.run_dir, "items"); os.makedirs(items, exist_ok=True)
have = lambda n: os.path.exists(os.path.join(items, n + ".json"))
if a.next:
    ready = [dict(name=n, kind=p["kind"], nodes=1, cost=p["cost"]) for n, p in plan.items()
             if not have(n) and all(have(x) for x in p.get("needs", []))]
    print(json.dumps(dict(ready=ready, done=all(have(n) for n in plan), blocked=None)))
else:
    p = plan[a.one]
    with open(os.path.join(a.run_dir, "order.txt"), "a") as f: f.write(a.one + " start %d\n" % os.getpid())
    time.sleep(p.get("sleep", 0.3))
    if p.get("fault"): sys.exit(3)
    if p.get("noresult"): sys.exit(0)
    json.dump(dict(status="done", threads=os.environ.get("OMP_NUM_THREADS")), open(os.path.join(items, a.one + ".json"), "w"))
'''


def selftest():
    ok = True

    def check(name, cond):
        nonlocal ok
        ok = ok and bool(cond)
        print(("PASS " if cond else "FAIL ") + name)

    with tempfile.TemporaryDirectory() as tmp:
        script = os.path.join(tmp, "dummy_part.py")
        open(script, "w").write(DUMMY)

        def make(run, plans, cap_in):
            os.makedirs(run)
            open(os.path.join(run, "cap_epoch.txt"), "w").write(str(now() + cap_in))
            for part, plan in plans.items():
                os.makedirs(os.path.join(run, part))
                json.dump(plan, open(os.path.join(run, part, "plan.json"), "w"))
            return Pool(run, {p: script for p in plans}, 3, sys.executable, 0.2, 0.0)

        # 1. controls before rows, largest first, a dependency honored, never more than the limit at once
        run = os.path.join(tmp, "r1")
        plan_a = {"C1": {"kind": "control", "cost": 1}, "big": {"kind": "row", "cost": 9, "needs": ["C1"], "sleep": 0.8},
                  "small": {"kind": "row", "cost": 2, "needs": ["C1"]}, "after": {"kind": "row", "cost": 5, "needs": ["small"]}}
        plan_b = {"mid": {"kind": "row", "cost": 4, "sleep": 0.8}, "tiny": {"kind": "row", "cost": 1},
                  "x1": {"kind": "row", "cost": 3, "sleep": 0.8}, "x2": {"kind": "row", "cost": 3.5, "sleep": 0.8}}
        pool = make(run, {"a": plan_a, "b": plan_b}, 3600)
        peak = [0]
        orig = pool.save_state

        def watch(done=False):
            peak[0] = max(peak[0], len(pool.running))
            orig(done)
        pool.save_state = watch
        code = pool.run_loop()
        order_a = [l.split()[0] for l in open(os.path.join(run, "a", "order.txt"))]
        order_b = [l.split()[0] for l in open(os.path.join(run, "b", "order.txt"))]
        check("all items of both parts ended, exit 0", code == 0 and len(pool.finished) == 8)
        check("the control ran before the rows it guards", order_a[0] == "C1" and order_a.index("after") > order_a.index("small"))
        check("the largest ready rows first (b: mid, x2, then x1; tiny last)", order_b[:2] == ["mid", "x2"] and order_b[-1] == "tiny")
        check("never more than 3 processes at once", peak[0] <= 3 and peak[0] >= 2)
        check("one thread per process", json.load(open(os.path.join(run, "a", "items", "big.json")))["threads"] == "1")
        check("the mark ALL_DONE written", os.path.exists(os.path.join(run, "pool", "ALL_DONE")))

        # 2. a code fault stops its part and not the other
        run = os.path.join(tmp, "r2")
        pool = make(run, {"a": {"f": {"kind": "control", "cost": 1, "fault": True}, "r": {"kind": "row", "cost": 1, "needs": ["f"]}},
                          "b": {"r": {"kind": "row", "cost": 1}}}, 3600)
        pool.run_loop()
        check("a fault stops its part", "a" in pool.stopped_parts and not os.path.exists(os.path.join(run, "a", "items", "r.json")))
        check("the other part ran", os.path.exists(os.path.join(run, "b", "items", "r.json")))

        # 3. the wall cap and the STOP file end the launching
        run = os.path.join(tmp, "r3")
        pool = make(run, {"a": {"r": {"kind": "row", "cost": 1}}}, -1)
        check("past the wall cap nothing is launched, exit 2", pool.run_loop() == 2 and not pool.finished)
        run = os.path.join(tmp, "r4")
        pool = make(run, {"a": {"r": {"kind": "row", "cost": 1}}}, 3600)
        open(os.path.join(run, "STOP"), "w").write("")
        check("with a STOP file nothing is launched, exit 2", pool.run_loop() == 2 and not pool.finished)

        # 4. an item is launched once per pool, also when its part keeps listing it
        run = os.path.join(tmp, "r5")
        pool = make(run, {"a": {"r": {"kind": "row", "cost": 1, "noresult": True}}}, 3600)
        pool.run_loop()
        check("an item that leaves no result file is not launched twice", pool.launched.get("a:r") == 1)

        # 5. the memory budget: two large items never together, a small one beside a large one
        run = os.path.join(tmp, "r6")
        plan = {"L1": {"kind": "row", "cost": 9, "sleep": 0.6}, "L2": {"kind": "row", "cost": 8, "sleep": 0.6},
                "s": {"kind": "row", "cost": 1, "sleep": 0.6}}
        pool = make(run, {"a": plan}, 3600)
        pool.mem_budget, pool.mem_coef = 10.0, {"a": 1.0}
        sizes = {"L1": 2, "L2": 2, "s": 1}                     # nodes: 8, 8 and 1 units of memory
        orig_ask = pool.ask
        pool.ask = lambda part: (lambda ans: ans and dict(ans, ready=[dict(i, nodes=sizes[i["name"]]) for i in ans["ready"]]))(orig_ask(part))
        together = []
        orig2 = pool.save_state

        def watch2(done=False):
            together.append(sorted(r["name"] for r in pool.running.values()))
            orig2(done)
        pool.save_state = watch2
        pool.run_loop()
        check("the memory budget keeps two large items apart", ["L1", "L2"] not in together and len(pool.finished) == 3)
        check("a small item ran beside a large one", ["L1", "s"] in together)

        # 6. --resume takes the items a part lists as stopped
        run = os.path.join(tmp, "r7")
        pool = make(run, {"a": {"r": {"kind": "row", "cost": 1}}}, 3600)
        pool.resume = True
        pool.ask = lambda part: {"ready": [], "to_continue": ["r"], "done": False, "blocked": None}
        pool.run_loop()
        check("a stopped item is taken with --resume", os.path.exists(os.path.join(run, "a", "items", "r.json")))

        # 7. a part named later in pool/parts.json joins a pool that is held open
        run = os.path.join(tmp, "r8")
        pool = make(run, {"a": {"r": {"kind": "row", "cost": 1}}}, 3600)
        os.makedirs(os.path.join(run, "b"))
        json.dump({"late": {"kind": "row", "cost": 1}}, open(os.path.join(run, "b", "plan.json"), "w"))
        open(os.path.join(run, "pool", "HOLD_OPEN"), "w").write("")
        cycles = [0]
        orig3 = pool.save_state

        def watch3(done=False):
            cycles[0] += 1
            if cycles[0] == 4:
                json.dump({"b": script}, open(os.path.join(run, "pool", "parts.json"), "w"))
            if cycles[0] == 8:
                os.remove(os.path.join(run, "pool", "HOLD_OPEN"))
            orig3(done)
        pool.save_state = watch3
        pool.run_loop()
        check("a part named later joined and ran", os.path.exists(os.path.join(run, "b", "items", "late.json")))
    print("selftest:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir")
    ap.add_argument("--part", action="append", default=[], help="name=script, one per part")
    ap.add_argument("--max", type=int, default=12)
    ap.add_argument("--poll", type=float, default=20.0)
    ap.add_argument("--margin", type=float, default=0.0, help="seconds before the wall cap at which launching ends")
    ap.add_argument("--mem-gb", type=float, default=0.0, help="memory budget of the pool, 0 for none")
    ap.add_argument("--mem-coef", action="append", default=[], help="part=bytes per node, one per part")
    ap.add_argument("--resume", action="store_true", help="also take the items a part lists as stopped")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if a.status:
        status(a.run_dir)
        return
    if a.max > 12:
        sys.exit("the pool holds at most 12 processes")
    parts = dict(p.split("=", 1) for p in a.part)
    for name, script in parts.items():
        if not os.path.exists(script):
            sys.exit("no script for part %s: %s" % (name, script))
    coef = {k: float(v) for k, v in (c.split("=", 1) for c in a.mem_coef)}
    sys.exit(Pool(a.run_dir, parts, a.max, sys.executable, a.poll, a.margin, a.mem_gb, coef, a.resume).run_loop())


if __name__ == "__main__":
    main()
