#!/usr/bin/env python3
"""Server update from the Admin page (v2.59): update.sh, then the backend restarts in place.
Fast: update.sh and the restart are stand-ins, except one real os.execv in a throw-away process."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import threading
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS: list = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


def wait_for(fn, timeout=5.0):
    t0 = time.time()
    while time.time() - t0 < timeout:
        if fn():
            return True
        time.sleep(0.02)
    return False


class FakeGit:
    def __init__(self, heads):
        self.heads = list(heads)               # head() answers, in order (last one repeats)
        self.resets = []

    def head(self):
        return self.heads.pop(0) if len(self.heads) > 1 else self.heads[0]

    def reset(self, rev):
        self.resets.append(rev)
        self.heads = [rev]


def mk(SU, d, runner, restarter=lambda: None, version=lambda: "2.59.0", git=None, preflight=None, dev=False, delay=0.02):
    d.mkdir(parents=True, exist_ok=True)
    return SU.Updater(d, ROOT, version, runner=runner, restarter=restarter, delay=delay,
                      vcs=git or FakeGit(["aaa"]), preflight=preflight or (lambda changed: None), dev=lambda: dev)


class FakeGate:
    def __init__(self, active=0):
        self.held = None
        self.n = active
        self.released = 0

    def hold(self, label):
        self.held = label

    def release(self):
        self.held = None
        self.released += 1

    def active(self):
        return self.n


def t_gate(tmp: Path):
    from job_gate import JobGate
    g = JobGate(poll=0.05)
    g.hold("Queued — the server is updating; starts after the restart")
    labels, started = [], []
    th = threading.Thread(target=lambda: started.append(g.enter("j1", False, lambda: False, labels.append)))
    th.start()
    time.sleep(0.3)
    check("gate: held → a job does not start, its label says why", not started and labels
          and "updating" in labels[-1], labels)
    g.release()
    th.join(2)
    check("gate: released → the job starts", started == [True])
    check("gate: active count", g.active() == 1)
    g.leave("j1") if hasattr(g, "leave") else None


def t_updater(tmp: Path):
    import server_update as SU
    d = tmp / "u1"
    d.mkdir()
    ver = {"v": "2.59.0"}
    runs, restarts, saved = [], [], []

    def runner_ok(script, log):
        runs.append(script)
        Path(log).write_text("── Step 1: Pulling latest code ────\n  ✓ Code updated\n── Step 2: Rebuilding frontend ──\n", encoding="utf-8")
        time.sleep(0.2)
        return 0

    u = mk(SU, d, runner_ok, restarter=lambda: restarts.append(1), version=lambda: ver["v"], delay=0.05)
    check("updater: idle at first", u.state()["phase"] == "idle" and u.public() == {"active": False})
    g = FakeGate()
    st = u.start("boss", lambda: [], g.hold, g.release, g.active, lambda: saved.append(1))
    check("updater: started by boss from 2.59.0", st["phase"] == "updating" and st["by"] == "boss"
          and st["from_version"] == "2.59.0")
    check("updater: queue held while it works", g.held and "updating" in g.held)
    pub = u.public()
    check("updater: status says active for every console", pub["active"] and pub["phase"] == "updating" and pub["by"] == "boss")
    try:
        u.start("boss", lambda: [], g.hold, g.release, g.active, lambda: None)
        twice = False
    except SU.Refused:
        twice = True
    check("updater: a second start while it works is refused", twice)
    check("updater: update.sh run, then the backend restarted", wait_for(lambda: restarts == [1])
          and runs and Path(runs[0]).name == "update.sh", (runs, restarts))
    check("updater: jobs saved before the restart (queued ones come back)", saved == [1])
    check("updater: phase restarting until the new process starts", u.state()["phase"] == "restarting"
          and u.public()["active"])
    check("updater: step label from update.sh's own lines", "Rebuilding frontend" in u.step() and "2" in u.step(), u.step())
    # the new process
    ver["v"] = "2.60.0"
    u2 = SU.Updater(d, ROOT, lambda: ver["v"])
    u2.after_boot()
    s2 = u2.state()
    check("updater: after the restart → done, from 2.59.0 to 2.60.0, screen off", s2["phase"] == "done"
          and s2["from_version"] == "2.59.0" and s2["to_version"] == "2.60.0" and not u2.public()["active"], s2)
    check("updater: an open screen learns it is done (reload)", u2.public() == {"active": False, "last": "done", "to_version": "2.60.0"},
          u2.public())

    # update.sh fails: no restart, the queue goes on, the error is kept
    d3 = tmp / "u3"
    d3.mkdir()
    restarts3 = []

    def runner_bad(script, log):
        Path(log).write_text("── Step 1: Pulling latest code ──\nerror: Your local changes would be overwritten by merge\n", encoding="utf-8")
        return 1

    git3 = FakeGit(["old1", "new2"])        # update.sh pulled (HEAD moved), then failed
    u3 = mk(SU, d3, runner_bad, restarter=lambda: restarts3.append(1), git=git3)
    g3 = FakeGate()
    u3.start("boss", lambda: [], g3.hold, g3.release, g3.active, lambda: None)
    check("updater: update.sh failed → failed, no restart, queue released",
          wait_for(lambda: u3.state()["phase"] == "failed") and not restarts3 and g3.released == 1 and g3.held is None)
    check("updater: the error shows the end of the log", "local changes" in u3.state().get("error", ""), u3.state())
    check("updater: failed half-way → code back to the commit it had (files match the running backend)",
          git3.resets == ["old1"] and "ย้อนโค้ดกลับ" in u3.state().get("error", ""), (git3.resets, u3.state()))
    check("updater: failed → screen off, an open screen learns it failed (no reload)",
          u3.public() == {"active": False, "last": "failed"}, u3.public())

    # the new code would not start: no restart, back to the old commit
    rs7 = []
    git7 = FakeGit(["old7", "new7"])
    u7 = mk(SU, tmp / "u7", runner_ok, restarter=lambda: rs7.append(1), git=git7,
            preflight=lambda changed: "โหลดโค้ดใหม่ไม่ได้ (import ไม่ผ่าน — ดู log)")
    g7 = FakeGate()
    u7.start("boss", lambda: [], g7.hold, g7.release, g7.active, lambda: None)
    check("updater: new code fails its check → not restarted, rolled back, queue released",
          wait_for(lambda: u7.state()["phase"] == "failed") and not rs7 and git7.resets == ["old7"] and g7.held is None)

    # a job started outside the queue while update.sh ran (e.g. QIIME2): no restart, rolled back
    rs8, calls8 = [], {"n": 0}
    def busy8():
        calls8["n"] += 1
        return [] if calls8["n"] == 1 else ["Q2run (bi1)"]
    git8 = FakeGit(["old8", "new8"])
    u8 = mk(SU, tmp / "u8", runner_ok, restarter=lambda: rs8.append(1), git=git8)
    g8 = FakeGate()
    lk = threading.Lock()
    u8.start("boss", busy8, g8.hold, g8.release, g8.active, lambda: None, lock=lk)
    check("updater: a job that started meanwhile → no restart, rolled back, named in the error",
          wait_for(lambda: u8.state()["phase"] == "failed") and not rs8 and git8.resets == ["old8"]
          and "Q2run" in u8.state().get("error", "") and not lk.locked())
    # the queue is released only after the jobs lock is let go (queued jobs take them the other way round)
    order = []
    class OrderGate(FakeGate):
        def release(self):
            order.append(lk12.locked())
            super().release()
    lk12 = threading.Lock()
    c12 = {"n": 0}
    def busy12():
        c12["n"] += 1
        return [] if c12["n"] == 1 else ["late (bi1)"]
    u12 = mk(SU, tmp / "u12", runner_ok, git=FakeGit(["o12", "n12"]))
    g12 = OrderGate()
    u12.start("boss", busy12, g12.hold, g12.release, g12.active, lambda: None, lock=lk12)
    check("updater: no lock-order deadlock (queue released with the jobs lock free)",
          wait_for(lambda: order != []) and order == [False], order)

    # the restart happens with the jobs lock held (no half-written history)
    seen = {}
    lk9 = threading.Lock()
    u9 = mk(SU, tmp / "u9", runner_ok, restarter=lambda: seen.update(locked=lk9.locked()))
    g9 = FakeGate()
    u9.start("boss", lambda: [], g9.hold, g9.release, g9.active, lambda: seen.update(saved=lk9.locked()), lock=lk9)
    check("updater: jobs saved and process replaced while the jobs lock is held",
          wait_for(lambda: "locked" in seen) and seen.get("saved") and seen.get("locked"), seen)

    # uvicorn --reload (development) is refused
    try:
        mk(SU, tmp / "u10", runner_ok, dev=True).start("boss", lambda: [], g9.hold, g9.release, g9.active, lambda: None)
        dv = None
    except SU.Refused as e:
        dv = str(e)
    check("updater: --reload (development) refused", dv is not None and "reload" in dv)

    # the admin's name only for logged-in consoles
    u11 = mk(SU, tmp / "u11", lambda s_, l_: (time.sleep(0.5), 0)[1])
    u11.start("boss", lambda: [], g9.hold, g9.release, g9.active, lambda: None)
    check("updater: the public status leaves the admin's name out for strangers",
          "by" not in u11.public(with_name=False) and u11.public()["by"] == "boss")

    # refused: running jobs; a job that slipped in just before the hold
    u4 = mk(SU, tmp / "u4", runner_ok)
    g4 = FakeGate()
    try:
        u4.start("boss", lambda: ["U2BI-200 (bi1)"], g4.hold, g4.release, g4.active, lambda: None)
        why = None
    except SU.Refused as e:
        why = e
    check("updater: refused while a job runs, names it", why is not None and why.running == ["U2BI-200 (bi1)"]
          and g4.held is None)
    g5 = FakeGate(active=1)
    try:
        u4.start("boss", lambda: [], g5.hold, g5.release, g5.active, lambda: None)
        why5 = None
    except SU.Refused as e:
        why5 = e
    check("updater: a job started at that moment → refused, queue released", why5 is not None and g5.held is None
          and g5.released == 1 and u4.state()["phase"] == "idle")

    # backend stopped half-way through update.sh
    d6 = tmp / "u6"
    d6.mkdir()
    (d6 / SU.STATE).write_text(json.dumps({"phase": "updating", "by": "boss", "started_at": 1}), encoding="utf-8")
    u6 = SU.Updater(d6, ROOT, lambda: "2.59.0")
    u6.after_boot()
    check("updater: stopped while updating → failed after the next start (no endless screen)",
          u6.state()["phase"] == "failed" and not u6.public()["active"])

    # real git: rolling back removes files the newer commit added (else the next git pull refuses)
    rp = tmp / "gitrepo"
    rp.mkdir()
    G = ["git", "-c", "user.email=t@t", "-c", "user.name=t", "-c", "safe.directory=*"]
    subprocess.run(["git", "init", "-q"], cwd=rp)
    (rp / "a.txt").write_text("1")
    subprocess.run(G + ["add", "-A"], cwd=rp); subprocess.run(G + ["commit", "-qm", "a"], cwd=rp)
    old_head = subprocess.run(G + ["rev-parse", "HEAD"], cwd=rp, capture_output=True, text=True).stdout.strip()
    (rp / "new_module.py").write_text("x = 1")
    (rp / "a.txt").write_text("2")
    subprocess.run(G + ["add", "-A"], cwd=rp); subprocess.run(G + ["commit", "-qm", "b"], cwd=rp)
    os.environ["GIT_CONFIG_COUNT"] = "1"; os.environ["GIT_CONFIG_KEY_0"] = "safe.directory"; os.environ["GIT_CONFIG_VALUE_0"] = "*"
    try:
        SU._Git(rp).reset(old_head)
    finally:
        for k in ("GIT_CONFIG_COUNT", "GIT_CONFIG_KEY_0", "GIT_CONFIG_VALUE_0"):
            os.environ.pop(k, None)
    st_ = subprocess.run(G + ["status", "--porcelain"], cwd=rp, capture_output=True, text=True).stdout
    check("updater: rollback with real git → old content, added file gone, clean tree",
          (rp / "a.txt").read_text() == "1" and not (rp / "new_module.py").exists() and st_.strip() == "", st_)

    # the import check of main.py: a module nobody installed fails it, optional (try) imports do not
    sm = tmp / "smoke" / "backend"
    sm.mkdir(parents=True)
    for n in ("server_routes", "updater"):
        (sm / f"{n}.py").write_text("")
    (sm / "main.py").write_text("import os, json\ntry:\n    import not_there_optional_xyz\nexcept ImportError:\n    pass\n")
    ok_rc = subprocess.run([sys.executable, "-c", SU._SMOKE], cwd=sm.parent, capture_output=True, text=True).returncode
    (sm / "main.py").write_text("import os\nfrom not_installed_pkg_xyz import thing\n")
    bad = subprocess.run([sys.executable, "-c", SU._SMOKE], cwd=sm.parent, capture_output=True, text=True)
    check("updater: new main.py needing a package that is not installed → preflight fails (no dead restart)",
          ok_rc == 0 and bad.returncode != 0 and "not_installed_pkg_xyz" in bad.stdout, (ok_rc, bad.stdout))

    # update.sh that hangs: the timeout kills bash AND what it started
    sh = tmp / "hang.sh"
    pidf = tmp / "child.pid"
    sh.write_text(f"#!/bin/bash\nsleep 300 &\necho $! > {pidf}\nwait\n", encoding="utf-8")
    old_to = SU.SCRIPT_TIMEOUT
    SU.SCRIPT_TIMEOUT = 1
    try:
        uh = SU.Updater(tmp / "uh", tmp, lambda: "x")
        (tmp / "uh").mkdir(exist_ok=True)
        rc = uh._run_script(sh, tmp / "uh" / "update.log")
    finally:
        SU.SCRIPT_TIMEOUT = old_to
    child = int(pidf.read_text().strip()) if pidf.exists() else 0
    time.sleep(0.2)
    alive = False
    if child:
        try:
            os.kill(child, 0)
            st_ = Path(f"/proc/{child}/stat").read_text().split()[2] if Path(f"/proc/{child}/stat").exists() else "Z"
            alive = st_ != "Z"
        except OSError:
            alive = False
    check("updater: a hung update.sh is stopped with everything it started", rc == -9 and child and not alive, (rc, child, alive))

    # the restart itself: os.execv with the process's own arguments keeps the same process
    sc = tmp / "reexec.py"
    sc.write_text(
        "import os, sys\n"
        f"sys.path.insert(0, {str(ROOT / 'backend')!r})\n"
        "import server_update as SU\n"
        "if os.environ.get('NG_RX') == '1':\n"
        "    print('B', os.getpid(), ' '.join(sys.argv[1:])); sys.exit(0)\n"
        "os.environ['NG_RX'] = '1'\n"
        "print('A', os.getpid(), flush=True)\n"
        "SU.exec_self()\n", encoding="utf-8")
    out = subprocess.run([sys.executable, str(sc), "--port", "8000"], capture_output=True, text=True, timeout=30).stdout.split()
    check("updater: restart in place = same process, same arguments (the Windows task keeps waiting on it)",
          len(out) >= 6 and out[0] == "A" and out[2] == "B" and out[1] == out[3] and out[4:6] == ["--port", "8000"], out)
    # started as "python -m <module>" (like python -m uvicorn): restarted the same way
    pk = tmp / "rxpkg"
    (pk / "rxmod").mkdir(parents=True)
    (pk / "rxmod" / "__init__.py").write_text("", encoding="utf-8")
    (pk / "rxmod" / "logging.py").write_text("raise SystemExit('shadowed stdlib logging')\n", encoding="utf-8")
    (pk / "rxmod" / "__main__.py").write_text(sc.read_text(encoding="utf-8").replace("import os, sys", "import os, sys, logging"),
                                              encoding="utf-8")
    out2 = subprocess.run([sys.executable, "-m", "rxmod", "--port", "8001"], capture_output=True, text=True, timeout=30,
                          cwd=str(pk)).stdout.split()
    check("updater: started with python -m → restarted with -m (no shadowed imports)",
          len(out2) >= 6 and out2[0] == "A" and out2[2] == "B" and out2[1] == out2[3] and out2[4:6] == ["--port", "8001"], out2)


def t_main(tmp: Path):
    src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    check("main: job history written to a temp file, then renamed (never half-written)", "os.replace(tmp, JOBS_FILE)" in src)
    check("main: the old update endpoint defers to Admin → อัปเดต server in server mode",
          "server mode: use Admin" in src and "_srv.server_on()" in src)


def t_http(tmp: Path):
    try:
        import httpx  # noqa: F401
        from fastapi import FastAPI
        from fastapi.testclient import TestClient
    except ImportError:
        check("http: skipped (fastapi / httpx not installed)", True)
        return
    import threading as _th
    from types import SimpleNamespace
    import server_auth as SA
    import server_config as SC
    import server_routes as R
    sd = tmp / "h_srv"
    SC.save({"enabled": True, "nickname": "NGS9", "results_root": "D:\\Results", "port": 8000}, sd)
    SA.UserStore(sd / "users.json").add("boss", "pw", role="admin")
    SA.UserStore(sd / "users.json").add("bi1", "pw1")
    R.configure(sd)
    gate = FakeGate()
    fm = SimpleNamespace(jobs={}, jobs_lock=_th.Lock(), save_jobs=lambda: None, GATE=gate, TASKS={},
                         RESULTS_DIR=tmp, UPLOAD_DIR=tmp, _LIVE_STATUSES=("running", "queued"))
    app = FastAPI()
    app.middleware("http")(R.auth_middleware)
    app.include_router(R.bind(fm))

    @app.post("/update/apply")
    def _ua():
        return {"ok": True}

    calls = []
    R.S.updater.runner = lambda script, log: (calls.append(1), 0)[1]
    R.S.updater.restarter = lambda: calls.append("restart")
    R.S.updater.delay = 0.01
    R.S.updater.vcs = FakeGit(["abc"])
    R.S.updater.preflight = lambda changed: None
    R.S.updater.dev = lambda: False
    import updater as UPD
    UPD_check = UPD.check_update
    UPD.check_update = lambda: {"available": True, "current_version": "2.59.0", "latest_version": "2.60.0", "changelog": "x"}
    try:
        st = TestClient(app).get("/server/status").json()
        check("http: /server/status carries the update state (public)", st.get("update") == {"active": False}, st)
        u = TestClient(app)
        u.post("/server/login", json={"username": "bi1", "password": "pw1"})
        check("http: a user cannot see or start the update", u.get("/server/admin/update").status_code == 403
              and u.post("/server/admin/update").status_code == 403)
        check("http: the old /update/apply is admin-only in server mode", u.post("/update/apply").status_code == 403)
        a = TestClient(app)
        a.post("/server/login", json={"username": "boss", "password": "pw"})
        info = a.get("/server/admin/update").json()
        check("http: admin sees current / latest / changelog / state / running jobs",
              info["check"]["latest_version"] == "2.60.0" and info["state"]["phase"] == "idle" and info["running"] == [], info)
        fm.jobs["j1"] = {"status": "running", "job_name": "U2BI-200", "owner": "bi1"}
        r = a.post("/server/admin/update")
        check("http: refused (409) while a job runs, with its name and owner", r.status_code == 409
              and r.json().get("running") == ["U2BI-200 (bi1)"], r.text)
        fm.jobs["j1"]["status"] = "completed"
        fm.TASKS["t1"] = {"status": "queued", "job_name": "U2BI-201 · read taxonomy"}
        r = a.post("/server/admin/update")
        check("http: refused while an add-on task waits (tasks live only in memory)", r.status_code == 409
              and "U2BI-201 · read taxonomy (task)" in r.json().get("running", []), r.text)
        fm.TASKS.clear()
        r = a.post("/server/admin/update")
        check("http: started", r.status_code == 200 and r.json()["state"]["phase"] == "updating", r.text)
        check("http: update.sh then restart", wait_for(lambda: calls == [1, "restart"]), calls)
        anon = TestClient(app).get("/server/status").json()["update"]
        check("http: every console sees it, strangers without the admin's name",
              anon.get("last") == "done" or anon.get("active") is not None, anon)
        log = (sd / "file_log.jsonl").read_text(encoding="utf-8")
        check("http: who started it is in the log", '"server_update"' in log and '"boss"' in log)
    finally:
        UPD.check_update = UPD_check


def t_console(tmp: Path):
    page = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    for k in ("/server/admin/update", "อัปเดต server", "server กำลังอัปเดต", "backdrop-filter", "srvUpdWatch",
              "updPill", "/update/info", "/update/run", "srv-upd-bar", "อัปเดตเป็น v", "nga-seen-update", "d.dev_mode", "updWhatsNew(u); updCheck(true)"):
        check(f"console: {k}", k in page)
    st = page[page.find('document.getElementById("stApply").addEventListener'):][:900]
    check("console: the Settings update button opens the same update (not the old /update/apply)", "updOffer(" in st
          and "/update/apply" not in st, st[:300])
    end = page[page.find("function srvUpdEnd"):page.find("function srvUpdWatch")]
    check("console: done → reload (with 'stay on this page'); failed → close, no reload",
          "location.reload()" in end and "อยู่หน้านี้ต่อ" in end and 'u.last === "failed"' in end
          and end.find('u.last === "failed"') < end.find("location.reload()"))
    check("console: a server that does not come back is said so after 2 minutes", "server ยังไม่กลับมา" in page)
    check("console: after Close / Stay it keeps watching for the next update",
          "UPD.timer = null; UPD.gen++;" in end and "srvUpdWatch();" in end)


def t_progress(tmp: Path):
    import server_update as SU
    d = tmp / "pg"
    gate = FakeGate()
    hold = threading.Event()

    def runner(script, log):
        Path(log).write_text("── Step 1: Pulling latest code ──\n  ✓ Code updated\n── Step 2: Rebuilding frontend ──\nvite building\n", encoding="utf-8")
        hold.wait(3)
        return 0
    u = mk(SU, d, runner, delay=0.01)
    u.start("boss", lambda: [], gate.hold, gate.release, gate.active, lambda: None)
    time.sleep(0.15)
    pub = u.public()
    check("progress: % and step number from update.sh's own steps", pub.get("step_n") == 2 and pub.get("step_total") == SU.STEP_TOTAL
          and 20 <= pub.get("pct", 0) <= 60, pub)
    check("progress: the last log lines for logged-in consoles only", "vite building" in pub.get("log", "")
          and "log" not in u.public(with_name=False), pub)
    hold.set()
    check("progress: restarting = 95 %", wait_for(lambda: u.public().get("phase") == "restarting") and u.public()["pct"] == 95)

    import updater as UPD
    vj = {"version": "2.61.0", "release_date": "2026-12-13", "highlights": ["ปุ่มอัปเดตที่หัวจอ", "หลอด %"], "changelog": "x",
          "previous": {"version": "2.60.0", "highlights": ["หน้า Home 3 มิติ"], "changelog": "y",
                       "previous": {"version": "2.59.0", "changelog": "Old one. More text.", "previous": {}}}}
    notes = UPD.release_notes(vj, "2.59.0")
    check("notes: every version newer than the one installed, newest first, Thai highlights",
          [n["version"] for n in notes] == ["2.61.0", "2.60.0"] and notes[0]["items"] == ["ปุ่มอัปเดตที่หัวจอ", "หลอด %"], notes)
    n2 = UPD.release_notes(vj, "2.58.0")
    check("notes: a release without highlights shows the first sentence of its changelog", n2[-1]["items"] == ["Old one."], n2)
    check("notes: nothing newer -> empty", UPD.release_notes(vj, "2.61.0") == [])
    check("notes: up to the installed version only (version.json may already be newer)",
          [n["version"] for n in UPD.release_notes(vj, "2.59.0", upto="2.60.0")] == ["2.60.0"])
    # a long build pushes the step line far back in the log: the bar must not fall back to step 0
    u2 = mk(SU, tmp / "pg2", lambda s, l: 0, delay=0.01)
    u2.log_path.parent.mkdir(parents=True, exist_ok=True)
    u2.log_path.write_text("── Step 3: Installing R packages ──\n" + "compiling x\n" * 2000, encoding="utf-8")
    check("progress: the step survives thousands of build lines after it", u2.step_info()[0] == 3, u2.step_info())
    u2.log_path.write_text(u2.log_path.read_text(encoding="utf-8") + "── Step 4: Next ──\n", encoding="utf-8")
    check("progress: a changed log is read again (cache)", u2.step_info()[0] == 4, u2.step_info())
    here = json.loads((ROOT / "version.json").read_text(encoding="utf-8"))
    check("version.json: this release has short Thai highlights for the what's-new popup",
          isinstance(here.get("highlights"), list) and 1 <= len(here["highlights"]) <= 6
          and all(isinstance(h, str) and 0 < len(h) <= 160 for h in here["highlights"]), here.get("highlights"))


def t_http2(tmp: Path):
    try:
        import httpx  # noqa: F401
        from fastapi import FastAPI
        from fastapi.testclient import TestClient
    except ImportError:
        check("http2: skipped", True)
        return
    import threading as _th
    from types import SimpleNamespace
    import server_auth as SA
    import server_config as SC
    import server_routes as R
    import updater as UPD
    sd = tmp / "h2_srv"
    SC.save({"enabled": False, "nickname": "", "results_root": "D:\\R", "port": 8000}, sd)
    R.configure(sd)
    fm = SimpleNamespace(jobs={}, jobs_lock=_th.Lock(), save_jobs=lambda: None, GATE=FakeGate(), TASKS={},
                         RESULTS_DIR=tmp, UPLOAD_DIR=tmp, _LIVE_STATUSES=("running", "queued"))
    app = FastAPI()
    app.middleware("http")(R.auth_middleware)
    app.include_router(R.bind(fm))
    calls = []
    R.S.updater.runner = lambda script, log: (calls.append(1), 0)[1]
    R.S.updater.restarter = lambda: calls.append("restart")
    R.S.updater.delay = 0.01
    R.S.updater.vcs = FakeGit(["abc"]); R.S.updater.preflight = lambda c: None; R.S.updater.dev = lambda: False
    keep = UPD.check_update
    UPD.check_update = lambda: {"available": True, "current_version": "2.59.0", "latest_version": "2.61.0",
                                "notes": [{"version": "2.61.0", "items": ["a"]}]}
    try:
        c = TestClient(app)
        check("single-PC mode: /server/status carries the update state too (for the progress screen)",
              c.get("/server/status").json().get("update") == {"active": False})
        info = c.get("/update/info")
        check("single-PC mode: /update/info open (no login there), with notes", info.status_code == 200
              and info.json()["check"]["notes"][0]["version"] == "2.61.0", info.text)
        check("/update/info: says whether the backend runs --reload (no button then)", info.json().get("dev_mode") is False)
        UPD.check_update = lambda: {"available": False, "current_version": "2.61.0", "latest_version": "2.61.0"}
        r0 = c.post("/update/run")
        check("/update/run: refused when there is no newer version (anyone may press it; only the admin forces)",
              r0.status_code == 409 and calls == [], (r0.text, calls))
        UPD.check_update = lambda: {"available": True, "current_version": "2.59.0", "latest_version": "2.61.0"}
        r = c.post("/update/run")
        check("single-PC mode: /update/run starts the same update + restart", r.status_code == 200
              and wait_for(lambda: calls == [1, "restart"]), (r.text, calls))
        # what's new: only for the version running now, only for a week
        wait_for(lambda: R.S.updater.state().get("phase") in ("restarting", "done"))
        R.S.updater._save({**R.S.updater.state(), "phase": "done", "from_version": "2.0.0",
                            "to_version": R._RUNNING_VERSION or R._version(), "finished_at": time.time()})
        st = c.get("/server/status").json()["update"]
        check("what's new: notes for the update that is running now", st.get("last") == "done" and st.get("notes"), st)
        R.S.updater._save({**R.S.updater.state(), "to_version": "1.0.0"})
        check("what's new: none when another version runs now (updated by hand later)",
              "notes" not in c.get("/server/status").json()["update"])
        R.S.updater._save({**R.S.updater.state(), "to_version": R._RUNNING_VERSION or R._version(),
                            "finished_at": time.time() - 8 * 86400})
        check("what's new: none after a week", "notes" not in c.get("/server/status").json()["update"])
        SC.save({"enabled": True, "nickname": "N", "results_root": "D:\\R", "port": 8000}, sd)
        SA.UserStore(sd / "users.json").add("bi1", "pw1")
        u = TestClient(app)
        u.post("/server/login", json={"username": "bi1", "password": "pw1"})
        check("server mode: any logged-in user may update from the Home button; not without login",
              u.get("/update/info").status_code == 200 and TestClient(app).get("/update/info").status_code == 401
              and TestClient(app).post("/update/run").status_code == 401)
    finally:
        UPD.check_update = keep


def t_remote(tmp: Path):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "backend"))
    import updater as UP
    seen = []

    class _R:
        def __init__(self, out, rc=0):
            self.stdout, self.returncode = out, rc

    class _Resp:
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def read(self):
            return b'{"version": "9.9.9"}'
    _run, _open = UP.subprocess.run, UP.request.urlopen
    try:
        UP.request.urlopen = lambda req, timeout=8: (seen.append(req.full_url), _Resp())[1]
        UP.subprocess.run = lambda *a, **k: _R("0123456789abcdef0123456789abcdef01234567\trefs/heads/main\n")
        v = UP._fetch_remote_version()
        UP.subprocess.run = lambda *a, **k: _R("", 128)
        UP._fetch_remote_version()
    finally:
        UP.subprocess.run, UP.request.urlopen = _run, _open
    check("update check: version.json read at the commit main points at (no 5-min CDN cache), else at main",
          v.get("version") == "9.9.9" and seen[0].endswith("/0123456789abcdef0123456789abcdef01234567/version.json")
          and seen[1].endswith("/main/version.json"), seen)


SECTIONS = [("remote", t_remote), ("gate", t_gate), ("updater", t_updater), ("main", t_main), ("http", t_http), ("progress", t_progress),
            ("http2", t_http2), ("console", t_console)]


def main():
    print("Server update from the Admin page")
    tmp = Path(tempfile.mkdtemp(prefix="srvupd_"))
    for name, fn in SECTIONS:
        try:
            fn(tmp)
        except Exception:
            check(f"{name}: section ran", False, traceback.format_exc())


if __name__ == "__main__":
    main()
    print("\n" + ("all server update checks passed" if not FAILS else f"{len(FAILS)} FAILED"))
    sys.exit(1 if FAILS else 0)
