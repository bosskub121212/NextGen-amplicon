"""LAN server mode — update this server from the Admin page, then restart the backend in place (v2.59).

update.sh runs exactly as an admin runs it by hand. When it succeeds the backend process replaces itself
(os.execv) with a fresh one: the same process, so the Windows start-up task that waits on it keeps running
and the LAN port forwarding stays — nothing has to be done in PowerShell. While it works the job queue is
held (new and waiting jobs start after the restart) and /server/status tells every open console to show a
"server is updating" screen. The state survives the restart in backend/server/update_state.json.

Safety: the commit before the update is recorded. If update.sh fails, the new Python packages cannot be
installed, the new code does not compile, or a job started meanwhile, the code goes back to that commit and
the backend is NOT restarted (the running version stays consistent with the files on disk).
"""
from __future__ import annotations

import hashlib
import json
import multiprocessing
import os
import re
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

STATE = "update_state.json"
LOG = "update.log"
ACTIVE = ("updating", "restarting")
HOLD_LABEL = "Queued — the server is updating; starts after the restart"
SCRIPT_TIMEOUT = 30 * 60
STEP_TOTAL = 6          # update.sh's 4 steps + Python packages + checking the new code (see _preflight)
_STEP = re.compile(r"Step (\d+):\s*([^─\n]+)")


class Refused(Exception):
    def __init__(self, msg: str, running=None):
        super().__init__(msg)
        self.running = list(running or [])


def dev_mode() -> bool:
    """uvicorn --reload (development): its watcher restarts the worker on every pulled file — not supported."""
    args = list(getattr(sys, "orig_argv", None) or sys.argv)
    return "--reload" in args or multiprocessing.parent_process() is not None


def exec_self() -> None:
    """Restart this process in place: same PID, same arguments (venv/bin/uvicorn backend.main:app ...)."""
    try:
        sys.stdout.flush()
        sys.stderr.flush()
    except Exception:
        pass
    # the command line exactly as it was started (python 3.10+): "-m uvicorn" stays "-m uvicorn" — re-running
    # uvicorn/__main__.py as a script would put the uvicorn folder first on the path and break its imports
    args = list(getattr(sys, "orig_argv", None) or [sys.executable] + sys.argv)
    os.execv(sys.executable, [sys.executable] + args[1:])


class Updater:
    def __init__(self, server_dir, app_dir, version_fn, runner=None, restarter=None, delay: float = 2.0,
                 vcs=None, preflight=None, dev=None):
        self.dir = Path(server_dir)
        self.app = Path(app_dir)
        self.version = version_fn
        self.runner = runner or self._run_script
        self.restarter = restarter or exec_self
        self.delay = delay                    # let the consoles see "restarting" before the server goes away
        self.vcs = vcs or _Git(self.app)
        self.preflight = preflight or self._preflight
        self.dev = dev or dev_mode
        self._lock = threading.Lock()
        self.thread: threading.Thread | None = None

    # ── files ────────────────────────────────────────────────────────────────
    @property
    def state_path(self) -> Path:
        return self.dir / STATE

    @property
    def log_path(self) -> Path:
        return self.dir / LOG

    def state(self) -> dict:
        try:
            d = json.loads(self.state_path.read_text(encoding="utf-8"))
            if isinstance(d, dict) and d.get("phase"):
                return d
        except Exception:
            pass
        return {"phase": "idle"}

    def _save(self, st: dict) -> None:
        self.dir.mkdir(parents=True, exist_ok=True)
        tmp = self.state_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(st, ensure_ascii=False, indent=1), encoding="utf-8")
        os.replace(tmp, self.state_path)

    def _log_text(self) -> str:
        """The whole log, read again only when it changed (every console polls /server/status)."""
        try:
            s = self.log_path.stat()
            key = (str(self.log_path), s.st_mtime_ns, s.st_size)
            if getattr(self, "_log_cache", (None,))[0] != key:
                self._log_cache = (key, self.log_path.read_text(encoding="utf-8", errors="replace"))
            return self._log_cache[1]
        except OSError:
            return ""

    def log_tail(self, n: int = 40) -> str:
        return "\n".join(self._log_text().splitlines()[-n:])

    def step_info(self):
        """(number, label) of the step update.sh is on, from its own "── Step N: …" lines; (0, "") before the first.
        The whole log: a long npm/R build must not push the step line out and send the bar back."""
        found = _STEP.findall(self._log_text())
        if not found:
            return 0, ""
        n, label = found[-1]
        return int(n), label.strip()

    def step(self) -> str:
        n, label = self.step_info()
        return f"ขั้นที่ {n}/{STEP_TOTAL}: {label}" if n else ""

    # ── what every console sees (/server/status) ─────────────────────────────
    def public(self, with_name: bool = True) -> dict:
        """with_name: the admin's name only for logged-in users (the status is public on the LAN)."""
        st = self.state()
        ph = st.get("phase")
        if ph not in ACTIVE:
            out = {"active": False}
            if ph in ("done", "failed"):
                out["last"] = ph                 # an open "updating" screen: reload (done) or just close (failed)
                if st.get("to_version"):
                    out["to_version"] = st["to_version"]
            return out
        n, _ = self.step_info()
        pct = 95 if ph == "restarting" else int(round(min(90, 3 + 87 * max(0, n - 0.5) / STEP_TOTAL)))
        out = {"active": True, "phase": ph, "step": self.step() if ph == "updating" else "",
               "step_n": n if ph == "updating" else STEP_TOTAL, "step_total": STEP_TOTAL, "pct": pct,
               "started_at": st.get("started_at"), "from_version": st.get("from_version", "")}
        if with_name:
            out["by"] = st.get("by", "")
            out["log"] = self.log_tail(8)
        return out

    # ── after a (re)start of the backend ────────────────────────────────────
    def after_boot(self) -> None:
        st = self.state()
        ph = st.get("phase")
        if ph == "restarting":
            st.update(phase="done", to_version=self.version(), finished_at=time.time())
            self._save(st)
        elif ph == "updating":                # the backend stopped while update.sh ran
            st.update(phase="failed", finished_at=time.time(),
                      error="backend หยุดระหว่างรัน update.sh — กดอัปเดตอีกครั้ง หรือรัน bash ~/r16s-app/update.sh ที่เครื่อง server")
            self._save(st)

    # ── start ────────────────────────────────────────────────────────────────
    def start(self, by: str, busy, hold, release, active, save_jobs, lock=None) -> dict:
        """busy(): names of running jobs / waiting add-on tasks (refused when any; asked again just before the
        restart). hold / release / active: the job queue. lock: held while the jobs are saved and the process
        is replaced, so no other thread is half-way through writing them."""
        with self._lock:
            if self.state().get("phase") in ACTIVE and self.thread is not None and self.thread.is_alive():
                raise Refused("กำลังอัปเดตอยู่แล้ว")
            if self.dev():
                raise Refused("backend นี้รันแบบ --reload (โหมดพัฒนา) — อัปเดตด้วย update.sh ที่เครื่องนี้")
            running = busy()
            if running:
                raise Refused("มีงานกำลังรันอยู่ — อัปเดตได้เมื่องานจบ (งานที่รอคิวไม่เป็นไร)", running)
            hold(HOLD_LABEL)
            if active() > 0:                  # a job got through the queue just now
                release()
                raise Refused("มีงานเพิ่งเริ่มรัน — อัปเดตได้เมื่องานจบ")
            st = {"phase": "updating", "by": by, "started_at": time.time(), "from_version": self.version()}
            self._save(st)
            try:
                self.log_path.write_text("", encoding="utf-8")
            except OSError:
                pass
            self.thread = threading.Thread(target=self._work, args=(busy, release, save_jobs, lock), daemon=True)
            self.thread.start()
            return st

    def _note(self, text: str) -> None:
        try:
            with open(self.log_path, "a", encoding="utf-8") as f:
                f.write(text.rstrip("\n") + "\n")
        except OSError:
            pass

    def _fail(self, why: str, release, old: str) -> None:
        """No restart. The code goes back to the commit it had, so the files match the running backend."""
        back = ""
        try:
            if old and self.vcs.head() != old:
                self.vcs.reset(old)
                back = " — ย้อนโค้ดกลับเป็นเวอร์ชันเดิมแล้ว server ยังใช้งานได้ตามปกติ"
                self._note(f"[update] reset to {old}")
        except Exception as e:
            back = f" — ย้อนโค้ดกลับไม่สำเร็จ ({e}): รัน bash ~/r16s-app/update.sh ที่เครื่อง server"
        st = self.state()
        st.update(phase="failed", finished_at=time.time(), error=why + back)
        self._save(st)
        release()

    def _work(self, busy, release, save_jobs, lock) -> None:
        old = ""
        try:
            old = self.vcs.head()
        except Exception as e:
            self._note(f"[update] cannot read the current commit: {e}")
        req = self.app / "backend" / "requirements.txt"
        req_before = _digest(req)
        try:
            rc = self.runner(self.app / "update.sh", self.log_path)
        except Exception as e:
            rc = -1
            self._note(str(e))
        if rc != 0:
            return self._fail(self.log_tail(12) or f"update.sh exit {rc}", release, old)
        why = None
        try:
            why = self.preflight(req_before != _digest(req))
        except Exception as e:
            why = f"ตรวจโค้ดใหม่ไม่ผ่าน: {e}"
        if why:
            self._note(why)
            return self._fail(why, release, old)
        st = self.state()
        st.update(phase="restarting")
        self._save(st)
        time.sleep(self.delay)
        # only the last look, the save and the exec run under the jobs lock; failing (git reset, the queue's own
        # lock) happens after it is let go — queued jobs take the queue's lock and then the jobs lock
        late, err = [], None
        held = lock.acquire(timeout=30) if lock is not None else False
        try:
            late = busy()
            if not late:
                try:
                    save_jobs()
                except Exception:
                    pass
                try:
                    self.restarter()          # does not return when it works
                except Exception as e:
                    err = e
        finally:
            if held:
                lock.release()
        if late:                              # started meanwhile outside the queue (e.g. QIIME2)
            return self._fail("มีงานเริ่มรันระหว่างอัปเดต: " + ", ".join(late) + " — กดอัปเดตอีกครั้งเมื่องานจบ",
                              release, old)
        if err is not None:
            return self._fail(f"รีสตาร์ตไม่สำเร็จ ({err})", release, old)

    def _preflight(self, requirements_changed: bool) -> str | None:
        """Before the restart: new Python packages installed, every backend file compiles. None = fine."""
        py = sys.executable
        env = dict(os.environ, PIP_DISABLE_PIP_VERSION_CHECK="1")
        with open(self.log_path, "a", encoding="utf-8") as f:
            if requirements_changed:
                f.write("── Step 5: Python packages (requirements.txt changed) ──\n")
                f.flush()
                r = subprocess.run([py, "-m", "pip", "install", "-q", "-r", str(self.app / "backend" / "requirements.txt")],
                                   cwd=str(self.app), stdout=f, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                   env=env, timeout=SCRIPT_TIMEOUT)
                if r.returncode != 0:
                    return "ติดตั้ง Python package ใหม่ไม่สำเร็จ (ดู log)"
            f.write("── Step 6: Checking the new code ──\n")
            f.flush()
            r = subprocess.run([py, "-m", "compileall", "-q", "backend"], cwd=str(self.app), stdout=f,
                               stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, timeout=600)
            if r.returncode != 0:
                return "โค้ดใหม่มีข้อผิดพลาด (compile ไม่ผ่าน — ดู log)"
            r = subprocess.run([py, "-c", _SMOKE], cwd=str(self.app), stdout=f, stderr=subprocess.STDOUT,
                               stdin=subprocess.DEVNULL, timeout=120)
            if r.returncode != 0:
                return "โหลดโค้ดใหม่ไม่ได้ (import ไม่ผ่าน — ดู log)"
        return None

    def _run_script(self, script: Path, log: Path) -> int:
        env = dict(os.environ, GIT_TERMINAL_PROMPT="0", GIT_SSH_COMMAND="ssh -oBatchMode=yes")
        with open(log, "a", encoding="utf-8") as f:
            p = subprocess.Popen(["bash", str(script)], cwd=str(self.app), stdout=f, stderr=subprocess.STDOUT,
                                 stdin=subprocess.DEVNULL, env=env, start_new_session=True)
            try:
                return p.wait(timeout=SCRIPT_TIMEOUT)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(p.pid, signal.SIGKILL)       # bash and everything it started (git, npm, Rscript)
                except OSError:
                    pass
                p.wait()
                f.write(f"\nupdate.sh did not finish within {SCRIPT_TIMEOUT // 60} min\n")
                return -9


# every module main.py imports at load time must be findable (importing main itself would start its queue);
# imports inside try / except are optional and skipped
_SMOKE = r"""
import ast, importlib.util, sys
sys.path.insert(0, 'backend')
import fastapi, uvicorn, server_routes, updater
tree = ast.parse(open('backend/main.py', encoding='utf-8').read())
optional = set()
for n in ast.walk(tree):
    if isinstance(n, ast.Try):
        for m in ast.walk(n):
            optional.add(id(m))
missing = []
for n in ast.walk(tree):
    if id(n) in optional or isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
        continue
    names = [a.name for a in n.names] if isinstance(n, ast.Import) else \
            [n.module] if isinstance(n, ast.ImportFrom) and n.module and not n.level else []
    for name in names:
        top = name.split('.')[0]
        if importlib.util.find_spec(top) is None:
            missing.append(top)
if missing:
    print('missing modules for main.py:', ', '.join(sorted(set(missing))))
    sys.exit(1)
"""


def _digest(p: Path) -> str:
    try:
        return hashlib.sha256(p.read_bytes()).hexdigest()
    except OSError:
        return ""


class _Git:
    def __init__(self, app: Path):
        self.app = app

    def head(self) -> str:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(self.app), capture_output=True, text=True,
                              timeout=30, check=True).stdout.strip()

    def reset(self, rev: str) -> None:
        """Back to rev. Files the newer commits added would stay behind as untracked and make the next
        git pull refuse ("untracked working tree files would be overwritten"): they go too."""
        added = subprocess.run(["git", "diff", "--name-only", "--diff-filter=A", rev, "HEAD"], cwd=str(self.app),
                               capture_output=True, text=True, timeout=60).stdout.splitlines()
        subprocess.run(["git", "reset", "-q", "--hard", rev], cwd=str(self.app), capture_output=True, text=True,
                       timeout=120, check=True)
        for rel in added:
            f = self.app / rel.strip()
            try:
                if rel.strip() and f.is_file():
                    f.unlink()
            except OSError:
                pass
