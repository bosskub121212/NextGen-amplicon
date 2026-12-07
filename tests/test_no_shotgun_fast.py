#!/usr/bin/env python3
"""The shotgun metagenome pipeline was removed in v2.46.0 (project dropped): nothing of it is
left in the app, licence keys issued before still decode the same, and old shotgun jobs are
hidden instead of crashing the job list."""
from __future__ import annotations
import re, sys, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


def main():
    print("Shotgun removed (v2.46.0)")
    try:
        gone = [p for p in ("backend/shotgun_pipeline.py", "backend/shotgun_report.py", "backend/shotgun_mags.py",
                            "backend/shotgun_func.py", "backend/shotgun_amr.py", "setup_shotgun.sh",
                            "tests/test_func_fast.py", "tests/run_shotgun_mock.py", "tests/run_shotgun_mock.sh",
                            "tests/run_func_e2e.py", "tests/mock/simulate_shotgun.py") if (ROOT / p).exists()]
        check("shotgun modules, setup script and shotgun tests are gone", not gone, gone)
        m = (ROOT / "backend" / "main.py").read_text()
        check("main.py: no SHOTGUN branch, no sg_* settings, no Kraken 2 / HUMAnN helpers",
              'elif marker == "SHOTGUN"' not in m and not re.search(r"^\s+sg_\w+\s*:", m, re.M)
              and "_kraken2_indexes" not in m and "_humann_status" not in m and "shotgun_pipeline" not in m)
        check("main.py: a SHOTGUN job is refused with a reason", "removed in v2.46.0" in m)
        check("main.py: old SHOTGUN jobs hidden from history / queue, 410 when opened",
              "def _visible_job(" in m and "status_code=410" in m)
        rq = m[m.index("def _requeue_waiting()"):m.index("def _startup_requeue")]
        check("main.py: a SHOTGUN job still queued at a restart is not put back in the queue",
              "_visible_job(" in rq and "removed in v2.46.0" in rq)
        f = (ROOT / "frontend-beta" / "index.html").read_text()
        check("console: no Shotgun menu item, form or setup_shotgun.sh hint",
              'key:"Shotgun"' not in f and "shotgunSpec" not in f and "setup_shotgun.sh" not in f
              and "sg_kraken_db" not in f)
        import license as LI
        check("licence: bit 9 stays reserved (issued keys decode as before)",
              ("Shotgun", 9) in LI.PIPELINES and LI.ALL_MASK == 4095)   # v2.53.0: + Sanger bit 11
        import hashlib
        check("licence: license.py pinned (v2.48.0 adds PopGen bit 10), Shotgun dropped only from what the "
              "console is told (/license/status, /license/activate)",
              hashlib.md5((ROOT / "backend" / "license.py").read_bytes()).hexdigest()[:8] == "f8d44708"
              and m.count("_drop_removed(check_license())") == 2 and m.count("_drop_removed(activate_license(") == 2
              and '_REMOVED_PIPELINES = {"Shotgun"}' in m)
        rb = (ROOT / "backend" / "report_builder.py").read_text()
        check("report_builder: no shotgun run kind", '"shotgun"' not in rb and "shotgun_report" not in rb)
        # tools/keygen.py is local-only (.gitignore: never synced or pushed), so it is not checked here
        fast = (ROOT / "tests" / "test_fast.py").read_text()
        check("test_fast: no shotgun checks, this check registered",
              "test_func_fast" not in fast and "shotgun_pipeline" not in fast and "test_no_shotgun_fast" in fast)
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
