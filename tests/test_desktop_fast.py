#!/usr/bin/env python3
"""Desktop installer / launcher, WSL side: desktop/desktop_check.sh (start-up checks) and
desktop/install_desktop.sh (one-go installer: ordered steps, @@ progress lines, resumable)."""
from __future__ import annotations
import os, subprocess, sys, tempfile, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAILS = []
STEPS = ["repo", "conda", "base", "java", "extensions", "amplicon_tools", "lulu", "amplicon_dbs", "emu_db", "wgs", "wgs_readtax",
         "popgen", "check"]


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"  {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def sh(script, args, home, env=None):
    e = {"HOME": str(home), "PATH": os.environ.get("PATH", "/usr/bin:/bin"), **(env or {})}
    p = subprocess.run(["bash", str(ROOT / "desktop" / script)] + args, capture_output=True, text=True,
                       env=e, timeout=60)
    return p.returncode, p.stdout + p.stderr


def main():
    print("Desktop (WSL side)")
    try:
        ck = ROOT / "desktop" / "desktop_check.sh"
        ins = ROOT / "desktop" / "install_desktop.sh"
        check("desktop_check.sh and install_desktop.sh exist", ck.exists() and ins.exists())
        if not (ck.exists() and ins.exists()):
            return
        with tempfile.TemporaryDirectory() as t:
            home = Path(t)
            rc, out = sh("desktop_check.sh", [], home)
            ids = [l.split()[1] for l in out.splitlines() if l.startswith("@@CHECK ")]
            check("check: one @@CHECK line per check, in order",
                  ids == ["app", "version", "venv", "env_amp", "env_r", "env_emu", "env_wgs", "databases"], out)
            check("check: nothing installed -> app and venv fail, exit 0",
                  rc == 0 and "@@CHECK app fail" in out and "@@CHECK venv fail" in out, out)
            app = home / "r16s-app"
            (app / "backend" / "databases").mkdir(parents=True)
            (app / "version.json").write_text('{"version": "9.9.9"}')
            (app / "venv" / "bin").mkdir(parents=True)
            (app / "venv" / "bin" / "uvicorn").write_text("")
            silva = home / "silva.fa.gz"
            silva.write_text("x")
            (app / "backend" / "databases" / "db_paths.json").write_text('{"silva": "%s"}' % silva)
            for env, tool in (("ngamp-amp", "blastn"), ("emu", "emu"), ("ngamp-wgs", "flye")):
                b = home / "miniconda3" / "envs" / env / "bin"
                b.mkdir(parents=True)
                (b / tool).write_text("")
            rc, out = sh("desktop_check.sh", [], home, {"NGAMP_SKIP_R": "1"})
            check("check: a complete fake install passes every check and reports the version",
                  "fail" not in out and "@@VERSION 9.9.9" in out, out)
        with tempfile.TemporaryDirectory() as t:
            home = Path(t)
            rc, out = sh("install_desktop.sh", ["--dry-run"], home)
            st = [l.split()[2] for l in out.splitlines() if l.startswith("@@STEP ")]
            check("install: --dry-run lists the 13 steps in order", st == STEPS, st)
            check("install: --dry-run ends with @@PCT 100 and @@DONE", "@@PCT 100" in out and "@@DONE" in out, out)
            env = {"NGAMP_DESKTOP_STUB": "1", "NGAMP_FAIL_STEP": "amplicon_dbs"}
            rc, out = sh("install_desktop.sh", [], home, env)
            check("install: a failing step stops the run with @@FAIL <step> and exit 1",
                  rc == 1 and "@@FAIL amplicon_dbs" in out and "@@DONE" not in out, out)
            state = (home / ".ngamp_install_state").read_text().split()
            check("install: steps done before the failure are kept in ~/.ngamp_install_state",
                  state == STEPS[:STEPS.index("amplicon_dbs")], state)
            rc, out = sh("install_desktop.sh", [], home, {"NGAMP_DESKTOP_STUB": "1"})
            ran = [l.split()[2] for l in out.splitlines() if l.startswith("@@STEP ") and "skip" not in l]
            check("install: a re-run skips what is done and carries on from the failed step",
                  rc == 0 and "@@DONE" in out and ran == STEPS[STEPS.index("amplicon_dbs"):], ran)
        txt = ck.read_text() + ins.read_text()
        check("desktop scripts: nothing for shotgun", "shotgun" not in txt.lower() and "kraken" not in txt.lower())
        check("install: conda is Miniforge (conda-forge only: no Anaconda terms to accept in a non-interactive run)",
              "Miniforge3-Linux-x86_64.sh" in ins.read_text() and "Miniconda3" not in ins.read_text())
        check("install: Emu database rrnDB v5.10 + NCBI March 2026 from OSF (project 32sh5), md5-checked, registered as emu_db_mar2026",
              all(k in ins.read_text() for k in ("https://osf.io/download/thxve/", "https://osf.io/download/ahksz/",
                  "6f38e42f7012571a13a5f9ecaca10966", "e06ceeff3126304a4e43e71167bd9282", "emu_db_mar2026")))
        check("install: every database set requested (gtdb, fishmito, unite-euk, silva138) and WGS read taxonomy",
              all(k in ins.read_text() for k in ("--gtdb", "--fishmito", "--unite-euk", "--silva138", "--readtax")))
        import re as _re
        core = (ROOT / "desktop" / "launcher" / "Core.cs").read_text(encoding="utf-8")
        eta = [(n, int(w)) for n, w, _m in _re.findall(r'\{"([a-z_]+)", new\[\] \{(\d+), (\d+)\}\}', core)]
        sh_steps = [(m.group(1), int(m.group(2))) for m in
                    _re.finditer(r'^\s*(?:STEPS=\( )?"([a-z_]+)\s+(\d+)\s', ins.read_text(), _re.M)]
        check("installer window: its step list (% share, minutes left) is the same as install_desktop.sh",
              eta == sh_steps and [n for n, _ in eta] == STEPS, (eta, sh_steps))
        ms = (ROOT / "desktop" / "launcher" / "MainWindow.cs").read_text(encoding="utf-8")
        sp = (ROOT / "desktop" / "launcher" / "Splash.cs").read_text(encoding="utf-8")
        check("launcher: own window (WebView2, Edge app window only as fallback), existing install in any WSL distro",
              "CoreWebView2Environment" in ms and "AppWindow.Open()" in ms and "Wsl.PickDistro" in sp
              and "test -f ~/r16s-app/backend/main.py" in sp)
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
