#!/usr/bin/env python3
"""upgrade.sh (bring an older install up to the current release): check mode changes nothing and names
what is missing; the parts map to the program's own setup scripts."""
import os, re, subprocess, sys, tempfile, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def sh(cmd, env=None, cwd=None):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True, env=env, cwd=cwd, timeout=120)


def main():
    print("Upgrade of an older install (upgrade.sh)")
    try:
        up = ROOT / "upgrade.sh"
        src = up.read_text()
        check("upgrade.sh: bash syntax", sh(f"bash -n {up}").returncode == 0)
        check("upgrade.sh: every part goes through the program's own setup script",
              all(k in src for k in ("update.sh", "setup_amplicon_report.sh", "install_extensions.sh", "install_lulu.sh",
                                     "setup_qiime2.sh", "setup_popgen.sh", "setup_wgs.sh\" --tools-only",
                                     "setup_wgs.sh\" --dbs-only", "download_databases.sh\" --silva138 --gtdb --unite-euk --fishmito",
                                     "requirements.txt", "6f38e42f7012571a13a5f9ecaca10966")))
        if not sh("command -v git").stdout.strip():
            print("  skip  check mode (no git here)")
            return
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            o, home = t / "origin", t / "home"
            o.mkdir(); home.mkdir()
            g = "git -c user.email=t@t -c user.name=t"
            sh(f"git init -q -b main . && mkdir backend && echo '{{\"version\":\"9.9.9\"}}' > version.json "
               f"&& echo 'fastapi' > backend/requirements.txt && git add -A && {g} commit -qm new", cwd=o)
            sh(f"git clone -q {o} r16s-app && cd r16s-app && echo '{{\"version\":\"2.0.13\"}}' > version.json "
               f"&& {g} commit -qam old", cwd=home)
            env = dict(os.environ, HOME=str(home))
            r = sh(f"bash {up} --check --skip-wgs", env=env)
            out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
            app = home / "r16s-app"
            check("check mode: exit 0, names the version gap and the parts to install",
                  r.returncode == 0 and "2.0.13 → 9.9.9" in out and "To install" in out and "code" in out
                  and "Nothing was changed" in out, out)
            check("check mode: nothing written (no log, no venv, version.json untouched)",
                  not (app / "upgrade.log").exists() and not (app / "venv").exists()
                  and "2.0.13" in (app / "version.json").read_text())
            check("check mode: --skip-wgs leaves WGS out", "ONT WGS" not in out, out)
            r2 = sh(f"bash {up} --check --app {t}/nowhere", env=env)
            check("no program folder: says so, exit 1", r2.returncode == 1 and "no program at" in r2.stdout)
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
