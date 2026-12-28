#!/usr/bin/env python3
"""setup_shotgun.sh --index: the archive on another drive, and the Windows drive under the WSL disk watched.

NGS2: df in WSL said 575 GB free; the disk is a file on D:, with 88 GB left there. Everything outside the script is a stub."""
from __future__ import annotations

import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[-700:]}"))
    if not cond:
        FAILS.append(name)


def exe(p: Path, body: str):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("#!/usr/bin/env bash\n" + body)
    p.chmod(0o755)


def world(tmp: Path, free: str, slow: bool = False) -> dict:
    """free: what D: has left, one number per question asked of it (the last one stays)."""
    app = tmp / "app"
    (app / "backend" / "databases").mkdir(parents=True)
    shutil.copy(ROOT / "setup_shotgun.sh", app / "setup_shotgun.sh")
    h = tmp / "home"
    for t in ("kraken2", "hostile"):
        exe(h / "miniconda3" / "envs" / "ngamp-meta" / "bin" / t, "echo 2\n")
    b = tmp / "bin"
    (tmp / "free").write_text("\n".join(free.split()) + "\n")
    with tarfile.open(tmp / "index.tgz", "w:gz") as t:
        for n in ("hash.k2d", "opts.k2d", "taxo.k2d", "database150mers.kmer_distrib"):
            i = tarfile.TarInfo(n)
            i.size = 100
            t.addfile(i, io.BytesIO(b"x" * 100))
    for c in ("conda", "mamba"):
        exe(b / c, f"echo {h}/miniconda3\n")
    exe(b / "powershell.exe", 'printf "D:\\\\wsl\\\\ubuntu\\r\\n"\n')
    exe(b / "mountpoint", '[[ "$2" == /mnt/d ]]\n')
    exe(b / "df", f"""for a; do last="$a"; done
echo Avail
if [[ "$last" == /mnt/d ]]; then
  head -1 {tmp}/free
  [[ $(wc -l < {tmp}/free) -gt 1 ]] && sed -i 1d {tmp}/free
else echo 575G; fi
""")
    exe(b / "curl", f"""if [[ "$1" == -fsIL ]]; then printf 'HTTP/1.1 200 OK\\r\\nContent-Length: 103079215104\\r\\n'; exit 0; fi
while [[ $# -gt 0 ]]; do [[ "$1" == -o ]] && out="$2"; shift; done
{'exec sleep 30' if slow else f'cp {tmp}/index.tgz "$out"'}
""")
    return dict(os.environ, HOME=str(h), PATH=f"{b}:{os.environ['PATH']}", K2_NAME="k2_pluspf_20261022", GUARD_EVERY="0.2",
                WSL_DISTRO_NAME="Ubuntu", CONDA_EXE="")


def go(tmp: Path, env: dict, *a):
    p = subprocess.run(["bash", str(tmp / "app" / "setup_shotgun.sh"), "--index", "pluspf", "--no-host", "--db-dir",
                        str(tmp / "k2"), *a], env=env, capture_output=True, text=True, timeout=60)
    return p.returncode, p.stdout + p.stderr


def main():
    print("setup_shotgun.sh: a full Kraken 2 index on a small drive")
    try:
        with tempfile.TemporaryDirectory() as t:
            tmp = Path(t)
            rc, o = go(tmp, world(tmp, "88"), "--tmp-dir", str(tmp / "other"))
            d = tmp / "k2" / "k2_pluspf_20261022"
            check("installed, with the archive on the other drive and gone afterwards", rc == 0 and (d / "hash.k2d").exists()
                  and (tmp / "other").is_dir() and not list((tmp / "other").iterdir()), o)
            check("it says which drive the WSL disk is on and what is left there", "D:" in o and "88 GB free there" in o, o)
            check("and is registered", json.loads((tmp / "app/backend/databases/db_paths.json").read_text())["kraken2_db"] == str(d))
        with tempfile.TemporaryDirectory() as t:
            tmp = Path(t)
            rc, o = go(tmp, world(tmp, "88 88 60 39", slow=True))
            check("D: running low stops the download at once", rc == 1 and "fell under 40 GB" in o, (rc, o))
        with tempfile.TemporaryDirectory() as t:
            tmp = Path(t)
            env = world(tmp, "88 88 88 88 30")
            exe(tmp / "bin" / "tar", 'for a; do last="$a"; done; echo x > "$last/hash.k2d"; exec sleep 30\n')
            env["GUARD_EVERY"] = "0.4"
            rc, o = go(tmp, env, "--tmp-dir", str(tmp / "other"))
            check("running low while unpacking: no half index is left, the archive is kept", rc == 1 and "fell under" in o
                  and not (tmp / "k2" / "k2_pluspf_20261022").exists() and len(list((tmp / "other").iterdir())) == 1
                  and not (tmp / "app/backend/databases/db_paths.json").exists(), (rc, o))
        with tempfile.TemporaryDirectory() as t:
            tmp = Path(t)
            rc, o = go(tmp, world(tmp, "25"))
            check("with D: low from the start nothing is downloaded", rc == 1 and "only 25 GB free" in o, (rc, o))
        with tempfile.TemporaryDirectory() as t:
            tmp = Path(t)
            rc, o = go(tmp, world(tmp, "88"), "--tmp-dir", "/mnt/q/tmp")
            check("a drive that is not mounted is refused, not filled into the WSL disk", rc == 1 and "/mnt/q is not mounted" in o
                  and not Path("/mnt/q").exists(), (rc, o))
    except Exception:
        traceback.print_exc()
        FAILS.append("test_setup_index_fast crashed")
    print("All index-setup checks passed" if not FAILS else f"{len(FAILS)} failed: {', '.join(FAILS)}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
