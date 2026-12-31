"""A Kraken 2 index larger than the RAM: Kraken 2 on the part of it the reads need (k2sub/).

Kraken 2 looks minimizers up at random places of hash.k2d. With --memory-mapping an index that does not fit in RAM is
read from disk page by page: PlusPF (108 GB) on a 78 GB machine did 7 % of one sample in ten hours. k2sub lists the
minimizers of the reads, goes through hash.k2d once from start to end, and writes the cells they find as a small index
of the same format; the unchanged Kraken 2 then runs on that one from RAM. Bracken keeps using the full index' files."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXE = HERE / "k2sub" / "k2sub"
FILES = ("opts.k2d", "taxo.k2d")


def mem_available() -> int:
    try:
        return next(int(ln.split()[1]) * 1024 for ln in open("/proc/meminfo") if ln.startswith("MemAvailable:"))
    except Exception:
        return 0


def fits(db: Path) -> bool:
    """The whole index can be loaded in the memory that is free now (True when that cannot be told)."""
    try:
        m = mem_available()
        return not m or (Path(db) / "hash.k2d").stat().st_size <= 0.9 * m
    except OSError:
        return True


def ready() -> bool:
    if not EXE.is_file():
        return False
    try:
        if not os.access(EXE, os.X_OK):
            EXE.chmod(0o755)
        return subprocess.run([str(EXE), "--version"], capture_output=True, timeout=30).returncode == 0
    except (OSError, subprocess.SubprocessError):
        return False


def reduced(db: Path, reads: list, dest: Path, threads: int, logfile: Path, log) -> dict | None:
    """The small index for these reads in `dest` -> what k2sub counted, or None (the reason is in the log)."""
    db, dest = Path(db), Path(dest)
    shutil.rmtree(dest, ignore_errors=True)
    dest.mkdir(parents=True)
    free = mem_available() or 16 << 30
    disk = shutil.disk_usage(dest).free
    # Three quarters of the free memory at most: ~2.5 GB of buffers, the minimizers with what they find (--mem), then
    # what they find (12 bytes each, half a table's cells at most) beside the table. Kraken 2 loads that table afterwards.
    mem = max(0.5, (0.45 * free - 2.5e9) / 1e9)
    table = max(0.5, min(0.25 * free, 0.5 * disk) / 1e9)
    cmd = [str(EXE), "--db", str(db), "--out", str(dest), "--mem", f"{mem:.1f}", "--table", f"{table:.1f}",
           "--threads", str(threads)] + [str(r) for r in reads]
    log("  $ k2sub " + " ".join(cmd[1:])[:500])
    logfile.parent.mkdir(parents=True, exist_ok=True)
    with open(logfile, "a") as lf:
        lf.write(f"\n### {' '.join(cmd)}\n")
        lf.flush()
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=lf, text=True)
        lf.write(p.stdout or "")
    try:
        if p.returncode:
            raise ValueError(f"exit code {p.returncode}")
        st = json.loads(p.stdout)
        for f in FILES:
            shutil.copyfile(db / f, dest / f)
        return st
    except (ValueError, OSError) as e:
        log(f"[warn] the part of the index these reads need could not be made ({e}, see {logfile.name}). Kraken 2 "
            "reads the index from disk instead, which can take days when it is larger than the RAM")
        shutil.rmtree(dest, ignore_errors=True)
        return None
