"""LAN server mode — where a job's exported results and reports go on the server (v2.57).

One folder per job under the results root, named after the job; a marker file (.ngamp_job) holds the job id
so a re-export lands in the same folder and a different job with the same name gets _2, _3, …
"""
from __future__ import annotations

import re
import shutil
from pathlib import Path

MARKER = ".ngamp_job"


def _safe(name: str) -> str:
    s = re.sub(r'[\\/:*?"<>|\x00-\x1f]+', "_", name or "").strip(" .")
    return s[:80]


def _owner(d: Path):
    try:
        return (d / MARKER).read_text(encoding="utf-8").strip()
    except OSError:
        return None


def export_dir_for(results_root: Path, job_id: str, job_name: str) -> Path:
    root = Path(results_root)
    base = _safe(job_name) or job_id
    n = 1
    while True:
        cand = root / (base if n == 1 else f"{base}_{n}")
        if not cand.exists():
            cand.mkdir(parents=True)
            (cand / MARKER).write_text(job_id, encoding="utf-8")
            return cand
        own = _owner(cand)
        if own == job_id:
            return cand
        if own is None and cand.is_dir() and not any(cand.iterdir()):
            (cand / MARKER).write_text(job_id, encoding="utf-8")
            return cand
        n += 1


def copy_into(files: list, dest: Path) -> list:
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    out = []
    for f in files:
        f = Path(f)
        if f.is_dir():
            shutil.copytree(f, dest / f.name, dirs_exist_ok=True)
        else:
            shutil.copy2(f, dest / f.name)
        out.append(f.name)
    return out
