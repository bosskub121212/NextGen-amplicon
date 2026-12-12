"""LAN server mode settings (v2.57) — backend/server/server.json.

Server mode is off unless the file says otherwise; a missing or unreadable file means off, never half on.
"""
from __future__ import annotations

import json
import os
import threading
from pathlib import Path

SERVER_DIR = Path(os.environ.get("NGAMP_SERVER_DIR") or Path(__file__).parent / "server")
DEFAULTS = {"enabled": False, "nickname": "", "results_root": "", "port": 8000}
_lock = threading.Lock()
_cache: dict = {}          # str(dir) -> (mtime, cfg)


def ensure_dir(server_dir: Path = SERVER_DIR) -> Path:
    """Create the server folder with its own .gitignore ("*"): users, sessions, the trash index and the file
    log must never be committed, whatever the repository's .gitignore says."""
    d = Path(server_dir)
    d.mkdir(parents=True, exist_ok=True)
    gi = d / ".gitignore"
    if not gi.exists():
        gi.write_text("*\n", encoding="utf-8")
    return d


def _file(server_dir: Path) -> Path:
    return Path(server_dir) / "server.json"


def load(server_dir: Path = SERVER_DIR) -> dict:
    f = _file(server_dir)
    cfg = dict(DEFAULTS)
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
        if not isinstance(d, dict):
            return cfg
        cfg["enabled"] = d.get("enabled") is True
        cfg["nickname"] = str(d.get("nickname") or "")
        cfg["results_root"] = str(d.get("results_root") or "")
        try:
            cfg["port"] = int(d.get("port") or 8000)
        except (TypeError, ValueError):
            cfg["port"] = 8000
    except (OSError, ValueError):
        return dict(DEFAULTS)
    return cfg


def save(cfg: dict, server_dir: Path = SERVER_DIR) -> None:
    d = ensure_dir(server_dir)
    out = dict(DEFAULTS)
    out.update({k: cfg[k] for k in DEFAULTS if k in cfg})
    out["enabled"] = out["enabled"] is True
    out["port"] = int(out["port"])
    with _lock:
        tmp = _file(d).with_suffix(".json.tmp")
        tmp.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
        os.replace(tmp, _file(d))
        _cache.pop(str(d), None)


def enabled(server_dir: Path = SERVER_DIR) -> bool:
    """Cached on the file's mtime: called on every request by the auth middleware."""
    f = _file(server_dir)
    try:
        m = f.stat().st_mtime_ns
    except OSError:
        return False
    key = str(Path(server_dir))
    hit = _cache.get(key)
    if hit and hit[0] == m:
        return hit[1]["enabled"]
    cfg = load(server_dir)
    _cache[key] = (m, cfg)
    return cfg["enabled"]
