"""LAN server mode — the file log: who moved which file in or out, and when (v2.57).

One JSON object per line (append-only); the admin page reads, filters and exports it to Excel.
"""
from __future__ import annotations

import json
import threading
from datetime import datetime
from pathlib import Path

ACTIONS = ("login", "login_failed", "logout", "upload", "download", "mkdir", "rename", "delete_request",
           "delete_cancel", "delete_restore", "delete_now", "purge_auto", "purge_failed", "job_delete",
           "export_result", "export_report", "settings", "server_update")
_lock = threading.Lock()


def append(log_path: Path, user, ip: str, action: str, paths: list, size: int = 0, result: str = "ok",
           note: str = "") -> dict:
    if action not in ACTIONS:
        raise ValueError(f"unknown log action {action!r}")
    e = {"ts": datetime.now().isoformat(timespec="milliseconds"), "user": user or "", "ip": ip or "",
         "action": action, "paths": [str(p) for p in (paths or [])], "size": int(size or 0),
         "result": result, "note": note or ""}
    log_path = Path(log_path)
    with _lock:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        with open(log_path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(e, ensure_ascii=False) + "\n")
    return e


def read(log_path: Path, user=None, action=None, since=None, until=None, q=None, limit: int = 1000) -> list:
    """Newest first. since / until: ISO date or datetime strings compared with the entry's timestamp."""
    out = []
    try:
        lines = Path(log_path).read_text(encoding="utf-8").splitlines()
    except OSError:
        return out
    ql = (q or "").lower()
    for ln in reversed(lines):
        try:
            e = json.loads(ln)
        except ValueError:
            continue
        if user and e.get("user") != user:
            continue
        if action and e.get("action") != action:
            continue
        ts = e.get("ts", "")
        if since and ts < since:
            continue
        if until and ts[:len(until)] > until:
            continue
        if ql and ql not in (" ".join(e.get("paths", [])) + " " + e.get("note", "")).lower():
            continue
        out.append(e)
        if len(out) >= limit:
            break
    return out


HEADER = ["เวลา", "ผู้ใช้", "IP", "การกระทำ", "ไฟล์/โฟลเดอร์", "ขนาด (bytes)", "ผล", "หมายเหตุ"]


def to_xlsx(entries: list, dest: Path) -> Path:
    import openpyxl
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "file log"
    ws.append(HEADER)
    for e in entries:
        ws.append([e.get("ts", "").replace("T", " "), e.get("user", ""), e.get("ip", ""), e.get("action", ""),
                   "\n".join(e.get("paths", [])), e.get("size", 0), e.get("result", ""), e.get("note", "")])
        for c in ws[ws.max_row]:            # text typed by anyone on the LAN (a username) must never run as a formula
            if isinstance(c.value, str) and c.data_type == "f":
                c.data_type = "s"
    for col, w in zip("ABCDEFGH", (22, 12, 15, 14, 60, 14, 8, 30)):
        ws.column_dimensions[col].width = w
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    wb.save(dest)
    return dest
