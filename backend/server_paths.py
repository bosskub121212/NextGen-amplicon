"""LAN server mode — the server's Windows drives as seen from WSL (/mnt/<letter>) (v2.57).

Every Windows drive WSL mounts is visible; nothing outside /mnt/<single letter> is reachable.
"""
from __future__ import annotations

import os
import re
import shutil
from pathlib import Path

MNT = Path("/mnt")
_REQUIRE_MOUNT = True
HIDDEN_DIRS = {".ngamp_trash"}
PART_SUFFIX = ".ngamp-part"


def set_mnt(path: Path) -> None:
    """Tests: a temp folder plays /mnt (its single-letter folders are the drives)."""
    global MNT, _REQUIRE_MOUNT
    MNT, _REQUIRE_MOUNT = Path(path), False


if os.environ.get("NGAMP_MNT"):            # tests of the admin CLI
    set_mnt(Path(os.environ["NGAMP_MNT"]))


def _is_drive_dir(p: Path) -> bool:
    return len(p.name) == 1 and p.name.isalpha() and p.name.islower() and p.is_dir() \
        and (not _REQUIRE_MOUNT or os.path.ismount(p))


def win_to_wsl(p: str) -> Path:
    p = (p or "").strip().strip('"').strip("'")
    m = re.match(r"^([A-Za-z]):[\\/]?(.*)$", p)
    if not m:
        return Path(p)
    rest = m.group(2).replace("\\", "/").strip("/")
    base = MNT / m.group(1).lower()
    return base / rest if rest else base


def wsl_to_win(p: Path) -> str:
    rel = Path(p).relative_to(MNT)
    parts = rel.parts
    letter = parts[0].upper()
    return f"{letter}:\\" + "\\".join(parts[1:])


def resolve(p: str) -> Path:
    """Windows or WSL path → normalised path under a drive root; anything else is refused."""
    raw = win_to_wsl(p) if re.match(r"^[A-Za-z]:", (p or "").strip().strip('"')) else Path(p or "")
    norm = Path(os.path.normpath(str(raw)))
    try:
        rel = norm.relative_to(MNT)
    except ValueError:
        raise ValueError("path outside the server drives")
    if not rel.parts or not (len(rel.parts[0]) == 1 and rel.parts[0].isalpha()) or ".." in rel.parts:
        raise ValueError("path outside the server drives")
    if any(x in HIDDEN_DIRS or x.endswith(PART_SUFFIX) for x in rel.parts[1:]):
        raise ValueError("พื้นที่ระบบของโปรแกรม (ถังขยะ / ไฟล์ที่กำลังส่ง) — เข้าถึงโดยตรงไม่ได้")
    return norm


def drive_exists(p: str) -> bool:
    """True when the path is on a drive this server has (the folder itself may not exist yet)."""
    try:
        rel = resolve(p).relative_to(MNT)
    except ValueError:
        return False
    return _is_drive_dir(MNT / rel.parts[0])


def drives() -> list:
    out = []
    try:
        cands = sorted(MNT.iterdir())
    except OSError:
        return out
    for d in cands:
        if not _is_drive_dir(d):
            continue
        e = {"letter": d.name.upper(), "path": f"{d.name.upper()}:\\", "free": None, "total": None}
        try:
            u = shutil.disk_usage(d)
            e["free"], e["total"] = u.free, u.total
        except OSError:
            pass
        out.append(e)
    return out


def list_dir(p: str) -> dict:
    d = resolve(p)
    if not d.is_dir():
        raise ValueError("not a folder")
    entries = []
    with os.scandir(d) as it:
        for e in it:
            if e.name in HIDDEN_DIRS or e.name.endswith(PART_SUFFIX):
                continue
            try:
                isdir = e.is_dir()
                st = e.stat()
                entries.append({"name": e.name, "type": "dir" if isdir else "file",
                                "size": 0 if isdir else st.st_size, "mtime": st.st_mtime})
            except OSError:
                continue
    entries.sort(key=lambda x: (x["type"] != "dir", x["name"].lower()))
    rel = d.relative_to(MNT)
    parent = None if len(rel.parts) == 1 else wsl_to_win(d.parent)
    return {"path": wsl_to_win(d), "parent": parent, "entries": entries}


_BAD_CHARS = set('\\/:*?"<>|') | {chr(i) for i in range(32)}
_RESERVED = {"CON", "PRN", "AUX", "NUL"} | {f"COM{i}" for i in range(1, 10)} | {f"LPT{i}" for i in range(1, 10)}


def check_name(name: str) -> None:
    def bad(why):
        raise ValueError(f"ชื่อนี้ใช้ใน Windows ไม่ได้: {name!r} ({why})")
    if not name or name in (".", ".."):
        bad("ว่าง")
    if len(name) > 255:
        bad("ยาวเกิน 255 ตัวอักษร")
    if any(c in _BAD_CHARS for c in name):
        bad('ห้ามมี \\ / : * ? " < > |')
    if name[-1] in ". ":
        bad("ห้ามลงท้ายด้วยจุดหรือช่องว่าง")
    if name.split(".")[0].upper().rstrip() in _RESERVED:
        bad("เป็นชื่อสงวนของ Windows")
