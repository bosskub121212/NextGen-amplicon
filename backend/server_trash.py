"""LAN server mode — safe delete (v2.57).

A user's delete moves the item to a trash area; it is deleted for good 15 days later unless the requester
cancels or an admin restores it. An admin can delete it at once. Files on a Windows drive go to
<drive>\\.ngamp_trash\\<id>\\ (same drive → an instant move); jobs (folders inside WSL) go to
backend/server/trash/<id>/.
"""
from __future__ import annotations

import json
import os
import secrets
import shutil
import threading
import time
from pathlib import Path

import server_paths as SP

RETENTION_DAYS = 15
TRASH_DIR = ".ngamp_trash"


def _size(p: Path) -> int:
    if p.is_file():
        return p.stat().st_size
    n = 0
    for root, _d, files in os.walk(p):
        for f in files:
            try:
                n += (Path(root) / f).stat().st_size
            except OSError:
                pass
    return n


def _free_name(target: Path) -> Path:
    if not target.exists():
        return target
    stem, dot, ext = target.name.partition(".")
    i = 1
    while True:
        tag = "_restored" if i == 1 else f"_restored{i}"
        cand = target.with_name(f"{stem}{tag}{dot}{ext}")
        if not cand.exists():
            return cand
        i += 1


def _rm(p: Path) -> None:
    if p.is_dir() and not p.is_symlink():
        shutil.rmtree(p)
    elif p.exists() or p.is_symlink():
        p.unlink()


class Trash:
    def __init__(self, server_dir: Path):
        self.dir = Path(server_dir)
        self.index = self.dir / "trash.json"
        self._lock = threading.RLock()

    # ── index ────────────────────────────────────────────────────────────────
    def _load(self) -> list:
        try:
            d = json.loads(self.index.read_text(encoding="utf-8"))
            return d if isinstance(d, list) else []
        except (OSError, ValueError):
            return []

    def _save(self, items: list) -> None:
        self.dir.mkdir(parents=True, exist_ok=True)
        tmp = self.index.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(items, indent=1, ensure_ascii=False), encoding="utf-8")
        os.replace(tmp, self.index)

    def _take(self, item_id: str):
        items = self._load()
        for i, it in enumerate(items):
            if it["id"] == item_id:
                return items, i, it
        raise KeyError(item_id)

    # ── delete requests ─────────────────────────────────────────────────────
    @staticmethod
    def _check_busy(path: Path, busy) -> None:
        p = Path(os.path.normpath(str(path)).casefold())          # Windows drives ignore letter case
        for b in busy or ():
            b = Path(os.path.normpath(str(b)).casefold())
            if p == b or p in b.parents or b in p.parents:
                raise ValueError("งานที่กำลังรันใช้โฟลเดอร์นี้อยู่ — ลบหรือเปลี่ยนชื่อไม่ได้จนกว่างานจะจบ")

    def request(self, path: Path, user: str, now: float | None = None, busy=frozenset()) -> dict:
        path = SP.resolve(str(path))
        self._check_busy(path, busy)
        if not path.exists():
            raise FileNotFoundError(str(path))
        now = time.time() if now is None else now
        rel = path.relative_to(SP.MNT)
        if len(rel.parts) < 2:
            raise ValueError("ลบทั้งไดรฟ์ไม่ได้")
        iid = secrets.token_hex(6)
        dest = SP.MNT / rel.parts[0] / TRASH_DIR / iid / path.name
        with self._lock:
            size = _size(path)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(path), str(dest))
            it = {"id": iid, "kind": "file", "original": SP.wsl_to_win(path), "trash_path": str(dest),
                  "user": user, "requested_at": now, "purge_at": now + RETENTION_DAYS * 86400, "size": size}
            items = self._load()
            items.append(it)
            self._save(items)
        return it

    def request_job(self, job_id: str, record: dict, dirs: list, user: str, now: float | None = None,
                    archive: tuple | None = None) -> dict:
        """archive = (from, move, bytes): a job whose files live on a backup drive is
        not copied into this trash — the folder is renamed aside ON THAT DRIVE by
        `move()`, which runs here, inside the lock, only once the server folders are
        in and immediately before the record is saved. Done outside, a failure
        anywhere after it left the folder renamed with nothing pointing at it: the
        job said "Backup" at a path that no longer existed, and the 15-day purge
        took the only copy of the reads with nobody told."""
        now = time.time() if now is None else now
        iid = secrets.token_hex(6)
        base = self.dir / "trash" / iid
        moves, size = [], 0
        with self._lock:
            base.mkdir(parents=True, exist_ok=True)
            for n, d in enumerate(dirs):
                d = Path(d)
                if not d.exists():
                    continue
                size += _size(d)
                dest = base / f"{n}_{d.name}"
                shutil.move(str(d), str(dest))
                moves.append([str(d), str(dest)])
            a_to = ""
            if archive:
                a_from, a_move, a_size = archive
                try:
                    a_to = str(a_move())
                except Exception:
                    # put the server folders back before giving up, so the caller
                    # can refuse the delete with nothing half-done
                    for orig, dest in reversed(moves):
                        try:
                            shutil.move(dest, orig)
                        except OSError:
                            pass
                    shutil.rmtree(base, ignore_errors=True)
                    raise
                moves.append([str(a_from), a_to])          # cancel() replays it like any other
                size += int(a_size or 0)
            it = {"id": iid, "kind": "job", "job_id": job_id, "original": record.get("job_name") or job_id,
                  "trash_path": str(base), "moves": moves, "record": record, "user": user,
                  "requested_at": now, "purge_at": now + RETENTION_DAYS * 86400, "size": size,
                  "archive_trash": a_to}
            items = self._load()
            items.append(it)
            self._save(items)
        return it

    # ── restore / delete ────────────────────────────────────────────────────
    def cancel(self, item_id: str, user: str, is_admin: bool) -> dict:
        with self._lock:
            items, i, it = self._take(item_id)
            if not is_admin and it["user"] != user:
                raise PermissionError("ยกเลิกได้เฉพาะคำขอลบของตัวเอง")
            out = dict(it)
            if it["kind"] == "file":
                target = _free_name(SP.resolve(it["original"]))
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(it["trash_path"], str(target))
                out["restored_to"] = SP.wsl_to_win(target)
                try:
                    Path(it["trash_path"]).parent.rmdir()
                except OSError:
                    pass
            else:
                at = it.get("archive_trash") or ""
                for orig, dest in it["moves"]:
                    if at and dest == at:
                        # the folder on the backup drive: it has to go back to the
                        # exact path the restored job record names, and the drive
                        # has to be there. _free_name would quietly park it under
                        # "<id>_restored", where the job would point at a path that
                        # does not exist and no sweep could ever find the data.
                        target = Path(orig)
                        if not target.parent.is_dir():
                            raise OSError(f"the backup drive is not available ({target.parent})")
                        if target.exists():
                            raise OSError(f"{target} already exists — move it aside first")
                        shutil.move(dest, str(target))
                        continue
                    target = _free_name(Path(orig))
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.move(dest, str(target))
                shutil.rmtree(it["trash_path"], ignore_errors=True)
                out["restored_to"] = it["original"]
            del items[i]
            self._save(items)
        return out

    def _purge_one(self, it: dict) -> None:
        tp = Path(it["trash_path"])
        if it["kind"] == "file":
            drive = SP.MNT / tp.relative_to(SP.MNT).parts[0]
            if not SP._is_drive_dir(drive):          # unplugged: /mnt/<x> stays as an empty, unmounted folder
                raise OSError(f"drive {drive.name.upper()}: is not available")
            _rm(tp)
            try:
                tp.parent.rmdir()
            except OSError:
                pass
        else:
            _rm(tp)
        at = it.get("archive_trash") or ""
        if at and Path(at).exists():
            _rm(Path(at))               # the half that was never copied in here

    def delete_now(self, item_id: str) -> dict:
        with self._lock:
            items, i, it = self._take(item_id)
            self._purge_one(it)
            del items[i]
            self._save(items)
        return it

    def purge_due(self, now: float | None = None):
        now = time.time() if now is None else now
        purged, failed = [], []
        with self._lock:
            keep = []
            for it in self._load():
                if it["purge_at"] > now:
                    keep.append(it)
                    continue
                try:
                    self._purge_one(it)
                    purged.append(it)
                except OSError as e:
                    failed.append(dict(it, error=str(e)))
                    keep.append(it)
            self._save(keep)
        return purged, failed

    # ── views ───────────────────────────────────────────────────────────────
    def items(self, user: str | None = None) -> list:
        return [it for it in self._load() if user is None or it["user"] == user]

    def summary(self) -> dict:
        items = self._load()
        return {"count": len(items), "bytes": sum(int(it.get("size") or 0) for it in items)}
