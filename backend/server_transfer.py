"""LAN server mode — moving files between a notebook and the server (v2.57).

Uploads go in chunks to a part file beside the target and can resume after a dropped connection or a
backend restart (the offset is the part file's size). No upload overwrites a file silently.
Downloads support HTTP ranges; several files / folders stream as one zip.
"""
from __future__ import annotations

import json
import os
import secrets
import threading
import time
import zipfile
from pathlib import Path
from typing import Iterator

import server_paths as SP


class Conflict(Exception):
    def __init__(self, existing_size: int):
        super().__init__(f"file exists ({existing_size} bytes)")
        self.existing_size = existing_size


class OffsetMismatch(Exception):
    def __init__(self, offset: int):
        super().__init__(f"server has {offset} bytes")
        self.offset = offset


def _numbered(target: Path) -> Path:
    stem, dot, ext = target.name.partition(".")
    i = 1
    while True:
        cand = target.with_name(f"{stem} ({i}){dot}{ext}")
        if not cand.exists():
            return cand
        i += 1


class Uploads:
    CONFLICT_CHOICES = ("skip", "keep_both", "replace")

    def __init__(self, server_dir: Path, trash):
        self.dir = Path(server_dir)
        self.index = self.dir / "uploads.json"
        self.trash = trash
        self._lock = threading.RLock()

    @staticmethod
    def _writer(fh, data: bytes) -> None:
        fh.write(data)

    def _load(self) -> dict:
        try:
            d = json.loads(self.index.read_text(encoding="utf-8"))
            return d if isinstance(d, dict) else {}
        except (OSError, ValueError):
            return {}

    def _save(self, d: dict) -> None:
        self.dir.mkdir(parents=True, exist_ok=True)
        tmp = self.index.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(d, indent=1, ensure_ascii=False), encoding="utf-8")
        os.replace(tmp, self.index)

    def _get(self, upload_id: str) -> dict:
        u = self._load().get(upload_id)
        if not u:
            raise KeyError(upload_id)
        return u

    def start(self, dir_win: str, rel_path: str, size: int, user: str, on_conflict: str | None = None,
              busy=frozenset()) -> dict:
        if on_conflict not in (None,) + self.CONFLICT_CHOICES:
            raise ValueError(f"on_conflict must be one of {self.CONFLICT_CHOICES}")
        parts = [p for p in str(rel_path).replace("\\", "/").split("/") if p != ""]
        if not parts:
            raise ValueError("empty file name")
        for p in parts:
            SP.check_name(p)
        base = SP.resolve(dir_win)
        target = SP.resolve(SP.wsl_to_win(base.joinpath(*parts)))
        replace = False
        with self._lock:
            if target.exists():
                if target.is_dir():
                    raise ValueError("มีโฟลเดอร์ชื่อนี้อยู่แล้ว")
                ex = target.stat().st_size
                if ex == int(size) or on_conflict == "skip":
                    return {"status": "skipped", "path": SP.wsl_to_win(target)}
                if on_conflict is None:
                    raise Conflict(ex)
                if on_conflict == "keep_both":
                    target = _numbered(target)
                else:
                    self.trash._check_busy(target, busy)        # a running job reads this file
                    replace = True
            target.parent.mkdir(parents=True, exist_ok=True)
            uid = secrets.token_hex(8)
            part = target.parent / f".{target.name}.{uid}{SP.PART_SUFFIX}"
            part.touch()
            d = self._load()
            d[uid] = {"target": str(target), "part": str(part), "size": int(size), "user": user,
                      "replace": replace, "created": time.time()}
            self._save(d)
        return {"status": "started", "upload_id": uid, "offset": 0, "path": SP.wsl_to_win(target)}

    def status(self, upload_id: str) -> dict:
        u = self._get(upload_id)
        p = Path(u["part"])
        return {"offset": p.stat().st_size if p.exists() else 0, "size": u["size"],
                "path": SP.wsl_to_win(Path(u["target"]))}

    def write(self, upload_id: str, offset: int, data: bytes) -> int:
        u = self._get(upload_id)
        part = Path(u["part"])
        cur = part.stat().st_size if part.exists() else 0
        if int(offset) != cur:
            raise OffsetMismatch(cur)
        if cur + len(data) > u["size"]:
            raise ValueError("more bytes than the declared size")
        with open(part, "r+b" if part.exists() else "wb") as fh:
            fh.seek(cur)
            try:
                self._writer(fh, data)
                fh.flush()
            except OSError:
                fh.truncate(cur)             # keep only whole chunks: the client resends this one
                raise
        return cur + len(data)

    def finish(self, upload_id: str, user: str, busy=frozenset()) -> dict:
        with self._lock:
            d = self._load()
            u = d.get(upload_id)
            if not u:
                raise KeyError(upload_id)
            part, target = Path(u["part"]), Path(u["target"])
            have = part.stat().st_size if part.exists() else -1
            if have != u["size"]:
                raise ValueError(f"upload incomplete: {have} of {u['size']} bytes")
            if target.exists():
                if u["replace"]:
                    self.trash.request(target, user, busy=busy)
                else:
                    target = _numbered(target)
            os.replace(part, target)
            del d[upload_id]
            self._save(d)
        return {"path": SP.wsl_to_win(target), "size": u["size"]}

    def expire(self, max_age_s: float = 7 * 86400, now: float | None = None) -> int:
        """Uploads nobody finished (page closed, laptop gone) go after a week, with their part files."""
        now = time.time() if now is None else now
        old = [k for k, u in self._load().items() if now - float(u.get("created") or 0) > max_age_s]
        for k in old:
            self.abort(k)
        return len(old)

    def abort(self, upload_id: str) -> None:
        with self._lock:
            d = self._load()
            u = d.pop(upload_id, None)
            if u:
                try:
                    Path(u["part"]).unlink()
                except OSError:
                    pass
                self._save(d)


def parse_range(header, size: int):
    if not header:
        return None
    h = header.strip()
    if not h.startswith("bytes=") or "," in h:
        raise ValueError("unsupported range")
    a, _, b = h[6:].partition("-")
    try:
        if a == "":
            n = int(b)
            if n <= 0:
                raise ValueError
            start, end = max(0, size - n), size - 1
        else:
            start = int(a)
            end = int(b) if b else size - 1
    except ValueError:
        raise ValueError("bad range")
    end = min(end, size - 1)
    if start >= size or start > end:
        raise ValueError("range not satisfiable")
    return start, end


class _Sink:
    """Unseekable writer: zipfile then writes data descriptors, so the zip can stream."""
    def __init__(self):
        self.buf = []

    def write(self, b):
        self.buf.append(bytes(b))
        return len(b)

    def flush(self):
        pass

    def take(self) -> bytes:
        out = b"".join(self.buf)
        self.buf.clear()
        return out


def iter_zip(entries: list, chunk: int = 1 << 20) -> Iterator[bytes]:
    """entries: [(path, arcname)]; folders are added recursively under their arcname."""
    sink = _Sink()
    with zipfile.ZipFile(sink, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True) as zf:
        def add_file(p: Path, arc: str):
            zi = zipfile.ZipInfo.from_file(p, arc)
            zi.compress_type = zipfile.ZIP_DEFLATED
            with open(p, "rb") as src, zf.open(zi, "w", force_zip64=True) as dst:
                while True:
                    b = src.read(chunk)
                    if not b:
                        break
                    dst.write(b)
                    out = sink.take()
                    if out:
                        yield out
            out = sink.take()
            if out:
                yield out

        for p, arc in entries:
            p = Path(p)
            if p.is_dir():
                for root, dirs, files in os.walk(p):
                    dirs.sort()
                    r = Path(root)
                    rel = r.relative_to(p)
                    a = arc if str(rel) == "." else f"{arc}/{rel.as_posix()}"
                    if not dirs and not files:
                        zf.writestr(a.rstrip("/") + "/", b"")
                    for f in sorted(files):
                        if f.endswith(SP.PART_SUFFIX):
                            continue
                        yield from add_file(r / f, f"{a}/{f}")
            elif p.is_file():
                yield from add_file(p, arc)
    out = sink.take()
    if out:
        yield out
