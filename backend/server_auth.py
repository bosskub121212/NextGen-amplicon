"""LAN server mode — users, passwords, sessions and the access gate (v2.57)."""
from __future__ import annotations

import base64
import contextvars
import hashlib
import hmac
import json
import os
import re
import secrets
import threading
import time
from pathlib import Path

# ── passwords ────────────────────────────────────────────────────────────────
_N, _R, _P = 2 ** 14, 8, 1


def hash_password(pw: str) -> str:
    salt = secrets.token_bytes(16)
    h = hashlib.scrypt(pw.encode("utf-8"), salt=salt, n=_N, r=_R, p=_P, dklen=32)
    b = lambda x: base64.b64encode(x).decode()  # noqa: E731
    return f"scrypt${_N}${_R}${_P}${b(salt)}${b(h)}"


def verify_password(pw: str, stored: str) -> bool:
    try:
        kind, n, r, p, salt, h = stored.split("$")
        if kind != "scrypt":
            return False
        want = base64.b64decode(h)
        got = hashlib.scrypt(pw.encode("utf-8"), salt=base64.b64decode(salt), n=int(n), r=int(r), p=int(p),
                             dklen=len(want))
        return hmac.compare_digest(got, want)
    except (ValueError, TypeError):
        return False


def _write_json(path: Path, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=1, ensure_ascii=False), encoding="utf-8")
    try:
        os.chmod(tmp, 0o600)
    except OSError:
        pass
    os.replace(tmp, path)


def _read_json(path: Path, default):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return default


# ── users ────────────────────────────────────────────────────────────────────
NAME_RE = re.compile(r"^[A-Za-z0-9_.-]{2,32}$")
ROLES = ("admin", "user")


class UserStore:
    def __init__(self, path: Path):
        self.path = Path(path)
        self._lock = threading.Lock()

    def _load(self) -> dict:
        d = _read_json(self.path, {})
        return d if isinstance(d, dict) else {}

    def add(self, name: str, pw: str, role: str = "user") -> None:
        if not NAME_RE.fullmatch(name or ""):
            raise ValueError("username: 2–32 characters, letters, digits, _ . - only")
        if role not in ROLES:
            raise ValueError(f"role must be one of {ROLES}")
        if not pw:
            raise ValueError("empty password")
        with self._lock:
            d = self._load()
            if name.lower() in {k.lower() for k in d}:
                raise ValueError(f"user {name} already exists")
            d[name] = {"role": role, "hash": hash_password(pw)}
            _write_json(self.path, d)

    def set_password(self, name: str, pw: str) -> None:
        if not pw:
            raise ValueError("empty password")
        with self._lock:
            d = self._load()
            if name not in d:
                raise KeyError(name)
            d[name]["hash"] = hash_password(pw)
            _write_json(self.path, d)

    def remove(self, name: str) -> None:
        with self._lock:
            d = self._load()
            if name not in d:
                raise KeyError(name)
            if d[name].get("role") == "admin" and sum(1 for u in d.values() if u.get("role") == "admin") <= 1:
                raise ValueError("cannot remove the last admin")
            del d[name]
            _write_json(self.path, d)

    def check(self, name: str, pw: str):
        u = self._load().get(name or "")
        if not u or not verify_password(pw or "", u.get("hash", "")):
            return None
        return {"name": name, "role": u.get("role", "user")}

    def list(self) -> list:
        return [{"name": k, "role": v.get("role", "user")} for k, v in sorted(self._load().items())]

    def exists(self, name: str) -> bool:
        return bool(name) and name in self._load()

    def has_admin(self) -> bool:
        return any(v.get("role") == "admin" for v in self._load().values())


# ── sessions ─────────────────────────────────────────────────────────────────
REMEMBER_DAYS = 30          # "จดจำการเข้าสู่ระบบ": the login lasts this long without being used


class SessionStore:
    def __init__(self, path: Path, idle_hours: float = 12):
        self.path = Path(path)
        self.idle = idle_hours * 3600
        self._lock = threading.Lock()
        self._s = {}
        self._mtime = None
        self._reload()
        self._last_flush = 0.0

    def _file_mtime(self):
        try:
            return self.path.stat().st_mtime_ns
        except OSError:
            return None

    def _reload(self) -> None:
        d = _read_json(self.path, {})
        self._s = d if isinstance(d, dict) else {}
        self._mtime = self._file_mtime()

    def _sync(self) -> None:
        """Another process (server_admin.py passwd / deluser) changed the file: take its version."""
        if self._file_mtime() != self._mtime:
            self._reload()

    def _flush(self) -> None:
        _write_json(self.path, self._s)
        self._mtime = self._file_mtime()

    def create(self, user: dict, now: float | None = None, remember: bool = False) -> str:
        now = time.time() if now is None else now
        tok = secrets.token_urlsafe(32)
        rec = {"name": user["name"], "role": user["role"], "last_seen": now}
        if remember:
            rec["idle"] = REMEMBER_DAYS * 86400
        with self._lock:
            self._sync()
            self._s[tok] = rec
            self._flush()
        return tok

    def get(self, token: str, now: float | None = None):
        if not token:
            return None
        now = time.time() if now is None else now
        with self._lock:
            self._sync()
            s = self._s.get(token)
            if not s:
                return None
            if now - s["last_seen"] > s.get("idle", self.idle):
                del self._s[token]
                self._flush()
                return None
            s["last_seen"] = now
            if now - self._last_flush > 60:          # keep the file fresh without a write per request
                self._last_flush = now
                self._flush()
            return {"name": s["name"], "role": s["role"]}

    def drop(self, token: str) -> None:
        with self._lock:
            self._sync()
            if self._s.pop(token, None) is not None:
                self._flush()

    def drop_user(self, name: str) -> None:
        with self._lock:
            self._sync()
            for t in [t for t, s in self._s.items() if s.get("name") == name]:
                del self._s[t]
            self._flush()


# ── who is asking (set by the middleware for each request) ──────────────────
CURRENT_USER: contextvars.ContextVar = contextvars.ContextVar("ngamp_user", default=None)


def current_user_name():
    u = CURRENT_USER.get()
    return u["name"] if u else None


# ── access gate ──────────────────────────────────────────────────────────────
_PUBLIC_EXACT = {"/", "/beta", "/favicon.ico", "/server/status", "/server/login", "/server/logout",
                 "/version", "/license/status", "/license/machine-id",
                 "/desktop/launcher.json", "/desktop/NextGen-Amplicon.exe"}   # the exe updates itself before login
_PUBLIC_PREFIX = ("/beta/", "/assets/")


def _admin_only(path: str, method: str) -> bool:
    if path == "/server/admin" or path.startswith("/server/admin/"):
        return True
    if path == "/results/cleanup" and method.upper() == "DELETE":
        return True
    # where archived jobs are moved to decides where every user's data ends up
    if path == "/archive/root":
        return True
    # the console's older update buttons: in server mode only an admin updates the server
    return path in ("/license/activate", "/license/deactivate", "/update/apply", "/update/save-token")


def gate(path: str, method: str, server_on: bool, user) -> str:
    """"allow" | "login" | "forbidden" | "notfound". With server mode off the /server/* endpoints do not
    exist (except /server/status, which the console asks first), so a machine switched back to single-user
    mode exposes nothing new on the LAN."""
    if not server_on:
        if (path == "/server" or path.startswith("/server/")) and path != "/server/status":
            return "notfound"
        return "allow"
    if path in _PUBLIC_EXACT or path.startswith(_PUBLIC_PREFIX):
        return "allow"
    if not user:
        return "login"
    if _admin_only(path, method) and user.get("role") != "admin":
        return "forbidden"
    return "allow"
