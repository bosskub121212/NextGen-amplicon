"""LAN server mode — HTTP layer (v2.57): login middleware and the /server/* endpoints.

All logic lives in server_config / server_auth / server_paths / server_log / server_trash /
server_transfer / server_export; this module only turns requests into calls and writes the file log.
main.py calls bind(main_module) so the job helpers are reachable without a circular import.
"""
from __future__ import annotations

import json
import mimetypes
import secrets
import tempfile
import threading
import time
from pathlib import Path
from typing import List, Optional
from urllib.parse import quote

from fastapi import APIRouter, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import FileResponse, JSONResponse, StreamingResponse
from pydantic import BaseModel

import shutil
import server_auth as SA
import server_config as SC
import server_export as SE
import server_log as SL
import server_paths as SP
import server_trash as ST
import server_transfer as TR
import server_update as SU

APP_DIR = Path(__file__).resolve().parent.parent

COOKIE = "ngamp_session"
MAX_CHUNK = 32 * 1024 * 1024
router = APIRouter()
M = None            # main module (or a stand-in in tests)


class _State:
    def __init__(self, d: Path):
        self.dir = Path(d)
        try:
            SC.ensure_dir(self.dir)
        except OSError as e:
            print(f"[server] cannot create {self.dir}: {e}")
        self.users = SA.UserStore(self.dir / "users.json")
        self.sessions = SA.SessionStore(self.dir / "sessions.json")
        self.trash = ST.Trash(self.dir)
        self.uploads = TR.Uploads(self.dir, self.trash)
        self.log = self.dir / "file_log.jsonl"
        self.zip_tickets: dict = {}
        self.updater = SU.Updater(self.dir, APP_DIR, lambda: _version())


S = _State(SC.SERVER_DIR)


def configure(server_dir: Path) -> None:
    """Tests: keep server state in a temp folder."""
    global S
    S = _State(server_dir)
    S.updater.after_boot()


def bind(main_module):
    global M
    M = main_module
    S.updater.after_boot()                 # a restart after an update from the Admin page: record it as done
    return router


def server_on() -> bool:
    return SC.enabled(S.dir)


def _ip(request: Request) -> str:
    return request.client.host if request.client else ""


def _user(request: Request):
    return getattr(request.state, "user", None) or SA.CURRENT_USER.get()


def _uname(request: Request) -> str:
    u = _user(request)
    return u["name"] if u else ""


def _is_admin(request: Request) -> bool:
    u = _user(request)
    return bool(u and u.get("role") == "admin")


def _log(request: Request, action: str, paths, size: int = 0, result: str = "ok", note: str = "") -> None:
    try:
        SL.append(S.log, _uname(request), _ip(request), action, list(paths), size=size, result=result, note=note)
    except Exception as e:                                   # the log must never break the action itself
        print(f"[server log] {e}")


def _err(code: int, msg: str, **extra):
    return JSONResponse(status_code=code, content={"error": msg, **extra})


# ── middleware ───────────────────────────────────────────────────────────────
async def auth_middleware(request: Request, call_next):
    on = server_on()
    user = S.sessions.get(request.cookies.get(COOKIE, "")) if on else None
    if user and not S.users.exists(user["name"]):          # removed (e.g. with the CLI) → logged out now
        S.sessions.drop_user(user["name"])
        user = None
    request.state.user = user
    tok = SA.CURRENT_USER.set(user)
    try:
        d = SA.gate(request.url.path, request.method, on, user)
        if d == "login":
            return _err(401, "login required")
        if d == "forbidden":
            return _err(403, "admin only")
        if d == "notfound":
            return _err(404, "Not Found")
        return await call_next(request)
    finally:
        SA.CURRENT_USER.reset(tok)


# ── jobs: what is busy, deleting into the trash ─────────────────────────────
def busy_paths(jobs: dict, upload_dir: Path, results_dir: Path) -> set:
    live = getattr(M, "_LIVE_STATUSES", ("running", "queued", "waiting_checkpoint"))
    out = set()
    for jid, j in list(jobs.items()):
        if not isinstance(j, dict) or j.get("status") not in live:
            continue
        out.add(Path(upload_dir) / jid)
        out.add(Path(j.get("output_dir") or Path(results_dir) / jid))
        if j.get("source_path"):
            out.add(Path(j["source_path"]))
    return out


def _busy() -> set:
    return busy_paths(M.jobs, M.UPLOAD_DIR, M.RESULTS_DIR)


def _export_dirs(job_id: str) -> list:
    root = SC.load(S.dir).get("results_root")
    if not root:
        return []
    try:
        r = SP.resolve(root)
        return [d for d in r.iterdir() if d.is_dir() and SE._owner(d) == job_id]
    except (ValueError, OSError):
        return []


def delete_job_to_trash(job_id: str, user: str, ip: str = "") -> dict:
    """Server-mode job delete: results + uploads into the trash (15 days), exported folders as their own
    trash items on their drive, the job leaves the list (restored with it on cancel)."""
    with M.jobs_lock:
        record = dict(M.jobs[job_id])
    # A job whose files were moved to the backup drive keeps them under
    # <archive_root>/<id>/. The trash lives on the server disk, so dragging that
    # folder into it would copy hundreds of GB back onto the disk the user had
    # just emptied — and the upload half was not even in this list, so the raw
    # reads stayed on the backup drive under an id with no row pointing at it.
    # An archived job is deleted where it stands, after the same confirmation.
    import job_archive as _ja
    bk = _ja.job_root(job_id, record, any_state=True)
    archive_move = None
    if bk and bk.is_dir():
        # NOT deleted outright: this dialog promises 15 days and a way back, and
        # for a 200 GB archived job that promise has to hold. The trash lives on
        # the server disk, though, so dragging the folder into it would copy
        # everything back onto the disk the user had just emptied. Instead it is
        # renamed into a trash folder ON THE BACKUP DRIVE — instant, no copy —
        # and the same purge thread removes it when its 15 days are up.
        n, b = _ja.measure(bk)
        # the rename runs inside request_job's lock, with the record — never
        # before it, or a failure further on leaves the folder renamed with
        # nothing pointing at it
        archive_move = (str(bk), lambda: _ja.to_trash(job_id, bk), b)
    dirs = []
    for d in (Path(M.RESULTS_DIR) / job_id, Path(M.UPLOAD_DIR) / job_id,
              Path(record.get("output_dir") or Path(M.RESULTS_DIR) / job_id),
              Path(record.get("input_dir") or Path(M.UPLOAD_DIR) / job_id)):
        if d not in dirs and not (bk and (d == bk or bk in d.parents)):
            dirs.append(d)
    try:
        it = S.trash.request_job(job_id, record, dirs, user, archive=archive_move)
    except Exception as e:
        raise RuntimeError(
            f"this job's files could not be moved to the trash: {e}. Nothing was deleted."
        ) from e
    if archive_move:
        print(f"[server] the backup copy went to {it.get('archive_trash')}")
    exports = []
    for d in _export_dirs(job_id):
        try:
            exports.append(S.trash.request(d, user)["id"])
        except (ValueError, OSError) as e:
            print(f"[server] export folder {d} not moved to trash: {e}")
    with M.jobs_lock:
        M.jobs.pop(job_id, None)
        M.save_jobs()
    SL.append(S.log, user, ip, "job_delete", [record.get("job_name") or job_id], size=it["size"],
              note=f"job {job_id}" + (f"; export folders in trash: {len(exports)}" if exports else ""))
    return it


# ── purge (every 6 h) ────────────────────────────────────────────────────────
def purge_once() -> None:
    n = S.uploads.expire()
    if n:
        print(f"[server purge] removed {n} upload(s) abandoned for more than 7 days")
    purged, failed = S.trash.purge_due()
    for it in purged:
        SL.append(S.log, "", "", "purge_auto", [it["original"]], size=it.get("size", 0))
    for it in failed:
        SL.append(S.log, "", "", "purge_failed", [it["original"]], result="error", note=it.get("error", ""))
    # an archived job's folder was set aside on the backup drive, not copied
    # into this trash — it is tidied on the same 15-day schedule
    try:
        import job_archive as _ja
        for d in _ja.purge_trash():
            print(f"[server purge] removed {d} from the backup drive")
    except Exception as e:
        print(f"[server purge] backup drive: {e}")


def start_purge_thread(every_s: float = 6 * 3600) -> None:
    def loop():
        while True:
            try:
                if server_on():
                    purge_once()
            except Exception as e:
                print(f"[server purge] {e}")
            time.sleep(every_s)
    threading.Thread(target=loop, name="ngamp-trash-purge", daemon=True).start()


# ── status / login ───────────────────────────────────────────────────────────
def _version() -> str:
    try:
        return json.loads((Path(__file__).resolve().parent.parent / "version.json").read_text())["version"]
    except Exception:
        return ""


_RUNNING_VERSION = _version()          # the version this process loaded (the files may be newer)


@router.get("/server/status")
def status(request: Request):
    cfg = SC.load(S.dir)
    return {"enabled": cfg["enabled"], "nickname": cfg["nickname"], "version": _RUNNING_VERSION or _version(),
            "user": _user(request) if cfg["enabled"] else None,
            "update": _update_public(request, cfg)}


def _update_public(request: Request, cfg: dict) -> dict:
    """The update state for every console (the progress screen, the what's-new popup), in both modes."""
    pub = S.updater.public(with_name=bool(_user(request)) or not cfg["enabled"])
    if pub.get("last") == "done":
        st = S.updater.state()
        to = pub.get("to_version") or ""
        # what's new only for the update that is running now, and only for a week (a later update made with
        # update.sh in a terminal leaves this state behind: no stale popup for it)
        if to and to == (_RUNNING_VERSION or _version()) and time.time() - float(st.get("finished_at") or 0) < 7 * 86400:
            import updater as UPD
            pub["notes"] = UPD.local_release_notes(st.get("from_version") or "0", upto=to)
    return pub


class LoginBody(BaseModel):
    username: str
    password: str
    remember: bool = False


@router.post("/server/login")
def login(body: LoginBody, request: Request):
    u = S.users.check(body.username.strip(), body.password)
    if not u:
        SL.append(S.log, body.username.strip()[:40], _ip(request), "login_failed", [])
        return _err(401, "ชื่อผู้ใช้หรือรหัสผ่านไม่ถูกต้อง")
    tok = S.sessions.create(u, remember=body.remember)
    SL.append(S.log, u["name"], _ip(request), "login", [])
    r = JSONResponse({"user": u})
    # remembered: the cookie outlives the window / browser (30 days); otherwise it ends when they close
    r.set_cookie(COOKIE, tok, httponly=True, samesite="lax", path="/",
                 max_age=SA.REMEMBER_DAYS * 86400 if body.remember else None)
    return r


@router.post("/server/logout")
def logout(request: Request):
    tok = request.cookies.get(COOKIE, "")
    u = S.sessions.get(tok)
    if u:
        SL.append(S.log, u["name"], _ip(request), "logout", [])
    S.sessions.drop(tok)
    r = JSONResponse({"ok": True})
    r.delete_cookie(COOKIE, path="/")
    return r


# ── browsing ─────────────────────────────────────────────────────────────────
@router.get("/server/drives")
def drives():
    return {"drives": SP.drives()}


@router.get("/server/files")
def files(path: str):
    try:
        return SP.list_dir(path)
    except (ValueError, OSError) as e:
        return _err(400, str(e))


class PathBody(BaseModel):
    path: str


class RenameBody(BaseModel):
    path: str
    new_name: str


class DeleteBody(BaseModel):
    paths: List[str]
    confirm: int = 0


@router.post("/server/files/mkdir")
def mkdir(body: PathBody, request: Request):
    try:
        p = SP.resolve(body.path)
        SP.check_name(p.name)
        if not p.parent.is_dir():
            return _err(400, "ไม่พบโฟลเดอร์แม่")
        if p.exists():
            return _err(409, "มีชื่อนี้อยู่แล้ว")
        p.mkdir()
    except (ValueError, OSError) as e:
        return _err(400, str(e))
    _log(request, "mkdir", [SP.wsl_to_win(p)])
    return {"path": SP.wsl_to_win(p)}


@router.post("/server/files/rename")
def rename(body: RenameBody, request: Request):
    try:
        p = SP.resolve(body.path)
        SP.check_name(body.new_name)
        if len(p.relative_to(SP.MNT).parts) < 2 or not p.exists():
            return _err(400, "ไม่พบไฟล์หรือโฟลเดอร์นี้")
        try:
            ST.Trash._check_busy(p, _busy())
        except ValueError as e:
            return _err(409, str(e))
        q = p.with_name(body.new_name)
        if q.exists():
            return _err(409, "มีชื่อนี้อยู่แล้ว")
        p.rename(q)
    except (ValueError, OSError) as e:
        return _err(400, str(e))
    _log(request, "rename", [SP.wsl_to_win(p), SP.wsl_to_win(q)])
    return {"path": SP.wsl_to_win(q)}


@router.post("/server/files/delete")
def delete(body: DeleteBody, request: Request):
    if body.confirm != 2:
        return _err(400, "ต้องยืนยัน 2 ครั้ง")
    admin = _is_admin(request)
    busy = _busy()
    done, errors = [], []
    for raw in body.paths:
        try:
            p = SP.resolve(raw)
            if admin:
                ST.Trash._check_busy(p, busy)
                if len(p.relative_to(SP.MNT).parts) < 2:
                    raise ValueError("ลบทั้งไดรฟ์ไม่ได้")
                size = ST._size(p) if p.exists() else 0
                ST._rm(p)
                _log(request, "delete_now", [SP.wsl_to_win(p)], size=size)
                done.append({"path": SP.wsl_to_win(p)})
            else:
                it = S.trash.request(p, _uname(request), busy=busy)
                _log(request, "delete_request", [it["original"]], size=it["size"])
                done.append(it)
        except (ValueError, OSError) as e:
            errors.append({"path": raw, "error": str(e)})
    return {"mode": "deleted" if admin else "trash", "items": done, "errors": errors}


# ── upload ───────────────────────────────────────────────────────────────────
class UploadStart(BaseModel):
    dir: str
    rel_path: str
    size: int
    on_conflict: Optional[str] = None


@router.post("/server/upload/start")
def upload_start(body: UploadStart, request: Request):
    try:
        r = S.uploads.start(body.dir, body.rel_path, body.size, _uname(request), body.on_conflict, busy=_busy())
    except TR.Conflict as c:
        return JSONResponse(status_code=409, content={"error": "ไฟล์ชื่อนี้มีอยู่แล้ว",
                                                      "conflict": {"existing_size": c.existing_size}})
    except (ValueError, OSError) as e:
        return _err(400, str(e))
    if r["status"] == "skipped":
        _log(request, "upload", [r["path"]], result="skipped", note="same size already on the server")
    return r


@router.get("/server/upload/{upload_id}")
def upload_status(upload_id: str):
    try:
        return S.uploads.status(upload_id)
    except KeyError:
        return _err(404, "unknown upload")


@router.put("/server/upload/{upload_id}")
async def upload_chunk(upload_id: str, offset: int, request: Request):
    data = await request.body()
    if len(data) > MAX_CHUNK:
        return _err(413, "chunk too large")
    try:
        n = await run_in_threadpool(S.uploads.write, upload_id, offset, data)
    except KeyError:
        return _err(404, "unknown upload")
    except TR.OffsetMismatch as e:
        return JSONResponse(status_code=409, content={"error": "offset mismatch", "offset": e.offset})
    except ValueError as e:
        return _err(400, str(e))
    except OSError as e:
        st = S.uploads.status(upload_id)
        return JSONResponse(status_code=507, content={"error": f"เขียนไฟล์ไม่ได้: {e}", "offset": st["offset"]})
    return {"offset": n}


@router.post("/server/upload/{upload_id}/finish")
def upload_finish(upload_id: str, request: Request):
    try:
        r = S.uploads.finish(upload_id, _uname(request), busy=_busy())
    except KeyError:
        return _err(404, "unknown upload")
    except (ValueError, OSError) as e:
        return _err(400, str(e))
    _log(request, "upload", [r["path"]], size=r["size"])
    return r


# ── download ─────────────────────────────────────────────────────────────────
def _disposition(name: str) -> str:
    ascii_name = name.encode("ascii", "replace").decode().replace("?", "_").replace('"', "_")
    return f"attachment; filename=\"{ascii_name}\"; filename*=UTF-8''{quote(name)}"


@router.get("/server/download")
def download(path: str, request: Request):
    try:
        p = SP.resolve(path)
    except ValueError as e:
        return _err(400, str(e))
    if not p.is_file():
        return _err(400, "ดาวน์โหลดได้เฉพาะไฟล์ — โฟลเดอร์ให้ใช้แบบ zip")
    size = p.stat().st_size
    try:
        rng = TR.parse_range(request.headers.get("range"), size)
    except ValueError:
        return JSONResponse(status_code=416, content={"error": "bad range"}, headers={"Content-Range": f"bytes */{size}"})
    start, end = rng if rng else (0, size - 1)
    if start == 0:
        _log(request, "download", [SP.wsl_to_win(p)], size=size)

    def gen():
        with open(p, "rb") as fh:
            fh.seek(start)
            left = end - start + 1
            while left > 0:
                b = fh.read(min(1 << 20, left))
                if not b:
                    break
                left -= len(b)
                yield b
    headers = {"Accept-Ranges": "bytes", "Content-Length": str(max(0, end - start + 1)),
               "Content-Disposition": _disposition(p.name)}
    if rng:
        headers["Content-Range"] = f"bytes {start}-{end}/{size}"
    mt = mimetypes.guess_type(p.name)[0] or "application/octet-stream"
    return StreamingResponse(gen(), status_code=206 if rng else 200, headers=headers, media_type=mt)


class ZipBody(BaseModel):
    paths: List[str]
    name: str = "download"


@router.post("/server/download/zip")
def download_zip_ticket(body: ZipBody, request: Request):
    """A ticket the browser opens as a normal link (a POST download would have to sit in memory)."""
    try:
        ps = [SP.resolve(x) for x in body.paths]
    except ValueError as e:
        return _err(400, str(e))
    ps = [p for p in ps if p.exists()]
    if not ps:
        return _err(400, "ไม่พบไฟล์ที่เลือก")
    now = time.time()
    for k in [k for k, v in S.zip_tickets.items() if v["exp"] < now]:
        del S.zip_tickets[k]
    t = secrets.token_urlsafe(16)
    name = (body.name or "download").replace("/", "_").replace("\\", "_")[:80] or "download"
    S.zip_tickets[t] = {"paths": [str(p) for p in ps], "name": name, "user": _uname(request), "exp": now + 600}
    return {"url": f"/server/download/zip/{t}"}


@router.get("/server/download/zip/{ticket}")
def download_zip(ticket: str, request: Request):
    t = S.zip_tickets.get(ticket)
    if not t or t["exp"] < time.time() or (server_on() and t["user"] != _uname(request)):
        return _err(404, "ลิงก์ดาวน์โหลดหมดอายุ — กดดึงไฟล์ใหม่")
    del S.zip_tickets[ticket]
    ps = [Path(x) for x in t["paths"]]
    total = sum(ST._size(p) for p in ps)
    _log(request, "download", [SP.wsl_to_win(p) for p in ps], size=total, note=f"zip {t['name']}.zip")
    return StreamingResponse(TR.iter_zip([(p, p.name) for p in ps]), media_type="application/zip",
                             headers={"Content-Disposition": _disposition(t["name"] + ".zip")})


# ── trash ────────────────────────────────────────────────────────────────────
@router.get("/server/trash")
def trash_list(request: Request):
    items = S.trash.items(None if _is_admin(request) else _uname(request))
    view = [{k: v for k, v in it.items() if k not in ("record", "moves")} for it in items]
    return {"items": view, "summary": {"count": len(items), "bytes": sum(int(i.get("size") or 0) for i in items)}}


@router.post("/server/trash/{item_id}/cancel")
def trash_cancel(item_id: str, request: Request):
    try:
        r = S.trash.cancel(item_id, _uname(request), _is_admin(request))
    except KeyError:
        return _err(404, "ไม่พบรายการนี้")
    except PermissionError as e:
        return _err(403, str(e))
    except (ValueError, OSError) as e:
        return _err(400, str(e))
    if r["kind"] == "job" and M is not None:
        with M.jobs_lock:
            M.jobs[r["job_id"]] = r["record"]
            M.save_jobs()
    own = r["user"] == _uname(request)
    _log(request, "delete_cancel" if own else "delete_restore", [r["original"]], size=r.get("size", 0),
         note=f"restored to {r.get('restored_to')}")
    return {"restored_to": r.get("restored_to"), "kind": r["kind"]}


@router.post("/server/trash/{item_id}/delete-now")
def trash_delete_now(item_id: str, request: Request):
    if not _is_admin(request):
        return _err(403, "admin only")
    try:
        it = S.trash.delete_now(item_id)
    except KeyError:
        return _err(404, "ไม่พบรายการนี้")
    except OSError as e:
        return _err(400, str(e))
    _log(request, "delete_now", [it["original"]], size=it.get("size", 0), note=f"requested by {it['user']}")
    return {"ok": True}


# ── admin ────────────────────────────────────────────────────────────────────
class NewUser(BaseModel):
    username: str
    password: str
    role: str = "user"


class NewPassword(BaseModel):
    password: str


@router.get("/server/admin/users")
def admin_users():
    return {"users": S.users.list()}


@router.post("/server/admin/users")
def admin_add_user(body: NewUser, request: Request):
    try:
        S.users.add(body.username.strip(), body.password, body.role)
    except ValueError as e:
        return _err(400, str(e))
    _log(request, "settings", [], note=f"user {body.username} added ({body.role})")
    return {"users": S.users.list()}


@router.post("/server/admin/users/{name}/password")
def admin_password(name: str, body: NewPassword, request: Request):
    try:
        S.users.set_password(name, body.password)
    except KeyError:
        return _err(404, "ไม่พบผู้ใช้")
    except ValueError as e:
        return _err(400, str(e))
    S.sessions.drop_user(name)
    _log(request, "settings", [], note=f"password of {name} reset")
    return {"ok": True}


@router.delete("/server/admin/users/{name}")
def admin_remove_user(name: str, request: Request):
    try:
        S.users.remove(name)
    except KeyError:
        return _err(404, "ไม่พบผู้ใช้")
    except ValueError as e:
        return _err(400, str(e))
    S.sessions.drop_user(name)
    _log(request, "settings", [], note=f"user {name} removed")
    return {"users": S.users.list()}


@router.get("/server/admin/log")
def admin_log(user: str = None, action: str = None, since: str = None, until: str = None, q: str = None,
              limit: int = 1000):
    return {"entries": SL.read(S.log, user=user or None, action=action or None, since=since or None,
                               until=until or None, q=q or None, limit=min(max(limit, 1), 20000))}


@router.get("/server/admin/log.xlsx")
def admin_log_xlsx(user: str = None, action: str = None, since: str = None, until: str = None, q: str = None):
    rows = SL.read(S.log, user=user or None, action=action or None, since=since or None, until=until or None,
                   q=q or None, limit=1_000_000)
    d = Path(tempfile.mkdtemp(prefix="ngamp_log_"))
    f = SL.to_xlsx(rows, d / f"file_log_{time.strftime('%Y%m%d_%H%M')}.xlsx")
    return FileResponse(str(f), filename=f.name,
                        media_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")


class Settings(BaseModel):
    nickname: str = ""
    results_root: str = ""
    port: int = 8000


@router.get("/server/admin/settings")
def admin_settings_get():
    return SC.load(S.dir)


@router.post("/server/admin/settings")
def admin_settings_set(body: Settings, request: Request):
    if not SP.drive_exists(body.results_root):
        return _err(400, f"results root {body.results_root}: ไม่พบไดรฟ์นี้บน server")
    if not (1 <= body.port <= 65535):
        return _err(400, "port ไม่ถูกต้อง")
    cfg = SC.load(S.dir)
    restart = body.port != cfg["port"]
    cfg.update({"nickname": body.nickname.strip(), "results_root": body.results_root.strip(), "port": body.port})
    SC.save(cfg, S.dir)
    _log(request, "settings", [], note=f"nickname={cfg['nickname']} results_root={cfg['results_root']} port={cfg['port']}")
    out = dict(cfg)
    if restart:
        out.update({"restart_needed": True, "hint": "รัน server_setup.ps1 ใหม่ (Run as Administrator) แล้วรีสตาร์ต backend"})
    return out


# ── update this server (update.sh, then restart in place) ───────────────────
def _snapshot(d: dict) -> list:
    for _ in range(5):                       # no lock: also asked while jobs_lock is held for the restart
        try:
            return list(d.items())
        except RuntimeError:                 # changed while copying
            time.sleep(0.01)
    return []


def _running_jobs() -> list:
    """Running jobs (and ones paused at a checkpoint), plus add-on tasks waiting or running: those live only in
    memory and would be lost by a restart."""
    out = [f"{j.get('job_name') or jid} ({j.get('owner') or '-'})" for jid, j in _snapshot(M.jobs)
           if j.get("status") in ("running", "waiting_checkpoint")]
    out += [f"{t.get('job_name') or tid} (task)" for tid, t in _snapshot(getattr(M, "TASKS", {}) or {})
            if t.get("status") in ("queued", "running")]
    return out


@router.get("/update/info")
def update_info():
    """The Home page's update button: any logged-in user (server mode), anyone on a single PC."""
    out = admin_update_info()
    out["dev_mode"] = bool(S.updater.dev())       # uvicorn --reload: the button would only be refused
    return out


@router.post("/update/run")
def update_run(request: Request):
    """Unlike the admin's route this one only installs a published newer version (anyone may press it)."""
    try:
        import updater as UPD
        chk = UPD.check_update()
    except Exception as e:
        chk = {"available": False, "error": str(e)}
    if not chk.get("available"):
        return _err(409, "ไม่มีเวอร์ชันใหม่ให้อัปเดต" + (f" ({chk.get('error')})" if chk.get("error") else ""))
    return admin_update_start(request)


@router.get("/server/admin/update")
def admin_update_info():
    try:
        import updater as UPD
        chk = UPD.check_update()
    except Exception as e:                                   # GitHub unreachable: still show the rest
        chk = {"available": False, "error": str(e)}
    st = S.updater.state()
    return {"check": chk, "current_version": _RUNNING_VERSION or _version(), "state": st,
            "log": S.updater.log_tail(60) if st.get("phase") in ("failed", "done", "updating") else "",
            "running": _running_jobs()}


@router.post("/server/admin/update")
def admin_update_start(request: Request):
    gate = getattr(M, "GATE", None)
    hold = gate.hold if gate else (lambda label: None)
    release = gate.release if gate else (lambda: None)
    active = gate.active if gate else (lambda: 0)

    try:
        st = S.updater.start(_uname(request), _running_jobs, hold, release, active, M.save_jobs,
                             lock=getattr(M, "jobs_lock", None))
    except SU.Refused as e:
        return _err(409, str(e), running=e.running)
    _log(request, "server_update", [], note=f"from {st.get('from_version', '')}")
    return {"state": st}


# ── export a finished job into <results root>\<job name> ─────────────────────
class ExportBody(BaseModel):
    kind: str
    report: Optional[dict] = None


@router.post("/server/export/{job_id}")
def export(job_id: str, body: ExportBody, request: Request):
    root = SC.load(S.dir).get("results_root")
    if not root:
        return _err(409, "admin ยังไม่ได้ตั้งโฟลเดอร์ผลงาน (results root) ในหน้า Admin")
    j = M.jobs.get(job_id)
    if not j:
        return _err(404, "ไม่พบงานนี้")
    if body.kind == "result":
        out = M._custom_out(job_id)
        files = []
        if str(j.get("marker", "")).upper() == "SANGER" and hasattr(M, "_sg_pkg_paths"):
            _n, z = M._sg_pkg_paths(job_id, out)          # Sanger: its delivery zip (Download results)
            files = [Path(z)] if Path(z).exists() else []
        else:
            d, man = M._pkg_latest(out)
            files = [d / f["name"] for f in (man or {}).get("files", []) if d and (d / f["name"]).exists()]
        if not files:
            return _err(409, "ยังไม่มีไฟล์ผล — กด Download results เพื่อสร้างก่อน")
    elif body.kind == "report":
        rq = dict(body.report or {})
        rq.setdefault("job_ids", [job_id])
        resp = M.build_report(M.ReportRequest(**rq))
        if isinstance(resp, JSONResponse) or not hasattr(resp, "path"):
            return resp
        files = [Path(resp.path)]
    else:
        return _err(400, "kind must be result or report")
    try:
        dest = SE.export_dir_for(SP.resolve(root), job_id, j.get("job_name") or job_id)
        names = SE.copy_into(files, dest)
    except (ValueError, OSError) as e:
        return _err(400, f"บันทึกลง server ไม่ได้: {e}")
    win = SP.wsl_to_win(dest)
    _log(request, "export_result" if body.kind == "result" else "export_report", [win],
         size=sum(f.stat().st_size for f in files if f.is_file()), note=f"job {job_id}")
    return {"folder": win, "files": names}
