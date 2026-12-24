"""Move a finished job's files to a backup drive, and keep the job usable.

The server disk fills up because a job is never deleted — the raw reads are
often the only copy — while a 6.5 TB drive sits beside it nearly empty. This
moves the whole job (uploads and results) to that drive, records where it went,
and leaves the job in the program: its report can still be opened and rebuilt,
straight from the backup, because every reader resolves the job's folders
through job_in()/job_out() in main.py rather than assuming the server folders.

What makes this safe to run on the only copy of someone's data:

  * nothing is deleted until the copy has been checked file by file (same
    relative path, same size) — a short copy deletes nothing and the job stays
    where it was;
  * the destination is written beside the real one and renamed into place, so a
    half-finished folder is never mistaken for an archive;
  * a running job is refused.

Design: docs/superpowers/specs/2026-12-24-job-archive-design.md
"""
from __future__ import annotations

import json
import os
import re
import shutil
import time
import uuid
from pathlib import Path

DB_PATHS = Path(__file__).resolve().parent / "databases" / "db_paths.json"
KEY = "archive_root"


# ── where the backup lives ───────────────────────────────────────────────────
def root() -> Path | None:
    """The configured backup root, or None when the feature is not set up."""
    try:
        v = json.loads(DB_PATHS.read_text()).get(KEY, "")
    except Exception:
        return None
    return Path(v) if v else None


def set_root(path: str) -> None:
    d = {}
    try:
        d = json.loads(DB_PATHS.read_text())
    except Exception:
        pass
    d[KEY] = str(path or "")
    DB_PATHS.parent.mkdir(parents=True, exist_ok=True)
    DB_PATHS.write_text(json.dumps(d, indent=2))
    if path:
        # the marker is what tells a real backup folder from an empty mount
        # point left behind by a drive that is not attached
        p = Path(path)
        p.mkdir(parents=True, exist_ok=True)
        (p / MARK).write_text("NextGen-Amplicon archive root\n")


MARK = ".ngamp_archive_root"      # written once, when the root is set up


def reachable() -> bool:
    """The root is there, it is the folder we set up, and it can be written to.

    Two traps this has to avoid, both of which turn the feature into the thing
    it exists to prevent:

      * creating the root. On WSL a detached drive leaves /mnt/i as an empty
        directory on the SERVER's own disk, so mkdir() succeeds and the console
        reports a healthy backup drive — and then jobs are 'archived' onto the
        disk the user was trying to empty, and vanish from view the moment the
        real drive is mounted over them. So: never mkdir here, and only trust a
        root that still carries the marker set_root() wrote.
      * one shared probe name. This is polled from several pages at once, and a
        shared name means two callers delete each other's probe and both report
        the drive missing. The probe carries the pid and a random suffix."""
    r = root()
    if not r:
        return False
    try:
        if not r.is_dir() or not (r / MARK).is_file():
            return False
        probe = r / f".ngamp_write_test.{os.getpid()}.{uuid.uuid4().hex[:8]}"
        probe.write_text("ok")
        probe.unlink()
        return True
    except Exception:
        return False


def why_unreachable() -> str:
    """One sentence for the console. 'It is not there' and 'the drive was
    swapped' need different actions from the person."""
    r = root()
    if not r:
        return "no backup folder is set up"
    if not r.is_dir():
        return f"{r} is not there — is the drive attached?"
    if not (r / MARK).is_file():
        try:
            has_content = any(r.iterdir())
        except OSError:
            has_content = False
        if has_content:
            return (f"{r} has files in it but the marker this program wrote is gone. If this is "
                    "the right folder, open Settings and save the same path again to put it back.")
        return (f"{r} is empty and has no marker — an unmounted drive leaves a folder like this "
                "behind. Is the drive attached?")
    return "" if reachable() else f"{r} cannot be written to"


def status() -> dict:
    r = root()
    free_gb = None
    if r and r.is_dir():
        try:
            free_gb = round(shutil.disk_usage(r).free / 1e9, 1)
        except Exception:
            pass
    ok = reachable()
    return {"configured": bool(r), "root": str(r or ""),
            "reachable": ok, "free_gb": free_gb,
            "why": "" if ok else why_unreachable()}


# ── reading a job's state ────────────────────────────────────────────────────
def info(job: dict) -> dict:
    return job.get("archive") or {}


def is_archived(job: dict) -> bool:
    return info(job).get("state") == "done"


def is_busy(job: dict) -> bool:
    return info(job).get("state") in ("moving", "restoring")


_ID_RE = re.compile(r"[A-Za-z0-9_-]{1,80}$")


def job_root(job_id: str, job: dict, any_state: bool = False) -> Path | None:
    """Where this job's files are, when they are not on the server.

    any_state=True also answers for a job that is mid-move or wedged — the
    cleanup on start-up needs that, and so does deleting a job whose move
    failed; otherwise the folder on the backup drive is orphaned."""
    a = info(job)
    if not any_state and a.get("state") != "done":
        return None
    r = a.get("root") or ""
    if not r or not _ID_RE.match(job_id):
        return None
    return Path(r) / job_id


# ── measuring and moving ─────────────────────────────────────────────────────
def measure(*folders: Path) -> tuple[int, int]:
    """(files, bytes) of what would move. Symlinks are counted as nothing: they
    point at a folder the user imported and are not ours to move."""
    n = b = 0
    for folder in folders:
        if not folder or not folder.is_dir():
            continue
        for p in folder.rglob("*"):
            if p.is_symlink() or not p.is_file():
                continue
            try:
                b += p.stat().st_size
                n += 1
            except OSError:
                pass
    return n, b


def _retarget(link: Path, target: str, moves: list[tuple[Path, Path]]) -> str:
    """A symlink whose target is inside one of the folders being moved has to
    point at the new place, or it dangles the moment the source is deleted.

    This is not hypothetical: the ONT-WGS pipeline links each sample's filtered
    reads from _wgs_work/<sample>/ to an ABSOLUTE path inside uploads/<job>/,
    and the shotgun functional step does the same. Left alone, read-based
    taxonomy and reference remapping break on every archived WGS job, and the
    app blames the missing reads on the user."""
    if not os.path.isabs(target):
        return target                       # relative links move with the tree
    tp = Path(target)
    for src_root, dst_root in moves:
        try:
            rel = tp.relative_to(src_root)
        except ValueError:
            continue
        return str(dst_root / rel)
    return target


def _copy_tree(src: Path, dst: Path, on_bytes=None, moves=None) -> None:
    """copy2 every file, and keep every symlink a symlink — never following one,
    because an imported folder could be the whole drive. Directory symlinks are
    recreated too: os.walk lists them in `dirs` and does not descend, so copying
    only `files` dropped them silently and the source was then deleted."""
    moves = moves or []
    dst.mkdir(parents=True, exist_ok=True)
    for cur, dirs, files in os.walk(src, followlinks=False):
        rel = Path(cur).relative_to(src)
        (dst / rel).mkdir(parents=True, exist_ok=True)
        for name in list(dirs):
            s = Path(cur) / name
            if s.is_symlink():
                dirs.remove(name)           # os.walk would not descend anyway
                d = dst / rel / name
                if d.is_symlink() or d.exists():
                    d.unlink()
                os.symlink(_retarget(s, os.readlink(s), moves), d)
        for name in files:
            s = Path(cur) / name
            d = dst / rel / name
            if s.is_symlink():
                if d.exists() or d.is_symlink():
                    d.unlink()
                os.symlink(_retarget(s, os.readlink(s), moves), d)
                continue
            shutil.copy2(s, d)
            if on_bytes:
                try:
                    on_bytes(d.stat().st_size)
                except OSError:
                    pass


def _walk_all(d: Path):
    """Every entry under d, symlinks included and never followed. rglob() does
    not descend into a symlinked directory, which is exactly the blind spot that
    let a dropped directory link pass verification."""
    for cur, dirs, files in os.walk(d, followlinks=False):
        for name in list(dirs):
            p = Path(cur) / name
            if p.is_symlink():
                dirs.remove(name)
                yield p
        for name in files:
            yield Path(cur) / name


def _verify(src: Path, dst: Path, moves=None) -> tuple[list[str], int]:
    """Every file of src present in dst with the same size, and every symlink
    present as a symlink. Returns (first few bad paths, how many in all) — the
    count is separate because stopping the listing early used to be reported as
    '20 file(s) did not copy' when it was fifty thousand."""
    bad, n = [], 0
    for p in _walk_all(src):
        rel = p.relative_to(src)
        q = dst / rel
        ok = True
        try:
            if p.is_symlink():
                # same kind AND the destination this link was meant to get: a
                # mistake in _retarget is invisible otherwise, and a link left
                # pointing into the deleted source reads as a lost file later
                ok = q.is_symlink() and os.readlink(q) == _retarget(p, os.readlink(p), moves or [])
            elif p.is_file():
                ok = q.is_file() and not q.is_symlink() and q.stat().st_size == p.stat().st_size
        except OSError:
            ok = False
        if not ok:
            n += 1
            if len(bad) < 20:
                bad.append(str(rel))
    return bad, n


def move_job(job_id: str, job: dict, in_dir: Path, out_dir: Path,
             progress=None, save=None) -> dict:
    """Copy both folders to the backup root, verify, then delete the originals.

    Returns the new {"uploads", "results"} paths. Raises on any failure, having
    deleted nothing from the server."""
    r = root()
    if not r:
        raise RuntimeError("no archive_root is configured")
    if not reachable():
        raise RuntimeError(f"the backup folder {r} cannot be written to")
    dest = r / job_id
    staging = r / f".{job_id}.partial"
    if staging.exists():
        shutil.rmtree(staging, ignore_errors=True)
    if dest.exists():
        raise RuntimeError(f"{dest} already exists — restore or remove it first")

    for d in (in_dir, out_dir):
        if d.is_symlink():
            raise RuntimeError(f"{d} is a link to another folder, not the job's own — "
                               "moving it would copy what it points at and free nothing")
    files, total = measure(in_dir, out_dir)
    free = shutil.disk_usage(r).free
    if total + 1_000_000_000 > free:
        raise RuntimeError(f"the backup drive has {free/1e9:.0f} GB free and the job needs "
                           f"{total/1e9:.0f} GB")
    moved = [0]

    def bump(n):
        moved[0] += n
        if progress:
            progress(moved[0], total, files)

    staging.mkdir(parents=True)
    try:
        moves = [(in_dir.resolve(), dest / "uploads"), (out_dir.resolve(), dest / "results")]
        for src, name in ((in_dir, "uploads"), (out_dir, "results")):
            if src and src.is_dir():
                _copy_tree(src, staging / name, bump, moves)
        for src, name in ((in_dir, "uploads"), (out_dir, "results")):
            if src and src.is_dir():
                bad, n = _verify(src, staging / name, moves)
                if bad:
                    raise RuntimeError(
                        f"{n} file(s) did not copy, first: {bad[0]}. If something was writing to "
                        "this job while it moved (a report or a package being built), nothing is "
                        "lost — the job is still on the server; try again when that has finished.")
        # the job's own row, so a backup folder means something without jobs.json
        (staging / "job.json").write_text(json.dumps(
            dict({k: v for k, v in job.items() if k not in ("log_lines",)}, job_id=job_id),
            indent=2, default=str))
        staging.rename(dest)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise

    for src in (in_dir, out_dir):                # only now
        if src and src.is_dir():
            shutil.rmtree(src, ignore_errors=True)
    if save:
        save()
    return {"uploads": str(dest / "uploads"), "results": str(dest / "results"),
            "files": files, "bytes": total}


def restore_job(job_id: str, job: dict, in_dir: Path, out_dir: Path,
                progress=None) -> dict:
    """The reverse: copy back to the server folders, verify, delete the backup."""
    src_root = job_root(job_id, job)
    if not src_root or not src_root.is_dir():
        raise RuntimeError("the backup folder for this job cannot be found")
    for d in (in_dir, out_dir):
        if d.exists() and any(x for x in d.iterdir() if not x.name.startswith(".")):
            raise RuntimeError(f"{d} already holds files — the job may already be on the server")
    files, total = measure(src_root / "uploads", src_root / "results")
    free = shutil.disk_usage(in_dir.parent).free
    if total + 1_000_000_000 > free:
        raise RuntimeError(f"this server has {free/1e9:.0f} GB free and the job needs "
                           f"{total/1e9:.0f} GB")
    moved = [0]

    def bump(n):
        moved[0] += n
        if progress:
            progress(moved[0], total, files)

    # Staged and renamed, exactly like the move: a restore that dies half way
    # used to leave a partial copy in the server folder, which then tripped the
    # "not empty" guard above and blocked every later attempt — curable only
    # with a shell on the server.
    staged = []
    try:
        for name, dst in (("uploads", in_dir), ("results", out_dir)):
            s = src_root / name
            if not s.is_dir():
                continue
            tmp = dst.parent / f".{dst.name}.restoring"
            shutil.rmtree(tmp, ignore_errors=True)
            moves = [(src_root / "uploads", in_dir.resolve()),
                     (src_root / "results", out_dir.resolve())]
            _copy_tree(s, tmp, bump, moves)
            bad, n = _verify(s, tmp, moves)
            if bad:
                raise RuntimeError(f"{n} file(s) did not copy back, first: {bad[0]}")
            staged.append((tmp, dst))
        for tmp, dst in staged:
            if dst.exists():
                shutil.rmtree(dst, ignore_errors=True)
            tmp.rename(dst)
    except Exception:
        for tmp, _ in staged:
            shutil.rmtree(tmp, ignore_errors=True)
        for name, dst in (("uploads", in_dir), ("results", out_dir)):
            shutil.rmtree(dst.parent / f".{dst.name}.restoring", ignore_errors=True)
        raise
    shutil.rmtree(src_root, ignore_errors=True)
    return {"files": files, "bytes": total, "at": time.time()}


def is_complete_archive(dest: Path | None, job_id: str) -> bool:
    """True when dest is the archive of this job and the move finished.

    <root>/<id> only ever comes into being through staging.rename(dest), after
    every file has been checked, and job.json is written in the same staging
    folder — so both together are proof. "A folder with that name exists" is
    not: a failed second attempt, a half-deleted restore or a folder the user
    made by hand all look like that."""
    if not dest or not dest.is_dir():
        return False
    jf = dest / "job.json"
    if not jf.is_file():
        return False
    try:
        d = json.loads(jf.read_text())
    except Exception:
        return False
    if d.get("job_id") and str(d["job_id"]) != job_id:
        return False
    return (dest / "uploads").is_dir() or (dest / "results").is_dir()


def orphans(known_ids) -> list[Path]:
    """Folders on the backup drive this app wrote and no job points at any more:
    a job folder carrying job.json whose id is gone from the history, and the
    debris of an interrupted move. Nothing else — the root is a folder the user
    chose on a drive that holds their own work, and a sweep that deleted every
    unrecognised name there would take it with it."""
    r = root()
    out = []
    if not r or not r.is_dir() or not reachable():
        return out
    out.extend(partials(keep_ids=known_ids))
    try:
        for p in r.iterdir():
            if not p.is_dir() or p.name.startswith(".") or p.name in known_ids:
                continue
            if p.is_symlink():
                continue                       # someone's shortcut, not an archive
            if _ID_RE.match(p.name) and is_complete_archive(p, p.name):
                out.append(p)
    except OSError:
        pass
    return out


# ── after a crash ────────────────────────────────────────────────────────────
def reconcile(job_id: str, job: dict, in_dir: Path, out_dir: Path) -> dict | None:
    """Work out where a job's files really are, for a move that never finished.

    A backend killed mid-copy leaves the job saying "moving" for ever: the
    console shows a progress bar that never advances, archiving refuses
    ("already being moved") and restoring refuses ("already on the server").
    Called on start-up for every job that is not in a settled state, this looks
    at the disk instead of at the record and returns what the job dict should
    say — or None when there is nothing to change.

    The rule is the same one the move itself follows: the server copy wins while
    it exists, because it is the one that was never deleted."""
    a = info(job)
    if a.get("state") not in ("moving", "restoring"):
        return None
    r = a.get("root") or str(root() or "")
    # Only decide when the drive THIS job was archived to is there. reachable()
    # answers for the root Settings names now, which may have been changed since
    # — judging a job against someone else's drive is how a pointer to a safe
    # 200 GB folder gets cleared.
    if not r or not (Path(r) / MARK).is_file():
        return None
    dest = (Path(r) / job_id) if r and _ID_RE.match(job_id) else None
    staging = (Path(r) / f".{job_id}.partial") if r and _ID_RE.match(job_id) else None
    if staging and staging.exists():
        shutil.rmtree(staging, ignore_errors=True)      # never a usable archive
    for d in (in_dir, out_dir):                         # half-finished restores
        shutil.rmtree(d.parent / f".{d.name}.restoring", ignore_errors=True)

    # <root>/<id> exists only after every file was copied and checked, so when
    # it is there it is the job — whatever is left on the server is the remains
    # of a delete that did not get to the end. The other way round (believing a
    # non-empty server folder) threw away the pointer to the only copy of the
    # raw reads when a crash landed between the two rmtree calls.
    was_restoring = a.get("state") == "restoring"
    server_whole = all(
        (not (dest / n).is_dir()) or (d.is_dir() and any(d.iterdir()))
        for n, d in (("uploads", in_dir), ("results", out_dir))) if dest else False
    if was_restoring and server_whole:
        # The restore had copied and renamed everything; only the last step —
        # removing the backup folder — did not happen. Undoing that would throw
        # away hours of copying and leave the person looking at "Backup" after
        # asking for the opposite.
        if dest and dest.is_dir():
            shutil.rmtree(dest, ignore_errors=True)
        return {"state": "", "where": "server", "error": "", "clear_dirs": True}
    if is_complete_archive(dest, job_id):
        for d in (in_dir, out_dir):              # leftovers of the interrupted delete
            if d.is_dir():
                shutil.rmtree(d, ignore_errors=True)
        return {"state": "done", "where": "backup", "root": r, "error": "",
                "uploads": str(dest / "uploads"), "results": str(dest / "results")}
    on_server = any(d.is_dir() and any(d.iterdir()) for d in (in_dir, out_dir))
    if on_server:
        return {"state": "", "where": "server", "error":
                "the move did not finish (the backend stopped) — the job is still on the server",
                "clear_dirs": True}
    return {"state": "", "where": "server", "error":
            "the move did not finish and no files were found on either side — check "
            f"{dest or r} by hand", "clear_dirs": True}


def partials(keep_ids=()) -> list[Path]:
    """Left-over .<id>.partial folders on the backup drive — a crashed move's
    debris, which nothing else would ever collect."""
    r = root()
    out = []
    if not r or not r.is_dir():
        return out
    try:
        for p in r.iterdir():
            if p.is_dir() and p.name.startswith(".") and p.name.endswith(".partial"):
                if p.name[1:-8] not in keep_ids:
                    out.append(p)
    except OSError:
        pass
    return out


TRASH = ".ngamp_trash"
_TRASH_RE = re.compile(r"[A-Za-z0-9_-]{1,80}\.\d{10}$")


def to_trash(job_id: str, folder: Path) -> Path:
    """Move an archived job's folder aside on the backup drive itself.

    A rename on the same drive, so a 200 GB job takes no time and no space —
    which is what lets the server-mode delete keep its promise of 15 days and a
    way back without copying everything onto the disk the user just emptied."""
    # the folder's own parent, never root(): the admin may have pointed Settings
    # at a different drive since this job was archived, and a rename across
    # drives fails — which used to delete the row and leave the files behind
    bin_ = folder.parent / TRASH
    bin_.mkdir(parents=True, exist_ok=True)
    (bin_ / ".keep").write_text(
        "Jobs deleted from NextGen-Amplicon wait here for 15 days, then go.\n"
        "Only folders named <job id>.<timestamp> are touched; anything else you put\n"
        "here is left alone.\n")
    dest = bin_ / f"{job_id}.{int(time.time())}"
    folder.rename(dest)
    return dest


def purge_trash(days: int = 15) -> list[Path]:
    """Folders in the backup drive's trash older than `days`. The server's purge
    thread calls this so the backup drive is tidied on the same schedule."""
    r = root()
    gone = []
    if not r or not reachable():
        return gone
    bin_ = r / TRASH
    if not bin_.is_dir():
        return gone
    cutoff = time.time() - days * 86400
    for p in bin_.iterdir():
        # only what to_trash() itself wrote: <job id>.<10-digit epoch>. Anything
        # else in here is the user's — the folder has a .keep file inviting them
        # to look, and a stray name whose last piece parses as a number ("backup
        # .2023") must not be read as 1970 and deleted on the first sweep.
        if not p.is_dir() or p.is_symlink() or not _TRASH_RE.match(p.name):
            continue
        if float(p.name.rsplit(".", 1)[-1]) < cutoff:
            shutil.rmtree(p, ignore_errors=True)
            gone.append(p)
    return gone
