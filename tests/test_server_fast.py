#!/usr/bin/env python3
"""LAN server mode (v2.57): settings, users / sessions / access gate, server drive paths, file log,
15-day trash, resumable upload / ranged download / zip, export folders, HTTP wiring, console, Windows setup.
No network, no FastAPI TestClient."""
import json
import os
import sys
import tempfile
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:300]}"))
    if not cond:
        FAILS.append(name)


def raises(fn, exc=Exception):
    try:
        fn()
    except exc as e:
        return e
    return None


# ── config ───────────────────────────────────────────────────────────────────
def t_config(tmp: Path):
    import server_config as SC
    d = tmp / "cfg"
    d.mkdir()
    check("config: defaults when nothing saved",
          SC.load(d) == {"enabled": False, "nickname": "", "results_root": "", "port": 8000}, SC.load(d))
    check("config: off by default", SC.enabled(d) is False)
    SC.save({"enabled": True, "nickname": "NGS2", "results_root": "D:\\R", "port": 8000}, d)
    check("config: enabled after save", SC.enabled(d) is True)
    check("config: nickname kept", SC.load(d)["nickname"] == "NGS2")
    time.sleep(0.01)
    (d / "server.json").write_text("{not json")
    os.utime(d / "server.json", (time.time() + 5, time.time() + 5))
    check("config: corrupt file → defaults (server mode off, never half-on)",
          SC.load(d)["enabled"] is False and SC.enabled(d) is False)


def admin_cli(d: Path, *args, stdin=""):
    import subprocess
    env = dict(os.environ, NGAMP_SERVER_DIR=str(d), NGAMP_MNT=str(fake_mnt(d.parent, "mnt_cli")))
    return subprocess.run([sys.executable, str(ROOT / "backend" / "server_admin.py"), *args],
                          input=stdin, capture_output=True, text=True, env=env, timeout=60)


def t_cli(tmp: Path):
    d = tmp / "cli"
    p = admin_cli(d, "status")
    check("cli: status works on a fresh machine", p.returncode == 0 and '"enabled": false' in p.stdout,
          p.stdout + p.stderr)
    p = admin_cli(d, "enable", "--nickname", "NGS2")
    check("cli: enable refuses without --results-root", p.returncode != 0, p.stdout + p.stderr)
    p = admin_cli(d, "disable")
    check("cli: disable leaves server mode off", p.returncode == 0 and '"enabled": false' in admin_cli(d, "status").stdout)


def t_auth(tmp: Path):
    import server_auth as SA
    h = SA.hash_password("s3cret")
    check("auth: hash round-trip", SA.verify_password("s3cret", h))
    check("auth: wrong password refused", not SA.verify_password("nope", h))
    check("auth: two hashes of one password differ (salted)", SA.hash_password("s3cret") != h)
    check("auth: scrypt format", h.startswith("scrypt$16384$8$1$"), h[:30])

    d = tmp / "auth"
    us = SA.UserStore(d / "users.json")
    us.add("boss", "pw-admin", role="admin")
    us.add("bi1", "x")
    check("auth: user check ok", us.check("bi1", "x") == {"name": "bi1", "role": "user"}, us.check("bi1", "x"))
    check("auth: wrong password → None", us.check("bi1", "y") is None)
    check("auth: unknown user → None", us.check("ghost", "x") is None)
    check("auth: list has no hashes", all(set(u) == {"name", "role"} for u in us.list()), us.list())
    check("auth: duplicate refused", raises(lambda: us.add("bi1", "z"), ValueError) is not None)
    check("auth: invalid name refused", raises(lambda: us.add("a b", "z"), ValueError) is not None)
    check("auth: removing the only admin refused", raises(lambda: us.remove("boss"), ValueError) is not None)
    us.set_password("bi1", "new")
    check("auth: password changed", us.check("bi1", "new") is not None and us.check("bi1", "x") is None)
    check("auth: users survive reload", SA.UserStore(d / "users.json").check("boss", "pw-admin") is not None)

    ss = SA.SessionStore(d / "sessions.json")
    now = 1_000_000.0
    tok = ss.create({"name": "bi1", "role": "user"}, now=now)
    check("auth: session valid", ss.get(tok, now=now + 60) == {"name": "bi1", "role": "user"})
    check("auth: session survives a backend restart",
          SA.SessionStore(d / "sessions.json").get(tok, now=now + 120) is not None)
    check("auth: idle 13 h → expired", ss.get(tok, now=now + 120 + 13 * 3600) is None)
    # "remember me": the login stays for 30 days of not being used (each use starts the 30 days again)
    tr = ss.create({"name": "bi1", "role": "user"}, now=now, remember=True)
    check("auth: remembered login survives 13 h idle", ss.get(tr, now=now + 13 * 3600) is not None)
    check("auth: remembered login survives a restart, 29 days later",
          SA.SessionStore(d / "sessions.json").get(tr, now=now + 13 * 3600 + 29 * 86400) is not None)
    check("auth: remembered login unused for 31 days → expired", ss.get(tr, now=now + 13 * 3600 + 29 * 86400 + 31 * 86400) is None)
    t2 = ss.create({"name": "bi1", "role": "user"}, now=now)
    ss.drop_user("bi1")
    check("auth: drop_user ends their sessions", ss.get(t2, now=now + 1) is None)
    check("auth: unknown token → None", ss.get("nope", now=now) is None)

    U, A = {"name": "bi1", "role": "user"}, {"name": "boss", "role": "admin"}
    g = SA.gate
    check("gate: server mode off → allow", g("/jobs", "GET", False, None) == "allow")
    check("gate: on, no session → login", g("/jobs", "GET", True, None) == "login")
    check("gate: console page public", g("/", "GET", True, None) == "allow")
    check("gate: static assets public", g("/beta/x.js", "GET", True, None) == "allow"
          and g("/assets/a.css", "GET", True, None) == "allow")
    check("gate: status / login public", g("/server/status", "GET", True, None) == "allow"
          and g("/server/login", "POST", True, None) == "allow")
    check("gate: launcher pre-login endpoints public", all(g(p, "GET", True, None) == "allow"
          for p in ("/version", "/license/status", "/license/machine-id")))
    check("gate: classic UI needs login", g("/classic", "GET", True, None) == "login")
    check("gate: user → admin pages forbidden", g("/server/admin/users", "GET", True, U) == "forbidden")
    check("gate: user → orphan cleanup forbidden", g("/results/cleanup", "DELETE", True, U) == "forbidden")
    check("gate: user → licence activate forbidden", g("/license/activate", "POST", True, U) == "forbidden")
    check("gate: user → jobs allowed", g("/jobs", "GET", True, U) == "allow")
    check("gate: admin → admin pages allowed", g("/server/admin/users", "GET", True, A) == "allow"
          and g("/results/cleanup", "DELETE", True, A) == "allow")
    check("gate: '/server/statusX' is not public", g("/server/statusX", "GET", True, None) == "login")


def t_cli_users(tmp: Path):
    import server_auth as SA
    d = tmp / "cli2"
    p = admin_cli(d, "enable", "--results-root", "D:\\R")
    check("cli: enable refuses when no admin exists and none is created", p.returncode != 0, p.stdout + p.stderr)
    p = admin_cli(d, "enable", "--results-root", "D:\\R", "--nickname", "NGS2", "--admin", "boss",
                  stdin="pw1\npw1\n")
    check("cli: enable --admin creates the admin and turns server mode on",
          p.returncode == 0 and SA.UserStore(d / "users.json").check("boss", "pw1") == {"name": "boss", "role": "admin"}
          and '"enabled": true' in admin_cli(d, "status").stdout, p.stdout + p.stderr)
    p = admin_cli(d, "adduser", "bi1", stdin="a\na\n")
    check("cli: adduser", p.returncode == 0 and SA.UserStore(d / "users.json").check("bi1", "a") is not None,
          p.stdout + p.stderr)
    p = admin_cli(d, "adduser", "bi2", stdin="a\nb\n")
    check("cli: adduser refuses mismatched passwords", p.returncode != 0)
    p = admin_cli(d, "passwd", "bi1", stdin="c\nc\n")
    check("cli: passwd", p.returncode == 0 and SA.UserStore(d / "users.json").check("bi1", "c") is not None)
    p = admin_cli(d, "deluser", "bi1")
    check("cli: deluser", p.returncode == 0 and SA.UserStore(d / "users.json").check("bi1", "c") is None)
    p = admin_cli(d, "deluser", "boss")
    check("cli: deluser refuses the last admin", p.returncode != 0)
    p = admin_cli(d, "enable", "--results-root", "Q:\\R")
    check("cli: enable refuses a results root on a drive the server does not have",
          p.returncode != 0 and "Q:" in (p.stdout + p.stderr), p.stdout + p.stderr)


def fake_mnt(tmp: Path, name="mnt") -> Path:
    m = tmp / name
    for x in ("c", "d"):
        (m / x).mkdir(parents=True, exist_ok=True)
    (m / "wsl").mkdir(exist_ok=True)              # not a drive letter: never listed
    return m


def t_paths(tmp: Path):
    import server_paths as SP
    m = fake_mnt(tmp)
    SP.set_mnt(m)
    check("paths: D:\\ → /mnt/d", SP.win_to_wsl("D:\\NGS\\a b") == m / "d" / "NGS" / "a b", SP.win_to_wsl("D:\\NGS\\a b"))
    check("paths: forward slashes too", SP.win_to_wsl("d:/NGS") == m / "d" / "NGS")
    check("paths: back to Windows", SP.wsl_to_win(m / "d" / "NGS" / "x") == "D:\\NGS\\x")
    check("paths: drive root back to Windows", SP.wsl_to_win(m / "c") == "C:\\")
    check("paths: .. escaping the drive refused",
          raises(lambda: SP.resolve("D:\\x\\..\\..\\etc"), ValueError) is not None)
    check("paths: Linux path refused", raises(lambda: SP.resolve("/etc/passwd"), ValueError) is not None)
    check("paths: WSL home refused", raises(lambda: SP.resolve(str(m / "wsl")), ValueError) is not None)
    check("paths: resolve keeps a normal path", SP.resolve("D:\\NGS\\..\\NGS2") == m / "d" / "NGS2")
    check("paths: drives = C, D", [x["letter"] for x in SP.drives()] == ["C", "D"], SP.drives())
    (m / "d" / "zeta").mkdir()
    (m / "d" / "Alpha.txt").write_text("x")
    (m / "d" / ".ngamp_trash").mkdir()
    (m / "d" / ".a.fq.123.ngamp-part").write_text("x")
    L = SP.list_dir("D:\\")
    names = [e["name"] for e in L["entries"]]
    check("paths: folders first, trash and part files hidden", names == ["zeta", "Alpha.txt"], names)
    check("paths: drive root has no parent", L["parent"] is None and L["path"] == "D:\\")
    check("paths: sub folder parent", SP.list_dir("D:\\zeta")["parent"] == "D:\\")
    ok = raises(lambda: SP.check_name("ตัวอย่าง 1.fastq.gz"))
    check("names: Thai + spaces allowed", ok is None, ok)
    for bad in ("a:b", "a*b", 'a"b', "a|b", "a<b", "a/b", "a\\b", "x.", "x ", "NUL.txt", "con", "COM3", "",
                "a" * 256):
        e = raises(lambda: SP.check_name(bad), ValueError)
        check(f"names: refused {bad[:12]!r}", e is not None and "Windows" in str(e), e)


def t_log(tmp: Path):
    import server_log as SL
    lp = tmp / "log" / "file_log.jsonl"
    SL.append(lp, "bi1", "192.168.1.50", "upload", ["D:\\NGS\\a.fastq.gz"], size=100)
    time.sleep(0.002)
    SL.append(lp, "bi2", "192.168.1.51", "download", ["D:\\NGS\\b.txt"], size=5)
    time.sleep(0.002)
    SL.append(lp, "bi1", "192.168.1.50", "mkdir", ["D:\\NGS\\new"], note="for run 3")
    rows = SL.read(lp)
    check("log: newest first", [r["action"] for r in rows] == ["mkdir", "download", "upload"], rows)
    check("log: fields", set(rows[0]) >= {"ts", "user", "ip", "action", "paths", "size", "result", "note"}, rows[0])
    check("log: filter by user", [r["action"] for r in SL.read(lp, user="bi1")] == ["mkdir", "upload"])
    check("log: filter by action", len(SL.read(lp, action="download")) == 1)
    check("log: text search in paths", [r["action"] for r in SL.read(lp, q="FASTQ")] == ["upload"])
    check("log: text search in note", [r["action"] for r in SL.read(lp, q="run 3")] == ["mkdir"])
    check("log: unknown action refused", raises(lambda: SL.append(lp, "x", "", "hack", []), ValueError) is not None)
    x = SL.to_xlsx(rows, tmp / "log" / "log.xlsx")
    import openpyxl
    ws = openpyxl.load_workbook(x).active
    hdr = [c.value for c in ws[1]]
    check("log: Excel header", hdr == ["เวลา", "ผู้ใช้", "IP", "การกระทำ", "ไฟล์/โฟลเดอร์", "ขนาด (bytes)", "ผล", "หมายเหตุ"], hdr)
    check("log: Excel rows", ws.max_row == 4, ws.max_row)


def t_trash(tmp: Path):
    import server_paths as SP
    import server_trash as ST
    m = fake_mnt(tmp, "mnt_trash")
    SP.set_mnt(m)
    sd = tmp / "trash_srv"
    tr = ST.Trash(sd)
    f = m / "d" / "NGS" / "a.fastq.gz"
    f.parent.mkdir(parents=True)
    f.write_bytes(b"x" * 1000)
    t0 = 2_000_000.0
    it = tr.request(f, "bi1", now=t0)
    check("trash: original gone", not f.exists())
    check("trash: kept under the drive's .ngamp_trash", Path(it["trash_path"]).exists()
          and Path(it["trash_path"]).is_relative_to(m / "d" / ".ngamp_trash"), it)
    check("trash: purge after exactly 15 days", it["purge_at"] - it["requested_at"] == 15 * 86400)
    check("trash: original shown as a Windows path", it["original"] == "D:\\NGS\\a.fastq.gz", it["original"])
    check("trash: size recorded", it["size"] == 1000)
    check("trash: summary", tr.summary() == {"count": 1, "bytes": 1000}, tr.summary())
    check("trash: other user cannot cancel",
          raises(lambda: tr.cancel(it["id"], "bi2", is_admin=False), PermissionError) is not None)
    r = tr.cancel(it["id"], "bi1", is_admin=False)
    check("trash: requester cancels → restored in place", f.exists() and r["restored_to"] == "D:\\NGS\\a.fastq.gz", r)
    check("trash: cancelled item leaves the list", tr.items() == [])

    it = tr.request(f, "bi1", now=t0)
    f.write_bytes(b"new")                                  # someone made a new file with the same name
    r = tr.cancel(it["id"], "boss", is_admin=True)
    check("trash: admin restores; name taken → _restored",
          (f.parent / "a_restored.fastq.gz").exists() and r["restored_to"].endswith("a_restored.fastq.gz"), r)

    g = m / "d" / "NGS" / "b.txt"
    g.write_text("b")
    it = tr.request(g, "bi1", now=t0)
    purged, failed = tr.purge_due(now=t0 + 15 * 86400 - 5)
    check("trash: not purged before 15 days", purged == [] and len(tr.items()) == 1)
    purged, failed = tr.purge_due(now=t0 + 15 * 86400 + 1)
    check("trash: purged after 15 days", len(purged) == 1 and tr.items() == [] and not Path(it["trash_path"]).exists())

    h = m / "d" / "NGS" / "c.txt"
    h.write_text("c")
    it = tr.request(h, "bi1", now=t0)
    tr.delete_now(it["id"])
    check("trash: admin delete now", tr.items() == [] and not Path(it["trash_path"]).exists())

    # Review Focus 5: the drive is gone when the purge runs
    k = m / "c" / "k.txt"
    k.write_text("k")
    it = tr.request(k, "bi1", now=t0)
    (m / "c").rename(m / "c_unplugged")
    purged, failed = tr.purge_due(now=t0 + 16 * 86400)
    check("trash: missing drive → purge failed, item kept for next time",
          len(failed) == 1 and len(tr.items()) == 1, (purged, failed))
    (m / "c_unplugged").rename(m / "c")
    purged, failed = tr.purge_due(now=t0 + 16 * 86400)
    check("trash: purged once the drive is back", len(purged) == 1 and tr.items() == [])

    # Review Focus 4: a running job uses the folder
    run = m / "d" / "runs" / "job1"
    run.mkdir(parents=True)
    e = raises(lambda: tr.request(m / "d" / "runs", "bi1", busy={run}), ValueError)
    check("trash: folder containing a running job's folder refused", e is not None and "กำลังรัน" in str(e), e)
    e = raises(lambda: tr.request(run / "sub", "bi1", busy={run}), ValueError)
    check("trash: folder inside a running job's folder refused", e is not None)

    # jobs (results / uploads inside WSL)
    res, upl = tmp / "wsl_results" / "j1", tmp / "wsl_uploads" / "j1"
    res.mkdir(parents=True); upl.mkdir(parents=True)
    (res / "r.txt").write_text("r"); (upl / "u.fq").write_text("uu")
    it = tr.request_job("j1", {"job_name": "U2BI-1", "status": "completed"}, [res, upl], "bi1", now=t0)
    check("trash: job dirs moved", not res.exists() and not upl.exists() and it["kind"] == "job")
    check("trash: job trash lives in the server folder", Path(it["trash_path"]).is_relative_to(sd))
    r = tr.cancel(it["id"], "bi1", is_admin=False)
    check("trash: job restored with its record", res.exists() and upl.exists()
          and r["record"]["job_name"] == "U2BI-1", r)
    check("trash: index survives reload", ST.Trash(sd).items() == tr.items())


def t_transfer(tmp: Path):
    import io
    import zipfile
    import server_paths as SP
    import server_trash as ST
    import server_transfer as TR
    m = fake_mnt(tmp, "mnt_tr")
    SP.set_mnt(m)
    sd = tmp / "tr_srv"
    up = TR.Uploads(sd, ST.Trash(sd))
    data = os.urandom(3 * 1000 + 17)
    st = up.start("D:\\NGS", "a.fq", len(data), "bi1")
    check("upload: started at 0", st["status"] == "started" and st["offset"] == 0, st)
    uid = st["upload_id"]
    off = 0
    for i in range(0, len(data), 1000):
        off = up.write(uid, off, data[i:i + 1000])
    e = raises(lambda: up.write(uid, 5, b"zz"), TR.OffsetMismatch)
    check("upload: wrong offset → OffsetMismatch with the right offset", e is not None and e.offset == len(data), e)
    r = up.finish(uid, "bi1")
    tgt = m / "d" / "NGS" / "a.fq"
    check("upload: bytes identical", tgt.read_bytes() == data)
    check("upload: no part file left", not list((m / "d" / "NGS").glob("*.ngamp-part")))
    check("upload: finish returns the Windows path", r["path"] == "D:\\NGS\\a.fq", r)

    # Review Focus 2: resume after a backend restart
    st = up.start("D:\\NGS", "big.fq", 2000, "bi1")
    up.write(st["upload_id"], 0, b"x" * 1200)
    up2 = TR.Uploads(sd, ST.Trash(sd))
    s2 = up2.status(st["upload_id"])
    check("upload: status after restart keeps the offset", s2["offset"] == 1200 and s2["size"] == 2000, s2)
    up2.write(st["upload_id"], 1200, b"y" * 800)
    up2.finish(st["upload_id"], "bi1")
    check("upload: resumed file complete", (m / "d" / "NGS" / "big.fq").stat().st_size == 2000)

    # conflicts
    st = up.start("D:\\NGS", "a.fq", len(data), "bi1")
    check("conflict: same size → skipped", st["status"] == "skipped", st)
    e = raises(lambda: up.start("D:\\NGS", "a.fq", 5, "bi1"), TR.Conflict)
    check("conflict: other size → Conflict(existing_size)", e is not None and e.existing_size == len(data), e)
    check("conflict: skip", up.start("D:\\NGS", "a.fq", 5, "bi1", on_conflict="skip")["status"] == "skipped")
    st = up.start("D:\\NGS", "a.fq", 5, "bi1", on_conflict="keep_both")
    up.write(st["upload_id"], 0, b"12345"); up.finish(st["upload_id"], "bi1")
    check("conflict: keep_both → 'a (1).fq'", (m / "d" / "NGS" / "a (1).fq").read_bytes() == b"12345")
    st = up.start("D:\\NGS", "a.fq", 3, "bi1", on_conflict="replace")
    up.write(st["upload_id"], 0, b"new"); up.finish(st["upload_id"], "bi1")
    tr_items = ST.Trash(sd).items()
    check("conflict: replace → new file in place, old one in trash",
          tgt.read_bytes() == b"new" and any(i["original"] == "D:\\NGS\\a.fq" and i["size"] == len(data)
                                             for i in tr_items), tr_items)

    # Review Focus 3: two uploads to one new name at once
    s1 = up.start("D:\\NGS", "same.fq", 2, "bi1")
    s2 = up.start("D:\\NGS", "same.fq", 2, "bi2")
    check("concurrent: two part files", s1["upload_id"] != s2["upload_id"]
          and len(list((m / "d" / "NGS").glob(".same.fq.*.ngamp-part"))) == 2)
    up.write(s1["upload_id"], 0, b"11"); up.write(s2["upload_id"], 0, b"22")
    up.finish(s1["upload_id"], "bi1"); up.finish(s2["upload_id"], "bi2")
    check("concurrent: first wins, second kept beside it",
          (m / "d" / "NGS" / "same.fq").read_bytes() == b"11" and (m / "d" / "NGS" / "same (1).fq").read_bytes() == b"22")

    st = up.start("D:\\NGS", "ข้อมูล/run 1/a.fq", 1, "bi1")
    check("upload: nested Thai folders created", (m / "d" / "NGS" / "ข้อมูล" / "run 1").is_dir() and st["status"] == "started")
    check("upload: bad name in rel_path refused", raises(lambda: up.start("D:\\NGS", "a:b/x", 1, "bi1"), ValueError) is not None)
    check("upload: finish with missing bytes refused",
          raises(lambda: up.finish(st["upload_id"], "bi1"), ValueError) is not None)

    # Review Focus 5: disk full in the middle of a chunk
    class FullDisk(TR.Uploads):
        @staticmethod
        def _writer(fh, data):
            fh.write(data[: len(data) // 2])
            raise OSError(28, "No space left on device")
    fu = FullDisk(sd, ST.Trash(sd))
    st = fu.start("D:\\NGS", "full.fq", 10, "bi1")
    e = raises(lambda: fu.write(st["upload_id"], 0, b"abcdefgh"), OSError)
    check("disk full: error raised", e is not None)
    check("disk full: offset stays at the last good chunk", fu.status(st["upload_id"])["offset"] == 0,
          fu.status(st["upload_id"]))

    check("range: none", TR.parse_range(None, 100) is None)
    check("range: open end", TR.parse_range("bytes=10-", 100) == (10, 99))
    check("range: closed", TR.parse_range("bytes=0-9", 100) == (0, 9))
    check("range: suffix", TR.parse_range("bytes=-30", 100) == (70, 99))
    check("range: end clamped", TR.parse_range("bytes=90-500", 100) == (90, 99))
    check("range: start beyond the end refused", raises(lambda: TR.parse_range("bytes=100-", 100), ValueError) is not None)
    check("range: garbage refused", raises(lambda: TR.parse_range("items=1-2", 100), ValueError) is not None)

    zd = m / "d" / "zipme"
    (zd / "sub").mkdir(parents=True)
    (zd / "sub" / "x.txt").write_bytes(b"x" * 5000)
    (zd / "y.bin").write_bytes(os.urandom(3000))
    (zd / "empty").mkdir()
    one = m / "d" / "single.txt"
    one.write_text("single")
    blob = b"".join(TR.iter_zip([(zd, "zipme"), (one, "single.txt")], chunk=1024))
    z = zipfile.ZipFile(io.BytesIO(blob))
    names = sorted(z.namelist())
    check("zip: folder kept with its name, empty folder too, single file at top",
          names == ["single.txt", "zipme/empty/", "zipme/sub/x.txt", "zipme/y.bin"], names)
    check("zip: contents verify (CRC)", z.testzip() is None and z.read("zipme/sub/x.txt") == b"x" * 5000)


def t_export(tmp: Path):
    import server_export as SE
    root = tmp / "exp_root"
    a = SE.export_dir_for(root, "j1", "U2BI-200")
    check("export: folder named after the job", a == root / "U2BI-200" and a.is_dir() and (a / ".ngamp_job").read_text() == "j1")
    check("export: same job → same folder", SE.export_dir_for(root, "j1", "U2BI-200") == a)
    b = SE.export_dir_for(root, "j2", "U2BI-200")
    check("export: another job with the same name → _2", b == root / "U2BI-200_2", b)
    check("export: and a third → _3", SE.export_dir_for(root, "j3", "U2BI-200") == root / "U2BI-200_3")
    (root / "Old").mkdir()
    (root / "Old" / "x.txt").write_text("someone's files")
    check("export: unmarked non-empty folder is not taken", SE.export_dir_for(root, "j4", "Old") == root / "Old_2")
    c = SE.export_dir_for(root, "j5", 'run:1/*?')
    check("export: unsafe characters made safe", c.parent == root and ":" not in c.name and "/" not in c.name
          and "*" not in c.name, c)
    check("export: empty name → job id", SE.export_dir_for(root, "j6", "") == root / "j6")
    src = tmp / "exp_src"
    src.mkdir()
    (src / "r.zip").write_text("v1")
    names = SE.copy_into([src / "r.zip"], a)
    (src / "r.zip").write_text("v2")
    SE.copy_into([src / "r.zip"], a)
    check("export: copy_into returns names and overwrites the job's own file", names == ["r.zip"]
          and (a / "r.zip").read_text() == "v2")


def fake_main(tmp: Path):
    import threading
    from types import SimpleNamespace
    res, upl = tmp / "fm_results", tmp / "fm_uploads"
    res.mkdir(parents=True, exist_ok=True)
    upl.mkdir(parents=True, exist_ok=True)
    saved = []
    return SimpleNamespace(jobs={}, jobs_lock=threading.Lock(), save_jobs=lambda: saved.append(1),
                           RESULTS_DIR=res, UPLOAD_DIR=upl, _LIVE_STATUSES=("running", "queued", "waiting_checkpoint"),
                           saved=saved)


def t_routes(tmp: Path):
    src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    check("wiring: main includes the server router", "import server_routes as _srv" in src
          and "app.include_router(_srv.bind(" in src)
    check("wiring: auth middleware registered", "auth_middleware" in src)
    reg = src[src.index("def _register_job"):src.index("@app.post(\"/upload\")")]
    check("wiring: new jobs record their owner", '"owner"' in reg, reg[:300])
    lj = src[src.index("def list_jobs"):src.index("def cancel_job")]
    check("wiring: /jobs shows the owner", '"owner"' in lj)
    dh = src[src.index("def delete_history"):src.index("def clear_history")]
    check("wiring: job delete goes to trash in server mode", "delete_job_to_trash" in dh)
    ch = src[src.index("def clear_history"):src.index("def cleanup_orphan_results")]
    check("wiring: clear history goes to trash in server mode", "delete_job_to_trash" in ch)
    check("wiring: purge thread started", "start_purge_thread" in src)

    import server_routes as R
    fm = fake_main(tmp / "r1")
    fm.jobs = {"a": {"status": "running", "output_dir": str(fm.RESULTS_DIR / "a"), "source_path": "/mnt/d/runs/x"},
               "b": {"status": "completed", "output_dir": str(fm.RESULTS_DIR / "b")},
               "c": {"status": "queued"}}
    b = R.busy_paths(fm.jobs, fm.UPLOAD_DIR, fm.RESULTS_DIR)
    check("busy: running + queued jobs only", b == {fm.UPLOAD_DIR / "a", fm.RESULTS_DIR / "a", Path("/mnt/d/runs/x"),
                                                   fm.UPLOAD_DIR / "c", fm.RESULTS_DIR / "c"}, b)
    try:
        import fastapi  # noqa: F401
    except ImportError:
        check("routes: skipped (fastapi not installed)", True)
        return
    want = {("GET", "/server/status"), ("POST", "/server/login"), ("POST", "/server/logout"),
            ("GET", "/server/drives"), ("GET", "/server/files"), ("POST", "/server/files/mkdir"),
            ("POST", "/server/files/rename"), ("POST", "/server/files/delete"),
            ("POST", "/server/upload/start"), ("GET", "/server/upload/{upload_id}"),
            ("PUT", "/server/upload/{upload_id}"), ("POST", "/server/upload/{upload_id}/finish"),
            ("GET", "/server/download"), ("POST", "/server/download/zip"), ("GET", "/server/download/zip/{ticket}"),
            ("GET", "/server/trash"), ("POST", "/server/trash/{item_id}/cancel"),
            ("POST", "/server/trash/{item_id}/delete-now"),
            ("GET", "/server/admin/users"), ("POST", "/server/admin/users"),
            ("POST", "/server/admin/users/{name}/password"), ("DELETE", "/server/admin/users/{name}"),
            ("GET", "/server/admin/log"), ("GET", "/server/admin/log.xlsx"),
            ("GET", "/server/admin/settings"), ("POST", "/server/admin/settings"),
            ("POST", "/server/export/{job_id}")}
    have = {(m, r.path) for r in R.router.routes for m in r.methods}
    check("routes: every endpoint of the plan", want <= have, sorted(want - have))


def t_http(tmp: Path):
    """End to end through FastAPI (needs httpx for TestClient; skipped where it is missing)."""
    try:
        import httpx  # noqa: F401
        from fastapi import FastAPI
        from fastapi.testclient import TestClient
    except ImportError:
        check("http: skipped (fastapi / httpx not installed)", True)
        return
    import server_auth as SA
    import server_config as SC
    import server_paths as SP
    import server_routes as R
    m = fake_mnt(tmp, "mnt_http")
    SP.set_mnt(m)
    sd = tmp / "http_srv"
    SC.save({"enabled": True, "nickname": "NGS9", "results_root": "D:\\Results", "port": 8000}, sd)
    SA.UserStore(sd / "users.json").add("boss", "pw", role="admin")
    SA.UserStore(sd / "users.json").add("bi1", "pw1")
    fm = fake_main(tmp / "http_main")
    R.configure(sd)
    app = FastAPI()
    app.middleware("http")(R.auth_middleware)
    app.include_router(R.bind(fm))

    @app.get("/jobs")
    def _jobs():
        return {"owner_seen": SA.current_user_name()}

    c = TestClient(app)
    check("http: status public", c.get("/server/status").json()["user"] is None)
    check("http: jobs need login", c.get("/jobs").status_code == 401)
    check("http: wrong password", c.post("/server/login", json={"username": "bi1", "password": "x"}).status_code == 401)
    r = c.post("/server/login", json={"username": "bi1", "password": "pw1"})
    check("http: login sets an HttpOnly cookie", r.status_code == 200 and "httponly" in r.headers.get("set-cookie", "").lower(),
          r.headers.get("set-cookie"))
    check("http: without 'remember' the cookie ends with the window (no Max-Age)",
          "max-age" not in r.headers.get("set-cookie", "").lower(), r.headers.get("set-cookie"))
    rr = TestClient(app).post("/server/login", json={"username": "bi1", "password": "pw1", "remember": True})
    ck = rr.headers.get("set-cookie", "").lower()
    check("http: 'remember' keeps the cookie 30 days, still HttpOnly", rr.status_code == 200 and "max-age=2592000" in ck
          and "httponly" in ck, ck)
    check("http: endpoints see who is asking", c.get("/jobs").json()["owner_seen"] == "bi1")
    check("http: user cannot open admin pages", c.get("/server/admin/users").status_code == 403)
    check("http: drives", [d["letter"] for d in c.get("/server/drives").json()["drives"]] == ["C", "D"])
    check("http: mkdir", c.post("/server/files/mkdir", json={"path": "D:\\NGS"}).status_code == 200 and (m / "d" / "NGS").is_dir())
    data = os.urandom(5000)
    st = c.post("/server/upload/start", json={"dir": "D:\\NGS", "rel_path": "r1/a.fq", "size": len(data)}).json()
    uid = st["upload_id"]
    c.put(f"/server/upload/{uid}?offset=0", content=data[:3000])
    r = c.put(f"/server/upload/{uid}?offset=0", content=data[3000:])
    check("http: wrong offset → 409 with the server's offset", r.status_code == 409 and r.json()["offset"] == 3000, r.text)
    check("http: status offset", c.get(f"/server/upload/{uid}").json()["offset"] == 3000)
    c.put(f"/server/upload/{uid}?offset=3000", content=data[3000:])
    r = c.post(f"/server/upload/{uid}/finish")
    check("http: upload finished", r.status_code == 200 and (m / "d" / "NGS" / "r1" / "a.fq").read_bytes() == data, r.text)
    r = c.post("/server/upload/start", json={"dir": "D:\\NGS", "rel_path": "r1/a.fq", "size": 3})
    check("http: conflict → 409", r.status_code == 409 and r.json()["conflict"]["existing_size"] == 5000, r.text)
    r = c.get("/server/download", params={"path": "D:\\NGS\\r1\\a.fq"}, headers={"Range": "bytes=100-199"})
    check("http: ranged download", r.status_code == 206 and r.content == data[100:200]
          and r.headers["content-range"] == "bytes 100-199/5000", (r.status_code, r.headers))
    r = c.get("/server/download", params={"path": "D:\\NGS\\r1\\a.fq"})
    check("http: full download", r.status_code == 200 and r.content == data)
    t = c.post("/server/download/zip", json={"paths": ["D:\\NGS\\r1"], "name": "run1"}).json()
    r = c.get(t["url"])
    import io, zipfile
    check("http: zip ticket download", r.status_code == 200 and
          zipfile.ZipFile(io.BytesIO(r.content)).read("r1/a.fq") == data, r.status_code)
    check("http: zip ticket of another session refused", TestClient(app).get(t["url"]).status_code == 401)
    r = c.post("/server/files/delete", json={"paths": ["D:\\NGS\\r1\\a.fq"], "confirm": 1})
    check("http: delete needs confirm 2", r.status_code == 400)
    r = c.post("/server/files/delete", json={"paths": ["D:\\NGS\\r1\\a.fq"], "confirm": 2})
    check("http: user delete → trash", r.status_code == 200 and r.json()["mode"] == "trash"
          and not (m / "d" / "NGS" / "r1" / "a.fq").exists(), r.text)
    tr = c.get("/server/trash").json()
    check("http: user sees own pending delete", len(tr["items"]) == 1, tr)
    iid = tr["items"][0]["id"]
    check("http: user cannot delete-now", c.post(f"/server/trash/{iid}/delete-now").status_code == 403)
    check("http: user cancels own delete", c.post(f"/server/trash/{iid}/cancel").status_code == 200
          and (m / "d" / "NGS" / "r1" / "a.fq").exists())
    fm.jobs["j1"] = {"status": "running", "job_name": "U2BI-9", "output_dir": str(m / "d" / "NGS" / "r1")}
    r = c.post("/server/files/rename", json={"path": "D:\\NGS\\r1", "new_name": "r2"})
    check("http: rename of a running job's folder refused", r.status_code == 409 and "กำลังรัน" in r.json()["error"], r.text)
    fm.jobs["j1"]["status"] = "completed"
    check("http: rename", c.post("/server/files/rename", json={"path": "D:\\NGS\\r1", "new_name": "r2"}).status_code == 200
          and (m / "d" / "NGS" / "r2").is_dir())
    (fm.RESULTS_DIR / "j1").mkdir()
    (fm.RESULTS_DIR / "j1" / "pkg.zip").write_text("zip")
    it = R.delete_job_to_trash("j1", "bi1")
    check("http: job delete → trash, job gone from the list", "j1" not in fm.jobs and not (fm.RESULTS_DIR / "j1").exists())
    r = c.post(f"/server/trash/{it['id']}/cancel")
    check("http: job restored into the job list", r.status_code == 200 and fm.jobs.get("j1", {}).get("job_name") == "U2BI-9"
          and (fm.RESULTS_DIR / "j1" / "pkg.zip").exists(), r.text)
    c.post("/server/logout")
    check("http: logged out", c.get("/jobs").status_code == 401)
    a = TestClient(app)
    a.post("/server/login", json={"username": "boss", "password": "pw"})
    check("http: admin lists users", sorted(u["name"] for u in a.get("/server/admin/users").json()["users"]) == ["bi1", "boss"])
    acts = [e["action"] for e in a.get("/server/admin/log").json()["entries"]]
    check("http: log has login, upload, download, delete, rename",
          {"login", "login_failed", "upload", "download", "delete_request", "delete_cancel", "rename", "job_delete",
           "logout"} <= set(acts), acts)
    r = a.get("/server/admin/log.xlsx")
    check("http: log Excel", r.status_code == 200 and r.content[:2] == b"PK")
    r = a.post("/server/admin/settings", json={"nickname": "NGS9", "results_root": "Q:\\X", "port": 8000})
    check("http: settings refuse a missing drive", r.status_code == 400)
    r = a.post("/server/admin/settings", json={"nickname": "NGS9", "results_root": "D:\\Results", "port": 8001})
    check("http: port change asks for a restart", r.json().get("restart_needed") is True, r.text)
    fm.jobs["j2"] = {"status": "completed", "job_name": "U2BI-7", "output_dir": str(fm.RESULTS_DIR / "j2")}
    pk = fm.RESULTS_DIR / "j2" / "packages" / "build_1"
    pk.mkdir(parents=True)
    (pk / "U2BI-7.zip").write_text("z")
    (pk / "manifest.json").write_text(json.dumps({"files": [{"name": "U2BI-7.zip"}]}))
    fm._custom_out = lambda jid: Path(fm.jobs[jid]["output_dir"])
    fm._pkg_latest = lambda out: (pk, json.loads((pk / "manifest.json").read_text()))
    r = a.post("/server/export/j2", json={"kind": "result"})
    check("http: export result into <results root>\\<job>", r.status_code == 200
          and r.json()["folder"] == "D:\\Results\\U2BI-7" and (m / "d" / "Results" / "U2BI-7" / "U2BI-7.zip").exists(), r.text)
    fm.jobs["j3"] = {"status": "completed", "job_name": "SG-1", "marker": "Sanger", "output_dir": str(fm.RESULTS_DIR / "j3")}
    (fm.RESULTS_DIR / "j3").mkdir()
    sgz = fm.RESULTS_DIR / "j3" / "SG-1_delivery.zip"
    sgz.write_text("sg")
    fm._pkg_latest = lambda out: (None, None)
    fm._sg_pkg_paths = lambda jid, out: ("SG-1_delivery", sgz)
    r = a.post("/server/export/j3", json={"kind": "result"})
    check("http: Sanger result = its delivery zip", r.status_code == 200
          and (m / "d" / "Results" / "SG-1" / "SG-1_delivery.zip").exists(), r.text)
    SA.UserStore(sd / "users.json").add("bi7", "pw7")
    u7 = TestClient(app)
    u7.post("/server/login", json={"username": "bi7", "password": "pw7"})
    SA.UserStore(sd / "users.json").remove("bi7")                  # removed with the CLI
    check("http fix2: removed user loses access at once", u7.get("/jobs").status_code == 401)
    r = a.get("/server/files", params={"path": "D:\\.ngamp_trash"})
    check("http fix4: trash folder cannot be listed", r.status_code == 400, r.status_code)
    SC.save({"enabled": False, "nickname": "", "results_root": "", "port": 8000}, sd)
    off = TestClient(app)
    check("http fix1: mode off → admin endpoints 404", off.post("/server/admin/users",
          json={"username": "evil", "password": "x", "role": "admin"}).status_code == 404)
    check("http fix1: mode off → download 404", off.get("/server/download", params={"path": "D:\\Results"}).status_code == 404)
    check("http: server mode off → no login needed", TestClient(app).get("/jobs").status_code == 200)


def _page():
    return (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")


def _srv_block(page: str) -> str:
    a = page.find("/* ═══ LAN server mode (v2.57)")
    b = page.find("/* ═══ end LAN server mode")
    return page[a:b] if a >= 0 and b > a else ""


def t_console(tmp: Path):
    page = _page()
    blk = _srv_block(page)
    check("console: server-mode block exists", bool(blk))
    for k in ("/server/status", "onUnauthorized", "เข้าสู่ระบบ", "ออกจากระบบ", "ชื่อผู้ใช้หรือรหัสผ่านไม่ถูกต้อง"):
        check(f"console: login offers {k}", k in blk)
    check("console: one fetch wrapper sends every 401 to the login screen",
          "window.fetch = function" in blk and "status === 401" in blk)
    check("console: boot waits for the server status", "serverInit(bootConsole)" in page)
    check("console: login screen only when server mode is on", "if(!SERVER.enabled)" in blk)
    check("console: history rows show who started the job", "'โดย ' + esc(j.owner)" in page)

    # Task 10: Server files page
    for k in ("ไฟล์บน server", "/server/upload/start", "webkitdirectory", "/server/download/zip", "ยืนยันอีกครั้ง",
              "ยกเลิกการลบ", "8 * 1024 * 1024", "ไฟล์ชื่อนี้มีอยู่แล้ว", "เก็บทั้งคู่", "แทนที่", "ใช้เป็น input",
              "แยกไฟล์", "รวมเป็น zip", "webkitGetAsEntry"):
        check(f"files page offers {k}", k in blk)
    check("files page: go() opens it", 'if(view.name === "files")' in page)
    check("files page: amplicon forms take a server folder in server mode", 'id="svPath"' in page
          and "SERVER.enabled ?" in page)
    check("files page: job delete says trash in server mode", "ย้ายไปถังขยะ" in page)

    # Task 11: Admin page
    for k in ("/server/admin/users", "/server/admin/log.xlsx", "/server/admin/settings", "รออนุมัติ", "ลบทันที",
              "กู้คืน", "Export Excel", "รีเซ็ตรหัสผ่าน"):
        check(f"admin page offers {k}", k in blk)
    check("admin page: button only for admins", 'SERVER.user.role === "admin"' in blk and "function renderAdmin" in blk)

    # Task 12: job finished → export prompt
    for k in ("/server/export/", "รันเสร็จ", "ออก Result", "ออก Report", "เปิดโฟลเดอร์", "/sanger_package"):
        check(f"finish prompt offers {k}", k in blk)
    check("finish prompt: only jobs of the logged-in user that finish after login",
          "SERVER.user.name" in blk and "SEEN" in blk)
    check("finish prompt: export buttons on finished job pages", "srvJobExportBar" in page)


def t_setup(tmp: Path):
    su = (ROOT / "desktop" / "server_setup.ps1").read_text(encoding="utf-8")
    bo = (ROOT / "desktop" / "server_boot.ps1").read_text(encoding="utf-8")
    # Windows PowerShell 5.1 reads a .ps1 without BOM as the ANSI code page: the UTF-8 bytes of "—" turn into
    # a curly quote there, which PowerShell accepts as a quote and the string breaks ("missing the terminator")
    for nm, txt in (("server_setup.ps1", su), ("server_boot.ps1", bo)):
        bad = [(i + 1, ln) for i, ln in enumerate(txt.splitlines()) if any(ord(c) > 127 for c in ln)]
        check(f"{nm}: plain ASCII only (Windows PowerShell 5.1)", not bad, bad[:3])
    for k in ("Register-ScheduledTask", "AtStartup", "New-NetFirewallRule", "Domain,Private", "Get-Credential",
              "ExecutionTimeLimit", "RunLevel Highest", "IsInRole"):
        check(f"setup script: {k}", k in su)
    check("setup script: leaves the WSL config of other distros alone", ".wslconfig" not in su and ".wslconfig" not in bo)
    # PowerShell 5.1's Start-Process joins -ArgumentList items with spaces WITHOUT quoting them, so the bash
    # command must arrive as one quoted argument
    check("boot script: bash command passed as one quoted argument", '-lc `"cd ~/r16s-app && PORT=$Port bash start.sh`"' in bo)
    for k in ("portproxy add v4tov4", "hostname -I", "PORT=$Port", "Wait-Process", "server_boot.log"):
        check(f"boot script: {k}", k in bo)
    check("boot script: listens on the LAN addresses, not 127.0.0.1 (WSL's own localhost relay owns that)",
          "listenaddress=$lan" in bo and "127." in bo)
    # deploy_dev.sh syncs desktop/ but not the root INSTALL.md, so the how-to lives beside the scripts
    md = (ROOT / "desktop" / "SERVER-TH.md").read_text(encoding="utf-8")
    check("desktop/SERVER-TH.md: server how-to", "ใช้เป็น server ในวงแลน" in md and "server_admin.py enable" in md
          and "server_setup.ps1" in md)
    ix = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    check("console: server folder picker for the new-job forms (svPath button opens it, others get a button)",
          "function srvPickFolder(" in ix and "srvPickFolder(box.value)" in ix and "📁 เลือกบน server" in ix
          and '"svPath", "wgPath", "sgPath", "pgPath"' in ix)
    mw = (ROOT / "desktop" / "launcher" / "MainWindow.cs").read_text(encoding="utf-8")
    check("launcher: program window per-monitor DPI (not stretched / blurry on a scaled screen)",
          "SetThreadDpiAwarenessContext" in (ROOT / "desktop" / "launcher" / "Ui.cs").read_text(encoding="utf-8")
          and mw.count("Dpi.Sharp(") >= 2)
    check("desktop/SERVER-TH.md: notebook .exe how-to", "เลือก server" in md and "servers.json" in md)
    m140 = (ROOT / "desktop" / "SERVER-140-TH.md").read_text(encoding="utf-8")
    check("desktop/SERVER-140-TH.md: .140 values (Ubuntu-D, adminedge, NGS2, port check)",
          "-Distro Ubuntu-D -LinuxUser adminedge" in m140 and "--nickname NGS2" in m140
          and 'findstr ":8000"' in m140 and "mirrored" in m140)
    # users, sessions and the trash index must never reach git, whatever the repo's .gitignore says
    import server_config as SC
    import server_routes as R
    d = tmp / "gi_srv"
    R.configure(d)
    check("server folder keeps itself out of git", (d / ".gitignore").read_text().strip() == "*")
    d2 = tmp / "gi_cli"
    admin_cli(d2, "status")
    check("admin CLI keeps the server folder out of git", (d2 / ".gitignore").exists())


def t_review_fixes(tmp: Path):
    """Final review: findings 1–9, each reproduced first."""
    import server_auth as SA
    import server_log as SL
    import server_paths as SP
    import server_trash as ST
    import server_transfer as TR
    # 1. server mode off: the /server/* endpoints do not exist (only /server/status)
    check("fix1: mode off → /server/* not found", SA.gate("/server/download", "GET", False, None) == "notfound"
          and SA.gate("/server/admin/users", "POST", False, None) == "notfound")
    check("fix1: mode off → /server/status still answers", SA.gate("/server/status", "GET", False, None) == "allow")
    check("fix1: mode off → other endpoints unchanged", SA.gate("/jobs", "GET", False, None) == "allow")
    # 2. the CLI (another process) ends sessions in the running backend
    d = tmp / "fix2"
    backend = SA.SessionStore(d / "sessions.json")
    tok = backend.create({"name": "bi9", "role": "user"})
    time.sleep(0.02)
    SA.SessionStore(d / "sessions.json").drop_user("bi9")          # what server_admin.py passwd / deluser does
    check("fix2: session dropped by another process ends here too", backend.get(tok) is None)
    # 3. unmounted drive: purge fails, the item stays
    m = fake_mnt(tmp, "mnt_fix3")
    SP.set_mnt(m)
    tr = ST.Trash(tmp / "fix3_srv")
    f = m / "d" / "x.txt"
    f.write_text("x")
    it = tr.request(f, "bi1", now=1000.0)
    SP._REQUIRE_MOUNT = True                                         # /mnt/d is a plain folder, not a mount
    try:
        purged, failed = tr.purge_due(now=1000.0 + 16 * 86400)
    finally:
        SP._REQUIRE_MOUNT = False
    check("fix3: drive not mounted → purge failed, item kept", not purged and len(failed) == 1 and len(tr.items()) == 1,
          (purged, failed))
    # 4. trash folder and part files are not reachable by path
    check("fix4: trash folder refused", raises(lambda: SP.resolve("D:\\.ngamp_trash\\abc"), ValueError) is not None)
    check("fix4: part file refused", raises(lambda: SP.resolve("D:\\.a.fq.1.ngamp-part"), ValueError) is not None)
    # 5. upload "replace" of a file a running job reads is refused
    up = TR.Uploads(tmp / "fix5_srv", ST.Trash(tmp / "fix5_srv"))
    g = m / "d" / "runs" / "r.fq"
    g.parent.mkdir(parents=True)
    g.write_text("abc")
    e = raises(lambda: up.start("D:\\runs", "r.fq", 5, "bi1", on_conflict="replace", busy={g.parent}), ValueError)
    check("fix5: replace of a busy file refused", e is not None and "กำลังรัน" in str(e), e)
    # 6. abandoned uploads are cleaned up after 7 days
    st = up.start("D:\\runs", "old.fq", 10, "bi1")
    gone = up.expire(now=time.time() + 8 * 86400)
    check("fix6: abandoned upload removed", gone == 1 and raises(lambda: up.status(st["upload_id"]), KeyError) is not None
          and not list((m / "d" / "runs").glob("*.ngamp-part")))
    # 8. busy check ignores letter case (Windows drives)
    e = raises(lambda: ST.Trash._check_busy(m / "d" / "NGS" / "Run1", {m / "d" / "ngs" / "run1"}), ValueError)
    check("fix8: busy check is case-insensitive", e is not None)
    # 9. Excel export: text that looks like a formula stays text
    lp = tmp / "fix9.jsonl"
    SL.append(lp, '=HYPERLINK("http://x","y")', "1.2.3.4", "login_failed", [])
    import openpyxl
    ws = openpyxl.load_workbook(SL.to_xlsx(SL.read(lp), tmp / "fix9.xlsx")).active
    check("fix9: formula-looking text is stored as text", ws["B2"].data_type == "s", ws["B2"].data_type)
    page = _page()
    check("fix7: 'same answer for every conflict' resets after each batch", "UPQ.conflictAll = null" in _srv_block(page))


SECTIONS = [("config", t_config), ("cli", t_cli), ("auth", t_auth), ("cli users", t_cli_users),
            ("paths", t_paths), ("log", t_log), ("trash", t_trash), ("transfer", t_transfer), ("export", t_export), ("routes", t_routes),
            ("http", t_http), ("console", t_console), ("setup", t_setup), ("review fixes", t_review_fixes)]


def main():
    print("LAN server mode: settings, auth, paths, log, trash, transfer, export, routes, console, setup")
    tmp = Path(tempfile.mkdtemp(prefix="srv_"))
    for name, fn in SECTIONS:
        try:
            fn(tmp)
        except Exception:
            check(f"{name}: section ran", False, traceback.format_exc())


if __name__ == "__main__":
    main()
    print("\n" + ("all server checks passed" if not FAILS else f"{len(FAILS)} FAILED"))
    sys.exit(1 if FAILS else 0)
