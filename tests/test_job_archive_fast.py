#!/usr/bin/env python3
"""Moving a finished job's files to a backup drive, and back.

The files this touches are the only copy of a customer's raw reads, so what is
tested here is mostly what must NOT happen: a half-finished copy must never
delete the source, a symlinked import must never be followed, and deleting an
archived job must take the backup copy with it rather than orphaning hundreds of
GB under an id nobody can map back. Simulated runs only — no customer data."""
from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def mk_job(up: Path, res: Path, jid="job1"):
    """The smallest thing that looks like a finished run."""
    (up / jid).mkdir(parents=True)
    (up / jid / "S1_R1.fastq.gz").write_bytes(b"x" * 5000)
    (up / jid / "S1_R2.fastq.gz").write_bytes(b"y" * 4000)
    (up / jid / "sub").mkdir()
    (up / jid / "sub" / "manifest.json").write_text('{"S1": "S1"}')
    (res / jid).mkdir(parents=True)
    (res / jid / "asv_table.csv").write_text("sequence,S1\nACGT,10\n")
    (res / jid / "r_tables").mkdir()
    (res / jid / "r_tables" / "taxonomy_genus.csv").write_text("Genus,S1\nBacillus,10\n")
    (res / jid / "pipeline.log").write_text("Step 1/8\nall done\n")
    (res / jid / "summary.json").write_text('{"marker": "16S"}')
    (res / jid / "report.html").write_text("<html>result</html>")
    (res / jid / "packages").mkdir()
    (res / jid / "packages" / "whole_job.zip").write_bytes(b"z" * 2000)
    return up / jid, res / jid


def tree(d: Path):
    return {str(p.relative_to(d)): p.stat().st_size
            for p in d.rglob("*") if p.is_file() and not p.is_symlink()}


def t_move_and_restore():
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk = tmp / "uploads", tmp / "results", tmp / "backup"
        in_dir, out_dir = mk_job(up, res)
        before_in, before_out = tree(in_dir), tree(out_dir)
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        check("the root is read back from db_paths.json", ja.root() == bk)
        check("a writable root with its marker is reachable", ja.reachable())

        job = {"job_name": "16S run", "status": "completed", "marker": "16S"}
        seen = []
        r = ja.move_job("job1", job, in_dir, out_dir,
                        progress=lambda d, t, f: seen.append(d))
        check("every file is on the backup drive, byte for byte",
              tree(bk / "job1" / "uploads") == before_in
              and tree(bk / "job1" / "results") == before_out)
        check("the server folders are gone", not in_dir.exists() and not out_dir.exists())
        check("the job's own row travels with it",
              json.loads((bk / "job1" / "job.json").read_text())["job_name"] == "16S run")
        check("progress is reported while it copies", len(seen) > 0 and seen[-1] == r["bytes"])
        check("it reports what it moved", r["files"] == 9 and r["bytes"] == sum(before_in.values()) + sum(before_out.values()),
              (r["files"], r["bytes"]))
        check("no half-finished folder is left behind",
              not any(p.name.endswith(".partial") for p in bk.iterdir()))

        # ── and back ──
        job["archive"] = {"state": "done", "root": str(bk)}
        ja.restore_job("job1", job, in_dir, out_dir)
        check("restoring puts every file back", tree(in_dir) == before_in and tree(out_dir) == before_out)
        check("the backup copy is gone once it is back", not (bk / "job1").exists())


def t_nothing_is_deleted_when_the_copy_is_short():
    """The whole safety story: a copy that does not complete must leave the
    server copy alone. Simulated by a _copy_tree that skips a file."""
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk = tmp / "uploads", tmp / "results", tmp / "backup"
        in_dir, out_dir = mk_job(up, res)
        before = tree(in_dir), tree(out_dir)
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        real = ja._copy_tree

        def lossy(src, dst, on_bytes=None, moves=None):
            real(src, dst, on_bytes, moves)
            for f in sorted(dst.rglob("*")):
                if f.is_file():
                    f.unlink()               # one file lost after the copy
                    break
        ja._copy_tree = lossy
        try:
            err = None
            try:
                ja.move_job("job1", {}, in_dir, out_dir)
            except Exception as e:
                err = str(e)
            check("a short copy is refused", err is not None and "did not copy" in err, err)
            check("the job is still on the server", (tree(in_dir), tree(out_dir)) == before)
            check("the failed copy is cleaned up, not left to be mistaken for an archive",
                  not (bk / "job1").exists()
                  and not any(p.name.endswith(".partial") for p in bk.iterdir()))
        finally:
            ja._copy_tree = real


def t_symlinked_import_is_not_followed():
    """A job can import a folder by symlink — following it would copy someone's
    whole drive into the backup."""
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk, far = tmp / "uploads", tmp / "results", tmp / "backup", tmp / "elsewhere"
        in_dir, out_dir = mk_job(up, res)
        far.mkdir()
        (far / "huge.fastq.gz").write_bytes(b"q" * 100000)
        os.symlink(far / "huge.fastq.gz", in_dir / "linked.fastq.gz")
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        n, b = ja.measure(in_dir, out_dir)
        want = sum(tree(in_dir).values()) + sum(tree(out_dir).values())   # tree() skips symlinks
        check("a symlink counts as nothing to move — the 100 kB it points at is not in the total",
              b == want and b < 20000, (b, want))
        ja.move_job("job1", {}, in_dir, out_dir)
        link = bk / "job1" / "uploads" / "linked.fastq.gz"
        check("the symlink is kept as a symlink", link.is_symlink())
        check("the file it points at is left where it is", (far / "huge.fastq.gz").exists())


def t_guards():
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk = tmp / "uploads", tmp / "results", tmp / "backup"
        in_dir, out_dir = mk_job(up, res)
        ja.DB_PATHS = tmp / "db_paths.json"

        ja.set_root("")
        err = None
        try:
            ja.move_job("job1", {}, in_dir, out_dir)
        except Exception as e:
            err = str(e)
        check("without a backup folder nothing moves", err and "archive_root" in err, err)

        ja.set_root(str(bk))
        (bk / "job1").mkdir(parents=True)
        err = None
        try:
            ja.move_job("job1", {}, in_dir, out_dir)
        except Exception as e:
            err = str(e)
        check("an existing backup folder is never written over", err and "already exists" in err, err)
        shutil.rmtree(bk / "job1")

        real_du = shutil.disk_usage
        shutil.disk_usage = lambda p: type("U", (), {"free": 1000, "total": 1, "used": 1})()
        try:
            err = None
            try:
                ja.move_job("job1", {}, in_dir, out_dir)
            except Exception as e:
                err = str(e)
            check("a full backup drive is refused before anything is copied",
                  err and "free" in err and not (bk / "job1").exists(), err)
        finally:
            shutil.disk_usage = real_du
        check("the job is untouched by every refusal", in_dir.is_dir() and out_dir.is_dir())


def t_endpoints():
    """The console's side: what it can start, what it is told, and that deleting
    an archived job takes the backup copy with it."""
    try:
        from fastapi.testclient import TestClient
    except Exception as e:
        print(f"  --    fastapi not installed here ({type(e).__name__}) — endpoint checks skipped")
        return
    import main, job_archive as ja
    import server_auth as SA
    keep = (main.UPLOAD_DIR, main.RESULTS_DIR, main.save_jobs, dict(main.jobs),
            ja.DB_PATHS, SA.gate, main._same_disk)
    SA.gate = lambda *a, **k: "allow"          # an earlier suite may have left server mode on
    main._same_disk = lambda p: False          # one filesystem here; the check itself is tested below
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        bk = tmp / "backup"
        main.UPLOAD_DIR, main.RESULTS_DIR = tmp / "uploads", tmp / "results"
        in_dir, out_dir = mk_job(main.UPLOAD_DIR, main.RESULTS_DIR)
        ja.DB_PATHS = tmp / "db_paths.json"
        c = TestClient(main.app)

        main.jobs.clear()
        main.jobs["job1"] = {"job_name": "16S run", "status": "completed", "marker": "16S"}
        main.jobs["busy"] = {"job_name": "running one", "status": "running"}
        main.save_jobs = lambda: None

        r = c.post("/jobs/archive", json={"job_ids": ["job1"]})
        check("with no backup folder set up the console is told, not just refused",
              r.status_code == 400 and "Settings" in r.json()["error"], r.text[:200])

        c.post("/archive/root", json={"path": str(bk)})
        check("the backup folder can be set from the console",
              c.get("/archive/status").json()["reachable"] is True)

        p = c.get("/archive/plan", params={"job_ids": "job1"}).json()
        check("the console can say how much a tick would free",
              p["files"] == 9 and p["gb"] >= 0 and p["jobs"][0]["job_name"] == "16S run", p)

        r = c.post("/jobs/archive", json={"job_ids": ["busy", "nosuch"]}).json()
        why = {s["job_id"]: s["why"] for s in r["skipped"]}
        check("a running job is never moved out from under itself",
              r["queued"] == [] and "running" in why.get("busy", ""), r)
        check("an id that is not a job is reported, not ignored", "not found" in why.get("nosuch", ""))

        # the move itself, run here rather than in the worker thread
        res = ja.move_job("job1", main.jobs["job1"], in_dir, out_dir)
        main.jobs["job1"].update({"input_dir": res["uploads"], "output_dir": res["results"],
                                  "archive": {"state": "done", "root": str(bk),
                                              "bytes": res["bytes"], "files": res["files"]}})
        st = c.get("/jobs/job1/archive").json()
        check("the job says its files are on the backup drive, and where",
              st["where"] == "backup" and st["path"].endswith("job1") and st["reachable"], st)
        check("the job list carries that to the history page",
              (c.get("/jobs").json()["jobs"][0].get("archive") or {}).get("state") == "done")
        check("an archived job's folders resolve to the backup drive",
              main.job_in("job1") == Path(res["uploads"]) and main.job_out("job1") == Path(res["results"]))
        check("a report could still be built: the files are really there",
              (Path(res["results"]) / "asv_table.csv").is_file()
              and (Path(res["uploads"]) / "S1_R1.fastq.gz").is_file())

        r = c.post("/jobs/archive", json={"job_ids": ["job1"]}).json()
        check("a job already on the backup drive is not moved twice",
              "already" in {s["job_id"]: s["why"] for s in r["skipped"]}.get("job1", ""), r)

        # "Run again" on an archived job used to rmtree(output_dir) — the backup
        # copy — on a button that promises only to replace the current results.
        r = c.post("/jobs/job1/reset")
        check("Run again on an archived job is refused, not quietly destructive",
              r.status_code == 400 and "backup drive" in r.json()["error"], r.text[:200])
        check("and the results it would have deleted are still there",
              (Path(res["results"]) / "asv_table.csv").is_file())

        # the endpoints a user actually clicks, against the archived job
        for path, what in (("/results/job1/tables", "the results page"),
                           ("/results/job1/log", "the log"),
                           ("/results/job1/download", "Download everything")):
            rr = c.get(path)
            ok = rr.status_code == 200
            if path.endswith("tables") and ok:
                ok = bool((rr.json().get("tables") or []))
            check(f"{what} reads the archived job's files, not an empty server folder",
                  ok, f"{rr.status_code} {rr.text[:120]}")

        main.jobs["up"] = {"job_name": "never run", "status": "uploaded"}
        r = c.post("/jobs/archive", json={"job_ids": ["up"]}).json()
        check("a job that has never run cannot be archived — its files are what a run reads",
              r["queued"] == [] and "not been run" in r["skipped"][0]["why"], r)

        pl = c.get("/archive/plan", params={"job_ids": "job1,up"}).json()
        check("the plan never promises space from jobs that are already moved",
              pl["gb"] == 0 and pl["jobs"] == [] and len(pl["skipped"]) == 2, pl)

        main._delete_job_files("job1")
        check("deleting the job deletes the backup copy too, not just the empty folders",
              not (bk / "job1").exists())

        # the configuration guards, with the real _same_disk
        main._same_disk = keep[6]
        r = c.post("/archive/root", json={"path": str(tmp / "same_disk_root")})
        check("a backup folder on the same disk as the results is refused",
              r.status_code == 400 and "free nothing" in r.json()["error"], r.text[:200])
        main._same_disk = lambda p: False
        r = c.post("/archive/root", json={"path": str(Path(main.BASE_DIR) / "results" / "x")})
        check("a backup folder inside the program's own folder is refused",
              r.status_code == 400 and "own folder" in r.json()["error"], r.text[:200])
    _restore_main(keep)       # other suites in test_fast.py import main too


def _restore_main(keep):
    import main, job_archive as ja
    import server_auth as SA
    (main.UPLOAD_DIR, main.RESULTS_DIR, main.save_jobs, saved_jobs,
     ja.DB_PATHS, SA.gate, main._same_disk) = keep
    main.jobs.clear()
    main.jobs.update(saved_jobs)


def t_console():
    """The real console page against a stub backend: the tick boxes, the bar, the
    confirmation, the badge, and — the one that matters — that an archived job
    whose drive is missing says so rather than looking broken."""
    name = "the console's archive controls"
    try:
        from playwright.sync_api import sync_playwright
    except Exception:
        print("  --    Playwright is not installed here — console checks skipped")
        return
    import http.server, json, threading
    root = str(ROOT / "frontend-beta")
    state = {"reachable": True, "archived": set(), "posted": []}

    class H(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **k):
            super().__init__(*a, directory=root, **k)

        def log_message(self, *a):
            pass

        def _send(self, ans, code=200):
            b = json.dumps(ans).encode()
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(b)))
            self.end_headers()
            self.wfile.write(b)

        def do_GET(self):
            path = self.path.split("?")[0]
            if path.endswith((".html", ".js", ".css")):
                return super().do_GET()
            if path == "/archive/status":
                return self._send({"configured": True, "root": "/mnt/i/Backup_result",
                                   "reachable": state["reachable"], "free_gb": 6600.0, "busy": []})
            if path == "/archive/plan":
                return self._send({"jobs": [{"job_id": "j1", "job_name": "16S run", "files": 40,
                                             "gb": 12.5, "archived": False, "status": "completed"}],
                                   "files": 40, "gb": 12.5, "root": "/mnt/i/Backup_result",
                                   "reachable": state["reachable"]})
            if path.startswith("/jobs/") and path.endswith("/archive"):
                jid = path.split("/")[2]
                if jid in state["archived"]:
                    return self._send({"state": "done", "where": "backup", "bytes": 12.5e9,
                                       "reachable": state["reachable"],
                                       "path": "/mnt/i/Backup_result/" + jid})
                return self._send({"where": "server"})
            if path == "/jobs":
                js = []
                for jid, nm, stt in (("j1", "16S run", "completed"),
                                     ("j2", "old shotgun", "completed"),
                                     ("j3", "running one", "running")):
                    j = {"job_id": jid, "job_name": nm, "status": stt, "marker": "16S",
                         "progress": 50 if stt == "running" else 100, "files": ["a"],
                         "database": "SILVA", "step_label": "", "error": "", "owner": ""}
                    if jid in state["archived"]:
                        j["archive"] = {"state": "done", "root": "/mnt/i/Backup_result",
                                        "bytes": 12.5e9, "files": 40}
                    js.append(j)
                return self._send({"jobs": js, "max_workers": 1})
            if path == "/license/status":
                return self._send({"valid": True, "licensed_to": "T", "company": "T", "mode": "full",
                                   "days_remaining": 999, "pipelines": ["16S"]})
            if path == "/version":
                return self._send({"version": "test"})
            if path == "/queue":
                return self._send({"queue": []})
            return self._send({})

        def do_POST(self):
            path = self.path.split("?")[0]
            n = int(self.headers.get("Content-Length") or 0)
            body = json.loads(self.rfile.read(n) or b"{}") if n else {}
            state["posted"].append((path, body))
            if path == "/jobs/archive":
                for jid in body.get("job_ids", []):
                    state["archived"].add(jid)
                return self._send({"queued": body.get("job_ids", []), "skipped": []})
            return self._send({})

    def open_job(pg, jid):
        """Open a job the way a person does: back to the history, click the row."""
        pg.click("#histBtn")
        pg.wait_for_selector('.job[data-id="%s"]' % jid, timeout=20000)
        pg.click('.job[data-id="%s"] .nm' % jid)

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}/index.html"
    try:
        with sync_playwright() as pw:
            try:
                b = pw.chromium.launch()
            except Exception as e:
                print(f"  --    no browser here ({str(e)[:50]}) — console checks skipped")
                return
            pg = b.new_page(viewport={"width": 1500, "height": 1000})
            pg.on("dialog", lambda d: d.accept())
            pg.goto(base)
            pg.wait_for_selector("#histBtn", timeout=20000)
            pg.click("#histBtn")                      # the console routes by click, not by hash
            pg.wait_for_selector(".job", timeout=20000)
            # the tick boxes appear with the answer to /archive/status, which is
            # a second round trip — wait for it rather than racing it
            pg.wait_for_selector(".jtick", timeout=20000)

            ticks = pg.locator(".jtick")
            check("only a finished job can be ticked — a running one has no box",
                  ticks.count() == 2, ticks.count())
            check("nothing is offered before something is ticked",
                  pg.locator("#selArch").count() == 0)

            ticks.first.check()
            pg.wait_for_selector("#selArch", timeout=5000)
            bar = pg.locator(".selbar").inner_text()
            check("the bar names the destination and the room on it",
                  "1" in bar and "Backup_result" in bar and "GB" in bar, bar[:120])

            pg.click("#selArch")
            pg.wait_for_timeout(1200)
            posts = [p for p, _ in state["posted"]]
            check("ticking and confirming asks the backend to move that job",
                  "/jobs/archive" in posts and state["posted"][-1][1].get("job_ids") == ["j1"],
                  state["posted"])
            pg.wait_for_timeout(1500)
            check("the moved job is then marked Backup in the list",
                  "Backup" in pg.locator('.job[data-id="j1"]').inner_text(),
                  pg.locator('.job[data-id="j1"]').inner_text()[:120])

            # the drive goes away
            state["reachable"] = False
            open_job(pg, "j1")
            pg.wait_for_selector("#archBox .note", timeout=20000)
            txt = pg.locator("#archBox").inner_text()
            check("an archived job whose drive is missing says so, not nothing",
                  ("ติดต่อไม่ได้" in txt) and "Backup_result/j1" in txt, txt[:160])
            check("and its restore button is not offered while the drive is away",
                  pg.locator("#archBack").is_disabled())

            state["reachable"] = True
            open_job(pg, "j1")
            pg.wait_for_selector("#archBox .note", timeout=20000)
            txt = pg.locator("#archBox").inner_text()
            check("with the drive attached it says results still work, and offers the way back",
                  "ตรง ๆ" in txt and pg.locator("#archBack").is_enabled(), txt[:160])

            open_job(pg, "j2")
            pg.wait_for_timeout(1800)
            check("a job on the server says nothing at all about backups",
                  pg.locator("#archBox").inner_text().strip() == "",
                  pg.locator("#archBox").inner_text()[:80])
            b.close()
    finally:
        srv.shutdown()


def t_a_detached_drive_is_never_mistaken_for_the_backup():
    """The failure this feature must not have. On WSL an unmounted drive leaves
    /mnt/i as an empty folder on the SERVER's disk; a probe that creates the
    root then reports a healthy backup drive, and jobs are "archived" onto the
    very disk the user was emptying — and disappear when the drive comes back."""
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        ja.DB_PATHS = tmp / "db_paths.json"
        bk = tmp / "mnt_i" / "Backup_result"
        ja.set_root(str(bk))
        check("a set-up root is reachable", ja.reachable())
        check("setting it up leaves a marker behind", (bk / ja.MARK).is_file())

        shutil.rmtree(tmp / "mnt_i")            # the drive goes away
        (tmp / "mnt_i").mkdir()                 # WSL leaves the empty mount point
        check("an empty mount point is NOT reported as the backup drive", not ja.reachable())
        check("and nothing is created there", not bk.exists())
        check("the reason is one the person can act on",
              "attached" in ja.why_unreachable(), ja.why_unreachable())
        err = None
        try:
            up, res = tmp / "uploads", tmp / "results"
            in_dir, out_dir = mk_job(up, res)
            ja.move_job("job1", {}, in_dir, out_dir)
        except Exception as e:
            err = str(e)
        check("so a move onto the server's own disk is refused", err is not None, err)

        # the whole folder gone (a different kind of missing) is also refused
        shutil.rmtree(tmp / "mnt_i")
        check("a root that is not there at all is not reachable either", not ja.reachable())


def t_reachable_under_polling():
    """Several pages poll this at once. One shared probe filename meant two
    callers deleted each other's probe and both reported the drive missing —
    the badge flapped and archiving randomly refused on a healthy drive."""
    import threading
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(tmp / "bk"))
        out = []
        lock = threading.Lock()

        def hammer():
            got = [ja.reachable() for _ in range(40)]
            with lock:
                out.extend(got)
        ts = [threading.Thread(target=hammer) for _ in range(6)]
        for x in ts:
            x.start()
        for x in ts:
            x.join()
        check("240 concurrent checks on a good folder all say yes",
              all(out) and len(out) == 240, f"{out.count(False)} said no")


def t_symlinks_survive_the_move():
    """Two real cases from the pipelines: a directory symlink (os.walk lists it
    but never descends, so it was dropped and then the source deleted), and the
    ONT-WGS absolute link from _wgs_work into the job's own uploads folder,
    which dangles after the move unless it is repointed — read-based taxonomy
    then fails on every archived WGS job, blaming the user's reads."""
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk = tmp / "uploads", tmp / "results", tmp / "backup"
        in_dir, out_dir = mk_job(up, res)
        (in_dir / "reads").mkdir()
        (in_dir / "reads" / "S1.fastq.gz").write_bytes(b"r" * 3000)
        os.symlink(in_dir / "reads", in_dir / "reads_link")                  # directory link
        (in_dir / "_wgs_work").mkdir()
        os.symlink(in_dir / "reads" / "S1.fastq.gz",
                   in_dir / "_wgs_work" / "reads.filtered.fastq.gz")         # absolute, inside the job
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        ja.move_job("job1", {}, in_dir, out_dir)
        d = bk / "job1" / "uploads"
        check("a directory symlink is still there after the move",
              (d / "reads_link").is_symlink())
        link = d / "_wgs_work" / "reads.filtered.fastq.gz"
        check("a link into the job's own folder now points at the backup copy",
              link.is_symlink() and link.resolve() == (d / "reads" / "S1.fastq.gz").resolve(),
              os.readlink(link) if link.is_symlink() else "not a link")
        check("and it actually opens", link.is_file() and link.read_bytes()[:1] == b"r")


def t_a_crash_mid_move_is_sorted_out_on_the_next_start():
    """Power cut 40% into a copy. The job used to say "moving" for ever: the bar
    never advanced, archiving refused (already moving) and restoring refused
    (already on the server), with no way out but a shell."""
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk = tmp / "uploads", tmp / "results", tmp / "backup"
        in_dir, out_dir = mk_job(up, res)
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))

        # (a) killed while copying: the sources are still there
        (bk / ".job1.partial").mkdir(parents=True)
        (bk / ".job1.partial" / "uploads").mkdir()
        job = {"archive": {"state": "moving", "root": str(bk), "moved_bytes": 80e9}}
        r = ja.reconcile("job1", job, in_dir, out_dir)
        check("a job killed mid-copy goes back to being on the server",
              r and r["where"] == "server" and r["state"] == "" and r.get("clear_dirs"), r)
        check("the half-copied folder is thrown away, not left to be found later",
              not (bk / ".job1.partial").exists())
        check("the reason is recorded for the person, not just cleared",
              "did not finish" in (r or {}).get("error", ""), r)

        # (b) killed after the sources were deleted: the backup copy is the job
        ja.move_job("job1", {}, in_dir, out_dir)
        job = {"archive": {"state": "moving", "root": str(bk)}}
        r = ja.reconcile("job1", job, in_dir, out_dir)
        check("a job killed after the move completed is recognised as archived",
              r and r["where"] == "backup" and r["state"] == "done"
              and r["results"].endswith("job1/results"), r)

        # (c) nothing anywhere: say so rather than inventing an answer
        shutil.rmtree(bk / "job1")
        r = ja.reconcile("job1", {"archive": {"state": "moving", "root": str(bk)}}, in_dir, out_dir)
        check("a job whose files are on neither side is reported, not guessed",
              r and "check" in r["error"] and r["state"] == "", r)


def t_a_failed_restore_can_be_tried_again():
    """A restore that dies half way used to leave a partial copy in the server
    folder, which then tripped the "not empty" guard for ever."""
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk = tmp / "uploads", tmp / "results", tmp / "backup"
        in_dir, out_dir = mk_job(up, res)
        before = tree(in_dir), tree(out_dir)
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        ja.move_job("job1", {}, in_dir, out_dir)
        job = {"archive": {"state": "done", "root": str(bk)}}

        real = ja._copy_tree

        def lossy(src, dst, on_bytes=None, moves=None):
            real(src, dst, on_bytes, moves)
            for f in sorted(dst.rglob("*")):
                if f.is_file():
                    f.unlink()
                    break
        ja._copy_tree = lossy
        err = None
        try:
            ja.restore_job("job1", job, in_dir, out_dir)
        except Exception as e:
            err = str(e)
        ja._copy_tree = real
        check("a short restore is refused", err and "did not copy back" in err, err)
        check("the backup copy is untouched by a failed restore", (bk / "job1" / "uploads").is_dir())
        check("no half-restore is left in the server folder",
              not in_dir.exists() or not any(in_dir.iterdir()),
              list(in_dir.iterdir()) if in_dir.exists() else [])
        ja.restore_job("job1", job, in_dir, out_dir)
        check("so the next attempt simply works",
              (tree(in_dir), tree(out_dir)) == before and not (bk / "job1").exists())


def t_the_startup_handler_is_still_wired():
    """Inserting a function between a decorator and its def steals the decorator.
    That happened here and it silently took out the queue recovery and the trash
    purge — nothing in the app would have told anyone for months."""
    import main
    names = [f.__name__ for f in main.app.router.on_startup]
    check("the start-up handler is the one that requeues and starts the purge",
          "_startup_requeue" in names, names)
    src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    i = src.index("def _startup_requeue")
    check("and it still does all three things",
          all(k in src[i:i + 400] for k in ("_requeue_waiting", "_archive_reconcile_all",
                                            "start_purge_thread")))


def t_cleanup_only_touches_what_this_app_wrote():
    """The backup root is a folder on the USER's drive. A sweep that deleted
    every unrecognised folder there would take $RECYCLE.BIN and the lab's own
    folders with it, permanently, behind a confirmation that mentions only
    result folders."""
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        bk = tmp / "drive"
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        (bk / "$RECYCLE.BIN").mkdir()
        (bk / "Lab_photos_2024").mkdir()
        (bk / "Lab_photos_2024" / "img.jpg").write_bytes(b"jpeg")
        (bk / "EDGE_input").mkdir()
        (bk / ".old.partial").mkdir()                       # debris of a dead move
        up, res = tmp / "uploads", tmp / "results"
        in_dir, out_dir = mk_job(up, res, "gone1")
        ja.move_job("gone1", {}, in_dir, out_dir)           # a real archive, job deleted later
        orph = ja.orphans(set())
        names = sorted(p.name for p in orph)
        check("a real archive whose job is gone is collected", "gone1" in names, names)
        check("the debris of an interrupted move is collected", ".old.partial" in names, names)
        check("the user's own folders on that drive are NOT touched",
              not any(n in names for n in ("$RECYCLE.BIN", "Lab_photos_2024", "EDGE_input")), names)
        orph2 = ja.orphans({"gone1"})
        check("a folder whose job is still in the history is left alone",
              "gone1" not in [p.name for p in orph2], [p.name for p in orph2])


def t_reconcile_believes_the_verified_copy():
    """<root>/<id> only exists after every file was copied and checked, so it is
    the authority. Believing a non-empty server folder instead threw away the
    pointer to the only copy of the raw reads when a crash landed between the
    two deletes."""
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk = tmp / "uploads", tmp / "results", tmp / "backup"
        in_dir, out_dir = mk_job(up, res)
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        ja.move_job("job1", {"job_name": "x"}, in_dir, out_dir)

        # (a) crash between the two source deletes: results came back, archive whole
        (res / "job1").mkdir(parents=True)
        (res / "job1" / "report.html").write_text("left behind")
        job = {"archive": {"state": "moving", "root": str(bk)}}
        r = ja.reconcile("job1", job, in_dir, out_dir)
        check("a crash between the two deletes still ends up pointing at the archive",
              r and r["state"] == "done" and r["where"] == "backup", r)
        check("and the leftovers on the server are cleared, not left as a decoy",
              not (res / "job1").exists())

        # (b) the drive is not attached at the next start: decide nothing
        saved = ja.root()
        ja.set_root(str(tmp / "not_mounted"))
        shutil.rmtree(tmp / "not_mounted")
        (tmp / "not_mounted").mkdir()                      # empty mount point, no marker
        r = ja.reconcile("job1", {"archive": {"state": "moving", "root": str(tmp / "not_mounted")}},
                         in_dir, out_dir)
        check("with the drive away, nothing is decided and no pointer is wiped", r is None, r)
        ja.set_root(str(saved))

        # (c) crash after the rename, before either delete: both copies whole
        up2, res2 = tmp / "u2", tmp / "r2"
        in2, out2 = mk_job(up2, res2, "job2")
        ja.move_job("job2", {}, in2, out2)
        mk_job(up2, res2, "job2")                          # the server copy is back
        r = ja.reconcile("job2", {"archive": {"state": "moving", "root": str(bk)}}, in2, out2)
        check("two whole copies: the verified archive wins and the server copy goes",
              r and r["state"] == "done" and not in2.exists() and not out2.exists(), r)


def t_a_folder_with_the_right_name_is_not_an_archive():
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        bk = tmp / "bk"
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        (bk / "job1" / "results").mkdir(parents=True)      # no job.json
        check("a folder without the job.json an archive always has is not one",
              not ja.is_complete_archive(bk / "job1", "job1"))
        (bk / "job1" / "job.json").write_text('{"job_id": "SOMEONE_ELSE"}')
        check("nor one that belongs to another job",
              not ja.is_complete_archive(bk / "job1", "job1"))
        (bk / "job1" / "job.json").write_text('{"job_id": "job1"}')
        check("the real thing is recognised", ja.is_complete_archive(bk / "job1", "job1"))


def t_the_marker_message_points_at_the_right_problem():
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        bk = tmp / "bk"
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        (bk / ja.MARK).unlink()
        (bk / "job1").mkdir()
        w = ja.why_unreachable()
        check("a drive full of archives but missing its marker says to re-save the path",
              "Settings" in w and "attached" not in w, w)
        shutil.rmtree(bk / "job1")
        w = ja.why_unreachable()
        check("an empty folder with no marker is read as a drive that is not attached",
              "attached" in w, w)


def t_an_archived_job_cannot_be_run_from_any_door():
    """reset was guarded; resume and run were not, and resume reaches the same
    pipeline — it read an empty upload folder and pointed output_dir back at the
    server while the badge still said Backup."""
    try:
        from fastapi.testclient import TestClient
    except Exception:
        print("  --    fastapi not installed here — the run-door checks are skipped")
        return
    import main, job_archive as ja
    import server_auth as SA
    keep = (main.UPLOAD_DIR, main.RESULTS_DIR, main.save_jobs, dict(main.jobs),
            ja.DB_PATHS, SA.gate, main._same_disk)
    SA.gate = lambda *a, **k: "allow"
    main._same_disk = lambda p: False
    try:
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            main.UPLOAD_DIR, main.RESULTS_DIR = tmp / "uploads", tmp / "results"
            in_dir, out_dir = mk_job(main.UPLOAD_DIR, main.RESULTS_DIR)
            ja.DB_PATHS = tmp / "db_paths.json"
            ja.set_root(str(tmp / "bk"))
            main.jobs.clear()
            main.save_jobs = lambda: None
            main.jobs["job1"] = {"job_name": "16S", "status": "error", "marker": "ONT-16S",
                                 "params": {"marker": "ONT-16S"}}
            res = ja.move_job("job1", main.jobs["job1"], in_dir, out_dir)
            main.jobs["job1"].update({"input_dir": res["uploads"], "output_dir": res["results"],
                                      "archive": {"state": "done", "root": str(tmp / "bk")}})
            c = TestClient(main.app)
            for path, what in (("/jobs/job1/reset", "Run again"),
                               ("/jobs/job1/resume", "Resume run")):
                r = c.post(path)
                check(f"{what} on an archived job is refused",
                      r.status_code == 400 and "backup drive" in r.json().get("error", ""),
                      f"{r.status_code} {r.text[:120]}")
            r = c.post("/run/job1", json={"marker": "ONT-16S"})
            check("and so is starting a run on it directly",
                  r.status_code == 400 and "backup drive" in r.json().get("error", ""),
                  f"{r.status_code} {r.text[:120]}")
            check("the job still points at the backup drive after all three",
                  main.jobs["job1"]["output_dir"] == res["results"])
            check("and its results are still there",
                  (Path(res["results"]) / "asv_table.csv").is_file())

            # a path is resolved before it is stored: a relative or "..'-laden
            # one would be read against whatever folder the backend starts in
            # next time, and it is copied into every archived job's record
            r = c.post("/archive/root", json={"path": str(tmp / "sub" / ".." / "bk2")})
            check("the backup folder is stored resolved and absolute",
                  r.status_code == 200 and r.json()["root"] == str((tmp / "bk2").resolve()),
                  r.text[:200])
            check("and nothing was created at the unresolved path",
                  not (tmp / "sub").exists())
    finally:
        _restore_main(keep)


def t_deleting_an_archived_job_in_server_mode():
    """The dialog promises 15 days and a way back. For an archived job the files
    are on another drive, so the folder is renamed aside THERE — and the trash
    record has to know, or cancelling the delete restores a row pointing at a
    folder that no longer exists and the purge takes the files anyway."""
    import job_archive as ja
    import server_trash as ST
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk = tmp / "uploads", tmp / "results", tmp / "backup"
        in_dir, out_dir = mk_job(up, res)
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        ja.move_job("job1", {"job_name": "16S"}, in_dir, out_dir)
        rec = {"job_name": "16S", "archive": {"state": "done", "root": str(bk)}}
        folder = ja.job_root("job1", rec)
        n, b = ja.measure(folder)

        trash = ST.Trash(tmp / "srv") if hasattr(ST, "Trash") else None
        if trash is None:
            print("  --    server_trash.Trash not available — the round trip is skipped")
            return
        # the rename is handed to request_job and happens inside its lock, with
        # the record — never before it
        it = trash.request_job("job1", rec, [], "boss",
                               archive=(str(folder), lambda: ja.to_trash("job1", folder), b))
        dest = Path(it["archive_trash"])
        check("the folder is set aside on the backup drive, not copied anywhere",
              dest.is_dir() and dest.parent.name == ja.TRASH
              and dest.parent.parent == bk and not folder.exists(), dest)
        check("and it is a rename, so every file is still there",
              (dest / "uploads" / "S1_R1.fastq.gz").is_file())
        stored = json.loads((tmp / "srv" / "trash.json").read_text()) if (tmp / "srv" / "trash.json").exists() else []
        row = [x for x in (stored if isinstance(stored, list) else stored.get("items", []))
               if x.get("id") == it["id"]]
        check("where the folder went is written down, not just returned once",
              bool(row) and row[0].get("archive_trash") == str(dest), row[:1])
        check("the admin page sees its real size, not 0", it["size"] >= b > 0, (it["size"], b))

        # a failure anywhere in request_job must leave the folder where it was
        err = None
        try:
            trash.request_job("job2", rec, [], "boss",
                              archive=("x", lambda: (_ for _ in ()).throw(OSError("drive gone")), 1))
        except OSError as e:
            err = str(e)
        check("a rename that fails takes the whole delete with it, nothing half-done",
              err == "drive gone" and dest.is_dir(), err)

        out = trash.cancel(it["id"], "boss", True)
        check("cancelling the delete really puts the job's files back",
              folder.is_dir() and (folder / "uploads" / "S1_R1.fastq.gz").is_file()
              and not dest.exists(), out)
        check("and exactly where the restored job's record points, not beside it",
              ja.is_complete_archive(folder, "job1"))

        # the same delete again, with the drive gone when it is cancelled
        it2 = trash.request_job("job1", rec, [], "boss",
                                archive=(str(folder), lambda: ja.to_trash("job1", folder), b))
        moved = Path(it2["archive_trash"])
        keep = tmp / "unplugged"
        bk.rename(keep)                         # the drive goes away
        err = None
        try:
            trash.cancel(it2["id"], "boss", True)
        except OSError as e:
            err = str(e)
        check("cancelling with the drive away says so instead of half-restoring",
              err and "backup drive is not available" in err, err)
        check("and does not create a stand-in folder on the server's disk", not bk.exists())
        keep.rename(bk)
        out2 = trash.cancel(it2["id"], "boss", True)
        check("with the drive back, the same cancel works",
              folder.is_dir() and not moved.exists(), out2)


def t_the_backup_trash_only_eats_its_own():
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        bk = tmp / "bk"
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        bin_ = bk / ja.TRASH
        bin_.mkdir()
        old_stamp = int(time.time()) - 40 * 86400
        (bin_ / f"j1.{old_stamp}").mkdir()
        (bin_ / f"j2.{int(time.time())}").mkdir()
        (bin_ / "backup.2023").mkdir()                 # a name that parses as a number
        (bin_ / "my_notes").mkdir()
        os.utime(bin_ / "backup.2023", (0, 0))
        os.utime(bin_ / "my_notes", (0, 0))
        gone = [p.name for p in ja.purge_trash()]
        check("a job folder past its 15 days goes", f"j1.{old_stamp}" in gone, gone)
        check("a fresh one stays", f"j2." not in " ".join(gone), gone)
        check("the user's own folders in there are never touched",
              "backup.2023" not in gone and "my_notes" not in gone, gone)


def t_a_finished_restore_is_not_undone():
    """A restore copies, renames both folders, and only then removes the backup
    copy. A crash in that last gap left both complete — and reconcile used to
    throw the finished restore away and send the user back to Backup."""
    import job_archive as ja
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        up, res, bk = tmp / "uploads", tmp / "results", tmp / "backup"
        in_dir, out_dir = mk_job(up, res)
        before = tree(in_dir), tree(out_dir)
        ja.DB_PATHS = tmp / "db_paths.json"
        ja.set_root(str(bk))
        ja.move_job("job1", {}, in_dir, out_dir)
        job = {"archive": {"state": "done", "root": str(bk)}}
        # restore, but stop short of removing the backup copy
        real_rmtree = shutil.rmtree
        shutil.rmtree = lambda p, **k: None if str(p).endswith("backup/job1") else real_rmtree(p, **k)
        try:
            ja.restore_job("job1", job, in_dir, out_dir)
        finally:
            shutil.rmtree = real_rmtree
        check("the restore itself finished", (tree(in_dir), tree(out_dir)) == before)
        check("and the backup copy is still there (the crash point)", (bk / "job1").is_dir())
        r = ja.reconcile("job1", {"archive": {"state": "restoring", "root": str(bk)}}, in_dir, out_dir)
        check("reconcile keeps the finished restore instead of undoing it",
              r and r["where"] == "server" and r.get("clear_dirs"), r)
        check("the files stay on the server", (tree(in_dir), tree(out_dir)) == before)
        check("and the duplicate on the backup drive is cleared", not (bk / "job1").exists())


def t_no_work_starts_on_a_job_that_is_being_moved():
    try:
        from fastapi.testclient import TestClient
    except Exception:
        print("  --    fastapi not installed here — the busy-door checks are skipped")
        return
    import main, job_archive as ja
    import server_auth as SA
    keep = (main.UPLOAD_DIR, main.RESULTS_DIR, main.save_jobs, dict(main.jobs),
            ja.DB_PATHS, SA.gate, main._same_disk)
    SA.gate = lambda *a, **k: "allow"
    main._same_disk = lambda p: False
    try:
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            main.UPLOAD_DIR, main.RESULTS_DIR = tmp / "uploads", tmp / "results"
            mk_job(main.UPLOAD_DIR, main.RESULTS_DIR)
            ja.DB_PATHS = tmp / "db_paths.json"
            main.jobs.clear()
            main.save_jobs = lambda: None
            main.jobs["job1"] = {"job_name": "16S", "status": "completed", "marker": "16S",
                                 "archive": {"state": "moving", "root": str(tmp / "bk")}}
            c = TestClient(main.app)
            for path in ("/results/job1/render_r", "/results/job1/preview-charts",
                         "/results/job1/rerun-viz", "/results/job1/metadata",
                         "/results/job1/settings", "/results/job1/edit_charts/settings",
                         "/custom_report/job1"):
                r = c.post(path, json={})
                check(f"{path} is refused while the files are being moved",
                      r.status_code == 409 and "being moved" in r.text, f"{r.status_code} {r.text[:100]}")
            r = c.get("/download/job1")
            check("downloading the zip is refused too — it writes into the folder",
                  r.status_code == 409 and "being moved" in r.text, f"{r.status_code} {r.text[:100]}")
            check("and a package or report task is refused too",
                  getattr(main._submit_task("job1", "pkg", "x", lambda *a: None),
                          "status_code", 0) == 409)
            r = c.post("/jobs/job1/checkpoint/abort")
            check("checkpoint abort no longer relabels a finished job",
                  r.status_code == 400 and "not paused" in r.json()["error"], r.text[:120])
            check("and the job is still completed", main.jobs["job1"]["status"] == "completed")
    finally:
        _restore_main(keep)


def t_the_console_shows_the_sentence_not_the_code():
    """post() is what every Run again goes through now. The app puts a machine
    code in "error" and the sentence for a person in "message"."""
    h = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    i = h.index("function post(path, body)")
    body = h[i:i + 900]
    check("post() prefers the human message over the machine code",
          "j.message || j.error" in body and "j.error || j.message" not in body)
    check("and the Run again callers go through it",
          h.count('post("/jobs/" + encodeURIComponent(jid) + "/reset")') >= 2
          and "reset → HTTP" not in h)


def main_():
    print("\n=== Moving a job's files to a backup drive ===")
    for fn in (t_move_and_restore, t_nothing_is_deleted_when_the_copy_is_short,
               t_symlinked_import_is_not_followed, t_symlinks_survive_the_move,
               t_a_detached_drive_is_never_mistaken_for_the_backup, t_reachable_under_polling,
               t_a_crash_mid_move_is_sorted_out_on_the_next_start,
               t_a_failed_restore_can_be_tried_again, t_the_startup_handler_is_still_wired,
               t_cleanup_only_touches_what_this_app_wrote, t_reconcile_believes_the_verified_copy,
               t_a_folder_with_the_right_name_is_not_an_archive,
               t_the_marker_message_points_at_the_right_problem,
               t_an_archived_job_cannot_be_run_from_any_door,
               t_deleting_an_archived_job_in_server_mode, t_the_backup_trash_only_eats_its_own,
               t_a_finished_restore_is_not_undone, t_no_work_starts_on_a_job_that_is_being_moved,
               t_the_console_shows_the_sentence_not_the_code,
               t_guards, t_endpoints, t_console):
        try:
            fn()
        except Exception:
            FAILS.append(fn.__name__)
            print(f"  FAIL  {fn.__name__} raised\n{traceback.format_exc()[-900:]}")
    print(f"\n{'All job-archive checks passed' if not FAILS else str(len(FAILS)) + ' FAILED'}")


main = main_          # tests/test_fast.py calls module.main()

if __name__ == "__main__":
    main_()
    sys.exit(1 if FAILS else 0)
