#!/usr/bin/env python3
"""Run again — the same settings, changed settings, or carry on (v2.83.0).

One button on every job page, a popup above it with the choices, and a centre-screen dialog built
from the pipeline's own settings spec. Most checks read the console source, the way the repo's
other console checks do; the last part really opens the page in Chromium when Playwright is here
(it is not on the servers, and then that part says it was skipped).
"""
from __future__ import annotations
import re, sys, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
IDX = ROOT / "frontend-beta" / "index.html"
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


def body_of(src, head):
    """the text of a function, from its opening line to the line that closes it at the same indent"""
    i = src.index(head)
    pad = head[:len(head) - len(head.lstrip())]
    end = src.index("\n" + pad + "}", i)
    return src[i:end]


def main():
    print("Run again — the chooser, the settings dialog and the three ways out")
    s = IDX.read_text(encoding="utf-8")

    # ── one button, one handler ───────────────────────────────────────────────
    check("every action bar of a job page offers one Run again button",
          s.count('id="ampRe"') == 5, s.count('id="ampRe"'))
    check("the button carries what the popup will offer, so the tooltip is not a lie",
          s.count("Run again: the same settings, changed settings, or carry on from where it "
                  "stopped") == 5)
    check("a job that failed or was cancelled offers Run again as the first action",
          s.count('class="btn pri" id="ampRe"') == 2)
    check("the one handler is the popup — no pipeline wires a re-run of its own on the job page",
          'rerunMenu(jid, ragb, M)' in s
          and 'getElementById("wgReJob")' not in s
          and 'getElementById("emuResume")' not in s
          and 'getElementById("pgResume")' not in s)
    check("the old per-pipeline buttons are gone from the job page",
          'id="wgReJob"' not in s and 'id="emuResume"' not in s and 'id="pgResume"' not in s)
    check("the WGS results page keeps its own Re-analyse button — a different screen, untouched",
          'wgsReanalyse(id, re)' in s)

    # ── the popup ─────────────────────────────────────────────────────────────
    menu = body_of(s, "  function rerunMenu(")
    check("Resume is offered only on a job that did not finish, and only where a pipeline has one",
          'var done = M && M.st === "completed";' in menu
          and 'var resume = (!done && RERUN_RESUME[marker]) ? RERUN_RESUME[marker] : "";' in menu)
    check("the three pipelines that can carry on are the three that have a resume endpoint",
          'var RERUN_RESUME = {"ONT-16S":"emu", "ONT-WGS":"wgs", "POPGEN":"popgen"};' in s)
    check("the popup sits above the button, and drops below it only when there is no room",
          "r.top - h - 8" in menu and "r.bottom + 8" in menu)
    check("it closes on a click outside, on Escape, and on a second press of the button",
          'ev.key === "Escape"' in menu and "mousedown" in menu
          and "(old._ragClose || function(){ old.remove(); })();" in menu)
    check("WGS says in the popup itself that the assemblies are reused",
          "Run again on the existing assemblies" in menu)
    check("the popup says the results of this job are replaced, as the old prompt did",
          "The results of this job are replaced" in menu)
    check("the settings are read once, by the popup, and handed to whichever choice is taken",
          'api("/detail/" + encodeURIComponent(jid))' in menu
          and "rerunSettings(jid, p, btn)" in menu and "ampRerun(jid, btn, p)" in menu)
    check("a job with no recorded settings says so instead of starting something",
          "this job has no recorded settings to re-run with" in menu)

    # ── the dialog is the pipeline's own spec ─────────────────────────────────
    spec = body_of(s, "  function specForMarker(")
    for fn in ("wgsSpec()", "sangerSpec()", "lpcrSpec()", "stepSpec(key)"):
        check(f"the dialog is built from the New job page's own {fn}", fn in spec)
    check("the marker is matched against the menu's own catalogue, not a second list",
          "function menuKeyFor(" in s and "CATALOG.forEach" in body_of(s, "  function menuKeyFor("))
    dlg = body_of(s, "  function rerunSettings(")
    check("the dialog draws the steps with stepCard and the same step bar as the form",
          "stepCard(st, dbOpts, sp.key)" in dlg and 'mountStepper("ragBody")' in dlg)
    check("a pipeline whose settings cannot be drawn says so rather than opening an empty dialog",
          "cannot be edited here yet" in dlg)
    check("the dialog says the reads, the sample names and the metadata are kept",
          "The reads, the sample names and the" in dlg and "metadata stay as they are" in dlg)
    check("a setting this job never recorded is named, because it starts at the form's default",
          'querySelector("#ragMiss")' in dlg and "not recorded with this job" in dlg
          and "start at the form" in dlg)
    check("the controls are filled in again after the selects that fetch their own options",
          "seedFields(body, params);" in dlg and "setTimeout(reseed, 400)" in dlg
          and "setTimeout(reseed, 1400)" in dlg)
    check("what counts as changed is what the dialog opened with, not the recorded params",
          "var base = readFields(body, params);" in dlg
          and "(k in base) && asmVal(now[k]) !== asmVal(base[k])" in dlg)
    check("a late reseed never writes over a field the user has edited",
          "seedFields(body, params, touched)" in dlg
          and 'body.addEventListener("input", mark, true)' in dlg
          and 'if(!k || k.charAt(0) === "_" || skip[k]) return;' in body_of(s, "  function seedFields("))
    check("two quick presses cannot start two runs",
          "if(btn.disabled) return;" in menu and "btn.disabled = true;" in menu)
    check("the popup's second press closes it through its own close, listeners and all",
          "old._ragClose" in menu and "box._ragClose = close;" in menu
          and "window.removeEventListener(\"scroll\", close, true)" in menu)

    seed = body_of(s, "  function seedFields(")
    check("seeding reads the controls the form itself marks, not a list kept in parallel",
          'querySelectorAll("[data-k]")' in seed and "el.dataset.bool" in seed)
    check("a recorded value that is not one of a select's options opens its own path box",
          '__custom__' in seed and 'root.querySelector("#f_" + k + "Custom")' in seed)
    check("a key the job did not record leaves the form's default alone",
          "if(!(k in params) || params[k] === null || params[k] === undefined) return;" in seed)

    read = body_of(s, "  function readFields(")
    check("the dialog reads its values the way buildPayload reads the form",
          'el.dataset.kind === "int"' in read and 'el.dataset.kind === "num"' in read
          and 'p[k] = (v === "true")' in read)
    check("the database, the Kraken 2 index and the host are read through their path boxes",
          'pick("f_dbPath", "f_dbPathCustom", "dbPath")' in read
          and 'pick("f_sg_kraken_db", "f_sg_kraken_dbCustom", "sg_kraken_db")' in read
          and 'pick("f_sg_host", "f_sg_hostCustom", "sg_host", "none")' in read)

    # ── what is posted ────────────────────────────────────────────────────────
    check("the dialog posts the recorded settings with its own values written over them",
          "for(k in params) if(Object.prototype.hasOwnProperty.call(params, k)) merged[k] = params[k];"
          in dlg
          and "for(k in edited) if(Object.prototype.hasOwnProperty.call(edited, k)) merged[k] = edited[k];"
          in dlg)
    check("the pipeline itself cannot be changed here",
          "merged.marker = params.marker;" in dlg)
    check("a number box left empty or filled with words stops the run, by reading the controls",
          "function badNumbers(" in s and "var bad = badNumbers(body);" in dlg
          and "would run with the old value" in dlg)
    check("an empty path box keeps the database the job ran with, not an empty one",
          "if(!merged.dbPath && params.dbPath){" in dlg
          and "if(!merged.sg_kraken_db && params.sg_kraken_db)" in dlg)
    check("Custom path… reveals its box in the dialog too, for all three path selects",
          "function pathRows(" in s and '["f_dbPath", "dbCustomRow"]' in s
          and '["f_sg_kraken_db", "k2CustomRow"]' in s and '["f_sg_host", "hostCustomRow"]' in s)
    check("the amplicon region shortcut is wired and starts at the preset the primers match",
          "function regionRow(" in s and "regionRow(body, params, touch)" in dlg
          and 'rg.value = match >= 0 ? String(match) : "custom";' in s)
    check("Sanger is asked for its tree references on this path too, as on the other",
          "sgRerunEdit(merged)" in dlg)
    post = body_of(s, "  function rerunPost(")
    check("starting is the two calls the console already makes: reset, then run",
          '"/jobs/" + encodeURIComponent(jid) + "/reset"' in post
          and '"/run/" + encodeURIComponent(jid)' in post)
    check("a failed start puts the button back instead of leaving it saying Starting…",
          "btn.disabled = false" in post and "Could not start the run" in post)

    # ── the same settings, and carrying on ────────────────────────────────────
    amp = body_of(s, "  function ampRerun(")
    check("the same settings path takes the settings the popup already read",
          "function ampRerun(jid, btn, pre)" in s
          and "(pre ? Promise.resolve({params: pre}) : api(" in amp)
    check("after the popup nothing is asked again — the choice was the question",
          "if(!quiet){" in amp and "quiet = !!pre;" in amp)
    check("a taxonomy database that is missing or empty is still repaired, quietly or not",
          "if(bad || (fs.length > 1 && !quiet)){" in amp)
    res = body_of(s, "  function rerunResume(")
    check("carrying on posts to the endpoint each pipeline already has",
          'if(kind === "emu") return emuResume(jid, btn);' in res
          and 'btn.dataset.resume = "1"' in res
          and '"/popgen/" + encodeURIComponent(jid) + "/rerun"' in res)

    # ── WGS: which run it will be ─────────────────────────────────────────────
    check("the assembly keys are the ones the WGS pipeline keys its own caches on",
          all(k in s for k in ('"wgs_min_read_len"', '"wgs_genome_size"', '"wgs_assembler"',
                               '"wgs_medaka_model"', '"wgs_skip_medaka"', '"wgs_min_contig"',
                               '"wgs_kingdom"')))
    check("the dialog says which run it will be, and repaints as the fields change",
          "The genomes will be assembled again" in dlg and "The assemblies are kept" in dlg
          and 'body.addEventListener("change", paintNote)' in dlg)
    check("it only says it — nothing is posted to force or skip assembly",
          not re.search(r"merged\.(force|skip)[A-Za-z_]*assembl", s, re.I)
          and "wgs_force" not in s)
    check("auto and 5m are the same genome size, so neither is announced as a re-assembly",
          'function asmVal(v){ return String(v) === "auto" ? "5m" : String(v); }' in dlg)

    # ── the console is ES5 ────────────────────────────────────────────────────
    region = s[s.index("  var RERUN_RESUME = "):s.index("  function emuResume(")]
    bad = []
    for pat, why in ((r"=>", "arrow function"), (r"\blet\b", "let"), (r"\bconst\b", "const"),
                     (r"`", "template literal")):
        if re.search(pat, region):
            bad.append(why)
    check("the new code is ES5, like the rest of the console", not bad, bad)

    render()

    print("")
    if FAILS:
        print(f"{len(FAILS)} check(s) failed: " + ", ".join(FAILS))
        return 1
    print("All Run again checks passed")
    return 0


# ── the page really opens ─────────────────────────────────────────────────────
JOBS = [
    ("J16", "U2BI-200", "completed", "16S"),
    ("JONT", "U2BI-201", "error", "ONT-16S"),
    ("JWGS", "U2BI-202", "completed", "ONT-WGS"),
]
PARAMS = {
    "J16": {"marker": "16S", "job_name": "U2BI-200", "nThreads": 8, "truncLen_F": 240,
            "truncLen_R": 200, "minAbundance": 0.01, "sampleFileMap": {"S1": ["S1_R1.fastq.gz"]},
            "dbPath": "/db/silva.fasta", "taxDatabase": "silva.fasta"},
    "JONT": {"marker": "ONT-16S", "job_name": "U2BI-201", "nThreads": 16,
             "sampleFileMap": {"S1": ["S1.fastq.gz"]}},
    "JWGS": {"marker": "ONT-WGS", "job_name": "U2BI-202", "nThreads": 32,
             "wgs_assembler": "flye", "wgs_min_read_len": 1000, "wgs_genome_size": "5m",
             "sampleFileMap": {"S1": ["S1.fastq.gz"]}},
}


def render():
    try:
        from playwright.sync_api import sync_playwright
    except Exception:
        check("the popup opens over the button and the dialog starts a run "
              "(skipped — Playwright is not installed here)", True)
        return
    import http.server, json, socketserver, threading, time
    now = int(time.time())
    refuse = []                                   # non-empty: the server would refuse the run
    posted = []                                   # every POST the console makes, in order
    jobs = [{"job_id": j, "job_name": n, "status": st, "marker": mk, "progress": 100,
             "created_at": now - 3600, "started_at": now - 3600, "finished_at": now - 3000}
            for j, n, st, mk in JOBS]
    canned = {
        "/version": {"version": "test"},
        "/license/status": {"valid": True, "licensed_to": "NextGen", "company": "NextGen",
                            "pipelines": ["16S", "12S", "ITS1", "ITS2", "COX1", "18S-nema",
                                          "PacBio", "ONT-16S", "ONT-WGS", "ONT-LPCR", "Sanger",
                                          "PopGen", "Shotgun"],
                            "days_remaining": 9999, "mode": "full"},
        "/jobs": {"jobs": jobs},
        "/queue": {"queue": []},
        "/system-stats": {"cpu": 10, "ram": 64},
        "/config": {"threads": 8},
        "/databases": {"databases": {}, "available": [], "kraken2_indexes": []},
        "/databases/browse": {"files": [{"path": "/db/silva.fasta", "name": "silva.fasta", "size_mb": 130}]},
    }
    root = str(IDX.parent)

    def answer(path):
        if path == "/jobs/J16/run-names":            # renamed in place before the settings followed
            return {"family": "manifest", "carried": True, "samples": [
                {"name": "yee-2_S178", "now": "A2", "files": ["yee-2_S178_R1.fastq.gz", "yee-2_S178_R2.fastq.gz"]},
                {"name": "yee-3_S179", "now": "yee-3_S179", "files": ["yee-3_S179_R1.fastq.gz"]}]}
        for jid, name, st, mk in JOBS:
            if path == "/detail/" + jid:
                return {"job_id": jid, "job_name": name, "status": st, "marker": mk,
                        "params": PARAMS[jid], "steps": [], "created_at": now - 3600,
                        "started_at": now - 3600, "finished_at": now - 3000}
            if path == "/progress/" + jid:
                return {"status": st, "logs": ["started", "finished"], "percent": 100}
        if path.endswith("/log"):
            return {"lines": ["started", "finished"], "total_lines": 2}
        return next((v for k, v in canned.items() if path == k), {})

    class H(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **k):
            super().__init__(*a, directory=root, **k)

        def log_message(self, *a):
            pass

        def _send(self, obj):
            body = json.dumps(obj).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            path = self.path.split("?")[0]
            if path.endswith((".html", ".js", ".css")):
                return super().do_GET()
            self._send(answer(path))

        def do_POST(self):
            path = self.path.split("?")[0]
            n = int(self.headers.get("Content-Length") or 0)
            raw = self.rfile.read(n).decode("utf-8") if n else ""
            try:
                body = json.loads(raw) if raw else {}
            except Exception:
                body = {"__raw": raw}
            if "check=true" in self.path:             # asked before the reset: nothing is started
                posted.append(("/check" + path, body))
                if refuse:
                    out = json.dumps({"error": "no licence"}).encode()
                    self.send_response(403)
                    self.send_header("Content-Type", "application/json")
                    self.send_header("Content-Length", str(len(out)))
                    self.end_headers()
                    self.wfile.write(out)
                    return
                self._send({"ok": True})
                return
            posted.append((path, body))
            if path.endswith("/run-names"):
                nm = body.get("names") or {}
                if "bad name" in nm.values():
                    out = json.dumps({"error": "'bad name': use letters"}).encode()
                    self.send_response(400)
                    self.send_header("Content-Type", "application/json")
                    self.send_header("Content-Length", str(len(out)))
                    self.end_headers()
                    self.wfile.write(out)
                    return
                self._send({"params": dict(PARAMS["J16"], renamed=nm)})
                return
            self._send({"ok": True, "job_id": path.rstrip("/").split("/")[-1]})

    srv = socketserver.TCPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    port = srv.server_address[1]
    try:
        with sync_playwright() as pw:
            try:
                b = pw.chromium.launch()
            except Exception as e:
                check("the popup opens over the button and the dialog starts a run "
                      "(skipped — no browser here)", True, str(e)[:60])
                return
            pg = b.new_page(viewport={"width": 1600, "height": 1000})
            pg.set_default_timeout(15000)
            errs = []
            pg.on("pageerror", lambda e: errs.append(str(e)))
            url = f"http://127.0.0.1:{port}/index.html?app=desktop"
            pg.goto(url, wait_until="networkidle")
            pg.evaluate("() => localStorage.setItem('nga-skin','original')")
            pg.goto(url, wait_until="networkidle")
            pg.wait_for_timeout(900)

            def open_job(jid):
                pg.evaluate("""(j) => {
                    var r = document.querySelector('[data-job="' + j + '"]');
                    if(r){ r.click(); return true; }
                    var h = Array.from(document.querySelectorAll('a,button'))
                             .find(x => /Project history|History/i.test(x.textContent||''));
                    if(h) h.click();
                    return false; }""", jid)
                pg.wait_for_timeout(500)
                if not pg.evaluate("() => !!document.getElementById('ampRe')"):
                    pg.evaluate("""(j) => { var r = document.querySelector('[data-job="'+j+'"]');
                                            if(r) r.click(); }""", jid)
                    pg.wait_for_timeout(700)

            def open_menu():                      # a real press: mousedown, mouseup, click
                pg.click("#ampRe")
                pg.wait_for_timeout(250)

            def choose(what):                     # a real press on a popup item
                pg.click("#ragMenu [data-rag=\"%s\"]" % what)
                pg.wait_for_timeout(250)

            # ── a finished 16S job: two choices, no resume ─────────────────────
            open_job("J16")
            check("a job page carries exactly one Run again button",
                  pg.evaluate("() => document.querySelectorAll('#ampRe').length") == 1)
            open_menu()
            items = pg.evaluate("() => Array.from(document.querySelectorAll('#ragMenu [data-rag]'))"
                                ".map(x => x.dataset.rag)")
            check("a finished job offers the same settings and changing them, and no resume",
                  items == ["same", "change", "names"], items)
            check("the popup is over the button when there is room, and under it when there is not",
                  pg.evaluate("""() => {
                      var m = document.getElementById('ragMenu').getBoundingClientRect();
                      var b = document.getElementById('ampRe').getBoundingClientRect();
                      var room = b.top - m.height - 8 >= 8;
                      return room ? m.bottom <= b.top + 1 : m.top >= b.bottom - 1; }"""))
            pg.keyboard.press("Escape")
            pg.wait_for_timeout(150)
            check("Escape closes it", pg.evaluate("() => !document.getElementById('ragMenu')"))

            # a second press of the button closes the popup — and must leave it working
            open_menu()
            pg.click("#ampRe")
            pg.wait_for_timeout(200)
            check("a second press of the button closes the popup",
                  pg.evaluate("() => !document.getElementById('ragMenu')"))
            open_menu()
            check("and the popup still opens after that", pg.evaluate(
                "() => !!document.getElementById('ragMenu')"))
            pg.mouse.click(5, 5)
            pg.wait_for_timeout(200)
            check("a click outside closes it",
                  pg.evaluate("() => !document.getElementById('ragMenu')"))

            # ── the settings dialog is seeded from this job ────────────────────
            open_menu()
            choose("change")
            pg.wait_for_timeout(1700)
            check("opening and closing the popup first does not stop the choice landing",
                  pg.evaluate("() => !!document.getElementById('ragBody')"))
            check("the button works again while the dialog is up (Cancel must not strand it)",
                  pg.evaluate("() => !document.getElementById('ampRe').disabled"))
            check("the dialog draws this pipeline's steps with its step bar",
                  pg.evaluate("() => document.querySelectorAll('#ragBody .stepgrp').length") > 2
                  and pg.evaluate("() => !!document.querySelector('#ragBody .stepbar')"))
            check("a field is filled in with what the job ran with, not the form's default",
                  pg.evaluate("() => (document.getElementById('f_truncLen_F')||{}).value") == "240")
            # the field lives in a step card the stepper keeps hidden, so it is set the way the
            # browser would: a real value plus the input event every listener here is wired to
            pg.evaluate("""() => { var e = document.getElementById('f_truncLen_F');
                e.value = '200'; e.dispatchEvent(new Event('input', {bubbles:true})); }""")
            pg.wait_for_timeout(1800)       # past both reseeds — an edit must not be undone
            check("an edit made while the dialog is still filling itself in is kept",
                  pg.evaluate("() => document.getElementById('f_truncLen_F').value") == "200")
            pg.evaluate("() => document.getElementById('ragGo').click()")
            pg.wait_for_timeout(900)
            runs = [p for p in posted if p[0].startswith("/run/")]
            check("Start posts a run for this job", len(runs) == 1, [p[0] for p in posted])
            if runs:
                sent = runs[0][1]
                check("the changed field is in what was posted", sent.get("truncLen_F") == 200,
                      sent.get("truncLen_F"))
                check("everything the dialog does not show is kept",
                      sent.get("sampleFileMap") == {"S1": ["S1_R1.fastq.gz"]}
                      and sent.get("job_name") == "U2BI-200" and sent.get("marker") == "16S")
                check("the taxonomy database of the job is what is posted, never an empty one",
                      sent.get("dbPath") == "/db/silva.fasta" and sent.get("taxDatabase"),
                      (sent.get("dbPath"), sent.get("taxDatabase")))
                check("the job is reset before it is run again",
                      [p[0] for p in posted].index("/jobs/J16/reset")
                      < [p[0] for p in posted].index("/run/J16"))
            check("nothing was thrown on the way", not errs, errs[:2])

            check("a run renamed earlier is analysed again under the names it shows, not the files'",
                  bool(runs) and runs[0][1].get("renamed") == {"yee-2_S178": "A2"}, runs and runs[0][1])

            # ── the sample names first ─────────────────────────────────────────
            posted.clear()
            pg.goto(url, wait_until="networkidle")
            pg.wait_for_timeout(700)
            open_job("J16")
            open_menu()
            choose("names")
            pg.wait_for_selector("#rnrGo")
            boxes = pg.evaluate("() => Array.from(document.querySelectorAll('[data-rnr]')).map(x => x.value)")
            check("the names dialog starts at the names the results show now", boxes == ["A2", "yee-3_S179"], boxes)
            pg.fill('[data-rnr="1"]', "bad name")
            pg.click("#rnrGo")
            pg.wait_for_timeout(400)
            check("a name that cannot be used is said in the dialog, and nothing is cleared or started",
                  "bad name" in pg.inner_text("#rnrErr")
                  and [p[0] for p in posted] == ["/jobs/J16/run-names"], [p[0] for p in posted])
            pg.evaluate("""() => { var d = new DataTransfer(); d.setData('text', 'B2\\nB3\\n');
                document.querySelector('[data-rnr="0"]').dispatchEvent(
                    new ClipboardEvent('paste', {clipboardData: d, bubbles: true, cancelable: true})); }""")
            boxes = pg.evaluate("() => Array.from(document.querySelectorAll('[data-rnr]')).map(x => x.value)")
            check("a column copied from Excel fills the boxes below", boxes == ["B2", "B3"], boxes)
            pg.click("#rnrGo")
            pg.wait_for_timeout(900)
            order = [p[0] for p in posted]
            check("Run with these names: the names are checked, then the job is reset, then it runs with them",
                  order[-4:] == ["/jobs/J16/run-names", "/check/run/J16", "/jobs/J16/reset", "/run/J16"]
                  and posted[-1][1].get("renamed") == {"yee-2_S178": "B2", "yee-3_S179": "B3"}, posted[-4:])
            posted.clear()
            pg.goto(url, wait_until="networkidle")
            pg.wait_for_timeout(700)
            open_job("J16")
            open_menu()
            choose("names")
            pg.wait_for_selector("#rnrGo")
            pg.fill('[data-rnr="1"]', "A3")
            pg.click("#rnrSet")
            pg.wait_for_selector("#ragGo", state="attached")
            pg.evaluate("() => document.getElementById('ragGo').click()")
            pg.wait_for_timeout(900)
            check("Change the settings too: the settings dialog follows and posts the new names",
                  posted and posted[-1][0] == "/run/J16"
                  and posted[-1][1].get("renamed") == {"yee-2_S178": "A2", "yee-3_S179": "A3"}, posted[-1:])
            check("nothing was thrown in the names dialog", not errs, errs[:2])
            posted.clear()
            refuse.append(1)
            pg.goto(url, wait_until="networkidle")
            pg.wait_for_timeout(700)
            open_job("J16")
            open_menu()
            choose("same")
            pg.wait_for_timeout(900)
            check("a run the server would refuse clears nothing",
                  "/check/run/J16" in [p[0] for p in posted]
                  and not [p for p in posted if p[0] in ("/jobs/J16/reset", "/run/J16")], [p[0] for p in posted])
            refuse.clear()

            # ── a job that stopped: the third choice ───────────────────────────
            posted.clear()
            pg.goto(url, wait_until="networkidle")
            pg.wait_for_timeout(700)
            open_job("JONT")
            open_menu()
            items = pg.evaluate("() => Array.from(document.querySelectorAll('#ragMenu [data-rag]'))"
                                ".map(x => x.dataset.rag)")
            check("a run that stopped is offered the carry-on choice first",
                  items == ["resume", "same", "change", "names"], items)
            pg.on("dialog", lambda d: d.accept())
            choose("resume")
            pg.wait_for_timeout(700)
            check("carrying on posts to the resume endpoint, and starts no new run",
                  any(p[0] == "/jobs/JONT/resume" for p in posted)
                  and not any(p[0].startswith("/run/") for p in posted),
                  [p[0] for p in posted])

            # ── WGS says which run it will be ──────────────────────────────────
            posted.clear()
            pg.goto(url, wait_until="networkidle")
            pg.wait_for_timeout(700)
            open_job("JWGS")
            open_menu()
            check("WGS offers the existing assemblies in the popup",
                  "existing assemblies" in (pg.evaluate(
                      "() => document.getElementById('ragMenu').textContent") or ""))
            choose("change")
            pg.wait_for_timeout(1800)
            check("with nothing touched, the dialog says the assemblies are kept",
                  "assemblies are kept" in (pg.evaluate(
                      "() => document.getElementById('ragNote').textContent") or ""))
            pg.evaluate("""() => { var e = document.getElementById('f_wgs_assembler');
                if(e){ var other = Array.from(e.options).map(o => o.value)
                        .filter(v => v && v !== e.value)[0];
                       if(other){ e.value = other;
                         e.dispatchEvent(new Event('change', {bubbles:true})); } } }""")
            pg.wait_for_timeout(300)
            check("changing the assembler says the genomes will be assembled again",
                  "assembled again" in (pg.evaluate(
                      "() => document.getElementById('ragNote').textContent") or ""))
            check("nothing was thrown on the WGS dialog either", not errs, errs[:2])
            b.close()
    except Exception as e:
        check("the popup opens over the button and the dialog starts a run", False, repr(e)[:160])
    finally:
        srv.shutdown()
        srv.server_close()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        traceback.print_exc()
        sys.exit(1)
