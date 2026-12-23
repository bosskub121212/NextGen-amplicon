#!/usr/bin/env python3
"""Cosmic (v2.79): the skin, its constellation map, and the step-by-step job wizard.

The console is one HTML file, so most of these read the source — the way the repo's other console
checks work. The last one really opens the page in a browser when Playwright is installed here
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
    print("Cosmic — the skin, the constellation and the job wizard")
    s = IDX.read_text(encoding="utf-8")

    # ── the skin ──────────────────────────────────────────────────────────────
    check("Cosmic is offered in Settings → Appearance, with a name and a line of its own",
          '{key:"cosmic"' in s and 'name:"Cosmic"' in s)
    check("the skin has its own block of variables and a preview swatch",
          ':root[data-skin="cosmic"]{' in s and ".skinpv-cosmic{" in s)
    check("a skin that is not indigo or nebula is dark, so the charts follow Cosmic",
          '(name === "indigo" || name === "nebula") ? "light" : "dark"' in s)
    check("Less motion stills Cosmic's sky and drops the blur",
          ':root.calm[data-skin="cosmic"] body::before' in s
          and ':root.calm[data-skin="cosmic"] .panel' in s)
    check("the Cosmic map's own rules do not change the other maps or the plain console",
          ".pm-cosmic .pn{transition" in s and ".pm .pn{transition" not in s)
    check("the whole-genome family is not the same colour as short-read in Cosmic",
          re.search(r'data-skin="cosmic"\]\s*\.home\{[^}]*--g3:#67c8f6', s, re.S) is not None)

    # ── the map ───────────────────────────────────────────────────────────────
    check("Cosmic is the sixth pipeline map, with a viewBox of its own",
          '["cosmic", "Cosmic"]' in s and "cosmic: \"0 0 1000 620\"" in s)
    check("the map card paints pmCosmic when Cosmic is picked",
          'style === "cosmic" ? pmCosmic' in s and "function pmCosmic(" in s)
    cm = body_of(s, "  function pmCosmic(")
    check("every pipeline on it is marked data-hn, so pointing and clicking work as on every map",
          'data-hn="' in cm and "pmWire" in s)
    check("the constellation has the core, the star field and a ray to every pipeline",
          "pmCore(" in cm and "pmStars(" in cm and "pm-ray" in cm)
    check("a pipeline that is running gets a beam and its progress ring",
          "pm-beam" in cm and "stroke-dasharray" in cm and "pmPct(" in cm)
    check("the Cosmic skin opens on the Cosmic map, and a map the user picked is kept",
          'skinName() === "cosmic" ? "cosmic" : "orbit"' in s
          and "PM_LIST.some(function(x){ return x[0] === v; }) ? v : dflt" in s)
    mo = body_of(s, "  function cmMonths(")
    check("the month rail counts the runs from STATE.jobs — no made-up figures",
          "STATE.jobs.forEach" in mo and "finished_at" in mo)
    dn = body_of(s, "  function cmDone(")
    check("the number under a pipeline is how many of its runs finished",
          'j.status !== "completed"' in dn and "pipeOf(j" in dn)
    check("pointing at a month dims the pipelines with no run in it",
          "function cmWireMonths(" in s and 'classList.toggle("dim"' in s
          and 'if(style === "cosmic") cmWireMonths(svg);' in s)

    # ── the wizard ────────────────────────────────────────────────────────────
    wz = body_of(s, "  function mountWizard(")
    check("the wizard is Cosmic's alone — every other skin keeps the long form",
          'if(skinName() !== "cosmic") return;' in wz)
    check("it is built from the blocks the form already rendered (data-wz), not from new markup",
          'el.getAttribute("data-wz")' in wz and "gs[gs.length - 1].els.push(el)" in wz)
    check("it never writes to a form field — it only hides and shows the blocks",
          ".value =" not in wz and ".checked =" not in wz)
    check("Start is the form's own button, under its own rules; the wizard does not touch it",
          "runBtn" not in wz)
    check("Next from Reads with nothing uploaded says so instead of moving on",
          "samplesSeen()" in wz and "Upload the reads first" in wz)
    check("the rail itself jumps to the stage it is given, with nothing in its way",
          re.search(r'rail\.addEventListener\("click".{0,220}show\(Number', wz, re.S) is not None)
    check("the last stage reads the whole form back before the Start bar",
          "function review(" in wz and "What will be sent" in wz and 'data-wz-go="' in wz)
    check("a value in a box the form has hidden is left out, a step card's value is not",
          "function wzSkip(" in s and 'classList.contains("stepgrp")' in s)
    check("the error box is lifted out of its stage, so an upload error is seen on every stage",
          'w.querySelector("#runErr")' in wz and "insertBefore(er, rail)" in wz)
    check("the read-back is rebuilt while it is on screen, so it cannot show what will not be sent",
          'w.addEventListener("input"' in wz and "WZ_TICK = setInterval" in wz)
    check("the tick is cleared when the page is left and when the wizard is mounted again",
          "if(WZ_TICK){ clearInterval(WZ_TICK); WZ_TICK = null; }" in s
          and "!rail.isConnected" in wz)
    check("Long-PCR, which has no sample stage, is held at Reads until its files are read",
          '/* Long-PCR shows what it found in the reads stage itself' in wz)

    for fn, stages in (("renderForm", ("reads", "samples", "settings", "start")),
                       ("renderWgsForm", ("reads", "samples", "settings", "start")),
                       ("renderSangerForm", ("reads", "samples", "settings", "start")),
                       ("renderLpcrForm", ("reads", "settings", "start"))):
        src = body_of(s, f"  function {fn}(")
        miss = [k for k in stages if f'data-wz="{k}"' not in src]
        check(f"{fn} marks its stages ({', '.join(stages)})", not miss, miss)
        check(f"{fn} mounts the wizard after its step bar", "mountWizard();" in src)

    check("every form that has a step bar also has the wizard — the Run again dialog (v2.83.0) "
          "has a step bar and is not a form, so it is the one exception",
          s.count('mountStepper("') == 5 and s.count("mountWizard();") == 4
          and s.count('mountStepper("ragBody")') == 1,
          (s.count('mountStepper("'), s.count("mountWizard();")))

    # ── the page really opens ─────────────────────────────────────────────────
    render()

    print("")
    if FAILS:
        print(f"{len(FAILS)} check(s) failed: " + ", ".join(FAILS))
        return 1
    print("All Cosmic checks passed")
    return 0


def render():
    """Open index.html in Chromium with the API answered from canned JSON, pick Cosmic, and look."""
    try:
        from playwright.sync_api import sync_playwright
    except Exception:
        check("the page opens in Cosmic and the wizard walks (skipped — Playwright is not installed here)", True)
        return
    import functools, http.server, json, socketserver, threading, time
    now = int(time.time())
    jobs = [{"job_id": f"J{i}", "job_name": f"U2BI-{180 + i}", "status": st, "marker": mk,
             "progress": pr, "created_at": now - i * 86400, "started_at": now - i * 86400,
             "finished_at": now - i * 86400 + 600}
            for i, (st, mk, pr) in enumerate(
                [("completed", "16S", 100), ("running", "ONT-LPCR", 46), ("completed", "ONT-WGS", 100)], 1)]
    canned = {
        "/version": {"version": "test"},
        "/license/status": {"valid": True, "licensed_to": "NextGen", "company": "NextGen",
                            "pipelines": ["16S", "12S", "ITS1", "ITS2", "COX1", "18S-nema", "PacBio",
                                          "ONT-16S", "ONT-WGS", "ONT-LPCR", "Sanger", "PopGen"],
                            "days_remaining": 9999, "mode": "full"},
        "/jobs": {"jobs": jobs},
        "/queue": {"queue": []},
        "/system-stats": {"cpu": 10, "ram": 20},
        "/config": {"threads": 8},
    }
    root = str(IDX.parent)

    class H(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **k):
            super().__init__(*a, directory=root, **k)

        def log_message(self, *a):
            pass

        def do_GET(self):
            path = self.path.split("?")[0]
            if path.endswith(".html") or path.endswith(".js") or path.endswith(".css"):
                return super().do_GET()
            body = json.dumps(next((v for k, v in canned.items() if path.startswith(k)), {})).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        do_POST = do_GET

    srv = socketserver.TCPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    port = srv.server_address[1]
    try:                                                   # nothing in here may end the whole suite
        with sync_playwright() as pw:
            try:
                b = pw.chromium.launch()
            except Exception as e:
                check("the page opens in Cosmic and the wizard walks (skipped — no browser here)", True, str(e)[:60])
                return
            pg = b.new_page(viewport={"width": 1600, "height": 1000})
            pg.set_default_timeout(15000)
            errs = []
            pg.on("pageerror", lambda e: errs.append(str(e)))
            url = f"http://127.0.0.1:{port}/index.html?app=desktop"
            pg.goto(url, wait_until="networkidle")
            pg.evaluate("() => { localStorage.setItem('nga-skin','cosmic'); localStorage.removeItem('nga-pmap'); }")
            pg.goto(url, wait_until="networkidle")
            pg.wait_for_timeout(1200)
            check("the page opens in Cosmic with nothing thrown", not errs, errs[:2])
            check("Home opens on the constellation",
                  pg.evaluate("() => !!document.querySelector('svg.pm-cosmic [data-hn]')"))
            check("the month rail is drawn",
                  pg.evaluate("() => document.querySelectorAll('[data-cm-mo]').length") == 6)
            pg.evaluate("() => { var b = Array.from(document.querySelectorAll('.pipe'))"
                        ".find(x => /16S rRNA/.test(x.textContent)); if(b) b.click(); }")
            pg.wait_for_timeout(600)
            check("a New job page is walked in four stages",
                  pg.evaluate("() => document.querySelectorAll('.wzorb').length") == 4)
            check("only the stage in hand is on the page (the error box aside, which is lifted out)",
                  pg.evaluate("() => document.querySelectorAll("
                              "'[data-wz]:not([hidden]):not(#runErr)').length") == 1)
            pg.evaluate("() => document.querySelector('[data-wz-nav=\"1\"]').click()")
            pg.wait_for_timeout(200)
            check("Next with nothing uploaded stays on Reads and says why",
                  "Upload the reads first" in (pg.evaluate("() => document.querySelector('#wzMsg').textContent") or "")
                  and pg.evaluate("() => document.querySelector('.wzorb').classList.contains('on')"))
            check("an upload error is on the page while the reads stage is up",
                  pg.evaluate("() => { var e = document.getElementById('runErr'); "
                              "return !!e && !e.hidden && !e.closest('[hidden]'); }"))
            pg.evaluate("() => { var o = document.querySelectorAll('.wzorb')[2]; if(o) o.click(); }")
            pg.wait_for_timeout(200)
            check("the rail jumps ahead even while the reads are not in yet",
                  pg.evaluate("() => document.querySelectorAll('.wzorb')[2].classList.contains('on')"))
            pg.evaluate("() => document.querySelectorAll('.wzorb')[3].click()")
            pg.wait_for_timeout(300)
            check("the last stage reads the form back and shows the Start button",
                  pg.evaluate("() => !!document.querySelector('.wzrev .wzrg') "
                              "&& !document.querySelector('.runbar').hidden"))
            check("Start is still the form's own disabled button until preflight is happy",
                  pg.evaluate("() => document.querySelector('#runBtn').disabled") is True)
            pg.evaluate("() => { document.getElementById('jn').value = 'LATE-NAME'; }")
            pg.wait_for_timeout(1600)
            check("a value the form fills in by itself reaches the read-back before Start is pressed",
                  "LATE-NAME" in (pg.evaluate("() => document.querySelector('.wzrev').textContent") or ""))
            b.close()
    except Exception as e:
        check("the page opens in Cosmic and the wizard walks", False, repr(e)[:140])
    finally:
        srv.shutdown()
        srv.server_close()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        traceback.print_exc()
        sys.exit(1)
