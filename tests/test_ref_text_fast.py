#!/usr/bin/env python3
"""The Reference box of a Long-PCR job takes the sequence itself (ref_text.py). U2BI-198: a wild type pasted into it was
looked up at NCBI, the run ended with "references: none" and without its CRISPR analysis. Random sequences only."""
from __future__ import annotations

import random
import shutil
import sys
import tempfile
import threading
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []
SHOT = ""


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:500]}"))
    if not cond:
        FAILS.append(name)


_r = random.Random(4)
WT = "".join(_r.choice("ACGT") for _ in range(505))
W2 = "".join(_r.choice("ACGT") for _ in range(300))
wrap = lambda s, n=60: "\n".join(s[i:i + n] for i in range(0, len(s), n))


def parsing():
    import ref_text as R
    S = R.split_references
    one = [("WT", WT)]
    check("one line of bases", S(WT) == (one, {}, [], []), S(WT)[1:])
    check("over many lines, lower case, Windows line ends", S(wrap(WT.lower()).replace("\n", "\r\n"))[0] == one)
    gb = "\n".join(f"{i + 1:>9} " + " ".join(WT[i:i + 60][k:k + 10] for k in range(0, 60, 10)) for i in range(0, 505, 60))
    check("with GenBank line numbers and spaces", S(gb) == (one, {}, [], []), S(gb)[2:])
    check("between 5'- and -3'", S("5'-" + WT + "-3'")[0] == one and S("5\u2032 " + WT + " 3\u2032")[0] == one)
    check("as RNA", S(WT.replace("T", "U"))[0] == one)
    check("a title above it is a title", S("HBB WT PCR product (505 bp)\n" + wrap(WT)) == (one, {}, [], []), S("HBB WT PCR product (505 bp)\n" + wrap(WT))[1:])
    fa = S(f"> HBB_WT my product, 505 bp; clone=2\n{wrap(WT)}\n\n>other\n{W2}\n")
    check("FASTA, several records, any header", fa == ([("HBB_WT", WT), ("other", W2)], {}, [], []), fa[1:])
    check("per sample", S(f"S1={WT}; S2=\n{wrap(W2)}") == ([("S1_WT", WT), ("S2_WT", W2)], {"S1": "S1_WT", "S2": "S2_WT"}, [], []),
          S(f"S1={WT}; S2=\n{wrap(W2)}")[1:])
    check("accessions and record names as before", S("L55=MN908947.3; NC_000011.10\nWT_amplicon, AY123456")[1:]
          == ({"L55": "MN908947.3"}, ["MN908947.3", "NC_000011.10", "WT_amplicon", "AY123456"], []), S("L55=MN908947.3; NC_000011.10\nWT_amplicon, AY123456"))
    check("nothing", S("") == ([], {}, [], []) and S(None)[0] == [])
    check("a primer is not a reference", S("GTGCATCTGACTCCTGAGGA")[3] and "20 bases" in S("GTGCATCTGACTCCTGAGGA")[3][0], S("GTGCATCTGACTCCTGAGGA"))
    check("words, marks inside the bases, protein: said, not looked up", all(S(x)[3] and not S(x)[2] for x in
          ("the wild type of the customer", WT[:60] + "[A/G]" + WT[60:], "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRF")),
          [S(x)[1:] for x in ("the wild type of the customer", WT[:60] + "[A/G]" + WT[60:], "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRF")])
    check("a text too long for the command line is refused", "FASTA file" in S("A" * 200000)[3][0])
    P = R.problem
    check("no reference anywhere, and one is needed: not started", "Paste it" in P("", ["a_R1.fastq.gz"], "The CRISPR analysis"))
    check("a *ref* FASTA of the upload is enough, another FASTA is not", P("", ["HBB_WT_ref.fasta"], "x") == "" and P("", ["plasmid.fasta"], "x") != "")
    check("none needed", P("", [], "") == "" and P(WT, [], "x") == "")


def loading(tmp: Path):
    import longpcr_pipeline as L
    d = tmp / "in"
    d.mkdir()
    refs, pins = L.load_references(f"S1={WT}", d, tmp / "cache")
    check("the pipeline takes the pasted sequence, pinned to its sample, without asking NCBI",
          refs == [("S1_WT", WT)] and pins == {"S1": "S1_WT"} and not (tmp / "cache").exists(), (pins, len(refs)))
    (d / "HBB_WT_ref.fasta").write_text(f">WT\n{WT}\n")
    check("the same sequence in a file and in the box is one reference", L.load_references(WT, d, tmp / "cache")[0] == [("WT", WT)])
    refs, _p = L.load_references(W2, d, tmp / "cache")
    check("another one of the same name is kept beside it", refs == [("WT", WT), ("WT_2", W2)], [n for n, _s in refs])


def form(tmp: Path):
    try:
        import uvicorn
        import main as M
        import server_auth as SA
        from fastapi.testclient import TestClient           # needs httpx, which the app's own venv does not have
    except Exception as e:
        print(f"  --    the form is not tested here ({str(e)[:60]})")
        return
    keep = (M.UPLOAD_DIR, M.RESULTS_DIR, dict(M.jobs), M.save_jobs, SA.gate)
    srv = None
    try:
        SA.gate = lambda *a, **k: "allow"
        M.UPLOAD_DIR, M.RESULTS_DIR, M.save_jobs = tmp / "up", tmp / "res", (lambda: None)
        M.jobs.clear()
        c = TestClient(M.app)
        src = tmp / "src"
        src.mkdir()
        for n in ("A_R1.fastq", "A_R2.fastq"):
            (src / n).write_text(f"@1\n{WT[:100]}\n+\n{'I' * 100}\n")
        jid = c.post("/upload", files=[("files", (p.name, p.read_bytes())) for p in sorted(src.iterdir())]).json()["job_id"]
        run = lambda **k: c.post(f"/run/{jid}?check=true", json=dict({"marker": "ONT-LPCR", "sequencerType": "ont"}, **k))
        r = run(lpcr_region="160-180")
        check("a region without a wild type is refused before the run, with what to do", r.status_code == 400 and "Paste it" in r.json()["error"], r.text)
        r = run(lpcr_variant_mode="reference", lpcr_references="my wild type")
        check("a Reference box that cannot be read is refused", r.status_code == 400 and "could not be read" in r.json()["error"], r.text)
        check("a pasted sequence passes", M._longpcr_check(M.RunParams(marker="ONT-LPCR", lpcr_region="160-180", lpcr_references=wrap(WT)), jid) == "")
        try:
            from playwright.sync_api import sync_playwright
        except Exception:
            print("  --    no Playwright here — the form is not opened")
            return
        srv = uvicorn.Server(uvicorn.Config(M.app, host="127.0.0.1", port=0, log_level="error", lifespan="off"))
        threading.Thread(target=srv.run, daemon=True).start()
        for _ in range(100):
            if srv.started:
                break
            time.sleep(0.1)
        port = srv.servers[0].sockets[0].getsockname()[1]
        with sync_playwright() as pw:
            try:
                b = pw.chromium.launch()
            except Exception as e:
                print(f"  --    no browser here ({str(e)[:60]})")
                return
            pg = b.new_page(viewport={"width": 1400, "height": 1000})
            pg.set_default_timeout(15000)
            errs, sent = [], []
            pg.on("pageerror", lambda e: errs.append(str(e)))
            pg.route("**/license/status", lambda rt: rt.fulfill(json={"valid": True, "licensed_to": "NextGen", "company": "NextGen",
                     "pipelines": ["ONT-LPCR"], "days_remaining": 9999, "mode": "full"}))
            pg.route("**/server/status", lambda rt: rt.fulfill(json={"enabled": False, "nickname": "", "version": "", "user": None, "update": {"active": False}}))
            pg.route("**/run/**", lambda rt: (sent.append(rt.request.post_data_json), rt.fulfill(status=400, json={"error": "not here"})))
            url = f"http://127.0.0.1:{port}/console-under-test?app=desktop"
            pg.route("**/console-under-test*", lambda rt: rt.fulfill(path=str(ROOT / "frontend-beta" / "index.html"), content_type="text/html"))
            pg.goto(url)
            pg.evaluate("() => localStorage.setItem('nga-skin','original')")
            pg.goto(url)
            pg.wait_for_timeout(1500)
            pg.evaluate("() => { Array.from(document.querySelectorAll('.pipe')).filter(function(e){ return /Long-PCR/.test(e.textContent); })[0].click(); }")
            pg.wait_for_selector("#lpIn", state="attached")
            pg.set_input_files("#lpIn", [str(p) for p in sorted(src.iterdir())])
            pg.click("#lpUp")
            pg.wait_for_function("() => /Uploaded/.test(document.getElementById('lpUpState').textContent)")
            pg.fill("#lpRegion", "160-180")
            check("the form: a region alone cannot start", pg.locator("#runBtn").is_disabled() and "paste it" in pg.inner_text("#runMsg").lower(), pg.inner_text("#runMsg"))
            pg.fill("#lpRef", "HBB WT\n" + wrap(WT))
            check("the form: the pasted sequence is counted and Start opens", "505 bp" in pg.inner_text("#lpPre") and not pg.locator("#runBtn").is_disabled(),
                  pg.inner_text("#lpPre"))
            if SHOT:
                pg.screenshot(path=SHOT, full_page=True)
            pg.click("#runBtn")
            pg.wait_for_timeout(500)
            check("and is sent with its lines", sent and sent[0]["lpcr_references"].count("\n") >= 8, sent[:1])
            t = pg.evaluate("(x) => { var e = document.getElementById('lpRef'); e.value = x; e.dispatchEvent(new Event('input')); return document.getElementById('lpPre').textContent; }",
                            "L55=MN908947.3")
            check("an accession is called one", "accession L55=MN908947.3" in t, t)
            # a job already run without its wild type: Run again -> Change the settings takes one
            M.jobs[jid].update(status="failed", marker="ONT-LPCR", job_name="U1", error="x", params={"marker": "ONT-LPCR",
                               "sequencerType": "ont", "lpcr_region": "160-180", "lpcr_references": ">WT\n" + wrap(WT)})
            pg.goto(url)
            pg.wait_for_timeout(1500)
            pg.evaluate("(j) => { var r = document.querySelector('[data-job=\"' + j + '\"]'); if(r) r.click(); }", jid)
            pg.wait_for_timeout(1200)
            pg.evaluate("() => { var b = Array.from(document.querySelectorAll('#work button, main button, button')).filter(function(e){ return /^Run again/.test((e.textContent||'').trim()); })[0]; if(b) b.click(); }")
            pg.wait_for_timeout(600)
            pg.evaluate("() => { var b = Array.from(document.querySelectorAll('button')).filter(function(e){ return /Change the settings/.test(e.textContent||''); })[0]; if(b) b.click(); }")
            pg.wait_for_timeout(1200)
            t = pg.evaluate("() => { var e = document.getElementById('f_lpcr_references'); return e ? [e.tagName, e.value] : [document.body.innerText.slice(0, 600)]; }")
            check("Run again: what the variants are reported against, the read type and the quality limit can be changed there",
                  pg.evaluate("() => ['f_lpcr_variant_mode', 'f_lpcr_read_type', 'f_lpcr_sub_min_q'].map(function(i){ var e = document.getElementById(i); return e ? e.value : null; })")
                  == ["consensus", "auto", "30"])
            check("Run again: the settings dialog has the wild type, with its lines", t == ["TEXTAREA", ">WT\n" + wrap(WT)], t)
            check("nothing was thrown", not errs, errs[:2])
            b.close()
    finally:
        if srv:
            srv.should_exit = True
        M.UPLOAD_DIR, M.RESULTS_DIR = keep[0], keep[1]
        M.jobs.clear(); M.jobs.update(keep[2])
        M.save_jobs, SA.gate = keep[3], keep[4]


def main():
    print("Long-PCR: the wild-type sequence pasted into the Reference box")
    tmp = Path(tempfile.mkdtemp(prefix="ref_text_"))
    try:
        parsing()
        loading(tmp)
        form(tmp)
    except Exception:
        traceback.print_exc()
        FAILS.append("test_ref_text_fast crashed")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("All reference-text checks passed" if not FAILS else f"{len(FAILS)} failed: {', '.join(FAILS)}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    if len(sys.argv) > 1:
        SHOT = sys.argv[1]
    sys.exit(main())
