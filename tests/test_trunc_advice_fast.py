#!/usr/bin/env python3
"""truncLen from the uploaded samples, before the run (trunc_advice.py, POST /trunc_advice, the New job form).

16S_N_PKM: the form suggested 236 / 232 from the raw read length; the samples made with phased primers were
218-225 bp after cutadapt and 94 of 176 kept nothing. Simulated reads only (no customer data)."""
from __future__ import annotations

import gzip
import json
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


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:600]}"))
    if not cond:
        FAILS.append(name)


# ── simulated paired reads: spacer + primer + amplicon + primer, quality falling at the end ──
F="CCTACGGGNGGCWGCAG"; R="GACTACHVGGGTATCTAATCC"
IU={"N":"ACGT","W":"AT","H":"ACT","V":"ACG","R":"AG","Y":"CT","M":"AC","K":"GT","S":"CG","B":"CGT","D":"AGT"}
def pick(p,r): return "".join(r.choice(IU.get(c,c)) for c in p)
def rc(s): return s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]
def q(L,r,start=36,drop=60,end=22):
    out=[]
    for i in range(L):
        m=start if i<L-drop else start-(start-end)*(i-(L-drop))/drop
        out.append(max(3,min(40,int(r.gauss(m,3)))))
    return out
def err(s,ql,r): return "".join(r.choice("ACGT") if r.random()<10**(-x/10) else c for c,x in zip(s,ql))
def make(d,name,n,spF,spR,ins,rl=(256,256),pf=F,pr=R,seed=1,flip=0.0,qend=(24,20),dimer=0.0,tax=None):
    r=random.Random(f"{name}{seed}"); d=Path(d); d.mkdir(parents=True,exist_ok=True)
    T=tax or make.tax.setdefault(tuple(ins),["".join(r.choice("ACGT") for _ in range(L)) for L in ins])
    with gzip.open(d/f"{name}_R1.fastq.gz","wt") as a,gzip.open(d/f"{name}_R2.fastq.gz","wt") as b:
        for i in range(n):
            t=r.choice(T)
            if r.random()<dimer: t=t[:20]
            mol=pick(pf,r)+t+rc(pick(pr,r))
            ad1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"*9; ad2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"*9
            x=("".join(r.choice("ACGT") for _ in range(spF))+mol+rc("".join(r.choice("ACGT") for _ in range(spR)))+ad1)[:rl[0]]
            y=("".join(r.choice("ACGT") for _ in range(spR))+rc(mol)+ad2)[:rl[1]]
            if r.random()<flip: x,y=y,x
            q1,q2=q(len(x),r,end=qend[0]),q(len(y),r,end=qend[1])
            a.write(f"@{i}\n{err(x,q1,r)}\n+\n{''.join(chr(33+v) for v in q1)}\n"); b.write(f"@{i}\n{err(y,q2,r)}\n+\n{''.join(chr(33+v) for v in q2)}\n")
make.tax={}


INS = (402, 405, 410, 421, 427)
V34 = {"primer_f": F, "primer_r": R}
V4F, V4R = "GTGYCAGCMGCCGCGGTAA", "GGACTACNVGGGTWTCTAAT"


def rules():
    import trunc_advice as T
    Q = lambda *q: "".join(chr(33 + x) for x in q)
    check("a read stops at its first base of Q 2, as truncQ = 2 cuts it", T.usable("A" * 30, Q(*[35] * 25, 2, *[35] * 4), 2)[0] == 25)
    check("an N ends what can be kept", T.usable("A" * 10 + "N" + "A" * 19, Q(*[35] * 30), 2) == (10, 0))
    check("expected errors add up along the read: ten bases of Q 10 are one", T.usable("A" * 40, Q(*[10] * 40), 2.0)[0] in (19, 20),
          T.usable("A" * 40, Q(*[10] * 40), 2.0))
    check("trimLeft is taken off first and its errors do not count", T.usable("A" * 40, Q(*[3] * 5, *[40] * 35), 1, 5) == (40, 1))
    check("a sample's ceiling keeps 90 % of its long reads", T.ceiling([220] * 95 + [200] * 5 + [50] * 40) == 220
          and T.ceiling([220] * 80 + [210] * 20) == 210 and T.ceiling([]) == 0, T.ceiling([220] * 80 + [210] * 20))
    r = random.Random(3)
    a = "".join(r.choice("ACGT") for _ in range(400))
    check("the amplicon is measured from the overlap of the pair", T.insert_len(a[:230], rc(a)[:200]) == 400)
    check("reads that run through it as well", T.insert_len(a[:150], rc(a[:150])) == 150)
    check("a pair that does not overlap gives nothing", T.insert_len(a[:150], rc(a)[:150]) is None)


def advice(tmp: Path):
    import trunc_advice as T
    d = tmp / "pkm"
    for i in range(4):
        make(d, f"N{i}", 700, 0, 0, INS, rl=(254, 247))
        make(d, f"P{i}", 700, i * 2, 7 - i, INS, rl=(254, 247))
    before = {p.name: p.stat().st_size for p in d.iterdir()}
    v = T.advise(d, V34, None, 231, 226)
    f, r = v["truncLen_F"], v["truncLen_R"]
    check("phased primers: truncLen fits the shortest sample and the pairs still join (P0 219, P3 231 bp)",
          v["ok"] and f <= 231 and r <= 219 and f + r - 12 >= 427, (f, r, v["reason"]))
    check("the amplicon is measured, not looked up", v["amplicon"]["longest"] == 427, v["amplicon"])
    check("at the old values the four P samples are named as lost, the N ones are not",
          v["lost_now"] == ["P0", "P1", "P2", "P3"] and v["lost_rec"] == [], (v["lost_now"], v["lost_rec"]))
    check("every sample keeps its reads at the advice", min(x["rec"] for x in v["table"]) > 90, v["table"])
    check("it says why: the samples' lengths differ", any("phased" in w for w in v["warnings"]), v["warnings"])
    check("the upload is not changed", {p.name: p.stat().st_size for p in d.iterdir() if p.name != T.CACHE} == before)
    t = time.time()
    w = T.advise(d, dict(V34, maxEE_F="2"), None, 220, 215)
    check("asking about other values does not read the files again", time.time() - t < 0.5 and w["now"] == [220, 215]
          and w["truncLen_F"] == f and w["no_merge_now"] > 10, (time.time() - t, w.get("no_merge_now")))
    rows = [{"sample": "Soil1", "file1": "N0_R1.fastq.gz", "file2": "N0_R2.fastq.gz"},
            {"sample": "x", "file1": "../N0_R1.fastq.gz", "file2": "N0_R2.fastq.gz"}]
    v = T.advise(d, V34, rows)
    check("only the rows of the form's table are looked at, by its names, and no path is followed",
          [x["sample"] for x in v["table"]] == ["Soil1"] and v["truncLen_R"] >= 206, v["table"])
    try:
        T.advise(d, {"primer_f": "ACGT; rm", "primer_r": R})
        check("a primer that is not one is refused", False)
    except ValueError:
        check("a primer that is not one is refused", True)

    make(tmp / "v4", "A", 700, 0, 0, (252, 253, 254), rl=(250, 250), pf=V4F, pr=V4R)
    v = T.advise(tmp / "v4", {"primer_f": V4F, "primer_r": V4R}, None, 240, 160)
    check("2x250 V4: the form's own starting value 240 would drop every read, the advice keeps them",
          v["lost_now"] == ["A"] and v["table"][0]["rec"] > 95 and v["truncLen_F"] < 231, (v["truncLen_F"], v["table"]))
    check("and poor ends are cut when the pairs overlap without them", v["truncLen_F"] + v["truncLen_R"] < 461 - 15, (v["truncLen_F"], v["truncLen_R"]))
    fp, fr = "GTCGGTAAAACTCGTGCCAGC", "CATAGTGGGGTATCTAATCCCAGTTTG"
    make(tmp / "fish", "A", 700, 0, 0, (165, 170, 175), rl=(250, 250), pf=fp, pr=fr)
    v = T.advise(tmp / "fish", {"primer_f": fp, "primer_r": fr})
    check("an amplicon shorter than the reads: no truncation", v["ok"] and (v["truncLen_F"], v["truncLen_R"]) == (0, 0), v["reason"])
    make(tmp / "short", "A", 700, 0, 0, INS, rl=(150, 150))
    v = T.advise(tmp / "short", V34)
    check("reads too short for the amplicon are said to be, not called fine", not v["ok"]
          and any("too short" in w for w in v["warnings"]), v)
    make(tmp / "flip", "A", 700, 0, 0, INS, rl=(300, 300), flip=0.5)
    v = T.advise(tmp / "flip", V34)
    check("mixed orientation is repaired as the run repairs it", v["flipped"] and v["primers"]["f"] > 90, (v["flipped"], v["primers"]))
    v = T.advise(tmp / "v4", V34)
    check("the wrong amplicon region is noticed", any("primer was found in only" in w for w in v["warnings"]), v["warnings"])
    v = T.advise(tmp / "v4", {"primer_f": "CTTGGTCATTTAGAGGAAGTAA", "primer_r": "GCTGCGTTCTTCATCGATGC"})
    check("ITS is never truncated", (v["truncLen_F"], v["truncLen_R"]) == (0, 0))
    make(tmp / "mix", "Good", 700, 0, 0, INS, rl=(254, 247)); make(tmp / "mix", "Dimer", 700, 0, 0, INS, rl=(254, 247), dimer=0.97)
    with gzip.open(tmp / "mix" / "Empty_R1.fastq.gz", "wt"), gzip.open(tmp / "mix" / "Empty_R2.fastq.gz", "wt"):
        pass
    v = T.advise(tmp / "mix", V34)
    # what the first version got wrong: the lowest ceiling is not the answer when the pairs then cannot join
    def rag(d, name, n=700, cut=30, rl=(250, 250), seed=1):
        make(d, name, n, 0, 0, INS, rl=rl)
        r = random.Random(f"{name}{seed}")
        for m in "12":
            q = d / f"{name}_R{m}.fastq.gz"
            L = gzip.open(q, "rt").read().split("\n")
            for i in range(0, len(L) - 3, 4):
                k = len(L[i + 1]) - r.randint(0, cut)
                L[i + 1], L[i + 3] = L[i + 1][:k], L[i + 3][:k]
            with gzip.open(q, "wt") as o:
                o.write("\n".join(L))
    for i in range(3):
        rag(tmp / "rag", f"S{i}")
    v = T.advise(tmp / "rag", V34)
    check("reads that end anywhere: no truncation, not a truncLen at which nothing joins",
          v["ok"] and (v["truncLen_F"], v["truncLen_R"]) == (0, 0) and v["median_rec"] > 90, (v["truncLen_F"], v["truncLen_R"], v["reason"]))
    for i in range(5):
        make(tmp / "one", f"G{i}", 700, 0, 0, INS, rl=(250, 250))
    make(tmp / "one", "Short", 700, 0, 0, INS, rl=(200, 200))
    make(tmp / "one", "NTC", 200, 0, 0, INS, rl=(170, 170))
    v = T.advise(tmp / "one", V34)
    check("one sample of short reads does not cost the others the merge; it is named, and so is the blank",
          v["ok"] and v["joins_up_to"] >= 427 and v["left_out"] == ["Short"] and v["few"] == ["NTC"] and "Short" in v["lost_rec"],
          (v["truncLen_F"], v["truncLen_R"], v["left_out"], v["few"]))
    v = T.advise(tmp / "one", dict(V34, maxEE_F=0.01, maxEE_R=0.01))
    check("when even the advice keeps next to nothing it says so, and what to change", not v["ok"] and v.get("poor")
          and any("maxEE" in w for w in v["warnings"]), (v["ok"], v["reason"], v["warnings"]))
    cf, cr = T.COX1_PRIMERS
    make(tmp / "cox", "A", 700, 0, 0, (313,), rl=(190, 190), pf=cf, pr=cr)
    make(tmp / "cox2", "A", 700, 0, 0, (313,), rl=(250, 250), pf=cf, pr=cr, flip=0.5)
    a, b = T.advise(tmp / "cox", {"primer_f": cf, "primer_r": cr}), T.advise(tmp / "cox", {"marker": "COX1"})
    check("COX1 joins over 20 bp, not 12: reads that would just do elsewhere are too short there", a["ok"] and not b["ok"], (a["reason"], b["reason"]))
    v = T.advise(tmp / "cox2", {"marker": "COX1"})
    check("COX1 has no orientation repair and drops what carries no primer: half of a mixed library is lost, and shown so",
          v["flipped"] is None and v["median_rec"] < 60, (v["flipped"], v["median_rec"]))
    q = tmp / "one" / "G0_R1.fastq.gz"
    raw = bytearray(q.read_bytes())
    raw[len(raw) // 2:len(raw) // 2 + 400] = bytes(400)
    q.write_bytes(raw)
    v = T.advise(tmp / "one", V34)
    check("a damaged file is that sample's problem, and is named", v["ok"] and any("G0" in w and "damaged" in w for w in v["warnings"]), v["warnings"])
    (tmp / "one" / T.CACHE).write_text("[]")
    check("a spoilt cache is made again", T.advise(tmp / "one", V34)["ok"])
    for bad in ({"trimLeft_F": "inf"}, {"maxEE_F": []}, {"cutadaptErrorRate": "x"}):
        try:
            T.advise(tmp / "v4", dict(V34, **bad))
            check(f"a setting that is no number is refused {bad}", False)
        except ValueError:
            pass
    v = T.advise(tmp / "mix", V34)
    check("primer dimers and an empty sample do not set the value and are named", v["ok"] and v["truncLen_R"] > 200
          and set(v["few"]) == {"Dimer", "Empty"} and v["lost_now"] == v["lost_rec"], (v["truncLen_F"], v["truncLen_R"], v["few"]))


def form(tmp: Path):
    try:
        import uvicorn
        import main as M
        import server_auth as SA
        from fastapi.testclient import TestClient         # needs httpx, which the app's own venv does not have
    except Exception as e:
        print(f"  --    the form is not tested here ({e})")
        return
    keep = (M.UPLOAD_DIR, M.RESULTS_DIR, dict(M.jobs), M.save_jobs, SA.gate)
    srv = None
    try:
        SA.gate = lambda *a, **k: "allow"
        M.UPLOAD_DIR, M.RESULTS_DIR, M.save_jobs = tmp / "up", tmp / "res", (lambda: None)
        M.jobs.clear()
        c = TestClient(M.app)
        r = c.post("/trunc_advice/nope1234", json={})
        check("an unknown upload is a 404", r.status_code == 404, r.text)
        files = [("files", (p.name, p.read_bytes())) for p in sorted((tmp / "pkm").glob("*.fastq.gz"))]
        jid = c.post("/upload", files=files).json()["job_id"]
        r = c.post(f"/trunc_advice/{jid}", json={"settings": V34, "truncLen_F": 240, "truncLen_R": 200})
        check("the endpoint answers for an upload", r.status_code == 200 and r.json()["ok"] and len(r.json()["table"]) == 8, r.text[:300])
        r = c.post(f"/trunc_advice/{jid}", json={"settings": dict(V34, primer_f="??")})
        check("a primer it cannot use is a 400 with the reason", r.status_code == 400 and "primer" in r.json()["error"], r.text)
        try:
            from playwright.sync_api import sync_playwright
        except Exception:
            print("  --    no Playwright here — the form is not opened")
            return
        cfg = uvicorn.Config(M.app, host="127.0.0.1", port=0, log_level="error", lifespan="off")
        srv = uvicorn.Server(cfg)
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
            pg = b.new_page(viewport={"width": 1500, "height": 1100})
            pg.set_default_timeout(40000)
            errs, asked = [], []
            pg.on("pageerror", lambda e: errs.append(str(e)))
            pg.on("dialog", lambda x: (asked.append(x.message), x.dismiss()))
            # what the menu shows of the licence, as the other console tests answer it; runs are not started here
            pg.route("**/license/status", lambda rt: rt.fulfill(json={"valid": True, "licensed_to": "NextGen",
                     "company": "NextGen", "pipelines": ["16S"], "days_remaining": 9999, "mode": "full"}))
            url = f"http://127.0.0.1:{port}/console-under-test?app=desktop"
            # an earlier test of the suite leaves server mode on in this process; this one is about the form
            pg.route("**/server/status", lambda rt: rt.fulfill(json={"enabled": False, "nickname": "", "version": "", "user": None, "update": {"active": False}}))
            pg.route("**/console-under-test*", lambda rt: rt.fulfill(path=str(ROOT / "frontend-beta" / "index.html"), content_type="text/html"))
            pg.goto(url, wait_until="load")
            pg.evaluate("() => localStorage.setItem('nga-skin','original')")
            pg.goto(url, wait_until="load")
            pg.wait_for_timeout(1500)
            if pg.locator("#fqIn").count() == 0:
                pg.evaluate("""() => { var x = Array.from(document.querySelectorAll('.pipe'))
                    .filter(function(e){ return /16S rRNA/.test(e.textContent); })[0]; if(x) x.click(); }""")
            try:
                pg.wait_for_selector("#fqIn", state="attached", timeout=15000)
            except Exception:
                check("the New job form opens", False, (errs[:2], pg.inner_text("body")[:500]))
                return
            hold = {"s": 0}
            pg.route("**/trunc_advice/**", lambda rt: (time.sleep(hold["s"]), rt.continue_()))
            pg.set_input_files("#fqIn", [str(p) for p in sorted((tmp / "pkm").glob("*.fastq.gz"))])
            pg.click("#fqUp")
            pg.wait_for_selector("#advBox .advbig")
            v = lambda: (pg.input_value("#f_truncLen_F"), pg.input_value("#f_truncLen_R"))
            f, r_ = v()
            check("the values go into the form by themselves", (f, r_) != ("240", "200") and int(f) <= 231 and int(r_) <= 219, v())
            cls = lambda: pg.evaluate("() => document.getElementById('f_truncLen_F').closest('.f').className")
            check("and are marked as the program's advice", " rec" in cls() and "Recommended for these samples"
                  in pg.evaluate("() => document.getElementById('f_truncLen_F_rec').textContent"), cls())
            check("the settings panel says so above its steps", "is set to" in pg.inner_text("#advNote"), pg.inner_text("#advNote"))
            if SHOT:
                pg.locator("#advBox").screenshot(path=SHOT + "/adv1.png")
                pg.evaluate("() => { var h = Array.from(document.querySelectorAll('#advBody .stepbar button, #advBody .stepbar *')).filter(function(e){ return /Filtering/.test(e.textContent); }).pop(); if(h) h.click(); }")
                pg.wait_for_timeout(300)
                pg.locator(".panel.adv").screenshot(path=SHOT + "/set1.png")
            # the user's own value stays, and is judged
            pg.evaluate("""() => { var e = document.getElementById('f_truncLen_R'); e.value = '226';
                e.dispatchEvent(new Event('input', {bubbles:true})); }""")
            pg.wait_for_function("() => /4 of 8 samples/.test(document.getElementById('advBox').textContent)")
            check("a value typed by hand is kept, not marked as advice, and what it costs is said", v() == (f, "226") and "recoff" in
                  pg.evaluate("() => document.getElementById('f_truncLen_R').closest('.f').className")
                  and "4 of 8 samples lose most" in pg.inner_text("#pre"), (v(), pg.inner_text("#pre")))
            if SHOT:
                pg.locator("#advBox").screenshot(path=SHOT + "/adv2.png")
                pg.locator(".panel.adv").screenshot(path=SHOT + "/set2.png")
            pg.evaluate("""() => { var e = document.getElementById('f_maxEE_R'); e.value = '3';
                e.dispatchEvent(new Event('input', {bubbles:true})); }""")
            pg.wait_for_timeout(2500)
            check("another setting checks again without undoing it", v() == (f, "226"), v())
            pg.evaluate("() => { var b = document.getElementById('runBtn'); b.disabled = false; b.click(); }")
            pg.wait_for_timeout(400)
            check("Start asks first when samples would be lost, and No starts nothing", asked and "4 of 8" in asked[0]
                  and M.jobs[[j for j in M.jobs if j != jid][-1]]["status"] == "uploaded", asked)
            pg.evaluate("() => document.querySelector('#f_truncLen_R_rec [data-userec]').click()")
            pg.wait_for_function("() => document.getElementById('f_truncLen_R').value !== '226'")
            check("one click takes the recommended values back", v()[0] == f and " rec" in cls(), v())
            # another region: its preset is in the boxes until the answer comes, and must not be started with
            js = lambda t: pg.evaluate("() => " + t)
            free = "(function(){ var m = document.getElementById('runMsg'); return m ? m.textContent : ''; })()"
            js("""{ var e = document.getElementById('f_primer_f'); e.value = 'CCTACGGGNGGCWGCAG'; window.__t = document.getElementById('f_truncLen_F');
                window.__t.value = '240'; e.dispatchEvent(new Event('input', {bubbles:true})); }""")
            check("while it checks again Start waits", js("document.getElementById('runBtn').disabled") and "Checking the reads" in
                  pg.inner_text("#pre"), (js(free), pg.inner_text("#pre")))
            pg.wait_for_function("() => document.getElementById('f_truncLen_F').value !== '240'")
            check("and the values are the advice again", v() == (f, r_), v())
            # other files in the same form: an edit made for the last ones is over
            js("""{ var e = document.getElementById('f_truncLen_F'); e.value = '150'; e.dispatchEvent(new Event('input', {bubbles:true})); }""")
            pg.wait_for_timeout(1200)
            pg.set_input_files("#fqIn", [str(p) for p in sorted((tmp / "one").glob("G[1-3]*.fastq.gz"))])
            check("choosing other files takes the old advice away", pg.inner_text("#advBox") == "", pg.inner_text("#advBox"))
            pg.click("#fqUp")
            pg.wait_for_selector("#advBox .advbig")
            check("and the new files get their own", v() != ("150", r_) and " rec" in cls() and "G1" in pg.inner_text("#advBox"), v())
            # Start says to the run what was judged, so that it does not stop in the middle to ask again
            sent = []
            pg.route("**/run/**", lambda rt: (sent.append(json.loads(rt.request.post_data)), rt.fulfill(status=400, json={"error": "not here"})))
            js("(function(){ var b = document.getElementById('runBtn'); b.disabled = false; b.click(); })()")
            pg.wait_for_timeout(600)
            P_ = sent[0] if sent else {}
            check("Start hands over the judged truncLen, and the run knows it by the same words", P_ and M.RunParams(**P_).truncLenChecked
                  == "/".join([v()[0], v()[1], P_["primer_f"], P_["primer_r"]]), P_.get("truncLenChecked"))
            # an answer that comes after the user has left the form is written nowhere
            hold["s"] = 2
            js("""{ var e = document.getElementById('f_maxEE_F'); e.value = '3'; e.dispatchEvent(new Event('change', {bubbles:true})); }""")
            pg.wait_for_timeout(500)
            js("""{ document.querySelector('.navbtn').click();
                var h = document.createElement('div'); h.className = 'f';
                h.innerHTML = '<input id="f_truncLen_F" value="199"><input id="f_truncLen_R" value="188">'; document.body.appendChild(h); }""")
            pg.wait_for_timeout(3000)
            check("a late answer does not reach the boxes of another page", v() == ("199", "188"), v())
            check("nothing was thrown", not errs, errs[:2])
            b.close()
    finally:
        if srv:
            srv.should_exit = True
        M.UPLOAD_DIR, M.RESULTS_DIR = keep[0], keep[1]
        M.jobs.clear(); M.jobs.update(keep[2])
        M.save_jobs, SA.gate = keep[3], keep[4]


SHOT = ""


def main():
    print("truncLen from the uploaded samples (simulated reads)")
    tmp = Path(tempfile.mkdtemp(prefix="trunc_adv_"))
    try:
        rules()
        import trunc_advice as T
        if T.cutadapt_bin():
            advice(tmp)
            form(tmp)
        else:
            print("  --    cutadapt is not installed here — the advice itself is not tested")
    except Exception:
        traceback.print_exc()
        FAILS.append("test_trunc_advice_fast crashed")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("All truncLen-advice checks passed" if not FAILS else f"{len(FAILS)} failed: {', '.join(FAILS)}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    if len(sys.argv) > 1:
        SHOT = sys.argv[1]
    sys.exit(main())
