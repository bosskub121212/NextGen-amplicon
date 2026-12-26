#!/usr/bin/env python3
"""Run again keeps the sample names (run_names.py, /jobs/{id}/run-names).

Inflam (16S): the results were renamed yee-2_S178 -> A2, then the job was analysed again and came back as
yee-2_S178 — the rename changed the results, the run reads its names from the job's settings. Simulated
jobs only (no customer data)."""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:500]}"))
    if not cond:
        FAILS.append(name)


def touch(d: Path, *names):
    d.mkdir(parents=True, exist_ok=True)
    for n in names:
        (d / n).write_text("@r\nACGT\n+\nIIII\n")
    return d


ROWS = [{"sample": f"yee-{i}_S17{i}", "file1": f"yee-{i}_S17{i}_R1.fastq.gz", "file2": f"yee-{i}_S17{i}_R2.fastq.gz"}
        for i in (2, 3)]
P16 = {"marker": "16S", "sampleFileMap": ROWS, "truncLen_F": 223,
       "metadata": [{"sampleId": "yee-2_S172", "group": "case"}, {"sampleId": "yee-3_S173", "group": "ctrl", "site": "N"}],
       "controlSamples": ["yee-3_S173"], "mockSamples": []}


def finished(out: Path, names):
    out.mkdir(parents=True, exist_ok=True)
    (out / "asv_table.csv").write_text(",".join(names) + ",sequence\n" + ",".join("5" for _ in names) + ",ACGT\n")
    (out / "taxonomy_table.csv").write_text("ASV,Kingdom\nASV1,Bacteria\n")
    return out


def units(tmp: Path):
    import run_names as RN
    up = touch(tmp / "u16", *[r[k] for r in ROWS for k in ("file1", "file2")])
    p, err = RN.apply(P16, up, {"yee-2_S172": "A2", "yee-3_S173": "A3"})
    check("the sample table takes the new names and keeps its files",
          not err and [(r["sample"], r["file1"]) for r in p["sampleFileMap"]]
          == [("A2", "yee-2_S172_R1.fastq.gz"), ("A3", "yee-3_S173_R1.fastq.gz")], (err, p))
    check("the metadata rows and the control samples follow, everything else is kept",
          [r["sampleId"] for r in p["metadata"]] == ["A2", "A3"] and p["metadata"][1]["site"] == "N"
          and p["controlSamples"] == ["A3"] and p["truncLen_F"] == 223, p)
    check("the settings handed in are not changed", P16["sampleFileMap"][0]["sample"] == "yee-2_S172")
    p, err = RN.apply(P16, up, {"yee-2_S172": "yee-3_S173", "yee-3_S173": "yee-2_S172"})
    check("two names can be swapped", not err and [r["sample"] for r in p["sampleFileMap"]]
          == ["yee-3_S173", "yee-2_S172"] and p["metadata"][0]["sampleId"] == "yee-3_S173", err)
    for names, why, word in (
            ({"yee-2_S172": "yee-3_S173"}, "two samples cannot get one name", "two samples"),
            ({"yee-2_S172": "YEE-3_s173"}, "nor names that differ only in case (one file on Windows)", "two samples"),
            ({"yee-2_S172": "A 2"}, "a space is refused", "letters, digits"),
            ({"yee-2_S172": "../x"}, "a path is refused", "letters, digits"),
            ({"yee-2_S172": "sequence"}, "a column name of the tables is refused", "column name"),
            ({"nope": "A"}, "an unknown sample is refused", "not a sample"),
            ({"yee-2_S172": "yee-2_S172"}, "nothing changed is said", "no name")):
        check(why, word in RN.apply(P16, up, names)[1], RN.apply(P16, up, names)[1])

    # several files of one sample (MinKNOW chunks) are one sample
    pc = {"marker": "ONT-16S", "sampleFileMap": [{"sample": "barcode01", "file1": f"c{i}.fastq.gz", "file2": ""} for i in range(3)]}
    p, err = RN.apply(pc, up, {"barcode01": "S1"})
    check("every chunk row of one sample is renamed", not err and {r["sample"] for r in p["sampleFileMap"]} == {"S1"}, err)

    # a job without a table: the manifest beside the reads, else the file names
    p0 = {"marker": "16S"}
    p, err = RN.apply(p0, up, {"yee-2_S172": "A2"})
    check("a job without a sample table gets one from the file names",
          not err and p["sampleFileMap"][0] == {"sample": "A2", "file1": "yee-2_S172_R1.fastq.gz",
                                                "file2": "yee-2_S172_R2.fastq.gz"}, (err, p))
    odd = touch(tmp / "odd", "a_R1.fastq.gz", "a_R2.fastq.gz", "b.fastq.gz")
    check("files that are partly paired are not guessed", RN.apply(p0, odd, {"a": "x"})[1].startswith("the samples"))
    check("WGS is sent to its own path", "WGS" in RN.apply({"marker": "ONT-WGS"}, up, {"a": "b"})[1])

    # ── names from an in-place rename the settings never followed ──
    out = finished(tmp / "r1", ["A2", "yee-3_S173"])
    (out / "rename_history.json").write_text(json.dumps({"A2": "yee-2_S172"}))
    check("a run renamed earlier: the next run takes the names it shows",
          RN.carried(P16, up, out) == {"yee-2_S172": "A2"}, RN.carried(P16, up, out))
    (out / "rename_history.json").unlink()
    check("a run that was never renamed carries nothing", RN.carried(P16, up, out) == {})
    (out / "rename_notes.json").write_text(json.dumps({"renamed": [{"from": "yee-2_S172", "to": "A2"}]}))
    check("a run renamed before the history file existed is read from its note",
          RN.carried(P16, up, out) == {"yee-2_S172": "A2"})

    # ── one batch happens at once ──
    import sample_rename as SR
    check("a swap is followed as a swap", SR.follow_history({}, [("s1", "s2"), ("s2", "s1")]) == {"s2": "s1", "s1": "s2"})
    h = SR.follow_history({}, [("s1", "s2"), ("s2", "s3"), ("s3", "s4")])
    check("a shifted column too", h == {"s2": "s1", "s3": "s2", "s4": "s3"}, h)
    check("and undone by the reverse", SR.follow_history(h, [("s2", "s1"), ("s3", "s2"), ("s4", "s3")]) == {})
    bad = finished(tmp / "bad", ["soil2", "soil3", "soil4"])       # what v2.84.2 - v2.85.4 wrote for that shift
    (bad / "rename_history.json").write_text(json.dumps({"soil4": "soil1"}))
    (bad / "rename_notes.json").write_text(json.dumps({"renamed": [
        {"from": "soil1", "to": "soil2"}, {"from": "soil2", "to": "soil3"}, {"from": "soil3", "to": "soil4"}]}))
    check("a history an older version got wrong is not used", SR.history(bad) == {}, SR.history(bad))
    (bad / "rename.log").write_text('\n### 2026-12-01 10:00:00  py sample_rename.py --results R --names '
        '{"soil1": "soil2", "soil2": "soil3", "soil3": "soil4"} --marker 16S\nPROGRESS:5|x\nPROGRESS:100|Complete\n'
        '\n### 2026-12-01 11:00:00  py sample_rename.py --results R --names {"soil4": "zz"} --marker 16S\nERROR: x\n')
    check("it is worked out again from the log of the renames that finished",
          SR.history(bad) == {"soil2": "soil1", "soil3": "soil2", "soil4": "soil3"}, SR.history(bad))

    # ── ITS / COX1 / PacBio showed the file's name, whatever the table said ──
    up_p = touch(tmp / "up_p", "S5_1.fastq.gz", "S6_1.fastq.gz")
    pp = {"marker": "PacBio", "sampleFileMap": [{"sample": f"S{i}_1", "file1": f"S{i}_1.fastq.gz"} for i in (5, 6)]}
    o5 = finished(tmp / "o5", ["Soil5", "S6"])
    (o5 / "rename_history.json").write_text(json.dumps({"Soil5": "S5"}))
    check("a PacBio run renamed earlier is matched by its file", RN.carried(pp, up_p, o5) == {"S5_1": "Soil5"},
          RN.carried(pp, up_p, o5))

    # ── a name the next run could not use ──
    drop = finished(tmp / "drop", ["yee-2_S172"])                  # yee-3 kept no reads: not in the results
    check("a rename onto a sample the results dropped is refused with a reason",
          "two samples" in RN.follow(P16, up, drop, {"yee-2_S172": "yee-3_S173"}, False)[1])

    # ── Sanger ──
    ps = {"marker": "SANGER", "sanger_samples": [
        {"key": "form|10-Kamp|rbcL", "sample": "10-Kamp", "locus": "rbcL", "F": "a.ab1", "R": "b.ab1"},
        {"key": "form|10-Kamp|matK", "sample": "10-Kamp", "locus": "matK", "F": "c.ab1", "R": ""},
        {"key": "form|2-Phu|rbcL", "sample": "2-Phu", "locus": "rbcL", "F": "d.ab1", "R": ""}]}
    p, err = RN.apply(ps, up, {"10-Kamp": "K10"})
    check("Sanger: both loci of a sample are renamed", not err
          and [r["sample"] for r in p["sanger_samples"]] == ["K10", "K10", "2-Phu"], (err, p))
    import sanger_pipeline as SP
    form = {"samples": [{"sample": "10-Kamp", "locus": "rbcL"}, {"sample": "2-Phu", "locus": "rbcL"}]}
    got = [g["sample"] for g in SP.group_reads([], form, list(reversed(p["sanger_samples"])))]
    check("a renamed Sanger sample keeps its place in the request form", got[-1] == "2-Phu" and got[0] == "K10", got)

    # ── Long-PCR ──
    ul = touch(tmp / "ul", "WT.fastq.gz", "E1.fastq.gz", "E2.fastq.gz")
    pl = {"marker": "ONT-LPCR", "job_name": "L", "lpcr_region": "e1=160-180; E2=150-170", "lpcr_control": "WT, x",
          "lpcr_references": "E1=NC_1; NC_2", "lpcr_guide": ""}
    p, err = RN.apply(pl, ul, {"E1": "KO-1", "WT": "Wild1"})
    check("Long-PCR: the names go to the run, and region / control / reference follow",
          not err and p["sampleRenames"] == {"E1": "KO-1", "WT": "Wild1"} and p["lpcr_region"] == "KO-1=160-180; E2=150-170"
          and p["lpcr_control"] == "Wild1, x" and p["lpcr_references"] == "KO-1=NC_1; NC_2", (err, p))
    p2, err = RN.apply(p, ul, {"KO-1": "E1", "Wild1": "WT9"})
    check("a second rename starts from the current names, and one put back drops out",
          not err and p2["sampleRenames"] == {"WT": "WT9"}, (err, p2.get("sampleRenames")))
    p3, _ = RN.apply({"marker": "ONT-LPCR", "job_name": "L"}, ul, {"WT": "Plant-0"})
    check("Long-PCR: a control found by its name stays the control when it is renamed", p3["lpcr_control"] == "Plant-0", p3)
    p3, _ = RN.apply({"marker": "ONT-LPCR", "job_name": "L"}, ul, {"E1": "KO"})
    check("and is left to be found by name when it is not", not p3.get("lpcr_control"), p3)
    import longpcr_pipeline as LP
    sets = LP.discover(ul, "L")
    LP.rename_samples(sets, p["sampleRenames"])
    check("the Long-PCR pipeline runs under them, each on its own reads",
          {s["name"]: s["files"][0].name for s in sets[0]["samples"]}
          == {"KO-1": "E1.fastq.gz", "E2": "E2.fastq.gz", "Wild1": "WT.fastq.gz"}, sets)

    # ── PopGen ──
    import popgen_pipeline as PG
    pairs = {"a": ["a_1", "a_2"], "b": ["b_1", "b_2"]}
    check("PopGen: a swap keeps each pair with its files",
          PG.rename_pairs(pairs, {"a": "b", "b": "a"}) == {"b": ["a_1", "a_2"], "a": ["b_1", "b_2"]})
    check("PopGen: one name for two samples is refused", PG.rename_pairs(pairs, {"a": "b"}) is None)
    o = tmp / "pg"; (o / "1.QC").mkdir(parents=True)
    st = {"a": {"fastp": {}}, "b": {"fastp": {}}, "_run": {"samples": pairs, "call": {"n": 3}}}
    check("PopGen: a stopped run of the same samples carries on", not PG.stale_state(st, pairs, o, False))
    check("PopGen: kept BAMs are not reused under swapped names",
          PG.stale_state(st, {"b": pairs["a"], "a": pairs["b"]}, o, True))
    check("PopGen: kept steps whose results were cleared by Run again start over",
          PG.stale_state(st, pairs, tmp / "gone", False))
    check("PopGen: a first run has nothing to throw away", not PG.stale_state({}, pairs, tmp / "gone", True))


def r_names(tmp: Path):
    rs = shutil.which("Rscript")
    if not rs or subprocess.run([rs, "-e", "library(jsonlite)"], capture_output=True).returncode:
        print("  --    R with jsonlite is not installed here — the ITS / COX1 / PacBio name check is skipped")
        return
    d = tmp / "rn"; d.mkdir()
    helper = ROOT / "backend" / "r_scripts" / "sample_names.R"

    def run(rows):
        (d / "sample_manifest.json").write_text(json.dumps(rows))
        c = (f'source("{helper}"); cat(paste(unlist(manifest_samples("{d}", c("/x/b_R1.fastq.gz","/x/a_R1.fastq.gz"), '
             'c("b","a"))), collapse="|"))')
        return subprocess.run([rs, "-e", c], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    two = [{"sample": "A1", "file1": "a_R1.fastq.gz", "file2": "a_R2.fastq.gz"},
           {"sample": "B1", "file1": "b_R1.fastq.gz", "file2": "b_R2.fastq.gz"}]
    check("ITS / COX1 / PacBio: each file gets its own row's name, whatever the order", run(two) == "TRUE|TRUE|B1|A1", run(two))
    check("a file taken out of the table is left out of the run, the others keep their names",
          run(two[:1]) == "FALSE|TRUE|A1", run(two[:1]))
    same = [dict(two[0]), dict(two[1], sample="A1")]
    check("a table naming two files alike is not used", run(same) == "TRUE|TRUE|b|a", run(same))
    for f in ("its", "cox1", "pacbio"):
        s = ROOT / "backend" / "r_scripts" / f"{f}_pipeline.R"
        r = subprocess.run([rs, "-e", f'invisible(parse("{s}"))'], capture_output=True, text=True)
        check(f"{f}_pipeline.R parses and reads the table", r.returncode == 0
              and "manifest_samples(" in s.read_text(), r.stderr[-200:])


def api(tmp: Path):
    try:
        from fastapi.testclient import TestClient
        import main
        import server_auth as SA
    except Exception as e:
        print(f"  --    the API checks are skipped ({e})")
        return
    keep = (main.UPLOAD_DIR, main.RESULTS_DIR, dict(main.jobs), main.save_jobs, SA.gate)
    try:
        SA.gate = lambda *a, **k: "allow"
        main.UPLOAD_DIR, main.RESULTS_DIR, main.save_jobs = tmp / "up", tmp / "res", (lambda: None)
        c = TestClient(main.app)
        jid = "ab12cd34"
        touch(main.UPLOAD_DIR / jid, *[r[k] for r in ROWS for k in ("file1", "file2")])
        out = finished(main.RESULTS_DIR / jid, ["yee-2_S172", "yee-3_S173"])
        (main.UPLOAD_DIR / jid / "sample_manifest.json").write_text(json.dumps(ROWS))     # as the first run left it
        main.jobs.clear()
        main.jobs[jid] = {"job_name": "x", "status": "completed", "marker": "16S", "output_dir": str(out),
                          "params": json.loads(json.dumps(P16))}
        r = c.get(f"/jobs/{jid}/run-names").json()
        check("the dialog gets every sample with its files", [(s["name"], s["now"], len(s["files"])) for s in r["samples"]]
              == [("yee-2_S172", "yee-2_S172", 2), ("yee-3_S173", "yee-3_S173", 2)] and not r["carried"], r)
        r = c.post(f"/jobs/{jid}/run-names", json={"names": {"yee-2_S172": "A2"}})
        check("the new settings come back, and nothing was saved or cleared",
              r.json()["params"]["sampleFileMap"][0]["sample"] == "A2" and out.is_dir()
              and main.jobs[jid]["params"]["sampleFileMap"][0]["sample"] == "yee-2_S172", r.text)
        r = c.post(f"/jobs/{jid}/run-names", json={"names": {"yee-2_S172": "A 2"}})
        check("a bad name is a 400 with the reason", r.status_code == 400 and "letters" in r.json()["error"], r.text)

        # the Inflam case, end to end: Rename samples, then Run again with the same settings
        # (the rename task's steps, called directly: the endpoint itself needs a licence)
        import run_names as RN
        import sample_rename as SR
        inp = main.UPLOAD_DIR / jid

        def rename(names):
            j = main.jobs[jid]
            new, why = RN.follow(j["params"], inp, out, names, bool(j.get("names_synced")))
            rc = SR.main(["--results", str(out), "--names", json.dumps(names), "--upload_dir", str(inp), "--marker", "16S"])
            if rc == 0 and new:
                j["params"], j["names_synced"] = new, True
            return rc, why

        def reads():
            return {x["name"]: x["files"][0][:5] for x in c.get(f"/jobs/{jid}/run-names").json()["samples"]}
        import custom_report as CR

        def raw():
            return {n: CR._find_reads(inp, n, None, out)[0].name[:5] for n in SR.samples_of(out)[0]}
        rc = rename({"yee-2_S172": "Soil2", "yee-3_S173": "Soil3"})
        p = main.jobs[jid]["params"]
        check("Rename samples changes the job's settings too", rc == (0, "") and reads() == {"Soil2": "yee-2", "Soil3": "yee-3"}
              and [r["sampleId"] for r in p["metadata"]] == ["Soil2", "Soil3"], (rc, p))
        check("and the next run is not renamed a second time", not c.get(f"/jobs/{jid}/run-names").json()["carried"])
        rc = rename({"Soil2": "Soil3", "Soil3": "Soil2"})
        check("a swap afterwards ends where it was put, not back again", rc == (0, "")
              and reads() == {"Soil3": "yee-2", "Soil2": "yee-3"}, (rc, reads()))
        check("the report reads the same files under those names", raw() == {"Soil3": "yee-2", "Soil2": "yee-3"}, raw())
        main.jobs[jid].pop("names_synced"); main.jobs[jid]["params"] = json.loads(json.dumps(P16))
        r = c.get(f"/jobs/{jid}/run-names").json()
        check("settings that never followed are caught up from the history, swap included",
              {x["now"]: x["files"][0][:5] for x in r["samples"]} == {"Soil3": "yee-2", "Soil2": "yee-3"}, r)

        main.TASKS[f"{jid}~rename"] = {"job_id": jid, "status": "running", "job_name": "rename samples"}
        r = c.post(f"/jobs/{jid}/reset")
        check("the results are not cleared while a rename is working in them", r.status_code == 409 and out.is_dir(), r.text)
        main.TASKS.pop(f"{jid}~rename")
        n0 = json.dumps(main.jobs[jid], default=str)
        r = c.post(f"/run/{jid}?check=true", json=main.jobs[jid]["params"])
        check("asking whether a run can start changes nothing", json.dumps(main.jobs[jid], default=str) == n0
              and out.is_dir() and main.jobs[jid]["status"] == "completed", r.text)
        c.post(f"/jobs/{jid}/reset")
        again = main.RunParams(**c.get(f"/detail/{jid}").json()["params"])
        check("Run again gets the new names, each with its own reads, even from settings that had not followed",
              not out.exists() and {r["sample"]: r["file1"][:5] for r in again.sampleFileMap}
              == {"Soil3": "yee-2", "Soil2": "yee-3"}, again.sampleFileMap)

        # a run carried on writes the sample table again under the new names
        out.mkdir(parents=True); (out / "rename_history.json").write_text('{"Soil2": "yee-2_S172"}')
        SR.history_settled(out)
        check("after that the old names are not looked for any more", SR.history(out) == {})
        src = (ROOT / "backend" / "main.py").read_text()
        ep = src[src.index("async def jobs_rename("):src.index("def _run_params(")]
        check("the Rename samples task saves the settings only after a rename that finished",
              ep.index("RN.follow(") < ep.index("if rc != 0:") < ep.index('["names_synced"] = follow, True') < ep.index("_submit_task("))
    finally:
        main.UPLOAD_DIR, main.RESULTS_DIR = keep[0], keep[1]
        main.jobs.clear(); main.jobs.update(keep[2])
        main.save_jobs, SA.gate = keep[3:]


def main():
    print("Run again keeps the sample names (simulated jobs)")
    tmp = Path(tempfile.mkdtemp(prefix="run_names_"))
    try:
        units(tmp)
        r_names(tmp)
        api(tmp)
    except Exception:
        traceback.print_exc()
        FAILS.append("test_run_names_fast crashed")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("All run-name checks passed" if not FAILS else f"{len(FAILS)} run-name check(s) failed: {', '.join(FAILS)}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
