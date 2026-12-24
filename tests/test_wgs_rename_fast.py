#!/usr/bin/env python3
"""ONT-WGS v2.71: renaming the samples of a finished run (main._wgs_rename_plan) — the new grouping
overrides / sample_manifest.json rows give exactly the names asked. Simulated uploads only."""
import json
import shutil
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:300]}"))
    if not cond:
        FAILS.append(name)


def _plan_fn(ns):
    src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    a = src.index("def _wgs_rename_plan")
    b = src.index("@app.get(\"/wgs/{job_id}/samples\")")
    exec(src[a:b], ns)
    return ns["_wgs_rename_plan"]


def main():
    print("ONT-WGS: rename the samples of a finished run (v2.71)")
    tmp = Path(tempfile.mkdtemp(prefix="wgsren_"))
    try:
        import ont_wgs_pipeline as OW
        # job_in() is main.py's "where are this job's uploads" resolver: a job
        # whose files were moved to a backup drive answers somewhere else. Here
        # every job is on the server, so it is the plain folder.
        ns = {"json": json, "UPLOAD_DIR": tmp, "jobs": {},
              "job_in": lambda jid: tmp / jid}
        plan_of = _plan_fn(ns)
        up = tmp / "J1"
        up.mkdir()
        for n in ("DM273-01", "DM273-02", "DM273-03"):
            (up / f"{n}.fasta").write_text(">c1\nACGT\n")
        ns["jobs"]["J1"] = {"params": {"marker": "ONT-WGS", "wgs_input_type": "assembly", "wgs_sample_names": {}}}

        pl = plan_of("J1", {"DM273-01": "Strain X", "DM273-02": "DM273-02"})
        check("one rename (unchanged names ignored, name cleaned like the upload form)",
              pl.get("pairs") == [("DM273-01", "Strain_X")], pl)
        got = [g["sample"] for g in OW.load_groups(up, pl["params"]["wgs_sample_names"], "assembly")]
        check("grouping the upload again gives the new names", got == pl["expect"] == ["Strain_X", "DM273-02", "DM273-03"],
              (got, pl.get("expect")))
        pl = plan_of("J1", {"DM273-01": "DM273-02", "DM273-02": "DM273-01"})
        got = [g["sample"] for g in OW.load_groups(up, pl["params"]["wgs_sample_names"], "assembly")]
        check("a swap works", got == ["DM273-02", "DM273-01", "DM273-03"], got)
        check("a clash is refused", "two samples" in plan_of("J1", {"DM273-01": "DM273-03"}).get("error", ""))
        check("an unknown sample is refused", "not a sample" in plan_of("J1", {"X9": "Y"}).get("error", ""))
        check("nothing changed is refused", "no name" in plan_of("J1", {"DM273-01": " "}).get("error", ""))
        ns["jobs"]["J1"]["params"]["marker"] = "16S"
        check("only WGS jobs", "only ONT-WGS" in plan_of("J1", {"DM273-01": "A"}).get("error", ""))
        ns["jobs"]["J1"]["params"]["marker"] = "ONT-WGS"
        # renamed before: the earlier override is replaced, not stacked
        ns["jobs"]["J1"]["params"]["wgs_sample_names"] = pl["params"]["wgs_sample_names"]
        pl2 = plan_of("J1", {"DM273-02": "Final_A"})
        got = [g["sample"] for g in OW.load_groups(up, pl2["params"]["wgs_sample_names"], "assembly")]
        check("second rename on top of the first", got == ["Final_A", "DM273-01", "DM273-03"], got)

        # the sample↔file table from the form (sample_manifest.json): its rows are renamed
        up2 = tmp / "J2"
        up2.mkdir()
        for n in ("a.fasta", "b.fasta"):
            (up2 / n).write_text(">c1\nACGT\n")
        (up2 / "sample_manifest.json").write_text(json.dumps([{"sample": "Iso 1", "file1": "a.fasta"},
                                                              {"sample": "Iso2", "file1": "b.fasta"}]))
        ns["jobs"]["J2"] = {"params": {"marker": "ONT-WGS", "wgs_input_type": "assembly", "wgs_sample_names": {}}}
        pl = plan_of("J2", {"Iso_1": "Isolate-1"})
        check("manifest rows renamed", pl.get("manifest") and pl["manifest"][0]["sample"] == "Isolate-1", pl)
        (up2 / "sample_manifest.json").write_text(json.dumps(pl["manifest"]))
        got = [g["sample"] for g in OW.load_groups(up2, {}, "assembly")]
        check("manifest grouping gives the new names", got == pl["expect"] == ["Isolate-1", "Iso2"], got)
        shutil.rmtree(up2)
        check("upload folder gone → refused", "upload folder" in plan_of("J2", {"Iso2": "x"}).get("error", ""))

        # ── in-place rename (wgs_rename.py, v2.71.1) ───────────────────────
        import wgs_rename as WRN
        smp = ["DM273-01", "DM273-010", "Unknown_DM273-02", "DM273-02"]
        pairs, err = WRN.check(smp, {"DM273-01": "Ecoli-A", "DM273-02": "Ecoli-B"})
        check("check: two renames", pairs == [("DM273-01", "Ecoli-A"), ("DM273-02", "Ecoli-B")], (pairs, err))
        check("check: spaces / commas refused", WRN.check(smp, {"DM273-01": "E coli"})[1] != ""
              and WRN.check(smp, {"DM273-01": "A,B"})[1] != "")
        check("check: a short old name refused", WRN.check(["A1", "B"], {"A1": "Zed"})[1] != "")
        check("check: clash refused", "two samples" in WRN.check(smp, {"DM273-01": "DM273-010"})[1])
        sub = WRN.make_sub(pairs, smp, {"DM273-01_S1_L001_R1_001.fastq.gz", "DM273-02.fasta"})
        t = (b'{"sample": "DM273-01", "c": "DM273-01_c1", "x": "DM273-010", "y": "Unknown_DM273-02", '
             b'"in": "DM273-01_S1_L001_R1_001.fastq.gz", "f": "DM273-02.fasta", "s": "DM273-02"}')
        got = json.loads(sub(t))
        check("whole names and contigs renamed; longer names and upload files untouched",
              got == {"sample": "Ecoli-A", "c": "Ecoli-A_c1", "x": "DM273-010", "y": "Unknown_DM273-02",
                      "in": "DM273-01_S1_L001_R1_001.fastq.gz", "f": "DM273-02.fasta", "s": "Ecoli-B"}, got)
        check("newick labels", sub(b"((DM273-01 (this isolate):0.1,DM273-010:0.2):0.1,DM273-02:0.3);")
              == b"((Ecoli-A (this isolate):0.1,DM273-010:0.2):0.1,Ecoli-B:0.3);")
        # a run folder: swap two names, files and folders follow, JSON stays valid
        r = tmp / "run"
        for S in ("S-001", "S-002"):
            d = r / "samples" / S
            (d / "mlst").mkdir(parents=True)
            (d / f"{S}_assembly.fasta").write_text(f">{S}_c1 len=4\nACGT\n")
            (d / "result.json").write_text(json.dumps({"sample": S, "contigs": [{"contig": f"{S}_c1"}]}))
            (d / "mlst" / f"{S}_mlst.tsv").write_text(f"{S}\t8\n")
        (r / "mlst_tree").mkdir()
        (r / "mlst_tree" / "tree.nwk").write_text("(S-001 (ST8):0.1,S-002 (ST9):0.2);")
        (r / "wgs_results.json").write_text(json.dumps([{"sample": "S-001", "status": "ok", "input_file": "S-001.fasta"},
                                                        {"sample": "S-002", "status": "ok"}]))
        (r / "packages").mkdir()
        (r / "packages" / "S-001.zip").write_bytes(b"PK")
        (r / "samples" / "S-001" / "map.png").write_bytes(b"\x89PNG S-001")
        wk = tmp / "work"
        for S in ("S-001", "S-002"):
            (wk / S).mkdir(parents=True)
            (wk / S / "who").write_text(S)
        rc = WRN.main(["--results", str(r), "--work_dir", str(wk), "--names", json.dumps({"S-001": "S-002", "S-002": "S-001"})])
        res = json.loads((r / "wgs_results.json").read_text())
        check("swap: results list", rc == 0 and [x["sample"] for x in res] == ["S-002", "S-001"]
              and res[0]["input_file"] == "S-001.fasta", res)
        a = r / "samples" / "S-002"
        check("swap: folder, file names and contents follow",
              (a / "S-002_assembly.fasta").read_text().startswith(">S-002_c1")
              and json.loads((a / "result.json").read_text())["contigs"][0]["contig"] == "S-002_c1"
              and (a / "mlst" / "S-002_mlst.tsv").read_text().startswith("S-002")
              and (a / "map.png").read_bytes() == b"\x89PNG S-001")
        check("swap: tree relabelled", (r / "mlst_tree" / "tree.nwk").read_text() == "(S-002 (ST8):0.1,S-001 (ST9):0.2);")
        check("swap: old download builds removed", not (r / "packages").exists())
        check("swap: work folders follow", (wk / "S-002" / "who").read_text() == "S-001"
              and (wk / "S-001" / "who").read_text() == "S-002")
        check("no temporary names left", not list(r.rglob("*__rn*")) and not list(wk.glob(".rename_*")))
        rc = WRN.main(["--results", str(r), "--names", json.dumps({"S-001": "bad name"})])
        check("bad name: refused, nothing changed", rc == 2 and (r / "samples" / "S-001").exists())

        src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        ep = src[src.index("async def _wgs_rename("):src.index("class ExtrasRequest")]
        check("endpoint checks the licence before changing anything",
              ep.index("check_license") < ep.index("_wgs_rename_plan") < ep.index("reset_job"))
        check("endpoint keeps the new names in the job before the reset",
              ep.index('jobs[job_id]["params"] = p') < ep.index("reset_job"))
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    print(f"\n{'ALL PASSED' if not FAILS else str(len(FAILS)) + ' FAILED: ' + ', '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)
