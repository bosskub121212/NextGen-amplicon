#!/usr/bin/env python3
"""Rename samples in every pipeline (sample_rename.py, /jobs/{id}/rename, the console panel) —
the name checks, the whole-name substitution, what a run's samples are read from, the redraw and
the CLI. Simulated result folders only (no customer data)."""
from __future__ import annotations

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
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def amplicon_run(d: Path, samples=("S1", "S10"), emu=False):
    """The smallest run that looks like a finished amplicon (or Emu) job."""
    d.mkdir(parents=True, exist_ok=True)
    if emu:                                     # Emu / VSEARCH: the id column first
        (d / "asv_table.csv").write_text("ASV," + ",".join(samples) + "\nASV1," + ",".join("5" for _ in samples) + "\n")
    else:                                       # DADA2 / ITS / COX1 / PacBio: 'sequence' is a column of its own
        (d / "asv_table.csv").write_text(",".join(samples) + ",sequence\n"
                                         + ",".join("5" for _ in samples) + ",ACGT\n")
    (d / ("taxonomy.csv" if emu else "taxonomy_table.csv")).write_text("ASV,Kingdom\nASV1,Bacteria\n")
    (d / "read_tracking.csv").write_text("sample,input\n" + "".join(f"{s},100\n" for s in samples))
    for s in samples:
        (d / "1.QC" / s).mkdir(parents=True, exist_ok=True)
        (d / "1.QC" / s / f"{s}_quality.txt").write_text(f"reads of {s}\n")
    (d / "packages").mkdir(exist_ok=True)
    (d / "packages" / "old.zip").write_bytes(b"PK")
    return d


def main():
    print("Rename samples, every pipeline (simulated runs)")
    tmp = Path(tempfile.mkdtemp(prefix="rename_"))
    try:
        import sample_rename as SR

        # ── the substitution ──────────────────────────────────────────────
        check("whole names only: S1 is not renamed inside S10 or S1A",
              SR.make_sub([("S1", "X")], ["S1", "S10"], set())(b"S1,S10,S1A") == b"X,S10,S1A",
              SR.make_sub([("S1", "X")], ["S1", "S10"], set())(b"S1,S10,S1A"))
        check("a swap A->B B->A is one pass, not two",
              SR.make_sub([("A1x", "B1x"), ("B1x", "A1x")], ["A1x", "B1x"], set())(b"A1x B1x") == b"B1x A1x",
              SR.make_sub([("A1x", "B1x"), ("B1x", "A1x")], ["A1x", "B1x"], set())(b"A1x B1x"))
        check("a protected name that contains a sample name is left alone",
              SR.make_sub([("S1", "X")], ["S1"], {"S1_R1.fastq.gz"})(b"S1_R1.fastq.gz S1") == b"S1_R1.fastq.gz X",
              SR.make_sub([("S1", "X")], ["S1"], {"S1_R1.fastq.gz"})(b"S1_R1.fastq.gz S1"))

        # ── the name check ────────────────────────────────────────────────
        check("a short or all-digit old name is refused", SR.check(["12", "ab"], {"12": "NEW"})[1] != "")
        check("two samples may not end up with one name", SR.check(["S1xx", "S2xx"], {"S1xx": "S2xx"})[1] != "")
        check("a new name with a space, comma or bracket is refused",
              all(SR.check(["S1xx"], {"S1xx": bad})[1] != "" for bad in ("a b", "a,b", "a(b)", "")))
        check("a good rename passes the check",
              SR.check(["S1xx", "S2xx"], {"S1xx": "NEW-1"}) == ([("S1xx", "NEW-1")], ""))

        # ── what a run's samples are read from ────────────────────────────
        amp = amplicon_run(tmp / "amp")
        check("samples_of reads an amplicon run", SR.samples_of(amp) == (["S1", "S10"], "amplicon"),
              SR.samples_of(amp))
        emu = amplicon_run(tmp / "emu", samples=("E1", "E2"), emu=True)
        check("samples_of reads an Emu run", SR.samples_of(emu) == (["E1", "E2"], "emu"), SR.samples_of(emu))
        wgs = tmp / "wgs"
        wgs.mkdir()
        (wgs / "wgs_results.json").write_text(json.dumps([{"sample": "G1"}, {"sample": "G2"}]))
        check("samples_of reads a WGS run", SR.samples_of(wgs) == (["G1", "G2"], "wgs"), SR.samples_of(wgs))
        lp = tmp / "lp"
        lp.mkdir()
        (lp / "longpcr_results.json").write_text(json.dumps({"sets": [{"name": "NP1", "samples": ["L1", "L2"]}]}))
        check("samples_of reads a Long-PCR run", SR.samples_of(lp) == (["L1", "L2"], "longpcr"), SR.samples_of(lp))
        check("samples_of on a folder that is no run", SR.samples_of(tmp / "amp" / "1.QC") == ([], ""))

        # ── the walk over a result tree ───────────────────────────────────
        w = amplicon_run(tmp / "walk", samples=("S1xx", "S10xx"))
        sub = SR.make_sub([("S1xx", "NEW1")], ["S1xx", "S10xx"], set())
        SR.rewrite_files(w, sub, lambda *a: None)
        SR.rename_paths(w, sub)
        txt = (w / "asv_table.csv").read_text()
        check("rewrite + rename: the table, the folder and the file carry the new name; the other sample is intact",
              "NEW1" in txt and "S10xx" in txt and "S1xx," not in txt
              and (w / "1.QC" / "NEW1" / "NEW1_quality.txt").is_file()
              and (w / "1.QC" / "S10xx" / "S10xx_quality.txt").is_file(),
              (txt.splitlines()[0], sorted(p.name for p in (w / "1.QC").iterdir())))
        # ── gzipped tables (PICRUSt2 writes every one of its tables .tsv.gz) ──
        # A renamed 16S run kept the OLD names in its functional-prediction
        # tables, so the pathway heatmap — which is drawn FROM those tables —
        # showed the old names after the redraw, and the rename looked as if it
        # had worked everywhere except there.
        import gzip
        pw = w / "7.Functional_prediction" / "PICRUSt2" / "pathways_out"
        pw.mkdir(parents=True, exist_ok=True)
        gz = pw / "path_abun_unstrat_descrip.tsv.gz"
        with gzip.open(gz, "wt") as f:
            f.write("pathway\tdescription\tS1xx\tS10xx\n1\tx\t1.0\t2.0\n")
        ec = pw.parent / "EC_metagenome_out"
        ec.mkdir(parents=True, exist_ok=True)
        with gzip.open(ec / "pred_metagenome_unstrat.tsv.gz", "wt") as f:
            f.write("function\tS1xx\tS10xx\n")
        SR.rewrite_files(w, sub, lambda *a: None)
        with gzip.open(gz, "rt") as f:
            head = f.readline().strip()
        check("a gzipped table is renamed, and comes back out gzipped",
              head == "pathway\tdescription\tNEW1\tS10xx" and gz.read_bytes()[:2] == b"\x1f\x8b", head)
        with gzip.open(ec / "pred_metagenome_unstrat.tsv.gz", "rt") as f:
            check("every PICRUSt2 table is covered, not just the pathways one",
                  f.readline().strip() == "function\tNEW1\tS10xx")
        check("a gzip that is not a text table is left alone",
              SR._is_text(Path("reads_R1.fastq.gz")) is False
              and SR._is_text(Path("path_abun.tsv.gz")) is True)

        # ── the redraw and the CLI ────────────────────────────────────────
        check("redraw on a run with nothing to draw from does not raise and reports what it did",
              isinstance(SR.redraw(amp, "amplicon", "16S", 2, None, log=lambda *a: None), list))
        check("redraw of a family that has nothing to draw returns nothing",
              SR.redraw(lp, "longpcr", "", 2, None, log=lambda *a: None) == [])
        cli = amplicon_run(tmp / "cli", samples=("S1xx", "S10xx"))
        (cli / "preview.json").write_text("{}")
        rc = SR.main(["--results", str(cli), "--names", '{"S1xx": "NEW1"}', "--threads", "2"])
        txt = (cli / "asv_table.csv").read_text()
        check("the CLI renames a whole amplicon run: tables, file names, cached download and preview cleared",
              rc == 0 and "NEW1" in txt and "S1xx," not in txt and "S10xx" in txt
              and (cli / "1.QC" / "NEW1").is_dir() and not (cli / "packages").exists()
              and not (cli / "preview.json").exists(),
              (rc, txt.splitlines()[0], sorted(p.name for p in cli.iterdir())))
        before = sorted(p.name for p in (cli / "1.QC").iterdir())
        rc2 = SR.main(["--results", str(cli), "--names", '{"NEW1": "a b"}'])
        check("the CLI refuses a bad name and changes nothing",
              rc2 == 2 and sorted(p.name for p in (cli / "1.QC").iterdir()) == before, rc2)
        check("a second rename starts from the names the first one left",
              SR.samples_of(cli)[0] == ["NEW1", "S10xx"], SR.samples_of(cli))
        work = tmp / "work"
        (work / "S1yy").mkdir(parents=True)
        SR.move_work(work, [("S1yy", "NEW2")])
        check("the work folder of a renamed sample follows", (work / "NEW2").is_dir() and not (work / "S1yy").exists())

        # ── the layouts the pipelines really write (v2.78.0 review) ───────
        dada = tmp / "dada"
        dada.mkdir()
        (dada / "asv_table.csv").write_text("S1xx,S2xx,sequence\n5,6,ACGT\n")
        check("samples_of: a DADA2 table keeps every sample and never offers 'sequence' as one",
              SR.samples_of(dada) == (["S1xx", "S2xx"], "amplicon"), SR.samples_of(dada))
        its = tmp / "its"
        its.mkdir()
        (its / "asv_table.csv").write_text("sequence,S1xx,S2xx\nACGT,5,6\n")
        check("samples_of: the ITS layout (sequence first) too",
              SR.samples_of(its) == (["S1xx", "S2xx"], "amplicon"), SR.samples_of(its))
        check("'sequence' can never be renamed", SR.check(["S1xx", "S2xx"], {"sequence": "X"})[1] != "")
        sg = tmp / "sanger"
        sg.mkdir()
        (sg / "sanger_results.json").write_text(json.dumps(
            {"summary": {}, "samples": [{"sample": "SG1"}, {"sample": "SG2"}], "trees": {}}))
        check("samples_of reads a Sanger run", SR.samples_of(sg) == (["SG1", "SG2"], "sanger"), SR.samples_of(sg))
        pg = tmp / "popgen"
        pg.mkdir()
        (pg / "summary.json").write_text(json.dumps({"samples": ["P1", "P2"], "pops": {"a": ["P1"]}, "fst": {}}))
        check("samples_of reads a PopGen run (summary.json with pops)",
              SR.samples_of(pg) == (["P1", "P2"], "popgen"), SR.samples_of(pg))
        lp2 = tmp / "lp2"
        lp2.mkdir()
        (lp2 / "longpcr_results.json").write_text(json.dumps({"sets": [{"samples": ["LP01", "LP02"]},
                                                                       {"samples": ["LP01", "LP03"]}]}))
        check("samples_of: a Long-PCR sample in two sets is offered once, so a rename is not blocked",
              SR.samples_of(lp2)[0] == ["LP01", "LP02", "LP03"]
              and SR.check(SR.samples_of(lp2)[0], {"LP02": "LP09"}) == ([("LP02", "LP09")], ""),
              SR.samples_of(lp2))

        # ── a workbook in the results carries the new names (Long-PCR / Sanger deliverables) ──
        import zipfile
        xl = tmp / "xlsx"
        xl.mkdir()
        (xl / "asv_table.csv").write_text("S1xx,S2xx,sequence\n5,6,ACGT\n")
        with zipfile.ZipFile(xl / "Summary.xlsx", "w") as z:
            z.writestr("xl/sharedStrings.xml", "<sst><si><t>S1xx</t></si><si><t>S10xx</t></si></sst>")
            z.writestr("xl/worksheets/sheet1.xml", "<x>S1xx</x>")
        SR.main(["--results", str(xl), "--names", '{"S1xx": "NEW1"}'])
        with zipfile.ZipFile(xl / "Summary.xlsx") as z:
            ss = z.read("xl/sharedStrings.xml").decode()
        check("a .xlsx in the results is rewritten too (the delivery workbooks of Long-PCR and Sanger)",
              "NEW1" in ss and "S1xx" not in ss and "S10xx" in ss, ss)

        # ── the app runs it as a script, so the test does too ─────────────
        # Everything above imports the module, which runs the whole file before calling main().
        # The app starts a python with the file as a script: then main() runs where it stands, and
        # anything defined below it does not exist yet. That is how "NameError: name 'db_names' is
        # not defined" reached a customer's rename at 5 % with every check here green.
        import subprocess as _sp
        cli = amplicon_run(tmp / "cli", samples=("S1xx", "S2xx"))
        r = _sp.run([sys.executable, str(ROOT / "backend" / "sample_rename.py"),
                     "--results", str(cli), "--names", '{"S1xx": "CLI1"}', "--marker", "16S"],
                    capture_output=True, text=True, timeout=300)
        said = (r.stdout or "") + (r.stderr or "")
        check("sample_rename.py run as a script finishes, as the app runs it",
              r.returncode == 0 and "PROGRESS:100" in said and "NameError" not in said,
              (r.returncode, said[-300:]))
        check("…and it really renamed, run that way",
              "CLI1" in (cli / "asv_table.csv").read_text() and "S1xx" not in (cli / "asv_table.csv").read_text())
        check("nothing is defined after the __main__ block of sample_rename.py or wgs_rename.py",
              all((lambda s: s.rstrip().endswith('sys.exit(_cli())') or s.rstrip().endswith('sys.exit(_cli(main))'))(
                  (ROOT / "backend" / n).read_text(encoding="utf-8"))
                  for n in ("sample_rename.py", "wgs_rename.py")))
        # a reason in the log beats "the rename did not finish"
        r2 = _sp.run([sys.executable, str(ROOT / "backend" / "sample_rename.py"),
                      "--results", str(cli), "--names", '{"nope": "x"}'],
                     capture_output=True, text=True, timeout=120)
        check("a rename that cannot start says why, and says it in the log the console points at",
              r2.returncode != 0 and "ERROR:" in ((r2.stdout or "") + (r2.stderr or "")))

        # ── after a rename the raw reads must still be findable ───────────
        # The upload's own file names are never renamed (a Run again has to find them), so a
        # download that rebuilds the raw-read QC looked the new name up in the upload folder and
        # found nothing: "A2: raw reads not found in the upload folder: no FastQC / fastp".
        rr = amplicon_run(tmp / "rawreads", samples=("yee-2_S178", "yee-3_S179"))
        up = tmp / "rawreads_upload"
        up.mkdir()
        for s in ("yee-2_S178", "yee-3_S179"):
            for mate in ("R1", "R2"):
                (up / f"{s}_{mate}.fastq.gz").write_bytes(b"@r\nACGT\n+\nIIII\n")
        (up / "sample_manifest.json").write_text(json.dumps(
            [{"sample": s, "file1": f"{s}_R1.fastq.gz", "file2": f"{s}_R2.fastq.gz"}
             for s in ("yee-2_S178", "yee-3_S179")]))
        import custom_report as CR
        before = CR._find_reads(up, "yee-2_S178", None, rr)[0]
        SR.main(["--results", str(rr), "--names", '{"yee-2_S178": "A2"}', "--marker", "16S",
                 "--upload_dir", str(up)])
        hist = json.loads((rr / "rename_history.json").read_text())
        check("the rename records what each sample was called when its reads were uploaded",
              hist.get("A2") == "yee-2_S178" and "yee-2_S178" not in hist, hist)
        after = CR._find_reads(up, "A2", None, rr)[0]
        check("the raw reads of a renamed sample are still found (the download's read QC)",
              before is not None and after is not None and after.name == "yee-2_S178_R1.fastq.gz",
              (before, after))
        check("the upload's own file names are left alone, as a Run again needs them",
              (up / "yee-2_S178_R1.fastq.gz").exists() and not list(up.glob("A2*")))
        check("a name that was never a sample of this run finds nothing",
              CR._find_reads(up, "ZZZ", None, rr)[0] is None)
        # a second rename (the in-place rule asks for a name of at least 4 characters as the source)
        SR.main(["--results", str(rr), "--names", '{"yee-3_S179": "Plate2A3"}', "--marker", "16S",
                 "--upload_dir", str(up)])
        SR.main(["--results", str(rr), "--names", '{"Plate2A3": "Plate9Z3"}', "--marker", "16S",
                 "--upload_dir", str(up)])
        hist2 = json.loads((rr / "rename_history.json").read_text())
        check("a second rename keeps the trail back to the upload, and the first name is not kept twice",
              hist2.get("Plate9Z3") == "yee-3_S179" and "Plate2A3" not in hist2
              and hist2.get("A2") == "yee-2_S178"
              and CR._find_reads(up, "Plate9Z3", None, rr)[0] is not None, hist2)
        check("the rename's own bookkeeping is not rewritten by a later rename",
              "yee-3_S179" in (rr / "rename_history.json").read_text())
        # a run renamed before v2.84.2 has no history file, only the note the rename left
        old = amplicon_run(tmp / "oldrename", samples=("A9",))
        (old / "rename_notes.json").write_text(json.dumps({"renamed": [{"from": "yee-9_S9", "to": "A9"}]}))
        (up / "yee-9_S9_R1.fastq.gz").write_bytes(b"@r\nACGT\n+\nIIII\n")
        man = json.loads((up / "sample_manifest.json").read_text())
        man.append({"sample": "yee-9_S9", "file1": "yee-9_S9_R1.fastq.gz"})
        (up / "sample_manifest.json").write_text(json.dumps(man))
        check("a job renamed by an older version is rescued by the note it did leave",
              CR._find_reads(up, "A9", None, old)[0] is not None)

        # ── a rename that dies half-way leaves nothing hidden ─────────────
        half = amplicon_run(tmp / "half", samples=("S1xx", "S2xx"))
        (half / "1.QC" / ".__rn0__LEFTOVER").mkdir()
        SR.main(["--results", str(half), "--names", '{"S2xx": "NEW2"}'])
        check("a leftover .__rn entry from a killed rename is put back, not left hidden from the downloads",
              not list(half.rglob(".__rn*")) and (half / "1.QC" / "LEFTOVER").is_dir(),
              sorted(p.name for p in (half / "1.QC").iterdir()))

        # ── replot.R is called the way the app calls it, and the panel is honest ──
        sr_src = (ROOT / "backend" / "sample_rename.py").read_text(encoding="utf-8")
        check("replot.R is gated on the file the app really writes and called with its own flags",
              "custom_colors.json" in sr_src and '"--colorsFile"' in sr_src and '"--output",' in sr_src
              and "chart_colors.json" not in sr_src)
        check("the marker and the database are protected, and the run's own file list is passed",
              '"marker"' in sr_src and "db_names" in sr_src and "protected_names(out, " in sr_src
              and "results_list" in sr_src)
        pdfrun = amplicon_run(tmp / "pdfs", samples=("S1xx", "S2xx"))
        (pdfrun / "alpha_diversity.pdf").write_bytes(b"%PDF-1.4 S1xx")
        out_lines = []
        SR.main(["--results", str(pdfrun), "--names", '{"S1xx": "NEW9"}'])
        _pdf_note = json.loads((pdfrun / "rename_notes.json").read_text()).get("not_redrawn", [])
        check("a PDF that cannot be rewritten is reported, not silently left wrong",
              (pdfrun / "rename_notes.json").is_file()
              and any(("alpha_diversity.pdf" in x) or ("PDF figure" in x)
                      for x in _pdf_note),
              _pdf_note)

        # ── a swap on disk (Review Focus 1) ───────────────────────────────
        sw = amplicon_run(tmp / "swap", samples=("AAA1", "BBB1"))
        (sw / "1.QC" / "AAA1" / "AAA1_quality.txt").write_text("marker one, sample AAA1\n")
        (sw / "1.QC" / "BBB1" / "BBB1_quality.txt").write_text("marker two, sample BBB1\n")
        rcs = SR.main(["--results", str(sw), "--names", '{"AAA1": "BBB1", "BBB1": "AAA1"}'])
        head = (sw / "asv_table.csv").read_text().splitlines()[0]
        check("a swap A<->B on disk: each sample's own file moves to the other name, nothing is lost or hidden",
              rcs == 0 and head.startswith("BBB1,AAA1")
              and (sw / "1.QC" / "BBB1" / "BBB1_quality.txt").read_text().startswith("marker one")
              and (sw / "1.QC" / "AAA1" / "AAA1_quality.txt").read_text().startswith("marker two")
              and not list(sw.rglob(".__rn*")),
              (head, [(p.name, p.read_text()[:12]) for p in sorted((sw / "1.QC").rglob("*.txt"))]))

        # ── the names inside the pictures (v2.78.1) ───────────────────────
        import subprocess
        import importlib.util
        have_svg = importlib.util.find_spec("cairosvg") is not None
        have_pdf = importlib.util.find_spec("pikepdf") is not None
        pic = amplicon_run(tmp / "pic", samples=("yee-2_S178", "yee-3_S179"))
        rs = shutil.which("Rscript")
        if rs:
            (tmp / "mk.R").write_text(
                'pdf("%s", width=6, height=4)\n' % (pic / "read_tracking_plot.pdf")
                + 'barplot(c(5,8), names.arg=c("yee-2_S178","yee-3_S179"), las=2)\n'
                + 'title("reads per sample yee-2_S178")\ndev.off()\n')
            subprocess.run([rs, str(tmp / "mk.R")], capture_output=True, timeout=120)
        (pic / "tree.svg").write_text('<svg xmlns="http://www.w3.org/2000/svg" width="80" height="20">'
                                      '<text x="2" y="14">yee-2_S178</text></svg>')
        (pic / "tree.png").write_bytes(b"\x89PNG old")
        (pic / "photo.png").write_bytes(b"\x89PNG scan")
        rcp = SR.main(["--results", str(pic), "--names", '{"yee-2_S178": "Patient-01"}'])
        notes = json.loads((pic / "rename_notes.json").read_text())
        check("a picture drawn from an SVG is drawn again, so its PNG carries the new name"
              + ("" if have_svg else " (cairosvg is not installed here: only the SVG itself is checked)"),
              (pic / "tree.svg").read_text().count("Patient-01") == 1
              and (not have_svg or (pic / "tree.png").read_bytes() != b"\x89PNG old"),
              notes.get("pictures_fixed"))
        if rs and have_pdf and (pic / "read_tracking_plot.pdf").is_file():
            import pikepdf
            txt = b""
            with pikepdf.open(pic / "read_tracking_plot.pdf") as pdf:
                for ins in pikepdf.parse_content_stream(pdf.pages[0]):
                    if str(ins.operator) in ("Tj", "TJ"):
                        for x in (ins.operands[0] if str(ins.operator) == "TJ" else ins.operands):
                            if isinstance(x, pikepdf.String):
                                txt += bytes(x)
            check("the sample name inside a PDF figure is rewritten, the other sample is left alone",
                  b"Patient-01" in txt and b"yee-2_S178" not in txt and b"yee-3_S179" in txt, txt[:160])
        else:
            check("PDF figure check skipped (no Rscript or no pikepdf here)", True)
        check("a picture with no source is reported, not silently left wrong",
              any("photo.png" in str(x) for x in notes["not_redrawn"]), notes["not_redrawn"])
        check("the run keeps a note of what now carries the new name",
              isinstance(notes.get("pictures_fixed"), list), notes.keys())

        # ── the endpoint (source checks: the repo tests main.py's routes this way) ──
        src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        check("GET and POST /jobs/{id}/rename exist, and the WGS route is still there",
              '@app.get("/jobs/{job_id}/rename")' in src and '@app.post("/jobs/{job_id}/rename")' in src
              and '@app.post("/wgs/{job_id}/rename")' in src)
        ep = src[src.index("async def jobs_rename("):][:4500]
        check("the endpoint checks the licence, that the job is finished and that nothing else runs on it, "
              "before it starts anything",
              ep.index("check_license") < ep.index("_rename_guard(") < ep.index("_submit_task")
              and "sample_rename.py" in src)
        g = src[src.index("def _rename_guard("):src.index("def _rename_guard(") + 2500]
        check("the guard answers 404 for a job that is not a finished run, 409 while it is busy",
              "status_code=404" in g and "status_code=409" in g and '"queued", "running"' in g)
        check("the metadata file comes from the job (not from params, where it never is) and falls back to "
              "metadata.csv in the results",
              'job.get("metadata_path")' in ep and 'out / "metadata.csv"' in ep)
        check("the work folder of the family is passed, so a later Resume finds the renamed samples",
              "_lpcr_work" in ep and "_popgen_work" in ep and '"--work_dir"' in ep)
        check("the rename takes the zip-build lock, so it cannot race Download results",
              "_ZIP_LOCKS" in ep)
        check("a WGS job still goes through wgs_rename.py (the genome maps and Re-analyse)",
              "_wgs_relabel(" in src and 'family == "wgs"' in src)

        # ── the console ───────────────────────────────────────────────────
        fe = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("the console has one shared rename panel and posts to the generic route",
              "function renameBox(" in fe and '"/jobs/" + enc + "/rename"' in fe and 'data-rn="' in fe)
        check("every finished job (not only WGS) offers the button",
              fe.count('id="rnBtn"') >= 1 and "renameBox(jid" in fe and 'id="rnBox"' in fe)
        check("closing the panel with the button stops the poll, so it cannot reload the page later",
              fe.count("box._rnPoll") >= 3 and fe.count("box._wgPoll") >= 3)
        check("the panel says the names inside the pictures change too, and that what cannot be fixed is listed",
              "inside the picture" in fe and "drawn again" in fe and "Run again" in fe)
        check("the WGS page keeps its own two-button panel",
              "wgsRenameBox(" in fe and "Rename and re-analyse" in fe)
        check("the panel says what Rename only does and which characters are allowed",
              "nothing is analysed again" in fe and "Then build <b>Download results</b> again" in fe)

    except Exception:
        traceback.print_exc()
        FAILS.append("exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    print(("FAILED: " + ", ".join(FAILS)) if FAILS else "All rename checks passed")
    sys.exit(1 if FAILS else 0)
