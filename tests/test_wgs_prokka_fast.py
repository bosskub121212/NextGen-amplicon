#!/usr/bin/env python3
"""ONT-WGS v2.73: Prokka as the annotation tool beside Bakta (--annotator bakta|prokka|both) and the
TYGS dDDH table caption. Simulated data only — Prokka itself is replaced by a stand-in."""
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


def main():
    print("ONT-WGS: Prokka annotation option (v2.73)")
    tmp = Path(tempfile.mkdtemp(prefix="wgsprk_"))
    try:
        import ont_wgs_pipeline as OW
        asm = tmp / "S1.fasta"
        asm.write_text(">c1\nACGT" * 100 + "\n")
        sdir = tmp / "samples" / "S1"
        sdir.mkdir(parents=True)

        check("locus tag: letters and digits only, short",
              OW._locustag("Unknown_DM273-217R0001") == "UNKNOWNDM273" and OW._locustag("---") == "LOCUS",
              OW._locustag("Unknown_DM273-217R0001"))

        class T:
            path, name = Path("/bin/prokka"), "prokka"

            def env(self):
                return None
        seen = {}

        def fake_run(tool, argv, logf, **kw):
            seen["argv"] = [str(a) for a in argv]
            od = Path(argv[argv.index("--outdir") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "S1.gff").write_text("##gff-version 3\n")
            (od / "S1.gbk").write_text("LOCUS\n")
            (od / "S1.faa").write_text(">p1\nMA\n")
            (od / "S1.ffn").write_text(">g1\nATG\n")
            (od / "S1.txt").write_text("organism: Pseudomonas aeruginosa\ncontigs: 85\nbases: 6598515\n"
                                       "CDS: 6065\nrRNA: 3\ntRNA: 67\ntmRNA: 1\nrepeat_region: 4\n")
            (od / "S1.tsv").write_text("locus_tag\tftype\tgene\tproduct\n"
                                       "L_1\tCDS\t\thypothetical protein\n"
                                       "L_2\tCDS\tgyrA\tDNA gyrase subunit A\n"
                                       "L_3\tCDS\t\thypothetical protein\n")
            return 0
        real_find, real_run = OW.find_tool, OW.run
        OW.find_tool = lambda n: T() if n == "prokka" else None
        OW.run = fake_run
        try:
            pk = OW.run_prokka(asm, sdir, "S1", "Pseudomonas", "Pseudomonas aeruginosa", 4, tmp / "p.log")
        finally:
            OW.find_tool, OW.run = real_find, real_run
        check("prokka: genus / species / kingdom on the command line",
              "--genus" in seen["argv"] and "Pseudomonas" in seen["argv"] and "--usegenus" in seen["argv"]
              and seen["argv"][seen["argv"].index("--species") + 1] == "aeruginosa"
              and seen["argv"][seen["argv"].index("--gcode") + 1] == "11", seen["argv"])
        check("prokka: counts read with Bakta's names",
              pk["summary"].get("CDSs") == "6065" and pk["summary"].get("rRNAs") == "3"
              and pk["summary"].get("tRNAs") == "67" and pk["summary"].get("CRISPR arrays") == "4", pk["summary"])
        check("prokka: hypothetical proteins counted", pk["summary"].get("hypotheticals") == "2", pk["summary"])
        check("prokka: the files the report and genome map read",
              Path(pk["files"]["gff3"]).name == "S1.gff" and Path(pk["files"]["faa"]).name == "S1.faa"
              and Path(pk["files"]["gbff"]).name == "S1.gbk" and pk["tool"] == "Prokka", pk["files"])

        src = (ROOT / "backend" / "ont_wgs_pipeline.py").read_text()
        blk = src[src.index('        ann = getattr(args, "annotator"'):src.index('    # ── 13. read-based taxonomy')]
        check("pipeline: Bakta still the default, Prokka only when asked",
              '"bakta"' in blk and 'ann in ("prokka", "both")' in blk and 'ann in ("bakta", "both")' in blk)
        check("pipeline: Prokka missing falls back to Bakta", 'Prokka did not run' in blk)
        check("pipeline: the report reads the chosen one", 'res["bakta"] = (pk or bk) if ann == "prokka"' in blk)
        check("CLI: --annotator with three values", '"--annotator"' in src and
              'choices=["bakta", "prokka", "both"]' in src)
        check("settings of the run record the choice", '"skip_annotation", "annotator"' in src)

        # reports name the tool that was used
        import wgs_report as WR
        r = {"sample": "S1", "status": "ok", "assembly": {"total_length": 100, "contigs": 1},
             "bakta": {"summary": {"CDSs": "6065", "rRNAs": "3"}, "tool": "Prokka", "dir": "prokka"},
             "annotation_tool": "Prokka", "mlst": {}, "amrfinder": [], "vfdb": [], "plasmidfinder": [],
             "mobsuite": {}, "contigs": []}
        h = WR.section_typing(r) if hasattr(WR, "section_typing") else ""
        if not h:
            h = "".join(x for x in [WR.section_sample(r)] if x)
        check("run report: says Prokka, points at samples/S1/prokka/",
              "Prokka" in h and "samples/S1/prokka/" in h and "Bakta" not in h.split("Genome annotation")[-1][:400],
              h.split("Genome annotation")[-1][:300])
        import wgs_customer_report as WC
        used = set()
        o = WC.s_annotation("S1", r, tmp / "samples" / "S1", tmp / "pkg", used)
        check("customer report: annotated using Prokka", "annotated using Prokka" in o, o[:200])
        check("customer report: cites Prokka, not Bakta", "prokka" in used and "bakta" not in used, used)

        # both: the second tool's counts beside the first
        r2 = dict(r, bakta={"summary": {"CDSs": "6070", "rRNAs": "3"}, "tool": "Bakta", "dir": "bakta"},
                  annotation_tool="Bakta", annotation_second={"tool": "Prokka", "summary": {"CDSs": "6065"}})
        h2 = WR.section_sample(r2)
        a2 = h2.split("Genome annotation")[-1][:600]
        check("run report (both): a column per tool", "6,070" in a2 and "6,065" in a2 and "Prokka" in a2, a2[:300])

        # TYGS dDDH table keeps its caption
        chk = (ROOT / "backend" / "wgs_customer_report.py").read_text()
        check("TYGS dDDH table has a numbered caption", "Table 4.2 Pairwise comparisons" in chk)
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    print(f"\n{'ALL PASSED' if not FAILS else str(len(FAILS)) + ' FAILED: ' + ', '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)
