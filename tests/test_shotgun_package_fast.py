#!/usr/bin/env python3
"""A shotgun result is laid out as one (shotgun_package.py): Download results and the result page.

The BI team got a shotgun run in the amplicon layout: no Kraken 2 / Bracken output, no resistance genes, no
function, no genomes, and 22 million reads becoming 1.3 million with no step in between. Simulated run."""
from __future__ import annotations

import csv
import gzip
import json
import shutil
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "backend"), str(ROOT / "tests")]
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:500]}"))
    if not cond:
        FAILS.append(name)


def make(d):
    import test_fast as TFA
    shutil.rmtree(d,ignore_errors=True); TFA.make_result(d,"shotgun")
    sm=json.loads((d/"summary.json").read_text())
    sm["amr"]={"db_version":"2026","min_identity":90,"min_breadth":60,"gene_families":2,"amr_families":2}
    sm["mags"]={"assembler":"MEGAHIT","binner":"MetaBAT 2","checkm2":True,"min_contig":1500,"n_bins":2,"samples":{s:{"assembly":{"contigs":10,"bp":1000000,"n50":5000,"longest":20000},"notes":[],"bins":1} for s in ("s1","s2")}}
    sm["func"]={"samples":["s1","s2","s3"],"failed":[],"n_pathways":2}
    (d/"summary.json").write_text(json.dumps(sm))
    TFA.write_csv(d/"amr_genes.csv",["sample","gene","family_id","type","class","subclass","product","reads","breadth","identity","rpkm","host_taxon","allele"],
      [["s1","blaTEM","f1","AMR","BETA-LACTAM","","TEM",10,90,99,5.5,"Escherichia coli","blaTEM-1"],["s2","tetM","f2","AMR","TETRACYCLINE","","TetM",4,80,98,2.5,"","" ]])
    TFA.write_csv(d/"amr_rpkm.csv",["gene","family_id","type","class","s1","s2","s3"],[["blaTEM","f1","AMR","BETA-LACTAM",5.5,0,0],["tetM","f2","AMR","TETRACYCLINE",0,2.5,0]])
    TFA.write_csv(d/"mags_summary.csv",["sample","bin","quality","completeness","contamination","size_bp","contigs","n50","mean_depth","kraken2_taxon","amr_genes"],
      [["s1","s1.bin1","High",95,1,4000000,30,90000,20,"Escherichia coli","blaTEM"],["s2","s2.bin1","Medium",70,3,2000000,80,30000,12,"Bacillus subtilis",""]])
    TFA.write_csv(d/"mags_amr.csv",["sample","bin","contig","gene","type"],[["s1","s1.bin1","c1","blaTEM","AMR"],["s2","","c9","tetM","AMR"]])
    for s in ("s1","s2"):
        (d/"mags"/s).mkdir(parents=True); (d/"mags"/s/f"{s}.bin1.fa.gz").write_bytes(gzip.compress(b">c\nACGT\n"))
    (d/"mags"/"mags_info.json").write_text("{}")
    f=d/"func"; f.mkdir()
    (f/"pathways_unstratified.tsv").write_text("# Pathway\ts1\ts2\ts3\nPWY-1: glycolysis\t10\t20\t30\nPWY-2: other\t1\t2\t3\nPWY-9: only in three\t0\t0\t900\n")
    (f/"pathways.tsv").write_text("# Pathway\ts1\ts2\ts3\nPWY-1: glycolysis\t10\t20\t30\n")
    (f/"ko_unstratified.tsv").write_text("# Gene Family\ts1\ts2\ts3\nK00001: adh\t10\t20\t30\n")
    TFA.write_csv(f/"func_qc.csv",["sample","status"],[[s,"ok"] for s in ("s1","s2","s3")])
    TFA.write_csv(f/"panels.csv",["sample","panel","group","gene","cpm"],[["s1","gut","SCFA","butA",3],["s2","gut","SCFA","butA",4]])
    TFA.write_csv(f/"panels_taxa.csv",["sample","panel","gene","taxon","cpm"],[["s1","gut","butA","X",3]])
    for s in ("s1","s2","s3"):
        (f/s).mkdir(); (f/s/f"{s}_metaphlan.tsv").write_text("#mpa_vJun23\n#/home/lab/envs/bin/metaphlan /home/lab/x.fq\nk__Bacteria\t2\t100\n"); (f/s/"run.log").write_text("/home/x")
        w=d/"shotgun"/s; w.mkdir(parents=True)
        (w/"kraken2.report").write_text("  8.00\t10\t10\tU\t0\tunclassified\n")
        (w/"bracken_species.tsv").write_text("name\ttaxonomy_id\n"); (w/"bracken_species.report").write_text("x\n")
        cmd=f"fastp -i /home/lab/up/{s}.fq -j {w}/fastp.json"
        (w/"fastp.html").write_text(f"<html><div id='footer'><p>{cmd}</p>"); (w/"fastp.json").write_text(json.dumps({"summary":{"x":1},"command":cmd}))
        for m in "12": (w/f"qc_R{m}.fastq.gz").write_bytes(gzip.compress(b"@r\nACGT\n+\nIIII\n"))
        (w/"amr.paf").write_text("big")
    return d

def files(root: Path) -> set:
    return {str(p.relative_to(root)) for p in root.rglob("*") if p.is_file()}


def rows(p: Path) -> list:
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def run(tmp: Path):
    import amp_combined as AC
    import result_preview as RP
    d = make(tmp / "run")
    seen = []
    import qc_tools as Q
    keep = (Q.nanoplot, Q.fastqc, Q.fastp_check)
    Q.nanoplot = lambda *a, **k: seen.append("nanoplot") or True
    Q.fastqc = lambda *a, **k: seen.append("fastqc") or {}
    Q.fastp_check = lambda *a, **k: seen.append("fastp") or {}
    up = tmp / "up"; up.mkdir()
    for s in ("s1", "s2", "s3"):
        for m in "12":
            (up / f"{s}_R{m}.fastq.gz").write_bytes(gzip.compress(b"@r\nACGT\n+\nIIII\n"))
    try:
        m = AC.build_combined(d, up, None, tmp / "out", "SG", include_reads=False, formats=("html",), job_label="SG",
                              tools={"NanoPlot": "x", "fastqc": "x", "fastp": "x"})
    finally:
        Q.nanoplot, Q.fastqc, Q.fastp_check = keep
    root = Path(m["dir"]); F = files(root)
    tops = sorted(p.name for p in root.iterdir() if p.is_dir())
    check("the folders are a shotgun result's", tops == ["1.QC", "2.Read_processing", "3.Kraken2_Bracken", "4.Species_table",
          "5.Taxonomy_Identification", "6.Diversity", "7.Resistome", "8.Functional_profile", "9.MAGs"], tops)
    check("each sample's Kraken 2 and Bracken reports are in it",
          all(f"3.Kraken2_Bracken/{s}/{f}" in F for s in ("s1", "s2", "s3")
              for f in ("kraken2.report", "bracken_species.tsv", "bracken_species.report")), F)
    check("resistance genes, function and genomes are in it", {"7.Resistome/amr_genes.csv", "7.Resistome/amr_rpkm.csv",
          "8.Functional_profile/pathways.tsv", "9.MAGs/mags_summary.csv", "9.MAGs/genomes/s1/s1.bin1.fa.gz"} <= F, F)
    check("nothing in it is named after ASVs, primers or a taxa table of an amplicon",
          not [f for f in F if any(x in f.lower() for x in ("asv", "cutadapt", "taxa_table", "picrust", "2.filter"))], F)
    t = rows(root / "2.Read_processing" / "read_tracking_summary.csv")[0]
    check("the reads are followed through QC, host and classification", t["After_QC"] == "190" and t["Classified_Kraken2"] == "170"
          and t["Unclassified_Kraken2"] == "15" and t["QC_passed_%"] == "95.0" and t["Species_reads"] == "100", t)
    check("Illumina reads get FastQC, not NanoPlot, and the run's own fastp report is used",
          set(seen) == {"fastqc"} and "1.QC/s1/fastp/fastp.html" in F, seen)
    check("no reads go in unless asked", not [f for f in F if "clean_reads" in f])
    c = rows(root / "4.Species_table" / "Species_count_table_named.csv")[0]
    check("a row is a species with its NCBI taxid", c["ID"] == "SP001" and c["NCBI_tax_id"].isdigit(), c)
    html = next(root.glob("Report_SG_Illumina_shotgun_report.html")).read_text()
    check("the report cites the package's own files", "4.Species_table/Species_count_table_named.csv" in html
          and "3.Kraken2_Bracken" in html and "asv_table.csv" not in html and ">func/" not in html)

    (d / "r_tables").mkdir(exist_ok=True)
    (d / "r_tables" / "maaslin3_results.csv").write_text("feature,metadata,value,coef,qval_individual,model\nGenus9,group,OtherLab,2,0.001,abundance\n")
    m = AC.build_combined(d, up, ["s1"], tmp / "out1", "s1", include_reads=True, formats=("html",), job_label="s1", read_qc=False)
    root = Path(m["dir"]); F = files(root)
    import re
    text = "".join(p.read_text(errors="replace") for p in root.rglob("*") if p.suffix in (".csv", ".tsv", ".html", ".svg"))
    check("a result of one sample holds nothing of the others (genes, genomes, function, report)",
          not re.findall(r"tetM|Bacillus subtilis|only in three|OtherLab|\b(?:s2|s3)\b", text)
          and not [f for f in F if "s2" in f or "s3" in f],
          re.findall(r".{30}(?:tetM|Bacillus subtilis|only in three|OtherLab|\b(?:s2|s3)\b).{10}", text)[:5])
    check("no path of the server is in it", "/home/lab" not in text and str(d) not in text
          and not [p for p in root.rglob("fastp.*") if "/home/lab" in p.read_text() or str(d) in p.read_text()])
    check("and the run's own files are as they were", "/home/lab" in (d / "shotgun" / "s1" / "fastp.html").read_text())
    dm = rows(root / "5.Taxonomy_Identification" / "csv" / "Domain_read_counts_per_sample.csv")
    c1 = rows(root / "4.Species_table" / "Species_count_table_named.csv")[0]
    check("the domain is named", dm == [{"Domain": "Bacteria", "s1": "100"}] and c1["Domain"] == "Bacteria", (dm, c1))
    check("the clean reads go in when asked", "2.Read_processing/s1/clean_reads/qc_R1.fastq.gz" in F, F)
    hd = d / "shotgun" / "s1" / "host_removed"; hd.mkdir()
    for i in "12":
        (hd / f"qc_R{i}.clean_{i}.fastq.gz").write_bytes(b"x")
    import shotgun_package as SG
    check("with host removal on, the clean reads are the host-free ones",
          [p.name for p in SG.clean_reads(d, "s1")] == ["qc_R1.clean_1.fastq.gz", "qc_R2.clean_2.fastq.gz"])

    # two names that are one once made safe for a file: neither may replace the other, in the result or the run
    import test_fast as TFA
    two = make(tmp / "two")
    for f in list(two.rglob("*.csv")) + list(two.rglob("*.tsv")):
        f.write_text(f.read_text().replace("s1", "FS 04").replace("s2", "FS_04"))
    for a, b_ in (("s1", "FS 04"), ("s2", "FS_04")):
        (two / "shotgun" / a).rename(two / "shotgun" / b_)
        (two / "shotgun" / b_ / "kraken2.report").write_text(f"report of {b_}")
    m = AC.build_combined(two, None, None, tmp / "out2", "T", include_reads=False, formats=(), job_label="T", read_qc=False)
    got = sorted(p.read_text() for p in (Path(m["dir"]) / "3.Kraken2_Bracken").glob("FS*/kraken2.report"))
    check("two samples whose names make one file name keep a folder each", got == ["report of FS 04", "report of FS_04"], got)
    check("and the run's own files are not written over", (two / "shotgun" / "FS 04" / "kraken2.report").read_text() == "report of FS 04")
    import report_builder as RB
    ab = tmp / "ab"; TFA.make_result(ab, "dada2")
    for f in ab.glob("*.csv"):
        f.write_text(f.read_text().replace("s1", "A-1").replace("s2", "A1"))
    r = RB.Run(ab, RB.KITOME, "x", samples=["A-1"])
    check("a report of A-1 does not hold A1", r.samples == ["A-1"] and [next(iter(t.values())) for t in r.tracking] == ["A-1"],
          (r.samples, r.tracking))

    # a result built in the old layout is not handed out again
    try:
        import main as M
        bd = d / "packages" / "build_1"; bd.mkdir(parents=True)
        (bd / "manifest.json").write_text(json.dumps({"files": [{"name": "x.zip"}]}))
        old = M._pkg_latest(d)
        (bd / "manifest.json").write_text(json.dumps({"files": [{"name": "x.zip"}], "layout": 2}))
        check("a zip built in the old layout counts as not built", old == (None, None) and M._pkg_latest(d)[1]["layout"] == 2, old)
    except ImportError as e:
        print(f"  --    the app cannot be imported here ({e})")
    pf = d / "func" / "pathways_unstratified.tsv"; good = pf.read_text()
    pf.write_text(good + "PWY-3: x\tNA\t1\t1\n")
    b = RP.build(d, use_cache=False)
    check("a table that cannot be read costs its own section only", len(b["sections"]) == 9
          and "Not available" in json.dumps([s for s in b["sections"] if s["key"].startswith("8.")]))
    pf.write_text(good)

    b = RP.build(d, use_cache=False)
    k = [s["key"] for s in b["sections"]]
    check("the result page has the same nine parts", k == tops, k)
    check("and calls none of them denoising", "denois" not in json.dumps(b).lower())

    # the run the question was about: QC passed, Kraken 2 placed 8 %
    sm = json.loads((d / "summary.json").read_text()); sm["kraken_db_name"] = "k2_pluspf_16_GB_20261022"
    for x in ("amr", "func", "mags"):
        sm.pop(x)
    (d / "summary.json").write_text(json.dumps(sm))
    for f in ("amr_genes.csv", "amr_rpkm.csv", "mags_summary.csv", "mags_amr.csv"):
        (d / f).unlink()
    shutil.rmtree(d / "func"); shutil.rmtree(d / "mags")
    (d / "read_tracking.csv").write_text("sample,input,after_qc,host_removed,classified,unclassified,host_classified,"
        "below_min_abundance,final\n" + "".join(f"{s},22000000,21400000,,1750000,19650000,0,1000,1300000\n" for s in ("s1", "s2", "s3")))
    b = RP.build(d, use_cache=False)
    st = next(s for s in b["sections"] if s["key"] == "2.Read_processing")
    note = " ".join(i.get("text", "") for i in st["items"])
    check("the page says the reads were not lost at QC, and what to change", "QC passed 97%" in st["summary"]
          and "not lost at QC" in note and "capped to 16 GB" in note and "Host removal was switched off" in note and "<" not in note, (st["summary"], note))
    check("parts the run did not make are not shown", [s["key"] for s in b["sections"]][-1] == "6.Diversity")


def main():
    print("A shotgun result is laid out as one (simulated run)")
    tmp = Path(tempfile.mkdtemp(prefix="sg_pkg_"))
    try:
        run(tmp)
    except Exception:
        traceback.print_exc()
        FAILS.append("test_shotgun_package_fast crashed")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("All shotgun-package checks passed" if not FAILS else f"{len(FAILS)} failed: {', '.join(FAILS)}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
