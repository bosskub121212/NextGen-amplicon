#!/usr/bin/env python3
"""Bacterial WGS v1.3: Nanopore, PacBio HiFi / CLR, Illumina and hybrid (long + short) input —
read-type detection, grouping, fastp parsing, reports, wiring. No bioinformatics tools needed."""
import gzip
import json
import re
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


def fq(path: Path, names, length: int, q: str = "I"):
    with gzip.open(path, "wt") as fh:
        for i, n in enumerate(names):
            fh.write(f"@{n}\n{'ACGT' * (length // 4)}\n+\n{q * (length // 4 * 4)}\n")


def main():
    print("Bacterial WGS: Nanopore / PacBio / Illumina / hybrid input")
    tmp = Path(tempfile.mkdtemp(prefix="wgsr_"))
    try:
        import ont_wgs_pipeline as OW
        import wgs_report as WR
        import wgs_customer_report as WC
        import readtax as RT

        # ── read-type detection from the reads themselves ─────────────────
        fq(tmp / "ill_R1.fastq.gz", [f"A00123:8:HXXX:1:1101:{i}:1000 1:N:0:ACGT" for i in range(50)], 148)
        fq(tmp / "ont.fastq.gz", [f"3f2a-{i} runid=x ch=1" for i in range(20)], 8000, "5")
        fq(tmp / "hifi.fastq.gz", [f"m64011_190830_220126/{i}/ccs" for i in range(20)], 12000, "~")
        fq(tmp / "clr.fastq.gz", [f"m54006_170101_010101/{i}/0_9000" for i in range(20)], 9000, "!")
        fq(tmp / "short_noname.fastq.gz", [f"read{i}" for i in range(50)], 100)
        kinds = {p: OW.read_kind(tmp / p) for p in ("ill_R1.fastq.gz", "ont.fastq.gz", "hifi.fastq.gz",
                                                    "clr.fastq.gz", "short_noname.fastq.gz")}
        check("read type: Illumina / Nanopore / PacBio HiFi / PacBio CLR / any short reads",
              kinds == {"ill_R1.fastq.gz": "short", "ont.fastq.gz": "ont", "hifi.fastq.gz": "pacbio-hifi",
                        "clr.fastq.gz": "pacbio-clr", "short_noname.fastq.gz": "short"}, kinds)
        check("unreadable file: Illumina R1/R2 name -> short, else long",
              OW.read_kind(tmp / "gone_R2_001.fastq.gz") == "short" and OW.read_kind(tmp / "gone.fastq.gz") == "ont")

        # ── grouping: mates, lanes, hybrids ───────────────────────────────
        files = ["BV/BV.fastq.gz", "BV/BV_S1_L001_R1_001.fastq.gz", "BV/BV_S1_L001_R2_001.fastq.gz",
                 "BV/BV_S1_L002_R1_001.fastq.gz", "BV/BV_S1_L002_R2_001.fastq.gz",
                 "GM/GM_1.fq.gz", "GM/GM_2.fq.gz",
                 "barcode03/FAX12345_pass_barcode03_abcd_0.fastq.gz",
                 "barcode03/FAX12345_pass_barcode03_abcd_1.fastq.gz", "X_R1.fastq.gz", "X_R2.fastq.gz"]
        folders = {f: f.rsplit("/", 1)[0] if "/" in f else "" for f in files}
        kd = {f: "ont" if f in ("BV/BV.fastq.gz",) or "barcode03" in f else "short" for f in files}
        g = {x["sample"]: x for x in OW.group_reads(files, folders, {}, kd)}
        check("long + Illumina in one sample folder = hybrid; lanes kept as one library",
              g["BV"]["mode"] == "hybrid" and g["BV"]["files"] == ["BV/BV.fastq.gz"]
              and len(g["BV"]["short"]["r1"]) == 2 and len(g["BV"]["short"]["r2"]) == 2, g.get("BV"))
        check("Illumina _1/_2 mates paired; Nanopore chunks merged; names",
              g["GM"]["mode"] == "short" and g["GM"]["short"]["r1"] == ["GM/GM_1.fq.gz"]
              and g["barcode03"]["mode"] == "long" and len(g["barcode03"]["files"]) == 2
              and g["X"]["mode"] == "short", sorted(g))
        check("labels", OW.group_summary(g["BV"]) == "ONT + Illumina PE (hybrid)"
              and OW.group_summary(g["GM"]) == "Illumina PE", OW.group_summary(g["BV"]))
        key = g["barcode03"]["key"]
        g2 = {x["sample"]: x for x in OW.group_reads(files, folders, {key: "X"}, kd)}
        check("renaming a long-read row like an Illumina row pairs them (hybrid)",
              "barcode03" not in g2 and g2["X"]["mode"] == "hybrid" and len(g2) == 3, sorted(g2))
        g3 = {x["sample"]: x for x in OW.group_reads(files, folders, {g["BV"]["key"]: "BV-renamed"}, kd)}
        check("renaming a hybrid row keeps its long and short reads together",
              g3.get("BV-renamed", {}).get("mode") == "hybrid" and "BV" not in g3, sorted(g3))
        unp = OW.group_short(["Y_R1.fastq.gz", "Y_R1b.fastq.gz"], {})
        check("unmatched mates -> unpaired library", all(not x["short"]["r1"] for x in unp))

        # manifest from the UI: file1 / file2
        inp = tmp / "in"
        inp.mkdir()
        fq(inp / "a_R1.fastq.gz", [f"A00123:8:H:1:1:{i}:1" for i in range(30)], 148)
        fq(inp / "a_R2.fastq.gz", [f"A00123:8:H:1:1:{i}:1" for i in range(30)], 148)
        fq(inp / "a_ont.fastq.gz", [f"u{i} runid=x" for i in range(10)], 6000, "5")
        (inp / "sample_manifest.json").write_text(json.dumps(
            [{"sample": "A", "file1": "a_R1.fastq.gz", "file2": "a_R2.fastq.gz"},
             {"sample": "A", "file1": "a_ont.fastq.gz"}]))
        lg = OW.load_groups(inp, {}, "reads")
        check("manifest: file1/file2 Illumina pair + ONT under one name = hybrid",
              len(lg) == 1 and lg[0]["mode"] == "hybrid" and lg[0]["short"]["r2"] == ["a_R2.fastq.gz"], lg)
        (inp / "sample_manifest.json").unlink()
        lg = OW.load_groups(inp, {}, "auto")
        check("auto grouping from the files (sniffed)", len(lg) == 2 and {x["mode"] for x in lg} == {"short", "long"},
              [(x["sample"], x["mode"]) for x in lg])

        # ── fastp summary ─────────────────────────────────────────────────
        js = tmp / "fastp.json"
        js.write_text(json.dumps({"summary": {
            "before_filtering": {"total_reads": 1000, "total_bases": 150000, "q20_rate": 0.97, "q30_rate": 0.92,
                                 "read1_mean_length": 150, "read2_mean_length": 150, "gc_content": 0.45},
            "after_filtering": {"total_reads": 980, "total_bases": 140000, "q20_rate": 0.99, "q30_rate": 0.95,
                                "read1_mean_length": 143, "read2_mean_length": 142, "gc_content": 0.45}},
            "duplication": {"rate": 0.021}, "insert_size": {"peak": 312},
            "filtering_result": {"low_quality_reads": 12, "too_short_reads": 8}}))
        q = OW.parse_fastp(js)
        check("fastp JSON -> reads, Q30 %, insert peak",
              q["before"]["reads"] == 1000 and q["after"]["q30"] == 95.0 and q["insert_peak"] == 312
              and q["after"]["mean_len"] == 142.5, q)

        # ── reports ───────────────────────────────────────────────────────
        base = {"status": "ok", "identification": {"species": "Bacillus velezensis"},
                "assembly": {"total_length": 4_000_000, "contigs": 1, "circular": 1, "n50": 4_000_000,
                             "gc": 46, "polish": "medaka (x) + Polypolish + Pypolca (short reads)",
                             "chromosome_closed": True},
                "contigs": [], "short_qc": q, "short_paired": True, "short_files": ["a", "b"]}
        hy = dict(base, sample="H", seq_mode="hybrid", long_kind="ont", seq_label="ONT + Illumina PE (hybrid)",
                  flye_mode="nano-hq", short_polish="Polypolish + Pypolca",
                  reads_raw={"reads": 10, "bases": 80000, "len_bins": [0], "len_hist_bp": [0], "gc_peaks": []},
                  reads_filtered={"reads": 10})
        sr = dict(base, sample="S", seq_mode="short", seq_label="Illumina PE",
                  assembly=dict(base["assembly"], contigs=80, circular=0, chromosome_closed=False,
                                polish="none (SPAdes consensus of the short reads)"))
        hs, ss = WR.section_sample(hy), WR.section_sample(sr)
        check("report: hybrid sample shows long-read + Illumina QC and the polishing",
              "Illumina reads" in hs and "Polypolish, then Pypolca" in hs and "Oxford Nanopore reads" in hs)
        check("report: Illumina sample shows fastp QC and SPAdes, no long-read table",
              "SPAdes" in ss and "after fastp" in ss and "Mean Q" not in ss)
        out = tmp / "res"
        (out / "samples").mkdir(parents=True)
        (out / "wgs_results.json").write_text(json.dumps([hy, sr]))
        (out / "summary.json").write_text(json.dumps({"input": "reads", "settings": {"short_min_q": 20,
                                                      "short_min_len": 50, "min_contig": 500},
                                                      "tool_versions": {"spades.py": "4.3.0"}, "databases": {}}))
        full = WR.build_html(out)
        check("report header lists the read technologies",
              "1 × ONT + Illumina PE (hybrid)" in full and "1 × Illumina PE" in full)
        check("methods: fastp, SPAdes, Polypolish + Pypolca",
              "fastp" in full and "SPAdes 4.3.0" in full and "Pypolca" in full and "Bouras" in full)
        used = set()
        cq = WC.s_qc("S", sr, {}, tmp / "pk", used)
        check("customer report: Illumina QC section", "Illumina reads" in cq and "fastp" in used, cq[:200])
        (tmp / "pk" / "2.Assembly").mkdir(parents=True, exist_ok=True)
        OW.write_fasta(tmp / "pk" / "2.Assembly" / "S_assembly.fasta", [("c1", "ACGT" * 500)])
        used = set()
        ca = WC.s_assembly("S", sr, tmp / "pk", used)
        check("customer report: SPAdes named and cited, not Flye",
              "SPAdes" in ca and "spades" in used and "flye" not in used, (ca[:200], used))
        check("read taxonomy method text for Illumina reads",
              RT.method_sentence({"short": True, "tools": []}).startswith("The trimmed short reads"))

        # ── wiring ─────────────────────────────────────────────────────────
        a = OW.parse_args(["--input", "x", "--output", "y", "--read_type", "pacbio-hifi",
                           "--skip_short_polish", "--min_contig", "1000"])
        check("pipeline flags", a.read_type == "pacbio-hifi" and a.skip_short_polish and a.min_contig == 1000)
        check("short-read tools looked for in ngamp-short",
              all("ngamp-short" in OW.TOOL_ENVS.get(t, []) for t in ("fastp", "spades.py", "polypolish", "pypolca")))
        main_py = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        check("main.py: Illumina settings, read-type preview",
              all(x in main_py for x in ("wgs_short_polish", "--skip_short_polish", "group_reads", "sniff_kinds")))
        fe = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("console: Illumina / PacBio settings, Reads column, hybrid pairing by name",
              all(x in fe for x in ("wgs_short_min_len", "pacbio-hifi", "wgs_short_polish", "<th>Reads</th>",
                                    "paired as hybrid by name", "WGS isolate (bacteria / fungi)")))
        st = (ROOT / "setup_wgs.sh").read_text()
        check("setup_wgs.sh: ngamp-short env", "ngamp-short" in st and "pypolca" in st and "spades" in st)
    except Exception:
        traceback.print_exc()
        FAILS.append("wgs reads: exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
