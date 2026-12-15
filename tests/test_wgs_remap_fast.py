#!/usr/bin/env python3
"""ONT-WGS v2.70: mapping to a reference genome the user picks, and mapping an assembly supplied
without reads (wgs_remap.py, wgs_taxonomy.assembly_coverage / reference_mapping(reads=None)).
Simulated genomes only."""
import gzip
import json
import random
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


def _fa(path, recs):
    with open(path, "w") as fh:
        for n, s in recs:
            fh.write(f">{n}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def main():
    print("ONT-WGS: mapping to a chosen reference / assembly-only mapping (v2.70)")
    tmp = Path(tempfile.mkdtemp(prefix="wgsmap_"))
    try:
        import wgs_remap as WR
        import wgs_taxonomy as WT
        import ont_wgs_pipeline as OW

        # ── the --map_ref value ─────────────────────────────────────────────
        check("auto / blank = no reference chosen", WR.parse_map_ref("auto") == ("", {})
              and WR.parse_map_ref("") == ("", {}))
        d, per = WR.parse_map_ref("GCF_000005845.2; S2=NC_000913.3\nS3=auto")
        check("default + per sample", d == "GCF_000005845.2" and per == {"S2": "NC_000913.3", "S3": "auto"},
              (d, per))
        check("per-sample value wins", WR.spec_for("GCF_000005845.2;S2=NC_000913.3", "S2") == "NC_000913.3")
        check("other samples take the default", WR.spec_for("GCF_000005845.2;S2=NC_000913.3", "S1") == "GCF_000005845.2")
        check("per-sample auto", WR.spec_for("GCF_000005845.2;S3=auto", "S3") == "")
        check("only per sample → the rest auto", WR.spec_for("S2=NC_000913.3", "S1") == "")
        d, per = WR.parse_map_ref(json.dumps({"*": "GCF_000005845.2", "S1,rep2": "NC_000913.3", "a=b": "auto"}))
        check("JSON plan keeps any sample name", d == "GCF_000005845.2" and per == {"S1,rep2": "NC_000913.3", "a=b": "auto"},
              (d, per))
        check("the last '=' separates sample and reference", WR.parse_map_ref("ratio=1=NC_000913.3")[1]
              == {"ratio=1": "NC_000913.3"})
        check("a path with a comma stays whole", WR.parse_map_ref("S1=/data/E coli, K12/ref.fasta")[1]
              == {"S1": "/data/E coli, K12/ref.fasta"})
        check("commas between accessions", WR.parse_map_ref("S1=NC_000913.3, S2=CP009072.1")[1]
              == {"S1": "NC_000913.3", "S2": "CP009072.1"})
        for ok in ("GCF_000005845.2", "GCA_000001405.29", "RS_GCF_000005845.2", "NC_000913.3",
                   "NZ_CP009072.1", "CP009072.1", "NZ_JAAXYZ010000001.1", "auto"):
            check(f"accepted: {ok}", WR.check_spec(ok) == "", WR.check_spec(ok))
        for bad in ("Escherichia coli", "GCF_123", "../../etc/passwd", "rm -rf /", "/nope/ref.fasta"):
            check(f"refused: {bad}", WR.check_spec(bad) != "")
        check("organism from a RefSeq header",
              WR.organism_of("NZ_CP009072.1 Escherichia coli ATCC 25922 chromosome, complete genome")
              == ("Escherichia coli", "ATCC 25922"),
              WR.organism_of("NZ_CP009072.1 Escherichia coli ATCC 25922 chromosome, complete genome"))
        check("organism from a plain header", WR.organism_of("ref1")[0] == "")

        # ── a local FASTA reference ─────────────────────────────────────────
        rnd = random.Random(7)
        L = 60000
        ref = "".join(rnd.choice("ACGT") for _ in range(L))
        refp = tmp / "MyRef_strainX.fasta"
        _fa(refp, [("chr1 Testus examplei strain X chromosome, complete genome", ref)])
        r, err = WR.resolve_reference(str(refp), tmp / "cache")
        check("local FASTA resolves", r and r["accession"] == "MyRef_strainX" and r["chosen_by"] == "user"
              and r["organism"] == "Testus examplei", (r, err))

        lat = tmp / "latin.fasta"
        lat.write_bytes(b">x M\xfcller strain\n" + b"ACGT" * 300 + b"\n")
        r2, err = WR.resolve_reference(str(lat), tmp / "cache")
        check("a latin-1 header is read", r2 is not None, err)
        bad = tmp / "broken.fasta.gz"
        bad.write_bytes(gzip.compress((">a\n" + "".join(rnd.choice("ACGT") for _ in range(20000))).encode())[:2000])
        r3, err = WR.resolve_reference(str(bad), tmp / "cache")
        check("a truncated .gz is refused up front", r3 is None and "not a readable FASTA" in err, err)
        empty = tmp / "empty.fasta"
        empty.write_text(">only a header\n")
        check("a FASTA without sequence is refused", WR.resolve_reference(str(empty), tmp / "cache")[0] is None)

        # ── assembly_coverage (no tools) ────────────────────────────────────
        cov = WT.assembly_coverage({"chr1": [(0, 20000), (23000, 60000)]}, [("chr1", 60000), ("p1", 5000)],
                                   tmp / "cov")
        ab = cov["absent"]
        check("absent: the 3 kb gap and the uncovered plasmid",
              [a for a in ab if a[0] == "chr1"] == [["chr1", 20001, 23000]] and any(a[0] == "p1" for a in ab), ab)
        check("coverage % of the reference", abs(cov["breadth_1x"] - 100 * 57000 / 65000) < 0.01, cov["breadth_1x"])
        check("windows hold % covered (0-100)", all(0 <= b[2] <= 100 for b in cov["coverage_bins"])
              and min(b[2] for b in cov["coverage_bins"] if b[0] == "chr1") < 100)
        check("files written", (tmp / "cov" / "reference_coverage_bins.tsv").read_text().startswith(
            "contig\tstart\tpct_covered_by_assembly")
              and (tmp / "cov" / "reference_absent_regions.csv").exists())

        seg = WT.cs_ref_segments(":100*ag:50-" + "a" * 60 + ":40+ttt:10-acg:5", 1000, 1267)
        check("cs: a deletion ≥ 50 bp splits the covered span, short ones do not",
              seg == [(1000, 1151), (1211, 1269)], seg)
        check("cs missing → the whole span", WT.cs_ref_segments("", 5, 9) == [(5, 9)])

        # ── report rendering of an assembly-only mapping ────────────────────
        import wgs_report as WRep
        m = {"reference": "Testus examplei", "accession": "MyRef_strainX", "ref_length": 65000, "ref_contigs": 2,
             "mode": "assembly", "chosen_by": "user", "asm_ref_aligned_pct": 87.7, "asm_query_aligned_pct": 99.0,
             "alignment_identity": 99.9, "snps": 12, "indels": 1, "snps_per_100kb": 21,
             "isolate_unique_regions": 0, "isolate_unique_bp": 0, **cov}
        h = WRep.section_mapping({"sample": "S1", "mapping": m})
        check("run report: chosen by the user + assembly wording",
              "chosen by the user" in h and "contigs alone" in h and "covered by the assembly" in h, h[:400])
        sv = WRep.svg_coverage(m)
        check("coverage plot in % for assembly mode", "100%" in sv and "share of the reference" in sv)
        import wgs_customer_report as WC
        try:
            o = WC.s_mapping("S1", {"mapping": m}, tmp / "cust", set())
            check("customer report: assembly heading + covered %", "Assembly Mapped to Reference" in o
                  and "Reference Covered %" in o and "Mapped Reads %" not in o, o[:500])
        except Exception as e:
            check("customer report renders", False, repr(e))

        # ── minimap2: an assembly without reads, end to end ─────────────────
        if OW.find_tool("minimap2"):
            WT.bind(find_tool=OW.find_tool, run=OW.run, log=OW.log, warn=OW.warn,
                    fetch_genome=OW.fetch_ncbi_genome, read_fasta=OW.read_fasta, write_fasta=OW.write_fasta)
            asm = list(ref[:30000] + ref[34000:])          # a 4 kb deletion
            for p in (5000, 12000, 41000, 50000):
                asm[p] = "A" if asm[p] != "A" else "C"
            asm = "".join(asm)
            out = tmp / "run"
            sd = out / "samples" / "S1"
            sd.mkdir(parents=True)
            _fa(sd / "S1_assembly.fasta", [("contig_1", asm[:25000]), ("contig_2", asm[25000:])])
            res = [{"sample": "S1", "status": "ok", "seq_mode": "assembly", "input_type": "assembly",
                    "input_file": "S1.fasta", "identification": {"species": "Testus examplei"},
                    "assembly": {"total_length": len(asm), "contigs": 2, "circular": 0, "mean_depth": None},
                    "contigs": [{"contig": "contig_1", "length": 25000, "gc": 50, "depth": "", "circular": False,
                                 "type": "contig"}],
                    "mapping": {"reference": "Old ref", "accession": "GCF_000000001.1", "chosen_by": "auto"}}]
            (out / "wgs_results.json").write_text(json.dumps(res))
            (sd / "result.json").write_text(json.dumps(res[0]))
            (out / "summary.json").write_text(json.dumps({"job_name": "sim", "kingdom": "bacteria", "warnings": [],
                                                          "input": "assembly", "settings": {}, "tool_versions": {},
                                                          "databases": {}}))
            rc = WR.main(["--results", str(out), "--reference", f"S1={refp}", "--threads", "2",
                          "--ref_cache", str(tmp / "cache")])
            got = json.loads((out / "wgs_results.json").read_text())[0]["mapping"]
            check("remap ran", rc == 0, rc)
            check("remap: assembly mode, chosen by the user", got.get("mode") == "assembly"
                  and got.get("chosen_by") == "user" and got.get("accession") == "MyRef_strainX", got.get("mode"))
            ab = [a for a in got.get("absent", []) if a[2] - a[1] >= 3000]
            check("remap: the 4 kb deletion is an absent region", any(29000 <= a[1] <= 31000 for a in ab), got.get("absent"))
            check("remap: SNPs found", 3 <= (got.get("snps") or 0) <= 5, got.get("snps"))
            check("remap: mapping folder replaced", (sd / "mapping" / "assembly_vs_reference.paf").exists()
                  and not (sd / "_mapping_new").exists())
            check("remap: sample result.json updated",
                  json.loads((sd / "result.json").read_text())["mapping"].get("chosen_by") == "user")
            rep = (out / "wgs_report.html").read_text() if (out / "wgs_report.html").exists() else ""
            check("remap: report rebuilt with the chosen reference",
                  "chosen by the user" in rep and "MyRef_strainX" in rep, rep[-300:])
            # a stale ref.fna of another genome in the work folder is not reused
            other = tmp / "other.fasta"
            _fa(other, [("o1 Other thing", "".join(rnd.choice("ACGT") for _ in range(20000)))])
            stale = out / "_remap_tmp" / "S1"
            stale.mkdir(parents=True)
            shutil.copy(other, stale / "ref.fna")
            rc = WR.main(["--results", str(out), "--reference", json.dumps({"S1": str(refp)}),
                          "--samples", json.dumps(["S1"]), "--ref_cache", str(tmp / "cache")])
            got = json.loads((out / "wgs_results.json").read_text())[0]["mapping"]
            check("stale ref.fna ignored (JSON plan + samples)", rc == 0 and got.get("ref_seqs", [[""]])[0][0] == "chr1"
                  and (got.get("breadth_1x") or 0) > 85, (rc, got.get("ref_seqs"), got.get("breadth_1x")))
            # a run with reads whose reads are gone: the read-based mapping is kept and comes back with auto
            rr = json.loads((out / "wgs_results.json").read_text())
            rr[0]["seq_mode"] = "long"
            rr[0]["mapping"] = {"reference": "Auto sp.", "accession": "GCF_000000009.1", "chosen_by": "auto",
                                "mode": "reads", "coverage_bins": [["c", 0, 30.0]], "mean_depth": 30}
            rr[0]["mapping_auto_ref"] = {"accession": "GCF_000000009.1", "organism": "Auto sp."}
            (out / "wgs_results.json").write_text(json.dumps(rr))
            (sd / "mapping" / "marker_reads.txt").write_text("read-based")
            rc = WR.main(["--results", str(out), "--reference", json.dumps({"S1": str(refp)}),
                          "--ref_cache", str(tmp / "cache"), "--work_dir", str(tmp / "nowork")])
            r1 = json.loads((out / "wgs_results.json").read_text())[0]
            check("reads gone: assembly mapping, read-based one kept aside",
                  rc == 0 and r1["mapping"].get("reads_unavailable") and r1.get("mapping_previous", {}).get("mode") == "reads"
                  and (sd / "mapping_previous" / "marker_reads.txt").exists(), r1.get("mapping_previous"))
            rep = (out / "wgs_report.html").read_text()
            check("report: reads no longer kept, not 'no reads supplied'",
                  "no longer in its upload folder" in rep and "an assembly was supplied" not in rep)
            rc = WR.main(["--results", str(out), "--reference", "auto", "--ref_cache", str(tmp / "cache"),
                          "--work_dir", str(tmp / "nowork")])
            r1 = json.loads((out / "wgs_results.json").read_text())[0]
            check("back to auto restores the read-based mapping",
                  rc == 0 and r1["mapping"].get("mode") == "reads" and "mapping_previous" not in r1
                  and (sd / "mapping" / "marker_reads.txt").exists(), r1.get("mapping"))
            st = json.loads((out / "remap_status.json").read_text())
            check("per-sample status written", st.get("S1") == "ok", st)
            # a reference that cannot be used keeps the earlier mapping
            rc = WR.main(["--results", str(out), "--reference", str(tmp / "missing.fasta"),
                          "--ref_cache", str(tmp / "cache")])
            check("bad reference: earlier mapping kept", rc == 1 and json.loads(
                (out / "wgs_results.json").read_text())[0]["mapping"].get("accession") == "GCF_000000009.1"
                  and "not found" in json.loads((out / "remap_status.json").read_text()).get("S1", ""))
        else:
            print("  skip  minimap2 not installed — end-to-end mapping not tested")
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    print(f"\n{'ALL PASSED' if not FAILS else str(len(FAILS)) + ' FAILED: ' + ', '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)
