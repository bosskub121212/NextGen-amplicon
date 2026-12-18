#!/usr/bin/env python3
"""ONT-WGS v2.72: identification without GTDB — genus from the contig composition (Centrifuger on assembly
pieces), partial 16S or the MLST scheme; Centrifuger species groups not counted twice; the reports name
why GTDB gave nothing; full taxon names on the composition chart. Simulated data only."""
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
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def main():
    print("ONT-WGS: identification without GTDB (v2.72)")
    tmp = Path(tempfile.mkdtemp(prefix="wgsid_"))
    try:
        import ont_wgs_pipeline as OW
        import wgs_taxonomy as WT
        import readtax as RT
        WT.bind(find_tool=OW.find_tool, run=OW.run, log=OW.log, warn=OW.warn,
                fetch_genome=OW.fetch_ncbi_genome, read_fasta=OW.read_fasta, write_fasta=OW.write_fasta)
        db16 = tmp / "bacteria.16SrRNA.fna"
        db16.write_text(">NR_117678.1 Pseudomonas aeruginosa strain DSM 50071 16S ribosomal RNA, partial sequence\nACGT\n"
                        ">NR_114042.1 Pseudomonas putida strain NBRC 14164 16S ribosomal RNA\nACGT\n"
                        ">NR_074910.1 Escherichia coli strain U 5/41 16S ribosomal RNA\nACGT\n"
                        ">NR_036794.1 Klebsiella pneumoniae strain DSM 30104 16S ribosomal RNA\nACGT\n"
                        ">NR_115588.1 Staphylococcus aureus strain ATCC 12600 16S ribosomal RNA\nACGT\n"
                        ">NR_113957.1 Streptococcus agalactiae strain JCM 5671 16S ribosomal RNA\nACGT\n")
        for sch, want in (("paeruginosa", "Pseudomonas aeruginosa"), ("ecoli_achtman_4", "Escherichia coli"),
                          ("klebsiella", "Klebsiella"), ("saureus", "Staphylococcus aureus"),
                          ("sagalactiae", "Streptococcus agalactiae"), ("xyz", ""), ("bogusname", "")):
            got = WT.species_of_scheme(sch, db16)
            check(f"MLST scheme {sch} → {want or 'nothing'}", got == want, got)

        rep = tmp / "cf.tsv"
        rep.write_text("name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
                       "Pseudomonas_aeruginosa\t287\tspecies\t1\t3863663\t1\t0.99\n"
                       "Pseudomonas_aeruginosa_group\t136841\tspecies\t1\t3908119\t1\t0.99\n"
                       "Pseudomonas_putida\t303\tspecies\t1\t40000\t1\t0\n")
        prof = RT.parse_centrifuge(rep)
        check("Centrifuger: 'species group' nodes not counted again",
              "Pseudomonas aeruginosa group" not in prof and prof.get("Pseudomonas aeruginosa", 0) > 98, prof)

        # contig_profile with stand-in Centrifuger runs
        asm = tmp / "asm.fasta"
        asm.write_text(">PA_c1\n" + "ACGT" * 2500 + "\n>PA_c2\n" + "GGCC" * 1000 + "\n>tiny\nACGT\n")
        idx = tmp / "cfdb"
        idx.mkdir()
        (idx / "db.1.cfr").write_text("x")

        class T:
            def __init__(self, n):
                self.path, self.name = Path("/bin/" + n), n

            def env(self):
                return None
        calls = []

        def fake_run(tool, argv, logf, stdout_to=None, **kw):
            calls.append((tool.name, [str(a) for a in argv]))
            if tool.name == "centrifuger":
                fq = Path(argv[argv.index("-u") + 1])
                ids = [l[1:].strip() for i, l in enumerate(fq.read_text().splitlines()) if i % 4 == 0]
                with open(stdout_to, "w") as fh:
                    fh.write("readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n")
                    for r in ids:
                        fh.write(f"{r}\tx\t{287 if r.startswith('PA_c1') else 303}\t1\t0\t1\t1\t1\n")
            else:
                with open(stdout_to, "w") as fh:
                    fh.write("name\ttaxID\ttaxRank\tgenomeSize\tnumReads\tnumUniqueReads\tabundance\n"
                             "root\t1\tno rank\t1\t7\t1\t1\n"
                             "Pseudomonas\t286\tgenus\t1\t7\t1\t1\n"
                             "Pseudomonas_aeruginosa\t287\tspecies\t1\t5\t1\t1\n"
                             "Pseudomonas_aeruginosa_group\t136841\tspecies\t1\t5\t1\t1\n"
                             "Pseudomonas_putida\t303\tspecies\t1\t2\t1\t1\n")
            return 0
        real = OW.run
        OW.run = fake_run
        try:
            ct = RT.contig_profile(asm, tmp / "ct", {"readtax_centrifuge": str(idx)}, 2,
                                   find=lambda n: T(n) if n.startswith("centrifuger") else None)
        finally:
            OW.run = real
        check("contig profile: 2-kb pieces of the contigs ≥ 1 kb", ct.get("fragments") == 7, ct)
        check("contig profile: species shares of the pieces, groups dropped",
              ct.get("ranks", {}).get("species", [])[:2] == [["Pseudomonas aeruginosa", 71.43], ["Pseudomonas putida", 28.57]],
              ct.get("ranks"))
        check("contig profile: each contig named by its pieces",
              "PA_c1\tPseudomonas aeruginosa" in (tmp / "ct" / "contigs_classified.tsv").read_text())
        check("contig profile: fragment file removed", not (tmp / "ct" / "assembly_fragments.fq").exists())

        # genus hint from the contig profile
        class A:
            threads, skip_typestrain = 2, False
        h = OW.genus_hint("S", asm, {"contig_tax": ct}, {}, A, {"ncbi_16s_type": str(db16)}, tmp, tmp, tmp, tmp)
        check("hint: genus from the contig composition", h.get("genus") == "Pseudomonas"
              and "Centrifuger" in h.get("source", ""), h)
        orig = OW.run_mlst
        OW.run_mlst = lambda *a, **k: {"scheme": "paeruginosa", "st": "654", "alleles": ""}
        try:
            res = {}
            h = OW.genus_hint("S", asm, res, {}, A, {"ncbi_16s_type": str(db16)}, tmp, tmp, tmp, tmp)
        finally:
            OW.run_mlst = orig
        check("hint: genus from the MLST scheme when nothing else", h.get("genus") == "Pseudomonas"
              and h.get("species") == ["Pseudomonas aeruginosa"] and res.get("mlst", {}).get("st") == "654", h)

        # a GTDB zip whose content no longer matches its index (v2.72.1)
        import zipfile
        z = tmp / "gtdb.k31.sig.zip"
        with zipfile.ZipFile(z, "w") as zf:
            for i in range(20):
                zf.writestr(f"sig{i}.sig.gz", b"x" * 500)
        check("an intact zip passes", OW.zip_damage(z) == "", OW.zip_damage(z))
        OW._ZIP_CHECKED.clear()
        with open(z, "r+b") as fh:                 # shift the content: the index at the end still lists everything
            fh.seek(600)
            fh.write(b"\x00" * 2000)
        why = OW.zip_damage(z)
        check("content that does not match the index is found", "do not start where" in why, why)
        check("the index itself is still readable", len(zipfile.ZipFile(z).infolist()) == 20)
        OW._ZIP_CHECKED.clear()
        check("a truncated zip is refused", OW.zip_damage(tmp / "none.zip").startswith("unreadable"))
        if OW.find_tool("sourmash"):
            got = OW.run_sourmash(asm, tmp, str(z), "", 1, tmp / "sm.log")
            check("damaged GTDB zip stops the step with a reason",
                  got == [] and "cannot be read" in OW.SOURMASH_NOTE.get("note", ""), OW.SOURMASH_NOTE)

        # a damaged GTDB lineage file (v2.73.1): the run goes on without the GTDB names
        import gzip as _gz
        lin = tmp / "gtdb.lineages.csv.gz"
        lin.write_bytes(b"\n<!DOCTYPE html>\n<html><body>Not found</body></html>\n")
        why = OW.gz_damage(lin)
        check("an HTML page saved as the lineage file is found", "not gzip" in why and "web page" in why, why)
        okl = tmp / "ok.lineages.csv.gz"
        with _gz.open(okl, "wt") as fh:
            fh.write("ident,genus,species\nGCF_000009045.1,Bacillus,Bacillus subtilis\n")
        check("a real lineage file passes", OW.gz_damage(okl) == "", OW.gz_damage(okl))
        check("lineages still load", OW.load_lineages(okl, {"GCF_000009045.1"})
              .get("GCF_000009045.1", {}).get("genus") == "Bacillus")
        trunc = tmp / "trunc.csv.gz"
        trunc.write_bytes(okl.read_bytes()[:20] + b"\x00" * 200)
        check("a truncated lineage file is found", OW.gz_damage(trunc) != "")
        src = (ROOT / "backend" / "ont_wgs_pipeline.py").read_text()
        blk = src[src.index("    lin = {}"):src.index("    hits = []")]
        check("pipeline: a damaged lineage file warns and goes on", "gz_damage" in blk
              and "SOURMASH_NOTE[\"lineage\"]" in blk and "except Exception" in blk, blk[:200])
        call = src[src.index("        try:\n            sm_hits = run_sourmash("):]
        check("pipeline: the species-ID step can never fail the sample",
              "sourmash_error.log" in call[:900] and "sm_hits = []" in call[:900])

        # reports
        import wgs_customer_report as WC
        sv = WC.svg_hbars(["Pseudomonas aeruginosa", "Pseudomonas paraeruginosa", "Pseudomonas fluorescens"],
                          [80.2, 4.0, 1.1], "Rank: Species (3)", "% of assembly k-mers")
        check("composition chart: full names", all(n in sv for n in ("Pseudomonas aeruginosa", "Pseudomonas paraeruginosa",
                                                                       "Pseudomonas fluorescens")) and "rotate(-45" not in sv)
        import wgs_report as WR
        m = {"accession": "GCF_1", "variants": {"mode": "reads", "snp": 3, "ins": 1, "del": 0, "mixed": 2,
                                                "annotated": True, "min_dp": 10, "min_af": 0.8,
                                                "effects": {"missense": 2, "synonymous": 1, "intergenic": 1},
                                                "top": [{"contig": "NC_1", "position": 2337, "ref": "C", "alt": "T",
                                                         "type": "SNP", "gene": "gyrA", "locus_tag": "PA3168",
                                                         "product": "DNA gyrase subunit A", "aa_change": "T83I",
                                                         "effect": "missense", "alt_freq": 1.0}]}}
        h = WR.variants_html(m, WR.tbl)
        check("run report: variant summary and table", "gyrA" in h and "T83I" in h and "mixed sites" in h
              and "reference_consensus.fasta" in h, h[:300])
        o = WC.s_mapping("S", {"mapping": dict(m, reference="Pseudomonas aeruginosa", ref_length=6264404,
                                               reads_mapped_pct=97.0, mean_depth=200, breadth_1x=99.0)},
                         tmp / "c", set())
        check("customer report: 8.1 variants and consensus", "8.1 Variants" in o and "T83I" in o and "Missense" in o, o[:400])
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    print(f"\n{'ALL PASSED' if not FAILS else str(len(FAILS)) + ' FAILED: ' + ', '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)
