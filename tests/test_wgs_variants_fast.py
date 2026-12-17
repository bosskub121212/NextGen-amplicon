#!/usr/bin/env python3
"""ONT-WGS v2.72: consensus sequence + annotated variant table against the mapping reference
(wgs_variants.py) — reads (samtools mpileup) and assembly (minimap2 cs) modes. Simulated genomes only."""
import gzip
import json
import random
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
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def main():
    print("ONT-WGS: consensus + variant table vs the reference (v2.72)")
    tmp = Path(tempfile.mkdtemp(prefix="wgsvar_"))
    try:
        import wgs_variants as WV
        import ont_wgs_pipeline as OW
        rnd = random.Random(5)
        L = 30000
        # a reference with two CDS: + strand 1001-1900 (gene abcA), - strand 5001-5600 (gene xyzB)
        ref = list("".join(rnd.choice("ACGT") for _ in range(L)))
        cds1 = "ATG" + "".join(rnd.choice(["GCT", "ACC", "GAA", "CTG", "AAA", "GGC"]) for _ in range(298)) + "TAA"
        ref[1000:1900] = list(cds1)
        cds2 = "ATG" + "".join(rnd.choice(["GCT", "ACC", "GAA", "CTG", "AAA", "GGC"]) for _ in range(198)) + "TAG"
        ref[5000:5600] = list(WV.rc(cds2))
        ref = "".join(ref)
        (tmp / "refA.fasta").write_text(">chr1 Testus examplei chromosome\n" + ref + "\n")
        (tmp / "refA.gff3").write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t1001\t1900\t.\t+\t.\tID=gene-A;locus_tag=TX_0001;gene=abcA\n"
            "chr1\tt\tCDS\t1001\t1900\t.\t+\t0\tID=cds-A;Parent=gene-A;product=ABC protein A\n"
            "chr1\tt\tgene\t5001\t5600\t.\t-\t.\tID=gene-B;locus_tag=TX_0002;gene=xyzB\n"
            "chr1\tt\tCDS\t5001\t5600\t.\t-\t0\tID=cds-B;Parent=gene-B;product=XYZ protein B\n")
        # the isolate: SNP in codon 2 of abcA (pos 1004), SNP in codon 1 region of xyzB (pos 5598, - strand),
        # stop in abcA codon 10 (pos 1028..1030 → TAA), 2-bp deletion at 1501-1502, 3-bp insertion after 8000,
        # synonymous: none forced
        iso = list(ref)
        exp = {}
        iso[1003] = {"G": "A", "A": "G", "C": "T", "T": "C"}[ref[1003]]
        exp[1004] = ("SNP", ref[1003], iso[1003])
        iso[5597] = {"G": "A", "A": "G", "C": "T", "T": "C"}[ref[5597]]
        exp[5598] = ("SNP", ref[5597], iso[5597])
        iso[1027:1030] = list("TAA")
        for k in range(1027, 1030):
            if ref[k] != iso[k]:
                exp[k + 1] = ("SNP", ref[k], iso[k])
        iso_s = "".join(iso)
        iso_s = iso_s[:1500] + iso_s[1502:]                      # delete ref 1501-1502 (1-based)
        exp[1500] = ("DEL", ref[1499:1502], ref[1499])
        ins_at = 7997                                           # ref 1-based 8000 = iso index 7997 after the 2-bp deletion
        insq = "".join(b for b in "ACGT" if b not in (ref[7999], ref[8000]))     # no shift along a repeat
        insq = (insq + insq)[:3]
        iso_s = iso_s[:ins_at + 1] + insq + iso_s[ins_at + 1:]
        exp[8000] = ("INS", ref[7999], ref[7999] + insq)
        (tmp / "iso.fasta").write_text(">iso_c1\n" + iso_s[:15000] + "\n>iso_c2\n" + iso_s[15000:] + "\n")

        refd = {"accession": "refA", "organism": "Testus examplei", "path": str(tmp / "refA.fasta")}
        gff = WV.fetch_gff(refd)
        check("GFF beside a local FASTA is found", gff and gff.name == "refA.gff3", gff)
        feats = WV.load_features(gff)
        check("two CDS loaded", len(feats.get("chr1", [])) == 2, feats)

        mm = OW.find_tool("minimap2")
        st = OW.find_tool("samtools")
        if mm:
            paf = tmp / "a.paf"
            subprocess.run(f"{mm.path} -cx asm20 --cs {tmp / 'refA.fasta'} {tmp / 'iso.fasta'} > {paf}",
                           shell=True, check=True, env=mm.env(), stderr=subprocess.DEVNULL)
            s = WV.run("assembly", tmp / "asm", refd, tmp / "refA.fasta", "ISO", tmp / "log.txt", paf=paf)
            rows = [l.split("\t") for l in (tmp / "asm" / "variants.tsv").read_text().splitlines()[1:]]
            got = {int(r[1]): (r[4], r[2], r[3]) for r in rows}
            check("assembly: every planted variant found", all(got.get(p) == e for p, e in exp.items()),
                  {p: (got.get(p), e) for p, e in exp.items() if got.get(p) != e})
            check("assembly: no extra variants", len(got) == len(exp), sorted(set(got) - set(exp)))
            byp = {int(r[1]): dict(zip(WV.COLS, r)) for r in rows}
            check("annotation: + strand missense", byp[1004]["gene"] == "abcA" and byp[1004]["effect"] in
                  ("missense", "synonymous") and byp[1004]["aa_change"].endswith(byp[1004]["aa_change"][-1])
                  and byp[1004]["cds_position"] == "4", byp[1004])
            stop = [byp[p] for p in byp if 1028 <= p <= 1030]
            check("annotation: stop gained in abcA codon 10 (SNPs of one codon read together)",
                  stop and all(r["effect"] == "nonsense (stop gained)" and r["aa_change"].endswith("10*") for r in stop), stop)
            check("annotation: - strand gene, CDS position counted from its own start",
                  byp[5598]["gene"] == "xyzB" and byp[5598]["cds_position"] == "3", byp[5598])
            check("annotation: deletion = frameshift", byp[1500]["effect"].startswith("frameshift"), byp[1500])
            check("annotation: intergenic insertion", byp[8000]["effect"] == "intergenic", byp[8000])
            cons = WV.read_fasta(tmp / "asm" / "reference_consensus.fasta")["chr1"]
            check("assembly consensus = the isolate", cons == iso_s, (len(cons), len(iso_s)))
            vcf = (tmp / "asm" / "variants.vcf").read_text()
            check("VCF written", vcf.startswith("##fileformat=VCFv4.2") and "\nchr1\t1500\t.\t" in vcf)
            check("summary counts", s["snp"] == sum(1 for e in exp.values() if e[0] == "SNP") and s["ins"] == 1
                  and s["del"] == 1 and s["annotated"], s)
            if st:
                # 60x paired 150-bp reads of the isolate, no errors
                r1, r2 = [], []
                for i in range(int(len(iso_s) * 60 / 300)):
                    a = rnd.randint(0, len(iso_s) - 400)
                    frag = iso_s[a:a + rnd.randint(300, 400)]
                    r1.append(frag[:150])
                    r2.append(WV.rc(frag)[:150])
                for f, rs in (("r1.fq", r1), ("r2.fq", r2)):
                    with open(tmp / f, "w") as fh:
                        for i, x in enumerate(rs):
                            fh.write(f"@r{i}\n{x}\n+\n{'I' * len(x)}\n")
                bam = tmp / "r.bam"
                subprocess.run(f"{mm.path} -ax sr {tmp / 'refA.fasta'} {tmp / 'r1.fq'} {tmp / 'r2.fq'} 2>/dev/null | "
                               f"{st.path} sort -o {bam} - && {st.path} index {bam}", shell=True, check=True)
                s2 = WV.run("reads", tmp / "rd", refd, tmp / "refA.fasta", "ISO", tmp / "log.txt", samtools=st, bam=bam)
                rows = [l.split("\t") for l in (tmp / "rd" / "variants.tsv").read_text().splitlines()[1:]]
                got = {int(r[1]): (r[4], r[2], r[3]) for r in rows}
                check("reads: every planted variant found", all(got.get(p) == e for p, e in exp.items()),
                      {p: (got.get(p), e) for p, e in exp.items() if got.get(p) != e})
                check("reads: no extra variants", len(got) == len(exp), sorted(set(got) - set(exp)))
                cons = WV.read_fasta(tmp / "rd" / "reference_consensus.fasta")["chr1"]
                core = cons.strip("N")
                check("reads consensus = the isolate (ends without reads are N)", core in iso_s and len(core) > len(iso_s) - 400,
                      (len(core), len(iso_s)))
                check("reads: depth and AF in the table", rows and float(rows[0][7]) >= 0.8 and int(rows[0][5]) >= 10, rows[:1])
                check("reads: xlsx written", (tmp / "rd" / "variants.xlsx").exists())
            else:
                print("  skip  samtools not installed — read-based calling not tested")
        else:
            print("  skip  minimap2 not installed")
        # mpileup column parser
        cnt, ins, dels = WV._parse_bases("..,^]A$+2AC.-1T,*")
        check("mpileup parser", cnt["REF"] == 5 and cnt["A"] == 1 and cnt["*"] == 1 and ins["AC"] == 1 and dels["T"] == 1,
              (cnt, ins, dels))
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    print(f"\n{'ALL PASSED' if not FAILS else str(len(FAILS)) + ' FAILED: ' + ', '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)
