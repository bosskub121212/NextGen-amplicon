#!/usr/bin/env python3
"""Population genomics (SNP): statistics, parsers and file conversions (backend/popgen_stats.py), the
pipeline's plan and resume (backend/popgen_pipeline.py), and the app wiring."""
from __future__ import annotations
import json, math, sys, tempfile, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"  {str(detail)[:300]}"))
    if not cond:
        FAILS.append(name)


VCF = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA1\tA2\tA3\tB1\tB2\tB3
c1\t100\t.\tA\tG\t60\tPASS\t.\tGT:DP\t0/0:10\t0/0:9\t0/0:12\t1/1:8\t1/1:11\t1/1:10
c1\t200\t.\tC\tT\t60\tPASS\t.\tGT\t0/1\t0/1\t0/1\t0/1\t0/1\t0/1
c1\t300\t.\tG\tA\t60\tPASS\t.\tGT\t0|0\t1|1\t./.\t0/0\t1/1\t0/1
"""


def main():
    print("Population genomics (SNP)")
    try:
        import popgen_stats as S
        with tempfile.TemporaryDirectory() as t:
            vp = Path(t) / "x.vcf"
            vp.write_text(VCF)
            g = S.read_vcf(vp)
        check("VCF: samples, sites and alt-allele counts (missing = -1, phased read too)",
              g.samples == ["A1", "A2", "A3", "B1", "B2", "B3"] and len(g.sites) == 3
              and g.G[0] == [0, 0, 0, 2, 2, 2] and g.G[1] == [1] * 6 and g.G[2] == [0, 2, -1, 0, 2, 1], g.G)
        pops = {"A1": "A", "A2": "A", "A3": "A", "B1": "B", "B2": "B", "B3": "B"}
        one = S.read_vcf_text(VCF.splitlines()[:3])
        fst = S.pairwise_fst(one, pops)
        check("FST (Weir & Cockerham): populations fixed for different alleles -> 1",
              abs(fst[("A", "B")] - 1.0) < 1e-9, fst)
        het = S.read_vcf_text(VCF.splitlines()[:2] + [VCF.splitlines()[3]])
        f2 = S.pairwise_fst(het, pops)[("A", "B")]
        check("FST: same allele frequencies in both populations -> <= 0", f2 <= 1e-9, f2)
        st = S.pop_stats(het, pops)
        check("FIS: every individual heterozygous at p = 0.5 -> Ho 1, He 0.6 (n = 3, unbiased), FIS -0.667",
              abs(st["A"]["Ho"] - 1) < 1e-9 and abs(st["A"]["He"] - 0.6) < 1e-9 and abs(st["A"]["FIS"] + 2 / 3) < 1e-6, st)
        hom = S.read_vcf_text(VCF.splitlines()[:2] + ["c1\t1\t.\tA\tG\t60\tPASS\t.\tGT\t0/0\t1/1\t0/0\t1/1\t0/0\t1/1"])
        st2 = S.pop_stats(hom, pops)
        check("FIS: only homozygotes of both alleles -> Ho 0, FIS 1", st2["A"]["Ho"] == 0 and abs(st2["A"]["FIS"] - 1) < 1e-9, st2)
        check("FST table is symmetric and names every pair once", list(S.pairwise_fst(g, pops).keys()) == [("A", "B")])
        ph = S.to_phylip(g)
        lines = ph.splitlines()
        check("PHYLIP for IQ-TREE: header, one row per sample, hets as IUPAC, missing as N",
              lines[0] == "6 3" and lines[1].split()[0] == "A1" and lines[1].split()[1] == "AYG"
              and lines[3].split()[1] == "AYN" and lines[6].split()[1] == "GYR", lines)
        ev = S.evanno({1: [-1000, -1001, -999], 2: [-800, -805, -795], 3: [-790, -792, -788], 4: [-789, -800, -778]})
        check("Evanno ΔK: K = 2 has the largest ΔK; ends have none", max(ev, key=ev.get) == 2 and 1 not in ev and 4 not in ev, ev)
        check("ADMIXTURE CV error read from its log", S.admixture_cv("...\nCV error (K=3): 0.51234\n") == 0.51234)
        check("STRUCTURE Ln P(D) read from its output", S.structure_lnp("Estimated Ln Prob of Data   = -12345.6\n") == -12345.6)
        stq = ("Inferred ancestry of individuals:\n        Label (%Miss) :  Inferred clusters\n"
               "  1     P1_1    (0)   :  0.982 0.012 0.006 \n  2     P1_2    (25)  :  0.100 0.300 0.600 \n\n\nEstimated")
        check("STRUCTURE ancestry table read (its header row has a ':' too)",
              S.structure_q(stq) == [[0.982, 0.012, 0.006], [0.1, 0.3, 0.6]], S.structure_q(stq) if False else "")
        ev_txt = "#FID IID PC1 PC2\nA1 A1 0.1 -0.2\nB1 B1 -0.3 0.4\n"
        pc = S.read_eigenvec(ev_txt)
        check("PLINK2 eigenvec read (header with #FID or #IID)", pc["A1"] == [0.1, -0.2] and pc["B1"] == [-0.3, 0.4], pc)
        check("variance explained from eigenvalues (of the computed PCs)",
              [round(x, 1) for x in S.pct_explained([3.0, 1.0])] == [75.0, 25.0])
        q = S.read_admixture_q("0.9 0.1\n0.2 0.8\n")
        check("ADMIXTURE Q matrix read", q == [[0.9, 0.1], [0.2, 0.8]])
        md = S.missing_depth(g)
        check("per-sample missing share", abs(md["A3"] - 1 / 3) < 1e-9 and md["A1"] == 0, md)
        svg = S.svg_pca({"A1": [0.1, -0.2], "B1": [-0.3, 0.4]}, pops, [60.0, 20.0])
        check("PCA figure: SVG with one point per sample, coloured by population, axes with %",
              svg.startswith("<svg") and svg.count("<circle") == 2 and "PC1 (60.0%)" in svg)
        svg2 = S.svg_admixture([[0.9, 0.1], [0.2, 0.8]], ["A1", "B1"], pops, k=2)
        check("ADMIXTURE / STRUCTURE bar plot SVG", svg2.startswith("<svg") and svg2.count("<rect") >= 4)
        nwk = "((A1:0.1,A2:0.2):0.05,(B1:0.1,B2:0.3):0.05);"
        svg3 = S.svg_tree(nwk, pops)
        check("tree figure from Newick (one label per tip)", svg3.startswith("<svg") and all(x in svg3 for x in ("A1", "B2")))
        svg4 = S.svg_fst_heat({("A", "B"): 0.42}, ["A", "B"])
        check("FST heatmap SVG", "0.420" in svg4)

        # haploid organisms (most fungi): GT "0" / "1"
        hv = VCF.splitlines()[:2] + ["c1\t1\t.\tA\tG\t60\tPASS\t.\tGT\t0\t0\t0\t1\t1\t1",
                                     "c1\t2\t.\tC\tT\t60\tPASS\t.\tGT\t0\t1\t.\t0\t1\t1"]
        hg = S.read_vcf_text(hv)
        check("haploid VCF: calls read as 0 / 2 (never heterozygous), ploidy detected as 1",
              hg.ploidy == 1 and hg.G[0] == [0, 0, 0, 2, 2, 2] and hg.G[1] == [0, 2, -1, 0, 2, 2], (hg.ploidy, hg.G))
        check("haploid PHYLIP: the called base, no IUPAC code", S.to_phylip(hg).splitlines()[4].split()[1] == "GC")
        hf = S.pairwise_fst(S.read_vcf_text(hv[:3]), pops)[("A", "B")]
        check("haploid FST (Weir 1996 haploid form): fixed differences -> 1", abs(hf - 1) < 1e-9, hf)
        hs = S.pop_stats(S.read_vcf_text(hv[:2] + ["c1\t1\t.\tA\tG\t60\tPASS\t.\tGT\t0\t1\t1\t0\t1\t0"]), pops)
        check("haploid diversity: He = n/(n-1)(1 - sum p^2) over haploid individuals; Ho and FIS not defined",
              abs(hs["A"]["He"] - 3 / 2 * (1 - (1 / 3) ** 2 - (2 / 3) ** 2)) < 1e-9
              and hs["A"]["Ho"] != hs["A"]["Ho"] and hs["A"]["FIS"] != hs["A"]["FIS"], hs)
        check("diploid data are not mistaken for haploid", g.ploidy == 2 and S.vcf_ploidy(VCF.splitlines()) == 2)
        cv_ = VCF.splitlines()[:2] + [f"c1\t{i}\t.\tA\tG\t60\tPASS\t.\tGT\t0\t0\t1\t1\t0\t1" for i in range(1, 6)]
        cl = S.clonality(S.read_vcf_text(cv_), {s: "A" for s in pops})
        check("clonality: two clonal lineages -> 2 MLG, loci fully associated (rbarD = 1)",
              cl["A"]["MLG"] == 2 and abs(cl["A"]["rbarD"] - 1) < 1e-9 and cl["A"]["loci"] == 5, cl)
        rnd = VCF.splitlines()[:2] + ["c1\t1\t.\tA\tG\t60\tPASS\t.\tGT\t0\t0\t0\t1\t1\t1",
                                      "c1\t2\t.\tA\tG\t60\tPASS\t.\tGT\t0\t1\t1\t0\t0\t1",
                                      "c1\t3\t.\tA\tG\t60\tPASS\t.\tGT\t1\t0\t1\t0\t1\t0"]
        cl2 = S.clonality(S.read_vcf_text(rnd), {s: "A" for s in pops})
        check("clonality: every isolate a different genotype -> MLG = n, Simpson 1",
              cl2["A"]["MLG"] == 6 and abs(cl2["A"]["simpson"] - 1) < 1e-9, cl2)

        import popgen_pipeline as P
        steps = P.plan_names(caller="bcftools", run_structure=True)
        check("pipeline: steps in order (reference, per-sample QC/mapping, calling, filtering, analyses, report)",
              steps == ["reference", "fastp", "map", "markdup", "call", "filter", "ld_prune", "pca", "tree",
                        "admixture", "structure", "popstats", "report"], steps)
        check("pipeline: GATK path calls per sample then jointly",
              P.plan_names(caller="gatk", run_structure=False)[4:6] == ["haplotypecaller", "joint_call"])
        cmd = P.bcftools_filter_cmd("in.vcf.gz", "out.vcf.gz", qual=30, min_dp=5, max_dp=200, max_missing=0.2, maf=0.05)
        check("filter: biallelic SNPs, QUAL, mean depth, missing share and MAF in one bcftools pass",
              "-m2 -M2 -v snps" in cmd and "QUAL>=30" in cmd and "F_MISSING<=0.2" in cmd and "MAF>=0.05" in cmd
              and "INFO/DP" not in cmd and "FMT/DP" in cmd, cmd)
        with tempfile.TemporaryDirectory() as t:
            st = P.State(Path(t) / "state.json")
            st.done("S1", "map", {"bam": "x"})
            st2 = P.State(Path(t) / "state.json")
            check("resume: finished steps are remembered across runs", st2.is_done("S1", "map") and not st2.is_done("S1", "markdup"))
        pairs = P.pair_reads(["S1_R1.fastq.gz", "S1_R2.fastq.gz", "S2_1.fq.gz", "S2_2.fq.gz", "lone_R1.fastq.gz"])
        check("read pairs found by _R1/_R2 and _1/_2; a read without its mate reported",
              pairs["pairs"] == {"S1": ["S1_R1.fastq.gz", "S1_R2.fastq.gz"], "S2": ["S2_1.fq.gz", "S2_2.fq.gz"]}
              and pairs["unpaired"] == ["lone_R1.fastq.gz"], pairs)
        check("NCBI accession recognised (GCA_/GCF_), anything else is a path",
              P.is_accession("GCF_000001405.40") and P.is_accession("GCA_947568885.1") and not P.is_accession("/x/ref.fa"))

        m = (ROOT / "backend" / "main.py").read_text()
        check("main.py: POPGEN branch, pg_* settings, licence check by marker",
              'elif marker == "POPGEN"' in m and "pg_reference" in m and "popgen_pipeline.py" in m)
        lic = (ROOT / "backend" / "license.py").read_text()
        check("licence: PopGen on bit 10, earlier bits unchanged", '("PopGen",    10)' in lic and '("Shotgun",   9)' in lic)
        fe = (ROOT / "frontend-beta" / "index.html").read_text()
        check("console: menu item, form spec and settings rows", 'key:"PopGen"' in fe and "function popgenSpec" in fe
              and "pg_caller" in fe)
        sh = (ROOT / "setup_popgen.sh").read_text()
        pp = (ROOT / "backend" / "popgen_pipeline.py").read_text()
        check("ddRAD / RAD-seq: no duplicate marking, deeper pileup, passed from the form",
              'choices=["wgs", "ddrad"]' in pp and "rad=A.library == \"ddrad\"" in pp and "-d {max_depth}" in pp
              and '"--library", params.pg_library' in m and '"pg_library"' in fe)
        check("setup_popgen.sh: every tool in one env (ngamp-popgen)", all(t in sh for t in (
            "fastp", "bwa-mem2", "samtools", "bcftools", "plink2", "admixture", "structure", "iqtree", "gatk4",
            "ncbi-datasets-cli")))
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
