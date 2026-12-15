#!/usr/bin/env python3
"""ONT-WGS v1.2: assembly FASTA as input, CARD, 7-gene MLST tree, autoMLST-style core-gene
tree, COG categories, CGView map (wgs_extras.py) — the parts that run without the bioinformatics tools."""
import json
import re
import shutil
import sys
import tempfile
import traceback
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:300]}"))
    if not cond:
        FAILS.append(name)


def main():
    print("ONT-WGS: assembly input, CARD, MLST / core-gene trees, CGView")
    tmp = Path(tempfile.mkdtemp(prefix="wgsx_"))
    try:
        import ont_wgs_pipeline as OW
        import wgs_extras as WX
        import wgs_report as WR

        # ── assembly input: grouping and headers ───────────────────────────
        g = OW.group_assemblies(["OP-SCN5_assembly.fasta", "L21.contigs.fna.gz", "X_consensus.fa"])
        check("assembly names drop assembler suffixes",
              sorted(x["sample"] for x in g) == ["L21", "OP-SCN5", "X"], [x["sample"] for x in g])
        g = OW.group_assemblies(["a/assembly.fasta", "b/assembly.fasta"],
                                {"a/assembly.fasta": "Sample_A", "b/assembly.fasta": "Sample_B"})
        check("same generic file name in two folders -> folder names",
              sorted(x["sample"] for x in g) == ["A", "B"], [x["sample"] for x in g])
        check("every assembly group is flagged", all(x.get("assembly") for x in g))
        h = OW.header_info("contig_1 length=5000 depth=45.5x circular=true")
        check("Unicycler header: depth + circular", h["cov"] == 45.5 and h["circular"], h)
        h = OW.header_info("NODE_3_length_5000_cov_12.4")
        check("SPAdes header: coverage, linear", h["cov"] == 12.4 and not h["circular"], h)
        check("NCBI 'complete genome' = circular",
              OW.header_info("NC_000913.3 Escherichia coli K-12 complete genome")["circular"])

        inp = tmp / "in"
        inp.mkdir()
        seq = ("ACGT" * 2000)
        OW.write_fasta(inp / "ISO1_assembly.fasta", [("c1 depth=30x", seq), ("short", "ACGT")])
        (inp / "reads.txt").write_text("not a fastq")
        gr = OW.load_groups(inp, {}, "auto")
        check("auto: FASTA only -> assembly groups",
              len(gr) == 1 and gr[0].get("assembly") and gr[0]["sample"] == "ISO1", gr)
        check("reads mode ignores FASTA", OW.load_groups(inp, {}, "reads") == [])
        gr2 = OW.load_groups(inp, {gr[0]["key"]: "Renamed"}, "auto")
        check("sample rename from the UI applies to assemblies", gr2[0]["sample"] == "Renamed", gr2)
        res = {}
        wd = tmp / "work" / "ISO1"
        wd.mkdir(parents=True)
        draft, info, sig = OW.supplied_assembly(gr[0], inp, wd, res, lambda f, l: None)
        recs = list(OW.read_fasta(draft))
        check("contigs < 200 bp dropped, depth kept from the header",
              len(recs) == 1 and info[recs[0][0]]["cov"] == 30.0, (recs[:1], info))
        check("result marks the supplied assembly",
              res.get("input_type") == "assembly" and res.get("reads_raw") == {}, res)

        # ── MLST tree helpers ──────────────────────────────────────────────
        t = WX.parse_mlst_alleles("adk(10) fumC(~11) gyrB(4?) icd(-) mdh(8)")
        check("mlst allele tokens parsed", t == {"adk": "10", "fumC": "~11", "gyrB": "4?",
                                                  "icd": "-", "mdh": "8"}, t)
        check("allele numbers: exact, novel, partial, missing",
              [WX.allele_number(t[k]) for k in ("adk", "fumC", "gyrB", "icd")] == [10, 11, 4, None])
        prof = [{"st": i, "alleles": a, "cc": ""} for i, a in enumerate(
            [[1, 1, 1], [1, 1, 2], [1, 1, 3], [1, 2, 2], [5, 5, 5], [1, 9, 9]], 1)]
        cl = WX.closest_sts([1, 1, 1], prof, 4)
        check("closest STs: identical first, then by shared alleles; no unrelated ST",
              [p["st"] for p in cl][0] == 1 and 5 not in [p["st"] for p in cl]
              and all(cl[i]["shared"] >= cl[i + 1]["shared"] for i in range(len(cl) - 1)), cl)
        sd = tmp / "scheme" / "demo"
        sd.mkdir(parents=True)
        (sd / "demo.txt").write_text("ST\tgA\tgB\tclonal_complex\n1\t1\t2\tCC1\n2\t1\t3\t\n")
        genes, profs = WX.read_profiles(sd)
        check("profile table: genes without the CC column, CC kept",
              genes == ["gA", "gB"] and profs[0]["cc"] == "CC1" and profs[1]["alleles"] == [1, 3],
              (genes, profs))

        # ── core-gene tree helpers ─────────────────────────────────────────
        WX.bind(find_tool=OW.find_tool, run=OW.run, log=OW.log, warn=OW.warn,
                read_fasta=OW.read_fasta, write_fasta=OW.write_fasta,
                fetch_genome=lambda a, c: None, run_abricate=OW.run_abricate)
        bd = tmp / "busco" / "bacteria_odb10"
        (bd / "hmms").mkdir(parents=True)
        (bd / "hmms" / "m1.hmm").write_text("HMMER3/f m1\n//\n")
        (bd / "hmms" / "m2.hmm").write_text("HMMER3/f m2\n//\n")
        (bd / "scores_cutoff").write_text("m1\t100\nm2\t50\n")
        (bd / "links_to_ODB10.txt").write_text("m1\tRibosomal protein L2\turl\n")
        WX.build_busco_hmm(bd)
        cut, desc = WX.busco_info(bd)
        check("BUSCO markers: concatenated HMM, cut-offs, names",
              (bd / "bacteria_odb10.hmm").read_text().count("HMMER3") == 2 and cut["m2"] == 50
              and desc["m1"] == "Ribosomal protein L2")
        tbl = tmp / "x.tbl"
        tbl.write_text("# comment\n"
                       "p1 - m1 - 1e-50 200 0 0\n"           # single copy, above cut-off
                       "p2 - m2 - 1e-30 80 0 0\np3 - m2 - 1e-30 78 0 0\n"   # paralogue pair
                       "p4 - m3 - 1e-9 10 0 0\n")             # below (unknown cut-off 0 * .9 -> kept)
        faa = tmp / "x.faa"
        faa.write_text(">p1\nM\n")
        import os
        os.utime(faa, (1, 1))
        hits = WX.marker_hits(faa, bd, cut, 1, tmp / "l.log", tbl) if OW.find_tool("hmmsearch") \
            else None
        if hits is None:          # no hmmsearch here: parse the cached table directly
            OW._TOOL_CACHE["hmmsearch"] = OW.Tool("hmmsearch", Path("/bin/true"), Path("/bin"))
            hits = WX.marker_hits(faa, bd, cut, 1, tmp / "l.log", tbl)
            OW._TOOL_CACHE.pop("hmmsearch", None)
        check("marker hits: single copy kept, paralogues dropped",
              hits.get("m1") == "p1" and "m2" not in hits, hits)

        # ── CGView XML ─────────────────────────────────────────────────────
        gff = tmp / "a.gff3"
        gff.write_text("##gff-version 3\nc1\tBakta\tCDS\t10\t400\t.\t+\t0\tID=a;gene=dnaA;"
                       "Dbxref=COG:COG0593,COG:L\nc1\tBakta\ttRNA\t500\t570\t.\t-\t.\tID=b\n"
                       "##FASTA\n>c1\nACGT\n")
        feats = WX.read_gff_features(gff)
        check("Bakta GFF: CDS with COG category, tRNA", len(feats) == 2 and feats[0]["cog"] == "L",
              feats)
        xml, info = WX.cgview_xml("S1 — test", [("c1", seq), ("c2", seq[:3000])], feats,
                                  [("card", "c1", 20, 300, "+", "tet(38)"),
                                   ("vf", "c2", 5, 50, "-", "")], "S1 — Staph·test")
        ok_xml = True
        try:
            ET.fromstring(xml.encode("latin-1"))
        except Exception as e:
            ok_xml = e
        check("CGView XML parses and is ASCII (CGView reads ISO-8859-1)",
              ok_xml is True and all(ord(c) < 128 for c in xml), ok_xml)
        check("CGView map length = all contigs end to end", info["length"] == len(seq) + 3000, info)
        check("CARD hit drawn with its label", 'label="tet(38)"' in xml)
        check("Bakta GFF keeps the locus tag / ID", feats[0]["id"] == "a", feats[0])

        # ── COG (COGclassifier output → letters, map colours) ─────────────
        sd = tmp / "cogS"
        (sd / "cog").mkdir(parents=True)
        (sd / "cog" / "cog_classify.tsv").write_text(
            "QUERY_ID\tCOG_ID\tCDD_ID\tEVALUE\tIDENTITY\tGENE_NAME\tCOG_NAME\tCOG_LETTER\tCOG_DESCRIPTION\n"
            "LT_1\tCOG0593\t223666\t1e-50\t40\tdnaA\tx\tL\tReplication\n"
            "c1_2\tCOG0001\t1\t1e-9\t30\tg\tx\tE\tAmino acid\n")
        (sd / "cog" / "proteins_prodigal.faa").write_text(
            ">c1_1 # 10 # 400 # 1 # ID=1_1\nMK\n>c1_2 # 600 # 900 # -1 # ID=1_2\nMK\n")
        pf = WX.prodigal_feats(sd / "cog" / "proteins_prodigal.faa")
        check("prodigal headers -> CDS features",
              [(f["contig"], f["start"], f["end"], f["strand"], f["id"]) for f in pf]
              == [("c1", 10, 400, "+", "c1_1"), ("c1", 600, 900, "-", "c1_2")], pf)
        check("cog_classify.tsv read (query -> letter)",
              WX.read_cog_letters(sd) == {"LT_1": "L", "c1_2": "E"}, WX.read_cog_letters(sd))
        ff = [{"contig": "c1", "start": 10, "end": 400, "strand": "+", "type": "CDS", "gene": "",
               "cog": "", "id": "LT_1"},
              {"contig": "c1", "start": 600, "end": 850, "strand": "-", "type": "CDS", "gene": "",
               "cog": "", "id": "LT_2"},
              {"contig": "c1", "start": 1000, "end": 1070, "strand": "+", "type": "tRNA", "gene": "",
               "cog": "", "id": "LT_3"}]
        n = WX.apply_cog_letters(ff, sd)
        check("COG letters onto the map: by locus tag, else by stop codon (prodigal start differs)",
              n == 2 and [f["cog"] for f in ff] == ["L", "E", ""], ff)
        check("every COG letter has a map colour and a name",
              all(l in WX.COG_COLORS and l in WX.COG_NAMES for l in "ABCDEFGHIJKLMNOPQRSTUVWXYZ"))
        check("COG runs before CGView", WX.ALL_TOOLS.index("cog") < WX.ALL_TOOLS.index("cgview"))

        # ── report sections ────────────────────────────────────────────────
        nwk = "((A (this isolate):0.1,B:0.2)90:0.1,(C:0.1,D:0.3):0.1);"
        r = {"sample": "A", "status": "ok", "input_type": "assembly", "input_file": "A.fasta",
             "identification": {"species": "Staphylococcus aureus"}, "assembly":
             {"total_length": 8000, "contigs": 1, "circular": 1, "mean_depth": None},
             "contigs": [{"contig": "A_c1", "length": 8000, "gc": 50, "depth": "", "circular": True,
                          "type": "contig"}],
             "mlst": {"scheme": "saureus", "st": "8", "alleles": "arcC(3)"},
             "mlst_tree": {"status": "ok", "newick": "((A (ST8):0.1,ST8:0.1):0.1,(ST9:0.1,ST10:0.2):0.1);",
                           "method": "m", "isolates": ["A (ST8)"], "n_sts": 3, "genes": ["arcC"],
                           "closest": [{"st": 8, "clonal_complex": "", "shared_alleles": 7,
                                        "profile": "arcC(3)"}]},
             "core_tree": {"status": "ok", "newick": nwk, "method": "core", "isolates":
                           ["A (this isolate)"], "markers": ["Ribosomal protein L2"]},
             "card": [{"gene": "norA (S. aureus)", "drug_class": "fluoroquinolone",
                       "identity": "99", "coverage": "100", "contig": "A_c1"}],
             "cog": {"status": "ok", "source": "prodigal", "n_proteins": 100, "n_classified": 80,
                     "counts": [{"letter": "J", "count": 50, "group": "INFORMATION STORAGE AND PROCESSING",
                                 "description": "Translation, ribosomal structure and biogenesis",
                                 "color": "#FCCCFC"},
                                {"letter": "E", "count": 30, "group": "METABOLISM",
                                 "description": "Amino acid transport and metabolism", "color": "#CCFCFC"},
                                {"letter": "K", "count": 0, "group": "INFORMATION STORAGE AND PROCESSING",
                                 "description": "Transcription", "color": ""}]}}
        html = WR.section_sample(r)
        check("report: COG table (categories with genes only, % of classified)",
              "Functional categories (COG)" in html and "62.5%" in html and "Transcription" not in html
              and "80 of 100" in html, re.findall(r"Functional categories.{0,300}", html))
        check("report: MLST tree, core-gene tree, CARD table",
              "MLST tree" in html and "Core-gene phylogeny" in html and "norA (S. aureus)" in html)
        check("report: supplied assembly instead of read QC",
              "supplied as an assembly" in html and "FASTQ file(s) merged" not in html)
        check("report: no depth shown as '—x'", "—x" not in html)
        out = tmp / "res"
        (out / "samples" / "A").mkdir(parents=True)
        (out / "wgs_results.json").write_text(json.dumps([r]))
        (out / "summary.json").write_text(json.dumps({"input": "assembly", "settings": {},
                                                      "tool_versions": {}, "databases": {}}))
        full = WR.build_html(out)
        check("report builds for an assembly-only run",
              "genome assemblies supplied" in full and "Typing trees, CARD" in full)
        check("report methods and files name COGclassifier",
              "COGclassifier" in full and "cog_categories.csv" in full)
        import wgs_customer_report as WC
        used = set()
        ch = WC._cog("A", r, tmp / "pkg", used)
        check("customer report: COG section, references",
              "Functional categories (COG)" in ch and {"cogclassifier", "cog", "cdd"} <= used
              and "Transcription" not in ch, ch[:300])

        # ── v2.54: genome map of the annotated genes, ANIb top 10, core tree 15-20, per-sample report
        gff2 = tmp / "b.gff3"
        gff2.write_text("##gff-version 3\n"
                        "c1\tBakta\tCDS\t10\t400\t.\t+\t0\tID=a;locus_tag=a;gene=dnaA;product=chromosomal%20replication%20initiator\n"
                        "c1\tBakta\tCDS\t500\t900\t.\t-\t0\tID=b;locus_tag=b;product=hypothetical%20protein\n"
                        "c1\tBakta\trRNA\t1000\t2500\t.\t+\t.\tID=c;product=16S%20ribosomal%20RNA\n")
        f2 = WX.read_gff_features(gff2)
        check("GFF: product and gene read (URL-decoded)",
              f2[0]["product"] == "chromosomal replication initiator" and f2[0]["gene"] == "dnaA", f2[0])
        xg, ig = WX.cgview_xml("S1", [("c1", seq)], f2, [], "S1", mode="genes")
        xc, ic = WX.cgview_xml("S1", [("c1", seq)], f2, [], "S1", mode="cog")
        ok2 = True
        try:
            ET.fromstring(xg.encode("latin-1"))
        except Exception as e:
            ok2 = e
        check("genes map: parses, named gene labelled, hypothetical grey, 16S named",
              ok2 is True and 'label="dnaA"' in xg and WX.HYPO in xg and 'label="16S rRNA"' in xg
              and ig.get("labelled_genes") == 1 and ig.get("hypothetical") == 1, (ok2, ig))
        check("COG map: no gene labels, no hypothetical colour",
              'label="dnaA"' not in xc and "hypothetical protein" not in xc)
        many = [{"contig": "c1", "start": i * 10 + 1, "end": i * 10 + 9, "strand": "+", "type": "CDS",
                 "gene": f"g{i}", "cog": "", "product": "kinase", "id": f"x{i}"} for i in range(500)]
        lab = WX._gene_labels(many, {"c1": 0}, 5000, n=20)
        check("genes map: at most n labels, spread evenly", 15 <= len(lab) <= 20, len(lab))
        r2 = dict(r, typestrain={"type_strains": [
            {"organism": f"Bacillus sp{i}", "strain": f"DSM {i}", "accession": f"GCF_{i:09d}.1",
             "anib": 99.0 - i * 2.5, "anib_cov_q": 80} for i in range(12)]})
        top = WR.section_anib_top(r2)
        check("Species identification by ANIb: top 10, best first, interpretation",
              top.count("<tr>") - 1 == 10 and "Bacillus sp0" in top and "Bacillus sp10" not in top
              and "same species" in top and "different species" in top, top[:400])
        check("section_sample shows the ANIb top 10", "Species identification by ANIb" in WR.section_sample(r2))
        a = OW.parse_args(["--input", "x", "--output", "y"])
        check("pipeline: core-gene tree 20 genomes, both genome maps by default",
              a.core_max == 20 and a.cgview_modes == "cog,genes", (a.core_max, a.cgview_modes))
        import inspect
        import wgs_taxonomy as WTX
        check("type strains: skani screen down to 70 % ANI, filled to ts_max, more genera when short",
              WTX.SKANI_SCREEN == 70 and '"-s", SKANI_SCREEN' in inspect.getsource(WTX.typestrain_analysis)
              and "p.get(\"skani_ani\") is None" in inspect.getsource(WTX.typestrain_analysis)
              and "cands[:5]" in inspect.getsource(WTX.typestrain_analysis))
        check("core-gene tree: other strains of the species to reach 15-20 genomes",
              WX.CORE_MAX == 20 and "species_genomes" in inspect.getsource(WX.run_extras))
        cg_r = dict(r, cgview={"status": "ok", "files": {}, "genes": {"status": "ok", "files": {}}})
        check("report: a run without map files shows no map", WR.figure_cgview(cg_r, tmp, "both") == "")
        main_py2 = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        check("main.py: one WGS report per sample (zip), genome-map choice, per-sample view",
              all(x in main_py2 for x in ("_wgs_reports_zip", "per_sample", "genome_map=req.genome_map",
                                          "def wgs_report_html(job_id: str, sample: str = \"\"", '"--core_max"',
                                          '"--cgview_modes"')))
        fe2 = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("console: report per sample / genome map in the panel, sample picker on the results page, settings",
              all(x in fe2 for x in ("data-wsplit", "data-gmap", "per_sample:", "wgSmp", "wgMap",
                                     "wgs_core_max", "wgs_cgview_modes")))

        # customer report with a core-gene tree (its genome count is an int: html.escape needs a str)
        rc = tmp / "rc"
        (rc / "samples" / "A").mkdir(parents=True)
        rr = dict(r, core_tree=dict(r["core_tree"], n_genomes=20))
        (rc / "samples" / "A" / "result.json").write_text(json.dumps(rr))
        (rc / "wgs_results.json").write_text(json.dumps([rr]))
        (rc / "summary.json").write_text("{}")
        try:
            hc = WC.build_html(rc, "A", tmp / "rcpkg")
            okc = "from 20 genomes" in hc and "Core-gene phylogeny (autoMLST-style)" in hc
        except Exception as e:
            okc = e
        check("customer report: core-gene tree under MLST with its genome count", okc is True, okc)

        # result previews on the job page (WGS)
        import result_preview_more as RPM
        pvw = RPM.build(rc, "wgs", use_cache=False)
        tw = [x["title"] for x in pvw["sections"]]
        check("job page previews (WGS): summary, assembly, taxonomy with the core-gene tree, AMR",
              tw[0] == "Summary" and "4.Taxonomy and 5.ANI" in tw and any(
                  "core-gene" in (i.get("title") or "") for x in pvw["sections"] for i in x["items"]), tw)

        # Report (PDF / Word), one per sample: the helper runs outside the /report endpoint (no _out_of there)
        import re as _re2, zipfile as _zf2
        mp = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        a_, b_ = mp.index("def _wgs_reports_zip("), mp.index("\ndef ", mp.index("def _wgs_reports_zip(") + 10)

        class _FR:
            def __init__(self, path, **k):
                self.path = path
        nsz = {"re": _re2, "sys": sys, "shutil": shutil, "Path": Path, "jobs": {"J1": {"job_name": "Run"}},
               "FileResponse": _FR, "JSONResponse": lambda **k: k}
        exec(mp[a_:b_], nsz)
        from types import SimpleNamespace as _SN
        zr = nsz["_wgs_reports_zip"](WR, [("J1", "A")], _SN(format="pdf", title=None, company="", subtitle=None,
                                                          genome_map="both"), "app", {"J1": rc})
        names = _zf2.ZipFile(zr.path).namelist() if hasattr(zr, "path") else []
        check("one report per sample: a zip of <sample>_report.pdf, no error file",
              (names == ["A_report.pdf"]) or (not hasattr(zr, "path") and zr.get("status_code") == 501), (names, zr))

        # ── v2.68: MLST / core-gene tree per sample or together ───────────
        tout = tmp / "scope"
        for n in ("A", "B", "C"):
            (tout / "samples" / n).mkdir(parents=True, exist_ok=True)
            (tout / "samples" / n / f"{n}_assembly.fasta").write_text(">c\nACGT\n")
        calls = {"mlst": [], "core": []}
        _mt, _ct = WX.mlst_tree, WX.core_tree

        def _fake_mlst(samples, out_dir, *a, **k):
            calls["mlst"].append(([x["sample"] for x in samples], str(out_dir)))
            return {x["sample"]: {"status": "ok", "isolates": [x["sample"] + " (ST1)" for x in samples]}
                    for x in samples}

        def _fake_core(groups, out_dir, *a, **k):
            calls["core"].append(([[x[0] for x in g["isolates"]] for g in groups], str(out_dir)))
            return {x[0]: {"status": "ok", "isolates": [y[0] + " (this isolate)" for y in g["isolates"]]}
                    for g in groups for x in g["isolates"]}
        try:
            WX.mlst_tree, WX.core_tree = _fake_mlst, _fake_core
            rs = [{"sample": n, "status": "ok", "mlst": {"scheme": "bsubtilis", "st": "1"},
                   "identification": {"genus": "Bacillus", "species": "Bacillus subtilis"}} for n in ("A", "B", "C")]
            WX.run_extras(rs, tout, ["mlst_tree", "core_tree"], 1, tmp / "cache", tmp / "db", tmp / "x.log",
                          tree_scope="sample")
            per = dict(calls)
            calls = {"mlst": [], "core": []}
            rs2 = [dict(r) for r in rs if r["sample"] != "B"]
            WX.run_extras(rs2, tout, ["mlst_tree", "core_tree"], 1, tmp / "cache", tmp / "db", tmp / "x.log",
                          tree_scope="together")
            tog = dict(calls)
        finally:
            WX.mlst_tree, WX.core_tree = _mt, _ct
        check("trees per sample: one MLST and one core-gene tree for each sample, in per_sample folders",
              [c[0] for c in per["mlst"]] == [["A"], ["B"], ["C"]] and "per_sample" in per["mlst"][0][1]
              and per["core"][0][0] == [["A"], ["B"], ["C"]] and per["core"][0][1].endswith("per_sample")
              and rs[0]["mlst_tree"]["scope"] == "sample", per)
        check("trees together: only the samples given (A, C) share one tree per scheme / genus",
              tog["mlst"] == [(["A", "C"], str(tout / "mlst_tree"))] and tog["core"][0][0] == [["A", "C"]]
              and rs2[0]["core_tree"]["scope"] == "together" and len(rs2[0]["core_tree"]["isolates"]) == 2, tog)
        ax = OW.parse_args(["--input", "x", "--output", "y"])
        check("pipeline: --tree_scope, one tree per sample by default", ax.tree_scope == "sample")
        mp2 = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        fe2 = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("main.py + console: tree scope in New job and on the Typing trees panel with ticked samples",
              'wgs_tree_scope:       str   = "sample"' in mp2 and '"--tree_scope", "together" if req.tree_scope' in mp2
              and "together with {n - 1} other sample(s)" in mp2 and '"wgs_tree_scope"' in fe2
              and "data-wgx-scope" in fe2 and "tree_scope: scope" in fe2 and "samples: sams" in fe2)
        check("Download results: 'One combined result' only for amplicon runs; WGS starts on one zip per sample",
              '(D.kind !== "amplicon" ? "" : \'<label title="The chosen samples together' in fe2
              and 'if(D.kind !== "amplicon" && opt.combined){ opt.combined = false; opt.split = true; }' in fe2)
        import wgs_customer_report as WCR
        check("customer report names the other isolates sharing a tree",
              "B (ST1)" in WCR._with_others("A", {"isolates": ["A (ST1)", "B (ST1)"]})
              and WCR._with_others("A", {"isolates": ["A (ST1)"]}) == "")

        # ── wiring ─────────────────────────────────────────────────────────
        a = OW.parse_args(["--input", "x", "--output", "y", "--input_type", "assembly",
                           "--skip_core_tree", "--skip_cog"])
        check("pipeline flags", a.input_type == "assembly" and a.skip_core_tree and not a.skip_card
              and a.skip_cog)
        check("COGclassifier looked for in ngamp-typing",
              "ngamp-typing" in OW.TOOL_ENVS.get("COGclassifier", []))
        main_py = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        check("main.py: input type, extras flags and the add-on endpoint",
              all(x in main_py for x in ('wgs_input_type', '"--skip_core_tree"', '/wgs/{job_id}/extras',
                                         "ASM_EXTS", "group_assemblies", '"--skip_cog"', '"cog": "COG')))
        fe = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("console: input choice, extras settings, job-page panel",
              all(x in fe for x in ("wgKind", "wgs_run_core_tree", "wgsExtrasPanel", "wgs_input_type",
                                    "wgs_run_cog")))
        st = (ROOT / "setup_wgs.sh").read_text()
        check("setup_wgs.sh: ngamp-typing env and BUSCO markers",
              "ngamp-typing" in st and "bacteria_odb10" in st)
        check("setup_wgs.sh: cogclassifier in ngamp-typing, COG resources",
              "cogclassifier" in st and "COGclassifier" in st and '"$WGS_DB/cog"' in st)
    except Exception:
        traceback.print_exc()
        FAILS.append("wgs extras: exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
