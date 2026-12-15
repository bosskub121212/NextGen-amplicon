#!/usr/bin/env python3
"""WGS of fungal isolates (--kingdom fungi; wgs_fungi.py): ITS cut from the rDNA, BUSCO
completeness (compleasm), AUGUSTUS models, contig types, fungal genera at NCBI, the run and
customer reports, the delivery package and the wiring. No external tools, no network."""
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
    print("WGS fungi: ITS, BUSCO, AUGUSTUS, reports, package, wiring")
    tmp = Path(tempfile.mkdtemp(prefix="wgsfung_"))
    try:
        import ont_wgs_pipeline as OW
        import wgs_fungi as WF
        import wgs_taxonomy as WT
        import wgs_report as WR
        import wgs_customer_report as WC
        import wgs_package as WP

        # ── ITS between 18S and 28S, both strands; collapsed copies once ────
        left, its, right = "A" * 200, "CGTA" * 120, "T" * 200
        ctg = "G" * 100 + left + its + right + "G" * 100
        e18, s28 = 100 + 200, 100 + 200 + len(its) + 1
        feats = [{"contig": "c1", "strand": "+", "name": "18S_rRNA", "start": 101, "end": e18},
                 {"contig": "c1", "strand": "+", "name": "28S_rRNA", "start": s28, "end": s28 + 199}]
        out = WF.extract_its(feats, {"c1": ctg}, "Y1")
        check("ITS cut between 18S and 28S with 60 bp of both", len(out) == 1 and its in out[0][1]
              and len(out[0][1]) == s28 - e18 + 2 * 60 + 1, [len(x[1]) for x in out])
        rc = ctg.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        L = len(ctg)
        feats_m = [{"contig": "c2", "strand": "-", "name": "18S_rRNA", "start": L - e18 + 1, "end": L - 100},
                   {"contig": "c2", "strand": "-", "name": "28S_rRNA", "start": L - s28 - 198, "end": L - s28 + 1}]
        out2 = WF.extract_its(feats + feats_m, {"c1": ctg, "c2": rc}, "Y1")
        check("minus strand: reverse-complemented, identical copy kept once", len(out2) == 1, len(out2))

        # ── compleasm summary, AUGUSTUS model, contigs, bacterial share ───
        bu = WF.parse_compleasm_summary("S:93.20%, 2072\nD:2.10%, 47\nF:0.50%, 11\nI:0.00%, 0\nM:4.20%, 93\nN:2223\n",
                                        "saccharomycetes_odb12")
        check("compleasm summary: %, counts, complete = S + D",
              bu["single"] == 93.2 and bu["duplicated_n"] == 47 and bu["n"] == 2223 and bu["complete"] == 95.3, bu)
        check("AUGUSTUS model from the genus", WF.pick_model("Aspergillus", set())[0] == "aspergillus_nidulans"
              and WF.pick_model("Saccharomyces", set())[0] == "saccharomyces_cerevisiae_S288C")
        check("AUGUSTUS model: the run's setting wins", WF.pick_model("Aspergillus", set(), "fusarium")[0] == "fusarium")
        check("AUGUSTUS model: unknown basidiomycete / filamentous fallbacks",
              WF.pick_model("Cryptococcus", set())[1] and WF.pick_model("Zzz", set(), lineage={})[0] == "aspergillus_nidulans")
        han = {"phylum": "Ascomycota", "subphylum": "Saccharomycotina", "class": "Saccharomycetes",
               "order": "Phaffomycetales", "family": "Wickerhamomycetaceae"}
        cand = dict(han, **{"class": "Pichiomycetes", "order": "Serinales"})
        trem = {"phylum": "Basidiomycota", "subphylum": "Agaricomycotina", "class": "Tremellomycetes",
                "order": "Trichosporonales"}
        check("AUGUSTUS model from the genus' lineage, not Aspergillus for every unlisted genus (Hansenula anomala, "
              "a Serinales yeast, a Tremellomycetes yeast; Vanrija from the table)",
              WF.pick_model("Hansenula", set(), lineage=han)[0] == "saccharomyces_cerevisiae_S288C"
              and WF.pick_model("Kodamaea", set(), lineage=cand)[0] == "pichia_stipitis"
              and WF.pick_model("Solicoccozyma", set(), lineage=trem)[0] == "cryptococcus_neoformans_neoformans_B"
              and WF.pick_model("Vanrija", set(), lineage={})[0] == "cryptococcus_neoformans_neoformans_B"
              and WF.pick_model("Hansenula", set(), lineage={})[0] == "saccharomyces_cerevisiae_S288C",
              [WF.pick_model(g, set(), lineage=l) for g, l in (("Hansenula", han), ("Kodamaea", cand))])
        gw = WF.gene_warning({"genes": 578, "model": "aspergillus_nidulans", "chunks": 16, "chunks_failed": 0},
                             20_360_963, [{"lineage": "fungi_odb12", "mode": "genome", "complete": 78.2},
                                          {"lineage": "fungi_odb12", "mode": "proteins", "complete": 1.6}])
        gok = WF.gene_warning({"genes": 8644, "model": "x", "chunks": 16, "chunks_failed": 0}, 22_761_928,
                              [{"lineage": "fungi_odb12", "mode": "genome", "complete": 96.5},
                               {"lineage": "fungi_odb12", "mode": "proteins", "complete": 91.1}])
        check("gene prediction note: too few genes per Mb / proteome BUSCO far below the assembly's (W_anomalus); "
              "none for a good run (YE-1)", "28 per Mb" in gw and "1.6 %" in gw and gok == "", (gw, gok))
        mode, lab = WF.lsu_database({}, tmp / "nodb")
        check("D1/D2 database: NCBI fungal 28S RefSeq (type / reference material), not LSU_eukaryote_rRNA",
              mode == "web:28S_fungal_sequences" and "type and reference material" in lab, (mode, lab))
        cs = [{"contig": "c1", "length": 80_000, "circular": True, "gc": 17},
              {"contig": "c2", "length": 2_000_000, "circular": False, "gc": 38},
              {"contig": "c3", "length": 900_000, "circular": True, "gc": 38},
              {"contig": "chrI", "length": 230_000, "circular": True, "gc": 39}]
        WF.classify_contigs_fungi(cs)
        check("mitochondrial genome: 15-250 kb, circular, AT-rich; a small 'complete' chromosome is not; no plasmids",
              [c["type"] for c in cs] == ["mitochondrial (putative)", "contig", "contig", "contig"], cs)
        check("bacterial k-mer share", WF.bacterial_share([{"f_query": 0.004}, {"f_query": "0.01"}]) == 0.01)

        # ── fungal genera at NCBI (not the insect Bacillus, not a bacterium) ─
        real = WT.ncbi_json
        rep = {"reports": [
            {"taxonomy": {"tax_id": 1, "rank": "GENUS", "classification": {"domain": {"name": "Bacteria"},
                                                                           "kingdom": {"name": ""}}}},
            {"taxonomy": {"tax_id": 2, "rank": "GENUS", "classification": {"domain": {"name": "Eukaryota"},
                                                                           "kingdom": {"name": "Fungi"}}}}]}
        WT.ncbi_json = lambda path, timeout=60: rep
        try:
            c = tmp / "cache"
            b = WT.genus_taxid("Testus", c)[0]
            f = WT.genus_taxid("Testus", c, "fungi")[0]
        finally:
            WT.ncbi_json = real
        check("genus taxid by kingdom: bacteria → bacterial, fungi → fungal (cached apart)", b == 1 and f == 2, (b, f))

        # ── a fungal result: run report, customer report, package ─────────
        S = "Y1"
        res_dir = tmp / "run"
        sd = res_dir / "samples" / S
        (sd / "genes").mkdir(parents=True)
        (sd / "busco").mkdir()
        (sd / f"{S}_assembly.fasta").write_text(">c1\n" + ctg + "\n")
        (sd / f"{S}_ITS.fasta").write_text(">Y1_ITS_1\n" + its + "\n")
        (sd / "genes" / f"{S}.gff3").write_text("##gff-version 3\n")
        (sd / "genes" / f"{S}.faa").write_text(">g1\n" + "M" * 300 + "\n>g2\n" + "M" * 150 + "\n")
        (sd / "busco" / "busco_summary.txt").write_text("S:93.20%, 2072\n")
        r = {"sample": S, "status": "ok", "kingdom": "fungi", "input_type": "assembly", "input_file": "Y1.fasta",
             "identification": {"species": "Saccharomyces cerevisiae", "genus": "Saccharomyces",
                                "method": "ITS BLAST (NCBI ITS RefSeq)", "its_level": "species (ambiguous)",
                                "its_identity": 98.1, "its_coverage": 96, "accession": "NR_111007.1",
                                "call": "ITS: species (ambiguous)", "its_tied": ["Saccharomyces paradoxus"]},
             "rrna": {"n18S": 2, "n28S": 2, "n5S": 6, "its_copies": 1},
             "its": {"db": "NCBI ITS RefSeq (local)", "copies": [{"id": "Y1_ITS_1", "length": 876, "location": "c1",
                     "hits": [{"accession": "NR_111007.1", "species": "Saccharomyces cerevisiae", "strain": "CBS 1171",
                               "pident": 99.9, "query_coverage": 100, "alignment_length": 870, "evalue": 0.0,
                               "type_material": True}]}]},
             "typestrain": {"type_strains": [{"organism": "Saccharomyces cerevisiae", "strain": "CBS 1171",
                                              "accession": "GCA_1.1", "skani_ani": 99.6}],
                            "verdict": {"level": "known", "call": "known species", "species": "Saccharomyces cerevisiae",
                                        "text": "Saccharomyces cerevisiae — ANI (skani) 99.60 %"},
                            "genome_tree": "((Y1 (this isolate):0.01,'Saccharomyces cerevisiae CBS 1171T GCA_1.1':0.01):0.05,"
                                           "(B:0.1,C:0.1):0.05);"},
             "busco": dict(bu), "genes": {"genes": 5800, "proteins": 5800, "mean_protein_length": 480,
                                          "exons_per_gene": 1.1, "coding_bp": 8_400_000, "model":
                                          "saccharomyces_cerevisiae_S288C", "model_reason": "model for Saccharomyces",
                                          "files": {"faa": str(sd / "genes" / f"{S}.faa")}},
             "bacterial_kmers_pct": 0.0,
             "assembly": {"total_length": len(ctg), "contigs": 1, "circular": 0},
             "contigs": [{"contig": "c1", "length": len(ctg), "gc": 40, "circular": False,
                          "type": "contig"}]}
        (sd / "result.json").write_text(json.dumps(r))
        (res_dir / "wgs_results.json").write_text(json.dumps([r]))
        (res_dir / "summary.json").write_text(json.dumps({"input": "assembly", "kingdom": "fungi", "settings": {},
                                                          "tool_versions": {}, "databases": {}}))
        html = WR.section_sample(r, res_dir)
        check("run report: ITS identification, ANI top table, BUSCO, AUGUSTUS; no MLST / AMR",
              "Species identification (ITS)" in html and "Completeness (BUSCO)" in html and "AUGUSTUS" in html
              and "closest 1 type strains" in html and "<h3>MLST</h3>" not in html
              and "Antimicrobial resistance" not in html, html[:300])
        full = WR.build_html(res_dir)
        check("run report builds for a fungal run", "BUSCO" in full and "fung" in full.lower())
        man = WP.build_package(res_dir, S, tmp / "pkg")
        files = set(man["files"])
        check("package: BUSCO summary, ITS FASTA + hits, AUGUSTUS genes",
              "3.Completeness/busco_summary.tsv" in files and f"4.Taxonomy/ITS/{S}_ITS.fasta" in files
              and "4.Taxonomy/ITS/its_blast_hits.tsv" in files and f"6.Annotation/AUGUSTUS/{S}.gff3" in files, files)
        ch = WC.build_html(res_dir, S, Path(man["dir"]))
        check("customer report: fungal sections (BUSCO, ITS table, genome tree, gene prediction, AMR not run)",
              "Estimates of genome completeness" in ch and "ITS (internal transcribed spacer)" in ch
              and "Table 4.2 Closest ITS sequences" in ch and "6. Gene prediction" in ch
              and "are not run for fungal isolates" in ch and "CheckM2 was not run" not in ch, ch[:400])
        check("customer report: references for compleasm, AUGUSTUS, ITS barcode",
              all(x in ch for x in ("compleasm", "AUGUSTUS: ab initio", "universal DNA barcode")))
        # v2.66: no AMR folder, read taxonomy without the tools that hold no fungi, assembly figures,
        # heterozygous / mixed warning, synonyms (NCBI Taxonomy; offline here: taxsyn.label replaced)
        check("package of a fungal isolate: no 7.AMR folder", "7.AMR" not in man["folders"]
              and not (Path(man["dir"]) / "7.AMR").exists(), man["folders"])
        rt = sd / "readtax"
        rt.mkdir()
        (rt / "readtax_info.json").write_text(json.dumps({"tools": [
            {"key": "centrifuge", "label": "Centrifuger", "status": "ok", "db": "cfr_hpv+gbsarscov2"},
            {"key": "gottcha2", "label": "GOTTCHA2", "status": "ok", "db": "gottcha2_db.species.fna"}]}))
        (rt / "read_taxonomy.tsv").write_text("Taxon\tCentrifuger (%)\tGOTTCHA2 (%)\nSaccharomyces cerevisiae\t0\t100\n"
                                              "Homo sapiens\t8.02\t0\nClostridium botulinum\t1.99\t0\n")
        (rt / "centrifuger_report.tsv").write_text("x\n")
        (rt / "gottcha2.tsv").write_text("x\n")
        r2 = json.loads((sd / "result.json").read_text())
        r2["busco"] = dict(r2["busco"], duplicated=27.1)
        r2["typestrain"]["type_strains"][0].update(skani_af_query=62.95, skani_af_ref=93.52)
        r2["contigs"] = [{"contig": f"c{i}", "length": 20000 + 997 * i, "gc": 33 + (i % 7), "depth": 40 + (i % 9) * 5}
                         for i in range(60)]
        (sd / "result.json").write_text(json.dumps(r2))
        import taxsyn
        _lab = taxsyn.label
        taxsyn.label = lambda name, prefer=(), limit=2, timeout=8.0: (
            ("Saccharomyces cerevisiae", ["Saccharomyces italicus"]) if name == "Saccharomyces cerevisiae" else (name, []))
        try:
            man2 = WP.build_package(res_dir, S, tmp / "pkg2")
            ch2 = WC.build_html(res_dir, S, Path(man2["dir"]))
        finally:
            taxsyn.label = _lab
        f2 = set(man2["files"])
        rtx = (Path(man2["dir"]) / "4.Taxonomy" / "Read-based Taxonomy" / "read_taxonomy.tsv").read_text()
        check("read taxonomy of a fungal isolate: Centrifuger (no fungi in its database) left out, README says why",
              "4.Taxonomy/Read-based Taxonomy/centrifuger_report.tsv" not in f2
              and "4.Taxonomy/Read-based Taxonomy/gottcha2.tsv" in f2 and "Centrifuger" not in rtx
              and "Homo sapiens" not in rtx and "GOTTCHA2" in rtx
              and "holds no fungi" in (Path(man2["dir"]) / "4.Taxonomy" / "Read-based Taxonomy" / "README.txt").read_text(),
              (sorted(x for x in f2 if "Read-based" in x), rtx))
        check("customer report: Nx / cumulative length and G+C x depth figures of the assembly",
              "Figure 2.1 Nx and cumulative length" in ch2 and "Figure 2.2 Each contig by G+C" in ch2
              and ch2.count("<polyline") >= 2 and "<circle" in ch2)
        check("customer report: ANI bar chart with the 95–96 % boundary, and why so few genomes were compared",
              "Figure 5.1 skani ANI of Y1" in ch2 and 'stroke-dasharray="4 3"' in ch2
              and "Only 1 type-material genome of the genus could be compared" in ch2
              and (Path(man2["dir"]) / "5.ANI").is_dir())
        check("customer report: warns of duplicated BUSCO genes / assembly not in the type genome (heterozygous or mixed)",
              "27.1 % of the BUSCO genes are present twice" in ch2 and "only 63 % of the assembly aligns" in ch2
              and "heterozygous diploid or hybrid" in ch2)
        idt = (Path(man2["dir"]) / "4.Taxonomy" / "identification.tsv").read_text()
        check("synonyms (NCBI Taxonomy) in the report and identification.tsv",
              "(syn. <i>Saccharomyces italicus</i>)" in ch2 and "Synonyms (NCBI Taxonomy)" in idt
              and "Saccharomyces italicus" in idt, idt)
        # ── v2.67: reads back to the assembly, mitochondrion, D1/D2, BUSCO sets, methods ─────────────────
        import wgs_qc_extra as WQ
        fs = WQ.parse_flagstat("14570584 + 0 in total (QC-passed reads + QC-failed reads)\n14570584 + 0 primary\n"
                               "0 + 0 secondary\n14421006 + 0 mapped (98.97% : N/A)\n14421006 + 0 primary mapped (98.97% : N/A)\n"
                               "14570584 + 0 paired in sequencing\n14102341 + 0 properly paired (96.79% : N/A)\n")
        ss = WQ.parse_samtools_stats("SN\tinsert size average:\t352.4\nSN\tinsert size standard deviation:\t88.1\n"
                                     "SN\taverage length:\t138\nSN\terror rate:\t2.345e-03\nIS\t300\t10\t10\t0\t0\n"
                                     "IS\t340\t900\t900\t0\t0\nIS\t400\t200\t200\t0\t0\n")
        check("reads back to the assembly: mapping rate, properly paired, insert size mean / SD / peak",
              fs["mapped_pct"] == 98.97 and fs["properly_paired_pct"] == 96.79 and ss["insert_mean"] == 352.4
              and ss["insert_sd"] == 88.1 and ss["insert_peak"] == 340 and ss["error_rate"] == 0.0023, (fs, ss))
        ye = [{"contig": f"n{i}", "length": 150000, "gc": 62.8, "depth": 33} for i in range(150)] + [
            {"contig": "m1", "length": 16951, "gc": 32.15, "depth": 4308}, {"contig": "m2", "length": 7818, "gc": 30.85,
                                                                           "depth": 4349},
            {"contig": "r1", "length": 92587, "gc": 56.84, "depth": 487}]
        og = WQ.organelle(ye, 58.4)
        check("mitochondrion: A+T-rich, many-copy contigs found; the reads' lower G+C explained (YE-1-like)",
              og["contigs"] == ["m1", "m2"] and 30 < og["gc"] < 33 and abs(og["expected_read_gc"] - 58.4) < 2.5
              and og["expected_read_gc_nuclear"] > 62 and og["read_share_pct"] > 5, og)
        cl = WQ.contig_classes(ye + [{"contig": "x1", "length": 9000, "gc": 41.0, "depth": 30}], {"n0": 3}, {"m1", "m2"})
        check("contig classes for the blob-style plot (BUSCO, mitochondrial, high-copy, off G+C)",
              cl["n0"] == "nuclear (BUSCO genes)" and cl["n1"] == "nuclear" and cl["m1"] == "mitochondrial"
              and cl["r1"] == "high-copy repeat" and cl["x1"] == "off G+C", cl)
        ftab = tmp / "ft.tsv"
        ftab.write_text("Gene\tStatus\tSequence\tGene Start\tGene End\n1at4751\tSingle\tc7\t1\t9\n"
                        "2at4751\tDuplicated\tc7\t1\t9\n2at4751\tDuplicated\tc9\t1\t9\n3at4751\tMissing\t\t\t\n")
        check("BUSCO genes per contig (compleasm full table)", WQ.busco_contigs(ftab) == {"c7": 2, "c9": 1},
              WQ.busco_contigs(ftab))
        seq28 = "ACGT" * 400
        d12 = WF.extract_d1d2([{"name": "28S_rRNA", "contig": "c1", "start": 101, "end": 1500, "strand": "+"},
                               {"name": "28S_rRNA", "contig": "c2", "start": 1, "end": 1400, "strand": "-"}],
                              {"c1": "N" * 100 + seq28, "c2": seq28}, "Y1")
        check("D1/D2: the 5' end of each 28S (650 bp), both strands, identical copies once",
              len(d12) == 1 and len(d12[0][1]) == 650 and d12[0][0].startswith("Y1_D1D2_1 c1:101-750(+)"), d12)
        d5 = WF.extract_d1d2([{"name": "28S_rRNA", "contig": "c3", "start": 1, "end": 900, "strand": "+"},
                              {"name": "28S_rRNA", "contig": "c4", "start": 50, "end": 1600, "strand": "-"}],
                             {"c3": seq28[:1000], "c4": seq28}, "Y1")
        check("D1/D2: a 28S cut at its 5' end by the contig edge (either strand) is skipped, not an inner piece",
              d5 == [], d5)
        bac = [{"contig": "chr", "length": 4_800_000, "gc": 50.5, "depth": 60},
               {"contig": "p1", "length": 4000, "gc": 44.0, "depth": 900},
               {"contig": "p2", "length": 3000, "gc": 43.0, "depth": 700},
               {"contig": "p3", "length": 2000, "gc": 42.0, "depth": 500}]
        med, _gc = WQ.nuclear_stats(bac)
        cb = WQ.contig_classes(bac, {}, set())
        check("depth median weighted by length: one big chromosome + small high-copy contigs → the chromosome's depth",
              med == 60 and cb["chr"] == "nuclear", (med, cb))
        _ft, _rn = WF.H.find_tool, WF.H.run
        try:
            def _fake_run(tool, argv, logf, **kw):
                o = Path(argv[argv.index("-o") + 1])
                (o / "summary.txt").write_text("## lineage: basidiomycota_odb12\nS:90.00%, 1600\nD:1.00%, 18\n"
                                               "F:2.00%, 35\nI:0.00%, 0\nM:7.00%, 120\nN:1773\n")
                return 0
            WF.H.find_tool, WF.H.run = (lambda n: "compleasm"), _fake_run
            faa = tmp / "p.faa"
            faa.write_text(">a\nMK\n")
            pr = WF.run_compleasm_protein(faa, tmp / "bp", "basidiomycota", 2, tmp / "lib", tmp / "bp.log")
        finally:
            WF.H.find_tool, WF.H.run = _ft, _rn
        check("compleasm protein: the lineage label read from summary.txt ('## lineage:')",
              pr.get("lineage") == "basidiomycota_odb12" and pr.get("mode") == "proteins", pr)
        psrc = (ROOT / "backend" / "ont_wgs_pipeline.py").read_text()
        check("self-mapping cache: keyed on the read QC too, and only a successful count is kept",
              '"selfmap-2", qsig' in psrc and 'if smr.get("mapped_pct") is not None:' in psrc
              and "samtools sort" not in (ROOT / "backend" / "wgs_qc_extra.py").read_text())
        check("BUSCO lineage of the phylum from NCBI Taxonomy (offline: none)",
              WF.PHYLUM_LINEAGES["Basidiomycota"] == "basidiomycota")
        r3 = json.loads((sd / "result.json").read_text())
        r3.update({"self_mapping": dict(fs, **ss, preset="sr"), "organelle": WQ.organelle(r3["contigs"], 39.0),
                   "lsu": {"db": "NCBI LSU (web)", "copies": [{"id": "Y1_D1D2_1", "length": 650, "hits": [
                       {"accession": "NG_042629.1", "species": "Saccharomyces cerevisiae", "strain": "CBS 1171",
                        "pident": 100.0, "query_coverage": 100, "type_material": True}]}]},
                   "busco_sets": [dict(r3["busco"], mode="genome", lineage="fungi_odb12"),
                                  {"lineage": "ascomycota_odb12", "mode": "genome", "complete": 97.1, "single": 96.0,
                                   "duplicated": 1.1, "fragmented": 1.0, "missing": 1.9, "n": 1700},
                                  {"lineage": "fungi_odb12", "mode": "proteins", "complete": 92.0, "single": 91.0,
                                   "duplicated": 1.0, "fragmented": 3.0, "missing": 5.0, "n": 1122}]})
        r3["organelle"]["contigs"] = ["c1"]
        (sd / "result.json").write_text(json.dumps(r3))
        (sd / f"{S}_mitochondrion.fasta").write_text(">c1\nACGT\n")
        (sd / f"{S}_D1D2.fasta").write_text(">Y1_D1D2_1\nACGT\n")
        man3 = WP.build_package(res_dir, S, tmp / "pkg3")
        ch3 = WC.build_html(res_dir, S, Path(man3["dir"]))
        f3 = set(man3["files"])
        root3 = Path(man3["dir"])
        check("package: read mapping table, mitochondrion FASTA + summary, D1/D2 FASTA + hits, BUSCO sets, methods",
              "2.Assembly/read_mapping_to_assembly.tsv" in f3 and f"2.Assembly/Mitochondrion/{S}_mitochondrion.fasta" in f3
              and "2.Assembly/Mitochondrion/mitochondrion_summary.tsv" in f3 and f"4.Taxonomy/D1D2/{S}_D1D2.fasta" in f3
              and "4.Taxonomy/D1D2/d1d2_blast_hits.tsv" in f3 and "3.Completeness/busco_all_sets.tsv" in f3
              and (root3 / "Methods_software_versions_settings.tsv").exists()
              and "class" in (root3 / "2.Assembly" / "contigs.tsv").read_text().splitlines()[0], sorted(f3))
        check("report: reads mapped back (rate, insert size), mitochondrion and the reads' G+C, D1/D2 table, BUSCO "
              "sets incl. proteome, methods table",
              "Reads mapped back to the assembly" in ch3 and "98.97 %" in ch3 and "352 ± 88 bp" in ch3
              and "Mitochondrial genome and the G+C of the reads" in ch3 and "D1/D2 domains of the 28S" in ch3
              and "NG_042629.1" in ch3 and "proteins (AUGUSTUS)" in ch3 and "ascomycota_odb12" in ch3
              and "Methods: software, versions, settings and databases" in ch3 and "Kurtzman CP" in ch3, ch3[-600:])
        rb = json.loads((sd / "result.json").read_text())
        (sd / "result.json").write_text(json.dumps(dict(rb, kingdom="bacteria")))
        man4 = WP.build_package(res_dir, S, tmp / "pkg4")
        (sd / "result.json").write_text(json.dumps(rb))
        r5 = json.loads((sd / "result.json").read_text())
        r5["lsu"]["top"] = {"accession": "NG_057174.1", "species": "Hansenula anomala", "strain": "NRRL Y-366",
                            "pident": 99.66, "query_coverage": 90.6, "type_material": True}
        r5["genes"] = dict(r5.get("genes") or {}, genes=578, model="aspergillus_nidulans", warning=gw)
        (sd / "result.json").write_text(json.dumps(r5))
        man5 = WP.build_package(res_dir, S, tmp / "pkg5")
        ch5 = WC.build_html(res_dir, S, Path(man5["dir"]))
        r5["lsu"]["top"].update(species="Wickerhamomyces sydowiorum", pident=97.79, type_material=False, strain="")
        (sd / "result.json").write_text(json.dumps(r5))
        ch6 = WC.build_html(res_dir, S, Path(WP.build_package(res_dir, S, tmp / "pkg6")["dir"]))
        (sd / "result.json").write_text(json.dumps(rb))
        check("report: D1/D2 verdict (≥ 99 % same species / no match within 1 %) and the gene-prediction note",
              "99.66 % identical to <i>Hansenula anomala</i> NRRL Y-366 (type material)" in ch5
              and "same species" in ch5 and "No D1/D2 sequence in the database is within 1 %" in ch6
              and "The gene prediction looks incomplete" in ch5, ch5[-400:])
        check("bacteria: contigs.tsv without the fungal class columns",
              "class" not in (Path(man4["dir"]) / "2.Assembly" / "contigs.tsv").read_text().splitlines()[0])
        src = (ROOT / "backend" / "ont_wgs_pipeline.py").read_text()
        check("pipeline: D1/D2 after the ITS, reads back to the assembly after QUAST, mitochondrion apart, the "
              "phylum's BUSCO set and compleasm protein on the AUGUSTUS proteins",
              all(x in src for x in ("WF.extract_d1d2(feats, seqs_by_contig, S)", "WQ.self_mapping(map_reads, map_reads2",
                                     "WQ.organelle(contigs, rgc)", "WF.phylum_lineage(genus)",
                                     "WF.run_compleasm_protein(faa")))
        check("taxsyn: synonyms parsed from NCBI's XML — newest first, no subspecies of another species",
              taxsyn.parse_taxon_xml("<TaxaSet><Taxon><ScientificName>Hansenula anomala</ScientificName><OtherNames>"
                                     "<Synonym>Pichia anomala (E.C. Hansen) Kurtzman, 1984</Synonym>"
                                     "<Synonym>Wickerhamomyces anomalus (E.C. Hansen) Kurtzman, 2008</Synonym>"
                                     "<Synonym>Bacillus amyloliquefaciens subsp. plantarum Borriss 2011</Synonym>"
                                     "</OtherNames></Taxon></TaxaSet>")["synonyms"]
              == ["Wickerhamomyces anomalus", "Pichia anomala"])

        # ── wiring ─────────────────────────────────────────────────────────
        a = OW.parse_args(["--input", "x", "--output", "y", "--kingdom", "fungi", "--busco_lineage", "saccharomycetes"])
        check("pipeline flags: --kingdom fungi, lineage, AUGUSTUS model", a.kingdom == "fungi"
              and a.busco_lineage == "saccharomycetes" and a.augustus_species == "auto")
        check("fungal tools looked for in ngamp-fungi", all("ngamp-fungi" in OW.TOOL_ENVS.get(t, [])
                                                          for t in ("compleasm", "augustus")))
        import inspect
        src = inspect.getsource(OW.fungal_identification)
        check("fungi: the 10 closest type-material genomes, fungal genus lookup",
              'targs.kingdom = "fungi"' in src and "targs.ts_max = int(args.ts_max)" in src)
        mp = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        check("main.py: organism, lineage, AUGUSTUS model; bacterial add-ons / TYGS off for fungi",
              all(x in mp for x in ("wgs_kingdom", "wgs_busco_lineage", "wgs_augustus_species", '"--kingdom", "fungi"',
                                    "_wgs_kingdom(out)")))
        fe = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("console: organism choice and the fungal settings",
              all(x in fe for x in ("wgOrg", "wgs_kingdom", "wgs_busco_lineage", "wgs_augustus_species",
                                    "WGS isolate (bacteria / fungi)")))
        st = (ROOT / "setup_wgs.sh").read_text()
        check("setup_wgs.sh: ngamp-fungi env, ITS RefSeq, BUSCO fungi lineage",
              "ngamp-fungi" in st and "its_refseq" in st and "compleasm" in st)
    except Exception:
        traceback.print_exc()
        FAILS.append("wgs fungi: exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    if FAILS:
        print(f"\n{len(FAILS)} check(s) failed: {', '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)
