#!/usr/bin/env python3
"""Fast checks (seconds, Python only) — run by push_github.sh before every push.

They cover the places where a past bug changed results without any error:
  * rank names read from a reference's headers (SILVA 138 / 144, PR2, MIDORI2)
    in the VSEARCH pipeline,
  * the report reading every pipeline's table layout (DADA2, ITS, COX1 old and
    new, PacBio, VSEARCH, Emu) and building a report for each,
  * COX1 results made before v2.17 having their shifted ranks put back,
  * database labels, sample column headers, paired-end file detection.

The full end-to-end mock-community test needs R and the databases and runs on
the analysis machine: python3 tests/run_mock_tests.py
"""
from __future__ import annotations

import csv
import json
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
sys.path.insert(0, str(ROOT / "tests"))

FAILS = []


def check(name, cond, detail=""):
    if cond:
        print(f"  ok    {name}")
    else:
        print(f"  FAIL  {name}  {detail}")
        FAILS.append(name)


def write_csv(p: Path, header, rows):
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


SEQS = ["TACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTC" + "A" * i
        for i in range(6)]


def make_result(d: Path, kind: str):
    """A tiny result folder in the layout each pipeline writes."""
    d.mkdir(parents=True)
    S = ["s1", "s2", "s3"]
    counts = [[50, 10, 0], [30, 30, 30], [5, 40, 20], [10, 0, 40], [3, 3, 3], [2, 17, 7]]
    if kind in ("dada2", "its", "pacbio", "cox1"):
        ranks = {"dada2": ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus"],
                 "pacbio": ["Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus"],
                 "its": ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"],
                 "cox1": ["Phylum", "Class", "Order", "Family", "Genus", "Species"]}[kind]
        lin = {"dada2": [["Bacteria", "Bacillota", "Bacilli", "Bacillales", "Bacillaceae", f"Genus{i}"]
                         for i in range(6)],
               "pacbio": [["Bacteria", "Bacillati", "Bacillota", "Bacilli", "Bacillales", "Bacillaceae",
                           f"Genus{i}"] for i in range(6)],
               "its": [["Fungi", "Ascomycota", "Eurotiomycetes", "Eurotiales", "Aspergillaceae",
                        f"Genus{i}", f"Genus{i} niger"] for i in range(6)],
               "cox1": [["Arthropoda", "Insecta", "Diptera", "Muscidae", f"Genus{i}", f"Genus{i} domestica"]
                        for i in range(6)]}[kind]
        write_csv(d / "asv_table.csv", S + ["sequence"], [c + [s] for c, s in zip(counts, SEQS)])
        write_csv(d / "taxonomy_table.csv", [""] + ranks, [[s] + l for s, l in zip(SEQS, lin)])
        trk = {"dada2": ["input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim"],
               "its": ["input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim"],
               "pacbio": ["input", "filtered", "denoised", "nonchim"],
               "cox1": ["input", "filtered", "denoised_F", "denoised_R", "merged", "nonchim",
                        "length_filtered", "codon_filtered", "lulu_curated"]}[kind]
        write_csv(d / "read_tracking.csv", [""] + trk,
                  [[s] + [200 - 10 * k for k in range(len(trk))] for s in S])
        pipe = {"dada2": "", "its": "its", "pacbio": "pacbio", "cox1": "cox1"}[kind]
        (d / "summary.json").write_text(json.dumps({"pipeline": pipe} if pipe else {}))
        (d / "run_params.json").write_text(json.dumps(
            {"marker": {"dada2": "16S", "its": "ITS1", "pacbio": "PACBIO", "cox1": "COX1"}[kind]}))
    elif kind == "cox1_old":
        # v2.16 and earlier: samples as rows, ASV ids as columns, ranks shifted
        ids = [f"ASV{i+1}" for i in range(6)]
        write_csv(d / "asv_table.csv", ["sample_id"] + ids,
                  [[s] + [counts[i][j] for i in range(6)] for j, s in enumerate(S)])
        write_csv(d / "taxonomy_table.csv", ["ASV_ID", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus"],
                  [[a, "Arthropoda_6656", "Insecta_50557", "Diptera_7147", "Muscidae_7366",
                    f"Musca{i}_7369", f"Musca{i} domestica_7370"] for i, a in enumerate(ids)])
        (d / "pipeline_summary.json").write_text("{}")
        (d / "run_params.json").write_text(json.dumps({"marker": "COX1"}))
    elif kind == "shotgun":
        # shotgun_pipeline.py: one row per species (tax_id), Bracken read counts, its own tracking
        ids = [str(1000 + i) for i in range(6)]
        write_csv(d / "asv_table.csv", ["tax_id"] + S, [[a] + c for a, c in zip(ids, counts)])
        write_csv(d / "taxonomy.csv", ["tax_id", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"],
                  [[a, "Bacteria", "Bacillota", "Bacilli", "Bacillales", "Bacillaceae", f"Genus{i}",
                    f"Genus{i} sp."] for i, a in enumerate(ids)])
        write_csv(d / "read_tracking.csv",
                  ["sample", "input", "after_qc", "host_removed", "classified", "unclassified",
                   "host_classified", "below_min_abundance", "final"],
                  [[s, 200, 190, 5, 170, 15, 0, 2, sum(c[j] for c in counts)] for j, s in enumerate(S)])
        (d / "summary.json").write_text(json.dumps(
            {"pipeline": "shotgun", "platform": "illumina", "beta": True, "kraken_db_name": "k2_pluspf_16",
             "bracken_level": "S", "bracken_threshold": 10, "host": "none", "min_abundance_pct": 0.01,
             "n_samples": len(S), "n_taxa": len(ids), "emu_counts": "estimated_reads",
             "domains": {"Bacteria": float(sum(sum(c) for c in counts))}, "tools": {}}))
        (d / "run_params.json").write_text(json.dumps({"marker": "SHOTGUN"}))
    elif kind in ("vsearch", "emu"):
        ids = [f"OTU_{i+1}" if kind == "vsearch" else str(1000 + i) for i in range(6)]
        write_csv(d / "asv_table.csv", [""] + S, [[a] + c for a, c in zip(ids, counts)])
        write_csv(d / "taxonomy.csv", ["ASV", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"],
                  [[a, "Bacteria", "Bacillota", "Bacilli", "Bacillales", "Bacillaceae", f"Genus{i}",
                    f"Genus{i} sp." if kind == "emu" else ""] for i, a in enumerate(ids)])
        write_csv(d / "read_tracking.csv", ["sample", "input", "qc_filtered", "primer_trimmed", "final"],
                  [[s, 200, 190, 180, sum(c[j] for c in counts)] for j, s in enumerate(S)])
        (d / "summary.json").write_text(json.dumps(
            {"pipeline": "qiime2_vsearch" if kind == "vsearch" else "emu",
             **({"emu_counts": "estimated_reads"} if kind == "emu" else {})}))
        (d / "run_params.json").write_text(json.dumps({"marker": "16S" if kind == "vsearch" else "ONT-16S"}))


def main():
    print("VSEARCH lineage parsing")
    import qiime2_vsearch_pipeline as q
    t = q.parse_lineage("Bacteria;Bacillati;Bacillota;Bacilli;Lactobacillales;Lactobacillaceae;Limosilactobacillus;")
    check("SILVA 144: genus is the genus", t.get("genus") == "Limosilactobacillus" and t.get("phylum") == "Bacillota", t)
    t = q.parse_lineage("Bacteria;Firmicutes;Bacilli;Lactobacillales;Lactobacillaceae;Lactobacillus;")
    check("SILVA 138: genus is the genus", t.get("genus") == "Lactobacillus" and t.get("phylum") == "Firmicutes", t)
    t = q.parse_lineage("Arthropoda_6656;Insecta_50557;order_Muscidae_7366;Muscidae_7366;Musca_7369;Musca domestica_7370;")
    check("MIDORI2: phylum..species, taxids and placeholders removed",
          t == {"phylum": "Arthropoda", "class": "Insecta", "family": "Muscidae", "genus": "Musca",
                "species": "Musca domestica"}, t)
    t = q.parse_lineage("Eukaryota;TSAR;Alveolata;Dinoflagellata;Dinophyceae;Gymnodiniales;Gymnodiniaceae;Gymnodinium;Gymnodinium_catenatum")
    check("PR2: 9 levels, Division as phylum", t.get("phylum") == "Alveolata" and t.get("genus") == "Gymnodinium", t)
    check("paired file names", q._PAIR_RE.match("S1_S1_L001_R2_001.fastq.gz").group("mate") == "2"
          and q._PAIR_RE.match("mock1_R1.fastq.gz").group("name") == "mock1")

    print("Database labels")
    import provenance as pv
    for n, lab in [("silva_nr99_v144_toGenus_trainset.fa.gz", "SILVA 144"),
                   ("silva_nr99_v138.1_train_set.fa.gz", "SILVA 138.1"),
                   ("sh_general_release_dynamic_19.02.2025.fasta", "UNITE general release 2025-02-19"),
                   ("pr2_version_5.1.1_SSU_dada2.fasta.gz", "PR2 5.1.1"),
                   ("MIDORI2_UNIQ_NUC_GB273_CO1_DADA2.fasta.gz", "MIDORI2 GenBank 273 (COI)")]:
        check(f"label {n}", pv.db_label(n) == lab, pv.db_label(n))

    print("Report on every pipeline's layout")
    import report_builder as rb
    check("sample headers distinct", rb._col_heads(["Bacteria_Pre-R1", "Bacteria_Pre-R2", "Bacteria_R1"])
          == ["Pre-R1", "Pre-R2", "R1"])
    with tempfile.TemporaryDirectory() as td:
        for kind in ("dada2", "its", "cox1", "cox1_old", "pacbio", "vsearch", "emu"):
            d = Path(td) / kind
            make_result(d, kind)
            try:
                run = rb.Run(d, set())
                an = rb.Analysis(run)
                html = rb.build_profile_html(run)
                gen = an.rank_pct("Genus")
                exp_kind = {"cox1_old": "cox1", "vsearch": "vsearch"}.get(kind, kind)
                check(f"{kind}: read as {run.kind}", run.kind == exp_kind, run.kind)
                check(f"{kind}: 3 samples, 6 features", len(run.samples) == 3 and len(run.mat) == 6,
                      f"{run.samples} {len(run.mat)}")
                check(f"{kind}: genera are genera", all(g.startswith(("Genus", "Musca")) or g == "Unclassified"
                                                        for g in gen), list(gen)[:6])
                check(f"{kind}: report builds", "<h1>" in html and len(html) > 5000)
                if kind == "cox1_old":
                    check("cox1_old: shifted ranks restored",
                          getattr(run, "rank_shift_fixed", False) and "Species" in run.rank_cols
                          and next(iter(run.tax.values()))["Phylum"] == "Arthropoda",
                          next(iter(run.tax.values())))
                if kind == "its":
                    check("its: no reagent / archaea sections", "Reagent-associated" not in html
                          and "Archaeal community" not in html)
            except Exception:
                check(f"{kind}: report pipeline", False, traceback.format_exc(limit=3))

    print("Read QC, controls, Emu parallelism (v2.18)")
    import read_qc
    # Q36 for 250 bp, then falling to Q15: the cut sits where the median drops under Q25
    prof = [[30, 34, 36, 37, 35.0]] * 200 + [[10, 12, 15, 18, 15.0]] * 50
    P = {"median_len": 250, "per_position": prof}
    sg = read_qc.suggest_trunc(P, P, "CCTACGGGNGGCWGCAG", "GACTACHVGGGTATCTAATCC", 420)
    check("truncLen: quality cut, pairs still overlap", sg["truncLen_F"] + sg["truncLen_R"] >= 440
          and sg["truncLen_F"] <= 250 - 17 - 3, sg)
    sg2 = read_qc.suggest_trunc(P, P, "CTTGGTCATTTAGAGGAAGTAA", "GCTGCGTTCTTCATCGATGC", None)
    check("truncLen: ITS is not truncated", sg2["truncLen_F"] == 0 and sg2["truncLen_R"] == 0, sg2)
    import controls
    with tempfile.TemporaryDirectory() as td:
        d = Path(td) / "dada2"
        make_result(d, "dada2")
        run = rb.Run(d, set())
        s0, s1 = run.samples[0], run.samples[1]
        run.params["controlSamples"] = [s0]
        run.params["mockSamples"] = [s1]
        negs, mocks = controls.identify(run)
        check("controls: named in the run", negs == [s0] and mocks == [s1], (negs, mocks))
        an = rb.Analysis(run)
        ns = controls.negative_summary(an, negs, mocks)
        check("controls: blank summary", ns["negatives"][0]["sample"] == s0 and ns["genera"], ns)
        ms = controls.mock_summary(an, mocks, "zymo_d6300")
        check("controls: mock compared", len(ms["samples"]) == 1
              and 0 <= ms["samples"][0]["bray_curtis"] <= 1, ms)
        html = rb.build_profile_html(run)
        check("controls: report section", "Controls" in html)
    import emu_pipeline as ep
    par, per = ep.emu_parallelism({k: "" for k in "abcd"}, 8, 2)
    check("emu: requested parallelism honoured", par == 2 and per == 4, (par, per))
    par, per = ep.emu_parallelism({"a": ""}, 8, 0)
    check("emu: one sample runs alone", par == 1 and per == 8, (par, per))

    print("ONT-WGS offline type strains")
    import wgs_taxonomy as WT
    rep = lambda acc, name, lvl, n50: {"accession": acc, "organism": {"organism_name": name},
                                        "assembly_info": {"assembly_level": lvl},
                                        "assembly_stats": {"contig_n50": n50, "total_sequence_length": 4e6}}
    picked = WT.pick_type_strains([rep("GCA_1.1", "Bacillus subtilis DSM 10", "Contig", 50000),
                                   rep("GCF_2.1", "Bacillus subtilis DSM 10", "Complete Genome", 4e6),
                                   rep("GCF_3.1", "Bacillus sp. X", "Complete Genome", 4e6)], "Bacillus")
    check("type strains: one per species, complete genome first, no 'sp.'",
          [r["accession"] for r in picked] == ["GCF_2.1"], picked)
    import wgs_typestrain_db  # noqa: F401  (imports cleanly)

    import build_16s_typestrain_db as B16
    check("16S multicopy: alignment-defined gene ends", B16.merge([(1, 5), (100, 200), (150, 300)], 10)
          == [(1, 5), (100, 300)])

    print("Console")
    page = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    for k in ("mockSamples", "maaslin_fixed", "ont_parallel", "run_fastqc", "/qc/", "renderSettings",
              "/license/activate", "/update/check", "/results/cleanup", "orientation-check", "mpAdd",
              "/wgs/typestrains", "tsBanner", "wgDirIn"):
        check(f"console offers {k}", k in page)
    main_src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    check("console served at /, old UI at /classic", '@app.get("/classic"' in main_src
          and "frontend-beta" in main_src)

    print()
    import test_func_fast                    # shotgun: the HUMAnN function step, the gate, the report
    test_func_fast.main()
    FAILS.extend(test_func_fast.FAILS)

    import test_shotgun_restored_fast        # the shotgun pipeline is wired into the app again
    test_shotgun_restored_fast.main()
    FAILS.extend(test_shotgun_restored_fast.FAILS)
    print()
    import test_wgs_bi_fast                  # WGS: map source, references, serovar, QRDR, isolates, mcr
    test_wgs_bi_fast.main()
    FAILS.extend(test_wgs_bi_fast.FAILS)
    print()
    import test_colistin_fast                # WGS: mgrB, phoP, phoQ, pmrA, pmrB
    test_colistin_fast.main()
    FAILS.extend(test_colistin_fast.FAILS)
    print()
    import test_desktop_fast                 # Windows installer / launcher: the WSL-side scripts
    test_desktop_fast.main()
    FAILS.extend(test_desktop_fast.FAILS)
    print()
    import test_amp_fast                     # fish eDNA: references, BLAST, Excel, customer report
    test_amp_fast.main()
    FAILS.extend(test_amp_fast.FAILS)

    import test_queue_fast                   # job queue: one at a time, pause, order
    test_queue_fast.main()
    FAILS.extend(test_queue_fast.FAILS)

    import test_wgs_pkg_fast                 # WGS customer package: folders 1-8, report PDF/Word
    test_wgs_pkg_fast.main()
    FAILS.extend(test_wgs_pkg_fast.FAILS)

    import test_resume_fast                  # ONT 16S resume after an interrupted run
    test_resume_fast.main()
    FAILS.extend(test_resume_fast.FAILS)

    import test_argparse_help                # Python 3.14: bare % in argparse help crashes a script
    test_argparse_help.main()
    FAILS.extend(test_argparse_help.FAILS)

    import test_fish_report_fast             # 12S / CytB run report named by BLAST
    test_fish_report_fast.main()
    FAILS.extend(test_fish_report_fast.FAILS)

    import test_its_ont_fast                 # Nanopore ITS through VSEARCH + UNITE
    test_its_ont_fast.main()
    FAILS.extend(test_its_ont_fast.FAILS)

    import test_report_many_fast             # 89-sample runs: landscape figure pages
    test_report_many_fast.main()
    FAILS.extend(test_report_many_fast.FAILS)

    import test_metadata_upload_fast         # groups after the run: upload, group manager
    test_metadata_upload_fast.main()
    FAILS.extend(test_metadata_upload_fast.FAILS)

    import test_multimarker_fast             # 12S + 18S + COI of the same samples: one report
    test_multimarker_fast.main()
    FAILS.extend(test_multimarker_fast.FAILS)

    import test_report_checks_fast           # 12S / 18S / COI single-run reports, checked one by one
    test_report_checks_fast.main()
    FAILS.extend(test_report_checks_fast.FAILS)

    import test_combined_fast                # Download results: one combined result (BI layout)
    test_combined_fast.main()
    FAILS.extend(test_combined_fast.FAILS)

    import test_its_pacbio_pkg_fast          # Download results: ITS Illumina and PacBio
    test_its_pacbio_pkg_fast.main()
    FAILS.extend(test_its_pacbio_pkg_fast.FAILS)

    import test_emu_speed_fast               # Emu: minimap2 as Emu runs it, with progress
    test_emu_speed_fast.main()
    FAILS.extend(test_emu_speed_fast.FAILS)

    import test_report_paths_fast            # every file a report names is in what the reader gets
    test_report_paths_fast.main()
    FAILS.extend(test_report_paths_fast.FAILS)

    import test_lulu_cpu_fast                # LULU for COI; default CPU threads from the machine
    test_lulu_cpu_fast.main()
    FAILS.extend(test_lulu_cpu_fast.FAILS)

    import test_ui_preview_fast              # job page result previews (8 folders); new job page / form wiring
    test_ui_preview_fast.main()
    FAILS.extend(test_ui_preview_fast.FAILS)

    import test_png_nanoplot_fast            # PNG of the PDF figures; NanoPlot in the combined result; no reagent table
    test_png_nanoplot_fast.main()
    FAILS.extend(test_png_nanoplot_fast.FAILS)

    import test_ncbi_lca_fast                # ITS named by BLASTn vs NCBI nt + LCA (coral ITS2 eDNA)
    test_ncbi_lca_fast.main()
    FAILS.extend(test_ncbi_lca_fast.FAILS)

    import test_popgen_fast                  # population genomics (SNP): statistics, pipeline, wiring (v2.48.0)
    test_popgen_fast.main()
    FAILS.extend(test_popgen_fast.FAILS)

    import test_upgrade_fast                 # upgrade.sh: bring an older install up to the current release
    test_upgrade_fast.main()
    FAILS.extend(test_upgrade_fast.FAILS)

    import test_mm_areas_fast                # multi-marker report: dominant taxa and differences between areas
    test_mm_areas_fast.main()
    FAILS.extend(test_mm_areas_fast.FAILS)

    import test_wgs_extras_fast              # ONT-WGS: assembly FASTA input, CARD, MLST / core-gene trees, CGView
    test_wgs_extras_fast.main()
    FAILS.extend(test_wgs_extras_fast.FAILS)

    import test_wgs_reads_fast               # Bacterial WGS: Nanopore / PacBio / Illumina / hybrid input
    test_wgs_reads_fast.main()
    FAILS.extend(test_wgs_reads_fast.FAILS)

    import test_sanger_fast                  # Sanger: AB1 QC, F+R consensus, names / form, BLAST, identification, reports
    test_sanger_fast.main()
    FAILS.extend(test_sanger_fast.FAILS)
    import test_wgs_fungi_fast               # WGS fungi: ITS, BUSCO (compleasm), AUGUSTUS, reports, package
    test_wgs_fungi_fast.main()
    FAILS.extend(test_wgs_fungi_fast.FAILS)

    import test_report_panel_fast            # Report (PDF / Word) for every pipeline: samples per run, several WGS runs
    test_report_panel_fast.main()
    FAILS.extend(test_report_panel_fast.FAILS)
    print()
    import test_wgs_asm_fast                 # WGS: Unicycler (alone / compared) + QUAST
    test_wgs_asm_fast.main()
    FAILS.extend(test_wgs_asm_fast.FAILS)
    print()
    import test_server_fast                  # LAN server mode: login, server files, log, 15-day trash, export, setup
    test_server_fast.main()
    FAILS.extend(test_server_fast.FAILS)

    import test_server_update_fast           # server update from the Admin page: update.sh, restart in place
    test_server_update_fast.main()
    FAILS.extend(test_server_update_fast.FAILS)

    import test_desktop_release_fast         # 3D Home file + self-updating exe release
    test_desktop_release_fast.main()
    FAILS.extend(test_desktop_release_fast.FAILS)

    import test_u2bio_fast                   # U2Bio orders: U2Bio's letterhead on every report
    test_u2bio_fast.main()
    FAILS.extend(test_u2bio_fast.FAILS)

    import test_set_aside_fast               # host organelle reads out of every chart, table and index (v2.86.4)
    test_set_aside_fast.main()
    FAILS.extend(test_set_aside_fast.FAILS)
    import test_beta_fast                    # trees, PCoA, distances by group, PERMANOVA: one meaning (v2.86.7)
    test_beta_fast.main()
    FAILS.extend(test_beta_fast.FAILS)
    import test_big_index_fast               # an index larger than the RAM; Re-render of older jobs (v2.86.8)
    test_big_index_fast.main()
    FAILS.extend(test_big_index_fast.FAILS)

    import test_wgs_remap_fast               # ONT-WGS: mapping to a chosen reference, assembly-only mapping (v2.70)
    test_wgs_remap_fast.main()
    FAILS.extend(test_wgs_remap_fast.FAILS)
    import test_wgs_rename_fast              # ONT-WGS: rename the samples of a finished run (v2.71)
    test_wgs_rename_fast.main()
    FAILS.extend(test_wgs_rename_fast.FAILS)
    import test_wgs_variants_fast            # ONT-WGS: consensus + annotated variant table vs the reference (v2.72)
    test_wgs_variants_fast.main()
    FAILS.extend(test_wgs_variants_fast.FAILS)
    import test_wgs_ident_fast               # ONT-WGS: identification without GTDB, contig composition (v2.72)
    test_wgs_ident_fast.main()
    FAILS.extend(test_wgs_ident_fast.FAILS)
    import test_wgs_prokka_fast              # ONT-WGS: Prokka annotation option (v2.73)
    test_wgs_prokka_fast.main()
    FAILS.extend(test_wgs_prokka_fast.FAILS)
    import test_longpcr_fast                 # ONT Long-PCR target sequencing (simulated reads)
    test_longpcr_fast.main()
    FAILS.extend(test_longpcr_fast.FAILS)

    import test_rename_fast                  # Rename samples in every pipeline (simulated runs)
    test_rename_fast.main()
    FAILS.extend(test_rename_fast.FAILS)

    import test_species_memory_fast          # the species step must not take the job down with it
    test_species_memory_fast.main()
    FAILS.extend(test_species_memory_fast.FAILS)

    import test_job_archive_fast             # moving a job's files to a backup drive, and back
    test_job_archive_fast.main()
    FAILS.extend(test_job_archive_fast.FAILS)

    import test_big_run_fast                 # a run where most of the plate kept no reads
    test_big_run_fast.main()
    FAILS.extend(test_big_run_fast.FAILS)

    import test_diagnose_filter_fast         # why a sample lost its reads at filterAndTrim
    test_diagnose_filter_fast.main()
    FAILS.extend(test_diagnose_filter_fast.FAILS)
    import test_plate_trunclen_fast          # truncLen check measures every sample, not the first
    test_plate_trunclen_fast.main()
    FAILS.extend(test_plate_trunclen_fast.FAILS)

    import test_run_names_fast               # Run again keeps the sample names a run was given
    test_run_names_fast.main()
    FAILS.extend(test_run_names_fast.FAILS)

    import test_shotgun_package_fast         # a shotgun result is laid out as one, not as an amplicon run
    test_shotgun_package_fast.main()
    FAILS.extend(test_shotgun_package_fast.FAILS)

    import test_trunc_advice_fast            # truncLen from the uploaded samples, before the run
    test_trunc_advice_fast.main()
    FAILS.extend(test_trunc_advice_fast.FAILS)

    import test_ref_text_fast                # the wild type pasted into the Long-PCR Reference box
    test_ref_text_fast.main()
    FAILS.extend(test_ref_text_fast.FAILS)

    import test_bracken_inflation_fast       # shotgun: a species estimate that rests on a handful of reads
    test_bracken_inflation_fast.main()
    FAILS.extend(test_bracken_inflation_fast.FAILS)

    import test_setup_index_fast             # the full Kraken 2 index on a small drive
    test_setup_index_fast.main()
    FAILS.extend(test_setup_index_fast.FAILS)

    import test_cosmic_fast                  # the Cosmic skin, its map and the job wizard
    test_cosmic_fast.main()
    FAILS.extend(test_cosmic_fast.FAILS)

    import test_rerun_choices_fast           # Run again: same settings, changed settings, resume
    test_rerun_choices_fast.main()
    FAILS.extend(test_rerun_choices_fast.FAILS)

    import test_longpcr_crispr_fast          # CRISPR/Cas editing at the cut site (simulated reads)
    test_longpcr_crispr_fast.main()
    FAILS.extend(test_longpcr_crispr_fast.FAILS)
    print()
    if FAILS:
        print(f"{len(FAILS)} check(s) failed: {', '.join(FAILS)}")
        return 1
    print("all fast checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
