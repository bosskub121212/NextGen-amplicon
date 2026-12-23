#!/usr/bin/env python3
"""Sanger identification / phylogeny (sanger_pipeline.py, sanger_report.py): AB1 reading, trimming,
secondary peaks, F+R merging, sample / locus / direction from names and the request form, BLAST XML,
identification levels, tree references, reports, wiring. No network, no external tools."""
import json
import shutil
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:300]}"))
    if not cond:
        FAILS.append(name)


SEQ = ("AGAGTTTGATCCTGGCTCAGGACGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAGCGGACAGATGGGAGCTTGCTCCCTGATGTTAGCGGCGGACGG"
       "GTGAGTAACACGTGGGTAACCTGCCTGTAAGACTGGGATAACTCCGGGAAACCGGGGCTAATACCGGATGGTTGTCTGAACCGCATGGTTCAGACATAAAA"
       "GGTGGCTTCGGCTACCACTTACAGATGGACCCGCGGCGCATTAGCTAGTTGGTGAGGTAACGGCTCACCAAGGCGACGATGCGTAGCCGACCTGAGAGGGT"
       "GATCGGCCACACTGGGACTGAGACACGGCCCAGACTCCTACGGGAGGCAGCAGTAGGGAATCTTCCGCAATGGACGAAAGTCTGACGGAGCAACGCCGCGT"
       "GAGTGATGAAGGTTTTCGGATCGTAAAGCTCTGTTGTTAGGGAAGAACAAGTGCCGTTCAAATAGGGCGGCACCTTGACGGTACCTAACCAGAAAGCCACG"
       "GCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGGGCTCGCAGGCGGTTTCTTAAGTCTGATGTGA"
       "AAGCCCCCGGCTCAACCGGGGAGGGTCATTGGAAACTGGGGAACTTGAGTGCAGAAGAGGAGAGTGGAATTCCACGTGTAGCGGTGAAATGCGTAGAGATGT"
       "GGAGGAACACCAGTGGCGAAGGCGACTCTCTGGTCTGTAACTGACGCTGAGGAGCGAAAGCGTGGGGAGCGAACAGGATTAGATACCCTGGTAGTCCACGCC")


def main():
    print("Sanger: AB1, QC, merge, names / form, BLAST parsing, identification, reports")
    tmp = Path(tempfile.mkdtemp(prefix="sanger_"))
    try:
        import sanger_pipeline as SP
        import sanger_report as SR
        import sanger_testdata as T

        # ── AB1 round trip, trimming, secondary peaks ─────────────────────
        (f, fq), (r, rq) = T.read_pair(SEQ, (0, 560), (240, 800), seed=4, err_pos=(400,))
        T.write_ab1(tmp / "S1-16S-27F.ab1", f, fq, "S1")
        T.write_ab1(tmp / "S1-16S-1492R.ab1", r, rq, "S1")
        a = SP.read_abif(tmp / "S1-16S-27F.ab1")
        check("ABIF: bases, qualities, peaks and four traces read back",
              a["seq"] == f and a["qual"] == fq and len(a["ploc"]) == len(f) and set(a["traces"]) == set("ACGT")
              and a["sample_name"] == "S1", (len(a["seq"]), a["sample_name"]))
        P = dict(SP.DEFAULTS)
        qf = SP.read_qc(a, P)
        check("end trimming removes the noisy 25 bases at both ends",
              qf["trim_start"] == 25 and qf["trim_end"] == len(f) - 25 and qf["status"] == "PASS", qf["reason"])
        check("trimming never starts on a poor base", SP.end_trim([5] * 3 + [40] * 30, 20, 20)[0] == 3)
        T.write_ab1(tmp / "mix.ab1", r, rq, "mix", mixed=set(range(30, 500, 8)))
        qm = SP.read_qc(SP.read_abif(tmp / "mix.ab1"), P)
        check("secondary peaks counted (mixed template) → WARNING", qm["secondary_peak_percent"] > 5
              and qm["status"] == "WARNING", (qm["secondary_peak_percent"], qm["status"]))

        # ── merge: the low-quality error in F is corrected from R ─────────
        qr = SP.read_qc(SP.read_abif(tmp / "S1-16S-1492R.ab1"), P)
        m = SP.merge_pair(qf, qr, P)
        check("F + reverse-complemented R merge into the original sequence",
              m["overlap_ok"] and m["consensus"] == SEQ[:800] and m["reverse_orientation_used"] == "REVERSE_COMPLEMENTED"
              and m["consensus_conflicts"] == 1, (m["overlap_length"], m["overlap_identity"], len(m["consensus"])))
        m2 = SP.merge_pair(qf, dict(qr, seq=SP.revcomp(qr["seq"]), qual=qr["qual"][::-1]), P)
        check("a reverse read already in forward orientation is detected", m2["reverse_orientation_used"] == "AS_GIVEN"
              and m2["consensus"] == SEQ[:800])

        # ── samples from names / form ─────────────────────────────────────
        names = ["54-1-rbcL724_R.ab1", "54-1-rbcL_1F.ab1", "54-10-matK_1326R.ab1", "54-10-matK_390F.ab1",
                 "54-19-trnH-psbAR.ab1", "54-19-trnH-psbA_F.ab1", "MH-518F.ab1", "MH-800R.ab1",
                 "PY-02-ITS-ITS-1F.ab1", "PY-02-ITS-ITS-4.ab1", "B2_skru-COI-F (1).ab1", "B2_skru-CoI-R (1).ab1"]
        g = {(x["sample"], x["locus"]): x for x in SP.group_reads(names)}
        check("names: sample, locus, F / R for every naming style",
              g[("54-1", "rbcL")]["F"] == "54-1-rbcL_1F.ab1" and g[("54-10", "matK")]["R"] == "54-10-matK_1326R.ab1"
              and g[("54-19", "trnH-psbA")]["R"] == "54-19-trnH-psbAR.ab1" and g[("MH", "16S rRNA")]["R"] == "MH-800R.ab1"
              and g[("PY-02", "ITS region")]["R"] == "PY-02-ITS-ITS-4.ab1" and g[("B2_skru", "COI")]["F"].startswith("B2_skru-COI-F"),
              sorted(g))
        check("primer pairs split", SP.split_primers("trnH_psbAF-trnH_psbAR") == ("trnH_psbAF", "trnH_psbAR")
              and SP.split_primers("ITS-1F-ITS-4") == ("ITS-1F", "ITS-4") and SP.split_primers("27F/1492R") == ("27F", "1492R"))
        from collections import OrderedDict
        SP.write_xlsx_plain(tmp / "form.xlsx", OrderedDict([("Phylogenetics", [
            ["[Sequencing] Phylogenetics Tree Analysis Request Form"],
            ["No.", "*Sample Name", "*Sample Name in result file", "*Primer Name",
             "Description (also add any relevant reference)", "Additional Request "],
            [1, "1_NN", "54-1", "rbcL_1F-rbcL724_R", "rbcL_1F: ATG / rbcL724_R: TCG", "ref MK123456.1"],
            [2, "1_NN", "54-10", "matK390F-matK1326R", "", "outgroup NR_024570.1"],
            [3, "", "", "", "", "AB000001.1"]])]))
        plain = SP._xlsx_plain(tmp / "form.xlsx")
        check("xlsx without openpyxl: written and read back by the built-in reader",
              plain[0][0] == "Phylogenetics" and plain[0][1][2][:3] == ["1", "1_NN", "54-1"], plain[0][1][:3])
        form = SP.read_request_form(tmp / "form.xlsx")
        check("request form: rows, primer pair, locus, accessions, outgroup",
              len(form["samples"]) == 2 and form["samples"][0]["locus"] == "rbcL"
              and form["accessions"] == ["MK123456.1", "AB000001.1"] and form["outgroup"] == ["NR_024570.1"], form)
        SP.write_xlsx_plain(tmp / "form163.xlsx", OrderedDict([("WGS", [
            ["No.", "*Sample Name", "*Genus/Species", "*Grouping", "Description (also add any relevant reference)",
             "Additional Request"],
            [1, "Gallibacterium", "Gallibacterium anatis", "1 position", "16S tree with reference accession numbers", ""],
            [2, "CP114281.1"], [3, "GU475462.1"], [4, "CP103874.1"], [5, "GU475462.1"], [6, "CP103874.1"],
            [7, "GU475462.1"]])]))
        f163 = SP.read_request_form(tmp / "form163.xlsx")
        check("request form: accessions typed in the Sample Name column are references, not samples (U2BI-163)",
              [x["sample"] for x in f163["samples"]] == ["Gallibacterium"]
              and f163["accessions"] == ["CP114281.1", "GU475462.1", "CP103874.1"]
              and len(f163["accessions_given"]) == 6, f163)
        notes = SP.accession_notes(f163["accessions_given"])
        check("log: how many accessions were given, how many distinct, which repeated",
              notes[0].startswith("reference accessions: 6 given, 3 distinct") and "GU475462.1 ×3" in notes[1], notes)
        try:          # the values main.py passes (v2.65.0 sent "20.0" to an int option: every Sanger run stopped)
            pa = SP.parse_args(["--input", "i", "--output", "o", "--tree_reference_count", "18",
                                "--tree_max_per_species", "5", "--req_min_coverage", "20.0", "--min_trimmed_length", "200",
                                "--min_mean_q", "20", "--species_identity", "98.65"])
            ok_args = pa.req_min_coverage == 20.0 and pa.tree_max_per_species == 5
        except SystemExit:
            ok_args = False
        mp_ = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        check("command line: the options and values main.py passes are accepted (20.0 %, 5 per species)",
              ok_args and '"--req_min_coverage", str(max(0.0, min(100.0, float(' in mp_)
        ix_ = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("Run again of a Sanger job: accessions, outgroup and reference settings can be changed first",
              'if(String(params.marker).toUpperCase() === "SANGER") return sgRerunEdit(params)' in ix_
              and 'id="sgReOut"' in ix_ and 'querySelectorAll("input,select,textarea")' in ix_)
        check("requested accessions have their own coverage floor (20 %), BLAST references 70 %",
              SP.DEFAULTS["REQ_MIN_COVERAGE"] == 20 and SP.DEFAULTS["REF_MIN_COVERAGE"] == 70
              and 'P["REQ_MIN_COVERAGE"] if k in requested' in (ROOT / "backend" / "sanger_pipeline.py").read_text())
        _mafft = SP.run_mafft
        q_ = "ACGT" * 100
        part_ = "-" * 300 + q_[300:]                          # a short partial record: 25 % of the sample region
        SP.run_mafft = lambda seqs, work, name, threads: OrderedDict(
            (k, q_ if k in ("Q1", "R1") else part_) for k in seqs)
        try:
            tq = SP.build_tree("16S", [{"id": "Q1", "label": "S1", "seq": q_}], [
                {"accession": "AA1.1", "species": "X a", "strain": "", "type_material": True, "source": "BLAST", "seq": q_},
                {"accession": "BB1.1", "species": "", "strain": "", "type_material": False, "source": "requested", "seq": part_},
                {"accession": "CC1.1", "species": "X b", "strain": "", "type_material": False, "source": "BLAST", "seq": part_}],
                tmp / "bt", 1, dict(SP.DEFAULTS))
        finally:
            SP.run_mafft = _mafft
        check("tree QC: a requested short record (25 %) stays, a BLAST one of the same coverage is left out — and said why",
              tq["n_references"] == 2 and [(r["source"], r["reason"]) for r in tq["rejected"]] == [("BLAST", "LOW_COVERAGE")]
              and "CC1.1 (BLAST): LOW_COVERAGE" in SP._rejected_text(tq), tq.get("rejected"))
        gf = {(x["sample"], x["locus"]): x for x in SP.group_reads(names[:4], form)}
        check("form: reported names; 54-1 does not take 54-10's files",
              gf[("1_NN", "rbcL")]["F"] == "54-1-rbcL_1F.ab1" and gf[("1_NN", "matK")]["F"] == "54-10-matK_390F.ab1", gf)
        check("accessions per locus", SP.parse_accessions("rbcL: AB1234567.1, MK123456.1; matK: KX000001.1")
              == {"rbcL": ["AB1234567.1", "MK123456.1"], "matK": ["KX000001.1"]})

        # ── BLAST XML → hits → identification ─────────────────────────────
        def hit(acc, title, ident, alen=500, qf=1, qt=500, bits=900):
            return (f"<Hit><Hit_id>gi|1|gb|{acc}|</Hit_id><Hit_def>{title}</Hit_def><Hit_accession>{acc.split('.')[0]}</Hit_accession>"
                    f"<Hit_len>1500</Hit_len><Hit_hsps><Hsp><Hsp_bit-score>{bits}</Hsp_bit-score><Hsp_evalue>0</Hsp_evalue>"
                    f"<Hsp_query-from>{qf}</Hsp_query-from><Hsp_query-to>{qt}</Hsp_query-to><Hsp_hit-from>10</Hsp_hit-from>"
                    f"<Hsp_hit-to>509</Hsp_hit-to><Hsp_identity>{ident}</Hsp_identity><Hsp_gaps>0</Hsp_gaps>"
                    f"<Hsp_align-len>{alen}</Hsp_align-len></Hsp></Hit_hsps></Hit>")
        xml = ("<BlastOutput><BlastOutput_iterations><Iteration><Iteration_query-def>S1_16S</Iteration_query-def>"
               "<Iteration_query-len>500</Iteration_query-len><Iteration_hits>"
               + hit("NR_075005.2", "Bacillus velezensis strain FZB42 16S ribosomal RNA, complete sequence", 500, bits=920)
               + hit("MZ1.1", "Uncultured bacterium clone X 16S", 500, bits=925)
               + hit("CP171208.1", "Bacillus amyloliquefaciens strain HN11 chromosome &gt;gi|9|gb|X| other", 499, bits=915)
               + "</Iteration_hits></Iteration></BlastOutput_iterations></BlastOutput>")
        hits = SP.parse_blast_xml(xml)["S1_16S"]["hits"]
        check("BLAST XML: accession, species, strain, identity, coverage, type material, first title only",
              hits[0]["accession"] == "NR_075005.2" and hits[0]["species"] == "Bacillus velezensis"
              and hits[0]["strain"] == "FZB42" and hits[0]["pident"] == 100.0 and hits[0]["query_coverage"] == 100.0
              and hits[0]["type_material"] and ">gi" not in hits[2]["title"], hits[:1])
        idn = SP.identify(hits, P, "16S rRNA")
        check("identification: uncultured ignored, 16S ties → genus level with both species named",
              idn["top"]["accession"] == "NR_075005.2" and idn["level"] == "species (ambiguous)"
              and "Bacillus amyloliquefaciens" in idn["tied_species"] and idn["species_threshold"] == 98.65, idn)
        one = SP.identify([dict(hits[0], pident=97.0)], P, "16S rRNA")
        check("identification: below the 16S species threshold → genus", one["level"] == "genus" and one["call"] == "Bacillus sp.")
        cal = dict(hits[0], accession="NR_180225.1", species="Calidifontibacillus erzurumensis", strain="P2",
                   title="Calidifontibacillus erzurumensis strain P2 16S ribosomal RNA", bitscore=919)
        mi = SP.identify(hits + [cal], P, "16S rRNA")
        check("a lone record from another genus at the same identity is a minority match, not a second genus",
              mi["genus"] == "Bacillus" and mi["minority_matches"] == ["Calidifontibacillus erzurumensis"]
              and mi["level"] == "species (ambiguous)", mi)
        sv = SP.svg_tree("((A:0.001,B:0.002):0.001,Q1:0.001,O1:0.9);", {"A": "Bacillus a X1.1", "B": "Bacillus b X2.1",
                         "Q1": "S1", "O1": "Escherichia coli X3.1"}, {"Q1": "query", "O1": "outgroup"})
        check("a distant outgroup is drawn with a shortened, marked branch", "branch 0.90, cut" in sv and "outgroup" in sv)
        many = [dict(hits[0], accession=f"CP{i:06d}.1", strain=f"S{i}", type_material=False, bitscore=900 - i)
                for i in range(6)]
        one_sp = SP.pick_refs([{"hits": many, "consensus_length": 500}], dict(P, TREE_REFERENCE_COUNT=18))
        five_sp = SP.pick_refs([{"hits": many, "consensus_length": 500}], dict(P, TREE_REFERENCE_COUNT=18,
                                                                               TREE_MAX_PER_SPECIES=5))
        check("BLAST references per species: 1 by default, more strains of the same species when raised",
              len(one_sp) == 1 and len(five_sp) == 5, (len(one_sp), len(five_sp)))
        refs = SP.pick_refs([{"hits": hits, "consensus_length": 500}], dict(P, TREE_REFERENCE_COUNT=5))
        check("tree references: type material first, uncultured left out",
              [h["accession"] for h in refs] == ["NR_075005.2", "CP171208.1"], [h["accession"] for h in refs])
        check("tree split by genus (auto)", [n for n, _l, _i in SP.tree_sets(
            [{"locus": "16S rRNA", "identification": {"genus": "Bacillus"}},
             {"locus": "16S rRNA", "identification": {"genus": "Escherichia"}}], "auto")]
              == ["16S rRNA - Bacillus", "16S rRNA - Escherichia"])

        # ── reports from a results JSON ───────────────────────────────────
        out = tmp / "res"
        (out / "samples" / "S1_16S_rRNA").mkdir(parents=True)
        res = {"id": "S1_16S_rRNA", "sample": "S1", "locus": "16S rRNA", "F_file": "S1-16S-27F.ab1",
               "R_file": "S1-16S-1492R.ab1", "F_qc": {k: v for k, v in qf.items() if k not in ("seq", "qual")},
               "R_qc": {k: v for k, v in qr.items() if k not in ("seq", "qual")},
               "merge": {k: v for k, v in m.items() if k not in ("consensus", "consensus_qual")},
               "consensus": m["consensus"], "consensus_length": len(m["consensus"]), "consensus_n_percent": 0,
               "assembly_status": "PAIRED_CONSENSUS", "qc_status": "PASS", "warnings": [], "hits": hits,
               "identification": idn, "primers": ["27F", "1492R"], "tree": "16S rRNA"}
        (out / "sanger_results.json").write_text(json.dumps({"summary": {
            "n_files": 2, "parameters": P, "tools": {"mafft": "7.526"}, "warnings": [],
            "blast": {"label": "NCBI web BLAST (megablast) — core_nt"}, "timestamp": "2026-12-07T10:00:00"},
            "samples": [res], "trees": {"16S rRNA": {"status": "too few sequences for a tree (3; at least 4 needed)",
                                                     "samples": ["S1_16S_rRNA"]}}}, default=str))
        full = SR.build_html(out)
        check("full report: summary, chromatogram QC, BLAST table, methods",
              "Sanger sequencing" in full and "S1-16S-27F.ab1" in full and "NR_075005.2" in full
              and "Kim et al. 2014" in full and "No tree" in full)
        (tmp / "c.svg").write_text('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 760 134" width="760" height="134"></svg>')
        check("report figures get an explicit height (no SVG stretched to a whole page)",
              "width:170mm;height:30.0mm" in SR._svg(tmp / "c.svg", 170))
        cr = SR.build_sample_html(out, "S1_16S_rRNA", company="ACME Lab Co., Ltd.", order_id="SS-1")
        check("customer report in the lab's layout: no company name, Page n, green top-hit table, NCBI link, 2 parts",
              "ACME" not in cr and '"Page " counter(page)' in cr and 'class="top"' in cr
              and "https://www.ncbi.nlm.nih.gov/nucleotide/" in cr and "Target: 16S rRNA Gene" in cr
              and "SS-1" in cr and "CONSENSUS SEQUENCE" in cr.upper())
        check("one tree per sample by default (the lab reports a tree per sample)",
              "default=\"sample\"" in (ROOT / "backend" / "sanger_pipeline.py").read_text())
        compact = SR.build_html(out, detail=False, order_id="U2BI-1")
        check("order summary report (delivery): summary + methods, no chromatogram pages, order ID in the header",
              "U2BI-1" in compact and "Methods" in compact and "S1-16S-27F.ab1" not in compact
              and len(compact) < len(full))
        one_html = SR.build_sample_html(out, "S1_16S_rRNA")
        check("customer report: sample info, top hit, conclusion, consensus",
              "IDENTIFICATION REPORT" in one_html and "CONCLUSION" in one_html and "27F, 1492R" in one_html
              and "<i>Bacillus</i>" in one_html and m["consensus"][:60] in one_html)

        u2 = SR.build_sample_html(out, "S1_16S_rRNA", order_id="U2BI-195")
        check("U2Bio order (U2BI…): U2Bio logo, the lab's conclusion and FASTA name; other orders stay white label",
              SR.is_u2bio("U2BI-195") and SR.is_u2bio(" u2bi_180") and not SR.is_u2bio("SS-1")
              and "data:image/png;base64," in u2 and 'alt="U2Bio"' in u2 and "based on NCBI database" in u2
              and "&gt;S1_16S_Region" in u2 and "data:image/png" not in cr and 'alt="U2Bio"' not in one_html)
        allc = SR.build_customer_html(out, order_id="U2BI-195")
        check("U2Bio order: the run's customer report = every sample's MOLECULAR IDENTIFICATION REPORT",
              SR.customer_samples(out) == ["S1_16S_rRNA"] and allc.count("IDENTIFICATION REPORT") == 1
              and "U2BI-195" in allc and SR.customer_samples(out, ["S1"]) == ["S1_16S_rRNA"])
        # v2.84.0: both customer reports — one sample and every sample — are on the letterhead, and
        # the title block they write is styled by the CSS the letterhead brings with it
        plainc = SR.build_customer_html(out, order_id="SS-1")
        check("U2Bio customer reports (one sample and the whole order) print on the letterhead",
              all('class="u2b-lh"' in x and "Trok Wat Chan Nai" in x and 'class="u2b-title"' in x
                  and ".u2b-t {" in x and x.count('class="u2b-title"') == x.count("Target:")
                  for x in (u2, allc))
              and 'class="u2b-lh"' not in plainc and "Trok Wat Chan Nai" not in plainc)
        wc = SR.build_customer_html(out, order_id="U2BI-195", word=True)
        check("the Word customer report carries the order, so docx_export adds the letterhead",
              SR.U2.order_of(wc) == "U2BI-195" and "<h1>MOLECULAR IDENTIFICATION REPORT</h1>" in wc)
        try:                       # what main._sanger_customer_report makes: customer pages + the run's full results
            from weasyprint import HTML as _WH
            sids = SR.customer_samples(out)
            dd = [_WH(string=SR.build_sample_html(out, x, order_id="U2BI-1"), base_url=str(out)).render() for x in sids]
            fl = SR.U2.brand(SR.build_html(out, company="", samples=sids, order_id="U2BI-1"), "sanger_run", "U2BI-1")
            dd.append(_WH(string=fl, base_url=str(out)).render())
            pdf = dd[0].copy([pg for d in dd for pg in d.pages]).write_pdf()
            check("U2Bio Sanger PDF: customer report, then the full results (chromatogram QC) on the letterhead",
                  len(pdf) > 10000 and len(dd[-1].pages) >= 2 and "S1-16S-27F.ab1" in fl and "SANGER<br>SEQUENCING REPORT" in fl)
        except ImportError:
            check("U2Bio Sanger PDF: skipped (no weasyprint)", True)
        try:                       # the real endpoint (v2.64.0 failed with a bare HTTP 500 here: NameError)
            from fastapi.testclient import TestClient
            import main as MAIN
            MAIN.jobs["sgU2"] = {"job_id": "sgU2", "job_name": "U2BI-163", "marker": "SANGER", "status": "completed",
                                 "output_dir": str(out)}
            try:
                tc = TestClient(MAIN.app)
                rp = tc.post("/report", json={"job_ids": ["sgU2"], "format": "pdf"})
                rw = tc.post("/report", json={"job_ids": ["sgU2"], "format": "docx"})
                # 501 = weasyprint / python-docx not installed where the tests run: nothing to check then
                check("POST /report, U2BI Sanger order: PDF built (no bare 500)",
                      rp.status_code == 501 or (rp.status_code == 200 and rp.content[:4] == b"%PDF"
                                                and "MOLECULAR_IDENTIFICATION_REPORT" in rp.headers.get("content-disposition", "")),
                      (rp.status_code, rp.text[:300]))
                check("POST /report, U2BI Sanger order: Word built (no bare 500)", rw.status_code in (200, 501),
                      (rw.status_code, rw.text[:300]))
            finally:
                MAIN.jobs.pop("sgU2", None)
        except (ImportError, RuntimeError) as e:   # no httpx: starlette's TestClient raises RuntimeError
            check(f"POST /report: skipped ({str(e)[:60]})", True)
        mp = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        check("Report button: a U2BI Sanger order gets the customer reports (each from Page 1), not the run report",
              "if sr.is_u2bio(order):" in mp and "docs[0].copy([pg for d in docs for pg in d.pages])" in mp
              and (ROOT / "backend" / "assets" / "u2bio_logo.png").is_file()
              and "u2bioOrder(" in (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8"))

        fo = {"samples": [{"sample": "1_NN", "file_name": "54-1", "primers": ["rbcL_1F", "rbcL724_R"], "locus": "rbcL"},
                          {"sample": "9_Ph", "file_name": "9-Ph", "primers": ["matK390F", "matK1326R"], "locus": "matK"}]}
        go = SP.group_reads(["9-Ph-matK-390F.ab1", "9-Ph-matK-1326R.ab1", "54-1-rbcL_1F.ab1", "54-1-rbcL724_R.ab1"], fo)
        check("samples in the request form's row order, not the file names'",
              [g["sample"] for g in go] == ["1_NN", "9_Ph"], [g["sample"] for g in go])
        ov = [{"key": "form|9_Ph|matK", "sample": "9_Ph", "locus": "matK", "F": "9-Ph-matK-390F.ab1", "R": "x"},
              {"key": "form|1_NN|rbcL", "sample": "1_NN", "locus": "rbcL", "F": "54-1-rbcL_1F.ab1", "R": "y"}]
        check("Run again (the app's table): still in the request form's order",
              [g["sample"] for g in SP.group_reads([], fo, ov)] == ["1_NN", "9_Ph"])

        # ── names: current NCBI Taxonomy (offline: _http replaced) ─────────
        _real = SP._http

        def _fake(url, data=None, timeout=0):
            if data and data.get("db") == "nuccore":
                return json.dumps({"result": {"uids": ["1", "2"], "1": {"accessionversion": "KT1.1", "taxid": 222},
                                              "2": {"accessionversion": "PX2.1", "taxid": 222}}})
            return json.dumps({"result": {"uids": ["222"], "222": {"scientificname": "Strobilanthes cusia"}}})
        SP._http = _fake
        import os as _os2
        _os2.environ["NGAMP_SANGER_CACHE"] = str(tmp / "cache")
        try:
            hh = [{"accession": "KT1.1", "title": "Baphicacanthus cusia voucher B1 psbA", "species": "Baphicacanthus cusia"},
                  {"accession": "PX2.1", "title": "Strobilanthes cusia isolate Sc66 chloroplast", "species": "Strobilanthes cusia"}]
            ren = SP.current_names(hh)
        finally:
            SP._http = _real
        check("synonym: a record submitted under an old name gets the current NCBI Taxonomy name",
              ren == {"Baphicacanthus cusia": "Strobilanthes cusia"} and hh[0]["species"] == "Strobilanthes cusia"
              and hh[0]["species_submitted"] == "Baphicacanthus cusia" and "species_submitted" not in hh[1], (ren, hh))
        check("Alignment-Descriptions: E value written like NCBI (0.0)",
              SP.alignment_descriptions([{"title": "x", "species": "y", "bitscore": 900.0, "total_score": 900.0,
                                          "query_coverage": 100.0, "evalue": 0.0, "pident": 99.5, "subject_length": 1,
                                          "accession": "A1.1"}])[0]["E value"] == "0.0")
        check("customer report without a form: primer names from the file names",
              SR.primers_from_files({"sample": "54-19", "F_file": "54-19-trnH-psbA_F.ab1",
                                     "R_file": "54-19-trnH-psbAR.ab1"}) == "trnH-psbA_F / trnH-psbAR")
        cg = SR.conclusion({"sample": "X", "locus": "trnH-psbA", "identification": {
            "level": "genus (ambiguous)", "call": "Baphicacanthus / Strobilanthes (genus unresolved)",
            "top": {"species": "Baphicacanthus cusia", "strain": "", "pident": 99.8, "query_coverage": 100}}})
        check("conclusion: genus (ambiguous) says several genera match (not 'below the genus threshold')",
              "more than one genus" in cg and "below the genus threshold" not in cg, cg)
        import wgs_taxonomy as _WT
        aud = SP.branch_audit(_WT.parse_newick("((Q1:0.001,R1:0.002):0.001,(R2:0.001,R3:0.4):0.002);"),
                              {"Q1": "sample", "R1": "ref one", "R2": "ref two", "R3": "far ref"})
        check("branch_length_audit: a long branch is flagged",
              any(r["node"] == "far ref" and r["flag"].startswith("LONG") for r in aud)
              and any(r["node"] == "sample" and r["flag"] == "OK" for r in aud), aud)

        # ── customer delivery zip (layout of the lab's Example_result) ───────
        main_py = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        a_, b_ = main_py.index("# Sanger delivery package:"), main_py.index('@app.get("/results/{job_id}/sanger_package")')
        import re as _re, threading as _th, os as _os, zipfile as _zf
        ns = {"re": _re, "json": json, "os": _os, "shutil": shutil, "threading": _th, "Path": Path,
              "jobs": {"J1": {"job_name": "U2BI-1"}}, "_ZIP_LOCKS": {}, "__file__": str(ROOT / "backend" / "main.py")}
        exec(main_py[a_:b_], ns)
        st = {}
        zp = ns["_sg_pkg_build"]("J1", out, st)
        names = _zf.ZipFile(zp).namelist()
        check("delivery zip: one sample too = a folder <sample>_<locus> (as U2BI-195) + the order's workbook and FASTA",
              zp.name == "U2BI-1.zip" and st.get("done") == st.get("n") == 3
              and any(n.startswith("U2BI-1/S1_16S_rRNA/MOLECULAR IDENTIFICATION REPORT.") for n in names)
              and "U2BI-1/S1_16S_rRNA/U2Bio_Sanger_QC_Merge_Results.xlsx" in names
              and "U2BI-1/S1_16S_rRNA/U2Bio_Sanger_QC_Merge_Results_consensus.fasta" in names
              and ("U2BI-1/S1_16S_rRNA/Alignment-Descriptions.csv" in names
                   or not (out / "samples" / "S1_16S_rRNA" / "Alignment-Descriptions.csv").exists())
              and "U2BI-1/U2Bio_Sanger_QC_Merge_Results.xlsx" in names
              and not any(n.startswith("U2BI-1/MOLECULAR IDENTIFICATION REPORT.") for n in names),
              names)
        td_ = out / "Tree" / "16S_rRNA"
        td_.mkdir(parents=True, exist_ok=True)
        for f_ in ("tree.png", "tree.svg", "tree_ids.nwk", "tree_midpoint_ufboot.nwk", "mafft.log", "iqtree_ml.iqtree",
                   "round1.tmp"):
            (td_ / f_).write_text("x")
        ns["_SG_PKG"].clear()
        _os.utime(out / "sanger_results.json")
        nt = _zf.ZipFile(ns["_sg_pkg_build"]("J1", out, {})).namelist()
        tp = "U2BI-1/S1_16S_rRNA/Tree/"
        check("delivery zip: Tree/ has every tree file (png, svg, ids, mafft.log) and the lab's names, as U2BI-195",
              all(tp + f_ in nt for f_ in ("tree.png", "tree.svg", "tree_ids.nwk", "tree_midpoint_ufboot.nwk", "mafft.log",
                                           "iqtree_ml.iqtree", "tree_unrooted_ufboot.png", "tree_unrooted_ufboot.nwk"))
              and tp + "round1.tmp" not in nt, [n for n in nt if "/Tree/" in n])
        shutil.rmtree(td_)
        D2 = json.loads((out / "sanger_results.json").read_text())
        r2 = json.loads(json.dumps(D2["samples"][0])); r2["id"], r2["sample"] = "S2_16S_rRNA", "S2"
        D2["samples"].append(r2)
        (out / "sanger_results.json").write_text(json.dumps(D2, default=str))
        ns["_SG_PKG"].clear()
        zp2 = ns["_sg_pkg_build"]("J1", out, {})
        n2 = _zf.ZipFile(zp2).namelist()
        check("delivery zip: several samples = a folder each + the order's workbook and FASTA; Report/ (summary, full, customer reports) beside it",
              any(n.startswith("Report/Sanger_Summary_Report.") for n in n2)
              and any(n.startswith("Report/S2_16S_rRNA_MOLECULAR IDENTIFICATION REPORT.") for n in n2)
              and any(n.startswith("Report/Sanger_Full_Report.") for n in n2)
              and "U2BI-1/U2Bio_Sanger_QC_Merge_Results.xlsx" in n2
              and any(n.startswith("U2BI-1/S2_16S_rRNA/MOLECULAR IDENTIFICATION REPORT.") for n in n2), n2)
        D2["samples"].pop()
        (out / "sanger_results.json").write_text(json.dumps(D2, default=str))
        zp = ns["_sg_pkg_build"]("J1", out, {})
        check("delivery zip: cached (ready) until the results change",
              ns["_sg_pkg_view"]("J1", out)["state"] == "ready")
        _os.utime(out / "sanger_results.json")
        _os.utime(zp, (1, 1))
        check("delivery zip: rebuilt after the results change", ns["_sg_pkg_view"]("J1", out)["state"] == "none")

        # ── result previews on the job page ─────────────────────────────────
        import result_preview_more as RPM
        pv = RPM.build(out, "sanger", use_cache=False)
        titles = [x["title"] for x in pv["sections"]]
        check("job page previews: identification table, read QC, trees, Download results",
              titles[:2] == ["Identification", "Chromatograms and read QC"] and "Download results" in titles
              and pv["sections"][0]["items"][0]["kind"] == "table", titles)
        fe0 = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("previews shown for Sanger / WGS jobs too", "!isWgs && !isPg && !isSg ? '<div id=\"prevBox\">" not in fe0
              and '"result_preview_more"' in (ROOT / "backend" / "main.py").read_text(encoding="utf-8"))

        # ── wiring ─────────────────────────────────────────────────────────
        check("main.py: SANGER run, upload preview, results, package, report",
              all(x in main_py for x in ('marker == "SANGER"', "sanger_pipeline.py", "_sanger_preview",
                                         "/sanger_package.zip", "sanger_results.json", "SANGER_EXTS")))
        fe = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("console: Sanger form, results page, report kind",
              all(x in fe for x in ('key:"Sanger"', 'marker:"SANGER"', "renderSangerForm", "renderSangerResults", 'KIND === "sanger"',
                                    "sanger_accessions", "sgDownload(", "/sanger_package\"")))
        lic = (ROOT / "backend" / "license.py").read_text()
        check("licence: Sanger on bit 11 (name = the console key, matched to marker SANGER)",
              '("Sanger",    11)' in lic and '("PopGen",    10)' in lic)
    except Exception:
        traceback.print_exc()
        FAILS.append("sanger: exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
