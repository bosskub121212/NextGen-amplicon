"""ONT Long-PCR target sequencing (longpcr_pipeline.py) on simulated reads: request form, target
read selection, consensus, depth / 100x status, sequence groups, SNP + INS + DEL against the own
consensus and against a reference, delivery layout. Simulated data only (no customer reads)."""
from __future__ import annotations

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
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:600]}"))
    if not cond:
        FAILS.append(name)


COMP = str.maketrans("ACGT", "TGCA")


def mutate_reads(rng, template: str, n: int, err=0.01):
    out = []
    for i in range(n):
        s = []
        j = 0
        while j < len(template):
            b = template[j]
            hp = j > 2 and template[j - 1] == b and template[j - 2] == b and template[j - 3] == b
            r = rng.random()
            if r < err * 0.4:
                s.append(rng.choice("ACGT".replace(b, "")))
            elif r < err * 0.7 or (hp and r < 0.04):
                pass                                    # deletion (extra in homopolymers)
            elif r < err:
                s.append(b + rng.choice("ACGT"))
            else:
                s.append(b)
            j += 1
        seq = "".join(s)
        if rng.random() < 0.5:
            seq = seq.translate(COMP)[::-1]
        out.append(seq)
    return out


def write_fq(p: Path, seqs):
    with gzip.open(p, "wt") as fh:
        for i, s in enumerate(seqs):
            fh.write(f"@r{i} RG:Z:x_dna_r10.4.1_e8.2_400bps_sup@v5.2.0_barcode01\n{s}\n+\n{'5' * len(s)}\n")


def main():
    print("ONT Long-PCR target sequencing (simulated reads)")
    tmp = Path(tempfile.mkdtemp(prefix="lpcr_"))
    try:
        import longpcr_pipeline as L
        check("request-form sizes: single, range, several targets, thousands separator, kb",
              L.parse_size("700") == [(700, 700)] and L.parse_size("4600-4700") == [(4600, 4700)]
              and L.parse_size("500, 750") == [(500, 500), (750, 750)] and L.parse_size("3,000") == [(3000, 3000)]
              and L.parse_size("1.5 kb") == [(1500, 1500)])
        check("sizes: '3kb', '10kb', '500,750' (two targets), '12,500'",
              L.parse_size("3kb") == [(3000, 3000)] and L.parse_size("10kb") == [(10000, 10000)]
              and L.parse_size("500,750") == [(500, 500), (750, 750)] and L.parse_size("12,500") == [(12500, 12500)])
        lens = [697] * 500 + [757] * 300 + [400] * 2000
        tg = L.find_targets(lens, [(700, 700), (760, 760)])
        check("targets: 700 + 760 bp each get their own peak; 2000 junk reads at 400 bp are not the 700 bp target",
              [t["peak"] for t in tg] == [697, 757] and L.find_targets([697] * 300 + [400] * 2000, [(700, 700)])[0]["peak"] == 697,
              [t["peak"] for t in tg])
        check("no size in the form: the main peak by bases (8 kb product, not 250 bp junk)",
              L.find_targets([8000] * 1000 + [250] * 3000, [])[0]["peak"] in (7997, 8002), L.find_targets([8000] * 1000 + [250] * 3000, [])[0])
        gi = L.group_ins({"A" * 58 + "C": [40, 30], "A" * 60: [100, 90], "A" * 61: [20, 20]})
        check("a long insertion read with errors is one event (grouped by length)", len(gi) == 1 and gi[0][1] + gi[0][2] == 300, gi)
        check("medaka model from the reads' basecaller",
              L.model_for_medaka("dna_r10.4.1_e8.2_400bps_sup@v5.2.0") == "r1041_e82_400bps_sup_v5.2.0")
        mp = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        fe = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("app wiring: marker ONT-LPCR runs longpcr_pipeline.py (with the ONT 16S licence), folder import, "
              "results / report / delivery zip endpoints; console form, job page and results view",
              all(x in mp for x in ('elif marker == "ONT-LPCR":', "longpcr_pipeline.py", '{"ONT-LPCR": "ONT-16S"}',
                                    'if kind == "longpcr":', "/results/{job_id}/longpcr_package",
                                    "/results/{job_id}/longpcr_report", "lpcr_variant_mode:"))
              and all(x in fe for x in ('key:"ONT-LPCR"', "renderLpcrForm", "renderLpcrResults", 'STATE.unlocked["ONT-LPCR"] = 1',
                                        'input_type: "longpcr"', "lpcr_variant_mode", "/longpcr_package")))
        if not L.tool("minimap2"):
            print("  (minimap2 not installed here — the analysis checks are skipped)")
            return
        rng = random.Random(7)
        ref = "".join(rng.choice("ACGT") for _ in range(800))
        ref = ref[:300] + "AAAAAA" + ref[306:]                 # a homopolymer run at 301-306
        # sample A: SNP at 101 (C/T→?), deletion of 3 bp at 401-403, insertion of 'GT' after 600
        a = list(ref)
        a[100] = "A" if ref[100] != "A" else "C"
        a_seq = "".join(a)
        a_seq = a_seq[:400] + a_seq[403:]
        a_seq = a_seq[:597] + "GT" + a_seq[597:]
        # sample B: the reference with 30 % of a second allele (SNP at 201)
        b2 = list(ref)
        b2[200] = "G" if ref[200] != "G" else "T"
        b2 = "".join(b2)
        inp = tmp / "in"
        (inp / "NP99001").mkdir(parents=True)
        write_fq(inp / "NP99001" / "SA.fastq.gz", mutate_reads(rng, a_seq, 400)
                 + ["".join(rng.choice("ACGT") for _ in range(rng.randint(60, 200))) for _ in range(80)])
        write_fq(inp / "NP99001" / "SB.fastq.gz", mutate_reads(rng, ref, 280) + mutate_reads(rng, b2, 120))
        c2 = "".join(ch if rng.random() > 0.06 else rng.choice("ACGT".replace(ch, "")) for ch in ref)
        write_fq(inp / "NP99001" / "SC.fastq.gz", mutate_reads(rng, ref, 200) + mutate_reads(rng, c2, 200))
        import openpyxl
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Sample Info"
        ws.append(["Long-Length PCR"])
        ws.append(["*Full Name", "NP99001"])
        ws.append(["No.", "*Sample Name", "Species", "Sample Type", "*Service Requested", "*PCR product size"])
        ws.append([1, "SA", "Simulated", "PCR", "Long-read PCR", "800"])
        ws.append([2, "SB", "Simulated", "PCR", "Long-read PCR", "800"])
        ws.append([3, "SC", "Simulated", "PCR", "Long-read PCR", "800"])
        wb.save(inp / "NP99001" / "NP99001_Nanopore LLPS 500-3000 bp_Test.xlsx")
        (inp / "NP99001" / "wildtype_ref.fasta").write_text(f">WT_ref\n{ref}\n")
        write_fq(inp / "NP99001" / "SE.fastq.gz", ["ACGT" * 20 for _ in range(30)])          # only short reads
        (inp / "NP99001" / "Final_Report_All_Sets").mkdir()
        up = tmp / "up"
        up.mkdir()
        folders = {}
        for f in (inp / "NP99001").iterdir():
            if f.is_file():
                shutil.copy(f, up / f.name)
                folders[f.name] = "NP99001"
        shutil.copy(inp / "NP99001" / "SA.fastq.gz", up / "SA_fastQ.fastq.gz")          # an earlier delivery
        folders["SA_fastQ.fastq.gz"] = "NP99001/Final_Report_All_Sets/NP99001/SA"
        (up / "upload_folders.json").write_text(json.dumps(folders))
        out = tmp / "out"
        rc = L.main(["--input", str(up), "--output", str(out), "--threads", "2", "--medaka", "off",
                     "--variant_mode", "both", "--job_name", "NP99001", "--depth_threshold", "100"])
        check("pipeline exits 0", rc == 0, rc)
        R = json.loads((out / "longpcr_results.json").read_text())
        rows = {r[1]: dict(zip(R["head"], r)) for r in R["rows"]}
        check("request form read: set NP99001, targets named by the size",
              set(rows) == {"SA", "SB", "SC", "SE"} and rows["SA"]["Set"] == "NP99001" and rows["SA"]["Target"] == "Target_800bp", rows)
        D = out / "Final_Report_All_Sets" / "NP99001"
        cons = L.read_fasta(D / "SA" / "SA_Fasta.fasta")[0][1]
        same = cons == a_seq or cons == a_seq.translate(COMP)[::-1]
        ide = L.identity(a_seq, cons, tmp, tmp / "x.log")
        check("consensus of sample A = the simulated template (or ≥ 99.7 % identical)", same or ide >= 99.7,
              (len(cons), len(a_seq), ide))
        check("depth: 400 target reads → PASS at 100x, the 80 short junk reads not assigned",
              rows["SA"]["100x_Status"] == "PASS" and rows["SA"]["Mean_depth_x"] >= 300, rows["SA"])
        import openpyxl as ox
        mw = ox.load_workbook(D / "SA" / "SA_mutations_vs_reference.xlsx")
        muts = [dict(zip([c.value for c in mw["Mutations"][1]], [c.value for c in r])) for r in mw["Mutations"].iter_rows(min_row=2)]
        kinds = sorted((m["TYPE"], m["POS"]) for m in muts)
        check("reference mode: sample A's SNP at 101, 3-bp deletion after 400 and 2-bp insertion after reference base 600 found "
              "in reference coordinates, nothing else",
              kinds == [("DEL", 400), ("INS", 600), ("SNP", 101)] and rows["SA"]["Mutations_vs_reference"] == 3, kinds)
        dl = next(m for m in muts if m["TYPE"] == "DEL")
        check("deletion written VCF-style (anchor base + deleted bases)", len(dl["REF"]) == 4 and len(dl["ALT"]) == 1, dl)
        check("VCF written", any(p.suffix == ".vcf" for p in (D / "SA").iterdir()))
        vw = ox.load_workbook(D / "SB" / "SB_variants.xlsx")
        hi = [dict(zip([c.value for c in vw["HighConf_Alleles"][1]], [c.value for c in r]))
              for r in vw["HighConf_Alleles"].iter_rows(min_row=2)]
        snp = [h for h in hi if h["TYPE"] == "SNP" and 0.2 <= h["ALT_AF"] <= 0.4]
        check("consensus mode: sample B's 30 % allele is a high-confidence SNP (both strands)",
              len(snp) == 1 and snp[0]["BOTH_ORIENTATIONS"], hi[:5])
        mi = [dict(zip([c.value for c in vw["Minor_Alleles"][1]], [c.value for c in r]))
              for r in vw["Minor_Alleles"].iter_rows(min_row=2)]
        hp_hi = [h for h in hi if h["TYPE"] != "SNP" and 299 <= h["POS"] <= 308]
        check("homopolymer indel noise is not high-confidence (flagged instead)",
              not hp_hi, hp_hi)
        check("delivery: per-sample files, set and master summaries, README, manifest, report",
              all((D / "SA" / f).exists() for f in ("SA_fastQ.fastq.gz", "SA_Fasta.fasta", "SA_Depth.xlsx", "SA_variants.xlsx"))
              and (D / "NP99001_Summary.xlsx").exists()
              and (out / "Final_Report_All_Sets" / "LongPCR_Final_Summary_100x.xlsx").exists()
              and (out / "Final_Report_All_Sets" / "DELIVERY_CONTENTS.tsv").exists()
              and (out / "longpcr_report.html").exists())
        dw = ox.load_workbook(D / "SA" / "SA_Depth.xlsx")
        check("depth workbook: summary, per position with DEL / INS columns, definitions",
              dw.sheetnames == ["Depth_Summary", "Depth_Per_Position", "Definitions"]
              and [c.value for c in dw["Depth_Per_Position"][1]][:9] == ["SeqID", "pos", "A", "T", "C", "G", "DEL", "INS_after", "depth"])
        check("population: 30 % second allele → possible mixed (review); 50/50 of two templates 6 % apart → "
              "multiple distinct sequence groups with a groups workbook and FASTA; one template → single",
              rows["SB"]["Population_Status"].startswith("Possible mixed")
              and rows["SC"]["Population_Status"] == "Multiple distinct sequence groups"
              and (D / "SC" / "SC_Sequence_Groups.fasta").exists()
              and rows["SA"]["Population_Status"] == "Single sequence group",
              {k: v["Population_Status"] for k, v in rows.items()})
        check("a sample with only short reads still has its row (NO_TARGET_READS, NOT PASS); an earlier delivery "
              "in the folder is not read as samples",
              rows["SE"]["100x_Status"] == "NOT PASS" and "no consensus" in rows["SE"]["QC_Note"]
              and not any("fastQ" in k for k in rows), rows.get("SE"))
        oc = [L.read_fasta(D / x / f"{x}_Fasta.fasta")[0][1] for x in ("SA", "SB")]
        check("every consensus in the reference's orientation", all(L.strand_vs(ref, c, tmp, tmp / "x.log") == "+" for c in oc))
        rep = (out / "longpcr_report.html").read_text()
        check("report: summary and mutations against the reference", "Mutations against the reference" in rep
              and "WT_ref" in rep)
    except Exception:
        traceback.print_exc()
        FAILS.append("longpcr: exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    print("\n" + ("all long-PCR checks passed" if not FAILS else f"{len(FAILS)} FAILED"))
    sys.exit(1 if FAILS else 0)
