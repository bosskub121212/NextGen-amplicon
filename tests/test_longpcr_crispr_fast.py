"""CRISPR/Cas editing at the cut site (longpcr_crispr.py + longpcr_pipeline.py) on simulated reads:
guide → cut site on both strands, the quantification window, per-read classification (insertion,
deletion, substitution, unmodified), per-position counts, the allele table, the unedited control's
background, the workbook / figures in the delivery and the report section. Simulated data only."""
from __future__ import annotations

import gzip
import random
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:600]}"))
    if not cond:
        FAILS.append(name)


COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def reads_of(rng, template: str, n: int, err=0.004):
    """n reads of the template with a low per-base error, half of them reverse-complemented."""
    out = []
    for _ in range(n):
        s = []
        for b in template:
            r = rng.random()
            if r < err * 0.4:
                s.append(rng.choice("ACGT".replace(b, "")))
            elif r < err * 0.7:
                pass
            elif r < err:
                s.append(b + rng.choice("ACGT"))
            else:
                s.append(b)
        seq = "".join(s)
        out.append(rc(seq) if rng.random() < 0.5 else seq)
    return out


def write_fq(p: Path, seqs):
    with gzip.open(p, "wt") as fh:
        for i, s in enumerate(seqs):
            fh.write(f"@r{i} RG:Z:x_dna_r10.4.1_e8.2_400bps_sup@v5.2.0_barcode01\n{s}\n+\n{'5' * len(s)}\n")


def main():
    print("CRISPR/Cas editing at the cut site (simulated reads)")
    import longpcr_crispr as LC
    import longpcr_pipeline as L

    # ── the cut site from the guide ──────────────────────────────────────────
    rng = random.Random(11)
    guide = "".join(rng.choice("ACGT") for _ in range(20))
    ref = "".join(rng.choice("ACGT") for _ in range(600))
    ref = ref[:200] + guide + "TGG" + ref[223:]
    g = LC.find_cut(ref, guide)
    check("guide on the + strand: cut 3 bp before the PAM, PAM found",
          g and g["cut"] == 217 and g["strand"] == "+" and g["pam"] == "TGG" and g["pam_ok"], g)
    other = "".join(rng.choice("ACGT") for _ in range(600))
    ref2 = other[:300] + "CCA" + rc(guide) + other[323:]
    g2 = LC.find_cut(ref2, guide)
    check("the same guide on the - strand: found by reverse complement, cut 3 bp into the protospacer",
          g2 and g2["strand"] == "-" and g2["cut"] == 306 and g2["pam"] == "TGG" and g2["pam_ok"], g2)
    check("no PAM next to the protospacer: still reported, pam_ok False",
          (lambda x: x and not x["pam_ok"])(LC.find_cut(ref[:200] + guide + "TAA" + ref[223:], guide)))
    check("a guide that is not in the sequence, and a too-short guide, give nothing",
          LC.find_cut(ref, "ACGTACGTACGTACGTACGT") is None and LC.find_cut(ref, "ACGTAC") is None)
    check("guide per sample: 'S1=…; S2=…' and one guide for every sample",
          LC.guide_for("S1=AAAACCCCGGGGTTTTACGT; S2=TTTTGGGGCCCCAAAATGCA", "S2") == "TTTTGGGGCCCCAAAATGCA"
          and LC.guide_for("acgtacgtacgtacgtacgu", "S9") == "ACGTACGTACGTACGTACGT"
          and LC.guide_for("S1=AAAACCCCGGGGTTTTACGT", "S2") == "")

    # ── per-read classification ──────────────────────────────────────────────
    P = LC.Profile(ref, 217, 10)
    P.add(0, "600M", ref)                                            # unmodified
    P.add(0, "217M5D378M", ref[:217] + ref[222:])                    # 5 bp deletion at the cut
    P.add(0, "217M2I600M"[:9] + "383M", ref[:217] + "GC" + ref[217:])  # 2 bp insertion at the cut
    sub = ref[:215] + ("A" if ref[215] != "A" else "C") + ref[216:]
    P.add(0, "600M", sub)                                            # one substitution in the window
    P.add(0, "100M400M"[:4] + "96M", ref[:196])                      # does not span the window
    far = ref[:50] + ref[56:]
    P.add(0, "50M6D544M", far)                                       # deletion far from the cut
    r = P.result(dict(g, guide=guide))
    check("classification: 6 reads aligned, 5 span the window, 1 insertion, 1 deletion, 1 substitution, "
          "2 unmodified (the far deletion is outside the window)",
          r["reads_aligned"] == 6 and r["reads_spanning"] == 5 and r["insertion"] == 1 and r["deletion"] == 1
          and r["substitution"] == 1 and r["unmodified"] == 2 and r["indel"] == 2,
          {k: r[k] for k in ("reads_aligned", "reads_spanning", "insertion", "deletion", "substitution",
                             "unmodified", "indel")})
    check("percentages are of the reads that span the window", r["pct_deletion"] == 20.0
          and r["pct_indel"] == 40.0 and r["pct_unmodified"] == 40.0, r["pct_deletion"])
    check("window: ±10 bp around the cut, the wild-type sequence of the window is reported",
          r["window_start"] == 208 and r["window_end"] == 227 and r["wt_window"] == ref[207:227], r["wt_window"])
    check("indel sizes: −5 and +2, one read each", dict(r["net_size"]) == {-5: 1, 2: 1}, r["net_size"])
    o0 = r["pos_start"]
    check("per position: the deletion covers 217-221, the insertion is counted before 217",
          r["pos_del"][217 - o0] == 1 and r["pos_del"][221 - o0] == 1 and r["pos_del"][222 - o0] == 0
          and r["pos_ins"][217 - o0] == 1 and r["pos_sub"][215 - o0] == 1,
          (r["pos_del"][216 - o0:223 - o0], r["pos_ins"][217 - o0], r["pos_sub"][215 - o0]))
    check("per position: only the reads that span the window are counted, so the per-position "
          "percentages can never pass 100 %",
          r["pos_cov"][217 - o0] == 5 and max(LC.position_rows(dict(r, ref=ref))[1:],
                                              key=lambda x: x[9])[9] <= 100,
          r["pos_cov"][217 - o0])
    check("nucleotide per position: the deleted base is counted as a deletion, A/C/G/T from the reads",
          r["base"][217 - o0][4] == 1 and sum(r["base"][217 - o0]) == 5
          and r["base"][215 - o0]["ACGT".find(sub[215])] == 1, r["base"][217 - o0])
    check("one class per read for the figures: they add up to 100 % with unmodified",
          abs(r["pct_only_deletion"] + r["pct_only_insertion"] + r["pct_only_substitution"]
              + r["pct_unmodified"] - 100.0) < 0.01,
          (r["pct_only_deletion"], r["pct_only_insertion"], r["pct_only_substitution"], r["pct_unmodified"]))
    check("the per-position arrays are kept around the cut only, so a whole-genome wild type does not "
          "fill the memory", len(r["pos_cov"]) <= 2 * LC.MAXP + 10
          and len(LC.Profile("A" * 5_000_000, 2_500_000, 10).base) <= 2 * LC.MAXP + 10, len(r["pos_cov"]))
    # a read that reaches into the window but does not cover it is left out of both numerator and denominator
    P2 = LC.Profile(ref, 217, 10)
    P2.add(0, "600M", ref)
    bad = ref[:218] + ("A" if ref[218] != "A" else "C") + ref[219:]
    P2.add(0, "220M", bad[:220])                      # ends inside the window
    r2 = P2.result(dict(g, guide=guide))
    check("a read that ends inside the window is counted as partial, not as unmodified",
          r2["reads_aligned"] == 2 and r2["reads_spanning"] == 1 and r2["reads_partial"] == 1
          and r2["pos_cov"][218 - r2["pos_start"]] == 1,
          (r2["reads_spanning"], r2["reads_partial"]))
    # an N in the wild type is not a substitution
    refn = ref[:212] + "N" + ref[213:]
    P3 = LC.Profile(refn, 217, 10)
    for _ in range(50):
        P3.add(0, "600M", ref)
    r3 = P3.result(dict(g, guide=guide))
    check("an N (or another ambiguous base) in the wild type does not make every read a substitution",
          r3["pct_substitution"] == 0.0 and r3["pct_unmodified"] == 100.0
          and r3["alleles"][0]["type"] == "unmodified",
          (r3["pct_substitution"], r3["alleles"][0]["type"]))
    # a deletion larger than the window keeps its real size
    P4 = LC.Profile(ref, 217, 10)
    P4.add(0, "150M400D50M", ref[:150] + ref[550:])
    check("a deletion larger than the window is reported with its real length, not clipped to the window",
          dict(P4.result(None)["del_size"]) == {400: 1}, P4.result(None)["del_size"])
    # a guide in two places, and a Cas12a-style 5' PAM
    twice = ref + ref
    check("a guide found more than once: the first is used and the others are reported",
          (lambda x: x["hits"] == 2 and x["other_cuts"] == [818])(LC.find_cut(twice, guide)),
          LC.find_cut(twice, guide))
    ref12 = "".join(rng.choice("ACGT") for _ in range(400))
    ref12 = ref12[:100] + "TTTA" + guide + ref12[124:]
    c12 = LC.find_cut(ref12, guide, "TTTV", 18, "5prime")
    check("Cas12a: the PAM is read before the protospacer and the cut is 18 bp into it",
          c12 and c12["pam"] == "TTTA" and c12["pam_ok"] and c12["cut"] == 122, c12)
    check("a sample with no read spanning the window is drawn as 'no read', not as 100 % unmodified",
          "no read spans the window" in LC.svg_stacked([{"sample": "X", "reads_spanning": 0,
                                                         "pct_only_deletion": 0, "pct_only_insertion": 0,
                                                         "pct_only_substitution": 0}]))
    al = {a["allele"]: a for a in r["alleles"]}
    wt = ref[207:227]
    check("allele table: the wild-type window, '-' for deleted bases, lower case for inserted bases",
          al[wt]["reads"] == 2 and al[wt]["type"] == "unmodified"
          and any("-" in a and v["type"] == "deletion" for a, v in al.items())
          and any(any(c.islower() for c in a) and v["type"] == "insertion" for a, v in al.items()),
          list(al))

    # ── the unedited control's background ────────────────────────────────────
    def crow(name, **kw):
        d = {"set": "S", "sample": name, "target": "ref"}
        for k in LC.PCT_KEYS:
            d["pct_" + k] = kw.get(k, 0.0)
        return d
    rows = [crow("WT", insertion=0.1, deletion=0.2, substitution=4.0, indel=0.3, modified=4.2),
            crow("E1", insertion=10.0, deletion=30.0, substitution=5.0, indel=40.0, modified=44.0)]
    LC.apply_control(rows, {"WT"})
    check("control: the background is subtracted and never goes below zero; the control is marked",
          rows[1]["corrected_pct_indel"] == 39.7 and rows[1]["corrected_pct_substitution"] == 1.0
          and rows[1]["control_sample"] == "WT" and rows[0]["is_control"] and not rows[1]["is_control"],
          rows[1])
    check("control found by name: WT, control, unedited, mock — not an edited sample",
          all(LC.is_control(x) for x in ("WT", "S1_control", "unedited-1", "NP25-WT", "mock", "Ctrl_2"))
          and not any(LC.is_control(x) for x in ("WTF1", "SAMPLE3", "gRNA2")))

    # ── wiring ───────────────────────────────────────────────────────────────
    mp = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    fe = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    hl = (ROOT / "backend" / "longpcr_pipeline.py").read_text(encoding="utf-8")
    check("app wiring: the job fields reach the pipeline, the console form has the guide / PAM / window / "
          "control boxes and the job page shows the editing table",
          all(x in mp for x in ("lpcr_guide:", "lpcr_pam:", "lpcr_window:", "lpcr_control:", '"--crispr",',
                                '"--crispr_window",', "lpcr_pam_side:"))
          and all(x in fe for x in ("lpGuide", "lpPam", "lpWin", "lpCtrl", "lpSide", "lpcr_guide", "D.crispr_head"))
          and all(x in hl for x in ("import longpcr_crispr as LC", "crispr_sample(", "write_crispr_files(")))

    # ── a region instead of a guide (v2.85.3) ────────────────────────────────
    # A customer's sample made without a guide RNA, who says the change should be at positions
    # 160-180 of the amplicon: there is no cut site, the window is the region itself.
    check("region: '160-180' is positions 160 to 180, 1-based, both ends included",
          LC.parse_region("160-180") == (159, 179), LC.parse_region("160-180"))
    check("region: an en dash, '..', 'to' and a reversed pair all read the same",
          all(LC.parse_region(x) == (159, 179) for x in ("160–180", "160..180", "160 to 180", "180-160")),
          [LC.parse_region(x) for x in ("160–180", "160..180", "160 to 180", "180-160")])
    check("region: something that is not a region is refused, not guessed",
          all(LC.parse_region(x) is None for x in ("", "abc", "160", "0-20", "ACGTACGT")))
    check("region: the forms people type — '160-180 bp', 'pos 160-180', '160:180', a minus sign",
          all(LC.parse_region(x) == (159, 179) for x in ("160-180bp", "160-180 bp", "pos 160-180",
                                                         "160:180", "160−180", "c.160-180")),
          [LC.parse_region(x) for x in ("160-180bp", "160-180 bp", "pos 160-180", "160:180", "160−180")])
    check("region: '160-180, 200-220' is NOT quietly the last of the two — it is reported",
          LC.region_for("160-180, 200-220", "S1") is None
          and any("one region per sample" in b for b in LC.region_problems("160-180, 200-220")),
          (LC.region_for("160-180, 200-220", "S1"), LC.region_problems("160-180, 200-220")))
    check("region: a region longer than 2 kb is refused (a typo on a large reference)",
          isinstance(LC.region_site("A" * 3_000_000, 1000, 1_900_000), str)
          and any("longer than" in b for b in LC.region_problems("1000-1900000")))
    check("region: a record can be named in front, and '160:180' alone is still a range",
          LC.region_for("WT_amplicon:160-180", "S1") == (159, 179)
          and LC.region_record("WT_amplicon:160-180", "S1") == "WT_amplicon"
          and LC.region_record("160:180", "S1") == "")
    check("region and guide per sample: the sample name matches in any case ('s1=' means S1)",
          LC.region_for("s1=160-180", "S1") == (159, 179)
          and LC.guide_for("s1=AAAACCCCGGGGTTTTACGT", "S1") == "AAAACCCCGGGGTTTTACGT")
    check("region per sample: 'S1=160-180; S2=150-170', and one for every sample",
          LC.region_for("S1=160-180; S2=150-170", "S2") == (149, 169)
          and LC.region_for("160-180", "anything") == (159, 179)
          and LC.region_for("S1=160-180", "S9") is None)
    check("a region past the end of the wild type is said, not quietly clipped",
          isinstance(LC.region_site("A" * 170, 159, 179), str)
          and "runs past the end" in LC.region_site("A" * 170, 159, 179))
    site = LC.region_site(ref, 159, 179)
    check("region site: no PAM, no strand, a centre for the figures, and the bounds",
          site["mode"] == "region" and site["lo"] == 159 and site["hi"] == 179
          and 159 <= site["cut"] <= 180 and site["region"] == [160, 180], site)

    PR = LC.Profile(ref, site["cut"], 10, site["lo"], site["hi"])
    PR.add(0, "600M", ref)                                              # unmodified
    PR.add(0, "170M3D427M", ref[:170] + ref[173:])                      # 3 bp deletion inside
    PR.add(0, "195M4D401M", ref[:195] + ref[199:])                      # deletion at 196: outside
    PR.add(165, "200M", ref[165:365])                                   # starts inside: does not span
    rr = PR.result(dict(site, guide=""))
    check("region window: exactly 160-180, with the wild-type bases of that stretch",
          rr["window_start"] == 160 and rr["window_end"] == 180 and rr["wt_window"] == ref[159:180],
          (rr["window_start"], rr["window_end"]))
    check("region classification: the deletion inside is counted, the one outside is not, and a read "
          "that starts inside the region is not counted as spanning it",
          rr["reads_spanning"] == 3 and rr["deletion"] == 1 and rr["unmodified"] == 2
          and rr["reads_partial"] == 1, {k: rr[k] for k in ("reads_spanning", "deletion", "unmodified",
                                                            "reads_partial")})
    check("the result says it was a region", rr["mode"] == "region")
    row = LC.summary_row(dict(rr, sample="S1", set="NP1", reference="amp"))
    check("the summary row reads as a region: no guide, no PAM, no cut position, the window as 160-180",
          row[3] == "(region, no guide)" and row[4] == "" and row[5] == "" and row[6] == "160-180", row[:7])
    gr = LC.summary_row(dict(r, sample="S1", set="NP1", reference="amp"))
    check("and a guide's row is unchanged: the guide, the cut and ±10 bp",
          gr[3] == guide and gr[5] == 218 and gr[6] == "±10 bp", gr[:7])
    sv = LC.svg_positions(rr)
    check("the position figure marks the region and draws no cut line, since there is no cut",
          "region 160-180" in sv and ">cut<" not in sv)
    check("the definitions sheet explains what a region means",
          any(d[0] == "Region (no guide)" for d in LC.defs()))
    sn = LC.svg_nucleotides(dict(rr, ref=ref))
    check("the nucleotide figure in region mode: no invented cut line, and the whole region drawn",
          ">cut<" not in sn and "positions 155-185" in sn, sn[-160:])
    wide = LC.Profile(ref, 250, 10, 49, 449)
    wide.add(0, "600M", ref)
    snw = LC.svg_nucleotides(dict(wide.result({"mode": "region"}), ref=ref))
    check("a wide region (50-450) is drawn whole, not ±20 around its middle",
          "positions 45-455" in snw, snw[-120:])
    c_rows = [dict(rr, sample="WT", set="NP1", target="amp", window_start=60, window_end=80),
              dict(rr, sample="E1", set="NP1", target="amp")]
    LC.apply_control(c_rows, {"WT"})
    check("a control measured over a different window is not subtracted, and the row says why",
          "corrected_pct_indel" not in c_rows[1] and "not corrected" in (c_rows[1].get("note") or ""),
          c_rows[1].get("note"))
    s_rows = [dict(rr, sample="WT", set="NP1", target="amp"), dict(rr, sample="E1", set="NP1", target="amp")]
    LC.apply_control(s_rows, {"WT"})
    check("the same window: the control is subtracted as before", "corrected_pct_indel" in s_rows[1])

    ap_ok = "--crispr_region" in hl and 'a.crispr = "on" if ((a.guide or "").strip() or (a.crispr_region' in hl
    check("pipeline: --crispr_region exists, and turns the analysis on by itself like a guide does", ap_ok)
    check("pipeline: a sample with a region and no guide is analysed, and a guide wins if both are given",
          "rg = None if g else LC.region_for(" in hl and "crispr_sample(S, sm, res, a, refs, pins, sw, logf, g, region=rg)" in hl)
    check("app: the job field reaches the pipeline, as --crispr_region=VALUE so a leading '-' is not an option",
          "lpcr_region:" in mp and '"--crispr_region=" + _rg' in mp)
    check("pipeline: a control with no region of its own is measured at the site the others share",
          "if not g and not rg and crispr_is_control(S, a):" in hl and "def common_region(" in hl)
    check("pipeline: a named control with no editing result is said, not silently skipped",
          "has no editing result (no guide or region for it)" in hl)
    check("pipeline: several reference records and no record named → the record most reads map to",
          "def majority_record(" in hl and "the record most reads map to" in hl)
    check("pipeline: the methods paragraph describes guide and region samples separately when mixed",
          "for the samples made with a guide" in hl and "for the samples made without a guide RNA" in hl)
    check("console: the New job form has the region box, and it is posted",
          'id="lpRegion"' in fe and "lpcr_region: ((document.getElementById(\"lpRegion\")" in fe.replace("'", '"')
          or ('id="lpRegion"' in fe and 'lpcr_region: ((document.getElementById("lpRegion")' in fe))
    check("console: Run again can set the guide or the region on a Long-PCR job",
          "function lpcrCrisprStep()" in fe and '["lpcr_region", "Region instead of a guide"' in fe
          and 'sp.key === "ONT-LPCR") sp = {key: sp.key, steps: sp.steps.concat([lpcrCrisprStep()])}' in fe)

    if not L.tool("minimap2"):
        print("  (minimap2 not installed here — the end-to-end check is skipped)")
        return

    # ── end to end: control + two edited samples ─────────────────────────────
    tmp = Path(tempfile.mkdtemp(prefix="lpcrispr_"))
    try:
        up = tmp / "up"
        up.mkdir(parents=True)
        cut = 217
        dele = ref[:cut - 2] + ref[cut + 3:]                      # 5 bp deletion over the cut
        ins = ref[:cut] + "GC" + ref[cut:]                        # 2 bp insertion at the cut
        write_fq(up / "WT.fastq.gz", reads_of(rng, ref, 300))
        write_fq(up / "E1.fastq.gz", reads_of(rng, dele, 180) + reads_of(rng, ref, 120))
        write_fq(up / "E2.fastq.gz", reads_of(rng, ins, 150) + reads_of(rng, ref, 150))
        (up / "wildtype_ref.fasta").write_text(f">WT_amplicon\n{ref}\n")
        out = tmp / "out"
        rcode = L.main(["--input", str(up), "--output", str(out), "--threads", "2", "--medaka", "off",
                        "--job_name", "CRISPR_SIM", "--variant_mode", "consensus",
                        "--references", "WT_amplicon", "--guide", guide, "--control", "WT",
                        "--crispr_window", "10"])
        import json as _json
        D = _json.loads((out / "longpcr_results.json").read_text())
        rows = {r[1]: dict(zip(D["crispr_head"], r)) for r in D["crispr"]}
        check("the run finished and every sample has an editing row", rcode == 0 and set(rows) == {"WT", "E1", "E2"},
              (rcode, list(rows)))
        e1, e2, wtr = rows.get("E1", {}), rows.get("E2", {}), rows.get("WT", {})
        check("E1: ~60 % of the reads carry the 5 bp deletion (simulated 180 of 300)",
              50 <= float(e1.get("Percent_deletion", 0)) <= 70 and float(e1.get("Percent_insertion", 100)) < 10,
              {k: e1.get(k) for k in ("Percent_deletion", "Percent_insertion", "Reads_spanning")})
        check("E2: ~50 % of the reads carry the 2 bp insertion (simulated 150 of 300)",
              40 <= float(e2.get("Percent_insertion", 0)) <= 60 and float(e2.get("Percent_deletion", 100)) < 10,
              {k: e2.get(k) for k in ("Percent_insertion", "Percent_deletion")})
        check("the unedited control has almost no indel and is the background of the other samples",
              float(wtr.get("Percent_indel", 100)) < 10 and e1.get("Control_sample") == "WT"
              and 45 <= float(e1.get("Corrected_percent_indel", 0)) <= 70,
              {"WT_indel": wtr.get("Percent_indel"), "E1_corrected": e1.get("Corrected_percent_indel")})
        check("substitutions: the sequencing error of the control is subtracted (corrected ≈ 0)",
              float(e1.get("Corrected_percent_substitution", 99)) <= 5
              and float(wtr.get("Percent_substitution", -1)) >= 0,
              {"E1": e1.get("Corrected_percent_substitution"), "WT": wtr.get("Percent_substitution")})
        check("the cut site and the guide are reported with every row",
              int(e1.get("Cut_position", 0)) == cut + 1 and e1.get("Guide") == guide and e1.get("PAM") == "TGG",
              {k: e1.get(k) for k in ("Cut_position", "Guide", "PAM")})
        # ── the same reads, no guide: a region over the edit, and a region away from it ──
        # What a customer without a guide RNA asks for ("look at 160-180"). Over the edit the numbers
        # must match the guide run's; away from it they must be ~0 — that is what shows the region,
        # and nothing else, decides what is counted.
        for reg, label in (("208-227", "over"), ("400-420", "away")):
            out_r = tmp / f"out_region_{label}"
            rc_r = L.main(["--input", str(up), "--output", str(out_r), "--threads", "2", "--medaka", "off",
                           "--job_name", "CRISPR_SIM", "--variant_mode", "consensus",
                           "--references", "WT_amplicon", "--crispr_region", reg, "--control", "WT"])
            DR = _json.loads((out_r / "longpcr_results.json").read_text())
            rr_ = {r[1]: dict(zip(DR["crispr_head"], r)) for r in DR["crispr"]}
            e1r = rr_.get("E1", {})
            check(f"region {reg} ({label}): the run finished with no guide and every sample has a row",
                  rc_r == 0 and set(rr_) == {"WT", "E1", "E2"}, (rc_r, list(rr_)))
            check(f"region {reg} ({label}): the row says region, no guide, window {reg}",
                  e1r.get("Guide") == "(region, no guide)" and e1r.get("Window") == reg
                  and e1r.get("Cut_position") in ("", None),
                  {k: e1r.get(k) for k in ("Guide", "Window", "Cut_position")})
            if label == "over":
                check("region over the edit: E1 shows the same ~60 % deletion the guide run found",
                      50 <= float(e1r.get("Percent_deletion", 0)) <= 70
                      and abs(float(e1r.get("Percent_deletion", 0)) - float(e1.get("Percent_deletion", 0))) < 3,
                      {"region": e1r.get("Percent_deletion"), "guide": e1.get("Percent_deletion")})
                check("region over the edit: E2 shows the ~50 % insertion",
                      40 <= float(rr_.get("E2", {}).get("Percent_insertion", 0)) <= 60,
                      rr_.get("E2", {}).get("Percent_insertion"))
                rep = next((out_r / "Final_Report_All_Sets").rglob("*.html"), None)
                html = rep.read_text(encoding="utf-8") if rep else ""
                check("the report says no guide RNA was used and names the region",
                      "no guide RNA was used" in html and "208-227" in html, rep)
            else:
                # The simulated reads carry 0.24 % indel error per base, so any 21-bp window shows ~5 %
                # of reads with an indel in EVERY sample, edited or not. Away from the edit E1 must look
                # like the unedited control — the control-corrected value is what says "no editing here".
                wtr_ = rr_.get("WT", {})
                raw_e1, raw_wt = float(e1r.get("Percent_indel", 100)), float(wtr_.get("Percent_indel", -100))
                corr = e1r.get("Corrected_percent_indel", "")
                check("region away from the edit: E1 looks like the unedited control (only the reads' own "
                      "error), so the corrected indel is about 0 — the region decides what is counted",
                      abs(raw_e1 - raw_wt) < 3 and corr != "" and float(corr) <= 3
                      and float(e1r.get("Percent_deletion", 100)) < 10,
                      {"E1_raw": raw_e1, "WT_raw": raw_wt, "E1_corrected": corr,
                       "E1_deletion": e1r.get("Percent_deletion")})
        # ── a FASTA with a decoy record FIRST, region with no record named ──
        decoy = "".join(rng.choice("ACGT") for _ in range(600))
        up2 = tmp / "up_multi"
        import shutil as _sh
        _sh.copytree(up, up2)
        (up2 / "wildtype_ref.fasta").write_text(f">OTHER_amp\n{decoy}\n>WT_amplicon\n{ref}\n")
        out_m = tmp / "out_multi"
        L.main(["--input", str(up2), "--output", str(out_m), "--threads", "2", "--medaka", "off",
                "--job_name", "CRISPR_SIM", "--variant_mode", "consensus", "--references", "x",
                "--crispr_region", "208-227", "--control", "WT"])
        DM = _json.loads((out_m / "longpcr_results.json").read_text())
        rm_ = {r[1]: dict(zip(DM["crispr_head"], r)) for r in DM["crispr"]}
        check("several reference records, the decoy first: the region is taken on the record the reads "
              "are from, and E1 shows its deletion",
              rm_.get("E1", {}).get("Wild_type") == "WT_amplicon"
              and 50 <= float(rm_.get("E1", {}).get("Percent_deletion", 0)) <= 70,
              {k: rm_.get("E1", {}).get(k) for k in ("Wild_type", "Percent_deletion", "Reads_spanning")})

        # ── per-sample regions that leave the control out ──
        out_p = tmp / "out_persample"
        L.main(["--input", str(up), "--output", str(out_p), "--threads", "2", "--medaka", "off",
                "--job_name", "CRISPR_SIM", "--variant_mode", "consensus", "--references", "WT_amplicon",
                "--crispr_region", "E1=208-227; E2=208-227", "--control", "WT"])
        DP = _json.loads((out_p / "longpcr_results.json").read_text())
        rp_ = {r[1]: dict(zip(DP["crispr_head"], r)) for r in DP["crispr"]}
        check("per-sample regions without the control: the control is measured at the same region and "
              "E1 is corrected against it",
              "WT" in rp_ and rp_["WT"].get("Window") == "208-227" and rp_.get("E1", {}).get("Control_sample") == "WT"
              and rp_["E1"].get("Corrected_percent_indel") not in ("", None),
              {k: rp_.get(k, {}).get("Window") for k in ("WT", "E1")} | {"E1_ctrl": rp_.get("E1", {}).get("Control_sample")})

        # ── mixed: E1 with a guide, E2 and the control with a region ──
        out_x = tmp / "out_mixed"
        L.main(["--input", str(up), "--output", str(out_x), "--threads", "2", "--medaka", "off",
                "--job_name", "CRISPR_SIM", "--variant_mode", "consensus", "--references", "WT_amplicon",
                "--guide", f"E1={guide}", "--crispr_region", "WT=208-227; E2=208-227", "--control", "WT"])
        rep_x = next((out_x / "Final_Report_All_Sets").rglob("*.html"), None)
        hx = rep_x.read_text(encoding="utf-8") if rep_x else ""
        check("mixed guide and region samples: the methods describe both, not the guide for all",
              "for the samples made with a guide" in hx and "made without a guide RNA" in hx, rep_x)
        dv = out / "Final_Report_All_Sets" / "CRISPR_SIM" / "E1"
        check("delivery: the editing workbook and the three figures are beside the sample's other files",
              (dv / "E1_CRISPR_editing.xlsx").exists() and (dv / "E1_CRISPR_positions.svg").exists()
              and (dv / "E1_CRISPR_nucleotides.svg").exists() and (dv / "E1_CRISPR_indel_sizes.svg").exists(),
              sorted(p.name for p in dv.iterdir()) if dv.exists() else "no folder")
        import openpyxl
        wb = openpyxl.load_workbook(dv / "E1_CRISPR_editing.xlsx")
        check("the workbook has the summary, the per-position table, the alleles, the indel sizes and the "
              "definitions", [s for s in wb.sheetnames] == ["Editing_Summary", "Per_Position", "Alleles",
                                                            "Indel_Sizes", "Definitions"], wb.sheetnames)
        pos = list(wb["Per_Position"].values)
        hdr = [str(x) for x in pos[0]]
        c_del = hdr.index("Percent_deletion")
        atcut = [r for r in pos[1:] if r[0] == cut + 1]
        check("the per-position table shows the deletion peaking at the cut site",
              atcut and float(atcut[0][c_del]) > 40, atcut[:1])
        wb.close()
        rep = (out / "longpcr_report.html").read_text(encoding="utf-8")
        check("the report has the CRISPR section, the figures and the allele table",
              "CRISPR/Cas editing against the wild-type sequence" in rep and rep.count("<svg") >= 3
              and "Allele in the window" in rep and "control" in rep)
        sm = openpyxl.load_workbook(out / "Final_Report_All_Sets" / "LongPCR_Final_Summary_100x.xlsx")
        check("the final summary workbook has the CRISPR_Editing sheet and its definitions",
              "CRISPR_Editing" in sm.sheetnames and "CRISPR_Definitions" in sm.sheetnames, sm.sheetnames)
        sm.close()
        # no guide → no CRISPR analysis, nothing else changes
        out2 = tmp / "out2"
        L.main(["--input", str(up), "--output", str(out2), "--threads", "2", "--medaka", "off",
                "--job_name", "NOGUIDE", "--variant_mode", "consensus"])
        D2 = _json.loads((out2 / "longpcr_results.json").read_text())
        check("no guide: the analysis is not run and the report has no CRISPR section",
              not D2.get("crispr") and "CRISPR" not in (out2 / "longpcr_report.html").read_text(encoding="utf-8"))

        # ── short reads (Illumina / MGI 2x150, a fragmented ~490 bp amplicon), as order U2BI-198 ──
        check("read 1 + read 2 file names become one sample (X_R1/X_R2, X.R1/X.R2, X_1/X_2, X_R1_001)",
              all(L.pair_mates(d) == {b} and list(d) == [b] for d, b in (
                  ({"A_R1": [1], "A_R2": [2]}, "A"), ({"B.R1": [1], "B.R2": [2]}, "B"),
                  ({"C_1": [1], "C_2": [2]}, "C"), ({"D_R1_001": [1], "D_R2_001": [2]}, "D")))
              and L.pair_mates({"E_R1": [1]}) == set())
        amp = "".join(rng.choice("ACGT") for _ in range(489))
        g2 = "".join(rng.choice("ACGT") for _ in range(20))
        amp = amp[:310] + g2 + "AGG" + amp[333:]
        c2 = 310 + 20 - 3
        dl = amp[:c2 - 2] + amp[c2 + 2:]                          # a 4 bp deletion over the cut

        def frags(template, n):
            out = []
            for _ in range(n):
                ln = rng.randint(80, 260)
                st = rng.randint(0, len(template) - ln)
                f = template[st:st + ln]
                f = "".join(b if rng.random() > 0.001 else rng.choice("ACGT".replace(b, "")) for b in f)
                out.append(f)
            return out

        def write_pairs(stem, fr):
            with gzip.open(su / f"{stem}_R1.fastq.gz", "wt") as a1, gzip.open(su / f"{stem}_R2.fastq.gz", "wt") as a2:
                for i, f in enumerate(fr):
                    r1, r2 = f[:150], rc(f)[:150]
                    a1.write(f"@C25:S:{i} 1:L:0:AT\n{r1}\n+\n{'I' * len(r1)}\n")
                    a2.write(f"@C25:S:{i} 2:L:0:AT\n{r2}\n+\n{'I' * len(r2)}\n")
        su = tmp / "short"
        su.mkdir()
        write_pairs("CTRL", frags(amp, 3000))
        write_pairs("H40", frags(amp, 1800) + frags(dl, 1200))
        write_pairs("H90", frags(amp, 360) + frags(dl, 2640))
        (su / "WT_ref.fasta").write_text(f">WT_amp\n{amp}\n")
        out3 = tmp / "out3"
        L.main(["--input", str(su), "--output", str(out3), "--threads", "2", "--medaka", "off",
                "--job_name", "SHORT", "--references", "WT_amp", "--guide", g2, "--control", "CTRL"])
        D3 = _json.loads((out3 / "longpcr_results.json").read_text())
        r3 = {r[1]: dict(zip(D3["crispr_head"], r)) for r in D3["crispr"]}
        check("short reads: R1 + R2 are one sample each (3 samples, not 6) and every one has an editing row",
              set(r3) == {"CTRL", "H40", "H90"} and len(D3["rows"]) == 3, (list(r3), len(D3["rows"])))
        check("short reads: the 4 bp deletion is measured (~40 % and ~88 % of the fragments), the control ~0 %",
              35 <= float(r3.get("H40", {}).get("Percent_deletion", 0)) <= 46
              and 83 <= float(r3.get("H90", {}).get("Percent_deletion", 0)) <= 93
              and float(r3.get("CTRL", {}).get("Percent_deletion", 99)) < 2,
              {k: r3.get(k, {}).get("Percent_deletion") for k in ("CTRL", "H40", "H90")})
        # U2BI-198: the wild type pasted into the settings, copied from Word, with a region and no guide
        (su / "WT_ref.fasta").unlink()
        out3b = tmp / "out3b"
        word = "HBB WT PCR product\r\n" + "\r\n".join(f"{i + 1} " + " ".join(amp[i:i + 60].lower()[k:k + 10] for k in range(0, 60, 10))
                                                      for i in range(0, len(amp), 60))
        L.main(["--input", str(su), "--output", str(out3b), "--threads", "2", "--medaka", "off", "--job_name", "SHORT",
                "--variant_mode", "reference", "--references", word, "--crispr_region=" + "%d-%d" % (amp.find(g2) + 1, amp.find(g2) + 21), "--control", "CTRL"]
               if g2 in amp else ["--input", str(su), "--output", str(out3b), "--threads", "2", "--medaka", "off", "--job_name", "SHORT",
                "--variant_mode", "reference", "--references", word, "--guide", g2, "--control", "CTRL"])
        D3b = _json.loads((out3b / "longpcr_results.json").read_text())
        r3b = {r[1]: dict(zip(D3b["crispr_head"], r)) for r in D3b["crispr"]}
        check("a wild type pasted into the settings is used: same editing as with the FASTA file",
              set(r3b) == {"CTRL", "H40", "H90"} and abs(float(r3b["H40"]["Percent_deletion"]) - float(r3["H40"]["Percent_deletion"])) < 6
              and abs(float(r3b["H90"]["Percent_deletion"]) - float(r3["H90"]["Percent_deletion"])) < 6,
              {k: r3b.get(k, {}).get("Percent_deletion") for k in ("CTRL", "H40", "H90")})
        (su / "WT_ref.fasta").write_text(f">WT_amp\n{amp}\n")
        # near the end of an amplicon most reads run one way: the deletion 83 % of them carry is not strand bias,
        # an allele only one of two well-covered strands shows is
        P = L.Pile("ACGTTGCA")
        def row(i, fw, rv, dfw, drv):
            for q in (0, 1):
                P.b[q][i] = [0, 0, 0, 0]
                P.dcov[q][i] = 0
            c = "ACGT".index(P.ref[i])
            P.b[0][i][c], P.b[1][i][c] = dfw - fw, drv - rv
            P.b[0][i][(c + 1) % 4], P.b[1][i][(c + 1) % 4] = fw, rv
            h, _m = L.call_variants(P, "x", {"min_depth": 20, "min_alt": 5, "min_af": .1, "indel_min_af": .2, "hp_max": 5, "minor_alt": 3})
            return [r["POS"] for r in h] == [i + 1]
        check("strand bias is judged against the reads that cover the position", row(3, 1757, 308, 2100, 386)
              and not row(3, 400, 5, 1000, 1000) and not row(3, 400, 0, 1000, 0) and not row(3, 15, 1, 95, 5) and row(3, 200, 180, 1000, 1000),
              [row(3, *x) for x in ((1757, 308, 2100, 386), (400, 5, 1000, 1000), (400, 0, 1000, 0), (200, 180, 1000, 1000))])
        check("long sample names fit beside the bars: the shared start goes, the end that tells them apart stays",
              LC._short_labels(["TSN20261104-0852-00003_Homo4bp1_20261106-BAN203_E05", "TSN20261104-0852-00003_Homo4bp90_20261106-BAN203_E06"])
              == ["Homo4bp1_20261106-BAN203_E05", "Homo4bp90_20261106-BAN203_E06"] and LC._short_labels(["A", "B"]) == ["A", "B"]
              and len(set(LC._short_labels(["WT"] + [f"PROJECT-2026-ALPHA_BATCH-0003_PLATE-{i:02d}_LIBRARY-KAPA_{'x' * 30}{i}" for i in range(4)]
                                           + ["Q" * 60 + "1", "Q" * 60 + "2"]))) == 7)
        P2 = LC.Profile("ACGTACGTAC" * 10, 50, 5)
        P2.sub_min_q = 30
        for k in range(100):                        # a real edit read at Q 25 half of the time
            s_ = list("ACGTACGTAC" * 10)
            s_[50] = "T"
            P2.add(0, "100M", "".join(s_), "F" * 100 if k % 2 else "F" * 45 + ":" * 10 + "F" * 45)
        r2 = P2.result({})
        P3 = LC.Profile("ACGTACGTAC" * 10, 50, 5)
        P3.sub_min_q = 30
        P3.add(0, "100M", ("ACGTACGTAC" * 10)[:50] + "N" + ("ACGTACGTAC" * 10)[51:], "F" * 50 + "#" + "F" * 49)
        check("a base the sequencer could not read is no allele of its own", list(P3.alleles) == [P3.ref[P3.lo:P3.hi + 1]], P3.alleles)
        check("weak bases in the window: said to be underestimated, and the per-position rate is of the judged bases",
              r2["pct_substitution"] == 50 and r2["pct_weak_bases"] == 50 and "underestimated" in LC.note_of(dict(r2, sample="x"))
              and [x for x in LC.position_rows(dict(r2, ref=P2.ref)) if x[0] == 51][0][9] == 100, (r2["pct_substitution"], r2["pct_weak_bases"]))
        # U2BI-198: 5-7 % "substitution" in every sample, the 89 %-edited one too — the errors its low-quality bases
        # predict. H40 with a base wrong now and then at Q 15, and 5 % of the molecules with a real change at Q 37.
        sq = tmp / "subq"
        sq.mkdir()
        (sq / "WT_ref.fasta").write_text(f">WT_amp\n{amp}\n")
        lo0 = amp.find(g2) if g2 in amp else 200
        real = amp[:lo0 + 5] + {"A": "G", "G": "A", "C": "T", "T": "C"}[amp[lo0 + 5]] + amp[lo0 + 6:]
        with open(sq / "S.R1.fq", "w") as a1, open(sq / "S.R2.fq", "w") as a2:
            for i, f in enumerate(frags(amp, 2850) + frags(real, 150)):
                for o, r in ((a1, f[:150]), (a2, rc(f)[:150])):
                    q = []
                    b = []
                    for c in r:
                        if rng.random() < 0.02:
                            q.append("0")                       # Q 15, wrong one time in five here
                            b.append(rng.choice("ACGT".replace(c, "")) if rng.random() < 0.2 else c)
                        else:
                            q.append("F")
                            b.append(c)
                    o.write(f"@r{i}\n{''.join(b)}\n+\n{''.join(q)}\n")
        got = {}
        for q in ("30", "0"):
            L.main(["--input", str(sq), "--output", str(tmp / f"subq{q}"), "--threads", "2", "--medaka", "auto", "--job_name", "SUBQ",
                    "--references", "WT_amp", f"--crispr_region={lo0 + 1}-{lo0 + 21}", "--sub_min_q", q])
            Dq = _json.loads((tmp / f"subq{q}" / "longpcr_results.json").read_text())
            got[q] = dict(zip(Dq["crispr_head"], Dq["crispr"][0]))
        x30, x0 = float(got["30"]["Percent_substitution"]), float(got["0"]["Percent_substitution"])
        check("short reads: a substitution needs a base of quality ≥ Q30, so sequencing errors are not reported as edits (true 5 %)",
              3.5 <= x30 <= 7 and x0 > x30 + 5 and f"({x0:.2f}% with every base" in got["30"]["Note"], (x30, x0, got["30"]["Note"]))
        import openpyxl as _ox
        fq = tmp / "subq30" / "Final_Report_All_Sets"
        rq = (fq / "LongPCR_Report.html").read_text(encoding="utf-8")
        allq = rq + (fq / "README.txt").read_text() + (fq / "REPORT_VERSION.txt").read_text()
        check("short reads only: the report, README and version file speak of short reads, not Nanopore or medaka",
              not any("Nanopore" in str(c.value) for f_ in fq.rglob("*.xlsx") for w_ in _ox.load_workbook(f_) for r_ in w_ for c in r_)
              and "Nanopore" not in allq and "medaka" not in allq and "Long-read" not in allq and "quality ≥ Q30" in rq
              and "PCR amplicon sequencing report" in rq, [w for w in ("Nanopore", "medaka", "Long-read") if w in allq])
        bk = _ox.load_workbook(next((fq / "SUBQ" / "S").glob("*_CRISPR_editing.xlsx")))
        pp = [[c.value for c in r] for r in bk["Per_Position"].iter_rows()]
        check("the per-position table says how many bases were too weak to count, and they add up",
              pp[0][-1] == "Bases_under_Q30" and all(r[2] == sum(r[3:8]) + r[12] for r in pp[1:]), (pp[0], pp[1]))
        s3 = {r[1]: dict(zip(D3["head"], r)) for r in D3["rows"]}
        check("short reads: the consensus is the amplicon the reads cover (~489 bp WT, 4 bp shorter for the edited one), "
              "deep coverage passes 100x",
              484 <= int(s3.get("CTRL", {}).get("Consensus_Length_bp") or 0) <= 489
              and 480 <= int(s3.get("H90", {}).get("Consensus_Length_bp") or 0) <= 485
              and int(s3["H90"]["Consensus_Length_bp"]) < int(s3["CTRL"]["Consensus_Length_bp"])
              and s3.get("CTRL", {}).get("100x_Status") == "PASS",
              {k: (v.get("Consensus_Length_bp"), v.get("100x_Status")) for k, v in s3.items()})
        rep3 = (out3 / "longpcr_report.html").read_text(encoding="utf-8")
        check("short reads: the report says how short reads were handled", "Short reads (Illumina / MGI, paired-end) of each sample" in rep3)
        # no reference: the amplicon is assembled from the reads
        out4 = tmp / "out4"
        (su / "WT_ref.fasta").unlink()
        L.main(["--input", str(su), "--output", str(out4), "--threads", "2", "--medaka", "off", "--job_name", "NOREF"])
        D4 = _json.loads((out4 / "longpcr_results.json").read_text())
        s4 = {r[1]: dict(zip(D4["head"], r)) for r in D4["rows"]}
        check("short reads, no reference: the amplicon is assembled from the reads (489 bp) and passes depth",
              486 <= int(s4.get("CTRL", {}).get("Consensus_Length_bp") or 0) <= 489 and s4.get("CTRL", {}).get("100x_Status") == "PASS",
              {k: (v.get("Consensus_Length_bp"), v.get("100x_Status")) for k, v in s4.items()})
    finally:
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    print(("FAILED: " + ", ".join(FAILS)) if FAILS else "All CRISPR checks passed")
    sys.exit(1 if FAILS else 0)
