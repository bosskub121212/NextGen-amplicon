#!/usr/bin/env python3
"""Bracken's estimate for a species that rests on a handful of reads (shotgun_pipeline.tame_bracken).

6c8ecfa0, a soil sample: 10 reads on Burkholderia mallei (nearly identical to B. pseudomallei) became 73,190 and the first
species of the report. The numbers of the rows below are that run's; the tables are made here."""
from __future__ import annotations

import csv
import sys
import tempfile
import traceback
import types
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:500]}"))
    if not cond:
        FAILS.append(name)


HEAD = ["name", "taxonomy_id", "taxonomy_lvl", "kraken_assigned_reads", "added_reads", "new_est_reads", "fraction_total_reads"]
SP = [("Burkholderia mallei", 13373, 10, 73190), ("Burkholderia pseudomallei", 28450, 116, 522),
      ("Bradyrhizobium diazoefficiens", 1355477, 1287, 28957), ("Bifidobacterium bifidum", 1681, 15, 6213),
      ("Reyranella sp.", 1929291, 5022, 6853), ("Rare thing", 77, 12, 30)]


def files(d: Path):
    with open(d / "bracken_species.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(HEAD)
        t = sum(x[3] for x in SP)
        for n, i, k, e in SP:
            w.writerow([n, i, "S", k, e - k, e, f"{e / t:.5f}"])
    est = {i: e for _n, i, _k, e in SP}
    brk = est[13373] + est[28450]
    rest = est[1355477] + est[1929291]
    tot = sum(est.values())
    L = [(tot, 0, "R", 1, "root"), (tot, 0, "D", 2, "  Bacteria"), (brk + rest, 0, "P", 1224, "    Pseudomonadota"),
         (brk, 0, "G", 32008, "      Burkholderia"), (brk, 0, "G1", 111527, "        pseudomallei group"),
         (est[13373],) * 2 + ("S", 13373, "          Burkholderia mallei"), (est[28450],) * 2 + ("S", 28450, "          Burkholderia pseudomallei"),
         (est[1355477],) * 2 + ("S", 1355477, "      Bradyrhizobium diazoefficiens"), (est[1929291],) * 2 + ("S", 1929291, "      Reyranella sp."),
         (est[1681],) * 2 + ("S", 1681, "    Bifidobacterium bifidum"), (30, 30, "S", 77, "    Rare thing")]
    (d / "bracken_species.report").write_text("".join(f"{100 * c / tot:6.2f}\t{c}\t{o}\t{r}\t{i}\t{n}\n" for c, o, r, i, n in L))


def main():
    print("Bracken estimates that rest on a handful of reads")
    try:
        import shotgun_pipeline as P
        import shotgun_report as R
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            files(d)
            tsv, rep = d / "bracken_species.tsv", d / "bracken_species.report"
            got = P.tame_bracken(tsv, rep, 1_761_238)
            est = {k: v[1] for k, v in P.parse_bracken(tsv).items()}
            check("10 reads that became 73,190 are 10 again, and said so", [x["name"] for x in got]
                  == ["Burkholderia mallei", "Bifidobacterium bifidum"] and got[0]["bracken"] == 73190 and est[13373] == 10 and est[1681] == 15, got)
            check("species with reads of their own keep their estimate", est[1355477] == 28957 and est[28450] == 522 and est[1929291] == 6853, est)
            check("a small estimate of a rare species is left alone", est[77] == 30, est)
            rows = {v[4]: v for v in (x.rstrip("\n").split("\t") for x in open(rep))}
            check("the Kraken-style report follows, on every rank above", int(rows["13373"][1]) == 10 and int(rows["32008"][1]) == 532
                  and int(rows["1"][1]) == sum(e for e in est.values()) and rows["1"][0].strip() == "100.00", rows["32008"])
            lin, sp, _u, clas = P.parse_report(rep)
            check("and is still read as before", sp[28450] == 522 and lin[13373]["Genus"] == "Burkholderia" and clas == int(rows["1"][1]))
            check("what Bracken wrote is kept beside it", "73190" in (d / "bracken_species.tsv.raw").read_text()
                  and "73190" in (d / "bracken_species.report.raw").read_text())
            check("a second pass changes nothing", P.tame_bracken(tsv, rep, 1_761_238) == [])
            (d / "x.tsv").write_text("a\tb\n1\t2\n")
            check("a table of another shape is left alone", P.tame_bracken(d / "x.tsv", rep, 1000) == [])
        sm = {"bracken_inflated": {"CT1": got, "CT2": [dict(got[0], bracken=999)]}, "kraken_db_name": "k2_pluspf_16_GB_20261022"}
        n = R._inflated_note(sm, ["CT1"])
        check("the report says which, for its own samples only", "73,190" in n and "999" not in n and R._inflated_note({}, ["CT1"]) == "", n)
        run = types.SimpleNamespace(tax={"1": {"Species": "Burkholderia pseudomallei"}, "2": {"Species": "Reyranella sp."}}, abund={"1": 522, "2": 9})
        w = R._watch_note(run, ["CT1"])
        check("a dangerous name comes with a warning, an ordinary one does not", "pseudomallei" in w and "not evidence" in w and "Reyranella" not in w, w)
        lo = " ".join(R.why_unclassified(dict(sm, _host_seen=6959), {}, 1761238, 21382029, "none"))
        hi = " ".join(R.why_unclassified(dict(sm, _host_seen=3_000_000), {}, 3_100_000, 21382029, "none"))
        check("host reads are not blamed when the index holds the human genome and saw none of it",
              "not a sample full of human DNA" in lo and "Two things" not in lo and "Switching it on" in hi and "Two things" in hi, lo)
    except Exception:
        traceback.print_exc()
        FAILS.append("test_bracken_inflation_fast crashed")
    print("All Bracken-estimate checks passed" if not FAILS else f"{len(FAILS)} failed: {', '.join(FAILS)}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
