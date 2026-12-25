#!/usr/bin/env python3
"""diagnose_filter_loss.py replays filterAndTrim on simulated trimmed reads and names the reason a
sample lost its reads. Simulated data only."""
from __future__ import annotations

import csv
import gzip
import json
import random
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def main():
    print("\n=== Why a sample lost its reads at filterAndTrim ===")
    import diagnose_filter_loss as D
    rng = random.Random(5)
    q = lambda L, c="I": c * L
    good = [("".join(rng.choice("ACGT") for _ in range(238)), q(238)) for _ in range(200)]
    short = [("".join(rng.choice("ACGT") for _ in range(42)), q(42)) for _ in range(200)]
    noisy = [("".join(rng.choice("ACGT") for _ in range(238)), q(238, "%")) for _ in range(200)]   # Q4
    withn = [("N" + "".join(rng.choice("ACGT") for _ in range(237)), q(238)) for _ in range(200)]
    lowq = [("".join(rng.choice("ACGT") for _ in range(238)), q(50) + "#" + q(187)) for _ in range(200)]
    check("a good read of 238 bp passes truncLen 231", D.replay(good, 231, 2)["pass"] == 200)
    check("a 42 bp read (a primer dimer after trimming) is too short for truncLen 231",
          D.replay(short, 231, 2)["too_short"] == 200)
    check("a full-length read of poor quality fails maxEE, not length",
          D.replay(noisy, 231, 2)["max_EE"] == 200)
    check("a read with an N is dropped (maxN = 0)", D.replay(withn, 231, 2)["has_N"] == 200)
    check("a Q2 base at 51 truncates the read there (truncQ = 2), which then fails truncLen",
          (lambda c: c["too_short"] == 200 and c["lowQ_base"] == 200)(D.replay(lowq, 231, 2)))

    with tempfile.TemporaryDirectory() as tmp:
        res = Path(tmp) / "jobx"
        cut = res / "cutadapt"
        cut.mkdir(parents=True)
        (res / "run_params.json").write_text(json.dumps({"truncLen_F": 231, "truncLen_R": 226}))

        def mk(name, rs):
            for side in ("F", "R"):
                with gzip.open(cut / f"{name}_{side}_cut.fastq.gz", "wt") as f:
                    for i, (s, qq) in enumerate(rs):
                        f.write(f"@r{i}\n{s}\n+\n{qq}\n")
            L = len(rs[0][0])
            json.dump({"read_counts": {"input": len(rs), "output": len(rs), "read1_with_adapter": len(rs),
                                       "read2_with_adapter": len(rs)},
                       "basepair_counts": {"input_read1": 256 * len(rs), "output_read1": L * len(rs),
                                           "output_read2": L * len(rs)}},
                      open(cut / f"{name}.cutadapt.json", "w"))
        mk("GOOD.raw", good)
        mk("DIMER.raw", short)
        with open(res / "read_tracking.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["", "input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim"])
            w.writerow(["GOOD.raw", 1000, 900, 800, 800, 700, 650])
            w.writerow(["DIMER.raw", 1000, 1, 1, 1, 0, 0])
        import io, contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = D.main([str(res)])
        out = buf.getvalue()
        check("the tool runs on a job folder and reads truncLen from the job's own settings",
              rc == 0 and "truncLen 231/226" in out, out[:200])
        check("it names the reason: the dimer sample's reads are shorter than truncLen after trimming",
              "DIMER.raw: most reads are shorter than truncLen" in out and "GOOD.raw:" not in out.split("What it means:")[-1],
              out[-600:])
        check("each sample is listed once even when the best and the worst overlap",
              sum(1 for ln in out.splitlines() if ln.startswith("DIMER.raw ")) == 1, out)

        # BS and BS-2: a prefix glob picked BS-2's report for BS ('-' sorts before '.')
        mk("BS", good)
        mk("BS-2", short)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            D.main([str(res), "BS"])
        line = next((ln for ln in buf.getvalue().splitlines() if ln.startswith("BS ")), "")
        check("a sample is read from its own report, not from one whose name starts the same",
              "238 /  238" in line and "100.0%   0.0%" in line, line)

        # maxEE_R: R2 is judged by its own limit
        (res / "run_params.json").write_text(json.dumps({"truncLen_F": 231, "truncLen_R": 226,
                                                          "maxEE_F": 2, "maxEE_R": 6}))
        r2 = [(s, "1" * 238) for s, _q in good]         # Q16: ~5.6 expected errors over 226 bp — fails 2, passes 6
        for side, rs in (("F", good), ("R", r2)):
            with gzip.open(cut / f"EER_{side}_cut.fastq.gz", "wt") as f:
                for i, (s, qq) in enumerate(rs):
                    f.write(f"@r{i}\n{s}\n+\n{qq}\n")
        json.dump({"read_counts": {"input": 200, "output": 200, "read1_with_adapter": 200,
                                   "read2_with_adapter": 200},
                   "basepair_counts": {"input_read1": 256 * 200, "output_read1": 238 * 200,
                                       "output_read2": 238 * 200}}, open(cut / "EER.cutadapt.json", "w"))
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            D.main([str(res), "EER"])
        o2 = buf.getvalue()
        check("the reverse read is judged by maxEE_R, not maxEE_F",
              "maxEE 2/6" in o2 and "fail maxEE" not in o2, o2[-300:])

        # NA in the tracking table, and samples that kept nothing and are not in it at all
        with open(res / "read_tracking.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["", "input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim", "after_qc"])
            w.writerow(["GOOD.raw", 1000, 900, 800, 800, 700, 650, 650])
            w.writerow(["CTRL.raw", 1000, 900, 800, 800, 700, 650, "NA"])
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                rc2 = D.main([str(res)])
            o3 = buf.getvalue()
        except Exception as e:
            rc2, o3 = -1, f"{type(e).__name__}: {e}"
        check("an NA in read_tracking.csv does not stop the tool", rc2 == 0, o3[-300:])
        check("samples that kept no reads at all (absent from read_tracking.csv) are found and listed",
              "kept no reads at all" in o3 and any(ln.startswith("DIMER.raw ") for ln in o3.splitlines()),
              o3[:400])
    print(f"\n{'All filter-loss checks passed' if not FAILS else str(len(FAILS)) + ' FAILED'}")


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
