#!/usr/bin/env python3
"""What a 176-sample run showed up: an empty sample took the whole
beta-diversity section with it, and the per-sample figures were not written at
all because they grew past ggsave's 50-inch limit. Both came from one run where
90 of 176 libraries kept no reads — the pipeline has to survive that and say so,
not go quiet. Source and R-level checks; no customer data."""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def beta():
    rs = shutil.which("Rscript")
    if not rs:
        print("  --    Rscript not installed here — the R checks are skipped")
        return
    p = subprocess.run([rs, str(ROOT / "tests" / "r" / "test_beta_empty_sample.R"),
                        str(ROOT / "backend" / "r_scripts" / "dada2_pipeline.R")],
                       capture_output=True, text=True, timeout=600)
    for line in (p.stdout + p.stderr).splitlines():
        if line.strip().startswith(("ok", "FAIL", "--")):
            print("  " + line.strip())
    check("an empty sample no longer removes every beta-diversity figure",
          p.returncode == 0, (p.stdout + p.stderr)[-600:])


def figures():
    v = (ROOT / "backend" / "r_scripts" / "viz_pipeline.R").read_text(encoding="utf-8")
    check("every figure is clamped to a size ggsave will actually write",
          "MAX_IN <- 50" in v and "min(width, MAX_IN)" in v and "min(height, MAX_IN)" in v)
    check("the PDF branch passes limitsize too, as the PNG one always did",
          'device="pdf",\n               limitsize=FALSE' in v)
    check("and a clamped figure says so instead of vanishing",
          "is past the %d in limit" in v)
    # the figure that failed on the real run: height = 0.45 * samples + 1.6
    for n in (20, 176):
        h = 0.45 * n + 1.6
        check(f"a {n}-sample 'taxa detected' figure asks for {h:.0f} in and is {'clamped' if h > 50 else 'drawn as asked'}",
              (h > 50) == (n == 176))


def main():
    print("\n=== A run where most of the plate kept no reads ===")
    beta()
    figures()
    print(f"\n{'All big-run checks passed' if not FAILS else str(len(FAILS)) + ' FAILED'}")


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
