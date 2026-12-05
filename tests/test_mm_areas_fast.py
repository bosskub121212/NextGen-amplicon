#!/usr/bin/env python3
"""Multi-marker report, section 'dominant taxa and differences between areas': the areas (metadata column
or the first part of the site names), PERMANOVA, Bray-Curtis."""
import sys, traceback
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:300]}"))
    if not cond:
        FAILS.append(name)


def main():
    print("Multi-marker report: areas (islands / regions)")
    try:
        import multimarker_report as mm
        import report_builder as rb
        sites = OrderedDict((s, {"reps": [f"{s}-{i}" for i in (1, 2, 3)], "ct": [f"{s}-CT"]})
                            for s in ("KK-NE", "KK-S", "KY-E", "KY-W"))
        lab, g = mm.areas_of(sites, {})
        check("areas from the site names when there is no metadata (KK-NE, KK-S -> KK)",
              dict(g) == {"KK": ["KK-NE", "KK-S"], "KY": ["KY-E", "KY-W"]}, (lab, g))
        meta = {rb._skey(f"{s}-{i}"): {"island": "Ko Khai" if s.startswith("KK") else "Ko Ya", "province": "x"}
                for s in sites for i in (1, 2, 3)}
        lab, g = mm.areas_of(sites, meta)
        check("areas from the metadata column 'island' (a column with one value per site wins)",
              lab == "island" and list(g) == ["Ko Khai", "Ko Ya"], (lab, g))
        one = OrderedDict((s, sites[s]) for s in ("KK-NE", "KY-E"))
        check("two sites: no area comparison", mm.areas_of(one, {}) == ("", {}))
        flat = OrderedDict((s, {"reps": [s + "-1"], "ct": []}) for s in ("A", "B", "C"))
        check("site names with nothing in common: no areas", mm.areas_of(flat, {}) == ("", {}))
        a, b = {"x": 50.0, "y": 50.0}, {"x": 50.0, "z": 50.0}
        check("Bray-Curtis: half shared -> 0.5, same -> 0", abs(mm._bc(a, b, ["x", "y", "z"]) - 0.5) < 1e-9
              and mm._bc(a, a, ["x", "y"]) == 0)
        # two tight, well separated groups: R2 high, p small; a random grouping is not significant
        n = 8
        lab2 = ["A"] * 4 + ["B"] * 4
        dist = [[0 if i == j else (0.1 if lab2[i] == lab2[j] else 0.9) for j in range(n)] for i in range(n)]
        f, r2, p = mm.permanova(dist, lab2)
        check("PERMANOVA: separated groups -> R2 > 0.8, p <= 0.05", r2 > 0.8 and p <= 0.05, (f, r2, p))
        f2, r22, p2 = mm.permanova(dist, ["A", "B"] * 4)
        check("PERMANOVA: grouping that cuts across the real groups -> not significant", p2 > 0.2, (f2, r22, p2))
        check("PERMANOVA: one group or too few samples -> None",
              mm.permanova(dist, ["A"] * n) is None and mm.permanova([[0]], ["A"]) is None)
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
