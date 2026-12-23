#!/usr/bin/env python3
"""Rename the samples of a finished ONT-WGS run in place (v2.71.1) — nothing is computed again.

Every text result (tables, JSON, FASTA / GFF / GenBank, trees, SVG / XML, HTML) has the old sample name
replaced by the new one where it stands as a name: not inside a longer word (DM273-01 is not touched in
DM273-010) and never inside the upload's own file names. File and folder names follow. The CGView maps
are drawn again from their relabelled XML (the PNG has the name in its title), the run tables and the
report are rebuilt, old download builds are removed, and the work folders (reads, assemblies) take the new
names so a later Re-analyse keeps using them.

  python wgs_rename.py --results R --work_dir W --upload_dir U --names '{"old": "new"}'
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
import time
from pathlib import Path

# The core is shared with every other pipeline (v2.78.0): the checks, the whole-name substitution,
# the text rewrite, the path rename and the work-folder move live in sample_rename.py. Only the genome
# maps and this entry point (which the WGS Re-analyse also uses) stay here.
from sample_rename import (NAME_OK, TEXT_EXT, SKIP_DIRS, MAX_TEXT, check, make_sub,  # noqa: F401
                           protected_names, rewrite_files, rename_paths, move_work)


def redraw_cgview(root: Path, OW) -> int:
    cg = OW.find_tool("cgview")
    if not cg:
        return 0
    n = 0
    for xf in root.glob("samples/*/cgview/*_cgview*.xml"):
        for fmt_ in ("png", "svg"):
            f = xf.with_suffix("." + fmt_)
            tmp = xf.with_name(xf.stem + ".__new__." + fmt_)
            if OW.run(cg, ["-i", xf, "-o", tmp, "-f", fmt_], xf.parent / "cgview_rename.log",
                      timeout=1800, quiet_ok=True) == 0 and tmp.exists() and tmp.stat().st_size > 1000:
                tmp.replace(f)
                n += fmt_ == "png"
            else:
                tmp.unlink(missing_ok=True)
        png = xf.with_suffix(".png")
        if png.exists():
            try:
                from PIL import Image
                im = Image.open(png)
                im.thumbnail((1400, 1400))
                im.save(xf.with_name(xf.stem + "_small.png"), optimize=True)
            except Exception:
                pass
    return n


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Rename the samples of a finished ONT-WGS run in place")
    ap.add_argument("--results", required=True)
    ap.add_argument("--work_dir", default="")
    ap.add_argument("--upload_dir", default="")
    ap.add_argument("--names", required=True, help='JSON {"old name": "new name"}')
    a = ap.parse_args(argv)
    import ont_wgs_pipeline as OW
    out = Path(a.results)
    rj = out / "wgs_results.json"
    if not rj.exists():
        OW.log("ERROR: not a finished ONT-WGS result folder (wgs_results.json missing)")
        return 2
    results = json.loads(rj.read_text())
    samples = [r.get("sample") for r in results if r.get("sample")]
    pairs, err = check(samples, json.loads(a.names))
    if err:
        OW.log(f"ERROR: {err}")
        return 2
    OW.progress(5, "Renaming inside the result files")
    sub = make_sub(pairs, samples, protected_names(out, Path(a.upload_dir) if a.upload_dir else None, results))
    nf = rewrite_files(out, sub, OW.log)
    OW.progress(55, "Renaming files and folders")
    npth = rename_paths(out, sub)
    OW.log(f"  {nf} file(s) edited, {npth} file / folder name(s) changed: "
           + ", ".join(f"{o} → {n}" for o, n in pairs))
    shutil.rmtree(out / "packages", ignore_errors=True)       # downloads built with the old names
    OW.progress(70, "Moving the work folders")
    move_work(Path(a.work_dir) if a.work_dir else None, pairs)
    OW.progress(78, "Drawing the genome maps again")
    try:
        nm = redraw_cgview(out, OW)
        if nm:
            OW.log(f"  {nm} CGView map(s) drawn again")
    except Exception as e:
        OW.warn(f"genome maps not drawn again: {e}")
    OW.progress(90, "Rebuilding tables and report")
    results = json.loads(rj.read_text())
    try:
        import wgs_extras as WX
        OW.write_tables(results, out)
        WX.write_extra_tables(results, out, OW.write_csv)
    except Exception as e:
        OW.warn(f"tables not rewritten: {e}")
    try:
        import wgs_report
        (out / "wgs_report.html").write_text(wgs_report.build_html(out), encoding="utf-8")
    except Exception as e:
        OW.warn(f"report not rebuilt: {e}")
    OW.progress(100, "Complete")
    return 0


if __name__ == "__main__":
    from sample_rename import _cli                 # the same net: the reason lands in rename.log
    sys.exit(_cli(main))
