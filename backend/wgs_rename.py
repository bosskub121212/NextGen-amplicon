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

NAME_OK = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,119}$")
TEXT_EXT = {".json", ".csv", ".tsv", ".txt", ".tab", ".fasta", ".fa", ".fna", ".faa", ".ffn", ".fas",
            ".gff", ".gff3", ".gbk", ".gbff", ".gb", ".embl", ".nwk", ".newick", ".tre", ".tree",
            ".treefile", ".contree", ".svg", ".xml", ".html", ".htm", ".paf", ".tbl", ".md", ".gfa",
            ".phy", ".aln", ".nex", ".vcf", ".bed", ".sam", ".log_summary", ".info"}
SKIP_DIRS = {"packages"}
MAX_TEXT = 3_000_000_000


def check(samples: list[str], names: dict) -> tuple[list, str]:
    """([(old, new)], error)."""
    pairs = []
    for old, new in (names or {}).items():
        old, new = str(old), str(new or "").strip()
        if not new or new == old:
            continue
        if old not in samples:
            return [], f"'{old}' is not a sample of this run"
        if not NAME_OK.match(new):
            return [], (f"'{new}': for a rename without re-analysis use letters, digits, '.', '_' or '-' only "
                        "(no spaces, commas or brackets — they would break the trees and tables)")
        if len(old) < 4 or old.isdigit():
            return [], (f"'{old}' is too short (or only digits) to be replaced safely inside the result files — "
                        "use Rename and re-analyse for it")
        pairs.append((old, new))
    if not pairs:
        return [], "no name was changed"
    final = [dict(pairs).get(s, s) for s in samples]
    dup = sorted({x for x in final if final.count(x) > 1})
    if dup:
        return [], f"two samples would be called {dup[0]} — pick another name"
    return pairs, ""


def make_sub(pairs: list, samples: list[str], protect: set[str]):
    """bytes → bytes replacing the renamed names as whole names. Longer strings that contain one of them
    (other sample names, upload file names) are in the same pattern mapped to themselves, so they win."""
    m = dict(pairs)
    keep = {s for s in list(samples) + list(protect) if s and s not in m and any(o in s for o in m)}
    alts = sorted(set(m) | keep, key=len, reverse=True)
    rx = re.compile(rb"(?<![A-Za-z0-9])(" + b"|".join(re.escape(a.encode()) for a in alts) + rb")(?![A-Za-z0-9])")
    mb = {k.encode(): v.encode() for k, v in m.items()}

    def sub(b: bytes) -> bytes:
        return rx.sub(lambda x: mb.get(x.group(1), x.group(1)), b)
    return sub


def protected_names(results_dir: Path, upload_dir: Path | None, results: list) -> set[str]:
    out = set()
    if upload_dir and upload_dir.is_dir():
        for p in upload_dir.iterdir():
            if not p.name.startswith(("_", ".")):
                out.add(p.name)
                if p.is_dir():
                    out.update(q.name for q in p.iterdir())
    for r in results:
        for k in ("input_file", "input_files"):
            v = r.get(k)
            for x in (v if isinstance(v, list) else [v]):
                if isinstance(x, str) and x:
                    out.update({x, Path(x).name})
    try:
        for g in json.loads((results_dir / "sample_groups.json").read_text()):
            for k in [g.get("key", "")] + list(g.get("keys") or []):
                out.add(k)
                out.update(x for x in str(k).split("|") if x)
    except (OSError, ValueError, TypeError, AttributeError):
        pass
    return {x for x in out if x}


def rewrite_files(root: Path, sub, log=print) -> int:
    n = 0
    for dp, dns, fns in os.walk(root):
        dns[:] = [d for d in dns if not (Path(dp) == root and d in SKIP_DIRS)]
        for fn in fns:
            p = Path(dp) / fn
            if p.suffix.lower() not in TEXT_EXT or p.is_symlink() or fn.endswith(".__rn__"):
                continue
            try:
                if p.stat().st_size > MAX_TEXT:
                    continue
                tmp = p.with_name(p.name + ".__rn__")
                changed = False
                with open(p, "rb") as fi, open(tmp, "wb") as fo:
                    for line in fi:
                        new = sub(line)
                        changed |= new != line
                        fo.write(new)
                if changed:
                    shutil.copymode(p, tmp)
                    tmp.replace(p)
                    n += 1
                else:
                    tmp.unlink()
            except OSError as e:
                log(f"  [WARN] {p}: {e}")
    return n


def rename_paths(root: Path, sub) -> int:
    """File and folder names, deepest first; two steps per folder so swapped names never collide."""
    n = 0
    for dp, dns, fns in os.walk(root, topdown=False):
        if Path(dp).relative_to(root).parts[:1] and Path(dp).relative_to(root).parts[0] in SKIP_DIRS:
            continue
        todo = []
        for nm in dns + fns:
            new = sub(nm.encode()).decode()
            if new != nm:
                todo.append((nm, new))
        tmps = []
        for i, (nm, new) in enumerate(todo):
            t = Path(dp) / f".__rn{i}__{new}"
            (Path(dp) / nm).rename(t)
            tmps.append((t, Path(dp) / new))
        for t, final in tmps:
            if final.exists():
                final.rename(final.with_name(final.name + f".old_{int(time.time())}"))
            t.rename(final)
            n += 1
    return n


def move_work(work: Path, pairs: list) -> None:
    if not work or not work.is_dir():
        return
    stamp = int(time.time())
    moved = []
    for i, (o, n) in enumerate(pairs):
        if (work / o).is_dir():
            t = work / f".rename_{stamp}_{i}"
            (work / o).rename(t)
            moved.append((t, n))
    for t, n in moved:
        if (work / n).exists():
            (work / n).rename(work / f".stale_{stamp}_{n}")
        t.rename(work / n)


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
    sys.exit(main())
