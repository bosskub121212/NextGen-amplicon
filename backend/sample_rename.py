#!/usr/bin/env python3
"""Rename the samples of a finished run in place, for every pipeline (v2.78.0) — nothing is analysed again.

Every text result (tables, JSON, FASTA / GFF / GenBank, trees, SVG / XML, HTML) has the old sample name
replaced by the new one where it stands as a name: not inside a longer word (S1 is not touched in S10)
and never inside the upload's own file names. File and folder names follow, the figures that can be
drawn from the tables are drawn again, the cached downloads go, and the work folders take the new names.

  python sample_rename.py --results R --names '{"old": "new"}' [--work_dir W] [--upload_dir U]
                          [--marker 16S] [--threads 8] [--metadata meta.csv]

The WGS pipeline keeps its own entry point (wgs_rename.py) for the genome maps and its Re-analyse;
it imports the core below.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import csv
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent

NAME_OK = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,119}$")
TEXT_EXT = {".json", ".csv", ".tsv", ".txt", ".tab", ".fasta", ".fa", ".fna", ".faa", ".ffn", ".fas",
            ".gff", ".gff3", ".gbk", ".gbff", ".gb", ".embl", ".nwk", ".newick", ".tre", ".tree",
            ".treefile", ".contree", ".svg", ".xml", ".html", ".htm", ".paf", ".tbl", ".md", ".gfa",
            ".phy", ".aln", ".nex", ".vcf", ".bed", ".sam", ".log_summary", ".info"}
# Gzipped text counts as text. PICRUSt2 writes every one of its tables as
# <name>.tsv.gz, so matching on the last suffix alone ("​.gz") skipped all of
# them: a renamed 16S run kept the OLD sample names in its functional-prediction
# tables, and because the pathway heatmap is drawn FROM those tables, redrawing
# the figures reproduced the old names — the rename looked as if it had worked
# everywhere except there.
TEXT_GZ_EXT = {e + ".gz" for e in TEXT_EXT}
SKIP_DIRS = {"packages"}
# The rename's own bookkeeping: it holds the names the samples HAD, and a later rename rewriting
# those would lose the trail back to the upload's file names.
SKIP_FILES = {"rename_history.json", "rename_notes.json"}
MAX_TEXT = 3_000_000_000


RESERVED = {"sequence", "taxonomy", "asv", "otu", "sample", "id"}


def check(samples: list[str], names: dict) -> tuple[list, str]:
    """([(old, new)], error)."""
    pairs = []
    for old, new in (names or {}).items():
        old, new = str(old), str(new or "").strip()
        if not new or new == old:
            continue
        if old not in samples or old.lower() in RESERVED:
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


def _is_text(p: Path) -> bool:
    """A file whose sample names are ours to rewrite — plain, or gzipped text."""
    low = p.name.lower()
    if p.suffix.lower() in TEXT_EXT:
        return True
    return any(low.endswith(e) for e in TEXT_GZ_EXT)


def rewrite_files(root: Path, sub, log=print) -> int:
    n = 0
    for dp, dns, fns in os.walk(root):
        dns[:] = [d for d in dns if not (Path(dp) == root and d in SKIP_DIRS)]
        for fn in fns:
            p = Path(dp) / fn
            if (not _is_text(p) or p.is_symlink() or fn.endswith(".__rn__")
                    or (fn in SKIP_FILES and Path(dp) == root)):
                continue
            try:
                if p.stat().st_size > MAX_TEXT:
                    continue
                gz = p.name.lower().endswith(".gz")
                opener = (lambda f, m: gzip.open(f, m)) if gz else (lambda f, m: open(f, m))
                tmp = p.with_name(p.name + ".__rn__")
                changed = False
                with opener(p, "rb") as fi, opener(tmp, "wb") as fo:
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
            except Exception as e:          # one unreadable file must not end the whole rename
                p.with_name(p.name + ".__rn__").unlink(missing_ok=True)
                log(f"  [WARN] {p}: {type(e).__name__}: {e}")
    return n


def sweep_leftovers(root: Path, log=print) -> int:
    """Put back what a killed rename left half-renamed: .__rnN__NAME entries (hidden from the
    downloads) and .__rn__ copies of text files."""
    n = 0
    for dp, _dns, fns in os.walk(root, topdown=False):
        for nm in list(fns) + [d.name for d in Path(dp).iterdir() if d.is_dir()]:
            src = Path(dp) / nm
            if nm.endswith(".__rn__"):
                src.unlink(missing_ok=True)
                n += 1
            elif nm.startswith(".__rn"):
                final = Path(dp) / re.sub(r"^\.__rn\d+__", "", nm)
                if not final.exists():
                    src.rename(final)
                    n += 1
    if n:
        log(f"  {n} leftover(s) of an interrupted rename put back")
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
        try:
            for i, (nm, new) in enumerate(todo):
                t = Path(dp) / f".__rn{i}__{new}"
                (Path(dp) / nm).rename(t)
                tmps.append((t, Path(dp) / new, Path(dp) / nm))
            for t, final, _orig in tmps:
                if final.exists():
                    final.rename(final.with_name(final.name + f".old_{int(time.time())}"))
                t.rename(final)
                n += 1
                tmps = tmps[1:]
        except BaseException:                      # killed or out of space: nothing stays hidden
            for t, _final, orig in tmps:
                if t.exists() and not orig.exists():
                    t.rename(orig)
            raise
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


# ── what a finished run's samples are, and which family it belongs to ────────
def samples_of(out: Path) -> tuple[list[str], str]:
    """(sample names, family) of a finished run; ([], "") when the folder is not one.
    family: wgs | amplicon | emu | longpcr | sanger | popgen."""
    out = Path(out)

    def _json(name):
        try:
            return json.loads((out / name).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return None
    d = _json("wgs_results.json")
    if isinstance(d, list):
        return _uniq(r.get("sample") for r in d if isinstance(r, dict)), "wgs"
    asv = out / "asv_table.csv"
    if asv.is_file():
        try:
            with open(asv, newline="", encoding="utf-8-sig") as fh:
                head = next(csv.reader(fh))
        except (OSError, StopIteration):
            head = []
        if len(head) > 1:
            # DADA2 / ITS / COX1 / PacBio keep the ASV's sequence in a column of its own ("sequence",
            # first in ITS, last in the others); Emu and VSEARCH write an empty / "ASV" id column first.
            si = head.index("sequence") if "sequence" in head else 0
            names = [h for i, h in enumerate(head) if i != si and h and h != "sequence"]
            if names:
                return _uniq(names), ("emu" if (out / "taxonomy.csv").is_file() else "amplicon")
    d = _json("longpcr_results.json")
    if isinstance(d, dict):
        names = [s for st in (d.get("sets") or []) for s in (st.get("samples") or [])]
        if names:
            return _uniq(names), "longpcr"
    d = _json("sanger_results.json")                      # {"summary":…, "samples":[{"sample":…}], "trees":…}
    if isinstance(d, dict):
        names = _names_in(d.get("samples"))
        if names:
            return _uniq(names), "sanger"
    d = _json("summary.json")                             # PopGen writes its sample list here ("pops" beside it)
    if isinstance(d, dict) and ("pops" in d or "fst" in d or "snps_filtered" in d):
        names = _names_in(d.get("samples"))
        if names:
            return _uniq(names), "popgen"
    return [], ""


def _uniq(names) -> list:
    """Order kept, duplicates dropped (a Long-PCR sample may be in two sets)."""
    return list(dict.fromkeys(str(n) for n in names if n))


def _names_in(v) -> list:
    if not isinstance(v, list):
        return []
    return [x if isinstance(x, str) else (x or {}).get("sample") for x in v
            if isinstance(x, str) or (isinstance(x, dict) and x.get("sample"))]


# ── what the samples were called when the reads were uploaded ────────────────
HISTORY = 2      # rename_notes.json "history": rename_history.json was written by follow_history()


def follow_history(hist: dict, pairs: list) -> dict:
    """{name now: name at the upload} after one more rename. The pairs of a batch happen together: until
    v2.85.5 they were followed one by one, so in a swap (A2 -> A3, A3 -> A2) or a shifted column the first
    pair's result was taken for the second pair's source and the names ended on other samples' reads."""
    was = {o: hist.get(o, o) for o, _ in pairs}
    out = {k: v for k, v in hist.items() if k not in was}
    out.update({n: was[o] for o, n in pairs if was[o] != n})
    return out


def _read_json(f: Path):
    try:
        return json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _logged_batches(out: Path) -> list:
    """Every rename that finished, from rename.log: [[(old, new)], …]."""
    try:
        txt = (out / "rename.log").read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []
    done = []
    for block in re.split(r"(?m)^### ", txt)[1:]:
        i = block.find("--names {")
        if i < 0 or "PROGRESS:100|" not in block:
            continue
        try:
            d, _ = json.JSONDecoder().raw_decode(block[i + 8:])
            done.append([(str(o), str(n)) for o, n in d.items() if n and str(n) != str(o)])
        except (ValueError, AttributeError):
            return []
    return done


def history(out: Path) -> dict:
    """{name now: name at the upload} of a run renamed in place, {} when it was not (or when what is on
    disk cannot be trusted: better the names of the files than a name on another sample's reads)."""
    out = Path(out)
    notes, hist = _read_json(out / "rename_notes.json"), _read_json(out / "rename_history.json")
    notes = notes if isinstance(notes, dict) else {}
    hist = {str(k): str(v) for k, v in hist.items()} if isinstance(hist, dict) else None
    if hist is not None and notes.get("history") == HISTORY:
        return hist
    try:
        last = [(str(r["from"]), str(r["to"])) for r in notes.get("renamed") or []]
    except (KeyError, TypeError):
        last = []
    log = _logged_batches(out)
    if log and (not last or dict(log[-1]) == dict(last)):
        h: dict = {}
        for b in log:
            h = follow_history(h, b)
        return h
    if {o for o, _ in last} & {n for _, n in last} and hist is not None:
        return {}
    return hist if hist is not None else follow_history({}, last)


def history_settled(out: Path) -> None:
    """The reads are now filed under the names the results use (a run carried on and wrote its sample
    table again): there is no older name to look for."""
    out = Path(out)
    if not (out / "rename_history.json").exists() and not (out / "rename_notes.json").exists():
        return
    notes = _read_json(out / "rename_notes.json")
    notes = notes if isinstance(notes, dict) else {}
    notes["history"] = HISTORY
    (out / "rename_history.json").write_text("{}", encoding="utf-8")
    (out / "rename_notes.json").write_text(json.dumps(notes, indent=1), encoding="utf-8")


# ── drawing again what can be drawn from the tables ──────────────────────────
def _rscript() -> str:
    return shutil.which("Rscript") or ""


def _run_r(script: Path, args: list, out: Path, log) -> bool:
    rs = _rscript()
    if not rs or not script.is_file():
        log(f"  [WARN] {script.name} not run ({'Rscript not found' if not rs else 'script missing'})")
        return False
    cmd = [rs, str(script)] + [str(a) for a in args]
    log(f"  {' '.join(cmd)}")
    try:
        with open(out / "rename_redraw.log", "a") as lf:
            lf.write("\n### " + " ".join(cmd) + "\n")
            lf.flush()
            rc = subprocess.run(cmd, stdout=lf, stderr=lf, timeout=3 * 3600).returncode
    except (OSError, subprocess.SubprocessError) as e:
        log(f"  [WARN] {script.name} failed: {e}")
        return False
    if rc != 0:
        log(f"  [WARN] {script.name} exited {rc} — see rename_redraw.log")
    return rc == 0


def redraw(out: Path, family: str, marker: str = "", threads: int = 8, metadata: Path | None = None,
           log=print) -> list[str]:
    """Draw again what can be drawn from the tables alone. Returns what was drawn."""
    out = Path(out)
    done = []
    if family in ("amplicon", "emu"):
        args = ["--output_dir", out, "--marker", marker or "16S", "--threads", threads]
        if metadata and Path(metadata).is_file():
            args += ["--metadata", metadata]
        if _run_r(HERE / "r_scripts" / "viz_pipeline.R", args, out, log):
            done.append("charts and chart tables (viz_pipeline.R)")
        colors = out / "custom_colors.json"              # written by /replot/{job}; replot.R takes its own flags
        if (out / "asv_table.csv").is_file() and _run_r(
                HERE / "r_scripts" / "replot.R",
                ["--output", out] + (["--colorsFile", colors] if colors.is_file() else []), out, log):
            done.append("taxonomy plots" + (" in the saved colours" if colors.is_file() else "") + " (replot.R)")
    elif family == "wgs":
        try:
            import ont_wgs_pipeline as OW
            import wgs_rename as WRN
            n = WRN.redraw_cgview(out, OW)
            if n:
                done.append(f"{n} genome map(s)")
        except Exception as e:
            log(f"  [WARN] genome maps not drawn again: {e}")
    return done


def _progress(pct: float, label: str):
    print(f"PROGRESS:{pct:.0f}|{label}", flush=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Rename the samples of a finished run in place")
    ap.add_argument("--results", required=True)
    ap.add_argument("--names", required=True, help='JSON {"old name": "new name"}')
    ap.add_argument("--work_dir", default="")
    ap.add_argument("--upload_dir", default="")
    ap.add_argument("--marker", default="")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--metadata", default="")
    a = ap.parse_args(argv)
    t0 = time.time()
    out = Path(a.results)
    samples, family = samples_of(out)
    if not samples:
        print(f"ERROR: {out} is not a finished result folder (no sample list found)")
        return 2
    try:
        want = json.loads(a.names)
    except ValueError as e:
        print(f"ERROR: --names is not JSON ({e})")
        return 2
    pairs, err = check(samples, want)
    if err:
        print(f"ERROR: {err}")
        return 2
    sweep_leftovers(out, print)
    _progress(5, "Renaming inside the result files")
    results_list = []
    for nm in ("wgs_results.json", "sanger_results.json"):
        try:
            d = json.loads((out / nm).read_text(encoding="utf-8"))
            results_list = d if isinstance(d, list) else (d.get("samples") or [])
            break
        except (OSError, ValueError, AttributeError):
            pass
    protect = protected_names(out, Path(a.upload_dir) if a.upload_dir else None,
                              [r for r in results_list if isinstance(r, dict)])
    protect |= db_names(out, a.marker)
    sub = make_sub(pairs, samples, protect)
    nf = rewrite_files(out, sub, print)
    nz = rewrite_office(out, sub, print)
    if nz:
        print(f"  {nz} workbook / document(s) rewritten (.xlsx, .docx)")
    _progress(55, "Renaming files and folders")
    npth = rename_paths(out, sub)
    print(f"  {nf} file(s) edited, {npth} file / folder name(s) changed: "
          + ", ".join(f"{o} → {n}" for o, n in pairs))
    shutil.rmtree(out / "packages", ignore_errors=True)       # downloads built with the old names
    for cached in ("preview.json", "preview_cache.json"):
        (out / cached).unlink(missing_ok=True)
    _progress(70, "Moving the work folders")
    move_work(Path(a.work_dir) if a.work_dir else None, pairs)
    _progress(78, "Drawing the figures again")
    drawn = redraw(out, family, a.marker, a.threads, Path(a.metadata) if a.metadata else None, print)
    print("  drawn again: " + (", ".join(drawn) if drawn else "nothing (this run has no figure built from the tables)"))
    _progress(88, "The names inside the pictures")
    fixed, failed = [], []
    try:
        import figure_rename as FR
        fixed, failed = FR.rename_pictures(out, sub, pairs, t0, print)
        if fixed:
            print(f"  {len(fixed)} picture(s) now carry the new name: " + ", ".join(fixed[:6])
                  + (" …" if len(fixed) > 6 else ""))
    except Exception as e:
        print(f"  [WARN] the pictures were not rewritten: {e}")
    stale = [f"{f} ({why})" for f, why in failed]
    if stale:
        print(f"  {len(stale)} picture(s) still carry the old name inside the image: "
              + ", ".join(stale[:6]) + (" …" if len(stale) > 6 else "") + " — Run again rebuilds those.")
    # What each sample was called when the reads were uploaded. The upload's own file names are
    # never renamed (a Run again has to find them again), so after a rename the results say A2 and
    # the upload still says yee-2_S178: a download that rebuilds the raw-read QC, and the ONT
    # manifest, look the sample up by name and find nothing. This is that map, kept through a
    # second and third rename.
    hist_f = out / "rename_history.json"
    hist = follow_history(history(out), pairs)
    try:
        hist_f.write_text(json.dumps(hist, indent=1, ensure_ascii=False), encoding="utf-8")
    except OSError as e:
        print(f"  [WARN] rename_history.json not written: {e}")

    (out / "rename_notes.json").write_text(json.dumps(
        {"renamed": [{"from": o, "to": n} for o, n in pairs], "history": HISTORY, "drawn_again": drawn,
         "pictures_fixed": fixed, "not_redrawn": stale,
         "when": time.strftime("%Y-%m-%d %H:%M:%S")}, indent=1))
    _progress(100, "Complete")
    return 0




# ── workbooks and documents: a zip of XML, so the text parts are rewritten inside ────────────
OFFICE_EXT = {".xlsx", ".xlsm", ".docx", ".pptx"}


def rewrite_office(root: Path, sub, log=print) -> int:
    """Delivery workbooks (Long-PCR's tables, Sanger's QC merge, any .docx report) keep the sample
    names inside their XML parts, which the plain text rewrite cannot reach."""
    import zipfile
    n = 0
    for dp, dns, fns in os.walk(root):
        dns[:] = [d for d in dns if not (Path(dp) == root and d in SKIP_DIRS)]
        for fn in fns:
            p = Path(dp) / fn
            if p.suffix.lower() not in OFFICE_EXT or p.is_symlink():
                continue
            try:
                if p.stat().st_size > 400_000_000:
                    continue
                tmp = p.with_name(p.name + ".__rn__")
                changed = False
                with zipfile.ZipFile(p) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
                    for it in zin.infolist():
                        data = zin.read(it.filename)
                        if it.filename.endswith((".xml", ".rels")):
                            new = sub(data)
                            changed |= new != data
                            data = new
                        zout.writestr(it, data)
                if changed:
                    shutil.copymode(p, tmp)
                    tmp.replace(p)
                    n += 1
                else:
                    tmp.unlink(missing_ok=True)
            except Exception as e:          # a corrupt or locked workbook is skipped, not fatal
                p.with_name(p.name + ".__rn__").unlink(missing_ok=True)
                log(f"  [WARN] {p}: {type(e).__name__}: {e}")
    return n


def db_names(out: Path, marker: str = "") -> set:
    """Names that are not samples and must never be substituted inside a result: the run's marker and
    the databases it used (a sample called SILVA or 16S would otherwise rewrite them)."""
    keep = {marker, Path(marker or "").stem} if marker else set()
    for nm in ("run_params.json", "summary.json", "params.json"):
        try:
            d = json.loads((out / nm).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if not isinstance(d, dict):
            continue
        for k, v in d.items():
            if isinstance(v, str) and ("db" in k.lower() or "database" in k.lower() or "marker" in k.lower()
                                       or "reference" in k.lower()):
                keep |= {v, Path(v).name, Path(v).stem}
    return {x for x in keep if x and len(x) > 1}


def _cli(argv=None, fn=None) -> int:
    """main() with its own net: a rename that stops must leave the reason in rename.log, not only
    "the rename did not finish" on the job page. wgs_rename hands its own main() in as fn."""
    try:
        return (fn or main)() if (fn or argv is None) else main(argv)
    except KeyboardInterrupt:
        print("ERROR: the rename was stopped")
        return 130
    except SystemExit:
        raise
    except BaseException as e:
        import traceback
        print(f"ERROR: the rename stopped on {type(e).__name__}: {e}")
        traceback.print_exc()
        return 1


# The entry point is LAST on purpose. It used to sit above the office / database helpers, and a
# module runs top to bottom: as a script, main() was called before OFFICE_EXT, rewrite_office and
# db_names existed, so every rename that the app starts died with
#   NameError: name 'db_names' is not defined
# at 5 %. Imported (wgs_rename does that) the whole file had already run, which is why the WGS
# rename worked and nothing else did. Nothing may be defined below this block.
if __name__ == "__main__":
    sys.exit(_cli())
