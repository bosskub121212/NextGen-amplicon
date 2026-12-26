#!/usr/bin/env python3
"""The sample names a job's NEXT run will use, and changing them (v2.85.5).

Rename samples (sample_rename.py) changes the names inside results already made. The next Run again
takes its names from the job's recorded settings, and those still held the names the files were
uploaded under — so a renamed run came back with the old names the first time it was analysed again.
Here the settings themselves are read and rewritten, per pipeline:

  DADA2, ITS, COX1, PacBio, Emu, VSEARCH, shotgun   sampleFileMap (written as sample_manifest.json)
  Sanger                                            sanger_samples (the sample x locus table)
  Long-PCR, PopGen                                  sampleRenames {name from the files: name to use}
  ONT-WGS                                           its own path (POST /wgs/{id}/rename): the work
                                                    folders of the assemblies have to follow

Everything else in the settings that names a sample (metadata rows, blanks, mocks, the Long-PCR guide /
region / reference / control) follows. Nothing here writes to disk: the caller gets new settings back.
"""
from __future__ import annotations

import copy
import json
import re
from pathlib import Path

from sample_rename import NAME_OK, RESERVED, history, samples_of

SPEC_KEYS = ("lpcr_guide", "lpcr_region", "lpcr_references")      # 'S1=…; S2=…'
LIST_KEYS = ("controlSamples", "mockSamples")


def family(params: dict) -> str:
    m = str(params.get("marker") or "").upper()
    return {"ONT-WGS": "wgs", "SANGER": "sanger", "ONT-LPCR": "longpcr", "POPGEN": "popgen"}.get(m, "manifest")


def safe(s) -> str:
    """The name as the pipelines write it: they turn path separators into '_'."""
    return re.sub(r"[\\/]+", "_", str(s or "")).strip()


# ── reading ──────────────────────────────────────────────────────────────────
def _rows(v) -> list:
    return [r for r in v if isinstance(r, dict) and str(r.get("sample") or "").strip() and r.get("file1")] \
        if isinstance(v, list) else []


def _manifest_rows(params: dict, inp: Path) -> list:
    """The sample-file rows of the next run: the job's own table, else the manifest already beside the
    reads, else the file names (a job started without a table)."""
    rows = _rows(params.get("sampleFileMap"))
    if rows:
        return copy.deepcopy(rows)
    try:
        rows = _rows(json.loads((inp / "sample_manifest.json").read_text(encoding="utf-8")))
    except (OSError, ValueError):
        rows = []
    if rows:
        return rows
    import read_qc
    m = str(params.get("marker") or "").upper()
    single = m.startswith("ONT") or m == "PACBIO" or str(params.get("sequencerType") or "") == "ont"
    found = read_qc.find_samples(inp, single) if inp.is_dir() else {}
    if len({len(fs) for fs in found.values()}) > 1:
        return []                       # some files paired, some not: guessing would drop reads
    out = []
    for s, fs in found.items():
        f1 = Path(fs[0]).name
        if len(fs) > 1 and m != "SHOTGUN" and str(params.get("sequencerType") or "") != "qiime2_vsearch":
            # the R pipelines cut only the read token (x_S12_R1.fastq.gz -> x_S12); find_samples cuts _S12 too
            s = re.sub(r"[_.](?:R)?1(?:_\d{3})?\.f(?:ast)?q(?:\.gz)?$", "", f1, flags=re.I) or s
        out.append({"sample": s, "file1": f1, "file2": Path(fs[1]).name if len(fs) > 1 else ""})
    return out if len({r["sample"] for r in out}) == len(out) else []


def _sanger_rows(params: dict, inp: Path) -> list:
    rows = [r for r in (params.get("sanger_samples") or []) if isinstance(r, dict) and r.get("sample")]
    if rows:
        return copy.deepcopy(rows)
    import sanger_pipeline as sp
    ab1 = sorted(f.name for f in inp.iterdir() if f.name.lower().endswith((".ab1", ".abi"))) if inp.is_dir() else []
    xl = sorted(f for f in inp.iterdir() if f.name.lower().endswith(".xlsx")
                and not f.name.startswith("~$")) if ab1 else []
    form = sp.read_request_form(xl[0]) if xl else {}
    return sp.group_reads(ab1, form)


def _detected(params: dict, inp: Path) -> list:
    """[(name from the files, [files])] for the pipelines that take no table."""
    if family(params) == "longpcr":
        import longpcr_pipeline as LP
        out: dict = {}
        for st in LP.discover(inp, params.get("job_name") or "run"):
            for sm in st["samples"]:
                out.setdefault(sm["name"], []).extend(f.name for f in sm["files"])
        return list(out.items())
    import popgen_pipeline as PG
    files = [f.name for f in sorted(inp.rglob("*")) if re.search(r"\.(fastq|fq)(\.gz)?$", f.name)
             and "_popgen_work" not in f.parts and not f.name.startswith("._")]
    return sorted(PG.pair_reads(files)["pairs"].items())


def current(params: dict, inp: Path) -> list:
    """[{"name", "files"}] — what the next run would call its samples, in the run's own order."""
    inp, fam = Path(inp), family(params)
    out: dict = {}
    if fam == "wgs":
        return []
    if fam == "manifest":
        for r in _manifest_rows(params, inp):
            out.setdefault(str(r["sample"]).strip(), []).extend(x for x in (r.get("file1"), r.get("file2")) if x)
    elif fam == "sanger":
        for r in _sanger_rows(params, inp):
            out.setdefault(str(r["sample"]).strip(), []).extend(x for x in (r.get("F"), r.get("R")) if x)
    else:
        ren = params.get("sampleRenames") or {}
        for n, files in _detected(params, inp):
            out.setdefault(str(ren.get(n) or n), []).extend(files)
    return [{"name": k, "files": v} for k, v in out.items()]


# ── names a Rename samples gave the results, not yet in the settings ─────────
_BY_FILE = {"ITS", "ITS1", "ITS2", "COX1", "PACBIO"}


def _file_name(files: list) -> str:
    """What ITS / COX1 / PacBio called a sample before they read the sample table (v2.85.5)."""
    return re.sub(r"(_R1([_.].*)?|_1\.f(ast)?q(\.gz)?|\.f(ast)?q(\.gz)?)$", "", files[0]) if files else ""


def shown_names(params: dict, inp: Path, out: Path, followed: bool = False) -> dict:
    """{name the next run would use: name the results show now}, for the samples the results hold.
    followed: the settings already carry every rename, so the two are one."""
    shown = set(samples_of(Path(out))[0])
    back = {} if followed else {safe(was): now for now, was in history(Path(out)).items() if now in shown}
    by_file = not followed and str(params.get("marker") or "").upper() in _BY_FILE
    res = {}
    for c in current(params, inp):
        n = safe(c["name"])
        alias = _file_name(c["files"]) if by_file else ""
        now = back.get(n) or back.get(alias) or (n if n in shown else alias if alias in shown else "")
        if now:
            res[c["name"]] = now
    # one shown name cannot stand for two samples
    return {k: v for k, v in res.items() if list(res.values()).count(v) == 1} if len(set(res.values())) < len(res) else res


def carried(params: dict, inp: Path, out: Path) -> dict:
    """{name the next run would use: name the results were given} for a run renamed in place before the
    settings followed a rename. Only for settings that have NOT followed (the caller knows)."""
    given = set(history(Path(out)))
    return {k: v for k, v in shown_names(params, inp, out).items() if v in given and v != k} if given else {}


def follow(params: dict, inp: Path, out: Path, pairs: dict, followed: bool) -> tuple[dict, str]:
    """(the settings after the in-place rename `pairs` {name shown now: new name}, "") or ({}, why not).
    Worked out before the rename starts: a name the next run could not use is refused with it."""
    now = shown_names(params, inp, out, followed)
    if not any(v in pairs for v in now.values()):
        return {}, ""                            # the settings do not know these samples: nothing to follow
    want = {} if followed else carried(params, inp, out)
    want.update({k: pairs[v] for k, v in now.items() if v in pairs})
    return apply(params, inp, want)


# ── writing ──────────────────────────────────────────────────────────────────
def check(have: list, names: dict) -> tuple[dict, str]:
    """({old: new}, error). Nothing is replaced inside files here, so — unlike an in-place rename — a
    short name or a number can be changed."""
    want = {}
    for old, new in (names or {}).items():
        old, new = str(old), str(new or "").strip()
        if not new or new == old:
            continue
        if old not in have:
            return {}, f"'{old}' is not a sample of this job"
        if not NAME_OK.match(new):
            return {}, (f"'{new}': use letters, digits, '.', '_' or '-' only, starting with a letter or a digit "
                        "(no spaces, commas or brackets — they would break the tables and trees)")
        if new.lower() in RESERVED:
            return {}, f"'{new}' is a column name of the result tables — pick another name"
        want[old] = new
    if not want:
        return {}, "no name was changed"
    seen: dict = {}
    for h in have:
        n = want.get(h, h)
        o = seen.get(safe(n).lower())
        if o is not None and (h in want or o in want):       # case too: A2 / a2 are one file on Windows
            return {}, f"two samples would be called {n} — pick another name"
        seen[safe(n).lower()] = h
    return want, ""


def _spec(text: str, want: dict) -> str:
    """'S1=…; S2=…' with the names in front of '=' changed (any case, as the pipeline reads them)."""
    low = {k.lower(): v for k, v in want.items()}

    def one(m):
        n = m.group(2)
        return m.group(1) + (want.get(n) or low.get(n.lower()) or n) + m.group(3)
    return re.sub(r"((?:^|[;,\n])\s*)([^=;,\n]+?)(\s*=)", one, text or "")


def _names_text(text: str, want: dict) -> str:
    low = {k.lower(): v for k, v in want.items()}
    return "".join(t if i % 2 else re.sub(r"\S(?:.*\S)?", lambda m: want.get(m.group(0))
                                          or low.get(m.group(0).lower()) or m.group(0), t, flags=re.S)
                   for i, t in enumerate(re.split(r"([;,\n]+)", text or "")))


def apply(params: dict, inp: Path, names: dict) -> tuple[dict, str]:
    """(the settings with the samples under their new names, "") or ({}, why not)."""
    inp, fam = Path(inp), family(params)
    if fam == "wgs":
        return {}, "a WGS job is renamed with Rename samples → Rename and re-analyse"
    have = [c["name"] for c in current(params, inp)]
    if not have:
        return {}, "the samples of this job could not be read from its files"
    want, err = check(have, names)
    if err:
        return {}, err
    p = copy.deepcopy(params)

    def new(n):
        n = str(n or "").strip()
        return want.get(n, n)

    if fam == "manifest":
        rows = _manifest_rows(params, inp)
        for r in rows:
            r["sample"] = new(r["sample"])
        p["sampleFileMap"] = rows
    elif fam == "sanger":
        rows = _sanger_rows(params, inp)
        for r in rows:
            r["sample"] = new(r["sample"])
        p["sanger_samples"] = rows
    else:
        ren = params.get("sampleRenames") or {}
        now = {n: str(ren.get(n) or n) for n, _ in _detected(params, inp)}
        p["sampleRenames"] = {n: new(x) for n, x in now.items() if new(x) != n}
    for r in p.get("metadata") or []:
        if isinstance(r, dict) and "sampleId" in r:
            r["sampleId"] = new(r["sampleId"])
    for k in LIST_KEYS:
        if isinstance(p.get(k), list):
            p[k] = [new(x) for x in p[k]]
    for k in SPEC_KEYS:
        if p.get(k):
            p[k] = _spec(p[k], want)
    if p.get("lpcr_control"):
        p["lpcr_control"] = _names_text(p["lpcr_control"], want)
    elif fam == "longpcr":
        # no control was named, so the run finds it by its name (WT, control …): keep it when that name goes
        import longpcr_crispr as LC
        auto = [n for n in have if LC.is_control(n)]
        if any(not LC.is_control(new(n)) for n in auto):
            p["lpcr_control"] = ", ".join(new(n) for n in auto)
    return p, ""
