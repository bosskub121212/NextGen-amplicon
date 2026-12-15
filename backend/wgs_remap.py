#!/usr/bin/env python3
"""Reference genome of the WGS mapping step chosen by the user (v2.70).

  * parse_map_ref("GCF_000005845.2")                     every sample → that genome
    parse_map_ref("S1=GCF_000005845.2; S2=NC_000913.3")  per sample (others: auto)
    parse_map_ref("auto") / ""                           the closest type strain / GTDB genome
  * resolve_reference(spec, cache, fetch)  → {"accession", "organism", "strain", "path", ...}
    GCA_/GCF_ assemblies through NCBI Datasets (fetch = ont_wgs_pipeline.fetch_ncbi_genome),
    nucleotide accessions (NC_000913.3, CP009072.1) through E-utilities, or a FASTA file on the server.
  * main(): map finished samples again to another reference — reads when the run left them in its
    upload folder, else the assembly alone — then the report is rebuilt. Nothing is assembled again.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import shutil
import sys
import urllib.parse
import urllib.request
from pathlib import Path

AUTO = ("", "auto", "default", "closest")
ASM_RE = re.compile(r"^(?:RS_|GB_)?GC[AF]_\d{9}\.\d+$")
NUC_RE = re.compile(r"^(?:[A-Z]{2}_[A-Z]{0,6}\d{5,12}|[A-Z]{1,6}\d{5,12})(?:\.\d+)?$")
FASTA_EXT = (".fa", ".fasta", ".fna", ".fas", ".fa.gz", ".fasta.gz", ".fna.gz", ".fas.gz")
MAX_NUC_BYTES = 40_000_000


def parse_map_ref(spec: str | None) -> tuple[str, dict]:
    """(default for every sample, {sample: spec}).
    Typed text: entries separated by ; or new lines (or commas between accessions); 'S1=ACC' per sample
    (the last '=' separates, so a sample name may hold one). JSON {"*": default, "S1": ACC} (what the app
    sends) keeps any sample name or path as it is."""
    default, per = "", {}
    spec = (spec or "").strip()
    if spec.startswith("{"):
        try:
            d = json.loads(spec)
        except ValueError:
            d = None
        if isinstance(d, dict):
            for k, v in d.items():
                if not isinstance(v, str):
                    continue
                if k == "*":
                    default = v.strip()
                elif k:
                    per[str(k)] = v.strip()
            return ("" if default.lower() in AUTO else default), per
    toks = []
    for piece in re.split(r"[;\n]+", spec):
        # commas separate accessions, not a path (a folder may hold one)
        toks += [piece] if ("/" in piece or "\\" in piece) else piece.split(",")
    for tok in toks:
        tok = tok.strip()
        if not tok:
            continue
        if "=" in tok:
            k, v = tok.rsplit("=", 1)
            if k.strip():
                per[k.strip()] = v.strip()
        else:
            default = tok
    return ("" if default.lower() in AUTO else default), per


def spec_for(spec: str | None, sample: str) -> str:
    """This sample's reference spec ("" = auto)."""
    default, per = parse_map_ref(spec)
    v = per.get(sample, default)
    return "" if v.lower() in AUTO else v


def check_spec(v: str) -> str:
    """'' when the value can be tried, else why not (for the form / the API)."""
    v = (v or "").strip()
    if v.lower() in AUTO or ASM_RE.match(v) or NUC_RE.match(v):
        return ""
    if v.lower().endswith(FASTA_EXT):
        return "" if Path(v).is_file() else f"file not found on the server: {v}"
    return (f"'{v}' is not a genome accession (GCF_/GCA_…, e.g. GCF_000005845.2), a nucleotide "
            "accession (e.g. NC_000913.3, CP009072.1) or a FASTA file on the server")


def _header(path: Path) -> str:
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                return line[1:].strip()
    return ""


def organism_of(header: str) -> tuple[str, str]:
    """'NZ_CP009072.1 Escherichia coli ATCC 25922 chromosome, complete genome'
       → ('Escherichia coli', 'ATCC 25922')."""
    text = header.split(None, 1)[1] if len(header.split(None, 1)) > 1 else ""
    text = text.split(",")[0]
    text = re.sub(r"\b(chromosome|genome|complete|sequence|DNA|assembly|whole|shotgun|contig\S*|"
                  r"scaffold\S*|plasmid.*)\b", " ", text, flags=re.I)
    w = [x for x in text.split() if x not in ("UNVERIFIED:", "MAG:", "TPA:", "TPA_asm:")]
    return " ".join(w[:2]), " ".join(w[2:]).strip()


def fetch_nuccore(acc: str, cache: Path, timeout: int = 180) -> Path | None:
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / f"nuccore_{acc}.fna.gz"
    if out.exists() and out.stat().st_size > 100:
        return out
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
           + urllib.parse.urlencode({"db": "nuccore", "id": acc, "rettype": "fasta", "retmode": "text"}))
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "NextGen-Amplicon"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = r.read(MAX_NUC_BYTES + 1)
    except Exception:
        return None
    if not data.startswith(b">") or len(data) > MAX_NUC_BYTES:
        return None
    tmp = out.with_name(out.name + f".{os.getpid()}.tmp")
    with gzip.open(tmp, "wb") as fh:
        fh.write(data)
    tmp.replace(out)
    return out


def resolve_reference(spec: str, cache: Path, fetch=None) -> tuple[dict | None, str]:
    """(reference dict as reference_mapping takes it, error)."""
    v = (spec or "").strip()
    why = check_spec(v)
    if why:
        return None, why
    if ASM_RE.match(v):
        acc = re.sub(r"^(RS_|GB_)", "", v)
        p = fetch(acc, cache) if fetch else None
        if not p:
            return None, f"{acc}: genome download from NCBI Datasets failed (accession or network)"
    elif NUC_RE.match(v):
        acc = v
        p = fetch_nuccore(acc, cache)
        if not p:
            return None, f"{acc}: sequence download from NCBI nucleotide failed (accession or network)"
    else:
        p = Path(v)
        acc = re.sub(r"\.(fa|fasta|fna|fas)(\.gz)?$", "", p.name, flags=re.I)
    try:
        n, L = fasta_stats(Path(p))
        org, strain = organism_of(_header(Path(p)))
    except (OSError, EOFError, ValueError, gzip.BadGzipFile) as e:
        return None, f"{v}: not a readable FASTA ({type(e).__name__}: {e})"
    if not L:
        return None, f"{v}: the file holds no sequence"
    st = Path(p).stat()
    return {"accession": acc, "organism": org or acc, "strain": strain, "path": str(p),
            "type_strain": False, "chosen_by": "user", "length": L, "sequences": n,
            "fp": f"{st.st_size}:{int(st.st_mtime)}"}, ""


def fasta_stats(path: Path) -> tuple[int, int]:
    """(sequences, bases); raises on a truncated gzip. Any text encoding (headers are only names)."""
    op = gzip.open if str(path).endswith(".gz") else open
    n = L = 0
    with op(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
            else:
                L += len(line.strip())
    return n, L


# ══════════════════════════════════════════════════════════════════════════════
#  Map finished samples again (the genome report's "Mapping to a reference" panel)
# ══════════════════════════════════════════════════════════════════════════════
def reads_of(work: Path, S: str, res: dict) -> tuple[Path | None, Path | None, str]:
    """(reads, mate 2, minimap2 preset) the run left in its upload folder, or (None, None, '')."""
    lr = work / S / "reads.filtered.fastq.gz"
    r1, r2 = work / S / "short" / "R1.trim.fastq.gz", work / S / "short" / "R2.trim.fastq.gz"
    if res.get("seq_mode") == "short" and r1.exists():
        return r1, (r2 if r2.exists() else None), "sr"
    if lr.exists():
        return lr, None, {"pacbio-hifi": "map-hifi", "pacbio-clr": "map-pb"}.get(
            res.get("long_kind") or "ont", "map-ont")
    if r1.exists():
        return r1, (r2 if r2.exists() else None), "sr"
    return None, None, ""


def auto_reference(res: dict, cache: Path, fetch) -> dict | None:
    """The genome the run itself picked (mapping_auto_ref, kept by the pipeline since v2.70), else the
    closest type strain, else the GTDB genome."""
    cand = []
    a = res.get("mapping_auto_ref") or {}
    if a.get("accession"):
        cand.append((a["accession"], a.get("organism", ""), a.get("strain", ""), a.get("type_strain")))
    m = res.get("mapping") or {}
    if m.get("chosen_by", "auto") == "auto" and m.get("accession"):
        cand.append((m["accession"], m.get("reference", ""), m.get("strain", ""), m.get("type_strain")))
    for t in (res.get("typestrain") or {}).get("type_strains") or []:
        if t.get("accession"):
            cand.append((t["accession"], t.get("organism", ""), t.get("strain", ""), True))
            break
    ident = res.get("identification") or {}
    if ident.get("accession"):
        cand.append((ident["accession"], ident.get("gtdb_species") or ident.get("reference", ""), "", False))
    for acc, org, strain, ts in cand:
        acc = re.sub(r"^(RS_|GB_)", "", acc)
        p = fetch(acc, cache) if ASM_RE.match(acc) else None
        if p:
            return {"accession": acc, "organism": org, "strain": strain or "",
                    "path": str(p), "type_strain": bool(ts), "chosen_by": "auto"}
    return None


def _save_results(rj: Path, changed: dict):
    """Write back only the samples' mapping keys, onto the file as it is now (another add-on task of
    the same job may have written it meanwhile)."""
    try:
        cur = json.loads(rj.read_text())
    except (OSError, ValueError):
        return
    for r in cur:
        upd = changed.get(r.get("sample"))
        if upd is None:
            continue
        for k in ("mapping", "mapping_previous"):
            if upd.get(k):
                r[k] = upd[k]
            else:
                r.pop(k, None)
    tmp = rj.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(cur, indent=1, default=str))
    tmp.replace(rj)
    return cur


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Map finished ONT-WGS samples to another reference genome")
    ap.add_argument("--results", required=True)
    ap.add_argument("--work_dir", default="")
    ap.add_argument("--reference", default="auto",
                    help='auto | accession | FASTA path | per sample S1=ACC;S2=ACC | JSON {"S1": "ACC"}')
    ap.add_argument("--samples", default="", help="comma-separated, or a JSON list; default: every sample")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--keep_bam", action="store_true")
    ap.add_argument("--ref_cache", default=str(Path.home() / ".ngamp_wgs_refs"))
    a = ap.parse_args(argv)
    import ont_wgs_pipeline as OW
    import wgs_taxonomy as WT
    WT.bind(find_tool=OW.find_tool, run=OW.run, log=OW.log, warn=OW.warn,
            fetch_genome=OW.fetch_ncbi_genome, read_fasta=OW.read_fasta,
            write_fasta=OW.write_fasta)
    out = Path(a.results)
    rj = out / "wgs_results.json"
    if not rj.exists():
        OW.log("ERROR: not a finished ONT-WGS result folder (wgs_results.json missing)")
        return 2
    results = json.loads(rj.read_text())
    if a.samples.strip().startswith("["):
        want = set(json.loads(a.samples))
    else:
        want = {s.strip() for s in a.samples.split(",") if s.strip()}
    sel = [r for r in results if r.get("status") == "ok" and (not want or r["sample"] in want)]
    work, cache = Path(a.work_dir) if a.work_dir else None, Path(a.ref_cache)
    OW.progress(2, "Starting")
    done, status, changed = 0, {}, {}
    for i, r in enumerate(sel):
        S = r["sample"]
        sd = out / "samples" / S
        asm = sd / f"{S}_assembly.fasta"
        if not asm.exists():
            OW.warn(f"[{S}] assembly not found — mapping skipped")
            status[S] = "assembly not found"
            continue
        OW.progress(5 + 85 * i / max(1, len(sel)), f"[{S}] Reference genome")
        sp = spec_for(a.reference, S)
        reads, reads2, preset = reads_of(work, S, r) if work else (None, None, "")
        prev = r.get("mapping_previous") or {}
        # back to auto while the reads are gone: the run's own read-based mapping comes back as it was
        if not sp and not reads and prev.get("chosen_by", "auto") == "auto" and (sd / "mapping_previous").is_dir():
            shutil.rmtree(sd / "mapping", ignore_errors=True)
            (sd / "mapping_previous").rename(sd / "mapping")
            r["mapping"], r["mapping_previous"] = prev, None
            OW.log(f"  [{S}] the run's read-based mapping to {prev.get('accession', '')} restored")
            changed[S] = {"mapping": prev, "mapping_previous": None}
            (sd / "result.json").write_text(json.dumps({k: v for k, v in r.items() if v is not None},
                                                       indent=1, default=str))
            status[S] = "ok"
            done += 1
            continue
        if sp:
            ref, err = resolve_reference(sp, cache, OW.fetch_ncbi_genome)
        else:
            ref = auto_reference(r, cache, OW.fetch_ncbi_genome)
            err = "" if ref else "no closest reference genome in this run's results"
        if not ref:
            OW.warn(f"[{S}] {err} — the earlier mapping is kept")
            status[S] = err
            continue
        how = (f"reads ({preset})" if reads else "the assembly (no reads: assembly upload)"
               if r.get("seq_mode") == "assembly" else "the assembly (reads no longer in the upload folder)")
        OW.log(f"  [{S}] mapping {how} to {ref['accession']} {ref.get('organism', '')}")
        OW.progress(5 + 85 * (i + 0.2) / max(1, len(sel)), f"[{S}] Mapping to {ref['accession']}")
        tmp_out = sd / "_mapping_new"
        shutil.rmtree(tmp_out, ignore_errors=True)
        logs = sd / "logs"
        logs.mkdir(exist_ok=True)
        m = None
        try:
            m = WT.reference_mapping(reads, asm, ref, tmp_out, out / "_remap_tmp" / S, a.threads,
                                     logs / "mapping.log", a.keep_bam, preset=preset or "map-ont",
                                     reads2=reads2)
            if reads and not (m or {}).get("coverage_bins"):      # e.g. samtools missing: the contigs still align
                OW.warn(f"[{S}] read mapping gave no result — the assembly alone is aligned")
                shutil.rmtree(tmp_out, ignore_errors=True)
                m = WT.reference_mapping(None, asm, ref, tmp_out, out / "_remap_tmp" / S, a.threads,
                                         logs / "mapping.log")
                reads = None
        except Exception as e:
            OW.warn(f"[{S}] mapping to {ref['accession']} failed: {type(e).__name__}: {e} — the earlier mapping is kept")
            m = None
        if not m or not m.get("coverage_bins"):
            if m is not None:
                OW.warn(f"[{S}] mapping to {ref['accession']} gave no result (see logs/mapping.log) — "
                        "the earlier mapping is kept")
            shutil.rmtree(tmp_out, ignore_errors=True)
            status[S] = f"mapping to {ref['accession']} failed — earlier mapping kept"
            continue
        if not reads and r.get("seq_mode") != "assembly":
            m["reads_unavailable"] = True
            m["ref_note"] = ("the reads of this run are no longer in its upload folder — "
                             "the assembly alone was aligned")
        old = r.get("mapping") or {}
        if (old.get("mode", "reads") == "reads" and old.get("chosen_by", "auto") == "auto" and m.get("mode") == "assembly"
                and old.get("coverage_bins") and not (sd / "mapping_previous").exists() and (sd / "mapping").is_dir()):
            # the read-based mapping cannot be made again without the reads: keep it for "back to auto"
            (sd / "mapping").rename(sd / "mapping_previous")
            r["mapping_previous"] = old
        shutil.rmtree(sd / "mapping", ignore_errors=True)
        tmp_out.rename(sd / "mapping")
        r["mapping"] = m
        changed[S] = {"mapping": m, "mapping_previous": r.get("mapping_previous")}
        (sd / "result.json").write_text(json.dumps({k: v for k, v in r.items() if v is not None},
                                                   indent=1, default=str))
        status[S] = "ok"
        done += 1
    shutil.rmtree(out / "_remap_tmp", ignore_errors=True)
    results = _save_results(rj, changed) or results
    try:
        (out / "remap_status.json").write_text(json.dumps(status, indent=1))
    except OSError:
        pass
    OW.progress(92, "Writing tables")
    try:
        OW.write_tables(results, out)
    except Exception as e:
        OW.warn(f"tables not rewritten: {e}")
    try:
        summ = json.loads((out / "summary.json").read_text())
        summ["warnings"] = list(dict.fromkeys(summ.get("warnings", []) + OW.WARNINGS))
        (out / "summary.json").write_text(json.dumps(summ, indent=2, default=str))
    except Exception as e:
        OW.warn(f"summary.json not updated: {e}")
    OW.progress(96, "Rebuilding the report")
    try:
        import wgs_report
        (out / "wgs_report.html").write_text(wgs_report.build_html(out), encoding="utf-8")
    except Exception as e:
        OW.warn(f"report not rebuilt: {e}")
    OW.log(f"  done: {done} of {len(sel)} sample(s) mapped")
    OW.progress(100, "Complete")
    return 0 if done else 1


if __name__ == "__main__":
    sys.exit(main())
