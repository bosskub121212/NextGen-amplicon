#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
NextGen-Amplicon — Population genomics (SNP), reference-based, Illumina paired-end

    python popgen_pipeline.py --input <upload_dir> --output <results_dir> --work_dir <scratch>
                              --reference <FASTA path | NCBI accession GCA_/GCF_> [options]

Many individuals against one reference genome (WGS resequencing, or RAD/GBS with a reference):

   reference     the FASTA (or an NCBI assembly downloaded with NCBI Datasets), indexed once and cached
                 in --refs_dir (bwa-mem2 or bwa, samtools faidx, a sequence dictionary for GATK)
   per sample    fastp → BWA-MEM2 (read group = sample) → fixmate / sort → samtools markdup → index,
                 flagstat and coverage; several samples at a time
   calling       bcftools mpileup + call (contigs split over the threads), or GATK HaplotypeCaller per
                 sample (gVCF) then CombineGVCFs + GenotypeGVCFs
   filter        biallelic SNPs, QUAL, mean depth, missing share and MAF (bcftools)
   ld_prune      PLINK2 --indep-pairwise; the pruned set feeds PCA, ADMIXTURE, STRUCTURE, the tree and
                 the population statistics
   pca           PLINK2 --pca
   tree          IQ-TREE on the SNP matrix (+ASC; heterozygotes as IUPAC codes)
   admixture     ADMIXTURE for every K with cross-validation
   structure     STRUCTURE on a random subset of SNPs, K × replicates, Evanno ΔK
   popstats      Ho, He, FIS per population; Weir & Cockerham FST for every pair (popgen_stats.py)
   report        Report_<job>_PopGen_report.html (+ .pdf) and the result folders 1.QC … 7.Population_stats

Every step is skipped when it already finished (popgen_state.json in the work dir), so a run that
stopped carries on. Progress lines: PROGRESS:<pct>|<label>.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import random
import re
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import popgen_stats as S                                    # noqa: E402

ENV = "ngamp-popgen"


# ── plan ─────────────────────────────────────────────────────────────────────
def plan_names(caller: str = "bcftools", run_structure: bool = True) -> list:
    calling = ["call"] if caller == "bcftools" else ["haplotypecaller", "joint_call"]
    return (["reference", "fastp", "map", "markdup"] + calling + ["filter", "ld_prune", "pca", "tree", "admixture"]
            + (["structure"] if run_structure else []) + ["popstats", "report"])


def is_accession(ref: str) -> bool:
    return bool(re.fullmatch(r"GC[AF]_\d{9}\.\d+", (ref or "").strip()))


def bcftools_filter_cmd(inp: str, out: str, qual: float, min_dp: float, max_dp: float, max_missing: float,
                        maf: float, bcftools: str = "bcftools", threads: int = 1) -> str:
    cond = [f"QUAL>={qual:g}"]
    if min_dp > 0:
        cond.append(f"MEAN(FMT/DP)>={min_dp:g}")
    if max_dp > 0:
        cond.append(f"MEAN(FMT/DP)<={max_dp:g}")
    cond.append(f"F_MISSING<={max_missing:g}")
    if maf > 0:
        cond.append(f"MAF>={maf:g}")
    return (f"{bcftools} view --threads {threads} -m2 -M2 -v snps {inp} -Ou | "
            f"{bcftools} view --threads {threads} -i '{' && '.join(cond)}' -Oz -o {out}")


def pair_reads(names: list) -> dict:
    """{'pairs': {sample: [R1, R2]}, 'unpaired': [...]} from file names (_R1/_R2, _1/_2)."""
    rx = re.compile(r"^(.*?)(?:[._-]R?([12]))(?:_001)?\.(?:fastq|fq)(?:\.gz)?$")
    groups, unpaired = {}, []
    for n in sorted(names):
        m = rx.match(Path(n).name)
        if not m:
            unpaired.append(n)
            continue
        groups.setdefault(m.group(1), {})[m.group(2)] = n
    pairs = {}
    for s, d in groups.items():
        if "1" in d and "2" in d:
            pairs[s] = [d["1"], d["2"]]
        else:
            unpaired += list(d.values())
    return {"pairs": pairs, "unpaired": sorted(unpaired)}


def rename_pairs(pairs: dict, names: dict) -> dict | None:
    """The pairs under the names given in the app; None when two samples would get one name."""
    out = {str(names.get(s) or s): v for s, v in pairs.items()}
    return out if len(out) == len(pairs) else None


def stale_state(state: dict, samples: dict, out: Path, renamed: bool) -> bool:
    """True when the finished steps must not be reused: they were made for other samples / names, or the
    results they wrote were deleted (Run again clears the results folder, not the work folder)."""
    if not any(k != "_run" for k in state) and not state.get("_run"):
        return False
    was = (state.get("_run") or {}).get("samples")
    if was is not None:
        if was != samples:
            return True
    elif renamed:                                # a state older than this record: names unknown
        return True
    per_sample_done = any(k != "_run" and "fastp" in (v or {}) for k, v in state.items())
    return per_sample_done and not (Path(out) / "1.QC").is_dir()


# ── state (resume) ───────────────────────────────────────────────────────────
class State:
    def __init__(self, path: Path):
        self.path = Path(path)
        self.lock = threading.Lock()
        try:
            self.d = json.loads(self.path.read_text())
        except Exception:
            self.d = {}

    def is_done(self, unit: str, step: str) -> bool:
        return step in self.d.get(unit, {})

    def get(self, unit: str, step: str) -> dict:
        return self.d.get(unit, {}).get(step) or {}

    def done(self, unit: str, step: str, info: dict | None = None):
        with self.lock:
            self.d.setdefault(unit, {})[step] = info or {}
            tmp = self.path.with_suffix(".tmp")
            tmp.write_text(json.dumps(self.d, indent=1))
            tmp.replace(self.path)


# ── tools ────────────────────────────────────────────────────────────────────
def env_bin() -> Path | None:
    if os.environ.get("NGAMP_POPGEN_BIN"):
        return Path(os.environ["NGAMP_POPGEN_BIN"])
    cands = []
    for v in ("MAMBA_ROOT_PREFIX", "NGAMP_CONDA_BASE"):
        if os.environ.get(v):
            cands.append(Path(os.environ[v]))
    if os.environ.get("CONDA_EXE"):
        cands.append(Path(os.environ["CONDA_EXE"]).resolve().parent.parent)
    home = Path.home()
    cands += [home / d for d in ("miniconda3", "miniforge3", "mambaforge", "anaconda3", "micromamba")]
    for c in cands:
        b = c / "envs" / ENV / "bin"
        if b.is_dir():
            return b
    return None


BIN = env_bin()


def tool(*names) -> str | None:
    for n in names:
        if BIN and (BIN / n).exists():
            return str(BIN / n)
        w = shutil.which(n)
        if w:
            return w
    return None


def tool_env() -> dict:
    e = os.environ.copy()
    if BIN:
        e["PATH"] = f"{BIN}{os.pathsep}{e.get('PATH', '')}"
    e.setdefault("OMP_NUM_THREADS", "1")
    return e


def log(msg: str):
    print(msg, flush=True)


def progress(pct: float, label: str):
    print(f"PROGRESS:{int(pct)}|{label}", flush=True)


def sh(cmd: str, logfile: Path | None = None, cwd: Path | None = None) -> None:
    """Run a shell command; on failure raise with the end of its log."""
    lf = open(logfile, "a") if logfile else None
    try:
        p = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], cwd=cwd, env=tool_env(),
                           stdout=lf or subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    finally:
        if lf:
            lf.close()
    if p.returncode != 0:
        tail = ""
        if logfile and Path(logfile).exists():
            tail = "\n".join(Path(logfile).read_text(errors="replace").splitlines()[-15:])
        elif p.stdout:
            tail = "\n".join(p.stdout.splitlines()[-15:])
        raise RuntimeError(f"command failed (exit {p.returncode}): {cmd[:300]}\n{tail}")


def q(s) -> str:
    return "'" + str(s).replace("'", "'\\''") + "'"


# ── reference ────────────────────────────────────────────────────────────────
def ram_bytes() -> int:
    try:
        for l in open("/proc/meminfo"):
            if l.startswith("MemTotal:"):
                return int(l.split()[1]) * 1024
    except Exception:
        pass
    return 16 << 30


def prepare_reference(ref: str, refs_dir: Path, aligner: str, need_dict: bool, wlog: Path) -> dict:
    refs_dir.mkdir(parents=True, exist_ok=True)
    if is_accession(ref):
        d = refs_dir / ref
        d.mkdir(exist_ok=True)
        fa = d / "genome.fa"
        if not fa.exists() or fa.stat().st_size == 0:
            ds = tool("datasets")
            if not ds:
                raise RuntimeError("NCBI Datasets (datasets) not found — run setup_popgen.sh")
            log(f"[reference] downloading {ref} from NCBI (genome + GFF3)")
            sh(f"{ds} download genome accession {ref} --include genome,gff3 --filename {q(d / 'ncbi.zip')}", wlog)
            import zipfile
            with zipfile.ZipFile(d / "ncbi.zip") as z:
                fnas = [n for n in z.namelist() if n.endswith((".fna", ".fa", ".fasta"))]
                gffs = [n for n in z.namelist() if n.endswith(".gff")]
                if not fnas:
                    raise RuntimeError(f"no genome FASTA in the NCBI package of {ref}")
                with open(fa, "wb") as out:
                    for n in fnas:
                        out.write(z.read(n))
                if gffs:
                    (d / "genes.gff3").write_bytes(z.read(gffs[0]))
            (d / "ncbi.zip").unlink()
        label = ref
    else:
        src = Path(ref)
        if not src.exists():
            raise RuntimeError(f"reference not found: {ref}")
        name = re.sub(r"\.(fa|fasta|fna)(\.gz)?$", "", src.name)
        d = refs_dir / name
        d.mkdir(exist_ok=True)
        fa = d / "genome.fa"
        if not fa.exists() or fa.stat().st_size == 0:
            if src.suffix == ".gz":
                with gzip.open(src, "rb") as i, open(fa, "wb") as o:
                    shutil.copyfileobj(i, o)
            else:
                shutil.copyfile(src, fa)
        label = name
    sam = tool("samtools")
    if not Path(str(fa) + ".fai").exists():
        sh(f"{sam} faidx {q(fa)}", wlog)
    size = sum(int(l.split("\t")[1]) for l in open(str(fa) + ".fai"))
    if aligner == "auto":
        aligner = "bwa-mem2" if tool("bwa-mem2") and size * 28 < 0.6 * ram_bytes() else "bwa"
    if aligner == "bwa-mem2":
        if not Path(str(fa) + ".bwt.2bit.64").exists():
            log(f"[reference] bwa-mem2 index ({size / 1e6:.1f} Mb)")
            sh(f"{tool('bwa-mem2')} index {q(fa)}", wlog)
    elif not Path(str(fa) + ".bwt").exists():
        log(f"[reference] bwa index ({size / 1e6:.1f} Mb)")
        sh(f"{tool('bwa')} index {q(fa)}", wlog)
    dict_ = fa.with_suffix(".dict")
    if need_dict and not dict_.exists():
        sh(f"{sam} dict {q(fa)} -o {q(dict_)}", wlog)
    contigs = [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(str(fa) + ".fai")]
    return {"fasta": str(fa), "label": label, "aligner": aligner, "size": size, "contigs": len(contigs),
            "gff": str(d / "genes.gff3") if (d / "genes.gff3").exists() else ""}


def region_groups(fai: str, n: int) -> list:
    """Contigs split into n groups of similar total length (for parallel calling)."""
    contigs = sorted(((l.split("\t")[0], int(l.split("\t")[1])) for l in open(fai)), key=lambda x: -x[1])
    groups = [[0, []] for _ in range(max(1, n))]
    for c, ln in contigs:
        g = min(groups, key=lambda x: x[0])
        g[0] += ln
        g[1].append((c, ln))
    return [g[1] for g in groups if g[1]]


# ── per sample ───────────────────────────────────────────────────────────────
def per_sample(s: str, r1: Path, r2: Path, ref: dict, work: Path, out: Path, st: State, threads: int,
               rad: bool = False):
    sd = work / "samples" / s
    sd.mkdir(parents=True, exist_ok=True)
    wlog = sd / "steps.log"
    qcd = out / "1.QC" / s
    if not st.is_done(s, "fastp"):
        qcd.mkdir(parents=True, exist_ok=True)
        sh(f"{tool('fastp')} -i {q(r1)} -I {q(r2)} -o {q(sd / 'R1.fq.gz')} -O {q(sd / 'R2.fq.gz')} "
           f"-j {q(qcd / 'fastp.json')} -h {q(qcd / 'fastp.html')} -w {min(16, threads)} -R {q(s)}", wlog)
        st.done(s, "fastp")
    bam = sd / f"{s}.bam"
    if not st.is_done(s, "map"):
        aln = tool(ref["aligner"])
        rg = f"@RG\\tID:{s}\\tSM:{s}\\tPL:ILLUMINA\\tLB:{s}"
        sam = tool("samtools")
        sh(f"{aln} mem -t {threads} -R {q(rg)} {q(ref['fasta'])} {q(sd / 'R1.fq.gz')} {q(sd / 'R2.fq.gz')} "
           f"| {sam} fixmate -m -@ {threads} - - | {sam} sort -@ {threads} -m 1G -T {q(sd / 'tmp')} "
           f"-o {q(sd / 'sorted.bam')} -", wlog)
        st.done(s, "map")
    if not st.is_done(s, "markdup"):
        sam = tool("samtools")
        md = out / "2.Mapping" / s
        md.mkdir(parents=True, exist_ok=True)
        if rad:
            # ddRAD / RAD-seq / GBS: every read of a locus starts at the same cut site, so position-based
            # duplicate marking would flag almost all of them as PCR copies — no duplicate marking here
            shutil.move(str(sd / "sorted.bam"), bam)
            sh(f"{sam} index -@ {threads} {q(bam)}", wlog)
        else:
            sh(f"{sam} markdup -@ {threads} -s -f {q(md / 'markdup_stats.txt')} {q(sd / 'sorted.bam')} {q(bam)} "
               f"&& {sam} index -@ {threads} {q(bam)}", wlog)
        sh(f"{sam} flagstat -@ {threads} -O json {q(bam)} > {q(md / 'flagstat.json')}", wlog)
        sh(f"{sam} coverage {q(bam)} > {q(md / 'coverage.tsv')}", wlog)
        for f in ("sorted.bam", "R1.fq.gz", "R2.fq.gz"):
            try:
                (sd / f).unlink()
            except FileNotFoundError:
                pass
        st.done(s, "markdup", {"bam": str(bam)})
    return bam


def mapping_row(s: str, out: Path) -> dict:
    md = out / "2.Mapping" / s
    row = {"sample": s}
    try:
        fj = json.loads((out / "1.QC" / s / "fastp.json").read_text())
        row["reads_raw"] = fj["summary"]["before_filtering"]["total_reads"]
        row["reads_clean"] = fj["summary"]["after_filtering"]["total_reads"]
        row["q30_clean"] = round(100 * fj["summary"]["after_filtering"]["q30_rate"], 2)
    except Exception:
        pass
    try:
        f = json.loads((md / "flagstat.json").read_text())["QC-passed reads"]
        row["mapped_pct"] = f.get("mapped %")
        row["properly_paired_pct"] = f.get("properly paired %")
        tot = f.get("primary") or f.get("total") or 0
        row["duplicates_pct"] = round(100 * f.get("primary duplicates", f.get("duplicates", 0)) / tot, 2) if tot else None
    except Exception:
        pass
    try:
        # samtools coverage: rname startpos endpos numreads covbases coverage meandepth meanbaseq meanmapq
        L = covb = dsum = 0
        for l in (md / "coverage.tsv").read_text().splitlines()[1:]:
            f = l.split("\t")
            ln = int(f[2]) - int(f[1]) + 1
            L += ln
            covb += int(f[4])
            dsum += float(f[6]) * ln
        row["breadth_pct"] = round(100 * covb / L, 2) if L else None
        row["mean_depth"] = round(dsum / L, 2) if L else None
    except Exception:
        pass
    return row


# ── calling ──────────────────────────────────────────────────────────────────
def call_bcftools(bams: list, ref: dict, work: Path, out: Path, threads: int, ploidy: int, wlog: Path,
                  max_depth: int = 250) -> Path:
    bcf = tool("bcftools")
    vd = work / "calling"
    vd.mkdir(exist_ok=True)
    (vd / "bams.txt").write_text("\n".join(str(b) for b in bams) + "\n")
    pf = vd / "ploidy.txt"
    pf.write_text(f"* * * * {ploidy}\n")
    groups = region_groups(ref["fasta"] + ".fai", threads)
    parts = []

    def one(i, grp):
        reg = vd / f"regions_{i}.txt"
        reg.write_text("".join(f"{c}\t1\t{ln}\n" for c, ln in grp))
        part = vd / f"part_{i}.bcf"
        if not part.exists():
            tmp = vd / f"part_{i}.tmp.bcf"
            sh(f"{bcf} mpileup -f {q(ref['fasta'])} -R {q(reg)} -b {q(vd / 'bams.txt')} -a AD,DP -q 20 -Q 20 -d {max_depth} -Ou "
               f"| {bcf} call -m -v --ploidy-file {q(pf)} -Ob -o {q(tmp)}", vd / f"part_{i}.log")
            tmp.replace(part)
        return part

    with ThreadPoolExecutor(max_workers=max(1, threads)) as ex:
        parts = list(ex.map(lambda a: one(*a), enumerate(groups)))
    vdir = out / "3.Variants"
    vdir.mkdir(parents=True, exist_ok=True)
    raw = vdir / "raw_variants.vcf.gz"
    lst = vd / "parts.txt"
    lst.write_text("\n".join(str(p) for p in parts) + "\n")
    sh(f"{bcf} concat -f {q(lst)} -Ou | {bcf} sort -T {q(vd)} -Oz -o {q(raw)} && {bcf} index -f {q(raw)}", wlog)
    return raw


def call_gatk(samples: list, bams: dict, ref: dict, work: Path, out: Path, st: State, threads: int, ploidy: int,
              parallel: int, wlog: Path) -> Path:
    gatk = tool("gatk")
    vd = work / "calling"
    vd.mkdir(exist_ok=True)
    mem = max(4, int(ram_bytes() / (1 << 30) * 0.7 / max(1, parallel)))

    def hc(s):
        g = vd / f"{s}.g.vcf.gz"
        if not st.is_done(s, "haplotypecaller"):
            sh(f"{gatk} --java-options '-Xmx{mem}g' HaplotypeCaller -R {q(ref['fasta'])} -I {q(bams[s])} "
               f"-O {q(g)} -ERC GVCF -ploidy {ploidy} --native-pair-hmm-threads {max(1, threads // parallel)}",
               vd / f"{s}.hc.log")
            st.done(s, "haplotypecaller", {"gvcf": str(g)})
        return g

    with ThreadPoolExecutor(max_workers=max(1, parallel)) as ex:
        gv = list(ex.map(hc, samples))
    vdir = out / "3.Variants"
    vdir.mkdir(parents=True, exist_ok=True)
    comb = vd / "combined.g.vcf.gz"
    raw = vdir / "raw_variants.vcf.gz"
    args = " ".join(f"-V {q(g)}" for g in gv)
    sh(f"{gatk} --java-options '-Xmx{max(8, mem)}g' CombineGVCFs -R {q(ref['fasta'])} {args} -O {q(comb)}", wlog)
    sh(f"{gatk} --java-options '-Xmx{max(8, mem)}g' GenotypeGVCFs -R {q(ref['fasta'])} -V {q(comb)} -O {q(raw)} "
       f"&& {tool('bcftools')} index -f {q(raw)}", wlog)
    return raw


def vcf_count(path: Path) -> int:
    p = subprocess.run([tool("bcftools"), "index", "-n", str(path)], capture_output=True, text=True, env=tool_env())
    if p.returncode == 0 and p.stdout.strip().isdigit():
        return int(p.stdout.strip())
    n = 0
    for _ in S.iter_sites(path):
        n += 1
    return n


# ── analyses ─────────────────────────────────────────────────────────────────
def structure_files(g: S.Genotypes, sd: Path, n_snps: int, seed: int, burnin: int, mcmc: int, ploidy: int = 2) -> tuple:
    random.seed(seed)
    idx = sorted(random.sample(range(len(g.sites)), min(n_snps, len(g.sites))))
    rows = []
    for i, s in enumerate(g.samples):
        a = []
        for j in idx:
            x = g.G[j][i]
            if ploidy == 1:
                a.append("-9" if x < 0 else "1" if x == 0 else "2")
            else:
                a += ["-9", "-9"] if x < 0 else (["1", "1"] if x == 0 else ["2", "2"] if x == 2 else ["1", "2"])
        rows.append(f"{s} " + " ".join(a))
    (sd / "structure_input.txt").write_text("\n".join(rows) + "\n")
    (sd / "mainparams").write_text(
        f"#define MAXPOPS 2\n#define BURNIN {burnin}\n#define NUMREPS {mcmc}\n#define INFILE structure_input.txt\n"
        f"#define OUTFILE out\n#define NUMINDS {len(g.samples)}\n#define NUMLOCI {len(idx)}\n#define PLOIDY {ploidy}\n"
        "#define MISSING -9\n#define ONEROWPERIND 1\n#define LABEL 1\n#define POPDATA 0\n#define POPFLAG 0\n"
        "#define LOCDATA 0\n#define PHENOTYPE 0\n#define EXTRACOLS 0\n#define MARKERNAMES 0\n#define RECESSIVEALLELES 0\n"
        "#define MAPDISTANCES 0\n#define PHASED 0\n#define PHASEINFO 0\n#define MARKOVPHASE 0\n#define NOTAMBIGUOUS -999\n")
    (sd / "extraparams").write_text("#define NOADMIX 0\n#define LINKAGE 0\n#define USEPOPINFO 0\n#define FREQSCORR 1\n"
                                    "#define INFERALPHA 1\n#define ALPHA 1.0\n#define RANDOMIZE 0\n")
    return len(idx)


def write_csv(path: Path, header: list, rows: list):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def save_svg(svg: str, stem: Path):
    stem.parent.mkdir(parents=True, exist_ok=True)
    stem.with_suffix(".svg").write_text(svg)
    try:
        import cairosvg
        cairosvg.svg2png(bytestring=svg.encode(), write_to=str(stem.with_suffix(".png")), scale=2)
    except Exception:
        pass


def read_pops(metadata: str, col: str, samples: list) -> dict:
    pops = {}
    if metadata and Path(metadata).exists():
        with open(metadata, newline="", encoding="utf-8-sig") as fh:
            rd = csv.DictReader(fh)
            cols = rd.fieldnames or []
            sid = next((c for c in cols if c.lower() in ("sampleid", "sample", "sample_id", "id")), cols[0] if cols else None)
            pc = next((c for c in cols if c.lower() == (col or "group").lower()), None)
            for r in rd:
                if sid and pc and r.get(sid) and (r.get(pc) or "").strip():
                    pops[r[sid].strip()] = r[pc].strip()
    return {s: pops.get(s, "All" if not pops else "Unassigned") for s in samples}


# ── main ─────────────────────────────────────────────────────────────────────
def main(argv=None):
    ap = argparse.ArgumentParser()
    a = ap.add_argument
    a("--input", default=""); a("--output", default=""); a("--work_dir", default="")
    a("--prepare_only", action="store_true", help="download / index the reference into --refs_dir and stop")
    a("--reference", required=True); a("--refs_dir", default="")
    a("--job_name", default="PopGen"); a("--threads", type=int, default=8); a("--parallel", type=int, default=0)
    a("--metadata", default=""); a("--pop_col", default="group")
    a("--aligner", default="auto", choices=["auto", "bwa-mem2", "bwa"])
    a("--library", default="wgs", choices=["wgs", "ddrad"])
    a("--caller", default="bcftools", choices=["bcftools", "gatk"]); a("--ploidy", type=int, default=2, choices=[1, 2])
    a("--qual", type=float, default=30); a("--min_dp", type=float, default=5); a("--max_dp", type=float, default=0)
    a("--max_missing", type=float, default=0.2); a("--maf", type=float, default=0.05)
    a("--ld_window", type=int, default=50); a("--ld_step", type=int, default=5); a("--ld_r2", type=float, default=0.2)
    a("--k_min", type=int, default=2); a("--k_max", type=int, default=10)
    a("--no_tree", action="store_true"); a("--bootstrap", type=int, default=1000); a("--tree_max_snps", type=int, default=100000)
    a("--no_structure", action="store_true"); a("--structure_snps", type=int, default=5000)
    a("--structure_reps", type=int, default=3); a("--structure_burnin", type=int, default=10000)
    a("--structure_mcmc", type=int, default=20000); a("--seed", type=int, default=1)
    a("--app_version", default="")
    a("--sample_names", default="", help='JSON {"name from the files": "name to use"}')
    A = ap.parse_args(argv)
    if A.prepare_only:
        if not A.refs_dir:
            ap.error("--prepare_only needs --refs_dir")
        rd = Path(A.refs_dir)
        rd.mkdir(parents=True, exist_ok=True)
        ref = prepare_reference(A.reference, rd, A.aligner, True, rd / "prepare.log")
        print(f"[reference] ready: {ref['fasta']} ({ref['size'] / 1e6:.1f} Mb, {ref['contigs']} sequences, {ref['aligner']})")
        return 0
    if not (A.input and A.output and A.work_dir):
        ap.error("--input, --output and --work_dir are required")

    A.threads = max(1, min(A.threads, os.cpu_count() or A.threads))   # IQ-TREE refuses more threads than cores
    inp, out, work = Path(A.input), Path(A.output), Path(A.work_dir)
    out.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    wlog = work / "pipeline_steps.log"
    st = State(work / "popgen_state.json")
    t0 = time.time()
    summary = {"pipeline": "popgen", "marker": "POPGEN", "app_version": A.app_version, "caller": A.caller,
               "library": A.library,
               "ploidy": A.ploidy, "filters": {"qual": A.qual, "min_dp": A.min_dp, "max_dp": A.max_dp,
               "max_missing": A.max_missing, "maf": A.maf}, "ld": {"window": A.ld_window, "step": A.ld_step,
               "r2": A.ld_r2}, "notes": []}

    wr = work.resolve()
    files = [str(p) for p in inp.rglob("*") if re.search(r"\.(fastq|fq)(\.gz)?$", p.name)
             and wr not in p.resolve().parents and p.resolve() != wr and not p.name.startswith("._")]
    pr = pair_reads(files)
    if A.sample_names:
        try:
            named = rename_pairs(pr["pairs"], json.loads(A.sample_names))
        except (ValueError, AttributeError):
            named = None
        if named is None:
            log("[popgen] WARNING: --sample_names cannot be used — the names of the files are used")
        else:
            pr["pairs"] = named
    samples = sorted(pr["pairs"])
    if not samples:
        raise SystemExit("No read pairs found (expected <sample>_R1/_R2 or _1/_2 .fastq.gz)")
    if pr["unpaired"]:
        summary["notes"].append(f"files without a mate, not used: {', '.join(Path(x).name for x in pr['unpaired'])}")
    # What is kept in the work folder is filed under the sample's name, and the BAMs / VCF carry it inside
    here = {s: [Path(x).name for x in v] for s, v in sorted(pr["pairs"].items())}
    if stale_state(st.d, here, out, bool(A.sample_names)):
        log("[popgen] the kept steps are of other sample names or of results that are gone — starting from the reads")
        st.d = {}
        shutil.rmtree(work / "samples", ignore_errors=True)
        shutil.rmtree(out / "6.Structure", ignore_errors=True)      # its finished runs are reused by file name
    st.done("_run", "samples", here)
    log(f"[popgen] {len(samples)} samples · caller {A.caller} · reference {A.reference}")

    progress(2, "Reference: download / index")
    refs_dir = Path(A.refs_dir) if A.refs_dir else work / "reference"
    ref = prepare_reference(A.reference, refs_dir, A.aligner, A.caller == "gatk", wlog)
    summary["reference"] = ref
    st.done("_run", "reference", ref)

    par = A.parallel or max(1, min(len(samples), A.threads // 4))
    tps = max(1, A.threads // par)
    done_n = [0]
    lock = threading.Lock()

    def run_one(s):
        r1, r2 = pr["pairs"][s]
        bam = per_sample(s, Path(r1), Path(r2), ref, work, out, st, tps, rad=A.library == "ddrad")
        with lock:
            done_n[0] += 1
            progress(5 + 45 * done_n[0] / len(samples), f"QC + mapping — {done_n[0]}/{len(samples)} samples")
        return s, bam

    progress(5, f"QC + mapping — 0/{len(samples)} samples ({par} at a time)")
    with ThreadPoolExecutor(max_workers=par) as ex:
        bams = dict(ex.map(run_one, samples))
    rows = [mapping_row(s, out) for s in samples]
    cols = ["sample", "reads_raw", "reads_clean", "q30_clean", "mapped_pct", "properly_paired_pct", "duplicates_pct",
            "mean_depth", "breadth_pct"]
    write_csv(out / "2.Mapping" / "mapping_summary.csv", cols, [[r.get(c, "") for c in cols] for r in rows])
    summary["mapping"] = rows

    raw = out / "3.Variants" / "raw_variants.vcf.gz"
    if not st.is_done("_run", "call"):
        progress(52, f"Variant calling ({'bcftools' if A.caller == 'bcftools' else 'GATK HaplotypeCaller'})")
        raw = (call_bcftools([bams[s] for s in samples], ref, work, out, A.threads, A.ploidy, wlog,
                             max_depth=5000 if A.library == "ddrad" else 250)
               if A.caller == "bcftools" else
               call_gatk(samples, bams, ref, work, out, st, A.threads, A.ploidy, par, wlog))
        st.done("_run", "call", {"n": vcf_count(raw)})
    summary["variants_raw"] = st.get("_run", "call").get("n")

    filt = out / "3.Variants" / "filtered_snps.vcf.gz"
    if not st.is_done("_run", "filter"):
        progress(70, "Filtering SNPs")
        sh(bcftools_filter_cmd(q(raw), q(filt), A.qual, A.min_dp, A.max_dp, A.max_missing, A.maf,
                               tool("bcftools"), min(8, A.threads)) + f" && {tool('bcftools')} index -f {q(filt)}", wlog)
        st.done("_run", "filter", {"n": vcf_count(filt)})
    summary["snps_filtered"] = st.get("_run", "filter").get("n")
    if not summary["snps_filtered"]:
        raise SystemExit("No SNP passed the filters — loosen depth / missing / MAF and run again")

    pl = tool("plink2")
    pdir = work / "plink"
    pdir.mkdir(exist_ok=True)
    pruned = out / "3.Variants" / "pruned_snps.vcf.gz"
    base = f"--allow-extra-chr --set-all-var-ids @:# --max-alleles 2 --threads {A.threads}"
    if not st.is_done("_run", "ld_prune"):
        progress(74, "LD pruning (PLINK2)")
        sh(f"{pl} --vcf {q(filt)} {base} --indep-pairwise {A.ld_window} {A.ld_step} {A.ld_r2} --bad-ld "
           f"--out {q(pdir / 'ld')}", wlog)
        sh(f"{pl} --vcf {q(filt)} {base} --extract {q(pdir / 'ld.prune.in')} --export vcf bgz id-paste=iid "
           f"--out {q(pdir / 'pruned')}", wlog)
        shutil.move(str(pdir / "pruned.vcf.gz"), pruned)
        sh(f"{tool('bcftools')} index -f {q(pruned)}", wlog)
        sh(f"{pl} --vcf {q(pruned)} {base} --make-bed --out {q(pdir / 'pruned')}", wlog)
        # ADMIXTURE takes integer chromosome codes only: positions are not used, so every SNP goes on '1'
        bim = pdir / "pruned.bim"
        bim.write_text("".join("1\t" + l.split("\t", 1)[1] for l in bim.read_text().splitlines(True)))
        st.done("_run", "ld_prune", {"n": vcf_count(pruned)})
    summary["snps_pruned"] = st.get("_run", "ld_prune").get("n")

    g = S.read_vcf(pruned)
    ploidy = 1 if A.ploidy == 1 or g.ploidy == 1 else 2
    summary["ploidy_used"] = ploidy
    pops = read_pops(A.metadata, A.pop_col, g.samples)
    summary["populations"] = {p: sum(1 for v in pops.values() if v == p) for p in sorted(set(pops.values()))}

    # PCA
    pcd = out / "5.PCA"
    if not st.is_done("_run", "pca"):
        progress(78, "PCA (PLINK2)")
        pcd.mkdir(parents=True, exist_ok=True)
        npc = max(2, min(10, len(samples) - 1))
        # PLINK2 estimates allele frequencies itself only from >= 50 samples; below that they come from
        # a --freq pass over the same samples
        fr = ""
        if len(samples) < 50:
            sh(f"{pl} --bfile {q(pdir / 'pruned')} --allow-extra-chr --threads {A.threads} --freq "
               f"--out {q(pdir / 'pruned')}", wlog)
            fr = f"--read-freq {q(pdir / 'pruned.afreq')} "
        sh(f"{pl} --bfile {q(pdir / 'pruned')} --allow-extra-chr --threads {A.threads} {fr}--pca {npc} "
           f"--out {q(pcd / 'pca')}", wlog)
        st.done("_run", "pca")
    try:
        pcs = S.read_eigenvec((pcd / "pca.eigenvec").read_text())
        ev = [float(x) for x in (pcd / "pca.eigenval").read_text().split()]
        pct = S.pct_explained(ev)
        summary["pca_pct"] = pct[:5]
        save_svg(S.svg_pca(pcs, pops, pct), pcd / "PCA_PC1_PC2")
        if len(pct) > 2:
            save_svg(S.svg_pca(pcs, pops, pct, a=0, b=2), pcd / "PCA_PC1_PC3")
    except Exception as e:
        summary["notes"].append(f"PCA figure not made ({e})")

    # tree
    tdir = out / "4.Phylogeny"
    if not A.no_tree and not st.is_done("_run", "tree"):
        progress(81, "Phylogenetic tree (IQ-TREE)")
        tdir.mkdir(parents=True, exist_ok=True)
        gt = g
        if len(g.sites) > A.tree_max_snps:
            random.seed(A.seed)
            keep = sorted(random.sample(range(len(g.sites)), A.tree_max_snps))
            gt = S.Genotypes(g.samples, [g.sites[i] for i in keep], [g.G[i] for i in keep])
            summary["notes"].append(f"tree from {A.tree_max_snps:,} of {len(g.sites):,} pruned SNPs (random)")
        (tdir / "snps.phy").write_text(S.to_phylip(gt))
        iq = tool("iqtree3", "iqtree2", "iqtree")
        cmd = (f"{iq} -s snps.phy -st DNA -m MFP+ASC -B {max(1000, A.bootstrap)} -T {min(A.threads, 16)} "
               f"--prefix tree -redo --seed {A.seed}")
        try:
            sh(cmd, tdir / "iqtree_run.log", cwd=tdir)
        except RuntimeError:
            # +ASC needs variable sites only: IQ-TREE writes those to <file>.varsites.phy and stops
            vs = next((p for p in (tdir / "tree.varsites.phy", tdir / "snps.phy.varsites.phy") if p.exists()), None)
            if not vs:
                raise
            (tdir / "snps_variable.phy").write_text(vs.read_text())
            sh(cmd.replace("-s snps.phy", "-s snps_variable.phy"), tdir / "iqtree_run.log", cwd=tdir)
            summary["notes"].append("tree: sites invariant across samples (e.g. all heterozygous) were left out for +ASC")
        st.done("_run", "tree")
    if (tdir / "tree.treefile").exists():
        save_svg(S.svg_tree((tdir / "tree.treefile").read_text(), pops), tdir / "tree")
        m = re.search(r"Best-fit model according to BIC:\s*(\S+)", (tdir / "tree.iqtree").read_text()
                      if (tdir / "tree.iqtree").exists() else "")
        summary["tree_model"] = m.group(1) if m else ""

    # ADMIXTURE
    adir = out / "6.Structure" / "ADMIXTURE"
    ks = list(range(max(1, A.k_min), max(A.k_min, A.k_max) + 1))
    ks = [k for k in ks if k < len(samples)]
    if not st.is_done("_run", "admixture"):
        adir.mkdir(parents=True, exist_ok=True)
        adm = tool("admixture")
        cv = {}
        for i, k in enumerate(ks):
            progress(84 + 6 * i / max(1, len(ks)), f"ADMIXTURE K={k} ({i + 1}/{len(ks)})")
            lf = adir / f"admixture_K{k}.log"
            sh(f"{adm} --cv -s {A.seed} -j{A.threads} {q(pdir / 'pruned.bed')} {k} > {q(lf)} 2>&1", None, cwd=pdir)
            for ext in ("Q", "P"):
                src = pdir / f"pruned.{k}.{ext}"
                if src.exists():
                    shutil.move(str(src), adir / f"admixture_K{k}.{ext}")
            cv[k] = S.admixture_cv(lf.read_text())
        write_csv(adir / "cv_error.csv", ["K", "CV_error"], [[k, cv[k]] for k in ks])
        st.done("_run", "admixture", {"cv": {str(k): v for k, v in cv.items()}})
    cv = {int(k): v for k, v in st.get("_run", "admixture").get("cv", {}).items()}
    best = min((k for k in cv if cv[k] is not None), key=lambda k: cv[k], default=None)
    summary["admixture"] = {"cv": cv, "best_k": best}
    for k in ks:
        qf = adir / f"admixture_K{k}.Q"
        if qf.exists():
            save_svg(S.svg_admixture(S.read_admixture_q(qf.read_text()), g.samples, pops, k,
                                     title=f"ADMIXTURE K = {k}" + ("  (lowest CV error)" if k == best else "")),
                     adir / f"admixture_K{k}")

    # STRUCTURE
    sdir = out / "6.Structure" / "STRUCTURE"
    if not A.no_structure and not st.is_done("_run", "structure"):
        stb = tool("structure")
        if not stb:
            summary["notes"].append("STRUCTURE not installed — skipped (setup_popgen.sh)")
        else:
            sdir.mkdir(parents=True, exist_ok=True)
            nloc = structure_files(g, sdir, A.structure_snps, A.seed, A.structure_burnin, A.structure_mcmc, ploidy)
            jobs = [(k, r) for k in ks if k >= 1 for r in range(1, A.structure_reps + 1)]
            k1 = [(1, r) for r in range(1, A.structure_reps + 1)] if 1 not in ks else []
            jobs = k1 + jobs                                     # K = 1 gives Evanno its lower end
            cnt = [0]

            def run_st(kr):
                k, r = kr
                o = sdir / f"run_K{k}_rep{r}"
                if not Path(str(o) + "_f").exists():
                    sh(f"{stb} -m mainparams -e extraparams -K {k} -o {q(o)} -D {A.seed + 1000 * k + r}",
                       sdir / f"run_K{k}_rep{r}.log", cwd=sdir)
                with lock:
                    cnt[0] += 1
                    progress(90 + 5 * cnt[0] / len(jobs), f"STRUCTURE — {cnt[0]}/{len(jobs)} runs")

            with ThreadPoolExecutor(max_workers=max(1, A.threads)) as ex:
                list(ex.map(run_st, jobs))
            lnp = {}
            for k, r in jobs:
                v = S.structure_lnp((sdir / f"run_K{k}_rep{r}_f").read_text())
                if v is not None:
                    lnp.setdefault(k, []).append(v)
            dk = S.evanno(lnp)
            write_csv(sdir / "lnP_evanno.csv", ["K", "mean_LnP", "sd_LnP", "deltaK"],
                      [[k, sum(v) / len(v), (sum((x - sum(v) / len(v)) ** 2 for x in v) / (len(v) - 1)) ** 0.5 if len(v) > 1 else "",
                        dk.get(k, "")] for k, v in sorted(lnp.items())])
            bestk = max(dk, key=dk.get) if dk else None
            st.done("_run", "structure", {"lnp": {str(k): v for k, v in lnp.items()}, "best_k": bestk, "loci": nloc})
    if st.is_done("_run", "structure"):
        sinfo = st.get("_run", "structure")
        summary["structure"] = sinfo
        bk = sinfo.get("best_k")
        if bk:
            f = max(sdir.glob(f"run_K{bk}_rep*_f"),
                    key=lambda p: S.structure_lnp(p.read_text()) or -1e300, default=None)
            if f:
                save_svg(S.svg_admixture(S.structure_q(f.read_text()), g.samples, pops, bk,
                                         title=f"STRUCTURE K = {bk} (Evanno ΔK)"), sdir / f"structure_K{bk}")

    # population statistics
    progress(96, "Population statistics (Ho, He, FIS, FST)")
    psd = out / "7.Population_stats"
    ps = S.pop_stats(g, pops, ploidy)
    fmt = lambda v: "NA" if v != v else f"{v:.4f}"                      # NaN -> NA
    write_csv(psd / "population_diversity.csv", ["population", "individuals", "loci", "Ho", "He", "FIS"],
              [[p, v["n"], v["loci"], fmt(v["Ho"]), fmt(v["He"]), fmt(v["FIS"])] for p, v in ps.items()])
    if ploidy == 2:
        hos = [v["Ho"] for v in ps.values() if v["Ho"] == v["Ho"]]
        if hos and max(hos) < 0.01:
            summary["notes"].append("almost no heterozygous calls (Ho < 0.01 in every population): the organism may "
                                    "be haploid — if so, run again with ploidy 1")
    # clonality (multilocus genotypes, index of association) — informative for fungi and other clonal organisms
    cl = S.clonality(g, pops)
    write_csv(psd / "clonality.csv", ["population", "individuals", "loci", "MLG", "simpson_diversity", "Ia", "rbarD"],
              [[p, v["n"], v["loci"], v["MLG"], fmt(v["simpson"]), fmt(v["Ia"]), fmt(v["rbarD"])]
               for p, v in cl.items()])
    summary["clonality"] = cl
    names = sorted(set(pops.values()))
    fst = S.pairwise_fst(g, pops, ploidy) if len(names) > 1 else {}
    write_csv(psd / "fst_pairwise.csv", ["population_1", "population_2", "FST_WC"],
              [[a_, b_, f"{v:.4f}"] for (a_, b_), v in fst.items()])
    if fst:
        save_svg(S.svg_fst_heat(fst, names), psd / "fst_heatmap")
    miss = S.missing_depth(g)
    write_csv(psd / "sample_missing.csv", ["sample", "population", "missing_share"],
              [[s, pops[s], f"{miss[s]:.4f}"] for s in g.samples])
    summary["popstats"] = ps
    summary["fst"] = {f"{a_}|{b_}": v for (a_, b_), v in fst.items()}
    summary["samples"] = g.samples
    summary["pops"] = pops
    summary["minutes"] = round((time.time() - t0) / 60, 1)
    (out / "summary.json").write_text(json.dumps(summary, indent=1, default=str))

    progress(98, "Report")
    try:
        import popgen_report
        popgen_report.build(out, A.job_name)
    except Exception as e:
        log(f"[report] not made: {e}")
    progress(100, "Done")
    log(f"[popgen] done in {summary['minutes']} min")


if __name__ == "__main__":
    main()
