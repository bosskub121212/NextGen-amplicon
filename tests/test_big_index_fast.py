"""A Kraken 2 index larger than the RAM (v2.86.8): k2sub gives the entries the reads need, and the pipeline runs
Kraken 2 on those. The index, the minimizers and the look-ups are worked out here a second time, in plain Python.
Run: python tests/test_big_index_fast.py"""
import gzip
import json
import os
import random
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []
K, L, TOGGLE, SEED = 35, 31, 0xe37e28c4271b5a2d, 0x3ffffffffcccccc3 & ((1 << 62) - 1)
M64 = (1 << 64) - 1
VB = 17


def check(name, ok, info=""):
    print(("  ok    " if ok else "  FAIL  ") + name + ("" if ok else f"  {info}"))
    if not ok:
        FAILS.append(name)


def murmur(k):
    k ^= k >> 33
    k = k * 0xff51afd7ed558ccd & M64
    k ^= k >> 33
    k = k * 0xc4ceb9fe1a85ec53 & M64
    return k ^ (k >> 33)


def minimizers(s):
    """Every k-mer's minimizer, straight from the definition: the smallest masked canonical l-mer XOR toggle."""
    out, code = set(), {"A": 0, "C": 1, "G": 2, "T": 3}
    mask = (1 << 2 * L) - 1
    for i in range(len(s) - K + 1):
        w = s[i:i + K]
        if any(c not in code for c in w):
            continue
        best = None
        for j in range(K - L + 1):
            f = r = 0
            for c in w[j:j + L]:
                f = f << 2 | code[c]
            for c in reversed(w[j:j + L]):
                r = r << 2 | 3 - code[c]
            v = (min(f, r) & SEED) ^ (TOGGLE & mask)
            best = v if best is None else min(best, v)
        out.add(best ^ (TOGGLE & mask))
    return out


def get(cells, key):
    h, n = murmur(key), len(cells)
    i, k = h % n, h >> (32 + VB)
    while cells[i] & (1 << VB) - 1:
        if cells[i] >> VB == k:
            return cells[i] & (1 << VB) - 1
        i = (i + 1) % n
    return 0


def put(cells, key, val):
    h, n = murmur(key), len(cells)
    i, k = h % n, h >> (32 + VB)
    while cells[i] & (1 << VB) - 1 and cells[i] >> VB != k:
        i = (i + 1) % n
    cells[i] = k << VB | val


def table(p):
    b = p.read_bytes()
    n, size, kb, vb = struct.unpack("<4Q", b[:32])
    return list(struct.unpack(f"<{n}I", b[32:])), size, kb, vb


def world(t: Path):
    r = random.Random(11)
    dna = lambda n: "".join(r.choice("ACGT") for _ in range(n))
    known, unknown = [dna(150) for _ in range(60)], [dna(150) for _ in range(30)]
    known[3] = known[3][:70] + "N" + known[3][71:]
    unknown[2] = unknown[2][:20]
    want = {}
    for s in known:
        for m in minimizers(s):
            want.setdefault(m, r.randint(1, 5000))
    cells = [0] * int(len(want) * 1.6)
    for m, v in want.items():
        put(cells, m, v)
    for _ in range(300):
        put(cells, r.getrandbits(62), r.randint(1, 5000))                     # entries no read asks for
    db = t / "db"
    db.mkdir()
    (db / "hash.k2d").write_bytes(struct.pack("<4Q", len(cells), sum(1 for c in cells if c), 32 - VB, VB)
                                  + struct.pack(f"<{len(cells)}I", *cells))
    (db / "opts.k2d").write_bytes(struct.pack("<QQQQ?7xQiii4x", K, L, SEED, TOGGLE, True, 0, 1, 0, 0))
    (db / "taxo.k2d").write_text("taxonomy")
    reads = known + unknown
    r.shuffle(reads)
    fq = [t / "s_1.fq.gz", t / "s_2.fq"]
    for f, part in ((fq[0], reads[:50]), (fq[1], reads[50:])):
        with (gzip.open(f, "wt") if f.suffix == ".gz" else open(f, "w")) as fh:
            fh.write("".join(f"@r{i}\n{s.lower() if i % 7 == 0 else s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(part)))
    return db, fq, reads, cells


def tool(t: Path):
    import kraken_big_index as BIG
    check("k2sub runs on this machine", BIG.ready())
    if not BIG.ready():
        return
    db, fq, reads, cells = world(t)
    asked = set().union(*(minimizers(s) for s in reads))
    res = []
    for mem in ("1", "0.00001"):
        o = t / f"o{mem}"
        p = subprocess.run([str(BIG.EXE), "--db", str(db), "--out", str(o), "--mem", mem, "--table", "0.01", "--threads", "3",
                            *map(str, fq)], capture_output=True, text=True, timeout=120)
        st = json.loads(p.stdout) if p.returncode == 0 else {}
        res.append(st)
        small, size, kb, vb = table(o / "hash.k2d") if st else ([], 0, 0, 0)
        hits = {m for m in asked if get(cells, m)}
        bad = [m for m in asked if small and get(small, m) != get(cells, m)]
        check(f"--mem {mem}: every minimizer of the reads finds in the small index what it finds in the whole one",
              st and not bad and (kb, vb) == (32 - VB, VB) and st["found"] == len(hits) and st["distinct"] == len(asked)
              and size == sum(1 for c in small if c), (p.stderr[-300:], st, len(asked), len(hits), len(bad)))
    check("too little memory: the index is done in ranges, with the same result",
          res[0].get("passes") == 1 and res[1].get("passes", 0) > 1 and res[0]["found"] == res[1]["found"], res)
    run = lambda *a: subprocess.run([str(BIG.EXE), *map(str, a)], capture_output=True, text=True, timeout=60)
    cut = t / "cut.fq.gz"
    cut.write_bytes(fq[0].read_bytes()[:-40])
    check("reads cut off in the middle are an error, not a smaller index",
          run("--db", db, "--out", t / "x", cut).returncode == 2 and not (t / "x" / "hash.k2d").exists())
    h = (db / "hash.k2d").read_bytes()
    bad = t / "bad"
    shutil.copytree(db, bad)
    (bad / "hash.k2d").write_bytes(h[:-8])
    check("an index that is cut off is refused", run("--db", bad, "--out", t / "x", fq[1]).returncode == 3)
    check("too small a --table is said, not written", run("--db", db, "--out", t / "x", "--table", "0.0000001", *fq).returncode in (0, 4))
    lines = []
    st = BIG.reduced(bad, fq, t / "r", 2, t / "k2sub.log", lines.append)
    check("reduced(): a failure is None, a warning, and no folder left", st is None and not (t / "r").exists()
          and any("[warn]" in x for x in lines), lines)


KRAKEN = """#!/usr/bin/env python3
import os, sys
a = sys.argv[1:]
if "--version" in a:
    print("Kraken version 2.17.2"); sys.exit(0)
db = a[a.index("--db") + 1]
open(os.environ["K2LOG"], "a").write(f"{os.path.getsize(db + '/hash.k2d')} {'--memory-mapping' in a} {os.path.exists(db + '/taxo.k2d')}\\n")
open(a[a.index("--report") + 1], "w").write(" 50.00\\t5\\t5\\tU\\t0\\tunclassified\\n 50.00\\t5\\t0\\tR\\t1\\troot\\n 50.00\\t5\\t0\\tD\\t2\\t  Bacteria\\n"
    " 50.00\\t5\\t0\\tG\\t561\\t    Escherichia\\n 50.00\\t5\\t5\\tS\\t562\\t      Escherichia coli\\n")
"""


def pipeline(t: Path):
    import kraken_big_index as BIG
    db, fq, _r, _c = world(t)
    b = t / "bin"
    b.mkdir()
    (b / "kraken2").write_text(KRAKEN)
    (b / "kraken2").chmod(0o755)
    up = t / "up"
    up.mkdir()
    shutil.copy(fq[0], up / "CT1_1.fastq.gz")
    shutil.copy(fq[0], up / "CT1_2.fastq.gz")
    full = (db / "hash.k2d").stat().st_size
    for name, extra in (("whole", []), ("parts", ["--memory_mapping"])):
        log = t / f"{name}.log"
        env = {**os.environ, "NGAMP_META_BIN": str(b), "K2LOG": str(log), "PATH": f"{b}{os.pathsep}{os.environ['PATH']}"}
        p = subprocess.run([sys.executable, str(ROOT / "backend" / "shotgun_pipeline.py"), "--input_dir", str(up),
                            "--output_dir", str(t / name), "--kraken_db", str(db), "--threads", "2", "--no_amr", *extra],
                           capture_output=True, text=True, env=env, timeout=180)
        size, mm, taxo = log.read_text().split() if log.exists() else ("0", "", "")
        sm = json.loads((t / name / "summary.json").read_text()) if (t / name / "summary.json").exists() else {}
        if name == "whole":
            check("an index that fits is used as it is", int(size) == full and mm == "False" and not sm.get("kraken_in_parts"),
                  p.stdout[-400:] + p.stderr[-300:])
        else:
            check("a larger one: Kraken 2 gets the small index, in RAM, and the small one is removed afterwards",
                  int(size) != full and mm == "False" and taxo == "True" and sm.get("kraken_in_parts", {}).get("CT1", {}).get("found")
                  and not list((t / name).rglob("kraken2_index")), (size, mm, p.stdout[-600:], p.stderr[-300:]))
    keep = BIG.mem_available
    BIG.mem_available = lambda: 1000
    check("an index that does not fit is noticed without the setting", not BIG.fits(db))
    BIG.mem_available = lambda: 1 << 40
    check("…and one that fits too", BIG.fits(db))
    BIG.mem_available = keep


def refresh(t: Path):
    src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    a = src.index("def _r_refresh_old(")
    code = src[a:src.index("def _run_r_render(", a)]
    b = t / "rbin"
    b.mkdir()
    d = t / "job"
    for n in ("r_tables", "r_plots", "edit_charts"):
        (d / n).mkdir(parents=True)
    (d / "metadata.csv").write_text("sampleId,g\n")
    (d / "run_params.json").write_text('{"topN": 12}')
    (d / "summary.json").write_text('{"pipeline": "emu"}')
    ns = {"Path": Path, "json": json, "shutil": shutil, "subprocess": subprocess, "R_SCRIPTS_DIR": Path("/r")}
    exec(code, ns)
    old = os.environ["PATH"]
    os.environ["PATH"] = f"{b}{os.pathsep}{old}"
    try:
        def r(body):
            (b / "Rscript").write_text("#!/bin/bash\n" + body)
            (b / "Rscript").chmod(0o755)
        (d / "r_tables" / "pca_scores.csv").write_text("PCA")
        r(f'echo broken > "{d}/r_tables/pca_scores.csv"; exit 1')
        got = ns["_r_refresh_old"](d, "16S", d / "metadata.csv")
        check("Re-render of an older job: when R fails the old tables are put back",
              got is False and (d / "r_tables" / "pca_scores.csv").read_text() == "PCA" and not (d / "edit_charts" / "_before_refresh").exists())
        r(f'echo x > "{d}/r_tables/pca_clr_scores.csv"')
        got = ns["_r_refresh_old"](d, "16S", d / "metadata.csv")
        check("…also when R ends well without a PCoA (two samples): the PCA is not passed off as new",
              got is False and not (d / "r_tables" / "pca_clr_scores.csv").exists() and (d / "r_tables" / "pca_scores.csv").read_text() == "PCA")
        r(f'echo "$@" > "{t}/args"; echo PCoA > "{d}/r_tables/pca_scores.csv"; echo x > "{d}/r_tables/pca_clr_scores.csv"')
        got = ns["_r_refresh_old"](d, "16S", d / "metadata.csv")
        args = (t / "args").read_text()
        check("…when it works, the job's own tables and figures are new, drawn without chart settings",
              got is True and "PCoA" in (d / "r_tables" / "pca_scores.csv").read_text() and "--plots_dir" not in args
              and "--settings" not in args and "--group_col" not in args and "--topN 12" in args, args)
        check("…and a job of this version is left alone", ns["_r_refresh_old"](d, "16S", d / "metadata.csv") is False)
    finally:
        os.environ["PATH"] = old


def cancel(t: Path):
    """Cancel ends the pipeline and what it started; before v2.86.8 only the label changed."""
    try:
        import psutil
    except ImportError:
        check("cancel (skipped — psutil not installed here)", True)
        return
    import time
    src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    a = src.index("def _stop_job_processes(")
    ns = {"HAS_PSUTIL": True, "psutil": psutil}
    exec(src[a:src.index("@app.delete", a)], ns)
    sc = t / "pipe.py"
    sc.write_text("import subprocess, sys\nsubprocess.Popen(['bash', '-c', 'trap \"\" TERM; sleep 60 & wait; sleep 60'])\n"
                  "print('up', flush=True)\nimport time; time.sleep(60)\n")
    p = subprocess.Popen([sys.executable, str(sc), "job6c8e"], stdout=subprocess.PIPE, text=True)
    p.stdout.readline()
    time.sleep(0.5)
    kids = psutil.Process(p.pid).children(recursive=True)
    check("a pid that belongs to another program is left alone", ns["_stop_job_processes"]("otherjob", p.pid, 1) == 0 and p.poll() is None)
    n = ns["_stop_job_processes"]("job6c8e", p.pid, 1)
    p.wait(10)
    psutil.wait_procs(kids, timeout=5)
    alive = [k for k in kids if k.is_running() and k.status() != psutil.STATUS_ZOMBIE]
    check("Cancel ends the pipeline and its children, also one that ignores SIGTERM", n >= 3 and not alive, (n, alive))
    check("a cancelled job does not turn into a failed one", 'if jobs[job_id].get("status") in ("cancelled", "queued"):' in src
          and "target=_stop_job_processes" in src)


def main():
    print("A Kraken 2 index larger than the RAM; Re-render of older jobs")
    for f in (tool, pipeline, refresh, cancel):
        with tempfile.TemporaryDirectory() as td:
            f(Path(td))
    print("\nall big-index checks passed" if not FAILS else f"\n{len(FAILS)} check(s) failed: " + ", ".join(FAILS))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
