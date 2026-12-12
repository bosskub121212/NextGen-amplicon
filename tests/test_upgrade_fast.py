#!/usr/bin/env python3
"""upgrade.sh (bring an older install up to the current release): check mode changes nothing and names
what is missing; the parts map to the program's own setup scripts."""
import os, re, subprocess, sys, tempfile, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def sh(cmd, env=None, cwd=None):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True, env=env, cwd=cwd, timeout=120)


def main():
    print("Upgrade of an older install (upgrade.sh)")
    try:
        up = ROOT / "upgrade.sh"
        src = up.read_text()
        check("upgrade.sh: bash syntax", sh(f"bash -n {up}").returncode == 0)
        check("upgrade.sh: every part goes through the program's own setup script",
              all(k in src for k in ("update.sh", "setup_amplicon_report.sh", "install_extensions.sh", "install_lulu.sh",
                                     "setup_qiime2.sh", "setup_popgen.sh", "setup_wgs.sh\" --tools-only",
                                     "setup_wgs.sh\" --dbs-only", "download_databases.sh\" --silva138 --gtdb --unite-euk --fishmito",
                                     "requirements.txt", "6f38e42f7012571a13a5f9ecaca10966")))
        # read-based taxonomy databases are registered as index PREFIXES (centrifuger: <p>.1.cfr …, GOTTCHA2:
        # <p>.tax.tsv …); a plain "path exists" test called them missing and re-ran a 40–80 GB step
        m = re.search(r"^dbpfx\(\) \{.*?^\}", src, re.S | re.M)
        check("upgrade.sh: prefix-aware database check exists", m is not None)
        if m:
            with tempfile.TemporaryDirectory() as t2:
                t2 = Path(t2)
                (t2 / "cfr_x.1.cfr").write_text("x")
                (t2 / "g.fna.tax.tsv").write_text("x")
                dbp = t2 / "db_paths.json"
                dbp.write_text('{"readtax_centrifuge": "%s", "readtax_gottcha2": "%s", "gone": "%s"}'
                               % (t2 / "cfr_x", t2 / "g.fna", t2 / "nope"))
                fn = m.group(0)

                def call(*a):
                    scr = t2 / "call.sh"
                    scr.write_text(f"DBP={dbp}\n{fn}\ndbpfx {' '.join(a)}\n")
                    return sh(f"bash {scr}")
                r1 = call("readtax_centrifuge", ".1.cfr")
                r2 = call("readtax_gottcha2", ".tax.tsv")
                r3 = call("gone", ".1.cfr")
                check("upgrade.sh: centrifuger prefix found", r1.stdout.strip() == str(t2 / "cfr_x"), r1)
                check("upgrade.sh: GOTTCHA2 prefix found", r2.stdout.strip() == str(t2 / "g.fna"), r2)
                check("upgrade.sh: missing database still missing", r3.stdout.strip() == "", r3)
        check("upgrade.sh: the read-based taxonomy check uses the prefix test",
              "dbpfx readtax_centrifuge .1.cfr" in src and "dbpfx readtax_gottcha2 .tax.tsv" in src)
        # R packages: the check lists eulerr / microbiomeutilities, which setup_amplicon_report.sh installs —
        # the fix step must run it too, and say "not finished" while something is still missing
        rp = next((ln for ln in src.splitlines() if ln.startswith("has_todo rpkgs")), "")
        check("upgrade.sh: R step also runs setup_amplicon_report.sh", "setup_amplicon_report.sh" in rp, rp)
        check("upgrade.sh: R step fails while a checked package is still missing", "quit(status = 1)" in rp, rp)
        # Venn diagrams: venneuler OR its fallback eulerr (setup_amplicon_report.sh installs eulerr only when
        # venneuler is missing) — demanding eulerr made a machine with venneuler "missing" for ever
        check("upgrade.sh: R check takes venneuler or eulerr", src.count('venneuler') >= 4
              and '"eulerr","microbiomeutilities"' not in src, "")
        # QIIME2: there is no "qiime2-amplicon" package on conda-forge; the official environment file is used
        q2 = (ROOT / "setup_qiime2.sh").read_text()
        check("setup_qiime2.sh: official QIIME2 environment file", "data.qiime2.org/distro/amplicon/qiime2-amplicon-" in q2
              and "env create" in q2, "")
        check("setup_qiime2.sh: no conda-forge qiime2-amplicon package", '"$PKG"' not in q2)
        # "Rscript << EOF" stops with "file name is missing": Rscript needs "-" to read the script from stdin
        bad = [ln for ln in q2.splitlines() if re.match(r"\s*Rscript\b.*<<", ln) and not re.search(r"\s-\s*<<", ln)]
        check("setup_qiime2.sh: Rscript reads its here-document with '-'", not bad, bad)
        check("setup_qiime2.sh: a failed q2-picrust2 install is not reported as installed",
              'ok "PICRUSt2 installed"' not in q2)
        sys.path.insert(0, str(ROOT / "backend"))
        try:
            import qiime2_pipeline as Q2
            check("qiime2 env: newest qiime2-amplicon-* found", Q2.pick_env(["base", "qiime2-amplicon-2024.5",
                  "qiime2-amplicon-2024.10", "emu"]) == "qiime2-amplicon-2024.10")
            check("qiime2 env: an older unversioned env still used", Q2.pick_env(["qiime2-amplicon"]) == "qiime2-amplicon")
            check("qiime2 env: none → the release setup_qiime2.sh installs", Q2.pick_env(["base"]) == "qiime2-amplicon-2024.10")
        except ImportError as e:
            print(f"  skip  qiime2 env pick ({e})")
        if not sh("command -v git").stdout.strip():
            print("  skip  check mode (no git here)")
            return
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            o, home = t / "origin", t / "home"
            o.mkdir(); home.mkdir()
            g = "git -c user.email=t@t -c user.name=t"
            sh(f"git init -q -b main . && mkdir backend && echo '{{\"version\":\"9.9.9\"}}' > version.json "
               f"&& echo 'fastapi' > backend/requirements.txt && git add -A && {g} commit -qm new", cwd=o)
            sh(f"git clone -q {o} r16s-app && cd r16s-app && echo '{{\"version\":\"2.0.13\"}}' > version.json "
               f"&& {g} commit -qam old", cwd=home)
            env = dict(os.environ, HOME=str(home))
            r = sh(f"bash {up} --check --skip-wgs", env=env)
            out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
            app = home / "r16s-app"
            check("check mode: exit 0, names the version gap and the parts to install",
                  r.returncode == 0 and "2.0.13 → 9.9.9" in out and "To install" in out and "code" in out
                  and "Nothing was changed" in out, out)
            check("check mode: nothing written (no log, no venv, version.json untouched)",
                  not (app / "upgrade.log").exists() and not (app / "venv").exists()
                  and "2.0.13" in (app / "version.json").read_text())
            check("check mode: --skip-wgs leaves WGS out", "ONT WGS" not in out, out)
            r2 = sh(f"bash {up} --check --app {t}/nowhere", env=env)
            check("no program folder: says so, exit 1", r2.returncode == 1 and "no program at" in r2.stdout)
    except Exception:
        traceback.print_exc()
        FAILS.append("exception")


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
