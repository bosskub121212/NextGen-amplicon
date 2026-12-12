#!/usr/bin/env bash
# =============================================================================
#  NextGen-Amplicon — bring an existing install (any older version) up to the current release
#
#  update.sh only pulls the code, rebuilds the classic UI and adds R packages. A machine set up
#  at v2.0 also lacks Python packages, conda environments, databases and system libraries that
#  later versions use. This script checks every one of them and installs only what is missing.
#
#    bash ~/r16s-app/upgrade.sh --check     # report only: what is missing, nothing is changed
#    bash ~/r16s-app/upgrade.sh             # install what is missing (asks before it starts)
#    bash ~/r16s-app/upgrade.sh --yes       # same, no question
#
#  An old machine has no upgrade.sh yet; fetch it once:
#    curl -fsSL https://raw.githubusercontent.com/bosskub121212/NextGen-amplicon/main/upgrade.sh \
#         -o /tmp/upgrade.sh && bash /tmp/upgrade.sh --check
#
#  Leave parts out:
#    --skip-wgs        ONT WGS tools and databases (tens of GB)
#    --skip-qiime2     QIIME2 / VSEARCH environment (~4 GB)
#    --skip-popgen     population genomics tools
#    --skip-dbs        all reference databases
#    --with-readtax    also ONT WGS read-based taxonomy (Centrifuge / GOTTCHA2, 40–80 GB)
#    --app DIR         the program folder (default ~/r16s-app)
#
#  Safe: nothing existing is deleted or overwritten (an older database release stays; the current
#  one is added and registered beside it), job results and history are not touched, and a run that
#  stopped carries on when started again. Each part is done by the program's own setup script.
#  Log: <app>/upgrade.log
# =============================================================================
set -uo pipefail

GREEN='\033[0;32m'; YEL='\033[1;33m'; CYAN='\033[0;36m'; RED='\033[0;31m'; BOLD='\033[1m'; NC='\033[0m'
ok()   { echo -e "${GREEN}  ✓${NC}  $1"; }
miss() { echo -e "${RED}  ✗${NC}  $1"; }
old()  { echo -e "${YEL}  !${NC}  $1"; }
info() { echo -e "${CYAN}  ℹ${NC}  $1"; }
step() { echo -e "\n${BOLD}${CYAN}══ $1 ══${NC}"; }

APP="$HOME/r16s-app"; CHECK=0; YES=0; SKIP_WGS=0; SKIP_Q2=0; SKIP_POP=0; SKIP_DBS=0; READTAX=0; AFTER_CODE=0
ARGS=("$@")
while [[ $# -gt 0 ]]; do
  case "$1" in
    --check) CHECK=1 ;;
    --yes|-y) YES=1 ;;
    --skip-wgs) SKIP_WGS=1 ;;
    --skip-qiime2) SKIP_Q2=1 ;;
    --skip-popgen) SKIP_POP=1 ;;
    --skip-dbs) SKIP_DBS=1 ;;
    --with-readtax) READTAX=1 ;;
    --app) APP="${2:?--app needs a folder}"; shift ;;
    --after-code) AFTER_CODE=1 ;;
    -h|--help) sed -n 2,31p "$0"; exit 0 ;;
    *) echo "unknown option: $1 (see --help)"; exit 2 ;;
  esac
  shift
done
APP="${APP%/}"
[[ -d "$APP/backend" ]] || { miss "no program at $APP (give it with --app DIR; a new machine needs install.sh)"; exit 1; }
LOG="$APP/upgrade.log"
[[ $CHECK == 0 && $AFTER_CODE == 0 ]] && { echo "==== $(date '+%F %T') upgrade ${ARGS[*]:-} ====" >> "$LOG"; }
[[ $CHECK == 0 ]] && exec > >(tee -a "$LOG") 2>&1

DB="$APP/backend/databases"
DBP="$DB/db_paths.json"
TODO=()                       # parts to install, in order
add() { TODO+=("$1"); }

# ── conda ────────────────────────────────────────────────────────────────────
CONDA_BASE=""
for c in "$HOME/miniconda3" "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/anaconda3"; do
  [[ -x "$c/bin/conda" ]] && { CONDA_BASE="$c"; break; }
done
if [[ -z "$CONDA_BASE" ]] && command -v conda >/dev/null 2>&1; then CONDA_BASE="$(conda info --base 2>/dev/null)"; fi
env_has() { [[ -n "$CONDA_BASE" && -e "$CONDA_BASE/envs/$1/bin/$2" ]]; }
env_any() { [[ -n "$CONDA_BASE" ]] && ls -d "$CONDA_BASE"/envs/$1 >/dev/null 2>&1; }

dbpfx() {   # dbpfx <key> <suffix> -> the registered index PREFIX when <prefix><suffix> (or the path) exists
  [[ -f "$DBP" ]] || return 0
  python3 - "$DBP" "$1" "$2" <<'PY' 2>/dev/null
import json, os, sys
v = json.load(open(sys.argv[1])).get(sys.argv[2])
if isinstance(v, str) and v and (os.path.exists(v + sys.argv[3]) or os.path.exists(v)):
    print(v)
PY
}
dbkey() {   # dbkey <key> -> the registered path if it exists on disk, else nothing
  [[ -f "$DBP" ]] || return 0
  python3 - "$DBP" "$1" <<'PY' 2>/dev/null
import json, os, sys
v = json.load(open(sys.argv[1])).get(sys.argv[2])
if isinstance(v, str) and v and os.path.exists(v):
    print(v)
PY
}

echo ""
echo -e "${BOLD}NextGen-Amplicon — upgrade$( [[ $CHECK == 1 ]] && echo ' (check only: nothing is changed)')${NC}"
echo "  program: $APP"

# ── 1. code ──────────────────────────────────────────────────────────────────
step "1. Program code"
LOCAL_V=$(python3 -c "import json;print(json.load(open('$APP/version.json'))['version'])" 2>/dev/null || echo "?")
REMOTE_V="?"
if [[ -d "$APP/.git" ]]; then
  if git -C "$APP" fetch -q origin main 2>/dev/null; then
    REMOTE_V=$(git -C "$APP" show origin/main:version.json 2>/dev/null | python3 -c "import json,sys;print(json.load(sys.stdin)['version'])" 2>/dev/null || echo "?")
  else
    old "could not reach GitHub (git fetch) — the code step will try again"
  fi
  DIRTY=$(cd "$APP" && { git diff --name-only; git diff --cached --name-only; } | sort -u \
          | grep -vxF -e frontend/package-lock.json -e backend/Rplots.pdf -e backend/jobs_history.json || true)
  if [[ "$LOCAL_V" == "$REMOTE_V" ]]; then ok "version $LOCAL_V (current)"
  else miss "version $LOCAL_V → $REMOTE_V on GitHub"; add code; fi
  if [[ -n "$DIRTY" ]]; then
    old "files changed by hand on this machine (update.sh stops on them):"
    printf '        %s\n' $DIRTY
    info "keep them: cd $APP && git stash   ·   or drop them: cd $APP && git checkout -- <file>"
  fi
else
  miss "$APP is not a git copy — cannot update the code here (reinstall with install.sh)"
fi

# ── 2. system ────────────────────────────────────────────────────────────────
step "2. System packages"
APT_MISS=()
for pk in libpango-1.0-0 libpangoft2-1.0-0 libcairo2 pigz; do
  dpkg -s "$pk" >/dev/null 2>&1 || APT_MISS+=("$pk")
done
command -v java >/dev/null 2>&1 || APT_MISS+=(default-jdk-headless)
if [[ ${#APT_MISS[@]} -eq 0 ]]; then ok "Java, Pango / Cairo (PDF and Word reports), pigz"
else miss "missing: ${APT_MISS[*]}"; add apt; fi

# ── 3. Python (backend venv) ─────────────────────────────────────────────────
step "3. Python packages of the backend"
if [[ -x "$APP/venv/bin/python" ]]; then
  PYMISS=$("$APP/venv/bin/python" - "$APP/backend/requirements.txt" <<'PY' 2>/dev/null
import re, sys
from importlib import metadata
try:
    from packaging.requirements import Requirement
except Exception:
    from pip._vendor.packaging.requirements import Requirement
out = []
for line in open(sys.argv[1]):
    line = line.split("#", 1)[0].strip()
    if not line:
        continue
    r = Requirement(line)
    try:
        v = metadata.version(r.name)
        if r.specifier and not r.specifier.contains(v, prereleases=True):
            out.append(f"{r.name} {v} (needs {r.specifier})")
    except metadata.PackageNotFoundError:
        out.append(r.name)
print("; ".join(out))
PY
)
  if [[ $? -ne 0 ]]; then miss "could not read the venv's packages"; add pip
  elif [[ -z "$PYMISS" ]]; then ok "every package in backend/requirements.txt"
  else miss "missing / too old: $PYMISS"; add pip; fi
else
  miss "no backend venv at $APP/venv — made and filled from backend/requirements.txt"; add pip
fi

# ── 4. conda environments ────────────────────────────────────────────────────
step "4. Tools (conda environments)"
if [[ -z "$CONDA_BASE" ]]; then
  miss "conda not found — Miniforge is installed first"; add conda
else
  ok "conda at $CONDA_BASE"
fi
if env_has ngamp-amp blastn && env_has ngamp-amp fastqc && env_has ngamp-amp fastp; then
  ok "ngamp-amp — BLAST+, FastQC, fastp, Krona"
else miss "ngamp-amp — BLAST+, FastQC, fastp, Krona (12S / CytB / ITS-NCBI reports, read QC)"; add amptools; fi
if env_has emu emu; then ok "emu — ONT 16S"; else miss "emu — ONT 16S"; add emu; fi
if env_has picrust2 picrust2_pipeline.py; then ok "picrust2 — functional prediction"
else miss "picrust2 — functional prediction (16S)"; add picrust2; fi
if [[ $SKIP_Q2 == 0 ]]; then
  if env_any "qiime2-amplicon-*" || env_any "qiime2-*"; then ok "QIIME2 / VSEARCH"
  else miss "QIIME2 / VSEARCH (~4 GB, 30–60 min)"; add qiime2; fi
fi
if [[ $SKIP_POP == 0 ]]; then
  if env_has ngamp-popgen plink2 && env_has ngamp-popgen bcftools; then ok "ngamp-popgen — population genomics (SNP)"
  else miss "ngamp-popgen — population genomics (SNP)"; add popgen; fi
fi
if [[ $SKIP_WGS == 0 ]]; then
  W=()
  env_has ngamp-wgs flye || W+=(ngamp-wgs)
  env_has medaka medaka_consensus || W+=(medaka)
  env_has bakta bakta || W+=(bakta)
  env_has mobsuite mob_recon || W+=(mobsuite)
  env_has checkm2 checkm2 || W+=(checkm2)
  env_has ngamp-phylo iqtree || W+=(ngamp-phylo)
  env_has ngamp-typing cgview && env_has ngamp-typing prodigal && env_has ngamp-typing COGclassifier || W+=(ngamp-typing)
  env_has ngamp-short spades.py && env_has ngamp-short polypolish && env_has ngamp-short pypolca || W+=(ngamp-short)
  env_has ngamp-fungi compleasm && env_has ngamp-fungi augustus || W+=(ngamp-fungi)
  env_has ngamp-unicycler unicycler || W+=(ngamp-unicycler)
  env_has ngamp-quast quast.py || W+=(ngamp-quast)
  if [[ ${#W[@]} -eq 0 ]]; then ok "WGS — Flye, Medaka, SPAdes, Polypolish / Pypolca, Bakta, MOB-suite, CheckM2, phylogeny, core-gene tree / COG / CGView"
  else miss "ONT WGS — missing: ${W[*]}"; add wgstools; fi
fi

# ── 5. R packages ────────────────────────────────────────────────────────────
step "5. R packages"
if command -v Rscript >/dev/null 2>&1; then
  RMISS=$(Rscript -e 'p <- c("dada2","phyloseq","vegan","lulu","microbiomeutilities");
                      m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)];
                      if (!any(vapply(c("venneuler","eulerr"), requireNamespace, logical(1), quietly = TRUE)))
                        m <- c(m, "venneuler/eulerr"); cat(m)' 2>/dev/null)
  if [[ -z "$RMISS" ]]; then ok "DADA2, phyloseq, vegan, LULU, report packages"
  else miss "missing: $RMISS"; add rpkgs; fi
  info "the code step also runs install_packages.R, which adds any other package a newer version needs"
else
  miss "R not found (install.sh installs it)"
fi

# ── 6. databases ─────────────────────────────────────────────────────────────
if [[ $SKIP_DBS == 0 ]]; then
  step "6. Reference databases"
  AMP_MISS=(); AMP_OLD=()
  chk() {   # chk <key> <label> [current file name]
    local p; p=$(dbkey "$1")
    if [[ -z "$p" ]]; then AMP_MISS+=("$2")
    elif [[ -n "${3:-}" && "$(basename "$p")" != "$3" ]]; then AMP_OLD+=("$2 (in use now: $(basename "$p"))")
    fi
  }
  chk SILVA_16S "SILVA 144" silva_nr99_v144_toGenus_trainset.fa.gz
  chk SILVA_138_2 "SILVA 138.2"
  chk GTDB_16S "GTDB R232"
  chk UNITE_ITS2 "UNITE fungi"
  chk UNITE_ALL_EUK "UNITE all eukaryotes"
  chk PR2_18S "PR2 5.1.1" pr2_version_5.1.1_SSU_dada2.fasta.gz
  chk NemaBase_18S "18S-NemaBase"
  chk MIDORI2_COX1 "MIDORI2 COI" MIDORI2_UNIQ_NUC_GB273_CO1_DADA2.fasta.gz
  chk MIDORI2_12S "MIDORI2 12S" MIDORI2_UNIQ_NUC_GB273_srRNA_DADA2.fasta.gz
  chk FISHMITO_CYTB "fish mito CytB (BLAST)"
  chk FISHMITO_12S "fish mito 12S (BLAST)"
  chk Tax4Fun2_ref "Tax4Fun2"
  if [[ ${#AMP_MISS[@]} -eq 0 && ${#AMP_OLD[@]} -eq 0 ]]; then ok "amplicon databases (SILVA, UNITE, PR2, NemaBase, MIDORI2, GTDB, fish mito, Tax4Fun2)"
  else
    [[ ${#AMP_MISS[@]} -gt 0 ]] && miss "missing: $(IFS=,; echo "${AMP_MISS[*]}" | sed 's/,/, /g')"
    [[ ${#AMP_OLD[@]} -gt 0 ]] && old "older release registered — the current one is added beside it: $(IFS=,; echo "${AMP_OLD[*]}" | sed 's/,/, /g')"
    add ampdbs
  fi
  EMU=$(dbkey emu_db_mar2026)
  if [[ -n "$EMU" && -s "$EMU/taxonomy.tsv" && -s "$EMU/species_taxid.fasta" ]]; then ok "Emu database (rrnDB v5.10 + NCBI March 2026)"
  else miss "Emu database emu_db_mar2026 (ONT 16S)"; add emudb; fi
  if [[ $SKIP_WGS == 0 ]]; then
    WM=()
    for k in gtdb_sourmash gtdb_lineages bakta_db checkm2_db ncbi_16s_type; do [[ -n "$(dbkey $k)" ]] || WM+=("$k"); done
    [[ -s "$(dirname "$DBP")/wgs/busco/bacteria_odb10/bacteria_odb10.hmm" ]] || WM+=("busco_bacteria_odb10")
    ls "$(dirname "$DBP")"/wgs/its_refseq/ITS_RefSeq_Fungi.n* >/dev/null 2>&1 || WM+=("its_refseq")
    if [[ ${#WM[@]} -eq 0 ]]; then ok "ONT WGS databases (GTDB, Bakta, CheckM2, NCBI 16S type)"
    else miss "ONT WGS databases — missing: ${WM[*]}"; add wgsdbs; fi
    if [[ $READTAX == 1 ]]; then
      if [[ -n "$(dbpfx readtax_centrifuge .1.cfr)" || -n "$(dbpfx readtax_centrifuge .1.cf)" || -n "$(dbpfx readtax_gottcha2 .tax.tsv)" ]]; then ok "read-based taxonomy databases"
      else miss "read-based taxonomy (Centrifuge / GOTTCHA2, 40–80 GB)"; add readtax; fi
    fi
  fi
fi

# ── disk ─────────────────────────────────────────────────────────────────────
step "Disk"
FREE_GB=$(df -BG --output=avail "$APP" 2>/dev/null | tail -1 | tr -dc 0-9)
info "free on the drive of $APP: ${FREE_GB:-?} GB"
NEED=0
for t in "${TODO[@]}"; do
  case "$t" in ampdbs) NEED=$((NEED+12));; wgsdbs) NEED=$((NEED+12));; wgstools) NEED=$((NEED+8));;
               qiime2) NEED=$((NEED+5));; readtax) NEED=$((NEED+80));; emudb) NEED=$((NEED+1));;
               *) NEED=$((NEED+1));; esac
done
[[ ${#TODO[@]} -gt 0 ]] && info "the missing parts need roughly ${NEED} GB (estimate)"
if [[ -n "$FREE_GB" && ${#TODO[@]} -gt 0 && $FREE_GB -lt $((NEED+20)) ]]; then
  old "less than ${NEED} GB + 20 GB spare is free — free space first, or leave parts out (--skip-wgs, --skip-qiime2)"
fi

# ── summary / check mode ─────────────────────────────────────────────────────
echo ""
if [[ ${#TODO[@]} -eq 0 ]]; then
  ok "${BOLD}Everything is in place${NC} — nothing to do."
  exit 0
fi
echo -e "${BOLD}To install (${#TODO[@]} part$( [[ ${#TODO[@]} -gt 1 ]] && echo s)):${NC} ${TODO[*]}"
if [[ $CHECK == 1 ]]; then
  echo ""
  echo "  Nothing was changed. To install them:"
  echo "    bash $APP/upgrade.sh$( [[ $SKIP_WGS == 1 ]] && echo ' --skip-wgs')$( [[ $SKIP_Q2 == 1 ]] && echo ' --skip-qiime2')$( [[ $SKIP_POP == 1 ]] && echo ' --skip-popgen')$( [[ $SKIP_DBS == 1 ]] && echo ' --skip-dbs')$( [[ $READTAX == 1 ]] && echo ' --with-readtax')"
  echo "  (or bash /tmp/upgrade.sh … if this copy came from GitHub — the code step brings upgrade.sh into the program folder)"
  exit 0
fi

if pgrep -f "[u]vicorn.*main:app" >/dev/null 2>&1; then
  old "the backend is running — jobs that run now are not stopped, but restart the backend after the upgrade"
fi
if [[ $YES == 0 ]]; then
  read -r -p "  Install these now? It can take hours (downloads). [y/N] " a
  [[ "$a" =~ ^[Yy] ]] || { echo "  Stopped. Nothing was changed."; exit 0; }
fi
# one password prompt now instead of one in the middle of a long download
if printf '%s\n' "${TODO[@]}" | grep -qxE 'apt|rpkgs|qiime2'; then sudo -v || { miss "sudo needed for system packages"; exit 1; }; fi

FAILED=()
run() {   # run <part> <command...>
  local part="$1"; shift
  step "install: $part"
  if "$@"; then ok "$part done"; else miss "$part did not finish (see $LOG) — run upgrade.sh again to carry on"; FAILED+=("$part"); fi
}
has_todo() { printf '%s\n' "${TODO[@]}" | grep -qxF "$1"; }

if has_todo code; then
  run code bash "$APP/update.sh"
  # the code just pulled may carry a newer upgrade.sh: carry on with that one
  if [[ $AFTER_CODE == 0 && -f "$APP/upgrade.sh" ]] && ! cmp -s "$0" "$APP/upgrade.sh"; then
    info "continuing with the upgrade.sh that came with the new code"
    exec bash "$APP/upgrade.sh" --yes --after-code "${ARGS[@]}"
  fi
fi
has_todo apt && run "system packages" bash -c "sudo apt-get update -qq && sudo apt-get install -y -qq ${APT_MISS[*]} \
  && { command -v R >/dev/null && sudo R CMD javareconf >/dev/null 2>&1 || true; }"
has_todo pip && run "python packages" bash -c "{ [[ -x '$APP/venv/bin/python' ]] || python3 -m venv '$APP/venv'; } \
  && '$APP/venv/bin/pip' install -q -r '$APP/backend/requirements.txt'"
if has_todo conda; then
  run conda bash -c 'curl -fsSL https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh -o /tmp/miniforge.sh \
    && bash /tmp/miniforge.sh -b -u -p "$HOME/miniconda3" && rm -f /tmp/miniforge.sh && "$HOME/miniconda3/bin/conda" init bash >/dev/null'
  CONDA_BASE="$HOME/miniconda3"
fi
export PATH="$CONDA_BASE/bin:$PATH"
SOLVER="$CONDA_BASE/bin/conda"; [[ -x "$CONDA_BASE/bin/mamba" ]] && SOLVER="$CONDA_BASE/bin/mamba"
has_todo amptools && run "ngamp-amp (BLAST, FastQC, fastp, Krona)" bash "$APP/setup_amplicon_report.sh"
has_todo rpkgs && run "R packages" bash -c "bash '$APP/install_extensions.sh'; bash '$APP/install_lulu.sh'; Rscript '$APP/backend/r_scripts/install_packages.R'; bash '$APP/setup_amplicon_report.sh'; Rscript -e 'p <- c(\"dada2\",\"phyloseq\",\"vegan\",\"lulu\",\"microbiomeutilities\"); m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]; if (!any(vapply(c(\"venneuler\",\"eulerr\"), requireNamespace, logical(1), quietly = TRUE))) m <- c(m, \"venneuler/eulerr\"); if (length(m)) { cat(\"still missing:\", m, \"\\n\"); quit(status = 1) }'"
has_todo emu && run "emu" "$SOLVER" create -y -n emu -c conda-forge -c bioconda python=3.11 emu=3.4.5 "pandas<2.2" "numpy<2" minimap2
has_todo picrust2 && run "picrust2" "$SOLVER" create -y -n picrust2 -c bioconda -c conda-forge picrust2
has_todo qiime2 && run "QIIME2" bash "$APP/setup_qiime2.sh"
has_todo popgen && run "population genomics" bash "$APP/setup_popgen.sh"
has_todo wgstools && run "ONT WGS tools" bash "$APP/setup_wgs.sh" --tools-only
has_todo ampdbs && run "amplicon databases" bash "$APP/download_databases.sh" --silva138 --gtdb --unite-euk --fishmito
if has_todo emudb; then
  fetch_md5() {   # fetch_md5 <url> <out> <md5>
    [[ -s "$2" ]] && [[ "$(md5sum "$2" | cut -d' ' -f1)" == "$3" ]] && return 0
    curl -fL --retry 3 -o "$2.part" "$1" && [[ "$(md5sum "$2.part" | cut -d' ' -f1)" == "$3" ]] && mv "$2.part" "$2"
  }
  emu_db() {
    local d="$DB/emu_db_mar2026"; mkdir -p "$d"
    fetch_md5 https://osf.io/download/thxve/ "$d/taxonomy.tsv" 6f38e42f7012571a13a5f9ecaca10966 \
      && fetch_md5 https://osf.io/download/ahksz/ "$d/species_taxid.fasta" e06ceeff3126304a4e43e71167bd9282 \
      && python3 - "$DBP" "$d" <<'PY'
import json, pathlib, sys
p = pathlib.Path(sys.argv[1]); d = json.loads(p.read_text()) if p.exists() else {}
d["emu_db_mar2026"] = sys.argv[2]; p.write_text(json.dumps(d, indent=2)); print("db_paths.json: emu_db_mar2026 =", sys.argv[2])
PY
  }
  run "Emu database" emu_db
fi
has_todo wgsdbs && run "ONT WGS databases" bash "$APP/setup_wgs.sh" --dbs-only
has_todo readtax && run "read-based taxonomy" bash "$APP/setup_wgs.sh" --readtax

echo ""
if [[ ${#FAILED[@]} -eq 0 ]]; then
  ok "${BOLD}Upgrade finished.${NC} Check again any time:  bash $APP/upgrade.sh --check"
else
  miss "${BOLD}Not finished:${NC} ${FAILED[*]} — run  bash $APP/upgrade.sh  again to carry on (details in $LOG)"
fi
echo ""
echo "  Restart the backend so it runs the new version (when no job is running):"
echo "    pkill -f \"uvicorn.*main:app\"; bash $APP/start.sh"
[[ ${#FAILED[@]} -eq 0 ]]
