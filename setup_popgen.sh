#!/usr/bin/env bash
# =============================================================================
#  NextGen-Amplicon — Population genomics (SNP) tools                (v2.48.0)
#
#  Run once on the analysis machine (WSL):
#    bash ~/r16s-app/setup_popgen.sh
#    bash ~/r16s-app/setup_popgen.sh --reference GCF_000240135.3   # also download + index a reference now
#    bash ~/r16s-app/setup_popgen.sh --reference /mnt/d/refs/genome.fasta
#
#  Conda environment ngamp-popgen (python 3.11), everything the pipeline calls:
#    fastp bwa-mem2 bwa samtools bcftools htslib plink2 admixture structure
#    iqtree vcftools gatk4 ncbi-datasets-cli numpy
#
#  References: backend/databases/popgen_refs/<name>/genome.fa (+ .fai, bwa index, .dict, genes.gff3).
#  An accession typed in the console is downloaded there at the start of its first run; --reference
#  does it ahead of time so the first run starts mapping straight away. Nothing goes in db_paths.json.
#
#  Safe to re-run: a complete environment is left alone; an incomplete one is rebuilt.
# =============================================================================
set -uo pipefail

GREEN='\033[0;32m'; YEL='\033[1;33m'; CYAN='\033[0;36m'; RED='\033[0;31m'
BOLD='\033[1m'; NC='\033[0m'
ok()   { echo -e "${GREEN}  ✓${NC}  $1"; }
info() { echo -e "${CYAN}  ℹ${NC}  $1"; }
warn() { echo -e "${YEL}  !${NC}  $1"; }
fail() { echo -e "${RED}  ✗${NC}  $1"; }
step() { echo -e "\n${BOLD}${CYAN}══ $1 ══${NC}"; }

APP="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REFS="$APP/backend/databases/popgen_refs"
ENV=ngamp-popgen
REFERENCE=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --reference) REFERENCE="${2:-}"; shift 2 ;;
    -h|--help)   sed -n 2,19p "$0"; exit 0 ;;
    *) fail "unknown option $1"; exit 2 ;;
  esac
done

# ── conda / mamba ─────────────────────────────────────────────────────────────
step "conda"
CONDA_BASE=""
for c in "$HOME/miniconda3" "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/anaconda3"; do
  [[ -x "$c/bin/conda" ]] && { CONDA_BASE="$c"; break; }
done
if [[ -z "$CONDA_BASE" ]] && command -v conda >/dev/null; then
  CONDA_BASE="$(conda info --base)"
fi
[[ -z "$CONDA_BASE" ]] && { fail "conda not found — install Miniconda3 / Miniforge first (install.sh)"; exit 1; }
source "$CONDA_BASE/etc/profile.d/conda.sh"
SOLVER=("$CONDA_BASE/bin/conda")
[[ -x "$CONDA_BASE/bin/mamba" ]] && SOLVER=("$CONDA_BASE/bin/mamba")
ok "conda base $CONDA_BASE (solver: ${SOLVER[0]##*/})"
CH=(-c conda-forge -c bioconda --override-channels)
BIN="$CONDA_BASE/envs/$ENV/bin"

# binary each package must leave behind (package → command)
NEED=(fastp bwa-mem2 bwa samtools bcftools bgzip plink2 admixture structure iqtree3 vcftools gatk datasets)
complete() {
  local m=0
  for b in "${NEED[@]}"; do
    if [[ "$b" == iqtree3 ]]; then
      [[ -x "$BIN/iqtree3" || -x "$BIN/iqtree2" || -x "$BIN/iqtree" ]] || { m=1; echo "    missing: iqtree"; }
    else
      [[ -x "$BIN/$b" ]] || { m=1; echo "    missing: $b"; }
    fi
  done
  [[ -x "$BIN/python" ]] && "$BIN/python" -c "import numpy" 2>/dev/null || { m=1; echo "    missing: numpy"; }
  return $m
}

# ── environment ───────────────────────────────────────────────────────────────
step "environment $ENV"
if [[ -d "$CONDA_BASE/envs/$ENV" ]] && complete >/dev/null; then
  ok "$ENV already complete"
else
  if [[ -d "$CONDA_BASE/envs/$ENV" ]]; then
    warn "$ENV is incomplete:"; complete
    info "installing the missing packages into $ENV"
    "${SOLVER[@]}" install -y -n "$ENV" "${CH[@]}" fastp bwa-mem2 bwa samtools bcftools htslib plink2 \
      admixture structure iqtree vcftools gatk4 ncbi-datasets-cli numpy || fail "install into $ENV failed"
  else
    info "creating $ENV (one time, a few minutes)"
    "${SOLVER[@]}" create -y -n "$ENV" "${CH[@]}" python=3.11 fastp bwa-mem2 bwa samtools bcftools htslib \
      plink2 admixture structure iqtree vcftools gatk4 ncbi-datasets-cli numpy || { fail "create $ENV failed"; exit 1; }
  fi
fi

# ── check ─────────────────────────────────────────────────────────────────────
step "check"
FAILED=0
if complete; then ok "every tool present"; else FAILED=1; fi
v() { local o; o=$("$@" 2>&1 | grep -Eo '[0-9]+\.[0-9]+(\.[0-9]+)?' | head -1); echo "${o:-?}"; }
[[ -x "$BIN/fastp" ]]     && info "fastp     $(v "$BIN/fastp" --version)"
[[ -x "$BIN/bwa-mem2" ]]  && info "bwa-mem2  $(v "$BIN/bwa-mem2" version)"
[[ -x "$BIN/samtools" ]]  && info "samtools  $(v "$BIN/samtools" --version)"
[[ -x "$BIN/bcftools" ]]  && info "bcftools  $(v "$BIN/bcftools" --version)"
[[ -x "$BIN/plink2" ]]    && info "plink2    $(v "$BIN/plink2" --version)"
[[ -x "$BIN/gatk" ]]      && info "gatk      $(v "$BIN/gatk" --version)"
for i in iqtree3 iqtree2 iqtree; do [[ -x "$BIN/$i" ]] && { info "iqtree    $(v "$BIN/$i" --version)"; break; }; done
mkdir -p "$REFS" && ok "references folder $REFS"
command -v python3 >/dev/null && python3 -c "import sys; sys.path.insert(0, '$APP/backend'); import popgen_pipeline" 2>/dev/null \
  && ok "popgen_pipeline.py imports with the app's python" || warn "popgen_pipeline.py did not import with python3 — check the backend env"

# ── optional: a reference now ────────────────────────────────────────────────
if [[ -n "$REFERENCE" ]]; then
  step "reference $REFERENCE"
  REF="$REFERENCE"
  if [[ "$REF" =~ ^[A-Za-z]:[\\/] ]]; then          # Windows path → WSL path
    d=$(echo "${REF:0:1}" | tr 'A-Z' 'a-z'); REF="/mnt/$d/$(echo "${REF:3}" | tr '\\' '/')"
  fi
  NGAMP_POPGEN_BIN="$BIN" "$BIN/python" "$APP/backend/popgen_pipeline.py" --prepare_only \
    --reference "$REF" --refs_dir "$REFS" && ok "reference ready — pick it in the console" || { fail "reference failed"; FAILED=1; }
fi

echo
[[ $FAILED -eq 0 ]] && ok "Population genomics ready (restart the backend if it was running)" \
                    || fail "some parts are missing — see above"
exit $FAILED
