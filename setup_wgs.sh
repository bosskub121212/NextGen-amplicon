#!/usr/bin/env bash
# =============================================================================
#  NextGen-Amplicon — ONT-WGS (bacterial isolate genomes) tools + databases
#
#  Run once on the analysis machine (WSL):
#    bash ~/r16s-app/setup_wgs.sh                 # everything (≈ 15 GB download)
#    bash ~/r16s-app/setup_wgs.sh --tools-only    # conda environments only
#    bash ~/r16s-app/setup_wgs.sh --dbs-only      # databases only
#    bash ~/r16s-app/setup_wgs.sh --gtdb-small    # 0.4 GB GTDB sketch instead of 3.6 GB
#    bash ~/r16s-app/setup_wgs.sh --prokka         # + Prokka annotation (the option EDGE uses)
#    bash ~/r16s-app/setup_wgs.sh --skip-bakta --skip-checkm2 --skip-mobsuite
#
#  Read-based taxonomy (separate, run once; databases are large → put them on a big drive):
#    bash ~/r16s-app/setup_wgs.sh --readtax --db-dir /mnt/e/ngamp-db/readtax
#      env ngamp-readtax: kraken2 bracken centrifuger gottcha2 sylph minimap2 samtools
#      Kraken2   only when db_paths.json already has a kraken2_db (nothing downloaded here:
#                setup_shotgun.sh installs the index)
#      Centrifuger  cfr_hpv+gbsarscov2 (RefSeq prokaryotes + human + viruses, 2023-10)  42 GB,
#                   needs ≥ 60 GB RAM in WSL; with less RAM: Centrifuge p+h+v (2016)    8 GB
#                   (force with --centrifuge-old / --centrifuger)
#      GOTTCHA2  RefSeq-GTDB multi-domain+ "fast" bundle (fast-profile mode)            32 GB
#    bash ~/r16s-app/setup_wgs.sh --sero       # Salmonella serovar: SISTR + SeqSero2 (v2.81)
#    bash ~/r16s-app/setup_wgs.sh --status     # install nothing: what this computer already has
#    bash ~/r16s-app/setup_wgs.sh --colistin   # PROVEAN + SIFT4G + ISEScan for the colistin step (v2.82)
#    Before each download the free space on the target is checked; a download that would
#    leave less than 20 GB free is refused.  --no-centrifuge / --no-gottcha skip one.
#
#  Safe to re-run: environments and databases that are already in place are
#  left alone, so a run that stopped half-way just carries on.
#
#  Conda environments (kept apart because their dependencies do not mix):
#    ngamp-wgs flye seqkit barrnap sourmash skani mlst abricate
#              ncbi-amrfinderplus vsearch filtlong minimap2 samtools
#              (its own env, python 3.11: adding these to a hand-made env
#               pinned to python 3.13 left the solver running all night)
#    medaka    medaka                (polishing)
#    bakta     bakta                 (annotation)
#    ngamp-prokka prokka             (annotation, optional: --prokka; what EDGE uses)
#    mobsuite  mob_suite             (plasmid reconstruction)
#    checkm2   checkm2               (completeness / contamination)
#    ngamp-phylo blast mummer mafft iqtree fastme minimap2 samtools
#              (type strains: ANIb / ANIm, 16S + genome trees, reference mapping)
#    ngamp-short fastp spades bwa polypolish pypolca
#              (Illumina reads: QC / trimming, SPAdes assembly of short-read-only samples,
#               short-read polishing of hybrid long + short assemblies)
#    ngamp-unicycler unicycler      (second assembler: Illumina-only / hybrid bacteria, v2.58)
#    ngamp-quast quast              (assembly QC report on every sample, v2.58)
#    ngamp-fungi compleasm augustus
#              (fungal isolates: BUSCO completeness, gene prediction)
#    ngamp-typing prodigal hmmer cgview cogclassifier
#              (core-gene tree after autoMLST, COG categories, CGView genome maps — own env: cgview
#               brings Java and BioPerl, which must not disturb ngamp-phylo)
#    ngamp-sero  sistr_cmd            (Salmonella serovar, v2.81 — created by --sero; SISTR
#               brings its own cgMLST database, ~1 GB in the env)
#    ngamp-seqsero seqsero2           (the serovar cross-check; its own env because the bioconda
#               recipe pins biopython 1.73, which no current python can be given)
#    ngamp-provean provean sift4g blast cd-hit   (colistin substitution scores, v2.82 — --colistin)
#    ngamp-isescan isescan            (the IS family inside a disrupted mgrB, v2.82 — --colistin)
#
#  Databases → ~/r16s-app/backend/databases/wgs/, registered in db_paths.json:
#    gtdb_sourmash   GTDB rs226 species representatives, sourmash k=31   3.6 GB
#    gtdb_lineages   GTDB rs226 lineages                                   4 MB
#    bakta_db        Bakta light database                              ≈ 1.5 GB
#    checkm2_db      CheckM2 DIAMOND database                          ≈ 3 GB
#    ncbi_16s_type   NCBI RefSeq 16S, type material only                   8 MB
#    busco/bacteria_odb10  124 single-copy marker HMMs (core-gene tree)     6 MB
#    cog/            COG profiles of NCBI CDD for COGclassifier               ≈ 600 MB
#    its_refseq/     NCBI ITS RefSeq (fungal type / reference material) BLAST db  ≈ 60 MB
#    busco_lineages/ BUSCO fungi set for compleasm (other lineages on first use) ≈ 0.3 GB
#                    (Bakta's light database carries no COG; the full one is ≈ 70 GB)
#    (type-strain genomes are downloaded per genus at run time and cached in
#     ~/.ngamp_wgs_refs)
#    (AMRFinderPlus, MOB-suite and abricate/VFDB keep their own databases
#     inside their environments: amrfinder -u, mob_init)
# =============================================================================
set -uo pipefail

GREEN='\033[0;32m'; YEL='\033[1;33m'; CYAN='\033[0;36m'; RED='\033[0;31m'
BOLD='\033[1m'; NC='\033[0m'
ok()   { echo -e "${GREEN}  ✓${NC}  $1"; }
info() { echo -e "${CYAN}  ℹ${NC}  $1"; }
warn() { echo -e "${YEL}  !${NC}  $1"; }
fail() { echo -e "${RED}  ✗${NC}  $1"; }
step() { echo -e "\n${BOLD}${CYAN}══ $1 ══${NC}"; }

DO_TOOLS=1; DO_DBS=1; GTDB_SMALL=0; NO_GTDB=0
SKIP_BAKTA=0; SKIP_CHECKM2=0; SKIP_MOB=0; PROKKA=0; SERO=0; PROVEAN=0
READTAX=0; RT_DIR=""; CF_MODE=auto; NO_CF=0; NO_G2=0; KEEP_FREE_GB=20
ARGS=("$@")
for ((i = 0; i < ${#ARGS[@]}; i++)); do
  a="${ARGS[$i]}"
  case "$a" in
    --readtax)       READTAX=1; DO_TOOLS=0; DO_DBS=0 ;;
    --db-dir)        i=$((i + 1)); RT_DIR="${ARGS[$i]:-}" ;;
    --db-dir=*)      RT_DIR="${a#--db-dir=}" ;;
    --centrifuge-old) CF_MODE=old ;;
    --centrifuger)   CF_MODE=new ;;
    --no-centrifuge) NO_CF=1 ;;
    --no-gottcha)    NO_G2=1 ;;
    --tools-only)    DO_DBS=0 ;;
    --dbs-only)      DO_TOOLS=0 ;;
    --gtdb-small)    GTDB_SMALL=1 ;;
    --no-gtdb)       NO_GTDB=1 ;;
    --prokka)        PROKKA=1 ;;
    --sero)          SERO=1; DO_TOOLS=0; DO_DBS=0 ;;
    --status)        DO_TOOLS=0; DO_DBS=0 ;;
    --provean|--colistin) PROVEAN=1; DO_TOOLS=0; DO_DBS=0 ;;
    --skip-bakta)    SKIP_BAKTA=1 ;;
    --skip-checkm2)  SKIP_CHECKM2=1 ;;
    --skip-mobsuite) SKIP_MOB=1 ;;
    -h|--help) sed -n 2,42p "$0"; exit 0 ;;
    *) warn "unknown option $a" ;;
  esac
done

APP_DIR="$HOME/r16s-app"
DB_DIR="$APP_DIR/backend/databases"
WGS_DB="$DB_DIR/wgs"
DBP="$DB_DIR/db_paths.json"
mkdir -p "$WGS_DB"

# ── conda / mamba ─────────────────────────────────────────────────────────────
step "conda"
CONDA_BASE=""
for c in "$HOME/miniconda3" "$HOME/anaconda3" "$HOME/miniforge3" "$HOME/mambaforge"; do
  [[ -x "$c/bin/conda" ]] && { CONDA_BASE="$c"; break; }
done
if [[ -z "$CONDA_BASE" ]] && command -v conda >/dev/null; then
  CONDA_BASE="$(conda info --base)"
fi
[[ -z "$CONDA_BASE" ]] && { fail "conda not found — install Miniconda3 first (install.sh)"; exit 1; }
# shellcheck disable=SC1091
source "$CONDA_BASE/etc/profile.d/conda.sh"
SOLVER=(conda)
[[ -x "$CONDA_BASE/bin/mamba" ]] && SOLVER=("$CONDA_BASE/bin/mamba")
ok "conda base $CONDA_BASE (solver: ${SOLVER[0]##*/})"
CH=(-c conda-forge -c bioconda --override-channels --strict-channel-priority)
WENV="ngamp-wgs"

env_bin() { echo "$CONDA_BASE/envs/$1/bin/$2"; }
has()     { [[ -x "$(env_bin "$1" "$2")" ]]; }

ensure_env() {   # ensure_env <env> <probe-binary> <packages...>
  local env="$1" probe="$2"; shift 2
  if has "$env" "$probe"; then
    ok "$env: $probe present"
    return 0
  fi
  if [[ -d "$CONDA_BASE/envs/$env" ]]; then
    info "$env exists — adding: $*"
    "${SOLVER[@]}" install -y -n "$env" "${CH[@]}" "$@" || { fail "install into $env failed"; return 1; }
  else
    info "creating $env: $*"
    "${SOLVER[@]}" create -y -n "$env" "${CH[@]}" "$@" || { fail "create $env failed"; return 1; }
  fi
  has "$env" "$probe" && ok "$env ready" || { fail "$env: $probe still missing"; return 1; }
}

if [[ $DO_TOOLS == 1 ]]; then
  step "Conda environments"
  # One fresh environment for the light tools. Never installed INTO an
  # existing env: an env made by hand (e.g. "wgs" with flye/seqkit on python
  # 3.13) pins versions the Perl tools (mlst, abricate) cannot meet, and the
  # solver then searches for hours instead of failing.
  WGS_PKGS=(python=3.11 flye seqkit barrnap sourmash skani mlst abricate
            ncbi-amrfinderplus vsearch filtlong minimap2 samtools)
  PROBES=(flye seqkit barrnap sourmash skani mlst abricate amrfinder vsearch
          filtlong minimap2 samtools)
  MISSING=0
  for b in "${PROBES[@]}"; do has "$WENV" "$b" || MISSING=1; done
  if [[ $MISSING == 0 ]]; then
    ok "$WENV: all tools present"
  else
    [[ -d "$CONDA_BASE/envs/$WENV" ]] && { info "rebuilding incomplete $WENV"; \
      "${SOLVER[@]}" env remove -y -n "$WENV" >/dev/null 2>&1 || true; }
    info "creating $WENV (a few minutes)"
    "${SOLVER[@]}" create -y -n "$WENV" "${CH[@]}" "${WGS_PKGS[@]}" || fail "$WENV create failed"
    for b in "${PROBES[@]}"; do has "$WENV" "$b" || fail "$WENV: $b missing"; done
  fi
  ensure_env medaka medaka_consensus "medaka>=2.0"
  # type strains / trees / mapping — own env, created fresh (never added to ngamp-wgs)
  PHY_PROBES=(blastn makeblastdb nucmer delta-filter mafft iqtree fastme minimap2 samtools)
  PMISS=0
  for b in "${PHY_PROBES[@]}"; do has ngamp-phylo "$b" || PMISS=1; done
  if [[ $PMISS == 0 ]]; then
    ok "ngamp-phylo: all tools present"
  else
    [[ -d "$CONDA_BASE/envs/ngamp-phylo" ]] && { info "rebuilding incomplete ngamp-phylo"; \
      "${SOLVER[@]}" env remove -y -n ngamp-phylo >/dev/null 2>&1 || true; }
    info "creating ngamp-phylo (a few minutes)"
    "${SOLVER[@]}" create -y -n ngamp-phylo "${CH[@]}" python=3.12 blast mummer mafft \
      iqtree fastme minimap2 samtools || fail "ngamp-phylo create failed"
    for b in "${PHY_PROBES[@]}"; do has ngamp-phylo "$b" || fail "ngamp-phylo: $b missing"; done
  fi
  # Illumina / hybrid — own env; a failure here only stops short-read and hybrid samples
  SR_PROBES=(fastp spades.py bwa polypolish pypolca)
  SMISS=0
  for b in "${SR_PROBES[@]}"; do has ngamp-short "$b" || SMISS=1; done
  if [[ $SMISS == 0 ]]; then
    ok "ngamp-short: all tools present"
  else
    [[ -d "$CONDA_BASE/envs/ngamp-short" ]] && { info "rebuilding incomplete ngamp-short"; \
      "${SOLVER[@]}" env remove -y -n ngamp-short >/dev/null 2>&1 || true; }
    info "creating ngamp-short (fastp, SPAdes, bwa, Polypolish, Pypolca — a few minutes)"
    "${SOLVER[@]}" create -y -n ngamp-short "${CH[@]}" python=3.11 fastp spades bwa polypolish pypolca \
      || warn "ngamp-short create failed — Illumina-only and hybrid samples cannot run (Nanopore / PacBio / assemblies still can)"
  fi
  # Unicycler and QUAST (v2.58) — own envs; a failure only removes the Unicycler option / the QUAST table
  for pair in "ngamp-unicycler:unicycler:unicycler" "ngamp-quast:quast:quast.py"; do
    e=${pair%%:*}; rest=${pair#*:}; pkg=${rest%%:*}; probe=${rest#*:}
    if has "$e" "$probe"; then
      ok "$e: $probe present"
    else
      [[ -d "$CONDA_BASE/envs/$e" ]] && { info "rebuilding incomplete $e"; \
        "${SOLVER[@]}" env remove -y -n "$e" >/dev/null 2>&1 || true; }
      info "creating $e ($pkg — a few minutes)"
      if [[ "$e" == ngamp-unicycler ]]; then
        "${SOLVER[@]}" create -y -n ngamp-unicycler "${CH[@]}" unicycler \
          || warn "ngamp-unicycler create failed — the Unicycler assembler option will be refused"
      else
        "${SOLVER[@]}" create -y -n ngamp-quast "${CH[@]}" "quast>=5.2" python=3.11 \
          || warn "ngamp-quast create failed — reports keep the app's own assembly statistics"
      fi
    fi
  done
  # Prokka (v2.73, optional: --prokka) — own env, its Perl dependencies do not mix with the rest
  if [[ $PROKKA == 1 ]]; then
    if has ngamp-prokka prokka; then
      ok "ngamp-prokka: prokka present"
    else
      [[ -d "$CONDA_BASE/envs/ngamp-prokka" ]] && { info "rebuilding incomplete ngamp-prokka"; \
        "${SOLVER[@]}" env remove -y -n ngamp-prokka >/dev/null 2>&1 || true; }
      info "creating ngamp-prokka (prokka — a few minutes)"
      "${SOLVER[@]}" create -y -n ngamp-prokka "${CH[@]}" prokka \
        || warn "ngamp-prokka create failed — the Prokka annotation option will fall back to Bakta"
      has ngamp-prokka prokka && ok "ngamp-prokka ready"
    fi
  else
    has ngamp-prokka prokka && ok "ngamp-prokka: prokka present" \
      || info "Prokka: not installed (Bakta is used; add it with setup_wgs.sh --prokka)"
  fi
  # fungal isolates — own env; a failure here only skips BUSCO / gene prediction for fungi
  FG_PROBES=(compleasm augustus)
  FMISS=0
  for b in "${FG_PROBES[@]}"; do has ngamp-fungi "$b" || FMISS=1; done
  if [[ $FMISS == 0 ]]; then
    ok "ngamp-fungi: all tools present"
  else
    [[ -d "$CONDA_BASE/envs/ngamp-fungi" ]] && { info "rebuilding incomplete ngamp-fungi"; \
      "${SOLVER[@]}" env remove -y -n ngamp-fungi >/dev/null 2>&1 || true; }
    info "creating ngamp-fungi (compleasm, AUGUSTUS — a few minutes)"
    "${SOLVER[@]}" create -y -n ngamp-fungi "${CH[@]}" python=3.11 compleasm augustus \
      || warn "ngamp-fungi create failed — fungal isolates run without BUSCO / gene prediction"
  fi
  # core-gene tree + genome maps — own env; a failure here only skips those two steps
  TYP_PROBES=(prodigal hmmsearch cgview COGclassifier)
  TMISS=0
  for b in "${TYP_PROBES[@]}"; do has ngamp-typing "$b" || TMISS=1; done
  if [[ $TMISS == 0 ]]; then
    ok "ngamp-typing: all tools present"
  else
    [[ -d "$CONDA_BASE/envs/ngamp-typing" ]] && { info "rebuilding incomplete ngamp-typing"; \
      "${SOLVER[@]}" env remove -y -n ngamp-typing >/dev/null 2>&1 || true; }
    info "creating ngamp-typing (prodigal, hmmer, cgview, cogclassifier — a few minutes)"
    "${SOLVER[@]}" create -y -n ngamp-typing "${CH[@]}" prodigal hmmer cgview cogclassifier \
      || warn "ngamp-typing create failed — core-gene tree, COG categories and CGView maps will be skipped"
  fi
  if [[ $SKIP_BAKTA == 0 ]]; then
    # Unpinned, the solver takes the newest python (3.14) and then falls back to
    # bakta 1.5 — a 2022 release that cannot read the current database and has no
    # light database. Anything older than 1.9 is rebuilt.
    # Judged by what we need rather than by a version string (an old bakta on
    # python 3.14 may not even print its version): the light database needs
    # `bakta_db download --type`, added in bakta 1.8.
    if has bakta bakta && ! "$(env_bin bakta bakta_db)" download --help 2>&1 | grep -q -- "--type"; then
      warn "bakta in the 'bakta' env is too old (no light database) — rebuilding it"
      "${SOLVER[@]}" env remove -y -n bakta >/dev/null 2>&1 || true
      rm -rf "$CONDA_BASE/envs/bakta"
    fi
    ensure_env bakta bakta "python=3.11" "bakta>=1.9"
  fi
  [[ $SKIP_MOB     == 0 ]] && ensure_env mobsuite mob_recon "python=3.11" mob_suite
  if [[ $SKIP_CHECKM2 == 0 ]]; then
    ensure_env checkm2 checkm2 "checkm2>=1.1"
    # TensorFlow's shared libraries ask for an executable stack; newer glibc
    # (Ubuntu 25.04 / glibc 2.41+) refuses to load them:
    #   "libtensorflow_cc.so.2: cannot enable executable stack ... Invalid argument"
    # Clearing that flag on the TensorFlow libraries is the standard fix.
    if has checkm2 checkm2 && ! "$(env_bin checkm2 checkm2)" --version >/dev/null 2>&1; then
      if "$(env_bin checkm2 checkm2)" --version 2>&1 | grep -q "executable stack"; then
        info "checkm2: clearing the executable-stack flag on TensorFlow libraries"
        has checkm2 patchelf || "${SOLVER[@]}" install -y -n checkm2 -c conda-forge \
          --override-channels "patchelf>=0.18" >/dev/null
        PE="$(env_bin checkm2 patchelf)"
        find "$CONDA_BASE/envs/checkm2" -type f \( -name "libtensorflow*.so*" -o \
             \( -path "*site-packages/tensorflow/*" -name "*.so*" \) \) 2>/dev/null |
        while read -r so; do
          "$PE" --print-execstack "$so" 2>/dev/null | grep -q "X" && "$PE" --clear-execstack "$so"
        done
      fi
      "$(env_bin checkm2 checkm2)" --version >/dev/null 2>&1 && ok "checkm2 runs" \
        || fail "checkm2 still does not start — run: $(env_bin checkm2 checkm2) --version"
    fi
  fi
fi

# ── databases ────────────────────────────────────────────────────────────────
register() {   # register <key> <path>
  python3 - "$DBP" "$1" "$2" <<'PY'
import json, sys, pathlib
p, k, v = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3]
d = json.loads(p.read_text()) if p.exists() else {}
d[k] = v
p.write_text(json.dumps(d, indent=2))
PY
  ok "db_paths.json: $1 → $2"
}

fetch() {      # fetch <url> <dest>  (resumable)
  local url="$1" dest="$2"
  if command -v wget >/dev/null; then wget -c -q --show-progress -O "$dest" "$url"
  else curl -L -C - --progress-bar -o "$dest" "$url"; fi
}

# ── --colistin: the optional tools of the colistin step ──────────────────────
#  PROVEAN and SIFT4G score the substitutions (the two of the customer's three tools that can be
#  pointed at a bacterial protein — PolyPhen-2 scores human proteins only), and ISEScan names the
#  insertion sequence inside a disrupted mgrB, which is what ISfinder's web form answers.
#  All optional: without them the colistin table is still written, with those columns empty and
#  the report saying which tool was missing. The supporting-sequence database is SwissProt
#  (~90 MB, every reviewed protein); point PROVEAN at a deeper set by hand if one is wanted.
if [[ $PROVEAN == 1 ]]; then
  step "Colistin extras: PROVEAN, SIFT4G, ISEScan"
  PVDIR="$WGS_DB/provean"
  mkdir -p "$PVDIR"
  if has ngamp-provean provean && has ngamp-provean sift4g; then
    ok "ngamp-provean: provean and sift4g present"
  else
    [[ -d "$CONDA_BASE/envs/ngamp-provean" ]] && { info "rebuilding incomplete ngamp-provean"; \
      "${SOLVER[@]}" env remove -y -n ngamp-provean >/dev/null 2>&1 || true; }
    info "creating ngamp-provean (provean, sift4g, blast, cd-hit — a few minutes)"
    "${SOLVER[@]}" create -y -n ngamp-provean "${CH[@]}" provean sift4g blast cd-hit \
      || { warn "provean + sift4g together did not solve — installing them separately"
           "${SOLVER[@]}" env remove -y -n ngamp-provean >/dev/null 2>&1 || true
           "${SOLVER[@]}" create -y -n ngamp-provean "${CH[@]}" provean blast cd-hit \
             || fail "ngamp-provean create failed — the colistin table will carry no scores"
           "${SOLVER[@]}" create -y -n ngamp-sift "${CH[@]}" sift4g \
             || warn "sift4g could not be installed — only PROVEAN will score"; }
  fi
  # ISEScan: the IS family inside a disrupted mgrB (its own env — it pins an older python)
  if has ngamp-isescan isescan.py || has ngamp-isescan isescan; then
    ok "ngamp-isescan: isescan present"
  else
    info "creating ngamp-isescan (ISEScan — a few minutes)"
    "${SOLVER[@]}" create -y -n ngamp-isescan "${CH[@]}" isescan \
      || warn "isescan could not be installed — an insertion inside mgrB will be named from the "\
"Bakta annotation instead"
  fi
  if [[ -s "$PVDIR/swissprot.phr" || -s "$PVDIR/swissprot.pal" ]]; then
    ok "SwissProt BLAST database already built ($PVDIR)"
  else
    info "downloading SwissProt (~90 MB) and building the BLAST database"
    if curl -fL --retry 5 -o "$PVDIR/uniprot_sprot.fasta.gz" \
         "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz"; then
      gunzip -f "$PVDIR/uniprot_sprot.fasta.gz"
      "$(env_bin ngamp-provean makeblastdb)" -in "$PVDIR/uniprot_sprot.fasta" -dbtype prot \
        -out "$PVDIR/swissprot" -title swissprot >/dev/null \
        && ok "SwissProt database built ($PVDIR/swissprot)" \
        || fail "makeblastdb failed — PROVEAN will have no supporting-sequence database"
    else
      fail "SwissProt download failed — re-run to try again"
    fi
  fi
  # SIFT4G reads the FASTA itself, PROVEAN the BLAST database built from it: keep both.
  [[ -s "$PVDIR/uniprot_sprot.fasta" ]] || warn "the SwissProt FASTA is missing — SIFT4G needs it"
  # PROVEAN takes no database option: provean.sh carries the path it was built with. Point the
  # installed copy at the database above, or every call looks for one that is not there.
  PVSH="$CONDA_BASE/envs/ngamp-provean/bin/provean.sh"
  if [[ ! -f "$PVSH" ]]; then
    warn "provean.sh not found in ngamp-provean — PROVEAN scores will be skipped"
  elif ! grep -q "^BLAST_DB=" "$PVSH"; then
    warn "provean.sh has no BLAST_DB line — set the database by hand in $PVSH"
  elif grep -q "^BLAST_DB=\"\?$PVDIR/swissprot" "$PVSH"; then
    ok "provean.sh already reads $PVDIR/swissprot"
  else
    cp -n "$PVSH" "$PVSH.orig" 2>/dev/null || true
    sed -i "s|^BLAST_DB=.*|BLAST_DB=\"$PVDIR/swissprot\"|" "$PVSH" \
      && ok "provean.sh now reads $PVDIR/swissprot" \
      || warn "provean.sh could not be pointed at the database — edit BLAST_DB in $PVSH by hand"
  fi
  for t in ngamp-provean:provean ngamp-provean:sift4g ngamp-sift:sift4g \
           ngamp-isescan:isescan.py ngamp-isescan:isescan; do
    e=${t%%:*}; b=${t#*:}
    has "$e" "$b" && ok "$b ($e)"
  done
  exit 0
fi

# ── Salmonella serovar (--sero): SISTR + SeqSero2 ────────────────────────────
#  Two environments, because they cannot share one: sistr_cmd needs a current python and
#  numpy, while the bioconda recipe of SeqSero2 still pins biopython 1.73 — a 2018 release
#  that is no longer in the channels, so the straight install cannot solve at all
#  ("biopython =1.73 does not exist"). SeqSero2 therefore gets an environment built from its
#  real dependencies, with the package added without its stale pins. SISTR is the primary
#  tool: when SeqSero2 cannot be installed the serovar is still reported, from SISTR alone.
if [[ $SERO == 1 ]]; then
  step "Salmonella serovar (SISTR + SeqSero2)"
  if has ngamp-sero sistr; then
    ok "ngamp-sero: sistr present"
  else
    [[ -d "$CONDA_BASE/envs/ngamp-sero" ]] && { info "rebuilding incomplete ngamp-sero"; \
      "${SOLVER[@]}" env remove -y -n ngamp-sero >/dev/null 2>&1 || true; }
    info "creating ngamp-sero (sistr_cmd — a few minutes)"
    "${SOLVER[@]}" create -y -n ngamp-sero "${CH[@]}" python=3.11 sistr_cmd "setuptools<81" \
      || fail "ngamp-sero create failed — Salmonella isolates will have no serovar at all"
  fi
  # sistr imports pkg_resources; a python 3.11 environment no longer carries setuptools by
  # itself, so an env built before this check starts with ModuleNotFoundError. Repair it in
  # place rather than rebuilding the ~1 GB cgMLST database.
  if has ngamp-sero sistr && ! "$(env_bin ngamp-sero sistr)" --version >/dev/null 2>&1; then
    info "sistr does not start — adding setuptools (pkg_resources) to ngamp-sero"
    "${SOLVER[@]}" install -y -n ngamp-sero "${CH[@]}" "setuptools<81" \
      || warn "setuptools could not be added to ngamp-sero"
  fi
  SS=""
  for b in SeqSero2_package.py SeqSero2_package; do has ngamp-seqsero "$b" && SS="$b"; done
  if [[ -n "$SS" ]]; then
    ok "ngamp-seqsero: $SS present"
  else
    [[ -d "$CONDA_BASE/envs/ngamp-seqsero" ]] && { info "rebuilding incomplete ngamp-seqsero"; \
      "${SOLVER[@]}" env remove -y -n ngamp-seqsero >/dev/null 2>&1 || true; }
    info "creating ngamp-seqsero (SeqSero2 — a few minutes)"
    # biopython 1.73 is built for python 2.7, 3.6 and 3.7 only, so the environment is pinned to
    # 3.7 — with any newer python the recipe's own pin cannot be met and nothing installs.
    "${SOLVER[@]}" create -y -n ngamp-seqsero "${CH[@]}" python=3.7 seqsero2 \
      || {
        warn "the bioconda recipe did not solve — installing SeqSero2 from its source instead"
        "${SOLVER[@]}" env remove -y -n ngamp-seqsero >/dev/null 2>&1 || true
        # its real dependencies from conda, the program itself from its own repository.
        # biopython is held at 1.76: 1.78 removed Bio.Alphabet, which SeqSero2 still imports.
        "${SOLVER[@]}" create -y -n ngamp-seqsero "${CH[@]}" python=3.7 "biopython=1.76" \
          bwa samtools blast bedtools spades seqtk \
          && "$(env_bin ngamp-seqsero pip)" install --no-cache-dir \
               "https://github.com/denglab/SeqSero2/archive/refs/heads/master.zip"
      } || warn "SeqSero2 could not be installed — the serovar will be reported from SISTR alone "\
"(the report says so; SISTR is the primary tool)"
    for b in SeqSero2_package.py SeqSero2_package; do has ngamp-seqsero "$b" && SS="$b"; done
  fi
  echo ""
  if has ngamp-sero sistr; then
    SV=$("$(env_bin ngamp-sero sistr)" --version 2>&1 | head -3)
    RC=$?
    if [[ $RC -eq 0 && "$SV" != *Traceback* && "$SV" != *Error* ]]; then
      ok "sistr: $(echo "$SV" | head -1)"
    else
      fail "sistr is installed but does not start:"
      echo "$SV" | sed 's/^/      /'
      echo "      full error: $(env_bin ngamp-sero sistr) --version"
    fi
  else
    fail "sistr missing — no serovar will be reported"
  fi
  if [[ -n "$SS" ]]; then
    if "$(env_bin ngamp-seqsero "$SS")" --version >/dev/null 2>&1 \
       || "$(env_bin ngamp-seqsero "$SS")" -h >/dev/null 2>&1; then
      ok "SeqSero2: $SS starts"
    else
      warn "$SS is installed but does not start — the serovar will come from SISTR alone"
    fi
  else
    warn "SeqSero2 not installed — the serovar will come from SISTR alone"
  fi
  exit 0
fi

# ── read-based taxonomy (--readtax) ──────────────────────────────────────────
free_gb() {    # free GB on the filesystem holding $1
  df -P -BG "$1" 2>/dev/null | awk 'NR==2 {gsub("G","",$4); print $4}'
}
room_for() {   # room_for <dir> <GB needed>  → refuses when < KEEP_FREE_GB would remain
  local f; f=$(free_gb "$1")
  [[ -z "$f" ]] && { fail "cannot read free space of $1"; return 1; }
  if (( f - $2 < KEEP_FREE_GB )); then
    fail "not enough space on $(df -P "$1" | awk 'NR==2{print $6}'): ${f} GB free, this needs $2 GB and ${KEEP_FREE_GB} GB must stay free — skipped"
    return 1
  fi
  info "space: ${f} GB free on $(df -P "$1" | awk 'NR==2{print $6}'), needs $2 GB"
}
md5_ok() { [[ "$(md5sum "$1" 2>/dev/null | cut -d' ' -f1)" == "$2" ]]; }

if [[ $READTAX == 1 ]]; then
  RT_DIR="${RT_DIR:-$DB_DIR/readtax}"
  mkdir -p "$RT_DIR" || { fail "cannot create $RT_DIR"; exit 1; }
  RT_DIR="$(cd "$RT_DIR" && pwd)"
  if [[ "$RT_DIR" == /mnt/c/* ]] || [[ "$RT_DIR" == "$HOME"* ]]; then
    warn "$RT_DIR is on C: (WSL's own disk also lives on C:) — a bigger drive is better: --db-dir /mnt/e/ngamp-db/readtax"
  fi
  step "Read-based taxonomy tools (ngamp-readtax)"
  RENV=ngamp-readtax
  ensure_env "$RENV" gottcha2 python=3.11 kraken2 bracken centrifuger "gottcha2>=2.5" sylph minimap2 samtools \
    || warn "ngamp-readtax incomplete — the missing tools are skipped in the report"
  for b in kraken2 bracken centrifuger centrifuger-quant gottcha2 sylph; do
    has "$RENV" "$b" && ok "$b" || warn "$b missing in $RENV"
  done

  step "Kraken2 database (reused)"
  K2=$(python3 -c "import json,sys;print(json.load(open(sys.argv[1])).get('kraken2_db',''))" "$DBP" 2>/dev/null)
  if [[ -n "$K2" && -s "$K2/hash.k2d" ]]; then
    ok "kraken2_db $K2 ($(ls "$K2"/database*mers.kmer_distrib 2>/dev/null | wc -l) Bracken read lengths)"
  else info "Kraken 2: not used (no index registered; the Kraken2 column is skipped)"; fi

  if [[ $NO_CF == 0 ]]; then
    step "Centrifuger / Centrifuge index"
    MEM=$(awk '/MemTotal/ {printf "%d", $2/1048576}' /proc/meminfo)
    MODE=$CF_MODE
    if [[ $MODE == auto ]]; then
      if (( MEM >= 60 )); then MODE=new; else MODE=old; fi
      info "WSL memory ${MEM} GB → $([[ $MODE == new ]] && echo "Centrifuger RefSeq 2023 index (needs ≈ 45 GB RAM)" || echo "Centrifuge p+h+v (needs ≈ 8 GB RAM; the 2023 index needs ≥ 60 GB)")"
    fi
    if [[ $MODE == new ]]; then
      CD="$RT_DIR/centrifuger"; mkdir -p "$CD"; PFX="$CD/cfr_hpv+gbsarscov2"
      ZB="https://zenodo.org/records/10023239/files"
      declare -A CMD5=([1]=fdcd6fdb45a2cb79be25b19c35da06c2 [2]=634d66fa33e433cdab9ed3f0d3b43193 [3]=a49a5a91b883aa98461c9cf1ed5a9588)
      if [[ -s "$PFX.1.cfr" && -f "$CD/.verified" ]]; then ok "Centrifuger index present"
      else
        NEED=46; [[ -s "$PFX.1.cfr" ]] && NEED=$(( 46 - $(du -BG "$PFX.1.cfr" | cut -f1 | tr -d G) ))
        if room_for "$CD" "$NEED"; then
          GOOD=1
          for k in 1 2 3; do
            if [[ -s "$PFX.$k.cfr" ]] && md5_ok "$PFX.$k.cfr" "${CMD5[$k]}"; then ok "cfr_hpv+gbsarscov2.$k.cfr already complete"; continue; fi
            info "downloading cfr_hpv+gbsarscov2.$k.cfr"
            fetch "$ZB/cfr_hpv+gbsarscov2.$k.cfr?download=1" "$PFX.$k.cfr"
            info "checking md5 (a few minutes for the 42 GB file)"
            if ! md5_ok "$PFX.$k.cfr" "${CMD5[$k]}"; then
              fail "md5 mismatch: cfr_hpv+gbsarscov2.$k.cfr — removed; run the command again"
              rm -f "$PFX.$k.cfr"; GOOD=0
            fi
          done
          if [[ $GOOD == 1 ]]; then
            touch "$CD/.verified"; ok "Centrifuger index ready"
            echo "cfr_hpv+gbsarscov2 (RefSeq prokaryotes, human, viruses; 2023-10)" > "$CD/db_name.txt"
          fi
        fi
      fi
      [[ -f "$CD/.verified" ]] && register readtax_centrifuge "$PFX"
    else
      has "$RENV" centrifuge || ensure_env "$RENV" centrifuge centrifuge || true
      CD="$RT_DIR/centrifuge"; mkdir -p "$CD"
      if ls "$CD"/p+h+v.1.cf >/dev/null 2>&1; then ok "Centrifuge p+h+v present"
      elif room_for "$CD" 17; then
        info "downloading Centrifuge p+h+v (8 GB)"
        fetch "https://genome-idx.s3.amazonaws.com/centrifuge/p%2Bh%2Bv.tar.gz" "$CD/p+h+v.tar.gz"
        if tar -xzf "$CD/p+h+v.tar.gz" -C "$CD"; then
          rm -f "$CD/p+h+v.tar.gz"; ok "Centrifuge p+h+v ready"
          echo "p+h+v (RefSeq prokaryotes, human, viruses; 2016)" > "$CD/db_name.txt"
        else fail "Centrifuge index download/extract failed — run again to resume"; fi
      fi
      P1=$(ls "$CD"/*.1.cf 2>/dev/null | head -1)
      [[ -n "$P1" ]] && register readtax_centrifuge "${P1%.1.cf}"
    fi
  fi

  if [[ $NO_G2 == 0 ]]; then
    step "GOTTCHA2 database (RefSeq-GTDB multi-domain+, fast bundle)"
    GD="$RT_DIR/gottcha2"; mkdir -p "$GD"
    GTAR="$GD/gottcha_db_fast.tar"
    GP=$(ls "$GD"/*/*.fna.tax.tsv "$GD"/*.fna.tax.tsv 2>/dev/null | head -1)
    if [[ -n "$GP" && -f "$GD/.extracted" ]]; then ok "GOTTCHA2 database present"
    else
      NEED=66; [[ -s "$GTAR" ]] && NEED=$(( 66 - $(du -BG "$GTAR" | cut -f1 | tr -d G) ))
      if room_for "$GD" "$NEED"; then
        info "downloading gottcha_db_fast.tar (32 GB, resumable)"
        fetch "https://ref-db.edgebioinformatics.org/gottcha2/RefSeq-GTDB-multi-domain%2B/gottcha_db_fast.tar" "$GTAR"
        if tar -xf "$GTAR" -C "$GD"; then
          rm -f "$GTAR"; touch "$GD/.extracted"; ok "GOTTCHA2 database ready"
          LM=$(curl -sIL "https://ref-db.edgebioinformatics.org/gottcha2/RefSeq-GTDB-multi-domain%2B/gottcha_db_fast.tar" \
               | tr -d '\r' | awk -F': ' 'tolower($1)=="last-modified"{print $2}' | tail -1)
          LMD=$(date -d "$LM" +%Y-%m 2>/dev/null || echo "downloaded $(date +%Y-%m)")
          echo "RefSeq-GTDB multi-domain+ species signatures (fast bundle, $LMD)" > "$GD/db_name.txt"
        else fail "GOTTCHA2 download/extract failed — run again to resume"; fi
      fi
      GP=$(find "$GD" -maxdepth 3 -name "*.species.fna.tax.tsv" 2>/dev/null | head -1)
      [[ -z "$GP" ]] && GP=$(find "$GD" -maxdepth 3 -name "*.fna.tax.tsv" 2>/dev/null | head -1)
    fi
    [[ -n "$GP" && -f "$GD/.extracted" ]] && register readtax_gottcha2 "${GP%.tax.tsv}"
  fi

  step "Read-based taxonomy status"
  python3 - "$DBP" <<'PY'
import json, sys, pathlib
d = json.loads(pathlib.Path(sys.argv[1]).read_text()) if pathlib.Path(sys.argv[1]).exists() else {}
for k, probe in (("kraken2_db", "/hash.k2d"), ("readtax_centrifuge", ""), ("readtax_gottcha2", ".tax.tsv")):
    v = d.get(k, "")
    ok = v and (pathlib.Path(v + probe).exists() if probe else any(pathlib.Path(v).parent.glob(pathlib.Path(v).name + ".1.cf*")))
    mark = "\033[0;32m  ✓\033[0m" if ok else "\033[1;33m  !\033[0m"
    print(f"{mark}  {k:<19} {v or '(not set)'}")
PY
  df -h "$RT_DIR" | tail -1 | awk '{print "  free on " $6 ": " $4}'
  info "No backend restart needed. New ONT-WGS jobs run it; finished jobs: Genome report → Add read-based taxonomy."
  exit 0
fi

if [[ $DO_DBS == 1 ]]; then
  step "AMRFinderPlus database"
  if has "$WENV" amrfinder; then
    CONDA_PREFIX="$CONDA_BASE/envs/$WENV" PATH="$CONDA_BASE/envs/$WENV/bin:$PATH" \
      amrfinder -u >/tmp/amrfinder_u.log 2>&1 && ok "AMRFinderPlus database up to date" \
      || warn "amrfinder -u failed — see /tmp/amrfinder_u.log"
  else warn "amrfinder not installed — skipped"; fi

  if [[ $SKIP_MOB == 0 ]] && has mobsuite mob_init; then
    step "MOB-suite database"
    # mob_suite's own conda post-link step already downloads the database
    # (≈450 MB) while the env is created; running mob_init again re-downloads
    # it silently, or waits forever on a lock that download left behind.
    MOBDB=$(ls -d "$CONDA_BASE"/envs/mobsuite/lib/python3*/site-packages/mob_suite/databases 2>/dev/null | head -1)
    if [[ -n "$MOBDB" ]] && ls "$MOBDB"/ncbi_plasmid_full_seqs.fas* >/dev/null 2>&1; then
      rm -f "$MOBDB/.lock"
      ok "MOB-suite database present"
    else
      [[ -n "$MOBDB" ]] && rm -f "$MOBDB/.lock"
      info "downloading MOB-suite database (≈450 MB)"
      PATH="$CONDA_BASE/envs/mobsuite/bin:$PATH" mob_init 2>&1 | tee /tmp/mob_init.log | grep -E "%|ERROR|done|complete" \
        ; [[ ${PIPESTATUS[0]} == 0 ]] && ok "MOB-suite database ready" || warn "mob_init failed — see /tmp/mob_init.log"
    fi
  fi

  if [[ $NO_GTDB == 0 ]]; then
    step "GTDB species representatives (sourmash)"
    GBASE="https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db/gtdb-rs226"
    if [[ $GTDB_SMALL == 1 ]]; then GSIG="gtdb-rs226-reps.k31-sc10k.sig.zip"
    else GSIG="gtdb-rs226-reps.k31.sig.zip"; fi
    if [[ -s "$WGS_DB/$GSIG" ]] && unzip -tq "$WGS_DB/$GSIG" >/dev/null 2>&1; then
      ok "$GSIG present"
    else
      info "downloading $GSIG"
      fetch "$GBASE/$GSIG" "$WGS_DB/$GSIG" || fail "GTDB sketch download failed"
    fi
    [[ -s "$WGS_DB/gtdb-rs226-reps.lineages.csv.gz" ]] || \
      fetch "$GBASE/gtdb-rs226-reps.lineages.csv.gz" "$WGS_DB/gtdb-rs226-reps.lineages.csv.gz"
    [[ -s "$WGS_DB/$GSIG" ]] && register gtdb_sourmash "$WGS_DB/$GSIG"
    [[ -s "$WGS_DB/gtdb-rs226-reps.lineages.csv.gz" ]] && \
      register gtdb_lineages "$WGS_DB/gtdb-rs226-reps.lineages.csv.gz"
  fi

  if [[ $SKIP_BAKTA == 0 ]] && has bakta bakta_db; then
    step "Bakta database (light)"
    BDB=$(find "$WGS_DB" -maxdepth 3 -name "version.json" -path "*bakta*" 2>/dev/null | head -1)
    if [[ -n "$BDB" ]]; then
      ok "Bakta database present"
    else
      PATH="$CONDA_BASE/envs/bakta/bin:$PATH" bakta_db download --output "$WGS_DB/bakta" \
        --type light || fail "bakta_db download failed"
      BDB=$(find "$WGS_DB" -maxdepth 3 -name "version.json" -path "*bakta*" | head -1)
    fi
    if [[ -n "$BDB" ]]; then
      register bakta_db "$(dirname "$BDB")"
      PATH="$CONDA_BASE/envs/bakta/bin:$PATH" amrfinder_update --force_update \
        --database "$(dirname "$BDB")/amrfinderplus-db" >/dev/null 2>&1 || true
    fi
  fi

  if [[ $SKIP_CHECKM2 == 0 ]] && has checkm2 checkm2; then
    step "CheckM2 database"
    CDB=$(find "$WGS_DB/checkm2" -name "*.dmnd" 2>/dev/null | head -1)
    if [[ -z "$CDB" ]]; then
      PATH="$CONDA_BASE/envs/checkm2/bin:$PATH" checkm2 database --download \
        --path "$WGS_DB/checkm2" || fail "CheckM2 database download failed"
      CDB=$(find "$WGS_DB/checkm2" -name "*.dmnd" 2>/dev/null | head -1)
    else ok "CheckM2 database present"; fi
    [[ -n "$CDB" ]] && register checkm2_db "$CDB"
  fi
fi

if [[ $DO_DBS == 1 ]]; then
  step "NCBI 16S type-strain database"
  N16="$WGS_DB/ncbi_16s"; mkdir -p "$N16"
  if [[ -s "$N16/bacteria.16SrRNA.fna" ]]; then
    ok "NCBI RefSeq 16S present ($(grep -c '>' "$N16/bacteria.16SrRNA.fna") type-strain records)"
  else
    fetch "https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz" \
      "$N16/bacteria.16SrRNA.fna.gz" && gunzip -f "$N16/bacteria.16SrRNA.fna.gz" \
      && ok "NCBI RefSeq 16S ready" || fail "NCBI 16S download failed"
  fi
  [[ -s "$N16/bacteria.16SrRNA.fna" ]] && register ncbi_16s_type "$N16/bacteria.16SrRNA.fna"
  # BUSCO bacteria_odb10 marker HMMs for the core-gene tree (the pipeline also fetches them
  # on first use; downloaded here so an offline machine has them)
  BUS="$WGS_DB/busco"
  if [[ -s "$BUS/bacteria_odb10/bacteria_odb10.hmm" ]]; then
    ok "BUSCO bacteria_odb10 markers present"
  else
    mkdir -p "$BUS"
    BV=$(curl -fsSL https://busco-data.ezlab.org/v5/data/file_versions.tsv 2>/dev/null \
         | awk -F'\t' '$1=="bacteria_odb10"{print $2}')
    BV=${BV:-2024-01-08}
    if fetch "https://busco-data.ezlab.org/v5/data/lineages/bacteria_odb10.$BV.tar.gz" \
         "$BUS/bacteria_odb10.tar.gz" && tar -xzf "$BUS/bacteria_odb10.tar.gz" -C "$BUS" \
         && cat "$BUS"/bacteria_odb10/hmms/*.hmm > "$BUS/bacteria_odb10/bacteria_odb10.hmm"; then
      rm -f "$BUS/bacteria_odb10.tar.gz"; ok "BUSCO bacteria_odb10 markers ready"
    else
      warn "BUSCO markers download failed — the core-gene tree will try again at run time"
    fi
  fi
  # NCBI ITS RefSeq (fungal type / reference material) as a BLAST database — fungal isolates
  # (and Sanger ITS) are identified offline with it
  ITSD="$WGS_DB/its_refseq"
  if [[ -s "$ITSD/ITS_RefSeq_Fungi.nsq" || -s "$ITSD/ITS_RefSeq_Fungi.ndb" ]]; then
    ok "NCBI ITS RefSeq present"
  else
    mkdir -p "$ITSD"
    if fetch "https://ftp.ncbi.nlm.nih.gov/blast/db/ITS_RefSeq_Fungi.tar.gz" "$ITSD/ITS_RefSeq_Fungi.tar.gz" \
       && tar -xzf "$ITSD/ITS_RefSeq_Fungi.tar.gz" -C "$ITSD"; then
      rm -f "$ITSD/ITS_RefSeq_Fungi.tar.gz"; ok "NCBI ITS RefSeq ready"
    else
      warn "NCBI ITS RefSeq download failed — fungal ITS goes to NCBI web BLAST instead"
    fi
  fi
  [[ -s "$ITSD/ITS_RefSeq_Fungi.nsq" || -s "$ITSD/ITS_RefSeq_Fungi.ndb" ]] && register its_refseq "$ITSD/ITS_RefSeq_Fungi"
  # NCBI 28S (LSU) of fungal type / reference material (RefSeq Targeted Loci) — the D1/D2 barcode of
  # fungal isolates offline (v2.67.1; else web BLAST). Replaces LSU_eukaryote_rRNA (v2.67.0: not type
  # material; W_anomalus' best hit there was W. sydowiorum, 97.8 %) — that folder (wgs/lsu) can be deleted.
  LSUD="$WGS_DB/lsu_fungi"
  if [[ -s "$LSUD/28S_fungal_sequences.nsq" || -s "$LSUD/28S_fungal_sequences.ndb" ]]; then
    ok "NCBI fungal 28S RefSeq present"
  else
    mkdir -p "$LSUD"
    if fetch "https://ftp.ncbi.nlm.nih.gov/blast/db/28S_fungal_sequences.tar.gz" "$LSUD/28S_fungal_sequences.tar.gz" \
       && tar -xzf "$LSUD/28S_fungal_sequences.tar.gz" -C "$LSUD"; then
      rm -f "$LSUD/28S_fungal_sequences.tar.gz"; ok "NCBI fungal 28S RefSeq ready"
    else
      warn "NCBI fungal 28S download failed — the D1/D2 goes to NCBI web BLAST instead"
    fi
  fi
  [[ -s "$LSUD/28S_fungal_sequences.nsq" || -s "$LSUD/28S_fungal_sequences.ndb" ]] && register lsu_fungi "$LSUD/28S_fungal_sequences"
  # BUSCO fungi set for compleasm (narrower lineages download on first use)
  if has ngamp-fungi compleasm; then
    mkdir -p "$WGS_DB/busco_lineages"
    for lin in fungi ascomycota basidiomycota; do        # the kingdom and the two big phyla (v2.67)
      if ls -d "$WGS_DB"/busco_lineages/${lin}_odb* >/dev/null 2>&1; then ok "BUSCO $lin set present"
      else "$(env_bin ngamp-fungi compleasm)" download $lin -L "$WGS_DB/busco_lineages" >/dev/null 2>&1 \
           && ok "BUSCO $lin set ready" || warn "BUSCO $lin set download failed — compleasm fetches it at run time"; fi
    done
  fi
  # COG / CDD resources for COGclassifier (≈ 600 MB; the pipeline would fetch them on first use —
  # downloaded here, by classifying one protein, so an offline machine has them)
  COGD="$WGS_DB/cog"
  if [[ -d "$COGD/Cog_LE" && -s "$COGD/cddid.tbl.gz" ]]; then
    ok "COG resources present"
  elif has ngamp-typing COGclassifier; then
    mkdir -p "$COGD"; T=$(mktemp -d)
    printf '>p1\nMKKLLIAGLGNPGPEYEGTRHNAGFLVADALAERLG\n' > "$T/q.faa"
    if "$(env_bin ngamp-typing COGclassifier)" -i "$T/q.faa" -o "$T/out" -d "$COGD" -t 2 -q \
         && [[ -d "$COGD/Cog_LE" ]]; then ok "COG resources ready ($COGD)"
    else warn "COG resources download failed — COGclassifier will try again at run time"; fi
    rm -rf "$T"
  fi
fi

# ── report ───────────────────────────────────────────────────────────────────
step "Status"
for t in $WENV:flye $WENV:seqkit $WENV:sourmash $WENV:skani $WENV:barrnap $WENV:vsearch \
         $WENV:mlst $WENV:amrfinder $WENV:abricate $WENV:filtlong medaka:medaka_consensus \
         bakta:bakta mobsuite:mob_recon checkm2:checkm2 ngamp-phylo:blastn \
         ngamp-phylo:nucmer ngamp-phylo:mafft ngamp-phylo:iqtree ngamp-phylo:fastme \
         ngamp-phylo:minimap2 ngamp-phylo:samtools ngamp-typing:prodigal \
         ngamp-typing:hmmsearch ngamp-typing:cgview ngamp-typing:COGclassifier \
         ngamp-short:fastp ngamp-short:spades.py ngamp-short:bwa ngamp-short:polypolish ngamp-short:pypolca \
         ngamp-fungi:compleasm ngamp-fungi:augustus ngamp-unicycler:unicycler ngamp-quast:quast.py \
         ngamp-sero:sistr ngamp-seqsero:SeqSero2_package.py ngamp-provean:provean \
         ngamp-provean:sift4g ngamp-isescan:isescan.py; do
  e=${t%%:*}; b=${t#*:}
  if ! has "$e" "$b"; then
    if [[ "$e" == ngamp-sero* ]]; then
      warn "$b missing ($e) — Salmonella serovar skipped; install it with: setup_wgs.sh --sero"
    elif [[ "$e" == ngamp-provean || "$e" == ngamp-isescan || "$e" == ngamp-sift ]]; then
      warn "$b missing ($e) — that column of the colistin table stays empty; install it with: setup_wgs.sh --colistin"
    else warn "$b missing ($e) — that step will be skipped"; fi
  elif [[ "$b" == checkm2 ]] && ! "$(env_bin "$e" "$b")" --version >/dev/null 2>&1; then
    warn "$b installed but does not start ($e) — that step will be skipped"
  else ok "$b ($e)"; fi
done
python3 - "$DBP" <<'PY'
import json, sys, pathlib
d = json.loads(pathlib.Path(sys.argv[1]).read_text()) if pathlib.Path(sys.argv[1]).exists() else {}
# the five this script installs first, then everything else db_paths.json holds, so two
# computers can be compared line by line
first = ("gtdb_sourmash", "gtdb_lineages", "bakta_db", "checkm2_db", "ncbi_16s_type")
for k in list(first) + sorted(k for k in d if k not in first):
    v = d.get(k, "")
    mark = "\033[0;32m  ✓\033[0m" if v and pathlib.Path(v).exists() else "\033[1;33m  !\033[0m"
    print(f"{mark}  {k:<16} {v or '(not set)'}")
PY
echo ""
info "No backend restart needed — the pipeline finds tools and databases at run time."
