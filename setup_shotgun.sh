#!/usr/bin/env bash
# =============================================================================
#  setup_shotgun.sh — tools and reference index for SHOTGUN METAGENOME runs (beta)
#
#    bash ~/r16s-app/setup_shotgun.sh                  # tools + Kraken2 Standard-16 + human host index
#    bash ~/r16s-app/setup_shotgun.sh --tools-only
#    bash ~/r16s-app/setup_shotgun.sh --index standard_16   # or pluspf_08, standard_08,
#                                                           # pluspf (full), standard (full)
#                                       # (the default index is pluspf_16: same size, adds fungi and protozoa)
#    bash ~/r16s-app/setup_shotgun.sh --no-host        # skip the human index for host removal
#    bash ~/r16s-app/setup_shotgun.sh --mags           # only the MAG tools (env ngamp-mags)
#    bash ~/r16s-app/setup_shotgun.sh --amr            # AMRFinderPlus 4.x + current database (env ngamp-amr)
#    bash ~/r16s-app/setup_shotgun.sh --func [--func-db-dir DIR]
#                                       # HUMAnN 3.9 + MetaPhlAn 4.1.1 and their databases (~50 GB;
#                                       # env ngamp-func; DIR defaults to backend/databases/humann)
#    bash ~/r16s-app/setup_shotgun.sh --status
#
#  Everything goes into places of its own, nothing existing is touched:
#    conda env  ngamp-meta   python 3.11, kraken2, bracken, fastp, hostile >= 2, chopper, seqkit
#    conda env  ngamp-mags   megahit, metabat2, samtools, minimap2   (--mags; genome bins)
#    conda env  ngamp-func   humann=3.9, metaphlan=4.1.1 (--func; functional profiles). Pinned:
#                            HUMAnN 3.9 reads only the MetaPhlAn vJun23 database, which
#                            MetaPhlAn 4.1.2 / 4.2 no longer accept.
#                            Databases in DIR (db_paths.json key humann_db): chocophlan/ (full),
#                            uniref/ (uniref90_diamond, full UniRef90), utility_mapping/ (full),
#                            metaphlan/ (mpa_vJun23_CHOCOPhlAnSGB_202307)
#    conda env  ngamp-amr    AMRFinderPlus >= 4.2 and its database   (--amr; shotgun resistome
#                            and MAG AMR use it when present; the WGS pipeline keeps its own)
#  Resistome and MAGs also use AMRFinderPlus, Flye, CheckM2 and the GTDB sketch
#  that setup_wgs.sh installs for the WGS pipeline (env ngamp-wgs / checkm2).
#    index      backend/databases/kraken2/<name>/   (db_paths.json key: kraken2_db)
#               --tmp-dir DIR downloads the archive to another drive (a full index: ~96 GB), e.g. --tmp-dir /mnt/i/tmp
#               --db-dir DIR puts it somewhere else, e.g. a disk with room: --db-dir /mnt/e/ngamp-db/kraken2
#    host index hostile's cache (~/.local/share/hostile), human T2T-CHM13 + HLA
#
#  Kraken2 indexes (Ben Langmead's builds, genome-idx.s3.amazonaws.com, newest is taken):
#    pluspf_16    RefSeq archaea, bacteria, viral, plasmid, human, UniVec   ~12 GB, needs ~16 GB RAM
#                 + protozoa and fungi                                     — the default since v2.80.0
#    standard_16  the same without protozoa and fungi                      ~12 GB, needs ~16 GB RAM
#    standard_08 / pluspf_08                                                 ~6 GB,  needs ~8 GB RAM
#    pluspf       full size, with fungi and protozoa (most sensitive for   ~96 GB download
#                 clinical work; the capped pluspf_16 above is the same
#                 content with most of the k-mers thrown away)
#    standard     full size, no fungi or protozoa                           ~91 GB download
#
#  A full index does not fit in the RAM of any of our servers (NGS2 has 78 GB),
#  so a run that uses one has to tick "Read the index from disk" in the form —
#  Kraken 2 then reads the index as it goes instead of loading it, which needs
#  no RAM and a fast disk. The pipeline turns that on by itself when it sees
#  the index is bigger than the memory available, so a run cannot be killed for
#  picking the wrong one; it is only the speed that is yours to choose.
#  The capped (16 / 8 GB) indexes keep a subset of k-mers: slightly less sensitive
#  for rare taxa, same species calls for abundant ones.
# =============================================================================
set -uo pipefail
APP="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DBDIR="$APP/backend/databases/kraken2"
DBP="$APP/backend/databases/db_paths.json"
ENV=ngamp-meta
G='\033[0;32m'; Y='\033[1;33m'; R='\033[0;31m'; B='\033[1m'; N='\033[0m'
ok(){ echo -e "  ${G}✓${N} $*"; }; warn(){ echo -e "  ${Y}!${N} $*"; }; bad(){ echo -e "  ${R}✗${N} $*"; }
step(){ echo -e "\n${B}══ $* ══${N}"; }

TOOLS=1; INDEX=1; HOST=1; KIND="pluspf_16"; STATUS=0; MAGS=0; AMR=0; FUNC=0
TMPD=""                   # the downloaded archive goes here instead of beside the index
HOST_MIN="${HOST_MIN:-40}" # GB the Windows drive holding the WSL disk has to keep free
FDIR="$APP/backend/databases/humann"
MPA_INDEX="mpa_vJun23_CHOCOPhlAnSGB_202307"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --tools-only) INDEX=0; HOST=0 ;;
    --index) KIND="$2"; shift ;;
    --db-dir) DBDIR="$2"; shift ;;
    --tmp-dir) TMPD="$2"; shift ;;
    --no-host) HOST=0 ;;
    --mags) MAGS=1; TOOLS=0; INDEX=0; HOST=0 ;;
    --amr) AMR=1; TOOLS=0; INDEX=0; HOST=0 ;;
    --func) FUNC=1; TOOLS=0; INDEX=0; HOST=0 ;;
    --func-db-dir) FDIR="$2"; shift ;;
    --status) STATUS=1 ;;
    -h|--help) sed -n 2,37p "$0"; exit 0 ;;
    *) warn "unknown option $1" ;;
  esac
  shift
done

CONDA=""
for c in mamba conda; do command -v "$c" >/dev/null 2>&1 && { CONDA="$c"; break; }; done
[[ -z "$CONDA" && -x "$HOME/miniconda3/bin/conda" ]] && CONDA="$HOME/miniconda3/bin/conda"
# The conda base folder. `mamba info --base` (mamba 2) prints " base environment : /path"
# instead of the bare path, which broke every tool path below on nextapp — so
# take the last path-looking token of whichever command answers, and check it.
BASE=""
for c in conda mamba "$HOME/miniconda3/bin/conda"; do
  if command -v "$c" >/dev/null 2>&1 || [[ -x "$c" ]]; then
    b=$("$c" info --base 2>/dev/null | grep -o '/[^ ]*' | tail -1)
    [[ -n "$b" && -d "$b/envs" ]] && { BASE="$b"; break; }
  fi
done
if [[ -z "$BASE" ]]; then
  for b in "${CONDA_EXE:+$(dirname "$(dirname "$CONDA_EXE")")}" "$HOME/miniconda3" "$HOME/miniforge3" \
           "$HOME/anaconda3" "$HOME/mambaforge"; do
    [[ -n "$b" && -d "$b/envs" ]] && { BASE="$b"; break; }
  done
fi
[[ -n "$BASE" ]] || BASE="$HOME/miniconda3"
EBIN="$BASE/envs/$ENV/bin"

# WSL's own disk is one file on a Windows drive. `df` inside WSL shows the room in that disk, not on the drive: with the
# drive full, writes fail in the middle whatever df says.
host_drive(){                                  # d — the drive letter of this distribution's disk, "" when unknown
  command -v powershell.exe >/dev/null 2>&1 || return 0
  local p
  p=$(powershell.exe -NoProfile -Command "(Get-ItemProperty HKCU:\\Software\\Microsoft\\Windows\\CurrentVersion\\Lxss\\* | Where-Object DistributionName -eq ${WSL_DISTRO_NAME:-Ubuntu}).BasePath" 2>/dev/null </dev/null | tr -d '\r' | head -1)
  [[ "$p" =~ ([A-Za-z]):\\ ]] && echo "${BASH_REMATCH[1],,}"
  return 0
}
host_free(){                                   # GB free on that drive
  [[ -n "${1:-}" ]] && mountpoint -q "/mnt/$1" 2>/dev/null && df -BG --output=avail "/mnt/$1" | tail -1 | tr -dc 0-9
  return 0
}
guarded(){                                     # guarded DRIVE command… : 99 when the drive ran low and it was stopped
  local d="$1" f p; shift
  "$@" & p=$!
  # a background command does not hear Ctrl+C by itself
  trap 'kill "$p" 2>/dev/null; echo; bad "stopped"; exit 130' INT TERM
  while kill -0 "$p" 2>/dev/null; do
    f=$(host_free "$d")
    if [[ -n "$f" ]] && (( f < HOST_MIN )); then kill "$p" 2>/dev/null; wait "$p" 2>/dev/null; trap - INT TERM; return 99; fi
    sleep "${GUARD_EVERY:-5}" & wait $!
  done
  trap - INT TERM
  wait "$p"
}

if [[ $STATUS == 1 ]]; then
  for t in kraken2 bracken fastp hostile chopper seqkit minimap2; do
    [[ -x "$EBIN/$t" ]] && ok "$t" || bad "$t missing"
  done
  for t in megahit metabat2 jgi_summarize_bam_contig_depths; do
    [[ -x "$BASE/envs/ngamp-mags/bin/$t" ]] && ok "$t (MAGs)" || warn "$t missing — MAGs: setup_shotgun.sh --mags"
  done
  W="$BASE/envs/ngamp-wgs/bin"
  A="$BASE/envs/ngamp-amr/bin"
  if [[ -x "$A/amrfinder" ]]; then
    ok "amrfinder $("$A/amrfinder" --version 2>/dev/null | tail -1) (resistome, env ngamp-amr) — database $(cat "$BASE"/envs/ngamp-amr/share/amrfinderplus/data/latest/version.txt 2>/dev/null || echo 'not downloaded: setup_shotgun.sh --amr')"
  elif [[ -x "$W/amrfinder" ]]; then
    ok "amrfinder (resistome, from setup_wgs.sh — older database; setup_shotgun.sh --amr for the current one)"
  else
    warn "amrfinder missing — resistome needs setup_shotgun.sh --amr (or setup_wgs.sh)"
  fi
  [[ -x "$W/flye" ]] && ok "flye (Nanopore MAGs)" || warn "flye missing — Nanopore MAGs need setup_wgs.sh"
  [[ -x "$BASE/envs/checkm2/bin/checkm2" || -x "$W/checkm2" ]] && ok "checkm2 (MAG quality)" || warn "checkm2 missing — bins are not graded"
  FB="$BASE/envs/ngamp-func/bin"
  if [[ -x "$FB/humann" ]]; then
    ok "humann $("$FB/humann" --version 2>&1 | grep -o '[0-9][0-9.]*' | head -1), metaphlan $("$FB/metaphlan" --version 2>&1 | grep -o '[0-9][0-9.]*' | head -1), diamond $("$FB/diamond" version 2>&1 | grep -o '[0-9][0-9.]*' | head -1) (function, env ngamp-func)"
    HD=$(python3 -c "import json,sys;print(json.load(open(sys.argv[1])).get('humann_db',''))" "$DBP" 2>/dev/null)
    if [[ -n "$HD" && -d "$HD" ]]; then
      for part in chocophlan uniref utility_mapping metaphlan; do
        [[ -f "$HD/.$part.complete" || -f "$HD/$part/.complete" ]] && ok "  $part $(du -sh "$HD/$part" 2>/dev/null | cut -f1)  ($HD)" || bad "  $part missing or incomplete in $HD — setup_shotgun.sh --func"
      done
    else
      warn "HUMAnN databases not found (${HD:-humann_db not set}) — setup_shotgun.sh --func"
    fi
  else
    warn "humann missing — function profiles need setup_shotgun.sh --func"
  fi
  python3 - "$DBP" <<'PY'
import json, sys, pathlib
d = json.loads(pathlib.Path(sys.argv[1]).read_text()) if pathlib.Path(sys.argv[1]).exists() else {}
k = d.get("kraken2_db", "")
ok = k and (pathlib.Path(k) / "hash.k2d").exists()
print(("\033[0;32m  ✓\033[0m" if ok else "\033[1;33m  !\033[0m") + f"  kraken2_db  {k or '(not set)'}")
PY
  exit 0
fi

if [[ $TOOLS == 1 ]]; then
  step "Conda env $ENV"
  if [[ -x "$EBIN/kraken2" && -x "$EBIN/hostile" ]]; then
    ok "already installed"
  else
    # python pinned: an unpinned solve picked python 3.15 and a hostile release
    # that does not start on it
    $CONDA create -y -n $ENV -c conda-forge -c bioconda python=3.11 "hostile>=2" kraken2 bracken \
      fastp chopper seqkit || { bad "conda env failed"; exit 1; }
    ok "env $ENV created"
  fi
  "$EBIN/kraken2" --version | head -1
  "$EBIN/hostile" --version
fi

if [[ $INDEX == 1 ]]; then
  step "Kraken2 index ($KIND)"
  mkdir -p "$DBDIR"
  # newest archive of that kind, from the bucket listing (names changed from
  # k2_standard_16gb_YYYYMMDD to k2_standard_16_GB_YYYYMMDD in 2025)
  pat=$(python3 - "$KIND" <<'PY'
import sys
k = sys.argv[1]
m = {"standard_16": r"k2_standard_16(gb|_GB)_\d{8}", "standard_08": r"k2_standard_08(gb|_GB)_\d{8}",
     "pluspf_16": r"k2_pluspf_16(gb|_GB)_\d{8}", "pluspf_08": r"k2_pluspf_08(gb|_GB)_\d{8}",
     # the full ones: 8 digits straight after the name, so these cannot match a
     # capped archive (k2_pluspf_16_GB_20261022 has "16_GB_" in between)
     "pluspf": r"k2_pluspf_\d{8}", "standard": r"k2_standard_\d{8}"}
print(m.get(k, ""))
PY
)
  [[ -n "$pat" ]] || { bad "unknown index kind $KIND"; exit 1; }
  [[ -n "${K2_NAME:-}" ]] && NAME="$K2_NAME" || NAME=$(python3 - "$pat" <<'PY'
import re, sys, urllib.parse, urllib.request
pat = re.compile(r"kraken/(" + sys.argv[1] + r")\.tar\.gz")
names, token = [], ""
for _ in range(20):
    url = "https://genome-idx.s3.amazonaws.com/?list-type=2&prefix=kraken/k2_" + \
          (f"&continuation-token={urllib.parse.quote(token)}" if token else "")
    x = urllib.request.urlopen(url, timeout=60).read().decode()
    names += [m.group(1) for m in pat.finditer(x)]
    t = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", x)
    if not t:
        break
    token = t.group(1)
names = sorted(set(names), key=lambda n: n[-8:])
print(names[-1] if names else "")
PY
)
  [[ -n "$NAME" ]] || { bad "could not list genome-idx.s3.amazonaws.com — check the internet connection"; exit 1; }
  DEST="$DBDIR/$NAME"
  if [[ -s "$DEST/hash.k2d" ]]; then
    ok "$NAME already installed"
  else
    avail=$(df -BG --output=avail "$DBDIR" | tail -1 | tr -dc 0-9)
    AR="$DEST.tar.gz"
    if [[ -n "$TMPD" ]]; then
      # a drive that is not plugged in is an empty folder of WSL's own disk: /mnt/i must be a real mount
      if [[ "$TMPD" =~ ^/mnt/[a-z](/|$) ]] && ! mountpoint -q "${TMPD:0:6}"; then
        bad "${TMPD:0:6} is not mounted — the archive would land on the WSL disk"; exit 1
      fi
      mkdir -p "$TMPD" || { bad "cannot create $TMPD"; exit 1; }
      AR="$TMPD/$NAME.tar.gz"
    fi
    URL="https://genome-idx.s3.amazonaws.com/kraken/$NAME.tar.gz"
    size=$(curl -fsIL --retry 3 "$URL" 2>/dev/null | tr -d '\r' | awk 'tolower($1)=="content-length:"{n=$2} END{printf "%d", n/1073741824+1}')
    # the .k2d files pack to about three quarters of their size
    need=$(( ${size:-0} * 14 / 10 )); [[ -z "$TMPD" ]] && need=$(( need + ${size:-0} ))
    if (( ${size:-0} > 1 && avail < need + 10 )); then
      bad "$NAME needs about ${need} GB in $DBDIR and ${avail} GB are free$([[ -z "$TMPD" ]] && echo ' — --tmp-dir DIR puts the archive on another drive')"; exit 1
    fi
    H=$(host_drive); hf=$(host_free "$H")
    [[ -n "$hf" ]] && echo "  the WSL disk is a file on ${H^^}: — ${hf} GB free there; this stops by itself under ${HOST_MIN} GB"
    [[ -n "$hf" ]] && (( hf < HOST_MIN )) && { bad "${H^^}: has only ${hf} GB free"; exit 1; }
    echo "  downloading $NAME (newest, ~${size:-?} GB) to $(dirname "$AR") — ${avail} GB free in $DBDIR"
    mkdir -p "$DEST"
    guarded "$H" curl -fL --retry 5 -C - -o "$AR" "$URL"; rc=$?
    (( rc == 99 )) && { bad "stopped: ${H^^}: fell under ${HOST_MIN} GB. Move files off that drive, then run this again (it resumes)"; exit 1; }
    (( rc == 0 )) || { bad "download failed — re-run to resume"; exit 1; }
    echo "  unpacking into $DEST"
    guarded "$H" tar -xzf "$AR" -C "$DEST"; rc=$?
    if (( rc != 0 )); then
      rm -rf "$DEST"                       # half an index looks installed
      (( rc == 99 )) && bad "stopped: ${H^^}: fell under ${HOST_MIN} GB; what was unpacked is removed, the archive is kept in $(dirname "$AR")" \
                     || bad "unpack failed — the archive is kept: $AR"
      exit 1
    fi
    rm -f "$AR"; ok "$NAME unpacked"
  fi
  python3 - "$DBP" "$DEST" <<'PY'
import json, sys, pathlib
p = pathlib.Path(sys.argv[1]); d = json.loads(p.read_text()) if p.exists() else {}
d["kraken2_db"] = sys.argv[2]
p.write_text(json.dumps(d, indent=2))
PY
  ok "registered as kraken2_db"
  # The number that has to fit is the index itself: Kraken 2 loads the .k2d
  # files and little else. Saying so here, once, beats finding out when a run
  # crawls or the kernel kills it.
  python3 - "$DEST" <<'PY'
import pathlib, sys
d = pathlib.Path(sys.argv[1])
idx = sum(f.stat().st_size for f in d.glob("*.k2d")) / 1e9
ram = 0.0
try:
    for line in open("/proc/meminfo"):
        if line.startswith("MemTotal:"):
            ram = int(line.split()[1]) / 1e6
except OSError:
    pass
print(f"  index {idx:.0f} GB of .k2d files; this computer has {ram:.0f} GB of RAM")
if ram and idx + 4 > ram:
    print("  It will NOT fit in memory. Tick \"Read the index from disk\" in the form")
    print("  (the pipeline also turns it on by itself) and keep the index on an SSD —")
    print("  on a spinning disk this is slow enough to not be worth running.")
else:
    print("  It fits in memory — leave \"Read the index from disk\" off for full speed.")
PY
  ls "$DEST" | grep -c kmer_distrib | xargs -I{} echo "  Bracken read lengths available: {}"
fi

if [[ $HOST == 1 ]]; then
  step "Human host index (hostile)"
  # hostile calls bowtie2 / minimap2 by name: the env's bin folder has to be on PATH
  export PATH="$EBIN:$PATH"
  "$EBIN/hostile" index fetch --name human-t2t-hla --bowtie2 && ok "Bowtie2 index (Illumina)" \
    || warn "Bowtie2 index not fetched — it downloads on the first run that needs it"
  "$EBIN/hostile" index fetch --name human-t2t-hla --minimap2 && ok "Minimap2 index (Nanopore)" \
    || warn "Minimap2 index not fetched — it downloads on the first run that needs it"
fi
if [[ $MAGS == 1 ]]; then
  step "MAG tools (env ngamp-mags)"
  MB="$BASE/envs/ngamp-mags/bin"
  if [[ -x "$MB/megahit" && -x "$MB/metabat2" ]]; then
    ok "already installed"
  else
    $CONDA create -y -n ngamp-mags -c conda-forge -c bioconda megahit metabat2 samtools minimap2 \
      || { bad "conda env ngamp-mags failed"; exit 1; }
    ok "env ngamp-mags created"
  fi
  "$MB/megahit" --version 2>&1 | head -1
  [[ -x "$MB/jgi_summarize_bam_contig_depths" ]] && ok "metabat2 + jgi_summarize_bam_contig_depths" \
    || bad "jgi_summarize_bam_contig_depths missing"
fi
if [[ $AMR == 1 ]]; then
  step "AMRFinderPlus 4.x (env ngamp-amr)"
  AB="$BASE/envs/ngamp-amr/bin"
  if [[ -x "$AB/amrfinder" ]]; then
    ok "already installed ($("$AB/amrfinder" --version 2>/dev/null | tail -1))"
  else
    # its own env: the WGS pipeline's ngamp-wgs (AMRFinderPlus 3.12) is left as it is
    $CONDA create -y -n ngamp-amr -c conda-forge -c bioconda "ncbi-amrfinderplus>=4.2" \
      || { bad "conda env ngamp-amr failed"; exit 1; }
    ok "env ngamp-amr created"
  fi
  # into the env's own share folder: `amrfinder -u` would follow $CONDA_PREFIX, which is the
  # base env when this runs from (base), and put the database outside ngamp-amr
  ADB="$BASE/envs/ngamp-amr/share/amrfinderplus/data"
  mkdir -p "$ADB"
  PATH="$AB:$PATH" CONDA_PREFIX="$BASE/envs/ngamp-amr" "$AB/amrfinder_update" -d "$ADB" \
    || { bad "database download failed — re-run: setup_shotgun.sh --amr"; exit 1; }
  ok "database $(cat "$BASE"/envs/ngamp-amr/share/amrfinderplus/data/latest/version.txt 2>/dev/null)"
fi
if [[ $FUNC == 1 ]]; then
  step "HUMAnN 3.9 + MetaPhlAn 4.1.1 (env ngamp-func)"
  FB="$BASE/envs/ngamp-func/bin"
  # an env whose python cannot import humann is broken, whatever bin/ holds: with python
  # pinned to 3.10 conda put bioconda's humann 3.9 (built for py312 only) in a site-packages
  # the env's python never reads — "ModuleNotFoundError: No module named 'humann'"
  func_ok(){ [[ -x "$FB/humann" && -x "$FB/metaphlan" ]] && "$FB/python" -c "import humann, metaphlan" 2>/dev/null; }
  if func_ok; then
    ok "already installed"
  else
    if [[ -d "$BASE/envs/ngamp-func" ]]; then
      warn "env ngamp-func is broken (python cannot import humann) — creating it again"
      $CONDA env remove -y -n ngamp-func >/dev/null 2>&1 || rm -rf "$BASE/envs/ngamp-func"
    fi
    # pinned: HUMAnN 3.9 works only with MetaPhlAn 4.1.1 and the vJun23 database
    # ("metaphlan=4.1" resolves to 4.1.2, which does not); python 3.12 because bioconda
    # builds humann 3.9 for py312 only
    $CONDA create -y -n ngamp-func -c conda-forge -c bioconda python=3.12 humann=3.9 metaphlan=4.1.1 \
      || { bad "conda env ngamp-func failed"; exit 1; }
    func_ok || { bad "env ngamp-func created but python cannot import humann / metaphlan"; exit 1; }
    ok "env ngamp-func created"
  fi
  "$FB/humann" --version 2>&1 | head -1
  "$FB/metaphlan" --version 2>&1 | tail -1
  mkdir -p "$FDIR" || { bad "cannot create $FDIR"; exit 1; }
  FDIR="$(cd "$FDIR" && pwd)"
  # the mark is written only after a part downloaded and unpacked in full, and BESIDE its folder: HUMAnN
  # refuses a database folder holding any file that is not its own. A download
  # cut short (WSL stopped, disk full) is fetched again instead of looking installed
  have(){ [[ -f "$FDIR/$1/.complete" ]] && mv -f "$FDIR/$1/.complete" "$FDIR/.$1.complete"; [[ -f "$FDIR/.$1.complete" ]]; }
  if ! (have chocophlan && have uniref && have utility_mapping && have metaphlan); then
    # one download at a time and the archive deleted after unpacking: the peak is the final
    # size (~50 GB) plus the largest archive (~20 GB)
    used=$(du -s -BG "$FDIR" 2>/dev/null | cut -f1 | tr -dc 0-9); used=${used:-0}
    need=$(( 80 - used )); (( need < 10 )) && need=10
    free=$(df -BG --output=avail "$FDIR" | tail -1 | tr -dc 0-9)
    if (( free < need )); then
      bad "only ${free} GB free in $FDIR, need ${need} GB — choose another place: --func-db-dir DIR"
      exit 1
    fi
    ok "${free} GB free in $FDIR"
  fi
  tidy(){ find "$FDIR" -maxdepth 2 \( -name '*.tar.gz' -o -name '*.tar' -o -name '*.tar.bz2' \) -size +1M -delete 2>/dev/null; }
  for spec in "chocophlan full" "uniref uniref90_diamond" "utility_mapping full"; do
    set -- $spec
    if have "$1"; then ok "$1 already in $FDIR/$1"; continue; fi
    step "HUMAnN database: $1 ($2)"
    [[ -d "$FDIR/$1" ]] && { warn "$FDIR/$1 is incomplete — downloading it again"; rm -rf "$FDIR/$1"; }
    PATH="$FB:$PATH" "$FB/humann_databases" --download "$1" "$2" "$FDIR" --update-config no \
      || { bad "$1 download failed — re-run: setup_shotgun.sh --func --func-db-dir $FDIR"; tidy; exit 1; }
    tidy
    date +%F > "$FDIR/.$1.complete"
    ok "$1 $(du -sh "$FDIR/$1" | cut -f1)"
  done
  if have metaphlan && ls "$FDIR/metaphlan/$MPA_INDEX"*.bt2l >/dev/null 2>&1; then
    ok "MetaPhlAn database $MPA_INDEX already in $FDIR/metaphlan"
  else
    step "MetaPhlAn database $MPA_INDEX"
    mkdir -p "$FDIR/metaphlan"
    PATH="$FB:$PATH" "$FB/metaphlan" --install --index "$MPA_INDEX" --bowtie2db "$FDIR/metaphlan" \
      --nproc "$(nproc)" || { bad "MetaPhlAn database failed — re-run: setup_shotgun.sh --func --func-db-dir $FDIR"; tidy; exit 1; }
    tidy
    ls "$FDIR/metaphlan/$MPA_INDEX"*.bt2l >/dev/null 2>&1 && [[ -f "$FDIR/metaphlan/$MPA_INDEX.pkl" ]] \
      || { bad "MetaPhlAn database incomplete — re-run: setup_shotgun.sh --func --func-db-dir $FDIR"; exit 1; }
    date +%F > "$FDIR/.metaphlan.complete"
    ok "metaphlan $(du -sh "$FDIR/metaphlan" | cut -f1)"
  fi
  python3 - "$FDIR" "$DBP" "$MPA_INDEX" "$("$FB/humann" --version 2>&1 | head -1)" "$("$FB/metaphlan" --version 2>&1 | tail -1)" <<'PY'
import json, sys, time, pathlib
d, dbp, idx, hv, mv = sys.argv[1:6]
info = {"db_dir": d, "chocophlan": f"{d}/chocophlan", "uniref": f"{d}/uniref",
        "utility_mapping": f"{d}/utility_mapping", "metaphlan_db": f"{d}/metaphlan",
        "metaphlan_index": idx, "humann": hv.strip(), "metaphlan": mv.strip(),
        "installed": time.strftime("%Y-%m-%d")}
pathlib.Path(d, "humann_db.json").write_text(json.dumps(info, indent=1))
p = pathlib.Path(dbp)
cur = json.loads(p.read_text()) if p.exists() else {}
cur["humann_db"] = d
p.parent.mkdir(parents=True, exist_ok=True)
p.write_text(json.dumps(cur, indent=2))
print(f"  db_paths.json: humann_db = {d}")
PY
  ok "HUMAnN ready — tick Function (HUMAnN) in the shotgun form, step 4"
fi
echo ""
ok "Done. No backend restart needed for tools or indexes."
