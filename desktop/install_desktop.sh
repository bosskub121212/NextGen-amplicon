#!/usr/bin/env bash
# =============================================================================
#  install_desktop.sh — everything NextGen-Amplicon needs, in one go, for the Windows installer
#
#  Run inside WSL as the default user (the installer gives it password-less sudo for the run):
#    bash install_desktop.sh              install / carry on after a stop
#    bash install_desktop.sh --dry-run    list the steps only
#
#  Amplicon: every pipeline, environment and database. ONT WGS: tools, databases and read-based
#  taxonomy. The steps call the app's own setup scripts, which skip what is already in place.
#  Progress for the installer window:
#    @@STEP <n>/<N> <name> [skip]   @@PCT <0-100>   @@DONE   @@FAIL <name> <reason>
#  Steps that finished are listed in ~/.ngamp_install_state, so a re-run carries on where it stopped.
#  Test hooks: NGAMP_DESKTOP_STUB=1 runs no step (NGAMP_FAIL_STEP=<name> makes that one fail).
# =============================================================================
set -o pipefail
REPO="https://github.com/bosskub121212/NextGen-amplicon.git"
APP="$HOME/r16s-app"
STATE="$HOME/.ngamp_install_state"
DRY=0
[[ "${1:-}" == "--dry-run" ]] && DRY=1

#        name            weight  what
STEPS=( "repo           2  program from GitHub"
        "conda          3  conda (Miniforge: conda-forge + bioconda, no Anaconda terms) in ~/miniconda3"
        "base           32 system packages, R + packages, Python, QIIME2, Emu, PICRUSt2, Krona"
        "java           2  Java (FastQC, venneuler)"
        "extensions     8  ITS / COX1 / 18S / Tax4Fun2 / PacBio extras"
        "amplicon_tools 6  BLAST, FastQC, fastp, NanoPlot, report packages"
        "lulu           2  LULU (COI)"
        "amplicon_dbs   15 reference databases (SILVA 144 + 138.2, UNITE, PR2, NemaBase, MIDORI2, GTDB, fish mito, Tax4Fun2)"
        "wgs            15 ONT WGS tools and databases (Flye, Medaka, Bakta, CheckM2, GTDB, MOB-suite ...)"
        "wgs_readtax    13 ONT WGS read-based taxonomy (Centrifuge sized to the RAM, GOTTCHA2)"
        "check          2  final check" )
N=${#STEPS[@]}

run_step() {
  case "$1" in
    repo)
      if [[ -d "$APP/.git" ]]; then git -C "$APP" pull --ff-only
      elif [[ -d "$APP/backend" ]]; then echo "~/r16s-app exists without git: left as it is"
      else git clone "$REPO" "$APP"; fi ;;
    conda)
      if command -v conda >/dev/null 2>&1; then echo "conda already here: $(command -v conda)"
      else
        curl -fsSL https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh \
             -o /tmp/miniforge.sh && bash /tmp/miniforge.sh -b -u -p "$HOME/miniconda3" && rm -f /tmp/miniforge.sh \
          && "$HOME/miniconda3/bin/conda" init bash >/dev/null
      fi ;;
    base)           bash "$APP/install.sh" --yes ;;
    java)           sudo apt-get install -y -qq default-jdk-headless && sudo R CMD javareconf >/dev/null ;;
    extensions)     bash "$APP/install_extensions.sh" ;;
    amplicon_tools) bash "$APP/setup_amplicon_report.sh" ;;
    lulu)           bash "$APP/install_lulu.sh" ;;
    amplicon_dbs)   bash "$APP/download_databases.sh" --silva138 --gtdb --unite-euk --fishmito ;;
    wgs)            bash "$APP/setup_wgs.sh" ;;
    wgs_readtax)    bash "$APP/setup_wgs.sh" --readtax ;;
    check)
      out=$(bash "$APP/desktop/desktop_check.sh"); echo "$out"
      ! grep -q "^@@CHECK [a-z_]* fail" <<<"$out" ;;
  esac
}

# conda on PATH for every step (the scripts look for it there, then in ~/miniconda3)
conda_path() {
  local b
  for b in miniconda3 miniforge3 mambaforge anaconda3; do
    [[ -x "$HOME/$b/bin/conda" ]] && { export PATH="$HOME/$b/bin:$PATH"; return; }
  done
}
touch "$STATE" 2>/dev/null
done_before() { grep -qx "$1" "$STATE" 2>/dev/null; }
pct=0
i=0
for s in "${STEPS[@]}"; do
  i=$((i + 1))
  read -r name weight what <<<"$s"
  if [[ $DRY == 1 ]]; then
    echo "@@STEP $i/$N $name"; echo "  $what"
  elif done_before "$name"; then
    echo "@@STEP $i/$N $name skip"
  else
    echo "@@STEP $i/$N $name"
    echo "== $what"
    if [[ -n "${NGAMP_DESKTOP_STUB:-}" ]]; then
      [[ "${NGAMP_FAIL_STEP:-}" == "$name" ]] && rc=1 || rc=0
    else
      conda_path
      run_step "$name" 2>&1
      rc=$?
    fi
    if [[ $rc -ne 0 ]]; then
      echo "@@FAIL $name step '$name' stopped (exit $rc); run the installer again to carry on from here"
      exit 1
    fi
    echo "$name" >> "$STATE"
  fi
  pct=$((pct + weight))
  echo "@@PCT $pct"
done
echo "@@DONE"
exit 0
