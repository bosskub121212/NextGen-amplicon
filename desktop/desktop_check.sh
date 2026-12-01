#!/usr/bin/env bash
# =============================================================================
#  desktop_check.sh — the start-up checks of the Windows launcher (NextGen-Amplicon.exe)
#
#  One WSL call, a line per check, read by the launcher's start-up screen:
#    @@CHECK <id> <ok|fail> <text>      ids: app version venv env_amp env_r env_emu env_wgs databases
#    @@VERSION <x.y.z>
#  Always exits 0: the launcher decides what a failed check means.
# =============================================================================
APP="$HOME/r16s-app"
say() { echo "@@CHECK $1 $2 $3"; }

[[ -d "$APP/backend" ]] && say app ok "program folder ~/r16s-app" || say app fail "program folder ~/r16s-app not found"

VER=$(python3 -c "import json,sys;print(json.load(open(sys.argv[1]))['version'])" "$APP/version.json" 2>/dev/null)
[[ -n "$VER" ]] && say version ok "version $VER" || say version fail "version.json not readable"

[[ -e "$APP/venv/bin/uvicorn" ]] && say venv ok "backend environment (venv)" \
  || say venv fail "backend environment (venv) missing"

CONDA_BASE=""
for b in miniconda3 miniforge3 mambaforge anaconda3; do
  [[ -d "$HOME/$b/envs" ]] && { CONDA_BASE="$HOME/$b"; break; }
done
env_tool() {   # env_tool <id> <env> <tool> <label>
  if [[ -n "$CONDA_BASE" && -e "$CONDA_BASE/envs/$2/bin/$3" ]]; then say "$1" ok "conda env $2"
  else say "$1" fail "conda env $2 missing ($4)"; fi
}
env_tool env_amp ngamp-amp blastn "BLAST, FastQC, fastp, Krona"
if [[ -n "${NGAMP_SKIP_R:-}" ]]; then say env_r ok "R + DADA2 (not checked)"
elif command -v Rscript >/dev/null 2>&1 && \
     [[ "$(Rscript -e 'cat(requireNamespace("dada2", quietly=TRUE))' 2>/dev/null)" == "TRUE" ]]; then
  say env_r ok "R + DADA2"
else say env_r fail "R or the DADA2 package missing"; fi
env_tool env_emu emu emu "ONT 16S"
env_tool env_wgs ngamp-wgs flye "ONT WGS"

DBP="$APP/backend/databases/db_paths.json"
NDB=$(python3 - "$DBP" <<'PY' 2>/dev/null
import json, os, sys
d = json.load(open(sys.argv[1]))
print(sum(1 for v in d.values() if isinstance(v, str) and v and os.path.exists(v)))
PY
)
[[ "${NDB:-0}" -gt 0 ]] && say databases ok "$NDB databases registered" \
  || say databases fail "no database registered (backend/databases/db_paths.json)"

echo "@@VERSION ${VER:-unknown}"
exit 0
