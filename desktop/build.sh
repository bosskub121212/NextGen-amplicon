#!/usr/bin/env bash
# Build the Windows launcher / installer (one exe, two names) with Mono's C# compiler, and run its tests.
#   bash desktop/build.sh test     core tests under Mono (with a fake backend)
#   bash desktop/build.sh          tests, then build out/NextGen-Amplicon.exe + out/NextGen-Amplicon-Setup.exe
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"
L="$D/launcher"
OUT="$D/out"
mkdir -p "$OUT"
REFS="-r:System.dll -r:System.Core.dll -r:System.Web.Extensions.dll"
UI_REFS="$REFS -r:System.Windows.Forms.dll -r:System.Drawing.dll"

mcs -nologo -langversion:7 -target:exe -out:"$OUT/coretests.exe" $REFS "$L/Core.cs" "$L/tests/CoreTests.cs"
PORT=$(( 20000 + RANDOM % 20000 ))
python3 "$D/tests/fake_backend.py" "$PORT" & FB=$!
trap 'kill $FB 2>/dev/null || true' EXIT
for _ in $(seq 1 30); do curl -s "http://127.0.0.1:$PORT/version" >/dev/null 2>&1 && break; sleep 0.2; done
mono "$OUT/coretests.exe" "http://127.0.0.1:$PORT"
[[ "${1:-}" == "test" ]] && exit 0

UI_SRC=$(ls "$L"/*.cs)
mcs -nologo -langversion:7 -target:winexe -platform:anycpu -optimize+ -codepage:utf8 \
    -win32icon:"$L/icon.ico" -win32manifest:"$L/app.manifest" \
    -resource:"$L/logo96.png",logo96.png \
    -out:"$OUT/NextGen-Amplicon.exe" $UI_REFS $UI_SRC
cp "$OUT/NextGen-Amplicon.exe" "$OUT/NextGen-Amplicon-Setup.exe"
ls -la "$OUT"/*.exe
