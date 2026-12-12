#!/usr/bin/env bash
# Build the Windows launcher / installer (one exe, two names) with Mono's C# compiler, and run its tests.
#   bash desktop/build.sh test     core tests under Mono (with a fake backend)
#   bash desktop/build.sh          tests, then build out/NextGen-Amplicon.exe + out/NextGen-Amplicon-Setup.exe
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"
L="$D/launcher"
OUT="$D/out"
mkdir -p "$OUT"
# Compile against the .NET Framework 4.8 reference assemblies (what Windows 10/11 has), NOT Mono's own
# libraries: Mono has newer overloads (e.g. String.Split(char, options)) that .NET Framework 4.8 lacks, and a
# build against them fails on Windows with "Method not found". Downloaded once from nuget.org.
NET48="${NET48_REFS:-$HOME/.cache/net48-refs}"
if [[ ! -f "$NET48/mscorlib.dll" ]]; then
  mkdir -p "$NET48.tmp"
  curl -fsSL -o "$NET48.tmp/ref.zip" \
    "https://www.nuget.org/api/v2/package/Microsoft.NETFramework.ReferenceAssemblies.net48/1.0.3"
  python3 -c "import zipfile,sys;zipfile.ZipFile(sys.argv[1]).extractall(sys.argv[2])" "$NET48.tmp/ref.zip" "$NET48.tmp/pkg"
  mkdir -p "$NET48"; cp "$NET48.tmp/pkg/build/.NETFramework/v4.8/"*.dll "$NET48/"; rm -rf "$NET48.tmp"
fi
# WebView2 (the program's own window): the SDK's .NET libraries and native loader, from nuget.org once;
# they are put INSIDE the exe as resources (MainWindow.cs unpacks them), so the exe stays one file.
WV2_VER="${WV2_VER:-1.0.4370.26}"
WV2="${WV2_DIR:-$HOME/.cache/webview2-$WV2_VER}"
if [[ ! -f "$WV2/lib/net462/Microsoft.Web.WebView2.WinForms.dll" ]]; then
  mkdir -p "$WV2.tmp"
  curl -fsSL -o "$WV2.tmp/wv2.zip" "https://www.nuget.org/api/v2/package/Microsoft.Web.WebView2/$WV2_VER"
  python3 -c "import zipfile,sys;zipfile.ZipFile(sys.argv[1]).extractall(sys.argv[2])" "$WV2.tmp/wv2.zip" "$WV2"
  rm -rf "$WV2.tmp"
fi
WV2_LIB="$WV2/lib/net462"
REFS="-nostdlib -noconfig -r:$NET48/mscorlib.dll -r:$NET48/System.dll -r:$NET48/System.Core.dll -r:$NET48/System.Web.Extensions.dll"
UI_REFS="$REFS -r:$NET48/System.Windows.Forms.dll -r:$NET48/System.Drawing.dll"

mcs -nologo -langversion:7 -target:exe -out:"$OUT/coretests.exe" $REFS "$L/Core.cs" "$L/tests/CoreTests.cs"
PORT=$(( 20000 + RANDOM % 20000 ))
python3 "$D/tests/fake_backend.py" "$PORT" & FB=$!
trap 'kill $FB 2>/dev/null || true' EXIT
for _ in $(seq 1 30); do curl -s "http://127.0.0.1:$PORT/version" >/dev/null 2>&1 && break; sleep 0.2; done
mono "$OUT/coretests.exe" "http://127.0.0.1:$PORT"
[[ "${1:-}" == "test" ]] && exit 0

UI_SRC=$(ls "$L"/*.cs)
# note: mcs accepts -win32manifest but does not embed it (the exe has no manifest); DPI is handled in code (Dpi.Sharp)
mcs -nologo -langversion:7 -target:winexe -platform:anycpu -optimize+ -codepage:utf8 \
    -win32icon:"$L/icon.ico" -win32manifest:"$L/app.manifest" \
    -resource:"$L/logo96.png",logo96.png \
    -r:"$WV2_LIB/Microsoft.Web.WebView2.Core.dll" -r:"$WV2_LIB/Microsoft.Web.WebView2.WinForms.dll" \
    -resource:"$WV2_LIB/Microsoft.Web.WebView2.Core.dll",Microsoft.Web.WebView2.Core.dll \
    -resource:"$WV2_LIB/Microsoft.Web.WebView2.WinForms.dll",Microsoft.Web.WebView2.WinForms.dll \
    -resource:"$WV2/runtimes/win-x64/native/WebView2Loader.dll",WebView2Loader.x64.dll \
    -resource:"$WV2/runtimes/win-x86/native/WebView2Loader.dll",WebView2Loader.x86.dll \
    -out:"$OUT/NextGen-Amplicon.exe" $UI_REFS $UI_SRC
cp "$OUT/NextGen-Amplicon.exe" "$OUT/NextGen-Amplicon-Setup.exe"
ls -la "$OUT"/*.exe
