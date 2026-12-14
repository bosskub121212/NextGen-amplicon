#!/usr/bin/env python3
"""v2.60: the 3D Home file and the self-updating exe — the files that ship, and the endpoints that hand them out."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS: list = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


def main():
    print("Desktop release: 3D Home + self-updating exe")
    ver = json.loads((ROOT / "version.json").read_text(encoding="utf-8"))["version"]
    lver = (ROOT / "desktop" / "launcher" / "VERSION").read_text(encoding="utf-8").strip()
    page = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    h3d = ROOT / "frontend-beta" / "home3d.js"
    check("3D Home: home3d.js built (three.js inside, licence notice kept)", h3d.is_file() and h3d.stat().st_size > 300_000
          and "NGHome3D" in h3d.read_text(encoding="utf-8", errors="ignore")
          and "three.js" in h3d.read_text(encoding="utf-8", errors="ignore")[:400])
    check("3D Home: its source is in the repo", (ROOT / "frontend-beta" / "home3d" / "home3d.src.js").is_file()
          and (ROOT / "frontend-beta" / "home3d" / "build.sh").is_file())
    check("3D Home: index.html loads it with the release version (cache)", f'HOME3D_V = "{ver}"' in page and "/beta/home3d.js?v=" in page)
    check("3D Home: 2D Home kept as the fallback", "H3D_FAILED = true" in page and "paintHome();" in page)
    check("3D Home: stopped when leaving the page", 'if(view.name !== "home") home3dStop();' in page)
    mw = (ROOT / "desktop" / "launcher" / "MainWindow.cs").read_text(encoding="utf-8")
    check("server switch: the header asks the program window and only through it",
          "deskSwitchAsk" in page and 'cmd: "switch"' in page and 'id="srvLoginSw"' in page and "chrome.webview" in page)
    check("server switch: the program answers only its own pages, only to saved servers / this PC / connect screen",
          "c.WebMessageReceived += OnMessage" in mw and "if (!Local(e.Source)) return;" in mw and "Switcher.ArgsFor(" in mw)
    rel = ROOT / "desktop" / "release"
    exe, info = rel / "NextGen-Amplicon.exe", rel / "launcher.json"
    ok = exe.is_file() and info.is_file()
    check("exe release: desktop/release/ has the exe and launcher.json", ok)
    if ok:
        j = json.loads(info.read_text(encoding="utf-8"))
        b = exe.read_bytes()
        check("exe release: launcher.json matches the exe (sha256, size)", j.get("sha256") == hashlib.sha256(b).hexdigest()
              and j.get("size") == len(b), j)
        check("exe release: built for the launcher's version (desktop/launcher/VERSION; bash desktop/build.sh release)",
              j.get("version") == lver, (j.get("version"), lver))
        check("exe release: the exe reports the same version", lver.encode("utf-16-le") in b or lver.encode() in b)
    import server_auth as SA
    check("endpoints: public in server mode (the exe updates itself before login)",
          SA.gate("/desktop/launcher.json", "GET", True, None) == "allow"
          and SA.gate("/desktop/NextGen-Amplicon.exe", "GET", True, None) == "allow")
    dd = (ROOT / "deploy_dev.sh").read_text(encoding="utf-8")
    check("deploy_dev.sh carries desktop/release/NextGen-Amplicon.exe (other .exe files stay out)",
          dd.find("--include 'release/NextGen-Amplicon.exe'") >= 0
          and dd.find("--include 'release/NextGen-Amplicon.exe'") < dd.find("--exclude '*.exe'"))
    src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    check("endpoints: a launcher.json without its exe (or another exe) is not offered", "exe does not match launcher.json" in src)
    check("endpoints: main.py serves desktop/release/", '@app.get("/desktop/launcher.json")' in src
          and '@app.get("/desktop/NextGen-Amplicon.exe")' in src and '"desktop" / "release"' in src)


if __name__ == "__main__":
    main()
    print("\n" + ("all desktop release checks passed" if not FAILS else f"{len(FAILS)} FAILED"))
    sys.exit(1 if FAILS else 0)
