"""
NextGen-Amplicon — Auto Update System
Checks GitHub (public repo) for new versions and applies updates.
No GitHub token required — repo is public.
"""
import json, subprocess, os, re
from pathlib import Path
from urllib import request, error
from urllib.request import Request

REPO       = "bosskub121212/NextGen-amplicon"
REPO_URL   = f"https://github.com/{REPO}.git"
APP_DIR    = Path(__file__).parent.parent
VER_FILE   = APP_DIR / "version.json"
TOKEN_FILE = Path.home() / ".config" / "amplicon" / "github_token"

# ── Token helpers (optional — only needed for private repos) ──
def get_token() -> str:
    if TOKEN_FILE.exists():
        return TOKEN_FILE.read_text().strip()
    return os.getenv("GITHUB_TOKEN", "")

def save_token(token: str):
    TOKEN_FILE.parent.mkdir(parents=True, exist_ok=True)
    TOKEN_FILE.write_text(token.strip())
    TOKEN_FILE.chmod(0o600)

# ── Version helpers ───────────────────────────────────────────
def get_local_version() -> dict:
    try:
        return json.loads(VER_FILE.read_text())
    except Exception:
        return {"version": "0.0.0", "release_date": "", "changelog": ""}

def _parse_version(v) -> tuple:
    """
    Turn '2.7.10' into (2, 7, 10) so versions compare numerically.

    A plain string comparison gets two common cases wrong:
      '2.7.2' != '2.7.1'   -> "update available" even when local is NEWER,
                              which is the normal state on the dev machine
                              between deploying locally and pushing.
      '2.7.9' > '2.7.10'   -> lexicographic order puts 9 above 10, so a real
                              update would be missed once the patch number
                              reaches double digits.
    Non-numeric junk degrades to 0 rather than raising.
    """
    parts = []
    for chunk in str(v or "").strip().lstrip("vV").split("."):
        digits = ""
        for ch in chunk:
            if ch.isdigit():
                digits += ch
            else:
                break
        parts.append(int(digits) if digits else 0)
    return tuple(parts) if parts else (0,)


def _compare_versions(a, b) -> int:
    """-1 if a < b, 0 if equal, 1 if a > b (zero-padded to equal length)."""
    ta, tb = _parse_version(a), _parse_version(b)
    n = max(len(ta), len(tb))
    ta = ta + (0,) * (n - len(ta))
    tb = tb + (0,) * (n - len(tb))
    return (ta > tb) - (ta < tb)


def _remote_head_sha(timeout: float = 8.0) -> str:
    """The commit main points at on GitHub now (git ls-remote: never cached), '' when git or the
    network is unavailable."""
    try:
        r = subprocess.run(["git", "ls-remote", REPO_URL, "refs/heads/main"], capture_output=True,
                           text=True, timeout=timeout, env=dict(os.environ, GIT_TERMINAL_PROMPT="0"))
        m = re.match(r"([0-9a-f]{40})\s", r.stdout or "")
        return m.group(1) if r.returncode == 0 and m else ""
    except Exception:
        return ""


def _fetch_remote_version() -> dict:
    """Fetch version.json from public GitHub repo — no token needed.
    v2.68.1: read at the commit main points at (raw.githubusercontent.com/<repo>/<sha>/…): the
    …/main/… address is cached by GitHub's CDN for 5 minutes, so a push did not show as an update
    until then. Falls back to …/main/… when git ls-remote cannot answer."""
    sha = _remote_head_sha()
    url = f"https://raw.githubusercontent.com/{REPO}/{sha or 'main'}/version.json"
    req = Request(url, headers={
        "User-Agent": "NextGen-Amplicon-Updater/1.0",
        "Cache-Control": "no-cache",
    })
    with request.urlopen(req, timeout=8) as resp:
        return json.loads(resp.read().decode())

def _first_sentence(text: str, limit: int = 200) -> str:
    t = " ".join(str(text or "").split())
    m = re.search(r"^(.{1,%d}?[.!?])(\s|$)" % limit, t)
    return m.group(1) if m else (t[:limit].rstrip() + ("…" if len(t) > limit else ""))


def release_notes(vj: dict, since: str, limit: int = 5, upto: str = "") -> list:
    """What changed after version `since`, newest first: [{version, date, items}] from version.json's chain
    (its short Thai "highlights", or the first sentence of the changelog)."""
    out, cur = [], vj
    while isinstance(cur, dict) and cur.get("version") and len(out) < limit:
        if _compare_versions(cur["version"], since) <= 0:
            break
        if upto and _compare_versions(cur["version"], upto) > 0:       # newer than what was installed
            cur = cur.get("previous")
            continue
        hl = cur.get("highlights")
        items = [str(h) for h in hl if str(h).strip()] if isinstance(hl, list) and hl else [_first_sentence(cur.get("changelog", ""))]
        out.append({"version": cur["version"], "date": cur.get("release_date", ""), "items": items})
        cur = cur.get("previous")
    return out


def local_release_notes(since: str, upto: str = "") -> list:
    try:
        return release_notes(json.loads((APP_DIR / "version.json").read_text(encoding="utf-8")), since, upto=upto)
    except Exception:
        return []


# ── Public API ────────────────────────────────────────────────
def check_update() -> dict:
    """Compare local version.json with remote. Returns update info."""
    try:
        remote    = _fetch_remote_version()
        local     = get_local_version()
        cmp       = _compare_versions(remote.get("version"), local.get("version"))
        available = cmp > 0          # only when the remote is genuinely NEWER
        return {
            "available":       available,
            "current_version": local.get("version"),
            "latest_version":  remote.get("version"),
            "release_date":    remote.get("release_date", ""),
            "changelog":       remote.get("changelog", ""),
            "notes":           release_notes(remote, local.get("version") or "0") if available else [],
            # True on a dev machine that has deployed locally but not pushed yet.
            # Surfaced so the UI can say "unpublished changes" instead of
            # pretending everything is in sync.
            "local_is_newer":  cmp < 0,
        }
    except error.HTTPError as e:
        # 429 (rate-limited) and 5xx (transient GitHub/CDN hiccup) are not
        # something the user can act on and not a real problem with the app —
        # skip silently instead of showing a scary red error banner. Only
        # surface genuinely actionable errors (404 = repo/branch moved, etc).
        if e.code == 429 or e.code >= 500:
            return {"available": False}
        return {"available": False, "error": f"http_{e.code}", "message": f"GitHub error {e.code}"}
    except Exception as e:
        # Network hiccups (DNS, timeout, offline) are equally not actionable —
        # skip silently too rather than nagging on every transient blip.
        return {"available": False}


def apply_update() -> dict:
    """Run git pull + npm install + npm build. Returns step-by-step results."""
    steps = []

    # ── Set public HTTPS remote (no token needed) ─────────────
    subprocess.run(
        ["git", "remote", "set-url", "origin", REPO_URL],
        cwd=APP_DIR, capture_output=True
    )

    # ── git pull ──────────────────────────────────────────────
    r = subprocess.run(
        ["git", "pull", "origin", "main"],
        cwd=APP_DIR, capture_output=True, text=True, timeout=60
    )
    steps.append({
        "step":    "git pull",
        "success": r.returncode == 0,
        "output":  (r.stdout + r.stderr).strip()
    })
    if r.returncode != 0:
        return {"success": False, "steps": steps}

    # ── npm install (pick up new packages) ────────────────────
    npm_cmd = "source ~/.nvm/nvm.sh 2>/dev/null || true; npm install --legacy-peer-deps"
    r2 = subprocess.run(
        ["bash", "-lc", npm_cmd],
        cwd=APP_DIR / "frontend", capture_output=True, text=True, timeout=120
    )
    steps.append({
        "step":    "npm install",
        "success": r2.returncode == 0,
        "output":  (r2.stdout + r2.stderr).strip()[-300:]
    })

    # ── npm build ─────────────────────────────────────────────
    r3 = subprocess.run(
        ["bash", "-lc", "source ~/.nvm/nvm.sh 2>/dev/null || true; npm run build"],
        cwd=APP_DIR / "frontend", capture_output=True, text=True, timeout=180
    )
    steps.append({
        "step":    "npm build",
        "success": r3.returncode == 0,
        "output":  (r3.stdout + r3.stderr).strip()[-300:]
    })

    return {
        "success": True,
        "steps":   steps,
        "message": "Update complete — please restart the app to apply changes."
    }
