#!/usr/bin/env python3
"""LAN server mode — admin commands, run on the server itself (v2.57).

  venv/bin/python backend/server_admin.py status
  venv/bin/python backend/server_admin.py enable --results-root "D:\\NGS_Data\\Results" --nickname NGS2 --admin boss
  venv/bin/python backend/server_admin.py disable
  venv/bin/python backend/server_admin.py adduser NAME [--admin]
  venv/bin/python backend/server_admin.py passwd NAME
  venv/bin/python backend/server_admin.py deluser NAME

Restart the backend after enable / disable.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import server_auth as SA  # noqa: E402
import server_config as SC  # noqa: E402
import server_paths as SPATH  # noqa: E402


def _ask_password(who: str) -> str:
    """Twice; from the terminal when there is one, else two lines on stdin (scripts, tests)."""
    if sys.stdin.isatty():
        import getpass
        a = getpass.getpass(f"password for {who}: ")
        b = getpass.getpass("again: ")
    else:
        a = sys.stdin.readline().rstrip("\n")
        b = sys.stdin.readline().rstrip("\n")
    if not a or a != b:
        raise SystemExit("passwords empty or not the same — nothing changed")
    return a


def _print_status(d: Path) -> None:
    print(json.dumps(SC.load(d), indent=2, ensure_ascii=False))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="NextGen-Amplicon LAN server mode")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("status")
    en = sub.add_parser("enable")
    en.add_argument("--results-root", required=True, help=r'Windows folder for exported results, e.g. "D:\NGS_Data\Results"')
    en.add_argument("--nickname", default="")
    en.add_argument("--port", type=int, default=None)
    en.add_argument("--admin", default=None, help="create this admin user (asks for a password)")
    sub.add_parser("disable")
    au = sub.add_parser("adduser")
    au.add_argument("name")
    au.add_argument("--admin", action="store_true")
    sub.add_parser("passwd").add_argument("name")
    sub.add_parser("deluser").add_argument("name")
    a = ap.parse_args(argv)
    d = SC.ensure_dir(SC.SERVER_DIR)
    users = SA.UserStore(d / "users.json")
    sessions = SA.SessionStore(d / "sessions.json")
    try:
        return _run(a, d, users, sessions)
    except (ValueError, KeyError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


def _run(a, d, users, sessions) -> int:

    if a.cmd == "status":
        _print_status(d)
        return 0
    if a.cmd == "disable":
        cfg = SC.load(d)
        cfg["enabled"] = False
        SC.save(cfg, d)
        _print_status(d)
        print("Server mode is off. Restart the backend.")
        return 0
    if a.cmd == "adduser":
        users.add(a.name, _ask_password(a.name), role="admin" if a.admin else "user")
        print(f"user {a.name} added")
        return 0
    if a.cmd == "passwd":
        if a.name not in {u["name"] for u in users.list()}:
            raise KeyError(f"no user {a.name}")
        users.set_password(a.name, _ask_password(a.name))
        sessions.drop_user(a.name)
        print(f"password of {a.name} changed")
        return 0
    if a.cmd == "deluser":
        users.remove(a.name)
        sessions.drop_user(a.name)
        print(f"user {a.name} removed")
        return 0
    if a.cmd == "enable":
        if not SPATH.drive_exists(a.results_root):
            raise ValueError(f"results root {a.results_root}: this server has no such drive (or it is not a Windows path)")
        if a.admin:
            users.add(a.admin, _ask_password(a.admin), role="admin")
        if not users.has_admin():
            raise ValueError("no admin user yet — add one with --admin NAME")
        cfg = SC.load(d)
        cfg.update({"enabled": True, "results_root": a.results_root,
                    "nickname": a.nickname or cfg["nickname"]})
        if a.port:
            cfg["port"] = a.port
        SC.save(cfg, d)
        _print_status(d)
        print("Server mode is on. Restart the backend.")
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
