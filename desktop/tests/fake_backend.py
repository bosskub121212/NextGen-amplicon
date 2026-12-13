#!/usr/bin/env python3
"""A stand-in for the app's backend, for the launcher's tests: /version, /license/*, /jobs."""
import json, sys
from http.server import BaseHTTPRequestHandler, HTTPServer

STATE = {"licensed": False}


class H(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def _send(self, obj, code=200):
        b = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(b)))
        self.end_headers()
        self.wfile.write(b)

    def do_GET(self):
        if self.path == "/version":
            return self._send({"version": "2.47.0"})
        if self.path == "/license/status":
            return self._send({"status": "active" if STATE["licensed"] else "no_license", "message": "No licence"})
        if self.path == "/license/machine-id":
            return self._send({"machine_id": "3f9a12c4ab"})
        if self.path == "/desktop/launcher.json":
            import hashlib
            return self._send({"version": "9.9.9", "sha256": hashlib.sha256(b"EXE-BYTES").hexdigest(), "size": 9})
        if self.path == "/desktop/NextGen-Amplicon.exe":
            self.send_response(200)
            self.send_header("Content-Type", "application/octet-stream")
            self.send_header("Content-Length", "9")
            self.end_headers()
            return self.wfile.write(b"EXE-BYTES")
        if self.path == "/server/status":
            return self._send({"enabled": True, "nickname": "FAKE", "version": "2.59.0", "user": None})
        if self.path == "/srv/jobs" and "ngamp_session=tok123" not in (self.headers.get("Cookie") or ""):
            return self._send({"detail": "login"}, 401)
        if self.path in ("/jobs", "/srv/jobs"):
            return self._send({"jobs": [{"job_id": "a1", "job_name": "U2BI-188", "status": "running", "progress": 40,
                                         "step_label": "Taxonomy"}]})
        self._send({"error": "not found"}, 404)

    def do_POST(self):
        n = int(self.headers.get("Content-Length") or 0)
        body = json.loads(self.rfile.read(n) or b"{}")
        if self.path == "/license/activate":
            STATE["licensed"] = body.get("license_key") == "NG-KEY"
            return self._send({"status": "active" if STATE["licensed"] else "invalid"})
        self._send({"error": "not found"}, 404)


if __name__ == "__main__":
    HTTPServer(("127.0.0.1", int(sys.argv[1])), H).serve_forever()
