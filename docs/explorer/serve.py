#!/usr/bin/env python3
"""Serve the WB-IntegrityAtlas Explorer (static files) on any interface.
Examples:
  python3 serve.py                       # 0.0.0.0:8000 (reachable from other machines)
  python3 serve.py --host 127.0.0.1      # this machine only
  python3 serve.py --host 0.0.0.0 --port 8080
Open http://<server-ip-or-name>:<port>/ in a browser. If the port is firewalled, use an SSH tunnel:
  ssh -L 8000:localhost:8000 user@server   then open http://localhost:8000/
"""
import argparse, functools, http.server, socket, os
ap = argparse.ArgumentParser(); ap.add_argument("--host", default="0.0.0.0"); ap.add_argument("--port", type=int, default=8000); a = ap.parse_args()
os.chdir(os.path.dirname(os.path.abspath(__file__)))
class H(http.server.SimpleHTTPRequestHandler):
    def end_headers(self): self.send_header("Cache-Control", "no-cache"); super().end_headers()
srv = http.server.ThreadingHTTPServer((a.host, a.port), H)
ip = socket.gethostbyname(socket.gethostname()) if a.host == "0.0.0.0" else a.host
print(f"WB-IntegrityAtlas Explorer: http://{ip}:{a.port}/   (Ctrl+C to stop; bound to {a.host})")
try: srv.serve_forever()
except KeyboardInterrupt: pass
