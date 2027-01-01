"""A small app for deseq2_blood: a page in your web browser, served by and only to this computer.

Start it with `deseq2-blood`, or `python -m deseq2_blood.app`. Files are read into memory and never leave the computer.
"""
import argparse
import hmac
import json
import pathlib
import secrets
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from socketserver import TCPServer

from .. import __version__
from .study import Study

HERE = pathlib.Path(__file__).resolve().parent
PAGES = {
    "/": ("index.html", "text/html"), "/app.css": ("app.css", "text/css"), "/app.js": ("app.js", "text/javascript"),
    "/plots.js": ("plots.js", "text/javascript"), "/icon.svg": ("icon.svg", "image/svg+xml"),
}
MOST_BYTES = 2**30
MOST_STUDIES = 4


class Server(ThreadingHTTPServer):
    daemon_threads = True
    # On Windows, the option behind this would let another program use the same port.
    allow_reuse_address = sys.platform != "win32"

    def __init__(self, port=0):
        super().__init__(("127.0.0.1", port), Handler)
        # Only a page opened with this key may ask for anything, not other websites or other users of this computer.
        self.key = secrets.token_urlsafe(24)
        self.studies = {}
        self.lock = threading.Lock()

    def server_bind(self):
        # Without HTTPServer's look-up of this computer's full name, which can take half a minute on a Mac.
        TCPServer.server_bind(self)
        self.server_name, self.server_port = self.server_address

    @property
    def address(self):
        return f"http://127.0.0.1:{self.server_port}/#{self.key}"

    def keep(self, study):
        name = secrets.token_hex(8)
        with self.lock:
            self.studies[name] = study
            while len(self.studies) > MOST_STUDIES:
                del self.studies[next(iter(self.studies))]
        return name

    def find(self, name):
        study = self.studies.get(name)
        if study is None:
            raise ValueError("The app no longer has these files. Choose them again.")
        return study


class Handler(BaseHTTPRequestHandler):
    server_version = f"deseq2-blood/{__version__}"
    sys_version = ""

    def do_GET(self):
        if not self._is_local():
            return
        if self.path not in PAGES:
            return self._send(404, b"Not found", "text/plain")
        file, kind = PAGES[self.path]
        self._send(200, (HERE / file).read_bytes(), kind)

    def do_POST(self):
        if not self._is_local():
            return
        if not hmac.compare_digest(self.headers.get("X-Key", "").encode(), self.server.key.encode()):
            return self._say(403, {"problem": "This page is from an earlier start of the app. Use the page that opened last."})
        try:
            size = int(self.headers.get("Content-Length", ""))
        except ValueError:
            size = -1
        if not 0 <= size <= MOST_BYTES:
            self.close_connection = True
            return self._say(413, {"problem": "The files are too large for the app. Use the Python package instead."})
        body = self.rfile.read(size)
        try:
            if self.path == "/api/files":
                # The counts file, then the samples file; the header says where the first one ends.
                end = int(self.headers["X-Counts-Size"])
                self._open(body[:end], body[end:])
            elif self.path == "/api/example":
                self._open((HERE / "example_counts.tsv").read_bytes(), (HERE / "example_samples.tsv").read_bytes())
            elif self.path == "/api/run":
                request = json.loads(body)
                self._say(200, self.server.find(request.pop("study")).run(**request))
            elif self.path == "/api/table":
                results = self.server.find(json.loads(body)["study"]).results
                self._send(200, results.to_csv(na_rep="NA", lineterminator="\n").encode(), "text/csv")
            else:
                self._say(404, {"problem": "Not found"})
        except ValueError as problem:
            self._say(400, {"problem": str(problem)})
        except Exception as problem:
            self.log_error("%s: %s", type(problem).__name__, problem)
            self._say(500, {"problem": f"Something went wrong in the app: {problem}"})

    def _open(self, counts, samples):
        study = Study(counts, samples)
        self._say(200, {"study": self.server.keep(study), **study.describe()})

    def _is_local(self):
        """Refuses requests that reached this computer under another name, as a website could arrange."""
        if self.headers.get("Host") in (f"127.0.0.1:{self.server.server_port}", f"localhost:{self.server.server_port}"):
            return True
        self.close_connection = True
        self._send(403, b"Forbidden", "text/plain")
        return False

    def _say(self, status, answer):
        self._send(status, json.dumps(answer, allow_nan=False).encode(), "application/json")

    def _send(self, status, body, kind):
        self.send_response(status)
        self.send_header("Content-Type", kind + "; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Content-Security-Policy", "default-src 'none'; script-src 'self'; style-src 'self'; img-src 'self' blob:; "
                         "connect-src 'self'; frame-ancestors 'none'; base-uri 'none'; form-action 'none'")
        self.end_headers()
        self.wfile.write(body)

    def log_request(self, *_):
        pass


def main(arguments=None):
    parser = argparse.ArgumentParser(prog="deseq2-blood", description="Opens the deseq2-blood app in your web browser.")
    parser.add_argument("--port", type=int, default=0, help="the port to use; any free one if left out")
    parser.add_argument("--no-browser", action="store_true", help="only print the address")
    parser.add_argument("--version", action="version", version=__version__)
    options = parser.parse_args(arguments)
    try:
        server = Server(options.port)
    except OSError as problem:
        parser.exit(1, f"The app could not start on port {options.port}: {problem}\n")
    print(f"deseq2-blood is running at {server.address}\nKeep this window open while you use it. Press Ctrl+C to stop.", flush=True)
    if not options.no_browser:
        webbrowser.open(server.address)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
