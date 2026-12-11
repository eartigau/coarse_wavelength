"""The window's server: a page, its JSON and the live log, on 127.0.0.1.

    coarsewave-gui [--folder FOLDER] [--port 8770] [--no-browser]

Standard library only (http.server, one thread per request). It listens on
the local machine alone.
"""
from __future__ import annotations

import argparse
import json
import mimetypes
import os
import platform
import shutil
import subprocess
import sys
import threading
import urllib.parse
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from .. import __version__
from ..log import add_listener, log
from ..session import Session

STATIC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "static")
STATE_FILE = os.path.expanduser("~/.coarsewave_gui.json")


class LogBuffer:
    """Every log line, numbered, for the page to fetch what it has not seen."""

    def __init__(self, keep: int = 20000):
        self.lines = []
        self.first = 0
        self.keep = keep
        self.lock = threading.Lock()

    def __call__(self, line: str, level: str) -> None:
        with self.lock:
            self.lines.append((line, level))
            if len(self.lines) > self.keep:
                drop = len(self.lines) - self.keep
                self.lines = self.lines[drop:]
                self.first += drop

    def since(self, n: int):
        with self.lock:
            start = max(0, n - self.first)
            return self.first + len(self.lines), self.lines[start:]


# ---------------------------------------------------------------------------
# choosing the data folder
# ---------------------------------------------------------------------------

DIALOG_TITLE = "Folder with the HC and FP files"
_dialog_lock = threading.Lock()


def native_folder_dialog(start: str) -> dict:
    """The system's folder chooser, shown by the machine that runs the server
    (the one in front of the user, the server listening on 127.0.0.1 only).

    Returns ``{"path": ...}``, ``{"cancelled": True}``, or ``{"native": False}``
    when there is none (no display, e.g. through an ssh tunnel; Windows): the
    page then shows its own folder list."""
    if not _dialog_lock.acquire(blocking=False):
        return {"busy": True}
    try:
        start = start if start and os.path.isdir(start) else os.path.expanduser("~")
        system = platform.system()
        if system == "Darwin" and shutil.which("osascript"):
            # the path goes in as an argument, never into the script's text
            script = ["on run argv", "activate",
                      f'POSIX path of (choose folder with prompt "{DIALOG_TITLE}" '
                      "default location ((item 1 of argv) as POSIX file))", "end run"]
            cmd = ["osascript"] + [a for line in script for a in ("-e", line)] + [start]
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
            if r.returncode == 0 and r.stdout.strip():
                return {"path": r.stdout.strip().rstrip("/") or "/"}
            if "-128" in r.stderr:          # the user pressed Cancel
                return {"cancelled": True}
            return {"native": False, "error": r.stderr.strip()}
        if system == "Linux" and (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")):
            if shutil.which("zenity"):
                cmd = ["zenity", "--file-selection", "--directory", f"--title={DIALOG_TITLE}",
                       f"--filename={start.rstrip('/')}/"]
            elif shutil.which("kdialog"):
                cmd = ["kdialog", "--title", DIALOG_TITLE, "--getexistingdirectory", start]
            else:
                return {"native": False}
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
            if r.returncode == 0 and r.stdout.strip():
                return {"path": r.stdout.strip()}
            if r.returncode == 1:
                return {"cancelled": True}
            return {"native": False, "error": r.stderr.strip()}
        return {"native": False}
    except (OSError, subprocess.SubprocessError) as exc:
        return {"native": False, "error": str(exc)}
    finally:
        _dialog_lock.release()


def _count_fits(path: str, cap: int = 5000):
    """FITS files directly in ``path`` (``None`` if unreadable); scans at most
    ``cap`` entries, then says ``more``."""
    n, seen = 0, 0
    try:
        with os.scandir(path) as it:
            for e in it:
                seen += 1
                if seen > cap:
                    return n, True
                if e.name.lower().endswith(".fits") and not e.name.startswith("."):
                    n += 1
    except OSError:
        return None, False
    return n, False


def list_folder(path: str) -> dict:
    """Subfolders of ``path`` and how many FITS files each holds (for the
    page's own folder list, where there is no system dialog)."""
    path = os.path.abspath(os.path.expanduser(path or "~"))
    while not os.path.isdir(path) and os.path.dirname(path) != path:
        path = os.path.dirname(path)
    names = []
    try:
        with os.scandir(path) as it:
            for e in it:
                if e.name.startswith("."):
                    continue
                try:
                    if e.is_dir():
                        names.append(e.name)
                except OSError:
                    continue
    except OSError as exc:
        return {"path": path, "parent": os.path.dirname(path), "dirs": [], "error": str(exc)}
    names.sort(key=str.lower)
    dirs = []
    for name in names[:1000]:
        n, more = _count_fits(os.path.join(path, name))
        dirs.append({"name": name, "nfits": n, "more": more})
    here, more = _count_fits(path)
    parent = os.path.dirname(path)
    return {"path": path, "parent": parent if parent != path else None, "dirs": dirs,
            "nfits": here, "more": more, "truncated": len(names) > 1000,
            "home": os.path.expanduser("~")}


class App:
    def __init__(self, folder: str = ""):
        self.session = Session()
        self.logbuf = LogBuffer()
        add_listener(self.logbuf)
        self.memory = self.load_memory()
        if folder:
            self.memory["folder"] = os.path.abspath(os.path.expanduser(folder))

    @staticmethod
    def load_memory() -> dict:
        try:
            with open(STATE_FILE) as handle:
                return json.load(handle)
        except (OSError, ValueError):
            return {}

    def save_memory(self) -> None:
        try:
            tmp = STATE_FILE + ".tmp"
            with open(tmp, "w") as handle:
                json.dump(self.memory, handle, indent=1)
            os.replace(tmp, STATE_FILE)
        except OSError:
            pass


def make_handler(app: App):
    class Handler(BaseHTTPRequestHandler):
        server_version = f"coarsewave/{__version__}"

        def log_message(self, fmt, *args):  # quiet
            return

        # -- plumbing ----------------------------------------------------------------
        def _send(self, code: int, body: bytes, ctype: str) -> None:
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _json(self, obj, code: int = 200) -> None:
            self._send(code, json.dumps(obj, allow_nan=False).encode(), "application/json")

        def _error(self, exc: Exception, code: int = 400) -> None:
            self._json({"error": str(exc)}, code)

        def _host_ok(self) -> bool:
            """Only requests addressed to this machine by name or address
            (a page elsewhere could otherwise reach the server through DNS
            rebinding and read, say, the folder lists)."""
            host = (self.headers.get("Host") or "").rsplit(":", 1)[0].strip("[]").lower()
            return host in ("127.0.0.1", "localhost", "::1")

        def _body(self) -> dict:
            n = int(self.headers.get("Content-Length") or 0)
            if n == 0:
                return {}
            return json.loads(self.rfile.read(n).decode() or "{}")

        # -- GET -------------------------------------------------------------------------
        def do_GET(self):
            url = urllib.parse.urlparse(self.path)
            q = dict(urllib.parse.parse_qsl(url.query))
            ses = app.session
            if not self._host_ok():
                return self._send(403, b"forbidden", "text/plain")
            try:
                if url.path in ("/", "/index.html"):
                    return self._static("index.html")
                if url.path.startswith("/static/"):
                    return self._static(url.path[len("/static/"):])
                if url.path == "/api/state":
                    st = ses.state()
                    st["memory"] = app.memory
                    st["app_version"] = __version__
                    return self._json(st)
                if url.path == "/api/log":
                    n, lines = app.logbuf.since(int(q.get("since", 0)))
                    run = ses.running
                    return self._json({"next": n, "lines": [{"t": l, "lv": v} for l, v in lines],
                                       "busy": ses.busy, "task": ses.task, "version": ses.version,
                                       "error": ses.error,
                                       "running": run.label if run is not None else "",
                                       "stage": run.stage if run is not None else "",
                                       "plan": ses.plan, "done": ses.done_fibers})
                if url.path == "/api/ls":
                    return self._json(list_folder(q.get("path", "")))
                if url.path == "/api/result":
                    return self._json(ses.result(q.get("fiber", "")))
                if url.path == "/api/order":
                    return self._json(ses.order_detail(q.get("fiber", ""), int(q.get("o", 0)),
                                                       q.get("fp") == "1"))
                if url.path == "/api/file":
                    # products just written, served for download/inspection
                    path = os.path.abspath(q.get("path", ""))
                    if path not in [os.path.abspath(p) for p in ses.last_save]:
                        return self._error(PermissionError("not a product of this session"), 403)
                    with open(path, "rb") as handle:
                        body = handle.read()
                    ctype = mimetypes.guess_type(path)[0] or "application/octet-stream"
                    return self._send(200, body, ctype)
                return self._send(404, b"not found", "text/plain")
            except (BrokenPipeError, ConnectionResetError):
                return
            except Exception as exc:
                return self._error(exc, 500)

        def _static(self, name: str):
            path = os.path.normpath(os.path.join(STATIC, name))
            if not path.startswith(STATIC) or not os.path.isfile(path):
                return self._send(404, b"not found", "text/plain")
            with open(path, "rb") as handle:
                body = handle.read()
            ctype = mimetypes.guess_type(path)[0] or "application/octet-stream"
            if path.endswith(".js"):
                ctype = "text/javascript"
            return self._send(200, body, ctype)

        # -- POST --------------------------------------------------------------------------
        def do_POST(self):
            url = urllib.parse.urlparse(self.path)
            ses = app.session
            if not self._host_ok():
                return self._send(403, b"forbidden", "text/plain")
            try:
                body = self._body()
                if url.path == "/api/scan":
                    st = ses.scan(body.get("folder", ""))
                    app.memory["folder"] = ses.folder
                    recent = [f for f in app.memory.get("recent", []) if f != ses.folder]
                    app.memory["recent"] = [ses.folder] + recent[:7]
                    app.save_memory()
                    st["memory"] = app.memory
                    return self._json(st)
                if url.path == "/api/pick_folder":
                    return self._json(native_folder_dialog(body.get("start", "")))
                if url.path == "/api/run":
                    ses.run(body.get("fibers") or [], body.get("ref", ""), body.get("profile") or {},
                            pairs=body.get("pairs"), independent=bool(body.get("independent")))
                    return self._json({"ok": True})
                if url.path == "/api/action":
                    ses.action(body["fiber"], body["kind"], body.get("o"), body.get("M"),
                               body.get("D"))
                    return self._json({"ok": True})
                if url.path == "/api/save":
                    paths = ses.save(body.get("out", ""))
                    # the output folder is remembered per data folder
                    app.memory.pop("out", None)
                    app.memory.setdefault("out_by_folder", {})[ses.folder] = body.get("out", "")
                    app.save_memory()
                    return self._json({"written": paths})
                return self._send(404, b"not found", "text/plain")
            except (BrokenPipeError, ConnectionResetError):
                return      # the page went away before the answer: nothing to tell
            except Exception as exc:
                log(f"{url.path}: {exc}", "error")
                return self._error(exc)

    return Handler


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="coarsewave-gui", description="The coarsewave window.")
    ap.add_argument("--folder", default="", help="data folder to open")
    ap.add_argument("--port", type=int, default=8770)
    ap.add_argument("--no-browser", action="store_true")
    args = ap.parse_args(argv)
    app = App(args.folder)
    server = None
    for port in range(args.port, args.port + 20):
        try:
            server = ThreadingHTTPServer(("127.0.0.1", port), make_handler(app))
            break
        except OSError:
            continue
    if server is None:
        log("no free port", "error")
        return 1
    url = f"http://127.0.0.1:{server.server_address[1]}/"
    log(f"coarsewave {__version__}: the window is at {url}", "info")
    if args.folder:
        try:
            app.session.scan(args.folder)
        except Exception as exc:
            log(f"could not open {args.folder}: {exc}", "warn")
    if not args.no_browser:
        threading.Timer(0.5, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
