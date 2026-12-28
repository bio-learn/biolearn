import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

import pytest

from biolearn import util

BODY = bytes(range(256))


@pytest.fixture
def server(tmp_path, monkeypatch):
    """A local server that answers each request with the next given step."""
    monkeypatch.setattr(util.appdirs, "user_cache_dir", lambda _: tmp_path)
    monkeypatch.setattr(util.time, "sleep", lambda _: None)

    class Handler(BaseHTTPRequestHandler):
        steps = []
        same_file = True

        def do_GET(self):
            step = self.steps.pop(0)
            etag = '"1"' if self.same_file else f'"{len(self.steps)}"'
            resume = self.headers.get("If-Range") == etag
            start = int(self.headers["Range"][6:-1]) if resume else 0
            self.send_response(step if step >= 400 else 206 if start else 200)
            self.send_header("ETag", etag)
            self.send_header("Content-Length", str(len(BODY) - start))
            self.end_headers()
            self.wfile.write(BODY[start:][:step] if step < 400 else b"")

        def log_message(self, *args):
            pass

    with HTTPServer(("127.0.0.1", 0), Handler) as http:
        threading.Thread(target=http.serve_forever, daemon=True).start()
        Handler.url = f"http://127.0.0.1:{http.server_port}/data.bin"
        yield Handler
        http.shutdown()


# A step below 400 is the number of bytes sent before the connection drops
@pytest.mark.parametrize("same_file", [True, False])
@pytest.mark.parametrize("steps", [[503, 256], [100, 256], [100, 50, 256]])
def test_download_continues_after_a_failure(server, same_file, steps):
    server.steps[:] = steps
    server.same_file = same_file
    with open(util.cached_download(server.url), "rb") as f:
        assert f.read() == BODY


@pytest.mark.parametrize("steps", [[404], [503] * 5, [100] * 5])
def test_failed_download_leaves_no_file(server, tmp_path, steps):
    server.steps[:] = steps
    server.same_file = False
    with pytest.raises(Exception, match="Failed to download"):
        util.cached_download(server.url)
    assert not server.steps and not list(tmp_path.iterdir())
