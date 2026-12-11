"""A bank workbook can be uploaded, linked or read from disk.

The window only accepted a browser upload, so a bank already sitting on a lab
server or on this machine had to be pushed through the browser first, and a
shared workbook had to be re-uploaded by everyone who wanted to run it.

The failure worth catching is a link that answers with something other than a
workbook: a sign-in wall, or a share page rather than the file. An .xlsx is a
zip archive, so that is detectable before the Excel reader is handed a web
page and raises something unreadable.
"""

import http.server
import socket
import threading
import unittest
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from agripam import bank_sources  # noqa: E402

EXAMPLE = ROOT / "data" / "syncom" / "SynCom_example_filled.xlsx"


class _Handler(http.server.BaseHTTPRequestHandler):
    """Serves the example workbook at /bank.xlsx and a sign-in page elsewhere."""

    def do_GET(self):                                        # noqa: N802 - stdlib API
        if self.path == "/bank.xlsx" and EXAMPLE.exists():
            payload, kind = EXAMPLE.read_bytes(), "application/octet-stream"
            code = 200
        elif self.path == "/missing.xlsx":
            payload, kind, code = b"not here", "text/plain", 404
        else:
            payload = b"<html><body>Please sign in to view this file</body></html>"
            kind, code = "text/html", 200
        self.send_response(code)
        self.send_header("Content-Type", kind)
        self.send_header("Content-Length", str(len(payload)))
        self.end_headers()
        self.wfile.write(payload)

    def log_message(self, *args):                            # noqa: A003 - silence the test server
        pass


class LocalPathTests(unittest.TestCase):
    @unittest.skipUnless(EXAMPLE.exists(), "the example workbook is not in this checkout")
    def test_a_workbook_on_disk_is_read_in_place(self):
        handle = bank_sources.from_path(EXAMPLE)
        self.assertEqual(handle.getvalue(), EXAMPLE.read_bytes())
        # Quoted and ~-prefixed paths are what people actually paste.
        self.assertEqual(bank_sources.from_path(f'"{EXAMPLE}"').getvalue(), EXAMPLE.read_bytes())

    def test_each_wrong_path_is_named_rather_than_raised_at(self):
        for value, expected in ((" ", "Enter the path"),
                                (str(ROOT / "no_such_bank.xlsx"), "There is no file at"),
                                (str(ROOT / "data"), "is a folder"),
                                (str(ROOT / "README.md"), "not an Excel workbook")):
            with self.subTest(path=value):
                with self.assertRaises(ValueError) as caught:
                    bank_sources.from_path(value)
                self.assertIn(expected, str(caught.exception))


class WebLinkTests(unittest.TestCase):
    def test_only_http_links_are_accepted(self):
        for value, expected in (("ftp://host/bank.xlsx", "must begin with http"),
                                ("/bank.xlsx", "must begin with http"),
                                ("https:///bank.xlsx", "no host")):
            with self.subTest(url=value):
                with self.assertRaises(ValueError) as caught:
                    bank_sources.from_url(value)
                self.assertIn(expected, str(caught.exception))

    @unittest.skipUnless(EXAMPLE.exists(), "the example workbook is not in this checkout")
    def test_a_link_to_a_workbook_is_fetched_and_a_sign_in_page_is_not_mistaken_for_one(self):
        with socket.socket() as probe:
            probe.bind(("127.0.0.1", 0))
            port = probe.getsockname()[1]
        server = http.server.HTTPServer(("127.0.0.1", port), _Handler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            base = f"http://127.0.0.1:{port}"
            self.assertEqual(bank_sources.from_url(f"{base}/bank.xlsx").getvalue(),
                             EXAMPLE.read_bytes())

            with self.assertRaises(ValueError) as caught:
                bank_sources.from_url(f"{base}/share/bank")
            self.assertIn("did not return an Excel workbook", str(caught.exception))
            self.assertIn("sign-in", str(caught.exception))

            with self.assertRaises(ValueError) as caught:
                bank_sources.from_url(f"{base}/missing.xlsx")
            self.assertIn("404", str(caught.exception))

            with self.assertRaises(ValueError) as caught:
                bank_sources.from_url(f"{base}/bank.xlsx", max_bytes=100)
            self.assertIn("larger than", str(caught.exception))
        finally:
            server.shutdown()
            server.server_close()
            thread.join(timeout=5)

    def test_an_unreachable_host_is_reported_not_raised(self):
        with socket.socket() as probe:
            probe.bind(("127.0.0.1", 0))
            closed_port = probe.getsockname()[1]
        with self.assertRaises(ValueError) as caught:
            bank_sources.from_url(f"http://127.0.0.1:{closed_port}/bank.xlsx", timeout=3)
        self.assertIn("could not be reached", str(caught.exception))

    def test_the_client_identifies_itself_generically(self):
        """The host serving the workbook learns nothing about who is asking."""
        self.assertNotIn("@", bank_sources.USER_AGENT)
        self.assertEqual(bank_sources.USER_AGENT, "AgriPAM workbook reader")


class ReadableByTheAnalysisTests(unittest.TestCase):
    @unittest.skipUnless(EXAMPLE.exists(), "the example workbook is not in this checkout")
    def test_what_the_readers_return_goes_straight_into_the_workbook_reader(self):
        from agripam import syncom_io
        sheets = syncom_io.read_workbook(bank_sources.from_path(EXAMPLE))
        self.assertIn("Strains", sheets)
        bank, issues = syncom_io.build_bank(sheets)
        self.assertIsNotNone(bank)
        self.assertTrue(bank["traits"])


if __name__ == "__main__":
    unittest.main()
