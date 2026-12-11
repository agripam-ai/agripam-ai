"""Where a SynCom bank workbook comes from: an upload, a web link, or a path.

The window only accepted a browser upload, so a bank that already sits on a
lab server or on this machine had to be pushed through the browser first, and
a shared workbook had to be re-uploaded by every person who wanted to run it.

Both readers return bytes and raise ValueError with a sentence the window can
show. They check that what came back is actually a workbook: an .xlsx file is
a zip archive, so a link that quietly returns an HTML error page -- a sign-in
wall, a 404 rendered as a page, a share link that needs a session -- is caught
here and named, rather than failing later inside the Excel reader.
"""
from __future__ import annotations

import io
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlparse
from urllib.request import Request, urlopen

# The ceiling Streamlit's own uploader applies, so the three sources agree.
MAX_BYTES = 200 * 1024 * 1024
WORKBOOK_SUFFIXES = (".xlsx", ".xlsm")
ZIP_MAGIC = b"PK\x03\x04"
# A generic client name on purpose: the host serving the workbook has no
# business learning who is asking for it.
USER_AGENT = "AgriPAM workbook reader"


def _check_payload(payload: bytes, where: str, max_bytes: int) -> io.BytesIO:
    if not payload:
        raise ValueError(f"{where} returned an empty file.")
    if len(payload) > max_bytes:
        raise ValueError(f"{where} is larger than {max_bytes // (1024 * 1024)} MB.")
    if not payload.startswith(ZIP_MAGIC):
        raise ValueError(
            f"{where} did not return an Excel workbook. An .xlsx file begins as a zip archive; "
            "this looks like a web page or another format, which usually means the link needs a "
            "sign-in, or points at a preview page rather than the file itself.")
    return io.BytesIO(payload)


def from_url(url: str, *, timeout: float = 30.0, max_bytes: int = MAX_BYTES) -> io.BytesIO:
    """Fetch a workbook over http(s). The request goes to the host in the link."""
    url = str(url or "").strip()
    parsed = urlparse(url)
    if parsed.scheme not in ("http", "https"):
        raise ValueError("A workbook link must begin with http:// or https://")
    if not parsed.netloc:
        raise ValueError("That link has no host in it.")
    request = Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urlopen(request, timeout=timeout) as response:  # noqa: S310 - scheme checked above
            declared = response.headers.get("Content-Length")
            if declared and declared.isdigit() and int(declared) > max_bytes:
                raise ValueError(f"That file is larger than {max_bytes // (1024 * 1024)} MB.")
            payload = response.read(max_bytes + 1)
    except HTTPError as error:
        raise ValueError(f"The server answered {error.code} ({error.reason}) for that link.") from error
    except URLError as error:
        raise ValueError(f"That link could not be reached: {error.reason}") from error
    except TimeoutError as error:
        raise ValueError(f"That link did not answer within {timeout:g} seconds.") from error
    return _check_payload(payload, "That link", max_bytes)


def from_path(path: str | Path, *, max_bytes: int = MAX_BYTES) -> io.BytesIO:
    """Read a workbook already on this machine, by path."""
    text = str(path or "").strip().strip('"').strip("'")
    if not text:
        raise ValueError("Enter the path to a workbook on this computer.")
    candidate = Path(text).expanduser()
    if not candidate.exists():
        raise ValueError(f"There is no file at {candidate}")
    if candidate.is_dir():
        raise ValueError(f"{candidate} is a folder. Give the path to the .xlsx file inside it.")
    if candidate.suffix.lower() not in WORKBOOK_SUFFIXES:
        raise ValueError(f"{candidate.name} is not an Excel workbook "
                         f"({' or '.join(WORKBOOK_SUFFIXES)} expected).")
    return _check_payload(candidate.read_bytes(), f"{candidate.name}", max_bytes)
